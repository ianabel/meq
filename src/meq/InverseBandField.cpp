#include "meq/InverseBandField.hpp"

#include "mfem.hpp"

#include "meq/ConductorField.hpp"
#include "meq/PointLocator.hpp"
#include "meq/Threading.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/*
 * LAPACK'S LU FOR THE BAND'S NEWTON, meq::lapackDenseSolver(): MFEM links
 * LAPACK (MFEM_USE_LAPACK), MKL's on this tree, and J's row-major storage is J
 * transposed in LAPACK's column-major, so it is factored as it lies and solved
 * transposed.
 *
 * THE LU IS BLOCKED HERE AND THREADED OVER FIXED COLUMN TILES, SO ITS BITS DO
 * NOT MOVE WITH THE THREAD COUNT (MEASUREMENTS.md M-614). MKL's own threaded
 * dgetrf shares its work out by the thread count, and from one state the
 * band's R and Z then moved by 1.6e-15 and D by 5.5e-13 between one, two and
 * eight threads (M-609, M-614). Here LAPACK's right-looking algorithm is
 * written out: each panel of panelWidth columns is factored by dgetrf, and
 * each tile of columns to its right is swapped (dlaswp), solved against the
 * panel's L (dtrsm) and updated (dgemm), every call sequential on blocks
 * fixed by the matrix's size alone. So every sum runs in one order whatever
 * the threads, and the tiles are shared over meq::InverseBandOptions::threads
 * threads. The next panel's tile is taken first and its panel factored by the
 * thread that took it while the others update theirs (a lookahead of one);
 * the swaps left of each panel are applied at the end, tile by tile. The
 * factors are dgetrf's. The solves on them are written out too, threaded
 * the same way (solveTransposedFactors(), solvePlain()): Newton-Krylov's
 * GMRES applies them once an iteration, and dgetrs on one thread held its
 * band solve to 1.7 busy cores of 8 (MEASUREMENTS.md M-667).
 *
 * MKL's threads are set to one for these calls alone,
 * MKL_Set_Num_Threads_Local(), where MKL's layer is a threaded one
 * (MEQ_MKL_THREADED, set by CMake from MFEM's link line): inside the tiles'
 * parallel region a nested MKL call runs on one thread anyway, and the panel
 * before it is told so.
 */
extern "C"
{
	void dgetrf_( int *, int *, double *, int *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
	void dlaswp_( int *, double *, int *, int *, int *, int const *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
	void dtrsm_( char *, char *, char *, char *, int *, int *, double const *, double const *, int *, double *,   // NOLINT(readability-identifier-naming): BLAS's name
	             int * );
	void dgemm_( char *, char *, int *, int *, int *, double const *, double const *, int *, double const *, int *,   // NOLINT(readability-identifier-naming): BLAS's name
	             double const *, double *, int * );
#ifdef MEQ_MKL_THREADED
	// The C entry point, mkl_service.h's. Its lower-case alias as a linker
	// symbol is the Fortran one, which takes a pointer.
	int MKL_Set_Num_Threads_Local( int );   // NOLINT(readability-identifier-naming): MKL's name
#endif
}

namespace
{
	/// The panel and tile width of the blocked LU: at 8580 unknowns on eight
	/// threads, 64, 128, 192 and 256 took 1.26 to 1.40, 1.04 to 1.07, 0.99 to
	/// 1.05 and 1.08 to 1.10 times MKL's threaded dgetrf (MEASUREMENTS.md
	/// M-614). Any fixed width gives the same bits at every thread count;
	/// another width gives other bits.
	int const panelWidth = 192;

	/// LAPACK's LU, kept: J's transpose as it lies, blocked and threaded as
	/// above, then dgetrs 'T'.
	class LapackDenseSolver : public meq::BandDenseSolver
	{
		public:
			explicit LapackDenseSolver( std::size_t threadCount ) : threads( static_cast<int>( threadCount ) ) {}

			void factor( std::size_t size, meq::BandMatrix &&matrix ) override
			{
				stored = std::move( matrix );
				n = static_cast<int>( size );
				pivots.assign( size, 0 );
				int const singular = factorBlocked();
				if ( singular != 0 )
					throw std::runtime_error( "meq::lapackDenseSolver: the band's Newton matrix is singular "
					                          "(a zero pivot at column " + std::to_string( singular ) + ")" );
			}

			void solveTransposed( double *rhs ) const override
			{
				// The stored matrix is J^T as it lies: J^T x = b is A x = b.
				solvePlain( rhs );
			}

			void solve( double *rhs ) const override
			{
				// J x = b is A^T x = b.
				solveTransposedFactors( rhs );
			}

			meq::BandMatrix release() override
			{
				pivots.clear();
				n = 0;
				return std::move( stored );
			}

		private:
			/// MKL's threads for this thread's calls, for one scope.
			struct Threads
			{
#ifdef MEQ_MKL_THREADED
				explicit Threads( int count ) : previous( MKL_Set_Num_Threads_Local( count ) ) {}
				~Threads() { MKL_Set_Num_Threads_Local( previous ); }
				Threads( Threads const & ) = delete;
				Threads &operator=( Threads const & ) = delete;
				int previous;
#else
				explicit Threads( int ) {}
#endif
			};

			/*
			 * THE TRIANGULAR SWEEPS, THREADED AND THREAD-COUNT INDEPENDENT.
			 * A = P L U as dgetrf leaves it, column-major, A = J^T. Each sweep
			 * runs over diagonal blocks of sweepWidth: the block's own
			 * triangle on one thread, and the rest of the block's rows (dot
			 * form) or of the vector (axpy form) shared over the threads, every
			 * entry's sum taken in one order whatever the threads, so the bits
			 * do not move with the count. A sweep reads the factors once:
			 * memory-bound, which is what the threads buy (MEASUREMENTS.md
			 * M-668).
			 */
			static constexpr int sweepWidth = 512;
			/// The multiply-adds a block's shared part must hold before it is
			/// shared over the threads: 2^19, a megabyte or four of factors,
			/// a fraction of a millisecond on one core. Below it a parallel
			/// region costs more than it saves, and under a loaded machine
			/// far more: at 25 x 25 (2450 unknowns) sweeps shared at every
			/// block took 1.7 s over 34 GMRES iterations against 0.1 s on one
			/// thread (MEASUREMENTS.md M-668). It changes no bits: each
			/// entry's sum runs in one order either way.
			static constexpr std::ptrdiff_t sweepGrain = std::ptrdiff_t( 1 ) << 19;

			/// sum_j a[ j ] x[ j ] over [ 0, count ), vectorised: the lanes'
			/// order is the compiler's, fixed in the build, so the bits do not
			/// move with the threads.
			static double dot( double const *a, double const *x, std::ptrdiff_t count )
			{
				double sum = 0.0;
#ifdef _OPENMP
				#pragma omp simd reduction( + : sum )
#endif
				for ( std::ptrdiff_t j = 0; j < count; ++j )
					sum += a[ j ]*x[ j ];
				return sum;
			}

			/// A^T x = b in place: U^T y = b forward, L^T w = y backward, x = P w.
			void solveTransposedFactors( double *x ) const
			{
				// PROBE: MEQ_PROBE_SWEEP_SERIAL, the sweeps on one thread.
				int const team = std::getenv( "MEQ_PROBE_SWEEP_SERIAL" ) ? 1 : threads;
				int const size = n;
				double const *const a = stored.data();
				auto col = [ a, size ]( int i ) { return a + static_cast<std::ptrdiff_t>( i )*size; };
				for ( int i0 = 0; i0 < size; i0 += sweepWidth )
				{
					int const i1 = std::min( size, i0 + sweepWidth );
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( team ) \
					        if ( std::ptrdiff_t( i1 - i0 )*i0 >= sweepGrain )
#endif
					for ( int i = i0; i < i1; ++i )
						x[ i ] -= dot( col( i ), x, i0 );
					for ( int i = i0; i < i1; ++i )
						x[ i ] = ( x[ i ] - dot( col( i ) + i0, x + i0, i - i0 ) )/col( i )[ i ];
				}
				for ( int i1 = size; i1 > 0; )
				{
					int const i0 = std::max( 0, i1 - sweepWidth );
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( team ) \
					        if ( std::ptrdiff_t( i1 - i0 )*( size - i1 ) >= sweepGrain )
#endif
					for ( int i = i0; i < i1; ++i )
						x[ i ] -= dot( col( i ) + i1, x + i1, size - i1 );
					for ( int i = i1 - 1; i >= i0; --i )
						x[ i ] -= dot( col( i ) + i + 1, x + i + 1, i1 - i - 1 );
					i1 = i0;
				}
				for ( int i = size - 1; i >= 0; --i )
				{
					int const p = pivots[ static_cast<std::size_t>( i ) ] - 1;
					if ( p != i )
						std::swap( x[ i ], x[ p ] );
				}
			}

			/// A x = b in place: P^T b, L y = b forward, U x = y backward,
			/// in axpy form, the rest of the vector in fixed row chunks.
			void solvePlain( double *x ) const
			{
				// PROBE: MEQ_PROBE_SWEEP_SERIAL, the sweeps on one thread.
				int const team = std::getenv( "MEQ_PROBE_SWEEP_SERIAL" ) ? 1 : threads;
				int const size = n;
				double const *const a = stored.data();
				auto col = [ a, size ]( int i ) { return a + static_cast<std::ptrdiff_t>( i )*size; };
				for ( int i = 0; i < size; ++i )
				{
					int const p = pivots[ static_cast<std::size_t>( i ) ] - 1;
					if ( p != i )
						std::swap( x[ i ], x[ p ] );
				}
				int constexpr chunk = 512;
				for ( int i0 = 0; i0 < size; i0 += sweepWidth )
				{
					int const i1 = std::min( size, i0 + sweepWidth );
					for ( int i = i0; i < i1; ++i )
						for ( int j = i + 1; j < i1; ++j )
							x[ j ] -= col( i )[ j ]*x[ i ];
					int const chunks = ( size - i1 + chunk - 1 )/chunk;
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( team ) \
					        if ( chunks > 1 && std::ptrdiff_t( i1 - i0 )*( size - i1 ) >= sweepGrain )
#endif
					for ( int c = 0; c < chunks; ++c )
					{
						int const j0 = i1 + c*chunk, j1 = std::min( size, j0 + chunk );
						for ( int i = i0; i < i1; ++i )
						{
							double const xi = x[ i ];
							double const *const l = col( i );
							for ( int j = j0; j < j1; ++j )
								x[ j ] -= l[ j ]*xi;
						}
					}
				}
				for ( int i1 = size; i1 > 0; )
				{
					int const i0 = std::max( 0, i1 - sweepWidth );
					for ( int i = i1 - 1; i >= i0; --i )
					{
						x[ i ] /= col( i )[ i ];
						for ( int j = i0; j < i; ++j )
							x[ j ] -= col( i )[ j ]*x[ i ];
					}
					int const chunks = ( i0 + chunk - 1 )/chunk;
#ifdef _OPENMP
					#pragma omp parallel for schedule( static ) num_threads( team ) \
					        if ( chunks > 1 && std::ptrdiff_t( i1 - i0 )*i0 >= sweepGrain )
#endif
					for ( int c = 0; c < chunks; ++c )
					{
						int const j0 = c*chunk, j1 = std::min( i0, j0 + chunk );
						for ( int i = i1 - 1; i >= i0; --i )
						{
							double const xi = x[ i ];
							double const *const u = col( i );
							for ( int j = j0; j < j1; ++j )
								x[ j ] -= u[ j ]*xi;
						}
					}
					i1 = i0;
				}
			}

			/// The blocked LU in place, dgetrf's factors and pivots. The first
			/// zero pivot's column (1-based), or 0.
			int factorBlocked()
			{
				int const size = n;
				int const tiles = ( size + panelWidth - 1 )/panelWidth;
				double *const a = stored.data();
				int *const ipiv = pivots.data();
				auto at = [ a, size ]( int row, int column )
				{
					return a + row + static_cast<std::ptrdiff_t>( column )*size;
				};
				auto widthOf = [ size ]( int t ) { return std::min( panelWidth, size - t*panelWidth ); };
				// Tile t's panel: rows t w to the end, its own columns. The
				// pivots are made global.
				auto panel = [ & ]( int t )
				{
					int const k0 = t*panelWidth;
					int rows = size - k0, width = widthOf( t ), lda = size, info = 0;
					dgetrf_( &rows, &width, at( k0, k0 ), &lda, ipiv + k0, &info );
					for ( int i = 0; i < width; ++i )
						ipiv[ k0 + i ] += k0;
					return info > 0 ? info + k0 : 0;
				};
				// Tile t taken through panel p: its rows swapped, its U block
				// solved against p's unit L, the rows below updated.
				auto update = [ & ]( int p, int t )
				{
					int const k0 = p*panelWidth;
					int width = widthOf( t ), rank = widthOf( p ), lda = size, one = 1;
					int first = k0 + 1, last = k0 + rank, below = size - k0 - rank;
					char left = 'L', lower = 'L', plain = 'N', unit = 'U';
					double const unity = 1.0, minusOne = -1.0;
					double *const tile = at( 0, t*panelWidth );
					dlaswp_( &width, tile, &lda, &first, &last, ipiv, &one );
					dtrsm_( &left, &lower, &plain, &unit, &rank, &width, &unity, at( k0, k0 ), &lda, tile + k0, &lda );
					if ( below > 0 )
						dgemm_( &plain, &plain, &below, &width, &rank, &minusOne, at( k0 + rank, k0 ), &lda, tile + k0,
						        &lda, &unity, tile + k0 + rank, &lda );
				};
				int singular = 0;
				{
					Threads const scope( 1 );
					singular = panel( 0 );
				}
				for ( int p = 0; p + 1 < tiles; ++p )
				{
					int next = 0;
#ifdef _OPENMP
					#pragma omp parallel for schedule( dynamic, 1 ) num_threads( threads )
#endif
					for ( int t = p + 1; t < tiles; ++t )
					{
						Threads const scope( 1 );
						update( p, t );
						if ( t == p + 1 )
							next = panel( t );
					}
					if ( singular == 0 )
						singular = next;
				}
				// Each panel's L takes the later panels' swaps.
#ifdef _OPENMP
				#pragma omp parallel for schedule( dynamic, 1 ) num_threads( threads )
#endif
				for ( int t = 0; t < tiles - 1; ++t )
				{
					Threads const scope( 1 );
					int width = widthOf( t ), lda = size, one = 1, first = ( t + 1 )*panelWidth + 1, last = size;
					dlaswp_( &width, at( 0, t*panelWidth ), &lda, &first, &last, ipiv, &one );
				}
				return singular;
			}

			meq::BandMatrix stored;
			std::vector<int> pivots;
			int n = 0;
			int threads = 1;
	};
}


std::unique_ptr<meq::BandDenseSolver> meq::lapackDenseSolver( std::size_t threads )
{
	return std::make_unique<LapackDenseSolver>( threads );
}

meq::InverseBandOptions meq::fieldBandOptions( meq::InverseBandOptions options )
{
	if ( !options.denseSolver )
		options.denseSolver = []( std::size_t threads ) { return meq::lapackDenseSolver( threads ); };
	// psi~ is read in double from its dofs (PromotedPotential), a smooth
	// function to double's round-off in either build: the boundary rows'
	// precision is double's.
	if ( options.dataEpsilon == 0.0 )
		options.dataEpsilon = std::numeric_limits<double>::epsilon();
	return options;
}


namespace
{
	/*
	 * A NODAL BASIS IN DOUBLE ARITHMETIC, whatever mfem::real_t is: the
	 * Lagrange basis on an H1 element's own nodes (FiniteElement::GetNodes(),
	 * as MFEM holds them), through a monomial Vandermonde inverted in double.
	 * On a single build the nodes are float numbers, and the basis
	 * interpolates exactly at those numbers, so it is the element's
	 * polynomial space and MFEM's own basis to within the nodes' rounding.
	 */
	struct PromotedBasis
	{
		std::vector<int> powerX, powerY;
		std::vector<double> coefficients;   ///< shape_i = sum_j coefficients[ i n + j ] m_j
		std::size_t size = 0;

		void evaluate( double x, double y, double *shape, double *dx, double *dy ) const
		{
			std::vector<double> m( size ), mx( size ), my( size );
			for ( std::size_t j = 0; j < size; ++j )
			{
				double const px = std::pow( x, powerX[ j ] ), py = std::pow( y, powerY[ j ] );
				m[ j ] = px*py;
				mx[ j ] = powerX[ j ] > 0 ? powerX[ j ]*std::pow( x, powerX[ j ] - 1 )*py : 0.0;
				my[ j ] = powerY[ j ] > 0 ? powerY[ j ]*px*std::pow( y, powerY[ j ] - 1 ) : 0.0;
			}
			for ( std::size_t i = 0; i < size; ++i )
			{
				double s = 0.0, sx = 0.0, sy = 0.0;
				for ( std::size_t j = 0; j < size; ++j )
				{
					double const c = coefficients[ i*size + j ];
					s += c*m[ j ];
					sx += c*mx[ j ];
					sy += c*my[ j ];
				}
				shape[ i ] = s;
				dx[ i ] = sx;
				dy[ i ] = sy;
			}
		}
	};

	PromotedBasis promotedBasis( mfem::FiniteElement const &fe )
	{
		PromotedBasis out;
		int const order = fe.GetOrder();
		mfem::Geometry::Type const geometry = fe.GetGeomType();
		for ( int b = 0; b <= order; ++b )
			for ( int a = 0; a <= order; ++a )
				if ( geometry == mfem::Geometry::SQUARE || a + b <= order )
				{
					out.powerX.push_back( a );
					out.powerY.push_back( b );
				}
		if ( geometry != mfem::Geometry::TRIANGLE && geometry != mfem::Geometry::SQUARE )
			throw std::logic_error( "meq::inverseBandFlux: the promoted evaluation knows triangles and squares" );
		std::size_t const n = out.powerX.size();
		mfem::IntegrationRule const &nodes = fe.GetNodes();
		if ( static_cast<std::size_t>( nodes.GetNPoints() ) != n || static_cast<std::size_t>( fe.GetDof() ) != n )
			throw std::logic_error( "meq::inverseBandFlux: an element's nodes are not its polynomial space's" );
		// V( i, j ) = m_j( node_i ); the basis is the rows of V^-T.
		std::vector<double> v( n*n ), inverse( n*n, 0.0 );
		for ( std::size_t i = 0; i < n; ++i )
		{
			double const x = nodes.IntPoint( static_cast<int>( i ) ).x, y = nodes.IntPoint( static_cast<int>( i ) ).y;
			for ( std::size_t j = 0; j < n; ++j )
				v[ i*n + j ] = std::pow( x, out.powerX[ j ] )*std::pow( y, out.powerY[ j ] );
			inverse[ i*n + i ] = 1.0;
		}
		// Gauss-Jordan with partial pivoting, in double.
		for ( std::size_t c = 0; c < n; ++c )
		{
			std::size_t pivot = c;
			for ( std::size_t r = c + 1; r < n; ++r )
				if ( std::abs( v[ r*n + c ] ) > std::abs( v[ pivot*n + c ] ) )
					pivot = r;
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::swap( v[ c*n + k ], v[ pivot*n + k ] );
				std::swap( inverse[ c*n + k ], inverse[ pivot*n + k ] );
			}
			double const d = v[ c*n + c ];
			for ( std::size_t k = 0; k < n; ++k )
			{
				v[ c*n + k ] /= d;
				inverse[ c*n + k ] /= d;
			}
			for ( std::size_t r = 0; r < n; ++r )
				if ( r != c )
				{
					double const f = v[ r*n + c ];
					for ( std::size_t k = 0; k < n; ++k )
					{
						v[ r*n + k ] -= f*v[ c*n + k ];
						inverse[ r*n + k ] -= f*inverse[ c*n + k ];
					}
				}
		}
		// shape_i( node_k ) = delta_ik: coefficients( i, j ) = V^-1( j, i ).
		out.size = n;
		out.coefficients.resize( n*n );
		for ( std::size_t i = 0; i < n; ++i )
			for ( std::size_t j = 0; j < n; ++j )
				out.coefficients[ i*n + j ] = inverse[ j*n + i ];
		return out;
	}

	/*
	 * psi~ AND ITS GRADIENT AT A POINT, IN DOUBLE ARITHMETIC FROM THE FIELD'S
	 * OWN DOFS (MEASUREMENTS.md M-589). In a single build MFEM evaluates in
	 * float: the point is rounded to float before it is located, the
	 * reference coordinates are a float Newton's, and the shape functions
	 * float sums -- each an evaluation noise of float's epsilon that is not
	 * a smooth function of the point. The band's Newton cannot converge
	 * through it, and its geometry differentiates it: dR/dV read 2.5e-4 in
	 * single against 4.3e-7 in double. Here the element's map and psi~ are
	 * the same polynomials, their coefficients the float dofs promoted, and
	 * every operation is double: the dofs' own rounding is then a smooth
	 * perturbation of order u, and the contours a smooth polynomial again.
	 * This is the single-precision rule's limited promotion at an amplifier
	 * (CLAUDE.md, *Single runs as well as double*): the band differentiates
	 * its data. The element is MFEM's locator's; the reference point is a
	 * double Newton's from the locator's float one. Host-side, inside the
	 * band's host loops, as the band is.
	 */
	class PromotedPotential
	{
		public:
			explicit PromotedPotential( mfem::GridFunction const &potentialIn )
				: potential( potentialIn ), mesh( *potentialIn.FESpace()->GetMesh() ), linear( 1, 2 )
			{
				nodes = mesh.GetNodes();
				for ( int e = 0; e < mesh.GetNE(); ++e )
				{
					remember( *potential.FESpace()->GetFE( e ) );
					remember( geometryElement( e ) );
				}
			}

			void evaluate( int element, double xi, double eta, double radius, double z, double &psi, double &dR,
			               double &dZ ) const
			{
				// The element's geometric nodes, promoted.
				mfem::FiniteElement const &geometryFe = geometryElement( element );
				PromotedBasis const &g = bases.at( &geometryFe );
				std::vector<double> nodeR( g.size ), nodeZ( g.size );
				if ( nodes )
				{
					mfem::Array<int> vdofs;
					nodes->FESpace()->GetElementVDofs( element, vdofs );
					mfem::Vector local;
					nodes->GetSubVector( vdofs, local );
					for ( std::size_t i = 0; i < g.size; ++i )
					{
						nodeR[ i ] = static_cast<double>( local( static_cast<int>( i ) ) );
						nodeZ[ i ] = static_cast<double>( local( static_cast<int>( g.size + i ) ) );
					}
				}
				else
				{
					mfem::Array<int> vertices;
					mesh.GetElementVertices( element, vertices );
					for ( std::size_t i = 0; i < g.size; ++i )
					{
						mfem::real_t const *vertex = mesh.GetVertex( vertices[ static_cast<int>( i ) ] );
						nodeR[ i ] = static_cast<double>( vertex[ 0 ] );
						nodeZ[ i ] = static_cast<double>( vertex[ 1 ] );
					}
				}
				// The reference point by Newton in double, from the locator's.
				std::vector<double> shape( g.size ), sx( g.size ), sy( g.size );
				double jRx = 0.0, jRy = 0.0, jZx = 0.0, jZy = 0.0;
				for ( int iteration = 0; iteration < 30; ++iteration )
				{
					g.evaluate( xi, eta, shape.data(), sx.data(), sy.data() );
					double r = 0.0, zz = 0.0;
					jRx = jRy = jZx = jZy = 0.0;
					for ( std::size_t i = 0; i < g.size; ++i )
					{
						r += nodeR[ i ]*shape[ i ];
						zz += nodeZ[ i ]*shape[ i ];
						jRx += nodeR[ i ]*sx[ i ];
						jRy += nodeR[ i ]*sy[ i ];
						jZx += nodeZ[ i ]*sx[ i ];
						jZy += nodeZ[ i ]*sy[ i ];
					}
					double const det = jRx*jZy - jRy*jZx;
					double const fR = radius - r, fZ = z - zz;
					double const dXi = ( jZy*fR - jRy*fZ )/det, dEta = ( -jZx*fR + jRx*fZ )/det;
					xi += dXi;
					eta += dEta;
					if ( std::abs( dXi ) + std::abs( dEta ) <= 4.0*std::numeric_limits<double>::epsilon() )
						break;
				}
				// The geometry's Jacobian at the converged point.
				g.evaluate( xi, eta, shape.data(), sx.data(), sy.data() );
				jRx = jRy = jZx = jZy = 0.0;
				for ( std::size_t i = 0; i < g.size; ++i )
				{
					jRx += nodeR[ i ]*sx[ i ];
					jRy += nodeR[ i ]*sy[ i ];
					jZx += nodeZ[ i ]*sx[ i ];
					jZy += nodeZ[ i ]*sy[ i ];
				}
				// psi~ from its dofs, promoted.
				mfem::FiniteElement const &fe = *potential.FESpace()->GetFE( element );
				PromotedBasis const &p = bases.at( &fe );
				mfem::Array<int> dofs;
				potential.FESpace()->GetElementDofs( element, dofs );
				mfem::Vector local;
				potential.GetSubVector( dofs, local );
				std::vector<double> ps( p.size ), px( p.size ), py( p.size );
				p.evaluate( xi, eta, ps.data(), px.data(), py.data() );
				double value = 0.0, dXi = 0.0, dEta = 0.0;
				for ( std::size_t i = 0; i < p.size; ++i )
				{
					double const u = static_cast<double>( local( static_cast<int>( i ) ) );
					value += u*ps[ i ];
					dXi += u*px[ i ];
					dEta += u*py[ i ];
				}
				// grad psi = J^-T ( d/dxi, d/deta ).
				double const det = jRx*jZy - jRy*jZx;
				psi = value;
				dR = ( jZy*dXi - jZx*dEta )/det;
				dZ = ( -jRy*dXi + jRx*dEta )/det;
			}

		private:
			mfem::FiniteElement const &geometryElement( int e ) const
			{
				if ( nodes )
					return *nodes->FESpace()->GetFE( e );
				return *linear.FiniteElementForGeometry( mesh.GetElementBaseGeometry( e ) );
			}

			void remember( mfem::FiniteElement const &fe )
			{
				if ( bases.find( &fe ) == bases.end() )
					bases.emplace( &fe, promotedBasis( fe ) );
			}

			mfem::GridFunction const &potential;
			mfem::Mesh const &mesh;
			mfem::GridFunction const *nodes = nullptr;
			mfem::H1_FECollection linear;
			std::map<mfem::FiniteElement const *, PromotedBasis> bases;
	};
}

/*
 * THE BAND'S FOUR SIDES ARE psi~ + psi_c: the continuous flux the extraction
 * roots (ContinuousField.hpp), with its own gradient -- not q~, which is a
 * second interpolant -- so the boundary rows' Jacobian is exact. Each batch
 * of boundary nodes is located once by meq::PointLocator.
 */
meq::BandFlux meq::inverseBandFlux( mfem::GridFunction const &potentialIn, meq::ConductorField const *conductors )
{
	mfem::GridFunction const *potential = &potentialIn;
	mfem::Mesh *mesh = potential->FESpace()->GetMesh();
	auto locator = std::make_shared<meq::PointLocator>( *mesh );
	auto promoted = std::make_shared<PromotedPotential const>( potentialIn );
	return [ potential, mesh, conductors, locator, promoted ]( std::vector<double> const &radius,
	                                                 std::vector<double> const &z, std::vector<double> &psi,
	                                                 std::vector<double> &dPsidR, std::vector<double> &dPsidZ )
	{
		std::size_t const count = radius.size();
		mfem::Vector positions( static_cast<int>( 2*count ) );
		for ( std::size_t m = 0; m < count; ++m )
		{
			positions( static_cast<int>( m ) ) = static_cast<mfem::real_t>( radius[ m ] );
			positions( static_cast<int>( count + m ) ) = static_cast<mfem::real_t>( z[ m ] );
		}
		locator->locate( positions );
		psi.resize( count );
		dPsidR.resize( count );
		dPsidZ.resize( count );
		for ( std::size_t m = 0; m < count; ++m )
			if ( locator->codes()[ static_cast<int>( m ) ] == 2 || locator->elements()[ static_cast<int>( m ) ] < 0 )
				throw std::runtime_error( "meq::inverseBandFlux: the band's node at ( " + std::to_string( radius[ m ] ) + ", "
				                          + std::to_string( z[ m ] ) + " ) is outside the mesh" );
		// The points are independent: threaded as the locator's own search
		// is, and on the same terms under a Device (meq::setupLoopMayThread()).
		// A fixed-count band's warm start asks about np ns ( 2 np + 1 ) of
		// them (MEASUREMENTS.md M-584).
		mfem::GridFunction const *nodes = mesh->GetNodes();
		bool const hostThreads = meq::setupLoopMayThread(
			{ potential->GetData(), nodes != nullptr ? nodes->GetData() : nullptr } );
		static_cast<void>( hostThreads );
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( hostThreads )
#endif
		{
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( std::size_t m = 0; m < count; ++m )
			{
				int const element = locator->elements()[ static_cast<int>( m ) ];
				promoted->evaluate( element, static_cast<double>( locator->references()( static_cast<int>( 2*m ) ) ),
				                    static_cast<double>( locator->references()( static_cast<int>( 2*m + 1 ) ) ),
				                    radius[ m ], z[ m ], psi[ m ], dPsidR[ m ], dPsidZ[ m ] );
				if ( conductors )
				{
					// grad psi_c = R ( B_Z, -B_R ).
					double bR = 0.0, bZ = 0.0;
					conductors->poloidalField( radius[ m ], z[ m ], bR, bZ );
					psi[ m ] += conductors->psi( radius[ m ], z[ m ] );
					dPsidR[ m ] += radius[ m ]*bZ;
					dPsidZ[ m ] -= radius[ m ]*bR;
				}
			}
		}
	};
}

meq::InverseBandProblem meq::sourceFreeBandProblem( meq::BandFlux flux, double psiInner, double psiBoundary,
                                                    double alpha, meq::BandEnds const &ends )
{
	if ( !( alpha > 0.0 && alpha < 0.5 ) )
		throw std::invalid_argument( "meq::sourceFreeBandProblem: the band edge must lie in ( 0, 1/2 )" );
	if ( psiInner == psiBoundary )
		throw std::invalid_argument( "meq::sourceFreeBandProblem: the two labels carry one flux" );
	meq::InverseBandProblem problem;
	problem.psiInner = psiInner + alpha*( psiBoundary - psiInner );
	problem.psiOuter = psiInner + ( 1.0 - alpha )*( psiBoundary - psiInner );
	problem.flux = std::move( flux );
	problem.source = []( std::vector<double> const &, std::vector<double> const &,
	                     std::vector<double> const &radius, std::vector<double> const &,
	                     std::vector<double> &value, std::vector<double> &dFdR, std::vector<double> &dFdZ )
	{
		value.assign( radius.size(), 0.0 );
		dFdR.assign( radius.size(), 0.0 );
		dFdZ.assign( radius.size(), 0.0 );
	};
	problem.sourcePsiSlope = []( std::vector<double> const &, std::vector<double> const &,
	                             std::vector<double> const &radius, std::vector<double> const &,
	                             std::vector<double> &dFdPsi ) { dFdPsi.assign( radius.size(), 0.0 ); };
	problem.lowerEnd = meq::polygonEnd( ends.lowerRadius, ends.lowerZ );
	problem.upperEnd = meq::polygonEnd( ends.upperRadius, ends.upperZ );
	return problem;
}
