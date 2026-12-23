/*
 * MC-7's CONTENT ROWS IN THE SOLVER, ROUTE A (MANTA-EQUILIBRIUM-PLAN.md
 * section 8.5): the plasma's quadrature points, the volume's moments the
 * rows read (ContentSystem), and the rows as border rows of the one bordered
 * Newton. The unknowns -- each ion's N_s and omega on the face-knot basis --
 * are border unknowns; phi at every point is the source's quasineutrality
 * root (meq::ContentSource), a point evaluation differentiated by one
 * implicit step. The source half is MFEM-free (ContentSource.hpp).
 *
 * HOST ONLY, AND REFUSED UNDER A DEVICE: the content source is evaluated on
 * the host as the rotating source is, which has no device form (CE-6,
 * deferred under D5), and a session refuses a Device.
 */

#include "GradShafranov.hpp"
#include "Accuracy.hpp"
#include "ConductorField.hpp"

#include "PointLocator.hpp"
#include "Threading.hpp"

#include <Eigen/SVD> // PROBE

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio> // PROBE
#include <cstring>
#include <cstdint> // PROBE
#include <cstdlib> // PROBE
#include <sstream> // PROBE
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <time.h>
#include <omp.h> // PROBE

namespace meq
{
	namespace
	{
		/// The process's CPU seconds (CLOCK_PROCESS_CPUTIME_ID): a part's
		/// CPU over its wall is its busy cores, barrier spin counted.
		double processCpuSeconds()
		{
			timespec now = {};
			if ( clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now ) != 0 )
				return 0.0;
			return static_cast<double>( now.tv_sec ) + 1.0e-9*static_cast<double>( now.tv_nsec );
		}

		/// THE CHUNKS A THREADED SUM IS SPLIT INTO, fixed and not the thread
		/// count: each chunk sums its items in order and the chunks are
		/// summed in order after, so a content sum is the same bits at any
		/// OMP_NUM_THREADS.
		constexpr std::size_t contentReductionChunks = 64;

		/**
		 * out[ 0 .. width ) += Sum_i @a add( i, partial ) for i in [ 0, n ),
		 * threaded over contentReductionChunks fixed chunks of the items, each
		 * into its own partial, then reduced chunk by chunk in order: the same
		 * bits at any thread count. Serial under a Device, where host loops
		 * may not thread (meq::hostLoopsAreSafe()). The first exception any
		 * item throws is rethrown.
		 */
		template< class Add >
		void chunkedSum( std::size_t n, std::size_t width, double *out, Add const &add )
		{
			std::size_t const chunks = std::min( n, contentReductionChunks );
			if ( chunks == 0 || width == 0 )
				return;
			std::vector<double> partial( chunks*width, 0.0 );
			std::exception_ptr failure;
			MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long c = 0; c < static_cast<long>( chunks ); ++c )
			{
				try
				{
					std::size_t const chunk = static_cast<std::size_t>( c );
					double *const into = partial.data() + chunk*width;
					for ( std::size_t i = n*chunk/chunks; i < n*( chunk + 1 )/chunks; ++i )
						add( i, into );
				}
				catch ( ... )
				{
					MEQ_OMP( critical( meqContentChunkedSum ) )
					{
						if ( !failure )
							failure = std::current_exception();
					}
				}
			}
			if ( failure )
				std::rethrow_exception( failure );
			for ( std::size_t c = 0; c < chunks; ++c )
				for ( std::size_t w = 0; w < width; ++w )
					out[ w ] += partial[ c*width + w ];
		}

		/// Each element's run of @a points, [ begin, end ), in the points'
		/// order: momentPoints() lays them out element by element.
		template< class Point >
		std::vector<std::pair<std::size_t, std::size_t>> elementRuns( std::vector<Point> const &points )
		{
			std::vector<std::pair<std::size_t, std::size_t>> out;
			for ( std::size_t i = 0; i < points.size(); ++i )
				if ( i == 0 || points[ i ].element != points[ i - 1 ].element )
					out.emplace_back( i, i + 1 );
				else
					out.back().second = i + 1;
			return out;
		}

		/// The span's Psi-chain: Psi = ( psi - psi_bnd )/span.
		struct Labels
		{
			double axis = 1.0;
			double boundary = 0.0;
			double span() const { return axis - boundary; }
			double normalised( double psi ) const { return ( psi - boundary )/span(); }
		};

		Labels labelsOf( NormalisedSource const &source )
		{
			return Labels{ source.normalisation(), source.boundaryNormalisation() };
		}

		double const twoPi = 2.0*3.14159265358979323846;

		/// The band, Psi in [ 0, 1 ]: what the moments integrate over, the
		/// plasma the extension puts past the labels excluded (route A's
		/// rows are MaNTA's V' < n_s > on the band; SMOOTH-LABEL-EXTENSION-
		/// PLAN.md SL-3).
		bool inBand( double psiNormalised )
		{
			return psiNormalised >= 0.0 && psiNormalised <= 1.0;
		}

		/// One unknown profile's weights in the basis's entries at a point.
		struct EntryWeights
		{
			std::vector<std::size_t> index;
			std::vector<double> value, slope, curvature;
		};

		/*
		 * UNKNOWN PROFILE @a block's WEIGHTS AT @a x, whichever profile the
		 * unknowns are: @a shared, the basis's own (basisAt(), read once for
		 * every block), where the profile reads its table as it stands, and
		 * past a label it is extended past, the extension's derivatives in
		 * the entries into @a own (ContentBasis::basisThrough()). Returns
		 * the one to read.
		 */
		EntryWeights const &weightsOf( ContentSource const &content, ContentBasis const &basis, std::size_t block,
		                               double x, bool curvature, EntryWeights const &shared, EntryWeights &own )
		{
			if ( content.readsTableAt( block, x ) )
				return shared;
			basis.basisThrough( content.unknownProfile( block ), content.unknownTable( block ), x, own.index, own.value,
			                    own.slope, curvature ? &own.curvature : nullptr );
			return own;
		}

		/// Dense row-major LU with partial pivoting, in place; @a pivot the rows.
		void luFactor( std::vector<double> &a, std::size_t n, std::vector<std::size_t> &pivot, char const *what )
		{
			pivot.resize( n );
			for ( std::size_t i = 0; i < n; ++i )
				pivot[ i ] = i;
			for ( std::size_t k = 0; k < n; ++k )
			{
				std::size_t best = k;
				for ( std::size_t i = k + 1; i < n; ++i )
					if ( std::abs( a[ i*n + k ] ) > std::abs( a[ best*n + k ] ) )
						best = i;
				if ( a[ best*n + k ] == 0.0 )
					throw std::runtime_error( std::string( "meq::GradShafranovSolver: " ) + what + " is singular" );
				if ( best != k )
				{
					for ( std::size_t j = 0; j < n; ++j )
						std::swap( a[ k*n + j ], a[ best*n + j ] );
					std::swap( pivot[ k ], pivot[ best ] );
				}
				for ( std::size_t i = k + 1; i < n; ++i )
				{
					double const f = a[ i*n + k ]/a[ k*n + k ];
					a[ i*n + k ] = f;
					for ( std::size_t j = k + 1; j < n; ++j )
						a[ i*n + j ] -= f*a[ k*n + j ];
				}
			}
		}

		std::vector<double> luSolve( std::vector<double> const &lu, std::vector<std::size_t> const &pivot,
		                             std::vector<double> const &b )
		{
			std::size_t const n = pivot.size();
			std::vector<double> x( n );
			for ( std::size_t i = 0; i < n; ++i )
				x[ i ] = b[ pivot[ i ] ];
			for ( std::size_t i = 0; i < n; ++i )
				for ( std::size_t j = 0; j < i; ++j )
					x[ i ] -= lu[ i*n + j ]*x[ j ];
			for ( std::size_t i = n; i-- > 0; )
			{
				for ( std::size_t j = i + 1; j < n; ++j )
					x[ i ] -= lu[ i*n + j ]*x[ j ];
				x[ i ] /= lu[ i*n + i ];
			}
			return x;
		}

		double dot( mfem::Vector const &a, mfem::Vector const &b )
		{
			double total = 0.0;
			for ( int i = 0; i < a.Size(); ++i )
				total += static_cast<double>( a( i ) )*static_cast<double>( b( i ) );
			return total;
		}

		/// The pairs and the index chunk pointerTable() tiles by: eight vectors a
		/// side and 2048 entries each, 256 KB, are read once a chunk for 64
		/// sums rather than once a sum.
		constexpr std::size_t dotTile = 8;
		constexpr int dotChunk = 2048;
		/// addColumns()' chunk of the index: a column's chunk, 4 KB, stays in
		/// L1 while it is added to every target's.
		constexpr int addChunk = 512;

		/**
		 * @a a[ j ] . @a b[ c ] over the first @a n entries for every pair,
		 * into @a out[ j*b.size() + c ], threaded over tiles of pairs. Each sum
		 * runs over the index in order from zero as dot() runs it -- a tile
		 * only interleaves its sums chunk by chunk -- so every entry is dot()'s,
		 * bit for bit, at any thread count. Serial under a Device
		 * (meq::hostLoopsAreSafe()).
		 */
		template <typename A, typename B>
		void pointerTable( std::vector<A const *> const &a, std::vector<B const *> const &b, int n, double *out )
		{
			std::size_t const rows = a.size(), columns = b.size();
			if ( rows == 0 || columns == 0 )
				return;
			std::size_t const rowTiles = ( rows + dotTile - 1 )/dotTile;
			std::size_t const columnTiles = ( columns + dotTile - 1 )/dotTile;
			MEQ_OMP( parallel for schedule( dynamic, 1 ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long t = 0; t < static_cast<long>( rowTiles*columnTiles ); ++t )
			{
				std::size_t const j0 = ( static_cast<std::size_t>( t )/columnTiles )*dotTile;
				std::size_t const c0 = ( static_cast<std::size_t>( t )%columnTiles )*dotTile;
				std::size_t const j1 = std::min( rows, j0 + dotTile ), c1 = std::min( columns, c0 + dotTile );
				double total[ dotTile ][ dotTile ] = {};
				for ( int i0 = 0; i0 < n; i0 += dotChunk )
				{
					int const i1 = std::min( n, i0 + dotChunk );
					for ( std::size_t j = j0; j < j1; ++j )
						for ( std::size_t c = c0; c < c1; ++c )
						{
							double sum = total[ j - j0 ][ c - c0 ];
							A const *const x = a[ j ];
							B const *const y = b[ c ];
							for ( int i = i0; i < i1; ++i )
								sum += static_cast<double>( x[ i ] )*static_cast<double>( y[ i ] );
							total[ j - j0 ][ c - c0 ] = sum;
						}
				}
				for ( std::size_t j = j0; j < j1; ++j )
					for ( std::size_t c = c0; c < c1; ++c )
						out[ j*columns + c ] = total[ j - j0 ][ c - c0 ];
			}
		}

		/**
		 * The entries where any of @a rows is not zero, ascending: each chunk
		 * of the index its own list, threaded, joined in chunk order.
		 */
		std::vector<int> rowSupportOf( std::vector<mfem::Vector> const &rows )
		{
			if ( rows.empty() )
				return {};
			int const n = rows[ 0 ].Size();
			long const chunks = ( n + dotChunk - 1 )/dotChunk;
			std::vector<std::vector<int>> found( static_cast<std::size_t>( chunks ) );
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long chunk = 0; chunk < chunks; ++chunk )
			{
				int const i0 = static_cast<int>( chunk*dotChunk );
				int const i1 = std::min( n, i0 + dotChunk );
				std::vector<int> &here = found[ static_cast<std::size_t>( chunk ) ];
				for ( int i = i0; i < i1; ++i )
					for ( mfem::Vector const &row : rows )
						if ( row.GetData()[ i ] != mfem::real_t( 0 ) )
						{
							here.push_back( i );
							break;
						}
			}
			std::vector<int> support;
			for ( std::vector<int> const &here : found )
				support.insert( support.end(), here.begin(), here.end() );
			return support;
		}

		/**
		 * B . @a columns[ c ] for every row j, into @a out[ j*columns.size() +
		 * c ], on B's support (ContentStep::rowSupport): each column gathered
		 * there, threaded over the columns, then pointerTable() on the
		 * gathered ones.
		 *
		 * EXACT, AS meq::CompressedRows IS: a row's entry off the support is
		 * exactly zero, so the terms dropped added exactly 0.0 to the dense
		 * sum, and the terms kept are taken in the dense loop's ascending
		 * order. Every entry is dot()'s on the full rows bit for bit,
		 * but for the sign of a total that is exactly zero and a NaN or an
		 * infinity in a column off the support, which the dense sum would
		 * carry: a solve that has already failed.
		 *
		 * B is a few per cent of the state (the potential dofs of the
		 * elements the moments' points reach), and a Newton step contracts
		 * it size^2 + size x targets times (factorBorderedStep(),
		 * correctBordered()): on the full rows each would walk the state.
		 */
		void rowTable( std::vector<int> const &support, std::vector<double> const &values, std::size_t rows,
		               std::vector<mfem::Vector const *> const &columns, double *out )
		{
			std::size_t const m = support.size(), count = columns.size();
			if ( rows == 0 || count == 0 )
				return;
			if ( values.size() != rows*m )
				throw std::logic_error( "meq::GradShafranovSolver: the content rows' compressed values are not "
				                        "rows by support" );
			std::vector<double> gathered( count*m );
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long cl = 0; cl < static_cast<long>( count ); ++cl )
			{
				std::size_t const c = static_cast<std::size_t>( cl );
				mfem::real_t const *const from = columns[ c ]->GetData();
				double *const into = gathered.data() + c*m;
				for ( std::size_t i = 0; i < m; ++i )
					into[ i ] = static_cast<double>( from[ support[ i ] ] );
			}
			std::vector<double const *> pa( rows ), pb( count );
			for ( std::size_t j = 0; j < rows; ++j )
				pa[ j ] = values.data() + j*m;
			for ( std::size_t c = 0; c < count; ++c )
				pb[ c ] = gathered.data() + c*m;
			pointerTable( pa, pb, static_cast<int>( m ), out );
		}

		/// rowTable() against one vector.
		std::vector<double> rowDots( std::vector<int> const &support, std::vector<double> const &values,
		                             std::size_t rows, mfem::Vector const &z )
		{
			std::vector<double> out( rows );
			rowTable( support, values, rows, { &z }, out.data() );
			return out;
		}

		/**
		 * z_m( i ) += sign t_m[ c ] y_c( i ) for every target m, c in order at
		 * each i, a zero t_m[ c ] skipped, threaded over chunks of i: each
		 * entry takes its terms one at a time in the serial loop's order, so
		 * the bits are the serial loop's at any thread count.
		 *
		 * Within a chunk the columns are the outer loop and the targets the
		 * inner, each term a contiguous axpy: a chunk of y_c is read from
		 * memory once for every target, and the targets' chunks stay in
		 * cache across the columns. An entry's order is still c ascending.
		 */
		void addColumns( std::vector<mfem::Vector *> const &z, std::vector<mfem::Vector> const &y,
		                 std::vector<std::vector<double> const *> const &t, bool subtract )
		{
			if ( z.empty() )
				return;
			int const n = z[ 0 ]->Size();
			std::size_t const targets = z.size();
			std::size_t columns = 0;
			for ( std::vector<double> const *one : t )
				columns = std::max( columns, one->size() );
			std::vector<mfem::real_t *> into( targets );
			// The factors column major, a skipped term a zero.
			std::vector<double> factors( columns*targets, 0.0 );
			for ( std::size_t m = 0; m < targets; ++m )
			{
				into[ m ] = z[ m ]->GetData();
				for ( std::size_t c = 0; c < t[ m ]->size(); ++c )
					factors[ c*targets + m ] = ( *t[ m ] )[ c ];
			}
			long const chunks = ( n + addChunk - 1 )/addChunk;
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long chunk = 0; chunk < chunks; ++chunk )
			{
				int const i0 = static_cast<int>( chunk*addChunk );
				int const i1 = std::min( n, i0 + addChunk );
				for ( std::size_t c = 0; c < columns; ++c )
				{
					mfem::real_t const *const column = y[ c ].GetData();
					for ( std::size_t m = 0; m < targets; ++m )
					{
						double const factor = factors[ c*targets + m ];
						if ( factor == 0.0 )
							continue;
						mfem::real_t *const out = into[ m ];
						if ( subtract )
							for ( int i = i0; i < i1; ++i )
								out[ i ] -= static_cast<mfem::real_t>( factor*column[ i ] );
						else
							for ( int i = i0; i < i1; ++i )
								out[ i ] += static_cast<mfem::real_t>( factor*column[ i ] );
					}
				}
			}
		}
	}

	void GradShafranovSolver::setContentSystem( std::shared_ptr<ContentSystem const> system )
	{
		contentSystemValue = std::move( system );
		contentEntries.clear();
		lastContentStep.reset();
	}

	void GradShafranovSolver::setContentUnknowns( std::vector<double> unknowns )
	{
		contentEntries = std::move( unknowns );
	}

	ContentSource *GradShafranovSolver::contentSource() const
	{
		if ( !contentSystemValue )
			return nullptr;
		auto *const content = dynamic_cast<ContentSource *>( normalisedSource );
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver: a content system is set and the source is not a "
			                        "meq::ContentSource, the one source whose unknowns its rows hold" );
		if ( content->species().size() != contentSystemValue->speciesCount()
		     || content->electron() != contentSystemValue->electron() )
			throw std::logic_error( "meq::GradShafranovSolver: the content system's species are not the source's" );
		return content;
	}

	void GradShafranovSolver::requireContentRows( char const *caller ) const
	{
		std::string const name = std::string( "meq::GradShafranovSolver::" ) + caller;
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			throw std::logic_error( name + ": content rows are host work and refused under a Device: the content "
			                        "source, as the rotating one, has no device form (MANTA-EQUILIBRIUM-PLAN.md "
			                        "section 8.5.7)" );
		if ( anisotropyValue != nullptr )
			throw std::logic_error( name + ": content rows beside an anisotropy, whose law reads the same "
			                        "species and is not carried by the rows' chain" );
	}

	namespace
	{
		/// A triangle in an element's reference coordinates, and how many
		/// times it has been split.
		struct RulePart
		{
			double a[ 2 ], b[ 2 ], c[ 2 ];
			int depth;
			int extra = 0; // PROBE
			/**
			 * THE CORNERS' MOTION, where they follow the state (a strip's,
			 * placed on the corners' linear interpolant of Psi, and every
			 * part cut from one): d( corner i, coordinate r )/d( parameter
			 * p ) at [ ( 2 i + r )*P + p ], the parameters the element's
			 * dofs and then psi_ax and psi_bnd. Empty: the corners are
			 * fixed in the element.
			 */
			std::vector<double> dCorner;
		};

		/// The cross product u x v of two plane vectors.
		double cross( double ux, double uy, double vx, double vy )
		{
			return ux*vy - uy*vx;
		}

		/**
		 * @a child's corners' motion from @a parent's, each child corner a
		 * fixed affine combination of the parent's (a split's or a bisection's
		 * midpoints): its barycentric coordinates in the parent carry the
		 * parent corners' motion over.
		 */
		void inheritMotion( RulePart const &parent, RulePart &child, std::size_t params )
		{
			child.dCorner.clear();
			if ( parent.dCorner.empty() )
				return;
			child.dCorner.assign( 6*params, 0.0 );
			double const ux = parent.b[ 0 ] - parent.a[ 0 ], uy = parent.b[ 1 ] - parent.a[ 1 ];
			double const vx = parent.c[ 0 ] - parent.a[ 0 ], vy = parent.c[ 1 ] - parent.a[ 1 ];
			double const determinant = cross( ux, uy, vx, vy );
			double const *corner[ 3 ] = { child.a, child.b, child.c };
			for ( int i = 0; i < 3; ++i )
			{
				double const dx = corner[ i ][ 0 ] - parent.a[ 0 ], dy = corner[ i ][ 1 ] - parent.a[ 1 ];
				double const xi = cross( dx, dy, vx, vy )/determinant, eta = cross( ux, uy, dx, dy )/determinant;
				double const lambda[ 3 ] = { 1.0 - xi - eta, xi, eta };
				for ( int r = 0; r < 2; ++r )
					for ( std::size_t p = 0; p < params; ++p )
					{
						double d = 0.0;
						for ( int k = 0; k < 3; ++k )
							d += lambda[ k ]*parent.dCorner[ static_cast<std::size_t>( 2*k + r )*params + p ];
						child.dCorner[ static_cast<std::size_t>( 2*i + r )*params + p ] = d;
					}
			}
		}

		/// The reference triangle's @a base mapped onto the triangle @a a,
		/// @a b, @a c, appended to @a out.
		void mappedRule( mfem::IntegrationRule const &base, double const *a, double const *b, double const *c,
		                 std::vector<mfem::IntegrationPoint> &out )
		{
			double const ux = b[ 0 ] - a[ 0 ], uy = b[ 1 ] - a[ 1 ];
			double const vx = c[ 0 ] - a[ 0 ], vy = c[ 1 ] - a[ 1 ];
			double const area = std::abs( ux*vy - uy*vx );
			for ( int i = 0; i < base.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = base.IntPoint( i );
				mfem::IntegrationPoint at;
				at.Set2( a[ 0 ] + ip.x*ux + ip.y*vx, a[ 1 ] + ip.x*uy + ip.y*vy );
				at.weight = ip.weight*area;
				out.push_back( at );
			}
		}

		/// @a part's four equal children.
		void split( RulePart const &part, std::vector<RulePart> &out )
		{
			int const d = part.depth + 1;
			double const ab[ 2 ] = { 0.5*( part.a[ 0 ] + part.b[ 0 ] ), 0.5*( part.a[ 1 ] + part.b[ 1 ] ) };
			double const bc[ 2 ] = { 0.5*( part.b[ 0 ] + part.c[ 0 ] ), 0.5*( part.b[ 1 ] + part.c[ 1 ] ) };
			double const ca[ 2 ] = { 0.5*( part.c[ 0 ] + part.a[ 0 ] ), 0.5*( part.c[ 1 ] + part.a[ 1 ] ) };
			out.push_back( { { part.a[ 0 ], part.a[ 1 ] }, { ab[ 0 ], ab[ 1 ] }, { ca[ 0 ], ca[ 1 ] }, d, part.extra, {} } );
			out.push_back( { { ab[ 0 ], ab[ 1 ] }, { part.b[ 0 ], part.b[ 1 ] }, { bc[ 0 ], bc[ 1 ] }, d, part.extra, {} } );
			out.push_back( { { ca[ 0 ], ca[ 1 ] }, { bc[ 0 ], bc[ 1 ] }, { part.c[ 0 ], part.c[ 1 ] }, d, part.extra, {} } );
			out.push_back( { { bc[ 0 ], bc[ 1 ] }, { ca[ 0 ], ca[ 1 ] }, { ab[ 0 ], ab[ 1 ] }, d, part.extra, {} } );
		}
	}


	GradShafranovSolver::MomentRule GradShafranovSolver::derivedMomentRule( double target )
	{
		MomentRule rule;
		rule.order = contentMomentOrderFor( target );
		rule.interfaceOrder = contentMomentInterfaceOrderFor( target );
		rule.bisect = true;
		rule.strips = 1;
		return rule;
	}

	/*
	 * THE RULE THE RUN ASKS where none is given: [accuracy] Target's
	 * (derivedMomentRule()), with [discretisation]'s choices in place.
	 */
	GradShafranovSolver::MomentRule GradShafranovSolver::shippedMomentRule() const
	{
		// The rule [accuracy] Target asks (contentMomentOrderFor(),
		// contentMomentInterfaceOrderFor()): strips between the knots, each
		// knot on a curved interface, unless one is given.
		double const target = cutPlasmaEdgeChoice.accuracyTarget.value_or( defaultAccuracyTarget );
		MomentRule choice = derivedMomentRule( target );
		if ( contentMomentOrderChoice )
			choice.order = *contentMomentOrderChoice;
		// The floor and the raised intervals where a selection is held
		// (MomentOrderSelection).
		if ( momentOrderSelectionHolds() )
		{
			choice.order = momentOrderSelectionValue->floor;
			choice.intervalOrders = momentOrderSelectionValue->orders;
		}
		if ( contentMomentInterfaceChoice )
			choice.interfaceOrder = *contentMomentInterfaceChoice;
		if ( contentMomentQuadtreeChoice )
		{
			choice.bisect = false;
			choice.strips = 0;
		}
		// PROBE: MEQ_PROBE_DEFAULT_RULE, the probe's syntax, replaces the
		// shipped rule where none is given.
		if ( char const *given = std::getenv( "MEQ_PROBE_DEFAULT_RULE" ); given ) // PROBE
		{
			int cutFlag = 1, jumpFlag = 0, bisectFlag = 0, stripFlag = 0, exactFlag = 0;
			std::sscanf( given, "%d:%d:%d:%d:%d:%d:%lf:%d:%d:%d", &choice.order, &choice.knotsPerPart, &cutFlag,
			             &choice.cutDepth, &jumpFlag, &choice.interfaceOrder, &choice.interfaceTolerance, &bisectFlag,
			             &stripFlag, &exactFlag );
			choice.strips = stripFlag;
			(void)exactFlag;   // psi_c is the filaments' own at every point
			choice.cut = cutFlag != 0;
			choice.jumps = jumpFlag != 0;
			choice.bisect = bisectFlag != 0;
		}
		return choice;
	}

	std::pair<int, int> GradShafranovSolver::momentOrderRange() const
	{
		double const target = cutPlasmaEdgeChoice.accuracyTarget.value_or( defaultAccuracyTarget );
		int const top = contentMomentOrderChoice.value_or( contentMomentOrderFor( target ) );
		return { std::min( contentMomentFloor, top ), top };
	}

	bool GradShafranovSolver::momentOrderSelectionHolds() const
	{
		return momentOrderSelectionValue && contentSystemValue
		       && momentOrderSelectionValue->bandKnots == contentSystemValue->basis().knots();
	}

	void GradShafranovSolver::adoptMomentOrderSelection( std::shared_ptr<void const> selection )
	{
		auto held = std::static_pointer_cast<MomentOrderSelection const>( selection );
		if ( held && held->meshDigest != meshDigest() )
			held.reset();
		momentOrderSelectionValue = std::move( held );
	}

	/*
	 * THE MOMENTS' ORDER, CHOSEN PER KNOT INTERVAL (MomentOrderSelection).
	 *
	 * Three builds at @a state without the motion -- every interval at the
	 * floor, at the top and at the reference, top + 2 -- give each interval's
	 * moments at each order: its parts' points summed alone (the points carry
	 * their part's interval, PlasmaPoint::interval, and a part's points are
	 * the same parts at every order). The reference's moments less the
	 * floor's or the top's, as rows (ContentSystem::evaluate(), at the
	 * unknowns held), through the rows' Jacobian in the unknowns, are what
	 * that interval's quadrature moves N_s and omega by at every knot.
	 *
	 * THE MEASURE: what the profile delivered moves by at each knot, |dv| +
	 * 4/27 h |ds| -- the value function's largest value is 1 and the slope
	 * function's 4/27 of its wider interval h -- over the block's largest
	 * knot value. The end slopes move most, since q vanishes at the labels
	 * (on GF1 at order 3, omega's slope at the inner label by 0.1 of the
	 * block's scale per unit psi_N, its values by 7e-5), and the measure
	 * reads them as the profile does. An interval's moves are summed over
	 * the intervals in absolute value, knot by knot, so that no two
	 * intervals' errors cancel at the state they were measured at and need
	 * not cancel at the next; the estimate is the largest such sum. The
	 * linearisation is the rows' at fixed psi: on GF1 its moves correlate
	 * with a solve's at 0.98. Intervals are
	 * raised, the greatest gain first, while the estimate is above
	 * contentMomentShare x [accuracy] Target, the share the derived rule
	 * gives the moments' quadrature.
	 *
	 * Parallel width: the builds and the sums are momentPoints()' and
	 * contentMomentsOn()', threaded over elements and points; the rest is
	 * intervals x blocks x knots, serial and small.
	 */
	void GradShafranovSolver::selectMomentOrders( mfem::Vector const &state )
	{
		if ( contentSource() == nullptr || !contentSystemValue )
			return;
		auto const [ floor, top ] = momentOrderRange();
		if ( floor >= top )
			return;
		auto const started = std::chrono::steady_clock::now();
		ContentSystem const &system = *contentSystemValue;
		auto selection = std::make_shared<MomentOrderSelection>();
		selection->floor = floor;
		selection->top = top;
		selection->reference = std::min( contentMomentRuleCap, top + 2 );
		selection->bandKnots = system.basis().knots();
		selection->meshDigest = meshDigest();
		double const target = cutPlasmaEdgeChoice.accuracyTarget.value_or( defaultAccuracyTarget );
		selection->budget = contentMomentShare*target;
		std::size_t const intervals = selection->bandKnots.size() >= 2 ? selection->bandKnots.size() - 1 : 1;

		// Each interval's moments at an order, whole and cut parts apart.
		struct ByInterval
		{
			std::vector<std::vector<double>> whole, cut;
		};
		MomentRule rule = shippedMomentRule();
		rule.intervalOrders.clear();
		auto measure = [ & ]( int order )
		{
			rule.order = order;
			std::vector<PlasmaPoint> points;
			momentPoints( state, points, nullptr, &rule );
			std::vector<std::vector<PlasmaPoint>> groups( 2*intervals );
			for ( PlasmaPoint const &point : points )
			{
				std::size_t const j = std::min<std::size_t>( static_cast<std::size_t>( std::max( 0, point.interval ) ),
				                                             intervals - 1 );
				groups[ 2*j + ( point.cutPart ? 1 : 0 ) ].push_back( point );
			}
			points.clear();
			points.shrink_to_fit();
			ByInterval out;
			out.whole.resize( intervals );
			out.cut.resize( intervals );
			for ( std::size_t j = 0; j < intervals; ++j )
			{
				out.whole[ j ] = contentMomentsOn( groups[ 2*j ], false );
				out.cut[ j ] = contentMomentsOn( groups[ 2*j + 1 ], false );
			}
			return out;
		};
		ByInterval const atFloor = measure( floor ), atTop = measure( top ), atReference = measure( selection->reference );

		// The rows at the unknowns held, and their Jacobian in the unknowns.
		std::vector<double> total( atReference.whole[ 0 ].size(), 0.0 );
		for ( std::size_t j = 0; j < intervals; ++j )
			for ( std::size_t m = 0; m < total.size(); ++m )
				total[ m ] += atReference.whole[ j ][ m ] + atReference.cut[ j ][ m ];
		ContentSystem::Evaluation reference;
		system.evaluate( total, contentEntries, reference, false );
		std::vector<double> jacobian = contentRowJacobian( state );
		std::size_t const k = system.size(), blockSize = system.blockSize();
		std::vector<std::size_t> pivot;
		luFactor( jacobian, k, pivot, "the content rows' Jacobian in their unknowns (selectMomentOrders())" );
		// Each block's largest knot value and slope.
		std::vector<double> scale( system.blocks(), 0.0 ), slopeScale( system.blocks(), 0.0 );
		for ( std::size_t b = 0; b < system.blocks(); ++b )
		{
			for ( std::size_t i = 0; i < blockSize; i += 2 )
			{
				scale[ b ] = std::max( scale[ b ], std::abs( contentEntries[ b*blockSize + i ] ) );
				slopeScale[ b ] = std::max( slopeScale[ b ], std::abs( contentEntries[ b*blockSize + i + 1 ] ) );
			}
			if ( scale[ b ] == 0.0 )
				scale[ b ] = 1.0;
			if ( slopeScale[ b ] == 0.0 )
				slopeScale[ b ] = 1.0;
		}
		// What moving the reference's moments by @a delta moves the unknowns
		// by, each relative to its block's scale, in absolute value.
		// Each knot's reach in the profile -- its slope function's largest
		// value is 4/27 of its wider interval's width -- and in the gradient,
		// its value function's largest slope 3/2 over its narrower one.
		std::vector<double> const &band = selection->bandKnots;
		std::size_t const knots = blockSize/2;
		std::vector<double> reach( knots, 0.0 ), steep( knots, 0.0 );
		for ( std::size_t i = 0; i < knots && band.size() == knots; ++i )
		{
			double const left = i > 0 ? band[ i ] - band[ i - 1 ] : 0.0;
			double const right = i + 1 < knots ? band[ i + 1 ] - band[ i ] : 0.0;
			reach[ i ] = 4.0/27.0*std::max( left, right );
			double const narrower = i == 0 ? right : i + 1 == knots ? left : std::min( left, right );
			steep[ i ] = narrower > 0.0 ? 1.5/narrower : 0.0;
		}
		// What moving the reference's moments by @a delta moves each block's
		// profile by at each knot, |dv| + reach |ds| over the block's largest
		// value, and its gradient, |ds| + steep |dv| over its largest slope:
		// blocks x knots x the two.
		auto moves = [ & ]( std::vector<double> const &delta )
		{
			std::vector<double> moved( total );
			for ( std::size_t m = 0; m < moved.size(); ++m )
				moved[ m ] += delta[ m ];
			ContentSystem::Evaluation e;
			system.evaluate( moved, contentEntries, e, false );
			std::vector<double> dRows( k );
			for ( std::size_t r = 0; r < k; ++r )
				dRows[ r ] = e.residual[ r ] - reference.residual[ r ];
			std::vector<double> const du = luSolve( jacobian, pivot, dRows );
			std::vector<double> profile( 2*system.blocks()*knots );
			for ( std::size_t b = 0; b < system.blocks(); ++b )
				for ( std::size_t i = 0; i < knots; ++i )
				{
					double const dv = std::abs( du[ b*blockSize + 2*i ] ), ds = std::abs( du[ b*blockSize + 2*i + 1 ] );
					profile[ 2*( b*knots + i ) ] = ( dv + reach[ i ]*ds )/scale[ b ];
					profile[ 2*( b*knots + i ) + 1 ] = ( ds + steep[ i ]*dv )/slopeScale[ b ];
				}
			return profile;
		};
		auto difference = []( std::vector<double> const &a, std::vector<double> const &b )
		{
			std::vector<double> d( a.size() );
			for ( std::size_t m = 0; m < a.size(); ++m )
				d[ m ] = a[ m ] - b[ m ];
			return d;
		};
		auto largest = []( std::vector<double> const &v )
		{
			return v.empty() ? 0.0 : *std::max_element( v.begin(), v.end() );
		};
		std::vector<std::vector<double>> floorMoves( intervals ), topMoves( intervals );
		selection->atFloor.assign( intervals, 0.0 );
		selection->atTop.assign( intervals, 0.0 );
		selection->wholeAtFloor.assign( intervals, 0.0 );
		selection->cutAtFloor.assign( intervals, 0.0 );
		for ( std::size_t j = 0; j < intervals; ++j )
		{
			std::vector<double> const wholeDelta = difference( atFloor.whole[ j ], atReference.whole[ j ] );
			std::vector<double> const cutDelta = difference( atFloor.cut[ j ], atReference.cut[ j ] );
			std::vector<double> bothDelta( wholeDelta );
			for ( std::size_t m = 0; m < bothDelta.size(); ++m )
				bothDelta[ m ] += cutDelta[ m ];
			std::vector<double> topDelta = difference( atTop.whole[ j ], atReference.whole[ j ] );
			std::vector<double> const topCut = difference( atTop.cut[ j ], atReference.cut[ j ] );
			for ( std::size_t m = 0; m < topDelta.size(); ++m )
				topDelta[ m ] += topCut[ m ];
			floorMoves[ j ] = moves( bothDelta );
			topMoves[ j ] = moves( topDelta );
			selection->atFloor[ j ] = largest( floorMoves[ j ] );
			selection->atTop[ j ] = largest( topMoves[ j ] );
			selection->wholeAtFloor[ j ] = largest( moves( wholeDelta ) );
			selection->cutAtFloor[ j ] = largest( moves( cutDelta ) );
		}
		// Raise, the greatest gain first, while the estimate is above the budget.
		selection->orders.assign( intervals, floor );
		auto estimate = [ & ]()
		{
			std::vector<double> sum( 2*system.blocks()*knots, 0.0 );
			for ( std::size_t j = 0; j < intervals; ++j )
			{
				std::vector<double> const &m = selection->orders[ j ] == top ? topMoves[ j ] : floorMoves[ j ];
				for ( std::size_t r = 0; r < sum.size(); ++r )
					sum[ r ] += m[ r ];
			}
			return largest( sum );
		};
		selection->estimateAtFloor = estimate();
		double now = selection->estimateAtFloor;
		while ( now > selection->budget )
		{
			std::size_t best = intervals;
			double gain = 0.0;
			for ( std::size_t j = 0; j < intervals; ++j )
				if ( selection->orders[ j ] == floor && selection->atFloor[ j ] - selection->atTop[ j ] > gain )
				{
					gain = selection->atFloor[ j ] - selection->atTop[ j ];
					best = j;
				}
			if ( best == intervals )
				break;
			selection->orders[ best ] = top;
			now = estimate();
		}
		selection->estimateSelected = now;
		selection->seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
		momentOrderSelectionValue = std::move( selection );
	}

	/*
	 * THE MOMENTS' POINTS: every plasma element, the labels' cut elements
	 * included, each point gated by the support as the fixed rule gates.
	 * q f_m vanishes to second order at both labels, so the gated integrand
	 * and its psi-derivative vanish where the gate closes.
	 *
	 * THE RULE FOLLOWS THE FIT'S KNOTS (MEASUREMENTS.md M-635). On each of
	 * the fit's intervals q f_m is a polynomial in Psi, and e^A smooth (the
	 * tables' knots are among the fit's), but across a knot only C^1, whose
	 * second-derivative jump a Gauss rule laid across it reads to the third
	 * power of the part's width and not to its order: the shipped mirror's
	 * coarse elements, read whole, miss the moments by 1e-2. And the label
	 * lines' contents are the fit's end values, read through q ~ Psi^2, so
	 * a misplaced knot costs them far more than the lines inside. So each
	 * element (a quadrilateral as its two triangles) is cut until each part's
	 * Psi range -- read on the part's lattice of one degree above Psi_h's,
	 * its corners among it -- holds at most one knot of the fit (the labels
	 * among them). By default (derivedMomentRule(), MEASUREMENTS.md M-664)
	 * it is cut in STRIPS, by lines of its corners' linear interpolant of
	 * Psi placed midway between consecutive knots, so that the parts follow
	 * the level lines across the element, about one an ( element, knot ),
	 * and a strip still holding two is halved through the midpoint of its
	 * edge with the greatest change in Psi; a given MomentRule may instead
	 * split four ways (the quadtree) or bisect alone. Then:
	 *   - a part with no knot takes the moments' base rule whole, of order
	 *     contentMomentOrderFor( [accuracy] Target );
	 *   - a part with one takes meq::CutRule's inside and outside rules on
	 *     Psi_h's polynomial less that knot, which tile the part and read
	 *     each side's smooth piece at the base rule's order. The interface
	 *     element is of order contentMomentInterfaceOrderFor( Target ), 2 at
	 *     least: the chord, m = 1, misses by 1.6e-5 at any base order, which
	 *     is what the strips of CLAUDE_DECLINED.md's entry failed on.
	 * A part wholly outside the band is dropped. On a mesh fine against the
	 * knots no element is cut. The cutting stops by itself where the knots
	 * part, and is bounded at the depth that halves the band's width to the
	 * fit's narrowest interval, plus two (twice that when bisecting); a part
	 * there with two knots takes the base rule.
	 *
	 * THE CUT PARTS MOVE WITH THE STATE. A cut part's chord, and so its
	 * points and weights, follow Psi_h's polynomial on the part and the
	 * knot's flux, and the discrete moments with them: the rule's error
	 * across the knot, which is not zero, moves as the chord does. With
	 * @a motion the parts are built with meq::CutQuadrature's motion
	 * records, and each point's share, d( w I )/dc_k = dw/dc_k I + w
	 * grad I . dX/dc_k (the source's SourceIntegrator::ruleMotionTotals()
	 * for one part), is carried to the state through c = B^-1 ( S psi_h -
	 * psi_knot ), S the part's lattice's shape values, and to the labels
	 * through psi_knot = psi_bnd + knot ( psi_ax - psi_bnd ). The rule is
	 * built in double in either precision, so that the motion is the
	 * points' own.
	 *
	 * Threaded over elements, each element's points in order, laid out in
	 * element order; the motion's state entries are the element's own dofs
	 * of the discontinuous potential space, and its label parts are summed
	 * in element order.
	 */
	void GradShafranovSolver::momentPoints( mfem::Vector const &state, std::vector<PlasmaPoint> &out,
	                                        MomentMotion *motion, MomentRule const *rule, bool wholeSupport ) const
	{
		// Every call builds (MomentReuse serves above this), clocked by
		// whether it carries the motion; on every exit, a throw's included.
		struct BuildClock
		{
			ContentState &state;
			std::vector<PlasmaPoint> const &laid;
			bool moving;
			std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();
			double startedCpu = processCpuSeconds();
			~BuildClock()
			{
				double const wall = std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
				double const cpu = processCpuSeconds() - startedCpu;
				if ( moving )
				{
					++state.motionBuilds;
					state.motionBuildPoints += static_cast<long>( laid.size() );
					state.motionBuildSeconds += wall;
					state.motionBuildCpuSeconds += cpu;
				}
				else
				{
					++state.pointBuilds;
					state.pointBuildPoints += static_cast<long>( laid.size() );
					state.pointBuildSeconds += wall;
					state.pointBuildCpuSeconds += cpu;
				}
			}
		} const buildClock{ contentStateValue, out, motion != nullptr };
		// The rule given, or the one the run asks (shippedMomentRule()).
		double const target = cutPlasmaEdgeChoice.accuracyTarget.value_or( defaultAccuracyTarget );
		MomentRule choice = rule ? *rule : shippedMomentRule();
		// The element-and-crossing form lays every term inside the band, so
		// it has no points past a label: the whole support is read without it.
		if ( wholeSupport )
			choice.jumps = false;
		countedHostRead( state, __LINE__ );
		ContentSource *const content = contentSource();
		Labels const labels = labelsOf( *content );
		ContentSystem const &system = *contentSystemValue;
		double const keepLow = wholeSupport ? std::min( 0.0, content->plasmaSupportLower() ) : 0.0;
		double const keepHigh = wholeSupport ? std::max( 1.0, content->plasmaSupportUpper() ) : 1.0;
		// The fit's knots in Psi = 1 - psi_N, increasing.
		std::vector<double> knots( system.fitBasis().knots().rbegin(), system.fitBasis().knots().rend() );
		for ( double &knot : knots )
			knot = 1.0 - knot;
		// The band's knot intervals in psi_N, 0 the inner label's: a part is
		// counted in the one holding its least psi_N, 1 - its greatest Psi
		// (MomentRule::intervalOrders).
		std::vector<double> const &band = system.basis().knots();
		std::size_t const intervals = band.size() >= 2 ? band.size() - 1 : 1;
		auto intervalOf = [ & ]( double highestPsi )
		{
			if ( band.size() < 3 )
				return 0;
			return static_cast<int>( std::upper_bound( band.begin() + 1, band.end() - 1, 1.0 - highestPsi )
			                         - ( band.begin() + 1 ) );
		};
		double narrowest = 1.0;
		for ( std::size_t i = 1; i < knots.size(); ++i )
			narrowest = std::min( narrowest, knots[ i ] - knots[ i - 1 ] );
		int const deepest = ( choice.bisect ? 2 : 1 )*( static_cast<int>( std::ceil( std::log2( 1.0/narrowest ) ) ) + 2 );
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		int const degree = potentialFes->GetMaxElementOrder();
		// The base rule's order on a part, the rule's or the target's.
		int const baseOrder = choice.order > 0 ? choice.order : contentMomentOrderFor( target );
		// Each interval's order, the base order at least (MomentRule::intervalOrders).
		std::vector<int> intervalOrder( intervals, baseOrder );
		for ( std::size_t j = 0; j < intervals && j < choice.intervalOrders.size(); ++j )
			intervalOrder[ j ] = std::min( contentMomentRuleCap, std::max( baseOrder, choice.intervalOrders[ j ] ) );
		int const raisedOrder = *std::max_element( intervalOrder.begin(), intervalOrder.end() );
		contentStateValue.momentOrder = baseOrder;
		contentStateValue.momentRaisedOrder = raisedOrder;
		// The cut parts' rule on a level set of Psi_h's degree on a triangle
		// of the element (k, or 2k on a quadrilateral's half): an order-m
		// interface (zero in a given rule: the chord), R5 off unless a
		// tolerance is given, its pieces at the base rule's order,
		// meq::cutGaussPoints( order, m ) a direction; the guards' other
		// tolerances and the depth are CutRuleOptions::defaults()'.
		auto cutRuleFor = [ & ]( int levelDegree, int order )
		{
			CutRuleOptions<double> options = CutRuleOptions<double>::defaults();
			int const m = choice.interfaceOrder > 0 ? std::max( 1, std::min( choice.interfaceOrder, 16 ) ) : 1;
			options.interfaceOrder = m;
			options.gaussPoints = cutGaussPoints( order, m );
			options.interfaceTolerance = choice.interfaceTolerance > 0.0
			                             ? choice.interfaceTolerance : std::numeric_limits<double>::infinity();
			return CutRule<double>( levelDegree, options );
		};
		// One cut rule an order the intervals use: the lattice and its
		// Bernstein map are the degree's, so the base order's inverse below
		// serves them all.
		bool const squares = mesh.HasGeometry( mfem::Geometry::SQUARE );
		std::vector<std::unique_ptr<CutRule<double> const>> triangleCuts( contentMomentRuleCap + 1 ),
			squareCuts( contentMomentRuleCap + 1 );
		std::vector<int> ordersUsed( intervalOrder );
		ordersUsed.push_back( baseOrder );
		std::sort( ordersUsed.begin(), ordersUsed.end() );
		ordersUsed.erase( std::unique( ordersUsed.begin(), ordersUsed.end() ), ordersUsed.end() );
		for ( int order : ordersUsed )
		{
			triangleCuts[ static_cast<std::size_t>( order ) ] =
				std::make_unique<CutRule<double> const>( cutRuleFor( degree, order ) );
			if ( squares )
				squareCuts[ static_cast<std::size_t>( order ) ] =
					std::make_unique<CutRule<double> const>( cutRuleFor( 2*degree, order ) );
		}
		CutRule<double> const &triangleCut = *triangleCuts[ static_cast<std::size_t>( baseOrder ) ];
		CutRule<double> const *const squareCut = squares ? squareCuts[ static_cast<std::size_t>( baseOrder ) ].get()
		                                                 : nullptr;
		// B^-1, lattice values to Bernstein coefficients, as a matrix: the
		// motion's chain to the lattice values is its transpose.
		auto inverseOf = [ & ]( CutRule<double> const &cut )
		{
			std::size_t const count = static_cast<std::size_t>( cut.coefficientCount() );
			std::vector<double> inverse( count*count ), unit( count, 0.0 ), column( count );
			for ( std::size_t q = 0; q < count; ++q )
			{
				unit[ q ] = 1.0;
				cut.bernsteinFromLattice( unit.data(), column.data() );
				unit[ q ] = 0.0;
				for ( std::size_t k = 0; k < count; ++k )
					inverse[ k*count + q ] = column[ k ];
			}
			return inverse;
		};
		std::vector<double> const triangleInverse = motion ? inverseOf( triangleCut ) : std::vector<double>{};
		std::vector<double> const squareInverse = motion && squareCut ? inverseOf( *squareCut ) : std::vector<double>{};
		std::size_t const moments = contentSystemValue->moments();
		// Each element's label parts: ( moment, d/d psi_ax, d/d psi_bnd ).
		struct LabelPart
		{
			std::size_t moment;
			double axis, boundary;
		};
		std::vector<std::vector<LabelPart>> labelParts( motion ? static_cast<std::size_t>( elementTotal ) : 0 );
		std::vector<std::vector<PlasmaPoint>> perElement( static_cast<std::size_t>( elementTotal ) );
		// Each element's points laid above the base order.
		std::vector<long> raisedPointCount( static_cast<std::size_t>( elementTotal ), 0 );
		std::exception_ptr failure;
		++momentPointBuildCount;
		// PSI_C HELD FOR THE SESSION (conductorPointCacheStats()): cleared
		// where the conductors or their digest moved, or the mesh did.
		// PROBE: MEQ_PROBE_NO_PSIC_CACHE evaluates every point (today's path).
		bool const holdConductor = conductorFieldSet && !std::getenv( "MEQ_PROBE_NO_PSIC_CACHE" );
		if ( holdConductor )
		{
			std::uint64_t const digest = conductorFieldSet->digest();
			if ( conductorPointField != conductorFieldSet || conductorPointDigest != digest
			     || conductorPointCache.size() != static_cast<std::size_t>( elementTotal ) )
			{
				conductorPointCache.assign( static_cast<std::size_t>( elementTotal ), {} );
				conductorPointField = conductorFieldSet;
				conductorPointDigest = digest;
				++conductorPointStats.clears;
			}
		}
		std::vector<std::array<long, 2>> conductorCounts( holdConductor ? static_cast<std::size_t>( elementTotal )
		                                                                : 0 );
		// PROBE: each element's crossings at depth 0, its whole and cut parts,
		// their points, and its deepest part (MEQ_PROBE_PARTS).
		// THE COIL FIELD'S GRADIENT, CLOCKED: the motion reads it at every
		// moving point, uncached where psi_c is held, so its thread-seconds
		// and calls are kept per element and summed in element order below.
		std::vector<std::array<double, 2>> gradientCost( conductorFieldSet ? static_cast<std::size_t>( elementTotal )
		                                                                   : 0 );
		auto conductorGradient = [ & ]( int element, double radius, double z, double &gR, double &gZ )
		{
			auto const started = std::chrono::steady_clock::now();
			conductorFieldSet->gradPsi( radius, z, gR, gZ );
			std::array<double, 2> &cost = gradientCost[ static_cast<std::size_t>( element ) ];
			cost[ 0 ] += std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
			cost[ 1 ] += 1.0;
		};
		bool const probeParts = std::getenv( "MEQ_PROBE_PARTS" ) != nullptr; // PROBE
		std::vector<std::array<long, 6>> partStats( probeParts ? static_cast<std::size_t>( elementTotal ) : 0 ); // PROBE
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				if ( !elementInPlasma( e ) )
					continue;
				std::vector<PlasmaPoint> &points = perElement[ static_cast<std::size_t>( e ) ];
				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				bool const triangle = el.GetGeomType() == mfem::Geometry::TRIANGLE;
				if ( !triangle && el.GetGeomType() != mfem::Geometry::SQUARE )
					throw std::logic_error( "meq::GradShafranovSolver: the content moments' rule is built on "
					                        "triangles and quadrilaterals" );
				std::vector<std::unique_ptr<CutRule<double> const>> const &cuts = triangle ? triangleCuts : squareCuts;
				std::vector<double> const &inverse = triangle ? triangleInverse : squareInverse;
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				mfem::ElementTransformation &tr = scratch;
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				mfem::Vector shape( dof ), point;
				mfem::Vector elfun( dof );
				for ( int j = 0; j < dof; ++j )
					elfun( j ) = state( potentialStart + dofs[ j ] );
				// The level set's own polynomial: the total flux, with the
				// conductor's interpolant where the split is in use.
				mfem::Vector const field = cutRuleField( e, elfun );
				int const levelDegree = triangle ? degree : 2*degree;
				int const sampleDegree = levelDegree + 1;
				// The whole parts' rule at each order used.
				thread_local std::vector<mfem::IntegrationRule const *> wholeRules;
				wholeRules.assign( contentMomentRuleCap + 1, nullptr );
				for ( int order : ordersUsed )
					wholeRules[ static_cast<std::size_t>( order ) ] = &mfem::IntRules.Get(
						mfem::Geometry::TRIANGLE, std::min( contentMomentRuleCap, order + tr.OrderW() ) );
				// The part being laid: its interval and its order (set for
				// each part below), and whether it is being cut.
				int partInterval = 0, partOrder = baseOrder;
				bool partCut = false;
				// psi_c here: the filaments' own (conductorPsi()), held for the
				// session by the point's reference coordinates in its element
				// (conductorPointCache: last visit's, sorted; this visit's in
				// `visited`); its gradient is read from the conductor field
				// where it is asked.
				thread_local std::vector<ConductorPointEntry> visited;
				visited.clear();
				std::vector<ConductorPointEntry> *const held =
					holdConductor ? &conductorPointCache[ static_cast<std::size_t>( e ) ] : nullptr;
				long hitCount = 0, missCount = 0;
				auto conductorAt = [ & ]( double x, double y, double radius, double z )
				{
					if ( !held )
						return conductorPsi( radius, z );
					auto const less = []( ConductorPointEntry const &a, ConductorPointEntry const &b )
					{
						return a.xi < b.xi || ( a.xi == b.xi && a.eta < b.eta );
					};
					ConductorPointEntry const key{ x, y, 0.0 };
					auto const found = std::lower_bound( held->begin(), held->end(), key, less );
					double value;
					if ( found != held->end() && found->xi == x && found->eta == y )
					{
						value = found->psi;
						++hitCount;
					}
					else
					{
						value = conductorPsi( radius, z );
						++missCount;
					}
					visited.push_back( { x, y, value } );
					return value;
				};
				// Each added point's psi_c, in order, for the cut parts' motion
				// (addMotion()), which reads the same points again.
				thread_local std::vector<double> addedConductor;
				addedConductor.clear();
				auto psiAt = [ & ]( double x, double y )
				{
					mfem::IntegrationPoint ip;
					ip.Set2( x, y );
					el.CalcShape( ip, shape );
					tr.SetIntPoint( &ip );
					tr.Transform( ip, point );
					double const conductor = conductorAt( x, y, point( 0 ), point( 1 ) );
					addedConductor.push_back( conductor );
					return shape*elfun + conductor;
				};
				auto add = [ & ]( double x, double y, double weight, ContentSystem::Piece piece )
				{
					double const psi = psiAt( x, y );
					if ( partOrder > baseOrder )
						++raisedPointCount[ static_cast<std::size_t>( e ) ];
					points.push_back( { e, point( 0 ), point( 1 ), psi, weight*tr.Weight(), x, y, piece, partInterval,
					                    partCut } );
				};
				thread_local std::vector<mfem::IntegrationPoint> rule;
				auto addWhole = [ & ]( RulePart const &part, ContentSystem::Piece piece )
				{
					rule.clear();
					mappedRule( *wholeRules[ static_cast<std::size_t>( partOrder ) ], part.a, part.b, part.c, rule );
					for ( mfem::IntegrationPoint const &ip : rule )
						add( ip.x, ip.y, ip.weight, piece );
				};
				/*
				 * THE PARTS' OWN MOTION (RulePart::dCorner). A strip's corners
				 * sit where the corners' linear interpolant of Psi crosses the
				 * midpoints between knots, so they follow the state and the
				 * labels, and so does every part cut from a strip: each of its
				 * points moves with the corners at fixed part coordinates, its
				 * weight with the part's area, and a cut part's lattice moves
				 * with them too (addMotion()'s geometric lattice). The
				 * parameters are the element's dofs, then psi_ax and psi_bnd.
				 */
				std::size_t const params = motion ? static_cast<std::size_t>( dof ) + 2 : 0;
				thread_local mfem::DenseMatrix gradientShape;
				// The total flux's gradient in the element's reference
				// coordinates at ( x, y ), the conductor's included.
				auto referenceGradient = [ & ]( double x, double y, double &gx, double &gy )
				{
					mfem::IntegrationPoint ip;
					ip.Set2( x, y );
					gradientShape.SetSize( dof, 2 );
					el.CalcDShape( ip, gradientShape );
					gx = gy = 0.0;
					for ( int j = 0; j < dof; ++j )
					{
						gx += gradientShape( j, 0 )*elfun( j );
						gy += gradientShape( j, 1 )*elfun( j );
					}
					if ( conductorFieldSet )
					{
						tr.SetIntPoint( &ip );
						mfem::Vector at;
						tr.Transform( ip, at );
						mfem::DenseMatrix const &jacobian = tr.Jacobian();
						double gR = 0.0, gZ = 0.0;
						conductorGradient( e, at( 0 ), at( 1 ), gR, gZ );
						gx += gR*jacobian( 0, 0 ) + gZ*jacobian( 1, 0 );
						gy += gR*jacobian( 0, 1 ) + gZ*jacobian( 1, 1 );
					}
				};
				// d( corner motion )/dp at part coordinates ( xi, eta ).
				auto pointMotion = [ & ]( RulePart const &part, double xi, double eta, std::size_t p, int r )
				{
					double const da = part.dCorner[ static_cast<std::size_t>( r )*params + p ];
					double const db = part.dCorner[ static_cast<std::size_t>( 2 + r )*params + p ];
					double const dc = part.dCorner[ static_cast<std::size_t>( 4 + r )*params + p ];
					return da + xi*( db - da ) + eta*( dc - da );
				};
				// The moments' rows and label parts from per-( moment, parameter )
				// totals.
				auto flushParameters = [ & ]( std::vector<std::size_t> const &touched,
				                              std::vector<double> const &totals )
				{
					std::vector<LabelPart> &labelsHere = labelParts[ static_cast<std::size_t>( e ) ];
					for ( std::size_t s = 0; s < touched.size(); ++s )
					{
						double const *const t = totals.data() + s*params;
						mfem::real_t *const row = motion->rows[ touched[ s ] ];
						for ( int j = 0; j < dof; ++j )
							row[ motion->potentialStart + dofs[ j ] ] += static_cast<mfem::real_t>( t[ j ] );
						labelsHere.push_back( { touched[ s ], t[ dof ], t[ dof + 1 ] } );
					}
				};
				thread_local std::vector<long> geometrySlot;
				thread_local std::vector<std::size_t> geometryTouched;
				thread_local std::vector<double> geometryTotals, areaMotion, latticeMoved;
				thread_local std::vector<MomentTerm> geometryTerms;
				thread_local mfem::DenseMatrix pointShape;
				// The points [ begin, end ) of @a part moved with its corners.
				auto addGeometry = [ & ]( RulePart const &part, std::size_t begin, std::size_t end )
				{
					if ( !motion || part.dCorner.empty() || begin == end )
						return;
					if ( geometrySlot.size() != moments )
						geometrySlot.assign( moments, -1 );
					for ( std::size_t t : geometryTouched )
						geometrySlot[ t ] = -1;
					geometryTouched.clear();
					geometryTotals.clear();
					double const ux = part.b[ 0 ] - part.a[ 0 ], uy = part.b[ 1 ] - part.a[ 1 ];
					double const vx = part.c[ 0 ] - part.a[ 0 ], vy = part.c[ 1 ] - part.a[ 1 ];
					double const area = cross( ux, uy, vx, vy );
					areaMotion.assign( params, 0.0 );
					for ( std::size_t p = 0; p < params; ++p )
					{
						auto d = [ & ]( int corner, int r )
						{
							return part.dCorner[ static_cast<std::size_t>( 2*corner + r )*params + p ];
						};
						areaMotion[ p ] = cross( d( 1, 0 ) - d( 0, 0 ), d( 1, 1 ) - d( 0, 1 ), vx, vy )
						                  + cross( ux, uy, d( 2, 0 ) - d( 0, 0 ), d( 2, 1 ) - d( 0, 1 ) );
					}
					bool const curved = tr.OrderW() > 0;
					pointShape.SetSize( dof, 2 );
					for ( std::size_t i = begin; i < end; ++i )
					{
						PlasmaPoint const &at = points[ i ];
						motion->integrand( at.radius, at.z, at.psi, at.piece, geometryTerms );
						if ( geometryTerms.empty() )
							continue;
						double const dx = at.xi - part.a[ 0 ], dy = at.eta - part.a[ 1 ];
						double const xi = cross( dx, dy, vx, vy )/area, eta = cross( ux, uy, dx, dy )/area;
						mfem::IntegrationPoint ip;
						ip.Set2( at.xi, at.eta );
						tr.SetIntPoint( &ip );
						el.CalcDShape( ip, pointShape );
						double psiX = 0.0, psiY = 0.0;
						for ( int j = 0; j < dof; ++j )
						{
							psiX += pointShape( j, 0 )*elfun( j );
							psiY += pointShape( j, 1 )*elfun( j );
						}
						mfem::DenseMatrix const &jacobian = tr.Jacobian();
						if ( conductorFieldSet )
						{
							double gR = 0.0, gZ = 0.0;
							conductorGradient( e, at.radius, at.z, gR, gZ );
							psiX += gR*jacobian( 0, 0 ) + gZ*jacobian( 1, 0 );
							psiY += gR*jacobian( 0, 1 ) + gZ*jacobian( 1, 1 );
						}
						double const determinant = tr.Weight();
						double dDeterminant[ 2 ] = { 0.0, 0.0 };
						if ( curved )
						{
							mfem::DenseMatrix const &hessian = tr.Hessian();
							for ( int axis = 0; axis < 2; ++axis )
							{
								auto d = [ & ]( int r, int b ) { return hessian( r, axis + b ); };
								dDeterminant[ axis ] = d( 0, 0 )*jacobian( 1, 1 ) + jacobian( 0, 0 )*d( 1, 1 )
								                       - d( 0, 1 )*jacobian( 1, 0 ) - jacobian( 0, 1 )*d( 1, 0 );
							}
						}
						for ( MomentTerm const &term : geometryTerms )
						{
							long &slot = geometrySlot[ term.moment ];
							if ( slot < 0 )
							{
								slot = static_cast<long>( geometryTouched.size() );
								geometryTouched.push_back( term.moment );
								geometryTotals.resize( geometryTotals.size() + params, 0.0 );
							}
							double *const into = geometryTotals.data() + static_cast<std::size_t>( slot )*params;
							// d( w I )/dX in the element's reference coordinates,
							// and the weight's share of the part's area.
							double const gX = at.weight/determinant*dDeterminant[ 0 ]*term.value
							                  + at.weight*( term.dRadius*jacobian( 0, 0 ) + term.dPsi*psiX );
							double const gY = at.weight/determinant*dDeterminant[ 1 ]*term.value
							                  + at.weight*( term.dRadius*jacobian( 0, 1 ) + term.dPsi*psiY );
							double const share = at.weight*term.value/area;
							for ( std::size_t p = 0; p < params; ++p )
								into[ p ] += gX*pointMotion( part, xi, eta, p, 0 ) + gY*pointMotion( part, xi, eta, p, 1 )
								             + share*areaMotion[ p ];
						}
					}
					flushParameters( geometryTouched, geometryTotals );
				};
				// THE CUT PART'S MOTION (above): each moment's share of the
				// part's points, sum_q d( w I )/dc_k, then through B^-1 and the
				// lattice's shape values to the element's dofs, and through
				// dc_k/d psi_knot = -1 to the labels.
				// Both sides on f itself, or with @a only one side on @a piece.
				enum class Sides { Both, Inside, Outside };
				auto addMotion = [ & ]( RulePart const &part, double knot, CutQuadrature<double> const &cutPoints,
				                        std::vector<double> const &lattice, std::vector<double> const &inverse,
				                        Sides only, ContentSystem::Piece piece, std::size_t firstAdded,
				                        std::vector<double> const *geometricLattice )
				{
					// The parts' points were added in this order, inside then
					// outside: their psi_c is read back, not evaluated again.
					std::size_t cursor = firstAdded;
					double const ux = part.b[ 0 ] - part.a[ 0 ], uy = part.b[ 1 ] - part.a[ 1 ];
					double const vx = part.c[ 0 ] - part.a[ 0 ], vy = part.c[ 1 ] - part.a[ 1 ];
					double const area = std::abs( ux*vy - uy*vx );
					std::size_t const count = static_cast<std::size_t>( cutPoints.motionCount );
					std::size_t const dofCount = static_cast<std::size_t>( dof );
					// The moments the part touches, each its slot of count totals.
					thread_local std::vector<long> slotOf;
					thread_local std::vector<std::size_t> touched;
					thread_local std::vector<double> totals;
					thread_local std::vector<MomentTerm> terms;
					// The last part's slots cleared, should it have thrown.
					if ( slotOf.size() != moments )
						slotOf.assign( moments, -1 );
					for ( std::size_t t : touched )
						slotOf[ t ] = -1;
					touched.clear();
					totals.clear();
					bool const curved = tr.OrderW() > 0;
					thread_local mfem::DenseMatrix dshape;
					dshape.SetSize( dof, 2 );
					auto side = [ & ]( std::vector<CutVolumePoint<double>> const &sidePoints,
					                   std::vector<double> const &records )
					{
						for ( std::size_t q = 0; q < sidePoints.size(); ++q )
						{
							CutVolumePoint<double> const &p = sidePoints[ q ];
							mfem::IntegrationPoint ip;
							ip.Set2( part.a[ 0 ] + p.x*ux + p.y*vx, part.a[ 1 ] + p.x*uy + p.y*vy );
							tr.SetIntPoint( &ip );
							tr.Transform( ip, point );
							double const radius = point( 0 ), z = point( 1 );
							el.CalcShape( ip, shape );
							el.CalcDShape( ip, dshape );
							double psi = addedConductor[ cursor++ ], psiX = 0.0, psiY = 0.0;
							for ( int j = 0; j < dof; ++j )
							{
								psi += shape( j )*elfun( j );
								psiX += dshape( j, 0 )*elfun( j );
								psiY += dshape( j, 1 )*elfun( j );
							}
							motion->integrand( radius, z, psi, piece, terms );
							if ( terms.empty() )
								continue;
							mfem::DenseMatrix const &jacobian = tr.Jacobian();
							if ( conductorFieldSet )
							{
								double gR = 0.0, gZ = 0.0;
								conductorGradient( e, radius, z, gR, gZ );
								psiX += gR*jacobian( 0, 0 ) + gZ*jacobian( 1, 0 );
								psiY += gR*jacobian( 0, 1 ) + gZ*jacobian( 1, 1 );
							}
							double const determinant = tr.Weight();
							double dDeterminant[ 2 ] = { 0.0, 0.0 };
							if ( curved )
							{
								mfem::DenseMatrix const &hessian = tr.Hessian();
								for ( int axis = 0; axis < 2; ++axis )
								{
									auto d = [ & ]( int r, int b ) { return hessian( r, axis + b ); };
									dDeterminant[ axis ] = d( 0, 0 )*jacobian( 1, 1 ) + jacobian( 0, 0 )*d( 1, 1 )
									                       - d( 0, 1 )*jacobian( 1, 0 ) - jacobian( 0, 1 )*d( 1, 0 );
								}
							}
							double const reference = p.weight*area;
							double const weight = reference*determinant;
							double const *const m = records.data() + 3*count*q;
							for ( MomentTerm const &term : terms )
							{
								long &slot = slotOf[ term.moment ];
								if ( slot < 0 )
								{
									slot = static_cast<long>( touched.size() );
									touched.push_back( term.moment );
									totals.resize( totals.size() + count, 0.0 );
								}
								double *const into = totals.data() + static_cast<std::size_t>( slot )*count;
								// d( w I )/dX in the element's reference coordinates.
								double const gX = reference*dDeterminant[ 0 ]*term.value
								                  + weight*( term.dRadius*jacobian( 0, 0 ) + term.dPsi*psiX );
								double const gY = reference*dDeterminant[ 1 ]*term.value
								                  + weight*( term.dRadius*jacobian( 0, 1 ) + term.dPsi*psiY );
								double const dWeight = area*determinant*term.value;
								for ( std::size_t k = 0; k < count; ++k )
								{
									double const dX = ux*m[ k ] + vx*m[ count + k ];
									double const dY = uy*m[ k ] + vy*m[ count + k ];
									into[ k ] += m[ 2*count + k ]*dWeight + dX*gX + dY*gY;
								}
							}
						}
					};
					if ( only != Sides::Outside )
						side( cutPoints.inside, cutPoints.insideMotion );
					if ( only != Sides::Inside )
						side( cutPoints.outside, cutPoints.outsideMotion );
					thread_local std::vector<double> perValue;
					perValue.resize( count );
					std::vector<LabelPart> &labelsHere = labelParts[ static_cast<std::size_t>( e ) ];
					for ( std::size_t s = 0; s < touched.size(); ++s )
					{
						double const *const t = totals.data() + s*count;
						// d moment/d lattice value q: ( B^-T t )_q.
						double sum = 0.0;
						for ( std::size_t q = 0; q < count; ++q )
						{
							double v = 0.0;
							for ( std::size_t k = 0; k < count; ++k )
								v += inverse[ k*count + q ]*t[ k ];
							perValue[ q ] = v;
							sum += v;
						}
						mfem::real_t *const row = motion->rows[ touched[ s ] ];
						for ( std::size_t j = 0; j < dofCount; ++j )
						{
							double d = 0.0;
							for ( std::size_t q = 0; q < count; ++q )
								d += perValue[ q ]*lattice[ q*dofCount + j ];
							row[ motion->potentialStart + dofs[ static_cast<int>( j ) ] ] += static_cast<mfem::real_t>( d );
						}
						// The lattice values are Psi_h less psi_knot, each.
						labelsHere.push_back( { touched[ s ], -sum*knot, -sum*( 1.0 - knot ) } );
						// The lattice carried by the part's own corners.
						if ( geometricLattice )
						{
							latticeMoved.assign( params, 0.0 );
							for ( std::size_t q = 0; q < count; ++q )
								for ( std::size_t p = 0; p < params; ++p )
									latticeMoved[ p ] += perValue[ q ]*( *geometricLattice )[ q*params + p ];
							flushParameters( std::vector<std::size_t>{ touched[ s ] }, latticeMoved );
						}
					}
				};
				// The cut rule's on the level set Psi_h - knot, mapped: both
				// sides on f, or one side on @a piece.
				auto addCut = [ & ]( RulePart const &part, double knot, Sides only = Sides::Both,
				                     ContentSystem::Piece piece = {} )
				{
					CutRule<double> const &cutRule = *cuts[ static_cast<std::size_t>( partOrder ) ];
					double const ux = part.b[ 0 ] - part.a[ 0 ], uy = part.b[ 1 ] - part.a[ 1 ];
					double const vx = part.c[ 0 ] - part.a[ 0 ], vy = part.c[ 1 ] - part.a[ 1 ];
					double const area = std::abs( ux*vy - uy*vx );
					std::size_t const count = static_cast<std::size_t>( cutRule.coefficientCount() );
					std::size_t const dofCount = static_cast<std::size_t>( dof );
					thread_local std::vector<double> values, coefficients, lattice;
					values.resize( count );
					coefficients.resize( count );
					lattice.resize( motion ? count*dofCount : 0 );
					bool const moving = motion && !part.dCorner.empty();
					thread_local std::vector<double> geometricLattice;
					thread_local mfem::DenseMatrix latticeShape;
					geometricLattice.assign( moving ? count*params : 0, 0.0 );
					double const psiKnot = labels.boundary + knot*labels.span();
					for ( std::size_t q = 0; q < count; ++q )
					{
						double x, y;
						cutRule.latticePoint( static_cast<int>( q ), x, y );
						mfem::IntegrationPoint ip;
						ip.Set2( part.a[ 0 ] + x*ux + y*vx, part.a[ 1 ] + x*uy + y*vy );
						el.CalcShape( ip, shape );
						double value = 0.0;
						// The level set: the source's level-set field.
						mfem::Vector const &levelField = field;
						for ( std::size_t j = 0; j < dofCount; ++j )
							value += static_cast<double>( shape( static_cast<int>( j ) ) )
							         *static_cast<double>( levelField( static_cast<int>( j ) ) );
						values[ q ] = value - psiKnot;
						if ( motion )
							for ( std::size_t j = 0; j < dofCount; ++j )
								lattice[ q*dofCount + j ] = static_cast<double>( shape( static_cast<int>( j ) ) );
						if ( moving )
						{
							// The level set's gradient there, carried by the corners.
							latticeShape.SetSize( dof, 2 );
							el.CalcDShape( ip, latticeShape );
							double gx = 0.0, gy = 0.0;
							for ( int j = 0; j < dof; ++j )
							{
								gx += latticeShape( j, 0 )*field( j );
								gy += latticeShape( j, 1 )*field( j );
							}
							for ( std::size_t p = 0; p < params; ++p )
								geometricLattice[ q*params + p ] = gx*pointMotion( part, x, y, p, 0 )
								                                   + gy*pointMotion( part, x, y, p, 1 );
						}
					}
					cutRule.bernsteinFromLattice( values.data(), coefficients.data() );
					thread_local CutQuadrature<double> cutPoints;
					cutRule.build( coefficients.data(), cutPoints, motion != nullptr );
					std::size_t const firstAdded = addedConductor.size();
					partCut = true;
					if ( only != Sides::Outside )
						for ( auto const &p : cutPoints.inside )
							add( part.a[ 0 ] + p.x*ux + p.y*vx, part.a[ 1 ] + p.x*uy + p.y*vy, p.weight*area, piece );
					if ( only != Sides::Inside )
						for ( auto const &p : cutPoints.outside )
							add( part.a[ 0 ] + p.x*ux + p.y*vx, part.a[ 1 ] + p.x*uy + p.y*vy, p.weight*area, piece );
					partCut = false;
					if ( motion && cutPoints.motionCount > 0 )
						addMotion( part, knot, cutPoints, lattice, inverse, only, piece, firstAdded,
						           moving ? &geometricLattice : nullptr );
				};
				thread_local std::vector<RulePart> pending, children;
				pending.clear();
				if ( triangle )
					pending.push_back( { { 0.0, 0.0 }, { 1.0, 0.0 }, { 0.0, 1.0 }, 0, 0, {} } );
				else
				{
					pending.push_back( { { 0.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 1.0 }, 0, 0, {} } );
					pending.push_back( { { 0.0, 0.0 }, { 1.0, 1.0 }, { 0.0, 1.0 }, 0, 0, {} } );
				}
				std::array<long, 6> *const stat = probeParts ? &partStats[ static_cast<std::size_t>( e ) ] : nullptr; // PROBE
				if ( stat ) // PROBE
					stat->fill( 0 );
				while ( !pending.empty() )
				{
					RulePart const part = std::move( pending.back() );
					pending.pop_back();
					std::size_t const before = points.size(); // PROBE
					// The part's Psi range on its lattice.
					double low = std::numeric_limits<double>::infinity(), high = -low;
					for ( int i = 0; i <= sampleDegree; ++i )
						for ( int j = 0; i + j <= sampleDegree; ++j )
						{
							double const u = double( i )/sampleDegree, v = double( j )/sampleDegree;
							double const x = labels.normalised( psiAt(
								part.a[ 0 ] + u*( part.b[ 0 ] - part.a[ 0 ] ) + v*( part.c[ 0 ] - part.a[ 0 ] ),
								part.a[ 1 ] + u*( part.b[ 1 ] - part.a[ 1 ] ) + v*( part.c[ 1 ] - part.a[ 1 ] ) ) );
							low = std::min( low, x );
							high = std::max( high, x );
						}
					if ( high < keepLow || low > keepHigh )
						continue;
					partInterval = intervalOf( high );
					partOrder = intervalOrder[ static_cast<std::size_t>( partInterval ) ];
					auto const first = std::upper_bound( knots.begin(), knots.end(), low );
					auto const last = std::lower_bound( knots.begin(), knots.end(), high );
					long const crossing = std::max( 0L, static_cast<long>( last - first ) );
					if ( stat && part.depth == 0 ) // PROBE
						( *stat )[ 0 ] += crossing;
					if ( stat ) // PROBE
						( *stat )[ 5 ] = std::max<long>( ( *stat )[ 5 ], part.depth );
					long const firstKnot = static_cast<long>( first - knots.begin() );
					long const lastKnot = static_cast<long>( knots.size() ) - 1;
					// A part across both labels has no zero piece to start from.
					bool const bothLabels = crossing > 0 && firstKnot == 0 && firstKnot + crossing - 1 == lastKnot;
					if ( choice.jumps && ( crossing <= choice.knotsPerPart || part.depth >= deepest ) && !bothLabels )
					{
						/*
						 * THE ELEMENT-AND-CROSSING FORM (MomentRule::jumps):
						 * f = P_s + sum over the knots i the part holds of
						 * H( Psi - y_i ) D_i above s, or H( y_i - Psi ) ( -D_i )
						 * at and below it, D_i = P_i - P_i-1 the jump at knot i
						 * (ContentBasis::jumpAt()). s is the piece the part's
						 * least Psi lies in, or, where the part holds a label,
						 * the zero piece past it, so that every term's support
						 * lies inside the band. The cut rule's inside is where
						 * psi_h - psi_knot > 0, Psi > y_i where the span is
						 * positive.
						 */
						long reference = firstKnot - 1;
						if ( crossing > 0 && firstKnot == 0 )
							reference = -1;
						else if ( crossing > 0 && firstKnot + crossing - 1 == lastKnot )
							reference = lastKnot;
						std::size_t const partBegin = points.size();
						if ( reference >= 0 && reference < lastKnot )
							addWhole( part, { static_cast<int>( reference ), -1, false } );
						bool const insideIsAbove = labels.span() > 0.0;
						for ( long i = firstKnot; i < firstKnot + crossing; ++i )
						{
							bool const above = i > reference;
							Sides const sides = above == insideIsAbove ? Sides::Inside : Sides::Outside;
							addCut( part, knots[ static_cast<std::size_t>( i ) ], sides,
							        { -1, static_cast<int>( i ), !above } );
						}
						addGeometry( part, partBegin, points.size() );
						continue;
					}
					if ( crossing > choice.knotsPerPart && part.depth < choice.strips && part.depth < deepest )
					{
						/*
						 * STRIPS (MomentRule::strips): L, the corners' linear
						 * interpolant of Psi (normalised), cut at the midpoints
						 * between the knots the part holds, each strip the part
						 * clipped to a < L < b, fanned into triangles one depth
						 * down, which go on as any part does.
						 */
						double const *corner[ 3 ] = { part.a, part.b, part.c };
						double value[ 3 ];
						for ( int i = 0; i < 3; ++i )
							value[ i ] = labels.normalised( psiAt( corner[ i ][ 0 ], corner[ i ][ 1 ] ) );
						/*
						 * THE VERTICES' MOTION, with motion: each vertex's
						 * ( dx, dy, dL ) in the parameters, 3 P long. A corner's
						 * L moves with Psi_h there (its dofs, and its gradient
						 * where the corner itself moves) and with the labels
						 * through the normalisation; a clip point on an edge pq
						 * at level l sits at t = ( l - L_p )/( L_q - L_p ), its L
						 * the level, fixed.
						 */
						std::vector<double> cornerMotion[ 3 ];
						if ( motion )
						{
							double const span = labels.span();
							for ( int i = 0; i < 3; ++i )
							{
								std::vector<double> &d = cornerMotion[ i ];
								d.assign( 3*params, 0.0 );
								mfem::IntegrationPoint ip;
								ip.Set2( corner[ i ][ 0 ], corner[ i ][ 1 ] );
								el.CalcShape( ip, shape );
								double gx = 0.0, gy = 0.0;
								if ( !part.dCorner.empty() )
									referenceGradient( corner[ i ][ 0 ], corner[ i ][ 1 ], gx, gy );
								for ( std::size_t p = 0; p < params; ++p )
								{
									double dx = 0.0, dy = 0.0;
									if ( !part.dCorner.empty() )
									{
										dx = part.dCorner[ static_cast<std::size_t>( 2*i )*params + p ];
										dy = part.dCorner[ static_cast<std::size_t>( 2*i + 1 )*params + p ];
									}
									double dPsi = gx*dx + gy*dy;
									if ( p < static_cast<std::size_t>( dof ) )
										dPsi += shape( static_cast<int>( p ) );
									double dL = dPsi/span;
									if ( p == static_cast<std::size_t>( dof ) )
										dL -= value[ i ]/span;
									else if ( p == static_cast<std::size_t>( dof ) + 1 )
										dL += ( value[ i ] - 1.0 )/span;
									d[ p ] = dx;
									d[ params + p ] = dy;
									d[ 2*params + p ] = dL;
								}
							}
						}
						std::vector<double> cuts;
						for ( long i = firstKnot; i + 1 < firstKnot + crossing; ++i )
							cuts.push_back( 0.5*( knots[ static_cast<std::size_t>( i ) ] + knots[ static_cast<std::size_t>( i ) + 1 ] ) );
						// The triangle clipped to lo < L < hi, as a polygon, each
						// vertex with its motion.
						struct Vertex
						{
							double x, y, level;
							std::vector<double> d;
						};
						auto clip = [ & ]( double lo, double hi, std::vector<Vertex> &poly )
						{
							poly.clear();
							for ( int i = 0; i < 3; ++i )
								poly.push_back( { corner[ i ][ 0 ], corner[ i ][ 1 ], value[ i ], cornerMotion[ i ] } );
							auto cutBy = [ & ]( double level, bool keepAbove )
							{
								std::vector<Vertex> out;
								for ( std::size_t i = 0; i < poly.size(); ++i )
								{
									Vertex const &p = poly[ i ], &q = poly[ ( i + 1 ) % poly.size() ];
									bool const pin = keepAbove ? p.level >= level : p.level <= level;
									bool const qin = keepAbove ? q.level >= level : q.level <= level;
									if ( pin )
										out.push_back( p );
									if ( pin != qin )
									{
										double const t = ( level - p.level )/( q.level - p.level );
										Vertex v{ p.x + t*( q.x - p.x ), p.y + t*( q.y - p.y ), level, {} };
										if ( motion )
										{
											v.d.assign( 3*params, 0.0 );
											for ( std::size_t k = 0; k < params; ++k )
											{
												double const dt = ( -( 1.0 - t )*p.d[ 2*params + k ] - t*q.d[ 2*params + k ] )
												                  /( q.level - p.level );
												v.d[ k ] = ( 1.0 - t )*p.d[ k ] + t*q.d[ k ] + ( q.x - p.x )*dt;
												v.d[ params + k ] = ( 1.0 - t )*p.d[ params + k ] + t*q.d[ params + k ]
												                    + ( q.y - p.y )*dt;
											}
										}
										out.push_back( std::move( v ) );
									}
								}
								poly = std::move( out );
							};
							if ( std::isfinite( lo ) )
								cutBy( lo, true );
							if ( std::isfinite( hi ) && poly.size() >= 3 )
								cutBy( hi, false );
						};
						double const infinity = std::numeric_limits<double>::infinity();
						std::vector<Vertex> poly;
						for ( std::size_t strip = 0; strip <= cuts.size(); ++strip )
						{
							clip( strip == 0 ? -infinity : cuts[ strip - 1 ], strip == cuts.size() ? infinity : cuts[ strip ],
							      poly );
							for ( std::size_t i = 1; i + 1 < poly.size(); ++i )
							{
								RulePart child{};
								Vertex const *vertex[ 3 ] = { &poly[ 0 ], &poly[ i ], &poly[ i + 1 ] };
								child.a[ 0 ] = vertex[ 0 ]->x; child.a[ 1 ] = vertex[ 0 ]->y;
								child.b[ 0 ] = vertex[ 1 ]->x; child.b[ 1 ] = vertex[ 1 ]->y;
								child.c[ 0 ] = vertex[ 2 ]->x; child.c[ 1 ] = vertex[ 2 ]->y;
								double const area = ( child.b[ 0 ] - child.a[ 0 ] )*( child.c[ 1 ] - child.a[ 1 ] )
								                    - ( child.b[ 1 ] - child.a[ 1 ] )*( child.c[ 0 ] - child.a[ 0 ] );
								if ( area == 0.0 )
									continue;
								child.depth = part.depth + 1;
								child.extra = part.extra;
								if ( motion )
								{
									child.dCorner.assign( 6*params, 0.0 );
									for ( int k = 0; k < 3; ++k )
										for ( int r = 0; r < 2; ++r )
											for ( std::size_t pp = 0; pp < params; ++pp )
												child.dCorner[ static_cast<std::size_t>( 2*k + r )*params + pp ] =
													vertex[ k ]->d[ static_cast<std::size_t>( r )*params + pp ];
								}
								pending.push_back( std::move( child ) );
							}
						}
					}
					else if ( crossing > choice.knotsPerPart && part.depth < deepest && choice.bisect )
					{
						// Halved through the midpoint of the edge Psi changes
						// most along, read at its ends and midpoint.
						double const *corner[ 3 ] = { part.a, part.b, part.c };
						int edge = 0;
						double most = -1.0;
						for ( int i = 0; i < 3; ++i )
						{
							double const *p = corner[ i ], *q = corner[ ( i + 1 ) % 3 ];
							double const pp = psiAt( p[ 0 ], p[ 1 ] ), qq = psiAt( q[ 0 ], q[ 1 ] );
							double const mm = psiAt( 0.5*( p[ 0 ] + q[ 0 ] ), 0.5*( p[ 1 ] + q[ 1 ] ) );
							double const change = std::max( { pp, qq, mm } ) - std::min( { pp, qq, mm } );
							if ( change > most )
							{
								most = change;
								edge = i;
							}
						}
						double const *p = corner[ edge ], *q = corner[ ( edge + 1 ) % 3 ], *o = corner[ ( edge + 2 ) % 3 ];
						RulePart first{}, second{};
						double const mid[ 2 ] = { 0.5*( p[ 0 ] + q[ 0 ] ), 0.5*( p[ 1 ] + q[ 1 ] ) };
						auto set = [ & ]( RulePart &r, double const *x, double const *y, double const *z )
						{
							r.a[ 0 ] = x[ 0 ]; r.a[ 1 ] = x[ 1 ];
							r.b[ 0 ] = y[ 0 ]; r.b[ 1 ] = y[ 1 ];
							r.c[ 0 ] = z[ 0 ]; r.c[ 1 ] = z[ 1 ];
							r.depth = part.depth + 1;
							r.extra = part.extra;
						};
						set( first, p, mid, o );
						set( second, mid, q, o );
						inheritMotion( part, first, params );
						inheritMotion( part, second, params );
						pending.push_back( std::move( first ) );
						pending.push_back( std::move( second ) );
					}
					else if ( crossing > choice.knotsPerPart && part.depth < deepest )
					{
						children.clear();
						split( part, children );
						for ( RulePart &child : children )
							inheritMotion( part, child, params );
						pending.insert( pending.end(), children.begin(), children.end() );
					}
					else if ( crossing >= 1 && part.extra < choice.cutDepth ) // PROBE
					{
						children.clear();
						split( part, children );
						for ( RulePart &child : children )
						{
							child.extra = part.extra + 1;
							inheritMotion( part, child, params );
						}
						pending.insert( pending.end(), children.begin(), children.end() );
					}
					else if ( crossing == 1 && choice.cut )
					{
						std::size_t const partBegin = points.size();
						addCut( part, *first );
						addGeometry( part, partBegin, points.size() );
						if ( stat ) // PROBE
						{
							++( *stat )[ 2 ];
							( *stat )[ 4 ] += static_cast<long>( points.size() - before );
						}
					}
					else
					{
						std::size_t const partBegin = points.size();
						addWhole( part, {} );
						addGeometry( part, partBegin, points.size() );
						if ( stat ) // PROBE
						{
							++( *stat )[ 1 ];
							( *stat )[ 3 ] += static_cast<long>( points.size() - before );
						}
					}
				}
				// This visit's psi_c, sorted, in place of the last: a point
				// it did not read has moved, and is let go.
				if ( held )
				{
					auto const less = []( ConductorPointEntry const &a, ConductorPointEntry const &b )
					{
						return a.xi < b.xi || ( a.xi == b.xi && a.eta < b.eta );
					};
					std::sort( visited.begin(), visited.end(), less );
					visited.erase( std::unique( visited.begin(), visited.end(),
					                            []( ConductorPointEntry const &a, ConductorPointEntry const &b )
					                            { return a.xi == b.xi && a.eta == b.eta; } ),
					               visited.end() );
					held->swap( visited );
					conductorCounts[ static_cast<std::size_t>( e ) ] = { hitCount, missCount };
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}
		if ( failure )
			std::rethrow_exception( failure );
		for ( std::array<long, 2> const &count : conductorCounts )
		{
			conductorPointStats.hits += count[ 0 ];
			conductorPointStats.misses += count[ 1 ];
		}
		for ( std::array<double, 2> const &cost : motion ? gradientCost : std::vector<std::array<double, 2>>{} )
		{
			contentStateValue.conductorGradientThreadSeconds += cost[ 0 ];
			contentStateValue.conductorGradientCalls += static_cast<long>( cost[ 1 ] );
		}
		if ( probeParts ) // PROBE: units, by the crossings an element holds
		{
			long elements = 0, crossed = 0, crossings = 0, whole = 0, cut = 0, wholePoints = 0, cutPoints = 0, deepest = 0;
			std::array<long, 7> byC{}, partsByC{}, depthByC{};
			for ( std::array<long, 6> const &st : partStats )
			{
				if ( st[ 1 ] + st[ 2 ] == 0 )
					continue;
				++elements;
				crossed += st[ 0 ] > 0;
				crossings += st[ 0 ];
				whole += st[ 1 ];
				cut += st[ 2 ];
				wholePoints += st[ 3 ];
				cutPoints += st[ 4 ];
				deepest = std::max( deepest, st[ 5 ] );
				std::size_t const c = static_cast<std::size_t>( std::min<long>( st[ 0 ], 6 ) );
				++byC[ c ];
				partsByC[ c ] += st[ 1 ] + st[ 2 ];
				depthByC[ c ] += st[ 5 ];
			}
			std::printf( "PROBE parts: %ld elements (%ld crossed), %ld crossings; %ld whole parts (%ld points), %ld cut "
			             "(%ld points), deepest %ld; by crossings c = 0..6+: elements/parts/mean depth",
			             elements, crossed, crossings, whole, wholePoints, cut, cutPoints, deepest );
			for ( std::size_t c = 0; c < 7; ++c )
				std::printf( " c%zu %ld/%ld/%.1f", c, byC[ c ], partsByC[ c ],
				             byC[ c ] ? double( depthByC[ c ] )/double( byC[ c ] ) : 0.0 );
			std::printf( "\n" );
			std::fflush( stdout );
		}
		if ( motion )
		{
			motion->axis.assign( moments, 0.0 );
			motion->boundary.assign( moments, 0.0 );
			for ( std::vector<LabelPart> const &parts : labelParts )
				for ( LabelPart const &part : parts )
				{
					motion->axis[ part.moment ] += part.axis;
					motion->boundary[ part.moment ] += part.boundary;
				}
		}
		{
			long raised = 0;
			for ( long count : raisedPointCount )
				raised += count;
			( motion ? contentStateValue.motionBuildRaisedPoints : contentStateValue.pointBuildRaisedPoints ) += raised;
		}
		// Laid out element by element, each element's run copied in parallel
		// at its offset.
		std::vector<std::size_t> offset( perElement.size() + 1, 0 );
		for ( std::size_t e = 0; e < perElement.size(); ++e )
			offset[ e + 1 ] = offset[ e ] + perElement[ e ].size();
		out.resize( offset.back() );
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			std::vector<PlasmaPoint> const &points = perElement[ static_cast<std::size_t>( e ) ];
			std::copy( points.begin(), points.end(), out.begin() + static_cast<long>( offset[ static_cast<std::size_t>( e ) ] ) );
		}
	}

	/*
	 * THE VOLUME'S MOMENTS: per species t, mu_tm = int q f_m e^{A_t} dV and
	 * nu_tm = int q f_m e^{A_t} R^2 dV over the plasma's own points on the
	 * moments' rule, set 2t and 2t + 1 (ContentSystem). With @a unit, e^A = 1:
	 * the seed's, read without the source.
	 */
	std::vector<double> GradShafranovSolver::assembleContentMoments( mfem::Vector const &state, bool unit ) const
	{
		// PROBE: MEQ_PROBE_NO_REUSE, every call builds (today's path).
		bool const reuse = momentReuseDepth > 0 && !std::getenv( "MEQ_PROBE_NO_REUSE" );
		if ( reuse && momentCacheHolds( state, unit ) )
			return momentCache.moments;
		std::vector<double> moments = contentMomentsOn( shippedMomentPoints( state ), unit );
		if ( reuse )
			momentCacheStore( state, unit, moments );
		return moments;
	}

	std::vector<GradShafranovSolver::PlasmaPoint> const &GradShafranovSolver::shippedMomentPoints(
		mfem::Vector const &state ) const
	{
		// The key at this state, as values: what momentPoints() reads on
		// the shipped rule without the motion.
		auto key = std::make_shared<HeldMomentPoints>();
		ContentSource *const content = contentSource();
		ContentSystem const &system = *contentSystemValue;
		int const potentialStart = blockOffsets[ 1 ];
		int const potentialSize = potentialFes->GetVSize();
		countedHostRead( state, __LINE__ );
		key->potential.SetSize( potentialSize );
		{
			double const *const from = state.HostRead() + potentialStart;
			std::copy( from, from + potentialSize, key->potential.HostWrite() );
		}
		key->axis = content->normalisation();
		key->boundary = content->boundaryNormalisation();
		key->conductors = conductorFieldSet != nullptr;
		key->conductorDigest = conductorFieldSet ? conductorFieldSet->digest() : 0;
		if ( sourceIntegrator != nullptr )
			key->interpolant = sourceIntegrator->conductorInterpolantCoefficients();
		key->fitKnots = system.fitBasis().knots();
		key->bandKnots = system.basis().knots();
		key->rule = shippedMomentRule();
		key->spaceSize = potentialSize;
		key->degree = potentialFes->GetMaxElementOrder();
		key->collection = potentialFes->FEColl()->Name();
		int const elementTotal = potentialFes->GetMesh()->GetNE();
		key->inPlasma.assign( static_cast<std::size_t>( elementTotal ), 0 );
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
			key->inPlasma[ static_cast<std::size_t>( e ) ] = elementInPlasma( e ) ? 1 : 0;
		auto sameRule = []( MomentRule const &a, MomentRule const &b )
		{
			return a.order == b.order && a.intervalOrders == b.intervalOrders && a.knotsPerPart == b.knotsPerPart
			       && a.cut == b.cut && a.cutDepth == b.cutDepth && a.jumps == b.jumps
			       && a.interfaceOrder == b.interfaceOrder && a.interfaceTolerance == b.interfaceTolerance
			       && a.bisect == b.bisect && a.strips == b.strips;
		};
		HeldMomentPoints const *const held = heldMomentPoints.get();
		// PROBE: MEQ_PROBE_NO_REUSE, every call builds (today's path).
		bool holds = held && !std::getenv( "MEQ_PROBE_NO_REUSE" ) && held->spaceSize == potentialSize
		             && std::memcmp( held->potential.HostRead(), key->potential.HostRead(),
		                             static_cast<std::size_t>( potentialSize )*sizeof( double ) ) == 0
		             && held->axis == key->axis && held->boundary == key->boundary
		             && held->conductors == key->conductors && held->conductorDigest == key->conductorDigest
		             && held->interpolant == key->interpolant && held->fitKnots == key->fitKnots
		             && held->bandKnots == key->bandKnots && sameRule( held->rule, key->rule )
		             && held->degree == key->degree && held->collection == key->collection
		             && held->inPlasma == key->inPlasma;
		// The mesh's digest, which walks the mesh, last.
		key->meshDigest = meshDigest();
		holds = holds && held->meshDigest == key->meshDigest;
		if ( holds )
		{
			++contentStateValue.pointServes;
			return held->points;
		}
		// Let go before laying, so that a build that throws leaves none held.
		heldMomentPoints.reset();
		momentPoints( state, key->points );
		heldMomentPoints = std::move( key );
		return heldMomentPoints->points;
	}

	void GradShafranovSolver::adoptMomentPoints( GradShafranovSolver const &donor )
	{
		heldMomentPoints = donor.heldMomentPoints;
		if ( conductorFieldSet && donor.conductorPointField == conductorFieldSet
		     && donor.conductorPointDigest == conductorFieldSet->digest()
		     && donor.conductorPointCache.size() == static_cast<std::size_t>( mesh.GetNE() )
		     && donor.meshDigest() == meshDigest() )
		{
			conductorPointCache = donor.conductorPointCache;
			conductorPointField = donor.conductorPointField;
			conductorPointDigest = donor.conductorPointDigest;
		}
	}

	GradShafranovSolver::MomentReuse::MomentReuse( GradShafranovSolver const &solver ) : owner( solver )
	{
		++owner.momentReuseDepth;
	}

	GradShafranovSolver::MomentReuse::~MomentReuse()
	{
		if ( --owner.momentReuseDepth == 0 )
			owner.momentCache = MomentCache{};
	}

	bool GradShafranovSolver::momentCacheHolds( mfem::Vector const &state, bool unit ) const
	{
		MomentCache const &c = momentCache;
		if ( !c.valid || c.unit != unit || c.at.Size() != state.Size() || c.unknowns != contentEntries
		     || c.conductors != conductorFieldSet
		     || ( conductorFieldSet && c.conductorDigest != conductorFieldSet->digest() ) )
			return false;
		if ( normalisedSource
		     && ( c.axis != normalisedSource->normalisation()
		          || c.boundary != normalisedSource->boundaryNormalisation()
		          || c.crossings != ( normalisedSource->readsMidplane() ? midplaneGaugeCrossingValues
		                                                                : std::vector<double>{} ) ) )
			return false;
		double const *const a = c.at.HostRead();
		double const *const b = state.HostRead();
		return std::memcmp( a, b, static_cast<std::size_t>( state.Size() )*sizeof( double ) ) == 0;
	}

	void GradShafranovSolver::momentCacheStore( mfem::Vector const &state, bool unit,
	                                            std::vector<double> const &moments ) const
	{
		MomentCache &c = momentCache;
		c.valid = true;
		c.unit = unit;
		c.at.SetSize( state.Size() );
		c.at = state;
		c.unknowns = contentEntries;
		c.conductors = conductorFieldSet;
		c.conductorDigest = conductorFieldSet ? conductorFieldSet->digest() : 0;
		c.axis = normalisedSource ? normalisedSource->normalisation() : 0.0;
		c.boundary = normalisedSource ? normalisedSource->boundaryNormalisation() : 0.0;
		c.crossings = normalisedSource && normalisedSource->readsMidplane() ? midplaneGaugeCrossingValues
		                                                                     : std::vector<double>{};
		c.moments = moments;
	}

	std::vector<double> GradShafranovSolver::contentMomentsOn( std::vector<PlasmaPoint> const &points, bool unit ) const
	{
		ContentSource *const content = contentSource();
		ContentSystem const &system = *contentSystemValue;
		Labels const labels = labelsOf( *content );
		std::size_t const count = system.momentCount(), species = system.speciesCount();
		std::vector<double> out( system.moments(), 0.0 );
		// Threaded over the points, each point's reading its own: the
		// source's read() is const and keeps no scratch.
		chunkedSum( points.size(), out.size(), out.data(), [ & ]( std::size_t i, double *into )
		{
			PlasmaPoint const &p = points[ i ];
			if ( !content->insidePlasma( p.radius, p.z, p.psi ) || !inBand( labels.normalised( p.psi ) ) )
				return;
			thread_local std::vector<std::size_t> index;
			thread_local std::vector<double> value, slope;
			ContentSource::PointReading reading;
			double const x = labels.normalised( p.psi );
			if ( !unit )
				content->read( p.radius, x, reading );
			system.momentWeightsAt( x, p.piece, index, value, slope );
			double const r2 = p.radius*p.radius;
			for ( std::size_t t = 0; t < species; ++t )
			{
				double const w = p.weight*twoPi*p.radius*( unit ? 1.0 : std::exp( reading.a[ t ] ) );
				for ( std::size_t i = 0; i < index.size(); ++i )
				{
					into[ ( 2*t )*count + index[ i ] ] += w*value[ i ];
					into[ ( 2*t + 1 )*count + index[ i ] ] += w*r2*value[ i ];
				}
			}
		} );
		return out;
	}

	std::vector<double> GradShafranovSolver::contentBeyondLabels( mfem::Vector const &state ) const
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentBeyondLabels: no content system" );
		std::size_t const species = content->species().size();
		if ( !( content->plasmaSupportLower() < 0.0 || content->plasmaSupportUpper() > 1.0 ) )
			return std::vector<double>( species, 0.0 );
		Labels const labels = labelsOf( *content );
		std::vector<PlasmaPoint> points;
		momentPoints( state, points, nullptr, nullptr, true );
		// [ 0, species ) on the band, [ species, 2 species ) past the labels.
		std::vector<double> sums( 2*species, 0.0 );
		chunkedSum( points.size(), sums.size(), sums.data(), [ & ]( std::size_t i, double *into )
		{
			PlasmaPoint const &p = points[ i ];
			if ( !content->insidePlasma( p.radius, p.z, p.psi ) )
				return;
			std::size_t const at = inBand( labels.normalised( p.psi ) ) ? 0 : species;
			for ( std::size_t s = 0; s < species; ++s )
				into[ at + s ] += p.weight*twoPi*p.radius*content->density( s, p.radius, p.z, p.psi );
		} );
		std::vector<double> out( species, 0.0 );
		for ( std::size_t s = 0; s < species; ++s )
			out[ s ] = sums[ s ] > 0.0 ? sums[ species + s ]/sums[ s ] : 0.0;
		return out;
	}

	void GradShafranovSolver::installContentUnknowns( std::vector<double> const &unknowns )
	{
		ContentSystem const &system = *contentSystemValue;
		// A DENSITY IS NEVER NEGATIVE: an iterate whose density is not
		// positive somewhere on the band is refused before it is installed,
		// so the source never reads it (MIRROR-BAND-PLAN.md MB-0).
		std::vector<std::string> names;
		for ( ContentSpecies const &species : contentSource()->species() )
			names.push_back( species.name );
		system.requirePositiveDensities( unknowns, names );
		std::vector<std::shared_ptr<Profile const>> prefactors;
		for ( std::size_t b = 0; b < system.ions().size(); ++b )
			prefactors.push_back( system.prefactor( b, unknowns ) );
		contentSource()->setUnknowns( std::move( prefactors ), system.rotation( unknowns ) );
	}

	/*
	 * THE SEED, where no unknowns are held: the rows at e^A = 1, where omega
	 * is zero and phi with it, which is what quasineutrality gives there --
	 * each ion's block a linear solve, then omega's at those N. A start, as
	 * a warm start is, and not an iteration: the Newton takes it from there.
	 */
	void GradShafranovSolver::seedContent( mfem::Vector const &state )
	{
		ContentSystem const &system = *contentSystemValue;
		std::size_t const k = system.blockSize(), total = system.size();
		std::vector<double> const moments = assembleContentMoments( state, true );
		std::vector<double> u( total, 0.0 );
		ContentSystem::Evaluation e;
		system.evaluate( moments, u, e );
		auto solveBlock = [ & ]( std::size_t block )
		{
			std::vector<double> a( k*k ), rhs( k );
			for ( std::size_t i = 0; i < k; ++i )
			{
				// Each block's rows are linear in its own unknowns, so at
				// zero they are -( the right-hand side ): the moments', a
				// tie's zero, and omega's L_h under MEQ_PROBE_L_ROWS.
				rhs[ i ] = -e.residual[ block*k + i ];
				for ( std::size_t j = 0; j < k; ++j )
					a[ i*k + j ] = e.dUnknowns[ ( block*k + i )*total + block*k + j ];
			}
			std::vector<std::size_t> pivot;
			luFactor( a, k, pivot, "the content seed's block" );
			std::vector<double> const x = luSolve( a, pivot, rhs );
			for ( std::size_t i = 0; i < k; ++i )
				u[ block*k + i ] = x[ i ];
		};
		for ( std::size_t b = 0; b < system.ions().size(); ++b )
			solveBlock( b );
		system.evaluate( moments, u, e );
		solveBlock( system.omegaBlock() );
		contentEntries = u;
	}

	void GradShafranovSolver::refreshContent( mfem::Vector const &state )
	{
		ContentSource *const content = contentSource();
		if ( content == nullptr || contentHold )
			return;
		requireContentRows( "solve" );
		auto const refreshStarted = std::chrono::steady_clock::now();
		double const refreshStartedCpu = processCpuSeconds();
		ContentSystem const &system = *contentSystemValue;
		if ( contentEntries.size() != system.size() )
			seedContent( state );
		installContentUnknowns( contentEntries );
		std::vector<double> const moments = assembleContentMoments( state, false );
		ContentSystem::Evaluation e;
		system.evaluate( moments, contentEntries, e, false );
		if ( std::getenv( "MEQ_PROBE_PIN_KNOT0_SLOPE" ) ) // PROBE
			for ( std::size_t p = 1; p < e.residual.size(); p += system.blockSize() )
				e.residual[ p ] = 0.0;
		contentRowResidual = e.residual;
		contentConstraintValue.assign( system.size(), 0.0 );
		std::size_t const k = system.blockSize();
		contentStateValue.unknowns = contentEntries;
		contentStateValue.electronMoments = e.electronMoments;
		contentStateValue.relativeMiss.assign( system.blocks(), 0.0 );
		for ( std::size_t b = 0; b < system.blocks(); ++b )
		{
			double largest = 0.0, miss = 0.0;
			for ( std::size_t i = 0; i < k; ++i )
				largest = std::max( largest, std::abs( system.rightHandSide()[ b*k + i ] ) );
			// A tie row (ContentSystem::innerSlopeTie()) reads a slope, on
			// its own scale.
			double const tieScale = system.tiedRow( b*k + 1 ) ? system.tieScale( b, contentEntries ) : 1.0;
			for ( std::size_t i = 0; i < k; ++i )
			{
				double const r = e.residual[ b*k + i ];
				double const scale = system.tiedRow( b*k + i ) ? tieScale : largest;
				contentConstraintValue[ b*k + i ] = scale > 0.0 ? r/scale : r;
				miss = std::max( miss, std::abs( contentConstraintValue[ b*k + i ] ) );
			}
			contentStateValue.relativeMiss[ b ] = miss;
		}
		++contentStateValue.refreshes;
		contentStateValue.refreshSeconds +=
			std::chrono::duration<double>( std::chrono::steady_clock::now() - refreshStarted ).count();
		contentStateValue.refreshCpuSeconds += processCpuSeconds() - refreshStartedCpu;
	}

	ContentSystem::Evaluation GradShafranovSolver::contentRows( mfem::Vector const &state,
	                                                            std::vector<double> const &unknowns )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentRows: no content system" );
		std::vector<double> const saved = contentEntries;
		// Installed first: unknowns whose density is not positive are refused
		// there, and the held entries must not have moved when they are.
		installContentUnknowns( unknowns );
		contentEntries = unknowns;
		std::vector<double> const moments = assembleContentMoments( state, false );
		ContentSystem::Evaluation e;
		contentSystemValue->evaluate( moments, unknowns, e, true );
		contentEntries = saved;
		if ( contentEntries.size() == contentSystemValue->size() )
			installContentUnknowns( contentEntries );
		return e;
	}

	std::vector<double> GradShafranovSolver::applyContentRows( mfem::Vector const &state,
	                                                         mfem::Vector const &direction )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentRows: no content system" );
		refreshContent( state );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		std::vector<double> out( step.size );
		for ( std::size_t k = 0; k < step.size; ++k )
			out[ k ] = dot( step.rows[ k ], direction );
		return out;
	}

	std::vector<double> GradShafranovSolver::contentRowJacobian( mfem::Vector const &state )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentRowJacobian: no content system" );
		refreshContent( state );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		return step.fullMatrix;
	}

	void GradShafranovSolver::applyContentUnknowns( mfem::Vector const &state, std::vector<double> const &du,
	                                                mfem::Vector &out )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentUnknowns: no content system" );
		refreshContent( state );
		ContentStep step;
		prepareContentStep( state, nullptr, {}, step );
		if ( du.size() != step.size )
			throw std::invalid_argument( "meq::GradShafranovSolver::applyContentUnknowns: one entry an unknown" );
		out.SetSize( state.Size() );
		out = 0.0;
		for ( std::size_t k = 0; k < du.size(); ++k )
			if ( du[ k ] != 0.0 )
				out.Add( du[ k ], step.columns[ k ] );
	}

	/*
	 * THE STEP'S PIECES at the state, labels and gauge knots in force, the
	 * unknowns u as the last refresh left them:
	 *
	 *   C_k = dR/du_k        -w ( dF/dN l_k + dF/dN' l_k' )/R, a column (omega's alike)
	 *   d mu/dx              w 2 pi R e^A ( ( q f_m )' + q f_m A_Psi )/span, R^2 more for nu,
	 *                        the cut parts' motion and the strip parts' own (momentPoints())
	 *   d mu/du_k            w 2 pi R e^A q f_m dA/du_k
	 *   d mu/d labels, R_0k  the same integrand through dPsi/dlabel, and dA/dW R_0k phi_k
	 *
	 * then, through the rows' own derivatives (ContentSystem::evaluate()),
	 * A = d rows/du + d rows/d mu . d mu/du, the rows' covectors B =
	 * d rows/d mu . d mu/dx, and the borders' likewise. phi's chain is in
	 * every dA: the source's implicit step through (97).
	 */
	void GradShafranovSolver::prepareContentStep( mfem::Vector const &state, CardinalSpline const *gaugeBasis,
	                                              std::vector<double> const &gaugeR, ContentStep &step )
	{
		auto const started = std::chrono::steady_clock::now();
		ContentSource *const content = contentSource();
		ContentSystem const &system = *contentSystemValue;
		Labels const labels = labelsOf( *content );
		step.at = state;
		step.axis = content->normalisation();
		step.boundary = content->boundaryNormalisation();
		step.crossings = gaugeR;
		step.unknowns = contentEntries;
		std::size_t const k = system.size(), blockSize = system.blockSize(), ions = system.ions().size();
		std::size_t const count = system.momentCount(), species = system.speciesCount();
		std::size_t const moments = system.moments();
		step.size = k;
		step.offset.assign( system.blocks() + 1, 0 );
		for ( std::size_t b = 0; b < system.blocks(); ++b )
			step.offset[ b + 1 ] = step.offset[ b ] + blockSize;
		int const n = state.Size();

		auto fill = [ & ]( std::vector<mfem::Vector> &v, std::size_t c )
		{
			v.resize( c );
			for ( mfem::Vector &x : v )
			{
				x.SetSize( n );
				x = 0.0;
			}
		};
		fill( step.columns, k );
		fill( step.solved, k );
		std::vector<mfem::Vector> momentRows;
		fill( momentRows, moments );
		std::vector<mfem::Vector *> columns, rowPointers;
		for ( std::size_t i = 0; i < k; ++i )
			columns.push_back( &step.columns[ i ] );
		for ( std::size_t i = 0; i < moments; ++i )
			rowPointers.push_back( &momentRows[ i ] );
		std::size_t const omegaFirst = system.omegaBlock()*blockSize;

		// THE COLUMNS, dR/du_k, ungated (the cut rule's inside reading), gated
		// by the fixed rule's test.
		auto columnAt = [ content, labels, &system, &step, ions, blockSize, omegaFirst ]( double radius, double z,
		                                                                                 double psi, double *g )
		{
			std::fill( g, g + step.size, 0.0 );
			double const x = labels.normalised( psi );
			std::array<double, 2*maxSpecies> dN{};
			std::array<double, 2> dOmega{};
			content->unknownDerivatives( radius, z, psi, dN.data(), dOmega.data() );
			// Each profile's weights: the basis's on the band, the
			// extension's past a label it extends (weightsOf()).
			thread_local EntryWeights shared, own;
			system.basis().basisAt( x, shared.index, shared.value, shared.slope );
			for ( std::size_t b = 0; b < ions; ++b )
			{
				EntryWeights const &w = weightsOf( *content, system.basis(), b, x, false, shared, own );
				for ( std::size_t i = 0; i < w.index.size(); ++i )
					g[ b*blockSize + w.index[ i ] ] += dN[ 2*b ]*w.value[ i ] + dN[ 2*b + 1 ]*w.slope[ i ];
			}
			EntryWeights const &w = weightsOf( *content, system.basis(), ions, x, false, shared, own );
			for ( std::size_t i = 0; i < w.index.size(); ++i )
				g[ omegaFirst + w.index[ i ] ] += dOmega[ 0 ]*w.value[ i ] + dOmega[ 1 ]*w.slope[ i ];
			return true;
		};
		// THE MOMENTS' INTEGRANDS at a point, gated, only the moments with a
		// share there: I = 2 pi R e^A q f_m, R^2 more for nu, per unit of the
		// point's weight, and its partials at fixed psi and at fixed R.
		auto integrand = [ content, labels, &system, count, species ]( double radius, double z, double psi,
		                                                              ContentSystem::Piece piece,
		                                                              std::vector<MomentTerm> &terms )
		{
			terms.clear();
			if ( !content->insidePlasma( radius, z, psi ) || !inBand( labels.normalised( psi ) ) )
				return;
			double const x = labels.normalised( psi );
			thread_local std::vector<std::size_t> index;
			thread_local std::vector<double> value, slope;
			ContentSource::PointReading reading;
			content->read( radius, x, reading );
			system.momentWeightsAt( x, piece, index, value, slope );
			double const r2 = radius*radius;
			for ( std::size_t t = 0; t < species; ++t )
			{
				double const e = twoPi*std::exp( reading.a[ t ] );
				for ( std::size_t i = 0; i < index.size(); ++i )
				{
					double const v = e*value[ i ];
					double const dValue = v*( 1.0 + radius*reading.dAdR[ t ] );
					double const dPsi = e*radius*( slope[ i ] + value[ i ]*reading.dAdPsi[ t ] )/labels.span();
					terms.push_back( { ( 2*t )*count + index[ i ], v*radius, dValue, dPsi } );
					terms.push_back( { ( 2*t + 1 )*count + index[ i ], v*radius*r2,
					                   v*r2*( 3.0 + radius*reading.dAdR[ t ] ), dPsi*r2 } );
				}
			}
		};
		auto gatedColumn = [ content, columnAt, &step ]( double radius, double z, double psi, double *g )
		{
			if ( !content->insidePlasma( radius, z, psi ) )
			{
				std::fill( g, g + step.size, 0.0 );
				return true;
			}
			return columnAt( radius, z, psi, g );
		};
		CutReading columnReading;
		columnReading.inside = columnAt;
		columnReading.outside = [ &step ]( double, double, double *g )
		{
			std::fill( g, g + step.size, 0.0 );
			return true;
		};
		auto part = std::chrono::steady_clock::now();
		double partCpu = processCpuSeconds();
		auto lap = [ & ]( std::size_t which )
		{
			auto const now = std::chrono::steady_clock::now();
			double const nowCpu = processCpuSeconds();
			contentStateValue.stepPartSeconds[ which ] += std::chrono::duration<double>( now - part ).count();
			contentStateValue.stepPartCpuSeconds[ which ] += nowCpu - partCpu;
			part = now;
			partCpu = nowCpu;
		};
		if ( !addSourceColumns( state, k, gatedColumn, columns, nullptr, &columnReading ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/du" );
		lap( 0 );
		// Under a following tau, the face term's share: tau reads dF/dpsi, so
		// the column reads d( dF/dpsi )/du_k, exact from the source; the
		// inside value where the face term reads the cut rule, which gates it.
		if ( reactionStabilization && !addReactionFaceColumns( state, k, contentFaceColumns( step.offset ), columns ) )
			throw std::logic_error( "meq::GradShafranovSolver: the content source refused dF/du on a face" );
		lap( 1 );
		// The moments' rows on their own points (momentPoints()), every
		// plasma element's: the cut parts' motion, then each point's
		// w dI/dpsi on each shape at its reference coordinates.
		int const potentialStart = blockOffsets[ 1 ];
		// The rows on @a rule's points, into @a rows (zeroed, the state's
		// size each), the points and the motion's label parts out.
		auto assembleRows = [ & ]( MomentRule const *rule, std::vector<mfem::Vector> &rows,
		                           std::vector<PlasmaPoint> &points, MomentMotion &motion )
		{
			for ( mfem::Vector &row : rows )
				countedHostReadWrite( row, __LINE__ );
			std::vector<mfem::real_t *> rowData;
			for ( mfem::Vector &row : rows )
				rowData.push_back( row.GetData() );
			motion.integrand = integrand;
			motion.rows = rowData;
			motion.potentialStart = potentialStart;
			momentPoints( state, points, &motion, rule );
			// Threaded over the elements: each writes its own
			// dofs of the discontinuous potential space, so no two write one
			// entry, and each entry's sum runs in its element's point order.
			std::vector<std::pair<std::size_t, std::size_t>> const runs = elementRuns( points );
			std::exception_ptr failure;
			MEQ_OMP_ELEMENT_LOOP
			for ( long r = 0; r < static_cast<long>( runs.size() ); ++r )
			{
				try
				{
					std::pair<std::size_t, std::size_t> const run = runs[ static_cast<std::size_t>( r ) ];
					int const element = points[ run.first ].element;
					mfem::FiniteElement const &el = *potentialFes->GetFE( element );
					mfem::Array<int> dofs;
					mfem::DofTransformation doftrans;
					potentialFes->GetElementDofs( element, dofs, doftrans );
					mfem::Vector shape( el.GetDof() );
					std::vector<MomentTerm> terms;
					for ( std::size_t i = run.first; i < run.second; ++i )
					{
						PlasmaPoint const &pt = points[ i ];
						integrand( pt.radius, pt.z, pt.psi, pt.piece, terms );
						if ( terms.empty() )
							continue;
						mfem::IntegrationPoint ip;
						ip.Set2( pt.xi, pt.eta );
						el.CalcShape( ip, shape );
						for ( MomentTerm const &term : terms )
						{
							double const factor = pt.weight*term.dPsi;
							mfem::real_t *const row = rowData[ term.moment ];
							for ( int j = 0; j < dofs.Size(); ++j )
								row[ potentialStart + dofs[ j ] ] += static_cast<mfem::real_t>( factor*shape( j ) );
						}
					}
				}
				catch ( ... )
				{
					MEQ_OMP( critical( meqContentRows ) )
					{
						if ( !failure )
							failure = std::current_exception();
					}
				}
			}
			if ( failure )
				std::rethrow_exception( failure );
		};
		MomentMotion motion;
		std::vector<PlasmaPoint> points;
		assembleRows( nullptr, momentRows, points, motion );

		lap( 2 );
		// The moments' derivatives in the unknowns, the labels and the
		// gauge's knots: point sums on the moments' points, and the cut
		// parts' motion for the labels (momentPoints()). The gated
		// integrand and its psi-derivative vanish at both labels, so a
		// label's motion moves no gate's share.
		std::size_t const knots = gaugeBasis ? gaugeBasis->size() : 0;
		// One packed sum, threaded over the points: the labels' ( 2 x moments ),
		// the gauge's knots' ( knots x moments ), then d mu/du ( moments x k ).
		std::size_t const knotAt = 2*moments, duAt = knotAt + knots*moments;
		std::vector<double> sums( duAt + moments*k, 0.0 );
		chunkedSum( points.size(), sums.size(), sums.data(), [ & ]( std::size_t i, double *into )
		{
			PlasmaPoint const &p = points[ i ];
			if ( !content->insidePlasma( p.radius, p.z, p.psi ) || !inBand( labels.normalised( p.psi ) ) )
				return;
			thread_local std::vector<double> spline, value, slope;
			thread_local std::vector<std::size_t> index, nIndex;
			thread_local std::vector<double> nValue, nSlope;
			spline.resize( knots );
			ContentSource::PointReading reading;
			double const x = labels.normalised( p.psi );
			double const dXdAxis = -x/labels.span();
			double const dXdBoundary = ( x - 1.0 )/labels.span();
			if ( knots > 0 )
				gaugeBasis->basis( x, spline.data(), nullptr, nullptr );
			content->read( p.radius, x, reading );
			system.momentWeightsAt( x, p.piece, index, value, slope );
			system.basis().basisAt( x, nIndex, nValue, nSlope );
			double const r2 = p.radius*p.radius;
			for ( std::size_t t = 0; t < species; ++t )
			{
				double const w = p.weight*twoPi*p.radius*std::exp( reading.a[ t ] );
				for ( std::size_t set = 2*t; set < 2*t + 2; ++set )
				{
					double const ws = set % 2 == 0 ? w : w*r2;
					for ( std::size_t i = 0; i < index.size(); ++i )
					{
						std::size_t const at = set*count + index[ i ];
						double const dX = ws*( slope[ i ] + value[ i ]*reading.dAdPsi[ t ] );
						into[ at ] += dX*dXdAxis;
						into[ moments + at ] += dX*dXdBoundary;
						double const wq = ws*value[ i ];
						for ( std::size_t q = 0; q < knots; ++q )
							into[ knotAt + q*moments + at ] += wq*reading.dAdW[ t ]*gaugeR[ q ]*spline[ q ];
						double *const du = into + duAt + at*k;
						for ( std::size_t b = 0; b < ions; ++b )
						{
							double const dA = wq*reading.dAdN[ t ][ system.ions()[ b ] ];
							for ( std::size_t j = 0; j < nIndex.size(); ++j )
								du[ b*blockSize + nIndex[ j ] ] += dA*nValue[ j ];
						}
						double const dAw = wq*reading.dAdOmega[ t ];
						for ( std::size_t j = 0; j < nIndex.size(); ++j )
							du[ omegaFirst + nIndex[ j ] ] += dAw*nValue[ j ];
					}
				}
			}
		} );
		std::vector<double> axis( sums.begin(), sums.begin() + static_cast<long>( moments ) );
		std::vector<double> boundary( sums.begin() + static_cast<long>( moments ),
		                              sums.begin() + static_cast<long>( knotAt ) );
		// The cut parts' motion through the knots' fluxes.
		for ( std::size_t mm = 0; mm < moments; ++mm )
		{
			axis[ mm ] += motion.axis[ mm ];
			boundary[ mm ] += motion.boundary[ mm ];
		}
		std::vector<std::vector<double>> knot( knots );
		for ( std::size_t q = 0; q < knots; ++q )
			knot[ q ].assign( sums.begin() + static_cast<long>( knotAt + q*moments ),
			                  sums.begin() + static_cast<long>( knotAt + ( q + 1 )*moments ) );
		std::vector<double> const dMomentDU( sums.begin() + static_cast<long>( duAt ), sums.end() );
		lap( 3 );

		// The rows through the moments, on the moments' points already read.
		ContentSystem::Evaluation e;
		// At the state the merit's refresh read, its moments (MomentReuse).
		bool const reuse = momentReuseDepth > 0 && !std::getenv( "MEQ_PROBE_NO_REUSE" );
		std::vector<double> const momentValues = reuse && momentCacheHolds( state, false )
		                                         ? momentCache.moments : contentMomentsOn( points, false );
		system.evaluate( momentValues, contentEntries, e, true );
		// PROBE: the moments' rule's variants against the shipped rule at this
		// state, MEQ_PROBE_MOMENT_RULES = "order:knots,...": each block's rows
		// moved, of its largest |b|, and the rows' state-derivative along the
		// state moved, of its largest.
		static int probeCalls = 0; // PROBE
		int const probeCall = probeCalls++; // PROBE
		char const *probeAt = std::getenv( "MEQ_PROBE_CALL" ); // PROBE
		if ( std::getenv( "MEQ_PROBE_MOMENT_RULES" ) ) // PROBE
			std::printf( "PROBE call %d\n", probeCall );
		if ( char const *variants = std::getenv( "MEQ_PROBE_MOMENT_RULES" );
		     variants && ( !probeAt || std::atoi( probeAt ) == probeCall ) ) // PROBE
		{
			auto dotsAlong = [ & ]( std::vector<mfem::Vector> const &rows )
			{
				std::vector<double> along( moments, 0.0 );
				for ( std::size_t mm = 0; mm < moments; ++mm )
					along[ mm ] = dot( rows[ mm ], state );
				std::vector<double> out( k, 0.0 );
				for ( std::size_t j = 0; j < k; ++j )
					for ( std::size_t mm = 0; mm < moments; ++mm )
						out[ j ] += e.dMoments[ j*moments + mm ]*along[ mm ];
				return out;
			};
			// d row/d axis and d row/d boundary: the points' sums and the motion.
			auto labelRows = [ & ]( std::vector<PlasmaPoint> const &pts, MomentMotion const &mo )
			{
				std::vector<double> ax( mo.axis.empty() ? std::vector<double>( moments, 0.0 ) : mo.axis );
				std::vector<double> bd( mo.boundary.empty() ? std::vector<double>( moments, 0.0 ) : mo.boundary );
				std::vector<double> value, slope;
				std::vector<std::size_t> index;
				for ( PlasmaPoint const &pt : pts )
				{
					if ( !content->insidePlasma( pt.radius, pt.z, pt.psi ) || !inBand( labels.normalised( pt.psi ) ) )
						continue;
					ContentSource::PointReading reading;
					double const x = labels.normalised( pt.psi );
					content->read( pt.radius, x, reading );
					system.momentWeightsAt( x, pt.piece, index, value, slope );
					for ( std::size_t t = 0; t < species; ++t )
					{
						double const w = pt.weight*twoPi*pt.radius*std::exp( reading.a[ t ] );
						for ( std::size_t set = 2*t; set < 2*t + 2; ++set )
						{
							double const ws = set % 2 == 0 ? w : w*pt.radius*pt.radius;
							for ( std::size_t i = 0; i < index.size(); ++i )
							{
								double const dX = ws*( slope[ i ] + value[ i ]*reading.dAdPsi[ t ] );
								ax[ set*count + index[ i ] ] += dX*( -x/labels.span() );
								bd[ set*count + index[ i ] ] += dX*( x - 1.0 )/labels.span();
							}
						}
					}
				}
				std::vector<double> out( 2*k, 0.0 );
				for ( std::size_t j = 0; j < k; ++j )
					for ( std::size_t mm = 0; mm < moments; ++mm )
					{
						out[ j ] += e.dMoments[ j*moments + mm ]*ax[ mm ];
						out[ k + j ] += e.dMoments[ j*moments + mm ]*bd[ mm ];
					}
				return out;
			};
			// Each variant's rows, d/dx and label rows; the first is the reference.
			struct Reading { std::string name; std::size_t points; double seconds; std::vector<double> residual, along, labels, unit; };
			std::vector<Reading> readings;
			std::stringstream list( variants );
			std::string item;
			while ( std::getline( list, item, ',' ) )
			{
				MomentRule rule;
				int cutFlag = 1, jumpFlag = 0, bisectFlag = 0, stripFlag = 0, exactFlag = 0;
				std::sscanf( item.c_str(), "%d:%d:%d:%d:%d:%d:%lf:%d:%d:%d", &rule.order, &rule.knotsPerPart, &cutFlag,
				             &rule.cutDepth, &jumpFlag, &rule.interfaceOrder, &rule.interfaceTolerance, &bisectFlag,
				             &stripFlag, &exactFlag );
				rule.strips = stripFlag;
				(void)exactFlag;   // psi_c is the filaments' own at every point
				rule.cut = cutFlag != 0;
				rule.jumps = jumpFlag != 0;
				rule.bisect = bisectFlag != 0;
				std::vector<mfem::Vector> rows;
				fill( rows, moments );
				std::vector<PlasmaPoint> variantPoints;
				MomentMotion variantMotion;
				auto const started = std::chrono::steady_clock::now();
				assembleRows( &rule, rows, variantPoints, variantMotion );
				std::vector<double> const values = contentMomentsOn( variantPoints, false );
				double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
				ContentSystem::Evaluation ev;
				system.evaluate( values, contentEntries, ev, false );
				readings.push_back( { item, variantPoints.size(), seconds, ev.residual, dotsAlong( rows ),
				                      labelRows( variantPoints, variantMotion ),
				                      contentMomentsOn( variantPoints, true ) } ); // PROBE: e^A = 1
				// PROBE: the legs of one variant's cost, MEQ_PROBE_COST: the
				// points alone (a refresh's), the points with their motion, the
				// moments' sums on them (a refresh's other half), and the rows
				// with the motion (assembleRows(), above, less the points).
				if ( std::getenv( "MEQ_PROBE_COST" ) && !( std::getenv( "MEQ_PROBE_FD_SKIP_FIRST" ) && readings.size() == 1 ) )
				{
					auto clock = [ & ]( auto &&f )
					{
						auto const t0 = std::chrono::steady_clock::now();
						f();
						return std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
					};
					std::vector<PlasmaPoint> bare;
					double const tPoints = clock( [ & ] { momentPoints( state, bare, nullptr, &rule ); } );
					std::vector<double> sink;
					double const tSums = clock( [ & ] { sink = contentMomentsOn( bare, false ); } );
					double const tUnit = clock( [ & ] { sink = contentMomentsOn( bare, true ); } );
					std::vector<mfem::Vector> rowsAgain;
					fill( rowsAgain, moments );
					std::vector<PlasmaPoint> movingPoints;
					MomentMotion movingMotion;
					movingMotion.integrand = integrand;
					std::vector<mfem::real_t *> rowData;
					for ( mfem::Vector &row : rowsAgain )
						rowData.push_back( row.GetData() );
					movingMotion.rows = rowData;
					movingMotion.potentialStart = potentialStart;
					double const tMotion = clock( [ & ] { momentPoints( state, movingPoints, &movingMotion, &rule ); } );
					std::vector<mfem::Vector> rowsThird;
					fill( rowsThird, moments );
					std::vector<PlasmaPoint> thirdPoints;
					MomentMotion thirdMotion;
					double const tRows = clock( [ & ] { assembleRows( &rule, rowsThird, thirdPoints, thirdMotion ); } );
					std::size_t inside = 0;
					for ( PlasmaPoint const &pt : bare )
						inside += content->insidePlasma( pt.radius, pt.z, pt.psi ) ? 1 : 0;
					std::printf( "PROBE cost rule %s: %zu points (%zu inside), threads %d: points %.3f s, points+motion %.3f s, "
					             "rows (points+motion+scatter) %.3f s, sums %.3f s, sums at e^A = 1 %.3f s; "
					             "per point (wall us): points %.3f motion %.3f scatter %.3f sums %.3f e^A %.3f\n",
					             item.c_str(), bare.size(), inside, omp_get_max_threads(), tPoints, tMotion, tRows, tSums, tUnit,
					             1e6*tPoints/double( bare.size() ), 1e6*( tMotion - tPoints )/double( bare.size() ),
					             1e6*( tRows - tMotion )/double( bare.size() ), 1e6*tSums/double( bare.size() ),
					             1e6*( tSums - tUnit )/double( bare.size() ) );
				}
				// PROBE: the same variant at MEQ_PROBE_THREADS' counts, at this
				// state, its bits hashed as the line below hashes them.
				if ( char const *counts = std::getenv( "MEQ_PROBE_THREADS" ); counts && readings.size() > 1 )
				{
					int const was = omp_get_max_threads();
					std::stringstream list( counts );
					std::string one;
					while ( std::getline( list, one, ',' ) )
					{
						omp_set_num_threads( std::atoi( one.c_str() ) );
						std::vector<mfem::Vector> again;
						fill( again, moments );
						std::vector<PlasmaPoint> againPoints;
						MomentMotion againMotion;
						auto const t0 = std::chrono::steady_clock::now();
						assembleRows( &rule, again, againPoints, againMotion );
						std::vector<double> const againValues = contentMomentsOn( againPoints, false );
						double const took = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
						ContentSystem::Evaluation ea;
						system.evaluate( againValues, contentEntries, ea, false );
						std::uint64_t hash = 1469598103934665603ull;
						for ( std::vector<double> const *v : { &ea.residual } )
							for ( double x : *v )
							{
								std::uint64_t bits;
								std::memcpy( &bits, &x, sizeof bits );
								hash = ( hash ^ bits )*1099511628211ull;
							}
						std::uint64_t first = 1469598103934665603ull;
						for ( double x : readings.back().residual )
						{
							std::uint64_t bits;
							std::memcpy( &bits, &x, sizeof bits );
							first = ( first ^ bits )*1099511628211ull;
						}
						std::printf( "PROBE threads %s rule %s: %.2f s, rows' bits %016llx against %016llx: %s\n",
						             one.c_str(), item.c_str(), took, static_cast<unsigned long long>( hash ),
						             static_cast<unsigned long long>( first ), hash == first ? "same" : "DIFFER" );
					}
					omp_set_num_threads( was );
				}
				// PROBE: the Jacobian's exactness, MEQ_PROBE_FD = eps: the
				// moments at the state scaled by 1 +- eps, the labels held,
				// against the rows along the state (motion included).
				// MEQ_PROBE_FD_RANDOM: along the state with each entry's sign
				// drawn (a fixed hash of its index) instead, so that the
				// direction is not the state's own. MEQ_PROBE_FD_SKIP_FIRST:
				// not the reference variant.
				if ( char const *fd = std::getenv( "MEQ_PROBE_FD" );
				     fd && !( std::getenv( "MEQ_PROBE_FD_SKIP_FIRST" ) && readings.size() == 1 ) )
				{
					for ( int pass = 0; pass < ( std::getenv( "MEQ_PROBE_FD_RANDOM" ) ? 2 : 1 ); ++pass )
					{
					bool const randomSigns = pass == 1;
					mfem::Vector direction( state );
					if ( randomSigns )
						for ( int i = 0; i < direction.Size(); ++i )
						{
							std::uint64_t h = static_cast<std::uint64_t>( i )*0x9e3779b97f4a7c15ull;
							h ^= h >> 31;
							h *= 0xbf58476d1ce4e5b9ull;
							h ^= h >> 29;
							if ( h & 1u )
								direction( i ) = -direction( i );
						}
					std::stringstream fdList( fd );
					std::string epsText;
					while ( std::getline( fdList, epsText, ';' ) )
					{
						double const eps = std::atof( epsText.c_str() );
						mfem::Vector plus( state ), minus( state );
						plus.Add( eps, direction );
						minus.Add( -eps, direction );
						std::vector<PlasmaPoint> plusPoints, minusPoints;
						momentPoints( plus, plusPoints, nullptr, &rule );
						momentPoints( minus, minusPoints, nullptr, &rule );
						std::vector<double> const up = contentMomentsOn( plusPoints, false );
						std::vector<double> const down = contentMomentsOn( minusPoints, false );
						double worst = 0.0, scale = 0.0, valueScale = 0.0;
						std::size_t at = 0;
						for ( std::size_t mm = 0; mm < moments; ++mm )
						{
							double const exact = dot( rows[ mm ], direction );
							double const diff = std::abs( ( up[ mm ] - down[ mm ] )/( 2.0*eps ) - exact );
							scale = std::max( scale, std::abs( exact ) );
							valueScale = std::max( valueScale, std::abs( values[ mm ] ) );
							if ( diff > worst )
							{
								worst = diff;
								at = mm;
							}
						}
						std::printf( "PROBE %s rule %s eps %.1e: |fd - rows.x| %.3e of max|rows.x| (%.3e of max|mu|), "
						             "worst at moment %zu (set %zu, knot dof %zu); points %zu / %zu\n",
						             randomSigns ? "fd-random" : "fd", item.c_str(), eps, worst/scale, worst/valueScale, at, at/count, at % count,
						             plusPoints.size(), minusPoints.size() );
					}
					}
				}
				// The first variant's moments, and q f_m at MEQ_PROBE_X's points,
				// to MEQ_PROBE_DUMP: the line form's comparison.
				char const *dumpPath = std::getenv( "MEQ_PROBE_DUMP" );
				if ( dumpPath && readings.size() == 1 )
				{
					std::FILE *dump = std::fopen( dumpPath, "w" );
					for ( std::size_t t = 0; t < species; ++t )
						std::fprintf( dump, "SPECIES %zu %s\n", t, content->species()[ t ].name.c_str() );
					std::fprintf( dump, "SPAN %.17e\n", labels.span() );
					for ( std::size_t mm = 0; mm < moments; ++mm )
						std::fprintf( dump, "MU %zu %zu %.17e\n", mm/count, mm % count, values[ mm ] );
					if ( char const *xs = std::getenv( "MEQ_PROBE_X" ) )
					{
						std::stringstream xl( xs );
						std::string one;
						std::vector<std::size_t> index;
						std::vector<double> value, slope;
						while ( std::getline( xl, one, ',' ) )
						{
							double const x = std::atof( one.c_str() );
							system.momentWeightsAt( x, index, value, slope );
							std::fprintf( dump, "QF %.17e", x );
							for ( std::size_t i = 0; i < index.size(); ++i )
								std::fprintf( dump, " %zu %.17e", index[ i ], value[ i ] );
							std::fprintf( dump, "\n" );
						}
					}
					std::fclose( dump );
				}
			}
			std::printf( "PROBE shipped %zu points\n", points.size() );
			Reading const &ref = readings.front();
			for ( Reading const &r : readings )
			{
				// The rows' and d/dx's bits, hashed: the same at every thread
				// count. // PROBE
				std::uint64_t hash = 1469598103934665603ull;
				for ( std::vector<double> const *v : { &r.residual, &r.along, &r.labels } )
					for ( double x : *v )
					{
						std::uint64_t bits;
						std::memcpy( &bits, &x, sizeof bits );
						hash = ( hash ^ bits )*1099511628211ull;
					}
				std::printf( "PROBE rule %s: %zu points, %.2f s, bits %016llx;", r.name.c_str(), r.points, r.seconds,
				             static_cast<unsigned long long>( hash ) );
				for ( std::size_t b = 0; b < system.blocks(); ++b )
				{
					double big[ 4 ] = {}, moved[ 4 ] = {};
					for ( std::size_t i = 0; i < blockSize; ++i )
					{
						std::size_t const at = b*blockSize + i;
						big[ 0 ] = std::max( big[ 0 ], std::abs( system.rightHandSide()[ at ] ) );
						moved[ 0 ] = std::max( moved[ 0 ], std::abs( r.residual[ at ] - ref.residual[ at ] ) );
						big[ 1 ] = std::max( big[ 1 ], std::abs( ref.along[ at ] ) );
						moved[ 1 ] = std::max( moved[ 1 ], std::abs( r.along[ at ] - ref.along[ at ] ) );
						big[ 2 ] = std::max( big[ 2 ], std::abs( ref.labels[ at ] ) );
						moved[ 2 ] = std::max( moved[ 2 ], std::abs( r.labels[ at ] - ref.labels[ at ] ) );
						big[ 3 ] = std::max( big[ 3 ], std::abs( ref.labels[ k + at ] ) );
						moved[ 3 ] = std::max( moved[ 3 ], std::abs( r.labels[ k + at ] - ref.labels[ k + at ] ) );
					}
					// The label rows: the value functions of psi_N's first and
					// last knots. // PROBE
					std::size_t const inner = b*blockSize, outer = b*blockSize + blockSize - 2;
					std::printf( " b%zu %.2e %.2e %.2e %.2e [in %.2e out %.2e];", b, moved[ 0 ]/big[ 0 ],
					             moved[ 1 ]/big[ 1 ], moved[ 2 ]/big[ 2 ], moved[ 3 ]/big[ 3 ],
					             std::abs( r.residual[ inner ] - ref.residual[ inner ] )/big[ 0 ],
					             std::abs( r.residual[ outer ] - ref.residual[ outer ] )/big[ 0 ] );
				}
				// The moments at e^A = 1 against the reference's: the rule on a
				// polynomial in Psi alone, the worst moment and its fit knot. // PROBE
				{
					double big = 0.0, worst = 0.0;
					std::size_t at = 0;
					for ( std::size_t mm = 0; mm < moments; ++mm )
						big = std::max( big, std::abs( ref.unit[ mm ] ) );
					for ( std::size_t mm = 0; mm < moments; ++mm )
						if ( std::abs( r.unit[ mm ] - ref.unit[ mm ] ) > worst )
						{
							worst = std::abs( r.unit[ mm ] - ref.unit[ mm ] );
							at = mm;
						}
					std::printf( " unit %.2e at moment %zu (set %zu, entry %zu of %zu)", worst/big, at, at/count,
					             at % count, count );
				}
				std::printf( "\n" );
			}
			std::fflush( stdout );
			if ( std::getenv( "MEQ_PROBE_ONCE" ) ) // PROBE
			{
				unsetenv( "MEQ_PROBE_MOMENT_RULES" );
				unsetenv( "MEQ_PROBE_PARTS" );
			}
		}
		step.rowsOfMoments = e.dMoments;
		step.fullMatrix = e.dUnknowns;
		step.rows.resize( k );
		step.againstAxis.assign( k, 0.0 );
		step.againstBoundary.assign( k, 0.0 );
		step.againstKnot.assign( knots, std::vector<double>( k, 0.0 ) );
		// Threaded over the rows, each its own: A's row j, the state's row j
		// (moments() vectors of the state's size each), and its borders.
		std::vector<mfem::real_t const *> momentData;
		for ( mfem::Vector const &row : momentRows )
			momentData.push_back( row.HostRead() );
		for ( std::size_t j = 0; j < k; ++j )
		{
			step.rows[ j ].SetSize( n );
			step.rows[ j ].UseDevice( false );
		}
		MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
		for ( long jl = 0; jl < static_cast<long>( k ); ++jl )
		{
			std::size_t const j = static_cast<std::size_t>( jl );
			for ( std::size_t mm = 0; mm < moments; ++mm )
			{
				double const c = e.dMoments[ j*moments + mm ];
				if ( c == 0.0 )
					continue;
				double const *const du = dMomentDU.data() + mm*k;
				for ( std::size_t i = 0; i < k; ++i )
					step.fullMatrix[ j*k + i ] += c*du[ i ];
			}
			mfem::real_t *const row = step.rows[ j ].GetData();
			std::fill( row, row + n, mfem::real_t( 0 ) );
			for ( std::size_t mm = 0; mm < moments; ++mm )
			{
				double const c = e.dMoments[ j*moments + mm ];
				if ( c == 0.0 )
					continue;
				mfem::real_t const *const from = momentData[ mm ];
				for ( int i = 0; i < n; ++i )
					row[ i ] += static_cast<mfem::real_t>( c )*from[ i ];
				step.againstAxis[ j ] += c*axis[ mm ];
				step.againstBoundary[ j ] += c*boundary[ mm ];
				for ( std::size_t q = 0; q < knots; ++q )
					step.againstKnot[ q ][ j ] += c*knot[ q ][ mm ];
			}
		}
		// B ON ITS SUPPORT, which every contraction with it reads (rowTable()):
		// threaded over the rows, each its own.
		step.rowSupport = rowSupportOf( step.rows );
		{
			std::size_t const m = step.rowSupport.size();
			step.rowValues.assign( k*m, 0.0 );
			MEQ_OMP( parallel for schedule( static ) if ( ::meq::hostLoopsAreSafe() ) )
			for ( long jl = 0; jl < static_cast<long>( k ); ++jl )
			{
				std::size_t const j = static_cast<std::size_t>( jl );
				mfem::real_t const *const row = step.rows[ j ].GetData();
				double *const into = step.rowValues.data() + j*m;
				for ( std::size_t i = 0; i < m; ++i )
					into[ i ] = static_cast<double>( row[ step.rowSupport[ i ] ] );
			}
		}
		// THE ELECTRONS' MOMENTS' CHAIN, an output's (contentElectronsDirection()):
		// the same fold with the electrons' derivatives, threaded over their
		// rows, each its own.
		step.electronOfMoments = e.dElectronMoments;
		step.electronOfUnknowns = e.dElectronUnknowns;
		step.electronRows.resize( blockSize );
		step.electronAxis.assign( blockSize, 0.0 );
		step.electronBoundary.assign( blockSize, 0.0 );
		step.electronKnot.assign( knots, std::vector<double>( blockSize, 0.0 ) );
		for ( std::size_t j = 0; j < blockSize; ++j )
		{
			step.electronRows[ j ].SetSize( n );
			step.electronRows[ j ].UseDevice( false );
		}
		MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
		for ( long jl = 0; jl < static_cast<long>( blockSize ); ++jl )
		{
			std::size_t const j = static_cast<std::size_t>( jl );
			mfem::real_t *const row = step.electronRows[ j ].GetData();
			std::fill( row, row + n, mfem::real_t( 0 ) );
			for ( std::size_t mm = 0; mm < moments; ++mm )
			{
				double const c = e.dElectronMoments[ j*moments + mm ];
				if ( c == 0.0 )
					continue;
				double const *const du = dMomentDU.data() + mm*k;
				for ( std::size_t i = 0; i < k; ++i )
					step.electronOfUnknowns[ j*k + i ] += c*du[ i ];
				mfem::real_t const *const from = momentData[ mm ];
				for ( int i = 0; i < n; ++i )
					row[ i ] += static_cast<mfem::real_t>( c )*from[ i ];
				step.electronAxis[ j ] += c*axis[ mm ];
				step.electronBoundary[ j ] += c*boundary[ mm ];
				for ( std::size_t q = 0; q < knots; ++q )
					step.electronKnot[ q ][ j ] += c*knot[ q ][ mm ];
			}
		}
		step.aLu = step.fullMatrix;
		luFactor( step.aLu, k, step.aPivot, "the content rows' Jacobian in their unknowns" );
		lap( 4 );
		++contentStateValue.stepsPrepared;
		contentStateValue.stepSeconds +=
			std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
	}

	std::vector<double> GradShafranovSolver::contentVt( ContentStep const &step, mfem::Vector const &z ) const
	{
		// V^T z = -A^-1 ( B z ): the unknowns' motion with the state, the rows held.
		std::vector<double> const bz = rowDots( step.rowSupport, step.rowValues, step.size, z );
		std::vector<double> v = luSolve( step.aLu, step.aPivot, bz );
		for ( double &x : v )
			x = -x;
		return v;
	}

	std::vector<double> GradShafranovSolver::contentChain( ContentStep const &step,
	                                                       std::vector<double> const &dRows ) const
	{
		// du/dp = -A^-1 d( rows )/dp.
		std::vector<double> v = luSolve( step.aLu, step.aPivot, dRows );
		for ( double &x : v )
			x = -x;
		return v;
	}

	void GradShafranovSolver::factorContentStep( ContentStep &step ) const
	{
		std::size_t const k = step.size;
		step.lu.assign( k*k, 0.0 );
		// B Y, every row against every solved column at once (rowTable()),
		// then each column of V^T Y = -A^-1 B Y as contentVt() takes it.
		std::vector<mfem::Vector const *> solved;
		for ( std::size_t j = 0; j < k; ++j )
			solved.push_back( &step.solved[ j ] );
		std::vector<double> by( k*k );
		rowTable( step.rowSupport, step.rowValues, k, solved, by.data() );
		for ( std::size_t j = 0; j < k; ++j )
		{
			std::vector<double> bz( k );
			for ( std::size_t i = 0; i < k; ++i )
				bz[ i ] = by[ i*k + j ];
			std::vector<double> column = luSolve( step.aLu, step.aPivot, bz );
			for ( std::size_t i = 0; i < k; ++i )
				step.lu[ i*k + j ] = -column[ i ] + ( i == j ? 1.0 : 0.0 );
		}
		luFactor( step.lu, k, step.pivot, "the content rows' correction I + V^T J^-1 C" );
	}

	void GradShafranovSolver::correctWithContent( ContentStep const &step, mfem::Vector &z,
	                                              std::vector<double> const *chain ) const
	{
		// ( J + C V^T )^-1 r = z - Y S^-1 V^T z, and its columns' chain
		// ( J + C V^T )^-1 C u = Y S^-1 u.
		countedHostReadWrite( z, __LINE__ );
		std::vector<double> u = contentVt( step, z );
		for ( double &v : u )
			v = -v;
		if ( chain )
			for ( std::size_t i = 0; i < u.size(); ++i )
				u[ i ] += ( *chain )[ i ];
		std::vector<double> const t = luSolve( step.lu, step.pivot, u );
		addColumns( { &z }, step.solved, { &t }, false );
	}

	/*
	 * THE UNKNOWNS' COLUMNS' FACE TERM under a reaction-following tau: at a
	 * face point, d( dF/dpsi )/du_k for every entry, the source's exact
	 * derivatives of dF/dpsi in N, N', N'' and omega's three against the
	 * basis's three levels. Gated by the support where the cut rule does not
	 * apply; where it does, the face term gates by the rule's classification
	 * and reads the inside value (addReactionFaceColumns()).
	 */
	std::function<bool( double, double, double, double * )> GradShafranovSolver::contentFaceColumns(
		std::vector<std::size_t> const &offset ) const
	{
		ContentSource *const content = contentSource();
		ContentSystem const *const system = contentSystemValue.get();
		Labels const labels = labelsOf( *content );
		bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		return [ content, system, labels, faceCut, offset ]( double radius, double z, double psi, double *g )
		{
			std::fill( g, g + offset.back(), 0.0 );
			if ( !faceCut && !content->insidePlasma( radius, z, psi ) )
				return true;
			double const x = labels.normalised( psi );
			std::array<double, 3*maxSpecies> dN{};
			std::array<double, 3> dOmega{};
			content->unknownDerivativesOfDFdPsi( radius, z, psi, dN.data(), dOmega.data() );
			thread_local EntryWeights shared, own;
			system->basis().basisAt( x, shared.index, shared.value, shared.slope, &shared.curvature );
			for ( std::size_t b = 0; b < system->ions().size(); ++b )
			{
				EntryWeights const &e = weightsOf( *content, system->basis(), b, x, true, shared, own );
				for ( std::size_t i = 0; i < e.index.size(); ++i )
					g[ offset[ b ] + e.index[ i ] ] += dN[ 3*b ]*e.value[ i ] + dN[ 3*b + 1 ]*e.slope[ i ]
					                                   + dN[ 3*b + 2 ]*e.curvature[ i ];
			}
			EntryWeights const &e = weightsOf( *content, system->basis(), system->omegaBlock(), x, true, shared, own );
			std::size_t const w = offset[ system->omegaBlock() ];
			for ( std::size_t i = 0; i < e.index.size(); ++i )
				g[ w + e.index[ i ] ] += dOmega[ 0 ]*e.value[ i ] + dOmega[ 1 ]*e.slope[ i ]
				                         + dOmega[ 2 ]*e.curvature[ i ];
			return true;
		};
	}

	void GradShafranovSolver::refreshContentAt( mfem::Vector const &state )
	{
		if ( contentSource() != nullptr )
			refreshContent( state );
	}

	/*
	 * THE INPUTS' MOTION OF THE ROWS AT FIXED STATE AND UNKNOWNS: the moments
	 * enter with a minus sign (the rows are A( u ) - b), and the tables move
	 * the moments through e^A, d mu_m = int q f_m e^A dA, dA = Sum_r
	 * dA/dT_r dT_r.
	 */
	std::vector<double> GradShafranovSolver::contentInputRows( mfem::Vector const &state, ContentStep const &step,
	                                                           ContentDirection const &direction )
	{
		ContentSystem const &system = *contentSystemValue;
		std::size_t const k = system.size(), blockSize = system.blockSize();
		std::vector<double> dRows( k, 0.0 );

		if ( !direction.contents.empty() )
		{
			if ( direction.contents.size() != system.ions().size() )
				throw std::invalid_argument( "meq::GradShafranovSolver: a content direction is one an ion" );
			for ( std::size_t b = 0; b < direction.contents.size(); ++b )
			{
				if ( direction.contents[ b ].empty() )
					continue;
				if ( direction.contents[ b ].size() != blockSize )
					throw std::invalid_argument( "meq::GradShafranovSolver: a content direction is one moment a "
					                             "basis function" );
				// A tied row's right-hand side is zero (innerSlopeTie()):
				// MaNTA's moments do not move it.
				for ( std::size_t i = 0; i < blockSize; ++i )
					if ( !system.tiedRow( b*blockSize + i ) )
						dRows[ b*blockSize + i ] -= direction.contents[ b ][ i ];
			}
		}
		if ( !direction.angularMomentum.empty() )
		{
			if ( direction.angularMomentum.size() != blockSize )
				throw std::invalid_argument( "meq::GradShafranovSolver: the angular momentum's direction is one "
				                             "moment a basis function" );
			std::vector<double> const moved = system.angularMomentumRows( direction.angularMomentum ); // PROBE
			for ( std::size_t i = 0; i < blockSize; ++i )
				if ( !system.tiedRow( system.omegaBlock()*blockSize + i ) )
					dRows[ system.omegaBlock()*blockSize + i ] += moved[ i ];
		}

		std::vector<double> const dMu = contentTableMoments( state, direction );
		if ( dMu.empty() )
			return dRows;
		std::size_t const moments = system.moments();
		for ( std::size_t j = 0; j < k; ++j )
			for ( std::size_t mm = 0; mm < moments; ++mm )
				dRows[ j ] += step.rowsOfMoments[ j*moments + mm ]*dMu[ mm ];
		return dRows;
	}

	std::vector<double> GradShafranovSolver::contentTableMoments( mfem::Vector const &state,
	                                                              ContentDirection const &direction )
	{
		ContentSource *const content = contentSource();
		ContentSystem const &system = *contentSystemValue;
		Labels const labels = labelsOf( *content );
		std::size_t const count = system.momentCount();
		std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
		if ( direction.tableDirection.size() != offsets.back() )
			throw std::invalid_argument( "meq::GradShafranovSolver: the tables' direction is not their entries' count" );
		bool const tablesMove = std::any_of( direction.tableDirection.begin(), direction.tableDirection.end(),
		                                     []( double d ) { return d != 0.0; } );
		if ( !tablesMove )
			return {};
		std::vector<PlasmaPoint> points;
		momentPoints( state, points );
		std::vector<double> dMu( system.moments(), 0.0 );
		// Threaded over the points in fixed chunks summed in order, so the
		// bits do not move with the thread count.
		chunkedSum( points.size(), dMu.size(), dMu.data(), [ & ]( std::size_t i, double *into )
		{
			PlasmaPoint const &p = points[ i ];
			if ( !content->insidePlasma( p.radius, p.z, p.psi ) || !inBand( labels.normalised( p.psi ) ) )
				return;
			thread_local std::vector<double> value, slope;
			thread_local TableWeights weights;
			value.resize( count );
			slope.resize( count );
			ContentSource::PointReading reading;
			double const x = labels.normalised( p.psi );
			content->read( p.radius, x, reading );
			// dT_r at the point, each species' temperature along the direction.
			std::array<double, maxSpecies> dT{};
			for ( std::size_t r = 0; r < system.speciesCount(); ++r )
				for ( std::size_t tb = 0; tb < direction.tables.size(); ++tb )
				{
					weights.clear();
					content->species()[ r ].temperature->tableWeights( x, *direction.tables[ tb ], 1.0, 0.0, weights );
					for ( std::size_t w = 0; w < weights.size(); ++w )
						dT[ r ] += weights[ w ].value*direction.tableDirection[ offsets[ tb ] + weights[ w ].entry ];
				}
			system.momentWeightsAt( x, p.piece, value.data(), slope.data() );
			double const r2 = p.radius*p.radius;
			for ( std::size_t t = 0; t < system.speciesCount(); ++t )
			{
				double change = 0.0;
				for ( std::size_t r = 0; r < system.speciesCount(); ++r )
					change += reading.dAdT[ t ][ r ]*dT[ r ];
				if ( change == 0.0 )
					continue;
				double const w = p.weight*twoPi*p.radius*std::exp( reading.a[ t ] )*change;
				for ( std::size_t m = 0; m < count; ++m )
				{
					into[ ( 2*t )*count + m ] += w*value[ m ];
					into[ ( 2*t + 1 )*count + m ] += w*r2*value[ m ];
				}
			}
		} );
		return dMu;
	}

	std::vector<double> GradShafranovSolver::contentParameterChain( mfem::Vector const &state,
	                                                                ContentStep const &step,
	                                                                ContentDirection const &direction )
	{
		return contentChain( step, contentInputRows( state, step, direction ) );
	}

	void GradShafranovSolver::applyContentDirection( mfem::Vector const &state, ContentDirection const &direction,
	                                                 mfem::Vector &out )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: no content system" );
		std::shared_ptr<ContentStep const> const step = contentStepAt( state );
		out.SetSize( state.Size() );
		out = 0.0;
		std::vector<mfem::Vector *> one{ &out };

		// The tables' direct part, the unknowns held: dR/dT's own columns.
		if ( !direction.tables.empty() )
		{
			requireTableDerivative( "applyContentDirection" );
			std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
			if ( direction.tableDirection.size() != offsets.back() )
				throw std::invalid_argument( "meq::GradShafranovSolver::applyContentDirection: the tables' "
				                             "direction is not their entries' count" );
			if ( !addTableColumns( state, direction.tables, offsets, { direction.tableDirection }, one ) )
				throw std::logic_error( "meq::GradShafranovSolver::applyContentDirection: the source refused its "
				                        "table derivatives" );
		}

		// The unknowns' chain, C du.
		std::vector<double> const du = contentParameterChain( state, *step, direction );
		for ( std::size_t i = 0; i < du.size(); ++i )
			if ( du[ i ] != 0.0 )
				out.Add( du[ i ], step->columns[ i ] );
	}

	std::vector<double> GradShafranovSolver::contentEntriesDirection( mfem::Vector const &state,
	                                                                  mfem::Vector const &dx, double dAxis,
	                                                                  double dBoundary,
	                                                                  std::vector<double> const &dKnots,
	                                                                  ContentDirection const &direction )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentEntriesDirection: no content system" );
		if ( dx.Size() != state.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentEntriesDirection: the state direction is "
			                             "not state-sized" );
		std::shared_ptr<ContentStep const> const step = contentStepAt( state );
		// du = -A^-1 ( B dx + the borders' + the inputs' ).
		std::vector<double> dRows( step->size, 0.0 );
		for ( std::size_t j = 0; j < step->size; ++j )
			dRows[ j ] = dot( step->rows[ j ], dx ) + step->againstAxis[ j ]*dAxis
			             + step->againstBoundary[ j ]*dBoundary;
		if ( !dKnots.empty() )
		{
			if ( dKnots.size() != step->againstKnot.size() )
				throw std::invalid_argument( "meq::GradShafranovSolver::contentEntriesDirection: "
				                             + std::to_string( dKnots.size() ) + " gauge knots' motion, where the "
				                             "solve has " + std::to_string( step->againstKnot.size() ) );
			for ( std::size_t q = 0; q < dKnots.size(); ++q )
				for ( std::size_t j = 0; j < step->size; ++j )
					dRows[ j ] += step->againstKnot[ q ][ j ]*dKnots[ q ];
		}
		std::vector<double> const inputs = contentInputRows( state, *step, direction );
		for ( std::size_t j = 0; j < step->size; ++j )
			dRows[ j ] += inputs[ j ];
		return contentChain( *step, dRows );
	}

	std::vector<double> GradShafranovSolver::contentElectronsDirection( mfem::Vector const &state,
	                                                                    mfem::Vector const &dx, double dAxis,
	                                                                    double dBoundary,
	                                                                    std::vector<double> const &dKnots,
	                                                                    ContentDirection const &direction,
	                                                                    std::vector<double> const &unknowns )
	{
		if ( contentSource() == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::contentElectronsDirection: no content system" );
		if ( dx.Size() != state.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentElectronsDirection: the state direction "
			                             "is not state-sized" );
		std::shared_ptr<ContentStep const> const step = contentStepAt( state );
		std::size_t const k = step->size, rows = step->electronRows.size();
		if ( unknowns.size() != k )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentElectronsDirection: "
			                             + std::to_string( unknowns.size() ) + " unknowns' motion, where the rows "
			                             "have " + std::to_string( k ) );
		if ( !dKnots.empty() && dKnots.size() != step->electronKnot.size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::contentElectronsDirection: "
			                             + std::to_string( dKnots.size() ) + " gauge knots' motion, where the solve "
			                             "has " + std::to_string( step->electronKnot.size() ) );
		std::vector<double> const dMu = contentTableMoments( state, direction );
		std::size_t const moments = dMu.empty() ? 0 : dMu.size();
		std::vector<double> out( rows, 0.0 );
		// Threaded over the electrons' rows, each its own entry; the host's
		// copy of dx made valid once, before the threads read it.
		dx.HostRead();
		MEQ_OMP( parallel for schedule( dynamic ) if ( ::meq::hostLoopsAreSafe() ) )
		for ( long jl = 0; jl < static_cast<long>( rows ); ++jl )
		{
			std::size_t const j = static_cast<std::size_t>( jl );
			double d = dot( step->electronRows[ j ], dx ) + step->electronAxis[ j ]*dAxis
			           + step->electronBoundary[ j ]*dBoundary;
			for ( std::size_t q = 0; q < dKnots.size(); ++q )
				d += step->electronKnot[ q ][ j ]*dKnots[ q ];
			for ( std::size_t i = 0; i < k; ++i )
				d += step->electronOfUnknowns[ j*k + i ]*unknowns[ i ];
			for ( std::size_t mm = 0; mm < moments; ++mm )
				d += step->electronOfMoments[ j*moments + mm ]*dMu[ mm ];
			out[ j ] = d;
		}
		return out;
	}

	GradShafranovSolver::ContentProfiles GradShafranovSolver::contentUnknownProfiles(
		std::vector<double> const &unknowns ) const
	{
		if ( !contentSystemValue )
			throw std::logic_error( "meq::GradShafranovSolver::contentUnknownProfiles: no content system" );
		ContentProfiles out;
		for ( std::size_t b = 0; b < contentSystemValue->ions().size(); ++b )
			out.prefactors.push_back( contentSystemValue->prefactor( b, unknowns ) );
		out.rotation = contentSystemValue->rotation( unknowns );
		return out;
	}

	GradShafranovSolver::SourceMotion GradShafranovSolver::inputSourceMotion(
		ContentDirection const &direction, std::vector<double> const &unknownsDirection ) const
	{
		if ( !reactionStabilization )
			return {};
		bool const faceCut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		Source const *const source = nonlinearSource;
		ContentSource const *const content = contentSource();
		std::vector<std::size_t> const offsets = tableEntryOffsets( direction.tables );
		if ( direction.tableDirection.size() != offsets.back() )
			throw std::invalid_argument( "meq::GradShafranovSolver::inputSourceMotion: the tables' direction is not "
			                             "their entries' count" );
		bool const unknownsMove = std::any_of( unknownsDirection.begin(), unknownsDirection.end(),
		                                       []( double d ) { return d != 0.0; } );
		if ( unknownsMove && content == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::inputSourceMotion: the unknowns are a content "
			                        "source's, and this solver has none" );
		ContentProfiles const du = unknownsMove ? contentUnknownProfiles( unknownsDirection ) : ContentProfiles{};
		std::vector<SplineProfile const *> const tables = direction.tables;
		std::vector<double> const tableDirection = direction.tableDirection;
		ContentSystem const *const system = contentSystemValue.get();
		return [ source, content, system, faceCut, offsets, tables, tableDirection, du, unknownsDirection ](
			double radius, double z, double psi )
		{
			double out = 0.0;
			if ( !tables.empty() )
			{
				thread_local std::vector<TableDerivative> local;
				bool const answered = faceCut
					? source->tableDerivativesOfDFdPsiInsidePlasma( radius, z, psi, tables, local )
					: source->tableDerivativesOfDFdPsi( radius, z, psi, tables, local );
				if ( !answered )
					throw std::logic_error( "meq::GradShafranovSolver::inputSourceMotion: the source gives no "
					                        "Source::tableDerivativesOfDFdPsi()" );
				for ( TableDerivative const &one : local )
					out += one.value*tableDirection[ offsets[ one.table ] + one.entry ];
			}
			// The unknowns: the inside value where the cut rule applies, gated
			// by the support where it does not.
			if ( !du.rotation || ( !faceCut && !content->insidePlasma( radius, z, psi ) ) )
				return out;
			double const span = content->normalisation() - content->boundaryNormalisation();
			double const x = ( psi - content->boundaryNormalisation() )/span;
			std::array<double, 3*maxSpecies> dN{};
			std::array<double, 3> dOmega{};
			content->unknownDerivativesOfDFdPsi( radius, z, psi, dN.data(), dOmega.data() );
			// The curvature as dF/dpsi reads it: the continuous one under the
			// face term's meq::ContinuousCurvature (curvatureLevel()). Past a
			// label a profile is extended past, the extension's tangent along
			// the direction: its weights in the entries (weightsOf()).
			std::size_t const blockSize = system->blockSize();
			thread_local EntryWeights shared, own;
			auto along = [ & ]( std::size_t block, Profile const &direction, double const *d )
			{
				if ( content->readsTableAt( block, x ) )
					return d[ 0 ]*direction( x ) + d[ 1 ]*direction.prime( x ) + d[ 2 ]*curvatureLevel( direction, x );
				EntryWeights const &e = weightsOf( *content, system->basis(), block, x, true, shared, own );
				double total = 0.0;
				for ( std::size_t i = 0; i < e.index.size(); ++i )
					total += unknownsDirection[ block*blockSize + e.index[ i ] ]
					         *( d[ 0 ]*e.value[ i ] + d[ 1 ]*e.slope[ i ] + d[ 2 ]*e.curvature[ i ] );
				return total;
			};
			for ( std::size_t b = 0; b < du.prefactors.size(); ++b )
				out += along( b, *du.prefactors[ b ], dN.data() + 3*b );
			out += along( du.prefactors.size(), *du.rotation, dOmega.data() );
			return out;
		};
	}

	void GradShafranovSolver::factorBorderedStep( ContentStep &step )
	{
		// The Schur complement A - B J^-1 C on the unknowns, B J^-1 C on B's
		// support (rowTable()).
		std::size_t const k = step.size;
		std::vector<mfem::Vector const *> solved;
		for ( std::size_t j = 0; j < k; ++j )
			solved.push_back( &step.solved[ j ] );
		std::vector<double> by( k*k );
		rowTable( step.rowSupport, step.rowValues, k, solved, by.data() );
		step.small.assign( k*k, 0.0 );
		for ( std::size_t j = 0; j < k; ++j )
			for ( std::size_t c = 0; c < k; ++c )
				step.small[ j*k + c ] = step.fullMatrix[ j*k + c ] - by[ j*k + c ];
		// PROBE: MEQ_PROBE_STEP=3, the singular values of A and of S = A -
		// B J^-1 C with each column scaled by its unknown's block's largest
		// value, and S's least singular vector's largest entries.
		if ( char const *const probe = std::getenv( "MEQ_PROBE_STEP" ); probe && std::atoi( probe ) >= 3 )
		{
			std::size_t const blockSize = contentSystemValue->blockSize();
			std::vector<double> colScale( k, 1.0 );
			for ( std::size_t b = 0; b * blockSize < k; ++b )
			{
				double largest = 0.0;
				for ( std::size_t i = 0; i < blockSize && b*blockSize + i < k; i += 2 )
					largest = std::max( largest, std::abs( contentEntries[ b*blockSize + i ] ) );
				for ( std::size_t i = 0; i < blockSize && b*blockSize + i < k; ++i )
					colScale[ b*blockSize + i ] = largest > 0.0 ? largest : 1.0;
			}
			for ( int which = 0; which < 2; ++which )
			{
				std::vector<double> const &m = which == 0 ? step.fullMatrix : step.small;
				Eigen::MatrixXd a( k, k );
				for ( std::size_t j = 0; j < k; ++j )
				{
					double rowMax = 0.0;
					for ( std::size_t c = 0; c < k; ++c )
						rowMax = std::max( rowMax, std::abs( m[ j*k + c ]*colScale[ c ] ) );
					for ( std::size_t c = 0; c < k; ++c )
						a( j, c ) = m[ j*k + c ]*colScale[ c ]/( rowMax > 0.0 ? rowMax : 1.0 );
				}
				Eigen::JacobiSVD<Eigen::MatrixXd> svd( a, Eigen::ComputeFullV );
				Eigen::VectorXd const &sv = svd.singularValues();
				std::printf( "PROBE content %s: singular values (rows and columns scaled) %.3e ... %.3e %.3e %.3e",
				             which == 0 ? "A" : "S", sv( 0 ), sv( k - 3 ), sv( k - 2 ), sv( k - 1 ) );
				Eigen::VectorXd const v = svd.matrixV().col( static_cast<Eigen::Index>( k - 1 ) );
				std::vector<std::size_t> order( k );
				for ( std::size_t i = 0; i < k; ++i )
					order[ i ] = i;
				std::partial_sort( order.begin(), order.begin() + 6, order.end(),
				                   [ &v ]( std::size_t x, std::size_t y ) { return std::abs( v( x ) ) > std::abs( v( y ) ); } );
				std::printf( "; least vector:" );
				for ( std::size_t r = 0; r < 6; ++r )
				{
					std::size_t const i = order[ r ];
					std::printf( " [block %zu knot %zu %s] %+.3f", i/blockSize, ( i % blockSize )/2,
					             i % 2 == 0 ? "value" : "slope", v( static_cast<Eigen::Index>( i ) ) );
				}
				std::printf( "\n" );
			}
			// PROBE: knot 0's entries and A's columns there (each column's
			// 2-norm over the median column's, A unscaled): omega's value
			// column is int l_j f_0 Sum_t m_t N_t V_t, the R^2-weighted
			// coefficient that identifies omega from L.
			std::vector<double> norms( k, 0.0 );
			for ( std::size_t c = 0; c < k; ++c )
			{
				double sum = 0.0;
				for ( std::size_t j = 0; j < k; ++j )
					sum += step.fullMatrix[ j*k + c ]*step.fullMatrix[ j*k + c ];
				norms[ c ] = std::sqrt( sum );
			}
			std::size_t const omega = contentSystemValue->omegaBlock()*blockSize;
			std::printf( "PROBE content knot 0: N_D %.3e slope %.3e (knot 1 %.3e), omega %.3e slope %.3e (knot 1 %.3e);"
			             " |A col| N_D value %.3e slope %.3e, omega value %.3e slope %.3e, N_D knot 1 value %.3e,"
			             " omega knot 1 value %.3e\n",
			             contentEntries[ 0 ], contentEntries[ 1 ], contentEntries[ 2 ], contentEntries[ omega ],
			             contentEntries[ omega + 1 ], contentEntries[ omega + 2 ], norms[ 0 ], norms[ 1 ],
			             norms[ omega ], norms[ omega + 1 ], norms[ 2 ], norms[ omega + 2 ] );
			std::fflush( stdout );
		}
		// PROBE: MEQ_PROBE_PIN_KNOT0_SLOPE, every block's knot-0 slope held
		// where it is: its row replaced by n_p = 0 (and dropped from the
		// rows' residual in refreshContent()).
		if ( std::getenv( "MEQ_PROBE_PIN_KNOT0_SLOPE" ) )
		{
			std::size_t const blockSize = contentSystemValue->blockSize();
			for ( std::size_t p = 1; p < k; p += blockSize )
			{
				for ( std::size_t c = 0; c < k; ++c )
					step.small[ p*k + c ] = 0.0;
				step.small[ p*k + p ] = 1.0;
			}
		}
		luFactor( step.small, k, step.smallPivot, "the content rows' Schur complement A - B J^-1 C" );
	}

	void GradShafranovSolver::correctBordered( ContentStep const &step, mfem::Vector &z, std::vector<double> const &g,
	                                           std::vector<double> &n ) const
	{
		// [ J C; B A ][ y; n ] = [ J z; g ]: n = S^-1 ( g - B z ), y = z - J^-1 C n.
		std::size_t const k = step.size;
		countedHostReadWrite( z, __LINE__ );
		std::vector<double> rhs = rowDots( step.rowSupport, step.rowValues, k, z );
		for ( std::size_t j = 0; j < k; ++j )
			rhs[ j ] = ( g.empty() ? 0.0 : g[ j ] ) - rhs[ j ];
		if ( std::getenv( "MEQ_PROBE_PIN_KNOT0_SLOPE" ) ) // PROBE
			for ( std::size_t p = 1; p < k; p += contentSystemValue->blockSize() )
				rhs[ p ] = 0.0;
		n = luSolve( step.small, step.smallPivot, rhs );
		addColumns( { &z }, step.solved, { &n }, true );
	}

	void GradShafranovSolver::correctBordered( ContentStep const &step, std::vector<mfem::Vector *> const &z,
	                                           std::vector<std::vector<double> const *> const &g,
	                                           std::vector<std::vector<double> *> const &n ) const
	{
		// Every right-hand side's B z at once, each dot()'s (rowTable()); then each n as
		// the single form takes it; then every update in one pass.
		std::size_t const k = step.size, columns = z.size();
		std::vector<mfem::Vector const *> targets;
		for ( mfem::Vector *one : z )
		{
			countedHostReadWrite( *one, __LINE__ );
			targets.push_back( one );
		}
		std::vector<double> bz( k*columns );
		rowTable( step.rowSupport, step.rowValues, k, targets, bz.data() );
		std::vector<std::vector<double> const *> solved;
		for ( std::size_t m = 0; m < columns; ++m )
		{
			std::vector<double> rhs( k );
			for ( std::size_t j = 0; j < k; ++j )
				rhs[ j ] = ( g[ m ] == nullptr || g[ m ]->empty() ? 0.0 : ( *g[ m ] )[ j ] ) - bz[ j*columns + m ];
			if ( std::getenv( "MEQ_PROBE_PIN_KNOT0_SLOPE" ) ) // PROBE
				for ( std::size_t p = 1; p < k; p += contentSystemValue->blockSize() )
					rhs[ p ] = 0.0;
			*n[ m ] = luSolve( step.small, step.smallPivot, rhs );
			solved.push_back( n[ m ] );
		}
		addColumns( z, step.solved, solved, true );
	}

	void GradShafranovSolver::luFactorDense( std::vector<double> &a, std::size_t n, std::vector<std::size_t> &pivot )
	{
		luFactor( a, n, pivot, "a dense border system" );
	}

	std::vector<double> GradShafranovSolver::luSolveDense( std::vector<double> const &lu,
	                                                       std::vector<std::size_t> const &pivot,
	                                                       std::vector<double> const &b )
	{
		return luSolve( lu, pivot, b );
	}
}
