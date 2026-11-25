#include "meq/InverseBandField.hpp"

#include "mfem.hpp"

#include "meq/ConductorField.hpp"
#include "meq/PointLocator.hpp"
#include "meq/Threading.hpp"

#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

/*
 * LAPACK'S LU FOR THE BAND'S NEWTON, meq::lapackDenseSolver():
 * MFEM links LAPACK (MFEM_USE_LAPACK),
 * MKL's on this tree, and J's row-major storage is J transposed in LAPACK's
 * column-major, so it is factored as it lies and solved transposed.
 *
 * ON meq::InverseBandOptions::threads THREADS where MKL's layer is a
 * threaded one (MEQ_MKL_THREADED, set by CMake from MFEM's link line): the LU
 * is 66% to 90% of a band solve on one thread and BLAS-3 throughout, so it is the
 * one place MKL's threads pay (MEASUREMENTS.md M-582). They are set for these
 * calls alone, MKL_Set_Num_Threads_Local(), so MKL_NUM_THREADS=1 -- which
 * keeps PARDISO's and UMFPACK's small frontal calls off barriers -- still
 * holds everywhere else. Elsewhere the LU runs on the BLAS's own setting.
 */
extern "C"
{
	void dgetrf_( int *, int *, double *, int *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
	void dgetrs_( char *, int *, int *, double *, int *, int *, double *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
#ifdef MEQ_MKL_THREADED
	// The C entry point, mkl_service.h's. Its lower-case alias as a linker
	// symbol is the Fortran one, which takes a pointer.
	int MKL_Set_Num_Threads_Local( int );   // NOLINT(readability-identifier-naming): MKL's name
#endif
}

namespace
{
	/// LAPACK's LU, kept: dgetrf on J's transpose as it lies, dgetrs 'T'.
	class LapackDenseSolver : public meq::BandDenseSolver
	{
		public:
			explicit LapackDenseSolver( std::size_t threadCount ) : threads( static_cast<int>( threadCount ) ) {}

			void factor( std::size_t size, std::vector<double> &&matrix ) override
			{
				stored = std::move( matrix );
				n = static_cast<int>( size );
				pivots.assign( size, 0 );
				int info = 0;
				Threads const scope( threads );
				dgetrf_( &n, &n, stored.data(), &n, pivots.data(), &info );
				if ( info != 0 )
					throw std::runtime_error( "meq::lapackDenseSolver: the band's Newton matrix is singular "
					                          "(LAPACK dgetrf info " + std::to_string( info ) + ")" );
			}

			void solve( double *rhs ) const override
			{
				char transposed = 'T';
				int one = 1, info = 0, size = n;
				Threads const scope( threads );
				dgetrs_( &transposed, &size, &one, const_cast<double *>( stored.data() ), &size,
				         const_cast<int *>( pivots.data() ), rhs, &size, &info );
				if ( info != 0 )
					throw std::runtime_error( "meq::lapackDenseSolver: LAPACK dgetrs info " + std::to_string( info ) );
			}

			std::vector<double> release() override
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

			std::vector<double> stored;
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
	// psi~ is the build's real_t, and so the boundary rows' precision.
	if ( options.dataEpsilon == 0.0 )
		options.dataEpsilon = std::numeric_limits<mfem::real_t>::epsilon();
	return options;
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
	return [ potential, mesh, conductors, locator ]( std::vector<double> const &radius,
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
		// them (MEASUREMENTS.md M-582).
		mfem::GridFunction const *nodes = mesh->GetNodes();
		bool const hostThreads = meq::setupLoopMayThread(
			{ potential->GetData(), nodes != nullptr ? nodes->GetData() : nullptr } );
		static_cast<void>( hostThreads );
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( hostThreads )
#endif
		{
			mfem::IsoparametricTransformation transformation;
			mfem::Vector gradient( 2 );
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( std::size_t m = 0; m < count; ++m )
			{
				int const element = locator->elements()[ static_cast<int>( m ) ];
				mfem::IntegrationPoint ip;
				ip.Set2( locator->references()( static_cast<int>( 2*m ) ),
				         locator->references()( static_cast<int>( 2*m + 1 ) ) );
				mesh->GetElementTransformation( element, &transformation );
				transformation.SetIntPoint( &ip );
				psi[ m ] = potential->GetValue( transformation, ip );
				potential->GetGradient( transformation, gradient );
				dPsidR[ m ] = gradient( 0 );
				dPsidZ[ m ] = gradient( 1 );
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
	problem.lowerEnd = meq::polygonEnd( ends.lowerRadius, ends.lowerZ );
	problem.upperEnd = meq::polygonEnd( ends.upperRadius, ends.upperZ );
	return problem;
}
