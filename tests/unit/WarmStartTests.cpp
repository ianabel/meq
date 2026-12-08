// Unit tests for the warm start's threading under an mfem::Device:
// meq::setupLoopMayThread() and the loops it gates, meq::FieldTransfer's
// projection, meq::PointLocator's host search, and the seeding of a solver's
// iterate from a field guess in GradShafranovSolver::prepare().
//
// A warm start is setup, host work on every arm, so under a Device it threads
// where it provably cannot reach MFEM's memory manager, which is not
// reentrant. This file holds both halves of that: the predicate refuses
// exactly what it should, and where it allows threads the transfer is the
// one-thread transfer to the bit.
//
// "debug" by default and cuda on request, as tests/unit/DeviceBasisTests.cpp:
//
//     MEQ_TEST_DEVICE=cuda build/tests/WarmStartTests
//
// The two arms answer different questions. `debug`'s host memory type is
// HOST_DEBUG, which registers every allocation, so the predicate must refuse
// and the transfer runs on one thread. Only `cuda` (plain HOST) threads, so
// only the cuda arm exercises the threaded loops under a Device, and ctest
// registers it as WarmStartTests_cuda wherever MFEM has CUDA.

#define BOOST_TEST_MODULE WarmStart
#include <boost/test/unit_test.hpp>

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"
#include "meq/Threading.hpp"
#include "meq/Estimator.hpp"
#include "meq/WarmStart.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <vector>
#include <cstdlib>
#include <cstring>
#include <memory>

#ifdef MFEM_USE_OPENMP
	#include <omp.h>
#endif

namespace
{
	/// One Device for the binary, a function-local static for the reason
	/// tests/unit/DeviceRowsTests.cpp gives.
	mfem::Device &deviceOnce()
	{
		char const *const requested = std::getenv( "MEQ_TEST_DEVICE" );
		static mfem::Device device( requested ? requested : "debug" );
		return device;
	}

	/// Whether this build threads MEQ's loops at all.
	constexpr bool threadingBuilt()
	{
#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		return true;
#else
		return false;
#endif
	}

	/// Whether the Device's host memory is plain new[], which is the one case
	/// meq::setupLoopMayThread() lets through.
	bool hostMemoryIsPlain()
	{
		return mfem::MemoryManager::GetHostMemoryType() == mfem::MemoryType::HOST;
	}

	/// A guess mesh of QUADRILATERALS with the interior vertices moved, so every
	/// element is bilinear and meq::PointLocator takes its host search: the
	/// device search takes straight-sided triangles only.
	mfem::Mesh guessMesh()
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			8, 6, mfem::Element::QUADRILATERAL, false, 1.7, 0.9 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			mfem::real_t *const point = mesh.GetVertex( v );
			double const x = point[ 0 ];
			double const y = point[ 1 ];
			// Zero on the boundary of the box, so the two meshes cover the
			// same domain and no point misses.
			double const bump = std::sin( M_PI*x/1.7 )*std::sin( M_PI*y/0.9 );
			point[ 0 ] = static_cast<mfem::real_t>( x + 0.04*bump );
			point[ 1 ] = static_cast<mfem::real_t>( y - 0.03*bump );
		}
		return mesh;
	}

	double guessValue( mfem::Vector const &x )
	{
		return std::sin( 2.0*x( 0 ) )*std::cos( 3.0*x( 1 ) ) + 0.5*x( 0 )*x( 1 );
	}
}

// THE PREDICATE REFUSES A REGISTERED OBJECT AND A REGISTERING HOST MEMORY.
//
// A vector the device has written is registered with the memory manager, so a
// loop reading it through an MFEM accessor would reach the maps from every
// thread. One that never left the host is not.
BOOST_AUTO_TEST_CASE( theSetupPredicateRefusesWhatReachesTheMemoryManager )
{
	deviceOnce();
	BOOST_TEST_MESSAGE( "device: " << ( hostMemoryIsPlain() ? "plain HOST" : "registering host" )
	                    << " memory, threading " << ( threadingBuilt() ? "built" : "not built" ) );

	mfem::Vector hostOnly( 16 );
	hostOnly = 1.0;

	mfem::Vector onDevice( 16 );
	onDevice.UseDevice( true );
	onDevice = 2.0;
	onDevice.Write();

	bool const plain = threadingBuilt() && hostMemoryIsPlain();
	BOOST_TEST( meq::setupLoopMayThread( {} ) == plain );
	BOOST_TEST( meq::setupLoopMayThread( { nullptr } ) == plain );
	BOOST_TEST( meq::setupLoopMayThread( { hostOnly.GetData() } ) == plain );
	BOOST_TEST( !meq::setupLoopMayThread( { hostOnly.GetData(), onDevice.GetData() } ) );
}

// A THREADED WARM START UNDER THE DEVICE IS THE ONE-THREAD WARM START, TO THE
// BIT.
//
// Each element's projection and each point's search is the same arithmetic in
// the same order whichever thread runs it, so equality is the claim, not a
// tolerance. On the cuda arm this is the threaded loops under a Device; on the
// debug arm both runs are one thread, and the case checks the predicate said
// so.
BOOST_AUTO_TEST_CASE( aThreadedWarmStartIsTheSerialOneBitForBit )
{
	deviceOnce();

	mfem::Mesh source = guessMesh();
	mfem::L2_FECollection sourceCollection( 2, 2, mfem::BasisType::GaussLobatto );
	mfem::FiniteElementSpace sourceSpace( &source, &sourceCollection );
	mfem::GridFunction guess( &sourceSpace );
	mfem::FunctionCoefficient guessCoefficient( guessValue );
	guess.ProjectCoefficient( guessCoefficient );

	mfem::Mesh target = mfem::Mesh::MakeCartesian2D(
		11, 7, mfem::Element::TRIANGLE, false, 1.7, 0.9 );
	mfem::L2_FECollection targetCollection( 3, 2, mfem::BasisType::GaussLobatto );
	mfem::FiniteElementSpace targetSpace( &target, &targetCollection );

	meq::FieldTransfer transfer( source );
	mfem::ConstantCoefficient fallback( 0.0 );

	bool const mayThread = meq::setupLoopMayThread(
		{ source.GetNodes()->GetData() } );
	BOOST_TEST( mayThread == ( threadingBuilt() && hostMemoryIsPlain() ) );
	BOOST_TEST_MESSAGE( "the warm start's loops " << ( mayThread ? "thread" : "run on one thread" ) );

#ifdef MFEM_USE_OPENMP
	int const threadsBefore = omp_get_max_threads();
	omp_set_num_threads( 1 );
#endif
	mfem::GridFunction serial( &targetSpace );
	serial = 0.0;
	BOOST_TEST( transfer.transfer( guess, fallback, serial ) == 0 );

#ifdef MFEM_USE_OPENMP
	omp_set_num_threads( 4 );
#endif
	mfem::GridFunction threaded( &targetSpace );
	threaded = 0.0;
	BOOST_TEST( transfer.transfer( guess, fallback, threaded ) == 0 );
#ifdef MFEM_USE_OPENMP
	omp_set_num_threads( threadsBefore );
#endif

	serial.HostRead();
	threaded.HostRead();
	BOOST_TEST( std::memcmp( serial.GetData(), threaded.GetData(),
	                         sizeof( mfem::real_t )*static_cast<std::size_t>( serial.Size() ) ) == 0 );

	// And it is a transfer, not two copies of the same wrong answer. Measured
	// 4.53e-4 on both arms, mostly the degree-2 guess's own error; the bound is
	// a decade above it.
	double const error = threaded.ComputeL2Error( guessCoefficient );
	BOOST_TEST_MESSAGE( "L2 error of the transferred guess: " << error );
	BOOST_TEST( error < 5.0e-3 );
}

// THE SEED OF A FIELD GUESS, THREADED, IS THE ONE-THREAD SEED AND MFEM'S, TO
// THE BIT.
//
// prepare() seeds the iterate from a field guess with three loops of its own:
// the trace and the potential through MEQ's reading of the field, and the flux
// by a weighted projection of its gradient. Each element and face writes its
// own dofs with the same arithmetic in the same order on any thread, so three
// equalities are the claim:
//
//   * one thread against four, the whole iterate;
//   * the field route against a bare Coefficient of the same field, which
//     takes MFEM's GridFunctionCoefficient on one thread: the potential and
//     trace blocks;
//   * the flux block against the projection written with MFEM's
//     GradientGridFunctionCoefficient and SetSubVector(), which is what the
//     loop was before it threaded;
//
// and a second prepare() takes all three from the cache unchanged.
BOOST_AUTO_TEST_CASE( aThreadedGuessSeedIsTheSerialOneAndMfemsBitForBit )
{
	deviceOnce();

	// R in [ 0.6, 1.6 ], clear of the axis; z in [ -0.6, 0.6 ].
	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
		10, 12, mfem::Element::TRIANGLE, false, 1.0, 1.2 );
	for ( int v = 0; v < mesh.GetNV(); ++v )
	{
		mfem::real_t *const point = mesh.GetVertex( v );
		point[ 0 ] += static_cast<mfem::real_t>( 0.6 );
		point[ 1 ] -= static_cast<mfem::real_t>( 0.6 );
	}

	auto pPrime = std::make_shared<meq::ConstantProfile const>( 0.45 );
	auto ggPrime = std::make_shared<meq::ConstantProfile const>( 0.30 );
	meq::NormalisedMHDSource source( pPrime, ggPrime, 1.0, 1.0 );
	mfem::ConstantCoefficient zero( 0.0 );
	mfem::FunctionCoefficient guessCoefficient( guessValue );

	struct Seed
	{
		mfem::Vector state, cached, flux;
		int potentialSize = 0, traceSize = 0;
	};
	auto seedOf = [ & ]( bool asField, int threads )
	{
		meq::GradShafranovSolver solver( mesh, 2 );
		solver.setSource( source, 0.3 );
		solver.setBoundaryData( zero );
		mfem::GridFunction guess(
			const_cast<mfem::FiniteElementSpace *>( solver.potential().FESpace() ) );
		guess.ProjectCoefficient( guessCoefficient );
		mfem::GridFunctionCoefficient bare( &guess );
		if ( asField )
			solver.setInitialGuess( guess );
		else
			solver.setInitialGuess( bare );

#ifdef MFEM_USE_OPENMP
		int const threadsBefore = omp_get_max_threads();
		omp_set_num_threads( threads );
#else
		static_cast<void>( threads );
#endif
		Seed out;
		solver.prepare();
		out.state = solver.state();
		solver.prepare();
		out.cached = solver.state();
#ifdef MFEM_USE_OPENMP
		omp_set_num_threads( threadsBefore );
#endif
		out.potentialSize = solver.potential().Size();
		out.traceSize = solver.trace().Size();

		// The flux seed as it was written before it threaded.
		mfem::FiniteElementSpace &fluxSpace =
			*const_cast<mfem::FiniteElementSpace *>( solver.flux().FESpace() );
		mfem::GradientGridFunctionCoefficient gradient( &guess );
		mfem::FunctionCoefficient radius(
			[]( mfem::Vector const &x ) { return x( 0 ); } );
		mfem::VectorMassIntegrator mass( radius );
		mfem::VectorDomainLFIntegrator load( gradient );
		mfem::GridFunction flux( &fluxSpace );
		flux = 0.0;
		mfem::Array<int> vdofs;
		mfem::DenseMatrix elementMass;
		mfem::Vector elementLoad, elementFlux;
		mfem::IsoparametricTransformation transformation;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::FiniteElement const &element = *fluxSpace.GetFE( e );
			mesh.GetElementTransformation( e, &transformation );
			mass.AssembleElementMatrix( element, transformation, elementMass );
			load.AssembleRHSElementVect( element, transformation, elementLoad );
			mfem::DenseMatrixInverse inverse( elementMass );
			elementFlux.SetSize( elementLoad.Size() );
			inverse.Mult( elementLoad, elementFlux );
			elementFlux.Neg();
			fluxSpace.GetElementVDofs( e, vdofs );
			flux.SetSubVector( vdofs, elementFlux );
		}
		flux.HostRead();
		out.flux = flux;
		return out;
	};

	auto same = []( mfem::real_t const *a, mfem::real_t const *b, int n )
	{
		return std::memcmp( a, b, sizeof( mfem::real_t )*static_cast<std::size_t>( n ) ) == 0;
	};

	Seed serial = seedOf( true, 1 );
	Seed threaded = seedOf( true, 4 );
	Seed mfems = seedOf( false, 1 );
	// The copies may be device-valid, and under `debug` their host pages are
	// protected until something asks for them back.
	for ( Seed *seed : { &serial, &threaded, &mfems } )
	{
		seed->state.HostRead();
		seed->cached.HostRead();
		seed->flux.HostRead();
	}

	int const total = serial.state.Size();
	int const fluxSize = total - serial.potentialSize - serial.traceSize;
	BOOST_REQUIRE( fluxSize > 0 );
	BOOST_REQUIRE( threaded.state.Size() == total && mfems.state.Size() == total );

	BOOST_TEST( same( serial.state.GetData(), threaded.state.GetData(), total ) );
	BOOST_TEST( same( serial.state.GetData(), serial.cached.GetData(), total ) );
	BOOST_TEST( same( threaded.state.GetData(), threaded.cached.GetData(), total ) );

	// The potential and trace blocks, after the flux block.
	BOOST_TEST( same( serial.state.GetData() + fluxSize,
	                  mfems.state.GetData() + fluxSize, total - fluxSize ) );
	BOOST_TEST( same( serial.state.GetData(), serial.flux.GetData(), fluxSize ) );

	// And it is a seed: the guess is not zero, so neither is its flux.
	BOOST_TEST( serial.flux.Normlinf() > 0.1 );
}

namespace
{
	/// psi and q = ( 1/R ) grad_bar psi, the pair the warm start's band
	/// continuation integrates.
	struct BandField
	{
		std::function<double( double, double )> psi;
		std::function<void( double, double, double &, double & )> q;
	};

	/// The largest error over the target's nodes the source mesh does not
	/// cover, and over those it does.
	struct BandErrors
	{
		double band = 0.0;
		double inside = 0.0;
		int bandNodes = 0;
	};

	/*
	 * A CURVED DOMAIN AND ONE REFINEMENT OF IT, as an adaptive cycle has: the
	 * disc of radius 0.35 about ( 1.5, 0 ) cut out of a 16 x 16 triangulation
	 * of [ 1, 2 ] x [ -0.5, 0.5 ] by meq::AdaptiveDomain, the source its first
	 * computational mesh and the target the one after refining every element
	 * -- whose Gamma_h lies nearer Gamma, so it has nodes the source does not
	 * cover, in the band. The transfer paths are built on the source exactly
	 * as the driver builds them (Run.cpp), the level set's gradient included.
	 */
	BandErrors bandErrors( BandField const &field, int psiOrder, int fluxOrder,
	                       std::vector<double> *ratios = nullptr, double *naive = nullptr )
	{
		mfem::Mesh background = mfem::Mesh::MakeCartesian2D( 16, 16, mfem::Element::TRIANGLE, false, 1.0, 1.0 );
		for ( int v = 0; v < background.GetNV(); ++v )
		{
			background.GetVertex( v )[ 0 ] += 1.0;
			background.GetVertex( v )[ 1 ] -= 0.5;
		}
		double const centre = 1.5, radius = 0.35;
		mfem::PositionFunction const phi = [ = ]( mfem::Vector const &x )
		{ return std::hypot( x( 0 ) - centre, x( 1 ) ) - radius; };
		mfem::VectorPositionFunction const gradPhi = [ = ]( mfem::Vector const &x, mfem::Vector &g )
		{
			double const d = std::hypot( x( 0 ) - centre, x( 1 ) );
			g( 0 ) = ( x( 0 ) - centre )/d;
			g( 1 ) = x( 1 )/d;
		};
		meq::AdaptiveDomain domain( background, phi );
		mfem::Mesh source( domain.computational() );
		int const gammaH = domain.gammaHAttribute();
		double const search = 12.0*domain.largestElement();
		mfem::Array<int> every( domain.computational().GetNE() );
		for ( int e = 0; e < every.Size(); ++e )
			every[ e ] = e;
		domain.refine( every );
		mfem::Mesh &target = domain.computational();

		mfem::L2_FECollection psiCollection( psiOrder, 2 );
		mfem::L2_FECollection fluxCollection( fluxOrder, 2 );
		mfem::FiniteElementSpace psiSpace( &source, &psiCollection );
		mfem::FiniteElementSpace fluxSpace( &source, &fluxCollection, 2 );
		mfem::GridFunction psi( &psiSpace ), flux( &fluxSpace );
		mfem::FunctionCoefficient psiCoefficient( [ & ]( mfem::Vector const &x )
		                                          { return field.psi( x( 0 ), x( 1 ) ); } );
		mfem::VectorFunctionCoefficient fluxCoefficient( 2, [ & ]( mfem::Vector const &x, mfem::Vector &out )
		{
			double qr = 0.0, qz = 0.0;
			field.q( x( 0 ), x( 1 ), qr, qz );
			out( 0 ) = qr;
			out( 1 ) = qz;
		} );
		psi.ProjectCoefficient( psiCoefficient );
		flux.ProjectCoefficient( fluxCoefficient );

		mfem::L2_FECollection targetCollection( psiOrder, 2 );
		mfem::FiniteElementSpace targetSpace( &target, &targetCollection );
		mfem::GridFunction carried( &targetSpace );
		mfem::ConstantCoefficient zero( 0.0 );

		meq::FieldTransfer transfer( source );
		mfem::VertexConePath path( source, gammaH, phi, search, 16, 3, 32, 1e-13, 100, false, false );
		path.SetLevelSetGradient( gradPhi );
		transfer.setBandContinuation( &flux, &path, gammaH, phi );
		BOOST_TEST_REQUIRE( transfer.transfer( psi, zero, carried ) == 0 );
		if ( ratios )
			*ratios = transfer.bandRatios();

		// Which target nodes the source covers, by the source's own locator:
		// every node in one query, as FieldTransfer asks it.
		struct Node
		{
			int dof;
			double r, z;
		};
		std::vector<Node> nodes;
		for ( int e = 0; e < target.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *targetSpace.GetFE( e );
			mfem::IsoparametricTransformation tr;
			target.GetElementTransformation( e, &tr );
			mfem::Array<int> dofs;
			targetSpace.GetElementDofs( e, dofs );
			for ( int j = 0; j < el.GetDof(); ++j )
			{
				mfem::Vector x( 2 );
				tr.Transform( el.GetNodes().IntPoint( j ), x );
				nodes.push_back( { dofs[ j ], double( x( 0 ) ), double( x( 1 ) ) } );
			}
		}
		int const count = static_cast<int>( nodes.size() );
		mfem::Vector positions( 2*count );
		for ( int n = 0; n < count; ++n )
		{
			positions( n ) = nodes[ static_cast<std::size_t>( n ) ].r;
			positions( count + n ) = nodes[ static_cast<std::size_t>( n ) ].z;
		}
		meq::PointLocator covered( source );
		covered.locate( positions );

		BandErrors out;
		carried.HostRead();
		psi.HostRead();
		if ( naive )
			*naive = 0.0;
		for ( int n = 0; n < count; ++n )
		{
			Node const &node = nodes[ static_cast<std::size_t>( n ) ];
			bool const band = covered.codes()[ n ] != 0u;
			double const error = std::abs( carried( node.dof ) - field.psi( node.r, node.z ) );
			( band ? out.band : out.inside ) = std::max( band ? out.band : out.inside, error );
			out.bandNodes += band ? 1 : 0;

			// The control: psi_h's own polynomial evaluated at the band node,
			// from the nearest cell -- what the continuation exists not to do.
			int const cell = covered.elements()[ n ];
			if ( band && naive && cell >= 0 )
			{
				mfem::IsoparametricTransformation cellTr;
				source.GetElementTransformation( cell, &cellTr );
				mfem::ElementExtension extender;
				extender.SetElement( cellTr );
				mfem::IntegrationPoint eip;
				mfem::Vector x( 2 );
				x( 0 ) = node.r;
				x( 1 ) = node.z;
				if ( extender.TransformBack( x, eip ) )
					*naive = std::max( *naive, std::abs( psi.GetValue( cell, eip ) - field.psi( node.r, node.z ) ) );
			}
		}
		return out;
	}
}

// THE BAND, CONTINUED BY THE EXTENSION: a node of the refined mesh the
// previous one does not cover takes psi_h at the foot of its transfer path on
// the previous Gamma_h plus the line integral of R q_h along that path. On a
// field the two spaces represent exactly the band is exact to round-off; on
// one whose polynomial grows fast outside its cell the band's error stays at
// the extension's own size, where reading psi_h's polynomial outside the cell
// does not.
BOOST_AUTO_TEST_CASE( theWarmStartContinuesTheFieldAcrossTheBand )
{
	// psi = R^2 z/2: grad_bar psi = ( R z, R^2/2 ), q = ( z, R/2 ), both
	// polynomials the spaces hold.
	BandField const exact{
		[]( double r, double z ) { return 0.5*r*r*z; },
		[]( double r, double z, double &qr, double &qz ) { qr = z; qz = 0.5*r; } };
	std::vector<double> ratios;
	BandErrors const e = bandErrors( exact, 3, 1, &ratios );
	std::sort( ratios.begin(), ratios.end() );
	std::printf( "\n  THE BAND: an exactly representable field, %d band nodes, %zu continued, delta/h "
	             "median %.3g, largest %.3g: band %.3e, inside %.3e\n", e.bandNodes, ratios.size(),
	             ratios.empty() ? 0.0 : ratios[ ratios.size()/2 ], ratios.empty() ? 0.0 : ratios.back(),
	             e.band, e.inside );
	BOOST_TEST_REQUIRE( e.bandNodes > 0, "the refined mesh has no node the source does not cover" );
	BOOST_TEST( !ratios.empty(), "no node took the band continuation" );
	double const roundOff = 64.0*std::numeric_limits<mfem::real_t>::epsilon();
	BOOST_TEST( e.inside <= roundOff, "inside the source " << e.inside );
	BOOST_TEST( e.band <= roundOff, "the band continuation of an exact field is off by " << e.band );

	// psi = exp( 3 R ) cos( 4 z ): every degree present, growing fast away
	// from a cell. q = grad_bar psi/R.
	BandField const fast{
		[]( double r, double z ) { return std::exp( 3.0*r )*std::cos( 4.0*z ); },
		[]( double r, double z, double &qr, double &qz )
		{
			qr = 3.0*std::exp( 3.0*r )*std::cos( 4.0*z )/r;
			qz = -4.0*std::exp( 3.0*r )*std::sin( 4.0*z )/r;
		} };
	double naive = 0.0;
	BandErrors const f = bandErrors( fast, 2, 2, nullptr, &naive );
	std::printf( "  a fast-growing field, degree 2: band %.3e, inside %.3e, psi_h's polynomial "
	             "outside its cell %.3e\n", f.band, f.inside, naive );
	BOOST_TEST( f.band < naive, "the continuation " << f.band << " is no better than reading psi_h's "
	            "polynomial outside its cell, " << naive );
}
