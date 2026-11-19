// THE EXACT CUT RULE UNDER A DEVICE REPRODUCES THE HOST: EDGE-NEWTON-PLAN.md
// CE-6's acceptance, at the library, since the driver reaches the cut rule
// only at CE-5.
//
//   * theCutRuleSolvesAsOnTheHost: three solves on the cut rule -- a confined
//     limited case at j = 1, the same machine at j = 0 (the source jumps at
//     the edge), and the diverted machine of examples/diverted-tokamak.toml
//     on its shipped mesh -- run under the Device MEQ_TEST_DEVICE configures
//     and again in a child process with none, compared on printed digits as
//     DeviceParity compares the driver's. Each device solve must have taken
//     the route (meq::DeviceCutRoute), and K3's overflow, printed, must be
//     zero on every one.
//   * theHookReproducesTheElementLoop: upstream's additive element-local term
//     on a mixed cut/uncut list. The residual of the Newton operator through
//     the batched route and the hook, with the cut terms from K4 and from the
//     host's own element assembly, against the stock operator's serial
//     element loop at the same perturbed state; and the solve -- whose steps
//     factor D with the hook's blocks in it -- from the host's terms and from
//     K4's, on the batched route and on the element loop.
//
// The cpu arm is the reference and asserts nothing of its own.

#define BOOST_TEST_MODULE CutRouteParity
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "ConvergenceHarness.hpp"
#include "DivertedMachine.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

namespace
{
	struct DeviceFromEnvironment
	{
		DeviceFromEnvironment()
		{
			if ( char const *const requested = std::getenv( "MEQ_TEST_DEVICE" ) )
				device = std::make_unique< mfem::Device >( requested );
		}
		std::unique_ptr< mfem::Device > device;
	};

	bool onDevice()
	{
		return mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
	}

	/// The driver's device defaults (CLAUDE_DEVICE.md): the batched routes.
	void deviceDefaults( meq::GradShafranovSolver &solver )
	{
		if ( !onDevice() )
			return;
		solver.setAssemblyMode( meq::GradShafranovSolver::AssemblyMode::Batched );
		solver.setLocalFactorMode( meq::GradShafranovSolver::LocalFactorMode::Batched );
		solver.setTraceAssemblyMode( meq::GradShafranovSolver::TraceAssemblyMode::Batched );
	}

	// LimiterCurve's machine: a rectangle on mesh lines inside the box, the
	// contact found on it, psi_bnd the field's largest value there.
	double const limiterRMin = 0.8;
	double const limiterRMax = 1.2;
	double const limiterZMin = -0.3;
	double const limiterZMax = 0.3;
	int const limiterAttribute = 20;

	void paintLimiter( mfem::Mesh &mesh )
	{
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::Vector centre( 2 );
			mesh.GetElementCenter( e, centre );
			bool const inside = centre( 0 ) > limiterRMin && centre( 0 ) < limiterRMax && centre( 1 ) > limiterZMin
			                    && centre( 1 ) < limiterZMax;
			mesh.SetAttribute( e, inside ? limiterAttribute : 1 );
		}
		mesh.SetAttributes();
	}

	mfem::FunctionCoefficient bump( double height )
	{
		meq::tests::Rectangle const box = meq::tests::standardBox();
		double const minRadius = box.minRadius;
		double const zMin = box.zMin;
		double const width = box.width();
		double const depth = box.height();
		return mfem::FunctionCoefficient( [ height, minRadius, zMin, width, depth ]( mfem::Vector const &x )
		{
			return height*std::sin( M_PI*( x( 0 ) - minRadius )/width )*std::sin( M_PI*( x( 1 ) - zMin )/depth );
		} );
	}

	/// The limited machine's profiles: constant at j = 0, p' and g g' a
	/// multiple of Psi at j = 1 (a Hermite cubic that is exactly linear).
	std::shared_ptr< meq::Profile const > profile( int j, double amplitude )
	{
		if ( j == 0 )
			return std::make_shared< meq::ConstantProfile const >( amplitude );
		return std::make_shared< meq::SplineProfile const >(
			std::vector< meq::Knot >{ { 0.0, 0.0, 2.0*amplitude }, { 1.0, 2.0*amplitude, 2.0*amplitude } } );
	}

	struct Limited
	{
		mfem::Mesh mesh;
		std::unique_ptr< meq::NormalisedMHDSource > source;
		mfem::ConstantCoefficient zero{ 0.0 };
		mfem::FunctionCoefficient guess = bump( 0.30 );
		std::unique_ptr< meq::GradShafranovSolver > solver;

		explicit Limited( int j, int n = 24 )
			: mesh( meq::tests::makeMesh( meq::tests::standardBox(), n ) )
		{
			paintLimiter( mesh );
			source = std::make_unique< meq::NormalisedMHDSource >( profile( j, 0.45 ), profile( j, 0.30 ), 0.30, 1.0 );
			source->setPlasmaSupport( true );
			solver = std::make_unique< meq::GradShafranovSolver >( mesh, 2 );
			deviceDefaults( *solver );
			solver->setLimiterSurface( limiterAttribute );
			solver->setSource( *source, 0.30 );
			solver->setBoundaryData( zero );
			solver->setInitialGuess( guess );
			solver->setNewtonControl( 1.0e-10, 1.0e-14, 40 );
			solver->setCutPlasmaEdge( true );
		}
	};

	struct Outcome
	{
		std::string line;
		long evaluations = 0;
		long overflows = 0;
		long hostClassified = 0;
	};

	Outcome outcomeOf( std::string const &name, meq::GradShafranovSolver const &solver, std::string const &failure )
	{
		char line[ 512 ];
		std::snprintf( line, sizeof line, "%s: %s, newton %d, psi_ax %.6e, psi_bnd %.6e, axis ( %.6f, %.6f )",
		               name.c_str(), failure.empty() ? "converged" : "failed", solver.newtonIterations(),
		               solver.psiAxis(), solver.psiBoundary(), solver.axisR(), solver.axisZ() );
		Outcome o;
		o.line = line;
		o.evaluations = solver.cutDeviceEvaluations();
		o.overflows = solver.cutDeviceOverflows();
		o.hostClassified = solver.cutHostClassified();
		return o;
	}

	std::string solveOf( meq::GradShafranovSolver &solver )
	{
		try
		{
			solver.solve();
		}
		catch ( std::exception const &failed )
		{
			return failed.what();
		}
		return "";
	}

	std::vector< Outcome > solveTheCases()
	{
		std::vector< Outcome > outcomes;
		for ( int j : { 1, 0 } )
		{
			Limited c( j );
			std::string const failure = solveOf( *c.solver );
			outcomes.push_back( outcomeOf( "limited, j = " + std::to_string( j ), *c.solver, failure ) );
		}
		{
			// CutBorderJacobian's A as built: the cut rule at j >= 1, the
			// X-point element alone split by its dividing line.
			meq::CutPlasmaEdge asBuilt;
			asBuilt.enabled = true;
			asBuilt.xPointPatchRings = 0;
			asBuilt.xPointAnchor = false;
			meqtest::Machine m = meqtest::buildMachine( 0 );
			meqtest::completeMachine( m, 0.0 );
			deviceDefaults( *m.solver );
			m.solver->setXPointBoundary( meqtest::referenceXPointR + 0.05, meqtest::referenceXPointZ + 0.05 );
			m.solver->setXPointRelocationCap( 0.1 );
			m.solver->setCutPlasmaEdge( asBuilt );
			std::string const failure = solveOf( *m.solver );
			outcomes.push_back( outcomeOf( "diverted", *m.solver, failure ) );
		}
		return outcomes;
	}

	std::vector< std::string > childLines( std::string const &command )
	{
		std::vector< std::string > lines;
		FILE *const pipe = popen( command.c_str(), "r" );
		if ( pipe == nullptr )
			return lines;
		char buffer[ 4096 ];
		std::string const marker = "PARITY| ";
		while ( std::fgets( buffer, sizeof buffer, pipe ) != nullptr )
		{
			std::string line = buffer;
			if ( !line.empty() && line.back() == '\n' )
				line.pop_back();
			std::size_t const at = line.find( marker );
			if ( at != std::string::npos )
				lines.push_back( line.substr( at + marker.size() ) );
		}
		pclose( pipe );
		return lines;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

BOOST_AUTO_TEST_CASE( theCutRuleSolvesAsOnTheHost )
{
	if ( std::getenv( "MEQ_CUT_PARITY_CHILD" ) != nullptr )
	{
		for ( Outcome const &o : solveTheCases() )
			std::printf( "PARITY| %s\n", o.line.c_str() );
		std::fflush( stdout );
		return;
	}
	if ( !onDevice() )
	{
		std::printf( "\n  theCutRuleSolvesAsOnTheHost: the cpu arm is the reference, run as the child of a "
		             "debug or cuda arm (MEQ_TEST_DEVICE)\n" );
		return;
	}
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "\n  theCutRuleSolvesAsOnTheHost: SKIPPED -- this build has no device kernels, and the cut "
		             "rule is refused under a Device without them (CutSourceJacobian asserts the refusal)\n" );
		return;
	}
	std::string const self = boost::unit_test::framework::master_test_suite().argv[ 0 ];
	std::vector< std::string > const host
		= childLines( "env -u MEQ_TEST_DEVICE MEQ_CUT_PARITY_CHILD=1 '" + self
		              + "' --run_test=theCutRuleSolvesAsOnTheHost 2>&1" );
	std::vector< Outcome > const device = solveTheCases();
	BOOST_TEST_REQUIRE( host.size() == device.size(), "the host child printed " << host.size() << " cases" );
	std::printf( "\n  the cut rule on the host and under %s\n", std::getenv( "MEQ_TEST_DEVICE" ) );
	for ( std::size_t i = 0; i < device.size(); ++i )
	{
		Outcome const &o = device[ i ];
		std::printf( "    host   %s\n    device %s\n           route evaluations %ld, K3 overflow %ld, "
		             "host-classified %ld\n", host[ i ].c_str(), o.line.c_str(), o.evaluations, o.overflows,
		             o.hostClassified );
		BOOST_TEST( o.line == host[ i ], "the device's printed digits differ from the host's" );
		BOOST_TEST( o.evaluations > 0, o.line << ": the cut rule's device route was not taken" );
		BOOST_TEST( o.overflows == 0, o.line << ": K3 overflowed " << o.overflows
		            << " cut elements on a shipped mesh at the derived point bound" );
	}
	std::fflush( stdout );
}

BOOST_AUTO_TEST_CASE( theHookReproducesTheElementLoop )
{
	if ( !onDevice() )
	{
		std::printf( "\n  theHookReproducesTheElementLoop: SKIPPED -- no Device; MEQ_TEST_DEVICE runs it\n" );
		return;
	}
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "\n  theHookReproducesTheElementLoop: SKIPPED -- this build has no device kernels, and the "
		             "cut rule is refused under a Device without them\n" );
		return;
	}
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	Limited c( 0 );
	std::string const failure = solveOf( *c.solver );
	BOOST_TEST_REQUIRE( failure.empty(), "the j = 0 limited case: " << failure );
	int const listed = c.solver->cutDeviceRoute().elements().Size();
	std::printf( "\n  the j = 0 limited case: %d cut elements of %d\n", listed, c.mesh.GetNE() );
	BOOST_TEST_REQUIRE( ( listed > 0 && listed < c.mesh.GetNE() ), "not a mixed cut/uncut list" );

	// A perturbed state, so that the residual is the size of its terms.
	mfem::Vector state( c.solver->state() );
	state.HostReadWrite();
	for ( int i = 0; i < state.Size(); ++i )
		state( i ) *= mfem::real_t( 1.0 + 0.05*std::sin( 0.37*i ) );

	auto residual = [ & ]( bool deviceRoute, bool hostTerms )
	{
		c.solver->setLinearisedDeviceRoute( deviceRoute );
		c.solver->setCutHostTerms( hostTerms );
		mfem::Vector out;
		c.solver->evaluateResidual( state, out );
		out.HostRead();
		return out;
	};
	mfem::Vector const loop = residual( false, false );
	mfem::Vector const hostTerms = residual( true, true );
	mfem::Vector const kernels = residual( true, false );
	c.solver->setLinearisedDeviceRoute( true );
	c.solver->setCutHostTerms( false );
	double const scale = loop.Normlinf();
	mfem::Vector difference( loop );
	difference -= hostTerms;
	double const viaHostTerms = difference.Normlinf()/scale;
	difference = loop;
	difference -= kernels;
	double const viaKernels = difference.Normlinf()/scale;
	std::printf( "    the residual through the hook against the serial element loop's, of its largest entry: "
	             "host terms %.2f eps, K4 %.2f eps\n", viaHostTerms/eps, viaKernels/eps );
	BOOST_TEST( viaHostTerms <= 64.0*eps );
	BOOST_TEST( viaKernels <= 64.0*eps );

	// The solve, D factored with the hook's blocks: the host's element blocks
	// and K4's, on the batched route and on the element loop.
	struct Arm
	{
		char const *name;
		bool hostTerms;
		bool batched;
	};
	std::vector< std::string > lines;
	for ( Arm const &arm : { Arm{ "K4, batched", false, true }, Arm{ "host terms, batched", true, true },
	                         Arm{ "K4, element loop", false, false } } )
	{
		Limited again( 0 );
		again.solver->setCutHostTerms( arm.hostTerms );
		if ( !arm.batched )
			again.solver->setAssemblyMode( meq::GradShafranovSolver::AssemblyMode::Serial );
		std::string const failed = solveOf( *again.solver );
		Outcome const o = outcomeOf( arm.name, *again.solver, failed );
		std::printf( "    %s\n", o.line.c_str() );
		lines.push_back( o.line.substr( o.line.find( ':' ) ) );
		BOOST_TEST( failed.empty(), arm.name << ": " << failed );
	}
	BOOST_TEST( lines[ 0 ] == lines[ 1 ], "K4's blocks and the host's give different solves" );
	BOOST_TEST( lines[ 0 ] == lines[ 2 ], "the batched route and the element loop give different solves" );
	std::fflush( stdout );
}
