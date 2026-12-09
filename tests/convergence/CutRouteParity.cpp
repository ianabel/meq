// THE EXACT CUT RULE UNDER A DEVICE REPRODUCES THE HOST: EDGE-NEWTON-PLAN.md
// CE-6's acceptance, at the library, since the driver reaches the cut rule
// only at CE-5.
//
//   * theCutRuleSolvesAsOnTheHost: three solves on the cut rule -- the
//     machine of examples/diverted-tokamak.toml on its shipped mesh, confined
//     and limited at its limiter point, the same machine diverted, and a
//     j = 0 case on a box (the source jumps at the edge, the labels fixed)
//     -- run under the Device MEQ_TEST_DEVICE configures
//     and again in a child process with none, compared on printed digits as
//     DeviceParity compares the driver's. Each device solve must have taken
//     the route (meq::DeviceCutRoute), and K3's overflow, printed, must be
//     zero on every one; the order ladder's climbs, which the host builds
//     (CutPlasmaEdge::orderLadder), are printed apart.
//   * theHookReproducesTheElementLoop: upstream's additive element-local term
//     on a mixed cut/uncut list. The residual of the Newton operator through
//     the batched route and the hook, with the cut terms from K4 and from the
//     host's own element assembly, against the stock operator's serial
//     element loop at the same perturbed state; and the solve -- whose steps
//     factor D with the hook's blocks in it -- from the host's terms and from
//     K4's, on the batched route and on the element loop.
//   * theElementFoldReadsTheEdgeShareAsOnTheHost: elementFold()'s E_K on the
//     j = 0 case's answer, by the route's CutQuantity::EdgeShare, against the
//     host's edgeShares() at the same state on every element, within 64
//     epsilon.
//
// The cpu arm is the reference and asserts nothing of its own.

#define BOOST_TEST_MODULE CutRouteParity
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <chrono>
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
	/// MEQ_CUT_PARITY_HOST_TERMS takes every cut element's terms from the host
	/// through the same hook, the instrument that separates the hook from K3
	/// and K4.
	void deviceDefaults( meq::GradShafranovSolver &solver )
	{
		if ( !onDevice() )
			return;
		if ( std::getenv( "MEQ_CUT_PARITY_HOST_TERMS" ) != nullptr )
			solver.setCutHostTerms( true );
		if ( std::getenv( "MEQ_CUT_PARITY_SERIAL" ) != nullptr )
			return;
		solver.setAssemblyMode( meq::GradShafranovSolver::AssemblyMode::Batched );
		solver.setLocalFactorMode( meq::GradShafranovSolver::LocalFactorMode::Batched );
		solver.setTraceAssemblyMode( meq::GradShafranovSolver::TraceAssemblyMode::Batched );
	}

	/// The cut rule as the cases take it: on, every parameter derived, but
	/// for the device's point bound where MEQ_CUT_PARITY_BOUND names one.
	meq::CutPlasmaEdge cutSettings()
	{
		meq::CutPlasmaEdge settings;
		// MEQ_CUT_PARITY_FIXED_RULE: the control, every case on the fixed rule.
		settings.enabled = std::getenv( "MEQ_CUT_PARITY_FIXED_RULE" ) == nullptr;
		// The order ladder named off, as it is unset (cutLadderOrDefault()),
		// so that the host child and the device run build one construction
		// whatever the default. CutRouteTests is the route's climb.
		settings.orderLadder = false;
		if ( char const *const bound = std::getenv( "MEQ_CUT_PARITY_BOUND" ) )
			settings.devicePointBound = std::atoi( bound );
		return settings;
	}

	/// LimiterCurve's guess on the standard box: a sine bump of @a height.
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

	/**
	 * THE j = 0 CASE: LimiterCurve's box, zero boundary data and constant p'
	 * and g g' -- the source jumps at the edge, so J^Gamma is live -- confined
	 * at FIXED labels psi_ax = 0.30 and psi_b = 0.02, so the edge is a curve
	 * inside the box: 112 cut elements at the answer. The case is a knife
	 * edge on the host as well: at n = 16 psi_b = 0.05, 0.10 and 0.15 stall
	 * with a flat residual (MEASUREMENTS.md M-512; TODO). With the labels bordered the source's
	 * 1/( psi_ax - psi_b ) is a nonlinear eigenproblem on a Dirichlet box,
	 * which stalls; the borders' edge parts at j = 0 are CutRouteTests' K4
	 * case.
	 */
	struct JumpCase
	{
		mfem::Mesh mesh;
		std::unique_ptr< meq::NormalisedMHDSource > source;
		mfem::ConstantCoefficient zero{ 0.0 };
		mfem::FunctionCoefficient guess = bump( 0.30 );
		std::unique_ptr< meq::GradShafranovSolver > solver;

		explicit JumpCase( int n = std::getenv( "MEQ_CUT_PARITY_N" ) ? std::atoi( std::getenv( "MEQ_CUT_PARITY_N" ) )
		                                                             : 16 )
			: mesh( meq::tests::makeMesh( meq::tests::standardBox(), n ) )
		{
			source = std::make_unique< meq::NormalisedMHDSource >(
				std::make_shared< meq::ConstantProfile const >( 0.45 ),
				std::make_shared< meq::ConstantProfile const >( 0.30 ), 0.30, 1.0 );
			source->setNormalisation( 0.30, std::getenv( "MEQ_CUT_PARITY_LABEL" )
			                                 ? std::atof( std::getenv( "MEQ_CUT_PARITY_LABEL" ) ) : 0.02 );
			source->setPlasmaSupport( true );
			solver = std::make_unique< meq::GradShafranovSolver >( mesh, 2 );
			deviceDefaults( *solver );
			solver->setSource( *source );
			solver->setBoundaryData( zero );
			solver->setInitialGuess( guess );
			solver->setNewtonControl( 1.0e-10, 1.0e-14, 40 );
			solver->setCutPlasmaEdge( cutSettings() );
		}
	};

	struct Outcome
	{
		std::string line;
		std::string history;
		long evaluations = 0;
		long overflows = 0;
		long climbs = 0;
		long hostClassified = 0;
		int largestPoints = 0;
	};


	/// The last Newton residuals, for a progress line.
	std::string historyOf( meq::GradShafranovSolver const &solver )
	{
		std::string out;
		auto const &history = solver.newtonResiduals();
		for ( std::size_t i = history.size() > 8 ? history.size() - 8 : 0; i < history.size(); ++i )
		{
			char one[ 32 ];
			std::snprintf( one, sizeof one, " %.2e", history[ i ] );
			out += one;
		}
		return out;
	}

	Outcome outcomeOf( std::string const &name, meq::GradShafranovSolver const &solver, std::string const &failure )
	{
		mfem::GridFunction const &psi = solver.potential();
		mfem::real_t const *const values = psi.HostRead();
		double largest = 0.0;
		for ( int i = 0; i < psi.Size(); ++i )
			largest = std::max( largest, std::abs( static_cast< double >( values[ i ] ) ) );
		// The elements the residual's own certificate calls cut at the answer.
		mfem::FiniteElementSpace const &space = *psi.FESpace();
		int cut = 0;
		mfem::Array< int > dofs;
		for ( int e = 0; e < space.GetNE(); ++e )
		{
			space.GetElementVDofs( e, dofs );
			mfem::Vector elfun( dofs.Size() );
			for ( int j = 0; j < dofs.Size(); ++j )
				elfun( j ) = values[ dofs[ j ] ];
			meq::CutQuadrature< mfem::real_t > rule;
			cut += solver.cutRuleAt( e, elfun, rule ) ? 1 : 0;
		}
		char line[ 512 ];
		std::snprintf( line, sizeof line, "%s: %s, newton %d, psi_ax %.6e, psi_bnd %.6e, axis ( %.6f, %.6f ), "
		               "max |psi_h| %.6e, %d cut elements", name.c_str(), failure.empty() ? "converged" : "failed",
		               solver.newtonIterations(), solver.psiAxis(), solver.psiBoundary(), solver.axisR(),
		               solver.axisZ(), largest, cut );
		Outcome o;
		o.line = line;
		o.history = historyOf( solver );
		o.evaluations = solver.cutDeviceEvaluations();
		o.overflows = solver.cutDeviceOverflows();
		o.climbs = solver.cutDeviceClimbs();
		o.hostClassified = solver.cutHostClassified();
		o.largestPoints = solver.cutDeviceLargestPoints();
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

	/// Each case's line as it finishes, with its wall time, so a slow arm
	/// shows where it is.
	void progress( Outcome const &o, std::string const &failure, std::chrono::steady_clock::time_point started )
	{
		double const seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - started ).count();
		std::printf( "  [%s, %.0f s] %s%s%s\n      residuals%s\n", onDevice() ? "device" : "host", seconds,
		             o.line.c_str(), failure.empty() ? "" : " -- ", failure.substr( 0, 200 ).c_str(),
		             o.history.c_str() );
		std::fflush( stdout );
	}

	std::vector< Outcome > solveTheCases()
	{
		std::vector< Outcome > outcomes;
		// MEQ_CUT_PARITY_ONLY names one case, for an instrument run.
		char const *const only = std::getenv( "MEQ_CUT_PARITY_ONLY" );
		auto const wanted = [ only ]( char const *name ) { return only == nullptr || std::string( only ) == name; };
		// The shipped diverted machine (examples/diverted-tokamak.toml) on its
		// shipped mesh, at j >= 1 as its profiles are: limited at its limiter
		// point, then diverted at its X-point with CutBorderJacobian's A as
		// built, the X-point element alone split by its dividing line.
		if ( wanted( "limited" ) )
		{
			auto const started = std::chrono::steady_clock::now();
			meqtest::Machine m = meqtest::buildMachine( 0 );
			meqtest::completeMachine( m, 0.0 );
			deviceDefaults( *m.solver );
			m.solver->setBoundaryFluxPoint( m.limiterR, m.limiterZ );
			m.solver->setCutPlasmaEdge( cutSettings() );
			std::string const failure = solveOf( *m.solver );
			outcomes.push_back( outcomeOf( "limited", *m.solver, failure ) );
			progress( outcomes.back(), failure, started );
		}
		if ( wanted( "diverted" ) )
		{
			auto const started = std::chrono::steady_clock::now();
			meq::CutPlasmaEdge asBuilt = cutSettings();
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
			progress( outcomes.back(), failure, started );
		}
		if ( wanted( "j0" ) )
		{
			auto const started = std::chrono::steady_clock::now();
			JumpCase c;
			std::string const failure = solveOf( *c.solver );
			outcomes.push_back( outcomeOf( "j = 0", *c.solver, failure ) );
			progress( outcomes.back(), failure, started );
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
		             "order-ladder climbs %ld, host-classified %ld, most volume points in one element %d\n",
		             host[ i ].c_str(), o.line.c_str(), o.evaluations, o.overflows, o.climbs, o.hostClassified,
		             o.largestPoints );
		BOOST_TEST( o.line == host[ i ], "the device's printed digits differ from the host's. In single the limited "
		            "machine's psi_bnd differs in its seventh digit and the j = 0 box stops a Newton step apart at "
		            "the same field, the host's own element terms through the hook as much as K4's: the round-off "
		            "of evaluating the residual (MEASUREMENTS.md M-481), which also sends the diverted fixture, "
		            "branch-sensitive in single, to the relocation cap (M-514); TODO, SINGLE PRECISION AT DOUBLE'S "
		            "STANDARD, route (a), is what fixes it" );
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
	JumpCase c;
	std::string const failure = solveOf( *c.solver );
	BOOST_TEST_REQUIRE( failure.empty(), "the j = 0 case: " << failure );
	int const listed = c.solver->cutDeviceRoute().elements().Size();
	std::printf( "\n  the j = 0 case: %d cut elements of %d\n", listed, c.mesh.GetNE() );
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
		JumpCase again;
		again.solver->setCutHostTerms( arm.hostTerms );
		if ( !arm.batched )
			again.solver->setAssemblyMode( meq::GradShafranovSolver::AssemblyMode::Serial );
		std::string const failed = solveOf( *again.solver );
		Outcome const o = outcomeOf( arm.name, *again.solver, failed );
		std::printf( "    %s\n", o.line.c_str() );
		// The fixed point it reaches, not the step count: the last step
		// lands on the format's round-off floor, where one route may stop a
		// step before another (CLAUDE_DEVICE.md, Assert the claim).
		std::string const fields = o.line.substr( o.line.find( "psi_ax" ) );
		lines.push_back( fields );
		BOOST_TEST( failed.empty(), arm.name << ": " << failed );
	}
	BOOST_TEST( lines[ 0 ] == lines[ 1 ], "K4's blocks and the host's give different solves" );
	BOOST_TEST( lines[ 0 ] == lines[ 2 ], "the batched route and the element loop give different solves" );
	std::fflush( stdout );
}

/// elementFold() UNDER A DEVICE READS E_K AS THE HOST DOES: on the j = 0
/// box's answer, solved once under the Device, the E_K elementFold() reads
/// through meq::DeviceCutRoute's CutQuantity::EdgeShare against the host's
/// own GradShafranovSolver::edgeShares() at the same state, on every element,
/// within 64 epsilon of the host's, relative, as the hook's residual above.
/// Not in printed digits: the two sum the surface rule in different orders,
/// some 20 epsilon apart in single, and a %.4e print turns that into a
/// different last digit wherever a value sits on a rounding boundary.
/// One state for both: a host child would solve its own
/// answer, and in single the two solves stop a Newton step apart
/// (theCutRuleSolvesAsOnTheHost), which moves a cut element's E_K by more
/// than the route does. c_K and lambda_K are host loops on both routes, so
/// E_K is the ratio's only route-dependent input.
BOOST_AUTO_TEST_CASE( theElementFoldReadsTheEdgeShareAsOnTheHost )
{
	if ( !onDevice() )
	{
		std::printf( "\n  theElementFoldReadsTheEdgeShareAsOnTheHost: SKIPPED -- no Device; MEQ_TEST_DEVICE runs it\n" );
		return;
	}
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "\n  theElementFoldReadsTheEdgeShareAsOnTheHost: SKIPPED -- this build has no device "
		             "kernels\n" );
		return;
	}
	JumpCase c;
	std::string const failure = solveOf( *c.solver );
	BOOST_TEST_REQUIRE( failure.empty(), "the j = 0 case: " << failure );
	mfem::Vector state( c.solver->state() );
	state.HostRead();
	int const ne = c.mesh.GetNE();
	long const before = c.solver->cutDeviceEvaluations();
	meq::GradShafranovSolver::ElementFold const fold = c.solver->elementFold( ne );
	long const taken = c.solver->cutDeviceEvaluations() - before;
	std::vector< meq::SourceIntegrator::EdgeShare > const host = c.solver->edgeShares( state, false );
	BOOST_TEST_REQUIRE( host.size() == static_cast< std::size_t >( ne ) );
	BOOST_TEST_REQUIRE( fold.worstElements.size() == static_cast< std::size_t >( ne ) );

	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	int read = 0, differ = 0, hostUnread = 0;
	double largest = 0.0;
	std::printf( "\n  elementFold()'s E_K under %s against the host's edgeShares() at the same state\n",
	             std::getenv( "MEQ_TEST_DEVICE" ) );
	for ( auto const &w : fold.worstElements )
	{
		meq::SourceIntegrator::EdgeShare const &h = host[ static_cast< std::size_t >( w.element ) ];
		hostUnread += h.patch ? 1 : 0;
		read += w.edgeShare != 0.0 ? 1 : 0;
		double const apart = std::abs( w.edgeShare - h.value );
		double const relative = h.value != 0.0 ? apart/std::abs( h.value ) : apart;
		largest = std::max( largest, relative );
		if ( relative > 64.0*eps )
		{
			++differ;
			std::printf( "    element %d at ( %.4f, %.4f ): device %.8e, host %.8e, %.1f eps apart\n", w.element,
			             w.radius, w.z, w.edgeShare, double( h.value ), relative/eps );
		}
	}
	std::printf( "    %d of %d elements read an E_K, %d more than 64 eps from the host's; the largest relative "
	             "difference %.2e, %.1f eps; route evaluations %ld; unread (the patch) %d on the device, %d on the "
	             "host\n", read, ne, differ, largest, largest/eps, taken, fold.unreadShares, hostUnread );
	for ( std::size_t k = 0; k < fold.worstElements.size() && k < 4; ++k )
	{
		auto const &w = fold.worstElements[ k ];
		std::printf( "    element %d at ( %.4f, %.4f ): c_K/lambda_K %.4e, E_K %.4e (host %.4e)\n", w.element,
		             w.radius, w.z, w.ratio, w.edgeShare, host[ static_cast< std::size_t >( w.element ) ].value );
	}
	BOOST_TEST( differ == 0, "elementFold()'s E_K under the Device is more than 64 eps from the host's on "
	            << differ << " elements" );
	BOOST_TEST( fold.unreadShares == hostUnread );
	BOOST_TEST( taken > 0, "elementFold() did not take the cut rule's device route" );
	BOOST_TEST( read > 0, "no element's E_K is read, so the check cannot see the edge share" );
	std::fflush( stdout );
}
