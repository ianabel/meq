// THE EXACT CUT RULE UNDER A DEVICE REPRODUCES THE HOST: EDGE-NEWTON-PLAN.md
// CE-6's acceptance, at the library; the driver's own runs under a Device
// beside a confined source wait for CE-6's remainder.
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
//   * theEstimatorsCutTermsAreTheHostLoopsElementByElement: the residual
//     estimator's label terms on the cut elements (ADAPTIVE-SESSION-PLAN.md
//     AS-5), L2's share of eta_1 and L1, from the route's kernel and from the
//     host loop on ONE solved state, element by element: the j = 0 box under
//     the conductor split, two filament rings outside it, so that I_r psi_c
//     shifts the level set and the rings' field enters L1's |B|.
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
#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/Estimator.hpp"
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

// THE ESTIMATOR'S CUT TERMS FROM THE KERNEL ARE THE HOST LOOP'S, ELEMENT BY
// ELEMENT, ON ONE STATE (ADAPTIVE-SESSION-PLAN.md AS-5).
BOOST_AUTO_TEST_CASE( theEstimatorsCutTermsAreTheHostLoopsElementByElement )
{
	if ( !onDevice() )
	{
		std::printf( "\n  theEstimatorsCutTermsAreTheHostLoopsElementByElement: SKIPPED -- no Device; "
		             "MEQ_TEST_DEVICE runs it\n" );
		return;
	}
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "\n  theEstimatorsCutTermsAreTheHostLoopsElementByElement: SKIPPED -- this build has no device "
		             "kernels, and the cut rule is refused under a Device without them\n" );
		return;
	}
	/*
	 * Two rings outside the box [ 0.5, 1.5 ] x [ -0.5, 0.5 ]: with the datum
	 * on the PHYSICAL flux zero, the physical problem is the j = 0 case's
	 * own, and the solved field is psi_p = psi - psi_c, psi_c about 0.1
	 * across the box against psi_ax = 0.3.
	 */
	/*
	 * THE j = 0 BOX IS A KNIFE EDGE (M-512), and the split moves its discrete
	 * problem: the level set reads I_r psi_c. Under cuda the solve stalls at
	 * 6e4 and 4e4 A and at a quarter of that (TODO, *The j = 0 box under the
	 * split stalls*) and converges at a sixteenth. So the sweep starts there,
	 * and the first scale that solves is the state; one must. The rings' B
	 * against q_h's on the cut elements is measured below: a wrong conductor
	 * term must move L1 by far more than the gap asserted.
	 */
	std::unique_ptr< meq::ConductorField > rings;
	std::unique_ptr< JumpCase > solved;
	for ( double scale = 1.0/16.0; scale >= 1.0/256.0 && !solved; scale /= 4.0 )
	{
		auto field = std::make_unique< meq::ConductorField >();
		field->add( meq::CurrentFilament( 1.1, 0.9, 6.0e4*scale ) );
		field->add( meq::CurrentFilament( 0.8, -0.85, -4.0e4*scale ) );
		auto c = std::make_unique< JumpCase >();
		c->solver->setConductorField( *field );
		std::string const failure = solveOf( *c->solver );
		std::printf( "  the rings at %.4g of full current: %s; residuals%s\n", scale,
		             failure.empty() ? "converged" : "did not solve", historyOf( *c->solver ).c_str() );
		if ( failure.empty() )
		{
			rings = std::move( field );
			solved = std::move( c );
		}
	}
	BOOST_TEST_REQUIRE( solved != nullptr, "the j = 0 case under the split solves at no ring current swept" );
	JumpCase &c = *solved;
	c.solver->postProcess();

	meq::ResidualEstimator estimator( *c.solver, *c.source );
	using Term = meq::ResidualEstimator::Term;
	mfem::Vector const deviceLabel( estimator.labelIndicator() );
	mfem::Vector const deviceDivergence( estimator.localSquares( Term::Divergence ) );
	int const served = estimator.deviceCutElements();
	int const deviceHost = estimator.hostCutElements();
	estimator.setDeviceCutTerms( false );
	mfem::Vector const hostLabel( estimator.labelIndicator() );
	mfem::Vector const hostDivergence( estimator.localSquares( Term::Divergence ) );
	int const hostCut = estimator.hostCutElements();
	BOOST_TEST_REQUIRE( estimator.deviceCutElements() == 0 );

	// The rings' share of |B| on the cut elements, at their centroids.
	double ringShare = 0.0;
	{
		mfem::GridFunction const &flux = c.solver->flux();
		flux.HostRead();
		mfem::IntegrationPoint centroid;
		centroid.Set2( 1.0/3.0, 1.0/3.0 );
		for ( int e = 0; e < c.mesh.GetNE(); ++e )
		{
			if ( !( hostLabel( e ) > 0.0 ) )
				continue;
			mfem::Vector at;
			mfem::IsoparametricTransformation transformation;
			c.mesh.GetElementTransformation( e, &transformation );
			transformation.Transform( centroid, at );
			mfem::Vector q;
			flux.GetVectorValue( e, centroid, q );
			double ringR = 0.0;
			double ringZ = 0.0;
			rings->poloidalField( at( 0 ), at( 1 ), ringR, ringZ );
			ringShare = std::max( ringShare, std::hypot( ringR, ringZ )/std::hypot( q( 0 ), q( 1 ) ) );
		}
	}

	double worstLabel = 0.0;
	double worstDivergence = 0.0;
	double largestLabel = 0.0;
	for ( int e = 0; e < c.mesh.GetNE(); ++e )
	{
		largestLabel = std::max( largestLabel, hostLabel( e ) );
		if ( hostLabel( e ) > 0.0 )
			worstLabel = std::max( worstLabel, std::abs( deviceLabel( e ) - hostLabel( e ) )/hostLabel( e ) );
		else
			BOOST_CHECK_EQUAL( deviceLabel( e ), 0.0 );
		if ( hostDivergence( e ) > 0.0 )
			worstDivergence = std::max( worstDivergence,
			                            std::abs( deviceDivergence( e ) - hostDivergence( e ) )/hostDivergence( e ) );
	}
	std::printf( "\n  THE ESTIMATOR'S CUT TERMS, KERNEL AGAINST HOST LOOP, ONE STATE: the j = 0 box under the "
	             "split, %d elements\n"
	             "    cut elements: %d served by the device and %d by the host loop beside them; %d by the host "
	             "loop alone\n"
	             "    largest L1 %.4e; worst relative gap, L1 %.3e, eta_1^2 %.3e; the rings' |B| up to %.3e of "
	             "q_h's\n",
	             c.mesh.GetNE(), served, deviceHost, hostCut, largestLabel, worstLabel, worstDivergence, ringShare );
	// Every cut element is read, by the device or beside it, and the device
	// reads most of them.
	BOOST_CHECK_EQUAL( served + deviceHost, hostCut );
	BOOST_CHECK_GT( served, 0 );
	BOOST_CHECK_GT( largestLabel, 0.0 );
	// The monomial change of basis against MFEM's CalcShape: ten digits,
	// where the cycle table prints five.
	BOOST_CHECK_LE( worstLabel, 1e-10 );
	BOOST_CHECK_LE( worstDivergence, 1e-10 );
	// And the conductors' term is large enough to be seen by that bound.
	BOOST_CHECK_GE( ringShare, 1e-6 );
}
