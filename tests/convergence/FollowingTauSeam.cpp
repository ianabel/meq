// setTauFollowsReaction()'s face stabilisation through upstream's device seam
// (DarcyHybridization::NPCResidual() and NPCGradient() with a `tau` callable;
// meq::DeviceFaceTauInputs; DEVICE-PLAN.md section 8): the batched route
// against the element loop, under an mfem::Device.
//
// MEQ_TEST_DEVICE configures the Device before any case runs, `debug` and
// `cuda` registered as FollowingTauSeam_<device>; unset, the case runs on the
// host, where no device operator exists and both runs are the element loop.
//
// WHAT THE ARM ASSERTS: with the per-element tau on a NormalisedMHD source
// whose follow branch binds, the seam is taken -- the device integrand, T_K and
// g_K by a kernel (DevicePlasmaLoops::elementTau()), the face tau and the
// gradient's rank-one block handed to upstream's NPCResidual() and
// NPCGradient( ..., dtau, tauGrad ), batched with the live face constraint
// admitted -- and with it switched off (GradShafranovSolver::setFaceTauSeam())
// the residual and gradient are MFEM's element loop on the stabilisation's
// host Eval() and ElementTauDiffusionIntegrator's block. Both under
// AssemblyMode::Batched, so the switch is the one difference. The two reach
// the same answer, globally to the accuracy every final quantity is held to,
// in the same number of Newton steps. The follow branch is shown to bind by the
// answer moving against the same solve without it, by far more than the parity
// bound, so a case whose tau never followed cannot pass.
//
// WHAT IT DOES NOT COVER: the cut rule, whose cut elements' T_K is the host's
// and beside which the seam declines; the border columns' face term and the
// frozen reconstruction stay host loops (DEVICE-PLAN.md section 8, stages 4 and
// 5), and a rotating source has no device integrand at all, so the driver
// still refuses the key under --device.

#define BOOST_TEST_MODULE FollowingTauSeam
#include <boost/test/unit_test.hpp>

#include "meq/Accuracy.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"
#include "meq/SourceView.hpp"

#include "convergence/ConvergenceHarness.hpp"
#include "convergence/RoundOffFloor.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

using meq::GradShafranovSolver;

namespace
{
	char const *requestedDevice()
	{
		char const *const requested = std::getenv( "MEQ_TEST_DEVICE" );
		return requested != nullptr && *requested != '\0' ? requested : nullptr;
	}

	/// A function-local static, as in DeviceRowsTests.cpp, because a
	/// namespace-scope mfem::Device may be constructed before MFEM's own
	/// singleton.
	struct DeviceFromEnvironment
	{
		DeviceFromEnvironment()
		{
			if ( char const *const requested = requestedDevice() )
				static mfem::Device device( requested );
		}
	};

	struct Run
	{
		int iterations = 0;
		double axis = 0.0;
		std::vector<double> potential;
		bool deviceIntegrand = false;
		bool seam = false;
		bool residualBatched = false;
		bool gradientBatched = false;
		std::vector<double> merits;
		/// The cut rule's device route's evaluations, and whether the
		/// per-element tau's last table was a kernel's.
		long cutEvaluations = 0;
		bool tableOnDevice = false;
		/// The solve's refusal, empty where it converged.
		std::string failure;
	};

	/// The accuracy every final quantity is held to, in either format: the
	/// seam's answer against the element loop's.
	double const parityBound = meq::defaultAccuracyTarget;

	/// The confined eigenproblem of PlasmaConnectivity's fold case, with p' a
	/// Hermite spline -- a kind the device integrand has a POD form for --
	/// quadratic in Psi_N so that dF/dpsi, which the following tau reads,
	/// varies across the plasma.
	Run solve( bool seam, double theta )
	{
		std::vector<meq::Knot> knots;
		for ( double psi : { -1.0, 0.0, 1.0, 2.0 } )
			knots.push_back( meq::Knot{ psi, 0.6*psi + 0.4*psi*psi, 0.6 + 0.8*psi } );
		auto const pPrime = std::make_shared<meq::SplineProfile const>( knots );
		auto const ggPrime = std::make_shared<meq::ConstantProfile const>( 0.0 );
		double const start = 0.2;

		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			8, 16, mfem::Element::TRIANGLE, false, 0.8, 1.6 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			mesh.GetVertex( v )[ 0 ] += 0.6;
			mesh.GetVertex( v )[ 1 ] -= 0.8;
		}

		mfem::FunctionCoefficient guess( [ start ]( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 1.0;
			double const dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
			return t > 0.0 ? start*t : 0.0;
		} );
		mfem::ConstantCoefficient zero( 0.0 );
		meq::NormalisedMHDSource source( pPrime, ggPrime, start, 1.0 );
		source.setPlasmaSupport( true );

		GradShafranovSolver solver( mesh, 2 );
		solver.setAssemblyMode( GradShafranovSolver::AssemblyMode::Batched );
		solver.setFaceTauSeam( seam );
		if ( theta > 0.0 )
			solver.setTauFollowsReaction( theta );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-9, meq::newtonTolerance( 1.0e-12 ), 40 );
		solver.setSource( source, start );
		solver.setBoundaryData( zero );
		solver.solve();

		Run out;
		out.iterations = solver.newtonIterations();
		out.axis = solver.psiAxis();
		mfem::GridFunction const &potential = solver.potential();
		auto const *const values = potential.HostRead();
		out.potential.assign( values, values + potential.Size() );
		out.deviceIntegrand = solver.deviceIntegrandTaken();
		out.seam = solver.faceTauSeamInUse();
		out.residualBatched = solver.batchedNonlinearResidualTaken();
		out.gradientBatched = solver.batchedNonlinearGradientTaken();
		out.merits = solver.newtonResiduals();
		out.tableOnDevice = solver.elementTauTakenOnDevice();
		return out;
	}

	/*
	 * THE CUT RULE: CutRouteParity's j = 0 box -- LimiterCurve's box at
	 * n = 16, k = 2, confined at fixed labels psi_ax = 0.30 and psi_b = 0.02,
	 * so the edge is a curve through the box and the source jumps across it
	 * -- with CutRouteParity's constant p', 0.45, tilted to 0.30 + 0.30 Psi_N
	 * (the same mean), so that c = (1/R) dF/dpsi is 1.07 for T_K to read
	 * where the constant has none, and its constant g g'; with
	 * the per-element tau, whose cut elements' T_K and g_K are
	 * meq::DeviceCutRoute's under a Device (CutQuantity::ElementTau,
	 * ElementTauRow: the inside rule and the rule's own motion).
	 */
	Run solveCut( bool seam, double theta )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( meq::tests::standardBox(), 16 );
		meq::tests::Rectangle const box = meq::tests::standardBox();
		mfem::FunctionCoefficient guess( [ box ]( mfem::Vector const &x )
		{
			return 0.30*std::sin( M_PI*( x( 0 ) - box.minRadius )/box.width() )
			       *std::sin( M_PI*( x( 1 ) - box.zMin )/box.height() );
		} );
		mfem::ConstantCoefficient zero( 0.0 );
		std::vector<meq::Knot> knots;
		for ( double psi : { -1.0, 0.0, 1.0, 2.0 } )
			knots.push_back( meq::Knot{ psi, 0.30 + 0.30*psi, 0.30 } );
		meq::NormalisedMHDSource source( std::make_shared<meq::SplineProfile const>( knots ),
		                                 std::make_shared<meq::ConstantProfile const>( 0.30 ), 0.30, 1.0 );
		source.setNormalisation( 0.30, 0.02 );
		source.setPlasmaSupport( true );

		GradShafranovSolver solver( mesh, 2 );
		solver.setAssemblyMode( GradShafranovSolver::AssemblyMode::Batched );
		solver.setFaceTauSeam( seam );
		if ( theta > 0.0 )
			solver.setTauFollowsReaction( theta );
		solver.setSource( source );
		solver.setBoundaryData( zero );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-9, meq::newtonTolerance( 1.0e-12 ), 40 );
		solver.setCutPlasmaEdge( true );
		Run out;
		try
		{
			solver.solve();
		}
		catch ( std::exception const &e )
		{
			out.failure = e.what();
		}

		out.iterations = solver.newtonIterations();
		out.axis = solver.psiAxis();
		mfem::GridFunction const &potential = solver.potential();
		auto const *const values = potential.HostRead();
		out.potential.assign( values, values + potential.Size() );
		out.deviceIntegrand = solver.deviceIntegrandTaken();
		out.seam = solver.faceTauSeamInUse();
		out.residualBatched = solver.batchedNonlinearResidualTaken();
		out.gradientBatched = solver.batchedNonlinearGradientTaken();
		out.merits = solver.newtonResiduals();
		out.cutEvaluations = solver.cutDeviceEvaluations();
		out.tableOnDevice = solver.elementTauTakenOnDevice();
		return out;
	}

	/// |a - b| over |a|, every coefficient of psi_h: a global measure.
	double relativeDifference( Run const &a, Run const &b )
	{
		double difference = 0.0, size = 0.0;
		for ( std::size_t i = 0; i < a.potential.size(); ++i )
		{
			double const d = a.potential[ i ] - b.potential[ i ];
			difference += d*d;
			size += a.potential[ i ]*a.potential[ i ];
		}
		return std::sqrt( difference/size );
	}

	double worstDifference( Run const &a, Run const &b )
	{
		double worst = 0.0;
		for ( std::size_t i = 0; i < a.potential.size(); ++i )
			worst = std::max( worst, std::abs( a.potential[ i ] - b.potential[ i ] ) );
		return worst;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

BOOST_AUTO_TEST_CASE( theBatchedSeamReproducesTheElementLoop )
{
	double const theta = 50.0;
	// THE ELEMENT LOOP UNDER A DEVICE IS ITSELF ASSERTED: it is the fallback
	// meq::DeviceNPCOperator documents for any call the batched route
	// declines, so a loop that does not converge is a defect of its own, named
	// here, and the seam's parity is then not measured.
	Run loop;
	std::string loopFailure;
	try
	{
		loop = solve( false, theta );
	}
	catch ( std::exception const &e )
	{
		loopFailure = e.what();
	}
	Run const seam = solve( true, theta );
	Run const plain = solve( true, 0.0 );
	char const *const device = requestedDevice();
	if ( !loopFailure.empty() )
	{
		std::printf( "\n  THE FOLLOWING TAU under %s: the element loop fails; the seam takes %d Newton steps "
		             "to psi_ax %.9e (seam %d, batched residual %d, gradient %d)\n", device ? device : "no Device",
		             seam.iterations, seam.axis, seam.seam, seam.residualBatched, seam.gradientBatched );
		std::fflush( stdout );
		BOOST_ERROR( "MFEM's element loop on the following tau (setFaceTauSeam( false )) under "
		             << ( device ? device : "no Device" ) << " does not converge: " << loopFailure
		             << ". It is meq::DeviceNPCOperator's fallback when the batched route declines; "
		             "the seam's parity cannot be measured until it does (TODO, the following tau)" );
		BOOST_TEST( seam.seam == ( device != nullptr && meq::deviceKernelsBuilt() ) );
		return;
	}

	double const parity = relativeDifference( loop, seam );
	double const follows = relativeDifference( loop, plain );
	double const bound = parityBound;

	std::printf( "\n  THE FOLLOWING TAU, the element loop against the seam, under %s\n", device ? device : "no Device" );
	auto print = []( char const *label, Run const &r )
	{
		std::printf( "    %-13s newton %2d  psi_ax %.9e  seam %d  batched residual %d gradient %d  "
		             "device integrand %d\n", label, r.iterations, r.axis, r.seam, r.residualBatched,
		             r.gradientBatched, r.deviceIntegrand );
	};
	print( "element loop", loop );
	print( "seam", seam );
	print( "no follow", plain );
	std::printf( "    |psi_h| relative: seam against loop %.3e (max %.3e); following against not %.3e\n",
	             parity, worstDifference( loop, seam ), follows );
	std::printf( "    merits, loop:" );
	for ( double m : loop.merits )
		std::printf( " %.3e", m );
	std::printf( "\n    merits, seam:" );
	for ( double m : seam.merits )
		std::printf( " %.3e", m );
	std::printf( "\n" );
	std::fflush( stdout );

	// solve() throws where Newton does not converge.
	BOOST_TEST( follows > 100.0*bound,
	            "the following tau moves psi_h by " << follows << " relative, against " << 100.0*bound
	            << ": its branch hardly binds, so the parity below cannot fail. Raise theta" );
	BOOST_TEST( seam.iterations == loop.iterations,
	            "Newton took " << seam.iterations << " steps on the seam and " << loop.iterations
	            << " on the element loop: the seam's tau or its d tau/d u is not the stabilisation's "
	            "Eval() and EvalGrad()" );
	BOOST_TEST( parity <= bound, "the seam's psi_h is " << parity << " from the element loop's, against " << bound );

	// STEP BY STEP, not only the count: both Jacobians are exact, so every
	// merit above the format's floor agrees to a part in a thousand. A seam
	// whose d tau/d u is missing takes a different step from the second on.
	std::size_t const steps = std::min( loop.merits.size(), seam.merits.size() );
	for ( std::size_t i = 1; i < steps; ++i )
	{
		if ( !meq::tests::aboveTheFormatsFloor( loop.merits[ i ], loop.merits.front(), 1.0e3 ) )
			continue;
		BOOST_TEST( std::abs( seam.merits[ i ] - loop.merits[ i ] ) <= 1.0e-3*loop.merits[ i ],
		            "step " << i << ": the seam's merit " << seam.merits[ i ] << " against the element loop's "
		            << loop.merits[ i ] << " -- the seam's tau or its d tau/d u is not EvalGrad()'s" );
	}
	BOOST_TEST( std::abs( seam.axis - loop.axis ) <= bound*std::abs( loop.axis ) );

	// THE ROUTES, which parity alone cannot show: a fallback reproduces the
	// element loop trivially.
	BOOST_TEST( !loop.seam );
	BOOST_TEST( !loop.residualBatched, "with the seam off the live face constraint must keep the element loop" );
	if ( device == nullptr )
		return;
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "    device %s: the route claims are SKIPPED -- this build has no device kernels "
		             "(MEQ's *Device.cpp files are host stubs without CUDA)\n", device );
		return;
	}
	BOOST_TEST( seam.deviceIntegrand, "the device integrand was not taken" );
	BOOST_TEST( seam.seam, "the following tau was not handed to upstream's seam" );
	BOOST_TEST( seam.residualBatched, "the residual fell back to the element loop" );
	BOOST_TEST( seam.gradientBatched, "the gradient fell back to the element loop" );
	BOOST_TEST( seam.tableOnDevice, "the per-element tau's table was the host's" );
}

/*
 * AND ON THE CUT RULE, where the cut elements' T_K and g_K are
 * meq::DeviceCutRoute's (solveCut()): the seam against the element loop, as
 * above, at two margins, theta and 2 theta, and the cut route's evaluations
 * required on the device arms. At j = 0 c+ does not vanish at the label, so
 * g_K's edge motion is live.
 *
 * THE POWER: a seam that dropped T_K would give one psi_h at both margins,
 * so at one of them it would miss the element loop by at least half the
 * loop's own change between them -- held above a hundred times the parity
 * bound. Not against the solve with no following tau: on this source, c =
 * 1.07, that one stalls at a merit of 6.3e-6 from 6.2e-2 in both builds,
 * and at theta/2 in double at 4.8e-6 (TODO, TAU_K).
 */
BOOST_AUTO_TEST_CASE( theBatchedSeamReproducesTheElementLoopOnTheCutRule )
{
	double const theta = 200.0;
	char const *const device = requestedDevice();
	// The cut rule is refused under a Device in a build without device
	// kernels (setCutPlasmaEdge()), so there is nothing here to compare.
	if ( device != nullptr && !meq::deviceKernelsBuilt() )
	{
		std::printf( "\n  THE PER-ELEMENT TAU ON THE CUT RULE under %s: SKIPPED -- this build has no device kernels, "
		             "and the cut rule is refused under a Device without them\n", device );
		return;
	}
	std::printf( "\n  THE PER-ELEMENT TAU ON THE CUT RULE, the element loop against the seam, under %s\n",
	             device ? device : "no Device" );
	std::vector< double > margins{ theta, 2.0*theta };
	std::vector< Run > loops, seams;
	for ( double margin : margins )
	{
		loops.push_back( solveCut( false, margin ) );
		seams.push_back( solveCut( true, margin ) );
	}
	auto print = []( char const *label, double margin, Run const &r )
	{
		std::printf( "    %-13s theta %5.0f  newton %2d  seam %d  batched residual %d gradient %d  device integrand %d  "
		             "cut route %ld  table on the device %d\n      merits", label, margin, r.iterations, r.seam,
		             r.residualBatched, r.gradientBatched, r.deviceIntegrand, r.cutEvaluations, r.tableOnDevice );
		for ( double m : r.merits )
			std::printf( " %.3e", m );
		std::printf( "%s%s\n", r.failure.empty() ? "" : "\n      DOES NOT CONVERGE: ", r.failure.c_str() );
	};
	bool converged = true;
	for ( std::size_t i = 0; i < margins.size(); ++i )
	{
		print( "element loop", margins[ i ], loops[ i ] );
		print( "seam", margins[ i ], seams[ i ] );
		for ( Run const *r : { &loops[ i ], &seams[ i ] } )
		{
			BOOST_TEST( r->failure.empty(), ( r == &loops[ i ] ? "the element loop" : "the seam" ) << " at theta "
			            << margins[ i ] << " does not converge: " << r->failure );
			converged = converged && r->failure.empty();
		}
	}
	if ( !converged )
		return;
	double const moves = relativeDifference( loops[ 0 ], loops[ 1 ] );
	std::printf( "    |psi_h| relative: the loop at theta against 2 theta %.3e\n", moves );
	BOOST_TEST( moves > 100.0*parityBound, "the element loop's psi_h moves by " << moves << " between theta and "
	            "2 theta, against " << 100.0*parityBound << ": a seam without T_K would pass. Raise theta" );
	for ( std::size_t i = 0; i < margins.size(); ++i )
	{
		Run const &loop = loops[ i ];
		Run const &seam = seams[ i ];
		double const parity = relativeDifference( loop, seam );
		std::printf( "    theta %5.0f: seam against loop %.3e (max %.3e)\n", margins[ i ], parity,
		             worstDifference( loop, seam ) );
		BOOST_TEST( seam.iterations == loop.iterations, "Newton took " << seam.iterations << " steps on the seam and "
		            << loop.iterations << " on the element loop at theta " << margins[ i ] );
		BOOST_TEST( parity <= parityBound, "the seam's psi_h is " << parity << " from the element loop's at theta "
		            << margins[ i ] << ", against " << parityBound );
		BOOST_TEST( !loop.seam );
		if ( device == nullptr )
			continue;
		BOOST_TEST( seam.seam, "the per-element tau was not handed to upstream's seam" );
		BOOST_TEST( seam.residualBatched, "the residual fell back to the element loop" );
		BOOST_TEST( seam.gradientBatched, "the gradient fell back to the element loop" );
		BOOST_TEST( seam.cutEvaluations > 0, "the cut rule's device route was not taken" );
		BOOST_TEST( seam.tableOnDevice, "the per-element tau's table was the host's" );
	}
	std::fflush( stdout );
}
