// setTauFollowsReaction()'s face stabilisation through upstream's device seam
// (DarcyHybridization::NPCResidual() and NPCGradient() with a `tau` callable;
// meq::DeviceFaceTauInputs; DEVICE-PLAN.md section 8): the batched route
// against the element loop, under an mfem::Device.
//
// MEQ_TEST_DEVICE configures the Device before any case runs, `debug` and
// `cuda` registered as FollowingTauSeam_<device>; unset, the case runs on the
// host, where no device operator exists and both modes are the element loop.
//
// WHAT THE ARM ASSERTS: with the following tau on a NormalisedMHD source whose
// follow branch binds, AssemblyMode::Batched takes the seam -- the device
// integrand, the face tau handed to it, and upstream's batched residual and
// gradient with the live face constraint admitted -- AssemblyMode::Serial
// takes none of them, and the two reach the same answer in the same number of
// Newton steps. The follow branch is shown to bind by the answer moving
// against the same solve without it, by far more than the parity bound, so a
// case whose tau never followed cannot pass.
//
// WHAT IT DOES NOT COVER: the border columns' face term and the frozen
// reconstruction stay host loops (DEVICE-PLAN.md section 8, stages 4 and 5),
// and a rotating source has no device integrand at all, so the driver still
// refuses the key under --device.

#define BOOST_TEST_MODULE FollowingTauSeam
#include <boost/test/unit_test.hpp>

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"
#include "meq/SourceView.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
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
	};

	/// The confined eigenproblem of PlasmaConnectivity's fold case, with p' a
	/// Hermite spline -- a kind the device integrand has a POD form for --
	/// quadratic in Psi_N so that dF/dpsi, which the following tau reads,
	/// varies across the plasma.
	Run solve( GradShafranovSolver::AssemblyMode mode, double theta )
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
		solver.setAssemblyMode( mode );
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
		return out;
	}

	double worstDifference( Run const &a, Run const &b )
	{
		double worst = 0.0;
		for ( std::size_t i = 0; i < a.potential.size(); ++i )
			worst = std::max( worst, std::abs( a.potential[ i ] - b.potential[ i ] ) );
		return worst;
	}

	double largest( Run const &a )
	{
		double big = 0.0;
		for ( double v : a.potential )
			big = std::max( big, std::abs( v ) );
		return big;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

BOOST_AUTO_TEST_CASE( theBatchedSeamReproducesTheElementLoop )
{
	double const theta = 50.0;
	Run const serial = solve( GradShafranovSolver::AssemblyMode::Serial, theta );
	Run const batched = solve( GradShafranovSolver::AssemblyMode::Batched, theta );
	Run const plain = solve( GradShafranovSolver::AssemblyMode::Serial, 0.0 );

	double const scale = largest( serial );
	double const parity = worstDifference( serial, batched );
	double const follows = worstDifference( serial, plain );
	// The accuracy every final quantity is held to, in either format.
	double const bound = 5.0e-7*scale;

	char const *const device = requestedDevice();
	std::printf( "\n  THE FOLLOWING TAU, serial against batched, under %s\n", device ? device : "no Device" );
	std::printf( "    serial   newton %2d  psi_ax %.9e  seam %d  batched residual %d gradient %d\n",
	             serial.iterations, serial.axis, serial.seam, serial.residualBatched, serial.gradientBatched );
	std::printf( "    batched  newton %2d  psi_ax %.9e  seam %d  batched residual %d gradient %d  "
	             "device integrand %d\n", batched.iterations, batched.axis, batched.seam,
	             batched.residualBatched, batched.gradientBatched, batched.deviceIntegrand );
	std::printf( "    without the following tau: newton %2d  psi_ax %.9e\n", plain.iterations, plain.axis );
	std::printf( "    max |psi_h| %.3e; serial against batched %.3e; against no following tau %.3e\n",
	             scale, parity, follows );
	std::fflush( stdout );

	// solve() throws where Newton does not converge.
	BOOST_TEST( follows > 100.0*bound,
	            "the following tau moves psi_h by " << follows << " against " << 100.0*bound
	            << ": its branch hardly binds, so the parity below cannot fail. Raise theta" );
	BOOST_TEST( batched.iterations == serial.iterations,
	            "Newton took " << batched.iterations << " steps batched and " << serial.iterations
	            << " serial: the seam's tau or its d tau/d u is not the stabilisation's Eval() and EvalGrad()" );
	BOOST_TEST( parity <= bound, "serial and batched answers " << parity << " apart, against " << bound );
	BOOST_TEST( std::abs( serial.axis - batched.axis ) <= 5.0e-7*std::abs( serial.axis ) );

	// THE ROUTES, which parity alone cannot show: a fallback reproduces the
	// element loop trivially.
	BOOST_TEST( !serial.seam );
	BOOST_TEST( !serial.residualBatched );
	if ( device == nullptr )
		return;
	if ( !meq::deviceKernelsBuilt() )
	{
		std::printf( "    device %s: the route claims are SKIPPED -- this build has no device kernels "
		             "(MEQ's *Device.cpp files are host stubs without CUDA)\n", device );
		return;
	}
	BOOST_TEST( batched.deviceIntegrand, "the device integrand was not taken" );
	BOOST_TEST( batched.seam, "the following tau was not handed to upstream's seam" );
	BOOST_TEST( batched.residualBatched, "the residual fell back to the element loop" );
	BOOST_TEST( batched.gradientBatched, "the gradient fell back to the element loop" );
}
