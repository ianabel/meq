#define BOOST_TEST_MODULE WarmStartConvergence
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "mfem.hpp"

#include "RoundOffFloor.hpp"

#include "meq/Estimator.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PointLocator.hpp"
#include "meq/Sampler.hpp"
#include "meq/Source.hpp"
#include "meq/WarmStart.hpp"

#include "analytic/ManufacturedNonlinear.hpp"
#include "convergence/ConvergenceHarness.hpp"

/*
 * STAGE 7d: RESTARTING A SOLVE FROM ANOTHER ONE, AT THE ORDER IT WAS COMPUTED
 * WITH.
 *
 * docs/running.rst argues that the full-order route is worth a
 * dependency and the structured-grid route is not a substitute for it. This file
 * is that argument as measurements, because the difference is exactly the sort
 * that a working restart hides: BOTH routes converge, and the cheap one simply
 * does less than it looks. A guess is only a guess, so nothing fails -- the
 * iteration count is a little higher and nobody investigates.
 *
 * The problem throughout is HDG-GradShafranov Example 5, whose closed form makes
 * "how good is the guess" answerable rather than relative.
 */

namespace
{
	using meq::tests::EquilibriumSource;

	double const minRadius = 0.6;
	double const maxRadius = 1.4;
	double const zMin = -0.6;
	double const zMax = 0.6;

	meq::tests::Rectangle box()
	{
		return meq::tests::Rectangle{ minRadius, maxRadius, zMin, zMax };
	}

	mfem::Mesh makeMesh( int n )
	{
		return meq::tests::makeMesh( box(), n );
	}

	meq::analytic::ManufacturedNonlinear equilibrium()
	{
		return meq::analytic::ManufacturedNonlinear::example5();
	}

	/*
	 * THE INTERCHANGE ROUTE'S ARITHMETIC: psi on a structured ( R, Z ) grid, read
	 * back by bilinear interpolation. This is what a NetCDF file from another
	 * code offers and all it can offer -- no basis, no mesh, no elements.
	 *
	 * It is written here rather than in src/ because meq does not yet READ its
	 * own NetCDF files; what is under test is the arithmetic that route would
	 * use, which is what decides whether it is a substitute for the full-order
	 * one. Second order in the GRID spacing, whatever the solve's degree was.
	 */
	class BilinearGridCoefficient : public mfem::Coefficient
	{
		public:
			BilinearGridCoefficient( meq::GridSampler const &sampler,
			                         std::vector<double> values,
			                         double outsideIn )
				: nR( sampler.nodesR() ), nZ( sampler.nodesZ() ),
				  data( std::move( values ) ), outside( outsideIn )
			{
				dR = ( maxRadius - minRadius )/( nR - 1 );
				dZ = ( zMax - zMin )/( nZ - 1 );
			}

			mfem::real_t Eval( mfem::ElementTransformation &tr, // NOLINT(readability-identifier-naming)
			             mfem::IntegrationPoint const &ip ) override
			{
				mfem::Vector x( 2 );
				tr.Transform( ip, x );

				double const fi = ( x( 0 ) - minRadius )/dR;
				double const fj = ( x( 1 ) - zMin )/dZ;
				int i = static_cast<int>( std::floor( fi ) );
				int j = static_cast<int>( std::floor( fj ) );
				i = std::min( std::max( i, 0 ), nR - 2 );
				j = std::min( std::max( j, 0 ), nZ - 2 );

				double const s = std::min( std::max( fi - i, 0.0 ), 1.0 );
				double const t = std::min( std::max( fj - j, 0.0 ), 1.0 );

				double const v00 = at( i, j ), v10 = at( i + 1, j );
				double const v01 = at( i, j + 1 ), v11 = at( i + 1, j + 1 );
				if ( !std::isfinite( v00 ) || !std::isfinite( v10 )
				     || !std::isfinite( v01 ) || !std::isfinite( v11 ) )
					return outside;

				return ( 1.0 - s )*( 1.0 - t )*v00 + s*( 1.0 - t )*v10
				       + ( 1.0 - s )*t*v01 + s*t*v11;
			}

		private:
			double at( int i, int j ) const { return data[ j*nR + i ]; }

			int nR, nZ;
			std::vector<double> data;
			double outside;
			double dR, dZ;
	};

	/// A converged Example 5 solve, kept with everything a restart needs.
	struct Solved
	{
		std::unique_ptr<mfem::Mesh> mesh;
		std::unique_ptr<meq::GradShafranovSolver> solver;
	};

	/// A once-refined mesh, built fresh each time, so that no two live solvers
	/// share one. Nothing here has been shown to require that; it is the cheap
	/// side of a question not worth opening in a test about something else.
	mfem::Mesh refinedMesh( int n )
	{
		mfem::Mesh mesh = makeMesh( n );
		mesh.UniformRefinement();
		return mesh;
	}

	Solved solve( int order, int n, meq::Source const &source,
	              mfem::Coefficient &datum )
	{
		Solved out;
		out.mesh = std::make_unique<mfem::Mesh>( makeMesh( n ) );
		out.solver = std::make_unique<meq::GradShafranovSolver>( *out.mesh, order );
		out.solver->setSource( source );
		out.solver->setBoundaryData( datum );
		out.solver->solve();
		return out;
	}
}

/*
 * THE TRANSFER IS EXACT ONTO A REFINED MESH, AND THAT IS THE SHARPEST THING
 * THAT CAN BE ASSERTED ABOUT IT.
 *
 * Uniform refinement is nested, so every element of the fine mesh sits inside
 * one coarse element, and the coarse solution restricted to it is a polynomial
 * of degree k -- which the fine element's own P_k space represents exactly.
 * There is no approximation to make. So the transferred field must have the same
 * L2 error against the exact solution as the coarse field it came from, to
 * round-off, and any real number there is the transfer losing something.
 *
 * This is the check that a rate cannot make: an interpolation that quietly lost
 * an order would still produce a usable guess and a converging solve.
 */
BOOST_AUTO_TEST_CASE( theTransferIsExactOntoARefinedMesh )
{
	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	std::printf( "\n  transfer onto a refined mesh, Example 5\n" );
	std::printf( "    %2s %14s %14s %12s %8s\n",
	             "k", "L2 coarse", "L2 transferred", "relative", "missed" );

	for ( int order = 1; order <= 3; ++order )
	{
		Solved const coarse = solve( order, 8, source, exact );
		double const coarseError = coarse.solver->potentialError( exact );

		// The target: the same degree on a once-refined mesh, so the fine space
		// strictly contains the coarse function.
		mfem::Mesh fine = makeMesh( 8 );
		fine.UniformRefinement();
		meq::GradShafranovSolver fineSolver( fine, order );
		mfem::GridFunction transferred( &fineSolver.potentialSpace() );
		transferred = 0.0;

		meq::FieldTransfer transfer( *coarse.mesh );
		int const missed = transfer.transfer( coarse.solver->potential(), exact,
		                                      transferred );

		double const transferredError = transferred.ComputeL2Error( exact );
		double const relative =
			std::abs( transferredError - coarseError )/coarseError;

		std::printf( "    %2d %14.6e %14.6e %12.2e %8d\n",
		             order, coarseError, transferredError, relative, missed );
		std::fflush( stdout );

		BOOST_TEST( missed == 0,
		            "k = " << order << ": " << missed << " of "
		            << transfer.queried() << " nodes fell outside the coarse mesh, "
		            "which covers the same domain -- the point search is not "
		            "finding elements it should" );
		// MEASURED: 9.6e-7, 3.3e-9, 5.9e-8 at k = 1, 2, 3, through an
		// element-local L2 projection. Nodal interpolation instead gives 9%, 6%
		// and 11%, because meq's L2 spaces are on a GAUSS-LOBATTO basis whose dof
		// points include the element boundary -- where a discontinuous field has
		// two values and the search picks a side. Gauss quadrature points are
		// strictly interior, so the projection never evaluates on a jump. The
		// floor here is not gslib's search tolerance; see WarmStart.cpp.
		// **THE TWO ERRORS DIFFER BY AT MOST THE TWO SOLUTIONS' DIFFERENCE,
		// WHICH IS ABSOLUTE ROUND-OFF AND NOT A FRACTION OF THE ERROR.** A
		// relative bound on a pair of L2 errors tightens as those errors fall,
		// so at k = 3 it demands 6e-11 of two numbers a narrow format knows to
		// 3e-08. Measured in single, the transferred and coarse errors part by
		// 2.7e-08 at k = 2 and 3.1e-08 at k = 3 -- a quarter of one eps of
		// || psi || -- against a transfer that is genuinely lossy costing the
		// 9 per cent nodal interpolation gives. In double the historical
		// relative bound dominates and nothing moves. M-220.
		BOOST_TEST( std::abs( transferredError - coarseError )
		            < meq::tests::scalarAgreementFloor(
			            1.0e-5*coarseError,
			            coarse.solver->exactPotentialNorm( exact ) ),
		            "k = " << order << ": the transferred field has L2 error "
		            << transferredError << " against " << coarseError
		            << " for the field it came from, a relative difference of "
		            << relative << ". A refined space CONTAINS the coarse "
		            "solution, so this transfer has an exact answer and is not "
		            "producing it" );
	}
}

/*
 * THE TRANSFER IS THE SAME TRANSFER AT EVERY THREAD COUNT, TO THE BIT.
 *
 * meq::PointLocator::locate() and both of meq::FieldTransfer::transfer()'s
 * element loops are threaded, and the claim that licenses it is that each point
 * and each element is its own arithmetic in its own order, written to its own
 * place. So one thread and four must agree exactly -- not to round-off -- and
 * any difference is a write that two threads share. The meshes are NOT nested,
 * so the locator searches rather than finding every point in its first bin.
 *
 * It can only fail where the regions are compiled in, which the line it prints
 * says; a build without MFEM_USE_OPENMP and MFEM_THREAD_SAFE runs both arms
 * serially and agrees by construction.
 */
BOOST_AUTO_TEST_CASE( theTransferIsTheSameAtEveryThreadCount )
{
	int const order = 2;
	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	Solved const coarse = solve( order, 8, source, exact );
	mfem::Mesh target = makeMesh( 11 );
	meq::GradShafranovSolver targetSolver( target, order );

	auto transferAt = [ & ]( int threads, int &missed )
	{
#ifdef _OPENMP
		int const previous = omp_get_max_threads();
		omp_set_num_threads( threads );
#else
		(void)threads;
#endif
		mfem::GridFunction out( &targetSolver.potentialSpace() );
		out = 0.0;
		meq::FieldTransfer transfer( *coarse.mesh );
		missed = transfer.transfer( coarse.solver->potential(), exact, out );
#ifdef _OPENMP
		omp_set_num_threads( previous );
#endif
		return out;
	};

	int missedSerial = 0, missedThreaded = 0;
	mfem::GridFunction const serial = transferAt( 1, missedSerial );
	mfem::GridFunction const threaded = transferAt( 4, missedThreaded );

	int differing = 0;
	for ( int i = 0; i < serial.Size(); ++i )
		if ( serial( i ) != threaded( i ) )
			++differing;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
	char const *const compiled = "threaded";
#else
	char const *const compiled = "serial in both arms";
#endif
	std::printf( "\n  the transfer at 1 and 4 threads, k = %d, %s: %d of %d "
	             "coefficients differ, missed %d and %d\n", order, compiled,
	             differing, serial.Size(), missedSerial, missedThreaded );

	BOOST_TEST( differing == 0,
	            differing << " of " << serial.Size() << " transferred coefficients "
	            "differ between one thread and four. Each point and each element "
	            "is meant to be its own arithmetic written to its own place, so "
	            "some write in PointLocator::locate() or FieldTransfer::transfer() "
	            "is shared between threads" );
	BOOST_TEST( missedSerial == missedThreaded );
}

/*
 * THE SIMPLEST RESTART THERE IS: the same mesh, the same degree, and the answer
 * itself as the guess. The EXACT route of docs/running.rst, and
 * the one that isolates the seeding from the interpolation -- nothing is
 * interpolated here at all.
 */
BOOST_AUTO_TEST_CASE( anExactRestartFinishesImmediately )
{
	int const order = 3;
	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	Solved const first = solve( order, 8, source, exact );

	/*
	 * HOW MUCH OF THE ANSWER CAN BE HANDED BACK BEFORE IT BREAKS, which is what
	 * turns "the restart fails" into something actionable. Measured, k = 3,
	 * n = 8, the converged potential scaled and fed back as the guess:
	 *
	 *     0.0  ok    4 iterations      0.4  ok    4
	 *     0.1  ok    4                 0.8  ok    3   <- the guess IS helping
	 *     0.2  ok    4                 1.0  FAIL 30
	 *
	 * So it is not an amplitude limit and not a bad guess: everything up to 80%
	 * of the answer converges, and 80% converges FASTER than cold. Only the
	 * answer itself fails, and it fails at the iteration cap rather than
	 * diverging. That is the signature of a stopping test rather than of an
	 * iteration -- a relative tolerance measured against an initial residual that
	 * is already small has nothing left to ask for -- but it is a signature and
	 * not yet a diagnosis, and the residual histories are where to look next.
	 */
	for ( double scale : { 0.0, 0.1, 0.2, 0.4, 0.8, 1.0 } )
	{
		mfem::Mesh probeMesh = makeMesh( 8 );
		meq::GradShafranovSolver probe( probeMesh, order );
		mfem::GridFunction scaled( first.solver->potential() );
		scaled *= scale;
		probe.setSource( source );
		probe.setBoundaryData( exact );
		probe.setInitialGuess( scaled );
		bool ok = true;
		try { probe.solve(); } catch ( std::exception const & ) { ok = false; }
		std::printf( "    guess = %.1f x the answer: %s, %d iterations\n", scale,
		             ok ? "ok " : "FAIL", probe.newtonIterations() );
		std::fflush( stdout );
	}

	mfem::Mesh again = makeMesh( 8 );
	meq::GradShafranovSolver restarted( again, order );
	restarted.setSource( source );
	restarted.setBoundaryData( exact );
	restarted.setInitialGuess( first.solver->potential() );
	restarted.solve();

	std::printf( "\n  exact restart, k = %d: cold %d iterations, restarted %d\n",
	             order, first.solver->newtonIterations(),
	             restarted.newtonIterations() );
	std::fflush( stdout );

	BOOST_TEST( restarted.newtonIterations() <= 2,
	            "restarting from the converged answer took "
	            << restarted.newtonIterations() << " Newton iterations. Handed its "
	            "own solution the iteration should have nothing to do" );
	BOOST_TEST( restarted.newtonIterations() < first.solver->newtonIterations(),
	            "restarting from the converged answer took as many iterations as "
	            "starting cold, so the guess is not reaching the iterate" );
}

/*
 * AND IT IS WORTH SOMETHING -- IN ITERATIONS. THE FIRST RESIDUAL IS NO LONGER
 * THE INSTRUMENT, AND WHY NOT IS A PROPERTY OF NonlinearOrdering::NPC.
 *
 * This test used to assert || r_0 || fell by 10x, on the reasoning that Newton's
 * iteration count is coarse -- it moves in whole steps and a good guess often
 * buys less than one -- while || r_0 || is the quantity a guess actually
 * changes. That was true while the unknown was the TRACE ALONE: q and psi were
 * functions of it, so seeding psi and the trace seeded everything there was.
 *
 * UNDER NPC q IS AN UNKNOWN OF ITS OWN, AND meq DOES NOT SEED IT. prepare()
 * projects the guess onto the potential and the trace and leaves the flux block
 * at zero, deliberately: a guess for psi says nothing about q without
 * differentiating it, and the guess arrives as a bare mfem::Coefficient, which
 * cannot be differentiated. So the guessed state is INCONSISTENT in exactly the
 * row that couples them -- the flux equation q - (1/R) grad psi = 0 reads worst
 * when psi is the converged answer and q is zero -- and || r_0 || goes UP.
 * Measured here at k = 3: cold 1.771e-01, warm 2.638e-01, a factor of 1.5 the
 * wrong way.
 *
 * THE GUESS IS STILL DOING ITS JOB, WHICH IS WHY THIS IS A CHANGE OF INSTRUMENT
 * AND NOT A REGRESSION: the warm solve takes 2 Newton iterations against 4 cold
 * and lands on the same L2 error to every figure printed. The flux row is LINEAR
 * in q, so one Newton step recovers the q that belongs to the guessed psi and
 * the iteration proceeds from a genuinely warm state -- which is also why an
 * exact restart above still finishes in 1.
 *
 * THE FIX, IF THE STRONGER PROPERTY IS EVER WANTED, is to seed the flux:
 * darcyFlux = -(1/R) grad psi_guess, via GradientGridFunctionCoefficient, for
 * the setInitialGuess( GridFunction const & ) overload that has a differentiable
 * guess to work with. That is a small change with its own measurement to make,
 * and it is not done.
 *
 * The converged answer must not move. That is what separates a starting point
 * from data, and it is the same invariance the +5% Jacobian experiment relied
 * on: a guess that changed the answer would be entering as a boundary condition
 * or a source, not as a guess.
 */
BOOST_AUTO_TEST_CASE( aWarmStartCutsTheWorkAndNotTheAnswer )
{
	int const order = 3;
	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	Solved const coarse = solve( order, 8, source, exact );

	mfem::Mesh coldMesh = refinedMesh( 8 );
	mfem::Mesh warmMesh = refinedMesh( 8 );

	// Cold.
	meq::GradShafranovSolver cold( coldMesh, order );
	cold.setSource( source );
	cold.setBoundaryData( exact );
	cold.solve();

	// Warm, at full order.
	meq::GradShafranovSolver warm( warmMesh, order );
	mfem::GridFunction guess( &warm.potentialSpace() );
	guess = 0.0;
	meq::FieldTransfer transfer( *coarse.mesh );
	transfer.transfer( coarse.solver->potential(), exact, guess );

	warm.setSource( source );
	warm.setBoundaryData( exact );
	warm.setInitialGuess( guess );
	warm.solve();

	double const coldFirst = cold.newtonResiduals().front();
	double const warmFirst = warm.newtonResiduals().front();
	double const coldError = cold.potentialError( exact );
	double const warmError = warm.potentialError( exact );

	std::printf( "\n  warm start from a coarse solve, k = %d\n", order );
	std::printf( "    cold: || r_0 || = %.6e, %d iterations, L2 %.6e\n",
	             coldFirst, cold.newtonIterations(), coldError );
	std::printf( "    warm: || r_0 || = %.6e, %d iterations, L2 %.6e\n",
	             warmFirst, warm.newtonIterations(), warmError );
	std::printf( "    the guess moved the first residual by %.2fx "
	             "(NOT the instrument here -- see above)\n",
	             coldFirst/warmFirst );
	std::fflush( stdout );

	// STRICTLY fewer, not merely no more. Under NPC this is the whole of the
	// head start a psi-only guess can show, so a warm start that only matched
	// the cold iteration count would mean the guess was not reaching the solve
	// at all -- which is the failure this is here to catch, and it is the same
	// failure the old || r_0 || assertion was catching by another route.
	BOOST_TEST( warm.newtonIterations() < cold.newtonIterations(),
	            "the warm start took " << warm.newtonIterations()
	            << " Newton iterations against " << cold.newtonIterations()
	            << " cold, so the guess bought nothing. Under NPC the first "
	            "residual is not the instrument -- the flux block is unseeded, so "
	            "|| r_0 || can rise while the solve still starts warm -- and the "
	            "iteration count is what is left. If THAT has stopped moving, the "
	            "guess is not reaching the iterate" );

	// Six figures: a starting point must move the path and not the answer.
	// Six figures in double; in single the two paths part at round-off on
	// || psi || -- 1.4e-07 measured, about one eps of it -- and the fraction
	// of an error that is itself 6e-07 cannot express that. M-220.
	BOOST_TEST( std::abs( warmError - coldError )
	            < meq::tests::scalarAgreementFloor(
		            1.0e-6*coldError, cold.exactPotentialNorm( exact ) ),
	            "the warm start converged to L2 error " << warmError
	            << " where the cold start reached " << coldError
	            << ". A starting point must move the path and not the answer" );
}

/*
 * THE MEASUREMENT THAT JUSTIFIES THE GSLIB DEPENDENCY RATHER THAN ASSERTING IT.
 *
 * docs/output.rst, What the grid format costs: the structured-grid route is
 * SECOND ORDER in the grid spacing whatever the solve's degree, so restarting a k = 3 solve through
 * it discards most of what the solve computed. Both routes converge, which is
 * exactly why this needs measuring -- the cheap one does not fail, it just
 * quietly does less.
 *
 * The comparison is deliberately generous to the grid: 257 x 257 nodes, which is
 * far finer than the k = 3 mesh the field came from and far finer than anything a
 * plotting file would carry. If the full-order route did not win here it would
 * not be worth a dependency.
 */
BOOST_AUTO_TEST_CASE( fullOrderCarriesMoreThanAStructuredGrid )
{
	int const order = 3;
	int const gridNodes = 257;

	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	Solved const coarse = solve( order, 8, source, exact );
	double const coarseError = coarse.solver->potentialError( exact );

	mfem::Mesh fullMesh = refinedMesh( 8 );
	mfem::Mesh griddedMesh = refinedMesh( 8 );

	// Route one: full order, never leaving the finite element representation.
	meq::GradShafranovSolver full( fullMesh, order );
	mfem::GridFunction fullGuess( &full.potentialSpace() );
	fullGuess = 0.0;
	{
		meq::FieldTransfer transfer( *coarse.mesh );
		transfer.transfer( coarse.solver->potential(), exact, fullGuess );
	}
	double const fullGuessError = fullGuess.ComputeL2Error( exact );

	// Route two: out to a structured grid and back by bilinear interpolation,
	// over a SEQUENCE of grids -- because a single grid size cannot say what the
	// route costs. Bilinear interpolation is second order in the GRID spacing,
	// so its accuracy is a property of the file, not of the solve that wrote it.
	std::printf( "\n  full order against a structured grid, k = %d, mesh h = %.4f\n",
	             order, ( maxRadius - minRadius )/8.0 );
	std::printf( "    %10s %10s %14s %8s\n", "grid", "spacing", "L2 of guess", "rate" );
	std::printf( "    %10s %10s %14.6e %8s   <- the coarse solve itself\n",
	             "-", "-", coarseError, "-" );

	std::vector<double> gridErrors;
	std::vector<double> spacings;
	for ( int gridNodes : { 65, 129, 257 } )
	{
		meq::GridSampler sampler( *coarse.mesh, minRadius, maxRadius, gridNodes,
		                          zMin, zMax, gridNodes );
		std::vector<double> values;
		sampler.sample( coarse.solver->potential(), values,
		                std::numeric_limits<double>::quiet_NaN() );
		BilinearGridCoefficient grid( sampler, values, 0.0 );

		mfem::Mesh probeMesh = refinedMesh( 8 );
		meq::GradShafranovSolver probe( probeMesh, order );
		mfem::GridFunction gridGuess( &probe.potentialSpace() );
		gridGuess.ProjectCoefficient( grid );

		double const spacing = ( maxRadius - minRadius )/( gridNodes - 1 );
		double const error = gridGuess.ComputeL2Error( exact );
		spacings.push_back( spacing );
		gridErrors.push_back( error );

		std::printf( "    %10d %10.5f %14.6e", gridNodes, spacing, error );
		if ( gridErrors.size() > 1 )
		{
			std::size_t const i = gridErrors.size() - 1;
			std::printf( " %8.3f\n",
			             std::log( gridErrors[ i - 1 ]/gridErrors[ i ] )
			                 /std::log( spacings[ i - 1 ]/spacings[ i ] ) );
		}
		else
		{
			std::printf( " %8s\n", "-" );
		}
		std::fflush( stdout );
	}
	std::printf( "    %10s %10s %14.6e %8s   <- full order, no grid involved\n",
	             "-", "-", fullGuessError, "-" );
	std::fflush( stdout );

	// And what the full-order guess is worth as a starting point.
	full.setSource( source );
	full.setBoundaryData( exact );
	full.setInitialGuess( fullGuess );
	full.solve();

	std::printf( "    full order as a start: || r_0 || %.6e, %d Newton iterations\n",
	             full.newtonResiduals().front(), full.newtonIterations() );
	std::fflush( stdout );

	// THE FULL-ORDER GUESS IS THE COARSE SOLUTION, so its error against the exact
	// solution is the coarse discretisation error and nothing more. It has no
	// grid to depend on, which is the whole of its advantage.
	// Round-off on || psi ||, for the reason above: at k = 3 these two are
	// 5.99e-06 and 6.02e-06 and they part by 3.1e-08. M-220.
	BOOST_TEST( std::abs( fullGuessError - coarseError )
	            < meq::tests::scalarAgreementFloor(
		            1.0e-5*coarseError,
		            coarse.solver->exactPotentialNorm( exact ) ),
	            "the full-order guess has L2 error " << fullGuessError
	            << " where the solve it came from had " << coarseError
	            << ": the transfer is losing accuracy the representation already had" );

	// AND THE GRID ROUTE IS SECOND ORDER IN THE GRID SPACING, whatever degree the
	// solve was. That is docs/output.rst's claim and it is the whole
	// argument for the dependency, so it is measured rather than repeated.
	// MEASURED: 1.813 and 1.735 over 65 -> 129 -> 257 nodes, drifting DOWN from
	// two rather than up to it -- because by 257 nodes the grid error (1.01e-5)
	// is within a factor of two of the coarse solve's own (6.00e-6), which the
	// grid cannot represent better than. The sequence is leaving the asymptotic
	// regime from below, so the bound allows for that rather than demanding a
	// clean 2.
	for ( std::size_t i = 1; i < gridErrors.size(); ++i )
	{
		double const rate = std::log( gridErrors[ i - 1 ]/gridErrors[ i ] )
		                    /std::log( spacings[ i - 1 ]/spacings[ i ] );
		// AND THE CONTAMINANT IS NAMED IN THE PARAGRAPH ABOVE, so the pair
		// that runs into it is skipped rather than read: in single the finest
		// grid error is 1.06e-05 against a coarse solve at 6.02e-06, inside
		// the factor of two the comment says the grid cannot represent better
		// than, and the rate reads 1.689. The 65 -> 129 pair, clear of it,
		// reads 1.795. clearOfContaminant() is true unconditionally in double,
		// so both published rates still run there. M-220.
		if ( !meq::tests::clearOfContaminant( gridErrors[ i ], coarseError ) )
		{
			BOOST_TEST_MESSAGE(
				"  *** SKIPPED the grid rate at spacing " << spacings[ i ]
				<< ": the guess error " << gridErrors[ i ] << " is within a "
				"factor of two of the coarse solve's own " << coarseError
				<< ", which no grid can represent better than. M-220" );
			continue;
		}
		BOOST_TEST( rate > 1.7,
		            "the structured-grid guess converged at " << rate
		            << " in the grid spacing, not the second order bilinear "
		            "interpolation gives. If it is now higher, the interchange "
		            "route has stopped being the second-order thing "
		            "docs/output.rst describes" );
		BOOST_TEST( rate < 2.3,
		            "the structured-grid guess converged at " << rate
		            << ", above second order, which bilinear interpolation cannot "
		            "do -- check the sampler before believing it" );
	}

	// AND THAT IS WHY IT IS NOT A SUBSTITUTE: its accuracy is a property of the
	// FILE and the full-order route's is a property of the SOLVE. Here they are
	// within a factor of two, because a 257 x 257 grid over this box has spacing
	// 0.003 against a mesh h of 0.1 -- fine enough to keep up with k = 3 on eight
	// cells. Refine the mesh or raise the degree and the grid must be refined
	// with it, quadratically, to keep pace; the full-order route never has to be.
	// The claim under test is the SCALING above, not this ratio.
	BOOST_TEST( gridErrors.back() > fullGuessError,
	            "the structured-grid guess (" << gridErrors.back()
	            << ") is at least as accurate as the full-order one ("
	            << fullGuessError << ") even at 257 nodes, so nothing here "
	            "justifies the GSLIB dependency" );

	// The full-order guess must be worth what it claims as a STARTING POINT too,
	// which is what a restart is actually for. MEASURED: || r_0 || falls from
	// 1.57e+01 cold to 1.80e-03, and Newton finishes in one step.
	BOOST_TEST( full.newtonIterations() <= 2,
	            "restarting at full order from a converged coarse solve took "
	            << full.newtonIterations() << " Newton iterations. Moving to an "
	            "adjacent equilibrium is what this is for, and it should cost one "
	            "or two steps" );
}

/// THE ADAPTIVE LOOP'S OWN WARM START, WHICH IS WHAT THE DRIVER DOES NOW.
///
/// aWarmStartCutsTheWorkAndNotTheAnswer above measures ONE transfer between two
/// solves. A refinement loop is a chain of them, and until 2026-09-02
/// src/meq/Run.cpp threw every link away: each cycle destroyed its solver, refined,
/// and started the next solve from the Dirichlet datum, on the stated grounds
/// that the interpolating restart "needs GSLIB". GSLIB has been on, and
/// meq::FieldTransfer written and tested, for far longer than that comment
/// survived.
///
/// THE STRUCTURE HERE MIRRORS THE DRIVER'S DELIBERATELY, down to resetting the
/// solver before refining and keeping a DEEP COPY of the mesh: uniform
/// refinement rewrites the mesh in place, so a borrowed pointer to the previous
/// one dangles rather than merely going stale. Getting that wrong is a crash if
/// you are lucky.
///
/// It is measured on a NONLINEAR source on purpose. meq's adaptive examples run
/// a Solov'ev source, whose dF/dpsi is zero, so Newton takes one step whatever
/// it starts from and a warm start there is unmeasurable by construction.
BOOST_AUTO_TEST_CASE( carryingTheAnswerAcrossCyclesCutsTheWork )
{
	int const order = 2;
	int const cycles = 3;
	meq::analytic::ManufacturedNonlinear const eq = equilibrium();
	EquilibriumSource<meq::analytic::ManufacturedNonlinear> const source( eq );
	mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x )
	{
		return eq.psi( x( 0 ), x( 1 ) );
	} );

	struct Run { int total = 0; std::vector<int> perCycle; double error = 0.0;
	             double norm = 0.0; };

	auto sweep = [ & ]( bool warm )
	{
		Run out;
		mfem::Mesh mesh = refinedMesh( 4 );

		std::unique_ptr<mfem::Mesh> previousMesh;
		std::unique_ptr<mfem::FiniteElementCollection> previousCollection;
		std::unique_ptr<mfem::FiniteElementSpace> previousSpace;
		std::unique_ptr<mfem::GridFunction> previousPotential;
		std::unique_ptr<mfem::GridFunction> carried;

		for ( int cycle = 0; cycle < cycles; ++cycle )
		{
			auto solver = std::make_unique<meq::GradShafranovSolver>( mesh, order );
			solver->setSource( source );
			solver->setBoundaryData( exact );

			if ( warm && previousPotential )
			{
				carried = std::make_unique<mfem::GridFunction>(
					&solver->potentialSpace() );
				meq::FieldTransfer transfer( *previousMesh );
				transfer.transfer( *previousPotential, exact, *carried );
				solver->setInitialGuess( *carried );
			}

			solver->solve();
			out.perCycle.push_back( solver->newtonIterations() );
			out.total += solver->newtonIterations();
			out.error = solver->potentialError( exact );
			out.norm = solver->exactPotentialNorm( exact );

			if ( cycle + 1 == cycles )
				break;

			previousPotential.reset();
			previousSpace.reset();
			previousMesh.reset();
			previousCollection.reset( mfem::FiniteElementCollection::New(
				solver->potentialSpace().FEColl()->Name() ) );
			previousMesh = std::make_unique<mfem::Mesh>( mesh );
			previousSpace = std::make_unique<mfem::FiniteElementSpace>(
				previousMesh.get(), previousCollection.get() );
			previousPotential =
				std::make_unique<mfem::GridFunction>( previousSpace.get() );
			*previousPotential = solver->potential();

			// The solver borrows the mesh, so it dies before the mesh moves.
			solver.reset();
			mesh.UniformRefinement();
		}
		return out;
	};

	Run const cold = sweep( false );
	Run const warm = sweep( true );

	std::printf( "\n  %d refinement cycles on a nonlinear source, k = %d\n",
	             cycles, order );
	auto show = [ ]( char const *label, Run const &run )
	{
		std::printf( "    %-6s Newton per cycle:", label );
		for ( int n : run.perCycle )
			std::printf( " %3d", n );
		std::printf( "   total %3d, final L2 %.6e\n", run.total, run.error );
	};
	show( "cold", cold );
	show( "warm", warm );
	std::printf( "    saved %d Newton iterations of %d, %.0f%%;"
	             " the two answers differ by %.3e relative\n",
	             cold.total - warm.total, cold.total,
	             100.0*( cold.total - warm.total )/cold.total,
	             std::abs( warm.error - cold.error )
	                 /std::max( 1.0e-300, cold.error ) );
	std::fflush( stdout );

	// THE WORK. Every cycle after the first starts from an answer that is already
	// right to the previous mesh's discretisation error, so it must cost less
	// than starting from the boundary data.
	BOOST_TEST( warm.total < cold.total,
	            "carrying the answer forward took " << warm.total
	            << " Newton iterations against " << cold.total
	            << " cold, so the transfer is not reaching the solve" );

	// AND NOT THE ANSWER, which is the half that makes the other half safe. Same
	// meshes, same source, same tolerance: the converged discrete solution does
	// not know how the iteration got to it.
	// Round-off on the potential, not a fraction of an error of 3.7e-06: in
	// single the two runs part by 3.5e-09, which is 0.04 of one eps of
	// || psi ||, and 1e-8 of the error is 3.7e-14. M-220.
	BOOST_TEST( std::abs( warm.error - cold.error )
	                < meq::tests::scalarAgreementFloor(
		                1.0e-8*std::max( cold.error, warm.error ),
		                warm.norm ),
	            "the warm run converged to L2 " << warm.error
	            << " where the cold one reached " << cold.error
	            << " -- a warm start must change the work and not the answer" );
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

	/// The hand-off's errors, split as bandErrors() splits them at the
	/// target's nodes, and at the points continued from an end of Gamma_h.
	struct AxisBand
	{
		double band = 0.0;
		double inside = 0.0;
		double wedge = 0.0;
		int bandNodes = 0;
		int continuedPoints = 0;
		int fromEnds = 0;
		double largestRatio = 0.0;
		std::vector<mfem::real_t> carried;
	};

	/*
	 * Gamma A CIRCLE MEETING THE AXIS, as a free-boundary mirror meshes it:
	 * the circle of @a radius about ( @a centre, 0 ), cut out of an n x 2n
	 * triangulation of [ 0, 1 ] x [ -1, 1 ] whose R = 0 side is the AXIS --
	 * fitted boundary that Gamma_h meets at both ends. The source is the first
	 * computational mesh, the target the one after refining every element,
	 * and the paths are built on the source as the driver builds them
	 * (Run.cpp), threaded on the level set's reentrancy.
	 */
	AxisBand axisBand( BandField const &field, int order, int n, double centre, double radius, int threads )
	{
		mfem::Mesh background = mfem::Mesh::MakeCartesian2D( n, 2*n, mfem::Element::TRIANGLE, false, 1.0, 2.0 );
		for ( int v = 0; v < background.GetNV(); ++v )
			background.GetVertex( v )[ 1 ] -= 1.0;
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
		double const search = 6.0*domain.largestElement();
		mfem::Array<int> every( domain.computational().GetNE() );
		for ( int e = 0; e < every.Size(); ++e )
			every[ e ] = e;
		domain.refine( every );
		mfem::Mesh &target = domain.computational();

		mfem::L2_FECollection collection( order, 2 );
		mfem::FiniteElementSpace psiSpace( &source, &collection );
		mfem::FiniteElementSpace fluxSpace( &source, &collection, 2 );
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

		mfem::FiniteElementSpace targetSpace( &target, &collection );
		mfem::GridFunction carried( &targetSpace );
		mfem::ConstantCoefficient zero( 0.0 );

		meq::FieldTransfer transfer( source );
		mfem::VertexConePath path( source, gammaH, phi, search, 16, 3, 32, 1e-13, 100, false, true );
		path.SetLevelSetGradient( gradPhi );
		transfer.setBandContinuation( &flux, &path, gammaH, phi );
#ifdef _OPENMP
		int const before = omp_get_max_threads();
		omp_set_num_threads( threads );
#else
		static_cast<void>( threads );
#endif
		int const missed = transfer.transfer( psi, zero, carried );
#ifdef _OPENMP
		omp_set_num_threads( before );
#endif
		BOOST_TEST_REQUIRE( missed == 0 );

		AxisBand out;
		out.fromEnds = transfer.endContinued();
		out.continuedPoints = static_cast<int>( transfer.bandRatios().size() );
		for ( double r : transfer.bandRatios() )
			out.largestRatio = std::max( out.largestRatio, r );
		carried.HostRead();

		// At the points continued from an end: the transfer's points are the
		// target's elements in order, each its rule of order 2p + 2.
		{
			std::vector<int> const &ends = transfer.endPoints();
			std::size_t next = 0;
			int first = 0;
			for ( int e = 0; e < target.GetNE() && next < ends.size(); ++e )
			{
				mfem::IntegrationRule const &ir = mfem::IntRules.Get(
					targetSpace.GetFE( e )->GetGeomType(), 2*targetSpace.GetFE( e )->GetOrder() + 2 );
				mfem::IsoparametricTransformation tr;
				target.GetElementTransformation( e, &tr );
				while ( next < ends.size() && ends[ next ] < first + ir.GetNPoints() )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( ends[ next ] - first );
					mfem::Vector x( 2 );
					tr.Transform( ip, x );
					out.wedge = std::max( out.wedge, std::abs( carried.GetValue( e, ip ) - field.psi( x( 0 ), x( 1 ) ) ) );
					++next;
				}
				first += ir.GetNPoints();
			}
			BOOST_TEST_REQUIRE( next == ends.size() );
		}

		// The target's nodes, and which of them the source covers, by the
		// source's own locator.
		std::vector<int> dofs;
		std::vector<double> rs, zs;
		for ( int e = 0; e < target.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *targetSpace.GetFE( e );
			mfem::IsoparametricTransformation tr;
			target.GetElementTransformation( e, &tr );
			mfem::Array<int> elementDofs;
			targetSpace.GetElementDofs( e, elementDofs );
			for ( int j = 0; j < el.GetDof(); ++j )
			{
				mfem::Vector x( 2 );
				tr.Transform( el.GetNodes().IntPoint( j ), x );
				dofs.push_back( elementDofs[ j ] );
				rs.push_back( x( 0 ) );
				zs.push_back( x( 1 ) );
			}
		}
		int const count = static_cast<int>( dofs.size() );
		mfem::Vector positions( 2*count );
		for ( int i = 0; i < count; ++i )
		{
			positions( i ) = rs[ static_cast<std::size_t>( i ) ];
			positions( count + i ) = zs[ static_cast<std::size_t>( i ) ];
		}
		meq::PointLocator covered( source );
		covered.locate( positions );
		for ( int i = 0; i < count; ++i )
		{
			std::size_t const at = static_cast<std::size_t>( i );
			bool const band = covered.codes()[ i ] != 0u;
			double const error = std::abs( carried( dofs[ at ] ) - field.psi( rs[ at ], zs[ at ] ) );
			( band ? out.band : out.inside ) = std::max( band ? out.band : out.inside, error );
			out.bandNodes += band ? 1 : 0;
		}
		mfem::real_t const *const data = carried.HostRead();
		out.carried.assign( data, data + carried.Size() );
		return out;
	}

	/// An axis field the space of degree @a order holds, with its flux:
	/// psi = R^2/2 - 1/10 at 2, R^2 z/2 from 3.
	BandField exactAxisField( int order )
	{
		if ( order < 3 )
			return { []( double r, double ) { return 0.5*r*r - 0.1; },
			         []( double, double, double &qr, double &qz ) { qr = 1.0; qz = 0.0; } };
		return { []( double r, double z ) { return 0.5*r*r*z; },
		         []( double r, double z, double &qr, double &qz ) { qr = z; qz = 0.5*r; } };
	}
}

// THE BAND WHERE Gamma_h MEETS THE AXIS. On a half disc, Gamma_h ends on the
// fitted R = 0 side at both poles, and the path at each end comes from a fan
// about that one face's normal, so it leaves the axis at an angle. A refined
// Gamma_h has points between that path and the axis which no path reaches, and
// the adaptive GF1 mirror's hand-off stopped on one. Each takes the
// continuation from the end vertex along the straight ray to it.
//
// On the half disc of the mirror's geometry: no point is refused, an exact
// field is carried to round-off, and the transfer on four threads is the
// one-thread transfer to the bit. At a right angle the wedge is a sliver, and
// whether a point falls in it or on the end path within the path search's
// tolerance is a matter of rounding (the two rules agree on the end path), so
// the half disc does not require one. A circle meeting the axis obliquely
// does: its end paths lean into the domain and the wedge holds a few points at
// every rung. There an exact field is carried to round-off at the wedge's
// points, the band's error falls at the order of the spaces, k + 1, and the
// wedge's error is no larger than the band's at every rung.
BOOST_AUTO_TEST_CASE( theWarmStartContinuesTheBandWhereGammaHMeetsTheAxis )
{
	double const roundOff = 64.0*std::numeric_limits<mfem::real_t>::epsilon();
	int const threads = 4;

	for ( int order : { 2, 3 } )
	{
		// psi = R^2 exp( R ) cos( w z ): even in R as an axis field is to
		// leading order, with every degree present; q = grad psi/R. Its
		// wavenumber and the ladder are chosen per degree so that the
		// coarsest rung is in the asymptotic range and the finest stays well
		// above single precision's floor of about 5e-7: at k = 2, w = 3 on
		// n = 8, 16, 32 (finest band error 1.4e-5); at k = 3, w = 6 on
		// n = 6, 12, 24 (3.5e-6).
		double const w = order < 3 ? 3.0 : 6.0;
		std::vector<int> const sizes = order < 3 ? std::vector<int>{ 8, 16, 32 } : std::vector<int>{ 6, 12, 24 };
		BandField const smooth{
			[ w ]( double r, double z ) { return r*r*std::exp( r )*std::cos( w*z ); },
			[ w ]( double r, double z, double &qr, double &qz )
			{
				qr = ( 2.0 + r )*std::exp( r )*std::cos( w*z );
				qz = -w*r*std::exp( r )*std::sin( w*z );
			} };
		BandField const exact = exactAxisField( order );

		// The half disc: Gamma meets the axis at a right angle.
		for ( int n : sizes )
		{
			AxisBand const e = axisBand( exact, order, n, 0.0, 0.83, 1 );
			AxisBand const f = axisBand( smooth, order, n, 0.0, 0.83, 1 );
			AxisBand const g = axisBand( smooth, order, n, 0.0, 0.83, threads );
			std::printf( "  HALF DISC, k = %d, n = %2d: %4d band nodes, %4d points continued, %d from an end; "
			             "exact field band %.2e, wedge %.2e; smooth field band %.3e, wedge %.3e\n",
			             order, n, f.bandNodes, f.continuedPoints, f.fromEnds, e.band, e.wedge, f.band, f.wedge );
			BOOST_TEST( e.band <= roundOff, "k = " << order << ", n = " << n
			            << ": the band continuation of an exact field is off by " << e.band );
			BOOST_TEST( e.wedge <= roundOff, "k = " << order << ", n = " << n
			            << ": an end's continuation of an exact field is off by " << e.wedge );
			BOOST_TEST( e.inside <= roundOff, "k = " << order << ", n = " << n << ": inside " << e.inside );
			BOOST_TEST_REQUIRE( f.carried.size() == g.carried.size() );
			BOOST_TEST( std::memcmp( f.carried.data(), g.carried.data(),
			                         sizeof( mfem::real_t )*f.carried.size() ) == 0,
			            "k = " << order << ", n = " << n << ": the transfer on " << threads
			            << " threads is not the one-thread transfer" );
			BOOST_TEST( f.wedge <= f.band, "k = " << order << ", n = " << n << ": an end's continuation, "
			            << f.wedge << ", is worse than the paths' band, " << f.band );
		}

		// Gamma meeting the axis obliquely: the circle of radius 0.9 about
		// ( -0.3, 0 ).
		std::vector<double> band, wedge;
		for ( int n : sizes )
		{
			AxisBand const e = axisBand( exact, order, n, -0.3, 0.9, 1 );
			AxisBand const f = axisBand( smooth, order, n, -0.3, 0.9, threads );
			std::printf( "  OBLIQUE,   k = %d, n = %2d: %4d band nodes, %4d points continued, %3d from an end, "
			             "delta/h largest %.3g; exact field wedge %.2e; smooth field band %.3e, wedge %.3e, "
			             "inside %.3e\n", order, n, f.bandNodes, f.continuedPoints, f.fromEnds, f.largestRatio,
			             e.wedge, f.band, f.wedge, f.inside );
			BOOST_TEST( e.wedge <= roundOff, "k = " << order << ", n = " << n
			            << ": an end's continuation of an exact field is off by " << e.wedge );
			BOOST_TEST_REQUIRE( f.fromEnds > 0, "k = " << order << ", n = " << n
			                    << ": no point of the oblique case took an end" );
			band.push_back( f.band );
			wedge.push_back( f.wedge );
		}
		// A RATE, NOT A TOLERANCE. Each pair of the band at 0.30 of k + 1,
		// as ExtensionConvergence allows a pair on an unfitted mesh (which
		// elements form D_h is not a smooth function of h). The wedge holds a
		// handful of points whose places relative to the end vertex move with
		// n, so its own error is not monotone in n (one pair reads 0.67 at
		// k = 2 with w = 4). It is asserted no larger than the band's at every
		// rung, which bounds it by the band's k + 1; its rate is printed.
		double const expected = order + 1.0;
		for ( std::size_t i = 1; i < sizes.size(); ++i )
		{
			double const bandRate = std::log2( band[ i - 1 ]/band[ i ] );
			double const wedgeRate = std::log2( wedge[ i - 1 ]/wedge[ i ] );
			std::printf( "  OBLIQUE,   k = %d, n = %d -> %d: band rate %.2f, wedge rate %.2f\n",
			             order, sizes[ i - 1 ], sizes[ i ], bandRate, wedgeRate );
			BOOST_TEST( bandRate >= expected - 0.30, "k = " << order << ", n = " << sizes[ i - 1 ] << " -> "
			            << sizes[ i ] << ": the band converges at " << bandRate << ", not k + 1 = " << expected );
		}
		for ( std::size_t i = 0; i < sizes.size(); ++i )
			BOOST_TEST( wedge[ i ] <= band[ i ], "k = " << order << ", n = " << sizes[ i ]
			            << ": an end's continuation, " << wedge[ i ] << ", is worse than the paths' band, " << band[ i ] );
	}
}
