#define BOOST_TEST_MODULE SolverReuse
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstring>
#include <memory>
#include <vector>

#include "mfem.hpp"

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

#include "convergence/ConvergenceHarness.hpp"

/*
 * A REUSED SOLVER IS A FRESH ONE, TO THE BIT -- what lets meq::Run::resolve()
 * keep a solver's forms, psi_c and trace analysis across re-solves
 * (MANTA-EQUILIBRIUM-PLAN.md section 4.1, MEASUREMENTS.md M-SESSION-5).
 *
 * Equilibrium A, then B (gg' 1% stronger) warm from A's state: on a FRESH
 * solver, and on the solver that solved A with its source replaced
 * (replaceSource(), which resets what the last solve left:
 * resetSolveHistory()) -- with the trace analysis kept across solves and
 * without. The reused B must be the fresh B to the bit, every time it is
 * solved. On this box at n = 48 the located axis a solve leaves is what
 * differs without the reset: the next axis search starts from it, and the
 * answer moves by 4.7e-14 (M-SESSION-5). At n = 24 it does not move, which is
 * why the case is at 48. Every solver in PARDISO's reproducible mode: threaded,
 * its bits move from run to run, which would read as a reuse defect (M-620).
 */
namespace
{
	std::shared_ptr<meq::Profile const> linearGGPrime( double a, double b )
	{
		std::vector<meq::Knot> knots;
		for ( double x : { 0.0, 1.0 } )
			knots.push_back( meq::Knot{ x, b*( a + b*x ), b*b } );
		return std::make_shared<meq::SplineProfile const>( std::move( knots ) );
	}

	struct Solver
	{
		std::unique_ptr<meq::NormalisedMHDSource> source;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		std::unique_ptr<mfem::GridFunction> guess;
	};

	mfem::ConstantCoefficient zero( 0.0 );

	Solver make( mfem::Mesh &mesh, std::shared_ptr<meq::Profile const> const &ggPrime,
	             double psiAxisGuess, bool retained )
	{
		Solver s;
		s.source = std::make_unique<meq::NormalisedMHDSource>(
			std::make_shared<meq::ConstantProfile const>( 0.45 ), ggPrime, 1.0, 1.0 );
		s.solver = std::make_unique<meq::GradShafranovSolver>( mesh, 2 );
		s.solver->setSource( *s.source, psiAxisGuess );
		s.solver->setBoundaryData( zero );
		s.solver->setNewtonControl( 1.0e-12, 1.0e-14, 60 );
		s.solver->setTraceAnalysisRetained( retained );
		s.solver->setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
		return s;
	}

	void seed( Solver &s, mfem::Vector const &state )
	{
		s.guess = std::make_unique<mfem::GridFunction>( s.solver->potential().FESpace() );
		int const offset = s.solver->flux().Size();
		for ( int i = 0; i < s.guess->Size(); ++i )
			( *s.guess )( i ) = state( offset + i );
		s.solver->setInitialGuess( *s.guess );
		s.solver->setInitialState( state, {} );
	}

	bool sameBits( mfem::Vector const &a, mfem::Vector const &b )
	{
		return a.Size() == b.Size()
		       && std::memcmp( a.GetData(), b.GetData(), sizeof( mfem::real_t )*a.Size() ) == 0;
	}
}

BOOST_AUTO_TEST_CASE( aReusedSolverIsAFreshOneToTheBit )
{
	meq::tests::Rectangle const box = meq::tests::standardBox();
	mfem::Mesh mesh = meq::tests::makeMesh( box, 48 );
	auto ggA = linearGGPrime( 2.20, 0.55 );
	auto ggB = linearGGPrime( 2.20, 0.55*1.01 );
	mfem::FunctionCoefficient bump(
		[ box ]( mfem::Vector const &x )
		{
			return 0.30*std::sin( M_PI*( x( 0 ) - box.minRadius )/box.width() )
			       *std::sin( M_PI*( x( 1 ) - box.zMin )/box.height() );
		} );

	Solver first = make( mesh, ggA, 0.30, false );
	first.solver->setInitialGuess( bump );
	first.solver->solve();
	mfem::Vector const stateA = first.solver->state();
	double const psiAxisA = first.solver->psiAxis();

	Solver fresh = make( mesh, ggB, psiAxisA, false );
	seed( fresh, stateA );
	fresh.solver->solve();
	mfem::Vector const freshB = fresh.solver->state();

	for ( bool retained : { false, true } )
	{
		Solver reused = make( mesh, ggA, 0.30, retained );
		reused.solver->setInitialGuess( bump );
		reused.solver->solve();
		auto sourceB = std::make_unique<meq::NormalisedMHDSource>(
			std::make_shared<meq::ConstantProfile const>( 0.45 ), ggB, 1.0, 1.0 );
		for ( int repeat = 0; repeat < 2; ++repeat )
		{
			reused.solver->replaceSource( *sourceB, psiAxisA );
			seed( reused, stateA );
			reused.solver->solve();
			BOOST_TEST( sameBits( reused.solver->state(), freshB ),
				"B on a reused solver" << ( retained ? " with its trace analysis kept" : "" )
				<< ", solve " << repeat + 1 << ", is not the fresh solver's B: something "
				"the last solve left reached the answer, and resetSolveHistory() is what "
				"clears it" );
		}
		if ( retained )
			BOOST_TEST( reused.solver->symbolicFactorisations() == 1,
				"the kept trace analysis was redone: "
				<< reused.solver->symbolicFactorisations() << " analyses over three solves" );
	}
}
