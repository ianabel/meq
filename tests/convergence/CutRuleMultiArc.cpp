// AN ELEMENT ONE LABEL CUTS INTO MORE THAN ONE ARC (EDGE-NEWTON-PLAN.md section
// 1.9): the j = 0 box at fixed labels, LimiterCurve's standard box with zero
// boundary data, constant p' 0.45 and g g' 0.30, psi_ax 0.30, psi_b 0.05,
// k = 2, n = 16, from the 0.30 sine bump. On the unrefined mesh one element's
// own psi_h crosses the label four times at the root; the damped bordered
// Newton crawls where that element's equations nearly fold and does not
// converge (MEASUREMENTS.md M-499, M-550). The solve names it
// (meq::MultiArcElementsError); refined, the solve converges quadratically
// with no crawl. Refining the elements met on the way instead never ends: the
// cold start's first iterate carries them at every refinement (M-550).

#define BOOST_TEST_MODULE CutRuleMultiArc
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "mfem.hpp"
#include "ConvergenceHarness.hpp"
#include "meq/CutRule.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

namespace
{
	struct Outcome
	{
		bool converged = false;
		int newton = 0;
		int crawl = 0;
		double maxPsi = 0.0;
		double lastResidual = 0.0;
		std::vector< int > named;
		std::vector< int > crossings;
		std::string failure;
		int multiArcEvaluations = 0;
		std::size_t multiArcSeen = 0;
	};

	Outcome solveBox( mfem::Mesh &mesh, bool stops )
	{
		meq::tests::Rectangle const box = meq::tests::standardBox();
		meq::NormalisedMHDSource source( std::make_shared< meq::ConstantProfile const >( 0.45 ),
		                                 std::make_shared< meq::ConstantProfile const >( 0.30 ), 0.30, 1.0 );
		source.setNormalisation( 0.30, 0.05 );
		source.setPlasmaSupport( true );
		double const minRadius = box.minRadius;
		double const zMin = box.zMin;
		double const width = box.width();
		double const depth = box.height();
		mfem::FunctionCoefficient guess( [ = ]( mfem::Vector const &x )
		{
			return 0.30*std::sin( M_PI*( x( 0 ) - minRadius )/width )*std::sin( M_PI*( x( 1 ) - zMin )/depth );
		} );
		mfem::ConstantCoefficient zero( 0.0 );
		meq::GradShafranovSolver solver( mesh, 2 );
		// Iteration counts compared between two solves: PARDISO's
		// reproducible mode, since threaded its bits move from run to run
		// (ReproducibleTrace.hpp).
		solver.setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
		solver.setSource( source );
		solver.setBoundaryData( zero );
		solver.setInitialGuess( guess );
		solver.setNewtonControl( 1.0e-10, 1.0e-14, 40 );
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.multiArcStops = stops;
		// THE DEGREE GIVEN, the uncut rule's own, so the exact Gauss count: the
		// element's equations nearly fold at the root, so whether psi_h
		// crosses the label four times there is at the rule's last digits,
		// and on the derived count it does not (MEASUREMENTS.md M-823).
		settings.volumeDegree = 8;
		solver.setCutPlasmaEdge( settings );
		Outcome out;
		try
		{
			solver.solve();
			out.converged = true;
		}
		catch ( meq::MultiArcElementsError const &refused )
		{
			out.named = refused.elements();
			out.failure = refused.what();
		}
		catch ( std::exception const &error )
		{
			out.failure = error.what();
		}
		out.newton = solver.newtonIterations();
		out.crawl = solver.longestCrawl();
		out.multiArcEvaluations = solver.multiArcEvaluations();
		out.multiArcSeen = solver.multiArcSeen().size();
		if ( !solver.newtonResiduals().empty() )
			out.lastResidual = solver.newtonResiduals().back();
		out.maxPsi = solver.potential().Max();
		// The named elements' crossings at the state the solve ended on, read
		// by the certificate the solver reads.
		meq::SourceIntegrator certificate( source );
		meq::CutPlasmaEdge on;
		on.enabled = true;
		certificate.setCutPlasmaEdge( &on );
		certificate.buildCutTables( solver.potentialSpace() );
		mfem::Vector const &state = solver.state();
		int const offset = solver.fluxSpace().GetVSize();
		for ( int e : out.named )
		{
			mfem::Array< int > dofs;
			solver.potentialSpace().GetElementVDofs( e, dofs );
			mfem::Vector elfun( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = state( offset + dofs[ i ] );
			out.crossings.push_back( certificate.labelCrossings( *solver.potentialSpace().GetFE( e ), elfun, e ) );
		}
		return out;
	}
}

/// THE TWO-ARC ELEMENT IS NAMED, REFINED, AND THE REFINED SOLVE CONVERGES
/// QUADRATICALLY WITH NO CRAWL, as the driver's adaptive loop refines it: the
/// rounds the cut rule's depth allows, conforming bisection. A crawl is a
/// defect, so the converged solve asserts none; its answer is double's to
/// 5e-7 in either build.
BOOST_AUTO_TEST_CASE( theTwoArcElementIsNamedRefinedAndTheRefinedSolveConverges )
{
	mfem::Mesh mesh = meq::tests::makeMesh( meq::tests::standardBox(), 16 );
	int const rounds = meq::CutRuleOptions< mfem::real_t >::defaults().maximumDepth;
	Outcome last;
	int named = 0;
	for ( int round = 0; round <= rounds; ++round )
	{
		last = solveBox( mesh, true );
		std::printf( "  round %d, %d elements: %s after %d steps, longest crawl %d, %zu named, max psi_h %.10f\n",
		             round, mesh.GetNE(), last.converged ? "converged" : "refused", last.newton, last.crawl,
		             last.named.size(), last.maxPsi );
		std::fflush( stdout );
		if ( last.converged )
			break;
		BOOST_TEST_REQUIRE( !last.named.empty(), "the solve failed without naming an element: " << last.failure );
		for ( std::size_t i = 0; i < last.named.size(); ++i )
			BOOST_TEST( last.crossings[ i ] >= 4, "element " << last.named[ i ] << " is named with "
			            << last.crossings[ i ] << " crossings" );
		named += static_cast< int >( last.named.size() );
		mfem::Array< int > marked;
		for ( int e : last.named )
			marked.Append( e );
		mesh.GeneralRefinement( marked );
	}
	BOOST_TEST( named > 0, "the unrefined box named no two-arc element: the case no longer tests the rule" );
	BOOST_TEST_REQUIRE( last.converged, "refining the named elements did not reach a mesh the box solves on" );
	BOOST_TEST( last.crawl == 0, "the refined solve crawled " << last.crawl << " steps: a crawl is a defect" );
	BOOST_TEST( last.newton <= 15, "the refined solve took " << last.newton << " steps" );
	// Double's answer on the refined mesh (MEASUREMENTS.md M-550).
	double const reference = 0.1820922872;
	BOOST_TEST( std::abs( last.maxPsi - reference ) < 5.0e-7, "max psi_h " << last.maxPsi << " against double's "
	            << reference );
}

/// HOW A TRANSIENT MULTI-ARC ELEMENT IS HANDLED, MEASURED: the unrefined box
/// under the default (refused at the state the solve ends on) and under the
/// diagnostic that only counts. Every iterate the loop starts from meets
/// several; the default names only those at the end, and those are crossed
/// four times or more there.
BOOST_AUTO_TEST_CASE( aTransientMultiArcElementIsCountedAndNotNamed )
{
	mfem::Mesh stopMesh = meq::tests::makeMesh( meq::tests::standardBox(), 16 );
	Outcome const stops = solveBox( stopMesh, true );
	mfem::Mesh countMesh = meq::tests::makeMesh( meq::tests::standardBox(), 16 );
	Outcome const counts = solveBox( countMesh, false );
	std::printf( "  default: %s after %d steps, %d evaluations met %zu multi-arc elements, %zu named; diagnostic: %s "
	             "after %d steps, longest crawl %d\n", stops.converged ? "converged" : "refused", stops.newton,
	             stops.multiArcEvaluations, stops.multiArcSeen, stops.named.size(),
	             counts.converged ? "converged" : "failed", counts.newton, counts.crawl );
	// Met on the way and damped through, not named: the solve went on past
	// its first iterate, and names only what the state it ended on carries.
	BOOST_TEST( stops.newton > 0, "the default stopped at the first residual" );
	BOOST_TEST( !stops.named.empty() );
	BOOST_TEST( stops.multiArcSeen > stops.named.size(), "every multi-arc element met was named" );
	BOOST_TEST( stops.newton == counts.newton, "the count changed the iteration" );
}
