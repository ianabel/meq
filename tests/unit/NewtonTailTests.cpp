// Unit tests for meq::linearTail() (src/meq/NewtonTail): the full Newton steps
// at the end of a history that converged no faster than linearly. MFEM-free,
// on histories: the GF1 replay's that the crawl detector read as 0, a
// quadratic one, the floor, the line search's and a Picard step's. The
// solver's own reading of a solve is BorderDiagnostics'.

#define BOOST_TEST_MODULE NewtonTailTests
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <vector>

#include "meq/NewtonTail.hpp"

namespace
{
	/// GF1's first Solve at Tau 5, lambda 0 to 1 in one stage (runs/gf1-stall,
	/// w-tau5): 26 steps, the order column 1.000 +- 0.01 from step 15 on,
	/// and Snapshot.longest_crawl 0.
	std::vector<double> const gf1Tau5 = {
		2.547166e-02, 1.608460e-02, 1.501627e-02, 9.017593e-03, 7.938961e-03, 7.341558e-03,
		5.741500e-03, 4.990477e-03, 2.731263e-03, 2.467355e-03, 3.624894e-04, 2.671536e-05,
		3.065561e-06, 8.215059e-07, 1.843830e-07, 4.373721e-08, 1.022696e-08, 2.399227e-09,
		5.624174e-10, 1.318636e-10, 3.091536e-11, 7.248438e-12, 1.699459e-12, 3.981086e-13,
		9.255699e-14, 2.137936e-14, 5.096363e-15 };

	std::vector<bool> allFull( std::vector<double> const &history )
	{
		return std::vector<bool>( history.size() - 1, true );
	}

	std::vector<double> geometric( double contraction, int steps )
	{
		std::vector<double> out;
		for ( int i = 0; i <= steps; ++i )
			out.push_back( std::pow( contraction, i ) );
		return out;
	}
}

/*
 * THE GF1 TAIL: steps 11 to 25 read orders 1.36, 0.83, 0.61, then 1.14 to
 * 0.96 and 1.000 +- 0.005; step 10 reads 18.9 and ends the run, and step 26,
 * the one that ends the solve, counts for nothing. Fifteen steps from r_10 to
 * r_25 where a quadratic tail from the same first step (0.074) takes four.
 */
BOOST_AUTO_TEST_CASE( theGf1ReplaysLinearTailIsFifteenSteps )
{
	meq::LinearTail const tail = meq::linearTail( gf1Tau5, allFull( gf1Tau5 ), false );
	BOOST_TEST( tail.steps == 15 );
	BOOST_TEST( tail.first == 10 );
	BOOST_TEST( tail.last == 25 );
	BOOST_TEST( tail.quadraticSteps == 4 );
	BOOST_TEST( tail.costsSteps() );
	BOOST_TEST( std::abs( tail.contraction - std::pow( gf1Tau5[ 25 ]/gf1Tau5[ 10 ], 1.0/15.0 ) ) < 1.0e-15 );
}

/// Quadratic, ending under the target with a fourth quadratic step: no tail.
BOOST_AUTO_TEST_CASE( aQuadraticHistoryHasNoTail )
{
	std::vector<double> const history = { 1.0, 1.0e-1, 1.0e-3, 1.0e-7, 1.0e-15 };
	meq::LinearTail const tail = meq::linearTail( history, allFull( history ), false );
	BOOST_TEST( tail.steps == 0 );
	BOOST_TEST( !tail.costsSteps() );
}

/// A quadratic tail whose last step lands on round-off, reading 0.6: the
/// step that ends the solve counts for nothing, and the quadratic one
/// before it ends the run.
BOOST_AUTO_TEST_CASE( aQuadraticTailLandingOnRoundOffHasNoTail )
{
	std::vector<double> const history = { 1.0, 3.0e-2, 1.0e-3, 1.0e-6, 1.0e-12, 3.0e-16 };
	BOOST_TEST( meq::linearTail( history, allFull( history ), false ).steps == 0 );
}

/// Damped steps are the line search's, longestCrawl()'s to read: no tail.
BOOST_AUTO_TEST_CASE( dampedStepsAreNoTail )
{
	std::vector<bool> const damped( gf1Tau5.size() - 1, false );
	BOOST_TEST( meq::linearTail( gf1Tau5, damped, false ).steps == 0 );
}

/// A Picard (or damped) step at 15 ends the run at the first triple not
/// wholly after it: steps 18 to 25.
BOOST_AUTO_TEST_CASE( aStepThatIsNotFullNewtonEndsTheTail )
{
	std::vector<bool> full = allFull( gf1Tau5 );
	full[ 15 ] = false;
	meq::LinearTail const tail = meq::linearTail( gf1Tau5, full, false );
	BOOST_TEST( tail.steps == 8 );
	BOOST_TEST( tail.first == 17 );
}

/*
 * A constant contraction over n steps costs steps from n = 3: a quadratic
 * tail needs ceil( log2( n + 1 ) ), 2 for both n = 2 and n = 3. The history
 * carries the step from the guess, whose triple is not read, and the step
 * that ends the solve.
 */
BOOST_AUTO_TEST_CASE( aConstantContractionCostsStepsFromThree )
{
	std::vector<double> const two = geometric( 0.1, 5 );
	meq::LinearTail const twoSteps = meq::linearTail( two, allFull( two ), false );
	BOOST_TEST( twoSteps.steps == 2 );
	BOOST_TEST( twoSteps.first == 2 );
	BOOST_TEST( twoSteps.quadraticSteps == 2 );
	BOOST_TEST( !twoSteps.costsSteps() );

	std::vector<double> const three = geometric( 0.1, 6 );
	meq::LinearTail const threeSteps = meq::linearTail( three, allFull( three ), false );
	BOOST_TEST( threeSteps.steps == 3 );
	BOOST_TEST( threeSteps.quadraticSteps == 2 );
	BOOST_TEST( threeSteps.costsSteps() );
}

/*
 * A SOLVE STOPPED AT ITS FLOOR: 0.2 a step to 4.1e-9, then 3.0e-9 and
 * 2.9e-9 at the floor. Stopped at round-off, every residual within four of
 * the last is the floor and is skipped, so the tail is steps 3 to 11 (step 2's
 * triple starts at the guess); read as a solve that met its target, the
 * floor's two steps count as linear steps and the tail runs to 13.
 */
BOOST_AUTO_TEST_CASE( theFloorIsSkippedWhereTheSolveStoppedOnIt )
{
	std::vector<double> history = geometric( 0.2, 12 );
	history.push_back( 3.0e-9 );
	history.push_back( 2.9e-9 );
	meq::LinearTail const floored = meq::linearTail( history, allFull( history ), true );
	BOOST_TEST( floored.steps == 9 );
	BOOST_TEST( floored.first == 2 );
	BOOST_TEST( floored.last == 11 );
	BOOST_TEST( floored.quadraticSteps == 4 );
	meq::LinearTail const met = meq::linearTail( history, allFull( history ), false );
	BOOST_TEST( met.steps == 11 );
	BOOST_TEST( met.last == 13 );
}

/// Too short to read an order past the guess's step, or empty: no tail.
/// The opening solve of the GF1 replays, 0.656, 2.4e-7, 1.4e-12, 1.6e-16,
/// reads 0.81 on the triple that starts at the guess.
BOOST_AUTO_TEST_CASE( aHistoryOfThreeStepsHasNoTail )
{
	BOOST_TEST( meq::linearTail( {}, {}, false ).steps == 0 );
	BOOST_TEST( meq::linearTail( { 1.0, 0.5, 0.25, 0.125 }, { true, true, true }, false ).steps == 0 );
	std::vector<double> const opening = { 6.561733e-01, 2.409649e-07, 1.441735e-12, 1.619329e-16 };
	BOOST_TEST( meq::linearTail( opening, allFull( opening ), false ).steps == 0 );
}
