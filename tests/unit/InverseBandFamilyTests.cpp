/*
 * meq::inverseBandFamily() and the derived counts -- INVERSE-EQUILIBRIUM-PLAN.md
 * IE-2: every slot of the family read off the band against the circle family's
 * closed form (analytic/CircleBand.hpp), on its symmetric ends and on tilted
 * ones whose midplane sits off sigma = 0, and the counts' ladder.
 *
 * On a circle of radius r about ( R_c, 0 ) between end angles theta_-+:
 *
 *   B = r/R, so B_mid = r/( R_c + r ) and B_throat = r/( R_c + r cos theta_-+ );
 *   L_par = r ( theta_+ - theta_- ), each half r | theta_-+ |;
 *   V' = 2 pi int dl/B = 2 pi int R dtheta
 *      = 2 pi [ R_c ( theta_+ - theta_- ) + r ( sin theta_+ - sin theta_- ) ];
 *   pi int R^2 dZ = pi [ R_c^2 r sin theta + R_c r^2 ( theta + sin 2 theta/2 )
 *                        + r^3 ( sin theta - sin^3 theta/3 ) ] between the ends,
 *   plus each straight end's cap m R_e^3/3;
 *   s on each half is theta/| theta_-+ |, so R( psi, s ) is closed-form and
 *   dR/dV at fixed s is its psi-derivative over V'.
 */

#define BOOST_TEST_MODULE InverseBandFamilyTests
#include <boost/test/included/unit_test.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <functional>
#include <limits>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"
#ifdef MEQ_TEST_HAVE_LAPACK_LU
#include "meq/InverseBandField.hpp"
#endif

#include "analytic/CircleBand.hpp"

namespace
{
	using meq::test::CircleBand;
	constexpr double pi = 3.14159265358979323846;

	meq::BandWarmStartOptions rays()
	{
		meq::BandWarmStartOptions options;
		options.radiusLow = 0.25;
		options.radiusHigh = 1.5;
		return options;
	}

	CircleBand tilted()
	{
		CircleBand band;
		band.lowerHeight = -0.35;
		band.lowerSlope = 0.3;
		band.upperSlope = 0.05;
		return band;
	}

	/// The closed form of one line at radius r.
	struct Exact
	{
		double lower, upper;      // the end angles
		double rMid, bMid, bLower, bUpper, length, lengthLower, lengthUpper, vPrime, volume;
	};

	Exact exactLine( CircleBand const &band, double r )
	{
		Exact e{};
		e.lower = band.endAngle( r, band.lowerHeight, band.lowerSlope );
		e.upper = band.endAngle( r, band.upperHeight, band.upperSlope );
		double const rc = band.centre;
		e.rMid = rc + r;
		e.bMid = r/e.rMid;
		e.bLower = r/( rc + r*std::cos( e.lower ) );
		e.bUpper = r/( rc + r*std::cos( e.upper ) );
		e.length = r*( e.upper - e.lower );
		e.lengthLower = -r*e.lower;
		e.lengthUpper = r*e.upper;
		e.vPrime = 2.0*pi*( rc*( e.upper - e.lower ) + r*( std::sin( e.upper ) - std::sin( e.lower ) ) );
		auto primitive = [ & ]( double t )
		{
			double const s = std::sin( t );
			return rc*rc*r*s + rc*r*r*( t + std::sin( 2.0*t )/2.0 ) + r*r*r*( s - s*s*s/3.0 );
		};
		double const rLower = rc + r*std::cos( e.lower ), rUpper = rc + r*std::cos( e.upper );
		e.volume = pi*( primitive( e.upper ) - primitive( e.lower ) + band.lowerSlope*rLower*rLower*rLower/3.0
		                - band.upperSlope*rUpper*rUpper*rUpper/3.0 );
		return e;
	}

	/// R and Z at ( r, s ), s each half's normalised arc length.
	void exactAt( CircleBand const &band, double r, double s, double &radius, double &z )
	{
		Exact const e = exactLine( band, r );
		double const theta = s <= 0.0 ? -s*e.lower : s*e.upper;
		radius = band.centre + r*std::cos( theta );
		z = r*std::sin( theta );
	}

	meq::BandEnds endsOf( CircleBand const &band )
	{
		meq::BandEnds ends;
		meq::test::circleEnds( band, ends.lowerRadius, ends.lowerZ, ends.upperRadius, ends.upperZ );
		return ends;
	}

	/// Whether a band is solved whole, or as its data's even part on its upper
	/// half (meq::upDownSymmetricProblem()).
	enum class Parity
	{
		Free,
		Even
	};

	meq::InverseBandProblem posed( meq::InverseBandProblem const &problem, Parity parity )
	{
		return parity == Parity::Even ? meq::upDownSymmetricProblem( problem ) : problem;
	}

	meq::InverseBandSolution solve( CircleBand const &band, std::size_t psiNodes, std::size_t sigmaNodes,
	                                Parity parity = Parity::Free )
	{
		meq::InverseBandOptions options;
		options.psiNodes = psiNodes;
		options.sigmaNodes = sigmaNodes;
		return meq::solveInverseBand( posed( band.problem(), parity ), options, rays() );
	}

	// The labels, placed so that the band r in [ 0.5, 0.9 ], psi in
	// [ 0.125, 0.405 ], is psi_N in [ alpha, 1 - alpha ] with alpha = 0.1, as
	// meq::Run builds it: psi_N = 0 at psi = 0.09, 1 at 0.44.
	double const bandEdge = 0.1;
	double const innerLabel = 0.09, outerLabel = 0.44;
}

BOOST_AUTO_TEST_CASE( theClosedFormsVolumeIsTheIntegralOfItsVPrime )
{
	// The fixture's own consistency, caps included: dV/dpsi = V', psi = r^2/2.
	for ( CircleBand const band : { CircleBand(), tilted() } )
		for ( double r : { 0.55, 0.7, 0.85 } )
		{
			double const h = 1.0e-5;
			double const dVdr = ( exactLine( band, r + h ).volume - exactLine( band, r - h ).volume )/( 2.0*h );
			BOOST_TEST( std::abs( dVdr/r - exactLine( band, r ).vPrime ) <= 1.0e-8*exactLine( band, r ).vPrime );
		}
}

BOOST_AUTO_TEST_CASE( everySlotIsTheClosedForm )
{
	// At the counts the tails derive.
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0 );
		BOOST_TEST_MESSAGE( "derived counts " << solution.psiAxis.size() << " x " << solution.sigmaAxis.size() );
		meq::BandFamilyOptions options;
		// The lines at psi = 0.10125 + 0.35 { 0.1, 0.35, 0.6, 0.8 }, inside
		// the band away from its edges.
		double const shift = ( 0.5*0.45*0.45 - innerLabel )/( outerLabel - innerLabel );
		options.labels = { 0.1 + shift, 0.35 + shift, 0.6 + shift, 0.8 + shift };
		options.nodes = 17;
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                          endsOf( band ), options );
		BOOST_TEST( family.lines.size() == 4u );
		BOOST_TEST( family.s.size() == 17u );
		double worst = 0.0, worstNode = 0.0, worstSlope = 0.0;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			double const r = std::sqrt( 2.0*line.psi );
			Exact const e = exactLine( band, r );
			auto relative = [ & ]( double got, double want )
			{
				worst = std::max( worst, std::abs( got - want )/std::abs( want ) );
			};
			relative( line.rMidplane, e.rMid );
			relative( line.bMidplane, e.bMid );
			relative( line.bThroatLower, e.bLower );
			relative( line.bThroatUpper, e.bUpper );
			relative( line.length, e.length );
			relative( line.lengthLower, e.lengthLower );
			relative( line.lengthUpper, e.lengthUpper );
			relative( line.vPrime, e.vPrime );
			relative( line.volume, e.volume );
			relative( line.rMax, e.rMid );
			relative( line.rMin, band.centre + r*std::min( std::cos( e.lower ), std::cos( e.upper ) ) );
			BOOST_TEST( line.status == 0 );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				double radius = 0.0, z = 0.0;
				exactAt( band, r, family.s[ j ], radius, z );
				worstNode = std::max( { worstNode, std::abs( line.radius[ j ] - radius ),
				                        std::abs( line.z[ j ] - z ) } );
				double const theta = std::atan2( z, radius - band.centre );
				worst = std::max( worst, std::abs( line.field[ j ] - r/radius )*radius/r );
				// dR/dV at fixed s: the closed form's psi-derivative over V'.
				double const h = 1.0e-6, rPlus = std::sqrt( 2.0*( line.psi + h ) ),
				             rMinus = std::sqrt( 2.0*( line.psi - h ) );
				double radiusPlus = 0.0, radiusMinus = 0.0, zz = 0.0;
				exactAt( band, rPlus, family.s[ j ], radiusPlus, zz );
				exactAt( band, rMinus, family.s[ j ], radiusMinus, zz );
				double const dRdV = ( radiusPlus - radiusMinus )/( 2.0*h )/e.vPrime;
				worstSlope = std::max( worstSlope, std::abs( line.dRdV[ j ] - dRdV )/std::abs( dRdV ) );
				(void)theta;
			}
		}
		// The ladder's tail tolerance, a hundredth of the 5e-7 target, bounds
		// every slot, dR/dV, X's psi-derivative, among them.
		BOOST_TEST_MESSAGE( "worst slot, relative " << worst << "; worst node " << worstNode
		                    << " m; worst dR/dV, relative " << worstSlope );
		BOOST_TEST( worst <= 5.0e-9 );
		BOOST_TEST( worstNode <= 5.0e-9 );
		BOOST_TEST( worstSlope <= 5.0e-9 );
	}
}

/*
 * THE ACCURACY TARGET IS THE LADDER'S: at 1e-4 the band takes no more nodes
 * than at the default 5e-7 -- fewer, here -- and each slot is the closed form
 * to the target asked, which is looser than the default's 5e-9 and not
 * looser than 1e-4. InverseBandOptions::accuracyTarget is `[accuracy] Target`
 * as meq::Run hands it down.
 */
BOOST_AUTO_TEST_CASE( aLooserAccuracyTargetTakesNoMoreNodesAndMeetsItself )
{
	CircleBand const band;
	meq::InverseBandSolution const tight = solve( band, 0, 0 );
	meq::InverseBandOptions options;
	options.accuracyTarget = 1.0e-4;
	meq::InverseBandSolution const loose = meq::solveInverseBand( band.problem(), options, rays() );
	BOOST_TEST_MESSAGE( "5e-7: " << tight.psiAxis.size() << " x " << tight.sigmaAxis.size() << ", "
	                    << tight.rungs.size() << " rungs; 1e-4: " << loose.psiAxis.size() << " x "
	                    << loose.sigmaAxis.size() << ", " << loose.rungs.size() << " rungs" );
	BOOST_TEST( loose.psiAxis.size() <= tight.psiAxis.size() );
	BOOST_TEST( loose.sigmaAxis.size() <= tight.sigmaAxis.size() );
	BOOST_TEST( loose.rungs.size() <= tight.rungs.size() );
	BOOST_TEST( loose.rungs.back().psiTail <= 1.0e-2*1.0e-4 );
	BOOST_TEST( loose.rungs.back().sigmaTail <= 1.0e-2*1.0e-4 );

	meq::BandFamilyOptions family;
	double const shift = ( 0.5*0.45*0.45 - innerLabel )/( outerLabel - innerLabel );
	family.labels = { 0.1 + shift, 0.35 + shift, 0.6 + shift, 0.8 + shift };
	family.nodes = 17;
	meq::MirrorGeometry const geometry = meq::inverseBandFamily( band.problem(), loose, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
	                                                            endsOf( band ), family );
	double worst = 0.0;
	for ( meq::MirrorFieldLine const &line : geometry.lines )
	{
		Exact const e = exactLine( band, std::sqrt( 2.0*line.psi ) );
		worst = std::max( { worst, std::abs( line.bMidplane - e.bMid )/e.bMid,
		                    std::abs( line.length - e.length )/e.length,
		                    std::abs( line.vPrime - e.vPrime )/e.vPrime,
		                    std::abs( line.volume - e.volume )/e.volume } );
	}
	BOOST_TEST_MESSAGE( "worst slot at 1e-4, relative " << worst );
	BOOST_TEST( worst <= 1.0e-4 );

	// The step stop follows it too, with the round-off floor under it: the
	// same answer to the target whichever is asked.
	options.stepTolerance = 1.0e-9;
	BOOST_TEST( meq::solveInverseBand( band.problem(), options, rays() ).psiAxis.size() == loose.psiAxis.size() );
}

BOOST_AUTO_TEST_CASE( theFamilysDefaultsAreTheBandsOwnNodes )
{
	CircleBand const band;
	meq::InverseBandSolution const solution = solve( band, 13, 9 );
	meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
	                                                          endsOf( band ), meq::BandFamilyOptions() );
	BOOST_TEST( family.lines.size() == 13u );
	BOOST_TEST( family.s.size() == 17u );
	// On the symmetric band each half's s nodes are the band's own sigma nodes.
	for ( std::size_t j = 0; j < 9; ++j )
		BOOST_TEST( std::abs( family.lines.front().radius[ j ] - solution.radius[ j ] ) <= 1.0e-13 );
	BOOST_CHECK_THROW( meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ),
	                                           meq::BandFamilyOptions{ { 0.0001 }, 0, 0, 1.0e-3 } ),
	                   std::invalid_argument );
}

/*
 * B FROM A GIVEN FIELD (BandFamilyOptions::field): every B the family reads
 * is that field's |B| at the line's own points, the geometry the band's.
 * Given the closed form's own field, B_R = -psi_Z/R and B_Z = psi_R/R, the
 * nodes' B, the midplane's and the ratios are the closed form at the nodes'
 * positions to round-off, and the throats' to their extrapolation from inside
 * the ends; R, Z and V' are the same family's as without it, to the bit
 * (dR/dV comes from the field too: dRdVFromAGivenFieldIsTheClosedForm); the
 * field is asked once, for every line's points together; and a field that
 * answers the wrong number of points is refused.
 */
BOOST_AUTO_TEST_CASE( aGivenFieldIsWhereBComesFrom )
{
	CircleBand const band;
	meq::InverseBandSolution const solution = solve( band, 13, 9 );
	auto exact = [ &band ]( double r, double z ) { return std::hypot( r - band.centre, z )/r; };
	meq::BandFamilyOptions options;
	options.lines = 5;
	options.nodes = 17;
	meq::MirrorGeometry const mapped = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
	                                                          0.0, endsOf( band ), options );
	std::size_t calls = 0;
	options.field = [ &band, &calls ]( std::vector<double> const &radius, std::vector<double> const &z,
	                                   std::vector<double> &bR, std::vector<double> &bZ )
	{
		++calls;
		bR.resize( radius.size() );
		bZ.resize( radius.size() );
		for ( std::size_t m = 0; m < radius.size(); ++m )
		{
			bR[ m ] = -z[ m ]/radius[ m ];
			bZ[ m ] = ( radius[ m ] - band.centre )/radius[ m ];
		}
	};
	meq::MirrorGeometry const sampled = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
	                                                           0.0, endsOf( band ), options );
	// One call for the whole family, every line's points in it (M-609).
	BOOST_TEST( calls == 1u );
	double worst = 0.0;
	for ( std::size_t l = 0; l < sampled.lines.size(); ++l )
	{
		meq::MirrorFieldLine const &line = sampled.lines[ l ];
		BOOST_TEST( line.radius == mapped.lines[ l ].radius, boost::test_tools::per_element() );
		BOOST_TEST( line.z == mapped.lines[ l ].z, boost::test_tools::per_element() );
		BOOST_TEST( line.vPrime == mapped.lines[ l ].vPrime );
		for ( std::size_t j = 1; j + 1 < line.radius.size(); ++j )
			worst = std::max( worst, std::abs( line.field[ j ] - exact( line.radius[ j ], line.z[ j ] ) )
			                         /exact( line.radius[ j ], line.z[ j ] ) );
		// The throats are the fit's own at the ends, which no sample is on.
		double const lower = exact( line.radius.front(), line.z.front() );
		double const upper = exact( line.radius.back(), line.z.back() );
		BOOST_TEST( std::abs( line.bThroatLower - lower ) <= 1.0e-9*lower );
		BOOST_TEST( std::abs( line.bThroatUpper - upper ) <= 1.0e-9*upper );
		BOOST_TEST( line.field.front() == line.bThroatLower );
		BOOST_TEST( line.field.back() == line.bThroatUpper );
		BOOST_TEST( std::abs( line.ratioLower - line.bThroatLower/line.bMidplane ) <= 1.0e-15*line.ratioLower );
		// The map's own B agrees within the band's truncation at 13 x 9,
		// measured up to 3.1e-6 of B.
		BOOST_TEST( std::abs( line.bMidplane - mapped.lines[ l ].bMidplane ) <= 1.0e-5*line.bMidplane );
	}
	// B is the fit's to the field, and 13 x 9's lines join their halves at
	// the midplane with a jump in X_sigma-sigma, which the fit meets as its
	// data's smoothness: 3.1e-10.
	BOOST_TEST( worst <= 1.0e-9 );

	options.field = []( std::vector<double> const &radius, std::vector<double> const &, std::vector<double> &bR,
	                    std::vector<double> &bZ )
	{
		bR.assign( radius.size() - 1, 0.0 );
		bZ.assign( radius.size() - 1, 1.0 );
	};
	BOOST_CHECK_THROW( meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ),
	                                           options ),
	                   std::invalid_argument );
}

/*
 * dR/dV FROM A GIVEN FIELD (fieldDRdV(), MEASUREMENTS.md M-591): with the
 * closed form's own field, the normal part 1/| grad psi | from the field and
 * the tangential part pinned on the ends and the midplane, dR/dV at fixed s is
 * the closed form's psi-derivative over V' to everySlotIsTheClosedForm's bound,
 * on the tilted ends too, whose midplane is off sigma = 0.
 */
BOOST_AUTO_TEST_CASE( dRdVFromAGivenFieldIsTheClosedForm )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0 );
		meq::BandFamilyOptions options;
		double const shift = ( 0.5*0.45*0.45 - innerLabel )/( outerLabel - innerLabel );
		options.labels = { 0.1 + shift, 0.35 + shift, 0.6 + shift, 0.8 + shift };
		options.nodes = 17;
		options.field = [ &band ]( std::vector<double> const &radius, std::vector<double> const &z,
		                           std::vector<double> &bR, std::vector<double> &bZ )
		{
			bR.resize( radius.size() );
			bZ.resize( radius.size() );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				bR[ m ] = -z[ m ]/radius[ m ];
				bZ[ m ] = ( radius[ m ] - band.centre )/radius[ m ];
			}
		};
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                          endsOf( band ), options );
		double worstSlope = 0.0;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			Exact const e = exactLine( band, std::sqrt( 2.0*line.psi ) );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				double const h = 1.0e-6, rPlus = std::sqrt( 2.0*( line.psi + h ) ),
				             rMinus = std::sqrt( 2.0*( line.psi - h ) );
				double radiusPlus = 0.0, radiusMinus = 0.0, zz = 0.0;
				exactAt( band, rPlus, family.s[ j ], radiusPlus, zz );
				exactAt( band, rMinus, family.s[ j ], radiusMinus, zz );
				double const dRdV = ( radiusPlus - radiusMinus )/( 2.0*h )/e.vPrime;
				worstSlope = std::max( worstSlope, std::abs( line.dRdV[ j ] - dRdV )/std::abs( dRdV ) );
			}
		}
		BOOST_TEST_MESSAGE( "dR/dV from the field against the closed form, relative " << worstSlope );
		BOOST_TEST( worstSlope <= 5.0e-9 );
	}
}

/*
 * ON SPLINE ENDS V'S CAPS ARE THE SPLINE'S (BandEnds::smooth): V' of a line,
 * from | D |, is the Richardson difference of V across its neighbours, with
 * the band's ends the natural cubic splines through bent vertices. With the polygon's caps under the same
 * spline ends -- what the smoothEnds study path had -- V is off by the area
 * between the two, and the difference of V says so.
 */
BOOST_AUTO_TEST_CASE( onSplineEndsTheCapsAreTheSplines )
{
	CircleBand const band;
	meq::BandEnds ends{ { 0.3, 0.65, 0.8, 1.2 }, { -0.43, -0.40, -0.38, -0.39 },
	                    { 0.3, 0.65, 0.8, 1.2 }, { 0.40, 0.42, 0.41, 0.38 } };
	meq::InverseBandProblem problem = band.problem();
	problem.lowerEnd = meq::splineEnd( ends.lowerRadius, ends.lowerZ );
	problem.upperEnd = meq::splineEnd( ends.upperRadius, ends.upperZ );
	meq::InverseBandSolution const solution = meq::solveInverseBand( problem, meq::InverseBandOptions(), rays() );
	auto gapOf = [ & ]( bool smooth, double delta )
	{
		meq::BandFamilyOptions options;
		options.labels = { 0.5 - 2.0*delta, 0.5 - delta, 0.5, 0.5 + delta, 0.5 + 2.0*delta };
		// V from no offset: the differences cancel it.
		ends.smooth = smooth;
		meq::MirrorGeometry const f = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                     ends, options );
		auto difference = [ & ]( std::size_t lower, std::size_t upper )
		{
			return ( f.lines[ upper ].volume - f.lines[ lower ].volume )/( f.lines[ upper ].psi - f.lines[ lower ].psi );
		};
		double const vPrime = f.lines[ 2 ].vPrime;
		return std::abs( ( 4.0*difference( 1, 3 ) - difference( 0, 4 ) )/3.0 - vPrime )/std::abs( vPrime );
	};
	// Not the extrapolation's O( delta^4 ) alone: halving delta takes 4.9e-6
	// to 1.7e-6, a floor. The spline is C^2, and its third derivative jumps
	// at the vertices the lines meet the ends between (R = 0.65, 0.8), which
	// the band's polynomial in psi resolves only algebraically -- the corner
	// floor of a polygon end, two orders milder (MEASUREMENTS.md M-585).
	double const coarse = gapOf( true, 0.05 ), spline = gapOf( true, 0.025 ), polygon = gapOf( false, 0.025 );
	BOOST_TEST_MESSAGE( "V' against the difference of V: the spline's caps " << coarse << " at delta 0.05, "
	                    << spline << " at 0.025; the polygon's " << polygon << "; the band at "
	                    << solution.psiAxis.size() << " x " << solution.sigmaAxis.size() );
	BOOST_TEST( coarse <= 1.0e-5 );
	BOOST_TEST( spline <= 5.0e-6 );
	BOOST_TEST( polygon > 1.0e4*spline );
}

/*
 * THE FIRST AND LAST DEFAULT LABELS ARE alpha AND 1 - alpha TO THE BIT, the
 * values the band was built from: recovered from the band's psi nodes they
 * came back 0.10000000000000002, and a file's psi_n[ 0 ] was not the 0.1 it
 * was configured as (the merge gate's PythonResults). An alpha that is not
 * the band's is refused.
 */
BOOST_AUTO_TEST_CASE( theFamilysEdgeLabelsAreAlphaExactly )
{
	CircleBand const band;
	meq::InverseBandSolution const solution = solve( band, 13, 9 );
	for ( std::size_t lines : { 2u, 5u, 0u } )
	{
		meq::BandFamilyOptions options;
		options.lines = lines;
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
		                                                          0.0, endsOf( band ), options );
		BOOST_TEST( family.lines.front().normalisedFlux == bandEdge );
		BOOST_TEST( family.lines.back().normalisedFlux == 1.0 - bandEdge );
		BOOST_TEST( family.covers( bandEdge, meq::MirrorLabel::PsiN ) );
		BOOST_TEST( family.covers( 1.0 - bandEdge, meq::MirrorLabel::PsiN ) );
		// psi_N given as itself is its own label, at the edges too.
		BOOST_TEST( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::PsiN, bandEdge, endsOf( band ) )
		            == bandEdge );
	}
	BOOST_CHECK_THROW( meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, 0.08, 0.4, 0.0, endsOf( band ),
	                                           meq::BandFamilyOptions() ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, 0.0, 0.4, 0.0, endsOf( band ),
	                                           meq::BandFamilyOptions() ),
	                   std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( aLabelOfAnyKindNamesItsLine )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 33, 17 );
		meq::BandEnds const ends = endsOf( band );
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                          ends, meq::BandFamilyOptions() );
		double const r = 0.73, psi = 0.5*r*r, psiN = ( psi - innerLabel )/( outerLabel - innerLabel );
		Exact const e = exactLine( band, r );
		BOOST_TEST( std::abs( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::RMidplane, e.rMid, ends )
		                      - psiN ) <= 1.0e-10 );
		BOOST_TEST( std::abs( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::Volume, e.volume, ends )
		                      - psiN ) <= 1.0e-10 );
		BOOST_TEST( std::abs( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::PoloidalFlux, psi, ends )
		                      - psiN ) <= 1.0e-14 );
		BOOST_CHECK_THROW( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::PsiN, 0.999, ends ),
		                   std::domain_error );
	}
}

BOOST_AUTO_TEST_CASE( aLineOfTheBoundaryFluxCarriesItsVolume )
{
	// The inner label's offset: its contour by the rays, its volume by the
	// band's quadrature, parametrisation and all.
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::BandAxis const sigmaAxis = meq::chebyshevDomainsAxis( 2, 25, -1.0, 1.0 );
		std::vector<double> radius, z;
		meq::inverseBandLine( band.problem(), sigmaAxis, 0.5*0.5*0.5, rays(), radius, z );
		double const volume = meq::bandLineVolume( sigmaAxis, radius, z, endsOf( band ) );
		double const exact = exactLine( band, 0.5 ).volume;
		BOOST_TEST_MESSAGE( "inner label's volume " << volume << " against " << exact );
		BOOST_TEST( std::abs( volume - exact ) <= 1.0e-10*exact );
	}
}

/*
 * THE COUNTS DERIVED FROM THE TAILS: the ladder climbs until each direction's
 * tail meets the tolerance, and the answer is the closed form to it.
 */
BOOST_AUTO_TEST_CASE( theCountsAreDerivedFromTheTails )
{
	CircleBand const band;
	meq::InverseBandSolution const s = solve( band, 0, 0 );
	BOOST_TEST( s.rungs.size() >= 2u );
	for ( meq::InverseBandRung const &rung : s.rungs )
		BOOST_TEST_MESSAGE( rung.psiNodes << " x 2 x " << rung.sigmaNodes << ": tails " << rung.psiTail << ", "
		                    << rung.sigmaTail << ", gap " << rung.gap << ", " << rung.newtonSteps << " steps" );
	meq::InverseBandRung const &last = s.rungs.back();
	BOOST_TEST( last.psiTail <= 5.0e-9 );
	BOOST_TEST( last.sigmaTail <= 5.0e-9 );
	BOOST_TEST( last.psiNodes == s.psiAxis.size() );

	// Off the defaults: a looser tail stops sooner; the cap stops the ladder;
	// a given count is held.
	meq::InverseBandOptions options;
	options.tailTolerance = 1.0e-4;
	meq::InverseBandSolution const loose = meq::solveInverseBand( band.problem(), options, rays() );
	BOOST_TEST( loose.rungs.size() < s.rungs.size() );
	options.tailTolerance = 0.0;
	options.maxNodes = 9;
	BOOST_TEST( meq::solveInverseBand( band.problem(), options, rays() ).rungs.size() == 1u );
	options.maxNodes = 0;

	// Data with an error of their own stop the ladder once the band is
	// resolved to a tenth of it: the closed form's flux with 1e-3 of the
	// band's span of a smooth field that is no equilibrium of F added, so
	// that the band and the flux's contours part by about that much.
	{
		meq::InverseBandProblem offset = band.problem();
		double const amplitude = 1.0e-3*( offset.psiOuter - offset.psiInner );
		meq::BandFlux const exact = offset.flux;
		offset.flux = [ exact, amplitude ]( std::vector<double> const &radius, std::vector<double> const &z,
		                                    std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
		{
			exact( radius, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < psi.size(); ++m )
			{
				psi[ m ] += amplitude*std::sin( 5.0*radius[ m ] )*std::cos( 3.0*z[ m ] );
				dR[ m ] += amplitude*5.0*std::cos( 5.0*radius[ m ] )*std::cos( 3.0*z[ m ] );
				dZ[ m ] -= amplitude*3.0*std::sin( 5.0*radius[ m ] )*std::sin( 3.0*z[ m ] );
			}
		};
		// The tail tolerance out of reach, so that only the data stop it.
		meq::InverseBandOptions strict;
		strict.tailTolerance = 1.0e-14;
		strict.maxNodes = 33;
		meq::InverseBandSolution const coarse = meq::solveInverseBand( offset, strict, rays() );
		for ( meq::InverseBandRung const &rung : coarse.rungs )
			BOOST_TEST_MESSAGE( "offset data: " << rung.psiNodes << " x 2 x " << rung.sigmaNodes << ": tails "
			                    << rung.psiTail << ", " << rung.sigmaTail << ", gap " << rung.gap );
		meq::InverseBandRung const &stop = coarse.rungs.back();
		// Stopped by the data, with a gap that held, below the cap.
		BOOST_TEST( stop.gap > 1.0e-5 );
		BOOST_TEST( std::abs( stop.gap - coarse.rungs[ coarse.rungs.size() - 2 ].gap ) <= 0.25*stop.gap );
		BOOST_TEST( stop.psiNodes < 33u );
		strict.gapFraction = 1.0e-6;
		BOOST_TEST( meq::solveInverseBand( offset, strict, rays() ).rungs.size() > coarse.rungs.size() );
	}

	options.startNodes = 5;
	options.sigmaNodes = 13;
	meq::InverseBandSolution const held = meq::solveInverseBand( band.problem(), options, rays() );
	for ( meq::InverseBandRung const &rung : held.rungs )
		BOOST_TEST( rung.sigmaNodes == 13u );
	BOOST_TEST( held.rungs.front().psiNodes == 5u );
	options.startNodes = 2;
	BOOST_CHECK_THROW( meq::solveInverseBand( band.problem(), options, rays() ), std::invalid_argument );
}

namespace
{
	/*
	 * A DIRECTION OF EVERYTHING THE FAMILY READS: the boundary flux, F, the
	 * two labels (and so the band's edge levels), and q_h. The circle's own
	 * field is the base q_h, with its gradient.
	 */
	double directionPsi( double r, double z ) { return 1.0e-2*( std::sin( 3.0*r ) + r*z ); }
	double directionPsiR( double r, double z ) { return 1.0e-2*( 3.0*std::cos( 3.0*r ) + z ); }
	double directionPsiZ( double r, double ) { return 1.0e-2*r; }
	double directionF( double r, double z ) { return 2.0e-2*r*std::cos( 2.0*z ); }
	double directionFR( double, double z ) { return 2.0e-2*std::cos( 2.0*z ); }
	double directionFZ( double r, double z ) { return -4.0e-2*r*std::sin( 2.0*z ); }
	double directionBR( double r, double z ) { return 3.0e-2*std::sin( 2.0*r )*std::cos( z ); }
	double directionBZ( double r, double z ) { return 2.0e-2*r*z + 1.0e-2; }
	double const directionInnerLabel = 1.0e-3, directionOuterLabel = -2.0e-3;

	meq::BandFamilyField circleField( CircleBand const &band, double e )
	{
		return [ centre = band.centre, e ]( std::vector<double> const &radius, std::vector<double> const &z,
		                                    std::vector<double> &bR, std::vector<double> &bZ )
		{
			bR.resize( radius.size() );
			bZ.resize( radius.size() );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				bR[ m ] = -z[ m ]/radius[ m ] + e*directionBR( radius[ m ], z[ m ] );
				bZ[ m ] = ( radius[ m ] - centre )/radius[ m ] + e*directionBZ( radius[ m ], z[ m ] );
			}
		};
	}

	/// The direction's gradient: d dB_R/dR, d dB_R/dZ, d dB_Z/dR, d dB_Z/dZ.
	void directionGradient( double r, double z, double &rr, double &rz, double &zr, double &zz )
	{
		rr = 6.0e-2*std::cos( 2.0*r )*std::cos( z );
		rz = -3.0e-2*std::sin( 2.0*r )*std::sin( z );
		zr = 2.0e-2*z;
		zz = 2.0e-2*r;
	}

	/// The circle's field moved by e along the direction: its gradient.
	meq::BandFamilyFieldGradient circleGradient( CircleBand const &band, double e = 0.0 )
	{
		return [ centre = band.centre, e ]( std::vector<double> const &radius, std::vector<double> const &z,
		                                    std::vector<double> &bRR, std::vector<double> &bRZ,
		                                    std::vector<double> &bZR, std::vector<double> &bZZ )
		{
			std::size_t const n = radius.size();
			bRR.resize( n );
			bRZ.resize( n );
			bZR.resize( n );
			bZZ.resize( n );
			for ( std::size_t m = 0; m < n; ++m )
			{
				double const r = radius[ m ];
				double rr = 0.0, rz = 0.0, zr = 0.0, zz = 0.0;
				directionGradient( r, z[ m ], rr, rz, zr, zz );
				bRR[ m ] = z[ m ]/( r*r ) + e*rr;
				bRZ[ m ] = -1.0/r + e*rz;
				bZR[ m ] = centre/( r*r ) + e*zr;
				bZZ[ m ] = e*zz;
			}
		};
	}

	/// The circle's field's second derivatives: B_R = -z/R, B_Z = 1 - R_c/R.
	meq::BandFamilyFieldHessian circleHessian( CircleBand const &band )
	{
		return [ centre = band.centre ]( std::vector<double> const &radius, std::vector<double> const &z,
		                                 std::array<std::vector<double>, 6> &out )
		{
			for ( std::vector<double> &v : out )
				v.assign( radius.size(), 0.0 );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const r = radius[ m ];
				out[ 0 ][ m ] = -2.0*z[ m ]/( r*r*r );
				out[ 1 ][ m ] = 1.0/( r*r );
				out[ 3 ][ m ] = -2.0*centre/( r*r*r );
			}
		};
	}

	/// The labels and the band's edge levels moved by e along the direction.
	struct Moved
	{
		meq::InverseBandProblem problem;
		double inner = 0.0, outer = 0.0;
	};

	Moved movedBy( CircleBand const &band, double e )
	{
		Moved out;
		out.inner = innerLabel + e*directionInnerLabel;
		out.outer = outerLabel + e*directionOuterLabel;
		out.problem = band.problem();
		out.problem.psiInner = out.inner + bandEdge*( out.outer - out.inner );
		out.problem.psiOuter = out.inner + ( 1.0 - bandEdge )*( out.outer - out.inner );
		meq::BandFlux const flux = out.problem.flux;
		out.problem.flux = [ flux, e ]( std::vector<double> const &r, std::vector<double> const &z,
		                                std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
		{
			flux( r, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				psi[ m ] += e*directionPsi( r[ m ], z[ m ] );
				dR[ m ] += e*directionPsiR( r[ m ], z[ m ] );
				dZ[ m ] += e*directionPsiZ( r[ m ], z[ m ] );
			}
		};
		meq::BandSource const source = out.problem.source;
		out.problem.source = [ source, e ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                                    std::vector<double> const &r, std::vector<double> const &z,
		                                    std::vector<double> &value, std::vector<double> &dFdR,
		                                    std::vector<double> &dFdZ )
		{
			source( psi, sigma, r, z, value, dFdR, dFdZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				value[ m ] += e*directionF( r[ m ], z[ m ] );
				dFdR[ m ] += e*directionFR( r[ m ], z[ m ] );
				dFdZ[ m ] += e*directionFZ( r[ m ], z[ m ] );
			}
		};
		return out;
	}

	meq::BandDataDirection dataDirection( meq::InverseBandSolution const &s )
	{
		meq::BandDataDirection d;
		for ( std::size_t node : meq::inverseBandFluxNodes( s ) )
			d.flux.push_back( directionPsi( s.radius[ node ], s.z[ node ] ) );
		for ( std::size_t node : meq::inverseBandSourceNodes( s ) )
			d.source.push_back( directionF( s.radius[ node ], s.z[ node ] ) );
		for ( std::size_t node : meq::inverseBandUnsolvedNodes( s ) )
			d.unsolvedSource.push_back( directionF( s.radius[ node ], s.z[ node ] ) );
		d.psiInner = ( 1.0 - bandEdge )*directionInnerLabel + bandEdge*directionOuterLabel;
		d.psiOuter = bandEdge*directionInnerLabel + ( 1.0 - bandEdge )*directionOuterLabel;
		return d;
	}

	meq::BandFamilyOptions tangentFamilyOptions( CircleBand const &band, double e )
	{
		meq::BandFamilyOptions options;
		options.labels = { 0.1, 0.3, 0.55, 0.75, 0.9 };
		options.nodes = 17;
		options.field = circleField( band, e );
		options.gradient = circleGradient( band, e );
		options.hessian = circleHessian( band );
		return options;
	}

	/// The family of the moved band, B's fit at @a degree (0: derived), which a
	/// session freezes with its counts.
	meq::MirrorGeometry familyOf( CircleBand const &band, meq::InverseBandSolution const &s, Moved const &moved, double e,
	                              std::size_t degree = 0 )
	{
		meq::BandFamilyOptions options = tangentFamilyOptions( band, e );
		options.fieldDegree = degree;
		return meq::inverseBandFamily( moved.problem, s, moved.inner, moved.outer, bandEdge, 0.4, 0.0, endsOf( band ), options );
	}

	/// The slots of a family's lines, in BandLineSlots' form.
	std::vector<meq::BandLineSlots> slotsOf( meq::MirrorGeometry const &family )
	{
		std::vector<meq::BandLineSlots> out;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			meq::BandLineSlots s;
			s.rMidplane = line.rMidplane;
			s.rMidplanePrime = line.rMidplanePrime;
			s.bMidplane = line.bMidplane;
			s.vPrime = line.vPrime;
			s.lengthLower = line.lengthLower;
			s.lengthUpper = line.lengthUpper;
			s.vPrimePrime = line.vPrimePrime;
			s.lengthLowerPrime = line.lengthLowerPrime;
			s.lengthUpperPrime = line.lengthUpperPrime;
			s.radiusPrime = line.radiusPrime;
			s.fieldPrime = line.fieldPrime;
			s.zPrime = line.zPrime;
			s.radius = line.radius;
			s.z = line.z;
			s.field = line.field;
			out.push_back( s );
		}
		return out;
	}

	/// Each kind of slot as one list, for kind-by-kind comparison.
	std::vector<std::vector<double>> kinds( std::vector<meq::BandLineSlots> const &slots )
	{
		std::vector<std::vector<double>> out( 15 );
		for ( meq::BandLineSlots const &s : slots )
		{
			out[ 0 ].push_back( s.rMidplane );
			out[ 1 ].push_back( s.rMidplanePrime );
			out[ 2 ].push_back( s.bMidplane );
			out[ 3 ].push_back( s.vPrime );
			out[ 4 ].push_back( s.lengthLower );
			out[ 5 ].push_back( s.lengthUpper );
			out[ 6 ].insert( out[ 6 ].end(), s.radius.begin(), s.radius.end() );
			out[ 7 ].insert( out[ 7 ].end(), s.z.begin(), s.z.end() );
			out[ 8 ].insert( out[ 8 ].end(), s.field.begin(), s.field.end() );
			out[ 9 ].push_back( s.vPrimePrime );
			out[ 10 ].push_back( s.lengthLowerPrime );
			out[ 11 ].push_back( s.lengthUpperPrime );
			out[ 12 ].insert( out[ 12 ].end(), s.radiusPrime.begin(), s.radiusPrime.end() );
			out[ 13 ].insert( out[ 13 ].end(), s.fieldPrime.begin(), s.fieldPrime.end() );
			out[ 14 ].insert( out[ 14 ].end(), s.zPrime.begin(), s.zPrime.end() );
		}
		return out;
	}
	char const *const kindName[ 15 ] = { "R_mid", "dR_mid/dpsi", "B_mid", "V'", "L_lower", "L_upper", "R_j", "Z_j",
		                                 "B_j", "dV'/dpsi", "dL_lower/dpsi", "dL_upper/dpsi", "dR_j/dpsi",
		                                 "dB_j/dpsi", "dZ_j/dpsi" };

	meq::InverseBandOptions frozenAt( meq::InverseBandSolution const &s )
	{
		meq::InverseBandOptions options;
		options.psiNodes = s.psiAxis.size();
		options.sigmaDomains = s.sigmaAxis.interfaces.size() + 1;
		options.sigmaNodes = s.sigmaAxis.size()/options.sigmaDomains;
		return options;
	}
}

/*
 * dR_mid/dpsi IS THE CLOSED FORM'S 1/r: the band map's R_psi + R_sigma
 * sigma_0' at sigma_0, with the circle's own field given and without one,
 * to the map's psi-derivative's resolution.
 */
BOOST_AUTO_TEST_CASE( theMidplaneSlopeIsTheClosedForm )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0 );
		meq::BandFamilyOptions options = tangentFamilyOptions( band, 0.0 );
		double worstField = 0.0, worstMap = 0.0;
		for ( bool field : { true, false } )
		{
			if ( !field )
				options.field = nullptr;
			meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
			                                                          0.0, endsOf( band ), options );
			for ( meq::MirrorFieldLine const &line : family.lines )
			{
				double const exact = 1.0/std::sqrt( 2.0*line.psi );
				( field ? worstField : worstMap ) = std::max( field ? worstField : worstMap,
				                                              std::abs( line.rMidplanePrime - exact )/exact );
			}
		}
		BOOST_TEST_MESSAGE( "dR_mid/dpsi against 1/r: from the field " << worstField << ", off the map " << worstMap );
		BOOST_TEST( worstField <= meq::defaultAccuracyTarget );
		BOOST_TEST( worstMap <= meq::defaultAccuracyTarget );
	}
}

/*
 * THE FAMILY'S TANGENT IS ITS CENTRAL DIFFERENCE (IE-3, MC-6's row): the flux,
 * F, both labels (so the band's levels) and q_h moved at once; the band
 * re-solved at its frozen counts from the base answer, the family re-read at
 * the same psi_N, and each slot's ( +e - -e )/2e against
 * InverseBandFamilyTangent::apply(), kind by kind against the kind's scale,
 * to the difference's truncation e^2. On the symmetric ends and the tilted
 * ones (sigma_0 off 0). FROZEN EQUALS FREE: the ladder run again on the moved
 * data picks the same counts, and its slots are the frozen ones.
 */
namespace
{
	/// The direction's gradient at a tangent's read points.
	meq::BandFieldGradient const &directionGradientAt( meq::InverseBandFamilyTangent const &tangent )
	{
		thread_local meq::BandFieldGradient out;
		std::size_t const n = tangent.readRadius().size();
		out.bRR.resize( n );
		out.bRZ.resize( n );
		out.bZR.resize( n );
		out.bZZ.resize( n );
		for ( std::size_t p = 0; p < n; ++p )
			directionGradient( tangent.readRadius()[ p ], tangent.readZ()[ p ], out.bRR[ p ], out.bRZ[ p ],
			                   out.bZR[ p ], out.bZZ[ p ] );
		return out;
	}
}

namespace
{
void checkTheTangentAgainstDifferences( Parity parity )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandProblem const problem = posed( band.problem(), parity );
		meq::InverseBandSolution const s = solve( band, 0, 0, parity );
		meq::MirrorGeometry const family = familyOf( band, s, movedBy( band, 0.0 ), 0.0 );
		meq::BandFamilyOptions const options = tangentFamilyOptions( band, 0.0 );
		meq::InverseBandFamilyTangent const tangent( problem, s, family, endsOf( band ), options,
		                                             circleGradient( band ) );
		std::vector<double> dBR, dBZ;
		for ( std::size_t p = 0; p < tangent.readRadius().size(); ++p )
		{
			dBR.push_back( directionBR( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
			dBZ.push_back( directionBZ( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
		}
		std::vector<std::vector<double>> const exact = kinds( tangent.apply( dataDirection( s ), dBR, dBZ,
		                                                                     &directionGradientAt( tangent ) ) );

		/*
		 * Central differences at 2e and e, and their Richardson extrapolation,
		 * truncation e^4. What is left is the difference's round-off over e,
		 * or the tangent's own error. V' reads X_psi, which amplifies the
		 * re-solved X's round-off, so its difference's noise grows as 1/e:
		 * Richardson 1.8e-11 of V' at e = 1e-2 and 1.5e-9 at 2.5e-4 with the
		 * band's step tolerance at 1e-14. At the derived tolerance it floors
		 * at 9e-11 (circle) and 3.9e-10 (tilted) even at e = 1e-2: the kept
		 * LU is the Jacobian one Newton step before the answer, the last step
		 * 1.9e-12 and 1.6e-11 of the extent here, and V' amplifies that most.
		 * So the bound is the step tolerance's, with no missing term down to
		 * 2e-11 and 4e-11 of V'. dV'/dpsi, off the equation, reads
		 * X_psi too, and misses by 5e-10 (MEASUREMENTS.md M-606). So each
		 * kind is bounded beside the re-solves' noise, measured -- the base
		 * solved again from each moved answer, carried over the step -- and
		 * the derivatives across lines at the accuracy target.
		 */
		std::vector<std::vector<std::vector<double>>> central;
		double const base = 1.0e-2;
		// The re-solves' own noise: the base solved again from each moved
		// answer, each kind's worst departure from the base's slots.
		std::vector<std::vector<double>> const baseSlots = kinds( slotsOf( family ) );
		std::vector<double> noise( baseSlots.size(), 0.0 );
		for ( double e : { 2.0*base, base } )
		{
			std::vector<std::vector<double>> sides;
			for ( double side : { e, -e } )
			{
				Moved moved = movedBy( band, side );
				moved.problem = posed( moved.problem, parity );
				meq::InverseBandSolution const frozen = meq::solveInverseBand( moved.problem, frozenAt( s ), s.radius,
				                                                               s.z );
				{
					Moved still = movedBy( band, 0.0 );
					still.problem = posed( still.problem, parity );
					meq::InverseBandSolution const again = meq::solveInverseBand( still.problem, frozenAt( s ),
					                                                              frozen.radius, frozen.z );
					std::vector<std::vector<double>> const re = kinds( slotsOf( familyOf( band, again, still, 0.0,
					                                                         family.fieldDegree ) ) );
					for ( std::size_t k = 0; k < re.size(); ++k )
						for ( std::size_t m = 0; m < re[ k ].size(); ++m )
							noise[ k ] = std::max( noise[ k ], std::abs( re[ k ][ m ] - baseSlots[ k ][ m ] ) );
				}
				std::vector<std::vector<double>> const slots = kinds( slotsOf( familyOf( band, frozen, moved, side,
				                                                                    family.fieldDegree ) ) );
				sides.insert( sides.end(), slots.begin(), slots.end() );
				// Frozen equals free.
				meq::InverseBandOptions free;
				meq::InverseBandSolution const ladder = meq::solveInverseBand( moved.problem, free, rays() );
				BOOST_TEST( ladder.psiAxis.size() == s.psiAxis.size() );
				BOOST_TEST( ladder.sigmaAxis.size() == s.sigmaAxis.size() );
				if ( ladder.psiAxis.size() == s.psiAxis.size() && ladder.sigmaAxis.size() == s.sigmaAxis.size() )
				{
					std::vector<std::vector<double>> const freeSlots = kinds( slotsOf( familyOf( band, ladder, moved,
					                                                                             side, family.fieldDegree ) ) );
					double apart = 0.0;
					for ( std::size_t k = 0; k < slots.size(); ++k )
						for ( std::size_t m = 0; m < slots[ k ].size(); ++m )
							apart = std::max( apart, std::abs( freeSlots[ k ][ m ] - slots[ k ][ m ] )
							                         /std::max( 1.0, std::abs( slots[ k ][ m ] ) ) );
					BOOST_TEST_MESSAGE( "e = " << side << ": free against frozen " << apart );
					BOOST_TEST( apart <= meq::defaultAccuracyTarget );
				}
			}
			std::vector<std::vector<double>> difference( exact.size() );
			for ( std::size_t k = 0; k < exact.size(); ++k )
				for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
					difference[ k ].push_back( ( sides[ k ][ m ] - sides[ exact.size() + k ][ m ] )/( 2.0*e ) );
			central.push_back( difference );
		}
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			double scale = 0.0, coarse = 0.0, fine = 0.0, extrapolated = 0.0;
			for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
			{
				double const richardson = ( 4.0*central[ 1 ][ k ][ m ] - central[ 0 ][ k ][ m ] )/3.0;
				scale = std::max( scale, std::abs( exact[ k ][ m ] ) );
				coarse = std::max( coarse, std::abs( central[ 0 ][ k ][ m ] - exact[ k ][ m ] ) );
				fine = std::max( fine, std::abs( central[ 1 ][ k ][ m ] - exact[ k ][ m ] ) );
				extrapolated = std::max( extrapolated, std::abs( richardson - exact[ k ][ m ] ) );
			}
			// Richardson carries the re-solves' noise times 1.5/e, its four
			// coefficients' magnitudes summed.
			double const guard = 1.5*noise[ k ]/base;
			BOOST_TEST_MESSAGE( kindName[ k ] << ": scale " << scale << "; central at 2e " << coarse/scale
			                                  << ", at e " << fine/scale << ", Richardson " << extrapolated/scale
			                                  << ", the re-solves' noise over the step " << guard/scale );
			BOOST_TEST( scale > 0.0 );
			// The derivatives across lines (kinds 9 to 11) read X_psi-sigma,
			// which amplifies the kept LU's lag too: held to the
			// accuracy target, as every response slot is (ContentResponse).
			double const tolerance = k < 9 ? 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget )
			                               : meq::bandAccuracyTarget;
			BOOST_TEST( extrapolated <= tolerance*scale + guard,
			            kindName[ k ] << ": " << extrapolated/scale << " of its scale" );
		}
	}
}
}

BOOST_AUTO_TEST_CASE( theFamilysTangentIsTheCentralDifference )
{
	checkTheTangentAgainstDifferences( Parity::Free );
}

/// The same with the band solved on its upper half and B's fit even about the
/// midplane, along a direction, and on the tilted ends, that are not.
BOOST_AUTO_TEST_CASE( theSymmetricFamilysTangentIsTheCentralDifference )
{
	checkTheTangentAgainstDifferences( Parity::Even );
}

/// < bar, E' d > = < E'^T bar, d >, the data's and q_h's parts both, to round-off.
namespace
{
void checkTheTransposeIsTheAdjoint( Parity parity )
{
	CircleBand const band = tilted();
	meq::InverseBandProblem const problem = posed( band.problem(), parity );
	meq::InverseBandSolution const s = solve( band, 0, 0, parity );
	meq::MirrorGeometry const family = familyOf( band, s, movedBy( band, 0.0 ), 0.0 );
	meq::InverseBandFamilyTangent const tangent( problem, s, family, endsOf( band ),
	                                             tangentFamilyOptions( band, 0.0 ), circleGradient( band ) );
	std::vector<double> dBR, dBZ;
	for ( std::size_t p = 0; p < tangent.readRadius().size(); ++p )
	{
		dBR.push_back( directionBR( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
		dBZ.push_back( directionBZ( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
	}
	meq::BandDataDirection const d = dataDirection( s );
	// The nodes' derivatives across lines have no transpose (G'^T is
	// deferred): the pair is the rest of the slots'.
	std::vector<meq::BandLineSlots> forward = tangent.apply( d, dBR, dBZ );
	for ( meq::BandLineSlots &f : forward )
	{
		BOOST_TEST( f.fieldPrime.empty() );
		f.radiusPrime.clear();
		f.zPrime.clear();
	}
	std::vector<meq::BandLineSlots> bar = forward;
	double phase = 0.0;
	auto next = [ &phase ]() { return std::cos( phase += 0.37 ); };
	for ( meq::BandLineSlots &b : bar )
	{
		b.rMidplane = next();
		b.rMidplanePrime = next();
		b.bMidplane = next();
		b.vPrime = next();
		b.lengthLower = next();
		b.lengthUpper = next();
		b.vPrimePrime = next();
		b.lengthLowerPrime = next();
		b.lengthUpperPrime = next();
		for ( std::vector<double> *v : { &b.radius, &b.z, &b.field } )
			for ( double &x : *v )
				x = next();
	}
	meq::BandDataDirection dataBar;
	std::vector<double> bRBar, bZBar;
	tangent.applyTransposed( bar, dataBar, bRBar, bZBar );
	std::vector<std::vector<double>> const left = kinds( forward ), weights = kinds( bar );
	double lhs = 0.0, size = 0.0;
	for ( std::size_t k = 0; k < left.size(); ++k )
		for ( std::size_t m = 0; m < left[ k ].size(); ++m )
		{
			lhs += weights[ k ][ m ]*left[ k ][ m ];
			size += std::abs( weights[ k ][ m ]*left[ k ][ m ] );
		}
	double rhs = dataBar.psiInner*d.psiInner + dataBar.psiOuter*d.psiOuter;
	for ( std::size_t k = 0; k < d.flux.size(); ++k )
		rhs += dataBar.flux[ k ]*d.flux[ k ];
	for ( std::size_t k = 0; k < d.source.size(); ++k )
		rhs += dataBar.source[ k ]*d.source[ k ];
	for ( std::size_t k = 0; k < d.unsolvedSource.size(); ++k )
		rhs += dataBar.unsolvedSource[ k ]*d.unsolvedSource[ k ];
	for ( std::size_t p = 0; p < dBR.size(); ++p )
		rhs += bRBar[ p ]*dBR[ p ] + bZBar[ p ]*dBZ[ p ];
	// The round-off is the larger side's: the transposed side's terms carry
	// the psi-derivatives' weights, larger than the slots.
	double transposedSize = std::abs( dataBar.psiInner*d.psiInner ) + std::abs( dataBar.psiOuter*d.psiOuter );
	for ( std::size_t k = 0; k < d.flux.size(); ++k )
		transposedSize += std::abs( dataBar.flux[ k ]*d.flux[ k ] );
	for ( std::size_t k = 0; k < d.source.size(); ++k )
		transposedSize += std::abs( dataBar.source[ k ]*d.source[ k ] );
	for ( std::size_t k = 0; k < d.unsolvedSource.size(); ++k )
		transposedSize += std::abs( dataBar.unsolvedSource[ k ]*d.unsolvedSource[ k ] );
	for ( std::size_t p = 0; p < dBR.size(); ++p )
		transposedSize += std::abs( bRBar[ p ]*dBR[ p ] ) + std::abs( bZBar[ p ]*dBZ[ p ] );
	size = std::max( size, transposedSize );
	BOOST_TEST_MESSAGE( "< bar, E' d > " << lhs << ", < E'^T bar, d > " << rhs << ", the sums' size " << size );
	BOOST_TEST( std::abs( lhs - rhs ) <= 4096.0*std::numeric_limits<double>::epsilon()*size );
}
}

BOOST_AUTO_TEST_CASE( theFamilysTangentsTransposeIsItsAdjoint )
{
	checkTheTransposeIsTheAdjoint( Parity::Free );
}

BOOST_AUTO_TEST_CASE( theSymmetricFamilysTangentsTransposeIsItsAdjoint )
{
	checkTheTransposeIsTheAdjoint( Parity::Even );
}

/*
 * B ALONG A LINE IS A FIT TO THE FIELD'S, AND THE FIELD'S NOISE IS NOT A WELL.
 * The circle's own B has one minimum along a line, at the midplane. A ripple of
 * relative size e and wavenumber k puts others beside it once e k^2 passes B's
 * own curvature, about one here: at k = 300, e = 4e-5 it is the mesh's error
 * in q_h along a line, its period 0.02 against the line's 0.8. The fit keeps
 * the modes that decay and drops the ripple's, so the lines served have one
 * well and are the circle's B to the ripple's size; and off a band solved on its
 * upper half B is even about the midplane to the bit, as all the line is.
 */
namespace
{
	meq::MirrorGeometry rippledFamily( CircleBand const &band, double size, double wavenumber, double phase,
	                                  bool symmetric )
	{
		meq::InverseBandSolution const solution = solve( band, 13, 17, symmetric ? Parity::Even : Parity::Free );
		meq::BandFamilyOptions options;
		options.lines = 5;
		options.nodes = 65;
		options.field = [ &band, size, wavenumber, phase ]( std::vector<double> const &radius,
		                                                    std::vector<double> const &z, std::vector<double> &bR,
		                                                    std::vector<double> &bZ )
		{
			bR.resize( radius.size() );
			bZ.resize( radius.size() );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const ripple = 1.0 + size*std::cos( wavenumber*z[ m ] + phase );
				bR[ m ] = -z[ m ]/radius[ m ]*ripple;
				bZ[ m ] = ( radius[ m ] - band.centre )/radius[ m ]*ripple;
			}
		};
		return meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ), options );
	}

	int minimaOf( std::vector<double> const &b )
	{
		int minima = 0;
		for ( std::size_t j = 1; j + 1 < b.size(); ++j )
			minima += b[ j ] <= b[ j - 1 ] && b[ j ] < b[ j + 1 ] ? 1 : 0;
		return minima;
	}
}

BOOST_AUTO_TEST_CASE( theFieldsNoiseIsNotAWell )
{
	CircleBand const band;
	double const size = 4.0e-5;
	for ( bool symmetric : { false, true } )
		for ( meq::MirrorFieldLine const &line : rippledFamily( band, size, 300.0, 0.7, symmetric ).lines )
		{
			BOOST_TEST( minimaOf( line.field ) == 1, "psi_N = " << line.normalisedFlux << " has "
			                                                    << minimaOf( line.field ) << " minima" );
			BOOST_TEST( line.status == 0, "psi_N = " << line.normalisedFlux << " reads status " << line.status );
			for ( std::size_t j = 0; j < line.field.size(); ++j )
			{
				double const exact = std::hypot( line.radius[ j ] - band.centre, line.z[ j ] )/line.radius[ j ];
				BOOST_TEST( std::abs( line.field[ j ] - exact ) <= 2.0*size*exact );
				if ( symmetric )
					BOOST_TEST( line.field[ j ] == line.field[ line.field.size() - 1 - j ] );
			}
		}
}

/*
 * A FIELD WITH A CORNER AT THE MIDPLANE (BandFamilyOptions::midplaneCorner), as
 * a closure's tables in | z | give one: the circle's B times 1 + a exp( -| z |/w ).
 * On its halves the fit is the field's everywhere on the line, the ends and the
 * midplane included, and its derivative across lines the served values'
 * differenced; one series across the corner misses it by the jump in slope
 * over the degree, 2 a B/( pi N w ) of a unit half length. On the symmetric
 * band, the tilted one, whose halves differ in length, and the upper half's.
 */
BOOST_AUTO_TEST_CASE( aCornerAtTheMidplaneIsFittedOnItsHalves )
{
	double const height = 0.05, width = 0.1;
	struct Posed
	{
		CircleBand band;
		Parity parity;
	};
	for ( Posed const &posed : { Posed{ CircleBand(), Parity::Free }, Posed{ tilted(), Parity::Free },
	                             Posed{ CircleBand(), Parity::Even } } )
	{
		CircleBand const &band = posed.band;
		meq::InverseBandSolution const solution = solve( band, 0, 0, posed.parity );
		auto const size = [ & ]( double r, double z )
		{ return std::hypot( r - band.centre, z )/r*( 1.0 + height*std::exp( -std::abs( z )/width ) ); };
		meq::BandFamilyOptions options;
		options.nodes = 33;
		options.fieldDegree = 48;
		meq::BandFamilyField const circle = circleField( band, 0.0 );
		meq::BandFamilyFieldGradient const slopes = circleGradient( band );
		options.field = [ & ]( std::vector<double> const &radius, std::vector<double> const &z, std::vector<double> &bR,
		                       std::vector<double> &bZ )
		{
			circle( radius, z, bR, bZ );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const factor = 1.0 + height*std::exp( -std::abs( z[ m ] )/width );
				bR[ m ] *= factor;
				bZ[ m ] *= factor;
			}
		};
		options.gradient = [ & ]( std::vector<double> const &radius, std::vector<double> const &z, std::vector<double> &bRR,
		                          std::vector<double> &bRZ, std::vector<double> &bZR, std::vector<double> &bZZ )
		{
			std::vector<double> bR, bZ;
			circle( radius, z, bR, bZ );
			slopes( radius, z, bRR, bRZ, bZR, bZZ );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const bump = height*std::exp( -std::abs( z[ m ] )/width );
				double const slope = -( z[ m ] < 0.0 ? -1.0 : 1.0 )*bump/width;
				bRR[ m ] *= 1.0 + bump;
				bZR[ m ] *= 1.0 + bump;
				bRZ[ m ] = bRZ[ m ]*( 1.0 + bump ) + bR[ m ]*slope;
				bZZ[ m ] = bZZ[ m ]*( 1.0 + bump ) + bZ[ m ]*slope;
			}
		};
		std::vector<double> const labels = { 0.2, 0.5, 0.8 };
		double const step = 1.0e-4;
		auto const served = [ & ]( double shift )
		{
			options.labels = labels;
			for ( double &label : options.labels )
				label += shift;
			return meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ), options );
		};
		auto const miss = [ & ]( meq::MirrorGeometry const &family )
		{
			double worst = 0.0;
			for ( meq::MirrorFieldLine const &line : family.lines )
				for ( std::size_t j = 0; j < line.field.size(); ++j )
					worst = std::max( worst, std::abs( line.field[ j ]/size( line.radius[ j ], line.z[ j ] ) - 1.0 ) );
			return worst;
		};
		double const across = miss( served( 0.0 ) );
		options.midplaneCorner = true;
		meq::MirrorGeometry const family = served( 0.0 ), above = served( step ), below = served( -step );
		double const halves = miss( family );
		double derivative = 0.0, largest = 0.0;
		for ( std::size_t l = 0; l < labels.size(); ++l )
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				double const wanted = ( above.lines[ l ].field[ j ] - below.lines[ l ].field[ j ] )
				                      /( above.lines[ l ].psi - below.lines[ l ].psi );
				BOOST_TEST_REQUIRE( family.lines[ l ].fieldPrime.size() == family.s.size() );
				derivative = std::max( derivative, std::abs( family.lines[ l ].fieldPrime[ j ] - wanted ) );
				largest = std::max( largest, std::abs( wanted ) );
			}
		BOOST_TEST_MESSAGE( "a corner in B: one series misses it by " << across << ", one a half by " << halves
		                    << "; dB/dpsi against its difference " << derivative/largest );
		BOOST_TEST( across > 1.0e-4 );
		BOOST_TEST( halves < 1.0e-8 );
		BOOST_TEST( derivative < 1.0e-6*largest );
		if ( posed.parity == Parity::Even )
			for ( meq::MirrorFieldLine const &line : family.lines )
				for ( std::size_t j = 0; j < line.field.size(); ++j )
					BOOST_TEST( line.field[ j ] == line.field[ line.field.size() - 1 - j ] );
	}
}

/*
 * OFF A BAND SOLVED ON ITS UPPER HALF EVERY SLOT OF A LINE IS ITS OWN IMAGE
 * ABOUT Z = 0 TO THE BIT, its midplane node at Z = 0 and its halves of one
 * length, on data whose ends are not each other's image; and the slots are the
 * closed form's on the symmetric circle.
 */
BOOST_AUTO_TEST_CASE( aSymmetricBandsLinesAreTheirOwnImages )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0, Parity::Even );
		meq::BandFamilyOptions options = tangentFamilyOptions( band, 0.0 );
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                          endsOf( band ), options );
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			std::size_t const last = line.radius.size() - 1;
			BOOST_TEST( line.z[ last/2 ] == 0.0 );
			BOOST_TEST( line.radius[ last/2 ] == line.rMidplane );
			BOOST_TEST( line.lengthLower == line.lengthUpper );
			BOOST_TEST( line.lengthLowerPrime == line.lengthUpperPrime );
			BOOST_TEST( line.bThroatLower == line.bThroatUpper );
			BOOST_TEST_REQUIRE( line.fieldPrime.size() == last + 1 );
			for ( std::size_t j = 0; j <= last; ++j )
			{
				BOOST_TEST( line.radius[ j ] == line.radius[ last - j ] );
				BOOST_TEST( line.z[ j ] == -line.z[ last - j ] );
				BOOST_TEST( line.field[ j ] == line.field[ last - j ] );
				BOOST_TEST( line.dRdV[ j ] == line.dRdV[ last - j ] );
				BOOST_TEST( line.radiusPrime[ j ] == line.radiusPrime[ last - j ] );
				BOOST_TEST( line.zPrime[ j ] == -line.zPrime[ last - j ] );
				BOOST_TEST( line.fieldPrime[ j ] == line.fieldPrime[ last - j ] );
			}
		}
	}
	CircleBand const band;
	meq::BandFamilyOptions const options = tangentFamilyOptions( band, 0.0 );
	std::vector<std::vector<double>> slots[ 2 ];
	for ( Parity parity : { Parity::Free, Parity::Even } )
		slots[ parity == Parity::Even ? 1 : 0 ] = kinds( slotsOf( meq::inverseBandFamily(
			posed( band.problem(), parity ), solve( band, 0, 0, parity ), innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ), options ) ) );
	for ( std::size_t k = 0; k < slots[ 0 ].size(); ++k )
	{
		double apart = 0.0, size = 0.0;
		for ( std::size_t m = 0; m < slots[ 0 ][ k ].size(); ++m )
		{
			apart = std::max( apart, std::abs( slots[ 0 ][ k ][ m ] - slots[ 1 ][ k ][ m ] ) );
			size = std::max( size, std::abs( slots[ 0 ][ k ][ m ] ) );
		}
		BOOST_TEST_MESSAGE( kindName[ k ] << ": the upper half's " << apart/size << " from the whole band's" );
		BOOST_TEST( apart <= meq::defaultAccuracyTarget*size );
	}
}

/// A second well the fit holds, however shallow, sets MirrorNotOneWell: at
/// k = 40, e = 2e-3 the wells beside the midplane are, on the inner line, too
/// shallow for the other bits, which read a ratio past delta.
BOOST_AUTO_TEST_CASE( aSecondWellHoweverShallowSetsItsBit )
{
	meq::MirrorGeometry const family = rippledFamily( CircleBand(), 2.0e-3, 40.0, 0.0, false );
	BOOST_TEST( family.lines.front().status == meq::MirrorNotOneWell );
	for ( meq::MirrorFieldLine const &line : family.lines )
	{
		BOOST_TEST( minimaOf( line.field ) > 1, "the case does not pose a second well at psi_N = " << line.normalisedFlux );
		BOOST_TEST( ( line.status & meq::MirrorNotOneWell ) != 0, "psi_N = " << line.normalisedFlux << " reads status "
		                                                                     << line.status );
	}
}

/// R's shape is asked for with B's: a second bulge of the line, however
/// shallow, sets MirrorNotOneWell where B has one well. The potential along a
/// line is a function of R there (every species isotropic), so a second bulge
/// is a second well of q phi - m Omega^2 R^2/2. The band's R is dented at the
/// midplane by dent ( 1 - sigma^2 )^8, which its 17 nodes a half hold exactly,
/// and B is a field of z alone, which no dent reaches.
BOOST_AUTO_TEST_CASE( aSecondBulgeOfTheLineSetsItsBit )
{
	CircleBand const band;
	for ( double dent : { 0.0, 0.03 } )
	{
		meq::InverseBandSolution solution = solve( band, 13, 17 );
		std::size_t const ns = solution.sigmaAxis.size();
		for ( std::size_t m = 0; m < solution.radius.size(); ++m )
		{
			double const sigma = solution.sigmaAxis.nodes[ m % ns ];
			solution.radius[ m ] -= dent*std::pow( 1.0 - sigma*sigma, 8 );
		}
		meq::BandFamilyOptions options;
		options.lines = 5;
		options.nodes = 65;
		options.field = []( std::vector<double> const &, std::vector<double> const &z, std::vector<double> &bR,
		                    std::vector<double> &bZ )
		{
			bR.assign( z.size(), 0.0 );
			bZ.resize( z.size() );
			for ( std::size_t m = 0; m < z.size(); ++m )
				bZ[ m ] = 1.0 + z[ m ]*z[ m ];
		};
		for ( meq::MirrorFieldLine const &line :
		      meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ), options ).lines )
		{
			std::vector<double> inward;
			for ( double r : line.radius )
				inward.push_back( -r );
			double const depth = 1.0 - line.rMidplane/line.rMax;
			BOOST_TEST_MESSAGE( "dent " << dent << ", psi_N = " << line.normalisedFlux << ": " << minimaOf( inward )
			                            << " bulges, the midplane " << depth << " of R under them, status " << line.status );
			BOOST_TEST( minimaOf( line.field ) == 1 );
			BOOST_TEST( minimaOf( inward ) == ( dent > 0.0 ? 2 : 1 ) );
			BOOST_TEST( line.status == ( dent > 0.0 ? meq::MirrorNotOneWell : 0 ),
			            "psi_N = " << line.normalisedFlux << " reads status " << line.status );
		}
	}
}

namespace
{
	/// One line's derivatives across lines (MirrorFieldLine), each per unit
	/// psi: V''s, each half's length's, and R, Z and B's at each s node.
	struct AcrossLines
	{
		double vPrime = 0.0, lower = 0.0, upper = 0.0;
		std::vector<double> radius, z, field;
	};

	/// The family's own, per unit psi.
	AcrossLines servedAcross( meq::MirrorFieldLine const &line )
	{
		AcrossLines out;
		out.vPrime = line.vPrimePrime;
		out.lower = line.lengthLowerPrime;
		out.upper = line.lengthUpperPrime;
		out.radius = line.radiusPrime;
		out.z = line.zPrime;
		out.field = line.fieldPrime;
		return out;
	}

	/// The values the derivatives are of, a line's at psi: from the closed
	/// form, or from a family read at that one label.
	struct LineValues
	{
		double vPrime = 0.0, lower = 0.0, upper = 0.0;
		std::vector<double> radius, z, field;
	};

	/// Richardson's extrapolation of central differences at h/2 and h, and
	/// its spread from the same at h and 2h, quantity by quantity in
	/// LineValues' order; with the largest value the rungs read.
	struct Differenced
	{
		std::vector<double> value, spread, size;
	};

	std::vector<double> flat( LineValues const &v )
	{
		std::vector<double> out{ v.vPrime, v.lower, v.upper };
		for ( std::vector<double> const *a : { &v.radius, &v.z, &v.field } )
			out.insert( out.end(), a->begin(), a->end() );
		return out;
	}

	std::vector<double> flat( AcrossLines const &v )
	{
		std::vector<double> out{ v.vPrime, v.lower, v.upper };
		for ( std::vector<double> const *a : { &v.radius, &v.z, &v.field } )
			out.insert( out.end(), a->begin(), a->end() );
		return out;
	}

	Differenced differenced( std::function<LineValues( double )> const &at, double psi, double h )
	{
		std::vector<double> const p2 = flat( at( psi + 2.0*h ) ), m2 = flat( at( psi - 2.0*h ) ),
		                           p1 = flat( at( psi + h ) ), m1 = flat( at( psi - h ) ),
		                           p0 = flat( at( psi + 0.5*h ) ), m0 = flat( at( psi - 0.5*h ) );
		Differenced out;
		for ( std::size_t k = 0; k < p1.size(); ++k )
		{
			double const half = ( p0[ k ] - m0[ k ] )/h, one = ( p1[ k ] - m1[ k ] )/( 2.0*h ),
			             two = ( p2[ k ] - m2[ k ] )/( 4.0*h );
			double const fine = ( 4.0*half - one )/3.0, coarse = ( 4.0*one - two )/3.0;
			out.value.push_back( fine );
			out.spread.push_back( std::abs( fine - coarse ) );
			out.size.push_back( std::max( { std::abs( p0[ k ] ), std::abs( m0[ k ] ), std::abs( p1[ k ] ),
			                                 std::abs( m1[ k ] ), std::abs( p2[ k ] ), std::abs( m2[ k ] ) } ) );
		}
		return out;
	}

	LineValues closedForm( CircleBand const &band, double psi, std::vector<double> const &s )
	{
		double const r = std::sqrt( 2.0*psi );
		Exact const e = exactLine( band, r );
		LineValues out;
		out.vPrime = e.vPrime;
		out.lower = e.lengthLower;
		out.upper = e.lengthUpper;
		for ( double const at : s )
		{
			double radius = 0.0, z = 0.0;
			exactAt( band, r, at, radius, z );
			out.radius.push_back( radius );
			out.z.push_back( z );
			out.field.push_back( r/radius );
		}
		return out;
	}

	/// The largest miss of @a mine from @a theirs, each kind against its
	/// largest value: V'', the lengths', and R, Z and B's at the nodes.
	struct KindMiss
	{
		double miss[ 5 ] = {};
		double bound[ 5 ] = {};
	};
	char const *const acrossName[ 5 ] = { "dV'/dpsi", "dL_half/dpsi", "dR_j/dpsi", "dZ_j/dpsi", "dB_j/dpsi" };

	std::size_t kindOf( std::size_t k, std::size_t nodes )
	{
		return k == 0 ? 0 : k < 3 ? 1 : 2 + ( k - 3 )/nodes;
	}
}

/*
 * THE LINE'S DERIVATIVES ACROSS LINES ARE THE CLOSED FORM'S: dV'/dpsi,
 * dL_lower/dpsi and dL_upper/dpsi, and R_j, Z_j and B_j's at fixed s -- the
 * x-derivatives MaNTA's mirror case reads, each per unit psi -- against
 * Richardson's extrapolation of the closed form's central differences, at
 * a step whose truncation and rounding are far below the bound: off the map
 * (no field: B = | X_sigma |/( R | D | ) and its derivative the map's), and
 * from the closed form's own field and its gradient (B and its gradient the
 * field's, the nodes' motion the map's), on the symmetric ends and the
 * tilted ones whose midplane is off sigma = 0. Each kind against its largest
 * value, to the accuracy target asked of every final quantity: the band's
 * counts hold X to a hundredth of it once differentiated
 * (everySlotIsTheClosedForm), and the map's B reads X_psi-psi, which amplifies
 * the band's truncation further (MEASUREMENTS.md M-605).
 */
BOOST_AUTO_TEST_CASE( theLinesDerivativesAcrossLinesAreTheClosedForm )
{
	double const bound = meq::bandAccuracyTarget;
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0 );
		for ( bool field : { false, true } )
		{
			meq::BandFamilyOptions options;
			double const shift = ( 0.5*0.45*0.45 - innerLabel )/( outerLabel - innerLabel );
			options.labels = { 0.1 + shift, 0.35 + shift, 0.6 + shift, 0.8 + shift };
			options.nodes = 17;
			if ( field )
			{
				options.field = circleField( band, 0.0 );
				options.gradient = circleGradient( band );
			}
			meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
			                                                          0.0, endsOf( band ), options );
			std::size_t const nodes = family.s.size();
			KindMiss worst;
			double scale[ 5 ] = {};
			std::vector<std::vector<double>> mine, theirs;
			for ( meq::MirrorFieldLine const &line : family.lines )
			{
				BOOST_TEST_REQUIRE( line.radiusPrime.size() == nodes );
				BOOST_TEST_REQUIRE( line.zPrime.size() == nodes );
				BOOST_TEST_REQUIRE( line.fieldPrime.size() == nodes );
				Differenced const d = differenced(
					[ & ]( double psi ) { return closedForm( band, psi, family.s ); }, line.psi, 1.0e-4 );
				mine.push_back( flat( servedAcross( line ) ) );
				theirs.push_back( d.value );
				for ( std::size_t k = 0; k < d.value.size(); ++k )
					scale[ kindOf( k, nodes ) ] = std::max( scale[ kindOf( k, nodes ) ], std::abs( d.value[ k ] ) );
			}
			for ( std::size_t l = 0; l < mine.size(); ++l )
				for ( std::size_t k = 0; k < mine[ l ].size(); ++k )
				{
					std::size_t const kind = kindOf( k, nodes );
					worst.miss[ kind ] = std::max( worst.miss[ kind ], std::abs( mine[ l ][ k ] - theirs[ l ][ k ] )
					                                                   /scale[ kind ] );
				}
			for ( std::size_t kind = 0; kind < 5; ++kind )
			{
				BOOST_TEST_MESSAGE( ( field ? "from the field, " : "off the map, " ) << acrossName[ kind ]
				                    << " against the closed form, relative " << worst.miss[ kind ] );
				BOOST_TEST( worst.miss[ kind ] <= bound, ( field ? "from the field: " : "off the map: " )
				            << acrossName[ kind ] << " misses the closed form by " << worst.miss[ kind ] );
			}
		}
	}
}

/*
 * dV'/dpsi ON THE TWO LABEL LINES, AT COUNTS TOO FEW FOR THE POLYNOMIAL'S SECOND
 * DERIVATIVE: against the closed form, isotropic and under a law with a 1 -
 * Delta of psi, R, z and B. The equation holds at the band's interior nodes and
 * the label lines carry the flux and the arc length alone, so there X_psi-psi is
 * whatever the interior's polynomial leaves; read from the equation instead,
 * dV'/dpsi carries first psi-derivatives, as V' does. So its miss at a label is
 * held to ten times dV'/dpsi's own at mid-band and V''s, whichever is the
 * larger (MEASUREMENTS.md M-826).
 */
BOOST_AUTO_TEST_CASE( theLabelLinesCurvatureIsTheEquations )
{
	meq::test::CircleLaw const law;
	for ( bool const lawful : { false, true } )
		for ( CircleBand const band : { CircleBand(), tilted() } )
		{
			meq::InverseBandProblem const problem = lawful ? law.on( band ) : band.problem();
			meq::InverseBandOptions counts;
			counts.psiNodes = 7;
			counts.sigmaNodes = 17;
			counts.sigmaDomains = 2;
			meq::InverseBandSolution const solution = meq::solveInverseBand( problem, counts, rays() );
			meq::BandFamilyOptions options;
			options.labels = { bandEdge, 0.5, 1.0 - bandEdge };
			options.nodes = 17;
			meq::MirrorGeometry const family = meq::inverseBandFamily( problem, solution, innerLabel, outerLabel, bandEdge,
			                                                          0.4, 0.0, endsOf( band ), options );
			std::vector<double> curvature, slope;
			for ( meq::MirrorFieldLine const &line : family.lines )
			{
				double const exact = differenced( [ & ]( double psi ) { return closedForm( band, psi, family.s ); }, line.psi,
				                                  1.0e-4 ).value.front();
				double const vPrime = exactLine( band, std::sqrt( 2.0*line.psi ) ).vPrime;
				curvature.push_back( std::abs( line.vPrimePrime - exact )/std::abs( exact ) );
				slope.push_back( std::abs( line.vPrime - vPrime )/std::abs( vPrime ) );
			}
			double const allowed = 10.0*std::max( { curvature[ 1 ], slope[ 0 ], slope[ 1 ], slope[ 2 ] } );
			BOOST_TEST_MESSAGE( ( lawful ? "a law, " : "isotropic, " ) << "dV'/dpsi's miss at the labels and mid-band "
			                    << curvature[ 0 ] << ", " << curvature[ 2 ] << ", " << curvature[ 1 ] << "; V''s " << slope[ 0 ]
			                    << ", " << slope[ 2 ] << ", " << slope[ 1 ] );
			BOOST_TEST( std::max( curvature[ 0 ], curvature[ 2 ] ) <= allowed );
		}
}

/*
 * THEY ARE THE DERIVATIVES OF THE VALUES SERVED: each against Richardson's
 * extrapolation of the family's own values, read at shifted labels, at the
 * same s. All but dV'/dpsi are the band's polynomial in psi read exactly --
 * each half's length, and R and Z at fixed s, with B's through them from the
 * field's gradient or off the map -- so each is held to the ladder's spread
 * and its rounding. dV'/dpsi is the equation's (theLabelLinesCurvatureIsThe-
 * Equations), apart from V''s polynomial's slope by the two's truncation: it is
 * held to be nearer the closed form's than that slope is.
 */
BOOST_AUTO_TEST_CASE( theLinesDerivativesAreTheServedValuesDifferenced )
{
	double const eps = std::numeric_limits<double>::epsilon();
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 0, 0 );
		for ( bool field : { false, true } )
		{
			meq::BandFamilyOptions options;
			options.nodes = 17;
			if ( field )
			{
				options.field = circleField( band, 0.0 );
				options.gradient = circleGradient( band );
			}
			auto readAt = [ & ]( std::vector<double> const &labels )
			{
				meq::BandFamilyOptions o = options;
				o.labels = labels;
				return meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ), o );
			};
			double const shift = ( 0.5*0.45*0.45 - innerLabel )/( outerLabel - innerLabel );
			std::vector<double> const labels{ 0.1 + shift, 0.35 + shift, 0.6 + shift, 0.8 + shift };
			meq::MirrorGeometry const family = readAt( labels );
			std::size_t const nodes = family.s.size();
			double const span = outerLabel - innerLabel;
			double worst[ 5 ] = {}, allowed[ 5 ] = {}, served = 0.0, differentiated = 0.0;
			bool over = false;
			for ( std::size_t l = 0; l < labels.size(); ++l )
			{
				meq::MirrorFieldLine const &line = family.lines[ l ];
				auto at = [ & ]( double psi )
				{
					meq::MirrorFieldLine const one = readAt( { ( psi - innerLabel )/span } ).lines.front();
					LineValues v;
					v.vPrime = one.vPrime;
					v.lower = one.lengthLower;
					v.upper = one.lengthUpper;
					v.radius = one.radius;
					v.z = one.z;
					v.field = one.field;
					return v;
				};
				Differenced const d = differenced( at, line.psi, 1.0e-4*span );
				std::vector<double> const mine = flat( servedAcross( line ) );
				double scale[ 5 ] = {}, size[ 5 ] = {};
				for ( std::size_t k = 0; k < mine.size(); ++k )
				{
					scale[ kindOf( k, nodes ) ] = std::max( scale[ kindOf( k, nodes ) ], std::abs( mine[ k ] ) );
					size[ kindOf( k, nodes ) ] = std::max( size[ kindOf( k, nodes ) ], d.size[ k ] );
				}
				double const exact = differenced( [ & ]( double psi ) { return closedForm( band, psi, family.s ); }, line.psi,
				                                  1.0e-4 ).value.front();
				served = std::max( served, std::abs( mine.front() - exact ) );
				differentiated = std::max( differentiated, std::abs( d.value.front() - exact ) );
				for ( std::size_t k = 1; k < mine.size(); ++k )
				{
					std::size_t const kind = kindOf( k, nodes );
					// The ladder's spread, and the finer rungs' rounding over the
					// step, the kind's values' rounding (the four values'
					// coefficients sum to 3/h at h/2).
					double const limit = d.spread[ k ] + 16.0*eps*size[ kind ]*3.0/( 1.0e-4*span );
					double const miss = std::abs( mine[ k ] - d.value[ k ] );
					worst[ kind ] = std::max( worst[ kind ], miss/scale[ kind ] );
					allowed[ kind ] = std::max( allowed[ kind ], limit/scale[ kind ] );
					if ( miss > limit )
					{
						over = true;
						BOOST_TEST_MESSAGE( "line " << l << ", entry " << k << ": " << acrossName[ kind ] << " " << mine[ k ]
						                    << " against " << d.value[ k ] << ", bound " << limit );
					}
				}
			}
			BOOST_TEST_MESSAGE( "dV'/dpsi against the closed form " << served << ", V' differenced " << differentiated );
			BOOST_TEST( served <= differentiated );
			for ( std::size_t kind = 1; kind < 5; ++kind )
				BOOST_TEST_MESSAGE( ( field ? "from the field, " : "off the map, " ) << acrossName[ kind ]
				                    << " against the family differenced, relative " << worst[ kind ] << " (bound "
				                    << allowed[ kind ] << ")" );
			BOOST_TEST( !over, ( field ? "from the field" : "off the map" )
			            << ": a derivative across lines is not its family's values differenced" );
		}
	}
}

/*
 * A LINE ON AN ELEMENT INTERFACE IN PSI READS THE RIGHT ELEMENT
 * (BandPsiBasis::Elements): the elements share X there and each has its own
 * X_psi, and the left element's last line, which carries the interface's rows
 * and no equation, has the poorer derivatives (printInterfaceReading). On the
 * circle at 5 nodes an element, where the two sides differ, what is linear in
 * X_psi -- dR_mid/dpsi, and dR/dpsi and dz/dpsi at the line's nodes -- on the
 * interface against the line 1e-9 of the band inside the right element, and
 * on a line 1e-15 of the band below the interface, where round-off would put
 * it, the same: the step's own change, 1e-9 of the band times the second
 * derivative, and round-off.
 */
BOOST_AUTO_TEST_CASE( aLineOnAnElementInterfaceReadsTheRightElement )
{
	CircleBand const band;
	meq::InverseBandOptions options;
	options.psiBasis = meq::BandPsiBasis::Elements;
	options.psiNodes = 5;
	options.psiElements = 3;
	options.sigmaNodes = 17;
	meq::InverseBandSolution const s = meq::solveInverseBand( band.problem(), options, rays() );
	BOOST_TEST_REQUIRE( s.psiAxis.interfaces.size() == 2u );
	double const width = s.psiAxis.nodes.back() - s.psiAxis.nodes.front();
	double const span = outerLabel - innerLabel;
	double const on = s.psiAxis.nodes[ s.psiAxis.interfaces[ 0 ] ];
	double const step = 1.0e-9*width;
	meq::BandFamilyOptions family;
	family.labels = { ( on - step - innerLabel )/span, ( on - 1.0e-15*width - innerLabel )/span, ( on - innerLabel )/span,
	                  ( on + step - innerLabel )/span };
	meq::MirrorGeometry const lines = meq::inverseBandFamily( band.problem(), s, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
	                                                         endsOf( band ), family );
	BOOST_TEST_REQUIRE( lines.lines.size() == 4u );
	double const eps = std::numeric_limits<double>::epsilon();
	auto rightSide = [ & ]( std::vector<double> const &below, std::vector<double> const &hair,
	                        std::vector<double> const &at, std::vector<double> const &above, char const *what )
	{
		BOOST_TEST_REQUIRE( below.size() == at.size() );
		BOOST_TEST_REQUIRE( above.size() == at.size() );
		double scale = 0.0, apart = 0.0, miss = 0.0, hairMiss = 0.0;
		for ( std::size_t k = 0; k < at.size(); ++k )
		{
			scale = std::max( scale, std::abs( at[ k ] ) );
			apart = std::max( apart, std::abs( above[ k ] - below[ k ] ) );
			miss = std::max( miss, std::abs( at[ k ] - above[ k ] ) );
			hairMiss = std::max( hairMiss, std::abs( hair[ k ] - at[ k ] ) );
		}
		BOOST_TEST_MESSAGE( what << ": the sides " << apart/scale << " apart, the interface " << miss/scale
		                         << " from the right's, the line below it by round-off " << hairMiss/scale );
		// The sides differ by more than the step moves them: the case tests
		// something.
		BOOST_TEST_REQUIRE( apart > 1.0e-6*scale, what );
		BOOST_TEST( miss <= 1.0e-6*scale + 1.0e3*eps*scale, what );
		BOOST_TEST( hairMiss <= 1.0e3*eps*scale, what );
	};
	meq::MirrorFieldLine const &below = lines.lines[ 0 ], &hair = lines.lines[ 1 ], &at = lines.lines[ 2 ],
	                           &above = lines.lines[ 3 ];
	rightSide( { below.rMidplanePrime }, { hair.rMidplanePrime }, { at.rMidplanePrime }, { above.rMidplanePrime },
	           "dR_mid/dpsi" );
	rightSide( below.radiusPrime, hair.radiusPrime, at.radiusPrime, above.radiusPrime, "dR/dpsi" );
	rightSide( below.zPrime, hair.zPrime, at.zPrime, above.zPrime, "dz/dpsi" );
}

/*
 * R_mid AND dR_mid/dpsi ARE THE MIDPLANE NODE'S (MEASUREMENTS.md M-611): the
 * node at s = 0 sits at sigma_0, so R_mid is its R_j and dR_mid/dpsi its
 * radiusPrime, both off the band's map, to the bit, from a field or off the
 * map; and their tangents are each other's to round-off, the matrix's sums
 * against the nodes' own.
 */
BOOST_AUTO_TEST_CASE( theMidplaneIsTheMidplaneNode )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandProblem const problem = band.problem();
		meq::InverseBandSolution const s = solve( band, 0, 0 );
		for ( bool field : { true, false } )
		{
			meq::BandFamilyOptions options = tangentFamilyOptions( band, 0.0 );
			if ( !field )
			{
				options.field = nullptr;
				options.gradient = nullptr;
			}
			meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), s, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
			                                                          endsOf( band ), options );
			std::size_t const mid = ( family.s.size() - 1 )/2;
			BOOST_TEST_REQUIRE( family.s[ mid ] == 0.0 );
			for ( meq::MirrorFieldLine const &line : family.lines )
			{
				BOOST_TEST( line.rMidplane == line.radius[ mid ] );
				BOOST_TEST( line.rMidplanePrime == line.radiusPrime[ mid ] );
			}
		}
		meq::BandFamilyOptions const options = tangentFamilyOptions( band, 0.0 );
		meq::MirrorGeometry const family = meq::inverseBandFamily( band.problem(), s, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
		                                                          endsOf( band ), options );
		std::size_t const mid = ( family.s.size() - 1 )/2;
		meq::InverseBandFamilyTangent const tangent( problem, s, family, endsOf( band ), options,
		                                             circleGradient( band ) );
		std::vector<double> dBR, dBZ;
		for ( std::size_t p = 0; p < tangent.readRadius().size(); ++p )
		{
			dBR.push_back( directionBR( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
			dBZ.push_back( directionBZ( tangent.readRadius()[ p ], tangent.readZ()[ p ] ) );
		}
		std::vector<meq::BandLineSlots> const slots = tangent.apply( dataDirection( s ), dBR, dBZ );
		double worstR = 0.0, worstPrime = 0.0, scaleR = 0.0, scalePrime = 0.0;
		for ( meq::BandLineSlots const &line : slots )
		{
			worstR = std::max( worstR, std::abs( line.rMidplane - line.radius[ mid ] ) );
			worstPrime = std::max( worstPrime, std::abs( line.rMidplanePrime - line.radiusPrime[ mid ] ) );
			scaleR = std::max( scaleR, std::abs( line.rMidplane ) );
			scalePrime = std::max( scalePrime, std::abs( line.rMidplanePrime ) );
		}
		BOOST_TEST_MESSAGE( "the tangents of R_mid and dR_mid/dpsi against the midplane node's: " << worstR/scaleR
		                    << ", " << worstPrime/scalePrime );
		// The matrix sums its columns in another order than the nodes' own
		// evaluation: round-off over the inputs' count.
		BOOST_TEST( worstR <= 1.0e3*std::numeric_limits<double>::epsilon()*scaleR );
		BOOST_TEST( worstPrime <= 1.0e3*std::numeric_limits<double>::epsilon()*scalePrime );
	}
}

/*
 * STUDY (disabled; MEASUREMENTS.md M-692): WHERE THE EDGE LINES' dV'/dpsi
 * LOSES ITS SPECTRAL RATE. The circle band at psi counts 9 to 129, sigma 33 a
 * domain on two domains, its lines at the band's edges and its middle,
 * dV'/dpsi against the closed form (V' differenced at 1e-3 in psi, fourth
 * order), driven four ways, one change each from the first:
 *   exact     the circle's own flux and source;
 *   kinked    the flux plus delta ( |sin( pi R/h )| + |sin( pi Z/h )| ),
 *             h = 0.05: a gradient jump of 2 pi delta/h across every grid
 *             line, psi~'s face kinks, one of them on the midplane;
 *   smooth    the source plus c p'( u ), p = sin( 3 u ), u the label
 *             psi_N: a source that moves with psi, smooth;
 *   table K   the same p' read off p's Hermite cubic on K knots in u, with
 *             p's exact slopes, as a profile table is: F_psi jumps at
 *             every knot. K = 1024 is the shipped tables' count.
 * The last three are not the closed form's problem; each is read against
 * its own next count, and the tables against the smooth arm's finest.
 * MEQ_STUDY_MAX_PSI caps the counts (129 by default); MEQ_STUDY_ARMS keeps
 * the arms whose first word it names; MEQ_STUDY_DUMP names a directory for
 * each solve's nodes. MEQ_STUDY_ELEMENTS = n solves on elements in psi
 * (INVERSE-EQUILIBRIUM-PLAN.md, *Elements in psi*), n nodes an element, the
 * elements 1, 2, 4, ... equal ones while their nodes, ( n - 1 )E + 1, are
 * within the cap; each line prints its solve's seconds. MEQ_STUDY_KINKS = K
 * puts an element edge on each knot of the table arms of K knots or fewer
 * (the problem's psiKinks), so their elements are at least the knots, and
 * the elements' count that doubles is the equal ones beside them. The band's LU is LAPACK's, threaded, where meq_core has
 * it (MEQ_TEST_HAVE_LAPACK_LU: InverseBandField.cpp needs MFEM); in CI's
 * MFEM-free half it is the default, serial, and psi 129 alone takes more
 * than fifteen minutes.
 */
/*
 * STUDY (disabled): dV'/dpsi AND dR_mid/dpsi ON A LINE AT AN ELEMENT
 * INTERFACE IN PSI against the closed form, on the circle, n nodes an element
 * and E equal elements, the line at the first interface; MEQ_PROBE_ACROSS
 * (left, right; unset, the mean) chooses the side read there. Beside it the
 * same at the middle of the first element. (M-694: the left side 10 to 300
 * times the right's, which is the middle's.)
 */
BOOST_AUTO_TEST_CASE( printInterfaceReading, *boost::unit_test::disabled() )
{
	CircleBand const band;
	double const span = outerLabel - innerLabel;
	auto vPrimeAt = [ & ]( double psi ) { return exactLine( band, std::sqrt( 2.0*psi ) ).vPrime; };
	auto exactSlope = [ & ]( double psi )
	{
		double const d = 1.0e-3;
		return ( 8.0*( vPrimeAt( psi + d ) - vPrimeAt( psi - d ) ) - ( vPrimeAt( psi + 2.0*d ) - vPrimeAt( psi - 2.0*d ) ) )
		       /( 12.0*d );
	};
	for ( std::size_t nodes : { 5u, 9u, 17u } )
		for ( std::size_t elements : { 2u, 4u, 8u } )
		{
			meq::InverseBandOptions options;
			options.psiBasis = meq::BandPsiBasis::Elements;
			options.psiNodes = nodes;
			options.psiElements = elements;
			options.sigmaNodes = 33;
			options.sigmaDomains = 2;
			meq::InverseBandSolution const s = meq::solveInverseBand( band.problem(), options, rays() );
			double const on = s.psiAxis.nodes[ s.psiAxis.interfaces[ 0 ] ];
			double const mid = 0.5*( s.psiAxis.nodes.front() + on );
			meq::BandFamilyOptions family;
			family.labels = { ( mid - innerLabel )/span, ( on - innerLabel )/span };
			meq::MirrorGeometry const lines = meq::inverseBandFamily( band.problem(), s, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
			                                                         endsOf( band ), family );
			double const exactOn = exactSlope( on ), exactMid = exactSlope( mid );
			std::printf( "n %2zu E %zu: dV'/dpsi on the interface %+.3e, mid-element %+.3e (relative)\n", nodes, elements,
			             ( lines.lines[ 1 ].vPrimePrime - exactOn )/std::abs( exactOn ),
			             ( lines.lines[ 0 ].vPrimePrime - exactMid )/std::abs( exactMid ) );
		}
}

BOOST_AUTO_TEST_CASE( printEdgeDerivativeConvergence, *boost::unit_test::disabled() )
{
	CircleBand const band;
	double const psiA = band.psiOf( band.innerRadius ), psiB = band.psiOf( band.outerRadius );
	std::vector<double> const labels = { bandEdge, 0.5, 1.0 - bandEdge };
	auto vPrimeAt = [ & ]( double psi ) { return exactLine( band, std::sqrt( 2.0*psi ) ).vPrime; };
	auto exactSlope = [ & ]( double psi )
	{
		double const d = 1.0e-3;
		return ( 8.0*( vPrimeAt( psi + d ) - vPrimeAt( psi - d ) ) - ( vPrimeAt( psi + 2.0*d ) - vPrimeAt( psi - 2.0*d ) ) )
		       /( 12.0*d );
	};
	std::vector<double> exact;
	for ( double label : labels )
		exact.push_back( exactSlope( innerLabel + label*( outerLabel - innerLabel ) ) );
	std::size_t maxPsi = 129;
	if ( char const *cap = std::getenv( "MEQ_STUDY_MAX_PSI" ) )
		maxPsi = static_cast<std::size_t>( std::atoi( cap ) );

	struct Arm
	{
		char const *name;
		double delta;   // the flux's kinks
		double c;       // the source's p'
		int knots;      // 0: p' exact; otherwise p's Hermite cubic on these knots
	};
	double const c = 0.1;
	std::vector<Arm> arms = { Arm{ "exact", 0.0, 0.0, 0 }, Arm{ "kinked 1e-9", 1.0e-9, 0.0, 0 },
	                          Arm{ "kinked 1e-7", 1.0e-7, 0.0, 0 }, Arm{ "smooth", 0.0, c, 0 },
	                          Arm{ "table 1024", 0.0, c, 1024 }, Arm{ "table 64", 0.0, c, 64 } };
	if ( char const *only = std::getenv( "MEQ_STUDY_ARMS" ) )
	{
		std::vector<Arm> kept;
		for ( Arm const &arm : arms )
		{
			// By the arm's first word.
			std::string const name( arm.name );
			if ( std::strstr( only, name.substr( 0, name.find( ' ' ) ).c_str() ) != nullptr )
				kept.push_back( arm );
		}
		arms = kept;
	}
	char const *dumps = std::getenv( "MEQ_STUDY_DUMP" );
	std::size_t const elementNodes =
		std::getenv( "MEQ_STUDY_ELEMENTS" ) ? static_cast<std::size_t>( std::atoi( std::getenv( "MEQ_STUDY_ELEMENTS" ) ) ) : 0;
	for ( Arm const &arm : arms )
	{
		meq::InverseBandProblem problem = band.problem();
		double const h = 0.05, pi = 3.14159265358979323846;
		if ( arm.delta > 0.0 )
		{
			auto const smooth = problem.flux;
			double const delta = arm.delta;
			problem.flux = [ smooth, delta, h, pi ]( std::vector<double> const &radius, std::vector<double> const &z,
			                                         std::vector<double> &psi, std::vector<double> &dR,
			                                         std::vector<double> &dZ )
			{
				smooth( radius, z, psi, dR, dZ );
				for ( std::size_t m = 0; m < radius.size(); ++m )
				{
					double const sr = std::sin( pi*radius[ m ]/h ), sz = std::sin( pi*z[ m ]/h );
					psi[ m ] += delta*( std::abs( sr ) + std::abs( sz ) );
					dR[ m ] += delta*( sr < 0.0 ? -1.0 : 1.0 )*std::cos( pi*radius[ m ]/h )*pi/h;
					dZ[ m ] += delta*( sz < 0.0 ? -1.0 : 1.0 )*std::cos( pi*z[ m ]/h )*pi/h;
				}
			};
		}
		if ( arm.c != 0.0 )
		{
			auto const smooth = problem.source;
			auto const smoothSlope = problem.sourcePsiSlope;
			double const span = outerLabel - innerLabel, scale = arm.c;
			int const knots = arm.knots;
			if ( knots > 0 && std::getenv( "MEQ_STUDY_KINKS" ) && knots <= std::atoi( std::getenv( "MEQ_STUDY_KINKS" ) ) )
				for ( int k = 1; k < knots; ++k )
					problem.psiKinks.push_back( { innerLabel + span*k/knots, std::numeric_limits<double>::infinity() } );
			// p' and p'' at psi: exact, or off p's Hermite cubic on the knots.
			auto profile = [ span, scale, knots ]( double psi, double &value, double &slope )
			{
				double const u = ( psi - innerLabel )/span;
				if ( knots == 0 )
				{
					value = scale*3.0*std::cos( 3.0*u );
					slope = -scale*9.0*std::sin( 3.0*u )/span;
					return;
				}
				double const w = 1.0/knots;
				double const k = std::min( std::max( std::floor( u/w ), 0.0 ), knots - 1.0 );
				double const a = k*w, t = ( u - a )/w;
				double const f0 = std::sin( 3.0*a ), f1 = std::sin( 3.0*( a + w ) );
				double const d0 = 3.0*std::cos( 3.0*a )*w, d1 = 3.0*std::cos( 3.0*( a + w ) )*w;
				// The cubic's first and second derivatives in t.
				double const dt = 6.0*t*( 1.0 - t )*( f1 - f0 ) + d0*( 1.0 - 4.0*t + 3.0*t*t ) + d1*( 3.0*t*t - 2.0*t );
				double const ddt = ( 6.0 - 12.0*t )*( f1 - f0 ) + d0*( 6.0*t - 4.0 ) + d1*( 6.0*t - 2.0 );
				value = scale*dt/w;
				slope = scale*ddt/( w*w*span );
			};
			problem.source = [ smooth, profile ]( std::vector<double> const &psi, std::vector<double> const &sigma,
			                                      std::vector<double> const &radius, std::vector<double> const &z,
			                                      std::vector<double> &value, std::vector<double> &dFdR,
			                                      std::vector<double> &dFdZ )
			{
				smooth( psi, sigma, radius, z, value, dFdR, dFdZ );
				for ( std::size_t m = 0; m < psi.size(); ++m )
				{
					double v, s;
					profile( psi[ m ], v, s );
					value[ m ] += v;
				}
			};
			problem.sourcePsiSlope = [ smoothSlope, profile ]( std::vector<double> const &psi,
			                                                  std::vector<double> const &sigma,
			                                                  std::vector<double> const &radius,
			                                                  std::vector<double> const &z, std::vector<double> &dFdPsi )
			{
				smoothSlope( psi, sigma, radius, z, dFdPsi );
				for ( std::size_t m = 0; m < psi.size(); ++m )
				{
					double v, s;
					profile( psi[ m ], v, s );
					dFdPsi[ m ] += s;
				}
			};
		}
		std::vector<double> last;
		std::size_t elements = 1;
		for ( std::size_t np = elementNodes > 0 ? elementNodes : 9; np <= maxPsi;
		      np = elementNodes > 0 ? ( elementNodes - 1 )*( elements *= 2 ) + 1 : 2*np - 1 )
		{
			meq::InverseBandOptions options;
			options.psiNodes = elementNodes > 0 ? elementNodes : np;
			if ( elementNodes > 0 )
			{
				options.psiBasis = meq::BandPsiBasis::Elements;
				options.psiElements = elements;
			}
			options.sigmaNodes = 33;
			options.sigmaDomains = 2;
#ifdef MEQ_TEST_HAVE_LAPACK_LU
			options.denseSolver = meq::lapackDenseSolver;   // threaded, as the run's
#endif
			auto const solveStart = std::chrono::steady_clock::now();
			meq::InverseBandSolution const solution = meq::solveInverseBand( problem, options, rays() );
			double const solveSeconds =
				std::chrono::duration<double>( std::chrono::steady_clock::now() - solveStart ).count();
			meq::BandFamilyOptions family;
			family.labels = labels;
			meq::MirrorGeometry const lines = meq::inverseBandFamily( band.problem(), solution, innerLabel, outerLabel, bandEdge, 0.4,
			                                                         0.0, endsOf( band ), family );
			std::vector<double> now;
			std::printf( "%-12s psi %3zu (%zu elements, %.2f s):", arm.name, solution.psiAxis.size(),
			             solution.psiAxis.interfaces.size() + 1, solveSeconds );
			for ( std::size_t l = 0; l < labels.size(); ++l )
			{
				double const v = lines.lines[ l ].vPrimePrime;
				now.push_back( v );
				std::printf( "  psi_N %.2f: dV'/dpsi %.12e, against the closed form %+.2e, the last count %+.2e", labels[ l ],
				             v, ( v - exact[ l ] )/std::abs( exact[ l ] ),
				             last.empty() ? 0.0 : ( v - last[ l ] )/std::abs( exact[ l ] ) );
			}
			// The gap: every node's distance from the flux's contour of its level, over the extent.
			std::vector<double> psi, dR, dZ;
			problem.flux( solution.radius, solution.z, psi, dR, dZ );
			std::size_t const ns = solution.sigmaAxis.size();
			double gap = 0.0;
			for ( std::size_t m = 0; m < psi.size(); ++m )
				gap = std::max( gap, std::abs( psi[ m ] - solution.psiAxis.nodes[ m/ns ] )/std::hypot( dR[ m ], dZ[ m ] ) );
			std::printf( "; gap %.2e, Newton %zu\n", gap/solution.extent, solution.steps.size() );
			if ( dumps != nullptr )
			{
				std::string name = std::string( dumps ) + "/" + arm.name + "-" + std::to_string( np ) + ".txt";
				for ( char &ch : name )
					if ( ch == ' ' )
						ch = '_';
				if ( FILE *out = std::fopen( name.c_str(), "w" ) )
				{
					std::fprintf( out, "%zu %zu\n", solution.psiAxis.size(), ns );
					for ( double x : solution.psiAxis.nodes )
						std::fprintf( out, "%.17e\n", x );
					for ( double x : solution.sigmaAxis.nodes )
						std::fprintf( out, "%.17e\n", x );
					for ( std::size_t m = 0; m < solution.radius.size(); ++m )
						std::fprintf( out, "%.17e %.17e\n", solution.radius[ m ], solution.z[ m ] );
					std::fclose( out );
				}
			}
			std::fflush( stdout );
			last = now;
		}
	}
}
