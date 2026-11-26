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

#include <cmath>
#include <vector>

#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"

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

	meq::InverseBandSolution solve( CircleBand const &band, std::size_t psiNodes, std::size_t sigmaNodes )
	{
		meq::InverseBandOptions options;
		options.psiNodes = psiNodes;
		options.sigmaNodes = sigmaNodes;
		return meq::solveInverseBand( band.problem(), options, rays() );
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
		meq::MirrorGeometry const family = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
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
	meq::MirrorGeometry const geometry = meq::inverseBandFamily( loose, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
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
	meq::MirrorGeometry const family = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
	                                                          endsOf( band ), meq::BandFamilyOptions() );
	BOOST_TEST( family.lines.size() == 13u );
	BOOST_TEST( family.s.size() == 17u );
	// On the symmetric band each half's s nodes are the band's own sigma nodes.
	for ( std::size_t j = 0; j < 9; ++j )
		BOOST_TEST( std::abs( family.lines.front().radius[ j ] - solution.radius[ j ] ) <= 1.0e-13 );
	BOOST_CHECK_THROW( meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ),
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
 * (dR/dV comes from the field too: dRdVFromAGivenFieldIsTheClosedForm); and a
 * field that answers the wrong number of points is refused.
 */
BOOST_AUTO_TEST_CASE( aGivenFieldIsWhereBComesFrom )
{
	CircleBand const band;
	meq::InverseBandSolution const solution = solve( band, 13, 9 );
	auto exact = [ &band ]( double r, double z ) { return std::hypot( r - band.centre, z )/r; };
	meq::BandFamilyOptions options;
	options.lines = 5;
	options.nodes = 17;
	meq::MirrorGeometry const mapped = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4,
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
	meq::MirrorGeometry const sampled = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4,
	                                                           0.0, endsOf( band ), options );
	BOOST_TEST( calls == 5u );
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
		// The throats are extrapolated from inside the ends (endStep 1e-4 of
		// sigma, quadratic), to O( endStep^3 ).
		double const lower = exact( line.radius.front(), line.z.front() );
		double const upper = exact( line.radius.back(), line.z.back() );
		BOOST_TEST( std::abs( line.bThroatLower - lower ) <= 1.0e-10*lower );
		BOOST_TEST( std::abs( line.bThroatUpper - upper ) <= 1.0e-10*upper );
		BOOST_TEST( line.field.front() == line.bThroatLower );
		BOOST_TEST( line.field.back() == line.bThroatUpper );
		BOOST_TEST( std::abs( line.ratioLower - line.bThroatLower/line.bMidplane ) <= 1.0e-15*line.ratioLower );
		// The map's own B agrees within the band's truncation at 13 x 9,
		// measured up to 3.1e-6 of B.
		BOOST_TEST( std::abs( line.bMidplane - mapped.lines[ l ].bMidplane ) <= 1.0e-5*line.bMidplane );
	}
	BOOST_TEST( worst <= 1.0e-14 );

	options.field = []( std::vector<double> const &radius, std::vector<double> const &, std::vector<double> &bR,
	                    std::vector<double> &bZ )
	{
		bR.assign( radius.size() - 1, 0.0 );
		bZ.assign( radius.size() - 1, 1.0 );
	};
	BOOST_CHECK_THROW( meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0, endsOf( band ),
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
		meq::MirrorGeometry const family = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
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
		meq::MirrorGeometry const f = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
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
		meq::MirrorGeometry const family = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4,
		                                                          0.0, endsOf( band ), options );
		BOOST_TEST( family.lines.front().normalisedFlux == bandEdge );
		BOOST_TEST( family.lines.back().normalisedFlux == 1.0 - bandEdge );
		BOOST_TEST( family.covers( bandEdge, meq::MirrorLabel::PsiN ) );
		BOOST_TEST( family.covers( 1.0 - bandEdge, meq::MirrorLabel::PsiN ) );
		// psi_N given as itself is its own label, at the edges too.
		BOOST_TEST( meq::bandLabelToPsiN( solution, family, meq::MirrorLabel::PsiN, bandEdge, endsOf( band ) )
		            == bandEdge );
	}
	BOOST_CHECK_THROW( meq::inverseBandFamily( solution, innerLabel, outerLabel, 0.08, 0.4, 0.0, endsOf( band ),
	                                           meq::BandFamilyOptions() ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::inverseBandFamily( solution, innerLabel, outerLabel, 0.0, 0.4, 0.0, endsOf( band ),
	                                           meq::BandFamilyOptions() ),
	                   std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( aLabelOfAnyKindNamesItsLine )
{
	for ( CircleBand const band : { CircleBand(), tilted() } )
	{
		meq::InverseBandSolution const solution = solve( band, 33, 17 );
		meq::BandEnds const ends = endsOf( band );
		meq::MirrorGeometry const family = meq::inverseBandFamily( solution, innerLabel, outerLabel, bandEdge, 0.4, 0.0,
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
