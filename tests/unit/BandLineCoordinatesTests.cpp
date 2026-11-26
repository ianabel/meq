#define BOOST_TEST_MODULE MeqBandLineCoordinatesTests

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/BandLineCoordinates.hpp"
#include "meq/InverseBand.hpp"

#include "analytic/CircleBand.hpp"

/*
 * THE LINE MAP'S PRODUCTION IMPLEMENTATION AGAINST THE CIRCLE'S CLOSED FORM
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.5.2). On meq::test::CircleBand every
 * line is a circular arc, theta from theta_-( r ) to theta_+( r ), with its
 * ends tilted so that no line is up-down symmetric: the midplane is theta = 0,
 * and MaNTA's s is theta/theta_+ above it and theta/|theta_-| below. So the
 * conversion from the band's whole-line sigma to s, with sigma_0 off zero on
 * every line, is pinned by a closed form, and its slopes by the closed
 * form's. The tangent along a data direction is held to the central
 * difference of two re-solved bands.
 */

namespace
{
	using meq::test::CircleBand;

	meq::InverseBandOptions options()
	{
		meq::InverseBandOptions o;
		o.psiNodes = 17;
		o.sigmaNodes = 13;
		o.sigmaDomains = 2;
		return o;
	}

	meq::InverseBandSolution solve( meq::InverseBandProblem const &problem )
	{
		meq::BandWarmStartOptions rays;
		rays.radiusLow = 0.25;
		rays.radiusHigh = 1.5;
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options() ),
		                           meq::inverseBandSigmaAxis( options() ), rays, radius, z );
		return meq::solveInverseBand( problem, options(), radius, z );
	}

	/// The closed form's s at ( R, z ).
	double exactS( CircleBand const &band, double radius, double z )
	{
		double const u = radius - band.centre;
		double const r = std::hypot( u, z );
		double const theta = std::atan2( z, u );
		double const upper = band.endAngle( r, band.upperHeight, band.upperSlope );
		double const lower = band.endAngle( r, band.lowerHeight, band.lowerSlope );
		return theta >= 0.0 ? theta/upper : theta/( -lower );
	}

	struct Points
	{
		std::vector<double> radius, z;
	};

	/// Points well inside the band, above and below the midplane.
	Points points( CircleBand const &band )
	{
		Points out;
		for ( double r : { 0.6, 0.7, 0.82 } )
			for ( double fraction : { -0.7, -0.2, 0.15, 0.6 } )
			{
				double const upper = band.endAngle( r, band.upperHeight, band.upperSlope );
				double const lower = band.endAngle( r, band.lowerHeight, band.lowerSlope );
				double const theta = fraction >= 0.0 ? fraction*upper : -fraction*lower;
				out.radius.push_back( band.centre + r*std::cos( theta ) );
				out.z.push_back( r*std::sin( theta ) );
			}
		return out;
	}
}

BOOST_AUTO_TEST_CASE( sIsTheClosedFormsOnEachHalf )
{
	CircleBand band;
	band.upperHeight = 0.34;
	meq::InverseBandProblem const problem = band.problem();
	meq::InverseBandSolution const s = solve( problem );
	meq::BandLineCoordinates const map( problem, s );
	Points const at = points( band );
	double const target = meq::defaultAccuracyTarget;
	double worst = 0.0, worstSlope = 0.0, sigma0Off = 0.0;
	for ( std::size_t p = 0; p < at.radius.size(); ++p )
	{
		double value = 0.0, dR = 0.0, dZ = 0.0;
		map.at( at.radius[ p ], at.z[ p ], 0.0, value, dR, dZ );
		worst = std::max( worst, std::abs( value - exactS( band, at.radius[ p ], at.z[ p ] ) ) );
		// The closed form's slopes by a central difference of the closed form
		// itself, whose truncation at 1e-6 is 1e-12.
		double const h = 1.0e-6;
		double const eR = ( exactS( band, at.radius[ p ] + h, at.z[ p ] )
		                    - exactS( band, at.radius[ p ] - h, at.z[ p ] ) )/( 2.0*h );
		double const eZ = ( exactS( band, at.radius[ p ], at.z[ p ] + h )
		                    - exactS( band, at.radius[ p ], at.z[ p ] - h ) )/( 2.0*h );
		worstSlope = std::max( worstSlope, std::max( std::abs( dR - eR ), std::abs( dZ - eZ ) )
		                                     /std::max( std::abs( eR ), std::abs( eZ ) ) );
	}
	for ( double psi : { 0.2, 0.3, 0.4 } )
	{
		double sigma0 = 0.0, slope = 0.0;
		map.midplane( psi, sigma0, slope );
		sigma0Off = std::max( sigma0Off, std::abs( sigma0 ) );
	}
	BOOST_TEST_MESSAGE( "s against the closed form " << worst << ", its slopes " << worstSlope
	                                                 << " relative; sigma_0 reaches " << sigma0Off );
	BOOST_TEST( sigma0Off > 0.01, "the fixture's lines are up-down symmetric, so sigma_0 is not exercised" );
	// The band's truncation at these counts, and the slopes one derivative of
	// the collocation polynomial further: a hundred times it.
	BOOST_TEST( worst <= target );
	BOOST_TEST( worstSlope <= 100.0*target );
}

namespace
{
	/// A flux perturbation, smooth and not a function of the circle's psi.
	double perturbation( double radius, double z )
	{
		return 1.0e-2*( std::sin( 3.0*radius ) + radius*z );
	}

	meq::InverseBandProblem moved( meq::InverseBandProblem problem, double by )
	{
		auto const flux = problem.flux;
		problem.flux = [ flux, by ]( std::vector<double> const &radius, std::vector<double> const &z,
		                             std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
		{
			flux( radius, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				psi[ m ] += by*perturbation( radius[ m ], z[ m ] );
				dR[ m ] += by*1.0e-2*( 3.0*std::cos( 3.0*radius[ m ] ) + z[ m ] );
				dZ[ m ] += by*1.0e-2*radius[ m ];
			}
		};
		return problem;
	}
}

BOOST_AUTO_TEST_CASE( sMovesWithTheBandAsItsTangentSays )
{
	CircleBand band;
	band.upperHeight = 0.34;
	meq::InverseBandProblem const problem = band.problem();
	meq::InverseBandSolution const s = solve( problem );
	meq::BandLineCoordinates const map( problem, s );
	Points const at = points( band );

	meq::BandDataDirection direction;
	for ( std::size_t node : meq::inverseBandFluxNodes( s ) )
		direction.flux.push_back( perturbation( s.radius[ node ], s.z[ node ] ) );
	direction.source.assign( meq::inverseBandSourceNodes( s ).size(), 0.0 );
	std::vector<double> const exact = map.tangent( at.radius, at.z, direction );

	auto sAt = [ & ]( double by )
	{
		meq::InverseBandProblem const p = moved( problem, by );
		meq::InverseBandSolution const solved = meq::solveInverseBand( p, options(), s.radius, s.z );
		meq::BandLineCoordinates const m( p, solved );
		std::vector<double> out;
		for ( std::size_t q = 0; q < at.radius.size(); ++q )
		{
			double value = 0.0, dR = 0.0, dZ = 0.0;
			m.at( at.radius[ q ], at.z[ q ], 0.0, value, dR, dZ );
			out.push_back( value );
		}
		return out;
	};
	double const e = 1.0e-3;
	std::vector<double> const plus2 = sAt( 2.0*e ), minus2 = sAt( -2.0*e ), plus = sAt( e ), minus = sAt( -e );
	double scale = 0.0, miss = 0.0, spread = 0.0;
	for ( std::size_t q = 0; q < exact.size(); ++q )
	{
		double const fine = ( plus[ q ] - minus[ q ] )/( 2.0*e );
		double const coarse = ( plus2[ q ] - minus2[ q ] )/( 4.0*e );
		double const richardson = ( 4.0*fine - coarse )/3.0;
		scale = std::max( scale, std::abs( exact[ q ] ) );
		miss = std::max( miss, std::abs( richardson - exact[ q ] ) );
		spread = std::max( spread, std::abs( fine - coarse ) );
	}
	BOOST_TEST_MESSAGE( "ds against the Richardson difference " << miss/scale << " of its largest, the rungs "
	                                                              << spread/scale );
	BOOST_TEST_REQUIRE( scale > 0.0 );
	// The rungs' spread holds the difference's truncation; the band's kept
	// LU lags its answer by a Newton step, the step tolerance, read through
	// the tangent -- the band's own coordinates' bound.
	BOOST_TEST( miss <= spread + 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget )*scale );
}
