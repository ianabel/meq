/*
 * meq::solveInverseBand -- INVERSE-EQUILIBRIUM-PLAN.md stage IE-0: the inverse
 * operator and its collocation, against a closed form.
 *
 * THE CLOSED FORM. psi = ( ( R - R_c )^2 + Z^2 )/2: every flux surface is a
 * circle about ( R_c, 0 ), radius r = sqrt( 2 psi ), and Delta* psi =
 * R d_R( psi_R/R ) + psi_ZZ = 1 + R_c/R exactly, so in MEQ's convention
 * (-Delta* psi = F) the source is F = -( 1 + R_c/R ), whose R-slope R_c/R^2 is
 * not zero. The band is cut by two straight ends z = h + m ( R - R_ref ),
 * tilted so that each line's end angles theta_-+( psi ) differ from line to
 * line. On a circle arc length is r theta, so the exact field-aligned map is
 *
 *     X( psi, sigma ) = ( R_c + r cos theta, r sin theta ),
 *     theta = ( theta_+ + theta_- )/2 + sigma ( theta_+ - theta_- )/2,
 *
 * and because theta's range moves with psi the coordinates are NOT
 * orthogonal: R_s R_psi + Z_s Z_psi is not zero, so the operator's cross term
 * is pinned as well as its diagonal one. Everything here is written from the
 * real-space field, not from the inverse operator, so a sign or a factor in
 * the operator moves the answer away from it.
 */

#define BOOST_TEST_MODULE InverseBandTests
#include <boost/test/included/unit_test.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#include "meq/InverseBand.hpp"

namespace
{
	struct CircleBand
	{
		double centre = 0.2;
		double innerRadius = 0.5;
		double outerRadius = 0.9;
		double reference = 0.6;
		double lowerHeight = -0.4, lowerSlope = 0.1;
		double upperHeight = 0.4, upperSlope = -0.1;

		double psiOf( double r ) const { return 0.5*r*r; }

		void flux( std::vector<double> const &radius, std::vector<double> const &z,
		           std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ ) const
		{
			psi.resize( radius.size() );
			dR.resize( radius.size() );
			dZ.resize( radius.size() );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				double const u = radius[ m ] - centre;
				psi[ m ] = 0.5*( u*u + z[ m ]*z[ m ] );
				dR[ m ] = u;
				dZ[ m ] = z[ m ];
			}
		}

		// The end z = h + m ( R - R_ref ) meets the circle of radius r where
		// u = R - R_c solves ( 1 + m^2 ) u^2 + 2 m c u + c^2 - r^2 = 0,
		// c = h + m ( R_c - R_ref ): the larger root, the arc right of the centre.
		double endAngle( double r, double height, double slope ) const
		{
			double const c = height + slope*( centre - reference );
			double const a = 1.0 + slope*slope;
			double const u = ( -slope*c + std::sqrt( slope*slope*c*c - a*( c*c - r*r ) ) )/a;
			return std::atan2( c + slope*u, u );
		}

		void exact( double psi, double sigma, double &radius, double &z ) const
		{
			double const r = std::sqrt( 2.0*psi );
			double const lower = endAngle( r, lowerHeight, lowerSlope );
			double const upper = endAngle( r, upperHeight, upperSlope );
			double const theta = 0.5*( upper + lower ) + 0.5*sigma*( upper - lower );
			radius = centre + r*std::cos( theta );
			z = r*std::sin( theta );
		}

		meq::InverseBandProblem problem() const
		{
			meq::InverseBandProblem p;
			p.psiInner = psiOf( innerRadius );
			p.psiOuter = psiOf( outerRadius );
			p.flux = [ this ]( std::vector<double> const &radius, std::vector<double> const &z,
			                   std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
			{
				flux( radius, z, psi, dR, dZ );
			};
			double const rc = centre;
			p.source = [ rc ]( std::vector<double> const &, std::vector<double> const &,
			                   std::vector<double> const &radius, std::vector<double> const &,
			                   std::vector<double> &value, std::vector<double> &dFdR,
			                   std::vector<double> &dFdZ )
			{
				value.resize( radius.size() );
				dFdR.resize( radius.size() );
				dFdZ.assign( radius.size(), 0.0 );
				for ( std::size_t m = 0; m < radius.size(); ++m )
				{
					value[ m ] = -( 1.0 + rc/radius[ m ] );
					dFdR[ m ] = rc/( radius[ m ]*radius[ m ] );
				}
			};
			auto line = []( double h, double m, double ref )
			{
				return [ h, m, ref ]( double r, double &height, double &slope )
				{
					height = h + m*( r - ref );
					slope = m;
				};
			};
			p.lowerEnd = line( lowerHeight, lowerSlope, reference );
			p.upperEnd = line( upperHeight, upperSlope, reference );
			return p;
		}

		// The exact map at a solve's nodes.
		void exactAt( meq::BandAxis const &psiAxis, meq::BandAxis const &sigmaAxis,
		              std::vector<double> &radius, std::vector<double> &z ) const
		{
			std::size_t const ns = sigmaAxis.size();
			radius.resize( psiAxis.size()*ns );
			z.resize( psiAxis.size()*ns );
			for ( std::size_t i = 0; i < psiAxis.size(); ++i )
				for ( std::size_t j = 0; j < ns; ++j )
					exact( psiAxis.nodes[ i ], sigmaAxis.nodes[ j ], radius[ i*ns + j ], z[ i*ns + j ] );
		}
	};

	meq::BandWarmStartOptions rays()
	{
		meq::BandWarmStartOptions options;
		options.radiusLow = 0.25;
		options.radiusHigh = 1.5;
		return options;
	}

	// The worst node's distance from the closed form, relative to the extent.
	double errorOf( CircleBand const &band, meq::InverseBandSolution const &solution )
	{
		std::vector<double> radius, z;
		band.exactAt( solution.psiAxis, solution.sigmaAxis, radius, z );
		double worst = 0.0;
		for ( std::size_t m = 0; m < radius.size(); ++m )
			worst = std::max( worst, std::hypot( solution.radius[ m ] - radius[ m ], solution.z[ m ] - z[ m ] ) );
		return worst/solution.extent;
	}

	meq::InverseBandSolution solveCircle( CircleBand const &band, std::size_t psiNodes, std::size_t sigmaNodes,
	                                      meq::BandPrecision precision = meq::BandPrecision::Double,
	                                      double stepTolerance = 0.0, std::size_t sigmaDomains = 0 )
	{
		meq::InverseBandProblem const problem = band.problem();
		meq::InverseBandOptions options;
		options.psiNodes = psiNodes;
		options.sigmaNodes = sigmaNodes;
		options.sigmaDomains = sigmaDomains;
		options.precision = precision;
		options.stepTolerance = stepTolerance;
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options ),
		                           meq::inverseBandSigmaAxis( options ), rays(), radius, z );
		return meq::solveInverseBand( problem, options, radius, z );
	}
}

BOOST_AUTO_TEST_CASE( theAxisDifferentiatesEveryPolynomialOfItsDegree )
{
	// Ascending and descending, on an interval other than [ -1, 1 ], at
	// even and odd counts: x^p for p up to the count's degree.
	for ( std::size_t count : { 4u, 7u, 12u } )
		for ( auto ends : { std::pair<double, double>{ 0.3, 1.1 }, std::pair<double, double>{ 2.0, -0.5 } } )
		{
			meq::BandAxis const axis = meq::chebyshevAxis( count, ends.first, ends.second );
			BOOST_TEST( axis.nodes.front() == ends.first );
			BOOST_TEST( axis.nodes.back() == ends.second );
			for ( std::size_t p = 0; p < count; ++p )
				for ( std::size_t i = 0; i < count; ++i )
				{
					double d = 0.0;
					for ( std::size_t j = 0; j < count; ++j )
						d += axis.derivative[ i*count + j ]*std::pow( axis.nodes[ j ], double( p ) );
					double const exact = p == 0 ? 0.0 : double( p )*std::pow( axis.nodes[ i ], double( p ) - 1.0 );
					BOOST_TEST( std::abs( d - exact ) <= 1.0e-11*std::max( 1.0, std::abs( exact ) )*count*count );
				}
		}
}

BOOST_AUTO_TEST_CASE( theCoefficientsQuadratureAndInterpolationAreExactOnPolynomials )
{
	for ( std::size_t count : { 5u, 8u, 17u } )
	{
		meq::BandAxis const axis = meq::chebyshevAxis( count, -1.0, 1.0 );
		// T_3 has coefficient vector e_3.
		std::vector<double> values( count );
		for ( std::size_t j = 0; j < count; ++j )
			values[ j ] = std::cos( 3.0*std::acos( axis.nodes[ j ] ) );
		std::vector<double> const c = meq::chebyshevCoefficients( values );
		for ( std::size_t k = 0; k < count; ++k )
			BOOST_TEST( std::abs( c[ k ] - ( k == 3 ? 1.0 : 0.0 ) ) <= 1.0e-14 );
		// Clenshaw-Curtis integrates x^p exactly for p < count.
		std::vector<double> const w = meq::clenshawCurtisWeights( count );
		for ( std::size_t p = 0; p < count; ++p )
		{
			double sum = 0.0;
			for ( std::size_t j = 0; j < count; ++j )
				sum += w[ j ]*std::pow( axis.nodes[ j ], double( p ) );
			double const exact = ( p % 2 == 1 ) ? 0.0 : 2.0/( double( p ) + 1.0 );
			BOOST_TEST( std::abs( sum - exact ) <= 1.0e-14 );
		}
		BOOST_TEST( std::abs( meq::chebyshevInterpolate( axis, values, 0.3 ) - std::cos( 3.0*std::acos( 0.3 ) ) )
		            <= 1.0e-14 );
	}
}

BOOST_AUTO_TEST_CASE( theSplineEndInterpolatesItsVerticesAndIsC2 )
{
	std::vector<double> const r{ 0.0, 0.1, 0.25, 0.3, 0.5 };
	std::vector<double> const z{ 1.5, 1.49, 1.45, 1.44, 1.38 };
	meq::BandEnd const end = meq::splineEnd( r, z );
	for ( std::size_t v = 0; v < r.size(); ++v )
	{
		double height = 0.0, slope = 0.0;
		end( r[ v ], height, slope );
		BOOST_TEST( std::abs( height - z[ v ] ) <= 1.0e-15 );
	}
	// Its slope is the derivative of its height, and continuous at a vertex.
	for ( double at : { 0.05, 0.1, 0.27, 0.4 } )
	{
		double h0 = 0.0, s0 = 0.0, hp = 0.0, sp = 0.0, hm = 0.0, sm = 0.0;
		end( at, h0, s0 );
		end( at + 1.0e-6, hp, sp );
		end( at - 1.0e-6, hm, sm );
		BOOST_TEST( std::abs( ( hp - hm )/2.0e-6 - s0 ) <= 1.0e-8 );
		BOOST_TEST( std::abs( sp - sm ) <= 1.0e-5 );
	}
}

BOOST_AUTO_TEST_CASE( theFixturesSourceIsMinusDeltaStarOfItsFlux )
{
	// The sign pin, by central differences of the real-space operator.
	CircleBand const band;
	double const h = 1.0e-4;
	for ( double radius : { 0.4, 0.8, 1.1 } )
		for ( double z : { -0.3, 0.0, 0.25 } )
		{
			auto psi = [ & ]( double r, double zz )
			{
				return 0.5*( ( r - band.centre )*( r - band.centre ) + zz*zz );
			};
			double const dRp = ( psi( radius + h, z ) - psi( radius, z ) )/h/( radius + 0.5*h );
			double const dRm = ( psi( radius, z ) - psi( radius - h, z ) )/h/( radius - 0.5*h );
			double const deltaStar = radius*( dRp - dRm )/h
			                         + ( psi( radius, z + h ) - 2.0*psi( radius, z ) + psi( radius, z - h ) )/( h*h );
			BOOST_TEST( std::abs( deltaStar - ( 1.0 + band.centre/radius ) ) <= 1.0e-6 );
		}
}

BOOST_AUTO_TEST_CASE( theJacobianIsTheResidualsCentralDifference )
{
	// At a state off the answer, on both end shapes, at an odd and an even count.
	for ( int shape = 0; shape < 2; ++shape )
		for ( auto counts : { std::pair<std::size_t, std::size_t>{ 5, 7 }, std::pair<std::size_t, std::size_t>{ 4, 8 } } )
		{
			CircleBand band;
			if ( shape == 1 )
			{
				band.lowerHeight = -0.35;
				band.lowerSlope = 0.3;
				band.upperSlope = 0.05;
			}
			meq::InverseBandProblem const problem = band.problem();
			for ( std::size_t domains : { 1u, 2u } ) {
			meq::BandAxis const psiAxis = meq::chebyshevAxis( counts.first, problem.psiInner, problem.psiOuter );
			meq::BandAxis const sigmaAxis = meq::chebyshevDomainsAxis( domains, counts.second, -1.0, 1.0 );
			std::vector<double> radius, z;
			band.exactAt( psiAxis, sigmaAxis, radius, z );
			// Off the answer by less than the finest node spacing, so that the
			// state is a map and not a fold.
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				radius[ m ] += 2.0e-3*std::sin( 3.0*double( m ) );
				z[ m ] += 2.0e-3*std::cos( 5.0*double( m ) );
			}
			std::vector<double> residual, jacobian;
			meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
			std::size_t const size = residual.size();
			std::size_t const n = size/2;
			// A LADDER, not one step: the difference meets the column at second
			// order, so each decade of h takes a hundredth off the gap until
			// round-off. A wrong entry would hold the gap at its own size.
			std::vector<double> const steps{ 1.0e-4, 1.0e-5, 1.0e-6 };
			std::vector<double> gaps;
			for ( double const h : steps )
			{
				double worst = 0.0;
				for ( std::size_t col = 0; col < size; ++col )
				{
					std::vector<double> rp = radius, zp = z, rm = radius, zm = z;
					( col < n ? rp[ col ] : zp[ col - n ] ) += h;
					( col < n ? rm[ col ] : zm[ col - n ] ) -= h;
					std::vector<double> plus, minus;
					meq::inverseBandResidual( problem, psiAxis, sigmaAxis, rp, zp, plus );
					meq::inverseBandResidual( problem, psiAxis, sigmaAxis, rm, zm, minus );
					for ( std::size_t row = 0; row < size; ++row )
					{
						double rowScale = 0.0;
						for ( std::size_t c = 0; c < size; ++c )
							rowScale = std::max( rowScale, std::abs( jacobian[ row*size + c ] ) );
						double const difference = ( plus[ row ] - minus[ row ] )/( 2.0*h );
						worst = std::max( worst, std::abs( difference - jacobian[ row*size + col ] )/rowScale );
					}
				}
				BOOST_TEST_MESSAGE( "shape " << shape << ", " << counts.first << " x " << domains << " x "
				                    << counts.second << ", h = " << h << ": worst entry against its central "
				                    << "difference, relative to its row, " << worst );
				gaps.push_back( worst );
			}
			BOOST_TEST( gaps[ 0 ]/gaps[ 1 ] >= 50.0 );
			BOOST_TEST( gaps[ 1 ]/gaps[ 2 ] >= 50.0 );
			BOOST_TEST( gaps[ 2 ] <= 1.0e-6 );
			}
		}
}

/*
 * SPECTRAL CONVERGENCE IN EACH COUNT, the other held where its own error is
 * far below: geometric, at the fixture's own rate (MEASUREMENTS.md M-576). In
 * psi the nearest singularity is the lower end's tangency to the circle of
 * psi = 0.096, outside the band, and the error falls about 20x per four nodes;
 * in sigma the map is entire and it falls about 20x per two.
 */
BOOST_AUTO_TEST_CASE( theAnswerConvergesSpectrallyInEachCount )
{
	CircleBand const band;
	double previous = 0.0;
	for ( std::size_t np : { 5u, 9u, 13u, 17u, 21u } )
	{
		double const error = errorOf( band, solveCircle( band, np, 25 ) );
		BOOST_TEST_MESSAGE( np << " x 25: " << error );
		if ( previous > 0.0 )
			BOOST_TEST( error <= previous/10.0 );
		previous = error;
	}
	BOOST_TEST( previous <= 1.0e-8 );
	previous = 0.0;
	for ( std::size_t ns : { 5u, 7u, 9u, 11u, 13u } )
	{
		double const error = errorOf( band, solveCircle( band, 29, ns ) );
		BOOST_TEST_MESSAGE( "29 x " << ns << ": " << error );
		if ( previous > 0.0 )
			BOOST_TEST( error <= previous/10.0 );
		previous = error;
	}
	BOOST_TEST( previous <= 1.0e-8 );
}

/*
 * THE VALUE, NOT ONLY THE RATE: at counts resolving both directions the
 * answer is the closed form to 1e-10 of the extent, on both end shapes and
 * at an even count, so a sign or a factor in the operator cannot hide behind
 * a rate.
 */
BOOST_AUTO_TEST_CASE( theAnswerIsTheClosedForm )
{
	for ( int shape = 0; shape < 2; ++shape )
	{
		CircleBand band;
		if ( shape == 1 )
		{
			band.lowerHeight = -0.35;
			band.lowerSlope = 0.3;
			band.upperSlope = 0.05;
		}
		for ( auto counts : { std::pair<std::size_t, std::size_t>{ 33, 17 }, std::pair<std::size_t, std::size_t>{ 34, 18 } } )
		{
			double const error = errorOf( band, solveCircle( band, counts.first, counts.second ) );
			BOOST_TEST_MESSAGE( "shape " << shape << ", " << counts.first << " x " << counts.second << ": " << error );
			BOOST_TEST( error <= 1.0e-10 );
		}
	}
}

/*
 * TWO SIGMA DOMAINS, PATCHED C^1 AT THE MIDPLANE: the closed form again, each
 * half converging geometrically in its own count, the value to 1e-10.
 */
BOOST_AUTO_TEST_CASE( twoSigmaDomainsMeetTheClosedForm )
{
	CircleBand const band;
	double previous = 0.0;
	for ( std::size_t ns : { 5u, 7u, 9u, 11u, 13u } )
	{
		meq::InverseBandSolution const s = solveCircle( band, 33, ns, meq::BandPrecision::Double, 0.0, 2 );
		double const error = errorOf( band, s );
		BOOST_TEST_MESSAGE( "33 x 2 x " << ns << ": " << error << ", " << s.steps.size() << " steps" );
		if ( previous > 0.0 )
			BOOST_TEST( error <= previous/10.0 );
		previous = error;
		// L( psi ) is each circle's arc, r ( theta_+ - theta_- ).
		double const r = std::sqrt( 2.0*s.psiAxis.nodes[ 5 ] );
		double const arc = r*( band.endAngle( r, band.upperHeight, band.upperSlope )
		                       - band.endAngle( r, band.lowerHeight, band.lowerSlope ) );
		if ( ns == 13u )
			BOOST_TEST( std::abs( s.length[ 5 ] - arc ) <= 1.0e-10*arc );
	}
	BOOST_TEST( previous <= 1.0e-9 );
}

/// From the warm start, Newton is quadratic: each step at most 100 times the
/// square of the one before, until round-off, and five steps in all.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticFromTheWarmStart )
{
	CircleBand const band;
	meq::InverseBandSolution const s = solveCircle( band, 17, 25 );
	BOOST_TEST( s.steps.size() <= 5u );
	for ( std::size_t k = 1; k < s.steps.size(); ++k )
	{
		BOOST_TEST( s.steps[ k ].damping == 1.0 );
		if ( s.steps[ k - 1 ].step > 1.0e-10 )
			BOOST_TEST( s.steps[ k ].step <= 100.0*s.steps[ k - 1 ].step*s.steps[ k - 1 ].step );
	}
}

/*
 * SINGLE WORKING PRECISION'S FLOOR (MEASUREMENTS.md M-576): the closed form to
 * a few epsilon of the extent, not to N^2 epsilon -- the residual's
 * differentiated round-off is undone by J^-1.
 */
BOOST_AUTO_TEST_CASE( singleWorkingPrecisionReachesAFewEpsilon )
{
	CircleBand const band;
	double const epsilon = std::numeric_limits<float>::epsilon();
	for ( std::size_t count : { 17u, 33u } )
	{
		double const error = errorOf( band, solveCircle( band, count, count, meq::BandPrecision::Single, 1.0e-5 ) );
		BOOST_TEST_MESSAGE( "single " << count << " x " << count << ": " << error/epsilon << " epsilon" );
		BOOST_TEST( error <= 16.0*epsilon );
	}
}

/// The options off their defaults, and the refusals.
BOOST_AUTO_TEST_CASE( theOptionsTakeEffectAndTheRefusalsNameTheirCause )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	meq::InverseBandOptions options;
	options.psiNodes = 13;
	options.sigmaNodes = 16;
	meq::BandAxis const psiAxis = meq::chebyshevAxis( 13, problem.psiInner, problem.psiOuter );
	meq::BandAxis const sigmaAxis = meq::chebyshevAxis( 16, -1.0, 1.0 );
	std::vector<double> radius, z;
	meq::BandWarmStartOptions rayOptions = rays();
	rayOptions.raySamples = 3;
	meq::inverseBandWarmStart( problem, psiAxis, sigmaAxis, rayOptions, radius, z );

	// A loose tolerance stops sooner, and the answer is within it.
	options.stepTolerance = 1.0e-4;
	meq::InverseBandSolution const loose = meq::solveInverseBand( problem, options, radius, z );
	options.stepTolerance = 0.0;
	meq::InverseBandSolution const tight = meq::solveInverseBand( problem, options, radius, z );
	BOOST_TEST( loose.steps.size() < tight.steps.size() );
	double apart = 0.0;
	for ( std::size_t m = 0; m < radius.size(); ++m )
		apart = std::max( apart, std::hypot( loose.radius[ m ] - tight.radius[ m ], loose.z[ m ] - tight.z[ m ] ) );
	BOOST_TEST( apart/tight.extent <= 1.0e-4 );

	// Coarse data loosens the derived tolerance to its round-off: 64 x 1e-6.
	options.dataEpsilon = 1.0e-6;
	meq::InverseBandSolution const coarseData = meq::solveInverseBand( problem, options, radius, z );
	BOOST_TEST( coarseData.steps.size() < tight.steps.size() );
	BOOST_TEST( coarseData.steps.back().step <= 64.0e-6 );
	options.dataEpsilon = 0.0;

	// A cap below what Newton needs is refused, naming its steps.
	options.maxIterations = 2;
	BOOST_CHECK_EXCEPTION( meq::solveInverseBand( problem, options, radius, z ), std::runtime_error,
	                       []( std::runtime_error const &e )
	                       {
		                       return std::string( e.what() ).find( "did not converge in 2 steps" ) != std::string::npos;
	                       } );
	options.maxIterations = 0;

	// A start whose two lines cross is a fold, refused by name.
	std::vector<double> crossed = radius;
	for ( std::size_t j = 0; j < 16; ++j )
		std::swap( crossed[ 5*16 + j ], crossed[ 6*16 + j ] );
	BOOST_CHECK_EXCEPTION( meq::solveInverseBand( problem, options, crossed, z ), std::runtime_error,
	                       []( std::runtime_error const &e )
	                       {
		                       return std::string( e.what() ).find( "not one-to-one at the start" ) != std::string::npos;
	                       } );

	// The counts are required, and must match the start.
	options.psiNodes = 2;
	BOOST_CHECK_THROW( meq::solveInverseBand( problem, options, radius, z ), std::invalid_argument );
	options.psiNodes = 12;
	BOOST_CHECK_THROW( meq::solveInverseBand( problem, options, radius, z ), std::invalid_argument );

	// A level no ray reaches is refused, naming its line.
	meq::BandWarmStartOptions narrow = rays();
	narrow.radiusHigh = 0.6;
	BOOST_CHECK_EXCEPTION( meq::inverseBandWarmStart( problem, psiAxis, sigmaAxis, narrow, radius, z ),
	                       std::runtime_error, []( std::runtime_error const &e )
	                       {
		                       return std::string( e.what() ).find( "does not reach its level" ) != std::string::npos;
	                       } );
}

BOOST_AUTO_TEST_CASE( printConvergence, *boost::unit_test::disabled() )
{
	CircleBand const band;
	auto row = [ & ]( char const *what, std::size_t np, std::size_t ns, meq::BandPrecision precision, double tolerance )
	{
		auto const start = std::chrono::steady_clock::now();
		meq::InverseBandSolution const s = solveCircle( band, np, ns, precision, tolerance );
		double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
		std::printf( "%s %2zu x %2zu: error %.3e, %.2f s, steps", what, np, ns, errorOf( band, s ), seconds );
		for ( auto const &step : s.steps )
			std::printf( " %.2e", step.step );
		std::printf( "\n" );
	};
	for ( std::size_t np : { 5u, 9u, 13u, 17u, 21u, 25u, 29u, 33u } )
		row( "double", np, 25, meq::BandPrecision::Double, 0.0 );
	for ( std::size_t ns : { 5u, 7u, 9u, 11u, 13u, 15u, 17u } )
		row( "double", 33, ns, meq::BandPrecision::Double, 0.0 );
	for ( std::size_t count : { 9u, 17u, 25u, 33u, 49u, 65u } )
		row( "single", count, count, meq::BandPrecision::Single, 1.0e-5 );
	row( "double", 33, 65, meq::BandPrecision::Double, 0.0 );
	row( "single", 33, 65, meq::BandPrecision::Single, 1.0e-5 );
}

BOOST_AUTO_TEST_CASE( printAssemblyCost, *boost::unit_test::disabled() )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	for ( auto counts : { std::pair<std::size_t, std::size_t>{ 17, 33 }, std::pair<std::size_t, std::size_t>{ 33, 65 } } )
	{
		meq::BandAxis const psiAxis = meq::chebyshevAxis( counts.first, problem.psiInner, problem.psiOuter );
		meq::BandAxis const sigmaAxis = meq::chebyshevAxis( counts.second, -1.0, 1.0 );
		std::vector<double> radius, z, residual, jacobian;
		band.exactAt( psiAxis, sigmaAxis, radius, z );
		auto const start = std::chrono::steady_clock::now();
		meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
		double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
		std::printf( "%zu x %zu: residual and Jacobian %.3f s\n", counts.first, counts.second, seconds );
	}
}

BOOST_AUTO_TEST_CASE( printJacobianFill, *boost::unit_test::disabled() )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	for ( auto counts : { std::pair<std::size_t, std::size_t>{ 17, 33 }, std::pair<std::size_t, std::size_t>{ 33, 65 } } )
	{
		meq::BandAxis const psiAxis = meq::chebyshevAxis( counts.first, problem.psiInner, problem.psiOuter );
		meq::BandAxis const sigmaAxis = meq::chebyshevAxis( counts.second, -1.0, 1.0 );
		std::vector<double> radius, z, residual, jacobian;
		band.exactAt( psiAxis, sigmaAxis, radius, z );
		meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
		std::size_t const size = residual.size();
		std::size_t const n = size/2;
		std::size_t all = 0, equilibrium = 0, equilibriumRows = 0, angle = 0;
		for ( std::size_t row = 0; row < size; ++row )
		{
			std::size_t count = 0;
			for ( std::size_t col = 0; col < size; ++col )
				count += jacobian[ row*size + col ] != 0.0 ? 1 : 0;
			all += count;
			std::size_t const i = ( row % n )/counts.second, j = ( row % n )%counts.second;
			bool const interior = i > 0 && i + 1 < counts.first && j > 0 && j + 1 < counts.second;
			if ( row < n && interior )
			{
				equilibrium += count;
				++equilibriumRows;
			}
			if ( row >= n && interior )
				angle = std::max( angle, count );
		}
		std::printf( "%zu x %zu: fill %.3f of %zu^2; an equilibrium row %.0f of %zu entries on average, "
		             "an angle row at most %zu\n", counts.first, counts.second, double( all )/double( size*size ),
		             size, double( equilibrium )/double( equilibriumRows ), size, angle );
	}
}
