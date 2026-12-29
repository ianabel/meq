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

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "meq/InverseBand.hpp"

#include "analytic/CircleBand.hpp"

namespace
{
	using meq::test::CircleBand;
	using meq::test::CircleLaw;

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
	                                      double stepTolerance = 0.0, std::size_t sigmaDomains = 1,
	                                      CircleLaw const *law = nullptr )
	{
		meq::InverseBandProblem const problem = law ? law->on( band ) : band.problem();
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

/*
 * THE KEPT FACTORS' CONDITION ESTIMATE AGAINST A CLOSED FORM: A = [ 1 1 0;
 * 1 1+d 0; 0 0 2 ] has || A ||_inf = 2 + d and A^-1's largest row sum
 * ( 2 + d )/d, so kappa_inf = ( 2 + d )^2/d. Hager's estimate is a lower
 * bound, and on a matrix this small it finds the inverse's norm.
 */
BOOST_AUTO_TEST_CASE( theConditionEstimateReadsAKnownKappa )
{
	for ( double const d : { 1.0e-2, 1.0e-6, 1.0e-10 } )
	{
		meq::BandMatrix a{ 1.0, 1.0, 0.0, 1.0, 1.0 + d, 0.0, 0.0, 0.0, 2.0 };
		double const exact = ( 2.0 + d )*( 2.0 + d )/d;
		meq::InverseBandSolution solution;
		std::shared_ptr<meq::BandDenseSolver> factors( meq::eigenDenseSolver() );
		factors->factor( 3, std::move( a ) );
		solution.lastFactors = factors;
		solution.lastRowScales = { 1.0, 1.0, 1.0 };
		solution.lastScaledNorm = 2.0 + d;
		double const estimate = solution.conditionEstimate();
		BOOST_TEST_MESSAGE( "d " << d << ": kappa " << exact << ", estimated " << estimate );
		// The solves' own round-off moves it by kappa eps of itself.
		BOOST_TEST( std::abs( estimate - exact ) <= 16.0*std::numeric_limits<double>::epsilon()*exact*exact );
	}
	meq::InverseBandSolution none;
	BOOST_CHECK_THROW( none.conditionEstimate(), std::logic_error );
}

BOOST_AUTO_TEST_CASE( theJacobianIsTheResidualsCentralDifference )
{
	// At a state off the answer, on both end shapes, at an odd and an even count.
	// And under a law, on the second.
	for ( int shape = 0; shape < 3; ++shape )
		for ( auto counts : { std::pair<std::size_t, std::size_t>{ 5, 7 }, std::pair<std::size_t, std::size_t>{ 4, 8 } } )
		{
			CircleBand band;
			if ( shape >= 1 )
			{
				band.lowerHeight = -0.35;
				band.lowerSlope = 0.3;
				band.upperSlope = 0.05;
			}
			meq::InverseBandProblem const problem = shape == 2 ? CircleLaw().on( band ) : band.problem();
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
 * far below: geometric, at the fixture's own rate (MEASUREMENTS.md M-579). In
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
BOOST_AUTO_TEST_CASE( underALawTheAnswerIsTheClosedForm )
{
	CircleBand const band;
	// Delta of each sign, by B alone, by the place alone, and by both.
	for ( CircleLaw const &law : { CircleLaw(), CircleLaw{ -0.2, 0.5, -0.3 }, CircleLaw{ 0.4, 0.0, 0.0 }, CircleLaw{ 0.0, 0.0, 0.5 } } )
		for ( std::size_t const domains : { 1u, 2u } )
		{
			// The yardstick is the isotropic band's own error at the nodes.
			std::vector<double> errors;
			for ( std::size_t const nodes : { 9u, 13u, 17u } )
			{
				auto const from = [ & ]( CircleLaw const *one )
				{ return errorOf( band, solveCircle( band, nodes, nodes, meq::BandPrecision::Double, 0.0, domains, one ) ); };
				errors.push_back( from( &law ) );
				BOOST_TEST( errors.back() < 2.0*from( nullptr ) );
			}
			BOOST_TEST_MESSAGE( "1 - Delta = 1 + " << law.field << " B ( 1 + " << law.tilt << " z ) + " << law.place << " psi R, "
			                    << domains << " domains: " << errors[ 0 ] << ", " << errors[ 1 ] << ", " << errors[ 2 ]
			                    << " from the closed form" );
			BOOST_TEST( errors[ 2 ] < 0.02*errors[ 0 ] );
		}
	// Its Newton is quadratic, so the law's part of the Jacobian is whole.
	CircleLaw const law;
	meq::InverseBandSolution const s = solveCircle( band, 13, 13, meq::BandPrecision::Double, 0.0, 1, &law );
	BOOST_TEST( s.steps.size() <= 6u );
}

/*
 * A LAW WITH NO DELTA IN IT IS THE SOURCE, TO THE BIT: the isotropic band is
 * the one the anisotropic equation gives there.
 */
BOOST_AUTO_TEST_CASE( aLawWithNoDeltaIsTheSourceToTheBit )
{
	CircleBand const band;
	meq::InverseBandProblem const plain = band.problem();
	meq::InverseBandProblem lawful = plain;
	lawful.source = nullptr;
	lawful.sourcePsiSlope = nullptr;
	lawful.law = [ source = plain.source ]( std::vector<double> const &psi, std::vector<double> const &sigma,
	                                        std::vector<double> const &radius, std::vector<double> const &z,
	                                        std::vector<double> const &, meq::BandLawValues &out )
	{
		out.resize( psi.size() );
		source( psi, sigma, radius, z, out.source, out.sourceByRadius, out.sourceByZ );
		out.tension.assign( psi.size(), 1.0 );
		for ( std::vector<double> *one : { &out.tensionByRadius, &out.tensionByZ, &out.tensionByField, &out.sourceByField } )
			one->assign( psi.size(), 0.0 );
	};
	meq::InverseBandOptions options;
	options.psiNodes = 11;
	options.sigmaNodes = 9;
	options.sigmaDomains = 2;
	for ( bool const half : { false, true } )
	{
		meq::InverseBandProblem const one = half ? meq::upDownSymmetricProblem( plain ) : plain;
		meq::InverseBandProblem const other = half ? meq::upDownSymmetricProblem( lawful ) : lawful;
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( one, meq::inverseBandPsiAxis( one, options ), meq::inverseBandSigmaAxis( options ),
		                           rays(), radius, z );
		meq::InverseBandSolution const a = meq::solveInverseBand( one, options, radius, z );
		meq::InverseBandSolution const b = meq::solveInverseBand( other, options, radius, z );
		BOOST_TEST( a.radius == b.radius, boost::test_tools::per_element() );
		BOOST_TEST( a.z == b.z, boost::test_tools::per_element() );
		// The law's tangent is not to be had, and it is said.
		std::vector<double> dR, dZ;
		meq::BandDataDirection still;
		still.flux.assign( meq::inverseBandFluxNodes( b ).size(), 0.0 );
		still.source.assign( meq::inverseBandSourceNodes( b ).size(), 0.0 );
		BOOST_CHECK_THROW( meq::inverseBandTangent( other, b, still, dR, dZ ), std::invalid_argument );
	}
	// An even law on the upper half is the whole's: the z-slopes' signs.
	CircleLaw even;
	even.tilt = 0.0;
	meq::InverseBandProblem const whole = even.on( band ), folded = meq::upDownSymmetricProblem( even.on( band ) );
	std::vector<double> radius, z;
	meq::inverseBandWarmStart( whole, meq::inverseBandPsiAxis( whole, options ), meq::inverseBandSigmaAxis( options ), rays(),
	                           radius, z );
	meq::InverseBandSolution const a = meq::solveInverseBand( folded, options, radius, z );
	BOOST_TEST( a.steps.size() <= 6u );
	meq::InverseBandProblem both = plain;
	both.law = lawful.law;
	BOOST_CHECK_THROW( meq::solveInverseBand( both, options, radius, z ), std::invalid_argument );
}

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
 * SINGLE WORKING PRECISION'S FLOOR (MEASUREMENTS.md M-579): the closed form to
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

/*
 * THE KEPT FACTORS ARE J's: for a known v, b = J v by inverseBandResidual() at
 * the answer, and solveJacobian( b ) returns v -- to the last Newton step's
 * distance from the answer times J's conditioning, where the LU was taken.
 * This is what a tangent or an implicit-function solve reuses (IE-3), with
 * no further factorisation; Eigen's LU and a caller's both.
 */
BOOST_AUTO_TEST_CASE( theKeptFactorsSolveTheJacobianAtTheAnswer )
{
	CircleBand const band;
	meq::InverseBandSolution const s = solveCircle( band, 17, 25 );
	std::vector<double> residual, jacobian;
	meq::inverseBandResidual( band.problem(), s.psiAxis, s.sigmaAxis, s.radius, s.z, residual, &jacobian );
	std::size_t const size = residual.size();
	BOOST_TEST_REQUIRE( s.lastRowScales.size() == size );
	std::vector<double> v( size ), b( size, 0.0 );
	for ( std::size_t m = 0; m < size; ++m )
		v[ m ] = std::sin( 0.37*static_cast<double>( m ) + 0.1 );
	for ( std::size_t row = 0; row < size; ++row )
		for ( std::size_t col = 0; col < size; ++col )
			b[ row ] += jacobian[ row*size + col ]*v[ col ];
	s.solveJacobian( b );
	double worst = 0.0;
	for ( std::size_t m = 0; m < size; ++m )
		worst = std::max( worst, std::abs( b[ m ] - v[ m ] ) );
	BOOST_TEST_MESSAGE( "J^-1 J v - v: " << worst << " after " << s.steps.size() << " steps, the last "
	                    << s.steps.back().step );
	BOOST_TEST( worst <= 1.0e-9 );
	BOOST_TEST( s.timings.factorisations == s.steps.size() );
	BOOST_TEST( s.timings.unknowns == size );
	std::vector<double> wrong( size + 1 );
	BOOST_CHECK_THROW( s.solveJacobian( wrong ), std::logic_error );
}

/*
 * THE ASSEMBLY'S THREADS (InverseBandOptions::threads) SHARE OUT NODES, each
 * writing its own rows in the same order: on Eigen's serial LU the answer is
 * the same to the bit on one thread and on three, on one sigma domain and two.
 */
BOOST_AUTO_TEST_CASE( theAssemblysThreadsLeaveTheAnswerBitForBit )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	for ( std::size_t domains : { 1u, 2u } )
	{
		std::vector<std::vector<double>> answers;
		for ( std::size_t threads : { 1u, 3u } )
		{
			meq::InverseBandOptions options;
			options.psiNodes = 17;
			options.sigmaNodes = 13;
			options.sigmaDomains = domains;
			options.threads = threads;
			std::vector<double> radius, z;
			meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options ),
			                           meq::inverseBandSigmaAxis( options ), rays(), radius, z );
			meq::InverseBandSolution const s = meq::solveInverseBand( problem, options, radius, z );
			answers.push_back( s.radius );
			answers.back().insert( answers.back().end(), s.z.begin(), s.z.end() );
		}
		BOOST_TEST( answers[ 0 ] == answers[ 1 ], boost::test_tools::per_element() );
	}
}

namespace
{
	// A smooth direction of the band's data: the flux, F, and the two levels.
	double directionPsi( double r, double z ) { return 1.0e-2*( std::sin( 3.0*r ) + r*z ); }
	double directionPsiR( double r, double z ) { return 1.0e-2*( 3.0*std::cos( 3.0*r ) + z ); }
	double directionPsiZ( double r, double ) { return 1.0e-2*r; }
	double directionF( double, double r, double z ) { return 2.0e-2*r*std::cos( 2.0*z ); }
	double directionFR( double, double, double z ) { return 2.0e-2*std::cos( 2.0*z ); }
	double directionFZ( double, double r, double z ) { return -4.0e-2*r*std::sin( 2.0*z ); }
	double const directionInner = 1.0e-3, directionOuter = -2.0e-3;

	meq::InverseBandProblem moved( meq::InverseBandProblem const &base, double e )
	{
		meq::InverseBandProblem out = base;
		out.psiInner += e*directionInner;
		out.psiOuter += e*directionOuter;
		meq::BandFlux const flux = base.flux;
		out.flux = [ flux, e ]( std::vector<double> const &r, std::vector<double> const &z, std::vector<double> &psi,
		                        std::vector<double> &dR, std::vector<double> &dZ )
		{
			flux( r, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				psi[ m ] += e*directionPsi( r[ m ], z[ m ] );
				dR[ m ] += e*directionPsiR( r[ m ], z[ m ] );
				dZ[ m ] += e*directionPsiZ( r[ m ], z[ m ] );
			}
		};
		meq::BandSource const source = base.source;
		out.source = [ source, e ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                            std::vector<double> const &r, std::vector<double> const &z, std::vector<double> &value,
		                            std::vector<double> &dFdR, std::vector<double> &dFdZ )
		{
			source( psi, sigma, r, z, value, dFdR, dFdZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				value[ m ] += e*directionF( psi[ m ], r[ m ], z[ m ] );
				dFdR[ m ] += e*directionFR( psi[ m ], r[ m ], z[ m ] );
				dFdZ[ m ] += e*directionFZ( psi[ m ], r[ m ], z[ m ] );
			}
		};
		return out;
	}

	/*
	 * The circle's problem with F made to depend on psi, so that the edge
	 * levels' column carries F_psi as well as the moving psi nodes, and the
	 * band solved on it at 17 x 13, two sigma domains, from the circle's
	 * answer.
	 */
	meq::InverseBandProblem psiDependent( CircleBand const &band )
	{
		meq::InverseBandProblem out = band.problem();
		double const first = out.psiInner, width = out.psiOuter - out.psiInner;
		double const amplitude = 0.2;
		meq::BandSource const source = out.source;
		out.source = [ source, first, width, amplitude ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                                                  std::vector<double> const &r, std::vector<double> const &z,
		                                                  std::vector<double> &value, std::vector<double> &dFdR,
		                                                  std::vector<double> &dFdZ )
		{
			source( psi, sigma, r, z, value, dFdR, dFdZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
				value[ m ] += amplitude*r[ m ]*( psi[ m ] - first )/width;
			for ( std::size_t m = 0; m < r.size(); ++m )
				dFdR[ m ] += amplitude*( psi[ m ] - first )/width;
		};
		out.sourcePsiSlope = [ width, amplitude ]( std::vector<double> const &, std::vector<double> const &,
		                                           std::vector<double> const &r, std::vector<double> const &,
		                                           std::vector<double> &dFdPsi )
		{
			dFdPsi.resize( r.size() );
			for ( std::size_t m = 0; m < r.size(); ++m )
				dFdPsi[ m ] = amplitude*r[ m ]/width;
		};
		return out;
	}

	meq::InverseBandOptions tangentOptions()
	{
		meq::InverseBandOptions options;
		options.psiNodes = 17;
		options.sigmaNodes = 13;
		options.sigmaDomains = 2;
		return options;
	}

	/// @a problem as it is, or its even part, solved on the upper half.
	meq::InverseBandProblem posed( meq::InverseBandProblem const &problem, bool symmetric )
	{
		return symmetric ? meq::upDownSymmetricProblem( problem ) : problem;
	}

	meq::InverseBandSolution solvePsiDependent( CircleBand const &band, bool symmetric = false )
	{
		meq::InverseBandSolution const circle = solveCircle( band, 17, 13, meq::BandPrecision::Double, 0.0, 2 );
		return meq::solveInverseBand( posed( psiDependent( band ), symmetric ), tangentOptions(), circle.radius,
		                              circle.z );
	}

	meq::BandDataDirection directionOf( meq::InverseBandSolution const &s )
	{
		meq::BandDataDirection d;
		std::size_t const ns = s.sigmaAxis.size();
		for ( std::size_t node : meq::inverseBandFluxNodes( s ) )
			d.flux.push_back( directionPsi( s.radius[ node ], s.z[ node ] ) );
		for ( std::size_t node : meq::inverseBandSourceNodes( s ) )
			d.source.push_back( directionF( s.psiAxis.nodes[ node/ns ], s.radius[ node ], s.z[ node ] ) );
		d.psiInner = directionInner;
		d.psiOuter = directionOuter;
		return d;
	}
}

/*
 * THE BAND'S TANGENT IS ITS DATA'S CENTRAL DIFFERENCE (IE-3, MC-6's row):
 * the flux on the edges and ends, F inside and both edge levels moved at
 * once, the band re-solved at its frozen counts from the base answer, and
 * ( X( +e ) - X( -e ) )/2e against inverseBandTangent() at every node, to
 * the difference's own truncation, e^2. On two sigma domains, whole and
 * solved on the upper half, the direction having an odd part either way.
 */
BOOST_AUTO_TEST_CASE( theTangentIsTheCentralDifference )
{
	CircleBand const band;
	for ( bool symmetric : { false, true } )
	{
		meq::InverseBandProblem const base = psiDependent( band );
		meq::InverseBandSolution const s = solvePsiDependent( band, symmetric );
		std::vector<double> dR, dZ;
		meq::inverseBandTangent( posed( base, symmetric ), s, directionOf( s ), dR, dZ );
		meq::InverseBandOptions const options = tangentOptions();
		double worst = 0.0, scale = 0.0;
		for ( double e : { 1.0e-3, 1.0e-4 } )
		{
			meq::InverseBandSolution const plus
				= meq::solveInverseBand( posed( moved( base, e ), symmetric ), options, s.radius, s.z );
			meq::InverseBandSolution const minus
				= meq::solveInverseBand( posed( moved( base, -e ), symmetric ), options, s.radius, s.z );
			worst = 0.0;
			scale = 0.0;
			for ( std::size_t m = 0; m < dR.size(); ++m )
			{
				double const fdR = ( plus.radius[ m ] - minus.radius[ m ] )/( 2.0*e );
				double const fdZ = ( plus.z[ m ] - minus.z[ m ] )/( 2.0*e );
				worst = std::max( worst, std::hypot( fdR - dR[ m ], fdZ - dZ[ m ] ) );
				scale = std::max( scale, std::hypot( dR[ m ], dZ[ m ] ) );
			}
			BOOST_TEST_MESSAGE( ( symmetric ? "upper half, " : "" ) << "e = " << e << ": the tangent against the difference "
			                    << worst/scale << " of its scale" );
		}
		BOOST_TEST( scale > 0.0 );
		BOOST_TEST( worst <= meq::defaultAccuracyTarget*scale );
	}
}

/*
 * NEWTON-KRYLOV ON A NEIGHBOUR'S LU (InverseBandOptions::krylovPreconditioner,
 * the driver's MirrorBandNewtonKrylov): the band of the moved data, solved
 * from the neighbour's nodes by GMRES on its kept factors, is the dense
 * Newton's answer to the step tolerance, with no factorisation at the
 * derived cap; its factors are the neighbour's, so its tangent is refused
 * until refactorInverseBand() makes them the answer's, after which the
 * tangent is the dense band's. Off the derived cap, a GMRES that misses its
 * stop in one iteration refactorises that step, and the answer is the same.
 */
BOOST_AUTO_TEST_CASE( newtonKrylovOnANeighboursFactorsMeetsTheDenseAnswer )
{
	CircleBand const band;
	for ( bool symmetric : { false, true } )
	{
		meq::InverseBandProblem const problem = posed( moved( psiDependent( band ), 1.0e-2 ), symmetric );
		// The neighbour's LU priced far above an iteration, so that the derived
		// cap, which follows the measured prices, never binds here.
		auto const neighbour = std::make_shared<meq::InverseBandSolution const>( [ & ]
		{
			meq::InverseBandSolution priced = solvePsiDependent( band, symmetric );
			priced.factorSeconds = 1.0e3;
			priced.krylovIterationSeconds = 1.0e-9;
			return priced;
		}() );
		meq::InverseBandOptions const dense = tangentOptions();
		meq::InverseBandSolution const reference = meq::solveInverseBand( problem, dense, neighbour->radius,
		                                                                  neighbour->z );
		meq::InverseBandOptions krylov = dense;
		krylov.krylovPreconditioner = neighbour;
		double const tolerance = meq::bandStepToleranceFor( meq::defaultAccuracyTarget );
		auto distance = [ & ]( meq::InverseBandSolution const &s, meq::InverseBandSolution const &from )
		{
			double worst = 0.0;
			for ( std::size_t m = 0; m < s.radius.size(); ++m )
				worst = std::max( worst, std::hypot( s.radius[ m ] - from.radius[ m ], s.z[ m ] - from.z[ m ] ) );
			return worst/s.extent;
		};
		meq::InverseBandSolution const s = meq::solveInverseBand( problem, krylov, neighbour->radius, neighbour->z );
		BOOST_TEST_MESSAGE( "Newton-Krylov: " << s.steps.size() << " Newton steps, " << s.krylovIterations
		                    << " GMRES iterations, "
		                    << distance( s, reference ) << " of the extent from the dense answer ("
		                    << reference.steps.size() << " steps), the start " << distance( *neighbour, reference )
		                    << " from it" );
		BOOST_TEST( distance( *neighbour, reference ) > 1.0e3*tolerance );
		BOOST_TEST( distance( s, reference ) <= tolerance );
		BOOST_TEST( s.timings.factorisations == 0u );
		BOOST_TEST( s.krylovRefactorisations == 0u );
		BOOST_TEST( s.krylovIterations > 0u );
		BOOST_TEST( !s.factorsAtAnswer );
		BOOST_TEST( reference.factorsAtAnswer );
		std::size_t const size = 2*s.radius.size();
		std::vector<double> b( size );
		for ( std::size_t m = 0; m < size; ++m )
			b[ m ] = std::cos( 0.37*static_cast<double>( m ) );
		std::vector<double> x( b );
		BOOST_CHECK_THROW( s.solveJacobian( x ), std::logic_error );
		BOOST_CHECK_THROW( s.solveJacobianTransposed( x ), std::logic_error );

		// On demand, at the answer: the tangent is the dense band's, whose
		// factors are the last iterate's, within the step tolerance of it.
		meq::refactorInverseBand( problem, s, dense );
		BOOST_TEST( s.factorsAtAnswer );
		std::vector<double> fromNk( b ), fromDense( b );
		s.solveJacobian( fromNk );
		reference.solveJacobian( fromDense );
		double gap = 0.0, scale = 0.0;
		for ( std::size_t m = 0; m < size; ++m )
		{
			gap = std::max( gap, std::abs( fromNk[ m ] - fromDense[ m ] ) );
			scale = std::max( scale, std::abs( fromDense[ m ] ) );
		}
		BOOST_TEST_MESSAGE( "the refactorised tangent against the dense band's: " << gap/scale );
		BOOST_TEST( gap <= 1.0e3*tolerance*scale );

		// Off the derived cap: one iteration to 1e-12 misses, and the step
		// refactorises.
		krylov.krylovMaxIterations = 1;
		krylov.krylovTolerance = 1.0e-12;
		meq::InverseBandSolution const refactored = meq::solveInverseBand( problem, krylov, neighbour->radius,
		                                                                   neighbour->z );
		BOOST_TEST_MESSAGE( "cap 1: " << refactored.steps.size() << " Newton steps, " << refactored.krylovRefactorisations
		                    << " refactorisations, " << distance( refactored, reference ) << " from the dense answer" );
		BOOST_TEST( refactored.krylovRefactorisations >= 1u );
		BOOST_TEST( refactored.timings.factorisations == refactored.krylovRefactorisations );
		BOOST_TEST( distance( refactored, reference ) <= tolerance );
	}
}

/*
 * GMRES'S CAP FOLLOWS THE MEASURED PRICES (inverseBandKrylovCap()): the ratio
 * of a refactorisation's seconds to an iteration's, rounded up, at most the
 * unknowns, and the seed unknowns/170 before either is measured. A Newton-
 * Krylov band whose preconditioner's LU is priced at nothing refactorises
 * at its first step, and one priced far above an iteration does not; both
 * meet the dense answer, and each reports the prices it measured.
 */
BOOST_AUTO_TEST_CASE( theKrylovCapFollowsTheMeasuredPrices )
{
	BOOST_TEST( meq::inverseBandKrylovCap( 1000, 2.0, 0.1 ) == 20u );
	BOOST_TEST( meq::inverseBandKrylovCap( 1000, 2.05, 0.1 ) == 21u );
	BOOST_TEST( meq::inverseBandKrylovCap( 1000, 1.0e-9, 1.0 ) == 1u );
	BOOST_TEST( meq::inverseBandKrylovCap( 1000, 1.0e3, 1.0e-6 ) == 1000u );
	BOOST_TEST( meq::inverseBandKrylovCap( 1000 ) == 6u );
	BOOST_TEST( meq::inverseBandKrylovCap( 1000, 1.0, 0.0 ) == 6u );
	BOOST_TEST( meq::inverseBandKrylovCap( 33800 ) == 199u );

	CircleBand const band;
	meq::InverseBandProblem const problem = moved( psiDependent( band ), 1.0e-2 );
	meq::InverseBandSolution const base = solvePsiDependent( band );
	BOOST_TEST( base.factorSeconds > 0.0 );
	BOOST_TEST( base.krylovIterationSeconds == 0.0 );
	meq::InverseBandOptions const dense = tangentOptions();
	meq::InverseBandSolution const reference = meq::solveInverseBand( problem, dense, base.radius, base.z );
	double const tolerance = meq::bandStepToleranceFor( meq::defaultAccuracyTarget );
	auto solveAt = [ & ]( double factorSeconds )
	{
		meq::InverseBandSolution priced = base;
		priced.factorSeconds = factorSeconds;
		priced.krylovIterationSeconds = 1.0;
		meq::InverseBandOptions krylov = dense;
		krylov.krylovPreconditioner = std::make_shared<meq::InverseBandSolution const>( std::move( priced ) );
		return meq::solveInverseBand( problem, krylov, base.radius, base.z );
	};
	auto distance = [ & ]( meq::InverseBandSolution const &s )
	{
		double worst = 0.0;
		for ( std::size_t m = 0; m < s.radius.size(); ++m )
			worst = std::max( worst, std::hypot( s.radius[ m ] - reference.radius[ m ], s.z[ m ] - reference.z[ m ] ) );
		return worst/s.extent;
	};
	meq::InverseBandSolution const cheap = solveAt( 1.0e-12 ), dear = solveAt( 1.0e12 );
	BOOST_TEST_MESSAGE( "an LU priced at nothing: " << cheap.krylovRefactorisations << " refactorisations, "
	                    << cheap.krylovIterations << " iterations, prices measured " << cheap.factorSeconds << " s and "
	                    << cheap.krylovIterationSeconds << " s; priced high: " << dear.krylovRefactorisations
	                    << " refactorisations, " << dear.krylovIterations << " iterations" );
	BOOST_TEST( cheap.krylovRefactorisations >= 1u );
	BOOST_TEST( cheap.factorSeconds > 0.0 );
	BOOST_TEST( cheap.factorSeconds != 1.0e-12 );
	BOOST_TEST( dear.krylovRefactorisations == 0u );
	BOOST_TEST( dear.timings.factorisations == 0u );
	BOOST_TEST( dear.krylovIterationSeconds > 0.0 );
	BOOST_TEST( dear.krylovIterationSeconds != 1.0 );
	BOOST_TEST( distance( cheap ) <= tolerance );
	BOOST_TEST( distance( dear ) <= tolerance );
}

/// < bar, E' d > = < E'^T bar, d >, to round-off.
BOOST_AUTO_TEST_CASE( theTangentsTransposeIsItsAdjoint )
{
	CircleBand const band;
	for ( bool symmetric : { false, true } )
	{
		meq::InverseBandProblem const problem = posed( psiDependent( band ), symmetric );
		meq::InverseBandSolution const s = solvePsiDependent( band, symmetric );
		meq::BandDataDirection const d = directionOf( s );
		std::vector<double> dR, dZ;
		meq::inverseBandTangent( problem, s, d, dR, dZ );
		std::vector<double> radiusBar( dR.size() ), zBar( dZ.size() );
		for ( std::size_t m = 0; m < dR.size(); ++m )
		{
			radiusBar[ m ] = std::cos( 0.3*static_cast<double>( m ) );
			zBar[ m ] = std::sin( 0.7*static_cast<double>( m ) + 0.2 );
		}
		meq::BandDataDirection const bar = meq::inverseBandTangentTranspose( problem, s, radiusBar, zBar );
		double left = 0.0, right = 0.0, size = 0.0;
		for ( std::size_t m = 0; m < dR.size(); ++m )
		{
			left += radiusBar[ m ]*dR[ m ] + zBar[ m ]*dZ[ m ];
			size += std::abs( radiusBar[ m ]*dR[ m ] ) + std::abs( zBar[ m ]*dZ[ m ] );
		}
		for ( std::size_t k = 0; k < d.flux.size(); ++k )
			right += bar.flux[ k ]*d.flux[ k ];
		for ( std::size_t k = 0; k < d.source.size(); ++k )
			right += bar.source[ k ]*d.source[ k ];
		right += bar.psiInner*d.psiInner + bar.psiOuter*d.psiOuter;
		BOOST_TEST_MESSAGE( "< bar, E' d > " << left << ", < E'^T bar, d > " << right );
		BOOST_TEST( std::abs( left - right ) <= 4096.0*std::numeric_limits<double>::epsilon()*size );
	}
}

namespace
{
	/// The psi-dependent circle with an odd error in all it is read for: the
	/// flux by 1e-3 R Z, F by 1e-2 Z and the lower end 1e-3 too low.
	meq::InverseBandProblem lopsided( CircleBand const &band )
	{
		meq::InverseBandProblem out = psiDependent( band );
		out.flux = [ flux = out.flux ]( std::vector<double> const &r, std::vector<double> const &z,
		                                std::vector<double> &psi, std::vector<double> &dR, std::vector<double> &dZ )
		{
			flux( r, z, psi, dR, dZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				psi[ m ] += 1.0e-3*r[ m ]*z[ m ];
				dR[ m ] += 1.0e-3*z[ m ];
				dZ[ m ] += 1.0e-3*r[ m ];
			}
		};
		out.source = [ source = out.source ]( std::vector<double> const &psi, std::vector<double> const &sigma,
		                                      std::vector<double> const &r, std::vector<double> const &z,
		                                      std::vector<double> &value, std::vector<double> &dFdR,
		                                      std::vector<double> &dFdZ )
		{
			source( psi, sigma, r, z, value, dFdR, dFdZ );
			for ( std::size_t m = 0; m < r.size(); ++m )
			{
				value[ m ] += 1.0e-2*z[ m ];
				dFdZ[ m ] += 1.0e-2;
			}
		};
		out.lowerEnd = [ end = out.lowerEnd ]( double r, double &z, double &slope )
		{
			end( r, z, slope );
			z -= 1.0e-3;
		};
		return out;
	}

	/// The worst departure of a band from its own image about Z = 0.
	double oddPart( meq::InverseBandSolution const &s )
	{
		std::size_t const ns = s.sigmaAxis.size();
		double worst = 0.0;
		for ( std::size_t i = 0; i < s.psiAxis.size(); ++i )
			for ( std::size_t j = 0; j < ns; ++j )
			{
				std::size_t const m = i*ns + j, image = i*ns + ns - 1 - j;
				worst = std::max( { worst, std::abs( s.radius[ m ] - s.radius[ image ] ), std::abs( s.z[ m ] + s.z[ image ] ),
				                    std::abs( s.jacobian[ m ] - s.jacobian[ image ] ) } );
			}
		return worst;
	}
}

/*
 * A MACHINE ITS OWN IMAGE ABOUT Z = 0 IS SOLVED ON ITS UPPER HALF
 * (upDownSymmetricProblem()), Z = 0 and R_sigma = 0 at sigma = 0. On a circle
 * whose data carry an odd error the whole band carries it too; the half's is
 * its own image to the bit, has half the unknowns, and is the whole band of the
 * same even data, on two sigma domains and on four, from the rays and off the
 * counts' ladder.
 */
BOOST_AUTO_TEST_CASE( aSymmetricBandIsItsUpperHalfAndTheImageToTheBit )
{
	CircleBand const band;
	meq::InverseBandProblem const even = meq::upDownSymmetricProblem( lopsided( band ) );
	meq::InverseBandProblem whole = even;
	whole.upDownSymmetric = false;
	for ( std::size_t domains : { 2u, 4u } )
	for ( bool const elements : { false, true } )
	{
		meq::InverseBandOptions options = tangentOptions();
		options.sigmaDomains = domains;
		if ( elements )
		{
			options.psiBasis = meq::BandPsiBasis::Elements;
			options.psiEdges = { 0.3, 0.7 };
			options.psiNodes = 7;
		}
		std::vector<double> radius, z;
		auto const solved = [ & ]( meq::InverseBandProblem const &problem )
		{
			meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options ),
			                           meq::inverseBandSigmaAxis( options ), rays(), radius, z );
			return meq::solveInverseBand( problem, options, radius, z );
		};
		meq::InverseBandSolution const raw = solved( lopsided( band ) ), reference = solved( whole ),
		                               half = solved( even );
		BOOST_TEST( oddPart( raw ) > 1.0e-4 );
		BOOST_TEST( half.upDownSymmetric );
		BOOST_TEST( !reference.upDownSymmetric );
		BOOST_TEST_REQUIRE( half.radius.size() == reference.radius.size() );
		BOOST_TEST( oddPart( half ) == 0.0 );
		BOOST_TEST( 2*half.timings.unknowns == reference.timings.unknowns );
		BOOST_TEST( 2*half.lastRowScales.size() == reference.lastRowScales.size() );

		std::size_t const ns = half.sigmaAxis.size();
		double apart = 0.0, crossing = 0.0, lengths = 0.0;
		for ( std::size_t m = 0; m < half.radius.size(); ++m )
			apart = std::max( apart, std::hypot( half.radius[ m ] - reference.radius[ m ],
			                                     half.z[ m ] - reference.z[ m ] ) );
		for ( std::size_t i = 0; i < half.psiAxis.size(); ++i )
		{
			lengths = std::max( lengths, std::abs( half.length[ i ] - reference.length[ i ] ) );
			for ( std::size_t j : { ns/2 - 1, ns/2 } )
			{
				BOOST_TEST( half.z[ i*ns + j ] == 0.0 );
				double slope = 0.0;
				for ( std::size_t l = 0; l < ns; ++l )
					slope += half.sigmaAxis.derivative[ j*ns + l ]*half.radius[ i*ns + l ];
				crossing = std::max( crossing, std::abs( slope ) );
			}
		}
		BOOST_TEST_MESSAGE( domains << " domains: the raw data's odd part " << oddPart( raw ) << "; the half's band "
		                    << apart << " m and its lengths " << lengths << " from the whole one's, R_sigma at Z = 0 "
		                    << crossing );
		double const roundOff = 1.0e4*std::numeric_limits<double>::epsilon();
		BOOST_TEST( apart <= roundOff );
		BOOST_TEST( lengths <= roundOff );
		BOOST_TEST( crossing <= roundOff );

		// Under a law that is not even, the same two.
		meq::InverseBandProblem const lawful = meq::upDownSymmetricProblem( CircleLaw().on( band ) );
		meq::InverseBandProblem lawfulWhole = lawful;
		lawfulWhole.upDownSymmetric = false;
		meq::InverseBandSolution const one = solved( lawful ), other = solved( lawfulWhole );
		double between = 0.0;
		for ( std::size_t m = 0; m < one.radius.size(); ++m )
			between = std::max( between, std::hypot( one.radius[ m ] - other.radius[ m ], one.z[ m ] - other.z[ m ] ) );
		BOOST_TEST_MESSAGE( domains << " domains under a law: the half's band " << between << " m from the whole one's" );
		BOOST_TEST( oddPart( one ) == 0.0 );
		BOOST_TEST( between <= roundOff );

		// From a start that is not even: its even part.
		BOOST_TEST( oddPart( meq::solveInverseBand( even, options, raw.radius, raw.z ) ) == 0.0 );
	}
	// The closed form, and the ladder.
	{
		meq::InverseBandProblem const circle = meq::upDownSymmetricProblem( band.problem() );
		meq::InverseBandSolution const s = meq::solveInverseBand( circle, meq::InverseBandOptions(), rays() );
		BOOST_TEST_MESSAGE( "off the ladder, " << s.psiAxis.size() << " x " << s.sigmaAxis.size() << ": "
		                    << errorOf( band, s ) << " from the closed form" );
		BOOST_TEST( s.upDownSymmetric );
		BOOST_TEST( oddPart( s ) == 0.0 );
		BOOST_TEST( errorOf( band, s ) <= meq::defaultAccuracyTarget );
	}
	// In single working precision, to its own few epsilon.
	{
		meq::InverseBandOptions options = tangentOptions();
		options.psiNodes = 17;
		options.sigmaNodes = 17;
		options.precision = meq::BandPrecision::Single;
		options.stepTolerance = 1.0e-5;
		meq::InverseBandProblem const circle = meq::upDownSymmetricProblem( band.problem() );
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( circle, meq::inverseBandPsiAxis( circle, options ),
		                           meq::inverseBandSigmaAxis( options ), rays(), radius, z );
		meq::InverseBandSolution const s = meq::solveInverseBand( circle, options, radius, z );
		double const epsilon = std::numeric_limits<float>::epsilon();
		BOOST_TEST_MESSAGE( "single: " << errorOf( band, s )/epsilon << " epsilon from the closed form" );
		BOOST_TEST( oddPart( s ) == 0.0 );
		BOOST_TEST( errorOf( band, s ) <= 16.0*epsilon );
	}
	// One domain has no interface at sigma = 0 to halve it at.
	meq::InverseBandOptions one = tangentOptions();
	one.sigmaDomains = 1;
	std::vector<double> radius, z;
	meq::inverseBandWarmStart( whole, meq::inverseBandPsiAxis( whole, one ), meq::inverseBandSigmaAxis( one ), rays(),
	                           radius, z );
	BOOST_CHECK_THROW( meq::solveInverseBand( even, one, radius, z ), std::invalid_argument );
}

/// The upper half's Jacobian, its midplane rows with it, is the residual's
/// central difference: linear in those rows, so to round-off, and second order
/// in the rest.
BOOST_AUTO_TEST_CASE( theUpperHalfsJacobianIsTheResidualsCentralDifference )
{
	CircleBand const band;
	// With F alone, and under a law that is not even in z; on one psi domain,
	// and on two elements, whose interface line meets the midplane.
	for ( bool const underLaw : { false, true } )
	for ( bool const elements : { false, true } )
	{
		meq::InverseBandProblem const problem = meq::upDownSymmetricProblem( underLaw ? CircleLaw().on( band ) : lopsided( band ) );
		double const across = problem.psiOuter - problem.psiInner;
		meq::BandAxis const psiAxis = elements
			? meq::chebyshevElementsAxis( { problem.psiInner, problem.psiInner + 0.4*across, problem.psiOuter }, 4 )
			: meq::chebyshevAxis( 5, problem.psiInner, problem.psiOuter );
		meq::BandAxis const sigmaAxis = meq::inverseBandUpperHalf( meq::chebyshevDomainsAxis( 4, 5, -1.0, 1.0 ) );
		BOOST_TEST_REQUIRE( sigmaAxis.size() == 10u );
		BOOST_TEST( sigmaAxis.nodes.front() == 0.0 );
		std::vector<double> radius, z;
		band.exactAt( psiAxis, sigmaAxis, radius, z );
		for ( std::size_t m = 0; m < radius.size(); ++m )
		{
			radius[ m ] += 2.0e-3*std::sin( 3.0*double( m ) );
			z[ m ] += 2.0e-3*std::cos( 5.0*double( m ) );
		}
		std::vector<double> residual, jacobian;
		meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
		std::size_t const size = residual.size(), n = size/2;
		std::vector<double> gaps;
		for ( double const h : { 1.0e-4, 1.0e-5, 1.0e-6 } )
		{
			double worst = 0.0;
			for ( std::size_t col = 0; col < size; ++col )
			{
				std::vector<double> rp = radius, zp = z, rm = radius, zm = z, plus, minus;
				( col < n ? rp[ col ] : zp[ col - n ] ) += h;
				( col < n ? rm[ col ] : zm[ col - n ] ) -= h;
				meq::inverseBandResidual( problem, psiAxis, sigmaAxis, rp, zp, plus );
				meq::inverseBandResidual( problem, psiAxis, sigmaAxis, rm, zm, minus );
				for ( std::size_t row = 0; row < size; ++row )
				{
					double rowScale = 0.0;
					for ( std::size_t c = 0; c < size; ++c )
						rowScale = std::max( rowScale, std::abs( jacobian[ row*size + c ] ) );
					worst = std::max( worst, std::abs( ( plus[ row ] - minus[ row ] )/( 2.0*h )
					                                   - jacobian[ row*size + col ] )/rowScale );
				}
			}
			BOOST_TEST_MESSAGE( "the upper half" << ( underLaw ? " under a law" : "" )
			                    << ( elements ? " on elements" : "" ) << ", h = " << h << ": " << worst );
			gaps.push_back( worst );
		}
		BOOST_TEST( gaps[ 0 ]/gaps[ 1 ] >= 50.0 );
		BOOST_TEST( gaps[ 1 ]/gaps[ 2 ] >= 50.0 );
		BOOST_TEST( gaps[ 2 ] <= 1.0e-6 );
		// Each line's midplane rows: R_sigma, and Z. An interface's right
		// line holds the left's nodes instead.
		std::size_t const ns = sigmaAxis.size();
		for ( std::size_t i = 0; i < psiAxis.size(); ++i )
		{
			if ( !psiAxis.interfaces.empty() && i == psiAxis.interfaces[ 0 ] + 1 )
				continue;
			double slope = 0.0;
			for ( std::size_t l = 0; l < ns; ++l )
				slope += sigmaAxis.derivative[ l ]*radius[ i*ns + l ];
			BOOST_TEST( std::abs( residual[ i*ns ] - slope ) <= 1.0e-13 );
			BOOST_TEST( residual[ n + i*ns ] == z[ i*ns ] );
		}
	}
}

namespace
{
	/// Points across the circle band, by the closed form at ( psi, sigma ).
	void coordinatePoints( CircleBand const &band, std::vector<double> &psi, std::vector<double> &sigma,
	                       std::vector<double> &radius, std::vector<double> &z )
	{
		double const a = band.psiOf( band.innerRadius ), b = band.psiOf( band.outerRadius );
		for ( double fraction : { 0.03, 0.2, 0.5, 0.85, 0.97 } )
			for ( double s : { -0.97, -0.6, -0.1, 0.0, 0.35, 0.8, 0.99 } )
			{
				psi.push_back( a + fraction*( b - a ) );
				sigma.push_back( s );
				double r = 0.0, zz = 0.0;
				band.exact( psi.back(), s, r, zz );
				radius.push_back( r );
				z.push_back( zz );
			}
	}
}

/*
 * A POINT'S BAND COORDINATES ARE THE CLOSED FORM'S (MC-7): ( psi, sigma ) of
 * points placed by the circle's own map come back to the band's truncation
 * at 17 x 13 on two domains, and the band's map at them returns the points to
 * Newton's tolerance, a thousandth of the target of the extent. Off the
 * defaults, a looser target stops Newton sooner and still lands within it.
 * A point outside the band is refused by name.
 */
BOOST_AUTO_TEST_CASE( aPointsBandCoordinatesAreTheClosedForm )
{
	CircleBand const band;
	meq::InverseBandSolution const s = solveCircle( band, 17, 13, meq::BandPrecision::Double, 0.0, 2 );
	std::vector<double> psi, sigma, radius, z;
	coordinatePoints( band, psi, sigma, radius, z );
	double const width = s.psiAxis.nodes.back() - s.psiAxis.nodes.front();
	for ( double target : { meq::defaultAccuracyTarget, 1.0e-4 } )
	{
		meq::BandCoordinates const at = meq::bandCoordinatesAt( s, radius, z, target );
		double worstPsi = 0.0, worstSigma = 0.0, worstPoint = 0.0;
		for ( std::size_t p = 0; p < psi.size(); ++p )
		{
			worstPsi = std::max( worstPsi, std::abs( at.psi[ p ] - psi[ p ] )/width );
			worstSigma = std::max( worstSigma, std::abs( at.sigma[ p ] - sigma[ p ] ) );
			double r = 0.0, zz = 0.0;
			s.at( at.psi[ p ], at.sigma[ p ], r, zz );
			worstPoint = std::max( worstPoint, std::hypot( r - radius[ p ], zz - z[ p ] ) );
		}
		BOOST_TEST_MESSAGE( "target " << target << ": psi " << worstPsi << " of the width, sigma " << worstSigma
		                              << ", the map back at the points " << worstPoint << " m" );
		BOOST_TEST( worstPsi <= target );
		BOOST_TEST( worstSigma <= target );
		BOOST_TEST( worstPoint <= 1.0e-3*target );
	}
	BOOST_CHECK_THROW( meq::bandCoordinatesAt( s, { band.centre + 0.3 }, { 0.0 } ), std::domain_error );
	BOOST_CHECK_THROW( meq::bandCoordinatesAt( s, { band.centre + 0.7 }, { 0.6 } ), std::domain_error );
}

/*
 * THE COORDINATES' TANGENT AT FIXED ( R, Z ) IS THEIR CENTRAL DIFFERENCE: the
 * band's data moved as in theTangentIsTheCentralDifference, the band re-solved
 * at its frozen counts, the same points' coordinates found again, and
 * ( +e - -e )/2e against BandCoordinatesTangent::apply(); its transpose by the
 * dot-product test.
 */
BOOST_AUTO_TEST_CASE( theCoordinatesTangentIsTheCentralDifference )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = psiDependent( band );
	meq::InverseBandSolution const s = solvePsiDependent( band );
	std::vector<double> psi, sigma, radius, z;
	coordinatePoints( band, psi, sigma, radius, z );
	meq::BandCoordinates const at = meq::bandCoordinatesAt( s, radius, z );
	meq::BandCoordinatesTangent const tangent( problem, s, at );
	meq::BandDataDirection const d = directionOf( s );
	meq::BandCoordinates const exact = tangent.apply( d );
	double const width = s.psiAxis.nodes.back() - s.psiAxis.nodes.front();
	// Central differences at 2e and e and their Richardson extrapolation,
	// truncation e^4, bounded by the band's step tolerance, the kept LU's
	// accuracy, as theFamilysTangentIsTheCentralDifference.
	std::vector<meq::BandCoordinates> central;
	double const base = 1.0e-3;
	for ( double e : { 2.0*base, base } )
	{
		meq::BandCoordinates sides[ 2 ];
		for ( int side : { 0, 1 } )
		{
			double const step = side == 0 ? e : -e;
			meq::InverseBandSolution const solved = meq::solveInverseBand( moved( problem, step ), tangentOptions(),
			                                                               s.radius, s.z );
			sides[ side ] = meq::bandCoordinatesAt( solved, radius, z );
		}
		meq::BandCoordinates difference;
		for ( std::size_t p = 0; p < radius.size(); ++p )
		{
			difference.psi.push_back( ( sides[ 0 ].psi[ p ] - sides[ 1 ].psi[ p ] )/( 2.0*e ) );
			difference.sigma.push_back( ( sides[ 0 ].sigma[ p ] - sides[ 1 ].sigma[ p ] )/( 2.0*e ) );
		}
		central.push_back( difference );
	}
	double worst = 0.0;
	for ( bool psiPart : { true, false } )
	{
		double scale = 0.0, coarse = 0.0, fine = 0.0, extrapolated = 0.0;
		for ( std::size_t p = 0; p < radius.size(); ++p )
		{
			double const x = psiPart ? exact.psi[ p ] : exact.sigma[ p ];
			double const c0 = psiPart ? central[ 0 ].psi[ p ] : central[ 0 ].sigma[ p ];
			double const c1 = psiPart ? central[ 1 ].psi[ p ] : central[ 1 ].sigma[ p ];
			scale = std::max( scale, std::abs( x ) );
			coarse = std::max( coarse, std::abs( c0 - x ) );
			fine = std::max( fine, std::abs( c1 - x ) );
			extrapolated = std::max( extrapolated, std::abs( ( 4.0*c1 - c0 )/3.0 - x ) );
		}
		BOOST_TEST_MESSAGE( ( psiPart ? "d psi" : "d sigma" ) << ": scale " << scale << " (the width " << width
		                    << "); central at 2e " << coarse/scale << ", at e " << fine/scale << ", Richardson "
		                    << extrapolated/scale );
		worst = std::max( worst, extrapolated/scale );
	}
	BOOST_TEST( worst <= 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget ) );

	// < bar, C' d > = < C'^T bar, d >.
	meq::BandCoordinates bar;
	for ( std::size_t p = 0; p < radius.size(); ++p )
	{
		bar.psi.push_back( std::cos( 0.3*static_cast<double>( p ) ) );
		bar.sigma.push_back( std::sin( 0.7*static_cast<double>( p ) + 0.2 ) );
	}
	meq::BandDataDirection const dataBar = tangent.applyTransposed( bar );
	double left = 0.0, size = 0.0, right = dataBar.psiInner*d.psiInner + dataBar.psiOuter*d.psiOuter;
	for ( std::size_t p = 0; p < radius.size(); ++p )
	{
		left += bar.psi[ p ]*exact.psi[ p ] + bar.sigma[ p ]*exact.sigma[ p ];
		size += std::abs( bar.psi[ p ]*exact.psi[ p ] ) + std::abs( bar.sigma[ p ]*exact.sigma[ p ] );
	}
	for ( std::size_t k = 0; k < d.flux.size(); ++k )
		right += dataBar.flux[ k ]*d.flux[ k ];
	for ( std::size_t k = 0; k < d.source.size(); ++k )
		right += dataBar.source[ k ]*d.source[ k ];
	BOOST_TEST_MESSAGE( "< bar, C' d > " << left << ", < C'^T bar, d > " << right );
	BOOST_TEST( std::abs( left - right ) <= 4096.0*std::numeric_limits<double>::epsilon()*size );
}

/// The options off their defaults, and the refusals.
BOOST_AUTO_TEST_CASE( theOptionsTakeEffectAndTheRefusalsNameTheirCause )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	// The default sigma axis is two domains split at the midplane.
	{
		meq::InverseBandOptions defaults;
		defaults.sigmaNodes = 9;
		meq::BandAxis const axis = meq::inverseBandSigmaAxis( defaults );
		BOOST_TEST( axis.interfaces.size() == 1u );
		BOOST_TEST( axis.size() == 18u );
		BOOST_TEST( axis.nodes[ 8 ] == 0.0 );
	}

	meq::InverseBandOptions options;
	options.psiNodes = 13;
	options.sigmaNodes = 16;
	options.sigmaDomains = 1;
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

	// A source and a law state F twice; and a law's band has no tangent.
	{
		meq::InverseBandProblem const law = CircleLaw().on( band );
		meq::InverseBandProblem both = law;
		both.source = problem.source;
		BOOST_CHECK_THROW( meq::solveInverseBand( both, options, radius, z ), std::invalid_argument );
		meq::InverseBandSolution const under = meq::solveInverseBand( law, options, radius, z );
		std::vector<double> byR, byZ;
		BOOST_CHECK_THROW( meq::inverseBandTangent( law, under, meq::BandDataDirection(), byR, byZ ), std::invalid_argument );
	}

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

/*
 * THE LADDER STOPS ON WHAT IT DELIVERS (InverseBandOptions::delivered,
 * MEASUREMENTS.md M-663): handed the answer at fixed ( psi, sigma ) points
 * as its delivered quantities, the counts' ladder ends where those points
 * meet the closed form to the target asked, at two targets off the default
 * (1e-4 and 1e-9), the tighter on at least as many nodes; each rung past the
 * first records its change. The tails' stop at 1e-9 is printed beside it.
 */
BOOST_AUTO_TEST_CASE( theLadderStopsWhereTheDeliveredQuantitiesMeetTheTarget )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	std::vector<std::pair<double, double>> samples;
	for ( double t : { 0.0, 0.13, 0.5, 0.87, 1.0 } )
		for ( double sigma : { -1.0, -0.4, 0.3, 1.0 } )
			samples.push_back( { problem.psiInner + t*( problem.psiOuter - problem.psiInner ), sigma } );
	auto delivered = [ & ]( meq::InverseBandSolution const &solution )
	{
		std::vector<std::vector<double>> groups( 2 );
		for ( auto const &[ psi, sigma ] : samples )
		{
			double r = 0.0, z = 0.0;
			solution.at( psi, sigma, r, z );
			groups[ 0 ].push_back( r );
			groups[ 1 ].push_back( z );
		}
		return groups;
	};
	// The worst sample's distance from the closed form, relative to the
	// largest |R| among them (what the delivered change is relative to).
	auto missOf = [ & ]( meq::InverseBandSolution const &solution )
	{
		std::vector<std::vector<double>> const got = delivered( solution );
		double worst = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < samples.size(); ++i )
		{
			double r = 0.0, z = 0.0;
			band.exact( samples[ i ].first, samples[ i ].second, r, z );
			worst = std::max( { worst, std::abs( got[ 0 ][ i ] - r ), std::abs( got[ 1 ][ i ] - z ) } );
			scale = std::max( scale, std::abs( r ) );
		}
		return worst/scale;
	};
	std::size_t looseNodes = 0;
	for ( double target : { 1.0e-4, 1.0e-9 } )
	{
		meq::InverseBandOptions options;
		options.sigmaDomains = 1;
		options.accuracyTarget = target;
		options.delivered = delivered;
		meq::InverseBandSolution const solution = meq::solveInverseBand( problem, options, rays() );
		double const miss = missOf( solution );
		std::size_t const nodes = solution.psiAxis.size()*solution.sigmaAxis.size();
		BOOST_TEST_MESSAGE( "target " << target << ": " << solution.rungs.back().psiNodes << " x "
		                    << solution.rungs.back().sigmaNodes << ", miss " << miss );
		BOOST_TEST( miss <= target );
		BOOST_TEST_REQUIRE( solution.rungs.size() >= 2u );
		BOOST_TEST( std::isnan( solution.rungs.front().deliveredChange ) );
		for ( std::size_t i = 1; i < solution.rungs.size(); ++i )
			BOOST_TEST( std::isfinite( solution.rungs[ i ].deliveredChange ) );
		if ( looseNodes > 0 )
			BOOST_TEST( nodes >= looseNodes );
		looseNodes = nodes;
	}
	// A smaller share asks more of the same target: at 1e-4 with a
	// thousandth in place of the tenth, the ladder runs at least as far.
	{
		meq::InverseBandOptions options;
		options.sigmaDomains = 1;
		options.accuracyTarget = 1.0e-4;
		options.delivered = delivered;
		meq::InverseBandSolution const tenth = meq::solveInverseBand( problem, options, rays() );
		options.deliveredShare = 1.0e-3;
		meq::InverseBandSolution const thousandth = meq::solveInverseBand( problem, options, rays() );
		BOOST_TEST_MESSAGE( "share 1e-3 at 1e-4: " << thousandth.rungs.back().psiNodes << " x "
		                    << thousandth.rungs.back().sigmaNodes << ", miss " << missOf( thousandth ) );
		BOOST_TEST( thousandth.psiAxis.size()*thousandth.sigmaAxis.size()
		            >= tenth.psiAxis.size()*tenth.sigmaAxis.size() );
		BOOST_TEST( missOf( thousandth ) <= 1.0e-3*1.0e-4 );
	}
	// A met stop records nothing unmet.
	{
		meq::InverseBandOptions met;
		met.sigmaDomains = 1;
		met.accuracyTarget = 1.0e-4;
		met.delivered = delivered;
		meq::InverseBandSolution const solution = meq::solveInverseBand( problem, met, rays() );
		BOOST_TEST( solution.unmetDeliveredChange == 0.0 );
	}
	// THE CAP STOPS THE LADDER UNMET, AND IT SAYS SO: a target no count up to
	// the cap reaches (1e-13 under a cap of 17) records the last change, above
	// the tolerance, and where in the delivered groups it was largest.
	{
		meq::InverseBandOptions capped;
		capped.sigmaDomains = 1;
		capped.accuracyTarget = 1.0e-13;
		capped.maxNodes = 17;
		capped.delivered = delivered;
		meq::InverseBandSolution const solution = meq::solveInverseBand( problem, capped, rays() );
		BOOST_TEST( solution.psiAxis.size() <= 17u );
		BOOST_TEST( solution.unmetDeliveredChange > solution.deliveredTolerance );
		BOOST_TEST( solution.deliveredTolerance > 0.0 );
		BOOST_TEST( solution.unmetGroup < 2u );
		BOOST_TEST( solution.unmetGroupSize == samples.size() );
		BOOST_TEST( solution.unmetEntry < samples.size() );
	}
	/*
	 * A DIRECTION HELD AT THE CAP HOLDS THE OTHER: its last change is what the
	 * band misses by, whatever the other's count. Delivered quantities whose
	 * error is told by the counts: psi's falls as 1/n, a kink's, and sigma's
	 * spectrally, so psi ends at its cap with 0.03 to go and sigma, its next
	 * change foreseen far under that, stops short of it. Falling as slowly as psi, or
	 * with one change to foresee from, sigma goes on to the cap.
	 */
	{
		auto const endsAt = [ & ]( std::function<double( double )> const &ofSigma, std::size_t start )
		{
			meq::InverseBandOptions held;
			held.sigmaDomains = 1;
			held.accuracyTarget = 1.0e-9;
			held.startNodes = start;
			held.maxNodes = 33;
			held.delivered = [ & ]( meq::InverseBandSolution const &solution )
			{
				return std::vector<std::vector<double>>{
					{ 1.0 + 1.0/static_cast<double>( solution.psiAxis.size() )
					  + ofSigma( static_cast<double>( solution.sigmaAxis.size() ) ) } };
			};
			meq::InverseBandSolution const solution = meq::solveInverseBand( problem, held, rays() );
			BOOST_TEST( solution.rungs.back().psiNodes == 33u );
			BOOST_TEST( solution.unmetDeliveredChange > solution.deliveredTolerance );
			return solution.rungs.back().sigmaNodes;
		};
		BOOST_TEST( endsAt( []( double n ) { return std::exp( -n ); }, 5 ) < 33u );
		BOOST_TEST( endsAt( []( double n ) { return 1.0/n; }, 5 ) == 33u );
		BOOST_TEST( endsAt( []( double n ) { return std::exp( -n ); }, 17 ) == 33u );
	}
	// The tails' stop at the same tight target, for the record.
	meq::InverseBandOptions tails;
	tails.sigmaDomains = 1;
	tails.accuracyTarget = 1.0e-9;
	meq::InverseBandSolution const byTails = meq::solveInverseBand( problem, tails, rays() );
	BOOST_TEST_MESSAGE( "tails at 1e-9: " << byTails.rungs.back().psiNodes << " x " << byTails.rungs.back().sigmaNodes
	                    << ", miss " << missOf( byTails ) );
}

/*
 * ELEMENTS IN PSI (INVERSE-EQUILIBRIUM-PLAN.md, *Elements in psi: the
 * prototype*): an element axis on the closed form, each case against the
 * same closed form as the Chebyshev axis's.
 */
namespace
{
	/// The circle's problem with kinks at @a fractions of the band, each of
	/// infinite size: element edges whatever the threshold.
	meq::InverseBandProblem kinkedAt( CircleBand const &band, std::vector<double> const &fractions )
	{
		meq::InverseBandProblem problem = band.problem();
		for ( double t : fractions )
			problem.psiKinks.push_back( { problem.psiInner + t*( problem.psiOuter - problem.psiInner ),
			                              std::numeric_limits<double>::infinity() } );
		return problem;
	}

	meq::InverseBandOptions elementOptions( std::size_t psiNodes, std::size_t sigmaNodes, std::size_t sigmaDomains = 1 )
	{
		meq::InverseBandOptions options;
		options.psiBasis = meq::BandPsiBasis::Elements;
		options.psiElements = 1;   // the kinks' edges alone
		options.psiNodes = psiNodes;
		options.sigmaNodes = sigmaNodes;
		options.sigmaDomains = sigmaDomains;
		return options;
	}

	meq::InverseBandSolution solveFromRays( meq::InverseBandProblem const &problem, meq::InverseBandOptions const &options )
	{
		std::vector<double> radius, z;
		meq::inverseBandWarmStart( problem, meq::inverseBandPsiAxis( problem, options ),
		                           meq::inverseBandSigmaAxis( options ), rays(), radius, z );
		return meq::solveInverseBand( problem, options, radius, z );
	}
}

/*
 * THE ELEMENTS' AXIS AND EDGES: each element differentiates every polynomial
 * of its degree, the interfaces duplicated; a kink is an edge where its size
 * passes the threshold (the accuracy target by default) and not on a band
 * edge; the splits grade the two edge elements at the ratio's powers; a
 * Hermite table's kink is its second derivative's jump over its largest
 * slope, zero on a table that is one cubic.
 */
BOOST_AUTO_TEST_CASE( theElementsAxisAndEdgesFollowTheKinks )
{
	meq::BandAxis const axis = meq::chebyshevElementsAxis( { 0.2, 0.5, 1.1 }, 5 );
	BOOST_TEST_REQUIRE( axis.size() == 10u );
	BOOST_TEST_REQUIRE( axis.interfaces.size() == 1u );
	BOOST_TEST( axis.interfaces[ 0 ] == 4u );
	BOOST_TEST( axis.nodes[ 4 ] == 0.5 );
	BOOST_TEST( axis.nodes[ 5 ] == 0.5 );
	double worst = 0.0;
	for ( std::size_t i = 0; i < axis.size(); ++i )
	{
		double d = 0.0;
		for ( std::size_t k = 0; k < axis.size(); ++k )
			d += axis.derivative[ i*axis.size() + k ]*std::pow( axis.nodes[ k ], 4 );
		worst = std::max( worst, std::abs( d - 4.0*std::pow( axis.nodes[ i ], 3 ) ) );
	}
	BOOST_TEST( worst <= 1.0e-12 );
	BOOST_CHECK_THROW( meq::chebyshevElementsAxis( { 0.0, 0.5, 0.4 }, 5 ), std::invalid_argument );

	meq::InverseBandProblem problem;
	problem.psiInner = 2.0;
	problem.psiOuter = 1.0;   // descending
	{
		// THE EDGES GIVEN are all of them, whatever the kinks say.
		meq::InverseBandProblem kinked = problem;
		kinked.psiKinks.push_back( { 1.5, std::numeric_limits<double>::infinity() } );
		meq::InverseBandOptions given;
		given.psiBasis = meq::BandPsiBasis::Elements;
		given.psiEdges = { 0.25, 0.75 };
		given.psiEdgeSplits = 2;
		BOOST_TEST( meq::inverseBandPsiEdges( kinked, given ) == ( std::vector<double>{ 2.0, 1.75, 1.25, 1.0 } ),
		            boost::test_tools::per_element() );
		for ( std::vector<double> const &refused : { std::vector<double>{ 0.0, 0.5 }, { 0.5, 0.5 }, { 0.6, 0.4 }, { 0.5, 1.0 } } )
		{
			given.psiEdges = refused;
			BOOST_CHECK_THROW( meq::inverseBandPsiEdges( kinked, given ), std::invalid_argument );
		}
	}
	problem.psiKinks = { { 1.75, 1.0 }, { 1.5, 1.0e-6 }, { 2.0, 1.0 }, { 0.5, 1.0 } };
	meq::InverseBandOptions options;
	options.accuracyTarget = 1.0e-4;
	options.psiElements = 1;
	std::vector<double> edges = meq::inverseBandPsiEdges( problem, options );
	BOOST_TEST( edges == ( std::vector<double>{ 2.0, 1.75, 1.0 } ), boost::test_tools::per_element() );
	options.kinkThreshold = 1.0e-7;
	edges = meq::inverseBandPsiEdges( problem, options );
	BOOST_TEST( edges == ( std::vector<double>{ 2.0, 1.75, 1.5, 1.0 } ), boost::test_tools::per_element() );
	options.kinkThreshold = 0.0;
	options.psiEdgeSplits = 2;
	options.psiEdgeRatio = 0.25;
	edges = meq::inverseBandPsiEdges( problem, options );
	// The inner element [ 2, 1.75 ] at 1/4 and 1/16, the outer [ 1.75, 1 ] likewise.
	std::vector<double> const graded{ 2.0, 2.0 - 0.25/16.0, 2.0 - 0.25/4.0, 1.75, 1.0 + 0.75/4.0, 1.0 + 0.75/16.0, 1.0 };
	BOOST_TEST_REQUIRE( edges.size() == graded.size() );
	for ( std::size_t e = 0; e < edges.size(); ++e )
		BOOST_TEST( std::abs( edges[ e ] - graded[ e ] ) <= 1.0e-15 );

	// The equal elements: derived ( 65 - 1 )/( 9 - 1 ) = 8, and off the
	// default 4, the edge at 1/4 dropped for the kink within 1/16 of it.
	meq::InverseBandProblem unit;
	unit.psiInner = 0.0;
	unit.psiOuter = 1.0;
	meq::InverseBandOptions equal;
	edges = meq::inverseBandPsiEdges( unit, equal );
	BOOST_TEST_REQUIRE( edges.size() == 9u );
	for ( std::size_t e = 0; e < edges.size(); ++e )
		BOOST_TEST( std::abs( edges[ e ] - double( e )/8.0 ) <= 1.0e-15 );
	unit.psiKinks = { { 0.26, 1.0 } };
	equal.psiElements = 4;
	edges = meq::inverseBandPsiEdges( unit, equal );
	BOOST_TEST( edges == ( std::vector<double>{ 0.0, 0.26, 0.5, 0.75, 1.0 } ), boost::test_tools::per_element() );

	// f = x^2, plus c ( x - 1/2 )^2 past 1/2: f'' jumps by 2 c at 1/2.
	double const c = 0.3;
	std::vector<double> x{ 0.0, 0.25, 0.5, 0.75, 1.0 }, f, s;
	for ( double a : x )
	{
		f.push_back( a*a + ( a > 0.5 ? c*( a - 0.5 )*( a - 0.5 ) : 0.0 ) );
		s.push_back( 2.0*a + ( a > 0.5 ? 2.0*c*( a - 0.5 ) : 0.0 ) );
	}
	std::vector<meq::BandKink> const kinks = meq::hermiteTableKinks( x, f, s, 1.0, -2.0 );
	BOOST_TEST_REQUIRE( kinks.size() == 3u );
	double const steepest = 2.0 + 2.0*c*0.5;
	BOOST_TEST( std::abs( kinks[ 1 ].size - 2.0*c/steepest ) <= 1.0e-12 );
	BOOST_TEST( std::abs( kinks[ 1 ].psi - 0.0 ) <= 1.0e-15 );
	BOOST_TEST( kinks[ 0 ].size <= 1.0e-12 );
	BOOST_TEST( kinks[ 2 ].size <= 1.0e-12 );
}

/*
 * THE ELEMENTS' JACOBIAN IS THE RESIDUAL'S CENTRAL DIFFERENCE, interface rows
 * included, on two and three elements and one and two sigma domains; and the
 * line-window layout holds every nonzero of the dense matrix, so a row of an
 * element touches nothing outside its window.
 */
BOOST_AUTO_TEST_CASE( theElementsJacobianIsTheResidualsCentralDifference )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	double const a = problem.psiInner, b = problem.psiOuter;
	for ( std::vector<double> const &edges : { std::vector<double>{ a, a + 0.4*( b - a ), b },
	                                           std::vector<double>{ a, a + 0.3*( b - a ), a + 0.7*( b - a ), b } } )
		for ( std::size_t domains : { 1u, 2u } )
		{
			meq::BandAxis const psiAxis = meq::chebyshevElementsAxis( edges, 4 );
			meq::BandAxis const sigmaAxis = meq::chebyshevDomainsAxis( domains, 6, -1.0, 1.0 );
			std::vector<double> radius, z;
			band.exactAt( psiAxis, sigmaAxis, radius, z );
			for ( std::size_t m = 0; m < radius.size(); ++m )
			{
				radius[ m ] += 2.0e-3*std::sin( 3.0*double( m ) );
				z[ m ] += 2.0e-3*std::cos( 5.0*double( m ) );
			}
			std::vector<double> residual, jacobian;
			meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
			std::size_t const size = residual.size(), n = size/2;
			meq::BandJacobianLayout const layout = meq::bandJacobianLayout( psiAxis, sigmaAxis.size() );
			BOOST_TEST( !layout.dense() );
			std::size_t outside = 0;
			for ( std::size_t row = 0; row < size; ++row )
				for ( std::size_t col = 0; col < size; ++col )
					if ( jacobian[ row*size + col ] != 0.0 && layout.at( row, col ) == layout.entries() )
						++outside;
			BOOST_TEST( outside == 0u );
			std::vector<double> gaps;
			for ( double const h : { 1.0e-4, 1.0e-5, 1.0e-6 } )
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
				BOOST_TEST_MESSAGE( edges.size() - 1 << " elements x " << domains << " domains, h = " << h
				                    << ": worst entry against its central difference " << worst );
				gaps.push_back( worst );
			}
			BOOST_TEST( gaps[ 0 ]/gaps[ 1 ] >= 50.0 );
			BOOST_TEST( gaps[ 1 ]/gaps[ 2 ] >= 50.0 );
			BOOST_TEST( gaps[ 2 ] <= 1.0e-6 );
		}
}

/*
 * THE ELEMENTS' LU IS THE DENSE LU: on the Jacobian off the answer, packed
 * into its line windows, J x = J v and J^T x = J^T v give v back to the dense
 * LU's own accuracy, on two and four elements, one and two sigma domains,
 * and the same bits on one thread and three.
 */
BOOST_AUTO_TEST_CASE( theElementsLUSolvesAsTheDenseLUDoes )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	double const a = problem.psiInner, b = problem.psiOuter;
	for ( std::size_t elements : { 2u, 4u } )
		for ( std::size_t domains : { 1u, 2u } )
		{
			std::vector<double> edges;
			for ( std::size_t e = 0; e <= elements; ++e )
				edges.push_back( a + ( b - a )*double( e )/double( elements ) );
			meq::BandAxis const psiAxis = meq::chebyshevElementsAxis( edges, 6 );
			meq::BandAxis const sigmaAxis = meq::chebyshevDomainsAxis( domains, 9, -1.0, 1.0 );
			std::vector<double> radius, z;
			band.exactAt( psiAxis, sigmaAxis, radius, z );
			for ( std::size_t m = 0; m < radius.size(); ++m )
				radius[ m ] += 1.0e-3*std::sin( 3.0*double( m ) );
			std::vector<double> residual, jacobian;
			meq::inverseBandResidual( problem, psiAxis, sigmaAxis, radius, z, residual, &jacobian );
			std::size_t const size = residual.size();
			meq::BandJacobianLayout const layout = meq::bandJacobianLayout( psiAxis, sigmaAxis.size() );
			std::vector<double> v( size ), forward( size, 0.0 ), backward( size, 0.0 );
			for ( std::size_t m = 0; m < size; ++m )
				v[ m ] = std::sin( 0.37*double( m ) + 0.1 );
			for ( std::size_t row = 0; row < size; ++row )
				for ( std::size_t col = 0; col < size; ++col )
				{
					forward[ row ] += jacobian[ row*size + col ]*v[ col ];
					backward[ col ] += jacobian[ row*size + col ]*v[ row ];
				}
			std::vector<std::vector<double>> answers;
			for ( std::size_t threads : { 1u, 3u } )
			{
				meq::BandMatrix packed( layout.entries(), 0.0 );
				for ( std::size_t row = 0; row < size; ++row )
					for ( std::size_t col = 0; col < size; ++col )
						if ( std::size_t const at = layout.at( row, col ); at < layout.entries() )
							packed[ at ] = jacobian[ row*size + col ];
				std::unique_ptr<meq::BandDenseSolver> lu = meq::elementsDenseSolver( psiAxis, layout, threads );
				lu->factor( size, std::move( packed ) );
				std::vector<double> x = forward, y = backward;
				lu->solve( x.data() );
				lu->solveTransposed( y.data() );
				double worstX = 0.0, worstY = 0.0;
				for ( std::size_t m = 0; m < size; ++m )
				{
					worstX = std::max( worstX, std::abs( x[ m ] - v[ m ] ) );
					worstY = std::max( worstY, std::abs( y[ m ] - v[ m ] ) );
				}
				BOOST_TEST_MESSAGE( elements << " elements x " << domains << " domains, " << threads
				                    << " threads: J^-1 J v - v " << worstX << ", J^-T J^T v - v " << worstY );
				BOOST_TEST( worstX <= 1.0e-9 );
				BOOST_TEST( worstY <= 1.0e-9 );
				x.insert( x.end(), y.begin(), y.end() );
				answers.push_back( x );
			}
			BOOST_TEST( answers[ 0 ] == answers[ 1 ], boost::test_tools::per_element() );
		}
	meq::BandAxis const one = meq::chebyshevAxis( 9, a, b );
	BOOST_CHECK_THROW( meq::elementsDenseSolver( one, meq::bandJacobianLayout( one, 5 ), 1 ), std::invalid_argument );
}

/*
 * THE VALUE ON ELEMENTS: the closed form to 1e-10 of the extent with edges
 * inside the band, on one sigma domain and two, at an odd count and an even
 * one; and on a split grading. Each element converges geometrically in its
 * own count (p): an element is shorter than the band, so its rate per node is
 * at least the one domain's, 20x per four nodes (M-579), so 4x per two.
 */
BOOST_AUTO_TEST_CASE( elementsMeetTheClosedForm )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = kinkedAt( band, { 0.35, 0.6 } );
	for ( std::size_t domains : { 1u, 2u } )
		for ( std::size_t nodes : { 21u, 22u } )
		{
			meq::InverseBandSolution const s = solveFromRays( problem, elementOptions( nodes, 17, domains ) );
			BOOST_TEST_REQUIRE( s.psiAxis.interfaces.size() == 2u );
			double const error = errorOf( band, s );
			BOOST_TEST_MESSAGE( "3 elements of " << nodes << " x " << domains << " x 17: " << error << ", "
			                    << s.steps.size() << " steps" );
			BOOST_TEST( error <= 1.0e-10 );
		}
	{
		meq::InverseBandOptions options = elementOptions( 11, 17 );
		options.psiEdgeSplits = 3;
		meq::InverseBandSolution const s = solveFromRays( problem, options );
		BOOST_TEST_REQUIRE( s.psiAxis.interfaces.size() == 8u );
		double const error = errorOf( band, s );
		BOOST_TEST_MESSAGE( "9 graded elements of 11 x 17: " << error );
		BOOST_TEST( error <= 1.0e-10 );
	}
	double previous = 0.0;
	for ( std::size_t nodes : { 3u, 5u, 7u, 9u, 11u } )
	{
		double const error = errorOf( band, solveFromRays( problem, elementOptions( nodes, 25 ) ) );
		BOOST_TEST_MESSAGE( "3 elements of " << nodes << " x 25: " << error );
		if ( previous > 0.0 )
			BOOST_TEST( error <= previous/4.0 );
		previous = error;
	}
}

/*
 * THE ORDER IN h AT FIXED p, AGAINST THE CLOSED FORM: E equal elements of
 * p + 1 nodes, E = 4 to 32. Patched C^1 collocation on CGL nodes converges at
 * h^( 2 floor( p/2 ) ) at the nodes: p for an even p, p - 1 for an odd one,
 * as the same patching does on u'' = f in one dimension (MEASUREMENTS); the
 * order on the last doubling must reach it, less half, at p = 2 to 5. The
 * rate is measured against the closed form, so it pins the value too.
 */
BOOST_AUTO_TEST_CASE( elementsConvergeInHAtTheirOrder )
{
	CircleBand const band;
	for ( std::size_t nodes : { 3u, 4u, 5u, 6u } )
	{
		std::size_t const p = nodes - 1;
		std::vector<double> errors;
		for ( std::size_t elements : { 4u, 8u, 16u, 32u } )
		{
			std::vector<double> fractions;
			for ( std::size_t e = 1; e < elements; ++e )
				fractions.push_back( double( e )/double( elements ) );
			meq::InverseBandSolution const s = solveFromRays( kinkedAt( band, fractions ), elementOptions( nodes, 25 ) );
			errors.push_back( errorOf( band, s ) );
			BOOST_TEST_MESSAGE( "p = " << p << ", " << elements << " elements: " << errors.back() );
		}
		double const order = std::log2( errors[ errors.size() - 2 ]/errors.back() );
		BOOST_TEST_MESSAGE( "p = " << p << ": order " << order );
		BOOST_TEST( order >= double( 2*( p/2 ) ) - 0.5 );
	}
}

/*
 * THE ELEMENTS' THREADS LEAVE THE ANSWER BIT FOR BIT: assembly and the
 * elements' LU on one thread and on three.
 */
BOOST_AUTO_TEST_CASE( theElementsThreadsLeaveTheAnswerBitForBit )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = kinkedAt( band, { 0.2, 0.5, 0.8 } );
	std::vector<std::vector<double>> answers;
	for ( std::size_t threads : { 1u, 3u } )
	{
		meq::InverseBandOptions options = elementOptions( 7, 13, 2 );
		options.threads = threads;
		meq::InverseBandSolution const s = solveFromRays( problem, options );
		answers.push_back( s.radius );
		answers.back().insert( answers.back().end(), s.z.begin(), s.z.end() );
	}
	BOOST_TEST( answers[ 0 ] == answers[ 1 ], boost::test_tools::per_element() );
}

/*
 * THE TANGENT ON ELEMENTS: the band's tangent (its kept factors, the
 * elements' LU, and its transpose by the dot-product test) against the data's
 * central difference, as on one domain. The kinks move with the levels, as a
 * table's knots and the labels do (each a fixed fraction of the band), which
 * is what the tangent's level columns take.
 */
BOOST_AUTO_TEST_CASE( theElementsTangentIsTheCentralDifference )
{
	CircleBand const band;
	std::vector<double> const fractions{ 0.3, 0.65 };
	auto withKinks = [ & ]( meq::InverseBandProblem problem )
	{
		problem.psiKinks.clear();
		for ( double t : fractions )
			problem.psiKinks.push_back( { problem.psiInner + t*( problem.psiOuter - problem.psiInner ),
			                              std::numeric_limits<double>::infinity() } );
		return problem;
	};
	meq::InverseBandProblem const problem = withKinks( psiDependent( band ) );
	meq::InverseBandOptions const options = elementOptions( 9, 13, 2 );
	meq::InverseBandSolution const s = solveFromRays( problem, options );
	std::vector<double> dR, dZ;
	meq::inverseBandTangent( problem, s, directionOf( s ), dR, dZ );
	double worst = 0.0, scale = 0.0;
	for ( double e : { 1.0e-3, 1.0e-4 } )
	{
		meq::InverseBandSolution const plus = meq::solveInverseBand( withKinks( moved( problem, e ) ), options, s.radius,
		                                                             s.z );
		meq::InverseBandSolution const minus = meq::solveInverseBand( withKinks( moved( problem, -e ) ), options,
		                                                              s.radius, s.z );
		worst = 0.0;
		scale = 0.0;
		for ( std::size_t m = 0; m < dR.size(); ++m )
		{
			double const fdR = ( plus.radius[ m ] - minus.radius[ m ] )/( 2.0*e );
			double const fdZ = ( plus.z[ m ] - minus.z[ m ] )/( 2.0*e );
			worst = std::max( worst, std::hypot( fdR - dR[ m ], fdZ - dZ[ m ] ) );
			scale = std::max( scale, std::hypot( dR[ m ], dZ[ m ] ) );
		}
		BOOST_TEST_MESSAGE( "e = " << e << ": the elements' tangent against the difference " << worst/scale );
	}
	BOOST_TEST( scale > 0.0 );
	BOOST_TEST( worst <= meq::defaultAccuracyTarget*scale );
	// The transpose: < J^-1 u, w > = < u, J^-T w >.
	std::size_t const size = 2*s.radius.size();
	std::vector<double> u( size ), w( size );
	for ( std::size_t m = 0; m < size; ++m )
	{
		u[ m ] = std::sin( 0.41*double( m ) );
		w[ m ] = std::cos( 0.23*double( m ) );
	}
	std::vector<double> ju = u, jw = w;
	s.solveJacobian( ju );
	s.solveJacobianTransposed( jw );
	double left = 0.0, right = 0.0, size2 = 0.0;
	for ( std::size_t m = 0; m < size; ++m )
	{
		left += ju[ m ]*w[ m ];
		right += u[ m ]*jw[ m ];
		size2 += std::abs( ju[ m ]*w[ m ] );
	}
	BOOST_TEST_MESSAGE( "dot-product test: " << std::abs( left - right )/size2 );
	BOOST_TEST( std::abs( left - right ) <= 1.0e-10*size2 );
}

/*
 * NEWTON-KRYLOV ON ELEMENTS: from a neighbour's kept elements' LU, the dense
 * Newton's answer to the step tolerance, with no factorisation.
 */
BOOST_AUTO_TEST_CASE( elementsNewtonKrylovMeetsTheDenseAnswer )
{
	CircleBand const band;
	meq::InverseBandProblem base = psiDependent( band );
	base.psiKinks = kinkedAt( band, { 0.3, 0.65 } ).psiKinks;
	meq::InverseBandOptions const dense = elementOptions( 9, 13, 2 );
	auto const neighbour = std::make_shared<meq::InverseBandSolution const>( [ & ]
	{
		meq::InverseBandSolution priced = solveFromRays( base, dense );
		priced.factorSeconds = 1.0e3;
		priced.krylovIterationSeconds = 1.0e-9;
		return priced;
	}() );
	meq::InverseBandProblem const problem = moved( base, 1.0e-2 );
	meq::InverseBandSolution const reference = meq::solveInverseBand( problem, dense, neighbour->radius, neighbour->z );
	meq::InverseBandOptions krylov = dense;
	krylov.krylovPreconditioner = neighbour;
	meq::InverseBandSolution const s = meq::solveInverseBand( problem, krylov, neighbour->radius, neighbour->z );
	double worst = 0.0;
	for ( std::size_t m = 0; m < s.radius.size(); ++m )
		worst = std::max( worst, std::hypot( s.radius[ m ] - reference.radius[ m ], s.z[ m ] - reference.z[ m ] ) );
	worst /= s.extent;
	BOOST_TEST_MESSAGE( "elements Newton-Krylov: " << s.krylovIterations << " GMRES iterations, " << worst
	                    << " from the dense answer" );
	BOOST_TEST( worst <= meq::bandStepToleranceFor( meq::defaultAccuracyTarget ) );
	BOOST_TEST( s.timings.factorisations == 0u );
	BOOST_TEST( s.krylovIterations > 0u );
	meq::refactorInverseBand( problem, s, dense );
	BOOST_TEST( s.factorsAtAnswer );
}

/*
 * THE LADDER ON ELEMENTS, WITH THE DELIVERED STOP: psi refines by p and by
 * h (the edge elements' splits), and the answer meets the target at the
 * delivered samples; the rungs record their elements and splits, and an
 * h rung is taken. Off the default ratio and start.
 */
BOOST_AUTO_TEST_CASE( theElementsLadderStopsWhereTheDeliveredQuantitiesMeetTheTarget )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = kinkedAt( band, { 0.5 } );
	std::vector<std::pair<double, double>> samples;
	for ( double t : { 0.0, 0.13, 0.5, 0.87, 1.0 } )
		for ( double sigma : { -1.0, -0.4, 0.3, 1.0 } )
			samples.push_back( { problem.psiInner + t*( problem.psiOuter - problem.psiInner ), sigma } );
	auto delivered = [ & ]( meq::InverseBandSolution const &solution )
	{
		std::vector<std::vector<double>> groups( 2 );
		for ( auto const &[ psi, sigma ] : samples )
		{
			double r = 0.0, z = 0.0;
			solution.at( psi, sigma, r, z );
			groups[ 0 ].push_back( r );
			groups[ 1 ].push_back( z );
		}
		return groups;
	};
	for ( double target : { 1.0e-4, 1.0e-8 } )
	{
		meq::InverseBandOptions options;
		options.psiBasis = meq::BandPsiBasis::Elements;
		options.psiElements = 1;
		options.sigmaDomains = 1;
		options.accuracyTarget = target;
		options.startNodes = 5;
		options.psiEdgeRatio = 0.3;
		options.delivered = delivered;
		meq::InverseBandSolution const solution = meq::solveInverseBand( problem, options, rays() );
		double worst = 0.0, scale = 0.0;
		for ( auto const &[ psi, sigma ] : samples )
		{
			double r = 0.0, z = 0.0, er = 0.0, ez = 0.0;
			solution.at( psi, sigma, r, z );
			band.exact( psi, sigma, er, ez );
			worst = std::max( { worst, std::abs( r - er ), std::abs( z - ez ) } );
			scale = std::max( scale, std::abs( er ) );
		}
		bool split = false;
		for ( meq::InverseBandRung const &rung : solution.rungs )
		{
			BOOST_TEST_MESSAGE( "target " << target << ": rung " << rung.psiNodes << " a element, "
			                    << rung.psiElements << " elements, " << rung.psiEdgeSplits << " splits, sigma "
			                    << rung.sigmaNodes << ", change " << rung.deliveredChange );
			split = split || rung.psiEdgeSplits > 0;
			BOOST_TEST( rung.psiElements == 2u + 2u*rung.psiEdgeSplits );
		}
		BOOST_TEST_MESSAGE( "target " << target << ": miss " << worst/scale );
		BOOST_TEST( worst/scale <= target );
		BOOST_TEST( split );
		BOOST_TEST( solution.unmetDeliveredChange == 0.0 );
	}
}

/// ELEMENTS' OWN COUNTS AND THE LADDER'S SIZE: unsaid, an element starts at
/// inverseBandElementStartNodes, and no rung's elements take more than twice the storage one domain's takes at the
/// cap in both directions; the direction that would is held there, unmet.
BOOST_AUTO_TEST_CASE( theElementsLadderIsBoundedInStorage )
{
	CircleBand const band;
	meq::InverseBandProblem const problem = band.problem();
	// A delivered quantity neither direction settles.
	auto const never = []( meq::InverseBandSolution const &solution )
	{
		return std::vector<std::vector<double>>{
			{ 1.0 + 1.0/static_cast<double>( solution.psiAxis.size() ) + 1.0/static_cast<double>( solution.sigmaAxis.size() ) } };
	};
	auto const equalEdges = []( std::size_t elements )
	{
		std::vector<double> edges;
		for ( std::size_t e = 1; e < elements; ++e )
			edges.push_back( static_cast<double>( e )/static_cast<double>( elements ) );
		return edges;
	};
	meq::InverseBandOptions options;
	options.psiBasis = meq::BandPsiBasis::Elements;
	options.sigmaDomains = 1;
	options.accuracyTarget = 1.0e-9;
	options.delivered = never;
	options.psiEdges = equalEdges( 2 );
	options.sigmaNodes = 9;
	meq::InverseBandSolution const few = meq::solveInverseBand( problem, options, rays() );
	BOOST_TEST( few.rungs.front().psiNodes == meq::inverseBandElementStartNodes );
	BOOST_TEST( few.rungs.back().psiNodes == meq::inverseBandMaxNodes );

	options.psiEdges = equalEdges( 20 );
	options.sigmaNodes = 0;
	options.maxNodes = 17;
	meq::InverseBandSolution const many = meq::solveInverseBand( problem, options, rays() );
	BOOST_TEST( many.rungs.size() > 1u );
	for ( meq::InverseBandRung const &rung : many.rungs )
	{
		double const side = static_cast<double>( rung.psiNodes*rung.sigmaNodes ), whole = 17.0*17.0;
		BOOST_TEST( 20.0*side*side <= 2.0*whole*whole );
	}
	BOOST_TEST( many.unmetDeliveredChange > many.deliveredTolerance );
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
