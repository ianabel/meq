// Unit tests for the cut rule in src/meq/CutRule: stage CE-0 of
// EDGE-NEWTON-PLAN.md.
//
// Fries & Omerovic's rule on one triangle, with the plan's certificate and
// guards around it. Every case runs in double and in single, the single one at
// tolerances that scale with its epsilon, so CI gates both. What is asserted,
// in the plan's order:
//
//   * EXACTNESS ON EVERY CONFIGURATION. The inside and outside rules tile the
//     triangle, so their sum integrates a polynomial exactly whatever the cut
//     does -- one-signed, a single cut, through a vertex, tangent to an edge, a
//     closed curve inside, a pocket across an edge. Where the interface element
//     represents the zero set exactly (a straight cut, a parabola whose chord is
//     normal to its axis) each side and the surface are exact on their own.
//   * THE GEOMETRY ON EACH CONFIGURATION, against the exact disc-triangle
//     intersection: area and arc length.
//   * THE CERTIFICATE never calls a closed curve uncut, at any radius.
//   * THE DEPTH CAP stops a tangency, at a cost that grows with the cap only,
//     and refuses a tangency along a curve, which it would follow at 2^depth.
//   * A DISC ON A MESH converging at the interface element's order with R5
//     off, and at the floor at the shipped m with it on.
//   * THE SLIDE: a disc slid through vertex and tangency events at 2^n
//     positions, whose largest step between neighbours falls as the sampling
//     refines. That is what tells a jump from a slope (CLAUDE_FB.md, *At
//     j = 0*); a fixed rule's step does not fall.
//
// The cost of each configuration is printed, not asserted.

#define BOOST_TEST_MODULE CutRuleTests
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "meq/Accuracy.hpp"
#include "meq/CutRule.hpp"

using meq::CutClass;
using meq::CutQuadrature;
using meq::CutRule;
using meq::CutRuleOptions;

namespace
{
	using Scalars = boost::mpl::list< double, float >;

	double const pi = 3.14159265358979323846;

	template< typename Real >
	double epsilonOf()
	{
		return static_cast< double >( std::numeric_limits< Real >::epsilon() );
	}

	/// Bernstein coefficients of @a f on the triangle with vertices @a v, from
	/// its values at the rule's lattice: @a f is evaluated in double at the
	/// physical point and rounded once.
	template< typename Real >
	std::vector< Real > coefficientsOf( CutRule< Real > const &rule,
	                                    std::function< double( double, double ) > const &f,
	                                    double const ( &v )[ 3 ][ 2 ] = { { 0, 0 }, { 1, 0 }, { 0, 1 } } )
	{
		int const count = rule.coefficientCount();
		std::vector< Real > values( static_cast< std::size_t >( count ) );
		std::vector< Real > coefficients( static_cast< std::size_t >( count ) );
		for ( int k = 0; k < count; ++k )
		{
			Real a = 0;
			Real b = 0;
			rule.latticePoint( k, a, b );
			double const x = v[ 0 ][ 0 ] + ( v[ 1 ][ 0 ] - v[ 0 ][ 0 ] )*a + ( v[ 2 ][ 0 ] - v[ 0 ][ 0 ] )*b;
			double const y = v[ 0 ][ 1 ] + ( v[ 1 ][ 1 ] - v[ 0 ][ 1 ] )*a + ( v[ 2 ][ 1 ] - v[ 0 ][ 1 ] )*b;
			values[ static_cast< std::size_t >( k ) ] = static_cast< Real >( f( x, y ) );
		}
		rule.bernsteinFromLattice( values.data(), coefficients.data() );
		return coefficients;
	}

	double factorial( int k )
	{
		double value = 1.0;
		for ( int i = 2; i <= k; ++i )
			value *= i;
		return value;
	}

	/// The integral of x^a y^b over the reference triangle.
	double monomialOnTriangle( int a, int b )
	{
		return factorial( a )*factorial( b )/factorial( a + b + 2 );
	}

	template< typename Point >
	double integrate( std::vector< Point > const &points, int a, int b )
	{
		double sum = 0.0;
		for ( auto const &point : points )
			sum += static_cast< double >( point.weight )
			       *std::pow( static_cast< double >( point.x ), a )
			       *std::pow( static_cast< double >( point.y ), b );
		return sum;
	}

	/// Gauss-Legendre on [ 0, 1 ], for the references below.
	void gauss01( int points, std::vector< double > &x, std::vector< double > &w )
	{
		x.resize( static_cast< std::size_t >( points ) );
		w.resize( static_cast< std::size_t >( points ) );
		for ( int i = 0; i < points; ++i )
		{
			double t = std::cos( pi*( i + 0.75 )/( points + 0.5 ) );
			double derivative = 1.0;
			for ( int iteration = 0; iteration < 100; ++iteration )
			{
				double p0 = 1.0, p1 = t;
				for ( int k = 2; k <= points; ++k )
				{
					double const p2 = ( ( 2.0*k - 1.0 )*t*p1 - ( k - 1.0 )*p0 )/k;
					p0 = p1;
					p1 = p2;
				}
				derivative = points*( t*p1 - p0 )/( t*t - 1.0 );
				double const step = p1/derivative;
				t -= step;
				if ( std::abs( step ) < 1e-16 )
					break;
			}
			x[ static_cast< std::size_t >( i ) ] = 0.5*( 1.0 - t );
			w[ static_cast< std::size_t >( i ) ] = 1.0/( ( 1.0 - t*t )*derivative*derivative );
		}
	}

	/*
	 * THE EXACT DISC-TRIANGLE INTERSECTION, the reference every geometric
	 * case is measured against. Area by the edge sum of disc-and-wedge areas
	 * (each edge's segment split where it meets the circle: a triangle inside,
	 * a sector outside); arc length by the angular intervals of the circle
	 * whose midpoints are inside the triangle.
	 */
	struct Disc
	{
		double cx;
		double cy;
		double r;
	};

	double discTriangleArea( Disc const &disc, double const ( &v )[ 3 ][ 2 ] )
	{
		double area = 0.0;
		for ( int e = 0; e < 3; ++e )
		{
			double const ax = v[ e ][ 0 ] - disc.cx, ay = v[ e ][ 1 ] - disc.cy;
			double const bx = v[ ( e + 1 )%3 ][ 0 ] - disc.cx, by = v[ ( e + 1 )%3 ][ 1 ] - disc.cy;
			double const dx = bx - ax, dy = by - ay;
			double const qa = dx*dx + dy*dy, qb = 2.0*( ax*dx + ay*dy ), qc = ax*ax + ay*ay - disc.r*disc.r;
			std::vector< double > cuts = { 0.0 };
			double const discriminant = qb*qb - 4.0*qa*qc;
			if ( discriminant > 0.0 )
			{
				double const s = std::sqrt( discriminant );
				for ( double t : { ( -qb - s )/( 2.0*qa ), ( -qb + s )/( 2.0*qa ) } )
					if ( t > 0.0 && t < 1.0 )
						cuts.push_back( t );
			}
			cuts.push_back( 1.0 );
			for ( std::size_t k = 0; k + 1 < cuts.size(); ++k )
			{
				double const px = ax + cuts[ k ]*dx, py = ay + cuts[ k ]*dy;
				double const qx = ax + cuts[ k + 1 ]*dx, qy = ay + cuts[ k + 1 ]*dy;
				double const tm = 0.5*( cuts[ k ] + cuts[ k + 1 ] );
				double const mx = ax + tm*dx, my = ay + tm*dy;
				double const cross = px*qy - py*qx;
				if ( mx*mx + my*my < disc.r*disc.r )
					area += 0.5*cross;
				else
					area += 0.5*disc.r*disc.r*std::atan2( cross, px*qx + py*qy );
			}
		}
		return area;
	}

	bool insideTriangle( double x, double y, double const ( &v )[ 3 ][ 2 ] )
	{
		for ( int e = 0; e < 3; ++e )
		{
			double const ax = v[ e ][ 0 ], ay = v[ e ][ 1 ];
			double const bx = v[ ( e + 1 )%3 ][ 0 ], by = v[ ( e + 1 )%3 ][ 1 ];
			if ( ( bx - ax )*( y - ay ) - ( by - ay )*( x - ax ) < 0.0 )
				return false;
		}
		return true;
	}

	double discTriangleArc( Disc const &disc, double const ( &v )[ 3 ][ 2 ] )
	{
		std::vector< double > angles = { 0.0, 2.0*pi };
		for ( int e = 0; e < 3; ++e )
		{
			double const ax = v[ e ][ 0 ] - disc.cx, ay = v[ e ][ 1 ] - disc.cy;
			double const bx = v[ ( e + 1 )%3 ][ 0 ] - disc.cx, by = v[ ( e + 1 )%3 ][ 1 ] - disc.cy;
			double const dx = bx - ax, dy = by - ay;
			double const qa = dx*dx + dy*dy, qb = 2.0*( ax*dx + ay*dy ), qc = ax*ax + ay*ay - disc.r*disc.r;
			double const discriminant = qb*qb - 4.0*qa*qc;
			if ( discriminant < 0.0 )
				continue;
			double const s = std::sqrt( std::max( discriminant, 0.0 ) );
			for ( double t : { ( -qb - s )/( 2.0*qa ), ( -qb + s )/( 2.0*qa ) } )
				if ( t >= 0.0 && t <= 1.0 )
				{
					double angle = std::atan2( ay + t*dy, ax + t*dx );
					if ( angle < 0.0 )
						angle += 2.0*pi;
					angles.push_back( angle );
				}
		}
		std::sort( angles.begin(), angles.end() );
		double arc = 0.0;
		for ( std::size_t k = 0; k + 1 < angles.size(); ++k )
		{
			double const mid = 0.5*( angles[ k ] + angles[ k + 1 ] );
			if ( insideTriangle( disc.cx + disc.r*std::cos( mid ), disc.cy + disc.r*std::sin( mid ), v ) )
				arc += disc.r*( angles[ k + 1 ] - angles[ k ] );
		}
		return arc;
	}

	double const referenceTriangle[ 3 ][ 2 ] = { { 0, 0 }, { 1, 0 }, { 0, 1 } };

	/// The disc's level set r^2 - |x - c|^2, a quadratic, so the polynomial is
	/// exact and every error is the rule's.
	std::function< double( double, double ) > levelSetOf( Disc const &disc )
	{
		return [ disc ]( double x, double y )
		{
			return disc.r*disc.r - ( x - disc.cx )*( x - disc.cx ) - ( y - disc.cy )*( y - disc.cy );
		};
	}

	/// The six configurations of EDGE-NEWTON-PLAN.md section 7, CE-0, each a
	/// disc on the reference triangle. The pocket's depth scales with epsilon,
	/// since below it the zero set's own position is round-off.
	struct Configuration
	{
		char const *name;
		Disc disc;
	};

	template< typename Real >
	std::vector< Configuration > configurations()
	{
		double const depth = std::max( 1.0e-6, 1.0e4*epsilonOf< Real >() );
		double const pocketRadius = 0.3;
		return {
			{ "one-signed inside", { 0.3, 0.3, 2.0 } },
			{ "one-signed outside", { 3.0, 3.0, 0.5 } },
			{ "single cut", { 0.0, 0.0, 0.6 } },
			{ "single cut, off-centre", { 0.55, 0.4, 0.37 } },
			{ "through a vertex", { 0.5, -0.2, std::sqrt( 0.29 ) } },
			{ "tangent to an edge", { 0.375, 0.25, 0.25 } },
			{ "closed curve", { 0.3, 0.3, 0.04 } },
			{ "pocket", { 0.5, -( pocketRadius - depth ), pocketRadius } },
		};
	}

	template< typename Real >
	double arcOf( CutQuadrature< Real > const &q )
	{
		double arc = 0.0;
		for ( auto const &s : q.surface )
			arc += static_cast< double >( s.weight );
		return arc;
	}

	template< typename Real >
	double areaOf( std::vector< meq::CutVolumePoint< Real > > const &points )
	{
		double area = 0.0;
		for ( auto const &p : points )
			area += static_cast< double >( p.weight );
		return area;
	}
}

/// A rule's options at a different Gauss count, the rest shipped.
template< typename Real >
CutRuleOptions< Real > withGauss( int points )
{
	CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
	options.gaussPoints = points;
	return options;
}

BOOST_AUTO_TEST_CASE_TEMPLATE( theDefaultsAreTheShippedConstruction, Real, Scalars )
{
	CutRuleOptions< Real > const options = CutRuleOptions< Real >::defaults();
	BOOST_TEST( options.interfaceOrder == 6 );
	BOOST_TEST( options.gaussPoints == 8 );
	// 4^-depth is 16 epsilon: exactly 24 in double, 9 in single.
	BOOST_TEST( options.maximumDepth == ( sizeof( Real ) == sizeof( double ) ? 24 : 9 ) );
	double const eps = epsilonOf< Real >();
	BOOST_TEST( static_cast< double >( options.vertexSnap ) == 45.0*eps, boost::test_tools::tolerance( 1e-6 ) );
	BOOST_TEST( static_cast< double >( options.interfaceTolerance ) == std::max( 1e-12, 64.0*eps ),
	            boost::test_tools::tolerance( 1e-6 ) );
	BOOST_CHECK_THROW( CutRule< Real >( 0 ), std::invalid_argument );
	BOOST_CHECK_THROW( CutRule< Real >( 13 ), std::invalid_argument );
}

/// THE VOLUME DEGREE'S GAUSS COUNT: p points per direction integrate degree q
/// exactly through order-m maps when q m + 2m - 1 <= 2p - 1. Read on the two
/// sides' sum, which tiles the triangle, over a curved cut with R5 off, so the
/// maps are as curved as the interface element makes them.
BOOST_AUTO_TEST_CASE_TEMPLATE( theGaussCountIntegratesTheVolumeDegreeExactly, Real, Scalars )
{
	BOOST_TEST( meq::cutGaussPoints( 0, 1 ) == 1 );
	BOOST_TEST( meq::cutGaussPoints( 2, 6 ) == 12 );   // CutRuleTests' twelve points: 6q + 11 <= 23
	BOOST_TEST( meq::cutGaussPoints( 8, 2 ) == 10 );   // k = 2's derived m and degree
	BOOST_TEST( meq::cutGaussPoints( 10, 3 ) == 18 );
	BOOST_CHECK_THROW( meq::cutGaussPoints( -1, 2 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::cutGaussPoints( 2, 0 ), std::invalid_argument );

	double const eps = epsilonOf< Real >();
	auto f = []( double x, double y )
	{ return 0.05 - ( x - 0.3 )*( x - 0.3 ) - 0.5*( y - 0.4 )*( y - 0.4 ) + 0.8*x*y*( x - 0.2 ); };
	for ( int m : { 1, 2, 3, 4 } )
		for ( int q : { 0, 1, 2, 4 } )
		{
			CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
			options.interfaceOrder = m;
			options.gaussPoints = meq::cutGaussPoints( q, m );
			options.interfaceTolerance = std::numeric_limits< Real >::infinity();
			CutRule< Real > const rule( 3, options );
			CutQuadrature< Real > out;
			std::vector< Real > const c = coefficientsOf< Real >( rule, f );
			BOOST_TEST( ( rule.build( c.data(), out ) == CutClass::Cut ) );
			int const leaves = out.counts.uncutLeaves + out.counts.cutLeaves + out.counts.capped;
			for ( int a = 0; a <= q; ++a )
				for ( int b = 0; a + b <= q; ++b )
				{
					double const whole = monomialOnTriangle( a, b );
					double const sum = integrate( out.inside, a, b ) + integrate( out.outside, a, b );
					BOOST_TEST( std::abs( sum - whole ) < 100.0*eps*std::sqrt( static_cast< double >( leaves ) )*whole,
					            "m = " << m << ", q = " << q << ", x^" << a << " y^" << b );
				}
		}
}

/// THE COUNT THAT MEETS THE INTERFACE'S TOLERANCE (cutGaussPointsWithin()):
/// circles of reference curvature 0.5 to 4 cut the triangle, R5 at each target's
/// tolerance and m derived from it, and every monomial of degree q or less, and
/// an exponential, integrates over the inside within the budget R5's tolerance
/// leaves a cut element, 2 sqrt( 2 ) of it (CutRule.hpp), of the exact count's
/// sum, relative to the whole triangle's integral of its size: R5 reads its
/// distance at the rule's own points, so two counts may keep interface elements
/// that differ by it. Two points fewer a direction miss the budget somewhere,
/// so the count is not idle.
BOOST_AUTO_TEST_CASE( theGaussCountWithinTheTolerance )
{
	BOOST_TEST( meq::cutGaussPointsWithin( 8, 1 ) == meq::cutGaussPoints( 8, 1 ) );
	BOOST_TEST( meq::cutGaussPointsWithin( 0, 1 ) == meq::cutGaussPoints( 0, 1 ) );
	BOOST_TEST( meq::cutGaussPointsWithin( 8, 6 ) == 8 );
	BOOST_TEST( meq::cutGaussPointsWithin( 9, 6 ) == 8 );
	BOOST_CHECK_THROW( meq::cutGaussPointsWithin( -1, 2 ), std::invalid_argument );

	double fewerAtWorst = 0.0;
	for ( double target : { 1.0e-3, 5.0e-7, 1.0e-10 } )
		for ( int k : { 2, 3, 4 } )
		{
			int const q = 2*k + 4;
			CutRuleOptions< double > options = CutRuleOptions< double >::defaults();
			double const tolerance = meq::cutInterfaceToleranceFor( target, 1.0e-12 );
			options.interfaceTolerance = tolerance;
			options.interfaceOrder = meq::cutInterfaceOrderFor( k, tolerance, q );
			auto at = [ & ]( int points )
			{
				CutRuleOptions< double > own = options;
				own.gaussPoints = points;
				return CutRule< double >( k, own );
			};
			int const p = meq::cutGaussPointsWithin( q, options.interfaceOrder );
			CutRule< double > const within = at( p ), fewer = at( p - 2 ),
				exact = at( meq::cutGaussPoints( q, options.interfaceOrder ) );
			double const budget = 2.0*std::sqrt( 2.0 )*tolerance;
			double worst = 0.0, worstFewer = 0.0;
			for ( double curvature : { 0.5, 1.0, 2.0, 4.0 } )
				for ( double reach : { 0.2, 0.45, 0.7 } )
				{
					double const radius = 1.0/curvature;
					double const centre = ( reach - radius )/std::sqrt( 2.0 );
					auto f = [ & ]( double x, double y )
					{ return radius*radius - ( x - centre )*( x - centre ) - ( y - centre )*( y - centre ); };
					std::vector< double > const c = coefficientsOf< double >( exact, f );
					CutQuadrature< double > one, two, reference;
					if ( within.build( c.data(), one ) != CutClass::Cut )
						continue;
					fewer.build( c.data(), two );
					exact.build( c.data(), reference );
					auto spread = [ & ]( auto const &g )
					{
						auto sum = [ & ]( CutQuadrature< double > const &rule )
						{
							double total = 0.0;
							for ( auto const &point : rule.inside )
								total += point.weight*g( point.x, point.y );
							return total;
						};
						double size = 0.0;
						for ( auto const *side : { &reference.inside, &reference.outside } )
							for ( auto const &point : *side )
								size += point.weight*std::abs( g( point.x, point.y ) );
						double const from = sum( reference );
						worst = std::max( worst, std::abs( sum( one ) - from )/size );
						worstFewer = std::max( worstFewer, std::abs( sum( two ) - from )/size );
					};
					for ( int a = 0; a <= q; ++a )
						for ( int b = 0; a + b <= q; ++b )
							spread( [ a, b ]( double x, double y ) { return std::pow( x, a )*std::pow( y, b ); } );
					spread( []( double x, double y ) { return std::exp( 1.5*x - y ); } );
				}
			std::printf( "  target %.0e, k = %d: m = %d, p = %d of %d, off by %.1e, two fewer %.1e, budget %.1e\n",
			             target, k, options.interfaceOrder, p, exact.options().gaussPoints, worst, worstFewer, budget );
			BOOST_TEST( worst <= budget, "target " << target << ", k = " << k << ": " << p
			            << " points a direction are off the exact count's sums by " << worst );
			fewerAtWorst = std::max( fewerAtWorst, worstFewer/budget );
		}
	BOOST_TEST( fewerAtWorst > 1.0 );
}

/// THE GAUSS COUNT HAS NO CAP: Duffy's polar rule beside a mirror's box
/// derives more than 160 points per direction at k = 4, which the rule once
/// refused. Here 164, from volume degree 80 through order-4 maps: the rule
/// builds, and the two sides of a curved cut still tile the triangle exactly
/// for monomials up to that degree. (The interface order is held at 4: at
/// the ceiling, 16, this cut misses the tolerance already at 48 points, so
/// that map, not the count, would be what was read.)
BOOST_AUTO_TEST_CASE_TEMPLATE( theGaussCountHasNoCap, Real, Scalars )
{
	int const m = 4;
	int const q = 80;
	int const points = meq::cutGaussPoints( q, m );
	BOOST_TEST_REQUIRE( points > 160 );
	double const eps = epsilonOf< Real >();
	auto f = []( double x, double y )
	{ return 0.05 - ( x - 0.3 )*( x - 0.3 ) - 0.5*( y - 0.4 )*( y - 0.4 ) + 0.8*x*y*( x - 0.2 ); };
	CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
	options.interfaceOrder = m;
	options.gaussPoints = points;
	options.interfaceTolerance = std::numeric_limits< Real >::infinity();
	CutRule< Real > const rule( 3, options );
	CutQuadrature< Real > out;
	std::vector< Real > const c = coefficientsOf< Real >( rule, f );
	BOOST_TEST_REQUIRE( ( rule.build( c.data(), out ) == CutClass::Cut ) );
	int const leaves = out.counts.uncutLeaves + out.counts.cutLeaves + out.counts.capped;
	std::vector< std::pair< int, int > > const monomials = { { 0, 0 }, { 1, 0 }, { 0, 1 }, { 7, 6 }, { 40, 40 },
	                                                          { 80, 0 }, { 0, 80 } };
	for ( auto const &[ a, b ] : monomials )
	{
		double const whole = monomialOnTriangle( a, b );
		double const sum = integrate( out.inside, a, b ) + integrate( out.outside, a, b );
		// A point's round-off in x or y reaches x^a y^b multiplied by the
		// degree, a + b: the tolerance carries that amplification.
		double const amplification = std::max( 1, a + b );
		BOOST_TEST( std::abs( sum - whole )
		            < 100.0*eps*std::sqrt( static_cast< double >( leaves ) )*amplification*whole,
		            points << " points, x^" << a << " y^" << b << ": " << sum << " against " << whole );
	}
}

/// The Bernstein form is what the certificate reads, so it is checked first:
/// lattice values in, the polynomial back at points off the lattice.
BOOST_AUTO_TEST_CASE_TEMPLATE( theBernsteinFormReproducesThePolynomial, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	for ( int degree = 1; degree <= 6; ++degree )
	{
		CutRule< Real > const rule( degree );
		auto f = [ degree ]( double x, double y )
		{
			return 0.3 - 0.7*x + 1.1*y + 0.4*std::pow( x, degree ) - 0.9*std::pow( y, degree )
			       + 0.5*std::pow( x*y, degree/2 );
		};
		std::vector< Real > const c = coefficientsOf< Real >( rule, f );
		double worst = 0.0;
		for ( double x : { 0.05, 0.21, 0.4, 0.66 } )
			for ( double y : { 0.03, 0.17, 0.3 } )
			{
				if ( x + y > 1.0 )
					continue;
				Real dx = 0, dy = 0;
				double const value = static_cast< double >(
					rule.evaluate( c.data(), static_cast< Real >( x ), static_cast< Real >( y ), &dx, &dy ) );
				worst = std::max( worst, std::abs( value - f( x, y ) ) );
				double const h = 1e-6;
				double const fx = ( f( x + h, y ) - f( x - h, y ) )/( 2*h );
				double const fy = ( f( x, y + h ) - f( x, y - h ) )/( 2*h );
				BOOST_TEST( std::abs( static_cast< double >( dx ) - fx ) < 1e-7 + 1e3*eps );
				BOOST_TEST( std::abs( static_cast< double >( dy ) - fy ) < 1e-7 + 1e3*eps );
			}
		BOOST_TEST( worst < 200.0*eps, "degree " << degree << ": " << worst );
	}
}

/// A one-signed element is certified without refinement and its rule is the
/// whole triangle's.
BOOST_AUTO_TEST_CASE_TEMPLATE( aOneSignedElementIsCertifiedAndKeepsTheWholeTriangle, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	CutQuadrature< Real > q;

	std::vector< Real > const positive = coefficientsOf< Real >( rule, levelSetOf( { 0.3, 0.3, 2.0 } ) );
	BOOST_TEST( ( rule.classify( positive.data() ) == CutClass::Inside ) );
	BOOST_TEST( ( rule.build( positive.data(), q ) == CutClass::Inside ) );
	BOOST_TEST( q.outside.empty() );
	BOOST_TEST( q.surface.empty() );
	BOOST_TEST( q.counts.subdivisions == 0 );
	for ( int a = 0; a <= 4; ++a )
		for ( int b = 0; a + b <= 4; ++b )
			BOOST_TEST( std::abs( integrate( q.inside, a, b ) - monomialOnTriangle( a, b ) )
			            < 20.0*eps*monomialOnTriangle( a, b ) );

	std::vector< Real > const negative = coefficientsOf< Real >( rule, levelSetOf( { 3.0, 3.0, 0.5 } ) );
	BOOST_TEST( ( rule.classify( negative.data() ) == CutClass::Outside ) );
	BOOST_TEST( ( rule.build( negative.data(), q ) == CutClass::Outside ) );
	BOOST_TEST( q.inside.empty() );
	BOOST_TEST( q.surface.empty() );
}

/// A straight cut is represented exactly by any interface element, so each
/// side and the surface are exact on their own: against the polygon's
/// integrals, by a Gauss rule on its affine pieces, and the segment's.
BOOST_AUTO_TEST_CASE_TEMPLATE( aStraightCutIsIntegratedExactly, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 1 );
	CutQuadrature< Real > q;

	std::vector< double > gx, gw;
	gauss01( 12, gx, gw );

	// Lines a x + b y + c = 0, inside where positive: across two edges at
	// each corner, and one through vertex 0.
	struct Line { double a, b, c; };
	for ( Line const line : { Line{ 1.0, 0.7, -0.5 }, Line{ -1.0, -1.0, 0.8 }, Line{ 0.3, -1.0, 0.45 },
	                          Line{ -2.0, 1.0, 0.0 } } )
	{
		auto f = [ line ]( double x, double y ) { return line.a*x + line.b*y + line.c; };
		std::vector< Real > const c = coefficientsOf< Real >( rule, f );
		BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );

		// The polygon { f > 0 } of the triangle, fanned from its first vertex.
		std::vector< std::pair< double, double > > polygon;
		for ( int e = 0; e < 3; ++e )
		{
			double const *p0 = referenceTriangle[ e ];
			double const *p1 = referenceTriangle[ ( e + 1 )%3 ];
			double const f0 = f( p0[ 0 ], p0[ 1 ] ), f1 = f( p1[ 0 ], p1[ 1 ] );
			if ( f0 >= 0.0 )
				polygon.emplace_back( p0[ 0 ], p0[ 1 ] );
			if ( ( f0 > 0.0 && f1 < 0.0 ) || ( f0 < 0.0 && f1 > 0.0 ) )
			{
				double const t = f0/( f0 - f1 );
				polygon.emplace_back( p0[ 0 ] + t*( p1[ 0 ] - p0[ 0 ] ), p0[ 1 ] + t*( p1[ 1 ] - p0[ 1 ] ) );
			}
		}
		for ( int a = 0; a <= 4; ++a )
			for ( int b = 0; a + b <= 4; ++b )
			{
				double inside = 0.0;
				for ( std::size_t k = 1; k + 1 < polygon.size(); ++k )
				{
					double const x0 = polygon[ 0 ].first, y0 = polygon[ 0 ].second;
					double const ux = polygon[ k ].first - x0, uy = polygon[ k ].second - y0;
					double const vx = polygon[ k + 1 ].first - x0, vy = polygon[ k + 1 ].second - y0;
					double const det = std::abs( ux*vy - uy*vx );
					for ( std::size_t i = 0; i < gx.size(); ++i )
						for ( std::size_t j = 0; j < gx.size(); ++j )
						{
							double const s = gx[ i ], t = gx[ j ]*( 1.0 - gx[ i ] );
							inside += gw[ i ]*gw[ j ]*( 1.0 - gx[ i ] )*det
							          *std::pow( x0 + ux*s + vx*t, a )*std::pow( y0 + uy*s + vy*t, b );
						}
				}
				double const whole = monomialOnTriangle( a, b );
				BOOST_TEST( std::abs( integrate( q.inside, a, b ) - inside ) < 200.0*eps*whole,
				            "line " << line.a << " " << line.b << " " << line.c << ", x^" << a << " y^" << b );
				BOOST_TEST( std::abs( integrate( q.outside, a, b ) - ( whole - inside ) ) < 200.0*eps*whole );
			}

		// The surface: the segment between the crossings.
		BOOST_REQUIRE( polygon.size() >= 2 );
		double arc = 0.0;
		std::vector< std::pair< double, double > > ends;
		for ( int e = 0; e < 3; ++e )
		{
			double const *p0 = referenceTriangle[ e ];
			double const *p1 = referenceTriangle[ ( e + 1 )%3 ];
			double const f0 = f( p0[ 0 ], p0[ 1 ] ), f1 = f( p1[ 0 ], p1[ 1 ] );
			if ( f0 == 0.0 )
				ends.emplace_back( p0[ 0 ], p0[ 1 ] );
			if ( ( f0 > 0.0 && f1 < 0.0 ) || ( f0 < 0.0 && f1 > 0.0 ) )
			{
				double const t = f0/( f0 - f1 );
				ends.emplace_back( p0[ 0 ] + t*( p1[ 0 ] - p0[ 0 ] ), p0[ 1 ] + t*( p1[ 1 ] - p0[ 1 ] ) );
			}
		}
		BOOST_REQUIRE( ends.size() == 2 );
		arc = std::hypot( ends[ 1 ].first - ends[ 0 ].first, ends[ 1 ].second - ends[ 0 ].second );
		BOOST_TEST( std::abs( arcOf( q ) - arc ) < 200.0*eps );
		for ( auto const &s : q.surface )
		{
			double const norm = std::hypot( line.a, line.b );
			BOOST_TEST( std::abs( static_cast< double >( s.normalX ) - line.a/norm ) < 200.0*eps );
			BOOST_TEST( std::abs( static_cast< double >( s.normalY ) - line.b/norm ) < 200.0*eps );
			BOOST_TEST( std::abs( f( static_cast< double >( s.x ), static_cast< double >( s.y ) ) ) < 200.0*eps );
		}
	}
}

/// A parabola whose chord is normal to its axis is found node for node by the
/// search, and an interface element of order 2 or more represents it exactly,
/// so each side is exact against the closed form.
BOOST_AUTO_TEST_CASE_TEMPLATE( aParabolicCutIsExactWhereTheInterfaceElementRepresentsIt, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	// y = ystar - curvature ( x ( 2 xc - x ) ): through ( 0, ystar ) and
	// ( 1 - ystar, ystar ), symmetric about xc = ( 1 - ystar )/2.
	double const ystar = 0.375;
	double const xc = 0.5*( 1.0 - ystar );
	double const curvature = 0.75;
	auto parabola = [ = ]( double x ) { return ystar - curvature*x*( 2.0*xc - x ); };
	auto f = [ = ]( double x, double y ) { return y - parabola( x ); };

	// The order-m map of a degree-2 curve is a degree-2 map, so a monomial of
	// degree q pulls back to degree 2q + 3 at most: twelve points cover q = 4.
	CutRule< Real > const rule( 2, withGauss< Real >( 12 ) );
	CutQuadrature< Real > q;
	std::vector< Real > const c = coefficientsOf< Real >( rule, f );
	BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );
	BOOST_TEST( q.counts.subdivisions == 0 );

	std::vector< double > gx, gw;
	gauss01( 16, gx, gw );
	for ( int a = 0; a <= 4; ++a )
		for ( int b = 0; a + b <= 4; ++b )
		{
			// Above the curve and below the hypotenuse, for x in [ 0, 2 xc ].
			double inside = 0.0;
			for ( std::size_t i = 0; i < gx.size(); ++i )
			{
				double const x = 2.0*xc*gx[ i ];
				inside += 2.0*xc*gw[ i ]*std::pow( x, a )
				          *( std::pow( 1.0 - x, b + 1 ) - std::pow( parabola( x ), b + 1 ) )/( b + 1 );
			}
			double const whole = monomialOnTriangle( a, b );
			BOOST_TEST( std::abs( integrate( q.inside, a, b ) - inside ) < 100.0*eps*whole,
			            "x^" << a << " y^" << b );
			BOOST_TEST( std::abs( integrate( q.outside, a, b ) - ( whole - inside ) ) < 100.0*eps*whole );
		}

	// The arc length, against a fine Gauss rule on the graph: the surface rule
	// is p Gauss points on a smooth integrand, so this is at p's accuracy.
	double arc = 0.0;
	std::vector< double > hx, hw;
	gauss01( 40, hx, hw );
	for ( std::size_t i = 0; i < hx.size(); ++i )
	{
		double const x = 2.0*xc*hx[ i ];
		double const slope = -curvature*( 2.0*xc - 2.0*x );
		arc += 2.0*xc*hw[ i ]*std::sqrt( 1.0 + slope*slope );
	}
	BOOST_TEST( std::abs( arcOf( q ) - arc ) < 100.0*eps );
}

/// EXACTNESS ON EVERY CONFIGURATION: the two sides tile the triangle, so their
/// sum is the whole triangle's integral, through every refinement the
/// certificate asks for. At twelve points the curved maps integrate degree 2
/// exactly (6 q + 11 <= 23), and degree 2 is what is asserted. Cubic and
/// quartic level sets ride along, so the tiling is not a quadratic's alone.
BOOST_AUTO_TEST_CASE_TEMPLATE( theTwoSidesTileTheTriangleOnEveryConfiguration, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutQuadrature< Real > q;
	std::vector< std::pair< std::string, std::function< double( double, double ) > > > cases;
	for ( Configuration const &configuration : configurations< Real >() )
		cases.emplace_back( configuration.name, levelSetOf( configuration.disc ) );
	cases.emplace_back( "cubic", []( double x, double y )
	                    { return 0.05 - ( x - 0.3 )*( x - 0.3 ) - 0.5*( y - 0.4 )*( y - 0.4 ) + 0.8*x*y*( x - 0.2 ); } );
	cases.emplace_back( "quartic, two curves", []( double x, double y )
	                    { double const s = ( x - 0.35 )*( x - 0.35 ) + ( y - 0.3 )*( y - 0.3 ); return ( s - 0.02 )*( 0.09 - s ); } );

	for ( auto const &[ name, f ] : cases )
	{
		int const degree = name.rfind( "cubic", 0 ) == 0 ? 3 : ( name.rfind( "quartic", 0 ) == 0 ? 4 : 2 );
		CutRule< Real > const rule( degree, withGauss< Real >( 12 ) );
		std::vector< Real > const c = coefficientsOf< Real >( rule, f );
		CutClass const certified = rule.classify( c.data() );
		BOOST_TEST( ( rule.build( c.data(), q ) == certified ), name << ": classify() and build() disagree" );
		for ( int a = 0; a <= 2; ++a )
			for ( int b = 0; a + b <= 2; ++b )
			{
				double const whole = monomialOnTriangle( a, b );
				double const sum = integrate( q.inside, a, b ) + integrate( q.outside, a, b );
				// A sum over every leaf's points: round-off grows as the root of
				// their number.
				int const leaves = q.counts.uncutLeaves + q.counts.cutLeaves + q.counts.capped;
				BOOST_TEST( std::abs( sum - whole ) < 100.0*eps*std::sqrt( static_cast< double >( leaves ) )*whole,
				            name << ", x^" << a << " y^" << b << ": " << std::abs( sum - whole )/whole );
			}
		for ( auto const &s : q.surface )
			BOOST_TEST( static_cast< double >( s.weight ) > 0.0 );
		for ( auto const &p : q.inside )
			BOOST_TEST( static_cast< double >( p.weight ) > 0.0 );
		for ( auto const &p : q.outside )
			BOOST_TEST( static_cast< double >( p.weight ) > 0.0 );
	}
}

/*
 * THE RULE'S OWN DERIVATIVE IS THE DERIVATIVE OF ITS POINTS AND WEIGHTS
 * (CutQuadrature::motionCount, EDGE-NEWTON-PLAN.md section 1.4): along a
 * direction in the coefficients, every inside and outside point's x, y and
 * weight against a ladder of central differences of the rule itself, on each
 * configuration whose construction keeps its points through the ladder's
 * widest step. The bound is the ladder's own spread about the middle step h,
 * |D( h ) - D( 4h )| + |D( h ) - D( h/4 )| -- truncation and rounding --
 * with h = eps^( 1/3 ) of the coefficients, the step that balances the two,
 * so each format reads what its own floor resolves.
 *
 * Two closed forms beside it. The two sides tile the triangle, so their
 * weights' motions cancel; and growing a disc's r^2 raises every coefficient
 * by one (the Bernstein basis is a partition of unity), which moves the
 * inside area by the arc inside the triangle over 2r -- the sign and the
 * size of the edge's own velocity. The arc is the exact intersection's, so
 * the second reads the rule's area error's derivative too, printed.
 */
BOOST_AUTO_TEST_CASE_TEMPLATE( theRulesMotionIsTheDerivativeOfItsPointsAndWeights, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	CutRule< Real > const cubicRule( 3 );
	struct Case
	{
		std::string name;
		CutRule< Real > const *rule;
		std::function< double( double, double ) > f;
		Disc const *disc;
	};
	// The shipped configurations, and single cuts of several curvatures and
	// directions, which every format can step through.
	std::vector< Configuration > configurationsHere = configurations< Real >();
	configurationsHere.push_back( { "wide arc, from below", { -0.5, -0.5, 1.2 } } );
	configurationsHere.push_back( { "wide arc, from the right", { 1.2, 0.3, 0.9 } } );
	configurationsHere.push_back( { "wide arc, from above", { 0.4, 1.3, 0.95 } } );
	configurationsHere.push_back( { "tight arc", { 0.0, 0.5, 0.3 } } );
	std::vector< Case > cases;
	for ( Configuration const &configuration : configurationsHere )
		cases.push_back( { configuration.name, &rule, levelSetOf( configuration.disc ), &configuration.disc } );
	cases.push_back( { "cubic", &cubicRule, []( double x, double y )
	                   { return 0.05 - ( x - 0.3 )*( x - 0.3 ) - 0.5*( y - 0.4 )*( y - 0.4 ) + 0.8*x*y*( x - 0.2 ); },
	                   nullptr } );

	auto flatten = []( CutQuadrature< Real > const &q )
	{
		std::vector< double > v;
		for ( auto const *points : { &q.inside, &q.outside } )
			for ( auto const &p : *points )
			{
				v.push_back( static_cast< double >( p.x ) );
				v.push_back( static_cast< double >( p.y ) );
				v.push_back( static_cast< double >( p.weight ) );
			}
		return v;
	};
	auto norm = []( std::vector< double > const &a, std::vector< double > const *b = nullptr )
	{
		double sum = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
		{
			double const d = a[ i ] - ( b ? ( *b )[ i ] : 0.0 );
			sum += d*d;
		}
		return std::sqrt( sum );
	};

	int measured = 0;
	int cut = 0;
	for ( Case const &c : cases )
	{
		std::vector< Real > const at = coefficientsOf< Real >( *c.rule, c.f );
		int const n = c.rule->coefficientCount();
		CutQuadrature< Real > q;
		CutClass const classification = c.rule->build( at.data(), q, true );
		BOOST_TEST( q.motionCount == n );
		BOOST_TEST( q.insideMotion.size() == 3*static_cast< std::size_t >( n )*q.inside.size() );
		BOOST_TEST( q.outsideMotion.size() == 3*static_cast< std::size_t >( n )*q.outside.size() );
		{
			CutQuadrature< Real > plain;
			c.rule->build( at.data(), plain );
			BOOST_TEST( ( plain.motionCount == 0 && plain.insideMotion.empty() && plain.outsideMotion.empty() ) );
			BOOST_TEST( ( flatten( plain ) == flatten( q ) ), c.name << ": asking for the motion moved the rule" );
		}
		if ( classification != CutClass::Cut )
			continue;
		++cut;

		// THE TILING: the two sides' weights move by opposite amounts.
		double scaleOfWeights = 0.0;
		for ( int k = 0; k < n; ++k )
		{
			double insideSum = 0.0, outsideSum = 0.0, size = 0.0;
			for ( std::size_t p = 0; p < q.inside.size(); ++p )
			{
				double const dw = static_cast< double >( q.insideMotion[ 3*n*p + 2*n + k ] );
				insideSum += dw;
				size += std::abs( dw );
			}
			for ( std::size_t p = 0; p < q.outside.size(); ++p )
			{
				double const dw = static_cast< double >( q.outsideMotion[ 3*n*p + 2*n + k ] );
				outsideSum += dw;
				size += std::abs( dw );
			}
			scaleOfWeights = std::max( scaleOfWeights, size );
			BOOST_TEST( std::abs( insideSum + outsideSum ) <= 100.0*eps*size,
			            c.name << ", coefficient " << k << ": the sides' weights move by " << insideSum << " and "
			            << outsideSum << ", which do not cancel" );
		}
		BOOST_TEST( scaleOfWeights > 0.0, c.name << ": a cut rule that does not move" );

		// THE DISC'S r^2: every coefficient raised by one.
		if ( c.disc )
		{
			double areaRate = 0.0;
			for ( std::size_t p = 0; p < q.inside.size(); ++p )
				for ( int k = 0; k < n; ++k )
					areaRate += static_cast< double >( q.insideMotion[ 3*n*p + 2*n + k ] );
			double const exact = discTriangleArc( *c.disc, referenceTriangle )/( 2.0*c.disc->r );
			std::printf( "  %-24s d area/d r^2 %.12e, the arc over 2r %.12e, apart %.2e\n", c.name.c_str(), areaRate,
			             exact, std::abs( areaRate - exact )/exact );
			BOOST_TEST( areaRate > 0.0, c.name << ": the inside does not grow with the disc" );
		}

		// THE LADDER along one direction.
		std::vector< Real > direction( static_cast< std::size_t >( n ) );
		double size = 0.0;
		for ( int k = 0; k < n; ++k )
		{
			direction[ static_cast< std::size_t >( k ) ] = static_cast< Real >( std::sin( 1.7*k + 0.3 ) );
			size = std::max( size, std::abs( static_cast< double >( at[ static_cast< std::size_t >( k ) ] ) ) );
		}
		std::vector< double > analytic;
		for ( auto const *pair : { &q.insideMotion, &q.outsideMotion } )
			for ( std::size_t p = 0; p < pair->size()/( 3*static_cast< std::size_t >( n ) ); ++p )
				for ( int which = 0; which < 3; ++which )
				{
					double sum = 0.0;
					for ( int k = 0; k < n; ++k )
						sum += static_cast< double >( ( *pair )[ 3*n*p + which*n + k ] )
						       *static_cast< double >( direction[ static_cast< std::size_t >( k ) ] );
					analytic.push_back( sum );
				}
		double const h = std::cbrt( eps )*size;
		std::array< std::vector< double >, 3 > d;
		bool kept = true;
		std::array< double, 3 > const steps{ 4.0*h, h, 0.25*h };
		for ( std::size_t s = 0; s < steps.size() && kept; ++s )
		{
			std::vector< Real > up( at ), down( at );
			for ( int k = 0; k < n; ++k )
			{
				up[ static_cast< std::size_t >( k ) ] += static_cast< Real >( steps[ s ] )*direction[ static_cast< std::size_t >( k ) ];
				down[ static_cast< std::size_t >( k ) ] -= static_cast< Real >( steps[ s ] )*direction[ static_cast< std::size_t >( k ) ];
			}
			CutQuadrature< Real > a, b;
			c.rule->build( up.data(), a );
			c.rule->build( down.data(), b );
			if ( a.inside.size() != q.inside.size() || b.inside.size() != q.inside.size()
			     || a.outside.size() != q.outside.size() || b.outside.size() != q.outside.size() )
			{
				kept = false;
				break;
			}
			std::vector< double > const plus = flatten( a ), minus = flatten( b );
			d[ s ].resize( plus.size() );
			for ( std::size_t i = 0; i < plus.size(); ++i )
				d[ s ][ i ] = ( plus[ i ] - minus[ i ] )/( 2.0*steps[ s ] );
		}
		if ( !kept )
		{
			std::printf( "  %-24s the construction changes its points within the ladder: not measured\n",
			             c.name.c_str() );
			continue;
		}
		++measured;
		double const scale = norm( analytic );
		double const miss = norm( analytic, &d[ 1 ] )/scale;
		double const spread = ( norm( d[ 1 ], &d[ 0 ] ) + norm( d[ 1 ], &d[ 2 ] ) )/scale;
		std::printf( "  %-24s the motion against the rule's differences %.3e, the ladder's spread %.3e\n",
		             c.name.c_str(), miss, spread );
		BOOST_TEST( miss <= spread, c.name << ": the rule's motion misses its points' and weights' derivative by "
		            << miss << " of itself, outside the ladder's spread " << spread );
	}
	std::fflush( stdout );
	BOOST_TEST( measured >= 3, measured << " of " << cut << " cut configurations keep their construction "
	            "through the ladder: too few to say anything" );
}

/// THE GEOMETRY ON EACH CONFIGURATION at the shipped construction, against the
/// exact disc-triangle intersection. The floor is the polynomial's own
/// position at epsilon, carried to an area by the perimeter; the tangency's
/// cap adds what the capped children may mislay.
BOOST_AUTO_TEST_CASE_TEMPLATE( eachConfigurationReachesTheFloorInAreaAndArc, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	CutQuadrature< Real > q;

	std::printf( "  %-24s %-8s %11s %11s %6s %6s %6s %6s %7s %6s %8s\n", "configuration", "class",
	             "area err", "arc err", "evals", "subdiv", "depth", "capped", "volume", "surf", "us" );
	for ( Configuration const &configuration : configurations< Real >() )
	{
		std::vector< Real > const c = coefficientsOf< Real >( rule, levelSetOf( configuration.disc ) );
		auto const start = std::chrono::steady_clock::now();
		int const repeats = 20;
		CutClass classification = CutClass::Outside;
		for ( int r = 0; r < repeats; ++r )
			classification = rule.build( c.data(), q );
		double const seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count()/repeats;

		double const area = discTriangleArea( configuration.disc, referenceTriangle );
		double const arc = discTriangleArc( configuration.disc, referenceTriangle );
		double const areaError = std::abs( areaOf( q.inside ) - area );
		double const arcError = std::abs( arcOf( q ) - arc );
		std::printf( "  %-24s %-8s %11.3e %11.3e %6d %6d %6d %6d %7zu %6zu %8.1f\n", configuration.name,
		             classification == CutClass::Cut ? "cut" : ( classification == CutClass::Inside ? "inside" : "outside" ),
		             areaError, arcError, q.counts.levelSetEvaluations, q.counts.subdivisions, q.counts.deepest,
		             q.counts.capped, q.inside.size() + q.outside.size(), q.surface.size(), 1e6*seconds );

		// What R5 allows -- the interface held to a distance, so the area to
		// the arc times it -- and what the depth cap may mislay: each capped
		// child's whole area, and an arc of its diameter.
		double const tolerance = static_cast< double >( rule.options().interfaceTolerance );
		double const childSize = std::pow( 2.0, -rule.options().maximumDepth );
		double const capped = q.counts.capped*0.5*childSize*childSize;
		BOOST_TEST( areaError < arc*tolerance + 200.0*eps + capped,
		            configuration.name << ": area off by " << areaError );
		BOOST_TEST( arcError < 2.0*pi*tolerance + 200.0*eps + 2.0*q.counts.capped*childSize,
		            configuration.name << ": arc off by " << arcError );

		bool const crosses = area > 0.0 && area < 0.5;
		BOOST_TEST( ( classification == ( crosses ? CutClass::Cut : ( area > 0.0 ? CutClass::Inside : CutClass::Outside ) ) ),
		            configuration.name );
	}
}

/// THE CERTIFICATE NEVER CALLS A CLOSED CURVE UNCUT: no corner and no edge
/// sees it, and the Bernstein coefficients do, at every radius down to what
/// the depth cap resolves and below it. The area is right wherever the cap
/// resolves the curve.
BOOST_AUTO_TEST_CASE_TEMPLATE( theCertificateNeverMissesAClosedCurve, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	CutQuadrature< Real > q;
	for ( double radius : { 0.2, 0.04, 1.0e-3, 1.0e-5, 1.0e-9 } )
		for ( Disc disc : { Disc{ 0.3, 0.3, radius }, Disc{ 0.4517, 0.2479, radius }, Disc{ 0.2291, 0.4633, radius } } )
		{
			// The level set scaled so the curve is a feature at the epsilon of
			// its own scale: r^2 is below epsilon of 1 for r = 1e-9.
			double const scale = 1.0/std::max( radius*radius, 1.0e-300 );
			auto f = [ disc, scale ]( double x, double y )
			{
				return scale*( disc.r*disc.r - ( x - disc.cx )*( x - disc.cx ) - ( y - disc.cy )*( y - disc.cy ) );
			};
			std::vector< Real > const c = coefficientsOf< Real >( rule, f );
			BOOST_TEST( ( rule.classify( c.data() ) == CutClass::Cut ), "radius " << radius << " certified uncut" );
			BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );
			// Resolved where the depth cap's children are smaller than the
			// curve and single precision can place it. R5 holds the interface
			// to a distance in the element's reference length, so the area is
			// held to the arc times that distance however small the curve; a
			// curve tangent to a child's edge (r = 0.2 about ( 0.3, 0.3 ) meets
			// x = 0.5) is capped there like any tangency.
			if ( radius > 1.0e3*std::pow( 2.0, -rule.options().maximumDepth ) && radius*radius > 1.0e4*eps )
			{
				double const area = discTriangleArea( disc, referenceTriangle );
				double const arc = discTriangleArc( disc, referenceTriangle );
				double const tolerance = static_cast< double >( rule.options().interfaceTolerance );
				double const childSize = std::pow( 2.0, -rule.options().maximumDepth );
				double const areaError = std::abs( areaOf( q.inside ) - area );
				double const arcError = std::abs( arcOf( q ) - arc );
				BOOST_TEST( areaError < arc*tolerance + 1.0e3*eps*area + q.counts.capped*childSize*childSize,
				            "radius " << radius << ": area off by " << areaError/area << " relative" );
				BOOST_TEST( arcError < 2.0*pi*tolerance + 1.0e3*eps*arc + 2.0*q.counts.capped*childSize,
				            "radius " << radius << ": arc off by " << arcError/arc << " relative" );
			}
		}
}

/// A CLOSED CURVE BESIDE A CUT, which corners and edges cannot see. The
/// level set is ( 0.1 - x - y ) + 40 x y ( 1 - x - y )( x + y )^2: linear on
/// every edge, so the corners split one against two, the edges at vertex 0
/// are cut once and the hypotenuse not at all -- valid by the paper's test --
/// while the bubble raises a second component in the interior. The derivative
/// along the chord's normal is what refuses the element; without it the
/// island is lost. The reference area is a composite rule in x over the
/// lengths of { f > 0 } in y, found by sampling and bisection.
BOOST_AUTO_TEST_CASE_TEMPLATE( aClosedCurveBesideACutIsNotLost, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 5 );
	CutQuadrature< Real > q;
	auto f = []( double x, double y )
	{
		return ( 0.1 - x - y ) + 40.0*x*y*( 1.0 - x - y )*( x + y )*( x + y );
	};
	std::vector< Real > const c = coefficientsOf< Real >( rule, f );
	BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );
	BOOST_TEST( q.counts.subdivisions > 0, "accepted at the root, island and all" );

	std::vector< double > gx, gw;
	gauss01( 8, gx, gw );
	int const panels = 2000;
	int const samples = 400;
	double reference = 0.0;
	for ( int panel = 0; panel < panels; ++panel )
		for ( std::size_t g = 0; g < gx.size(); ++g )
		{
			double const x = ( panel + gx[ g ] )/panels;
			double const top = 1.0 - x;
			double length = 0.0;
			double previousY = 0.0;
			double previous = f( x, 0.0 );
			double enter = previous > 0.0 ? 0.0 : -1.0;
			for ( int k = 1; k <= samples; ++k )
			{
				double const y = top*k/samples;
				double const value = f( x, y );
				if ( ( value > 0.0 ) != ( previous > 0.0 ) )
				{
					double lo = previousY, hi = y;
					for ( int iteration = 0; iteration < 60; ++iteration )
					{
						double const mid = 0.5*( lo + hi );
						if ( ( f( x, mid ) > 0.0 ) == ( previous > 0.0 ) )
							lo = mid;
						else
							hi = mid;
					}
					double const root = 0.5*( lo + hi );
					if ( value > 0.0 )
						enter = root;
					else
						length += root - enter;
				}
				previous = value;
				previousY = y;
			}
			if ( previous > 0.0 )
				length += top - enter;
			reference += gw[ g ]*length/panels;
		}
	double const area = areaOf( q.inside );
	std::printf( "  closed curve beside a cut: area %.12f against %.12f, %d subdivisions\n", area, reference,
	             q.counts.subdivisions );
	BOOST_TEST( std::abs( area - reference ) < 1.0e-6*reference + 1.0e3*eps,
	            "area " << area << " against " << reference );
}

/// A SUB-ELEMENT WHOSE MAP FOLDS IS REFINED, as the paper refines it. This
/// disc, nearly centred on vertex 0, folds the sub-quadrilateral's blending
/// map; with R5 off, so that nothing else refines it first, the Jacobian test
/// is what does, and every weight stays positive and the tiling exact.
BOOST_AUTO_TEST_CASE( aFoldedSubElementIsRefined )
{
	double const eps = epsilonOf< double >();
	CutRuleOptions< double > options = CutRuleOptions< double >::defaults();
	options.interfaceTolerance = std::numeric_limits< double >::infinity();
	options.gaussPoints = 12;
	CutRule< double > const rule( 2, options );
	CutQuadrature< double > q;
	Disc const disc{ -0.0021288289197813892, 0.0054331292667282316, 0.24587768450191744 };
	std::vector< double > const c = coefficientsOf< double >( rule, levelSetOf( disc ) );
	BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );
	BOOST_TEST( q.counts.interfaceRefinements > 0, "the fold was not met: pick another disc" );
	for ( auto const &p : q.inside )
		BOOST_TEST( p.weight > 0.0 );
	for ( auto const &p : q.outside )
		BOOST_TEST( p.weight > 0.0 );
	for ( int a = 0; a <= 2; ++a )
		for ( int b = 0; a + b <= 2; ++b )
		{
			double const whole = monomialOnTriangle( a, b );
			BOOST_TEST( std::abs( integrate( q.inside, a, b ) + integrate( q.outside, a, b ) - whole )
			            < 1.0e3*eps*whole );
		}
}

/// THE ORDER LADDER'S TRIAL (CutRule::buildUnrefined(),
/// meq::CutPlasmaEdge::orderLadder): where build() refines nothing at the
/// interface, the trial is true and its rules are build()'s to the bit; where
/// build() refines, the trial is false, having stopped at the first child R5
/// sent back. On discs of falling radius through the triangle, at m = 2 and
/// R5 at 1e-6 (or its floor, where that is above), which the flattest meets
/// unrefined and the tightest does not.
BOOST_AUTO_TEST_CASE_TEMPLATE( theTrialIsBuildWhereNothingRefinesAndStopsWhereItWould, Real, Scalars )
{
	CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
	options.interfaceOrder = 2;
	options.gaussPoints = meq::cutGaussPoints( 8, 2 );
	options.interfaceTolerance = std::max( options.interfaceTolerance, Real( 1e-6 ) );
	CutRule< Real > const rule( 2, options );
	int unrefined = 0;
	int refined = 0;
	for ( double radius : { 1e4, 40.0, 8.0, 2.0, 0.6, 0.35 } )
	{
		// Centred below and left, so that the arc crosses the triangle.
		Disc const disc{ 0.3 - radius/std::sqrt( 2.0 ), 0.3 - radius/std::sqrt( 2.0 ), radius };
		std::vector< Real > const c = coefficientsOf< Real >( rule, levelSetOf( disc ) );
		CutQuadrature< Real > whole;
		CutQuadrature< Real > trial;
		BOOST_TEST_REQUIRE( ( rule.build( c.data(), whole ) == CutClass::Cut ) );
		bool const passed = rule.buildUnrefined( c.data(), trial );
		BOOST_TEST( passed == ( whole.counts.interfaceRefinements == 0 ), "radius " << radius );
		if ( passed )
		{
			++unrefined;
			BOOST_TEST_REQUIRE( trial.inside.size() == whole.inside.size() );
			BOOST_TEST_REQUIRE( trial.outside.size() == whole.outside.size() );
			BOOST_TEST_REQUIRE( trial.surface.size() == whole.surface.size() );
			bool same = trial.classification == whole.classification;
			for ( std::size_t i = 0; i < whole.inside.size(); ++i )
				same = same && trial.inside[ i ].x == whole.inside[ i ].x && trial.inside[ i ].y == whole.inside[ i ].y
				       && trial.inside[ i ].weight == whole.inside[ i ].weight;
			for ( std::size_t i = 0; i < whole.outside.size(); ++i )
				same = same && trial.outside[ i ].weight == whole.outside[ i ].weight;
			BOOST_TEST( same, "radius " << radius );
		}
		else
		{
			++refined;
			BOOST_TEST( trial.counts.interfaceRefinements == 1, "the trial did not stop at the first" );
		}
	}
	BOOST_TEST( unrefined > 0, "no disc was flat enough: the trial's pass is untested" );
	BOOST_TEST( refined > 0, "no disc was curved enough: the trial's stop is untested" );
}

/// THE DEPTH CAP stops an exact tangency, and the recursion follows the
/// tangency only, so the work grows with the cap and not as 4^depth.
BOOST_AUTO_TEST_CASE_TEMPLATE( theDepthCapStopsATangencyAtACostLinearInTheCap, Real, Scalars )
{
	Disc const tangent{ 0.5, 0.3125, 0.3125 };   // tangent to y = 0 at a dyadic point
	std::vector< int > leaves;
	int const shipped = CutRuleOptions< Real >::defaults().maximumDepth;
	for ( int cap : { shipped/3, 2*shipped/3, shipped } )
	{
		CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
		options.maximumDepth = cap;
		CutRule< Real > const rule( 2, options );
		CutQuadrature< Real > q;
		std::vector< Real > const c = coefficientsOf< Real >( rule, levelSetOf( tangent ) );
		BOOST_TEST( ( rule.build( c.data(), q ) == CutClass::Cut ) );
		BOOST_TEST( q.counts.capped > 0, "the tangency did not reach the cap" );
		BOOST_TEST( q.counts.deepest == cap );
		leaves.push_back( q.counts.uncutLeaves + q.counts.cutLeaves + q.counts.capped );
		std::printf( "  depth cap %2d: %d subdivisions, %d leaves, %d capped\n", cap, q.counts.subdivisions,
		             leaves.back(), q.counts.capped );
	}
	// Linear: the increments per level are equal, not growing.
	double const third = shipped/3;
	double const perLevelLow = ( leaves[ 1 ] - leaves[ 0 ] )/third;
	double const perLevelHigh = ( leaves[ 2 ] - leaves[ 1 ] )/third;
	BOOST_TEST( perLevelHigh <= 1.5*perLevelLow + 1.0 );
}

/// A TANGENCY ALONG A CURVE IS REFUSED, NOT FOLLOWED (R3, CutRule.hpp): a
/// level set that touches zero along an arc -- a double root -- is one-signed
/// in no child along it and has no crossing to construct, so the cap would
/// stop about 1.2 2^depth children, 2e7 at double's depth 24: tens of GB of
/// points, which is where the old ContinuousReaction fixture's 8 GB went.
/// build() and classify() refuse it by name (meq::CutRuleRefusal), a straight
/// double root at degree 2 and a circle's at degree 4. The point tangency the
/// cap is for is not refused, and the bound is read: one below that
/// tangency's own capped count refuses it too, its own count does not.
BOOST_AUTO_TEST_CASE_TEMPLATE( theDepthCapRefusesATangencyAlongACurve, Real, Scalars )
{
	struct Ridge
	{
		int degree;
		char const *name;
		std::function< double( double, double ) > f;
	};
	std::vector< Ridge > const ridges{
		{ 2, "-( x - 0.4 )^2", []( double x, double ) { return -( x - 0.4 )*( x - 0.4 ); } },
		{ 4, "-( |x - c|^2 - 0.3^2 )^2",
		  []( double x, double y )
		  {
			  double const t = ( x - 0.1 )*( x - 0.1 ) + ( y - 0.1 )*( y - 0.1 ) - 0.09;
			  return -t*t;
		  } } };
	for ( Ridge const &ridge : ridges )
	{
		CutRule< Real > const rule( ridge.degree );
		BOOST_TEST( rule.options().maximumCapped == meq::cutCappedBound( 0, rule.options().maximumDepth ) );
		std::vector< Real > const c = coefficientsOf< Real >( rule, ridge.f );
		std::string message;
		try
		{
			CutQuadrature< Real > q;
			rule.build( c.data(), q );
		}
		catch ( meq::CutRuleRefusal const &refusal )
		{
			message = refusal.what();
		}
		BOOST_TEST( message.find( "R3" ) != std::string::npos, ridge.name << ": build() did not refuse the ridge "
		            "by name: '" << message << "'" );
		BOOST_CHECK_THROW( rule.classify( c.data() ), meq::CutRuleRefusal );
	}

	// The point tangency, and the bound read off its default.
	Disc const tangent{ 0.5, 0.3125, 0.3125 };
	CutRule< Real > const shipped( 2 );
	std::vector< Real > const c = coefficientsOf< Real >( shipped, levelSetOf( tangent ) );
	CutQuadrature< Real > q;
	BOOST_CHECK_NO_THROW( shipped.build( c.data(), q ) );
	int const capped = q.counts.capped;
	BOOST_TEST_REQUIRE( capped > 0, "the tangency did not reach the cap" );
	std::printf( "  the point tangency caps %d children against the bound %d\n", capped,
	             shipped.options().maximumCapped );
	CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
	options.maximumCapped = capped;
	CutQuadrature< Real > atBound;
	BOOST_CHECK_NO_THROW( CutRule< Real >( 2, options ).build( c.data(), atBound ) );
	options.maximumCapped = capped - 1;
	CutQuadrature< Real > belowBound;
	BOOST_CHECK_THROW( CutRule< Real >( 2, options ).build( c.data(), belowBound ), meq::CutRuleRefusal );
	options.maximumCapped = -1;
	BOOST_CHECK_THROW( CutRule< Real >( 2, options ), std::invalid_argument );
}

/// THE BOUNDARY CROSSINGS ARE COUNTED EXACTLY, from the Bernstein form
/// (EDGE-NEWTON-PLAN.md section 1.9): a straight cut crosses twice; a circle
/// about ( 0.25, 0.25 ) of radius 0.3, which misses vertex 0 and the
/// hypotenuse, crosses each leg twice -- two arcs, one round the far side and
/// one sliver at vertex 0 -- at every degree that represents it; a closed
/// curve inside crosses nowhere; a vertex on the level set is outside (R1);
/// a level set along an edge is no crossing. The count is what
/// GradShafranovSolver::multiArcElements() names an element by.
BOOST_AUTO_TEST_CASE_TEMPLATE( theBoundaryCrossingsAreCountedExactly, Real, Scalars )
{
	for ( int degree : { 1, 2, 3, 4 } )
	{
		CutRule< Real > const rule( degree );
		auto count = [ & ]( std::function< double( double, double ) > const &f )
		{
			std::vector< Real > const c = coefficientsOf< Real >( rule, f );
			return rule.boundaryCrossings( c.data() );
		};
		BOOST_TEST( count( []( double x, double y ) { return 0.4 - x - 0.5*y; } ) == 2, "degree " << degree );
		BOOST_TEST( count( []( double x, double y ) { return x + y + 2.0; } ) == 0, "degree " << degree );
		BOOST_TEST( count( []( double x, double y ) { return y - 0.5*x; } ) == 2, "degree " << degree );
		BOOST_TEST( count( []( double, double y ) { return y*( 2.0 - y ); } ) == 0, "degree " << degree );
		if ( degree < 2 )
			continue;
		auto circle = []( double cx, double cy, double r, double sign )
		{
			return [ = ]( double x, double y ) { return sign*( r*r - ( x - cx )*( x - cx ) - ( y - cy )*( y - cy ) ); };
		};
		BOOST_TEST( count( circle( 0.25, 0.25, 0.3, 1.0 ) ) == 4, "degree " << degree );
		BOOST_TEST( count( circle( 0.25, 0.25, 0.3, -1.0 ) ) == 4, "degree " << degree );
		BOOST_TEST( count( circle( 0.3, 0.3, 0.1, 1.0 ) ) == 0, "degree " << degree );
		// Four crossings of one leg, which Descartes' rule alone cannot
		// separate: a quartic whose middle pair is 0.1 apart.
		if ( degree >= 4 )
			BOOST_TEST( count( []( double x, double y )
			                   { return y - 4.0e-4 + ( x - 0.15 )*( x - 0.35 )*( x - 0.55 )*( x - 0.75 ); } ) == 4,
			            "degree " << degree );
	}
}

/// R1 ON A WHOLE EDGE: a level set vanishing along an element's edge -- psi_h
/// = psi_b on a Dirichlet edge, from a projected start -- has that edge's
/// coefficients zero in every child touching it. The edge has no area, so it
/// takes the rest's sign: the element is one-signed at once and nothing is
/// refined. Unsnapped, the refinement followed the edge to the depth cap and
/// exhausted memory; snapped outside alone, it left a sliver the
/// construction refused all the way down.
BOOST_AUTO_TEST_CASE_TEMPLATE( aLevelSetAlongAnEdgeIsOutsideAndNotRefined, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	for ( int degree : { 1, 2, 3 } )
	{
		CutRule< Real > const rule( degree );
		CutQuadrature< Real > q;
		// y ( 2 - y ): zero on the edge y = 0, positive elsewhere in the triangle.
		std::vector< Real > const along = coefficientsOf< Real >( rule, []( double, double y ) { return y*( 2.0 - y ); } );
		CutClass const c = rule.build( along.data(), q );
		BOOST_TEST( ( c == CutClass::Inside ), "degree " << degree );
		BOOST_TEST( std::abs( areaOf( q.inside ) - 0.5 ) < 50.0*eps, "degree " << degree << ": inside area "
		            << areaOf( q.inside ) );
		BOOST_TEST( q.counts.subdivisions == 0, "degree " << degree << ": " << q.counts.subdivisions << " subdivisions" );
		// And with the rest negative, outside.
		std::vector< Real > const below = coefficientsOf< Real >( rule, []( double, double y ) { return -y*( 2.0 - y ); } );
		BOOST_TEST( ( rule.build( below.data(), q ) == CutClass::Outside ), "degree " << degree );
		BOOST_TEST( q.counts.subdivisions == 0, "degree " << degree << ": " << q.counts.subdivisions << " subdivisions" );
	}
}

/// R1: a vertex on the level set is outside, and the integral does not notice;
/// crossings closer than the floor are no cut.
BOOST_AUTO_TEST_CASE_TEMPLATE( aVertexOnTheLevelSetIsOutside, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 1 );
	CutQuadrature< Real > q;

	// y - x/2: through vertex 0. Inside { y > x/2 } is the triangle
	// ( 0, 0 ), ( 2/3, 1/3 ), ( 0, 1 ), of area 1/3.
	std::vector< Real > const through = coefficientsOf< Real >( rule, []( double x, double y ) { return y - 0.5*x; } );
	BOOST_TEST( ( rule.build( through.data(), q ) == CutClass::Cut ) );
	BOOST_TEST( q.counts.snappedCorners == 1 );
	BOOST_TEST( std::abs( areaOf( q.inside ) - 1.0/3.0 ) < 50.0*eps );
	BOOST_TEST( std::abs( areaOf( q.outside ) - 1.0/6.0 ) < 50.0*eps );

	// Shifted to put vertex 0 inside by less than the chord floor: the sliver
	// is dropped and the element is the other corners' side.
	double const shift = 0.1*static_cast< double >( rule.options().chordFloor );
	if ( shift > 45.0*eps )
	{
		std::vector< Real > const sliver = coefficientsOf< Real >( rule, [ shift ]( double x, double y ) { return shift - x - y; } );
		BOOST_TEST( ( rule.build( sliver.data(), q ) == CutClass::Cut ) );
		BOOST_TEST( areaOf( q.inside ) == 0.0 );
		BOOST_TEST( std::abs( areaOf( q.outside ) - 0.5 ) < 50.0*eps );
	}
}

/// A DISC ON A MESH: the interface element's order with R5 off, and the floor
/// at the shipped m with it on. MakeCartesian2D's pattern on [ -1, 1 ]^2, each
/// square split on its diagonal; the disc of M-421.
namespace
{
	struct DiscTotals
	{
		double areaError;
		double arcError;
		int cutElements;
		double pointsPerCut;
		double subdivisionsPerCut;
		double microsecondsPerCut;
	};

	template< typename Real >
	DiscTotals discOnMesh( CutRule< Real > const &rule, int cells )
	{
		Disc const disc{ 0.0123, 0.0071, 0.6 };
		double const h = 2.0/cells;
		double area = 0.0, arc = 0.0;
		DiscTotals totals{ 0, 0, 0, 0, 0, 0 };
		CutQuadrature< Real > q;
		double seconds = 0.0;
		for ( int i = 0; i < cells; ++i )
			for ( int j = 0; j < cells; ++j )
			{
				double const x0 = -1.0 + i*h, y0 = -1.0 + j*h;
				double const triangles[ 2 ][ 3 ][ 2 ] = { { { x0, y0 }, { x0 + h, y0 }, { x0 + h, y0 + h } },
				                                          { { x0, y0 }, { x0 + h, y0 + h }, { x0, y0 + h } } };
				for ( auto const &v : triangles )
				{
					std::vector< Real > const c = coefficientsOf< Real >( rule, levelSetOf( disc ), v );
					double const ax = v[ 1 ][ 0 ] - v[ 0 ][ 0 ], ay = v[ 1 ][ 1 ] - v[ 0 ][ 1 ];
					double const bx = v[ 2 ][ 0 ] - v[ 0 ][ 0 ], by = v[ 2 ][ 1 ] - v[ 0 ][ 1 ];
					double const det = ax*by - ay*bx;
					auto const start = std::chrono::steady_clock::now();
					CutClass const classification = rule.build( c.data(), q );
					if ( classification == CutClass::Inside )
					{
						area += 0.5*det;
						continue;
					}
					if ( classification == CutClass::Outside )
						continue;
					seconds += std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
					++totals.cutElements;
					totals.pointsPerCut += static_cast< double >( q.inside.size() + q.outside.size() );
					totals.subdivisionsPerCut += q.counts.subdivisions;
					area += det*areaOf( q.inside );
					for ( auto const &s : q.surface )
					{
						// The physical arc: the reference tangent through the map.
						double const tx = static_cast< double >( s.normalY ), ty = -static_cast< double >( s.normalX );
						arc += static_cast< double >( s.weight )*std::hypot( ax*tx + bx*ty, ay*tx + by*ty );
					}
				}
			}
		totals.areaError = std::abs( area - pi*disc.r*disc.r )/( pi*disc.r*disc.r );
		totals.arcError = std::abs( arc - 2.0*pi*disc.r )/( 2.0*pi*disc.r );
		totals.pointsPerCut /= totals.cutElements;
		totals.subdivisionsPerCut /= totals.cutElements;
		totals.microsecondsPerCut = 1e6*seconds/totals.cutElements;
		return totals;
	}
}

BOOST_AUTO_TEST_CASE( theDiscConvergesAtTheInterfaceElementsOrder )
{
	// Double only: the orders are read above single's floor in no row.
	for ( int m : { 2, 4, 6 } )
	{
		CutRuleOptions< double > options = CutRuleOptions< double >::defaults();
		options.interfaceOrder = m;
		options.interfaceTolerance = std::numeric_limits< double >::infinity();
		CutRule< double > const rule( 2, options );
		std::vector< DiscTotals > rows;
		for ( int cells : { 8, 16, 32 } )
		{
			rows.push_back( discOnMesh( rule, cells ) );
			std::printf( "  m = %d, R5 off, n = %2d: area %.3e, arc %.3e (relative), %d cut\n", m, cells,
			             rows.back().areaError, rows.back().arcError, rows.back().cutElements );
		}
		// m = 6 at n = 32 is within two decades of the floor, so its order is
		// read on the first halving only.
		std::size_t const halvings = m == 6 ? 1 : 2;
		for ( std::size_t k = 0; k < halvings; ++k )
		{
			double const areaOrder = std::log2( rows[ k ].areaError/rows[ k + 1 ].areaError );
			double const arcOrder = std::log2( rows[ k ].arcError/rows[ k + 1 ].arcError );
			std::printf( "  m = %d, halving %zu: area order %.2f, arc order %.2f\n", m, k, areaOrder, arcOrder );
			BOOST_TEST( areaOrder > m + 0.5, "m = " << m << ": area order " << areaOrder );
			BOOST_TEST( arcOrder > m + 0.5, "m = " << m << ": arc order " << arcOrder );
		}
	}
}

BOOST_AUTO_TEST_CASE_TEMPLATE( theShippedRuleReachesTheFloorOnTheDisc, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	for ( int cells : { 8, 16, 32, 64 } )
	{
		DiscTotals const row = discOnMesh( rule, cells );
		std::printf( "  shipped, n = %2d: area %.3e, arc %.3e (relative); %d cut, %.1f points, %.2f subdivisions, "
		             "%.1f us per cut element\n", cells, row.areaError, row.arcError, row.cutElements,
		             row.pointsPerCut, row.subdivisionsPerCut, row.microsecondsPerCut );
		BOOST_TEST( row.areaError < 100.0*eps, "n = " << cells << ": area " << row.areaError );
		BOOST_TEST( row.arcError < 100.0*eps, "n = " << cells << ": arc " << row.arcError );
	}
}

/// THE SLIDE. A disc slid across one triangle, through tangency with an edge
/// at t = 1/2 exactly and through vertex events between, sampled at 2^n + 1
/// positions. The area is continuous, so the largest step between neighbours
/// falls as the sampling halves; a jump at a configuration switch would hold
/// it up. And at every position the area is the exact one, to the floor.
BOOST_AUTO_TEST_CASE_TEMPLATE( theLargestStepFallsAsTheSlideIsRefined, Real, Scalars )
{
	double const eps = epsilonOf< Real >();
	CutRule< Real > const rule( 2 );
	CutQuadrature< Real > q;
	auto discAt = []( double t )
	{
		return Disc{ -0.375 + 1.75*t, 0.3125 + 0.25*( t - 0.5 ), 0.3125 };
	};

	std::vector< double > steps;
	double worstError = 0.0;
	double worstExcess = -1.0;
	for ( int level = 4; level <= 10; ++level )
	{
		int const positions = 1 << level;
		double previous = 0.0;
		double largest = 0.0;
		for ( int i = 0; i <= positions; ++i )
		{
			Disc const disc = discAt( static_cast< double >( i )/positions );
			std::vector< Real > const c = coefficientsOf< Real >( rule, levelSetOf( disc ) );
			rule.build( c.data(), q );
			double const area = areaOf( q.inside );
			// Less what R5 and the cap allow at this position.
			double const childSize = std::pow( 2.0, -rule.options().maximumDepth );
			double const allowed = 2.0*pi*disc.r*static_cast< double >( rule.options().interfaceTolerance )
			                       + q.counts.capped*childSize*childSize;
			double const error = std::abs( area - discTriangleArea( disc, referenceTriangle ) );
			worstError = std::max( worstError, error );
			worstExcess = std::max( worstExcess, error - allowed );
			if ( i > 0 )
				largest = std::max( largest, std::abs( area - previous ) );
			previous = area;
		}
		steps.push_back( largest );
		std::printf( "  slide, 2^%d positions: largest step %.3e\n", level, largest );
	}
	std::printf( "  slide: worst area error over every position %.3e\n", worstError );
	for ( std::size_t k = 0; k + 1 < steps.size(); ++k )
		BOOST_TEST( steps[ k + 1 ] < 0.6*steps[ k ], "the step held at " << steps[ k + 1 ] << " from " << steps[ k ] );
	BOOST_TEST( worstExcess < 200.0*eps, "beyond what R5 and the cap allow by " << worstExcess );
}

/*
 * THE CONSTRUCTION FROM AN ACCURACY TARGET (CutRule.hpp, MEASUREMENTS.md
 * M-599): R5's tolerance the target's share over 2 sqrt( 2 ), above the
 * floor; the order 1 at degree 1 and, above, proportional to the digits of
 * the tolerance, M-429's 2k + extraOrder at 1e-12, never below the degree;
 * and the tolerance an order reaches the inverse, so the two move together.
 */
BOOST_AUTO_TEST_CASE( theConstructionFollowsTheAccuracyTarget )
{
	double const share = meq::cutQuadratureShare;
	BOOST_TEST( meq::cutInterfaceToleranceFor( 5e-7, 1e-12 ) == share*5e-7/( 2.0*std::sqrt( 2.0 ) ),
	            boost::test_tools::tolerance( 1e-14 ) );
	BOOST_TEST( meq::cutInterfaceToleranceFor( 1e-13, 1e-12 ) == 1e-12 );
	BOOST_CHECK_THROW( meq::cutInterfaceToleranceFor( 0.0, 1e-12 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::cutInterfaceToleranceFor( 1.0, 1e-12 ), std::invalid_argument );
	for ( double tolerance : { 1e-12, 1e-9, 1e-6, 1e-3, 1e-1 } )
		BOOST_TEST( meq::cutInterfaceOrderFor( 1, tolerance, 6 ) == 1 );
	for ( int k : { 2, 3, 4 } )
	{
		int const reference = 2*k + 4;
		BOOST_TEST( meq::cutInterfaceOrderFor( k, 1e-12, reference ) == reference );
		BOOST_TEST( meq::cutInterfaceOrderFor( k, 1e-14, reference ) == reference );
		BOOST_TEST( meq::cutInterfaceOrderFor( k, 0.5, reference ) == k );
		int previous = reference;
		for ( double tolerance : { 1e-11, 1e-9, 1e-7, 1e-5, 1e-3 } )
		{
			int const order = meq::cutInterfaceOrderFor( k, tolerance, reference );
			BOOST_TEST( order <= previous );
			BOOST_TEST( order >= k );
			// The order reaches the tolerance it was chosen for, and one less
			// does not, unless the degree's floor holds it up.
			BOOST_TEST( meq::cutInterfaceToleranceReached( k, order, reference ) <= tolerance*( 1.0 + 1e-12 ) );
			if ( order > k )
				BOOST_TEST( meq::cutInterfaceToleranceReached( k, order - 1, reference ) > tolerance );
			previous = order;
		}
		// The order that reaches a tolerance is the order derived from it.
		for ( int m = k; m <= reference; ++m )
			BOOST_TEST( meq::cutInterfaceOrderFor( k, meq::cutInterfaceToleranceReached( k, m, reference ), reference )
			            == m );
	}
	BOOST_TEST( meq::cutInterfaceToleranceReached( 1, 1, 6 ) == 0.0 );
	BOOST_CHECK_THROW( meq::cutInterfaceOrderFor( 0, 1e-6, 6 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::cutInterfaceOrderFor( 3, 1e-6, 2 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::cutInterfaceOrderFor( 2, 0.0, 8 ), std::invalid_argument );
}

/// The volume rules' degree on a cut element's pieces: the neighbours' at
/// MEQ's default target and above, two more a decade below it.
BOOST_AUTO_TEST_CASE( theVolumeDegreeFollowsATightTarget )
{
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, meq::defaultAccuracyTarget ) == 6 );
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, 1e-3 ) == 6 );
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, 1e-7 ) == 8 );
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, 5e-8 ) == 8 );
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, 4.9e-8 ) == 10 );
	BOOST_TEST( meq::cutVolumeDegreeFor( 6, 1e-12 ) == 18 );
	BOOST_CHECK_THROW( meq::cutVolumeDegreeFor( 6, 0.0 ), std::invalid_argument );
}
