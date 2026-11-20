// CE-0's cases on upstream's cut rule, mfem::SimplexCutIntegrationRules: the
// adoption gate of EDGE-NEWTON-PLAN.md section 4.5.
//
// MEQ adopts upstream's rule, and deletes meq::CutRule, when CE-0's properties
// hold on it. This suite runs them through upstream's API in whatever
// precision the build is (double against install-nocuda, single against
// install-single), at the parameters MEQ would hand it -- the DERIVED ones of
// meq::CutPlasmaEdge for a level set of degree k: interface order and volume
// degree both 2k + 4 (SourceIntegrator's extraOrder), and the depth whose
// children are 16 epsilon of the element -- with the level set as dofs on
// MEQ's own potential element, the GaussLobatto L2 triangle. The tables also
// print m = 2, the paper's equal orders at k = 2, which the request to
// upstream quotes.
//
// The cases follow tests/unit/CutRuleTests.cpp one for one, under the same
// names where the property is the same. Three of meq::CutRule's cases test
// internals with no upstream counterpart, and the property each guards is
// tested through upstream's API instead:
//
//   * its shipped options (m, p, R1's snap and floor, R5): upstream has no
//     options object, so the constructor's refusals are tested;
//   * its Bernstein lattice: upstream's Bernstein form is internal, so what
//     it is FOR -- that the rule reads the element's own polynomial at every
//     degree -- is tested on the zero set;
//   * its counts (subdivisions, capped children, snapped corners): upstream
//     reports none, so the cap's cost is read off the point count, and a
//     vertex on the level set off the integral alone.
//
// THE CASES UPSTREAM'S RULE FAILS ARE disabled() AND RUN BY NAME
// (--run_test=<case>): they are the adoption gate, and each message says
// what fails. MEASUREMENTS.md has the numbers. Everything else runs in the
// suite and passes.

#define BOOST_TEST_MODULE SimplexCutRule
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "mfem.hpp"

namespace
{
	double const pi = 3.14159265358979323846;
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	using Function = std::function< double( double, double ) >;
	using Region = mfem::SimplexCutIntegrationRules::Region;

	/// What MEQ hands the rule for a level set of degree k: meq::CutPlasmaEdge's
	/// derived parameters.
	struct Construction
	{
		int order;
		int interfaceOrder;
		int depth;
	};

	/// The depth whose children are 16 epsilon of the element: 24 in double,
	/// 9 in single (M-424).
	int derivedDepth()
	{
		int depth = 0;
		while ( std::pow( 4.0, -( depth + 1.0 ) ) >= 16.0*eps )
			++depth;
		return depth;
	}

	Construction derived( int k )
	{
		return { 2*k + 4, 2*k + 4, derivedDepth() };
	}

	char const *nameOf( Region region )
	{
		return region == Region::Cut ? "cut" : ( region == Region::Inside ? "inside" : "outside" );
	}

	struct Disc
	{
		double cx;
		double cy;
		double r;
	};

	double const referenceTriangle[ 3 ][ 2 ] = { { 0, 0 }, { 1, 0 }, { 0, 1 } };

	/*
	 * THE EXACT DISC-TRIANGLE INTERSECTION, as CutRuleTests computes it: area
	 * by the edge sum of disc-and-wedge areas, arc by the angular intervals of
	 * the circle whose midpoints are inside the triangle.
	 */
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

	/// r^2 - |x - c|^2, a quadratic, so the polynomial is exact and every
	/// error is the rule's.
	Function levelSetOf( Disc const &disc )
	{
		return [ disc ]( double x, double y )
		{
			return disc.r*disc.r - ( x - disc.cx )*( x - disc.cx ) - ( y - disc.cy )*( y - disc.cy );
		};
	}

	/// The element's own polynomial, as MEQ holds it: dofs on the GaussLobatto
	/// L2 triangle of degree k, f evaluated in double at the physical image of
	/// each node and rounded once.
	mfem::Vector dofsOf( mfem::FiniteElement const &fe, Function const &f,
	                     double const ( &v )[ 3 ][ 2 ] = referenceTriangle )
	{
		mfem::IntegrationRule const &nodes = fe.GetNodes();
		mfem::Vector dofs( fe.GetDof() );
		for ( int i = 0; i < nodes.GetNPoints(); ++i )
		{
			double const a = nodes.IntPoint( i ).x, b = nodes.IntPoint( i ).y;
			double const x = v[ 0 ][ 0 ] + ( v[ 1 ][ 0 ] - v[ 0 ][ 0 ] )*a + ( v[ 2 ][ 0 ] - v[ 0 ][ 0 ] )*b;
			double const y = v[ 0 ][ 1 ] + ( v[ 1 ][ 1 ] - v[ 0 ][ 1 ] )*a + ( v[ 2 ][ 1 ] - v[ 0 ][ 1 ] )*b;
			dofs( i ) = static_cast< mfem::real_t >( f( x, y ) );
		}
		return dofs;
	}

	struct Rules
	{
		mfem::IntegrationRule inside;
		mfem::IntegrationRule outside;
		mfem::IntegrationRule surface;

		int volumePoints() const
		{
			return inside.GetNPoints() + outside.GetNPoints();
		}

		/// What the rules say about the element, for comparison with Classify().
		Region region() const
		{
			if ( outside.GetNPoints() == 0 )
				return Region::Inside;
			if ( inside.GetNPoints() == 0 )
				return Region::Outside;
			return Region::Cut;
		}
	};

	Rules rulesOf( mfem::SimplexCutIntegrationRules const &rules, mfem::FiniteElement const &fe,
	               mfem::Vector const &dofs )
	{
		Rules q;
		rules.GetRules( fe, dofs, 0.0, q.inside, q.outside, q.surface );
		return q;
	}

	double weightOf( mfem::IntegrationRule const &rule )
	{
		double sum = 0.0;
		for ( int i = 0; i < rule.GetNPoints(); ++i )
			sum += static_cast< double >( rule.IntPoint( i ).weight );
		return sum;
	}

	double integrate( mfem::IntegrationRule const &rule, int a, int b )
	{
		double sum = 0.0;
		for ( int i = 0; i < rule.GetNPoints(); ++i )
		{
			mfem::IntegrationPoint const &ip = rule.IntPoint( i );
			sum += static_cast< double >( ip.weight )*std::pow( static_cast< double >( ip.x ), a )
			       *std::pow( static_cast< double >( ip.y ), b );
		}
		return sum;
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

	/// The integral of x^a y^b over the polygon { f > 0 } of the reference
	/// triangle for an affine f, fanned from its first vertex.
	double polygonIntegral( Function const &f, int a, int b )
	{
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
		std::vector< double > gx, gw;
		gauss01( 12, gx, gw );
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
		return inside;
	}

	/// The six configurations of EDGE-NEWTON-PLAN.md section 7, CE-0, each a
	/// disc on the reference triangle, as CutRuleTests has them.
	struct Configuration
	{
		char const *name;
		Disc disc;
	};

	std::vector< Configuration > configurations()
	{
		double const depth = std::max( 1.0e-6, 1.0e4*eps );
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

	/// A disc on a mesh: MakeCartesian2D's pattern on [ -1, 1 ]^2, each square
	/// split on its diagonal, the disc of M-421. Relative errors; the physical
	/// arc is the reference arc through the map along the reference tangent,
	/// which is the level set's reference gradient turned.
	struct DiscTotals
	{
		double areaError;
		double arcError;
		int cutElements;
		double pointsPerCut;
		double microsecondsPerCut;
	};

	DiscTotals discOnMesh( Construction const &c, int cells )
	{
		Disc const disc{ 0.0123, 0.0071, 0.6 };
		mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
		mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
		mfem::DenseMatrix dshape( fe.GetDof(), 2 );
		double const h = 2.0/cells;
		double area = 0.0, arc = 0.0, seconds = 0.0;
		DiscTotals totals{ 0, 0, 0, 0, 0 };
		for ( int i = 0; i < cells; ++i )
			for ( int j = 0; j < cells; ++j )
			{
				double const x0 = -1.0 + i*h, y0 = -1.0 + j*h;
				double const triangles[ 2 ][ 3 ][ 2 ] = { { { x0, y0 }, { x0 + h, y0 }, { x0 + h, y0 + h } },
				                                          { { x0, y0 }, { x0 + h, y0 + h }, { x0, y0 + h } } };
				for ( auto const &v : triangles )
				{
					mfem::Vector const dofs = dofsOf( fe, levelSetOf( disc ), v );
					double const ax = v[ 1 ][ 0 ] - v[ 0 ][ 0 ], ay = v[ 1 ][ 1 ] - v[ 0 ][ 1 ];
					double const bx = v[ 2 ][ 0 ] - v[ 0 ][ 0 ], by = v[ 2 ][ 1 ] - v[ 0 ][ 1 ];
					double const det = ax*by - ay*bx;
					auto const start = std::chrono::steady_clock::now();
					Region const region = rules.Classify( fe, dofs, 0.0 );
					if ( region == Region::Inside )
					{
						area += 0.5*det;
						continue;
					}
					if ( region == Region::Outside )
						continue;
					Rules const q = rulesOf( rules, fe, dofs );
					seconds += std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
					++totals.cutElements;
					totals.pointsPerCut += q.volumePoints();
					area += det*weightOf( q.inside );
					for ( int s = 0; s < q.surface.GetNPoints(); ++s )
					{
						mfem::IntegrationPoint const &ip = q.surface.IntPoint( s );
						fe.CalcDShape( ip, dshape );
						double gx = 0.0, gy = 0.0;
						for ( int d = 0; d < fe.GetDof(); ++d )
						{
							gx += dshape( d, 0 )*dofs( d );
							gy += dshape( d, 1 )*dofs( d );
						}
						double const g = std::hypot( gx, gy );
						double const tx = -gy/g, ty = gx/g;
						arc += static_cast< double >( ip.weight )*std::hypot( ax*tx + bx*ty, ay*tx + by*ty );
					}
				}
			}
		totals.areaError = std::abs( area - pi*disc.r*disc.r )/( pi*disc.r*disc.r );
		totals.arcError = std::abs( arc - 2.0*pi*disc.r )/( 2.0*pi*disc.r );
		totals.pointsPerCut /= totals.cutElements;
		totals.microsecondsPerCut = 1e6*seconds/totals.cutElements;
		return totals;
	}
}

/// The counterpart of CutRuleTests' theDefaultsAreTheShippedConstruction:
/// upstream has no options object, and what it refuses is what it cannot
/// build -- an interface order below 1, a negative depth, a non-triangle.
BOOST_AUTO_TEST_CASE( theConstructorRefusesWhatItCannotBuild )
{
	BOOST_CHECK_THROW( mfem::SimplexCutIntegrationRules( 8, 0, 6 ), mfem::ErrorException );
	BOOST_CHECK_THROW( mfem::SimplexCutIntegrationRules( 8, 2, -1 ), mfem::ErrorException );
	mfem::SimplexCutIntegrationRules const rules( 8, 2, 6 );
	mfem::L2_QuadrilateralElement quadrilateral( 2, mfem::BasisType::GaussLobatto );
	mfem::Vector dofs( quadrilateral.GetDof() );
	dofs = 1.0;
	BOOST_CHECK_THROW( rules.Classify( quadrilateral, dofs, 0.0 ), mfem::ErrorException );
	std::printf( "  derived depth: %d (16 epsilon of the element)\n", derivedDepth() );
}

/// The counterpart of theBernsteinFormReproducesThePolynomial: upstream's
/// Bernstein form is internal, and what it is for is that the rule reads the
/// element's own polynomial. A line times a factor positive on the triangle,
/// at every degree 1 to 6: the surface lies on the line, and the inside is
/// the polygon, at the derived parameters.
BOOST_AUTO_TEST_CASE( theRuleReadsTheElementsOwnPolynomialAtEveryDegree )
{
	Function const line = []( double x, double y ) { return 0.3 - 0.7*x + 1.1*y; };
	for ( int degree = 1; degree <= 6; ++degree )
	{
		Construction const c = derived( degree );
		mfem::L2_TriangleElement fe( degree, mfem::BasisType::GaussLobatto );
		mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
		Function const f = [ degree, &line ]( double x, double y )
		{
			return line( x, y )*( 1.0 + 0.2*std::pow( x, degree - 1 ) + 0.1*std::pow( y, degree - 1 ) );
		};
		mfem::Vector const dofs = dofsOf( fe, f );
		BOOST_TEST( ( rules.Classify( fe, dofs, 0.0 ) == Region::Cut ), "degree " << degree );
		Rules const q = rulesOf( rules, fe, dofs );
		double worst = 0.0;
		for ( int s = 0; s < q.surface.GetNPoints(); ++s )
			worst = std::max( worst, std::abs( line( q.surface.IntPoint( s ).x, q.surface.IntPoint( s ).y ) ) );
		BOOST_TEST( worst < 200.0*eps, "degree " << degree << ": the surface is " << worst << " off the line" );
		double const exact = polygonIntegral( line, 0, 0 );
		BOOST_TEST( std::abs( weightOf( q.inside ) - exact ) < 200.0*eps,
		            "degree " << degree << ": inside area " << weightOf( q.inside ) << " against " << exact );
	}
}

/// A one-signed element is certified, and its rule is the whole triangle's
/// at the volume degree, unrefined: the triangle rule of that order alone.
BOOST_AUTO_TEST_CASE( aOneSignedElementIsCertifiedAndKeepsTheWholeTriangle )
{
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
	int const whole = mfem::IntRules.Get( mfem::Geometry::TRIANGLE, c.order ).GetNPoints();

	mfem::Vector const positive = dofsOf( fe, levelSetOf( { 0.3, 0.3, 2.0 } ) );
	BOOST_TEST( ( rules.Classify( fe, positive, 0.0 ) == Region::Inside ) );
	Rules const in = rulesOf( rules, fe, positive );
	BOOST_TEST( in.outside.GetNPoints() == 0 );
	BOOST_TEST( in.surface.GetNPoints() == 0 );
	BOOST_TEST( in.inside.GetNPoints() == whole );
	for ( int a = 0; a <= 4; ++a )
		for ( int b = 0; a + b <= 4; ++b )
			BOOST_TEST( std::abs( integrate( in.inside, a, b ) - monomialOnTriangle( a, b ) )
			            < 20.0*eps*monomialOnTriangle( a, b ) );

	mfem::Vector const negative = dofsOf( fe, levelSetOf( { 3.0, 3.0, 0.5 } ) );
	BOOST_TEST( ( rules.Classify( fe, negative, 0.0 ) == Region::Outside ) );
	Rules const out = rulesOf( rules, fe, negative );
	BOOST_TEST( out.inside.GetNPoints() == 0 );
	BOOST_TEST( out.surface.GetNPoints() == 0 );
	BOOST_TEST( out.outside.GetNPoints() == whole );
}

/// A straight cut is represented exactly by any interface element, so each
/// side and the surface are exact on their own. Upstream's surface rule
/// carries no normals (MEQ's assembly reads none: the coarea form needs only
/// the reference gradient), so the surface is checked on the line instead.
BOOST_AUTO_TEST_CASE( aStraightCutIsIntegratedExactly )
{
	Construction const c = derived( 1 );
	mfem::L2_TriangleElement fe( 1, mfem::BasisType::GaussLobatto );
	mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
	struct Line { double a, b, c; };
	for ( Line const line : { Line{ 1.0, 0.7, -0.5 }, Line{ -1.0, -1.0, 0.8 }, Line{ 0.3, -1.0, 0.45 },
	                          Line{ -2.0, 1.0, 0.0 } } )
	{
		Function const f = [ line ]( double x, double y ) { return line.a*x + line.b*y + line.c; };
		mfem::Vector const dofs = dofsOf( fe, f );
		BOOST_TEST( ( rules.Classify( fe, dofs, 0.0 ) == Region::Cut ) );
		Rules const q = rulesOf( rules, fe, dofs );
		for ( int a = 0; a <= 4; ++a )
			for ( int b = 0; a + b <= 4; ++b )
			{
				double const whole = monomialOnTriangle( a, b );
				double const inside = polygonIntegral( f, a, b );
				BOOST_TEST( std::abs( integrate( q.inside, a, b ) - inside ) < 200.0*eps*whole,
				            "line " << line.a << " " << line.b << " " << line.c << ", x^" << a << " y^" << b );
				BOOST_TEST( std::abs( integrate( q.outside, a, b ) - ( whole - inside ) ) < 200.0*eps*whole );
			}
		// The surface: the segment between the crossings, a vertex included.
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
		double const arc = std::hypot( ends[ 1 ].first - ends[ 0 ].first, ends[ 1 ].second - ends[ 0 ].second );
		BOOST_TEST( std::abs( weightOf( q.surface ) - arc ) < 200.0*eps );
		for ( int s = 0; s < q.surface.GetNPoints(); ++s )
			BOOST_TEST( std::abs( f( q.surface.IntPoint( s ).x, q.surface.IntPoint( s ).y ) ) < 200.0*eps );
	}
}

/// A parabola whose chord is normal to its axis is found node for node by the
/// search, and an interface element of order 2 represents it exactly, so each
/// side and the arc are exact against the closed form.
BOOST_AUTO_TEST_CASE( aParabolicCutIsExactWhereTheInterfaceElementRepresentsIt )
{
	double const ystar = 0.375;
	double const xc = 0.5*( 1.0 - ystar );
	double const curvature = 0.75;
	auto parabola = [ = ]( double x ) { return ystar - curvature*x*( 2.0*xc - x ); };
	Function const f = [ = ]( double x, double y ) { return y - parabola( x ); };

	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
	mfem::Vector const dofs = dofsOf( fe, f );
	BOOST_TEST( ( rules.Classify( fe, dofs, 0.0 ) == Region::Cut ) );
	Rules const q = rulesOf( rules, fe, dofs );

	std::vector< double > gx, gw;
	gauss01( 16, gx, gw );
	for ( int a = 0; a <= 4; ++a )
		for ( int b = 0; a + b <= 4; ++b )
		{
			double inside = 0.0;
			for ( std::size_t i = 0; i < gx.size(); ++i )
			{
				double const x = 2.0*xc*gx[ i ];
				inside += 2.0*xc*gw[ i ]*std::pow( x, a )
				          *( std::pow( 1.0 - x, b + 1 ) - std::pow( parabola( x ), b + 1 ) )/( b + 1 );
			}
			double const whole = monomialOnTriangle( a, b );
			BOOST_TEST( std::abs( integrate( q.inside, a, b ) - inside ) < 100.0*eps*whole, "x^" << a << " y^" << b );
			BOOST_TEST( std::abs( integrate( q.outside, a, b ) - ( whole - inside ) ) < 100.0*eps*whole );
		}

	double arc = 0.0;
	std::vector< double > hx, hw;
	gauss01( 40, hx, hw );
	for ( std::size_t i = 0; i < hx.size(); ++i )
	{
		double const x = 2.0*xc*hx[ i ];
		double const slope = -curvature*( 2.0*xc - 2.0*x );
		arc += 2.0*xc*hw[ i ]*std::sqrt( 1.0 + slope*slope );
	}
	BOOST_TEST( std::abs( weightOf( q.surface ) - arc ) < 100.0*eps );
}

/// EXACTNESS ON EVERY CONFIGURATION: the two sides tile the triangle, so their
/// sum integrates a polynomial of degree up to the volume degree exactly
/// whatever the cut does; Classify() and the rules agree; every weight is
/// positive. Upstream counts no leaves, so the round-off allowance grows as
/// the root of the number of points instead.
BOOST_AUTO_TEST_CASE( theTwoSidesTileTheTriangleOnEveryConfiguration )
{
	std::vector< std::pair< std::string, Function > > cases;
	for ( Configuration const &configuration : configurations() )
		cases.emplace_back( configuration.name, levelSetOf( configuration.disc ) );
	cases.emplace_back( "cubic", []( double x, double y )
	                    { return 0.05 - ( x - 0.3 )*( x - 0.3 ) - 0.5*( y - 0.4 )*( y - 0.4 ) + 0.8*x*y*( x - 0.2 ); } );
	cases.emplace_back( "quartic, two curves", []( double x, double y )
	                    { double const s = ( x - 0.35 )*( x - 0.35 ) + ( y - 0.3 )*( y - 0.3 ); return ( s - 0.02 )*( 0.09 - s ); } );

	for ( auto const &[ name, f ] : cases )
	{
		int const degree = name.rfind( "cubic", 0 ) == 0 ? 3 : ( name.rfind( "quartic", 0 ) == 0 ? 4 : 2 );
		Construction const c = derived( degree );
		mfem::L2_TriangleElement fe( degree, mfem::BasisType::GaussLobatto );
		mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
		mfem::Vector const dofs = dofsOf( fe, f );
		Rules const q = rulesOf( rules, fe, dofs );
		BOOST_TEST( ( rules.Classify( fe, dofs, 0.0 ) == q.region() ), name << ": Classify() and GetRules() disagree" );
		int const points = q.volumePoints();
		for ( int a = 0; a <= c.order; ++a )
			for ( int b = 0; a + b <= c.order; ++b )
			{
				double const whole = monomialOnTriangle( a, b );
				double const sum = integrate( q.inside, a, b ) + integrate( q.outside, a, b );
				BOOST_TEST( std::abs( sum - whole ) < 100.0*eps*std::sqrt( static_cast< double >( points ) )*whole,
				            name << ", x^" << a << " y^" << b << ": " << std::abs( sum - whole )/whole );
			}
		for ( mfem::IntegrationRule const *rule : { &q.inside, &q.outside, &q.surface } )
			for ( int i = 0; i < rule->GetNPoints(); ++i )
				BOOST_TEST( rule->IntPoint( i ).weight > 0.0, name );
	}
}

/// THE GEOMETRY ON EACH CONFIGURATION, against the exact disc-triangle
/// intersection, at the floor -- CE-0's "at the shipped m". Asserted at the
/// derived parameters; the table prints them and higher interface orders,
/// which says at what m the floor is reached on a whole-element disc (h/r
/// 1.7 to 4), since upstream has no a-posteriori check (meq::CutRule's R5)
/// that refines an interface element which does not resolve the curve.
BOOST_AUTO_TEST_CASE( eachConfigurationReachesTheFloorInAreaAndArc,
                      * boost::unit_test::disabled() )
{
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	Construction const shipped = derived( 2 );
	std::printf( "  %3s %-24s %-8s %11s %11s %7s %6s %9s\n", "m", "configuration", "class", "area err", "arc err",
	             "volume", "surf", "us" );
	for ( int m : { 2, 6, shipped.interfaceOrder, 10, 16 } )
	{
		mfem::SimplexCutIntegrationRules const rules( shipped.order, m, shipped.depth );
		for ( Configuration const &configuration : configurations() )
		{
			mfem::Vector const dofs = dofsOf( fe, levelSetOf( configuration.disc ) );
			auto const start = std::chrono::steady_clock::now();
			int const repeats = 5;
			Rules q;
			for ( int r = 0; r < repeats; ++r )
				q = rulesOf( rules, fe, dofs );
			double const seconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count()/repeats;
			Region const region = rules.Classify( fe, dofs, 0.0 );
			double const area = discTriangleArea( configuration.disc, referenceTriangle );
			double const arc = discTriangleArc( configuration.disc, referenceTriangle );
			double const areaError = std::abs( weightOf( q.inside ) - area );
			double const arcError = std::abs( weightOf( q.surface ) - arc );
			std::printf( "  %3d %-24s %-8s %11.3e %11.3e %7d %6d %9.1f\n", m, configuration.name, nameOf( region ), areaError,
			             arcError, q.volumePoints(), q.surface.GetNPoints(), 1e6*seconds );
			if ( m != shipped.interfaceOrder )
				continue;
			BOOST_TEST( areaError < 200.0*eps, configuration.name << ": area off by " << areaError );
			BOOST_TEST( arcError < 200.0*eps, configuration.name << ": arc off by " << arcError );
			bool const crosses = area > 0.0 && area < 0.5;
			BOOST_TEST( ( region == ( crosses ? Region::Cut : ( area > 0.0 ? Region::Inside : Region::Outside ) ) ),
			            configuration.name );
		}
	}
	std::fflush( stdout );
}

/// THE CERTIFICATE NEVER CALLS A CLOSED CURVE UNCUT, at any radius: no corner
/// and no edge sees it, and the Bernstein coefficients do.
BOOST_AUTO_TEST_CASE( theCertificateNeverMissesAClosedCurve )
{
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );
	for ( double radius : { 0.2, 0.04, 1.0e-3, 1.0e-5, 1.0e-9 } )
		for ( Disc disc : { Disc{ 0.3, 0.3, radius }, Disc{ 0.4517, 0.2479, radius }, Disc{ 0.2291, 0.4633, radius } } )
		{
			double const scale = 1.0/( radius*radius );
			Function const f = [ disc, scale ]( double x, double y ) { return scale*levelSetOf( disc )( x, y ); };
			BOOST_TEST( ( rules.Classify( fe, dofsOf( fe, f ), 0.0 ) == Region::Cut ),
			            "radius " << radius << " certified uncut" );
		}
}

/// AND A CLOSED CURVE IS INTEGRATED where the depth's children are smaller
/// than it and the precision can place it, to the floor: CutRuleTests' bound
/// less R5's allowance, which upstream has no counterpart of.
BOOST_AUTO_TEST_CASE( aClosedCurveIsIntegratedWhereTheDepthResolvesIt,
                      * boost::unit_test::disabled() )
{
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	double const childSize = std::pow( 2.0, -c.depth );
	for ( int m : { 2, c.interfaceOrder, 10 } )
	{
		mfem::SimplexCutIntegrationRules const rules( c.order, m, c.depth );
		for ( double radius : { 0.2, 0.04, 1.0e-3, 1.0e-5 } )
			for ( Disc disc : { Disc{ 0.3, 0.3, radius }, Disc{ 0.4517, 0.2479, radius }, Disc{ 0.2291, 0.4633, radius } } )
			{
				if ( !( radius > 1.0e3*childSize && radius*radius > 1.0e4*eps ) )
					continue;
				double const scale = 1.0/( radius*radius );
				Function const f = [ disc, scale ]( double x, double y ) { return scale*levelSetOf( disc )( x, y ); };
				Rules const q = rulesOf( rules, fe, dofsOf( fe, f ) );
				double const area = discTriangleArea( disc, referenceTriangle );
				double const arc = discTriangleArc( disc, referenceTriangle );
				double const areaError = std::abs( weightOf( q.inside ) - area )/area;
				double const arcError = std::abs( weightOf( q.surface ) - arc )/arc;
				std::printf( "  m = %2d, closed curve r = %.0e at ( %.4f, %.4f ): area %.3e, arc %.3e relative\n", m,
				             radius, disc.cx, disc.cy, areaError, arcError );
				if ( m != c.interfaceOrder )
					continue;
				BOOST_TEST( areaError < 1.0e3*eps, "radius " << radius << ": area off by " << areaError << " relative" );
				BOOST_TEST( arcError < 1.0e3*eps, "radius " << radius << ": arc off by " << arcError << " relative" );
			}
	}
	std::fflush( stdout );
}

/// A CLOSED CURVE BESIDE A CUT, which corners and edges cannot see: linear
/// on every edge, the corners split one against two, two edges cut once, the
/// third not at all -- simple by the corner and edge tests -- while a bubble
/// raises a second component in the interior. meq::CutRule refuses such an
/// element by the derivative along the chord's normal; without that the
/// island is lost (M-424). The reference is a composite rule in x over the
/// lengths of { f > 0 } in y. At every interface order and depth.
BOOST_AUTO_TEST_CASE( aClosedCurveBesideACutIsNotLost,
                      * boost::unit_test::disabled() )
{
	Function const f = []( double x, double y )
	{
		return ( 0.1 - x - y ) + 40.0*x*y*( 1.0 - x - y )*( x + y )*( x + y );
	};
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

	mfem::L2_TriangleElement fe( 5, mfem::BasisType::GaussLobatto );
	mfem::Vector const dofs = dofsOf( fe, f );
	Construction const c = derived( 5 );
	for ( int depth : { 6, c.depth } )
		for ( int m : { 5, 6, 10, c.interfaceOrder } )
		{
			mfem::SimplexCutIntegrationRules const rules( c.order, m, depth );
			Rules const q = rulesOf( rules, fe, dofs );
			double const area = weightOf( q.inside );
			std::printf( "  closed curve beside a cut, m = %d, depth %d: area %.12f against %.12f, %d points\n", m,
			             depth, area, reference, q.volumePoints() );
			BOOST_TEST( std::abs( area - reference ) < 1.0e-6*reference + 1.0e3*eps,
			            "m = " << m << ", depth " << depth << ": area " << area << " against " << reference
			            << " -- the island is lost" );
		}
	std::fflush( stdout );
}

/// A SUB-ELEMENT WHOSE MAP WOULD FOLD keeps positive weights and an exact
/// tiling: the disc, nearly centred on vertex 0, that folds meq::CutRule's
/// blending map. Upstream counts no refinements, so whether its own map met
/// the fold is not asserted; the property is.
BOOST_AUTO_TEST_CASE( aFoldedSubElementKeepsPositiveWeightsAndTiles )
{
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	Disc const disc{ -0.0021288289197813892, 0.0054331292667282316, 0.24587768450191744 };
	for ( int m : { 2, c.interfaceOrder } )
	{
		mfem::SimplexCutIntegrationRules const rules( c.order, m, c.depth );
		Rules const q = rulesOf( rules, fe, dofsOf( fe, levelSetOf( disc ) ) );
		BOOST_TEST( ( q.region() == Region::Cut ) );
		for ( mfem::IntegrationRule const *rule : { &q.inside, &q.outside, &q.surface } )
			for ( int i = 0; i < rule->GetNPoints(); ++i )
				BOOST_TEST( rule->IntPoint( i ).weight > 0.0, "m = " << m );
		for ( int a = 0; a <= 2; ++a )
			for ( int b = 0; a + b <= 2; ++b )
			{
				double const whole = monomialOnTriangle( a, b );
				BOOST_TEST( std::abs( integrate( q.inside, a, b ) + integrate( q.outside, a, b ) - whole )
				            < 1.0e3*eps*whole, "m = " << m );
			}
	}
}

/// THE DEPTH STOPS AN EXACT TANGENCY, and the work follows the tangency only,
/// so it grows linearly with the depth and not as 4^depth. Upstream splits a
/// triangle at a touch, and the halves meet the curve at a vertex; the depth
/// is then spent beside that vertex. Counted in points, which is what
/// upstream reports.
BOOST_AUTO_TEST_CASE( theDepthCapStopsATangencyAtACostLinearInTheCap )
{
	Disc const tangent{ 0.5, 0.3125, 0.3125 };   // tangent to y = 0 at a dyadic point
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	mfem::Vector const dofs = dofsOf( fe, levelSetOf( tangent ) );
	std::vector< int > points;
	for ( int cap : { c.depth/3, 2*c.depth/3, c.depth } )
	{
		mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, cap );
		auto const start = std::chrono::steady_clock::now();
		Rules const q = rulesOf( rules, fe, dofs );
		double const us = 1e6*std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
		BOOST_TEST( ( q.region() == Region::Cut ) );
		points.push_back( q.volumePoints() );
		std::printf( "  depth %2d: %d volume points, %d surface; area %.3e, arc %.3e; %.0f us\n", cap, points.back(),
		             q.surface.GetNPoints(), std::abs( weightOf( q.inside ) - discTriangleArea( tangent, referenceTriangle ) ),
		             std::abs( weightOf( q.surface ) - discTriangleArc( tangent, referenceTriangle ) ), us );
	}
	double const third = c.depth/3;
	double const perLevelLow = ( points[ 1 ] - points[ 0 ] )/third;
	double const perLevelHigh = ( points[ 2 ] - points[ 1 ] )/third;
	BOOST_TEST( perLevelHigh <= 1.5*perLevelLow + 1.0, perLevelLow << " then " << perLevelHigh << " points a level" );
	std::fflush( stdout );
}

/// A VERTEX ON THE LEVEL SET, and one inside it by a sliver: the integral
/// does not notice. meq::CutRule snaps the first outside and drops the
/// sliver (R1); upstream integrates both exactly, which is the property.
BOOST_AUTO_TEST_CASE( aVertexOnTheLevelSetIsIntegratedExactly )
{
	Construction const c = derived( 1 );
	mfem::L2_TriangleElement fe( 1, mfem::BasisType::GaussLobatto );
	mfem::SimplexCutIntegrationRules const rules( c.order, c.interfaceOrder, c.depth );

	// y - x/2 through vertex 0: inside is ( 0, 0 ), ( 2/3, 1/3 ), ( 0, 1 ).
	Rules q = rulesOf( rules, fe, dofsOf( fe, []( double x, double y ) { return y - 0.5*x; } ) );
	BOOST_TEST( ( q.region() == Region::Cut ) );
	BOOST_TEST( std::abs( weightOf( q.inside ) - 1.0/3.0 ) < 50.0*eps );
	BOOST_TEST( std::abs( weightOf( q.outside ) - 1.0/6.0 ) < 50.0*eps );

	// Vertex 0 inside by shift: a sliver of area shift^2/2.
	for ( double shift : { 1.5e-11, 1.0e-9, 1.0e-7 } )
	{
		if ( shift < 64.0*eps )
			continue;
		q = rulesOf( rules, fe, dofsOf( fe, [ shift ]( double x, double y ) { return shift - x - y; } ) );
		BOOST_TEST( std::abs( weightOf( q.inside ) - 0.5*shift*shift ) < 50.0*eps, "shift " << shift );
		BOOST_TEST( std::abs( weightOf( q.outside ) - ( 0.5 - 0.5*shift*shift ) ) < 50.0*eps, "shift " << shift );
	}

	// x + y: zero at vertex 0 only, so the element is inside to the integral.
	q = rulesOf( rules, fe, dofsOf( fe, []( double x, double y ) { return x + y; } ) );
	BOOST_TEST( std::abs( weightOf( q.inside ) - 0.5 ) < 50.0*eps );
	BOOST_TEST( std::abs( weightOf( q.outside ) ) < 50.0*eps );
}

/// A DISC ON A MESH converging at the interface element's order: the order
/// read on three meshes at m = 2, as CutRuleTests reads it with R5 off, and
/// m = 4 and 6 within 5e-7 of the disc's area and arc on every mesh.
///
/// THE ORDERS AT m = 4 AND 6 ARE HYPER-RESOLVED, so they are not read. Double
/// reads m = 4 from 3.4e-8 (area) and 1.4e-7 (arc) at n = 8 to 4e-13 at
/// n = 32, and m = 6 from 4.7e-11 to 4e-16, its orders 5.4 to 12; single
/// reads the same n = 8 errors and then its sums' floor, 7e-9 to 1.8e-7, so
/// those orders are the format's. Nothing here needs better than 5e-7, and
/// m = 4 is already there at n = 8: what the higher interface orders must
/// show is that they get there, which an interface treated at m = 2 does not
/// (5.7e-5 at n = 8). The m = 2 ladder, 5.7e-5 to 2.1e-7, carries the order
/// in both builds (MEASUREMENTS.md M-544).
BOOST_AUTO_TEST_CASE( theDiscConvergesAtTheInterfaceElementsOrder )
{
	Construction const c = derived( 2 );
	for ( int m : { 2, 4, 6 } )
	{
		std::vector< DiscTotals > rows;
		for ( int cells : { 8, 16, 32 } )
		{
			rows.push_back( discOnMesh( { c.order, m, c.depth }, cells ) );
			std::printf( "  m = %d, n = %2d: area %.3e, arc %.3e (relative), %d cut\n", m, cells, rows.back().areaError,
			             rows.back().arcError, rows.back().cutElements );
		}
		if ( m > 2 )
		{
			for ( std::size_t k = 0; k < rows.size(); ++k )
			{
				BOOST_TEST( rows[ k ].areaError < 5.0e-7, "m = " << m << ", n = " << ( 8 << k ) << ": the area is "
				            << rows[ k ].areaError << " from the disc's, relative" );
				BOOST_TEST( rows[ k ].arcError < 5.0e-7, "m = " << m << ", n = " << ( 8 << k ) << ": the arc is "
				            << rows[ k ].arcError << " from the disc's, relative" );
			}
			continue;
		}
		for ( std::size_t k = 0; k + 1 < rows.size(); ++k )
		{
			double const areaOrder = std::log2( rows[ k ].areaError/rows[ k + 1 ].areaError );
			double const arcOrder = std::log2( rows[ k ].arcError/rows[ k + 1 ].arcError );
			std::printf( "  m = %d, halving %zu: area order %.2f, arc order %.2f\n", m, k, areaOrder, arcOrder );
			BOOST_TEST( areaOrder > m + 0.5, "m = " << m << ": area order " << areaOrder );
			BOOST_TEST( arcOrder > m + 0.5, "m = " << m << ": arc order " << arcOrder );
		}
	}
	std::fflush( stdout );
}

/// THE RULE MEQ WOULD SHIP REACHES THE FLOOR ON THE DISC: asserted at the
/// derived parameters; the table prints m = 2 and 10 beside them, and the
/// cost per cut element.
BOOST_AUTO_TEST_CASE( theDerivedRuleReachesTheFloorOnTheDisc,
                      * boost::unit_test::disabled() )
{
	Construction const c = derived( 2 );
	for ( int m : { 2, c.interfaceOrder, 10 } )
		for ( int cells : { 8, 16, 32, 64 } )
		{
			DiscTotals const row = discOnMesh( { c.order, m, c.depth }, cells );
			std::printf( "  m = %2d, n = %2d: area %.3e, arc %.3e (relative); %d cut, %.1f points, %.1f us per cut "
			             "element\n", m, cells, row.areaError, row.arcError, row.cutElements, row.pointsPerCut,
			             row.microsecondsPerCut );
			if ( m != c.interfaceOrder )
				continue;
			BOOST_TEST( row.areaError < 100.0*eps, "n = " << cells << ": area " << row.areaError );
			BOOST_TEST( row.arcError < 100.0*eps, "n = " << cells << ": arc " << row.arcError );
		}
	std::fflush( stdout );
}

/// THE SLIDE. A disc slid across one triangle, through tangency with an edge
/// at t = 1/2 exactly and through vertex events between, at 2^n + 1
/// positions. The area is continuous, so the largest step between neighbours
/// falls as the sampling halves; a jump at a configuration switch holds it
/// up. And at every position the area is the exact one, to the floor.
BOOST_AUTO_TEST_CASE( theLargestStepFallsAsTheSlideIsRefined,
                      * boost::unit_test::disabled() )
{
	Construction const c = derived( 2 );
	mfem::L2_TriangleElement fe( 2, mfem::BasisType::GaussLobatto );
	auto discAt = []( double t ) { return Disc{ -0.375 + 1.75*t, 0.3125 + 0.25*( t - 0.5 ), 0.3125 }; };
	for ( int m : { 2, 6, c.interfaceOrder, 10, 16 } )
	{
		mfem::SimplexCutIntegrationRules const rules( c.order, m, c.depth );
		std::vector< double > steps;
		double worstError = 0.0;
		double worstAt = 0.0;
		for ( int level = 4; level <= 10; ++level )
		{
			int const positions = 1 << level;
			double previous = 0.0;
			double largest = 0.0;
			for ( int i = 0; i <= positions; ++i )
			{
				double const t = static_cast< double >( i )/positions;
				Disc const disc = discAt( t );
				double const area = weightOf( rulesOf( rules, fe, dofsOf( fe, levelSetOf( disc ) ) ).inside );
				double const error = std::abs( area - discTriangleArea( disc, referenceTriangle ) );
				if ( error > worstError )
				{
					worstError = error;
					worstAt = t;
				}
				if ( i > 0 )
					largest = std::max( largest, std::abs( area - previous ) );
				previous = area;
			}
			steps.push_back( largest );
		}
		std::printf( "  m = %2d: largest step", m );
		for ( double step : steps )
			std::printf( " %.2e", step );
		std::printf( "; worst area error %.3e at t = %.6f\n", worstError, worstAt );
		if ( m != c.interfaceOrder )
			continue;
		for ( std::size_t k = 0; k + 1 < steps.size(); ++k )
			BOOST_TEST( steps[ k + 1 ] < 0.6*steps[ k ], "m = " << m << ": the step held at " << steps[ k + 1 ]
			            << " from " << steps[ k ] );
		BOOST_TEST( worstError < 200.0*eps, "m = " << m << ": area off by " << worstError << " at t = " << worstAt );
	}
	std::fflush( stdout );
}
