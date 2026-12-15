// Unit tests for src/meq/ThroatPolygon: a mirror box's end, meshed
// (EDGE-NEWTON-PLAN.md section 1.9, assumption 2).
//
// The end is the plane z = z_end from the axis to the mesh's arc, as a polygon
// of element faces. What is asserted:
//
//   * THE PLANE: the vertices are ( 0, z_end ), ( PlasmaRMax, z_end ) and the
//     arc at z_end, exactly.
//   * THE SIDE of a point, read against the polygon's height at its R and held
//     level beyond the last vertex.
//   * THE REFUSALS: an end outside the arc, and a plasma box that does not lie
//     strictly between the axis and the arc on the end.
//
// MFEM-FREE, like the unit under test, so CI can run it.

#define BOOST_TEST_MODULE ThroatPolygonTests
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <stdexcept>
#include <vector>

#include "meq/ThroatPolygon.hpp"

BOOST_AUTO_TEST_CASE( theEndIsThePlaneFromTheAxisThroughTheBoxToTheArc )
{
	for ( double const z : { -1.5, 1.5 } )
	{
		meq::ThroatPolygon const end = meq::throatPlane( z, 0.75, 3.4 );
		BOOST_TEST( ( end.radius == std::vector<double>{ 0.0, 0.75, std::sqrt( 3.4*3.4 - 1.5*1.5 ) } ),
		            boost::test_tools::per_element() );
		BOOST_TEST( ( end.z == std::vector<double>{ z, z, z } ), boost::test_tools::per_element() );
		BOOST_TEST( std::abs( std::hypot( end.radius.back(), end.z.back() ) - 3.4 ) <= 4.0e-16*3.4 );
		BOOST_TEST( meq::aboveThroatPolygon( end, 0.3, z ) == 0.0 );
		BOOST_TEST( meq::aboveThroatPolygon( end, 2.0, z + 0.1 ) > 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( theSideOfAnEndIsReadAgainstItsHeight )
{
	meq::ThroatPolygon polygon;
	polygon.radius = { 0.0, 1.0, 2.0 };
	polygon.z = { 0.5, 0.6, 0.4 };
	BOOST_TEST( meq::aboveThroatPolygon( polygon, 0.5, 0.56 ) > 0.0 );
	BOOST_TEST( meq::aboveThroatPolygon( polygon, 0.5, 0.54 ) < 0.0 );
	BOOST_TEST( std::abs( meq::aboveThroatPolygon( polygon, 1.5, 0.5 ) ) < 1.0e-15 );
	BOOST_TEST( meq::aboveThroatPolygon( polygon, 3.0, 0.41 ) > 0.0 );
}

BOOST_AUTO_TEST_CASE( whatHasNoEndIsRefused )
{
	BOOST_CHECK_THROW( meq::throatPlane( 2.5, 0.75, 2.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::throatPlane( 0.0, 0.75, 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::throatPlane( 1.5, 0.0, 3.4 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::throatPlane( 1.5, 3.1, 3.4 ), std::invalid_argument );
	meq::ThroatPolygon const none;
	BOOST_CHECK_THROW( meq::aboveThroatPolygon( none, 0.0, 0.0 ), std::invalid_argument );
}
