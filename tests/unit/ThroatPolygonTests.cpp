// Unit tests for src/meq/ThroatPolygon: a mirror box's end fitted to the field
// (EDGE-NEWTON-PLAN.md section 1.9, assumption 2).
//
// The end is the field-perpendicular line through the throat on the axis, out
// to the mesh's arc, as a polygon of straight faces. What is asserted:
//
//   * A CLOSED FORM: on the midplane of two equal coaxial coils B_R is zero by
//     symmetry, so the line from ( 0, 0 ) is z = 0 EXACTLY, across the full
//     width.
//   * THE FIT: on a bent end (the throat on one coil's midplane, a second coil
//     off it) every face the end follows the field on has its normal within
//     the face angle of B at both of its vertices, which lie on the curve; and
//     followed through the winding the end turns back, which is why it
//     follows the field across the plasma's reach and runs straight beyond.
//   * THE ENDS: the first vertex is ( 0, z_throat ) exactly and the last on
//     the arc to round-off.
//   * THE PARAMETERS, each read off its derived default: a smaller face angle
//     and a smaller mesh size each give more vertices, and the fit holds at
//     the angle asked; the tolerance moves the step count.
//   * THE REFUSALS.
//
// MFEM-FREE, like the unit under test, so CI can run it.

#define BOOST_TEST_MODULE ThroatPolygonTests
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>

#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/ThroatPolygon.hpp"

namespace
{
	/// Two equal coaxial coils about z = 0.
	meq::ConductorField pair()
	{
		meq::ConductorField field;
		field.add( meq::Coil( 0.5, -0.5, 0.05, 0.1, 1.0e6 ) );
		field.add( meq::Coil( 0.5, 0.5, 0.05, 0.1, 1.0e6 ) );
		return field;
	}

	/// A coil whose midplane is the throat, as a mirror's throat is its
	/// pack's, and a weaker one below off its axis line: the far coil's B_R
	/// bends the end away from the plane.
	meq::ConductorField skewed()
	{
		meq::ConductorField field;
		field.add( meq::Coil( 0.5, 0.0, 0.05, 0.1, 1.0e6 ) );
		field.add( meq::Coil( 0.7, -0.6, 0.05, 0.1, 6.0e5 ) );
		return field;
	}

	double constantSize( double, double )
	{
		return 0.05;
	}

	/// The largest angle, radians, between a face's normal and B at either of
	/// its vertices, over faces whose vertices both see a field above @a weak
	/// of the field at the throat.
	double worstFaceAngle( meq::ConductorField const &field, meq::ThroatPolygon const &polygon, double weak )
	{
		double bR = 0.0, bZ = 0.0;
		field.poloidalField( 0.0, polygon.z.front(), bR, bZ );
		double const floor = weak*std::hypot( bR, bZ );
		double worst = 0.0;
		for ( std::size_t i = 0; i < polygon.followedTo; ++i )
		{
			double const tR = polygon.radius[ i + 1 ] - polygon.radius[ i ];
			double const tZ = polygon.z[ i + 1 ] - polygon.z[ i ];
			double const length = std::hypot( tR, tZ );
			for ( std::size_t j : { i, i + 1 } )
			{
				field.poloidalField( polygon.radius[ j ], polygon.z[ j ], bR, bZ );
				double const b = std::hypot( bR, bZ );
				if ( !( b > floor ) )
					continue;
				// B along the face's tangent is the sine of the angle between B
				// and the face's normal.
				worst = std::max( worst, std::asin( std::min( 1.0, std::abs( bR*tR + bZ*tZ )/( b*length ) ) ) );
			}
		}
		return worst;
	}
}

BOOST_AUTO_TEST_CASE( onAMidplaneTheEndIsThePlaneExactly )
{
	meq::ConductorField const field = pair();
	meq::ThroatPolygon const polygon = meq::throatPolygon( field, 0.0, 2.0, constantSize );
	double worst = 0.0;
	for ( double z : polygon.z )
		worst = std::max( worst, std::abs( z ) );
	std::printf( "  the pair's midplane: %zu vertices, %d steps, %d held in the null; largest |z| %.3e\n",
	             polygon.radius.size(), polygon.steps, polygon.heldSteps, worst );
	BOOST_TEST( worst <= 1.0e-12, "the end on a symmetric midplane leaves z = 0 by " << worst );
	BOOST_TEST( polygon.radius.front() == 0.0 );
	BOOST_TEST( polygon.z.front() == 0.0 );
	BOOST_TEST( std::abs( std::hypot( polygon.radius.back(), polygon.z.back() ) - 2.0 )
	            <= 4.0*std::numeric_limits< double >::epsilon()*2.0 );
	for ( std::size_t i = 1; i < polygon.radius.size(); ++i )
		BOOST_TEST( polygon.radius[ i ] > polygon.radius[ i - 1 ] );
}

/// Followed all the way the skewed end turns back: through the winding's null
/// the far coil's B_R sets the direction, and beyond it the line circles the
/// coil. Which is why the end follows the field across the plasma's reach only
/// (ThroatPolygonOptions::followTo), and is straight beyond it.
BOOST_AUTO_TEST_CASE( followedThroughAWindingTheEndTurnsBack )
{
	BOOST_CHECK_THROW( meq::throatPolygon( skewed(), 0.0, 2.0, constantSize ), std::invalid_argument );
	meq::ThroatPolygonOptions inside;
	inside.followTo = 0.4;
	meq::ThroatPolygon const polygon = meq::throatPolygon( skewed(), 0.0, 2.0, constantSize, inside );
	BOOST_TEST( polygon.followedTo + 2 == polygon.radius.size(), "the straight run is one face" );
	BOOST_TEST( polygon.radius[ polygon.followedTo ] >= 0.4 );
	BOOST_TEST( std::abs( std::hypot( polygon.radius.back(), polygon.z.back() ) - 2.0 )
	            <= 4.0*std::numeric_limits< double >::epsilon()*2.0 );
}

namespace
{
	/// The skewed end followed to R = 0.4, inside the coil's inner edge.
	meq::ThroatPolygonOptions followedInside()
	{
		meq::ThroatPolygonOptions options;
		options.followTo = 0.4;
		return options;
	}
}

BOOST_AUTO_TEST_CASE( everyFacesNormalIsWithinTheFaceAngleOfTheField )
{
	meq::ConductorField const field = skewed();
	meq::ThroatPolygon const polygon = meq::throatPolygon( field, 0.0, 2.0, constantSize, followedInside() );
	double const worst = worstFaceAngle( field, polygon, polygon.weakField );
	double bend = 0.0;
	for ( double z : polygon.z )
		bend = std::max( bend, std::abs( z ) );
	std::printf( "  skewed: %zu vertices, face angle %.4e (derived), worst face against B %.4e, the end bends to "
	             "|z| %.4f\n", polygon.radius.size(), polygon.faceAngle, worst, bend );
	BOOST_TEST( polygon.faceAngle == 0.05/2.0, "the derived face angle is the throat's size over the arc" );
	BOOST_TEST( bend > 1.0e-3, "the skewed end does not bend, so the fit is not tested" );
	BOOST_TEST( worst <= polygon.faceAngle*( 1.0 + 1.0e-3 ),
	            "a face is " << worst << " from the field against the face angle " << polygon.faceAngle );
}

BOOST_AUTO_TEST_CASE( eachParameterIsReadOffItsDefault )
{
	meq::ConductorField const field = skewed();
	meq::ThroatPolygon const derived = meq::throatPolygon( field, 0.0, 2.0, constantSize, followedInside() );

	meq::ThroatPolygonOptions tighter = followedInside();
	tighter.faceAngle = 0.02*derived.faceAngle;
	meq::ThroatPolygon const fine = meq::throatPolygon( field, 0.0, 2.0, constantSize, tighter );
	BOOST_TEST( fine.faceAngle == *tighter.faceAngle );
	BOOST_TEST( fine.radius.size() > derived.radius.size() );
	BOOST_TEST( worstFaceAngle( field, fine, fine.weakField ) <= fine.faceAngle*( 1.0 + 1.0e-3 ) );

	meq::ThroatPolygon const small = meq::throatPolygon( field, 0.0, 2.0, []( double, double ) { return 0.02; },
	                                                     followedInside() );
	BOOST_TEST( small.radius.size() > derived.radius.size() );

	meq::ThroatPolygonOptions loose = followedInside();
	loose.tolerance = 1.0e-3;
	meq::ThroatPolygon const coarse = meq::throatPolygon( field, 0.0, 2.0, constantSize, loose );
	BOOST_TEST( coarse.tolerance == 1.0e-3 );
	BOOST_TEST( coarse.weakField == std::sqrt( 1.0e-3 ) );
	BOOST_TEST( coarse.steps < derived.steps );

	// A weak-field fraction above the field's own along the end, which grows
	// from the axis towards the coil, holds the direction where it is under it.
	meq::ThroatPolygonOptions weak = followedInside();
	weak.weakField = 1.2;
	meq::ThroatPolygon const held = meq::throatPolygon( field, 0.0, 2.0, constantSize, weak );
	meq::ThroatPolygon const heldDerived = derived;
	BOOST_TEST( held.weakField == 1.2 );
	BOOST_TEST( held.heldSteps > heldDerived.heldSteps );
	std::printf( "  vertices: derived %zu, a fiftieth of the face angle %zu, size 0.02 %zu; steps derived %d, "
	             "tolerance 1e-3 %d; held at weak 1.2 %d against %d\n", derived.radius.size(), fine.radius.size(),
	             small.radius.size(), derived.steps, coarse.steps, held.heldSteps, heldDerived.heldSteps );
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
	meq::ConductorField const field = pair();
	BOOST_CHECK_THROW( meq::throatPolygon( field, 2.5, 2.0, constantSize ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::throatPolygon( field, 0.0, 2.0, []( double, double ) { return 0.0; } ),
	                   std::invalid_argument );
	meq::ThroatPolygonOptions bad;
	bad.faceAngle = -1.0;
	BOOST_CHECK_THROW( meq::throatPolygon( field, 0.0, 2.0, constantSize, bad ), std::invalid_argument );
	meq::ThroatPolygonOptions nowhere;
	nowhere.followTo = 0.0;
	BOOST_CHECK_THROW( meq::throatPolygon( field, 0.0, 2.0, constantSize, nowhere ), std::invalid_argument );
	meq::ConductorField const none;
	BOOST_CHECK_THROW( meq::throatPolygon( none, 0.0, 2.0, constantSize ), std::invalid_argument );
}
