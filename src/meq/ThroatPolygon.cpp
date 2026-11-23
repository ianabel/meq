#include "ThroatPolygon.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <limits>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		struct Point
		{
			double r;
			double z;
		};

		/// The field-perpendicular unit direction at @a p, along grad psi:
		/// ( B_z, -B_R )/|B|, oriented with @a previous, held where the field
		/// is weaker than @a weak.
		Point directionAt( ConductorField const &field, Point p, Point previous, double weak, bool &held )
		{
			held = false;
			if ( !( p.r > 0.0 ) )
				return previous;
			double bR = 0.0;
			double bZ = 0.0;
			field.poloidalField( p.r, p.z, bR, bZ );
			double const magnitude = std::hypot( bR, bZ );
			if ( !( magnitude > weak ) || !std::isfinite( magnitude ) )
			{
				held = true;
				return previous;
			}
			Point d{ bZ/magnitude, -bR/magnitude };
			if ( d.r*previous.r + d.z*previous.z < 0.0 )
			{
				d.r = -d.r;
				d.z = -d.z;
			}
			return d;
		}

		/// One classical Runge--Kutta step of length @a h from @a p.
		Point rk4( ConductorField const &field, Point p, Point heading, double h, double weak, int &held )
		{
			bool h1 = false, h2 = false, h3 = false, h4 = false;
			Point const k1 = directionAt( field, p, heading, weak, h1 );
			Point const k2 = directionAt( field, { p.r + 0.5*h*k1.r, p.z + 0.5*h*k1.z }, k1, weak, h2 );
			Point const k3 = directionAt( field, { p.r + 0.5*h*k2.r, p.z + 0.5*h*k2.z }, k2, weak, h3 );
			Point const k4 = directionAt( field, { p.r + h*k3.r, p.z + h*k3.z }, k3, weak, h4 );
			held += ( h1 || h2 || h3 || h4 ) ? 1 : 0;
			return { p.r + h*( k1.r + 2.0*k2.r + 2.0*k3.r + k4.r )/6.0,
			         p.z + h*( k1.z + 2.0*k2.z + 2.0*k3.z + k4.z )/6.0 };
		}
	}

	ThroatPolygon throatPolygon( ConductorField const &field, double zThroat, double arcRadius,
	                             std::function< double( double, double ) > const &meshSize,
	                             ThroatPolygonOptions const &options )
	{
		if ( !( arcRadius > 0.0 ) || !( std::abs( zThroat ) < arcRadius ) )
			throw std::invalid_argument( "meq::throatPolygon: the throat at z = " + std::to_string( zThroat )
			                             + " is not inside the arc of radius " + std::to_string( arcRadius ) );
		double const throatSize = meshSize( 0.0, zThroat );
		if ( !( throatSize > 0.0 ) )
			throw std::invalid_argument( "meq::throatPolygon: the mesh size at the throat must be positive" );
		double const epsilon = std::numeric_limits< double >::epsilon();

		ThroatPolygon out;
		out.faceAngle = options.faceAngle.value_or( throatSize/arcRadius );
		out.tolerance = options.tolerance.value_or( std::sqrt( epsilon ) );
		out.weakField = options.weakField.value_or( std::sqrt( out.tolerance ) );
		if ( options.followTo && !( *options.followTo > 0.0 ) )
			throw std::invalid_argument( "meq::throatPolygon: the radius the end follows the field to must be "
			                             "positive" );
		if ( !( out.faceAngle > 0.0 ) || !( out.tolerance > 0.0 ) || !( out.weakField > 0.0 ) )
			throw std::invalid_argument( "meq::throatPolygon: the face angle, the tolerance and the weak-field "
			                             "fraction must be positive" );

		double bR = 0.0;
		double bZ = 0.0;
		field.poloidalField( 0.0, zThroat, bR, bZ );
		double const axisField = std::hypot( bR, bZ );
		if ( !( axisField > 0.0 ) )
			throw std::invalid_argument( "meq::throatPolygon: the conductors' field vanishes at the throat on the "
			                             "axis, so no direction leaves it" );
		double const weak = out.weakField*axisField;

		/*
		 * ADAPTIVE CLASSICAL RUNGE--KUTTA BY STEP DOUBLING, the error of a
		 * step against two half steps held to tolerance times the local mesh
		 * size. A vertex where the arc since the last one reaches the local
		 * size, or the curve has turned twice the face angle since it.
		 */
		Point p{ 0.0, zThroat };
		Point heading{ 1.0, 0.0 };
		out.radius.push_back( 0.0 );
		out.z.push_back( zThroat );
		double arc = 0.0;
		double turned = 0.0;
		// The first step the mesh size; the smallest the tolerance's own
		// length there; the budget the longest outward curve the arc admits,
		// a quarter turn and a radius, over that smallest step.
		double h = throatSize;
		double const smallest = out.tolerance*throatSize;
		long const budget = static_cast< long >( ( 0.5*std::numbers::pi + 1.0 )*arcRadius/smallest );
		for ( long step = 0;; ++step )
		{
			if ( step > budget )
				throw std::runtime_error( "meq::throatPolygon: the curve did not reach the arc within its step budget" );
			double const local = meshSize( p.r, p.z );
			double const allowed = out.tolerance*local;
			int held = 0;
			Point const whole = rk4( field, p, heading, h, weak, held );
			int heldHalf = 0;
			Point const half = rk4( field, p, heading, 0.5*h, weak, heldHalf );
			bool dummy = false;
			Point const midHeading = directionAt( field, half, heading, weak, dummy );
			Point const twice = rk4( field, half, midHeading, 0.5*h, weak, heldHalf );
			double const error = std::hypot( whole.r - twice.r, whole.z - twice.z );
			if ( error > allowed && h > smallest )
			{
				h *= 0.5;
				continue;
			}
			// The arc: land on it exactly, by bisection of the step's length.
			Point next = twice;
			bool last = std::hypot( next.r, next.z ) >= arcRadius;
			if ( last )
			{
				double low = 0.0, high = h;
				while ( high - low > epsilon*arcRadius
				        && 0.5*( low + high ) > low && 0.5*( low + high ) < high )
				{
					double const middle = 0.5*( low + high );
					int ignore = 0;
					Point const trial = rk4( field, p, heading, middle, weak, ignore );
					( std::hypot( trial.r, trial.z ) >= arcRadius ? high : low ) = middle;
				}
				int ignore = 0;
				next = rk4( field, p, heading, high, weak, ignore );
				double const scale = arcRadius/std::hypot( next.r, next.z );
				next.r *= scale;
				next.z *= scale;
			}
			// BEYOND THE REACH ASKED, STRAIGHT TO THE ARC along the tangent the
			// field gave last: |p + t heading| = arcRadius, t > 0.
			if ( options.followTo && p.r >= *options.followTo )
			{
				if ( out.radius.back() != p.r || out.z.back() != p.z )
				{
					out.radius.push_back( p.r );
					out.z.push_back( p.z );
				}
				out.followedTo = out.radius.size() - 1;
				double const b = p.r*heading.r + p.z*heading.z;
				double const c = p.r*p.r + p.z*p.z - arcRadius*arcRadius;
				double const t = -b + std::sqrt( b*b - c );
				Point end{ p.r + t*heading.r, p.z + t*heading.z };
				double const scale = arcRadius/std::hypot( end.r, end.z );
				end.r *= scale;
				end.z *= scale;
				if ( !( end.r > p.r ) )
					throw std::invalid_argument( "meq::throatPolygon: the end's straight run from R = "
					                             + std::to_string( p.r ) + " does not run outwards" );
				out.radius.push_back( end.r );
				out.z.push_back( end.z );
				return out;
			}
			if ( !( next.r > p.r ) )
				throw std::invalid_argument( "meq::throatPolygon: the field-perpendicular line from the throat turns "
				                             "back towards the axis at R = " + std::to_string( p.r ) + ", z = "
				                             + std::to_string( p.z ) + "; the box's ends must run outwards" );
			Point newHeading{ next.r - p.r, next.z - p.z };
			double const length = std::hypot( newHeading.r, newHeading.z );
			newHeading.r /= length;
			newHeading.z /= length;
			double const turn = std::abs( std::atan2( heading.r*newHeading.z - heading.z*newHeading.r,
			                                          heading.r*newHeading.r + heading.z*newHeading.z ) );
			// A face may turn by no more than the face angle between its
			// vertices: a longer step is retried shorter.
			if ( !last && turned + turn > out.faceAngle && h > smallest )
			{
				h *= 0.5;
				continue;
			}
			arc += length;
			turned += turn;
			heading = newHeading;
			p = next;
			++out.steps;
			out.heldSteps += held > 0 ? 1 : 0;
			if ( last )
			{
				out.radius.push_back( p.r );
				out.z.push_back( p.z );
				out.followedTo = out.radius.size() - 1;
				return out;
			}
			if ( arc >= meshSize( p.r, p.z ) - smallest || turned >= 0.5*out.faceAngle )
			{
				out.radius.push_back( p.r );
				out.z.push_back( p.z );
				arc = 0.0;
				turned = 0.0;
			}
			// The next step: doubled when this one's error is under the
			// tolerance by the factor a doubling costs a fourth-order step,
			// 2^5, and never longer than the local mesh size.
			if ( error*32.0 < allowed )
				h *= 2.0;
			// And never past the next vertex the local size places.
			double const spacing = meshSize( p.r, p.z );
			h = std::max( smallest, std::min( h, arc < spacing ? spacing - arc : spacing ) );
		}
	}

	double aboveThroatPolygon( ThroatPolygon const &polygon, double radius, double z )
	{
		std::vector< double > const &r = polygon.radius;
		if ( r.empty() )
			throw std::invalid_argument( "meq::aboveThroatPolygon: the polygon has no vertices" );
		if ( radius <= r.front() )
			return z - polygon.z.front();
		if ( radius >= r.back() )
			return z - polygon.z.back();
		auto const at = std::upper_bound( r.begin(), r.end(), radius );
		std::size_t const j = static_cast< std::size_t >( at - r.begin() );
		double const t = ( radius - r[ j - 1 ] )/( r[ j ] - r[ j - 1 ] );
		return z - ( ( 1.0 - t )*polygon.z[ j - 1 ] + t*polygon.z[ j ] );
	}
}
