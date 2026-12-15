#include "ThroatPolygon.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meq
{
	ThroatPolygon throatPlane( double zEnd, double plasmaRMax, double arcRadius )
	{
		if ( !( arcRadius > 0.0 ) || !( std::abs( zEnd ) < arcRadius ) )
			throw std::invalid_argument( "meq::throatPlane: the end at z = " + std::to_string( zEnd )
			                             + " is not inside the arc of radius " + std::to_string( arcRadius ) );
		double const chord = std::sqrt( arcRadius*arcRadius - zEnd*zEnd );
		if ( !( plasmaRMax > 0.0 ) || !( plasmaRMax < chord ) )
			throw std::invalid_argument( "meq::throatPlane: the plasma box's outer radius " + std::to_string( plasmaRMax )
			                             + " is not between the axis and the arc, at R = " + std::to_string( chord )
			                             + " on the end" );
		ThroatPolygon out;
		out.radius = { 0.0, plasmaRMax, chord };
		out.z = { zEnd, zEnd, zEnd };
		return out;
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
