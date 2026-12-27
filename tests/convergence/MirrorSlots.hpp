#ifndef MEQ_TESTS_MIRROR_SLOTS_HPP
#define MEQ_TESTS_MIRROR_SLOTS_HPP

// Two families of a mirror's field lines compared, slot by slot.

#include <boost/test/unit_test.hpp>

#include "meq/MirrorGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace meq::tests
{
	/// The largest difference of two families of the same lines, each slot over
	/// the largest of it, and printed under @a what.
	inline std::map<std::string, double> slotsApart( meq::MirrorGeometry const &one, meq::MirrorGeometry const &other, char const *what )
	{
		BOOST_TEST_REQUIRE( one.lines.size() == other.lines.size() );
		BOOST_TEST_REQUIRE( one.s.size() == other.s.size() );
		using Line = meq::MirrorFieldLine;
		std::map<std::string, double> out;
		std::printf( "\n  %s:", what );
		auto const say = [ & ]( char const *name, auto const &read )
		{
			double gap = 0.0, size = 0.0;
			for ( std::size_t l = 0; l < one.lines.size(); ++l )
			{
				std::vector<double> const a = read( one.lines[ l ] ), b = read( other.lines[ l ] );
				BOOST_TEST_REQUIRE( a.size() == b.size() );
				for ( std::size_t j = 0; j < a.size(); ++j )
				{
					gap = std::max( gap, std::abs( a[ j ] - b[ j ] ) );
					size = std::max( size, std::abs( b[ j ] ) );
				}
			}
			std::printf( " %s %.2e", name, gap/size );
			out[ name ] = gap/size;
		};
		say( "R", []( Line const &l ) { return l.radius; } );
		say( "Z", []( Line const &l ) { return l.z; } );
		say( "B", []( Line const &l ) { return l.field; } );
		say( "V'", []( Line const &l ) { return std::vector<double>{ l.vPrime }; } );
		say( "L", []( Line const &l ) { return std::vector<double>{ l.lengthLower, l.lengthUpper }; } );
		say( "dR/dV", []( Line const &l ) { return l.dRdV; } );
		std::printf( "\n" );
		return out;
	}
}

#endif // MEQ_TESTS_MIRROR_SLOTS_HPP
