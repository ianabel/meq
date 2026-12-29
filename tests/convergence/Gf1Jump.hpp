// THE gf1-jump CASE'S TABLES, for the tests that run it
// (tools/mirror-band/mb1.py, MIRROR-BAND-PLAN.md MB-1): GF1
// (tools/geq-benchmark/cases/gf1, three species in the midplane gauge) with
// every table cut to Psi in [ alpha, 1 - alpha ] and stretched to [ 0, 1 ],
// so that every density, temperature and omega stands sloped at both labels
// and F jumps there. One implementation of the cut, which mb1.py's matches:
// the table's own cubic Hermite interpolant read at uniform knots.

#ifndef MEQ_TESTS_GF1_JUMP_HPP
#define MEQ_TESTS_GF1_JUMP_HPP

#include <boost/test/unit_test.hpp>

#include "SourceTree.hpp"

#include "meq/Profiles.hpp"

#include <array>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace meq::test::gf1jump
{
	inline char const *const caseDirectory = "tools/geq-benchmark/cases/gf1";
	inline char const *const tables[] = { "n_electron", "n_carbon", "T_electron", "T_deuterium", "T_carbon",
	                                      "omega" };
	/// mb1.py's cut: Psi in [ alpha, 1 - alpha ] stretched to [ 0, 1 ].
	inline double const alpha = 0.08;
	inline int const cutKnots = 1025;

	/// The case's table @a stem cut and stretched as mb1.py cuts it, the
	/// table's own cubic Hermite interpolant read at 1025 uniform knots.
	inline std::vector<meq::Knot> cutKnotsOf( std::string const &stem )
	{
		std::ifstream in( meq::test::sourcePath( std::string( caseDirectory ) + "/" + stem + ".dat" ) );
		BOOST_TEST_REQUIRE( static_cast<bool>( in ), "no table " << stem );
		std::vector<std::array<double, 3>> rows;
		std::string line;
		while ( std::getline( in, line ) )
		{
			if ( line.empty() || line[ 0 ] == '#' )
				continue;
			std::istringstream row( line );
			std::array<double, 3> r{};
			row >> r[ 0 ] >> r[ 1 ] >> r[ 2 ];
			rows.push_back( r );
		}
		BOOST_TEST_REQUIRE( rows.size() > 2u );
		double const width = 1.0 - 2.0*alpha;
		std::vector<meq::Knot> knots;
		for ( int i = 0; i < cutKnots; ++i )
		{
			double const p = i/static_cast<double>( cutKnots - 1 );
			double const x = alpha + width*p;
			std::size_t lo = 0, hi = rows.size() - 1;
			while ( hi - lo > 1 )
			{
				std::size_t const mid = ( lo + hi )/2;
				( rows[ mid ][ 0 ] <= x ? lo : hi ) = mid;
			}
			double const h = rows[ hi ][ 0 ] - rows[ lo ][ 0 ];
			double const s = ( x - rows[ lo ][ 0 ] )/h;
			double const value = ( 2*s*s*s - 3*s*s + 1 )*rows[ lo ][ 1 ] + ( s*s*s - 2*s*s + s )*h*rows[ lo ][ 2 ]
			                     + ( -2*s*s*s + 3*s*s )*rows[ hi ][ 1 ] + ( s*s*s - s*s )*h*rows[ hi ][ 2 ];
			double const slope = ( ( 6*s*s - 6*s )*rows[ lo ][ 1 ] + ( 3*s*s - 4*s + 1 )*h*rows[ lo ][ 2 ]
			                       + ( -6*s*s + 6*s )*rows[ hi ][ 1 ] + ( 3*s*s - 2*s )*h*rows[ hi ][ 2 ] )/h;
			knots.push_back( meq::Knot{ p, value, slope*width } );
		}
		return knots;
	}

	/// cutKnotsOf( @a stem ) written into @a directory; its absolute path.
	/// @a writer names the test, for the file's header.
	inline std::string cutTable( std::string const &directory, std::string const &stem, std::string const &writer )
	{
		std::string const path = std::filesystem::absolute( directory + "/" + stem + ".dat" ).string();
		std::ofstream out( path );
		out << "# " << stem << " of GF1 cut to [ " << alpha << ", " << 1.0 - alpha << " ] and stretched: " << writer
		    << "\n";
		char buffer[ 96 ];
		for ( meq::Knot const &k : cutKnotsOf( stem ) )
		{
			std::snprintf( buffer, sizeof buffer, "%.17e %.17e %.17e\n", k.psi, k.value, k.derivative );
			out << buffer;
		}
		return path;
	}

	/// GF1's configuration with every table replaced by its cut, written
	/// into @a directory: the case's meq.toml as shipped otherwise.
	inline std::string configText( std::string const &directory, std::string const &writer )
	{
		std::string text = meq::test::shippedConfig( std::string( caseDirectory ) + "/meq.toml" );
		for ( char const *stem : tables )
		{
			std::string const name = std::string( stem ) + ".dat\"";
			std::size_t const at = text.find( name );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration names no " << name );
			std::size_t const open = text.rfind( '"', at );
			text.replace( open + 1, at + name.size() - 1 - ( open + 1 ), cutTable( directory, stem, writer ) );
		}
		return text;
	}
}

#endif // MEQ_TESTS_GF1_JUMP_HPP
