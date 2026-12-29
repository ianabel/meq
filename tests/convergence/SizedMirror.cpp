// A MIRROR ON A MESH SIZED FROM ITS OWN SOURCE, [mesh.generate] SizeFromSource
// (MESH-SIZING-PLAN.md), on two of geq's race cases posed by the files the race
// uses: GF1, and GF1 with a kinetic closure. What is asserted:
//
//   * THE TARGET IS MET: psi's largest error over the flux between the labels
//     is below [accuracy] Target, at two targets and two degrees, against
//     degree 4 on a uniform fine mesh the rule had no part in.
//   * IT IS THE CHEAPER MESH: fewer elements than the shipped PlasmaSize, and
//     less error than that size leaves.
//   * THE MESH FOLLOWS THE PROFILES' FILES: a table edited in its own file is
//     a new command, so meq-run remakes the mesh, and an unedited one is not.
//   * NEWTON'S STOP follows the target only where it is asked to: `meq`'s run
//     takes fewer steps, a session's as many as the file's default, and a file
//     that gives a tolerance keeps it.

#define BOOST_TEST_MODULE SizedMirror
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "SourceTree.hpp"

#include "meq/Dataset.hpp"
#include "meq/Run.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <variant>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "SizedMirror makes its meshes with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	struct MirrorCase
	{
		char const *name;
		char const *file;
	};
	MirrorCase const gf1{ "gf1", "tools/geq-benchmark/cases/gf1/meq.toml" };
	MirrorCase const closure{ "closure", "tools/geq-benchmark/cases/closure/meq.toml" };

	/// The flux between the labels, which is the vacuum's to a few per cent.
	double const span = 6.0463e-2;

	std::filesystem::path const work = std::filesystem::current_path() / "output" / "SizedMirror";

	void replace( std::string &text, std::string const &from, std::string const &to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the case's file has no " << from );
		text.replace( at, from.size(), to );
	}

	std::string const statedStop = "NewtonRelativeTolerance = 1.0e-12\nNewtonAbsoluteTolerance = 1.0e-14\n";

	/// The case at @a degree on PlasmaSize = @a size, its files at @a stem.
	std::string uniform( MirrorCase const &which, std::string const &stem, int degree, std::string const &size )
	{
		std::string text = meq::test::shippedConfig( which.file );
		std::string const name = std::string( "mirror-" ) + which.name;
		replace( text, "File = \"" + name + ".msh\"", "File = \"" + ( work/( stem + ".msh" ) ).string() + "\"" );
		replace( text, "Directory = \".\"", "Directory = \"" + work.string() + "\"" );
		replace( text, "Prefix = \"" + name + "\"", "Prefix = \"" + stem + "\"" );
		replace( text, "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( text, "PlasmaSize = 0.1\n", "PlasmaSize = " + size + "\n" );
		// One tau on both cases: the default.
		std::size_t const tau = text.find( "TauScaling = \"diffusion\"\nTau = 30.0\n" );
		if ( tau != std::string::npos )
			text.erase( tau, std::string( "TauScaling = \"diffusion\"\nTau = 30.0\n" ).size() );
		return text;
	}

	/// The same sized for @a target, with no Newton tolerance.
	std::string sized( MirrorCase const &which, std::string const &stem, int degree, std::string const &target )
	{
		std::string text = uniform( which, stem, degree, "0.1" );
		replace( text, "PlasmaSize = 0.1\n", "SizeFromSource = true\n" );
		replace( text, statedStop, "" );
		return text + "\n[accuracy]\nTarget = " + target + "\n";
	}

	/// meq-run --mesh-only on @a text, and what it printed.
	std::string meshed( std::string const &stem, std::string const &text )
	{
		std::filesystem::create_directories( work );
		std::string const config = ( work/( stem + ".toml" ) ).string(), log = ( work/( stem + "-mesh.log" ) ).string();
		std::ofstream( config ) << text;
		int const status = std::system( ( std::string( MEQ_RUN_PATH ) + " --verbose --mesh-only " + config + " > " + log
		                                  + " 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run made no mesh; see " << log );
		std::ifstream in( log );
		return std::string( std::istreambuf_iterator<char>( in ), std::istreambuf_iterator<char>() );
	}

	std::unique_ptr<meq::Run> solved( std::string const &stem, std::string const &text, bool stopFollowsTarget )
	{
		meshed( stem, text );
		meq::RunOptions options;
		options.configPath = ( work/( stem + ".toml" ) ).string();
		options.meshReady = true;
		options.version = "SizedMirror";
		options.stopFollowsTarget = stopFollowsTarget;
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		BOOST_TEST_REQUIRE( run->write() == meq::Solved );
		return run;
	}

	int attribute( meq::Run &run, std::string const &name )
	{
		std::shared_ptr<meq::Dataset const> const data = run.dataset();
		meq::DatasetAttribute const *const found = data->attribute( name );
		BOOST_TEST_REQUIRE( found != nullptr, "no attribute " << name );
		return std::get<std::vector<int>>( found->value ).front();
	}

	/// psi over the plasma and past it, 40 by 57 points.
	std::vector<double> flux( meq::Run &run )
	{
		std::vector<double> radius, z;
		for ( int j = 0; j < 57; ++j )
			for ( int i = 0; i < 40; ++i )
			{
				radius.push_back( 0.03 + 0.0145*i );
				z.push_back( -1.47 + 0.0525*j );
			}
		return run.sampleAt( radius, z ).psi;
	}

	double distance( std::vector<double> const &a, std::vector<double> const &b )
	{
		double worst = 0.0;
		for ( std::size_t n = 0; n < a.size(); ++n )
			worst = std::max( worst, std::abs( a[ n ] - b[ n ] ) );
		return worst/span;
	}

	void meetsItsTargets( MirrorCase const &which )
	{
		std::string const name = which.name;
		std::vector<double> const reference = flux( *solved( name + "-reference", uniform( which, name + "-reference", 4, "0.05" ), false ) );

		auto const shipped = solved( name + "-shipped", uniform( which, name + "-shipped", 2, "0.1" ), false );
		double const shippedError = distance( flux( *shipped ), reference );
		int const shippedElements = attribute( *shipped, "elements" );

		struct { int degree; char const *target; double value; } const asked[] = {
			{ 2, "1.0e-3", 1.0e-3 }, { 3, "1.0e-4", 1.0e-4 } };
		for ( auto const &a : asked )
		{
			std::string const stem = name + "-sized-k" + std::to_string( a.degree );
			auto const run = solved( stem, sized( which, stem, a.degree, a.target ), true );
			double const error = distance( flux( *run ), reference );
			int const elements = attribute( *run, "elements" );
			BOOST_TEST_MESSAGE( "  " << name << " k = " << a.degree << " Target " << a.target << ": " << elements
			                    << " elements, error " << error << "; PlasmaSize 0.1 at k = 2: " << shippedElements
			                    << " elements, error " << shippedError );
			BOOST_TEST( error < a.value );
			BOOST_TEST( elements < shippedElements );
			BOOST_TEST( error < shippedError );
		}
	}
}

BOOST_AUTO_TEST_CASE( gf1MeetsItsTargetOnTheSizedMesh )
{
	meetsItsTargets( gf1 );
}

BOOST_AUTO_TEST_CASE( theClosureMeetsItsTargetOnTheSizedMesh )
{
	meetsItsTargets( closure );
}

BOOST_AUTO_TEST_CASE( theMeshFollowsTheProfilesFiles )
{
	std::string const stem = "followed";
	std::string text = sized( gf1, stem, 2, "1.0e-3" );
	std::filesystem::create_directories( work );
	std::string const table = ( work/"T_electron.dat" ).string();
	std::string const shipped = meq::test::sourcePath( "tools/geq-benchmark/cases/gf1/T_electron.dat" );
	replace( text, shipped, table );
	std::filesystem::copy_file( shipped, table, std::filesystem::copy_options::overwrite_existing );
	std::filesystem::remove( work/( stem + ".msh" ) );

	BOOST_TEST( meshed( stem, text ).find( "sized for [accuracy] Target = 0.001 at degree 2" ) != std::string::npos );
	BOOST_TEST( meshed( stem, text ).find( "is current" ) != std::string::npos );

	// The electrons at half the temperature, in the table's own file.
	std::ifstream in( shipped );
	std::ofstream out( table );
	for ( std::string line; std::getline( in, line ); )
	{
		double psi = 0.0, value = 0.0, slope = 0.0;
		if ( line.empty() || line[ 0 ] == '#' || std::sscanf( line.c_str(), "%lf %lf %lf", &psi, &value, &slope ) != 3 )
			out << line << "\n";
		else
			out << psi << " " << 0.5*value << " " << 0.5*slope << "\n";
	}
	out.close();
	std::string const again = meshed( stem, text );
	BOOST_TEST( again.find( "is current" ) == std::string::npos );
	BOOST_TEST( again.find( "sized for" ) != std::string::npos );
}

BOOST_AUTO_TEST_CASE( newtonStopsAtTheTargetOnlyWhereItIsAsked )
{
	std::string const stem = "stop";
	std::string const text = sized( gf1, stem, 2, "1.0e-3" );
	auto const meqs = solved( stem, text, true );
	auto const sessions = solved( stem, text, false );
	std::string stated = text;
	replace( stated, "NewtonMaxIterations = 30\n", "NewtonMaxIterations = 30\nNewtonRelativeTolerance = 1.0e-8\n" );
	auto const files = solved( stem, stated, true );
	int const early = attribute( *meqs, "newton_iterations" ), full = attribute( *sessions, "newton_iterations" );
	BOOST_TEST( early < full );
	BOOST_TEST( attribute( *files, "newton_iterations" ) == full );
	// What stopping early leaves is far below what the target allows.
	BOOST_TEST( distance( flux( *meqs ), flux( *sessions ) ) < 1.0e-4 );
}
