/*
 * Tests for meq::Configuration -- the TOML schema in src/meq/Config.{hpp,cpp}.
 *
 * Three of these guard defects that the code this replaces actually had, and
 * they are the reason the file is worth its length:
 *
 *   * soloviev_example_parses, manufactured_example_parses. The old
 *     examples/helmholtz.conf could not be read by the parser shipped beside
 *     it: it wrote OutputMeshFile and PsiResolution where the parser demanded
 *     FinalMeshFile and CellSize, and omitted the NetCDFFile the parser
 *     required. Nothing in the tree noticed, because nothing ever loaded the
 *     example. These two cases load both shipped examples.
 *
 *   * integer_valued_keys_are_accepted_where_a_number_belongs. Every value used
 *     to be read with .as_floating(), so `RMin = 0` -- a perfectly ordinary
 *     thing to write -- threw where `RMin = 0.0` worked. toml11's own
 *     find<double> has the same behaviour, and find_or<double> is worse: on an
 *     integer node it silently returns the *default*.
 *
 *   * unknown_key_is_rejected. The cause of the first defect: a key that no
 *     reader looks at used to be ignored in silence.
 *
 * Note while reading: TOML key names are UpperCamelCase and the C++ members
 * they land in are lowerCamelCase, deliberately (Config.hpp says why). So a
 * test asserts on the key "mesh.RMin" and reads the value out of
 * getMesh().R_min, and neither spelling is a typo for the other.
 *
 * Boost.Test entry point: this translation unit supplies it, by defining
 * BOOST_TEST_MODULE below. That works both for the static library and for the
 * shared one (whose imported target, Boost::unit_test_framework, defines
 * BOOST_UNIT_TEST_FRAMEWORK_DYN_LINK itself -- which is how the CMake build
 * links). A build that instead provides its own main should compile this file
 * with -DMEQ_TEST_HAS_MAIN, which suppresses the definition here.
 */

#ifndef MEQ_TEST_HAS_MAIN
#ifndef BOOST_TEST_MODULE
#define BOOST_TEST_MODULE MeqConfigTests
#endif
#endif

#include <boost/test/unit_test.hpp>

#include "Coils.hpp"
#include "Config.hpp"
#include "ContentSource.hpp"
#include "SourceFactory.hpp"

#include "SourceTree.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <ostream>
#include <random>
#include <string>
#include <vector>

namespace meq
{

	// Boost.Test insists on being able to print anything it compares, and a
	// scoped enumeration has no operator<< of its own. These live here rather
	// than in Config.hpp because they exist for the diagnostics of a failing
	// assertion and for nothing else.
	std::ostream & operator<<( std::ostream & os, SourceType type )
	{
		switch ( type )
		{
			case SourceType::Soloviev:     return os << "soloviev";
			case SourceType::MHD:          return os << "mhd";
			case SourceType::Manufactured: return os << "manufactured";
			case SourceType::Rotating:     return os << "rotating";
		}
		return os << "<invalid SourceType>";
	}

	std::ostream & operator<<( std::ostream & os, BoundaryDataType type )
	{
		switch ( type )
		{
			case BoundaryDataType::Zero:  return os << "zero";
			case BoundaryDataType::Exact: return os << "exact";
		}
		return os << "<invalid BoundaryDataType>";
	}

	// The two performance keys. Spelled as the TOML spells them, so a failing
	// assertion prints the value a reader would put in the file.
	std::ostream & operator<<( std::ostream & os, AssemblyModeType mode )
	{
		switch ( mode )
		{
			case AssemblyModeType::Serial:   return os << "serial";
			case AssemblyModeType::Threaded: return os << "threaded";
		}
		return os << "<invalid AssemblyModeType>";
	}

	std::ostream & operator<<( std::ostream & os, TraceSolverType solver )
	{
		switch ( solver )
		{
			case TraceSolverType::UMFPack: return os << "umfpack";
			case TraceSolverType::Pardiso: return os << "pardiso";
			case TraceSolverType::cuDSS:   return os << "cudss";
		}
		return os << "<invalid TraceSolverType>";
	}

}

using meq::AssemblyModeType;
using meq::BoundaryDataType;
using meq::ConfigError;
using meq::Configuration;
using meq::SourceType;
using meq::TauScalingType;
using meq::TraceSolverType;

namespace
{

	// A configuration with every required key and no optional one, so that a
	// test can perturb exactly the thing it is about.
	std::string minimal()
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			"\n"
			"[source]\n"
			"Type = \"soloviev\"\n"
			"A = -0.52\n";
	}

	Configuration parse( std::string const & text )
	{
		return Configuration::fromString( text, "test.toml" );
	}

	// The mesh and discretisation of minimal(), with the [source] table left to
	// the caller. A rotating source cannot be appended to minimal(), whose
	// [source] is already a Solov'ev one -- and [[source.species]] has to follow
	// the [source] scalars it belongs to, so the whole table is built at once.
	std::string withSource( std::string const & source )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			"\n" + source;
	}

	// A well-formed two-species rotating source, so that a refusal test can
	// perturb exactly the one thing it is about. `head` is appended to the
	// [source] scalars, `ion` and `electron` to their species tables; a key
	// given in one of those overrides nothing, so a test that wants a key
	// *changed* rather than added spells the whole source out itself.
	std::string rotating( std::string const & head = "",
	                      std::string const & ion = "",
	                      std::string const & electron = "" )
	{
		return withSource(
			"[source]\n"
			"Type = \"rotating\"\n"
			"GGPrime = 0.5\n"
			+ head +
			"\n[[source.species]]\n"
			"Name = \"deuterium\"\n"
			"Mass = 3.344e-27\n"
			"Charge = 1.0\n"
			"Temperature = 1.6e-16\n"
			"Density = 5.0e19\n"
			+ ion +
			"\n[[source.species]]\n"
			"Name = \"electrons\"\n"
			"Mass = 9.109e-31\n"
			"Charge = -1.0\n"
			"Temperature = 1.6e-16\n"
			"Neutralising = true\n"
			+ electron );
	}

	// The directory holding the shipped examples, in the source tree.
	std::filesystem::path examplesDirectory()
	{
		return std::filesystem::path( meq::test::sourcePath( "examples" ) );
	}

	// A shipped data file by its absolute path, for a configuration given to
	// fromString(), which has no file to resolve a relative path against.
	std::string exampleData( std::string const & name )
	{
		return meq::test::sourcePath( "examples/" + name );
	}

	// Writes TOML to a real file and removes it again, for the paths that only
	// the file-taking constructor exercises.
	class TemporaryConfigFile
	{
		public:
			explicit TemporaryConfigFile( std::string const & contents )
				: path( std::filesystem::temp_directory_path() / uniqueName() )
			{
				std::ofstream out( path );
				out << contents;
			};

			~TemporaryConfigFile()
			{
				std::error_code ignored;
				std::filesystem::remove( path, ignored );
			};

			TemporaryConfigFile( TemporaryConfigFile const & ) = delete;
			TemporaryConfigFile & operator=( TemporaryConfigFile const & ) = delete;

			std::string name() const { return path.string(); };

		private:
			// Unique per process and per instance, so two test binaries
			// running at once cannot collide over the fixture.
			static std::string uniqueName()
			{
				static std::random_device entropy;
				static unsigned const run = entropy();
				static int counter = 0;
				return "meq-config-test-" + std::to_string( run ) + "-" + std::to_string( counter++ ) + ".toml";
			};

			std::filesystem::path path;
	};

	// A fresh directory under the system's temporary one, with the
	// configuration written into a subdirectory of it -- so that "relative to
	// the file" and "relative to the working directory" cannot coincide --
	// and removed with everything in it.
	class TemporaryConfigDirectory
	{
		public:
			TemporaryConfigDirectory()
				: root( std::filesystem::temp_directory_path() / uniqueName() ),
				  directory( root / "case" )
			{
				std::filesystem::create_directories( directory );
			};

			~TemporaryConfigDirectory()
			{
				std::error_code ignored;
				std::filesystem::remove_all( root, ignored );
			};

			TemporaryConfigDirectory( TemporaryConfigDirectory const & ) = delete;
			TemporaryConfigDirectory & operator=( TemporaryConfigDirectory const & ) = delete;

			/// Writes `contents` as a configuration file in the subdirectory.
			std::string write( std::string const & contents ) const
			{
				std::filesystem::path const file = directory / "config.toml";
				std::ofstream out( file );
				out << contents;
				return file.string();
			};

			/// `relative` as the file's own directory resolves it.
			std::string resolved( std::string const & relative ) const
			{
				return ( directory / relative ).lexically_normal().string();
			};

		private:
			static std::string uniqueName()
			{
				static std::random_device entropy;
				static unsigned const run = entropy();
				static int counter = 0;
				return "meq-config-paths-" + std::to_string( run ) + "-" + std::to_string( counter++ );
			};

			std::filesystem::path const root;

		public:
			std::filesystem::path const directory;
	};

	bool mentions( std::exception const & error, std::string const & needle )
	{
		return std::string( error.what() ).find( needle ) != std::string::npos;
	}

}

BOOST_AUTO_TEST_SUITE( config_tests, *boost::unit_test::tolerance( 1.0e-12 ) )

// ---------------------------------------------------------------------------
// The shipped examples
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( soloviev_example_parses )
{
	std::string const file = ( examplesDirectory() / "soloviev-nstx.toml" ).string();
	BOOST_REQUIRE_MESSAGE( std::filesystem::exists( file ), "cannot find " << file );

	Configuration config( file );

	BOOST_TEST( config.getSource().type == SourceType::Soloviev );
	BOOST_TEST( config.getSource().getSoloviev().a == -0.52 );
	BOOST_TEST( config.getBoundary().type == BoundaryDataType::Zero );
	BOOST_TEST( config.getDiscretisation().tau == 1.0 );

	// The box has to contain the NSTX plasma boundary, 0.22 <= R <= 1.78,
	// |z| <= 1.56 in units of the major radius, or the benchmark is not the
	// benchmark.
	BOOST_TEST( config.getMesh().minRadius < 0.22 );
	BOOST_TEST( config.getMesh().maxRadius > 1.78 );
	BOOST_TEST( config.getMesh().zMin < -1.56 );
	BOOST_TEST( config.getMesh().zMax > 1.56 );
	BOOST_TEST( config.getMesh().minRadius > 0.0 );
}

BOOST_AUTO_TEST_CASE( manufactured_example_parses )
{
	std::string const file = ( examplesDirectory() / "manufactured.toml" ).string();
	BOOST_REQUIRE_MESSAGE( std::filesystem::exists( file ), "cannot find " << file );

	Configuration config( file );

	BOOST_TEST( config.getSource().type == SourceType::Manufactured );

	// Example 5 of refs/HDG-GradShafranov.pdf: R_0 = -0.5, kr = 1.15 pi,
	// kz = 1.15.
	meq::ManufacturedParameters const & parameters = config.getSource().getManufactured();
	BOOST_TEST( parameters.radius0 == -0.5 );
	BOOST_TEST( parameters.kr == 1.15*3.14159265358979323846 );
	BOOST_TEST( parameters.kz == 1.15 );

	// The manufactured psi is not zero on the boundary of the box.
	BOOST_TEST( config.getBoundary().type == BoundaryDataType::Exact );
}

// ---------------------------------------------------------------------------
// Integers where a number is expected
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( integer_valued_keys_are_accepted_where_a_number_belongs )
{
	Configuration config = parse(
		"[mesh]\n"
		"RMin = 0\n"            // not 0.0
		"RMax = 2\n"
		"ZMin = -2\n"
		"ZMax = 2\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 1\n"
		"Tau = 2\n"             // not 2.0
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = 1\n"               // not 1.0
		"\n"
		"[solver]\n"
		"NewtonRelativeTolerance = 1\n" );

	BOOST_TEST( config.getMesh().minRadius == 0.0 );
	BOOST_TEST( config.getMesh().maxRadius == 2.0 );
	BOOST_TEST( config.getMesh().zMin == -2.0 );
	BOOST_TEST( config.getMesh().zMax == 2.0 );
	BOOST_TEST( config.getDiscretisation().tau == 2.0 );
	BOOST_TEST( config.getSource().getSoloviev().a == 1.0 );
	BOOST_TEST( config.getSolver().newtonRelativeTolerance == 1.0 );
}

BOOST_AUTO_TEST_CASE( floating_values_are_rejected_where_a_count_belongs )
{
	// The converse of the above: a count is a count. Truncating 4.7 cells
	// silently would be worse than saying so.
	std::string const fractionalCellCount =
		"[mesh]\n"
		"RMin = 0.2\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"NR = 4.0\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( fractionalCellCount ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "mesh.NR" && mentions( e, "integer" ); } );
}

// ---------------------------------------------------------------------------
// Missing and mistyped keys
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( missing_required_key_throws_and_names_the_key_and_file )
{
	std::string const text =
		"[mesh]\n"
		"RMin = 0.2\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "mesh.RMax"
			    && e.getFile() == "test.toml"
			    && mentions( e, "RMax" )
			    && mentions( e, "test.toml" );
		} );
}

BOOST_AUTO_TEST_CASE( missing_required_table_throws_and_names_it )
{
	std::string const noSource =
		"[mesh]\n"
		"RMin = 0.2\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n";

	BOOST_CHECK_EXCEPTION( parse( noSource ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source" && mentions( e, "[source]" ); } );
}

BOOST_AUTO_TEST_CASE( a_key_of_the_wrong_type_throws )
{
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[output]\nPrefix = 3\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "output.Prefix" && mentions( e, "string" ); } );

	std::string const stringForNumber =
		"[mesh]\n"
		"RMin = \"inner wall\"\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( stringForNumber ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "mesh.RMin" && mentions( e, "number" ); } );

	// A table where a scalar belongs, and a scalar where a table belongs.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\n[solver.NewtonMaxIterations]\nx = 1\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.NewtonMaxIterations"; } );
	BOOST_CHECK_EXCEPTION( parse( "mesh = 3\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "mesh" && mentions( e, "must be a table" ); } );
}

BOOST_AUTO_TEST_CASE( unknown_key_is_rejected )
{
	// This is the failure the old example shipped with: a key nothing reads.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[output]\nPsiResolution = 0.01\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "output.PsiResolution" && mentions( e, "accepted keys" ); } );

	// A TABLE THAT IS NOT PART OF THE SCHEMA. This used to be spelled
	// [coils], and [[coils]] is part of the schema as of FB-6 -- so the test
	// started failing the day it was added, which is the suite doing its job.
	// The example is now a name nothing is likely to claim.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[windings]\nR = 1.0\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "windings" && mentions( e, "schema" ); } );

	// And [coils] written as a plain table rather than an array of tables is
	// caught too -- it IS in the schema now, so it reaches the array check
	// rather than the table-name one.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[coils]\nR = 1.0\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "coils"; } );

	// A key belonging to a different source than the one selected.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "Kr = 3.6\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.Kr"; } );
}

BOOST_AUTO_TEST_CASE( a_misspelt_key_is_told_what_it_probably_meant )
{
	// A near miss gets a suggestion...
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[output]\nPrefx = \"run\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return mentions( e, "did you mean 'Prefix'?" ); } );

	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[misc]\nx = 1\n" ), ConfigError,
		[]( ConfigError const & e ) { return mentions( e, "did you mean [mesh]?" ); } );

	// ... and something unrelated does not get a misleading one.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[output]\nNetCDFFile = \"run.nc\"\n" ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "output.NetCDFFile" && !mentions( e, "did you mean" );
		} );
}

// ---------------------------------------------------------------------------
// Defaults
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( optional_keys_fall_back_to_their_documented_defaults )
{
	Configuration config = parse( minimal() );

	// tau = 1 is what both papers use; the old code used 5.0 with no
	// justification recorded anywhere.
	BOOST_TEST( config.getDiscretisation().tau == 1.0 );

	BOOST_TEST( config.getMesh().nR == 1 );
	BOOST_TEST( config.getMesh().nZ == 1 );
	BOOST_TEST( config.getMesh().refinementLevels == 0 );
	BOOST_TEST( config.getMesh().file == "" );
	BOOST_TEST( config.getMesh().fromFile() == false );

	BOOST_TEST( config.getBoundary().type == BoundaryDataType::Zero );

	BOOST_TEST( config.getSolver().newtonMaxIterations == 20 );
	BOOST_TEST( config.getSolver().newtonRelativeTolerance == 1.0e-8 );
	BOOST_TEST( config.getSolver().newtonAbsoluteTolerance == 1.0e-12 );

	BOOST_TEST( config.getOutput().directory == "." );
	BOOST_TEST( config.getOutput().prefix == "meq" );
	BOOST_TEST( config.getOutput().getMeshFile() == "./meq.mesh" );
	BOOST_TEST( config.getOutput().getPsiFile() == "./meq_psi.gf" );
	BOOST_TEST( config.getOutput().getGradPsiFile() == "./meq_grad_psi.gf" );
	BOOST_TEST( config.getOutput().getPsiStarFile() == "./meq_psistar.gf" );
}

BOOST_AUTO_TEST_CASE( an_empty_optional_table_is_the_same_as_an_absent_one )
{
	Configuration config = parse( minimal() + "\n[solver]\n\n[output]\n\n[boundary]\n" );

	BOOST_TEST( config.getSolver().newtonMaxIterations == 20 );
	BOOST_TEST( config.getOutput().prefix == "meq" );
	BOOST_TEST( config.getBoundary().type == BoundaryDataType::Zero );
}

// ---------------------------------------------------------------------------
// Round trip
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( values_round_trip_from_the_file_to_the_accessors )
{
	Configuration config = parse(
		"[mesh]\n"
		"RMin = 0.15\n"
		"RMax = 1.85\n"
		"ZMin = -1.45\n"
		"ZMax = 1.55\n"
		"NR = 7\n"
		"NZ = 11\n"
		"RefinementLevels = 4\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 5\n"
		"Tau = 0.75\n"
		"\n"
		"[source]\n"
		"Type = \"manufactured\"\n"
		"R0 = -0.5\n"
		"Kr = 3.6128315516282616\n"
		"Kz = 1.15\n"
		"\n"
		"[boundary]\n"
		"Type = \"exact\"\n"
		"\n"
		"[solver]\n"
		"NewtonMaxIterations = 37\n"
		"NewtonRelativeTolerance = 1.0e-9\n"
		"NewtonAbsoluteTolerance = 2.5e-13\n"
		"\n"
		"[output]\n"
		"Directory = \"/tmp/meq-run\"\n"
		"Prefix = \"case17\"\n" );

	BOOST_TEST( config.getFileName() == "test.toml" );

	BOOST_TEST( config.getMesh().minRadius == 0.15 );
	BOOST_TEST( config.getMesh().maxRadius == 1.85 );
	BOOST_TEST( config.getMesh().zMin == -1.45 );
	BOOST_TEST( config.getMesh().zMax == 1.55 );
	BOOST_TEST( config.getMesh().nR == 7 );
	BOOST_TEST( config.getMesh().nZ == 11 );
	BOOST_TEST( config.getMesh().refinementLevels == 4 );

	BOOST_TEST( config.getDiscretisation().polynomialDegree == 5 );
	BOOST_TEST( config.getDiscretisation().tau == 0.75 );

	BOOST_TEST( config.getSource().type == SourceType::Manufactured );
	BOOST_TEST( config.getSource().getManufactured().radius0 == -0.5 );
	BOOST_TEST( config.getSource().getManufactured().kr == 3.6128315516282616 );
	BOOST_TEST( config.getSource().getManufactured().kz == 1.15 );

	BOOST_TEST( config.getBoundary().type == BoundaryDataType::Exact );

	BOOST_TEST( config.getSolver().newtonMaxIterations == 37 );
	BOOST_TEST( config.getSolver().newtonRelativeTolerance == 1.0e-9 );
	BOOST_TEST( config.getSolver().newtonAbsoluteTolerance == 2.5e-13 );

	BOOST_TEST( config.getOutput().directory == "/tmp/meq-run" );
	BOOST_TEST( config.getOutput().prefix == "case17" );
	BOOST_TEST( config.getOutput().getMeshFile() == "/tmp/meq-run/case17.mesh" );
	BOOST_TEST( config.getOutput().getPsiFile() == "/tmp/meq-run/case17_psi.gf" );
	BOOST_TEST( config.getOutput().getGradPsiFile() == "/tmp/meq-run/case17_grad_psi.gf" );
	BOOST_TEST( config.getOutput().getPsiStarFile() == "/tmp/meq-run/case17_psistar.gf" );
}

// ---------------------------------------------------------------------------
// Sources
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( the_mhd_source_carries_its_profile_paths )
{
	Configuration config = parse(
		"[mesh]\n"
		"RMin = 4.0\n"
		"RMax = 8.4\n"
		"ZMin = -4.6\n"
		"ZMax = 4.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 3\n"
		"\n"
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"profiles/pprime.dat\"\n"
		"GGPrimeFile = \"profiles/ggprime.dat\"\n" );

	BOOST_TEST( config.getSource().type == SourceType::MHD );
	BOOST_TEST( config.getSource().getMHD().pPrimeFile == "profiles/pprime.dat" );
	BOOST_TEST( config.getSource().getMHD().ggPrimeFile == "profiles/ggprime.dat" );
	// SI by default; a normalised run sets Mu0 = 1.
	BOOST_TEST( config.getSource().getMHD().mu0 == 4.0e-7*3.14159265358979323846 );

	BOOST_CHECK_THROW( config.getSource().getSoloviev(), ConfigError );
	BOOST_CHECK_THROW( config.getSource().getManufactured(), ConfigError );
}

BOOST_AUTO_TEST_CASE( an_unknown_source_type_names_the_alternatives )
{
	std::string const text =
		"[mesh]\n"
		"RMin = 0.2\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"solovev\"\n";

	BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.Type" && mentions( e, "soloviev" )
			    && mentions( e, "manufactured" ) && mentions( e, "rotating" );
		} );
}

BOOST_AUTO_TEST_CASE( exact_boundary_data_needs_a_source_that_has_an_exact_solution )
{
	std::string const text =
		"[mesh]\n"
		"RMin = 4.0\n"
		"RMax = 8.4\n"
		"ZMin = -4.6\n"
		"ZMax = 4.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 3\n"
		"\n"
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"p.dat\"\n"
		"GGPrimeFile = \"gg.dat\"\n"
		"\n"
		"[boundary]\n"
		"Type = \"exact\"\n";

	BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "boundary.Type" && mentions( e, "mhd" ); } );
}

// ---------------------------------------------------------------------------
// Values that parse but cannot describe a run
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( an_inverted_or_negative_box_is_rejected )
{
	std::string const inverted =
		"[mesh]\n"
		"RMin = 1.8\n"
		"RMax = 0.2\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( inverted ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "mesh.RMax" && mentions( e, "RMin" ); } );

	std::string const negativeRadius =
		"[mesh]\n"
		"RMin = -0.2\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( negativeRadius ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "mesh.RMin"; } );
}

/// [discretisation] TauScaling: absent is "constant", so every file written
/// before the key existed means what it meant; "diffusion" reads Tau as tau0;
/// anything else, a misspelling or a non-string, is refused by name.
BOOST_AUTO_TEST_CASE( tau_scaling_defaults_to_constant_and_refuses_an_unknown_value )
{
	auto withScaling = []( std::string const & line )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			"Tau = 3.0\n"
			+ line +
			"\n"
			"[source]\n"
			"Type = \"soloviev\"\n"
			"A = -0.52\n";
	};

	BOOST_TEST( ( parse( minimal() ).getDiscretisation().tauScaling == TauScalingType::Constant ) );

	Configuration constant = parse( withScaling( "TauScaling = \"constant\"\n" ) );
	BOOST_TEST( ( constant.getDiscretisation().tauScaling == TauScalingType::Constant ) );
	BOOST_TEST( constant.getDiscretisation().tau == 3.0 );

	Configuration diffusion = parse( withScaling( "TauScaling = \"diffusion\"\n" ) );
	BOOST_TEST( ( diffusion.getDiscretisation().tauScaling == TauScalingType::Diffusion ) );
	BOOST_TEST( diffusion.getDiscretisation().tau == 3.0 );

	for ( std::string const bad : { "TauScaling = \"Diffusion\"\n", "TauScaling = \"mesh\"\n",
	                                "TauScaling = 1\n" } )
		BOOST_CHECK_EXCEPTION( parse( withScaling( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.TauScaling"; } );
}

/// [discretisation] TauFloorRadius: R_f in tau = Tau/max( R, R_f ). Absent it
/// is 0.1 m, the solver's own default (SolverContract asserts the two agree);
/// an integer is a length too. It is refused beside a constant tau -- absent
/// TauScaling as well as "constant" -- which never reads R and would ignore
/// it, and refused at R_f <= 0: zero is the unbounded Tau/R that costs the
/// flux half an order at the axis, so it is not reachable from a file.
BOOST_AUTO_TEST_CASE( tau_floor_radius_defaults_and_is_refused_beside_a_constant_tau )
{
	auto withLines = []( std::string const & lines )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			"Tau = 3.0\n"
			+ lines +
			"\n"
			"[source]\n"
			"Type = \"soloviev\"\n"
			"A = -0.52\n";
	};

	BOOST_TEST( parse( minimal() ).getDiscretisation().tauFloorRadius == 0.1 );
	BOOST_TEST( parse( withLines( "TauScaling = \"diffusion\"\n" ) ).getDiscretisation().tauFloorRadius
	            == 0.1 );

	Configuration floored = parse( withLines( "TauScaling = \"diffusion\"\nTauFloorRadius = 0.05\n" ) );
	BOOST_TEST( ( floored.getDiscretisation().tauScaling == TauScalingType::Diffusion ) );
	BOOST_TEST( floored.getDiscretisation().tauFloorRadius == 0.05 );
	BOOST_TEST( floored.getDiscretisation().tau == 3.0 );
	BOOST_TEST( parse( withLines( "TauScaling = \"diffusion\"\nTauFloorRadius = 1\n" ) )
	            .getDiscretisation().tauFloorRadius == 1.0 );

	for ( std::string const bad : { "TauFloorRadius = 0.05\n",
	                                "TauScaling = \"constant\"\nTauFloorRadius = 0.05\n",
	                                "TauScaling = \"diffusion\"\nTauFloorRadius = 0.0\n",
	                                "TauScaling = \"diffusion\"\nTauFloorRadius = -0.1\n",
	                                "TauScaling = \"diffusion\"\nTauFloorRadius = inf\n",
	                                "TauScaling = \"diffusion\"\nTauFloorRadius = nan\n",
	                                "TauScaling = \"diffusion\"\nTauFloorRadius = \"0.1\"\n" } )
		BOOST_CHECK_EXCEPTION( parse( withLines( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.TauFloorRadius"; } );
}

/// [discretisation] LabelReading: absent is "potential", psi_h at each label's
/// point, so every file written before the key existed means what it meant;
/// "post-processed" reads the labels from psi*; anything else -- a misspelling,
/// another spelling of the same word, a non-string -- is refused by name, and
/// so is "post-processed" without Normalised = true, where no label is an
/// unknown and the solver would refuse the solve instead.
BOOST_AUTO_TEST_CASE( label_reading_defaults_to_the_potential_and_refuses_an_unknown_value )
{
	auto normalised = []( std::string const & line, bool normalisedSource = true )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			+ line +
			"\n"
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"profiles/pprime.dat\"\n"
			"GGPrimeFile = \"profiles/ggprime.dat\"\n"
			+ std::string( normalisedSource ? "Normalised = true\nPsiAxis = 0.1\n" : "" );
	};

	BOOST_TEST( ( parse( minimal() ).getDiscretisation().labelReading == meq::LabelReadingType::Potential ) );
	BOOST_TEST( ( parse( normalised( "" ) ).getDiscretisation().labelReading
	              == meq::LabelReadingType::Potential ) );
	BOOST_TEST( ( parse( normalised( "LabelReading = \"potential\"\n" ) ).getDiscretisation().labelReading
	              == meq::LabelReadingType::Potential ) );
	BOOST_TEST( ( parse( normalised( "LabelReading = \"post-processed\"\n" ) ).getDiscretisation().labelReading
	              == meq::LabelReadingType::PostProcessed ) );
	// "potential" asks for nothing a label needs, so it is accepted anywhere.
	BOOST_TEST( ( parse( normalised( "LabelReading = \"potential\"\n", false ) ).getDiscretisation().labelReading
	              == meq::LabelReadingType::Potential ) );

	for ( std::string const bad : { "LabelReading = \"postprocessed\"\n", "LabelReading = \"Post-Processed\"\n",
	                                "LabelReading = \"psistar\"\n", "LabelReading = 1\n",
	                                "LabelReading = true\n" } )
		BOOST_CHECK_EXCEPTION( parse( normalised( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.LabelReading"; } );

	BOOST_CHECK_EXCEPTION( parse( normalised( "LabelReading = \"post-processed\"\n", false ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "discretisation.LabelReading" && mentions( e, "Normalised = true" );
		} );
}

/// [discretisation] ContentMomentOrder, ContentMomentInterfaceOrder and
/// ContentMomentForm: absent, the orders are empty, derived from [accuracy]
/// Target (meq::contentMomentOrderFor(), contentMomentInterfaceOrderFor()),
/// and the form is the strips; an order from 1 to meq::contentMomentRuleCap,
/// an interface order from 1 to 16 and "quadtree" are read as given, off
/// the derived values; out of range, a float, a string or another form is
/// refused by name.
BOOST_AUTO_TEST_CASE( content_moment_order_is_derived_unless_given_and_refuses_what_no_rule_has )
{
	auto with = []( std::string const & line )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			+ line +
			"\n"
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"profiles/pprime.dat\"\n"
			"GGPrimeFile = \"profiles/ggprime.dat\"\n";
	};
	BOOST_TEST( !parse( minimal() ).getDiscretisation().contentMomentOrder );
	BOOST_TEST( !parse( with( "" ) ).getDiscretisation().contentMomentOrder );
	for ( int order : { 1, 5, 11, meq::contentMomentRuleCap } )
		BOOST_TEST( parse( with( "ContentMomentOrder = " + std::to_string( order ) + "\n" ) )
		            .getDiscretisation().contentMomentOrder.value_or( -1 ) == order );
	for ( std::string const bad : { std::string( "ContentMomentOrder = 0\n" ),
	                                "ContentMomentOrder = " + std::to_string( meq::contentMomentRuleCap + 1 ) + "\n",
	                                std::string( "ContentMomentOrder = 6.5\n" ),
	                                std::string( "ContentMomentOrder = \"six\"\n" ) } )
		BOOST_CHECK_EXCEPTION( parse( with( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.ContentMomentOrder"; } );

	BOOST_TEST( !parse( with( "" ) ).getDiscretisation().contentMomentInterfaceOrder );
	for ( int m : { 1, 3, 16 } )
		BOOST_TEST( parse( with( "ContentMomentInterfaceOrder = " + std::to_string( m ) + "\n" ) )
		            .getDiscretisation().contentMomentInterfaceOrder.value_or( -1 ) == m );
	for ( std::string const bad : { "ContentMomentInterfaceOrder = 0\n", "ContentMomentInterfaceOrder = 17\n",
	                                "ContentMomentInterfaceOrder = 2.0\n" } )
		BOOST_CHECK_EXCEPTION( parse( with( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.ContentMomentInterfaceOrder"; } );

	BOOST_TEST( !parse( with( "" ) ).getDiscretisation().contentMomentQuadtree );
	BOOST_TEST( !parse( with( "ContentMomentForm = \"strips\"\n" ) ).getDiscretisation().contentMomentQuadtree );
	BOOST_TEST( parse( with( "ContentMomentForm = \"quadtree\"\n" ) ).getDiscretisation().contentMomentQuadtree );
	for ( std::string const bad : { "ContentMomentForm = \"Strips\"\n", "ContentMomentForm = \"bisect\"\n",
	                                "ContentMomentForm = 1\n" } )
		BOOST_CHECK_EXCEPTION( parse( with( bad ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.ContentMomentForm"; } );
}

/// [discretisation] TauFollowsReaction: absent reads 0, and the driver
/// resolves what the run takes (the host's default, meq::Run); a positive
/// margin theta is read as given; anything else is refused by name, and so is
/// the key beside a Solov'ev source, whose F has no reaction to follow and
/// which would otherwise accept it and do nothing. Whether the file fixes tau
/// is read too, since the default yields to it.
BOOST_AUTO_TEST_CASE( tau_follows_reaction_is_off_unless_given_and_refused_where_it_means_nothing )
{
	auto withMargin = []( std::string const & line, std::string const & source )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			+ line + "\n" + source;
	};
	std::string const mhd = "[source]\nType = \"mhd\"\nPPrimeFile = \"profiles/pprime.dat\"\n"
	                        "GGPrimeFile = \"profiles/ggprime.dat\"\n";
	std::string const soloviev = "[source]\nType = \"soloviev\"\nA = -0.52\n";

	BOOST_TEST( parse( minimal() ).getDiscretisation().tauFollowsReaction == 0.0 );
	BOOST_TEST( parse( withMargin( "TauFollowsReaction = 10\n", mhd ) )
	            .getDiscretisation().tauFollowsReaction == 10.0 );
	std::string spinning = rotating();
	std::string const degree = "PolynomialDegree = 2\n";
	spinning.insert( spinning.find( degree ) + degree.size(), "TauFollowsReaction = 7.5\n" );
	BOOST_TEST( parse( spinning ).getDiscretisation().tauFollowsReaction == 7.5 );

	for ( std::string const bad : { "TauFollowsReaction = 0\n", "TauFollowsReaction = -2.0\n",
	                                "TauFollowsReaction = \"yes\"\n", "TauFollowsReaction = nan\n" } )
		BOOST_CHECK_EXCEPTION( parse( withMargin( bad, mhd ) ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "discretisation.TauFollowsReaction"; } );
	BOOST_CHECK_EXCEPTION( parse( withMargin( "TauFollowsReaction = 10\n", soloviev ) ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "discretisation.TauFollowsReaction"; } );

	// WHETHER THE FILE FIXES TAU, which the driver's following-tau default
	// yields to (meq::Run): any of the three tau keys, and not the margin.
	BOOST_TEST( !parse( withMargin( "", mhd ) ).getDiscretisation().tauGiven );
	BOOST_TEST( !parse( withMargin( "TauFollowsReaction = 10\n", mhd ) ).getDiscretisation().tauGiven );
	for ( std::string const fixing : { "Tau = 2.0\n", "TauScaling = \"constant\"\n",
	                                   "TauScaling = \"diffusion\"\nTauFloorRadius = 0.2\n" } )
		BOOST_TEST( parse( withMargin( fixing, mhd ) ).getDiscretisation().tauGiven, fixing );
	BOOST_TEST( meq::DiscretisationConfig::defaultTauFollowsReaction == 10.0 );
}

/// [discretisation.cut]: the exact cut rule's orders, depth and tolerance,
/// and whether it climbs an order ladder (meq::CutPlasmaEdge). Absent is
/// derived, so every file written before the
/// table means what it meant; each key is read as given, at a value other
/// than its derived one, so a key nothing reads fails; a value outside the
/// key's own range is refused by name, and so is an unknown key.
BOOST_AUTO_TEST_CASE( the_cut_rules_parameters_are_derived_unless_given )
{
	auto withCut = []( std::string const & lines )
	{
		return
			"[mesh]\n"
			"RMin = 0.2\n"
			"RMax = 1.8\n"
			"ZMin = -1.6\n"
			"ZMax = 1.6\n"
			"\n"
			"[discretisation]\n"
			"PolynomialDegree = 2\n"
			"\n"
			"[discretisation.cut]\n"
			+ lines + "\n"
			"[source]\nType = \"mhd\"\nPPrimeFile = \"profiles/pprime.dat\"\n"
			"GGPrimeFile = \"profiles/ggprime.dat\"\n";
	};

	meq::DiscretisationConfig const absent = parse( minimal() ).getDiscretisation();
	BOOST_TEST( !absent.cutInterfaceOrder.has_value() );
	BOOST_TEST( !absent.cutVolumeDegree.has_value() );
	BOOST_TEST( !absent.cutMaximumDepth.has_value() );
	BOOST_TEST( !absent.cutInterfaceTolerance.has_value() );
	BOOST_TEST( !absent.cutOrderLadder.has_value() );
	BOOST_TEST( !parse( withCut( "" ) ).getDiscretisation().cutInterfaceOrder.has_value() );
	BOOST_TEST( !parse( withCut( "OrderLadder = false\n" ) ).getDiscretisation().cutOrderLadder.value_or( true ) );
	BOOST_TEST( parse( withCut( "OrderLadder = true\n" ) ).getDiscretisation().cutOrderLadder.value_or( false ) );

	meq::DiscretisationConfig const given = parse( withCut( "InterfaceOrder = 5\nVolumeDegree = 3\nMaximumDepth = 7\n"
	                                                   "InterfaceTolerance = 1e-9\n" ) ).getDiscretisation();
	BOOST_TEST( given.cutInterfaceOrder.value_or( 0 ) == 5 );
	BOOST_TEST( given.cutVolumeDegree.value_or( -1 ) == 3 );
	BOOST_TEST( given.cutMaximumDepth.value_or( -1 ) == 7 );
	BOOST_TEST( given.cutInterfaceTolerance.value_or( 0.0 ) == 1e-9 );
	BOOST_TEST( std::isinf( parse( withCut( "InterfaceTolerance = inf\n" ) )
	                        .getDiscretisation().cutInterfaceTolerance.value_or( 0.0 ) ) );
	BOOST_TEST( parse( withCut( "VolumeDegree = 0\nMaximumDepth = 0\n" ) )
	            .getDiscretisation().cutMaximumDepth.value_or( -1 ) == 0 );

	struct Bad { char const *line; char const *key; };
	for ( Bad const bad : { Bad{ "InterfaceOrder = 0\n", "discretisation.cut.InterfaceOrder" },
	                        Bad{ "InterfaceOrder = 2.5\n", "discretisation.cut.InterfaceOrder" },
	                        Bad{ "VolumeDegree = -1\n", "discretisation.cut.VolumeDegree" },
	                        Bad{ "MaximumDepth = -3\n", "discretisation.cut.MaximumDepth" },
	                        Bad{ "InterfaceTolerance = 0\n", "discretisation.cut.InterfaceTolerance" },
	                        Bad{ "InterfaceTolerance = -1e-12\n", "discretisation.cut.InterfaceTolerance" },
	                        Bad{ "InterfaceTolerance = nan\n", "discretisation.cut.InterfaceTolerance" },
	                        Bad{ "OrderLadder = 1\n", "discretisation.cut.OrderLadder" } } )
		BOOST_CHECK_EXCEPTION( parse( withCut( bad.line ) ), ConfigError,
			[ &bad ]( ConfigError const & e ) { return e.getKey() == bad.key; } );
	BOOST_CHECK_THROW( parse( withCut( "GaussPoints = 8\n" ) ), ConfigError );
}

BOOST_AUTO_TEST_CASE( out_of_range_scalars_are_rejected )
{
	std::string const zeroTau =
		"[mesh]\n"
		"RMin = 0.2\n"
		"RMax = 1.8\n"
		"ZMin = -1.6\n"
		"ZMax = 1.6\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"Tau = 0.0\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n";

	BOOST_CHECK_EXCEPTION( parse( zeroTau ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "discretisation.Tau"; } );

	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nNewtonMaxIterations = 0\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.NewtonMaxIterations"; } );

	// REFUSED, NOT VALIDATED, AND THE DIFFERENCE IS THE POINT. These once
	// parsed, validated and were read by nothing -- so a file could set them,
	// pass every check, and change no behaviour whatever. They describe an
	// iterative inner solve and MEQ's trace solve is direct. A VALID value is
	// therefore refused just as an invalid one is, which is what these two
	// assert: 512 is a perfectly reasonable iteration cap and is still an error.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nLinearMaxIterations = 512\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.LinearMaxIterations"; } );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nLinearTolerance = 3.0e-11\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.LinearTolerance"; } );

	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[output]\nPrefix = \"\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "output.Prefix"; } );

	// The two performance keys. A wrong SPELLING is a parse fault; an
	// unavailable CHOICE is not, and is refused by src/meq/Run.cpp instead -- this
	// header is one of the four CI compiles without MFEM, so it cannot know
	// whether this build has OpenMP or PARDISO. Two faults, two messages.
	//
	// The capitalised spelling is the one worth asserting: there is no
	// case-folding anywhere in Config, so "Threaded" must fail rather than be
	// quietly accepted, and a reader who assumes TOML VALUES follow the
	// UpperCamelCase rule that TOML KEYS follow would write exactly that.
	// The compensation keys: absent is the q-driven solve's default
	// (meq::SafetyFactorEquilibrium::compensatedByDefault()), and each value
	// is read as given.
	BOOST_TEST( !parse( minimal() ).getSolver().compensatedResidual.has_value() );
	BOOST_TEST( !parse( minimal() ).getSolver().compensatedAssembly.has_value() );
	BOOST_TEST( !parse( minimal() + "\n[solver]\nCompensatedResidual = false\n" )
	                 .getSolver().compensatedResidual.value_or( true ) );
	BOOST_TEST( parse( minimal() + "\n[solver]\nCompensatedAssembly = true\n" )
	                .getSolver().compensatedAssembly.value_or( false ) );

	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nAssemblyMode = \"parallel\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.AssemblyMode"; } );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nAssemblyMode = \"Threaded\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.AssemblyMode"; } );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nTraceSolver = \"mumps\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.TraceSolver"; } );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nTraceSolver = \"cuDSS\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.TraceSolver"; } );
}

/*
 * The two performance keys parse, and their defaults are the measured ones.
 *
 * Threaded and PARDISO are not arbitrary defaults and the test says so, because
 * the temptation to "improve" them in a config file is exactly what this pair of
 * keys creates. Threaded became the default when MFEM extended the flag to
 * cover the residual and the Jacobian as well as the assembly, and the test
 * that had most argued against it -- HighBetaConvergence, 1.8x SLOWER under an
 * automatic gate -- came back 2.4x faster. See setAssemblyMode()'s own
 * documentation for the table.
 *
 * PARDISO IS THE DEFAULT BECAUSE OF THE OTHER KEY, WHICH IS WHY THE PAIR IS
 * TESTED TOGETHER. It is faster than UMFPack single-threaded and it is the only
 * one of the two whose MKL threads are spendable under threaded assembly: MKL
 * suppresses its own threading inside an active OpenMP region, so the
 * element-local dense work is nested and free while the trace solve runs on the
 * master thread outside every region and takes them all. UMFPack's BLAS sits
 * outside any parallel region and pays full MKL threading per frontal matrix,
 * so the two respond to MKL_NUM_THREADS in OPPOSITE directions.
 *
 * THE DEFAULT HERE IS UNCONDITIONAL AND THE LIBRARY'S IS NOT, and that
 * asymmetry is the MFEM-free rule rather than an inconsistency. Config cannot
 * ask whether this build has oneMKL -- it is one of the four translation units
 * CI compiles without MFEM at all -- so it names PARDISO always and
 * src/meq/Run.cpp downgrades an INHERITED one to UMFPack where the build has no
 * PARDISO, refusing only one the file asked for. traceSolverWasGiven is what
 * carries that distinction, and it is the reason the flag exists.
 *
 * Neither key may change the ANSWER, which is what makes exposing them safe at
 * all: the two assembly modes are bit-identical at MKL_NUM_THREADS=1 and the
 * three trace solvers agree to 1e-14. That property is asserted in
 * tests/convergence/, on both a linear and a nonlinear source; here it is only
 * the parsing.
 */
BOOST_AUTO_TEST_CASE( the_two_performance_keys_parse_and_default_to_the_measured_choice )
{
	Configuration const bare = parse( minimal() );
	BOOST_TEST( bare.getSolver().assemblyMode == AssemblyModeType::Threaded );
	BOOST_TEST( bare.getSolver().traceSolver == TraceSolverType::Pardiso );

	// AND NEITHER WAS ASKED FOR, which the driver has to know: an inherited
	// "threaded" is downgraded to Serial on a build without OpenMP and an
	// inherited "pardiso" to UMFPack on a build without oneMKL, while one the
	// file states is refused. Without that distinction the defaults would make
	// every example in this tree fail on a stock MFEM.
	BOOST_TEST( bare.getSolver().assemblyModeWasGiven == false );
	BOOST_TEST( bare.getSolver().traceSolverWasGiven == false );

	Configuration const serial = parse( minimal()
		+ "\n[solver]\nAssemblyMode = \"serial\"\nTraceSolver = \"umfpack\"\n" );
	BOOST_TEST( serial.getSolver().assemblyMode == AssemblyModeType::Serial );
	BOOST_TEST( serial.getSolver().traceSolver == TraceSolverType::UMFPack );
	BOOST_TEST( serial.getSolver().assemblyModeWasGiven == true );
	BOOST_TEST( serial.getSolver().traceSolverWasGiven == true );

	Configuration const device = parse( minimal()
		+ "\n[solver]\nTraceSolver = \"cudss\"\n" );
	BOOST_TEST( device.getSolver().traceSolver == TraceSolverType::cuDSS );
	BOOST_TEST( device.getSolver().traceSolverWasGiven == true );

	// And the explicit spellings of the defaults, so that writing them down
	// cannot mean something different from leaving them out -- except in the
	// two WasGiven flags, which is the whole point of them.
	Configuration const explicitDefaults = parse( minimal()
		+ "\n[solver]\nAssemblyMode = \"threaded\"\nTraceSolver = \"pardiso\"\n" );
	BOOST_TEST( explicitDefaults.getSolver().assemblyMode == AssemblyModeType::Threaded );
	BOOST_TEST( explicitDefaults.getSolver().traceSolver == TraceSolverType::Pardiso );
	BOOST_TEST( explicitDefaults.getSolver().assemblyModeWasGiven == true );
	BOOST_TEST( explicitDefaults.getSolver().traceSolverWasGiven == true );
}

/*
 * PARDISO'S REPRODUCIBLE MODE: off by default, a fixed N > 0 when asked, a
 * negative N refused. ITS THREADS, TraceSolverThreads: "openmp" by default
 * (-1, the run's OpenMP budget), 0 for MKL's inherited count, or N; a
 * negative count or another word refused, pointing at the reproducible mode.
 */
BOOST_AUTO_TEST_CASE( the_trace_solvers_reproducible_mode_is_off_and_its_threads_are_the_openmp_budget_by_default )
{
	BOOST_TEST( parse( minimal() ).getSolver().traceSolverReproducible == 0 );
	BOOST_TEST( parse( minimal() + "\n[solver]\nTraceSolverReproducible = 8\n" )
	                .getSolver().traceSolverReproducible == 8 );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nTraceSolverReproducible = -1\n" ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "solver.TraceSolverReproducible"; } );

	BOOST_TEST( parse( minimal() ).getSolver().traceSolverThreads == -1 );
	BOOST_TEST( parse( minimal() + "\n[solver]\nTraceSolverThreads = \"openmp\"\n" )
	                .getSolver().traceSolverThreads == -1 );
	BOOST_TEST( parse( minimal() + "\n[solver]\nTraceSolverThreads = 0\n" ).getSolver().traceSolverThreads == 0 );
	BOOST_TEST( parse( minimal() + "\n[solver]\nTraceSolverThreads = 4\n" ).getSolver().traceSolverThreads == 4 );
	for ( std::string const bad : { "-1", "\"auto\"", "2.5" } )
		BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nTraceSolverThreads = " + bad + "\n" ), ConfigError,
			[]( ConfigError const & e ) { return e.getKey() == "solver.TraceSolverThreads"; } );
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[solver]\nTraceSolverThreads = \"auto\"\n" ), ConfigError,
		[]( ConfigError const & e ) { return std::string( e.what() ).find( "TraceSolverReproducible" ) != std::string::npos; } );
}

// ---------------------------------------------------------------------------
// The keys reserved for the unwritten NetCDF profile facility
// ---------------------------------------------------------------------------

/// A RESERVED KEY MUST BE REFUSED ON EVERY PATH THAT ACCEPTS IT, AND THIS IS
/// THE TEST THAT WAS MISSING WHILE ONE OF THEM WAS NOT.
///
/// ProfileFile, and <Profile>Variable / <Profile>Fit beside it, name a facility
/// that is not implemented: several profiles read out of one NetCDF file. They
/// are listed as accepted keys so that a reader who tries them is told that,
/// rather than told the key does not exist -- which means the refusal is the
/// only thing standing between the key and being silently ignored.
///
/// It was not standing on the "mhd" path. That source requires PPrimeFile and
/// GGPrimeFile and offers no constant form, so it reads them directly instead
/// of through readEitherProfile, and never reached the refusal the rotating
/// path got for free. GGPrimeVariable was therefore a hard error under
/// Type = "rotating" and inert under Type = "mhd" -- the same key name, two
/// behaviours, decided by a neighbouring key. Nothing tested either path, which
/// is how it survived.
///
/// So the assertions below are paired deliberately: the interesting property is
/// not that a key is refused but that BOTH source types refuse it, which is
/// what a single-path test would have passed without establishing.
BOOST_AUTO_TEST_CASE( the_reserved_profile_keys_are_refused_on_every_source )
{
	auto const mhd = []( std::string const & extra )
	{
		return withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"profiles/pprime.dat\"\n"
			"GGPrimeFile = \"profiles/ggprime.dat\"\n" + extra );
	};

	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	// The four on the "mhd" path, which is the one that used to ignore them.
	refuses( mhd( "PPrimeVariable = \"Var0\"\n" ), "source.PPrimeVariable" );
	refuses( mhd( "PPrimeFit = \"pchip\"\n" ), "source.PPrimeFit" );
	refuses( mhd( "GGPrimeVariable = \"Var1\"\n" ), "source.GGPrimeVariable" );
	refuses( mhd( "GGPrimeFit = \"pchip\"\n" ), "source.GGPrimeFit" );
	refuses( mhd( "ProfileFile = \"equilibrium.nc\"\n" ), "source.ProfileFile" );

	// The same names on the rotating path, plus the two it has of its own.
	refuses( rotating( "GGPrimeVariable = \"Var1\"\n" ), "source.GGPrimeVariable" );
	refuses( rotating( "GGPrimeFit = \"pchip\"\n" ), "source.GGPrimeFit" );
	refuses( rotating( "OmegaVariable = \"Var2\"\n" ), "source.OmegaVariable" );
	refuses( rotating( "OmegaFit = \"pchip\"\n" ), "source.OmegaFit" );
	refuses( rotating( "ProfileFile = \"equilibrium.nc\"\n" ), "source.ProfileFile" );

	// And per species, where the same helper is reached through Temperature and
	// Density rather than through a [source] scalar.
	refuses( rotating( "", "TemperatureVariable = \"Var3\"\n" ), "source.species[0].TemperatureVariable" );
	refuses( rotating( "", "DensityFit = \"pchip\"\n" ), "source.species[0].DensityFit" );

	// THE MESSAGE IS THE POINT OF RESERVING THEM, so it is asserted rather than
	// left to the key name: a reader who meets one has to learn that the
	// facility is unwritten, not merely that this file will not start.
	try
	{
		parse( mhd( "PPrimeVariable = \"Var0\"\n" ) );
		BOOST_FAIL( "PPrimeVariable was accepted" );
	}
	catch ( ConfigError const & error )
	{
		std::string const text = error.what();
		BOOST_TEST( text.find( "not implemented yet" ) != std::string::npos );
		// The advice names PPrimeFile and NOT a bare PPrime, because the "mhd"
		// source has no constant form. The rotating path has both and says so.
		BOOST_TEST( text.find( "PPrimeFile" ) != std::string::npos );
		BOOST_TEST( text.find( "give PPrime as a constant" ) == std::string::npos );
	}

	try
	{
		parse( rotating( "GGPrimeVariable = \"Var1\"\n" ) );
		BOOST_FAIL( "GGPrimeVariable was accepted" );
	}
	catch ( ConfigError const & error )
	{
		std::string const text = error.what();
		BOOST_TEST( text.find( "not implemented yet" ) != std::string::npos );
		BOOST_TEST( text.find( "give GGPrime as a constant" ) != std::string::npos );
	}
}

/// THE BANNER IS THE CALLER'S, NOT THE MESSAGE'S. src/meq/Run.cpp prints every
/// line it writes as "MEQ: <text>" and catches std::exception, so a banner
/// inside what() gave "MEQ: MEQ: configuration error in ...". It went unread
/// while the project spelled itself in lower case and became obvious when it
/// did not. Asserted here rather than left to a reader's eye, since nothing
/// else in the suite looks at the whole string.
BOOST_AUTO_TEST_CASE( a_configuration_error_carries_no_banner_of_its_own )
{
	// An unknown key, chosen because its message is the one place in the file
	// where MEQ does not name itself in the body -- the refusals that explain a
	// design decision generally do, so they cannot tell a banner from prose.
	try
	{
		parse( minimal() + "\n[output]\nNoSuchKey = 1\n" );
		BOOST_FAIL( "NoSuchKey was accepted" );
	}
	catch ( ConfigError const & error )
	{
		std::string const text = error.what();
		BOOST_TEST( text.rfind( "configuration error", 0 ) == 0u );
		BOOST_TEST( text.find( "MEQ" ) == std::string::npos );
	}
}

// ---------------------------------------------------------------------------
// A mesh read from a file instead of generated
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( a_mesh_file_replaces_the_box )
{
	Configuration config = parse(
		"[mesh]\n"
		"File = \"meshes/iter.msh\"\n"
		"RefinementLevels = 2\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 3\n"
		"\n"
		"[source]\n"
		"Type = \"soloviev\"\n"
		"A = -0.52\n" );

	BOOST_TEST( config.getMesh().fromFile() == true );
	BOOST_TEST( config.getMesh().file == "meshes/iter.msh" );
	BOOST_TEST( config.getMesh().refinementLevels == 2 );
}

// ---------------------------------------------------------------------------
// Broken input
// ---------------------------------------------------------------------------

BOOST_AUTO_TEST_CASE( a_syntax_error_is_reported_as_one )
{
	BOOST_CHECK_EXCEPTION( parse( "[mesh\nRMin = 0.2\n" ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey().empty() && mentions( e, "syntax" ) && mentions( e, "test.toml" );
		} );

	BOOST_CHECK_EXCEPTION( parse( "[mesh]\nRMin = = 0.2\n" ), ConfigError,
		[]( ConfigError const & e ) { return mentions( e, "syntax" ); } );

	// A table defined twice is a TOML error, not a meq one, and arrives here
	// through the same path.
	BOOST_CHECK_EXCEPTION( parse( minimal() + "\n[discretisation]\n" ), ConfigError,
		[]( ConfigError const & e ) { return mentions( e, "syntax" ); } );

	// Also from a file, which is a different code path.
	TemporaryConfigFile broken( "[mesh]\nRMin 0.2\n" );
	BOOST_CHECK_EXCEPTION( Configuration( broken.name() ), ConfigError,
		[ &broken ]( ConfigError const & e ) { return mentions( e, "syntax" ) && e.getFile() == broken.name(); } );
}

BOOST_AUTO_TEST_CASE( an_unreadable_file_is_reported_with_its_name )
{
	std::string const missing = ( std::filesystem::temp_directory_path() / "meq-no-such-config.toml" ).string();
	std::error_code ignored;
	std::filesystem::remove( missing, ignored );

	BOOST_CHECK_EXCEPTION( Configuration{ missing }, ConfigError,
		[ &missing ]( ConfigError const & e ) { return e.getFile() == missing && mentions( e, missing ); } );
}

BOOST_AUTO_TEST_CASE( a_good_file_on_disk_reads_the_same_as_the_same_text_in_memory )
{
	TemporaryConfigFile good( minimal() );

	Configuration fromFile( good.name() );
	Configuration fromString = parse( minimal() );

	BOOST_TEST( fromFile.getFileName() == good.name() );
	BOOST_TEST( fromFile.getMesh().minRadius == fromString.getMesh().minRadius );
	BOOST_TEST( fromFile.getMesh().maxRadius == fromString.getMesh().maxRadius );
	BOOST_TEST( fromFile.getDiscretisation().polynomialDegree == fromString.getDiscretisation().polynomialDegree );
	BOOST_TEST( fromFile.getSource().getSoloviev().a == fromString.getSource().getSoloviev().a );
}

/*
 * A FILE'S INPUT PATHS ARE RESOLVED AGAINST THE FILE'S OWN DIRECTORY, and
 * nothing else is.
 *
 * A configuration and the tables, mesh and guess it reads travel together, so
 * a run can be made from any working directory -- the build tree a test runs
 * in, a scratch directory a run writes into. What a run WRITES stays where the
 * run is: [output] Directory, [conductors] CacheFile, and a [mesh] File that a
 * [mesh.generate] block makes. Text given to fromString() has no file, so its
 * paths are left exactly as written.
 */
namespace
{
	std::string const mhdReadingEverything =
		"[mesh]\n"
		"File = \"machine.msh\"\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"pprime.dat\"\n"
		"GGPrimeFile = \"tables/ggprime.dat\"\n"
		"\n[initialguess]\n"
		"Type = \"gridfunction\"\n"
		"File = \"guess.gf\"\n"
		"MeshFile = \"../shared/guess.mesh\"\n";
}

BOOST_AUTO_TEST_CASE( a_file_resolves_the_paths_it_reads_against_its_own_directory )
{
	TemporaryConfigDirectory const here;

	// THE CONTROL: the directory is not the working directory, so a resolution
	// against the working directory could not pass the assertions below.
	BOOST_TEST_REQUIRE( std::filesystem::absolute( here.directory ).lexically_normal()
	                    != std::filesystem::current_path().lexically_normal() );

	{
		Configuration const config( here.write( mhdReadingEverything ) );
		BOOST_TEST( config.getMesh().file == here.resolved( "machine.msh" ) );
		BOOST_TEST( config.getSource().getMHD().pPrimeFile == here.resolved( "pprime.dat" ) );
		BOOST_TEST( config.getSource().getMHD().ggPrimeFile
		            == here.resolved( "tables/ggprime.dat" ) );
		BOOST_TEST( config.getInitialGuess().file == here.resolved( "guess.gf" ) );
		// Normalised, so a ".." in the file is not carried into the path.
		BOOST_TEST( config.getInitialGuess().meshFile
		            == ( here.directory.parent_path() / "shared" / "guess.mesh" ).lexically_normal().string() );
	}

	// The q-driven route's table.
	{
		Configuration const config( here.write( withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"pprime.dat\"\n"
			"Normalised = true\nPsiAxis = 0.3\n"
			"SafetyFactorFile = \"q.dat\"\n"
			"R0B0 = 2.2\n" ) ) );
		BOOST_TEST( config.getSource().getMHD().safetyFactorFile == here.resolved( "q.dat" ) );
	}

	// The rotating source's tables, a species' as well as the source's own.
	{
		Configuration const config( here.write( withSource(
			"[source]\n"
			"Type = \"rotating\"\n"
			"OmegaFile = \"omega.dat\"\n"
			"GGPrimeFile = \"ggprime.dat\"\n"
			"\n[[source.species]]\n"
			"Name = \"deuterium\"\n"
			"Mass = 3.344e-27\n"
			"Charge = 1.0\n"
			"TemperatureFile = \"T_deuterium.dat\"\n"
			"DensityFile = \"n_deuterium.dat\"\n"
			"\n[[source.species]]\n"
			"Name = \"electrons\"\n"
			"Mass = 9.109e-31\n"
			"Charge = -1.0\n"
			"Temperature = 1.6e-16\n"
			"Neutralising = true\n" ) ) );
		meq::RotatingParameters const & rotating = config.getSource().getRotating();
		BOOST_TEST( rotating.omegaFile == here.resolved( "omega.dat" ) );
		BOOST_TEST( rotating.ggPrimeFile == here.resolved( "ggprime.dat" ) );
		BOOST_TEST_REQUIRE( rotating.species.size() == 2u );
		BOOST_TEST( rotating.species[ 0 ].temperatureFile == here.resolved( "T_deuterium.dat" ) );
		BOOST_TEST( rotating.species[ 0 ].densityFile == here.resolved( "n_deuterium.dat" ) );
		// A species given by constants has no path to resolve.
		BOOST_TEST( rotating.species[ 1 ].temperatureFile.empty() );
		BOOST_TEST( rotating.species[ 1 ].densityFile.empty() );
	}
}

BOOST_AUTO_TEST_CASE( an_absolute_input_path_is_left_as_written )
{
	TemporaryConfigDirectory const here;
	std::string const elsewhere = ( std::filesystem::temp_directory_path() / "elsewhere" ).string();

	Configuration const config( here.write(
		"[mesh]\n"
		"File = \"" + elsewhere + "/machine.msh\"\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"" + elsewhere + "/pprime.dat\"\n"
		"GGPrimeFile = \"ggprime.dat\"\n"
		"\n[initialguess]\n"
		"Type = \"gridfunction\"\n"
		"File = \"" + elsewhere + "/guess.gf\"\n"
		"MeshFile = \"" + elsewhere + "/guess.mesh\"\n" ) );

	BOOST_TEST( config.getMesh().file == elsewhere + "/machine.msh" );
	BOOST_TEST( config.getSource().getMHD().pPrimeFile == elsewhere + "/pprime.dat" );
	BOOST_TEST( config.getInitialGuess().file == elsewhere + "/guess.gf" );
	BOOST_TEST( config.getInitialGuess().meshFile == elsewhere + "/guess.mesh" );
	// The control, in the same file: a relative path beside them is resolved.
	BOOST_TEST( config.getSource().getMHD().ggPrimeFile == here.resolved( "ggprime.dat" ) );
}

BOOST_AUTO_TEST_CASE( what_a_run_writes_stays_relative_to_the_working_directory )
{
	TemporaryConfigDirectory const here;

	// [output] Directory and [conductors] CacheFile.
	{
		Configuration const config( here.write(
			"[mesh]\n"
			"RMin = 1.2\nRMax = 2.2\nZMin = -0.7\nZMax = 0.7\n"
			"\n[discretisation]\nPolynomialDegree = 2\n"
			"\n[source]\nType = \"soloviev\"\nA = -0.52\n"
			"\n[initialguess]\n"
			"Type = \"gridfunction\"\n"
			"File = \"guess.gf\"\nMeshFile = \"guess.mesh\"\n"
			"\n[[coils]]\n"
			"CentreR = 2.10\nCentreZ = 0.60\n"
			"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
			"\n[conductors]\n"
			"Model = \"filament\"\n"
			"CacheFile = \"cache/psi-c.nc\"\n"
			"\n[output]\n"
			"Directory = \"results\"\n" ) );
		BOOST_TEST( config.getOutput().directory == "results" );
		BOOST_TEST( config.getConductors().cacheFile == "cache/psi-c.nc" );
		// The control: the same file's inputs are resolved.
		BOOST_TEST( config.getInitialGuess().file == here.resolved( "guess.gf" ) );
	}

	// A [mesh] File that [mesh.generate] makes is the run's product.
	{
		Configuration const config( here.write(
			"[mesh]\n"
			"File = \"machine.msh\"\n"
			"\n[mesh.generate]\n"
			"Tool = \"halfdisc\"\nRadius = 2.6\nSize = 0.18\n"
			"\n[discretisation]\nPolynomialDegree = 2\n"
			"\n[source]\n"
			"Type = \"mhd\"\n"
			"Normalised = true\n"
			"PsiAxis = 0.1\n"
			"PPrimeFile = \"pprime.dat\"\n"
			"GGPrimeFile = \"ggprime.dat\"\n" ) );
		BOOST_TEST_REQUIRE( config.getMesh().generate.given );
		BOOST_TEST( config.getMesh().file == "machine.msh" );
		BOOST_TEST( config.getSource().getMHD().pPrimeFile == here.resolved( "pprime.dat" ) );
	}
}

BOOST_AUTO_TEST_CASE( text_from_a_string_keeps_its_paths_as_written )
{
	// Even when the name it is given has a directory in it: that name is for
	// messages, and there is no file to be relative to.
	TemporaryConfigDirectory const here;
	Configuration const config = Configuration::fromString(
		mhdReadingEverything, ( here.directory / "config.toml" ).string() );

	BOOST_TEST( config.getMesh().file == "machine.msh" );
	BOOST_TEST( config.getSource().getMHD().pPrimeFile == "pprime.dat" );
	BOOST_TEST( config.getSource().getMHD().ggPrimeFile == "tables/ggprime.dat" );
	BOOST_TEST( config.getInitialGuess().file == "guess.gf" );
	BOOST_TEST( config.getInitialGuess().meshFile == "../shared/guess.mesh" );
}


/*
 * [boundary.shape] -- the curved Gamma of stage 5, as configuration.
 *
 * Config only reports what the TOML said; meq::BoundaryShape is what decides
 * whether the curve is usable, because star-shapedness is a property of the
 * whole curve and not of any one key. So these check the PARSE, and
 * BoundaryShapeTests.cpp checks the geometry.
 */
BOOST_AUTO_TEST_CASE( a_miller_shape_is_read )
{
	meq::Configuration const config = parse( minimal() +
		"\n[boundary]\nType = \"zero\"\n"
		"[boundary.shape]\nType = \"miller\"\n"
		"R0 = 1.0\nMinorRadius = 0.32\nElongation = 1.7\nTriangularity = 0.33\n" );

	meq::ShapeConfig const &shape = config.getBoundary().shape;
	BOOST_TEST( ( shape.type == meq::ShapeType::Miller ) );
	BOOST_TEST( shape.majorRadius == 1.0, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.minorRadius == 0.32, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.elongation == 1.7, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.triangularity == 0.33, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.centreHeight == 0.0, boost::test_tools::tolerance( 1.0e-12 ) );
}

BOOST_AUTO_TEST_CASE( an_mxh_shape_reads_its_harmonics )
{
	meq::Configuration const config = parse( minimal() +
		"\n[boundary.shape]\nType = \"mxh\"\n"
		"R0 = 1.7\nZ0 = 0.1\nMinorRadius = 0.6\nElongation = 1.8\n"
		"CosCoefficients = [ -0.1, 0.02 ]\nSinCoefficients = [ 0.35, 0.08 ]\n" );

	meq::ShapeConfig const &shape = config.getBoundary().shape;
	BOOST_TEST( ( shape.type == meq::ShapeType::Mxh ) );
	BOOST_TEST( shape.centreHeight == 0.1, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST_REQUIRE( shape.cosCoefficients.size() == 2u );
	BOOST_TEST_REQUIRE( shape.sinCoefficients.size() == 2u );
	BOOST_TEST( shape.cosCoefficients[ 0 ] == -0.1, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.sinCoefficients[ 1 ] == 0.08, boost::test_tools::tolerance( 1.0e-12 ) );
}

/// Integers are numbers. The same case asFloat() exists for, now reached
/// through an array: Elongation = 2 and CosCoefficients = [ 0, 1 ] are both
/// legitimate TOML and both used to be a silent default.
BOOST_AUTO_TEST_CASE( integer_valued_shape_keys_are_numbers )
{
	meq::Configuration const config = parse( minimal() +
		"\n[boundary.shape]\nType = \"mxh\"\n"
		"R0 = 2\nMinorRadius = 1\nElongation = 2\n"
		"SinCoefficients = [ 0, 1 ]\n" );

	meq::ShapeConfig const &shape = config.getBoundary().shape;
	BOOST_TEST( shape.majorRadius == 2.0, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( shape.elongation == 2.0, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST_REQUIRE( shape.sinCoefficients.size() == 2u );
	BOOST_TEST( shape.sinCoefficients[ 1 ] == 1.0, boost::test_tools::tolerance( 1.0e-12 ) );
}

/// No shape is the default and is not an error: that is the fitted path, which
/// is what every convergence test in the suite uses.
BOOST_AUTO_TEST_CASE( no_shape_section_means_the_fitted_path )
{
	meq::Configuration const config = parse( minimal() + "\n[boundary]\nType = \"zero\"\n" );
	BOOST_TEST( ( config.getBoundary().shape.type == meq::ShapeType::None ) );
}

/// The keys of the other shape are REFUSED rather than ignored. A Triangularity
/// sitting unread under Type = "mxh" is a file that says one thing and does
/// another.
BOOST_AUTO_TEST_CASE( the_wrong_shapes_keys_are_refused )
{
	BOOST_CHECK_THROW( parse( minimal() +
		"\n[boundary.shape]\nType = \"mxh\"\nR0 = 1.0\nMinorRadius = 0.32\n"
		"Triangularity = 0.33\nSinCoefficients = [ 0.3 ]\n" ), ConfigError );

	BOOST_CHECK_THROW( parse( minimal() +
		"\n[boundary.shape]\nType = \"miller\"\nR0 = 1.0\nMinorRadius = 0.32\n"
		"SinCoefficients = [ 0.3 ]\n" ), ConfigError );
}

BOOST_AUTO_TEST_CASE( a_shape_missing_its_geometry_is_refused )
{
	// MinorRadius has no sensible default, so it is required rather than
	// silently zero -- which would be a degenerate curve the geometry layer
	// would then reject with a less helpful message.
	BOOST_CHECK_THROW( parse( minimal() +
		"\n[boundary.shape]\nType = \"miller\"\nR0 = 1.0\n" ), ConfigError );

	BOOST_CHECK_THROW( parse( minimal() +
		"\n[boundary.shape]\nType = \"lozenge\"\n" ), ConfigError );
}


/*
 * [source] Type = "rotating" -- sonic toroidal rotation, as configuration.
 * docs/rotation.rst is the physics.
 *
 * Two things here are new to meq's schema and are what these cases are mostly
 * about. [[source.species]] is the first ARRAY OF TABLES the parser reads, so
 * an element's diagnostics have to stay qualified all the way down to
 * source.species[2].Mass rather than collapsing to source.species; and a
 * profile is now given EITHER as a constant in Temperature OR as a path in
 * TemperatureFile, with TemperatureScale multiplying whichever it was.
 *
 * As everywhere else in this file these check the PARSE. Whether the species
 * set describes a plasma -- charge neutrality on the reference curve, in
 * particular -- is meq::RotatingSource's to decide, and SourceFactoryTests is
 * where that is asserted.
 */

BOOST_AUTO_TEST_CASE( a_rotating_source_carries_its_species )
{
	Configuration config = parse( withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"Omega = 1.2e5\n"
		"OmegaScale = 2.0\n"
		"GGPrimeFile = \"profiles/ggprime.dat\"\n"
		"GGPrimeScale = 0.5\n"
		"ReferenceRadius = 1.65\n"
		"Mu0 = 1.0\n"
		"\n[[source.species]]\n"
		"Name = \"deuterium\"\n"
		"Mass = 3.344e-27\n"
		"Charge = 1.0\n"
		"TemperatureFile = \"profiles/ti.dat\"\n"
		"TemperatureScale = 1.602176634e-16\n"
		"Density = 5.0e19\n"
		"DensityScale = 2.0\n"
		"\n[[source.species]]\n"
		"Name = \"electrons\"\n"
		"Mass = 9.1093837015e-31\n"
		"Charge = -1.0\n"
		"Temperature = 3.2e-16\n"
		"Neutralising = true\n" ) );

	BOOST_TEST( config.getSource().type == SourceType::Rotating );

	meq::RotatingParameters const & rotating = config.getSource().getRotating();

	// The [source] scalars. Omega given as a constant, so omegaFile is empty
	// and omegaGiven says the rotation was asked for at all.
	BOOST_TEST( rotating.omega == 1.2e5 );
	BOOST_TEST( rotating.omegaFile == "" );
	BOOST_TEST( rotating.omegaScale == 2.0 );
	BOOST_TEST( rotating.omegaGiven == true );
	// ... and g g' the other way round: a path, and no constant.
	BOOST_TEST( rotating.ggPrime == 0.0 );
	BOOST_TEST( rotating.ggPrimeFile == "profiles/ggprime.dat" );
	BOOST_TEST( rotating.ggPrimeScale == 0.5 );
	BOOST_TEST( rotating.referenceRadius == 1.65 );
	BOOST_TEST( rotating.mu0 == 1.0 );

	// The species, in file order.
	BOOST_TEST_REQUIRE( rotating.species.size() == 2u );

	meq::SpeciesParameters const & ion = rotating.species[ 0 ];
	BOOST_TEST( ion.name == "deuterium" );
	BOOST_TEST( ion.mass == 3.344e-27 );
	BOOST_TEST( ion.charge == 1.0 );
	BOOST_TEST( ion.temperature == 0.0 );
	BOOST_TEST( ion.temperatureFile == "profiles/ti.dat" );
	BOOST_TEST( ion.temperatureScale == 1.602176634e-16 );
	BOOST_TEST( ion.density == 5.0e19 );
	BOOST_TEST( ion.densityFile == "" );
	BOOST_TEST( ion.densityScale == 2.0 );
	BOOST_TEST( ion.neutralising == false );

	meq::SpeciesParameters const & electrons = rotating.species[ 1 ];
	BOOST_TEST( electrons.name == "electrons" );
	BOOST_TEST( electrons.mass == 9.1093837015e-31 );
	BOOST_TEST( electrons.charge == -1.0 );
	BOOST_TEST( electrons.temperature == 3.2e-16 );
	BOOST_TEST( electrons.temperatureFile == "" );
	BOOST_TEST( electrons.temperatureScale == 1.0 );
	BOOST_TEST( electrons.neutralising == true );
	// Neither form of the density, which is what Neutralising means: it is
	// derived from the others rather than given.
	BOOST_TEST( electrons.density == 0.0 );
	BOOST_TEST( electrons.densityFile == "" );

	// Not normalised unless it says so, so psi_ax is not an unknown.
	BOOST_TEST( config.getSource().isNormalised() == false );
	BOOST_TEST( config.getSource().psiAxisGuess() == 0.0 );

	BOOST_CHECK_THROW( config.getSource().getMHD(), ConfigError );
}

/// BOTH OMEGA KEYS ABSENT MEANS NO ROTATION, which is a documented state and
/// not an omission: the source then reduces to the static equation
/// meq::MHDSource solves, and being able to ask for that from the same file is
/// how the omega -> 0 collapse gets run from a configuration file.
BOOST_AUTO_TEST_CASE( a_rotating_source_without_omega_is_not_rotating )
{
	Configuration config = parse( withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.25\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\n"
		"Charge = 1.0\n"
		"Temperature = 1.6e-16\n"
		"Density = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\n"
		"Charge = -1.0\n"
		"Temperature = 1.6e-16\n"
		"Neutralising = true\n" ) );

	meq::RotatingParameters const & rotating = config.getSource().getRotating();

	BOOST_TEST( rotating.omegaGiven == false );
	BOOST_TEST( rotating.omega == 0.0 );
	BOOST_TEST( rotating.omegaFile == "" );
	BOOST_TEST( rotating.omegaScale == 1.0 );

	// A constant g g' this time, and the defaults for everything optional.
	BOOST_TEST( rotating.ggPrime == 0.25 );
	BOOST_TEST( rotating.ggPrimeFile == "" );
	BOOST_TEST( rotating.ggPrimeScale == 1.0 );
	BOOST_TEST( rotating.referenceRadius == 1.0 );
	BOOST_TEST( rotating.mu0 == 4.0e-7*3.14159265358979323846 );

	// An unnamed species is named by its index, so the output variables of a
	// file that did not bother still differ from one another.
	BOOST_TEST_REQUIRE( rotating.species.size() == 2u );
	BOOST_TEST( rotating.species[ 0 ].name == "species0" );
	BOOST_TEST( rotating.species[ 1 ].name == "species1" );
	BOOST_TEST( rotating.species[ 0 ].temperatureScale == 1.0 );
	BOOST_TEST( rotating.species[ 0 ].densityScale == 1.0 );
}

/*
 * Normalised flux, on both sources that take it.
 *
 * Normalised = true says the profiles are functions of Psi = psi/psi_ax rather
 * than of psi, which makes psi_ax a functional of the solution and therefore an
 * UNKNOWN of the non-linear system. isNormalised() is what lets the driver
 * branch to setSource( NormalisedSource &, double ) without switching over the
 * source type itself, and psiAxisGuess() is where the bordered Newton starts.
 */
BOOST_AUTO_TEST_CASE( normalised_profiles_make_psi_axis_an_unknown )
{
	Configuration rotatingConfig = parse( rotating(
		"Normalised = true\nPsiAxis = 0.115\n" ) );

	BOOST_TEST( rotatingConfig.getSource().getRotating().normalised == true );
	BOOST_TEST( rotatingConfig.getSource().getRotating().psiAxis == 0.115 );
	BOOST_TEST( rotatingConfig.getSource().isNormalised() == true );
	BOOST_TEST( rotatingConfig.getSource().psiAxisGuess() == 0.115 );

	Configuration mhdConfig = parse( withSource(
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"profiles/pprime.dat\"\n"
		"GGPrimeFile = \"profiles/ggprime.dat\"\n"
		"PPrimeScale = 1.0e6\n"
		"GGPrimeScale = -2.0\n"
		"Normalised = true\n"
		"PsiAxis = -0.42\n" ) );

	meq::MHDParameters const & mhd = mhdConfig.getSource().getMHD();
	BOOST_TEST( mhd.normalised == true );
	BOOST_TEST( mhd.psiAxis == -0.42 );
	BOOST_TEST( mhd.pPrimeScale == 1.0e6 );
	// A negative scale is a sign convention like any other, and is accepted.
	BOOST_TEST( mhd.ggPrimeScale == -2.0 );
	BOOST_TEST( mhdConfig.getSource().isNormalised() == true );
	BOOST_TEST( mhdConfig.getSource().psiAxisGuess() == -0.42 );

	// A source with no normalisation at all answers both questions rather than
	// throwing: the driver asks before it knows which type it has.
	Configuration soloviev = parse( minimal() );
	BOOST_TEST( soloviev.getSource().isNormalised() == false );
	BOOST_TEST( soloviev.getSource().psiAxisGuess() == 0.0 );
}

/// PsiAxis is required exactly when Normalised is true, and refused otherwise.
/// The refusal is the interesting half: a file carrying a PsiAxis that nothing
/// reads is a file whose author believed something false about what the run was
/// doing, and it would produce a plausible answer to a different problem.
BOOST_AUTO_TEST_CASE( psi_axis_is_required_exactly_when_normalised )
{
	BOOST_CHECK_EXCEPTION( parse( rotating( "PsiAxis = 0.1\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.PsiAxis" && mentions( e, "Normalised = true" );
		} );

	BOOST_CHECK_EXCEPTION( parse( rotating( "Normalised = true\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.PsiAxis" && mentions( e, "required" );
		} );

	// Psi = psi/psi_ax is undefined at zero, so the guess cannot be it.
	BOOST_CHECK_EXCEPTION( parse( rotating( "Normalised = true\nPsiAxis = 0.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.PsiAxis" && mentions( e, "non-zero" );
		} );

	// The same three, on the other source that takes them.
	std::string const mhd =
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"p.dat\"\n"
		"GGPrimeFile = \"gg.dat\"\n";

	BOOST_CHECK_EXCEPTION( parse( withSource( mhd + "PsiAxis = 0.3\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.PsiAxis" && mentions( e, "Normalised = true" );
		} );

	BOOST_CHECK_EXCEPTION( parse( withSource( mhd + "Normalised = true\n" ) ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.PsiAxis"; } );
}

/// Two species is the floor, and it is quasineutrality's requirement rather
/// than a convenience: (97) determines phi_0 by Sum_s Z_s n_s = 0, which needs
/// the sum to be able to change sign.
BOOST_AUTO_TEST_CASE( a_rotating_source_needs_two_species_of_both_signs )
{
	std::string const oneSpecies = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\n"
		"Charge = 1.0\n"
		"Temperature = 1.6e-16\n"
		"Neutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( oneSpecies ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species"
			    && mentions( e, "at least two species" )
			    && mentions( e, "[[source.species]]" );
		} );

	// No species at all reaches the same check rather than a null dereference.
	std::string const noSpecies = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n" );

	BOOST_CHECK_EXCEPTION( parse( noSpecies ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species" && mentions( e, "at least two species" );
		} );

	// Two species, but both positive: nothing for the potential to hold in
	// balance, and (97) has no root at all.
	std::string const sameSign = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\n"
		"Charge = 1.0\n"
		"Temperature = 1.6e-16\n"
		"Density = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 2.0e-26\n"
		"Charge = 6.0\n"
		"Temperature = 1.6e-16\n"
		"Neutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( sameSign ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species"
			    && mentions( e, "both signs" )
			    && mentions( e, "quasineutrality" );
		} );
}

/// EXACTLY ONE species is Neutralising, and the message says why it is one
/// rather than none or all: fixing the gauge removes exactly one function's
/// worth of freedom from the densities, so n species carry n - 1 independent
/// density profiles and the missing one has to come from somewhere.
BOOST_AUTO_TEST_CASE( exactly_one_species_is_neutralising )
{
	std::string const none = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n" );

	BOOST_CHECK_EXCEPTION( parse( none ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species"
			    && mentions( e, "exactly one" )
			    && mentions( e, "n - 1" );
		} );

	std::string const both = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nNeutralising = true\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( both ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species"
			    && mentions( e, "exactly one" )
			    && mentions( e, "n - 1" );
		} );
}

/// The density is given for every species but the Neutralising one, and given
/// for that one is as much an error as missing from another. A Density that
/// charge neutrality then overwrites is a number the file states and the run
/// ignores.
BOOST_AUTO_TEST_CASE( the_neutralising_species_is_the_one_without_a_density )
{
	BOOST_CHECK_EXCEPTION( parse( rotating( "", "", "Density = 5.0e19\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[1].Density"
			    && mentions( e, "Neutralising" );
		} );

	// The same thing said as a file rather than a constant.
	BOOST_CHECK_EXCEPTION( parse( rotating( "", "", "DensityFile = \"ne.dat\"\n" ) ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.species[1].Density"; } );

	std::string const noDensity = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( noDensity ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0].Density"
			    && mentions( e, "required" )
			    && mentions( e, "Neutralising" );
		} );
}

/// Constants that cannot describe a species. Charge is Z_s, signed and
/// dimensionless, so zero is not a plasma species; and a non-positive mass or
/// reference radius is a number the closure divides by.
BOOST_AUTO_TEST_CASE( unphysical_species_constants_are_refused )
{
	std::string const zeroCharge = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = 0.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( zeroCharge ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[1].Charge" && mentions( e, "Z_s" );
		} );

	std::string const zeroMass = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 0.0\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( zeroMass ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[1].Mass" && mentions( e, "positive" );
		} );

	std::string const negativeMass = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = -3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( negativeMass ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.species[0].Mass"; } );

	// The gauge: phi_0 vanishes on R = ReferenceRadius, so a non-positive one
	// is not a curve in the domain at all.
	BOOST_CHECK_EXCEPTION( parse( rotating( "ReferenceRadius = 0.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.ReferenceRadius" && mentions( e, "phi_0" );
		} );

	BOOST_CHECK_EXCEPTION( parse( rotating( "ReferenceRadius = -1.65\n" ) ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.ReferenceRadius"; } );

	BOOST_CHECK_EXCEPTION( parse( rotating( "Mu0 = 0.0\n" ) ), ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "source.Mu0"; } );
}

/*
 * A profile is a constant OR a table, never both and never a scale for
 * neither.
 *
 * Two keys rather than one that dispatches on node type, for the reason
 * recorded at the top of Config.cpp: TOML distinguishes 1 from 1.0, so a single
 * key meaning "a number or a filename" would fail by silently defaulting rather
 * than by refusing. These are what makes that pay.
 */
BOOST_AUTO_TEST_CASE( a_profile_is_a_constant_or_a_file_but_not_both )
{
	BOOST_CHECK_EXCEPTION(
		parse( rotating( "", "TemperatureFile = \"ti.dat\"\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0].Temperature"
			    && mentions( e, "TemperatureFile" )
			    && mentions( e, "must not both be given" );
		} );

	// A scale with nothing to scale is the misspelling that would otherwise be
	// silent: the profile is missing and the file says how to convert it.
	std::string const scaleAlone = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\n"
		"DensityScale = 2.0\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( scaleAlone ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[1].DensityScale"
			    && mentions( e, "means nothing without" )
			    && mentions( e, "DensityFile" );
		} );

	// Temperature is required of every species, Neutralising or not: only the
	// density is what neutrality determines.
	std::string const noTemperature = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( noTemperature ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0].Temperature"
			    && mentions( e, "TemperatureFile" );
		} );

	// The same rule on [source]'s own profiles.
	BOOST_CHECK_EXCEPTION(
		parse( rotating( "Omega = 1.0e5\nOmegaFile = \"omega.dat\"\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.Omega" && mentions( e, "OmegaFile" );
		} );

	BOOST_CHECK_EXCEPTION( parse( rotating( "OmegaScale = 2.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.OmegaScale" && mentions( e, "means nothing without" );
		} );

	// g g' has no "absent means zero" reading, unlike omega: a source with no
	// toroidal field function is not a tokamak.
	std::string const noGGPrime = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"\n[[source.species]]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n"
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n" );

	BOOST_CHECK_EXCEPTION( parse( noGGPrime ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.GGPrime"
			    && mentions( e, "required" )
			    && mentions( e, "GGPrimeFile" );
		} );
}

/// A MISSPELT KEY INSIDE A SPECIES IS QUALIFIED ALL THE WAY DOWN, index and
/// all. That is what [[source.species]] cost: an unqualified "Mas is not a key"
/// on a five-species file sends the reader to read all five.
BOOST_AUTO_TEST_CASE( a_misspelt_species_key_names_its_element )
{
	BOOST_CHECK_EXCEPTION( parse( rotating( "", "Mas = 1.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0].Mas"
			    && mentions( e, "did you mean 'Mass'?" )
			    && mentions( e, "accepted keys" );
		} );

	// The index is the element's own, not always zero.
	BOOST_CHECK_EXCEPTION( parse( rotating( "", "", "Charg = -1.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[1].Charg"
			    && mentions( e, "did you mean 'Charge'?" );
		} );

	// And the table it names is the species, not [source]: ReferenceRadius is
	// a real key of the parent and still has no business here.
	BOOST_CHECK_EXCEPTION( parse( rotating( "", "ReferenceRadius = 1.0\n" ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0].ReferenceRadius"
			    && mentions( e, "[source.species[0]]" );
		} );
}

/// species IS AN ARRAY OF TABLES, and the ways of writing something else are
/// worth naming because [[a.b]] and [a.b] differ by two characters and nest
/// identically. This is the first array of tables in meq's schema, so the
/// diagnostic is new code rather than a path anything else exercises.
BOOST_AUTO_TEST_CASE( species_must_be_an_array_of_tables )
{
	// A single [source.species] table -- one bracket, not two.
	std::string const singleTable = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"\n[source.species]\n"
		"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e19\n" );

	BOOST_CHECK_EXCEPTION( parse( singleTable ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species"
			    && mentions( e, "[[source.species]]" )
			    && mentions( e, "table" );
		} );

	// A scalar.
	std::string const scalar = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"species = 3\n" );

	BOOST_CHECK_EXCEPTION( parse( scalar ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species" && mentions( e, "array of tables" );
		} );

	// An array of something that is not a table, which is refused BY ELEMENT
	// so the index says which one.
	std::string const arrayOfNumbers = withSource(
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n"
		"species = [ 1.0, 2.0 ]\n" );

	BOOST_CHECK_EXCEPTION( parse( arrayOfNumbers ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "source.species[0]" && mentions( e, "must be a table" );
		} );
}

/*
 * MORE SPECIES THAN THE SOURCE CAN CARRY.
 *
 * Config.hpp says of RotatingParameters::species: "Between two and
 * meq::maxSpecies, of both charge signs, exactly one of them Neutralising."
 * The parser enforces the second and third of those. This asserts the first,
 * which is what the header claims and is the behaviour that is wanted -- a cap
 * the file is refused against, rather than one it is built against and thrown
 * out of a layer down.
 *
 * meq::RotatingSource caps the count at maxSpecies = 8 so that the
 * per-quadrature-point work allocates nothing and holds no mutable scratch,
 * which a source evaluated from a threaded assembly must not have. It is not a
 * number a configuration file can talk its way past, so the file is the place
 * to say so -- with the two keys around it, in one message, rather than after
 * every profile file named by the nine species has been opened and read.
 */
BOOST_AUTO_TEST_CASE( more_species_than_the_source_can_carry_are_refused )
{
	std::string source =
		"[source]\n"
		"Type = \"rotating\"\n"
		"GGPrime = 0.5\n";

	// Nine: one electron species to be the Neutralising one, and eight ions,
	// which is one past meq::maxSpecies.
	source +=
		"\n[[source.species]]\n"
		"Mass = 9.109e-31\nCharge = -1.0\nTemperature = 1.6e-16\nNeutralising = true\n";

	for ( int i = 0; i < 8; ++i )
		source +=
			"\n[[source.species]]\n"
			"Mass = 3.344e-27\nCharge = 1.0\nTemperature = 1.6e-16\nDensity = 5.0e18\n";

	BOOST_TEST_CONTEXT( "RED, AND THE DEFECT IS IN Config.cpp RATHER THAN HERE: the "
	                    "rotating branch checks species.size() < 2 and not "
	                    "species.size() > meq::maxSpecies, so nine species parse. The "
	                    "fix is one check beside the existing one, failing on "
	                    "source.species with meq::maxSpecies named in the message; "
	                    "SourceFactoryTests::the_factory_refuses_more_species_than_maxSpecies "
	                    "pins where it fires today." )
	{
		BOOST_CHECK_EXCEPTION( parse( withSource( source ) ), ConfigError,
			[]( ConfigError const & e )
			{
				return e.getKey() == "source.species" && mentions( e, "maxSpecies" );
			} );
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * [initialguess] and [adaptivity], added with the driver.
 *
 * The Amplitude check is the one that matters. Every GS-2 section 4.2-4.5
 * source vanishes at psi = 0, so with homogeneous data psi = 0 SOLVES the
 * problem and Newton stops on it in zero iterations -- see CLAUDE.md under
 * Traps. A ramp of amplitude zero IS homogeneous data, so accepting it would
 * hand the user the exact failure the option exists to avoid, and it would look
 * like a converged run rather than an error.
 */
BOOST_AUTO_TEST_CASE( initialGuessAndAdaptivityParse )
{
	auto const write = []( std::string const &body )
	{
		std::string const path = "config-test-driver-sections.toml";
		std::ofstream file( path );
		file << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		     << "NR = 3\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 2\n\n"
		     << "[source]\nType = \"soloviev\"\nA = -0.52\n\n"
		     << body;
		return path;
	};

	// Defaults: no guess, no adaptivity, and a 129x129 output grid.
	{
		meq::Configuration const config( write( "" ) );
		BOOST_TEST( ( config.getInitialGuess().type == meq::InitialGuessType::None ) );
		BOOST_TEST( config.getAdaptivity().enabled == false );
		BOOST_TEST( config.getOutput().gridNR == 129 );
		BOOST_TEST( config.getOutput().gridNZ == 129 );
	}

	{
		meq::Configuration const config( write(
			"[initialguess]\nType = \"ramp\"\nAmplitude = 0.25\n\n"
			"[adaptivity]\nEnabled = true\nStrategy = \"maximum\"\n"
			"MaxIterations = 4\nTheta = 0.3\nTargetError = 1.0e-4\n\n"
			"[output]\nGridNR = 65\nGridNZ = 33\n" ) );

		BOOST_TEST( ( config.getInitialGuess().type == meq::InitialGuessType::Ramp ) );
		BOOST_TEST( config.getInitialGuess().amplitude == 0.25 );
		BOOST_TEST( config.getAdaptivity().enabled == true );
		BOOST_TEST( ( config.getAdaptivity().strategy == meq::MarkingStrategy::Maximum ) );
		BOOST_TEST( config.getAdaptivity().maxIterations == 4 );
		BOOST_TEST( config.getAdaptivity().theta == 0.3 );
		BOOST_TEST( config.getOutput().gridNR == 65 );
		BOOST_TEST( config.getOutput().gridNZ == 33 );
	}

	// A ramp of zero amplitude is homogeneous data by another name.
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[initialguess]\nType = \"ramp\"\nAmplitude = 0.0\n" ) ),
		meq::ConfigError );

	// gridfunction without the mesh it lives on cannot be read at all.
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[initialguess]\nType = \"gridfunction\"\nFile = \"a.gf\"\n" ) ),
		meq::ConfigError );

	BOOST_CHECK_THROW(
		meq::Configuration( write( "[initialguess]\nType = \"warm\"\n" ) ),
		meq::ConfigError );
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[adaptivity]\nStrategy = \"greedy\"\n" ) ),
		meq::ConfigError );
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[adaptivity]\nTheta = 1.5\n" ) ),
		meq::ConfigError );
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[output]\nGridNR = 1\n" ) ),
		meq::ConfigError );

	// THE GRID'S EXTENT: unset by default, read in pairs, and refused as half
	// a pair, a non-positive extent, or a negative radius. Integers are read
	// as numbers (the find_or<double> trap).
	{
		meq::Configuration const unset( write( "" ) );
		BOOST_TEST( !unset.getOutput().hasGridRadii() );
		BOOST_TEST( !unset.getOutput().hasGridHeights() );
		meq::Configuration const set( write(
			"[output]\nGridRMin = 0.05\nGridRMax = 0.63\nGridZMin = -1.5\nGridZMax = 2\n" ) );
		BOOST_TEST( set.getOutput().hasGridRadii() );
		BOOST_TEST( set.getOutput().gridRMin == 0.05 );
		BOOST_TEST( set.getOutput().gridRMax == 0.63 );
		BOOST_TEST( set.getOutput().gridZMin == -1.5 );
		BOOST_TEST( set.getOutput().gridZMax == 2.0 );
		meq::Configuration const radiiOnly( write(
			"[output]\nGridRMin = 0.0\nGridRMax = 1.0\n" ) );
		BOOST_TEST( radiiOnly.getOutput().hasGridRadii() );
		BOOST_TEST( !radiiOnly.getOutput().hasGridHeights() );
	}
	for ( char const *bad : { "GridRMin = 0.1\n", "GridZMax = 1.0\n",
	                          "GridRMin = 0.5\nGridRMax = 0.5\n",
	                          "GridZMin = 1.0\nGridZMax = -1.0\n",
	                          "GridRMin = -0.1\nGridRMax = 1.0\n" } )
		BOOST_CHECK_THROW( meq::Configuration( write( std::string( "[output]\n" ) + bad ) ),
		                   meq::ConfigError );

	// Enabled is a boolean, and a string that looks like one is not one. This
	// is the find_or<double> trap in the other direction, recorded at the top
	// of Config.cpp: a silently defaulted false would disable adaptivity for a
	// user who asked for it.
	BOOST_CHECK_THROW(
		meq::Configuration( write( "[adaptivity]\nEnabled = \"true\"\n" ) ),
		meq::ConfigError );

	std::remove( "config-test-driver-sections.toml" );
}

/*
 * ============================================================================
 * [[coils]] -- FB-6's configuration half
 * ============================================================================
 *
 * The coils are ordinary: coil currents are data, and the source adds F_coil = mu0 R I_k / |Omega_ck| on each coil
 * subdomain. meq::Coil has been the library half since FB-2 and is measured;
 * this is the file half.
 *
 * MEQ's SECOND array of tables, after [[source.species]], and the first at the
 * TOP LEVEL -- which is why Table gained a root() factory. Its elements are
 * named "coils[i]", so a fault in the third block says so.
 */
BOOST_AUTO_TEST_CASE( coils_are_given_a_total_current_or_a_uniform_density )
{
	auto const withCoil = []( std::string const & body )
	{
		return withSource( "[source]\nType = \"soloviev\"\nA = 0.5\n\n"
		                   "[boundary]\nType = \"zero\"\n\n"
		                   "[[coils]]\n" + body );
	};

	// The TOTAL current, in amperes.
	{
		Configuration const c = parse( withCoil( "Name = \"PF1\"\n"
		                                  "CentreR = 1.6\nCentreZ = 0.8\n"
		                                  "HalfWidth = 0.1\nHalfHeight = 0.05\n"
		                                  "Current = 1.25e6\n" ) );
		BOOST_TEST_REQUIRE( c.getCoils().coils.size() == 1u );
		meq::CoilParameters const & coil = c.getCoils().coils.front();
		BOOST_TEST( coil.name == "PF1" );
		BOOST_TEST( coil.centreR == 1.6 );
		BOOST_TEST( coil.current == 1.25e6 );
		BOOST_TEST( coil.densityGiven == false );
	}

	// THE DENSITY, RESOLVED THROUGH THE AREA. 4 * 0.1 * 0.05 = 0.02 m^2, so
	// 5e7 A/m^2 is 1e6 A.
	//
	// TO A TIGHT RELATIVE TOLERANCE AND NOT EXACTLY, and the first version of
	// this asserted equality on the grounds that "it is one multiplication".
	// It is not: floating-point multiplication does not associate, and the
	// parse computes area = 4*hw*hh and then density*area where the assertion
	// wrote density*4*hw*hh left to right. Those differ in the last bit --
	// 1000000.0000000002 against 1000000 -- so an exact test would have been a
	// test of the code's ASSOCIATION ORDER, which is not the property wanted.
	// The property wanted is the area, and a wrong area is wrong by a factor,
	// not by an ulp.
	{
		Configuration const c = parse( withCoil( "CentreR = 1.6\nCentreZ = 0.8\n"
		                                  "HalfWidth = 0.1\nHalfHeight = 0.05\n"
		                                  "CurrentDensity = 5.0e7\n" ) );
		meq::CoilParameters const & coil = c.getCoils().coils.front();
		double const expected = 5.0e7*4.0*0.1*0.05;
		BOOST_TEST( std::fabs( coil.current - expected )
		            < 1.0e-14*std::fabs( expected ) );
		BOOST_TEST( coil.densityGiven == true );
		// Unnamed blocks get a positional name, so a diagnostic can still say
		// which one.
		BOOST_TEST( coil.name == "coil0" );
	}

	// NEITHER, and BOTH, are refused. Both is the interesting one: an author
	// who writes both has two numbers in mind, and honouring one by precedence
	// is how a coil set ends up carrying a current nobody chose.
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	refuses( withCoil( "CentreR = 1.6\nCentreZ = 0.8\n"
	                   "HalfWidth = 0.1\nHalfHeight = 0.05\n" ), "coils[0].Current" );
	refuses( withCoil( "CentreR = 1.6\nCentreZ = 0.8\n"
	                   "HalfWidth = 0.1\nHalfHeight = 0.05\n"
	                   "Current = 1.0e6\nCurrentDensity = 5.0e7\n" ), "coils[0].Current" );
}

/// A coil that reaches the axis is refused HERE as well as in meq::Coil, and
/// the reason is the operator rather than the class: Grad-Shafranov carries a
/// 1/R that is not integrable through R = 0. meq::BoundaryShape makes the same
/// refusal. Catching it at the parse means the diagnostic names the coil and
/// the key instead of arriving from a constructor three layers down.
BOOST_AUTO_TEST_CASE( a_coil_may_not_reach_the_axis_or_be_degenerate )
{
	auto const withCoil = []( std::string const & body )
	{
		return withSource( "[source]\nType = \"soloviev\"\nA = 0.5\n\n"
		                   "[boundary]\nType = \"zero\"\n\n"
		                   "[[coils]]\n" + body + "Current = 1.0e6\n" );
	};
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	// Straddling the axis, and touching it exactly.
	refuses( withCoil( "CentreR = 0.05\nCentreZ = 0.0\n"
	                   "HalfWidth = 0.1\nHalfHeight = 0.05\n" ), "coils[0].CentreR" );
	refuses( withCoil( "CentreR = 0.1\nCentreZ = 0.0\n"
	                   "HalfWidth = 0.1\nHalfHeight = 0.05\n" ), "coils[0].CentreR" );

	// A cross-section with no area cannot carry a current density.
	refuses( withCoil( "CentreR = 1.6\nCentreZ = 0.0\n"
	                   "HalfWidth = 0.0\nHalfHeight = 0.05\n" ), "coils[0].HalfWidth" );
	refuses( withCoil( "CentreR = 1.6\nCentreZ = 0.0\n"
	                   "HalfWidth = 0.1\nHalfHeight = -0.05\n" ), "coils[0].HalfHeight" );

	// A misspelt key names its own block, which is the whole reason the
	// elements are named rather than numbered in the message.
	refuses( withCoil( "CentreR = 1.6\nCentreZ = 0.0\n"
	                   "HalfWidth = 0.1\nHalfHeight = 0.05\nCurrentDensty = 1.0\n" ),
	         "coils[0].CurrentDensty" );
}

/// NO COILS IS THE COMMON CASE AND IS NOT AN ERROR. Every fixed-boundary
/// configuration in examples/ has none, so absence has to parse; what must not
/// is a coil that cannot be built.
BOOST_AUTO_TEST_CASE( a_configuration_without_coils_has_an_empty_coil_set )
{
	Configuration const c = parse( withSource( "[source]\nType = \"soloviev\"\nA = 0.5\n\n"
	                                    "[boundary]\nType = \"zero\"\n" ) );
	BOOST_TEST( c.getCoils().coils.empty() );
}

/// Several blocks, in file order, which is what a machine is.
BOOST_AUTO_TEST_CASE( the_coil_set_keeps_the_order_the_file_gives )
{
	Configuration const c = parse( withSource(
		"[source]\nType = \"soloviev\"\nA = 0.5\n\n"
		"[boundary]\nType = \"zero\"\n\n"
		"[[coils]]\nName = \"upper\"\nCentreR = 1.6\nCentreZ = 0.8\n"
		"HalfWidth = 0.1\nHalfHeight = 0.05\nCurrent = 1.0e6\n\n"
		"[[coils]]\nName = \"lower\"\nCentreR = 1.6\nCentreZ = -0.8\n"
		"HalfWidth = 0.1\nHalfHeight = 0.05\nCurrent = -1.0e6\n" ) );

	BOOST_TEST_REQUIRE( c.getCoils().coils.size() == 2u );
	BOOST_TEST( c.getCoils().coils[ 0 ].name == "upper" );
	BOOST_TEST( c.getCoils().coils[ 1 ].name == "lower" );
	BOOST_TEST( c.getCoils().coils[ 1 ].centreZ == -0.8 );
	// Signed, and zero is allowed: a coil set with a coil switched off is a
	// perfectly ordinary machine state.
	BOOST_TEST( c.getCoils().coils[ 1 ].current == -1.0e6 );
}

/*
 * ConfineToPlasma -- the moving support, and it is normalised-only.
 *
 * The plasma is where the NORMALISED flux is positive, so the key means nothing
 * without a normalisation and is refused rather than ignored there, on exactly
 * the principle PsiAxis is: a file that asks for a moving plasma boundary and
 * silently gets a fixed one is a file whose author believed something false
 * about what the run was doing.
 *
 * IT IS OFF BY DEFAULT AND MUST STAY SO. Every fixed-boundary configuration in
 * examples/ has Omega = the plasma, Psi > 0 throughout by construction, and
 * switching this on would put a branch in the inner loop for nothing --
 * whereas switching it on by ACCIDENT would switch the source off wherever psi
 * changed sign, which on a curved boundary it does.
 */
BOOST_AUTO_TEST_CASE( the_moving_plasma_support_is_normalised_only )
{
	Configuration on = parse( rotating(
		"Normalised = true\nPsiAxis = 0.115\nConfineToPlasma = true\n" ) );
	BOOST_TEST( on.getSource().getRotating().confineToPlasma == true );
	BOOST_TEST( on.getSource().confinesToPlasma() == true );

	Configuration off = parse( rotating( "Normalised = true\nPsiAxis = 0.115\n" ) );
	BOOST_TEST( off.getSource().getRotating().confineToPlasma == false );
	BOOST_TEST( off.getSource().confinesToPlasma() == false );

	std::string const mhdBody =
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"profiles/pprime.dat\"\n"
		"GGPrimeFile = \"profiles/ggprime.dat\"\n";

	Configuration mhdOn = parse( withSource(
		mhdBody + "Normalised = true\nPsiAxis = 0.3\nConfineToPlasma = true\n" ) );
	BOOST_TEST( mhdOn.getSource().getMHD().confineToPlasma == true );
	BOOST_TEST( mhdOn.getSource().confinesToPlasma() == true );

	// Refused without a normalisation, on both sources that take it.
	for ( std::string const &text : { rotating( "ConfineToPlasma = true\n" ),
	                                  withSource( mhdBody + "ConfineToPlasma = true\n" ) } )
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[]( ConfigError const & e )
			{
				return e.getKey() == "source.ConfineToPlasma"
				       && mentions( e, "Normalised = true" );
			} );

	// And a source that has no normalised form at all answers the question
	// rather than throwing, because the driver asks before it knows the type.
	BOOST_TEST( parse( minimal() ).getSource().confinesToPlasma() == false );
}

/*
 * mu0 IS THE SOURCE'S AND THE COILS SHARE IT, which is why [[coils]] has no
 * Mu0 key of its own -- two keys that must agree are a way of writing down a
 * disagreement. A run in normalised units setting [source] Mu0 = 1 while the
 * coils kept the SI value would be summing two terms scaled a million-fold
 * apart, and would converge, at full order, to a machine nobody described.
 */
BOOST_AUTO_TEST_CASE( the_coils_take_the_sources_permeability )
{
	std::string const body =
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"profiles/pprime.dat\"\n"
		"GGPrimeFile = \"profiles/ggprime.dat\"\n";

	BOOST_TEST( parse( withSource( body ) ).getSource().permeability()
	            == 4.0e-7*3.14159265358979323846 );
	BOOST_TEST( parse( withSource( body + "Mu0 = 1.0\n" ) ).getSource().permeability()
	            == 1.0 );

	// A benchmark source folds mu0 into its own coefficients and has no key
	// for it; SI is the only answer that makes an SI coil current mean
	// anything, and that is what it gives.
	BOOST_TEST( parse( minimal() ).getSource().permeability()
	            == 4.0e-7*3.14159265358979323846 );

	// There is deliberately no Mu0 on a coil block.
	BOOST_CHECK_EXCEPTION(
		parse( withSource( body + "\n[[coils]]\nCentreR = 1.6\nCentreZ = 0.0\n"
		                   "HalfWidth = 0.1\nHalfHeight = 0.05\nCurrent = 1.0e6\n"
		                   "Mu0 = 1.0\n" ) ),
		ConfigError,
		[]( ConfigError const & e ) { return e.getKey() == "coils[0].Mu0"; } );
}


/*
 * THE TWO FREE-BOUNDARY BORDERS, AND WHAT THE SCHEMA REFUSES RATHER THAN
 * RESOLVES.
 *
 * setBoundaryFluxPoint() and setExteriorCoupling() have been library capability
 * since FB-3 and FB-5 and had no route from a configuration file. Wiring them
 * creates three ways for a file to describe something incoherent, and each is
 * refused with a message naming what to change -- because all three would
 * otherwise PARSE, SOLVE and CONVERGE, at full order, to an equilibrium the
 * file did not describe. That is this project's standing failure mode and the
 * reason the refusals are tested rather than the acceptances.
 */
BOOST_AUTO_TEST_CASE( the_free_boundary_borders_refuse_what_they_cannot_honour )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	std::string const halfDisc =
		"[mesh]\n"
		"RMin = 0.0\n"
		"RMax = 1.7\n"
		"ZMin = -1.7\n"
		"ZMax = 1.7\n"
		"\n"
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n";

	std::string const normalisedSource =
		"[source]\n"
		"Type = \"mhd\"\n"
		"Normalised = true\n"
		"PsiAxis = 0.1\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";

	std::string const plainSource =
		"[source]\n"
		"Type = \"mhd\"\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";

	// THE COUPLING ALONE IS ACCEPTED, which is the control: without it the
	// refusals below would pass on a schema that refuses everything.
	BOOST_CHECK_NO_THROW( parse( halfDisc + normalisedSource
		+ "\n[boundary.exterior]\nRadius = 1.5\nModes = 4\n" ) );

	Configuration const good = parse( halfDisc + normalisedSource
		+ "\n[boundary.exterior]\nRadius = 1.5\nCentreZ = 0.25\nModes = 6\n"
		+ "\n[boundary.limiter]\nR = 1.2\nZ = 0.0\n" );
	BOOST_TEST( good.getBoundary().exterior.given );
	BOOST_TEST( good.getBoundary().exterior.radius == 1.5 );
	BOOST_TEST( good.getBoundary().exterior.centreZ == 0.25 );
	BOOST_TEST( good.getBoundary().exterior.modes == 6 );
	BOOST_TEST( good.getBoundary().limiter.given );
	BOOST_TEST( good.getBoundary().limiter.radius == 1.2 );

	// A LIMITER WITHOUT A NORMALISATION. psi_bnd is read ONLY through
	// Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ), so on a plain source it is
	// an unknown nothing consumes: the border would be solved and the answer
	// discarded.
	refuses( halfDisc + plainSource + "\n[boundary.limiter]\nR = 1.2\nZ = 0.0\n",
	         "boundary.limiter.R" );

	// A LIMITER ON THE AXIS. R = 0 is not a limiter, and the nearest potential
	// dof to it is in an element whose flux mass ( R q, v ) degenerates.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.limiter]\nR = 0.0\nZ = 0.0\n",
	         "boundary.limiter.R" );

	// BOTH COORDINATES OR NEITHER. A limiter given only its height sits at
	// R = 0, which is the case above wearing a different spelling.
	refuses( halfDisc + normalisedSource + "\n[boundary.limiter]\nZ = 0.0\n",
	         "boundary.limiter.R" );

	// TWO DESCRIPTIONS OF Gamma. [boundary.exterior] makes it a semicircle about
	// the axis; [boundary.shape] makes it a closed surface that may not reach
	// R = 0. They are alternatives, and silently taking one is how a run ends up
	// solving on a domain nobody asked for.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.exterior]\nRadius = 1.5\nModes = 4\n"
	         + "\n[boundary.shape]\nType = \"miller\"\nR0 = 1.0\n"
	           "MinorRadius = 0.3\nElongation = 1.4\n",
	         "boundary.exterior.Radius" );

	// A DATUM ON Gamma BESIDE THE TRANSMISSION CONDITION. Gamma carries the
	// exterior map, not prescribed data; imposing both is two conditions on one
	// curve.
	refuses( "[mesh]\nRMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n\n"
	         "[discretisation]\nPolynomialDegree = 2\n\n"
	         "[source]\nType = \"soloviev\"\nA = -0.52\n\n"
	         "[boundary]\nType = \"exact\"\n\n"
	         "[boundary.exterior]\nRadius = 1.5\nModes = 4\n",
	         "boundary.exterior.Radius" );

	// A TRUNCATION OF NOTHING. The exterior map is exact mode by mode, so the
	// count is the only approximation in it; zero modes is a coupling that
	// transmits nothing.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.exterior]\nRadius = 1.5\nModes = 0\n",
	         "boundary.exterior.Modes" );
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.exterior]\nRadius = -1.5\nModes = 4\n",
	         "boundary.exterior.Radius" );

	/*
	 * AND THE THIRD ROUTE TO psi_bnd, XP-3: THE X-POINT AS AN UNKNOWN.
	 *
	 * [boundary.limiter] PRESCRIBES the bounding point, which is right for a
	 * material limiter and wrong for a divertor -- a null is a functional of the
	 * solution and moves as Newton moves. [boundary.xpoint] seeds it instead and
	 * makes ( R_X, z_X ) two more unknowns of the same bordered Newton. So it
	 * takes the same two refusals that block wears, for the same reasons, plus
	 * the one that is new: all three routes pin ONE unknown.
	 */
	Configuration const seeded = parse( halfDisc + normalisedSource
		+ "\n[boundary.exterior]\nRadius = 1.5\nModes = 4\n"
		+ "\n[boundary.xpoint]\nR = 1.09\nZ = -0.60\n" );
	BOOST_TEST( seeded.getBoundary().xpoint.given );
	BOOST_TEST( seeded.getBoundary().xpoint.radius == 1.09 );
	BOOST_TEST( seeded.getBoundary().xpoint.z == -0.60 );
	BOOST_TEST( !seeded.getBoundary().limiter.given );

	// TWO DESCRIPTIONS OF ONE UNKNOWN. A precedence rule here would decide which
	// equilibrium a run reports on the strength of key order -- and the two
	// really are different equilibria, the prescribed point being wrong by
	// however far the null has moved since somebody wrote it down.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.limiter]\nR = 1.2\nZ = 0.0\n"
	         + "\n[boundary.xpoint]\nR = 1.09\nZ = -0.60\n",
	         "boundary.xpoint.R" );

	// AND THE CURVE ROUTE IS THE SAME CLASH WEARING A DIFFERENT SPELLING, which
	// a refusal keyed on R and Z alone would let through.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.limiter]\nSurfaceAttribute = 20\n"
	         + "\n[boundary.xpoint]\nR = 1.09\nZ = -0.60\n",
	         "boundary.xpoint.R" );

	// A SEED ON THE AXIS. psi vanishes identically on R = 0, so q has near-zeros
	// there that a saddle search reports and that no divertor put there.
	refuses( halfDisc + normalisedSource
	         + "\n[boundary.xpoint]\nR = 0.0\nZ = -0.60\n",
	         "boundary.xpoint.R" );

	// BOTH COORDINATES OR NEITHER, which is the case above wearing a different
	// spelling: a seed given only its height starts on the axis.
	refuses( halfDisc + normalisedSource + "\n[boundary.xpoint]\nZ = -0.60\n",
	         "boundary.xpoint.R" );

	// AN X-POINT WITHOUT A NORMALISATION, for the limiter's own reason: psi_bnd
	// is read only through Psi, so this would solve three extra unknowns and
	// discard the answer.
	refuses( halfDisc + plainSource + "\n[boundary.xpoint]\nR = 1.09\nZ = -0.60\n",
	         "boundary.xpoint.R" );
}

/*
 * THE REMOVED KEYS ARE REFUSED BY NAME (EDGE-NEWTON-PLAN.md section 9):
 * [solver] PlasmaSupportSweeps, PicardSweeps and PicardBlend asked for stages
 * the driver no longer has -- the support frozen within a solve and re-decided
 * between sweeps, and a Picard on the normalisation before the border. A file
 * that still sets one is refused at its own key, whatever its value, with a
 * message naming why and what replaces it, confined source or not.
 */
BOOST_AUTO_TEST_CASE( the_removed_sweep_keys_are_refused_naming_what_replaces_them )
{
	std::string const head =
		"[mesh]\nRMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n\n"
		"[discretisation]\nPolynomialDegree = 2\n\n";

	std::string const confined =
		"[source]\nType = \"mhd\"\nNormalised = true\nConfineToPlasma = true\n"
		"PsiAxis = 0.1\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";

	std::string const unconfined =
		"[source]\nType = \"mhd\"\nNormalised = true\nPsiAxis = 0.1\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";

	// The control: the same files without the keys parse.
	BOOST_CHECK_NO_THROW( parse( head + confined ) );
	BOOST_CHECK_NO_THROW( parse( head + unconfined ) );

	struct Case
	{
		char const *key;
		char const *line;
		char const *why;
		char const *replacement;
	};
	std::vector< Case > const cases = {
		{ "solver.PlasmaSupportSweeps", "PlasmaSupportSweeps = 4", "is removed", "cut rule" },
		{ "solver.PlasmaSupportSweeps", "PlasmaSupportSweeps = 0", "is removed", "cut rule" },
		{ "solver.PicardSweeps", "PicardSweeps = 2", "is removed", "chooses its branch" },
		{ "solver.PicardBlend", "PicardBlend = 0.5", "removed Picard pre-stage", "CE-5" } };
	for ( Case const &c : cases )
		for ( std::string const *source : { &confined, &unconfined } )
		{
			std::string const text = head + *source + "\n[solver]\n" + c.line + "\n";
			bool refused = false;
			try
			{
				parse( text );
			}
			catch ( ConfigError const &e )
			{
				refused = true;
				std::string const what = e.what();
				BOOST_TEST( e.getKey() == c.key, c.line << ": refused at " << e.getKey() );
				BOOST_TEST( what.find( c.why ) != std::string::npos, c.line << ": " << what );
				BOOST_TEST( what.find( c.replacement ) != std::string::npos, c.line << ": " << what );
			}
			BOOST_TEST( refused, c.line << " was accepted" );
		}
}

/*
 * [solver] CurrentContinuationStart, Growth and Retries: the cold solve's
 * continuation in [source] PlasmaCurrent, off unless one is given, read
 * beside a prescribed current, refused out of range at its own key and
 * refused without a current, since it would be read and do nothing.
 */
BOOST_AUTO_TEST_CASE( the_current_continuation_keys_are_read_beside_a_prescribed_current )
{
	std::string const head =
		"[mesh]\nRMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n\n"
		"[discretisation]\nPolynomialDegree = 2\n\n";
	std::string const sourceHead =
		"[source]\nType = \"mhd\"\nNormalised = true\nConfineToPlasma = true\n"
		"PsiAxis = 0.1\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";
	std::string const current = sourceHead + "PlasmaCurrent = 2.0e5\n";

	{
		Configuration const plain = parse( head + current );
		BOOST_TEST( !plain.getSolver().continuationGiven );
		BOOST_TEST( plain.getSolver().continuationStart == 0.125 );
		BOOST_TEST( plain.getSolver().continuationGrowth == 2.0 );
		BOOST_TEST( plain.getSolver().continuationRetries == 6 );
	}
	{
		Configuration const given = parse( head + current + "\n[solver]\nCurrentContinuationStart = 0.25\n"
		                            "CurrentContinuationGrowth = 1.5\nCurrentContinuationRetries = 3\n" );
		BOOST_TEST( given.getSolver().continuationGiven );
		BOOST_TEST( given.getSolver().continuationStart == 0.25 );
		BOOST_TEST( given.getSolver().continuationGrowth == 1.5 );
		BOOST_TEST( given.getSolver().continuationRetries == 3 );
	}
	struct Case
	{
		std::string source;
		char const *line;
		char const *key;
		char const *why;
	};
	std::vector< Case > const cases = {
		{ current, "CurrentContinuationStart = 0.0", "solver.CurrentContinuationStart", "( 0, 1 ]" },
		{ current, "CurrentContinuationStart = 1.5", "solver.CurrentContinuationStart", "( 0, 1 ]" },
		{ current, "CurrentContinuationGrowth = 1.0", "solver.CurrentContinuationGrowth", "greater than one" },
		{ current, "CurrentContinuationRetries = -1", "solver.CurrentContinuationRetries", "cannot be negative" },
		{ sourceHead, "CurrentContinuationStart = 0.25", "solver.CurrentContinuationStart", "prescribes no current" },
		{ sourceHead, "CurrentContinuationRetries = 2", "solver.CurrentContinuationRetries", "prescribes no current" } };
	for ( Case const &c : cases )
	{
		bool refused = false;
		try
		{
			parse( head + c.source + "\n[solver]\n" + c.line + "\n" );
		}
		catch ( ConfigError const &e )
		{
			refused = true;
			BOOST_TEST( e.getKey() == c.key, c.line << ": refused at " << e.getKey() );
			BOOST_TEST( std::string( e.what() ).find( c.why ) != std::string::npos, c.line << ": " << e.what() );
		}
		BOOST_TEST( refused, c.line << " was accepted" );
	}
}

/*
 * THE BUMP GUESS, AND WHY A RAMP IS NOT ENOUGH ONCE THE BOUNDARY IS FREE.
 *
 * A ramp is antisymmetric in z: it exists so that psi = 0 falls in the INTERIOR
 * and the trivial branch is not a fixed point. It describes no plasma. A
 * free-boundary problem has more than one converged solution -- the freegs4e
 * rehearsal measured three, with the physical one BETWEEN the two a ramp sweep
 * reaches -- so the guess is part of the problem statement rather than an
 * optimisation, and a core is what selects the branch that is one.
 */
BOOST_AUTO_TEST_CASE( the_bump_guess_describes_a_core_and_refuses_one_that_is_not )
{
	auto const guess = []( std::string const & body )
	{
		return minimal() + "\n[initialguess]\nType = \"bump\"\n" + body;
	};
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	Configuration const good = parse( guess(
		"CentreR = 1.0\nCentreZ = 0.1\nRadiusR = 0.4\nRadiusZ = 0.6\n"
		"Amplitude = 0.2\n" ) );
	BOOST_TEST( ( good.getInitialGuess().type == meq::InitialGuessType::Bump ) );
	BOOST_TEST( good.getInitialGuess().centreR == 1.0 );
	BOOST_TEST( good.getInitialGuess().radiusZ == 0.6 );

	// RadiusZ defaults to RadiusR, which is the circular case.
	Configuration const circular = parse( guess(
		"CentreR = 1.0\nRadiusR = 0.4\nAmplitude = 0.2\n" ) );
	BOOST_TEST( circular.getInitialGuess().radiusZ == 0.4 );

	// A BUMP REACHING THE AXIS. psi is pinned there and the operator's 1/R is
	// not integrable through it, so a guess straddling R = 0 describes no
	// plasma however plausible its peak.
	refuses( guess( "CentreR = 0.3\nRadiusR = 0.4\nAmplitude = 0.2\n" ),
	         "initialguess.RadiusR" );
	refuses( guess( "CentreR = 0.0\nRadiusR = 0.4\nAmplitude = 0.2\n" ),
	         "initialguess.CentreR" );

	// A FLAT BUMP IS THE TRIVIAL BRANCH, which is exactly what a guess exists
	// to keep the iteration off.
	refuses( guess( "CentreR = 1.0\nRadiusR = 0.4\nAmplitude = 0.0\n" ),
	         "initialguess.Amplitude" );
}


/*
 * [source] PlasmaCurrent: the third border, and the unit it is spelled in.
 *
 * meq::GradShafranovSolver::setPlasmaCurrent takes `mu0 I_p` deliberately --
 * everything inside the solver already speaks in it, and a solver taking amperes
 * would need a mu0 of its own that could disagree with the source's. THE
 * CONFIGURATION LAYER HAS NO SUCH PROBLEM: the file names exactly one mu0, under
 * [source], and it is the same one [[coils]] uses for its Current. So the key is
 * in AMPERES and the driver multiplies once, which is the only spelling a user
 * can write without knowing which of two mu0 values is meant.
 */
BOOST_AUTO_TEST_CASE( the_prescribed_plasma_current_is_amperes_and_needs_a_normalisation )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	auto const mhd = []( std::string const & extra )
	{
		return withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
			"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n" + extra );
	};

	Configuration const good = parse( mhd(
		"Normalised = true\nPsiAxis = 0.1\nPlasmaCurrent = 3.0e5\n" ) );
	BOOST_TEST( good.getSource().plasmaCurrent() == 3.0e5 );

	// ABSENT MEANS "DO NOT CONSTRAIN", and reads as zero.
	Configuration const none = parse( mhd( "Normalised = true\nPsiAxis = 0.1\n" ) );
	BOOST_TEST( none.getSource().plasmaCurrent() == 0.0 );

	// A NEGATIVE CURRENT IS ORDINARY. The sign is the direction of the toroidal
	// current and refusing it would refuse half the machines in the world.
	Configuration const reversed = parse( mhd(
		"Normalised = true\nPsiAxis = 0.1\nPlasmaCurrent = -3.0e5\n" ) );
	BOOST_TEST( reversed.getSource().plasmaCurrent() == -3.0e5 );

	// WITHOUT A NORMALISATION there is no profile scale to make an unknown, so
	// the border would be solved and its answer would multiply nothing.
	refuses( mhd( "PlasmaCurrent = 3.0e5\n" ), "source.PlasmaCurrent" );

	// AN EXPLICIT ZERO IS NOT THE DEFAULT WEARING A DIFFERENT SPELLING. It is a
	// prescribed current of zero, which the border satisfies by driving the
	// profile scale to zero -- a converged solve describing no plasma.
	refuses( mhd( "Normalised = true\nPsiAxis = 0.1\nPlasmaCurrent = 0.0\n" ),
	         "source.PlasmaCurrent" );
}

/// [output] FluxSurfaces and the four sizes beside it: the ( Psi, theta ) file
/// of stage IN-6.
BOOST_AUTO_TEST_CASE( the_flux_surface_output_is_off_by_default_and_its_cut_is_validated )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	// OFF BY DEFAULT, and the defaults are the ones src/meq/FluxFamily.hpp
	// records the decision for. Asserted rather than assumed, because a
	// reduction that started writing itself on every run would cost every
	// existing configuration a contour trace per surface -- and could FAIL on a
	// run that solved perfectly well.
	Configuration const plain = parse( minimal() );
	BOOST_TEST( !plain.getOutput().fluxSurfaces );
	BOOST_TEST( plain.getOutput().fluxSurfaceCount == 24 );
	BOOST_TEST( plain.getOutput().fluxAngleCount == 128 );
	BOOST_TEST( plain.getOutput().fluxInnerCut == 0.05 );
	BOOST_TEST( plain.getOutput().fluxOuterCut == 0.95 );

	Configuration const asked = parse( minimal() +
		"\n[output]\n"
		"Prefix = \"run\"\n"
		"FluxSurfaces = true\n"
		"FluxSurfaceCount = 40\n"
		"FluxAngleCount = 512\n"
		"FluxInnerCut = 0.02\n"
		"FluxOuterCut = 0.99\n" );
	BOOST_TEST( asked.getOutput().fluxSurfaces );
	BOOST_TEST( asked.getOutput().fluxSurfaceCount == 40 );
	BOOST_TEST( asked.getOutput().fluxAngleCount == 512 );
	BOOST_TEST( asked.getOutput().fluxInnerCut == 0.02 );
	BOOST_TEST( asked.getOutput().fluxOuterCut == 0.99 );
	BOOST_TEST( asked.getOutput().getFluxSurfaceFile() == "./run_surfaces.nc" );

	// THE CUT IS REFUSED AT ITS ENDS AND NOT CLAMPED TO THEM. Psi_N = 0 is the
	// magnetic axis, where the surface is a point and drho/dpsi is unbounded;
	// Psi_N = 1 is the plasma boundary. Silently moving a caller's number to the
	// nearest one it could honour is how a run comes to describe a family
	// nobody asked for.
	refuses( minimal() + "\n[output]\nFluxInnerCut = 0.0\n",
	         "output.FluxInnerCut" );
	refuses( minimal() + "\n[output]\nFluxInnerCut = -0.1\n",
	         "output.FluxInnerCut" );
	refuses( minimal() + "\n[output]\nFluxOuterCut = 1.0\n",
	         "output.FluxOuterCut" );
	refuses( minimal() + "\n[output]\nFluxInnerCut = 0.9\nFluxOuterCut = 0.5\n",
	         "output.FluxInnerCut" );
	refuses( minimal() + "\n[output]\nFluxSurfaceCount = 1\n",
	         "output.FluxSurfaceCount" );
	refuses( minimal() + "\n[output]\nFluxAngleCount = 2\n",
	         "output.FluxAngleCount" );

	// VALIDATED WHETHER OR NOT THE FILE IS BEING WRITTEN. A key that is present
	// is a key the author meant, and every refusal above is taken with
	// FluxSurfaces absent -- so a nonsense cut costs milliseconds at parse
	// rather than the solve it would otherwise be discovered after.

	// And an integer where a float is expected still reads: toml11's
	// find_or<double> returns the DEFAULT on an integer node rather than
	// converting, which is the silent-wrong-answer trap Config.cpp's asFloat()
	// exists to close. A cut written as 1 rather than 1.0 must therefore be
	// refused rather than quietly becoming 0.95.
	refuses( minimal() + "\n[output]\nFluxOuterCut = 1\n",
	         "output.FluxOuterCut" );
}

/// [output] MirrorLineCount, MirrorNodeCount and MirrorStatusTolerance: a
/// mirror's open field lines (PYTHON-PLAN.md, PY-5). Their defaults derive
/// (0) or are the user's delta (1e-3); each is validated whether or not the
/// file is written, and each is refused off a box. MirrorBandEdge is not a
/// key: the band is the whole plasma (MIRROR-BAND-PLAN.md MB-0).
BOOST_AUTO_TEST_CASE( the_mirror_family_keys_are_a_boxs_and_validated )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	Configuration const plain = parse( minimal() );
	BOOST_TEST( plain.getOutput().mirrorLineCount == 0 );
	BOOST_TEST( plain.getOutput().mirrorNodeCount == 0 );
	BOOST_TEST( plain.getOutput().mirrorStatusTolerance == 1.0e-3 );
	BOOST_TEST( plain.getOutput().mirrorStatusTolerance == meq::mirrorStatusThresholdDefault );
	BOOST_TEST( plain.getOutput().mirrorBandPsiNodes == 0 );
	BOOST_TEST( plain.getOutput().mirrorBandSigmaNodes == 0 );
	BOOST_TEST( plain.getOutput().mirrorBandStartNodes == 0 );
	BOOST_TEST( plain.getOutput().mirrorBandMaxNodes == 0 );
	BOOST_TEST( !plain.getOutput().mirrorBandWarmStart );
	BOOST_TEST( plain.getOutput().mirrorBandNewtonKrylov );
	BOOST_TEST( plain.getOutput().mirrorBandKrylovIterations == 0 );
	BOOST_TEST( !plain.getOutput().mirrorBandPsiElements );

	for ( char const * key : { "MirrorLineCount = 7", "MirrorNodeCount = 9",
	                           "MirrorBandEdge = 0.1", "MirrorStatusTolerance = 1.0e-4",
	                           "MirrorBandPsiNodes = 17", "MirrorBandSigmaNodes = 33",
	                           "MirrorBandStartNodes = 9", "MirrorBandMaxNodes = 65",
	                           "MirrorBandWarmStart = true", "MirrorBandNewtonKrylov = false",
	                           "MirrorBandKrylovIterations = 20", "MirrorBandPsiBasis = \"elements\"",
	                           "MirrorBandPsiEdges = [ 0.5 ]" } )
	{
		std::string const name = std::string( key ).substr( 0, std::string( key ).find( ' ' ) );
		refuses( minimal() + "\n[output]\n" + key + "\n", "output." + name );
	}
}

/*
 * [ source ] SafetyFactorFile: DRIVING BY q RATHER THAN BY g g'.
 *
 * ROADMAP.md item 10 inverts the usual direction, so the key that carries the
 * toroidal field becomes an ALTERNATIVE to GGPrimeFile rather than a companion
 * to it -- and the refusal matters more than the acceptance, because both
 * spellings converge. A run given both would do whichever physics key order
 * happened to select, at full order, with nothing in its output to say so.
 */
BOOST_AUTO_TEST_CASE( the_safety_factor_target_replaces_the_toroidal_field_table )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	auto const mhd = []( std::string const & extra )
	{
		return withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n" + extra );
	};

	std::string const driven =
		"Normalised = true\nPsiAxis = 0.3\n"
		"SafetyFactorFile = \"" + exampleData( "q-driven-q.dat" ) + "\"\n"
		"ToroidalFieldGuess = 2.2\nToroidalFlux = 0.5\n";

	Configuration const good = parse( mhd( driven ) );
	// AND THE FOLLOWING TAU IS TAKEN BESIDE IT: the loop differentiates q
	// along a tangent's psi*, which carries tau's derivative (M-575).
	{
		std::string text = mhd( driven );
		std::string const degree = "PolynomialDegree = 2\n";
		text.insert( text.find( degree ) + degree.size(), "TauFollowsReaction = 10\n" );
		BOOST_TEST( parse( text ).getDiscretisation().tauFollowsReaction == 10.0 );
	}
	BOOST_TEST( good.getSource().getMHD().safetyFactorFile
	            == exampleData( "q-driven-q.dat" ) );
	BOOST_TEST( good.getSource().getMHD().toroidalFieldGuess == 2.2 );
	// ToroidalKnotCount: 0 derives the count from the mesh; given, at least 6,
	// and only where g^2 has knots, beside SafetyFactorFile.
	BOOST_TEST( good.getSource().getMHD().toroidalKnotCount == 0 );
	BOOST_TEST( parse( mhd( driven + "ToroidalKnotCount = 200\n" ) )
	            .getSource().getMHD().toroidalKnotCount == 200 );
	refuses( mhd( driven + "ToroidalKnotCount = 5\n" ), "source.ToroidalKnotCount" );
	refuses( mhd( "GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\nToroidalKnotCount = 20\n" ),
	         "source.ToroidalKnotCount" );
	BOOST_TEST( good.getSource().getMHD().ggPrimeFile.empty(),
		"a q-driven run has no gg' table, and leaving one here would let the "
		"factory read a profile the loop is about to replace" );

	// THE ORDINARY ROUTE IS UNTOUCHED, which is what says the alternative was
	// added rather than substituted.
	Configuration const prescribed = parse( mhd(
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n" ) );
	BOOST_TEST( prescribed.getSource().getMHD().safetyFactorFile.empty() );
	BOOST_TEST( !prescribed.getSource().getMHD().ggPrimeFile.empty() );

	// BOTH IS REFUSED. One prescribes the toroidal field and the other asks for
	// whichever field delivers a given q; there is no safe precedence.
	refuses( mhd( driven + "GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n" ),
	         "source.SafetyFactorFile" );

	// NEITHER IS REFUSED TOO, and against GGPrimeFile, because that is the key
	// an ordinary run is missing.
	refuses( mhd( "Normalised = true\nPsiAxis = 0.3\n" ), "source.GGPrimeFile" );

	// THE TARGET IS q( Psi ), so without the normalisation there is no Psi.
	refuses( mhd( "SafetyFactorFile = \"" + exampleData( "q-driven-q.dat" ) + "\"\n"
	              "ToroidalFieldGuess = 2.2\n" ),
	         "source.SafetyFactorFile" );

	// AND THE OPENING g HAS NO DEFAULT. q determines g through the geometry,
	// but only once there is a geometry; a machine's vacuum R0 B0 is the number
	// a user has and inventing one here would start the loop somewhere nobody
	// chose.
	refuses( mhd( "Normalised = true\nPsiAxis = 0.3\n"
	              "SafetyFactorFile = \"" + exampleData( "q-driven-q.dat" ) + "\"\n"
	              "ToroidalFlux = 0.5\n" ),
	         "source.ToroidalFieldGuess" );
	// A duplicate key would be refused by the TOML parser rather than by MEQ,
	// so the negative case is built WITHOUT the good guess rather than beside it.
	refuses( mhd( "Normalised = true\nPsiAxis = 0.3\n"
	              "SafetyFactorFile = \"" + exampleData( "q-driven-q.dat" ) + "\"\n"
	              "ToroidalFieldGuess = -1.0\nPlasmaCurrent = 1.0e5\n" ),
	         "source.ToroidalFieldGuess" );

	// SafetyFactorDegree IS REFUSED BY NAME, at every value and on a prescribed
	// run too: g^2 is carried at knots that follow the mesh, and a degree would
	// pose the fixed-fit problem that does not converge with it (M-361).
	for ( char const *value : { "0", "2", "3" } )
		refuses( mhd( driven + "SafetyFactorDegree = " + value + "\n" ),
		         "source.SafetyFactorDegree" );
	refuses( mhd( "GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\nSafetyFactorDegree = 2\n" ),
	         "source.SafetyFactorDegree" );
}

/*
 * THE SCALE PIN: EXACTLY ONE OF R0B0, ToroidalFlux AND PlasmaCurrent BESIDE
 * SafetyFactorFile.
 *
 * Equilibria sharing p( Psi_N ) and q( Psi_N ) form a one-parameter family, so
 * a q-driven run with none of the three is ill-posed -- its answer is whatever
 * g^2's degree selects (MEASUREMENTS.md M-353) -- and one with two is
 * over-determined. Both are refused, and the refusal names the keys: the
 * message is what tells a user what the run is missing.
 */
BOOST_AUTO_TEST_CASE( a_q_driven_run_names_exactly_one_scale_pin )
{
	auto const message = []( std::string const & text ) -> std::pair<std::string, std::string>
	{
		try
		{
			parse( text );
		}
		catch ( ConfigError const & e )
		{
			return { e.getKey(), e.what() };
		}
		return { "", "" };
	};

	auto const mhd = []( std::string const & extra )
	{
		return withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
			"Normalised = true\nPsiAxis = 0.3\n" + extra );
	};
	std::string const target =
		"SafetyFactorFile = \"" + exampleData( "q-driven-q.dat" ) + "\"\n";
	std::string const guess = "ToroidalFieldGuess = 2.2\n";
	std::string const edge = "R0B0 = 2.2\n";
	std::string const flux = "ToroidalFlux = 0.25\n";
	std::string const current = "PlasmaCurrent = 3.0e5\n";

	// EACH ALONE IS ACCEPTED, and read.
	{
		meq::MHDParameters const p = parse( mhd( target + edge ) ).getSource().getMHD();
		BOOST_TEST( p.edgeToroidalField == 2.2 );
		BOOST_TEST( p.toroidalFlux == 0.0 );
		BOOST_TEST( p.plasmaCurrent == 0.0 );
	}
	{
		meq::MHDParameters const p = parse( mhd( target + guess + flux ) ).getSource().getMHD();
		BOOST_TEST( p.toroidalFlux == 0.25 );
		BOOST_TEST( p.edgeToroidalField == 0.0 );
		BOOST_TEST( p.toroidalFieldGuess == 2.2 );
	}
	{
		meq::MHDParameters const p = parse( mhd( target + guess + current ) ).getSource().getMHD();
		BOOST_TEST( p.plasmaCurrent == 3.0e5 );
		BOOST_TEST( p.edgeToroidalField == 0.0 );
	}

	// NONE IS REFUSED, naming all three.
	{
		auto const [ key, what ] = message( mhd( target + guess ) );
		BOOST_TEST( key == "source.SafetyFactorFile" );
		for ( char const * name : { "R0B0", "ToroidalFlux", "PlasmaCurrent" } )
			BOOST_TEST( what.find( name ) != std::string::npos,
			            "the refusal of an unpinned q-driven run does not name " << name
			            << ": " << what );
	}

	// TWO, AND THREE, ARE REFUSED, naming the keys given.
	for ( std::string const & pair : { edge + flux, edge + current, guess + flux + current } )
	{
		auto const [ key, what ] = message( mhd( target + pair ) );
		BOOST_TEST( !key.empty(), "two pins parsed: " << pair );
		BOOST_TEST( what.find( "exactly one" ) != std::string::npos, what );
	}
	{
		auto const [ key, what ] = message( mhd( target + edge + flux + current ) );
		BOOST_TEST( key == "source.ToroidalFlux" );
		for ( char const * name : { "R0B0", "ToroidalFlux", "PlasmaCurrent" } )
			BOOST_TEST( what.find( name ) != std::string::npos, what );
	}

	// R0B0 IS THE VALUE THE LOOP OPENS AT, so a guess beside it is refused.
	BOOST_TEST( message( mhd( target + edge + guess ) ).first == "source.ToroidalFieldGuess" );
	// AND THE OTHER TWO STILL NEED ONE.
	BOOST_TEST( message( mhd( target + flux ) ).first == "source.ToroidalFieldGuess" );
	BOOST_TEST( message( mhd( target + current ) ).first == "source.ToroidalFieldGuess" );

	// THE VALUES.
	BOOST_TEST( message( mhd( target + "R0B0 = -2.2\n" ) ).first == "source.R0B0" );
	BOOST_TEST( message( mhd( target + "R0B0 = 0.0\n" ) ).first == "source.R0B0" );
	BOOST_TEST( message( mhd( target + guess + "ToroidalFlux = 0.0\n" ) ).first
	            == "source.ToroidalFlux" );
	// A signed flux is accepted: its sign is the field's.
	BOOST_TEST( parse( mhd( target + guess + "ToroidalFlux = -0.25\n" ) )
	                .getSource().getMHD().toroidalFlux == -0.25 );

	// THE FLUX PIN BESIDE A FREE EDGE IS REFUSED -- the delivered flux jumps as
	// the edge psi_bnd moves crosses the quadrature points -- and the other two
	// pins are not.
	{
		std::string const limiter = "\n[boundary]\nType = \"zero\"\n[boundary.limiter]\nR = 1.0\nZ = 0.0\n";
		std::string const xpoint = "\n[boundary]\nType = \"zero\"\n[boundary.xpoint]\nR = 1.0\nZ = -1.0\n";
		BOOST_TEST( message( mhd( target + guess + flux ) + limiter ).first == "boundary.limiter" );
		BOOST_TEST( message( mhd( target + guess + flux ) + xpoint ).first == "boundary.xpoint" );
		BOOST_TEST( message( mhd( target + guess + flux ) + limiter ).second.find( "ToroidalFlux" )
		            != std::string::npos );
		BOOST_TEST( message( mhd( target + edge ) + limiter ).first == "" );
		BOOST_TEST( message( mhd( target + guess + current ) + xpoint ).first == "" );
	}

	// BESIDE A PRESCRIBED FIELD, R0B0 AND ToroidalFlux MEAN NOTHING YET and are
	// refused; PlasmaCurrent keeps its own meaning there, the profile scale.
	std::string const prescribed = "GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";
	BOOST_TEST( message( mhd( prescribed + edge ) ).first == "source.R0B0" );
	BOOST_TEST( message( mhd( prescribed + flux ) ).first == "source.ToroidalFlux" );
	BOOST_TEST( parse( mhd( prescribed + current ) ).getSource().plasmaCurrent() == 3.0e5 );

	// AND ON EVERY OTHER SOURCE TYPE THEY ARE NOT KEYS AT ALL.
	std::string const rotating =
		"[source]\nType = \"rotating\"\nOmegaFile = \"omega.dat\"\nGGPrimeFile = \"g.dat\"\n";
	BOOST_TEST( message( withSource( rotating + edge ) ).first == "source.R0B0" );
	BOOST_TEST( message( withSource( rotating + flux ) ).first == "source.ToroidalFlux" );
}

/*
 * [mesh.generate] SizeFromSource (MESH-SIZING-PLAN.md): a box mirror's, off
 * unless asked for, and refused wherever the rule has nothing to read -- psi_N
 * is known before the solve only between two points of the coils' own field.
 */
BOOST_AUTO_TEST_CASE( the_sizes_from_the_source_are_a_box_mirrors_and_off_by_default )
{
	std::string const shipped = meq::test::shippedConfig( "tests/data/mirror-rotating.toml" );
	auto const with = []( std::string text, std::vector<std::pair<std::string, std::string>> const & edits )
	{
		for ( auto const & [ from, to ] : edits )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the file has no " << from );
			text.replace( at, from.size(), to );
		}
		return text;
	};
	std::string const target = "\n[accuracy]\nTarget = 1.0e-3\n";
	std::string const sized = with( shipped, { { "PlasmaSize = 0.1\n", "SizeFromSource = true\n" } } ) + target;

	BOOST_TEST( !parse( shipped ).getMesh().generate.sizeFromSource );
	BOOST_TEST( parse( shipped ).getMesh().generate.plasmaSize == 0.1 );
	Configuration const asked = parse( sized );
	BOOST_TEST( asked.getMesh().generate.sizeFromSource );
	BOOST_TEST( asked.getMesh().generate.plasmaGiven );
	BOOST_TEST( asked.getSolver().newtonToleranceGiven );
	BOOST_TEST( !parse( with( sized, { { "NewtonRelativeTolerance = 1.0e-12\nNewtonAbsoluteTolerance = 1.0e-14\n", "" } } ) )
	                 .getSolver().newtonToleranceGiven );

	auto const refuses = []( std::string const & text, std::string const & why )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError, [ & ]( ConfigError const & e )
		{
			return e.getKey() == "mesh.generate.SizeFromSource" && std::string( e.what() ).find( why ) != std::string::npos;
		} );
	};
	refuses( with( shipped, { { "PlasmaSize = 0.1\n", "PlasmaSize = 0.1\nSizeFromSource = true\n" } } ) + target, "PlasmaSize" );
	refuses( with( shipped, { { "PlasmaSize = 0.1\n", "SizeFromSource = true\n" } } ), "Target" );
	refuses( with( sized, { { "PolynomialDegree = 2", "PolynomialDegree = 1" } } ), "PolynomialDegree" );

	// Not a mirror: the plasma's flux is the solve's.
	refuses( "[mesh]\nFile = \"machine.msh\"\n[mesh.generate]\nTool = \"halfdisc\"\nRadius = 2.6\nSize = 0.18\n"
	         "PlasmaRMin = 0.75\nPlasmaRMax = 1.95\nPlasmaZMin = -0.80\nPlasmaZMax = 0.80\nSizeFromSource = true\n"
	         "[discretisation]\nPolynomialDegree = 2\n[source]\nType = \"mhd\"\nNormalised = true\nPsiAxis = 0.1\n"
	         "PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\nGGPrimeFile = \"" + exampleData( "fb-ggprime.dat" )
	         + "\"\n" + target, "SupportShape" );
}

/*
 * `[mesh.generate]` -- THE MESH AS A BUILD PRODUCT, AND WHAT THAT LETS THE
 * SCHEMA CHECK THAT IT OTHERWISE COULD NOT.
 *
 * Most of what is below is ordinary key validation. Three of the refusals are
 * not, and they are the reason this block is parsed by MEQ rather than left to
 * the wrapper: with the mesh's geometry IN the file, three questions that used
 * to be answerable only by loading the mesh -- or not at all -- become parse
 * errors.
 *
 *   * a [boundary.limiter] SurfaceAttribute naming a region this mesh will not
 *     carry. Found at the solve, that reads "psi_bnd = max psi_h over the
 *     empty set";
 *   * a [boundary.exterior] Radius that does not fit inside the disc. Found at
 *     the solve, after gmsh has run;
 *   * a limiter circle through the axis, which halfdisc.py refuses -- but only
 *     once it has been invoked.
 *
 * Each of them costs a mesh generation to discover any other way.
 */
BOOST_AUTO_TEST_CASE( the_generated_mesh_is_checked_against_the_file_that_makes_it )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	std::string const source =
		"[discretisation]\n"
		"PolynomialDegree = 2\n"
		"\n"
		"[source]\n"
		"Type = \"mhd\"\n"
		"Normalised = true\n"
		"PsiAxis = 0.1\n"
		"PPrimeFile = \"" + exampleData( "fb-pprime.dat" ) + "\"\n"
		"GGPrimeFile = \"" + exampleData( "fb-ggprime.dat" ) + "\"\n";

	auto const mesh = []( std::string const & generate )
	{
		return "[mesh]\nFile = \"machine.msh\"\n\n[mesh.generate]\n" + generate + "\n";
	};

	std::string const disc = "Tool = \"halfdisc\"\nRadius = 2.6\nSize = 0.18\n";

	// ---- the control: a mesh nobody generates -------------------------
	//
	// Every other configuration in examples/ is this one, so the default has
	// to be OFF and has to stay off. Without this the refusals below would
	// pass on a schema that had accidentally turned the block on everywhere.
	Configuration const borrowed = parse(
		"[mesh]\nFile = \"machine.msh\"\n\n" + source );
	BOOST_TEST( borrowed.getMesh().generate.given == false );

	// ---- acceptance ---------------------------------------------------
	Configuration const made = parse( mesh(
		disc +
		"Order = 2\n"
		"CoilSize = 0.04\n"
		"PlasmaRMin = 0.75\n"
		"PlasmaRMax = 1.95\n"
		"PlasmaZMin = -0.80\n"
		"PlasmaZMax = 1.00\n"
		"PlasmaSize = 0.07\n"
		"Transition = 0.72\n" ) + source );

	meq::MeshGeneratorConfig const & g = made.getMesh().generate;
	BOOST_TEST( g.given );
	BOOST_TEST( g.tool == "halfdisc" );
	BOOST_TEST( g.radius == 2.6 );
	BOOST_TEST( g.size == 0.18 );
	BOOST_TEST( g.order == 2 );
	BOOST_TEST( g.coilSize == 0.04 );
	BOOST_TEST( g.plasmaGiven );
	BOOST_TEST( g.plasmaRMin == 0.75 );
	BOOST_TEST( g.plasmaRMax == 1.95 );
	BOOST_TEST( g.plasmaZMin == -0.80 );
	BOOST_TEST( g.plasmaZMax == 1.00 );
	BOOST_TEST( g.plasmaSize == 0.07 );
	BOOST_TEST( g.transition == 0.72 );
	BOOST_TEST( g.limiterGiven == false );
	// THE CHECK DEFAULTS ON, WHERE THE SCRIPT'S OWN --check DEFAULTS OFF. A
	// human meshing interactively reads the printed report; a mesh generated
	// inside a run has nobody looking at it.
	BOOST_TEST( g.check );

	// The defaults are "whatever the generator does", spelled as zero rather
	// than as a repeat of its numbers -- so a change to halfdisc.py's default
	// transition does not silently disagree with a copy of it kept here.
	Configuration const bare = parse( mesh( disc ) + source );
	BOOST_TEST( bare.getMesh().generate.order == 1 );
	BOOST_TEST( bare.getMesh().generate.coilSize == 0.0 );
	BOOST_TEST( bare.getMesh().generate.transition == 0.0 );
	BOOST_TEST( bare.getMesh().generate.plasmaGiven == false );

	// ---- the block is its Tool ----------------------------------------
	//
	// ANY key without one, not a chosen few: a block with no generator named is
	// a set of numbers nothing will ever read, which is the accepted-and-
	// ignored failure this schema refuses everywhere else.
	refuses( mesh( "Radius = 2.6\nSize = 0.18\n" ) + source, "mesh.generate.Tool" );
	refuses( mesh( "Check = false\n" ) + source, "mesh.generate.Tool" );
	// And an EMPTY block is not an error -- there is nothing in it to ignore.
	BOOST_CHECK_NO_THROW( parse( mesh( "" ) + source ) );
	refuses( mesh( "Tool = \"quadhex\"\nRadius = 2.6\nSize = 0.18\n" ) + source,
	         "mesh.generate.Tool" );
	refuses( mesh( disc + "Rho = 2.6\n" ) + source, "mesh.generate.Rho" );

	// A GENERATOR WITH NOWHERE TO WRITE IS NOT A RUN, and File is also what
	// the solve then reads -- so the two are one path by construction rather
	// than by the author keeping two lines in step.
	refuses( "[mesh]\nRMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n"
	         "\n[mesh.generate]\n" + disc + "\n" + source, "mesh.generate.Tool" );

	// ---- values -------------------------------------------------------
	refuses( mesh( "Tool = \"halfdisc\"\nRadius = 0.0\nSize = 0.18\n" ) + source,
	         "mesh.generate.Radius" );
	refuses( mesh( "Tool = \"halfdisc\"\nRadius = 2.6\nSize = -0.1\n" ) + source,
	         "mesh.generate.Size" );
	refuses( mesh( disc + "Order = 0\n" ) + source, "mesh.generate.Order" );
	refuses( mesh( disc + "Transition = -0.1\n" ) + source, "mesh.generate.Transition" );

	// BOTH OR NEITHER, for halfdisc.py's own reason: a region with no size
	// refines nothing and a size with no region has nowhere to act.
	refuses( mesh( disc + "PlasmaRMin = 0.75\n" ) + source, "mesh.generate.PlasmaRMax" );
	refuses( mesh( disc + "PlasmaSize = 0.07\n" ) + source, "mesh.generate.PlasmaRMin" );
	refuses( mesh( disc + "PlasmaRMin = 1.95\nPlasmaRMax = 0.75\n"
	                      "PlasmaZMin = -0.8\nPlasmaZMax = 1.0\nPlasmaSize = 0.07\n" ) + source,
	         "mesh.generate.PlasmaRMax" );

	// A LIMITER THROUGH THE AXIS. halfdisc.py refuses this too, and only once
	// it has been invoked; here it costs a parse.
	refuses( mesh( disc + "LimiterR = 0.3\nLimiterZ = 0.0\nLimiterRadius = 0.35\n" ) + source,
	         "mesh.generate.LimiterR" );
	refuses( mesh( disc + "LimiterR = 1.0\nLimiterZ = 0.0\nLimiterRadius = 0.0\n" ) + source,
	         "mesh.generate.LimiterRadius" );

	// ---- what the block lets the REST of the file be checked against ---
	std::string const limiter =
		"LimiterR = 1.0\nLimiterZ = 0.0\nLimiterRadius = 0.35\n";

	BOOST_CHECK_NO_THROW( parse( mesh( disc + limiter ) + source
		+ "\n[boundary.limiter]\nSurfaceAttribute = 20\n" ) );

	// An attribute no element will carry. Found at the solve this is
	// "psi_bnd = max psi_h over the empty set".
	refuses( mesh( disc ) + source + "\n[boundary.limiter]\nSurfaceAttribute = 20\n",
	         "boundary.limiter.SurfaceAttribute" );
	refuses( mesh( disc + limiter ) + source + "\n[boundary.limiter]\nSurfaceAttribute = 7\n",
	         "boundary.limiter.SurfaceAttribute" );

	// TWO SEMICIRCLES, AND GAMMA IS THE INNER ONE -- which is the thing about
	// this pairing that is easy to get backwards. D_h is cut FROM the disc, so
	// the arc gmsh draws is the background's outer edge; Gamma has to fit
	// strictly inside it.
	BOOST_CHECK_NO_THROW( parse( mesh( disc ) + source
		+ "\n[boundary]\nType = \"zero\"\n"
		+ "\n[boundary.exterior]\nRadius = 2.4\nModes = 10\n" ) );
	refuses( mesh( disc ) + source + "\n[boundary]\nType = \"zero\"\n"
	         + "\n[boundary.exterior]\nRadius = 2.6\nModes = 10\n",
	         "boundary.exterior.Radius" );
	refuses( mesh( disc ) + source + "\n[boundary]\nType = \"zero\"\n"
	         + "\n[boundary.exterior]\nRadius = 2.4\nCentreZ = 0.5\nModes = 10\n",
	         "boundary.exterior.Radius" );
}

/*
 * THE NON-LINEAR ORDERING IS NOT A CONFIGURATION KEY, AND THAT IS LOAD BEARING
 * RATHER THAN AN OVERSIGHT.
 *
 * `meq::GradShafranovSolver::NonlinearOrdering::CondenseThenLinearise` exists
 * and is reachable from the LIBRARY -- it is the backup that still converges on
 * stiff under-resolved meshes, and PedestalConvergence and SolverContract drive
 * it. What it is not is something a FILE can select, and several of MEQ's
 * features are built on that:
 *
 *   * `psi_bnd`, the X-point and the plasma current are all rows on the
 *     POTENTIAL, which is an unknown only under NPC. Their setters refuse the
 *     condensation outright rather than downgrading;
 *   * `PlasmaConnectivity::Component`'s flood fill reads the potential out of
 *     the iterate, which under the condensation is the trace alone;
 *   * and the exterior response columns are assembled from the ONE load `a`
 *     reaches the residual through, which is affine under NPC and is not under
 *     the condensation, where the load goes through the element-local
 *     non-linear solve.
 *
 * So the driven configuration is NPC throughout, and none of those places
 * carries a runtime gate for an ordering a file cannot ask for. This asserts
 * the premise: the schema has no such key, on `[solver]` or anywhere else.
 */
BOOST_AUTO_TEST_CASE( the_nonlinear_ordering_is_not_reachable_from_a_file )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	std::string const base =
		"[mesh]\n"
		"RMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n";

	// THE CONTROL: the same file without the key parses, so the refusals below
	// are about the key and not about the file.
	BOOST_CHECK_NO_THROW( parse( base ) );

	for ( char const *spelling : { "NonlinearOrdering", "Ordering",
	                               "NonLinearOrdering" } )
		refuses( base + "\n[solver]\n" + spelling
		         + " = \"condensethenlinearise\"\n",
		         std::string( "solver." ) + spelling );

	// AND NOT UNDER [discretisation] EITHER, which is where somebody looking
	// for it might reasonably put it. Written INTO that table rather than as a
	// second one: TOML refuses a duplicate table itself, which would make this
	// a test of toml11 rather than of MEQ's schema.
	refuses( "[mesh]\nRMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n"
	         "\n[discretisation]\nPolynomialDegree = 2\n"
	         "NonlinearOrdering = \"npc\"\n"
	         "\n[source]\nType = \"soloviev\"\nA = -0.52\n",
	         "discretisation.NonlinearOrdering" );
}

/*
 * THE THREE BATCHED AXES ARE THREE KEYS, AND THAT IS THE POINT OF THEM.
 *
 * `AssemblyMode`, `LocalFactorMode` and `TraceAssemblyMode` reach three
 * different mechanisms in `MixedSystemHybridization`, with three different
 * preconditions, three different measured costs on a host, and -- for the trace
 * one -- different bit-exactness. One key covering all three would make a
 * regression unattributable, which is the same argument this schema makes for
 * keeping `AssemblyMode` and `TraceSolver` apart.
 *
 * All three default to what MFEM defaults to, so a file that says nothing gets
 * the behaviour it always got.
 */
BOOST_AUTO_TEST_CASE( the_batched_assembly_axes_are_separate_keys )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	std::string const base =
		"[mesh]\n"
		"RMin = 0.0\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n";

	// TWO DEFAULTS ARE MFEM'S AND THE THIRD IS NOT ANY MORE. TraceAssemblyMode
	// defaults to Batched because it is the one axis of the three measured to
	// pay -- 7 to 9 per cent on the DIII-D machine case, MEASUREMENTS.md M-99 --
	// and the file that says nothing therefore no longer reproduces MFEM's
	// trace matrix to the bit. That is the documented cost of the mode and the
	// reason this assertion is written out rather than left implicit.
	Configuration const silent = parse( base );
	BOOST_TEST( ( silent.getSolver().localFactorMode
	              == meq::LocalFactorModeType::Serial ) );
	BOOST_TEST( ( silent.getSolver().traceAssemblyMode
	              == meq::TraceAssemblyModeType::Batched ) );

	Configuration const asked = parse( base + "\n[solver]\n"
		"AssemblyMode = \"batched\"\n"
		"LocalFactorMode = \"batched\"\n"
		"TraceAssemblyMode = \"batched\"\n" );
	BOOST_TEST( ( asked.getSolver().assemblyMode
	              == meq::AssemblyModeType::Batched ) );
	BOOST_TEST( ( asked.getSolver().localFactorMode
	              == meq::LocalFactorModeType::Batched ) );
	BOOST_TEST( ( asked.getSolver().traceAssemblyMode
	              == meq::TraceAssemblyModeType::Batched ) );

	// EACH IS INDEPENDENT of the other two, which is what "separate" means.
	Configuration const one = parse( base
		+ "\n[solver]\nLocalFactorMode = \"batched\"\n" );
	BOOST_TEST( ( one.getSolver().localFactorMode
	              == meq::LocalFactorModeType::Batched ) );
	BOOST_TEST( ( one.getSolver().assemblyMode
	              == meq::AssemblyModeType::Threaded ) );
	BOOST_TEST( ( one.getSolver().traceAssemblyMode
	              == meq::TraceAssemblyModeType::Batched ) );

	// AND THE DEFAULT IS OVERRIDABLE IN BOTH DIRECTIONS, which matters more for
	// this key than for the other two: a caller comparing two runs to the bit
	// needs Serial back, and a default nobody can turn off would take that away.
	Configuration const back = parse( base
		+ "\n[solver]\nTraceAssemblyMode = \"serial\"\n" );
	BOOST_TEST( ( back.getSolver().traceAssemblyMode
	              == meq::TraceAssemblyModeType::Serial ) );

	// A MISSPELT CHOICE FAILS AT PARSE, which is where a string can be checked
	// without the library -- the same split setAssemblyMode()'s own comment
	// records between a wrong spelling and an unavailable choice.
	refuses( base + "\n[solver]\nLocalFactorMode = \"threaded\"\n",
	         "solver.LocalFactorMode" );
	refuses( base + "\n[solver]\nTraceAssemblyMode = \"threaded\"\n",
	         "solver.TraceAssemblyMode" );
	refuses( base + "\n[solver]\nAssemblyMode = \"batch\"\n",
	         "solver.AssemblyMode" );
}

// [conductors] Model -- THE KEY THAT TAKES THE COILS OUT OF THE MESH.
//
// A standing constraint on the whole conductor split: the meshed finite coil
// never stops working, and the split is an OPTION. That makes the DEFAULT the
// load-bearing assertion here -- a file written before this table existed must
// still mean exactly what it meant -- and it is the one a reader would skip
// past.
//
// THE THREE REFUSALS ARE EACH A KEY THAT WOULD OTHERWISE BE ACCEPTED AND
// IGNORED, which CLAUDE.md records happening twice already in this parser:
// ConfineToPlasma on the rotating source, and the reserved profile keys on
// "mhd". Both times the key parsed, set something, and was consulted by
// nothing.
BOOST_AUTO_TEST_CASE( the_conductor_model_decides_how_the_coils_enter )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	std::string const base =
		"[mesh]\n"
		"RMin = 1.2\nRMax = 2.2\nZMin = -0.7\nZMax = 0.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n";

	std::string const oneCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n";

	// THE DEFAULT IS MESHED, WITH COILS AND WITHOUT THEM. A file with no
	// [conductors] table subtracts nothing, which is what makes every example
	// in this tree bit-identical to what it was.
	Configuration const silent = parse( base + oneCoil );
	BOOST_TEST( ( silent.getConductors().model
	              == meq::ConductorModel::Meshed ) );
	BOOST_TEST( !silent.getConductors().subtracts() );

	Configuration const bare = parse( base );
	BOOST_TEST( ( bare.getConductors().model == meq::ConductorModel::Meshed ) );

	// AND ALL THREE VALUES PARSE, with subtracts() the one question the rest of
	// MEQ asks -- the warm start's meaning, the output's, and whether the source
	// may be augmented with the coils.
	Configuration const meshed = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"meshed\"\n" );
	BOOST_TEST( !meshed.getConductors().subtracts() );

	Configuration const subtracted = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"subtracted\"\n" );
	BOOST_TEST( ( subtracted.getConductors().model
	              == meq::ConductorModel::Subtracted ) );
	BOOST_TEST( subtracted.getConductors().subtracts() );

	Configuration const filament = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"filament\"\n" );
	BOOST_TEST( ( filament.getConductors().model
	              == meq::ConductorModel::Filament ) );
	BOOST_TEST( filament.getConductors().subtracts() );

	// A MISSPELLING FAILS AT PARSE, where a string can be checked without the
	// library -- the same split every other choice key in this file makes.
	refuses( base + oneCoil + "\n[conductors]\nModel = \"subtract\"\n",
	         "conductors.Model" );
	refuses( base + oneCoil + "\n[conductors]\nSubtract = true\n",
	         "conductors.Subtract" );

	// ASKING FOR THE SPLIT WITH NOTHING TO SPLIT IS REFUSED, and this is the
	// refusal that matters most. It cannot fail loudly later: a run that asked
	// to take its conductors out of the mesh and had none would converge, report
	// every diagnostic it always did, and be slower than it should be -- with
	// nothing anywhere to look at. The MESHED value is still fine with no coils,
	// because that is what the absence of the table already means.
	refuses( base + "\n[conductors]\nModel = \"subtracted\"\n",
	         "conductors.Model" );
	refuses( base + "\n[conductors]\nModel = \"filament\"\n",
	         "conductors.Model" );
	BOOST_CHECK_NO_THROW( parse( base + "\n[conductors]\nModel = \"meshed\"\n" ) );

	// QUADRATURE IS THE RECTANGLE'S AND ONLY THE RECTANGLE'S. A filament has no
	// cross-section to integrate over and a meshed coil is integrated by the
	// mesh, so on both of those this key would be accepted and ignored.
	Configuration const graded = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"subtracted\"\nQuadratureOrder = 32\n" );
	BOOST_TEST( graded.getConductors().quadratureOrder == 32 );

	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"filament\"\nQuadratureOrder = 32\n",
		"conductors.QuadratureOrder" );
	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"meshed\"\nQuadratureOrder = 32\n",
		"conductors.QuadratureOrder" );
	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"subtracted\"\nQuadratureOrder = 1\n",
		"conductors.QuadratureOrder" );

	// AND THE TABLE ITSELF IS PART OF THE SCHEMA, so a misspelt [conductor] is
	// caught where a misplaced table is rather than reporting a key missing
	// from a table the author never wrote.
	BOOST_CHECK_THROW( parse( base + "\n[conductor]\nModel = \"meshed\"\n" ),
	                   ConfigError );
}


/*
 * THE FILAMENT STACK'S TWO KEYS -- [conductors] FilamentSize AND [[coils]]
 * FilamentsR / FilamentsZ.
 *
 * MEASUREMENTS.md M-166. One point at a rectangle's centre is exact in the FAR
 * field and a factor of 5.3 from the rectangle at MAST-U's own plasma; these
 * divide it. The DEFAULT is one per block and stays so -- a stack converges to
 * the RECTANGLE, which is away from a point-filament reference, so this is a
 * mode rather than an improvement.
 *
 * THE REFUSALS ARE THE CONTRACT, and both directions matter. Accepted-and-
 * ignored is the failure CLAUDE.md now records four times, and here it would be
 * the quiet kind: a file asking for a divided solenoid and getting one filament
 * at its centre reads as a converged machine that is not the machine asked for.
 */
BOOST_AUTO_TEST_CASE( the_filament_stack_keys_are_refused_off_the_filament_model )
{
	// THE SIBLING CASE'S OWN BASE, verbatim, so that a schema change breaking
	// one of them breaks both rather than leaving this case passing against a
	// configuration the other no longer accepts.
	std::string const base =
		"[mesh]\n"
		"RMin = 1.2\nRMax = 2.2\nZMin = -0.7\nZMax = 0.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n";
	std::string const oneCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n";

	// THE KEY IS ASSERTED AND NOT ONLY THE THROW, which is the whole value of
	// this helper: a refusal from the wrong key is a different defect wearing
	// the right outcome.
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	// THE DEFAULT IS ZERO AND MEANS ONE PER BLOCK. Every file written before
	// these keys existed says exactly this, which is why the default cannot
	// move: MEASUREMENTS.md M-154's 2.8e-05 against freegs4e is about a point
	// filament at the rectangle's centre.
	Configuration const plain = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"filament\"\n" );
	BOOST_TEST( plain.getConductors().filamentSize == 0.0 );
	BOOST_TEST( !plain.getCoils().coils[ 0 ].stackGiven() );

	Configuration const sized = parse( base + oneCoil
		+ "\n[conductors]\nModel = \"filament\"\nFilamentSize = 0.02\n" );
	BOOST_TEST( sized.getConductors().filamentSize == 0.02 );

	std::string const stackedCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
		"FilamentsR = 2\nFilamentsZ = 8\n";

	Configuration const perBlock = parse( base + stackedCoil
		+ "\n[conductors]\nModel = \"filament\"\n" );
	BOOST_TEST( perBlock.getCoils().coils[ 0 ].stackGiven() );
	BOOST_TEST( perBlock.getCoils().coils[ 0 ].filamentsR == 2 );
	BOOST_TEST( perBlock.getCoils().coils[ 0 ].filamentsZ == 8 );

	// THE OTHER TWO MODELS DIVIDE NOTHING. "meshed" puts the rectangle in the
	// mesh and "subtracted" integrates it exactly, so on both of these a stack
	// is a worse answer at more cost and the key would do nothing at all.
	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"subtracted\"\nFilamentSize = 0.02\n",
		"conductors.FilamentSize" );
	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"meshed\"\nFilamentSize = 0.02\n",
		"conductors.FilamentSize" );

	// AND THE PER-BLOCK KEYS ARE REFUSED THE SAME WAY, which is a different
	// code path: the [[coils]] loop runs BEFORE [conductors] is read, so it
	// cannot know the model and the refusal has to be made afterwards. The
	// message names conductors.Model because that is the key to change.
	refuses( base + stackedCoil
		+ "\n[conductors]\nModel = \"subtracted\"\n", "conductors.Model" );
	refuses( base + stackedCoil
		+ "\n[conductors]\nModel = \"meshed\"\n", "conductors.Model" );

	// BOTH OR NEITHER. A block naming one has a number in mind for that
	// direction and none for the other; filling the missing one in from
	// FilamentSize would leave the stack half explicit and half derived.
	std::string const halfCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
		"FilamentsZ = 8\n";
	refuses( base + halfCoil + "\n[conductors]\nModel = \"filament\"\n",
		"coils[0].FilamentsZ" );

	// VALUE FAULTS. Zero is not a conductor in either direction, a negative
	// cell size names no division, and the cap is the units guard -- 1 mm on a
	// 3 m solenoid is the mistake it exists for.
	std::string const zeroCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
		"FilamentsR = 0\nFilamentsZ = 8\n";
	refuses( base + zeroCoil + "\n[conductors]\nModel = \"filament\"\n",
		"coils[0].FilamentsR" );

	std::string const hugeCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
		"FilamentsR = 400\nFilamentsZ = 400\n";
	refuses( base + hugeCoil + "\n[conductors]\nModel = \"filament\"\n",
		"coils[0].FilamentsR" );

	refuses( base + oneCoil
		+ "\n[conductors]\nModel = \"filament\"\nFilamentSize = -0.02\n",
		"conductors.FilamentSize" );

	// AND THE NAMES ARE PART OF THE SCHEMA: a misspelt per-block key is caught
	// where an unknown key is rather than being accepted and ignored, which is
	// the whole reason rejectUnknownKeys() lists them.
	std::string const typoCoil =
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n"
		"FilamentR = 2\nFilamentsZ = 8\n";
	BOOST_CHECK_THROW( parse( base + typoCoil
		+ "\n[conductors]\nModel = \"filament\"\n" ), ConfigError );
}

// [mesh.generate] CoilSize AND A SUBTRACTING MODEL ARE MUTUALLY EXCLUSIVE.
//
// CS-M: the driver omits every `--coil` under a subtracting model, which is the
// whole of how [conductors] reaches the geometry, so a CoilSize beside it names
// an element size for a region the generator is never told about. That is the
// accepted-and-ignored failure this schema refuses everywhere -- and here it is
// the one a user would MOST easily misread, the point of the split being that
// the mesh gets cheaper.
BOOST_AUTO_TEST_CASE( coil_size_is_refused_beside_a_subtracting_conductor_model )
{
	std::string const base =
		"[mesh]\n"
		"File = \"m.msh\"\n"
		"\n[mesh.generate]\n"
		"Tool = \"halfdisc\"\nRadius = 2.6\nSize = 0.18\n";

	std::string const tail =
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n";

	// MESHED KEEPS IT, which is the assertion that stops this refusal from
	// quietly breaking every generated example in the tree.
	Configuration const meshed =
		parse( base + "CoilSize = 0.04\n" + tail );
	BOOST_TEST( meshed.getMesh().generate.coilSize == 0.04 );

	BOOST_CHECK_EXCEPTION(
		parse( base + "CoilSize = 0.04\n" + tail
		       + "\n[conductors]\nModel = \"subtracted\"\n" ),
		ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "mesh.generate.CoilSize"; } );

	BOOST_CHECK_EXCEPTION(
		parse( base + "CoilSize = 0.04\n" + tail
		       + "\n[conductors]\nModel = \"filament\"\n" ),
		ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "mesh.generate.CoilSize"; } );

	// AND OMITTING IT IS FINE UNDER EITHER, which is the configuration the
	// refusal is steering people towards.
	BOOST_CHECK_NO_THROW(
		parse( base + tail + "\n[conductors]\nModel = \"subtracted\"\n" ) );
}

// [mesh.generate] AlignConductors -- THE RECTANGLES AS GEOMETRY ONLY, UNDER A
// SUBTRACTING MODEL AND ONLY THERE.
//
// Off by default, so every existing file means
// what it meant; accepted under "subtracted" and "filament"; refused under
// "meshed", whose --coil already fragments every rectangle in, so the key
// would be accepted and do nothing.
BOOST_AUTO_TEST_CASE( align_conductors_is_a_subtracting_models_key )
{
	std::string const base =
		"[mesh]\n"
		"File = \"m.msh\"\n"
		"\n[mesh.generate]\n"
		"Tool = \"halfdisc\"\nRadius = 2.6\nSize = 0.18\n";

	std::string const tail =
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		"\n[[coils]]\n"
		"CentreR = 2.10\nCentreZ = 0.60\n"
		"HalfWidth = 0.05\nHalfHeight = 0.05\nCurrent = 1.5e5\n";

	BOOST_TEST( !parse( base + tail ).getMesh().generate.alignConductors );
	BOOST_TEST( !parse( base + tail + "\n[conductors]\nModel = \"subtracted\"\n" )
	                 .getMesh().generate.alignConductors );

	for ( char const *model : { "subtracted", "filament" } )
	{
		Configuration const c = parse( base + "AlignConductors = true\n" + tail
		                               + "\n[conductors]\nModel = \"" + model + "\"\n" );
		BOOST_TEST( c.getMesh().generate.alignConductors, model );
	}

	BOOST_CHECK_EXCEPTION(
		parse( base + "AlignConductors = true\n" + tail ),
		ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "mesh.generate.AlignConductors"; } );
	BOOST_CHECK_EXCEPTION(
		parse( base + "AlignConductors = true\n" + tail
		       + "\n[conductors]\nModel = \"meshed\"\n" ),
		ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "mesh.generate.AlignConductors"; } );

	// A boolean, as AlignPlasma is.
	BOOST_CHECK_THROW( parse( base + "AlignConductors = 1\n" + tail
	                          + "\n[conductors]\nModel = \"subtracted\"\n" ),
	                   ConfigError );
}

// [initialguess] Content -- WHAT A STORED .gf HOLDS, WHICH THE FILE CANNOT SAY.
//
// The default is load bearing for the same reason [conductors] Model's is:
// every .gf written before this key existed means "remainder" under a split and
// "psi" without one, and those are the same file.
BOOST_AUTO_TEST_CASE( the_guess_content_says_which_field_a_stored_file_holds )
{
	std::string const base =
		"[mesh]\n"
		"RMin = 1.2\nRMax = 2.2\nZMin = -0.7\nZMax = 0.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n";

	std::string const stored =
		"\n[initialguess]\nType = \"gridfunction\"\n"
		"File = \"a.gf\"\nMeshFile = \"a.mesh\"\n";

	Configuration const silent = parse( base + stored );
	BOOST_TEST( ( silent.getInitialGuess().content
	              == meq::GuessContent::Remainder ) );

	Configuration const total =
		parse( base + stored + "Content = \"total\"\n" );
	BOOST_TEST( ( total.getInitialGuess().content
	              == meq::GuessContent::Total ) );

	Configuration const remainder =
		parse( base + stored + "Content = \"remainder\"\n" );
	BOOST_TEST( ( remainder.getInitialGuess().content
	              == meq::GuessContent::Remainder ) );

	BOOST_CHECK_EXCEPTION(
		parse( base + stored + "Content = \"psi\"\n" ), ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "initialguess.Content"; } );

	// AND IT DESCRIBES A STORED GUESS, so on every other Type it would be
	// accepted and ignored -- the guess is built from this file, in whichever
	// field the run solves for.
	BOOST_CHECK_EXCEPTION(
		parse( base + "\n[initialguess]\nType = \"ramp\"\n"
		              "Content = \"total\"\n" ),
		ConfigError,
		[]( ConfigError const & e )
		{ return e.getKey() == "initialguess.Content"; } );
}

// A .nc MEQ WROTE CARRIES ITS MESH AND SAYS WHAT IT HOLDS, so the two keys a
// .gf needs beside it are refused rather than allowed to disagree with it --
// and a .gf still needs its mesh.
BOOST_AUTO_TEST_CASE( a_stored_netcdf_guess_carries_its_own_mesh_and_content )
{
	std::string const base =
		"[mesh]\n"
		"RMin = 1.2\nRMax = 2.2\nZMin = -0.7\nZMax = 0.7\n"
		"\n[discretisation]\nPolynomialDegree = 2\n"
		"\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		"\n[initialguess]\nType = \"gridfunction\"\n";

	Configuration const nc = parse( base + "File = \"run.nc\"\n" );
	BOOST_TEST( nc.getInitialGuess().fromNetCDF() );
	BOOST_TEST( nc.getInitialGuess().meshFile.empty() );

	auto const refuses = [ & ]( std::string const & extra, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( base + extra ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};
	refuses( "File = \"run.nc\"\nMeshFile = \"run.mesh\"\n", "initialguess.MeshFile" );
	refuses( "File = \"run.nc\"\nContent = \"total\"\n", "initialguess.Content" );
	refuses( "File = \"run_psi.gf\"\n", "initialguess.MeshFile" );

	Configuration const gf = parse( base + "File = \"a.gf\"\nMeshFile = \"a.mesh\"\n" );
	BOOST_TEST( !gf.getInitialGuess().fromNetCDF() );
}

// THE FORMATS BESIDE THE .nc ARE OFF BY DEFAULT, and each is one key.
BOOST_AUTO_TEST_CASE( the_formats_beside_the_netcdf_are_off_by_default )
{
	Configuration const plain = parse( minimal() );
	BOOST_TEST( !plain.getOutput().gridFunctions );
	BOOST_TEST( !plain.getOutput().vtk );

	Configuration const asked = parse( minimal()
		+ "\n[output]\nGridFunctions = true\nVTK = true\n" );
	BOOST_TEST( asked.getOutput().gridFunctions );
	BOOST_TEST( asked.getOutput().vtk );

	Configuration const one = parse( minimal() + "\n[output]\nVTK = true\n" );
	BOOST_TEST( !one.getOutput().gridFunctions );
	BOOST_TEST( one.getOutput().vtk );
}

/*
 * ============================================================================
 * [[circuits]] AND Free -- INVERSE-AND-RECONSTRUCTION-PLAN.md IV-1
 * ============================================================================
 *
 * The configuration half of the inverse solve, and nothing of the solver. A
 * circuit is ONE current on one supply with a signed multiplier per member,
 * which is how freegs4e's machines are wired and why a flat coil list hands an
 * inverse solve more freedom than the machine has (MEASUREMENTS.md M-244). For
 * a forward solve a circuit is a notation, resolved at parse time into each
 * member's total current, so these tests ask two things: that the notation
 * resolves to the right currents, and that every way of writing it ambiguously
 * is refused naming its key.
 */
namespace
{
	std::string withCircuit( std::string const & coils, std::string const & circuits )
	{
		return withSource( "[source]\nType = \"soloviev\"\nA = 0.5\n\n"
		                   "[boundary]\nType = \"zero\"\n\n" + coils + "\n" + circuits );
	}

	// The same, on a NORMALISED source: an inverse solve's currents are
	// unknowns of the bordered Newton, which runs only there. The profile
	// files are not opened by the parse.
	std::string withNormalisedCircuit( std::string const & coils, std::string const & circuits )
	{
		return withSource( "[source]\nType = \"mhd\"\nPPrimeFile = \"profiles/pprime.dat\"\n"
		                   "GGPrimeFile = \"profiles/ggprime.dat\"\nNormalised = true\n"
		                   "PsiAxis = 0.1\n\n[boundary]\nType = \"zero\"\n\n"
		                   + coils + "\n" + circuits );
	}

	std::string coilBlock( std::string const & name, double centreZ,
	                       std::string const & extra = "" )
	{
		return "[[coils]]\nName = \"" + name + "\"\nCentreR = 1.6\nCentreZ = "
		       + std::to_string( centreZ ) + "\nHalfWidth = 0.1\nHalfHeight = 0.05\n"
		       + extra + "\n";
	}

	// A target, so that a file carrying Free parses: a free current with
	// nothing to determine it is refused, IV-5.
	std::string const isofluxTarget =
		"\n[inverse]\n[[inverse.isoflux]]\nR1 = 1.2\nZ1 = 0.5\nR2 = 1.2\nZ2 = -0.5\n";

	// An up-down pair in ANTI-series, the case the signed multiplier exists
	// for, beside a coil on its own supply.
	std::string const pairCoils = coilBlock( "PU", 0.8 ) + coilBlock( "PL", -0.8 )
	                              + coilBlock( "Solo", 0.0, "Current = 3.0e5\n" );
	std::string const pairCircuit =
		"[[circuits]]\nName = \"P\"\nCurrent = 1.0e5\n"
		"Coils = [ { Name = \"PU\", Multiplier = 2.0 }, { Name = \"PL\", Multiplier = -2.0 } ]\n";
}

BOOST_AUTO_TEST_CASE( a_circuit_gives_each_member_its_share_of_one_current )
{
	Configuration const c = parse( withCircuit( pairCoils, pairCircuit ) );
	meq::CoilConfig const & coils = c.getCoils();
	BOOST_TEST_REQUIRE( coils.coils.size() == 3u );
	BOOST_TEST_REQUIRE( coils.circuits.size() == 1u );

	// FILE ORDER IS KEPT, because the mesher's `10 + i` attributes follow it.
	BOOST_TEST( coils.coils[ 0 ].name == "PU" );
	BOOST_TEST( coils.coils[ 1 ].name == "PL" );
	BOOST_TEST( coils.coils[ 2 ].name == "Solo" );

	BOOST_TEST( coils.coils[ 0 ].current == 2.0e5 );
	BOOST_TEST( coils.coils[ 1 ].current == -2.0e5 );
	BOOST_TEST( coils.coils[ 0 ].circuit == "P" );
	BOOST_TEST( coils.coils[ 1 ].multiplier == -2.0 );

	// A coil in no circuit is its own supply and is untouched.
	BOOST_TEST( coils.coils[ 2 ].current == 3.0e5 );
	BOOST_TEST( coils.coils[ 2 ].circuit.empty() );

	meq::CircuitParameters const & p = coils.circuits.front();
	BOOST_TEST( p.name == "P" );
	BOOST_TEST( p.current == 1.0e5 );
	BOOST_TEST( p.free == false );
	BOOST_TEST_REQUIRE( p.members.size() == 2u );
	BOOST_TEST( p.members[ 1 ].coil == "PL" );
	BOOST_TEST( p.members[ 1 ].index == 1u );

	BOOST_TEST( !coils.anyFree() );
}

/*
 * FREE IS READ ON A COIL AND ON A CIRCUIT, AND IS AN UNKNOWN'S STARTING VALUE.
 * The Current beside it stays required, exactly as [boundary.xpoint]'s
 * position is required although the border moves it.
 */
BOOST_AUTO_TEST_CASE( free_marks_a_current_as_an_unknown_and_keeps_its_seed )
{
	{
		Configuration const c = parse( withNormalisedCircuit(
			coilBlock( "F1", 0.0, "Current = 1.0e5\nFree = true\n" ), isofluxTarget ) );
		BOOST_TEST( c.getCoils().coils.front().free );
		BOOST_TEST( c.getCoils().coils.front().current == 1.0e5 );
		BOOST_TEST( c.getCoils().anyFree() );
	}
	{
		Configuration const c = parse( withNormalisedCircuit(
			pairCoils, pairCircuit + "Free = true\n" + isofluxTarget ) );
		BOOST_TEST( c.getCoils().circuits.front().free );
		BOOST_TEST( c.getCoils().anyFree() );
		// The seed reaches the members as it would were it data.
		BOOST_TEST( c.getCoils().coils[ 0 ].current == 2.0e5 );
	}
	// And a free coil still needs its seed: the "needs a current" refusal is
	// unchanged for a coil outside every circuit.
	BOOST_CHECK_EXCEPTION( parse( withCircuit( coilBlock( "F1", 0.0, "Free = true\n" ), "" ) ),
		ConfigError, []( ConfigError const & e ) { return e.getKey() == "coils[0].Current"; } );
}

/*
 * [inverse] -- THE TARGETS THAT DETERMINE THE Free CURRENTS. IV-5.
 *
 * A free current and a target come TOGETHER OR NOT AT ALL, and both halves are
 * refused at parse: a free current with no target is a null direction of every
 * Newton step, and a target with nothing free is a row only the equilibrium's
 * own constraints could meet. Track = true pins the X-point [boundary.xpoint]
 * makes an unknown, so it needs one.
 */
BOOST_AUTO_TEST_CASE( free_currents_and_inverse_targets_come_together )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e )
			{
				if ( e.getKey() != key )
					BOOST_TEST_MESSAGE( "refused at " << e.getKey() << ", wanted " << key );
				return e.getKey() == key;
			} );
	};
	std::string const freeCoil = coilBlock( "F1", 0.0, "Current = 1.0e5\nFree = true\n" );
	std::string const fixedCoil = coilBlock( "F1", 0.0, "Current = 1.0e5\n" );

	// THE CONTROL: both halves, parsed in full.
	{
		Configuration const c = parse( withNormalisedCircuit( freeCoil,
			"\n[inverse]\nGamma = 2.0e-7\n"
			"[[inverse.isoflux]]\nR1 = 1.2\nZ1 = 0.5\nR2 = 1.3\nZ2 = -0.5\n"
			"[[inverse.isoflux]]\nR1 = 1.2\nZ1 = 0.5\nR2 = 1.1\nZ2 = 0.0\n"
			"[[inverse.xpoint]]\nR = 1.2\nZ = -0.9\nTrack = false\n" ) );
		meq::InverseConfig const & v = c.getInverse();
		BOOST_TEST( v.given );
		BOOST_TEST( v.gamma == 2.0e-7 );
		BOOST_TEST_REQUIRE( v.isoflux.size() == 2u );
		BOOST_TEST( v.isoflux[ 1 ].r2 == 1.1 );
		BOOST_TEST_REQUIRE( v.xpoint.size() == 1u );
		BOOST_TEST( !v.xpoint[ 0 ].track );
		BOOST_TEST( v.rowCount() == 4u );
	}
	// And a file with neither is untouched.
	BOOST_TEST( !parse( withCircuit( fixedCoil, "" ) ).getInverse().given );

	// Free with nothing to determine it, on a coil and on a circuit.
	refuses( withCircuit( freeCoil, "" ), "coils[0].Free" );
	refuses( withCircuit( pairCoils, pairCircuit + "Free = true\n" ), "circuits[0].Free" );

	// Targets with nothing free.
	refuses( withNormalisedCircuit( fixedCoil, isofluxTarget ), "inverse.isoflux" );
	// [inverse] with no target in it.
	refuses( withNormalisedCircuit( freeCoil, "\n[inverse]\nGamma = 0.0\n" ), "inverse.isoflux" );
	refuses( withNormalisedCircuit( freeCoil, "\n[inverse]\nGamma = -1.0\n"
	                                "[[inverse.isoflux]]\nR1 = 1.2\nZ1 = 0.5\nR2 = 1.2\nZ2 = -0.5\n" ),
	         "inverse.Gamma" );
	// A pair that coincides is a row of zeros.
	refuses( withNormalisedCircuit( freeCoil, "\n[inverse]\n[[inverse.isoflux]]\n"
	                                "R1 = 1.2\nZ1 = 0.5\nR2 = 1.2\nZ2 = 0.5\n" ),
	         "inverse.isoflux[0].R2" );
	// A tracked X-point with nothing tracking one -- Track defaults to true.
	refuses( withNormalisedCircuit( freeCoil, "\n[inverse]\n[[inverse.xpoint]]\nR = 1.2\nZ = -0.9\n" ),
	         "inverse.xpoint[0].Track" );
	// Off the normalised path there is no bordered Newton to carry a current.
	BOOST_CHECK_EXCEPTION( parse( withCircuit( freeCoil, isofluxTarget ) ), ConfigError,
		[]( ConfigError const & e )
		{
			return e.getKey() == "inverse.isoflux"
			       && std::string( e.what() ).find( "Normalised" ) != std::string::npos;
		} );
	// And no target kind the plan names but MEQ does not build.
	refuses( withNormalisedCircuit( freeCoil, "\n[inverse]\n[[inverse.flux]]\nR = 1.0\nZ = 0.0\nPsi = 0.0\n" ),
	         "inverse.flux" );
}

/*
 * EVERY AMBIGUOUS WAY OF WIRING A CIRCUIT IS REFUSED, NAMING ITS KEY.
 *
 * Each of these has two readings, and resolving it by precedence is how a coil
 * set ends up carrying a current nobody chose -- the reason Current beside
 * CurrentDensity is refused. The multiplier is required for the sharper version
 * of that reason: a default of 1 wires an anti-series pair in series.
 */
BOOST_AUTO_TEST_CASE( an_ambiguous_circuit_is_refused_naming_its_key )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e )
			{
				if ( e.getKey() != key )
					BOOST_TEST_MESSAGE( "refused at " << e.getKey() << ", wanted " << key );
				return e.getKey() == key;
			} );
	};
	std::string const both = coilBlock( "PU", 0.8 ) + coilBlock( "PL", -0.8 );
	auto const circuit = []( std::string const & body )
	{
		return "[[circuits]]\nName = \"P\"\nCurrent = 1.0e5\n" + body;
	};
	std::string const members =
		"Coils = [ { Name = \"PU\", Multiplier = 1.0 }, { Name = \"PL\", Multiplier = 1.0 } ]\n";

	// A member that names its own current, total or density, or its own Free.
	refuses( withCircuit( coilBlock( "PU", 0.8, "Current = 1.0\n" ) + coilBlock( "PL", -0.8 ),
	                      circuit( members ) ), "coils[0].Current" );
	refuses( withCircuit( coilBlock( "PU", 0.8 ) + coilBlock( "PL", -0.8, "CurrentDensity = 1.0\n" ),
	                      circuit( members ) ), "coils[1].CurrentDensity" );
	refuses( withCircuit( coilBlock( "PU", 0.8, "Free = true\n" ) + coilBlock( "PL", -0.8 ),
	                      circuit( members ) ), "coils[0].Free" );

	// The multiplier: absent, zero, and a member with an unknown key.
	refuses( withCircuit( both, circuit( "Coils = [ { Name = \"PU\" }, { Name = \"PL\", Multiplier = 1.0 } ]\n" ) ),
	         "circuits[0].Coils[0].Multiplier" );
	refuses( withCircuit( both, circuit( "Coils = [ { Name = \"PU\", Multiplier = 0.0 }, { Name = \"PL\", Multiplier = 1.0 } ]\n" ) ),
	         "circuits[0].Coils[0].Multiplier" );
	refuses( withCircuit( both, circuit( "Coils = [ { Name = \"PU\", Multiplier = 1.0, Turns = 3 }, { Name = \"PL\", Multiplier = 1.0 } ]\n" ) ),
	         "circuits[0].Coils[0].Turns" );

	// The member is not a coil, is two coils, or is in two circuits.
	refuses( withCircuit( both, circuit( "Coils = [ { Name = \"PX\", Multiplier = 1.0 } ]\n" ) ),
	         "circuits[0].Coils[0].Name" );
	refuses( withCircuit( coilBlock( "PU", 0.8 ) + coilBlock( "PU", -0.8 ),
	                      circuit( "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" ) ),
	         "circuits[0].Coils[0].Name" );
	refuses( withCircuit( both, circuit( members )
	                            + "\n[[circuits]]\nName = \"Q\"\nCurrent = 1.0\n"
	                              "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" ),
	         "circuits[1].Coils[0].Name" );

	// The circuit itself: no current, no members, a name used twice.
	refuses( withCircuit( both, "[[circuits]]\nName = \"P\"\n" + members ), "circuits[0].Current" );
	refuses( withCircuit( both, circuit( "Coils = []\n" ) ), "circuits[0].Coils" );
	refuses( withCircuit( coilBlock( "PU", 0.8 ) + coilBlock( "PL", -0.8 ),
	                      circuit( "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" )
	                      + "\n[[circuits]]\nName = \"P\"\nCurrent = 1.0\n"
	                        "Coils = [ { Name = \"PL\", Multiplier = 1.0 } ]\n" ),
	         "circuits[1].Name" );

	// "default" is the output's grouping of the unwired coils, so a supplied
	// circuit may not take it: it would merge with them in the .nc. Any other
	// spelling is an ordinary name.
	refuses( withCircuit( both, "[[circuits]]\nName = \"default\"\nCurrent = 1.0e5\n" + members ),
	         "circuits[0].Name" );
	BOOST_CHECK_NO_THROW( parse( withCircuit( both, "[[circuits]]\nName = \"Default\"\nCurrent = 1.0e5\n" + members ) ) );

	// A member left with no current because no circuit took it is the ordinary
	// refusal, unchanged.
	refuses( withCircuit( both, circuit( "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" ) ),
	         "coils[1].Current" );

	// And [circuits] written as a plain table is not the array it must be.
	refuses( withCircuit( both, "[circuits]\nName = \"P\"\n" ), "circuits" );
}

/*
 * IV-1's ACCEPTANCE: THE CIRCUIT LAYER CANNOT CHANGE A FORWARD ANSWER.
 *
 * tools/freegs4e-benchmark/circuits.py writes each of the seven benchmark
 * machines twice over the same rectangles: flattened, every conductor's total
 * current as examples/machine-*.toml carries it; and circuited, one current per
 * freegs4e Circuit and a signed Multiplier per member, `turns * multiplier`.
 * They must give the same coil set -- every current to a few ulps, the
 * difference being the order of one multiplication, and CoilSet::f() at every
 * conductor's centre likewise.
 *
 * TestTokamak and DIII-D have no Circuit, so their two files are one file and
 * the comparison is trivially exact; MAST, TCV and MAST-U are the three that
 * test anything, and between them they carry an anti-series pair (MAST's P6,
 * MAST-U's P61 and P62), a solenoid inside a circuit (TCV's OH1, whose
 * Multiplier is 0.01 x 100 turns) and twelve circuits.
 */
BOOST_AUTO_TEST_CASE( the_seven_machines_wired_as_circuits_carry_the_same_currents )
{
	auto const read = []( std::string const & path )
	{
		std::ifstream in( path );
		BOOST_TEST_REQUIRE( in.good(), "cannot open " << path );
		return std::string( std::istreambuf_iterator<char>( in ), {} );
	};

	int circuited = 0;
	for ( char const * stem : { "machine-a-testtokamak", "machine-b-ffprime", "machine-c-mast",
	                            "machine-d-tcv", "machine-e-diamagnetic", "machine-f-diiid",
	                            "machine-g-mastu" } )
	{
		std::string const base = meq::test::sourcePath( "tests/unit/circuits/" + std::string( stem ) );
		Configuration const flat = parse( withCircuit( read( base + "-flattened.toml" ), "" ) );
		Configuration const wired = parse( withCircuit( read( base + "-circuited.toml" ), "" ) );

		std::vector<meq::CoilParameters> const & a = flat.getCoils().coils;
		std::vector<meq::CoilParameters> const & b = wired.getCoils().coils;
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		BOOST_TEST( flat.getCoils().circuits.empty() );
		circuited += !wired.getCoils().circuits.empty();

		double worst = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
		{
			BOOST_TEST( a[ i ].name == b[ i ].name );
			BOOST_TEST( a[ i ].centreR == b[ i ].centreR );
			double const scale = std::max( std::abs( a[ i ].current ), 1.0e-300 );
			worst = std::max( worst, std::abs( a[ i ].current - b[ i ].current )/scale );
		}

		std::shared_ptr<meq::CoilSet const> const fa = meq::makeCoilSet( flat.getCoils() );
		std::shared_ptr<meq::CoilSet const> const fb = meq::makeCoilSet( wired.getCoils() );
		double worstF = 0.0;
		for ( meq::CoilParameters const & coil : a )
		{
			double const x = fa->f( coil.centreR, coil.centreZ );
			double const y = fb->f( coil.centreR, coil.centreZ );
			worstF = std::max( worstF, std::abs( x - y )/std::max( std::abs( x ), 1.0e-300 ) );
		}

		std::printf( "  %-24s %2zu conductors, %2zu circuits: currents %.2e, f %.2e relative\n",
		             stem, a.size(), wired.getCoils().circuits.size(), worst, worstF );
		double const ulps = 4.0*std::numeric_limits<double>::epsilon();
		BOOST_TEST( worst <= ulps );
		BOOST_TEST( worstF <= ulps );
	}
	BOOST_TEST( circuited == 3, "MAST, TCV and MAST-U are the machines with circuits" );
}

// ---------------------------------------------------------------------------
// A mirror from a file: [boundary.electrode], SupportShape, AxialEdge, AlignPlasma.
// MR-5.
// ---------------------------------------------------------------------------

namespace
{
	/// The [source] scalars of a normalised, confined, boxed source: a
	/// mirror's, short only of its inner label. No PsiAxis, which the box
	/// refuses: psi_inner starts at the state's flux at the electrode.
	std::string const boxScalars =
		"Normalised = true\n"
		"ConfineToPlasma = true\n"
		"SupportShape = \"box\"\n"
		"AxialEdge = 1.5\n";

	/// A mirror's inner label, and a tokamak's pinned axis at the same point.
	std::string const electrodeTable = "\n[boundary.electrode]\nR = 0.1\nZ = 0.0\n";
	std::string const axisTable = "\n[source.axis]\nR = 0.1\nZ = 0.0\n";
	std::string const limiterTable = "\n[boundary.limiter]\nR = 0.35\nZ = 0.0\n";

	/// The two source types that carry a normalisation, each taking the
	/// [source] scalars as @a head and whatever follows the source -- a
	/// [source.axis], the [boundary] blocks -- as @a tail. Every refusal below
	/// is asserted through BOTH, because a key read by one path and listed by
	/// the other is accepted and ignored on the second (CLAUDE_DRIVER.md,
	/// "A reserved key is only reserved on the paths that call the refusal").
	std::string mhdSource( std::string const & head, std::string const & tail )
	{
		return withSource(
			"[source]\n"
			"Type = \"mhd\"\n"
			"PPrimeFile = \"profiles/pprime.dat\"\n"
			"GGPrimeFile = \"profiles/ggprime.dat\"\n" + head + tail );
	}

	std::string rotatingSource( std::string const & head, std::string const & tail )
	{
		return rotating( head, "", tail );
	}

	using SourceBuilder = std::string ( * )( std::string const &, std::string const & );

	struct NamedBuilder
	{
		char const * name;
		SourceBuilder build;
	};

	std::vector< NamedBuilder > const & normalisedSources()
	{
		static std::vector< NamedBuilder > const builders = {
			{ "mhd", &mhdSource }, { "rotating", &rotatingSource } };
		return builders;
	}

	/// The key a refusal names, or "" if the text parsed.
	std::string refusedKey( std::string const & text )
	{
		try
		{
			parse( text );
		}
		catch ( ConfigError const & e )
		{
			return e.getKey();
		}
		return "";
	}

	/// The whole message of a refusal, or "" if the text parsed -- for the
	/// refusals whose key is shared with a more general one behind it, where
	/// the key alone cannot say which fired.
	std::string refusalMessage( std::string const & text )
	{
		try
		{
			parse( text );
		}
		catch ( ConfigError const & e )
		{
			return e.what();
		}
		return "";
	}

	/// A shipped example's text, its input paths made absolute so that the
	/// text means the same problem away from the file.
	std::string readShipped( std::string const & name )
	{
		std::string const text = meq::test::shippedConfig( "examples/" + name );
		BOOST_TEST_REQUIRE( !text.empty(), "examples/" << name << " is empty" );
		return text;
	}

	/// The shipped mirror with one unique line replaced -- the file a user
	/// would have after one edit, which is what the generator refusals are
	/// about.
	std::string shippedMirrorWith( std::string const & line, std::string const & replacement )
	{
		std::string text = readShipped( "mirror-rotating.toml" );
		std::size_t const at = text.find( "\n" + line + "\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos,
			"examples/mirror-rotating.toml has no line '" << line << "'" );
		BOOST_TEST_REQUIRE( text.find( "\n" + line + "\n", at + 1 ) == std::string::npos,
			"examples/mirror-rotating.toml has the line '" << line << "' twice" );
		text.replace( at + 1, line.size(), replacement );
		return text;
	}
}

BOOST_AUTO_TEST_SUITE( mirror_keys )

/// THE SUITE'S MIRRORS ARE THE SHIPPED ONES AT THE SUITE'S RESOLUTION.
/// tests/data/mirror-*.toml are what every test that runs a mirror reads, at
/// k = 2 and PlasmaSize 0.1; the shipped examples reach 5e-7 in their labels
/// at a finer PlasmaSize (M-498). Comments aside,
/// with each data path written from its own directory, the two differ in
/// PolynomialDegree and PlasmaSize and in nothing else.
BOOST_AUTO_TEST_CASE( the_fixture_mirrors_are_the_shipped_ones_but_for_resolution )
{
	auto lines = []( std::string const & relative, bool fixture )
	{
		std::ifstream file( meq::test::sourcePath( relative ) );
		BOOST_TEST_REQUIRE( static_cast< bool >( file ), relative );
		std::vector< std::string > out;
		std::string line;
		while ( std::getline( file, line ) )
		{
			if ( line.empty() || line[ 0 ] == '#' || line.rfind( "PolynomialDegree = ", 0 ) == 0
			     || line.rfind( "PlasmaSize = ", 0 ) == 0 )
				continue;
			if ( fixture )
			{
				for ( std::string const from : { std::string( "\"../../tools/" ), std::string( "\"../../examples/" ) } )
				{
					std::size_t const at = line.find( from );
					if ( at != std::string::npos )
						line.replace( at, from.size(), from == "\"../../tools/" ? "\"../tools/" : "\"" );
				}
			}
			out.push_back( line );
		}
		return out;
	};
	for ( char const * name : { "mirror-rotating.toml", "mirror-three-species.toml" } )
	{
		std::vector< std::string > const shipped = lines( std::string( "examples/" ) + name, false );
		std::vector< std::string > const fixture = lines( std::string( "tests/data/" ) + name, true );
		BOOST_TEST( shipped.size() == fixture.size(), name );
		for ( std::size_t i = 0; i < std::min( shipped.size(), fixture.size() ); ++i )
			BOOST_TEST( shipped[ i ] == fixture[ i ], name << ": the fixture has drifted from the shipped file" );
		meq::Configuration const s( meq::test::sourcePath( std::string( "examples/" ) + name ) );
		meq::Configuration const f( meq::test::sourcePath( std::string( "tests/data/" ) + name ) );
		BOOST_TEST( f.getDiscretisation().polynomialDegree == 2, name );
		BOOST_TEST( s.getDiscretisation().polynomialDegree >= f.getDiscretisation().polynomialDegree, name );
	}
}

/// THE SHIPPED MIRROR PARSES TO THE PROBLEM IT CLAIMS TO POSE, and the two new
/// numbers accept an integer node -- the asFloat() trap, which is what a user
/// writing `AxialEdge = 2` meets first.
BOOST_AUTO_TEST_CASE( a_mirror_parses )
{
	meq::Configuration const shipped( ( examplesDirectory() / "mirror-rotating.toml" ).string() );
	meq::SourceConfig const & s = shipped.getSource();
	BOOST_TEST( ( s.type == meq::SourceType::Rotating ) );
	BOOST_TEST( s.isNormalised() );
	BOOST_TEST( s.confinesToPlasma() );
	BOOST_TEST( s.supportIsBox() );
	BOOST_TEST( s.axialEdge == 1.5 );
	BOOST_TEST( s.axisPoint.given );
	BOOST_TEST( s.axisPoint.radius == 0.1 );
	BOOST_TEST( s.axisPoint.z == 0.0 );
	BOOST_TEST( s.plasmaCurrent() == 0.0 );
	BOOST_TEST( s.getRotating().referenceRadius == 0.213 );
	BOOST_TEST( s.getRotating().species.size() == 2u );
	BOOST_TEST( s.getRotating().species[ 1 ].neutralising );

	meq::BoundaryConfig const & b = shipped.getBoundary();
	BOOST_TEST( b.limiter.given );
	BOOST_TEST( b.limiter.radius == 0.35 );
	BOOST_TEST( b.limiter.z == 0.0 );
	BOOST_TEST( b.limiter.surfaceAttribute == 0 );
	BOOST_TEST( !b.xpoint.given );
	BOOST_TEST( b.exterior.given );
	BOOST_TEST( b.exterior.radius == 3.0 );
	BOOST_TEST( b.exterior.modes == 32 );

	BOOST_TEST( ( shipped.getConductors().model == meq::ConductorModel::Filament ) );
	BOOST_TEST_REQUIRE( shipped.getCoils().coils.size() == 2u );
	for ( meq::CoilParameters const & coil : shipped.getCoils().coils )
	{
		BOOST_TEST( coil.filamentsR == 1 );
		BOOST_TEST( coil.filamentsZ == 10 );
	}
	BOOST_TEST( shipped.getCoils().coils[ 0 ].centreZ == -1.5 );
	BOOST_TEST( shipped.getCoils().coils[ 1 ].centreZ == 1.5 );

	meq::MeshGeneratorConfig const & g = shipped.getMesh().generate;
	BOOST_TEST( g.given );
	BOOST_TEST( g.alignPlasma );
	BOOST_TEST( g.plasmaZMin == -1.5 );
	BOOST_TEST( g.plasmaZMax == 1.5 );

	// Integer nodes, read as the numbers they are.
	for ( NamedBuilder const & source : normalisedSources() )
	{
		std::string const integers =
			"Normalised = true\nConfineToPlasma = true\n"
			"SupportShape = \"box\"\nAxialEdge = 2\n";
		meq::Configuration const c = parse( source.build( integers,
			"\n[boundary.electrode]\nR = 1\nZ = 0\n" + limiterTable ) );
		BOOST_TEST( c.getSource().axialEdge == 2.0, source.name );
		BOOST_TEST( c.getSource().axisPoint.radius == 1.0, source.name );
		BOOST_TEST( c.getSource().axisPoint.z == 0.0, source.name );
		BOOST_TEST( !c.getSource().throatWarningRatio, source.name );
		// The throat's warning threshold, an integer node read as a number.
		meq::Configuration const t = parse( source.build( integers + "ThroatWarningRatio = 1\n",
			"\n[boundary.electrode]\nR = 1\nZ = 0\n" + limiterTable ) );
		BOOST_TEST( t.getSource().throatWarningRatio.value_or( 0.0 ) == 1.0, source.name );
	}

	// "one-sided" spelled out is the default, and parses beside nothing else.
	for ( NamedBuilder const & source : normalisedSources() )
	{
		meq::Configuration const c = parse( source.build(
			"Normalised = true\nPsiAxis = 1.0\nSupportShape = \"one-sided\"\n", "" ) );
		BOOST_TEST( !c.getSource().supportIsBox(), source.name );
		BOOST_TEST( !c.getSource().axisPoint.given, source.name );
	}

	// Both shipped mirrors give no stabilisation key, so they run at the
	// mirror's default -- which is what RotatingMirrorDriver holds the
	// library fixtures, built at the same numbers, against.
	for ( char const * name : { "mirror-rotating.toml", "mirror-three-species.toml" } )
	{
		meq::Configuration const c( ( examplesDirectory() / name ).string() );
		BOOST_TEST( ( c.getDiscretisation().tauScaling == TauScalingType::Diffusion ), name );
		BOOST_TEST( c.getDiscretisation().tau == meq::MirrorStabilisation::tau0, name );
		BOOST_TEST( c.getDiscretisation().tauFloorRadius == meq::MirrorStabilisation::floorRadius, name );
	}
}

/// A BOX SUPPORT DEFAULTS TO THE MIRROR'S STABILISATION, meq::MirrorStabilisation:
/// TauScaling "diffusion" at its tau0 and floor, each key the file gives taking
/// precedence. Tau WITHOUT TauScaling is refused beside the box, since it would
/// be tau0 in m^-1 by the box's default and a constant tau in m^-2 by every
/// other run's; "diffusion" alone takes the mirror's tau0 and "constant" alone
/// the constant 1.0. The same keys beside a one-sided support mean what they
/// always did, and that is asserted too, on both source types that carry a
/// support. MEASUREMENTS.md M-293 chose the two numbers, which are
/// pinned here so that moving them is a decision and not an accident.
BOOST_AUTO_TEST_CASE( a_box_support_defaults_to_the_mirrors_stabilisation )
{
	BOOST_TEST( meq::MirrorStabilisation::tau0 == 3.0,
		"the mirror's tau0 is not M-293's 3 m^-1: re-measure the mirror suites at the new value" );
	BOOST_TEST( meq::MirrorStabilisation::floorRadius == 0.1,
		"the mirror's floor is not M-293's 0.1 m: re-measure the mirror suites at the new value" );
	BOOST_TEST( meq::DiscretisationConfig().tauFloorRadius == meq::MirrorStabilisation::floorRadius );

	auto withDiscretisation = []( std::string text, std::string const & lines )
	{
		std::string const degree = "PolynomialDegree = 2\n";
		std::size_t const at = text.find( degree );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.insert( at + degree.size(), lines );
		return text;
	};
	std::string const oneSided = "Normalised = true\nPsiAxis = 1.0\n";

	struct Accepted
	{
		char const * lines;
		TauScalingType scaling;
		double tau;
		double floor;
	};
	double const tau0 = meq::MirrorStabilisation::tau0;
	double const floor = meq::MirrorStabilisation::floorRadius;
	for ( NamedBuilder const & source : normalisedSources() )
	{
		std::string const box = source.build( boxScalars, electrodeTable + limiterTable );
		for ( Accepted const & a : {
			Accepted{ "", TauScalingType::Diffusion, tau0, floor },
			Accepted{ "TauFloorRadius = 0.05\n", TauScalingType::Diffusion, tau0, 0.05 },
			Accepted{ "TauScaling = \"diffusion\"\n", TauScalingType::Diffusion, tau0, floor },
			Accepted{ "TauScaling = \"diffusion\"\nTau = 5\n", TauScalingType::Diffusion, 5.0, floor },
			Accepted{ "TauScaling = \"diffusion\"\nTau = 1.0\nTauFloorRadius = 0.2\n",
			          TauScalingType::Diffusion, 1.0, 0.2 },
			Accepted{ "TauScaling = \"constant\"\n", TauScalingType::Constant, 1.0, floor },
			Accepted{ "TauScaling = \"constant\"\nTau = 2.0\n", TauScalingType::Constant, 2.0, floor } } )
		{
			meq::DiscretisationConfig const d = parse( withDiscretisation( box, a.lines ) ).getDiscretisation();
			BOOST_TEST( ( d.tauScaling == a.scaling ), source.name << ", box, '" << a.lines << "'" );
			BOOST_TEST( d.tau == a.tau, source.name << ", box, '" << a.lines << "'" );
			BOOST_TEST( d.tauFloorRadius == a.floor, source.name << ", box, '" << a.lines << "'" );
		}

		for ( std::string const bad : { "Tau = 3.0\n", "Tau = 1.0\n", "Tau = 3\nTauFloorRadius = 0.1\n" } )
			BOOST_TEST( refusedKey( withDiscretisation( box, bad ) ) == "discretisation.Tau",
				source.name << ", box, '" << bad << "'" );
		BOOST_TEST( refusalMessage( withDiscretisation( box, "Tau = 3.0\n" ) ).find( "TauScaling" )
		            != std::string::npos, source.name );
		for ( std::string const bad : { "TauScaling = \"constant\"\nTauFloorRadius = 0.1\n",
		                                "TauFloorRadius = 0.0\n", "TauFloorRadius = -0.1\n" } )
			BOOST_TEST( refusedKey( withDiscretisation( box, bad ) ) == "discretisation.TauFloorRadius",
				source.name << ", box, '" << bad << "'" );

		// Beside a one-sided support nothing moves: constant tau = 1, and Tau
		// alone a constant.
		std::string const tokamak = source.build( oneSided, "" );
		meq::DiscretisationConfig const plain = parse( tokamak ).getDiscretisation();
		BOOST_TEST( ( plain.tauScaling == TauScalingType::Constant ), source.name );
		BOOST_TEST( plain.tau == 1.0, source.name );
		meq::DiscretisationConfig const given = parse( withDiscretisation( tokamak, "Tau = 3.0\n" ) )
			.getDiscretisation();
		BOOST_TEST( ( given.tauScaling == TauScalingType::Constant ), source.name );
		BOOST_TEST( given.tau == 3.0, source.name );
		BOOST_TEST( parse( withDiscretisation( tokamak, "TauScaling = \"diffusion\"\n" ) )
		            .getDiscretisation().tau == 1.0, source.name );
		BOOST_TEST( refusedKey( withDiscretisation( tokamak, "TauFloorRadius = 0.1\n" ) )
		            == "discretisation.TauFloorRadius", source.name );
	}
}

/// [discretisation] CutRule: the exact cut rule at the plasma edge, TRUE BY
/// DEFAULT WHEREVER THE PLASMA HAS AN EDGE TO CUT -- a box support, and a
/// normalised source confined to the plasma on a one-sided support, which the
/// driver solves with no sweeps (EDGE-NEWTON-PLAN.md CE-5) -- false where the
/// source is not confined, and refused there, naming why. Each on both source
/// types that carry a support, for the reserved-key trap's reason. The shipped
/// mirrors and confined tokamaks take the default. (Its refusal under --device
/// is the driver's: RotatingMirror's device suite.)
BOOST_AUTO_TEST_CASE( the_cut_rule_defaults_true_wherever_the_plasma_has_an_edge_and_is_refused_elsewhere )
{
	auto withDiscretisation = []( std::string text, std::string const & lines )
	{
		std::string const degree = "PolynomialDegree = 2\n";
		std::size_t const at = text.find( degree );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.insert( at + degree.size(), lines );
		return text;
	};
	std::string const oneSided = "Normalised = true\nPsiAxis = 1.0\n";
	for ( NamedBuilder const & source : normalisedSources() )
	{
		std::string const box = source.build( boxScalars, electrodeTable + limiterTable );
		BOOST_TEST( parse( box ).getDiscretisation().cutRule, source.name << ": a box's default" );
		BOOST_TEST( parse( withDiscretisation( box, "CutRule = true\n" ) ).getDiscretisation().cutRule, source.name );
		BOOST_TEST( !parse( withDiscretisation( box, "CutRule = false\n" ) ).getDiscretisation().cutRule,
		            source.name );

		std::string const confined = source.build( oneSided + "ConfineToPlasma = true\n", "" );
		BOOST_TEST( parse( confined ).getDiscretisation().cutRule, source.name << ": a confined one-sided default" );
		BOOST_TEST( parse( withDiscretisation( confined, "CutRule = true\n" ) ).getDiscretisation().cutRule,
		            source.name );
		BOOST_TEST( !parse( withDiscretisation( confined, "CutRule = false\n" ) ).getDiscretisation().cutRule,
		            source.name );

		std::string const tokamak = source.build( oneSided, "" );
		BOOST_TEST( !parse( tokamak ).getDiscretisation().cutRule, source.name << ": an unconfined default" );
		BOOST_TEST( !parse( withDiscretisation( tokamak, "CutRule = false\n" ) ).getDiscretisation().cutRule,
		            source.name );
		BOOST_TEST( refusedKey( withDiscretisation( tokamak, "CutRule = true\n" ) ) == "discretisation.CutRule",
		            source.name );
		BOOST_TEST( refusalMessage( withDiscretisation( tokamak, "CutRule = true\n" ) ).find( "no edge to cut" )
		            != std::string::npos, source.name );
		BOOST_TEST( refusedKey( withDiscretisation( box, "CutRule = 1\n" ) ) == "discretisation.CutRule",
		            source.name << ": a number is not a boolean" );

		// The following tau beside the cut rule: read at the box's default,
		// which it leaves on, and beside CutRule = false.
		Configuration const following = parse( withDiscretisation( box, "TauFollowsReaction = 10\n" ) );
		BOOST_TEST( following.getDiscretisation().tauFollowsReaction == 10.0, source.name );
		BOOST_TEST( following.getDiscretisation().cutRule, source.name );
		BOOST_TEST( parse( withDiscretisation( box, "CutRule = false\nTauFollowsReaction = 10\n" ) )
		            .getDiscretisation().tauFollowsReaction == 10.0, source.name );
	}
	for ( char const * name : { "mirror-rotating.toml", "mirror-three-species.toml" } )
		BOOST_TEST( meq::Configuration( ( examplesDirectory() / name ).string() ).getDiscretisation().cutRule, name );
}

/// EVERY MIRROR KEY IS REFUSED, WITH ITS OWN KEY NAMED, ON BOTH SOURCE TYPES
/// THAT CAN CARRY IT -- the pairing, not the refusal, is the assertion -- and
/// is an unknown key on the two that cannot.
BOOST_AUTO_TEST_CASE( the_mirror_keys_are_refused_on_every_source_that_could_carry_them )
{
	// A one-sided support needs its PsiAxis and a box refuses one, so the two
	// heads differ by it.
	std::string const normalisedOnly = "Normalised = true\nPsiAxis = 5.6e-3\n";
	std::string const boxNormalised = "Normalised = true\n";
	std::string const boxed = boxNormalised + "ConfineToPlasma = true\nSupportShape = \"box\"\n";

	struct Refusal
	{
		char const * what;
		std::string head;
		std::string tail;
		char const * key;
	};

	std::vector< Refusal > const refusals = {
		{ "[source.axis] without Normalised", "", axisTable, "source.axis.R" },
		{ "SupportShape without Normalised", "SupportShape = \"box\"\n", "", "source.SupportShape" },
		{ "AxialEdge without Normalised", "AxialEdge = 1.5\n", "", "source.AxialEdge" },
		{ "box without ConfineToPlasma",
		  boxNormalised + "SupportShape = \"box\"\nAxialEdge = 1.5\n", electrodeTable,
		  "source.SupportShape" },
		{ "box without AxialEdge", boxed, electrodeTable, "source.AxialEdge" },
		{ "AxialEdge = 0", boxed + "AxialEdge = 0\n", electrodeTable, "source.AxialEdge" },
		{ "AxialEdge = -1", boxed + "AxialEdge = -1\n", electrodeTable, "source.AxialEdge" },
		{ "AxialEdge = inf", boxed + "AxialEdge = inf\n", electrodeTable, "source.AxialEdge" },
		{ "AxialEdge without box", normalisedOnly + "ConfineToPlasma = true\nAxialEdge = 1.5\n",
		  axisTable, "source.AxialEdge" },
		{ "ThroatWarningRatio without Normalised", "ThroatWarningRatio = 0.1\n", "", "source.ThroatWarningRatio" },
		{ "ThroatWarningRatio without box", normalisedOnly + "ConfineToPlasma = true\nThroatWarningRatio = 0.1\n",
		  axisTable, "source.ThroatWarningRatio" },
		{ "ThroatWarningRatio = 0", boxScalars + "ThroatWarningRatio = 0\n", electrodeTable + limiterTable,
		  "source.ThroatWarningRatio" },
		{ "ThroatWarningRatio = -1", boxScalars + "ThroatWarningRatio = -1\n", electrodeTable + limiterTable,
		  "source.ThroatWarningRatio" },
		{ "a misspelt SupportShape",
		  normalisedOnly + "ConfineToPlasma = true\nSupportShape = \"Box\"\n", "",
		  "source.SupportShape" },
		{ "box without [boundary.electrode]", boxScalars, limiterTable, "boundary.electrode.R" },
		{ "box with PsiAxis", boxScalars + "PsiAxis = 5.6e-3\n", electrodeTable + limiterTable,
		  "source.PsiAxis" },
		{ "box with [source.axis]", boxScalars, axisTable + limiterTable, "source.axis" },
		{ "box with [source.axis] and [boundary.electrode]", boxScalars,
		  axisTable + electrodeTable + limiterTable, "source.axis" },
		{ "[boundary.electrode] without the box", normalisedOnly, electrodeTable + limiterTable,
		  "boundary.electrode.R" },
		{ "[boundary.electrode] R only", boxScalars, "\n[boundary.electrode]\nR = 0.1\n" + limiterTable,
		  "boundary.electrode.Z" },
		{ "[boundary.electrode] Z only", boxScalars, "\n[boundary.electrode]\nZ = 0.0\n" + limiterTable,
		  "boundary.electrode.R" },
		{ "[boundary.electrode] R = 0", boxScalars,
		  "\n[boundary.electrode]\nR = 0\nZ = 0.0\n" + limiterTable, "boundary.electrode.R" },
		{ "[boundary.electrode] Z = nan", boxScalars,
		  "\n[boundary.electrode]\nR = 0.1\nZ = nan\n" + limiterTable, "boundary.electrode.Z" },
		{ "a [source] key written under [boundary.electrode]", boxScalars,
		  "\n[boundary.electrode]\nR = 0.1\nZ = 0.0\nAxialEdge = 1.5\n" + limiterTable,
		  "boundary.electrode.AxialEdge" },
		{ "box with ExcludeAttributes", boxScalars + "ExcludeAttributes = [ 30 ]\n",
		  electrodeTable, "source.ExcludeAttributes" },
		{ "box with PlasmaCurrent", boxScalars + "PlasmaCurrent = 1.0e5\n", electrodeTable,
		  "source.PlasmaCurrent" },
		{ "[source.axis] R only", normalisedOnly, "\n[source.axis]\nR = 0.1\n", "source.axis.Z" },
		{ "[source.axis] Z only", normalisedOnly, "\n[source.axis]\nZ = 0.0\n", "source.axis.R" },
		{ "[source.axis] R = 0", normalisedOnly, "\n[source.axis]\nR = 0\nZ = 0.0\n",
		  "source.axis.R" },
		{ "[source.axis] Z = nan", normalisedOnly, "\n[source.axis]\nR = 0.1\nZ = nan\n",
		  "source.axis.Z" },
		{ "a [source] key written under [source.axis]", normalisedOnly,
		  "\n[source.axis]\nR = 0.1\nZ = 0.0\nAxialEdge = 1.5\n", "source.axis.AxialEdge" } };

	for ( Refusal const & r : refusals )
		for ( NamedBuilder const & source : normalisedSources() )
		{
			std::string const key = refusedKey( source.build( r.head, r.tail ) );
			BOOST_TEST( key == r.key,
				source.name << ", " << r.what << ": refused at '" << key
				<< "' where the refusal belongs at '" << r.key << "'"
				<< ( key.empty() ? " -- it PARSED" : "" ) );
		}

	// Without its own refusal a box with no AxialEdge would still be refused
	// at the same key, by getFloat()'s "is required" -- so the message is what
	// says the box's reason was given.
	for ( NamedBuilder const & source : normalisedSources() )
		BOOST_TEST( refusalMessage( source.build( boxed, electrodeTable ) ).find( "throat" )
		            != std::string::npos, source.name );

	// THE q-DRIVEN LOOP IS mhd'S ALONE, so this one has no pair.
	{
		std::string const text = withSource(
			"[source]\nType = \"mhd\"\nPPrimeFile = \"p.dat\"\n"
			"SafetyFactorFile = \"q.dat\"\nR0B0 = 1.0\n"
			+ boxScalars + electrodeTable + limiterTable );
		BOOST_TEST( refusedKey( text ) == "source.SafetyFactorFile" );
	}

	// AND ON THE TWO SOURCE TYPES WITH NO NORMALISATION, THEY ARE NOT KEYS.
	std::string const solovievHead = "[source]\nType = \"soloviev\"\nA = -0.52\n";
	std::string const manufacturedHead =
		"[source]\nType = \"manufactured\"\nR0 = -0.5\nKr = 3.6\nKz = 1.15\n";
	for ( std::string const & head : { solovievHead, manufacturedHead } )
	{
		BOOST_TEST( refusedKey( withSource( head + axisTable ) ) == "source.axis" );
		BOOST_TEST( refusedKey( withSource( head + electrodeTable ) ) == "boundary.electrode.R" );
		BOOST_TEST( refusedKey( withSource( head + "SupportShape = \"box\"\n" ) )
		            == "source.SupportShape" );
		BOOST_TEST( refusedKey( withSource( head + "AxialEdge = 1.5\n" ) )
		            == "source.AxialEdge" );
	}
}

/// THE LABELS AGAINST THE [boundary] BLOCKS: the box's inner label is the
/// electrode and its outer label the limiter POINT, never a found contact or an
/// X-point, and the two labels may not be one point. A prescribed axis WITHOUT
/// the box -- MR-2's tokamak use, [source.axis] -- composes with either.
BOOST_AUTO_TEST_CASE( the_mirrors_labels_compose_with_the_boundary_blocks )
{
	std::string const tokamakAxis = "Normalised = true\nPsiAxis = 5.6e-3\n";
	for ( NamedBuilder const & source : normalisedSources() )
	{
		std::string const name = source.name;
		BOOST_TEST( refusedKey( source.build( boxScalars, electrodeTable ) ) == "boundary.limiter.R",
		            name << ": the box without [boundary.limiter]" );
		BOOST_TEST( refusedKey( source.build( boxScalars,
			electrodeTable + "\n[boundary.limiter]\nSurfaceAttribute = 20\n" ) )
			== "boundary.limiter.SurfaceAttribute", name << ": the box with a limiter surface" );
		BOOST_TEST( refusedKey( source.build( boxScalars,
			electrodeTable + limiterTable + "\n[boundary.xpoint]\nR = 0.5\nZ = -1.0\n" ) )
			== "boundary.xpoint.R", name << ": the box with an X-point" );
		// The limiter pairing would refuse it at the same key; the message is
		// what says it was the box's refusal.
		BOOST_TEST( refusalMessage( source.build( boxScalars,
			electrodeTable + limiterTable + "\n[boundary.xpoint]\nR = 0.5\nZ = -1.0\n" ) )
			.find( "SupportShape" ) != std::string::npos, name );
		BOOST_TEST( refusedKey( source.build( boxScalars,
			electrodeTable + "\n[boundary.limiter]\nR = 0.1\nZ = 0.0\n" ) )
			== "boundary.electrode.R", name << ": both labels at one point, boxed" );
		BOOST_TEST( refusedKey( source.build( tokamakAxis,
			axisTable + "\n[boundary.limiter]\nR = 0.1\nZ = 0.0\n" ) )
			== "boundary.limiter.R", name << ": both labels at one point, unboxed" );

		BOOST_TEST( refusedKey( source.build( boxScalars, electrodeTable + limiterTable ) ).empty(),
		            name << ": the mirror itself" );
		BOOST_TEST( refusedKey( source.build( tokamakAxis, axisTable + limiterTable ) ).empty(),
		            name << ": a prescribed axis with a limiter, no box" );
		BOOST_TEST( refusedKey( source.build( tokamakAxis,
			axisTable + "\n[boundary.xpoint]\nR = 0.5\nZ = -1.0\n" ) ).empty(),
			name << ": a prescribed axis with an X-point, no box" );
	}
}

/// WHAT THE BOX HAS NO STATE FOR: the closed family's four sizes have no
/// closed surface to size -- FluxSurfaces itself is the mirror's open lines
/// (PY-5), sized by its own keys; the X-point border's own controls have no
/// X-point.
BOOST_AUTO_TEST_CASE( the_box_refuses_what_it_has_no_state_for )
{
	struct Case
	{
		char const * what;
		std::string after;
		char const * key;  ///< "" for accepted
	};
	std::vector< Case > const cases = {
		{ "FluxSurfaces", "\n[output]\nFluxSurfaces = true\n", "" },
		{ "FluxSurfaceCount", "\n[output]\nFluxSurfaceCount = 8\n", "output.FluxSurfaceCount" },
		{ "FluxAngleCount", "\n[output]\nFluxAngleCount = 8\n", "output.FluxAngleCount" },
		{ "FluxInnerCut", "\n[output]\nFluxInnerCut = 0.1\n", "output.FluxInnerCut" },
		{ "FluxOuterCut", "\n[output]\nFluxOuterCut = 0.9\n", "output.FluxOuterCut" },
		{ "the mirror's four", "\n[output]\nFluxSurfaces = true\nMirrorLineCount = 7\n"
		  "MirrorNodeCount = 9\nMirrorStatusTolerance = 1.0e-4\n", "" },
		{ "MirrorLineCount = 1", "\n[output]\nMirrorLineCount = 1\n", "output.MirrorLineCount" },
		{ "MirrorNodeCount = -1", "\n[output]\nMirrorNodeCount = -1\n", "output.MirrorNodeCount" },
		{ "MirrorNodeCount = 1", "\n[output]\nMirrorNodeCount = 1\n", "output.MirrorNodeCount" },
		{ "MirrorNodeCount = 8", "\n[output]\nMirrorNodeCount = 8\n", "output.MirrorNodeCount" },
		{ "MirrorNodeCount = 3", "\n[output]\nMirrorNodeCount = 3\n", "" },
		{ "MirrorBandPsiNodes = 17", "\n[output]\nMirrorBandPsiNodes = 17\nMirrorBandSigmaNodes = 33\n", "" },
		{ "MirrorBandPsiNodes = 2", "\n[output]\nMirrorBandPsiNodes = 2\n", "output.MirrorBandPsiNodes" },
		{ "MirrorBandSigmaNodes = -1", "\n[output]\nMirrorBandSigmaNodes = -1\n",
		  "output.MirrorBandSigmaNodes" },
		{ "the ladder's start and cap", "\n[output]\nMirrorBandStartNodes = 5\nMirrorBandMaxNodes = 129\n", "" },
		{ "MirrorBandStartNodes = 2", "\n[output]\nMirrorBandStartNodes = 2\n", "output.MirrorBandStartNodes" },
		{ "MirrorBandMaxNodes below the default start", "\n[output]\nMirrorBandMaxNodes = 5\n",
		  "output.MirrorBandMaxNodes" },
		{ "MirrorBandMaxNodes below its start", "\n[output]\nMirrorBandStartNodes = 17\nMirrorBandMaxNodes = 9\n",
		  "output.MirrorBandMaxNodes" },
		{ "the band's Newton keys", "\n[output]\nMirrorBandWarmStart = true\nMirrorBandNewtonKrylov = false\n"
		  "MirrorBandKrylovIterations = 20\n", "" },
		{ "MirrorBandKrylovIterations = -1", "\n[output]\nMirrorBandKrylovIterations = -1\n",
		  "output.MirrorBandKrylovIterations" },
		{ "MirrorBandPsiBasis = elements", "\n[output]\nMirrorBandPsiBasis = \"elements\"\n", "" },
		{ "MirrorBandPsiBasis = chebyshev", "\n[output]\nMirrorBandPsiBasis = \"chebyshev\"\n", "" },
		{ "MirrorBandPsiBasis = spline", "\n[output]\nMirrorBandPsiBasis = \"spline\"\n",
		  "output.MirrorBandPsiBasis" },
		{ "MirrorBandPsiEdges", "\n[output]\nMirrorBandPsiEdges = [ 0.25, 0.5 ]\n", "" },
		{ "MirrorBandPsiEdges descending", "\n[output]\nMirrorBandPsiEdges = [ 0.5, 0.25 ]\n",
		  "output.MirrorBandPsiEdges" },
		{ "MirrorBandPsiEdges twice at one flux", "\n[output]\nMirrorBandPsiEdges = [ 0.5, 0.5 ]\n",
		  "output.MirrorBandPsiEdges" },
		{ "MirrorBandPsiEdges on the inner edge", "\n[output]\nMirrorBandPsiEdges = [ 0.0, 0.5 ]\n",
		  "output.MirrorBandPsiEdges" },
		{ "MirrorBandPsiEdges on the outer edge", "\n[output]\nMirrorBandPsiEdges = [ 0.5, 1 ]\n",
		  "output.MirrorBandPsiEdges" },
		{ "MirrorBandPsiEdges beside one domain", "\n[output]\nMirrorBandPsiBasis = \"chebyshev\"\n"
		  "MirrorBandPsiEdges = [ 0.5 ]\n", "output.MirrorBandPsiEdges" },
		{ "MirrorBandEdge = 0.08, retired", "\n[output]\nMirrorBandEdge = 0.08\n", "output.MirrorBandEdge" },
		{ "MirrorBandEdge = 0, retired", "\n[output]\nMirrorBandEdge = 0\n", "output.MirrorBandEdge" },
		{ "MirrorStatusTolerance < 0", "\n[output]\nMirrorStatusTolerance = -1.0e-3\n",
		  "output.MirrorStatusTolerance" },
		{ "MirrorStatusTolerance = 1", "\n[output]\nMirrorStatusTolerance = 1.0\n",
		  "output.MirrorStatusTolerance" },
		{ "MirrorStatusTolerance = 0", "\n[output]\nMirrorStatusTolerance = 0.0\n", "" },
		{ "UpDownSymmetry", "\n[solver]\nUpDownSymmetry = true\n", "solver.UpDownSymmetry" },
		{ "TopologyRetry", "\n[solver]\nTopologyRetry = 1\n", "solver.TopologyRetry" },
		{ "BorderRegularisation", "\n[solver]\nBorderRegularisation = 1.0e-3\n",
		  "solver.BorderRegularisation" },
		{ "[inverse]", "\n[[inverse.isoflux]]\nR1 = 0.3\nZ1 = 0.0\nR2 = 0.3\nZ2 = 1.0\n",
		  "inverse.isoflux" } };

	for ( Case const & c : cases )
		for ( NamedBuilder const & source : normalisedSources() )
		{
			std::string const key = refusedKey( source.build( boxScalars,
				electrodeTable + limiterTable + c.after ) );
			BOOST_TEST( key == c.key, source.name << ", " << c.what << ": '" << key
			            << "' where '" << c.key << "' was expected" );
		}

	// The basis the box's band takes in psi.
	for ( NamedBuilder const & source : normalisedSources() )
	{
		BOOST_TEST( parse( source.build( boxScalars, electrodeTable + limiterTable
			+ "\n[output]\nMirrorBandPsiBasis = \"elements\"\n" ) ).getOutput().mirrorBandPsiElements, source.name );
		BOOST_TEST( !parse( source.build( boxScalars, electrodeTable + limiterTable
			+ "\n[output]\nMirrorBandPsiBasis = \"chebyshev\"\n" ) ).getOutput().mirrorBandPsiElements, source.name );
		// Its edges, which ask for elements by themselves.
		Configuration const edged = parse( source.build( boxScalars, electrodeTable + limiterTable
			+ "\n[output]\nMirrorBandPsiEdges = [ 0.25, 0.5 ]\n" ) );
		BOOST_TEST( edged.getOutput().mirrorBandPsiElements, source.name );
		BOOST_TEST( edged.getOutput().mirrorBandPsiEdges == std::vector<double>( { 0.25, 0.5 } ),
		            boost::test_tools::per_element() );
	}

	// [inverse] has its own refusals at the same key behind this one -- no
	// Free current here -- so the message is what says the box refused it.
	for ( NamedBuilder const & source : normalisedSources() )
		BOOST_TEST( refusalMessage( source.build( boxScalars, electrodeTable + limiterTable
			+ "\n[[inverse.isoflux]]\nR1 = 0.3\nZ1 = 0.0\nR2 = 0.3\nZ2 = 1.0\n" ) )
			.find( "SupportShape" ) != std::string::npos, source.name );

	// The controls refused beside the box stay legal beside an X-point, where
	// the driver applies them: the refusal is about the box, not the keys.
	BOOST_TEST( refusedKey( rotatingSource( "Normalised = true\nPsiAxis = 1.0\n",
		"\n[boundary.xpoint]\nR = 0.5\nZ = -1.0\n[solver]\nTopologyRetry = 1\n" ) ).empty() );
}

/*
 * [conductors] UpDownSymmetric: THE COIL SET MARKED ITS OWN IMAGE ABOUT z = 0,
 * which makes B along a mirror's lines even. The mark is checked against the
 * coils it is about -- each has a partner at -CentreZ with its size, current
 * and filaments -- and refused where nothing reads it.
 */
BOOST_AUTO_TEST_CASE( a_coil_set_is_marked_up_down_symmetric )
{
	auto const coil = []( double z, double current, std::string const & more = "" )
	{
		return "\n[[coils]]\nCentreR = 0.8\nCentreZ = " + std::to_string( z )
		       + "\nHalfWidth = 0.03\nHalfHeight = 0.2\nCurrent = " + std::to_string( current ) + "\n" + more;
	};
	std::string const marked = "\n[conductors]\nModel = \"filament\"\nUpDownSymmetric = true\n";
	auto const boxed = [ & ]( std::string const & coils, std::string const & table )
	{ return rotatingSource( boxScalars, electrodeTable + limiterTable + coils + table ); };

	std::string const pair = coil( -1.5, 1.0e6 ) + coil( 1.5, 1.0e6 );
	BOOST_TEST( parse( boxed( pair, marked ) ).getConductors().upDownSymmetric );
	BOOST_TEST( parse( boxed( pair + coil( 0.0, 2.0e5 ), marked ) ).getConductors().upDownSymmetric );
	BOOST_TEST( !parse( boxed( pair, "\n[conductors]\nModel = \"filament\"\n" ) ).getConductors().upDownSymmetric );

	std::string const key = "conductors.UpDownSymmetric";
	BOOST_TEST( refusedKey( boxed( coil( -1.5, 1.0e6 ), marked ) ) == key, "a coil with no partner" );
	BOOST_TEST( refusedKey( boxed( coil( -1.5, 1.0e6 ) + coil( 1.5, 1.1e6 ), marked ) ) == key, "unequal currents" );
	BOOST_TEST( refusedKey( boxed( coil( -1.5, 1.0e6 ) + coil( 1.5, 1.0e6, "FilamentsR = 1\nFilamentsZ = 10\n" ),
	                               marked ) ) == key, "unequal filament stacks" );
	BOOST_TEST( refusedKey( rotatingSource( "Normalised = true\nPsiAxis = 1.0\n", limiterTable + pair + marked ) )
	            == key, "a run with no mirror lines" );
}

/*
 * [accuracy]: THE ONE TARGET, AND EVERY TOLERANCE THAT FOLLOWS IT.
 *
 * The default is 5e-7 and reproduces each derived tolerance exactly (the
 * ratios are the old literals, Accuracy.hpp); an off-default target reaches
 * each in proportion; a per-component key beats the derivation; and a target
 * outside ( 0, 1 ) or an override that is not positive is refused.
 */
BOOST_AUTO_TEST_CASE( the_accuracy_target_reaches_every_derived_tolerance )
{
	auto const refuses = []( std::string const & text, std::string const & key )
	{
		BOOST_CHECK_EXCEPTION( parse( text ), ConfigError,
			[&]( ConfigError const & e ) { return e.getKey() == key; } );
	};

	// THE DEFAULT, EXACTLY: today's literals, bit for bit.
	{
		meq::AccuracyConfig const a = parse( minimal() ).getAccuracy();
		BOOST_TEST( a.target == 5.0e-7 );
		BOOST_TEST( a.target == meq::defaultAccuracyTarget );
		BOOST_TEST( a.qSolve() == 1.0e-9 );
		BOOST_TEST( a.tracer() == 1.0e-12 );
		BOOST_TEST( meq::surfaceFitTolerance( a.target ) == 1.0e-10 );
		// The band's two are the band solver's to derive from the target,
		// with its own round-off floor: zero here says no override.
		BOOST_TEST( a.bandTail() == 0.0 );
		BOOST_TEST( a.bandStep() == 0.0 );
		BOOST_TEST( a.bandDelivered() == 0.0 );
	}

	// AN OFF-DEFAULT TARGET reaches each one by the ratio it was measured at.
	{
		meq::AccuracyConfig const a = parse( minimal() + "\n[accuracy]\nTarget = 1.0e-4\n" ).getAccuracy();
		BOOST_TEST( a.target == 1.0e-4 );
		BOOST_TEST( a.qSolve() == 2.0e-3*1.0e-4, boost::test_tools::tolerance( 1.0e-12 ) );
		BOOST_TEST( a.tracer() == 2.0e-6*1.0e-4, boost::test_tools::tolerance( 1.0e-12 ) );
		BOOST_TEST( meq::surfaceFitTolerance( a.target ) == 2.0e-4*1.0e-4, boost::test_tools::tolerance( 1.0e-12 ) );
		// Integer-valued nodes are numbers.
		BOOST_TEST( parse( minimal() + "\n[accuracy]\nQSolveTolerance = 1\n" ).getAccuracy().qSolve() == 1.0 );
	}

	// AN OVERRIDE WINS, whatever the target, and leaves the others on it.
	{
		meq::AccuracyConfig const a = parse( minimal() + "\n[accuracy]\nTarget = 1.0e-4\n"
			"BandTailTolerance = 3.0e-9\nBandStepTolerance = 4.0e-10\n"
			"QSolveTolerance = 5.0e-12\nTracerTolerance = 6.0e-13\n" ).getAccuracy();
		BOOST_TEST( a.bandTail() == 3.0e-9 );
		BOOST_TEST( a.bandStep() == 4.0e-10 );
		BOOST_TEST( a.qSolve() == 5.0e-12 );
		BOOST_TEST( a.tracer() == 6.0e-13 );
		meq::AccuracyConfig const one = parse( minimal() + "\n[accuracy]\nTarget = 1.0e-4\n"
			"QSolveTolerance = 5.0e-12\n" ).getAccuracy();
		BOOST_TEST( one.qSolve() == 5.0e-12 );
		BOOST_TEST( parse( minimal() + "\n[accuracy]\nBandDeliveredShare = 0.5\n" ).getAccuracy().bandDelivered()
		            == 0.5 );
		BOOST_TEST( parse( minimal() + "\n[accuracy]\nBandDeliveredShare = 1\n" ).getAccuracy().bandDelivered()
		            == 1.0 );
	}

	// REFUSED: a target outside ( 0, 1 ), an override that is not positive, an unknown key.
	for ( char const * bad : { "0.0", "-1.0e-6", "1.0", "2.0" } )
		refuses( minimal() + "\n[accuracy]\nTarget = " + bad + "\n", "accuracy.Target" );
	for ( char const * key : { "BandTailTolerance", "BandStepTolerance", "QSolveTolerance", "TracerTolerance" } )
	{
		refuses( minimal() + "\n[accuracy]\n" + key + " = 0.0\n", std::string( "accuracy." ) + key );
		refuses( minimal() + "\n[accuracy]\n" + key + " = -1.0e-9\n", std::string( "accuracy." ) + key );
	}
	for ( char const * bad : { "0.0", "-0.1", "1.5" } )
		refuses( minimal() + "\n[accuracy]\nBandDeliveredShare = " + bad + "\n", "accuracy.BandDeliveredShare" );
	refuses( minimal() + "\n[accuracy]\nTolerance = 1.0e-6\n", "accuracy.Tolerance" );
	// The band-edge extension's tolerance is retired with the extension, at
	// any value (MIRROR-BAND-PLAN.md MB-0).
	refuses( minimal() + "\n[accuracy]\nBandEdgeTolerance = 5.0e-7\n", "accuracy.BandEdgeTolerance" );
}

/// `[source] BandEdge*` ARE NOT KEYS (MIRROR-BAND-PLAN.md MB-0): a mirror's
/// band is the whole plasma, so nothing is extended to the labels and each
/// retired key is refused by name, on a box and off one, with the message
/// that says why. MidplaneGaugeKnots, read beside them, is a box's: its
/// default, a value, and its refusals.
BOOST_AUTO_TEST_CASE( the_retired_band_edge_keys_are_refused_by_name )
{
	std::string const box = electrodeTable + limiterTable;
	std::string const oneSided = "Normalised = true\nPsiAxis = 1.0\nConfineToPlasma = true\n";
	for ( char const * key : { "BandEdgeOrder = 2", "BandEdgeSmoothness = 1", "BandEdgeIntervals = 4",
	                           "BandEdgeKnee = 0.5", "BandEdgeWarningRatio = 0.1", "BandEdgeIonTemperatureOrder = 2",
	                           "BandEdgeElectronTemperatureOrder = 2", "BandEdgeOmegaOrder = 1" } )
	{
		std::string const name = std::string( key ).substr( 0, std::string( key ).find( ' ' ) );
		for ( std::string const &text : { rotatingSource( boxScalars + key + "\n", box ),
		                                    rotatingSource( oneSided + key + "\n", "" ) } )
		{
			bool said = false;
			try
			{
				parse( text );
			}
			catch ( ConfigError const & e )
			{
				said = e.getKey() == "source." + name
				       && std::string( e.what() ).find( "the whole plasma" ) != std::string::npos;
			}
			BOOST_TEST( said, name << " is refused by name, saying why" );
		}
	}

	BOOST_TEST( parse( rotatingSource( boxScalars, box ) ).getSource().midplaneGaugeKnots == 0 );
	BOOST_TEST( parse( rotatingSource( boxScalars + "MidplaneGaugeKnots = 40\n", box ) )
	            .getSource().midplaneGaugeKnots == 40 );
	BOOST_TEST( refusedKey( rotatingSource( oneSided + "MidplaneGaugeKnots = 16\n", "" ) )
	            == "source.MidplaneGaugeKnots" );
	BOOST_TEST( refusedKey( rotatingSource( boxScalars + "MidplaneGaugeKnots = 3\n", box ) )
	            == "source.MidplaneGaugeKnots" );
	// The mhd source takes no tables: each key is unknown there.
	for ( NamedBuilder const & source : normalisedSources() )
		if ( std::string( source.name ) != "rotating" )
			BOOST_TEST( refusedKey( source.build( boxScalars + "BandEdgeOrder = 2\n", box ) ) == "source.BandEdgeOrder",
			            source.name );
}

/// `[source.extension]` (SMOOTH-LABEL-EXTENSION-PLAN.md SL-0): off by default,
/// read on a rotating box, refused beside the exact cut rule, a one-sided
/// support, an order out of range and an mhd source.
BOOST_AUTO_TEST_CASE( the_smooth_label_extension_is_read_and_refused_where_it_cannot_run )
{
	std::string const box = electrodeTable + limiterTable;
	std::string const oneSided = "Normalised = true\nPsiAxis = 1.0\nConfineToPlasma = true\n";
	std::string const extension = "\n[source.extension]\nType = \"smooth\"\nLabelOrder = 3\nWidth = 0.2\n";
	auto fixedRule = []( std::string text )
	{
		std::string const degree = "PolynomialDegree = 2\n";
		return text.replace( text.find( degree ), degree.size(), degree + "CutRule = false\n" );
	};

	BOOST_TEST( !parse( rotatingSource( boxScalars, box ) ).getSource().labelExtension.smooth );
	meq::LabelExtensionConfig const read =
		parse( fixedRule( rotatingSource( boxScalars, extension + box ) ) ).getSource().labelExtension;
	BOOST_TEST( read.smooth );
	BOOST_TEST( read.labelOrder == 3 );
	BOOST_TEST( read.zeroOrder == 4 );
	BOOST_TEST( read.width == 0.2 );
	// The inner label's width is a fraction of the vacuum's room, a third
	// unless given (MEASUREMENTS.md M-671), set by the driver from the
	// [[coils]]: absent until then.
	BOOST_TEST( read.innerWidthFraction == 1.0/3.0 );
	BOOST_TEST( !read.innerWidth.has_value() );
	// The fixed rule's order above 2k where it acts, the solver's 4 unless
	// given; the minimum width opt-in, absent unless given, and refused at
	// LabelOrder 3 (the extension's text above).
	BOOST_TEST( read.quadratureExtraOrder == 4 );
	BOOST_TEST( !read.minimumWidth.has_value() );
	BOOST_TEST( parse( fixedRule( rotatingSource( boxScalars, extension + "QuadratureExtraOrder = 8\n" + box ) ) )
	                .getSource().labelExtension.quadratureExtraOrder == 8 );
	BOOST_TEST( parse( fixedRule( rotatingSource( boxScalars,
	                "\n[source.extension]\nType = \"smooth\"\nMinimumWidth = 0.02\n" + box ) ) )
	                .getSource().labelExtension.minimumWidth.value_or( 0.0 ) == 0.02 );
	BOOST_TEST( refusedKey( fixedRule( rotatingSource( boxScalars, extension + "MinimumWidth = 0.02\n" + box ) ) )
	                .ends_with( "MinimumWidth" ) );
	BOOST_TEST( parse( fixedRule( rotatingSource( boxScalars, extension + "InnerWidthFraction = 0.5\n" + box ) ) )
	                .getSource().labelExtension.innerWidthFraction == 0.5 );
	{
		meq::Configuration given = parse( fixedRule( rotatingSource( boxScalars,
			extension + "InnerWidthFraction = 0.25\n" + box ) ) );
		given.setInnerExtensionRoom( 0.08 );
		BOOST_TEST( given.getSource().labelExtension.innerWidth.value_or( 0.0 ) == 0.25*0.08 );
		BOOST_CHECK_THROW( given.setInnerExtensionRoom( 0.0 ), std::invalid_argument );
	}
	BOOST_TEST( read.blend == 0.5 );
	BOOST_TEST( read.temperatureFloor == 0.5 );
	// JumpThreshold follows [accuracy] Target unless given; the curve's two
	// radii are the label points'.
	BOOST_TEST( read.jumpThreshold.value_or( 0.0 ) == meq::defaultAccuracyTarget );
	BOOST_TEST( read.outerRadius == 0.35 );
	BOOST_TEST( read.innerRadius == 0.1 );
	BOOST_TEST( parse( rotatingSource( boxScalars, extension + box + "\n[accuracy]\nTarget = 1e-4\n" ) )
	                .getSource().labelExtension.jumpThreshold.value_or( 0.0 ) == 1e-4 );
	BOOST_TEST( parse( rotatingSource( boxScalars, extension + "JumpThreshold = 1e-3\n" + box
	                                   + "\n[accuracy]\nTarget = 1e-4\n" ) )
	                .getSource().labelExtension.jumpThreshold.value_or( 0.0 ) == 1e-3 );
	BOOST_TEST( !parse( fixedRule( rotatingSource( boxScalars, "\n[source.extension]\nType = \"none\"\n" + box ) ) )
	                 .getSource().labelExtension.smooth );

	// The cut rule is refused where the extension ACTS, which the run
	// decides from F at the labels (Run.cpp): parsing accepts it.
	BOOST_TEST( parse( rotatingSource( boxScalars, extension + box ) ).getDiscretisation().cutRule );
	BOOST_TEST( refusedKey( fixedRule( rotatingSource( oneSided, extension ) ) ) == "source.extension" );
	for ( char const * bad : { "ZeroOrder = 6", "ZeroOrder = 1", "LabelOrder = 4", "Blend = 0", "Blend = 1.5",
	                           "Width = -1", "InnerWidthFraction = 0", "InnerWidthFraction = 1",
	                           "QuadratureExtraOrder = -1", "MinimumWidth = 0",
	                           "TemperatureFloor = 1", "JumpThreshold = 0" } )
	{
		std::string const key = refusedKey( fixedRule( rotatingSource( boxScalars,
			"\n[source.extension]\nType = \"smooth\"\n" + std::string( bad ) + "\n" + box ) ) );
		std::string const name = std::string( bad ).substr( 0, std::string( bad ).find( ' ' ) );
		BOOST_TEST( key.size() >= name.size(), bad );
		BOOST_TEST( key.compare( key.size() - std::min( key.size(), name.size() ), name.size(), name ) == 0, bad );
	}
	BOOST_TEST( refusedKey( fixedRule( mhdSource( boxScalars, extension + box ) ) ) == "source.extension" );
}

/// `[source] Gauge`: THE MIDPLANE GAUGE IS A MIRROR'S, ITS DEFAULT, AND
/// EVERYWHERE ELSE IT IS REFUSED BY NAME. It parses on the boxed rotating
/// source and carries no radius; it is refused beside a ReferenceRadius it
/// would not read, without Normalised (no bordered Newton to re-tabulate it),
/// on a one-sided support (a tokamak's, whose midplane crosses every surface
/// twice), misspelt -- and it is not a key at all on the other source types.
BOOST_AUTO_TEST_CASE( the_midplane_gauge_is_a_mirrors_and_refused_elsewhere )
{
	std::string const gauge = "Gauge = \"midplane\"\n";

	{
		meq::Configuration const c = parse( rotatingSource( boxScalars + gauge, electrodeTable + limiterTable ) );
		BOOST_TEST( ( c.getSource().getRotating().gauge == meq::RotatingGaugeType::Midplane ) );
		BOOST_TEST( c.getSource().getRotating().referenceRadius == 0.0 );
	}
	{
		// THE DEFAULT BESIDE A BOX IS THE MIDPLANE (MANTA-EQUILIBRIUM-PLAN.md,
		// DM3); a ReferenceRadius states the fixed radius; and spelled out.
		meq::Configuration const d = parse( rotatingSource( boxScalars, electrodeTable + limiterTable ) );
		BOOST_TEST( ( d.getSource().getRotating().gauge == meq::RotatingGaugeType::Midplane ) );
		meq::Configuration const f = parse( rotatingSource( boxScalars + "ReferenceRadius = 0.213\n",
		                                                    electrodeTable + limiterTable ) );
		BOOST_TEST( ( f.getSource().getRotating().gauge == meq::RotatingGaugeType::FixedRadius ) );
		BOOST_TEST( f.getSource().getRotating().referenceRadius == 0.213 );
		meq::Configuration const e = parse( rotatingSource(
			boxScalars + "Gauge = \"fixed-radius\"\nReferenceRadius = 0.213\n", electrodeTable + limiterTable ) );
		BOOST_TEST( ( e.getSource().getRotating().gauge == meq::RotatingGaugeType::FixedRadius ) );
		BOOST_TEST( e.getSource().getRotating().referenceRadius == 0.213 );
	}

	struct Refusal
	{
		char const * what;
		std::string head;
		std::string tail;
		char const * key;
	};
	std::vector< Refusal > const refusals = {
		{ "beside a ReferenceRadius", boxScalars + gauge + "ReferenceRadius = 0.213\n",
		  electrodeTable + limiterTable, "source.ReferenceRadius" },
		{ "without Normalised", gauge, "", "source.Gauge" },
		{ "on a tokamak's one-sided support", "Normalised = true\nPsiAxis = 1.0\nConfineToPlasma = true\n" + gauge,
		  "", "source.Gauge" },
		{ "on a prescribed axis without the box", "Normalised = true\nPsiAxis = 1.0\n" + gauge,
		  axisTable + limiterTable, "source.Gauge" },
		{ "misspelt", boxScalars + "Gauge = \"Midplane\"\n", electrodeTable + limiterTable, "source.Gauge" } };
	for ( Refusal const & r : refusals )
	{
		std::string const key = refusedKey( rotatingSource( r.head, r.tail ) );
		BOOST_TEST( key == r.key, "Gauge = \"midplane\" " << r.what << ": refused at '" << key
		            << "' where the refusal belongs at '" << r.key << "'"
		            << ( key.empty() ? " -- it PARSED" : "" ) );
	}
	BOOST_TEST( refusalMessage( rotatingSource(
		"Normalised = true\nPsiAxis = 1.0\nConfineToPlasma = true\n" + gauge, "" ) ).find( "twice" )
		!= std::string::npos, "the tokamak refusal must say why" );

	// The shipped three-species mirror is posed in it.
	{
		meq::Configuration const shipped(
			( examplesDirectory() / "mirror-three-species.toml" ).string() );
		meq::RotatingParameters const & r = shipped.getSource().getRotating();
		BOOST_TEST( ( r.gauge == meq::RotatingGaugeType::Midplane ) );
		BOOST_TEST( r.referenceRadius == 0.0 );
		BOOST_TEST( r.species.size() == 3u );
		BOOST_TEST( shipped.getSource().supportIsBox() );
	}

	// Not a key on the sources that have no species and no phi_0.
	BOOST_TEST( refusedKey( mhdSource( boxScalars + gauge, electrodeTable + limiterTable ) ) == "source.Gauge" );
	BOOST_TEST( refusedKey( withSource( "[source]\nType = \"soloviev\"\nA = -0.52\n" + gauge ) )
	            == "source.Gauge" );
}

/// `[source] Gauge = "vacuum-midplane"`: THE MIDPLANE GAUGE'S REFUSALS, AND ONE
/// OF ITS OWN -- IT NEEDS THE VACUUM KNOWN BEFORE THE SOLVE.
/// It parses on the shipped three-species mirror with the one line
/// changed, and carries no radius. Refused beside a ReferenceRadius, without
/// Normalised, without the box -- the midplane gauge's three -- and, its own,
/// without the conductors subtracted (the vacuum is then a solve of its own)
/// and beside non-zero data on Gamma (the vacuum's remainder is then not
/// zero). Not a key on the other source types.
BOOST_AUTO_TEST_CASE( the_vacuum_midplane_gauge_needs_the_vacuum_and_is_refused_elsewhere )
{
	std::string const gauge = "Gauge = \"vacuum-midplane\"\n";
	auto edited = []( std::string text, std::string const & line, std::string const & replacement )
	{
		std::size_t const at = text.find( "\n" + line + "\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos,
			"examples/mirror-three-species.toml has no line '" << line << "'" );
		BOOST_TEST_REQUIRE( text.find( "\n" + line + "\n", at + 1 ) == std::string::npos );
		text.replace( at + 1, line.size(), replacement );
		return text;
	};
	std::string const vacuum = edited( readShipped( "mirror-three-species.toml" ),
		"Gauge = \"midplane\"", "Gauge = \"vacuum-midplane\"" );
	{
		meq::Configuration const c = parse( vacuum );
		BOOST_TEST( ( c.getSource().getRotating().gauge == meq::RotatingGaugeType::VacuumMidplane ) );
		BOOST_TEST( c.getSource().getRotating().referenceRadius == 0.0 );
		BOOST_TEST( c.getConductors().subtracts() );
	}

	// The conductors cut out: [conductors] and [[coils]] are the file's last
	// blocks before [output].
	std::string unsubtracted = vacuum;
	{
		std::size_t const from = unsubtracted.find( "\n[conductors]\n" );
		std::size_t const to = unsubtracted.find( "\n[output]\n" );
		BOOST_TEST_REQUIRE( ( from != std::string::npos && to != std::string::npos && from < to ) );
		unsubtracted.erase( from + 1, to - from );
	}

	struct Refusal
	{
		char const * what;
		std::string text;
		char const * key;
	};
	std::vector< Refusal > const refusals = {
		{ "beside a ReferenceRadius",
		  edited( vacuum, "Gauge = \"vacuum-midplane\"", "Gauge = \"vacuum-midplane\"\nReferenceRadius = 0.213" ),
		  "source.ReferenceRadius" },
		{ "without Normalised", rotatingSource( gauge, "" ), "source.Gauge" },
		{ "on a tokamak's one-sided support",
		  rotatingSource( "Normalised = true\nPsiAxis = 1.0\nConfineToPlasma = true\n" + gauge, "" ),
		  "source.Gauge" },
		{ "without the conductors subtracted", unsubtracted, "source.Gauge" },
		{ "beside exact data on Gamma", edited( vacuum, "Type = \"zero\"", "Type = \"exact\"" ),
		  "boundary.Type" },
		{ "misspelt", edited( vacuum, "Gauge = \"vacuum-midplane\"", "Gauge = \"vacuum\"" ),
		  "source.Gauge" } };
	for ( Refusal const & r : refusals )
	{
		std::string const key = refusedKey( r.text );
		BOOST_TEST( key == r.key, "Gauge = \"vacuum-midplane\" " << r.what << ": refused at '" << key
		            << "' where the refusal belongs at '" << r.key << "'"
		            << ( key.empty() ? " -- it PARSED" : "" ) );
	}
	BOOST_TEST( refusalMessage( unsubtracted ).find( "subtracted" ) != std::string::npos,
		"the refusal without subtraction must say why" );

	// Not a key on the sources that have no species and no phi_0.
	BOOST_TEST( refusedKey( mhdSource( boxScalars + gauge, electrodeTable + limiterTable ) ) == "source.Gauge" );
}

/// THE MESH GENERATOR'S AlignPlasma, AND THE BOX ALIGNED BEING THE CUTOFF.
/// Built by editing one line of the shipped mirror, which is the file a user
/// has after one edit.
BOOST_AUTO_TEST_CASE( align_plasma_is_checked_against_the_cutoff )
{
	BOOST_TEST( refusedKey( shippedMirrorWith( "AlignPlasma = true", "" ) )
	            == "mesh.generate.AlignPlasma" );
	BOOST_TEST( refusedKey( shippedMirrorWith( "AlignPlasma = true", "AlignPlasma = false" ) )
	            == "mesh.generate.AlignPlasma" );
	BOOST_TEST( refusedKey( shippedMirrorWith( "PlasmaZMax = 1.5", "PlasmaZMax = 1.4" ) )
	            == "mesh.generate.PlasmaZMax" );
	BOOST_TEST( refusedKey( shippedMirrorWith( "PlasmaZMin = -1.5", "PlasmaZMin = -1.6" ) )
	            == "mesh.generate.PlasmaZMin" );
	// The box and the edge moved TOGETHER is the same problem at a new throat.
	{
		std::string text = shippedMirrorWith( "PlasmaZMin = -1.5", "PlasmaZMin = -1.25" );
		text.replace( text.find( "\nPlasmaZMax = 1.5\n" ) + 1, 16, "PlasmaZMax = 1.25" );
		text.replace( text.find( "\nAxialEdge = 1.5\n" ) + 1, 15, "AxialEdge = 1.25" );
		BOOST_TEST( refusedKey( text ).empty() );
	}

	// The generator's own refusals, at parse time.
	std::string const noBox =
		"[mesh]\nFile = \"m.msh\"\n\n[mesh.generate]\nTool = \"halfdisc\"\n"
		  "Radius = 3.4\nSize = 0.4\nAlignPlasma = true\n\n"
		  "[discretisation]\nPolynomialDegree = 2\n\n"
		  "[source]\nType = \"soloviev\"\nA = -0.52\n";
	BOOST_TEST( refusedKey( noBox ) == "mesh.generate.AlignPlasma" );

	std::string const box =
		"[mesh]\nFile = \"m.msh\"\n\n[mesh.generate]\nTool = \"halfdisc\"\n"
		"Radius = 3.4\nSize = 0.4\nAlignPlasma = true\n"
		"PlasmaRMin = 0.0\nPlasmaRMax = 0.75\nPlasmaSize = 0.1\n";
	std::string const rest =
		"\n[discretisation]\nPolynomialDegree = 2\n\n[source]\nType = \"soloviev\"\nA = -0.52\n";
	BOOST_TEST( refusedKey( box + "PlasmaZMin = -1.5\nPlasmaZMax = 1.0\nSymmetric = true\n" + rest )
	            == "mesh.generate.AlignPlasma" );
	BOOST_TEST( refusedKey( box + "PlasmaZMin = -1.5\nPlasmaZMax = 3.4\n" + rest )
	            == "mesh.generate.AlignPlasma" );
	{
		meq::Configuration const c = parse( box + "PlasmaZMin = -1.5\nPlasmaZMax = 1.5\n"
		                                    "Symmetric = true\n" + rest );
		BOOST_TEST( c.getMesh().generate.alignPlasma );
		BOOST_TEST( c.getMesh().generate.symmetric );
	}
	{
		meq::Configuration const c = parse( box + "PlasmaZMin = -1.5\nPlasmaZMax = 1.0\n" + rest );
		BOOST_TEST( c.getMesh().generate.alignPlasma );
	}
}

// ---------------------------------------------------------------------------
// [source.anisotropy]: a prescribed Delta( Psi, z ) = Amplitude f( Psi ) h( z ).
// ANISOTROPY-PLAN.md AN-6f.
// ---------------------------------------------------------------------------

namespace
{
	/// The table with every key it has, off its defaults: geq's two
	/// fast-species keys at the zero MEQ accepts.
	std::string const anisotropyTable =
		"\n[source.anisotropy]\n"
		"Type = \"prescribed\"\n"
		"Amplitude = -0.3\n"
		"FluxShapeFile = \"anisotropy/f.dat\"\n"
		"AxialShapeFile = \"anisotropy/h.dat\"\n"
		"DpParDpsin = 0.0\n"
		"FastFraction = 0\n";

	/// The table less the line beginning with @a key, plus @a extra.
	std::string anisotropyWith( std::string const & key, std::string const & extra = "" )
	{
		std::string text = anisotropyTable;
		std::size_t const at = text.find( "\n" + key + " = " );
		if ( at != std::string::npos )
			text.erase( at + 1, text.find( '\n', at + 1 ) - at );
		return text + extra;
	}

	std::string const boxTail = electrodeTable + limiterTable;
}

/// ABSENT IS NOTHING: the shipped mirror, and every example a test reads,
/// parses with no anisotropy, its defaults where they were.
BOOST_AUTO_TEST_CASE( an_absent_anisotropy_is_nothing )
{
	for ( char const * name : { "mirror-rotating.toml", "mirror-three-species.toml" } )
	{
		meq::Configuration const shipped( ( examplesDirectory() / name ).string() );
		meq::AnisotropyConfig const & a = shipped.getSource().anisotropy;
		BOOST_TEST( !a.given, name );
		BOOST_TEST( a.amplitude == 1.0, name );
		BOOST_TEST( a.fluxShapeFile.empty(), name );
		BOOST_TEST( a.axialShapeFile.empty(), name );
	}
	for ( NamedBuilder const & source : normalisedSources() )
	{
		meq::Configuration const c = parse( source.build( boxScalars, boxTail ) );
		BOOST_TEST( !c.getSource().anisotropy.given, source.name );
	}
}

/// THE KEYS OFF THEIR DEFAULTS PARSE AS GIVEN, on both sources a box can
/// carry, an integer Amplitude read as the number it is (the asFloat() trap),
/// Amplitude absent read as 1, and both tables resolved against the file's
/// directory as every profile table is.
BOOST_AUTO_TEST_CASE( the_anisotropy_keys_parse_as_given )
{
	for ( NamedBuilder const & source : normalisedSources() )
	{
		meq::Configuration const c = parse( source.build( boxScalars, anisotropyTable + boxTail ) );
		meq::AnisotropyConfig const & a = c.getSource().anisotropy;
		BOOST_TEST( a.given, source.name );
		BOOST_TEST( a.amplitude == -0.3, source.name );
		BOOST_TEST( a.fluxShapeFile == "anisotropy/f.dat", source.name );
		BOOST_TEST( a.axialShapeFile == "anisotropy/h.dat", source.name );

		BOOST_TEST( parse( source.build( boxScalars, anisotropyWith( "Amplitude", "Amplitude = 2\n" )
		                                             + boxTail ) ).getSource().anisotropy.amplitude == 2.0,
		            source.name );
		BOOST_TEST( parse( source.build( boxScalars, anisotropyWith( "Amplitude" ) + boxTail ) )
		            .getSource().anisotropy.amplitude == 1.0, source.name );

		meq::Configuration const resolved = meq::Configuration::fromString(
			source.build( boxScalars, anisotropyTable + boxTail ), "test.toml", "/runs/case" );
		BOOST_TEST( resolved.getSource().anisotropy.fluxShapeFile == "/runs/case/anisotropy/f.dat",
		            source.name );
		BOOST_TEST( resolved.getSource().anisotropy.axialShapeFile == "/runs/case/anisotropy/h.dat",
		            source.name );
	}
}

/// EVERY REFUSAL NAMES ITS KEY, ON EVERY SOURCE THAT COULD SEE IT: both
/// normalised sources for the table's own, the box's, the outputs' and the
/// estimator's; and the two without a normalisation for the table itself.
/// The rotating source's gauges are each accepted beside it.
BOOST_AUTO_TEST_CASE( the_anisotropy_is_refused_where_it_cannot_be_posed )
{
	std::string const normalisedOnly = "Normalised = true\nPsiAxis = 5.6e-3\n";
	struct Refusal
	{
		char const * what;
		std::string head;
		std::string tail;
		std::string after;
		char const * key;
	};
	std::vector< Refusal > const refusals = {
		{ "without Normalised", "", anisotropyTable, "", "source.anisotropy" },
		{ "beside a one-sided support", normalisedOnly + "ConfineToPlasma = true\n",
		  anisotropyTable + axisTable + limiterTable, "", "source.anisotropy" },
		{ "with no Type", boxScalars, anisotropyWith( "Type" ) + boxTail, "", "source.anisotropy.Type" },
		{ "a Type that is neither", boxScalars,
		  anisotropyWith( "Type", "Type = \"kinetic\"\n" ) + boxTail, "", "source.anisotropy.Type" },
		{ "with no FluxShapeFile", boxScalars, anisotropyWith( "FluxShapeFile" ) + boxTail, "",
		  "source.anisotropy.FluxShapeFile" },
		{ "an empty FluxShapeFile", boxScalars,
		  anisotropyWith( "FluxShapeFile", "FluxShapeFile = \"\"\n" ) + boxTail, "",
		  "source.anisotropy.FluxShapeFile" },
		{ "with no AxialShapeFile", boxScalars, anisotropyWith( "AxialShapeFile" ) + boxTail, "",
		  "source.anisotropy.AxialShapeFile" },
		{ "Amplitude = nan", boxScalars, anisotropyWith( "Amplitude", "Amplitude = nan\n" ) + boxTail, "",
		  "source.anisotropy.Amplitude" },
		{ "Amplitude a string", boxScalars, anisotropyWith( "Amplitude", "Amplitude = \"-0.3\"\n" ) + boxTail,
		  "", "source.anisotropy.Amplitude" },
		{ "geq's dp_par_dpsin, non-zero", boxScalars,
		  anisotropyWith( "DpParDpsin", "DpParDpsin = 1.0e3\n" ) + boxTail, "",
		  "source.anisotropy.DpParDpsin" },
		{ "geq's fast_fraction, non-zero", boxScalars,
		  anisotropyWith( "FastFraction", "FastFraction = 0.5\n" ) + boxTail, "",
		  "source.anisotropy.FastFraction" },
		{ "geq's delta_max, which MEQ does not take", boxScalars,
		  anisotropyTable + "DeltaMax = 0.8\n" + boxTail, "", "source.anisotropy.DeltaMax" },
		{ "beside PlasmaCurrent", boxScalars + "PlasmaCurrent = 1.0e5\n", anisotropyTable + boxTail, "",
		  "source.PlasmaCurrent" },
		{ "beside [adaptivity]", boxScalars, anisotropyTable + boxTail, "\n[adaptivity]\nEnabled = true\n",
		  "adaptivity.Enabled" } };

	for ( Refusal const & r : refusals )
		for ( NamedBuilder const & source : normalisedSources() )
		{
			std::string const key = refusedKey( source.build( r.head, r.tail ) + r.after );
			BOOST_TEST( key == r.key,
				source.name << ", " << r.what << ": refused at '" << key
				<< "' where the refusal belongs at '" << r.key << "'"
				<< ( key.empty() ? " -- it PARSED" : "" ) );
		}

	// The two the message has to carry: that a prescribed Delta has no source
	// term, and the type that has one.
	for ( NamedBuilder const & source : normalisedSources() )
		for ( char const * key : { "DpParDpsin", "FastFraction" } )
		{
			std::string const message = refusalMessage( source.build( boxScalars,
				anisotropyWith( key, std::string( key ) + " = 0.25\n" ) + boxTail ) );
			BOOST_TEST( ( message.find( "source" ) != std::string::npos
			              && message.find( "Type = \"closure\"" ) != std::string::npos ),
			            source.name << ", " << key << ": " << message );
		}

	// THE GAUGES, the rotating source's: the bordered midplane gauge divides
	// 1 - Delta out of q along z = 0 in its own rows, so it parses beside the
	// table as the fixed radius does.
	for ( char const * gauge : { "Gauge = \"fixed-radius\"\n", "Gauge = \"midplane\"\n" } )
	{
		meq::Configuration const c = parse( rotatingSource( boxScalars + gauge, anisotropyTable + boxTail ) );
		BOOST_TEST( c.getSource().anisotropy.given, gauge );
	}

	// ON THE TWO SOURCE TYPES WITH NO NORMALISATION, refused by name too.
	std::string const solovievHead = "[source]\nType = \"soloviev\"\nA = -0.52\n";
	std::string const manufacturedHead =
		"[source]\nType = \"manufactured\"\nR0 = -0.5\nKr = 3.6\nKz = 1.15\n";
	for ( std::string const & head : { solovievHead, manufacturedHead } )
	{
		BOOST_TEST( refusedKey( withSource( head + anisotropyTable ) ) == "source.anisotropy" );
		BOOST_TEST( refusalMessage( withSource( head + anisotropyTable ) ).find( "mirror" )
		            != std::string::npos );
	}

	// THE OUTPUTS THAT DRAW B AND ITS LINES PARSE BESIDE IT.
	for ( NamedBuilder const & source : normalisedSources() )
		for ( char const * after : { "\n[output]\nVTK = true\n", "\n[output]\nFluxSurfaces = true\n" } )
			BOOST_TEST( refusedKey( source.build( boxScalars, anisotropyTable + boxTail ) + after ).empty(),
			            source.name << ": " << after );

	// AND WITHOUT THE TABLE NONE OF THE THREE IS REFUSED.
	for ( NamedBuilder const & source : normalisedSources() )
		for ( char const * after : { "\n[adaptivity]\nEnabled = true\n", "\n[output]\nVTK = true\n",
		                             "\n[output]\nFluxSurfaces = true\n" } )
			BOOST_TEST( refusedKey( source.build( boxScalars, boxTail ) + after ).empty(),
			            source.name << ": " << after );
}

namespace
{
	/// `Type = "closure"` with every key it has, on rotatingSource()'s species.
	std::string const closureKeys =
		"\n[source.anisotropy]\n"
		"Type = \"closure\"\n"
		"Species = \"deuterium\"\n"
		"PinnedSpecies = \"electrons\"\n"
		"Fraction = 0.5\n"
		"PressureFile = \"closure/pressure.dat\"\n"
		"BracketFile = \"closure/bracket.dat\"\n"
		"ParallelPressureFile = \"closure/parallel.dat\"\n";

	std::string closureWith( std::string const & key, std::string const & extra = "" )
	{
		std::string text = closureKeys;
		std::size_t const at = text.find( "\n" + key + " = " );
		if ( at != std::string::npos )
			text.erase( at + 1, text.find( '\n', at + 1 ) - at );
		return text + extra;
	}
}

/// A KINETIC CLOSURE'S KEYS: the two species by name as their indices, the
/// tables against the file's directory, the fraction and the parallel
/// pressure optional.
BOOST_AUTO_TEST_CASE( the_closure_keys_parse_as_given )
{
	meq::Configuration const c = meq::Configuration::fromString(
		rotatingSource( boxScalars, closureKeys + boxTail ), "test.toml", "/runs/case" );
	meq::AnisotropyConfig const & a = c.getSource().anisotropy;
	std::vector<meq::SpeciesParameters> const & species = c.getSource().getRotating().species;
	BOOST_TEST( a.given );
	BOOST_TEST( ( a.type == meq::AnisotropyType::Closure ) );
	BOOST_TEST( species[ a.species ].name == "deuterium" );
	BOOST_TEST( species[ a.pinnedSpecies ].name == "electrons" );
	BOOST_TEST( a.fraction == 0.5 );
	BOOST_TEST( a.pressureFile == "/runs/case/closure/pressure.dat" );
	BOOST_TEST( a.bracketFile == "/runs/case/closure/bracket.dat" );
	BOOST_TEST( a.parallelPressureFile == "/runs/case/closure/parallel.dat" );

	meq::AnisotropyConfig const least = parse( rotatingSource( boxScalars,
		closureWith( "ParallelPressureFile" ) + boxTail ) ).getSource().anisotropy;
	BOOST_TEST( least.parallelPressureFile.empty() );
	BOOST_TEST( parse( rotatingSource( boxScalars, closureWith( "Fraction" ) + boxTail ) )
	            .getSource().anisotropy.fraction == 1.0 );
	BOOST_TEST( ( parse( rotatingSource( boxScalars, anisotropyTable + boxTail ) ).getSource().anisotropy.type
	              == meq::AnisotropyType::Prescribed ) );
}

BOOST_AUTO_TEST_CASE( the_closure_is_refused_where_it_cannot_be_posed )
{
	struct Refusal
	{
		char const * what;
		std::string tail;
		std::string after;
		char const * key;
	};
	std::vector< Refusal > const refusals = {
		{ "with no Species", closureWith( "Species" ), "", "source.anisotropy.Species" },
		{ "a Species there is none of", closureWith( "Species", "Species = \"tritium\"\n" ), "",
		  "source.anisotropy.Species" },
		{ "with no PinnedSpecies", closureWith( "PinnedSpecies" ), "", "source.anisotropy.PinnedSpecies" },
		{ "a PinnedSpecies there is none of", closureWith( "PinnedSpecies", "PinnedSpecies = \"e\"\n" ), "",
		  "source.anisotropy.PinnedSpecies" },
		{ "with no PressureFile", closureWith( "PressureFile" ), "", "source.anisotropy.PressureFile" },
		{ "with no BracketFile", closureWith( "BracketFile" ), "", "source.anisotropy.BracketFile" },
		{ "an empty ParallelPressureFile", closureWith( "ParallelPressureFile", "ParallelPressureFile = \"\"\n" ), "",
		  "source.anisotropy.ParallelPressureFile" },
		{ "Fraction = nan", closureWith( "Fraction", "Fraction = nan\n" ), "", "source.anisotropy.Fraction" },
		{ "Fraction = 1.5", closureWith( "Fraction", "Fraction = 1.5\n" ), "", "source.anisotropy.Fraction" },
		{ "the prescribed Delta's Amplitude", closureWith( "", "Amplitude = 1.0\n" ), "", "source.anisotropy.Amplitude" },
		{ "the prescribed Delta's table", closureWith( "", "FluxShapeFile = \"f.dat\"\n" ), "",
		  "source.anisotropy.FluxShapeFile" },
		{ "geq's fast_fraction", closureWith( "", "FastFraction = 0.0\n" ), "", "source.anisotropy.FastFraction" },
		{ "beside [source.extension]", closureKeys + "\n[source.extension]\nType = \"smooth\"\n", "",
		  "source.anisotropy.Type" },
		{ "beside [adaptivity]", closureKeys, "\n[adaptivity]\nEnabled = true\n", "adaptivity.Enabled" } };
	for ( Refusal const & r : refusals )
	{
		std::string const key = refusedKey( rotatingSource( boxScalars, r.tail + boxTail ) + r.after );
		BOOST_TEST( key == r.key, r.what << ": refused at '" << key << "' where the refusal belongs at '" << r.key << "'" );
	}
	// The prescribed Delta takes none of the closure's keys.
	for ( char const * line : { "Species = \"deuterium\"\n", "BracketFile = \"b.dat\"\n", "Fraction = 1.0\n" } )
		BOOST_TEST( refusedKey( rotatingSource( boxScalars, anisotropyTable + line + boxTail ) )
		            .rfind( "source.anisotropy.", 0 ) == 0u, line );
	// A generated mesh has to have faces on z = 0, where the tables' corner is.
	{
		std::string const table = closureWith( "PinnedSpecies", "PinnedSpecies = \"electron\"\n" ) + "\n[boundary]\n";
		BOOST_TEST( refusedKey( shippedMirrorWith( "[boundary]", table ) ) == "mesh.generate.Symmetric" );
		std::string symmetric = shippedMirrorWith( "[boundary]", table );
		symmetric.insert( symmetric.find( "\nAlignPlasma = true" ) + 1, "Symmetric = true\n" );
		BOOST_TEST( refusedKey( symmetric ).empty(), refusalMessage( symmetric ) );
	}
	// A source with no species has no bracket to replace.
	BOOST_TEST( refusedKey( mhdSource( boxScalars, closureKeys + boxTail ) ) == "source.anisotropy.Type" );
}

BOOST_AUTO_TEST_SUITE_END()

// ---------------------------------------------------------------------------
// REFUSALS A USER CAN REACH, EACH AT THE KEY TO EDIT. Every refusal sits
// beside a control that parses, so one that fired for another reason shows
// as its control failing, not as a pass.
// ---------------------------------------------------------------------------

namespace
{
	/// @a text with @a from replaced by @a to; @a from must occur exactly once.
	std::string with( std::string text, std::string const & from, std::string const & to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "no '" << from << "' to replace" );
		BOOST_TEST_REQUIRE( text.find( from, at + 1 ) == std::string::npos, "'" << from << "' twice" );
		return text.replace( at, from.size(), to );
	}

	/// A normalised mhd source on minimal()'s mesh; the profile files are not
	/// opened by the parse.
	std::string normalisedMhd( std::string const & head, std::string const & tail = "" )
	{
		return withSource( "[source]\nType = \"mhd\"\nPPrimeFile = \"profiles/pprime.dat\"\n"
		                   "GGPrimeFile = \"profiles/ggprime.dat\"\nNormalised = true\nPsiAxis = 0.1\n"
		                   + head + tail );
	}

	/// A half-disc generator block on a Solov'ev source, @a extra in the block.
	std::string generated( std::string const & extra )
	{
		return "[mesh]\nFile = \"m.msh\"\n\n[mesh.generate]\nTool = \"halfdisc\"\n"
		       "Radius = 3.4\nSize = 0.4\n" + extra +
		       "\n[discretisation]\nPolynomialDegree = 2\n\n[source]\nType = \"soloviev\"\nA = -0.52\n";
	}
}

BOOST_AUTO_TEST_SUITE( refusals_at_their_keys )

/// The document's shape: a required table missing, a table written as a
/// value, an integer too wide for the int it lands in.
BOOST_AUTO_TEST_CASE( the_documents_tables_and_integers_are_checked )
{
	BOOST_TEST( refusedKey( minimal() ).empty() );

	std::string const noMesh = with( minimal(), "[mesh]\nRMin = 0.2\nRMax = 1.8\nZMin = -1.6\nZMax = 1.6\n", "" );
	BOOST_TEST( refusedKey( noMesh ) == "mesh" );
	BOOST_TEST( refusalMessage( noMesh ).find( "required table [mesh] is missing" ) != std::string::npos,
	            refusalMessage( noMesh ) );

	// A bare key belongs to the table above it, so the value goes first.
	std::string const scalarTable = "discretisation = 2\n"
	                                + with( minimal(), "[discretisation]\nPolynomialDegree = 2\n", "" );
	BOOST_TEST( refusedKey( scalarTable ) == "discretisation" );
	BOOST_TEST( refusalMessage( scalarTable ).find( "must be a table" ) != std::string::npos,
	            refusalMessage( scalarTable ) );

	std::string const wide = with( minimal(), "PolynomialDegree = 2", "PolynomialDegree = 4294967298" );
	BOOST_TEST( refusedKey( wide ) == "discretisation.PolynomialDegree" );
	BOOST_TEST( refusalMessage( wide ).find( "out of range" ) != std::string::npos, refusalMessage( wide ) );
}

/// [source] ExcludeAttributes: positive element attributes, as an array, on a
/// normalised source only -- elsewhere there is no plasma support to take
/// elements out of.
BOOST_AUTO_TEST_CASE( exclude_attributes_are_positive_and_normalised_only )
{
	{
		Configuration const c = parse( normalisedMhd( "ExcludeAttributes = [ 30, 31 ]\n" ) );
		BOOST_TEST( ( c.getSource().excludeAttributes == std::vector< int >{ 30, 31 } ) );
	}
	BOOST_TEST( refusedKey( normalisedMhd( "ExcludeAttributes = 30\n" ) ) == "source.ExcludeAttributes" );
	BOOST_TEST( refusedKey( normalisedMhd( "ExcludeAttributes = [ 30, 0 ]\n" ) ) == "source.ExcludeAttributes[1]" );
	BOOST_TEST( refusedKey( with( normalisedMhd( "ExcludeAttributes = [ 30 ]\n" ), "Normalised = true\nPsiAxis = 0.1\n",
	                              "" ) ) == "source.ExcludeAttributes" );
}

/// A profile's scale must be finite, its file non-empty, and a prescribed
/// plasma current finite.
BOOST_AUTO_TEST_CASE( profile_keys_are_refused_at_their_own_key )
{
	BOOST_TEST( refusedKey( rotating( "Omega = 1.0\n" ) ).empty() );
	BOOST_TEST( refusedKey( rotating( "Omega = 1.0\nOmegaScale = inf\n" ) ) == "source.OmegaScale" );
	BOOST_TEST( refusedKey( rotating( "Omega = 1.0\nOmegaScale = nan\n" ) ) == "source.OmegaScale" );
	BOOST_TEST( refusedKey( rotating( "OmegaFile = \"\"\n" ) ) == "source.OmegaFile" );

	BOOST_TEST( refusedKey( normalisedMhd( "PlasmaCurrent = 1.0e6\n" ) ).empty() );
	BOOST_TEST( refusedKey( normalisedMhd( "PlasmaCurrent = inf\n" ) ) == "source.PlasmaCurrent" );
}

BOOST_AUTO_TEST_CASE( a_misspelt_boundary_type_is_refused )
{
	std::string const zero = minimal() + "\n[boundary]\nType = \"zero\"\n";
	BOOST_TEST( refusedKey( zero ).empty() );
	std::string const misspelt = with( zero, "Type = \"zero\"", "Type = \"dirichlet\"" );
	BOOST_TEST( refusedKey( misspelt ) == "boundary.Type" );
	BOOST_TEST( refusalMessage( misspelt ).find( "\"exact\"" ) != std::string::npos,
	            "the refusal lists what is accepted" );
}

/// [boundary.limiter] is a prescribed point OR the meshed limiter surface's
/// attribute, which is positive.
BOOST_AUTO_TEST_CASE( a_limiter_is_a_point_or_a_surface )
{
	std::string const surface = normalisedMhd( "", "\n[boundary]\nType = \"zero\"\n\n[boundary.limiter]\n"
	                                               "SurfaceAttribute = 20\n" );
	{
		Configuration const c = parse( surface );
		BOOST_TEST( c.getBoundary().limiter.given );
		BOOST_TEST( c.getBoundary().limiter.surfaceAttribute == 20 );
	}
	BOOST_TEST( refusedKey( with( surface, "SurfaceAttribute = 20", "SurfaceAttribute = 0" ) )
	            == "boundary.limiter.SurfaceAttribute" );
	BOOST_TEST( refusedKey( with( surface, "SurfaceAttribute = 20", "SurfaceAttribute = 20\nR = 1.0\nZ = 0.0" ) )
	            == "boundary.limiter.SurfaceAttribute" );
}

/// [solver] keys that would be read and do nothing, or describe no solve.
BOOST_AUTO_TEST_CASE( solver_keys_are_refused_at_their_own_key )
{
	BOOST_TEST( refusedKey( minimal() + "\n[solver]\nNewtonRelativeTolerance = 1.0e-10\n" ).empty() );
	BOOST_TEST( refusedKey( minimal() + "\n[solver]\nNewtonRelativeTolerance = 0.0\n" )
	            == "solver.NewtonRelativeTolerance" );
	BOOST_TEST( refusedKey( minimal() + "\n[solver]\nXPointMeritWeight = 1.0\n" ) == "solver.XPointMeritWeight" );
}

/// [output]'s grid: at least two nodes each way, and a finite extent.
BOOST_AUTO_TEST_CASE( the_output_grid_is_checked )
{
	std::string const grid = minimal() + "\n[output]\nGridNR = 5\nGridNZ = 5\nGridRMin = 0.3\nGridRMax = 1.5\n";
	{
		Configuration const c = parse( grid );
		BOOST_TEST( c.getOutput().gridRMin == 0.3 );
		BOOST_TEST( c.getOutput().gridRMax == 1.5 );
	}
	BOOST_TEST( refusedKey( with( grid, "GridNZ = 5", "GridNZ = 1" ) ) == "output.GridNZ" );
	BOOST_TEST( refusedKey( with( grid, "GridRMin = 0.3", "GridRMin = nan" ) ) == "output.GridRMin" );
	BOOST_TEST( refusedKey( with( grid, "GridRMax = 1.5", "GridRMax = inf" ) ) == "output.GridRMax" );
}

/// [initialguess]: the conductors' guess needs conductors, the grid
/// function's a file, the bump a positive width.
BOOST_AUTO_TEST_CASE( an_initial_guess_has_what_it_is_built_from )
{
	std::string const coil = "\n[[coils]]\nName = \"PF\"\nCentreR = 1.6\nCentreZ = 0.8\n"
	                         "HalfWidth = 0.1\nHalfHeight = 0.05\nCurrent = 1.0e5\n";
	std::string const conductors = "\n[initialguess]\nType = \"conductors\"\n";
	{
		Configuration const c = parse( minimal() + conductors + coil );
		BOOST_TEST( ( c.getInitialGuess().type == meq::InitialGuessType::Conductors ) );
	}
	BOOST_TEST( refusedKey( minimal() + conductors ) == "initialguess.Type" );
	BOOST_TEST( refusedKey( minimal() + "\n[initialguess]\nType = \"gridfunction\"\n" ) == "initialguess.File" );

	std::string const bump = minimal() + "\n[initialguess]\nType = \"bump\"\nCentreR = 1.0\nRadiusR = 0.3\n";
	BOOST_TEST( refusedKey( bump ).empty() );
	BOOST_TEST( refusedKey( with( bump, "RadiusR = 0.3", "RadiusR = 0.0" ) ) == "initialguess.RadiusR" );
	BOOST_TEST( refusedKey( with( bump, "RadiusR = 0.3", "RadiusR = 0.3\nRadiusZ = -0.1" ) ) == "initialguess.RadiusR" );
}

BOOST_AUTO_TEST_CASE( adaptivity_keys_are_refused_at_their_own_key )
{
	std::string const adaptive = minimal() + "\n[adaptivity]\nEnabled = true\nMaxIterations = 3\nTargetError = 1.0e-4\n";
	BOOST_TEST( refusedKey( adaptive ).empty() );
	BOOST_TEST( refusedKey( with( adaptive, "MaxIterations = 3", "MaxIterations = 0" ) ) == "adaptivity.MaxIterations" );
	BOOST_TEST( refusedKey( with( adaptive, "TargetError = 1.0e-4", "TargetError = 0.0" ) ) == "adaptivity.TargetError" );
	// SessionMargin, rho: in ( 0, 1 ], its default derived (Config.hpp), read
	// off it.
	BOOST_TEST( refusedKey( adaptive + "SessionMargin = 0.0\n" ) == "adaptivity.SessionMargin" );
	BOOST_TEST( refusedKey( adaptive + "SessionMargin = 1.5\n" ) == "adaptivity.SessionMargin" );
	BOOST_TEST( refusedKey( adaptive + "SessionMargin = 1\n" ).empty() );
	BOOST_TEST( parse( adaptive ).getAdaptivity().sessionMargin == meq::AdaptivityConfig::defaultSessionMargin );
	BOOST_TEST( parse( adaptive + "SessionMargin = 0.25\n" ).getAdaptivity().sessionMargin == 0.25 );
	// LabelRate, p: positive and finite, its default the label term's own
	// form (Config.hpp), read off it.
	BOOST_TEST( refusedKey( adaptive + "LabelRate = 0.0\n" ) == "adaptivity.LabelRate" );
	BOOST_TEST( refusedKey( adaptive + "LabelRate = -1.0\n" ) == "adaptivity.LabelRate" );
	BOOST_TEST( refusedKey( adaptive + "LabelRate = inf\n" ) == "adaptivity.LabelRate" );
	BOOST_TEST( parse( adaptive ).getAdaptivity().labelRate == meq::AdaptivityConfig::defaultLabelRate );
	BOOST_TEST( parse( adaptive + "LabelRate = 2\n" ).getAdaptivity().labelRate == 2.0 );
	// OneShot: a boolean, off by default (the user's decision, M-685).
	BOOST_TEST( refusedKey( adaptive + "OneShot = 1\n" ) == "adaptivity.OneShot" );
	BOOST_TEST( !parse( adaptive ).getAdaptivity().oneShot );
	BOOST_TEST( parse( adaptive + "OneShot = true\n" ).getAdaptivity().oneShot );
}

/// WHAT THE ADAPTIVE LOOP STOPS ON is read off which keys the file gives
/// (ADAPTIVE-SESSION-PLAN.md section 1): TargetError when given, whatever
/// [accuracy] says; [accuracy] Target when it is given and TargetError is
/// not; TargetError's default when neither is.
BOOST_AUTO_TEST_CASE( the_adaptive_stop_follows_the_keys_given )
{
	std::string const adaptive = minimal() + "\n[adaptivity]\nEnabled = true\n";
	std::string const target = "\n[accuracy]\nTarget = 1.0e-4\n";
	{
		Configuration const c = parse( adaptive );
		BOOST_TEST( !c.getAdaptivity().targetErrorGiven );
		BOOST_TEST( !c.getAccuracy().targetGiven );
	}
	{
		Configuration const c = parse( adaptive + target );
		BOOST_TEST( !c.getAdaptivity().targetErrorGiven );
		BOOST_TEST( c.getAccuracy().targetGiven );
		BOOST_TEST( c.getAccuracy().target == 1.0e-4 );
	}
	{
		Configuration const c = parse( adaptive + "TargetError = 1.0e-5\n" + target );
		BOOST_TEST( c.getAdaptivity().targetErrorGiven );
		BOOST_TEST( c.getAccuracy().targetGiven );
	}
}

/// [conductors]: what is read only of subtracted conductors is refused on
/// meshed ones, and a filament size is positive.
BOOST_AUTO_TEST_CASE( conductor_keys_need_the_model_that_reads_them )
{
	std::string const coil = "\n[[coils]]\nName = \"PF\"\nCentreR = 1.6\nCentreZ = 0.8\n"
	                         "HalfWidth = 0.1\nHalfHeight = 0.05\nCurrent = 1.0e5\n";
	std::string const filament = minimal() + "\n[conductors]\nModel = \"filament\"\nFilamentSize = 0.05\n" + coil;
	{
		Configuration const c = parse( filament );
		BOOST_TEST( c.getConductors().filamentSize == 0.05 );
	}
	BOOST_TEST( refusedKey( with( filament, "FilamentSize = 0.05", "FilamentSize = -0.05" ) )
	            == "conductors.FilamentSize" );
	BOOST_TEST( refusedKey( with( filament, "Model = \"filament\"\nFilamentSize = 0.05",
	                              "Model = \"meshed\"\nInterpolatedFlux = true" ) ) == "conductors.InterpolatedFlux" );
	BOOST_TEST( refusedKey( with( filament, "Model = \"filament\"\nFilamentSize = 0.05",
	                              "Model = \"meshed\"\nCacheFile = \"psi_c.nc\"" ) ) == "conductors.CacheFile" );
}

/// [mesh] and [mesh.generate]: lengths that are not geometry.
BOOST_AUTO_TEST_CASE( mesh_lengths_are_checked )
{
	BOOST_TEST( refusedKey( with( minimal(), "RMin = 0.2", "RMin = -0.2" ) ) == "mesh.RMin" );
	BOOST_TEST( refusedKey( with( minimal(), "ZMax = 1.6", "ZMax = 1.6\nRefinementLevels = -1" ) )
	            == "mesh.RefinementLevels" );

	BOOST_TEST( refusedKey( generated( "CoilSize = 0.05\n" ) ).empty() );
	BOOST_TEST( refusedKey( generated( "CoilSize = -0.05\n" ) ) == "mesh.generate.CoilSize" );

	// The vessel: an array of alternating R and Z, at least three points, R >= 0.
	std::string const vessel = "Vessel = [ 0.5, -1.0, 2.0, -1.0, 2.0, 1.0, 0.5, 1.0 ]\n";
	{
		Configuration const c = parse( generated( vessel ) );
		BOOST_TEST( c.getMesh().generate.vessel.size() == 8u );
	}
	BOOST_TEST( refusedKey( generated( "Vessel = 0.5\n" ) ) == "mesh.generate.Vessel" );
	BOOST_TEST( refusedKey( generated( "Vessel = [ 0.5, -1.0, 2.0, -1.0, 2.0 ]\n" ) ) == "mesh.generate.Vessel" );
	BOOST_TEST( refusedKey( generated( "Vessel = [ 0.5, -1.0, 2.0, -1.0 ]\n" ) ) == "mesh.generate.Vessel" );
	BOOST_TEST( refusedKey( generated( "Vessel = [ -0.5, -1.0, 2.0, -1.0, 2.0, 1.0 ]\n" ) ) == "mesh.generate.Vessel" );
}

/// The typed accessors refuse the wrong type rather than reading a variant
/// that is not there, and the permeability is the source's own.
BOOST_AUTO_TEST_CASE( a_source_is_read_as_the_type_it_is )
{
	Configuration const soloviev = parse( minimal() );
	BOOST_CHECK_EXCEPTION( soloviev.getSource().getRotating(), ConfigError,
	                       []( ConfigError const & e ) { return e.getKey() == "source.Type"; } );

	Configuration const spun = parse( rotating( "Mu0 = 2.5\n" ) );
	BOOST_TEST( spun.getSource().permeability() == 2.5 );
	BOOST_TEST( spun.getSource().getRotating().mu0 == 2.5 );
}

/*
 * INPUT PATHS ARE RELATIVE TO THE FILE THAT NAMES THEM. A text parsed with a
 * directory reads its relative inputs from there and leaves an absolute one
 * alone; the document route, parsed once and configured from, is the same
 * answer; and without a directory nothing is resolved.
 */
BOOST_AUTO_TEST_CASE( input_paths_are_resolved_against_the_directory_given )
{
	std::string const text = with( normalisedMhd( "" ), "GGPrimeFile = \"profiles/ggprime.dat\"",
	                               "GGPrimeFile = \"/abs/ggprime.dat\"" )
	                         + "\n[initialguess]\nType = \"gridfunction\"\nFile = \"guess.nc\"\n";
	std::string const directory = "/data/run";

	Configuration const resolved = Configuration::fromString( text, "a.toml", directory );
	BOOST_TEST( resolved.getSource().getMHD().pPrimeFile == "/data/run/profiles/pprime.dat" );
	BOOST_TEST( resolved.getSource().getMHD().ggPrimeFile == "/abs/ggprime.dat" );
	BOOST_TEST( resolved.getInitialGuess().file == "/data/run/guess.nc" );

	Configuration const viaDocument = Configuration::fromDocument(
		Configuration::documentFromString( text, "a.toml" ), "a.toml", directory );
	BOOST_TEST( viaDocument.getSource().getMHD().pPrimeFile == resolved.getSource().getMHD().pPrimeFile );
	BOOST_TEST( viaDocument.getSource().getMHD().ggPrimeFile == resolved.getSource().getMHD().ggPrimeFile );
	BOOST_TEST( viaDocument.getInitialGuess().file == resolved.getInitialGuess().file );

	Configuration const unresolved = Configuration::fromString( text, "a.toml", "" );
	BOOST_TEST( unresolved.getSource().getMHD().pPrimeFile == "profiles/pprime.dat" );
}

BOOST_AUTO_TEST_SUITE_END()
