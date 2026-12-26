#define BOOST_TEST_MODULE DriverAcceptance
#include <boost/test/unit_test.hpp>

#include "mfem.hpp"

#include "ReproducibleTrace.hpp"
#include "RoundOffFloor.hpp"
#include "SourceTree.hpp"
#include "VtuReader.hpp"

#include "meq/BoundaryShape.hpp"
#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/Estimator.hpp"
#include "meq/ExteriorDtN.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Output.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/SafetyFactor.hpp"
#include "meq/Source.hpp"
#include "meq/Sampler.hpp"
#include "meq/LevelSet.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <iterator>
#include <limits>
#include <utility>
#include <memory>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

#include <sys/stat.h>

/*
 * THE DRIVER, END TO END.
 *
 * Everything else in this suite calls GradShafranovSolver directly. Until stage
 * 7e nothing exercised the path a USER takes -- config file in, files out --
 * and CLAUDE.md recorded for six stages that "meq is reachable only through its
 * test suite". This is the test that stops that being true.
 *
 * What it checks that the library tests cannot:
 *
 *   - the configuration actually reaches the solver. A driver that parsed
 *     PolynomialDegree and then built degree 1 anyway would pass every
 *     convergence test in the tree, because none of them goes through Config.
 *   - psi is written, and is the psi that was SOLVED FOR. The stored
 *     GridFunction is read back and compared against the same problem driven
 *     through the library directly, which is what catches a driver that wrote
 *     the flux into the potential's file, or wrote the iterate before
 *     RecoverFEMSolution, or flipped a sign on the way out.
 *   - the exit codes mean what they say. A shell script driving a parameter
 *     scan is a first-class caller, and "it printed something" is not an
 *     interface.
 *
 * WHY THE COMPARISON IS AGAINST THE LIBRARY AND NOT AGAINST THE CLOSED FORM.
 * The obvious test -- run the Solov'ev example, compare to Soloviev.hpp -- is
 * wrong, and measuring it is what showed that: it differs by 7.2e-1 in L2.
 * examples/soloviev-nstx.toml poses psi = 0 on the RECTANGLE, and the NSTX
 * Solov'ev's psi = 0 is the separatrix, a curved contour through an X-point.
 * Those are different problems and the driver is solving the one it was asked
 * for. Reproducing the closed form needs the extension path, which the driver
 * refuses to configure today rather than silently solving on the mesh boundary.
 *
 * So this asserts what a driver test can honestly assert: that the same
 * configuration reaches the same answer whether it goes through a TOML file or
 * through the API. SolovievConvergence is where the discretisation is measured
 * against a closed form, and it imposes the exact trace to do it.
 *
 */

using meq::test::shippedConfig;
using meq::test::sourcePath;

namespace
{
	/// Where the driver binary is. CMake passes it, because the test cannot
	/// know the build directory's layout and guessing "../meq" is how a test
	/// starts silently not running the thing it claims to.
	char const *driver()
	{
		return MEQ_DRIVER_PATH;
	}

	/// THE FORMATS BESIDE THE `.nc`, ASKED FOR ON EVERY SOLVE IN THIS FILE.
	/// The driver writes only the `.nc` by default; the cases here read the
	/// `.mesh`, the `.gf`s and the VTK back, so they ask for them as a user
	/// would. What the default writes, and that meq-convert makes the same
	/// files from it, is OutputConversion's to assert.
	char const *const formats = " --gf --vtk";

	/// The driver's flag for PARDISO's reproducible mode at the suite's N, for
	/// runs a case compares with another to the bit or to the printed digit:
	/// threaded, PARDISO's bits move from run to run (ReproducibleTrace.hpp,
	/// M-620).
	std::string reproducibleFlag()
	{
		return " --trace-solver-reproducible " + std::to_string( meq::tests::reproducibleTraceThreads );
	}

	int run( std::string const &configFile, bool reproducible = false )
	{
		// MKL_NUM_THREADS=1 is inherited from the ctest environment, which
		// CMake sets for exactly the reason the other convergence tests record.
		// MKL_THREADING_LAYER is deliberately not set anywhere any more; see
		// tests/CMakeLists.txt. PARDISO's own calls take the OpenMP threads
		// whatever it says ([solver] TraceSolverThreads).
		std::string const command = std::string( driver() ) + formats + " " + configFile
		                            + ( reproducible ? reproducibleFlag() : std::string() )
		                            + " > /dev/null 2>&1";
		int const status = std::system( command.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	}

	bool exists( std::string const &path )
	{
		std::ifstream stream( path );
		return stream.good();
	}

	/// A file's whole text, for the ncdump reads below.
	std::string slurp( std::string const &path )
	{
		std::ifstream stream( path );
		return std::string( ( std::istreambuf_iterator<char>( stream ) ),
		                      std::istreambuf_iterator<char>() );
	}

	/// The header of a NetCDF file, through ncdump rather than through meq's own
	/// writer -- so the check does not share code with the thing it checks.
	/// Empty if ncdump could not read it.
	std::string ncdumpHeader( std::string const &path )
	{
		std::string const scratch = "driver-acceptance-header.txt";
		std::string const command = "ncdump -h " + path + " > " + scratch + " 2>&1";
		if ( std::system( command.c_str() ) != 0 )
			return std::string();

		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );
		return text;
	}

	/// One variable's values out of a NetCDF file, through ncdump. The name is
	/// looked for AFTER the `data:` marker rather than anywhere in the file,
	/// because a variable's name also appears in its own declaration and in
	/// every one of its attributes. Empty if ncdump could not read the file or
	/// the variable is not in it, which is the distinction the callers below
	/// assert on. A fill value prints as `_` and is skipped rather than parsed,
	/// so a short vector means fills were met.
	std::vector<double> ncdumpVariable( std::string const &path,
	                                    std::string const &name )
	{
		std::string const scratch = "driver-acceptance-variable.txt";
		std::string const command =
			"ncdump -v " + name + " " + path + " > " + scratch + " 2>/dev/null";
		if ( std::system( command.c_str() ) != 0 )
			return std::vector<double>();

		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );

		std::size_t at = text.find( "\ndata:" );
		if ( at == std::string::npos )
			return std::vector<double>();
		at = text.find( "\n " + name + " = ", at );
		if ( at == std::string::npos )
			return std::vector<double>();

		std::vector<double> values;
		char const *cursor = text.c_str() + at + name.size() + 5;
		while ( *cursor != '\0' && *cursor != ';' )
		{
			char *end = nullptr;
			double const value = std::strtod( cursor, &end );
			if ( end == cursor )
			{
				++cursor;
				continue;
			}
			values.push_back( value );
			cursor = end;
		}
		return values;
	}

	/// Where the wrapper is. Passed by CMake beside the driver, for the same
	/// reason: a test that guessed the path would keep passing while running
	/// nothing.
	char const *wrapper()
	{
		return MEQ_RUN_PATH;
	}

	/// A command's standard output, with its exit status. The driver's
	/// --mesh-command mode prints to stdout and diagnoses on stderr, which is
	/// exactly so that a caller can do this.
	std::string captureStdout( std::string const &command, int *status )
	{
		std::string const scratch = "driver-acceptance-capture.txt";
		int const raw = std::system( ( command + " > " + scratch + " 2>/dev/null" ).c_str() );
		if ( status != nullptr )
			*status = WIFEXITED( raw ) ? WEXITSTATUS( raw ) : -1;

		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );
		return text;
	}

	/// A file's modification time in nanoseconds, or 0 if it is not there. The
	/// meshing tests below assert that a second run did NOT rewrite the mesh,
	/// which is a statement about this and about nothing in the file.
	long long modifiedAt( std::string const &path )
	{
		struct stat info;
		if ( ::stat( path.c_str(), &info ) != 0 )
			return 0;
		return static_cast<long long>( info.st_mtim.tv_sec ) * 1000000000LL
		       + info.st_mtim.tv_nsec;
	}

	/// One global attribute out of an ncdump header, as a double. NaN if it is
	/// not there, which every caller asserts against rather than ignores.
	double headerAttribute( std::string const &header, std::string const &name )
	{
		std::string const needle = ":" + name + " = ";
		std::size_t const at = header.find( needle );
		if ( at == std::string::npos )
			return std::nan( "" );
		return std::strtod( header.c_str() + at + needle.size(), nullptr );
	}

	/*
	 * ---- ER-1: THE ELEMENT TABLES, READ BACK ----
	 *
	 * Through ncdump at 17 digits and through the `.mesh` as text, so nothing
	 * here shares code with the writer or with MFEM's reader.
	 */

	/// One variable's values as ncdump prints them after `data:`, at 17
	/// significant digits: a quoted string loses its quotes, and a fill stays
	/// as `_` rather than being dropped, so positions survive.
	std::vector<std::string> ncdumpTokens( std::string const &path,
	                                       std::string const &name )
	{
		std::string const scratch = "driver-acceptance-tokens.txt";
		std::string const command = "ncdump -p 9,17 -v " + name + " " + path
		                            + " > " + scratch + " 2>/dev/null";
		std::vector<std::string> out;
		if ( std::system( command.c_str() ) != 0 )
			return out;
		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );

		std::size_t at = text.find( "\ndata:" );
		if ( at == std::string::npos )
			return out;
		// " =" and not " = ": a two-dimensional variable's values start on
		// the next line, and the loop below skips the whitespace either way.
		at = text.find( "\n " + name + " =", at );
		if ( at == std::string::npos )
			return out;
		at += name.size() + 4;
		while ( at < text.size() && text[ at ] != ';' )
		{
			char const c = text[ at ];
			if ( c == '"' )
			{
				std::size_t const end = text.find( '"', at + 1 );
				out.push_back( text.substr( at + 1, end - at - 1 ) );
				at = end + 1;
			}
			else if ( c == ',' || c == ' ' || c == '\n' )
				++at;
			else
			{
				std::size_t end = at;
				while ( end < text.size() && text[ end ] != ',' && text[ end ] != ';'
				        && text[ end ] != ' ' && text[ end ] != '\n' )
					++end;
				out.push_back( text.substr( at, end - at ) );
				at = end;
			}
		}
		return out;
	}

	std::vector<double> ncdumpNumbers( std::string const &path,
	                                   std::string const &name )
	{
		std::vector<double> out;
		for ( std::string const &one : ncdumpTokens( path, name ) )
			out.push_back( one == "_" ? std::nan( "" )
			                          : std::strtod( one.c_str(), nullptr ) );
		return out;
	}

	/// A linear MFEM mesh's element count and area, read as TEXT -- the
	/// `elements` and `vertices` sections, with the shoelace over each
	/// element's vertex polygon. A mesh with a `nodes` section is curved and
	/// this cannot measure it, which the caller is told by a negative area.
	std::pair<int, double> linearMeshArea( std::string const &path )
	{
		std::ifstream in( path );
		std::string word;
		std::vector<std::vector<int>> elements;
		std::vector<double> x, y;
		bool curved = false;
		while ( in >> word )
		{
			if ( word == "elements" )
			{
				int count = 0;
				in >> count;
				for ( int e = 0; e < count; ++e )
				{
					int attribute = 0, geometry = 0;
					in >> attribute >> geometry;
					int const corners = geometry == 2 ? 3 : geometry == 3 ? 4 : 0;
					if ( corners == 0 )
						return { -1, -1.0 };
					std::vector<int> v( static_cast<std::size_t>( corners ) );
					for ( int &one : v )
						in >> one;
					elements.push_back( v );
				}
			}
			else if ( word == "boundary" )
			{
				int count = 0;
				in >> count;
				std::string line;
				std::getline( in, line );
				for ( int b = 0; b < count; ++b )
					std::getline( in, line );
			}
			else if ( word == "vertices" )
			{
				int count = 0, dimension = 0;
				in >> count >> dimension;
				x.resize( static_cast<std::size_t>( count ) );
				y.resize( static_cast<std::size_t>( count ) );
				for ( int v = 0; v < count; ++v )
					in >> x[ static_cast<std::size_t>( v ) ] >> y[ static_cast<std::size_t>( v ) ];
			}
			else if ( word == "nodes" )
				curved = true;
		}
		if ( curved || x.empty() )
			return { static_cast<int>( elements.size() ), -1.0 };

		double area = 0.0;
		for ( std::vector<int> const &v : elements )
		{
			double twice = 0.0;
			for ( std::size_t i = 0; i < v.size(); ++i )
			{
				std::size_t const a = static_cast<std::size_t>( v[ i ] );
				std::size_t const b = static_cast<std::size_t>( v[ ( i + 1 ) % v.size() ] );
				twice += x[ a ]*y[ b ] - x[ b ]*y[ a ];
			}
			area += 0.5*std::fabs( twice );
		}
		return { static_cast<int>( elements.size() ), area };
	}

	/// What a case knows about its own coils: the circuit each is wired into
	/// by name, and its rectangle's area where the mesh is aligned to it.
	struct ExpectedCoil
	{
		std::string name;
		std::string circuit;
		double alignedArea;   ///< 4 HalfWidth HalfHeight, or NaN where not aligned
	};

	/// What the read-back found, for the case-specific assertions.
	struct ElementTables
	{
		double plasmaArea = std::nan( "" );
		double plasmaElements = std::nan( "" );
		double faults = std::nan( "" );
	};

	/**
	 * ER-1's BULLETS ON ONE `.nc`: the element count is the `.mesh`'s and the
	 * ragged counts sum to the entries; every element's fractions sum to one
	 * and its dense plasma fraction is its plasma entry; the material areas
	 * sum to the domain's, measured off the `.mesh` by the shoelace; each
	 * aligned coil's area is its rectangle's; and each coil's circuit is the
	 * one it is wired into, by name.
	 */
	ElementTables checkElementTables( std::string const &stem,
	                                  std::vector<ExpectedCoil> const &coils )
	{
		ElementTables found;
		std::string const nc = stem + ".nc";
		std::string const header = ncdumpHeader( nc );
		BOOST_TEST_REQUIRE( !header.empty(), nc << " is unreadable" );

		std::pair<int, double> const mesh = linearMeshArea( stem + ".mesh" );
		BOOST_TEST_REQUIRE( mesh.first > 0, stem << ".mesh has no elements this can read" );
		BOOST_TEST_REQUIRE( mesh.second > 0.0,
		                    stem << ".mesh is curved, so the shoelace cannot measure "
		                    "its area; this check needs another reference" );

		std::vector<double> const count = ncdumpNumbers( nc, "element_material_count" );
		std::vector<double> const material = ncdumpNumbers( nc, "element_material" );
		std::vector<double> const fraction = ncdumpNumbers( nc, "element_fraction" );
		std::vector<double> const plasma = ncdumpNumbers( nc, "element_plasma_fraction" );
		std::vector<double> const region = ncdumpNumbers( nc, "element_region" );
		BOOST_TEST_REQUIRE( static_cast<int>( count.size() ) == mesh.first,
		                    nc << " has " << count.size() << " element records and "
		                    << stem << ".mesh " << mesh.first << " elements; the "
		                    "record is indexed as the mesh's elements and must be of it" );
		BOOST_TEST( static_cast<int>( plasma.size() ) == mesh.first );
		BOOST_TEST( static_cast<int>( region.size() ) == mesh.first );
		BOOST_TEST( headerAttribute( header, "elements" ) == mesh.first );

		double entries = 0.0;
		for ( double const c : count )
			entries += c;
		BOOST_TEST_REQUIRE( entries == static_cast<double>( material.size() ),
		                    "the counts sum to " << entries << " and element_entry is "
		                    << material.size() << " long" );
		BOOST_TEST_REQUIRE( fraction.size() == material.size() );

		std::size_t at = 0;
		double worstSum = 0.0;
		int plasmaMismatch = 0;
		for ( std::size_t e = 0; e < count.size(); ++e )
		{
			double sum = 0.0;
			double ownPlasma = 0.0;
			for ( int i = 0; i < static_cast<int>( count[ e ] ); ++i, ++at )
			{
				sum += fraction[ at ];
				if ( material[ at ] == 1.0 )
					ownPlasma = fraction[ at ];
			}
			worstSum = std::max( worstSum, std::fabs( sum - 1.0 ) );
			if ( e < plasma.size() && plasma[ e ] != ownPlasma )
				++plasmaMismatch;
		}
		BOOST_TEST( worstSum <= 1.0e-14, "an element's fractions sum to 1 +/- " << worstSum );
		BOOST_TEST( plasmaMismatch == 0, plasmaMismatch << " elements' element_plasma_fraction "
		            "is not their plasma entry in the ragged record" );

		// THE TABLE, and the areas by name.
		std::vector<std::string> const names = ncdumpTokens( nc, "material_name" );
		std::vector<double> const kinds = ncdumpNumbers( nc, "material_kind" );
		std::vector<double> const circuitOf = ncdumpNumbers( nc, "material_circuit" );
		std::vector<std::string> const circuitNames = ncdumpTokens( nc, "circuit_name" );
		BOOST_TEST_REQUIRE( names.size() >= 2u );
		BOOST_TEST_REQUIRE( kinds.size() == names.size() );
		BOOST_TEST_REQUIRE( circuitOf.size() == names.size() );
		BOOST_TEST( names[ 0 ] == "vacuum" );
		BOOST_TEST( names[ 1 ] == "plasma" );

		double total = 0.0;
		for ( std::string const &name : names )
		{
			double const area = headerAttribute( header, "material_area_" + name );
			BOOST_TEST_REQUIRE( std::isfinite( area ), nc << " has no material_area_" << name );
			total += area;
		}
		double const domainError = std::fabs( total - mesh.second )/mesh.second;
		std::printf( "    %s: %d elements, material areas %.15e against the mesh's "
		             "%.15e, %.1e apart\n", stem.c_str(), mesh.first, total,
		             mesh.second, domainError );
		// An area is a sum of ip.weight x |J|, both real_t, so it carries one
		// eps of the format relatively: 8.8e-09 here in single. M-272.
		BOOST_TEST( domainError <= meq::tests::scalarAgreementFloor( 1.0e-12, 1.0 ),
		            "the material areas sum to " << total << " and the domain is "
		            << mesh.second );

		BOOST_TEST( names.size() == coils.size() + 2u,
		            nc << " has " << names.size() - 2u << " coil rows for "
		            << coils.size() << " [[coils]] blocks" );
		for ( std::size_t k = 0; k < coils.size() && k + 2 < names.size(); ++k )
		{
			ExpectedCoil const &want = coils[ k ];
			std::size_t const row = k + 2;
			BOOST_TEST( names[ row ] == want.name );
			BOOST_TEST( kinds[ row ] == 2.0 );
			int const c = static_cast<int>( circuitOf[ row ] );
			BOOST_TEST_REQUIRE( ( c >= 0 && c < static_cast<int>( circuitNames.size() ) ),
			                    want.name << "'s material_circuit is " << c << " of "
			                    << circuitNames.size() << " circuits" );
			BOOST_TEST( circuitNames[ static_cast<std::size_t>( c ) ] == want.circuit,
			            want.name << " is in circuit \"" << circuitNames[ static_cast<std::size_t>( c ) ]
			            << "\" and was wired into \"" << want.circuit << "\"" );
			if ( std::isfinite( want.alignedArea ) )
			{
				double const area = headerAttribute( header, "material_area_" + want.name );
				BOOST_TEST( std::fabs( area - want.alignedArea )
				            <= meq::tests::scalarAgreementFloor( 1.0e-12*want.alignedArea,
				                                                 want.alignedArea ),
				            want.name << "'s area is " << area << " and its rectangle's "
				            << want.alignedArea << " on a mesh aligned to it" );
			}
		}

		// `default` APPEARS EXACTLY WHEN SOME COIL IS UNWIRED.
		bool const anyUnwired = std::any_of( coils.begin(), coils.end(),
			[]( ExpectedCoil const &one ) { return one.circuit == "default"; } );
		BOOST_TEST( ( std::count( circuitNames.begin(), circuitNames.end(),
		                          std::string( "default" ) ) == ( anyUnwired ? 1 : 0 ) ) );

		found.plasmaArea = headerAttribute( header, "material_area_plasma" );
		found.plasmaElements = headerAttribute( header, "region_elements_plasma" );
		found.faults = headerAttribute( header, "region_faults" );
		return found;
	}

	/**
	 * ONE CELL ARRAY OF A `.vtu`, AS ONE VALUE PER CELL: the value at the
	 * cell's first point, after counting the cells whose points disagree
	 * (@a spread) and the points that belong to other than exactly one cell
	 * (@a shared). Both counts zero is ER-2's "renders as a constant": an
	 * order-0 field written at points no two cells share. Read by hand
	 * (VtuReader.hpp), so nothing here is the writer's code.
	 */
	std::vector<double> vtuCellValues( std::string const &vtu, std::string const &name,
	                                   int &spread, int &shared )
	{
		std::vector<double> const connectivity = meq::tests::readVtuArray( vtu, "connectivity" );
		std::vector<double> const offsets = meq::tests::readVtuArray( vtu, "offsets" );
		std::vector<double> const values = meq::tests::readVtuArray( vtu, name );
		std::vector<double> out;
		spread = 0;
		shared = 0;
		BOOST_TEST_REQUIRE( !values.empty(), vtu << " has no array " << name );
		BOOST_TEST( meq::tests::vtuArrayIsPointData( vtu, name ) );
		std::vector<int> owners( values.size(), 0 );
		for ( std::size_t c = 0; c < offsets.size(); ++c )
		{
			std::size_t const begin = c == 0 ? 0 : static_cast<std::size_t>( offsets[ c - 1 ] );
			std::size_t const end = static_cast<std::size_t>( offsets[ c ] );
			double const first = values.at( static_cast<std::size_t>( connectivity.at( begin ) ) );
			bool differs = false;
			for ( std::size_t k = begin; k < end; ++k )
			{
				std::size_t const point = static_cast<std::size_t>( connectivity[ k ] );
				++owners.at( point );
				differs = differs || values[ point ] != first;
			}
			spread += differs ? 1 : 0;
			out.push_back( first );
		}
		for ( int const n : owners )
			shared += n != 1 ? 1 : 0;
		return out;
	}

	/**
	 * ER-2 ON ONE ANSWER: the cell data of `<stem>/Cycle000000/proc000000.vtu`
	 * are the `.nc`'s element record, cell for cell -- `region` its
	 * `element_region`, `plasma_fraction` its `element_plasma_fraction`, the
	 * conductor columns the largest conductor entry of its ragged array (ties
	 * to the lower row), and the collection's own `attribute` cell data its
	 * `element_attribute`. Returns the region per cell.
	 */
	std::vector<double> checkVtuAgainstRecord( std::string const &stem )
	{
		std::string const nc = stem + ".nc";
		std::string const name = stem.substr( stem.find_last_of( '/' ) + 1 );
		std::string const vtu = stem + "/Cycle000000/proc000000.vtu";
		std::vector<double> const count = ncdumpNumbers( nc, "element_material_count" );
		std::vector<double> const material = ncdumpNumbers( nc, "element_material" );
		std::vector<double> const fraction = ncdumpNumbers( nc, "element_fraction" );
		std::vector<double> const kinds = ncdumpNumbers( nc, "material_kind" );
		BOOST_TEST_REQUIRE( !count.empty(), nc << " has no element record" );

		std::vector<double> conductor, share;
		std::size_t at = 0;
		for ( double const c : count )
		{
			double best = -1.0, bestShare = 0.0;
			for ( int i = 0; i < static_cast<int>( c ); ++i, ++at )
			{
				double const kind = kinds.at( static_cast<std::size_t>( material[ at ] ) );
				if ( kind < 2.0 )
					continue;
				if ( best < 0.0 || fraction[ at ] > bestShare
				     || ( fraction[ at ] == bestShare && material[ at ] < best ) )
				{
					best = material[ at ];
					bestShare = fraction[ at ];
				}
			}
			conductor.push_back( best );
			share.push_back( bestShare );
		}

		struct Expected { char const *array; std::vector<double> values; };
		std::vector<Expected> const expected = {
			{ "region", ncdumpNumbers( nc, "element_region" ) },
			{ "plasma_fraction", ncdumpNumbers( nc, "element_plasma_fraction" ) },
			{ "conductor_material", conductor },
			{ "conductor_fraction", share } };
		std::vector<double> regions;
		for ( Expected const &want : expected )
		{
			int spread = 0, shared = 0;
			std::vector<double> const cells = vtuCellValues( vtu, want.array, spread, shared );
			BOOST_TEST_REQUIRE( cells.size() == count.size(),
			                    vtu << " has " << cells.size() << " cells and " << nc
			                    << " " << count.size() << " elements" );
			BOOST_TEST( spread == 0, want.array << ": " << spread << " cells of " << vtu
			            << " do not carry one value at all their points" );
			BOOST_TEST( shared == 0, shared << " points of " << vtu << " are not in "
			            "exactly one cell, so an order-0 field is smeared across faces" );
			// The .vtu holds the record in this build's real_t and the .nc in
			// double, so the exact comparison is against the record rounded to
			// real_t -- the identity in double, float's rounding in single.
			int wrong = 0;
			for ( std::size_t c = 0; c < cells.size(); ++c )
				wrong += cells[ c ] != static_cast<double>(
					static_cast<mfem::real_t>( want.values.at( c ) ) ) ? 1 : 0;
			BOOST_TEST( wrong == 0, want.array << " disagrees with " << nc << " in "
			            << wrong << " of " << cells.size() << " cells" );
			if ( regions.empty() )
				regions = cells;
		}

		std::vector<double> const attribute = meq::tests::readVtuArray( vtu, "attribute" );
		BOOST_TEST( !meq::tests::vtuArrayIsPointData( vtu, "attribute" ) );
		BOOST_TEST( ( attribute == ncdumpNumbers( nc, "element_attribute" ) ),
		            "the VTK's attribute cell data are not the .nc's element_attribute" );
		std::printf( "    %s/%s.pvd: %zu cells carry the .nc's element record, "
		             "constant on every cell, no point shared\n",
		             stem.c_str(), name.c_str(), regions.size() );
		return regions;
	}

	/**
	 * ER-3 ON THE ROTATING MIRROR: `node_material( Z, R )` against the
	 * support and the copper, each evaluated HERE from what the file says.
	 *
	 * The plasma is `0 < Psi <= 1, |z| <= AxialEdge`, with
	 * `Psi = ( psi - psi_boundary )/( psi_axis - psi_boundary )` from the
	 * written `psi` and the two labels; the copper is the two rectangles of
	 * examples/mirror-rotating.toml, REPEATED here for the reason the other
	 * cases repeat their numbers. Both are asserted at every node more than
	 * one grid spacing from an edge -- a support edge, a rectangle's edge, or
	 * the domain's -- since a node within one spacing of a jump may round
	 * either way. How many disagree anywhere is printed, and is M-270.
	 */
	void checkMirrorNodeMaterial( std::string const &nc )
	{
		std::string const header = ncdumpHeader( nc );
		BOOST_TEST_REQUIRE( header.find( "int node_material(Z, R)" ) != std::string::npos,
		                    nc << " has no node_material( Z, R )" );
		double const axis = headerAttribute( header, "psi_axis" );
		double const boundary = headerAttribute( header, "psi_boundary" );
		double const axialEdge = headerAttribute( header, "plasma_support_axial_edge" );
		BOOST_TEST_REQUIRE( std::isfinite( axis ) );
		BOOST_TEST_REQUIRE( std::isfinite( boundary ) );
		BOOST_TEST_REQUIRE( axialEdge == 1.5 );

		std::vector<double> const radius = ncdumpNumbers( nc, "R" );
		std::vector<double> const height = ncdumpNumbers( nc, "Z" );
		std::vector<double> const psi = ncdumpNumbers( nc, "psi" );
		std::vector<double> const rows = ncdumpNumbers( nc, "node_material" );
		std::vector<double> const inside = ncdumpNumbers( nc, "inside" );
		std::vector<std::string> const names = ncdumpTokens( nc, "material_name" );
		int const nR = static_cast<int>( radius.size() );
		int const nZ = static_cast<int>( height.size() );
		std::size_t const nodes = static_cast<std::size_t>( nR )*static_cast<std::size_t>( nZ );
		BOOST_TEST_REQUIRE( psi.size() == nodes );
		BOOST_TEST_REQUIRE( rows.size() == nodes );
		BOOST_TEST_REQUIRE( inside.size() == nodes );
		BOOST_TEST_REQUIRE( ( names == std::vector<std::string>{ "vacuum", "plasma", "lower", "upper" } ) );

		// What each node is, independently: 0 vacuum, 1 plasma, 2/3 a pack.
		double const centreR = 0.82078441790868473, halfWidth = 0.035284417908684695;
		double const halfHeight = 0.5;
		auto independent = [ & ]( int i, int j ) -> int
		{
			std::size_t const at = static_cast<std::size_t>( j )*nR + i;
			double const r = radius[ static_cast<std::size_t>( i ) ];
			double const z = height[ static_cast<std::size_t>( j ) ];
			for ( int pack = 0; pack < 2; ++pack )
				if ( std::fabs( r - centreR ) <= halfWidth
				     && std::fabs( z - ( pack == 0 ? -1.5 : 1.5 ) ) <= halfHeight )
					return 2 + pack;
			double const normalised = ( psi[ at ] - boundary )/( axis - boundary );
			return normalised > 0.0 && normalised <= 1.0 && std::fabs( z ) <= axialEdge
			       ? 1 : 0;
		};

		int fillWrong = 0, near = 0, far = 0, farWrong = 0, anyWrong = 0;
		int plasmaNodes = 0, packNodes = 0;
		for ( int j = 0; j < nZ; ++j )
			for ( int i = 0; i < nR; ++i )
			{
				std::size_t const at = static_cast<std::size_t>( j )*nR + i;
				bool const isInside = inside[ at ] == 1.0;
				// -1 is the fill, which ncdump prints as `_`.
				bool const filled = std::isnan( rows[ at ] );
				if ( isInside == filled )
					++fillWrong;
				if ( !isInside || filled )
					continue;
				int const want = independent( i, j );
				int const got = static_cast<int>( rows[ at ] );
				plasmaNodes += got == 1 ? 1 : 0;
				packNodes += got >= 2 ? 1 : 0;
				anyWrong += got != want ? 1 : 0;

				// MORE THAN ONE SPACING FROM AN EDGE: every neighbour inside,
				// and judged the same as this node.
				bool edge = i == 0 || j == 0 || i + 1 == nR || j + 1 == nZ;
				for ( int dj = -1; dj <= 1 && !edge; ++dj )
					for ( int di = -1; di <= 1 && !edge; ++di )
					{
						std::size_t const next =
							static_cast<std::size_t>( j + dj )*nR + static_cast<std::size_t>( i + di );
						edge = inside[ next ] != 1.0 || independent( i + di, j + dj ) != want;
					}
				if ( edge )
				{
					++near;
					continue;
				}
				++far;
				farWrong += got != want ? 1 : 0;
			}

		std::printf( "    %s node_material: %d plasma and %d copper nodes; %d of %d "
		             "nodes away from an edge disagree with the support and the "
		             "rectangles evaluated from the file, %d within one spacing "
		             "of one, %d anywhere\n", nc.c_str(), plasmaNodes, packNodes,
		             farWrong, far, near, anyWrong );
		BOOST_TEST( fillWrong == 0, fillWrong << " nodes have node_material's fill "
		            "where inside is 1, or a row where it is 0" );
		BOOST_TEST( farWrong == 0, farWrong << " nodes more than a grid spacing from "
		            "any edge are not what 0 < Psi <= 1, |z| <= AxialEdge and the "
		            "rectangles make them. Plasma is judged on the written psi, "
		            "psi* + psi_c: a mask judged on psi* alone is the first suspect" );
		BOOST_TEST( plasmaNodes > 100, "the mirror's mask holds " << plasmaNodes
		            << " plasma nodes, too few for the comparison to mean anything" );
		BOOST_TEST( packNodes > 50 );
	}

	/*
	 * THE ROTATING SPECIES OF examples/rotating-*.toml, BY HAND.
	 *
	 * Every number is repeated from the file rather than read from it, for the
	 * reason the Solov'ev case records: a driver that parsed TemperatureScale
	 * and then ignored it would agree with a test that also read the file, and
	 * disagree with this one. The two examples share their species exactly, so
	 * they share this.
	 */
	double const rotatingKeV = 1.602176634e-16;      // J per keV
	double const rotatingOmega = 4.0e5;              // rad/s
	double const rotatingGGPrime = 0.8;              // T^2 m^2 per (Wb/rad)
	double const rotatingNormalisedGGPrime = 0.08;   // per unit Psi
	double const rotatingDensityScale = 1.0e20;      // m^-3, the table's unit
	double const rotatingReferenceRadius = 1.0;      // m

	std::shared_ptr<meq::Profile const> constantProfile( double value )
	{
		return std::make_shared<meq::ConstantProfile const>( value );
	}

	/// A constant written as `value` with `scale` beside it, exactly as
	/// loadEitherProfile() builds it from the TOML: the scale is a wrapper and
	/// not a multiplication done at parse time, and this reproduces that rather
	/// than assuming the two are the same.
	std::shared_ptr<meq::Profile const> scaledConstant( double value, double scale )
	{
		return std::make_shared<meq::ScaledProfile const>( constantProfile( value ),
		                                                   scale );
	}

	/*
	 * THE DENSITY IS A TABLE AND SO IT IS READ, WHICH IS NOT THE SAME
	 * CONCESSION AS READING THE TOML.
	 *
	 * The rule this file works to is that the CONFIGURATION's numbers are
	 * repeated here rather than parsed, so that a driver which mis-plumbs a key
	 * disagrees with the test. The profile table is not configuration: it is the
	 * run's data, the driver and this test are both entitled to it, and the
	 * alternative -- transcribing five knots and their slopes -- would fail for
	 * a typo rather than for a defect. What stays repeated is everything the
	 * TOML says ABOUT the table, which is the file name and DensityScale; an
	 * ignored scale still fails here by a factor of 1e20.
	 */
	std::shared_ptr<meq::Profile const> densityTable( std::string const &file )
	{
		return std::make_shared<meq::ScaledProfile const>(
			std::make_shared<meq::SplineProfile const>(
				meq::SplineProfile::fromFile( file ) ),
			rotatingDensityScale );
	}

	/// @param densityFile  the table the matching TOML names. The two examples
	///                     differ in it and in nothing else about their species:
	///                     one is a function of psi and the other of Psi, which
	///                     is the whole difference between the two files.
	std::vector<meq::Species> rotatingSpecies( std::string const &densityFile )
	{
		std::vector<meq::Species> species( 2 );

		species[ 0 ].mass = 3.3435837768e-27;                 // deuterium, kg
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = scaledConstant( 1.0, rotatingKeV );
		species[ 0 ].density = densityTable( densityFile );    // m^-3 on R_ref

		species[ 1 ].mass = 9.1093837015e-31;                 // electron, kg
		species[ 1 ].charge = -1.0;
		species[ 1 ].temperature = scaledConstant( 0.8, rotatingKeV );
		// Neutralising = true in the file: the density is what charge neutrality
		// determines, and the driver must derive the same one.
		species[ 1 ].density = meq::neutralisingDensity( species, 1 );

		return species;
	}

	/// The mesh both rotating examples ask for: the standard rectangle, 8 x 12
	/// cells, one uniform refinement.
	mfem::Mesh rotatingMesh()
	{
		double const minRadius = 0.6, maxRadius = 1.4, zMin = -0.6, zMax = 0.6;
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			8, 12, mfem::Element::TRIANGLE, false, maxRadius - minRadius, zMax - zMin );
		mesh.Transform( [ minRadius, zMin ]( mfem::Vector const &in, mfem::Vector &out )
		{
			out( 0 ) = in( 0 ) + minRadius;
			out( 1 ) = in( 1 ) + zMin;
		} );
		mesh.UniformRefinement();
		return mesh;
	}

	/// The first and last values of a NetCDF coordinate variable, through
	/// ncdump. The `.nc` carries the grid extent in `R` and `Z` themselves
	/// rather than as attributes, so this is where a caller reads it from --
	/// and going through ncdump keeps the check off MEQ's own writer.
	std::pair<double, double> coordinateRange( std::string const &path,
	                                           std::string const &name )
	{
		std::string const scratch = "driver-acceptance-coord.txt";
		std::string const command = "ncdump -v " + name + " " + path
		                            + " > " + scratch + " 2>&1";
		if ( std::system( command.c_str() ) != 0 )
			return { std::nan( "" ), std::nan( "" ) };

		std::string text = slurp( scratch );
		std::remove( scratch.c_str() );

		// The data section, which is where the values are -- the header above
		// it also contains the variable's name.
		std::size_t at = text.find( "data:" );
		if ( at == std::string::npos ) { return { std::nan( "" ), std::nan( "" ) }; }
		at = text.find( "\n " + name + " = ", at );
		if ( at == std::string::npos ) { return { std::nan( "" ), std::nan( "" ) }; }
		at += name.size() + 5;
		std::size_t const end = text.find( ';', at );
		if ( end == std::string::npos ) { return { std::nan( "" ), std::nan( "" ) }; }

		std::string const values = text.substr( at, end - at );
		double const first = std::strtod( values.c_str(), nullptr );
		std::size_t const last = values.find_last_of( ',' );
		double const back = last == std::string::npos
			? first : std::strtod( values.c_str() + last + 1, nullptr );
		return { first, back };
	}

	/// A stored GridFunction, on a mesh the caller keeps alive.
	mfem::GridFunction readGridFunction( std::string const &path, mfem::Mesh &mesh )
	{
		std::ifstream stream( path );
		BOOST_TEST_REQUIRE( stream.good(), "cannot open " << path );
		return mfem::GridFunction( &mesh, stream );
	}

	/// Every occurrence, because a coil pair has two of each key and replacing
	/// one of them would leave a configuration nobody wrote.
	std::string replaceAll( std::string text, std::string const &from,
	                        std::string const &to )
	{
		for ( std::size_t at = text.find( from ); at != std::string::npos;
		      at = text.find( from, at + to.size() ) )
			text.replace( at, from.size(), to );
		return text;
	}

	/*
	 * THE LARGEST VALUE OF ONE (R, Z) GRID VARIABLE IN A .nc, THROUGH ncdump.
	 *
	 * Read this way rather than through meq's own writer for the reason
	 * ncdumpHeader() gives, and read at all because a scalar the driver
	 * REPORTS has to be checkable against the field the driver WROTE. psi_ax
	 * is the largest NODAL value of psi_h -- a definition chosen because it
	 * makes the bordered Newton's row exactly -e_j -- and nothing in it says
	 * the largest nodal value is a magnetic axis. On a solve that latched onto
	 * a single spiking dof the two differ by a factor of thirty while every
	 * constraint sits at machine zero, so this is the only cheap thing that
	 * can tell those apart.
	 *
	 * NaN of the data section's fill values (`_`) are skipped rather than
	 * counted: a node outside the computational domain carries no answer.
	 */
	double gridPeak( std::string const &path, std::string const &variable )
	{
		std::string const scratch = "driver-acceptance-grid.txt";
		std::string const command = "ncdump -v " + variable + " " + path
		                            + " > " + scratch + " 2>&1";
		if ( std::system( command.c_str() ) != 0 )
			return std::nan( "" );

		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );

		// The data section, not the header: " psi =" on its own appears only
		// there, where the declaration reads "double psi(Z, R) ;" and the
		// attributes read "psi:long_name".
		std::size_t at = text.rfind( " " + variable + " =" );
		if ( at == std::string::npos )
			return std::nan( "" );
		at += variable.size() + 3;

		double peak = -std::numeric_limits<double>::infinity();
		char const *p = text.c_str() + at;
		char const *const end = text.c_str() + text.size();
		while ( p < end && *p != ';' )
		{
			if ( *p == '-' || *p == '+' || *p == '.'
			     || ( *p >= '0' && *p <= '9' ) )
			{
				char *stop = nullptr;
				double const value = std::strtod( p, &stop );
				if ( stop != p )
				{
					peak = std::max( peak, value );
					p = stop;
					continue;
				}
			}
			++p;
		}
		return peak;
	}

	/// ||stored - computed|| / ||computed||, the figure every case here prints.
	double relativeDifference( mfem::GridFunction const &stored,
	                           mfem::GridFunction const &computed )
	{
		mfem::Vector difference( stored );
		difference -= computed;
		return difference.Norml2()/std::max( 1.0e-300, static_cast<double>( computed.Norml2() ) );
	}

}

BOOST_AUTO_TEST_CASE( theDriverSolvesTheSolovievBenchmarkAndWritesIt )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/soloviev-nstx.toml" ) ) == 0,
	                    "the driver did not exit 0 on its own shipped example" );

	BOOST_TEST_REQUIRE( exists( "soloviev-nstx.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "soloviev-nstx_psi.gf" ) );
	BOOST_TEST_REQUIRE( exists( "soloviev-nstx_grad_psi.gf" ) );

	mfem::Mesh storedMesh( "soloviev-nstx.mesh", 1, 1 );
	std::ifstream stream( "soloviev-nstx_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same problem, set up by hand. The numbers below are the example's,
	// repeated deliberately rather than read from it: a driver that parsed
	// PolynomialDegree and then built degree 1 anyway would agree with a test
	// that also read the file, and disagree with this one.
	mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
		3, 4, mfem::Element::TRIANGLE, false, 1.9 - 0.1, 1.7 - ( -1.7 ) );
	mesh.Transform( []( mfem::Vector const &in, mfem::Vector &out )
	{
		out = in;
		out( 0 ) += 0.1;
		out( 1 ) += -1.7;
	} );
	for ( int i = 0; i < 3; ++i )
		mesh.UniformRefinement();

	meq::SolovievSource const source( -0.52 );
	mfem::ConstantCoefficient zero( 0.0 );

	meq::GradShafranovSolver solver( mesh, 3, 1.0 );
	solver.setSource( source );
	solver.setBoundaryData( zero );
	solver.solve();

	BOOST_TEST_REQUIRE( stored.Size() == solver.potential().Size(),
	                    "the driver wrote " << stored.Size() << " potential dofs "
	                    "where the same configuration gives "
	                    << solver.potential().Size() << ": the driver is not "
	                    "building the discretisation the file asks for" );

	mfem::Vector difference( stored );
	difference -= solver.potential();
	double const scale = std::max( 1.0e-300,
	                               static_cast<double>( solver.potential().Norml2() ) );
	double const relative = difference.Norml2()/scale;

	std::printf( "\n  driver vs library: ||psi_driver - psi_library|| / ||psi|| "
	             "= %.3e over %d dofs\n", relative, stored.Size() );
	std::fflush( stdout );

	// Both ran the same arithmetic in the same order, so this is round-off and
	// not a tolerance to be tuned. 1e-10 leaves room for the file round-trip,
	// which writes at precision 16.
	// **TO ROUND-OFF, AND ROUND-OFF IS A PROPERTY OF THE FORMAT.** The two runs
	// assemble the same problem through different code and do not sum it in the
	// same order, so in single they part at 2.55e-07 to 2.72e-05 relative --
	// about 230 eps at worst -- where in double they agree at 1e-16. The driver
	// mis-plumbing the configuration, or writing the wrong field, is O( 1 )
	// relative. exactAgreementFloor() is EXACTLY ZERO in double, so what runs
	// there is the historical bound to the bit. M-220.
	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver's stored psi differs from the library's by "
	            << relative << " relative. Same mesh, same degree, same source, "
	            "so this is the driver mis-plumbing the configuration or writing "
	            "the wrong field" );
}

/*
 * [output] GridRMin..GridZMax PUT THE GRID ON NODES SOMEBODY ELSE NAMED.
 *
 * The shipped Solov'ev case with a box well inside Gamma: the .nc's R and Z
 * must be exactly min + ( max - min ) i/( n - 1 ), meq::GridSampler's form, and psi at each node must
 * be the written psi* evaluated there by MFEM's own point search, a route that
 * shares nothing with meq::GridSampler. A driver that ignored the keys would
 * write Gamma's box; one that took them and sampled elsewhere would put the
 * right coordinates on the wrong values.
 *
 * THE EXTENTS ARE NOT ROUND ON PURPOSE. psi* is discontinuous between
 * elements, so a node on an edge has two values and the two point searches
 * may pick different elements: at 0.6 .. 1.4 the gap read 2.5e-09, a jump and
 * not a defect, and a symmetric box about R = 1 put its middle column on the
 * edge at R = 1.0 and read 1.6e-09 there and 3e-15 everywhere else. Off every
 * edge it is round-off.
 */
BOOST_AUTO_TEST_CASE( theGridCanBePlacedOnAnotherCodesNodes )
{
	std::string const shipped = shippedConfig( "examples/soloviev-nstx.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	double const rMin = 0.6123, rMax = 1.3911, zMin = -0.8123, zMax = 0.7531;
	int const nR = 9, nZ = 7;
	std::string text = replaceAll( shipped, "Prefix = \"soloviev-nstx\"",
	                               "Prefix = \"driver-acceptance-grid\"\n"
	                               "GridRMin = 0.6123\nGridRMax = 1.3911\n"
	                               "GridZMin = -0.8123\nGridZMax = 0.7531\n"
	                               "GridNR = 9\nGridNZ = 7" );
	BOOST_TEST_REQUIRE( text != shipped, "the prefix substitution matched nothing" );
	{
		std::ofstream file( "driver-acceptance-grid.toml" );
		file << text;
	}
	BOOST_TEST_REQUIRE( run( "driver-acceptance-grid.toml" ) == 0 );
	std::remove( "driver-acceptance-grid.toml" );

	std::vector<double> const radius = ncdumpNumbers( "driver-acceptance-grid.nc", "R" );
	std::vector<double> const height = ncdumpNumbers( "driver-acceptance-grid.nc", "Z" );
	std::vector<double> const psi = ncdumpNumbers( "driver-acceptance-grid.nc", "psi" );
	std::vector<double> const inside = ncdumpNumbers( "driver-acceptance-grid.nc", "inside" );
	BOOST_TEST_REQUIRE( radius.size() == static_cast<std::size_t>( nR ) );
	BOOST_TEST_REQUIRE( height.size() == static_cast<std::size_t>( nZ ) );
	BOOST_TEST_REQUIRE( psi.size() == static_cast<std::size_t>( nR*nZ ) );
	for ( int i = 0; i < nR; ++i )
		BOOST_TEST( radius[ static_cast<std::size_t>( i ) ]
		            == rMin + ( rMax - rMin )*i/( nR - 1 ),
		            "R[ " << i << " ] is " << radius[ static_cast<std::size_t>( i ) ] );
	for ( int j = 0; j < nZ; ++j )
		BOOST_TEST( height[ static_cast<std::size_t>( j ) ]
		            == zMin + ( zMax - zMin )*j/( nZ - 1 ),
		            "Z[ " << j << " ] is " << height[ static_cast<std::size_t>( j ) ] );

	mfem::Mesh mesh( "driver-acceptance-grid.mesh", 1, 1 );
	std::ifstream stream( "driver-acceptance-grid_psistar.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction const star( &mesh, stream );
	mfem::DenseMatrix points( 2, nR*nZ );
	for ( int j = 0; j < nZ; ++j )
		for ( int i = 0; i < nR; ++i )
		{
			points( 0, j*nR + i ) = radius[ static_cast<std::size_t>( i ) ];
			points( 1, j*nR + i ) = height[ static_cast<std::size_t>( j ) ];
		}
	mfem::Array<int> elements;
	mfem::Array<mfem::IntegrationPoint> ips;
	mesh.FindPoints( points, elements, ips, false );
	double worst = 0.0, largest = 0.0;
	int found = 0;
	for ( int k = 0; k < nR*nZ; ++k )
	{
		BOOST_TEST_REQUIRE( inside[ static_cast<std::size_t>( k ) ] == 1.0,
		                    "node " << k << " of a box inside Gamma is not inside" );
		if ( elements[ k ] < 0 )
			continue;
		++found;
		double const direct = star.GetValue( elements[ k ], ips[ k ] );
		worst = std::max( worst, std::abs( direct - psi[ static_cast<std::size_t>( k ) ] ) );
		largest = std::max( largest, std::abs( direct ) );
	}
	std::printf( "\n  the grid on named nodes: %d of %d found by FindPoints, psi to "
	             "%.3e of %.3e\n", found, nR*nZ, worst, largest );
	BOOST_TEST( found == nR*nZ );
	BOOST_TEST( worst <= meq::tests::scalarAgreementFloor( 1.0e-12*largest, largest ),
	            "the .nc's psi is not the written psi* at its own nodes" );
}

/*
 * The NON-LINEAR path through the driver.
 *
 * The Solov'ev case above is linear in psi -- dF/dpsi is identically zero and
 * Newton finishes in one step -- so it cannot tell a working Jacobian from an
 * absent one, and cannot tell that the driver reaches the Newton path at all.
 * Example 5's source depends on psi linearly, quadratically and exponentially.
 *
 * This asserts only that it runs and writes. The RATE work is
 * NewtonConvergence's, which imposes the exact trace to measure against the
 * closed form; what is being checked here is that a configuration file reaches
 * the non-linear solver rather than silently taking the linear branch.
 */
BOOST_AUTO_TEST_CASE( theDriverRunsTheNonlinearPath )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/manufactured-driver.toml" ) ) == 0,
	                    "the driver did not exit 0 on the non-linear example" );

	BOOST_TEST( exists( "manufactured-driver.mesh" ) );
	BOOST_TEST( exists( "manufactured-driver_psi.gf" ) );
	BOOST_TEST( exists( "manufactured-driver_grad_psi.gf" ) );

	// A non-trivial solution. A driver that took the linear branch on a
	// non-linear source, or that wrote before recovering the solution, would
	// leave this at zero.
	mfem::Mesh mesh( "manufactured-driver.mesh", 1, 1 );
	std::ifstream stream( "manufactured-driver_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction psi( &mesh, stream );
	BOOST_TEST( psi.Normlinf() > 1.0e-3,
	            "the stored psi is essentially zero, max |psi| = "
	            << psi.Normlinf() );
}

/*
 * THE CURVED BOUNDARY, THROUGH THE DRIVER.
 *
 * This is the configuration meq exists to run, and the one the driver refused
 * until it was wired. Gamma is a level set of the Miller shape; the background
 * mesh knows nothing about it; D_h is the union of background elements inside
 * Gamma; and the datum is transferred onto Gamma_h along short paths.
 *
 * As with the fitted case, the comparison is against the LIBRARY on the same
 * configuration, and the subdomain is rebuilt here by hand rather than read
 * from the driver. That is the point: it checks the driver marks the same
 * elements, finds the same Gamma_h attribute, builds the same paths and passes
 * the same marker to setExtension(). Getting any of those wrong gives a
 * plausible-looking answer -- CLAUDE.md records that a Gamma_h with no
 * transferred datum silently imposes zero, and that the one configuration which
 * really fails reaches 5e13 rather than failing loudly.
 *
 * The rates for the technique itself are ExtensionConvergence's, against a
 * closed form. This is a plumbing test.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesOnACurvedBoundary )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/miller-curved.toml" ) ) == 0,
	                    "the driver did not exit 0 on the curved example" );

	BOOST_TEST_REQUIRE( exists( "miller-curved.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "miller-curved_psi.gf" ) );

	mfem::Mesh storedMesh( "miller-curved.mesh", 1, 1 );
	std::ifstream stream( "miller-curved_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same run, by hand. Numbers repeated from the example deliberately.
	mfem::Mesh background = mfem::Mesh::MakeCartesian2D(
		8, 10, mfem::Element::TRIANGLE, false, 2.3 - 0.7, 1.9 - ( -1.9 ) );
	background.Transform( []( mfem::Vector const &in, mfem::Vector &out )
	{
		out( 0 ) = in( 0 ) + 0.7;
		out( 1 ) = in( 1 ) + ( -1.9 );
	} );
	for ( int i = 0; i < 2; ++i )
		background.UniformRefinement();

	meq::BoundaryShape const shape =
		meq::BoundaryShape::miller( 1.5, 0.0, 0.5, 1.6, 0.35, 0.0 );
	meq::LevelSet const gamma = meq::shapeLevelSet( shape );
	mfem::PositionFunction const &levelSet = gamma.value;

	mfem::Array<int> marker;
	int const insideCount =
		mfem::MarkLevelSetSubdomain(
			background, levelSet, meq::markingOffset( 1.0, 2.3 ), marker, 1 );
	BOOST_TEST_REQUIRE( insideCount > 0 );

	for ( int e = 0; e < background.GetNE(); ++e )
		background.SetAttribute( e, marker[ e ] ? 1 : 2 );
	background.SetAttributes();

	mfem::Array<int> domainAttribute( 1 );
	domainAttribute[ 0 ] = 1;
	mfem::SubMesh sub = mfem::SubMesh::CreateFromDomain( background, domainAttribute );

	BOOST_TEST_REQUIRE( sub.GetNE() == storedMesh.GetNE(),
	                    "the driver solved on " << storedMesh.GetNE()
	                    << " elements where the same shape gives " << sub.GetNE()
	                    << ": it is not marking the same subdomain" );

	int const gammaH = sub.bdr_attributes.Max();
	double const h = std::max( ( 2.3 - 0.7 )/( 8*4.0 ), ( 1.9 + 1.9 )/( 10*4.0 ) );
	mfem::VertexConePath path( sub, gammaH, levelSet, 6.0*h );
	path.SetLevelSetGradient( gamma.gradient );

	mfem::Array<int> gammaHMarker( gammaH );
	gammaHMarker = 0;
	gammaHMarker[ gammaH - 1 ] = 1;

	meq::SolovievSource const source( -0.52 );
	mfem::ConstantCoefficient zero( 0.0 );

	meq::GradShafranovSolver solver( sub, 2, 1.0 );
	solver.setSource( source );
	solver.setBoundaryData( zero );
	solver.setExtension( path, gammaHMarker );
	solver.solve();

	BOOST_TEST_REQUIRE( stored.Size() == solver.potential().Size() );

	mfem::Vector difference( stored );
	difference -= solver.potential();
	double const scale = std::max( 1.0e-300,
	                               static_cast<double>( solver.potential().Norml2() ) );
	double const relative = difference.Norml2()/scale;

	std::printf( "\n  curved driver vs library: %.3e relative over %d dofs, "
	             "%d of %d elements inside\n",
	             relative, stored.Size(), sub.GetNE(), background.GetNE() );
	std::fflush( stdout );

	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver's curved solve differs from the library's by "
	            << relative << " relative" );

	// And it must not be the fitted answer wearing a curved hat. If
	// setExtension() were never called the solve would impose zero on Gamma_h
	// and still converge, so this is the assertion that says the transfer
	// happened at all.
	meq::GradShafranovSolver fitted( sub, 2, 1.0 );
	fitted.setSource( source );
	fitted.setBoundaryData( zero );
	fitted.solve();

	mfem::Vector fittedDifference( solver.potential() );
	fittedDifference -= fitted.potential();
	double const fittedRelative = fittedDifference.Norml2()/scale;
	std::printf( "  extension vs zero-on-Gamma_h: %.3e relative\n", fittedRelative );
	std::fflush( stdout );

	BOOST_TEST( fittedRelative > 1.0e-6,
	            "the curved solve agrees with imposing zero on Gamma_h to "
	            << fittedRelative << ", so the transferred datum is not being "
	            "applied and the extension is inert" );
}

/*
 * Exit codes, which are the driver's actual interface to a scan script.
 *
 * 1 is theDriverReportsConfigurationErrorsAsExitOne's. 2 needs a solve that
 * fails, and a source that genuinely does not converge -- GS-2 section 4.4 --
 * takes minutes, so 2 is asserted where a cap makes the failure cheap and
 * deterministic: aQDrivenRunWhoseOuterLoopFailsExitsTwo caps the q-driven
 * outer loop, and RotatingMirror's aMirrorWhoseFirstAttemptFailsIsNotRetried
 * caps the Newton.
 */
/*
 * THE ADAPTIVE LOOP, THROUGH THE DRIVER, ON A CURVED BOUNDARY.
 *
 * This is the last thing the driver refused to do, and it is the configuration
 * meq exists to run: Gamma is a level set, the mesh is not fitted to it, and
 * which elements to refine is decided by the residual estimator rather than by
 * the person writing the TOML.
 *
 * WHAT IS PINNED, AND WHY IT IS THE LIBRARY AGAIN. The same reasoning as
 * theDriverSolvesOnACurvedBoundary: examples/miller-adaptive.toml poses a
 * problem with no closed form -- the Solov'ev source on a Miller boundary is not
 * the Solov'ev equilibrium -- so what can honestly be asserted is that the loop
 * reaches the same place whether it is driven from a file or from the API. The
 * discretisation is measured against closed forms elsewhere; the ADAPTIVE
 * MACHINERY is measured in AdaptiveRefinement.cpp, which asserts that eta and
 * the true error both come down and that the proximity condition holds.
 *
 * THREE THINGS HERE THAT THE LIBRARY TESTS DO NOT COVER, each of which is a way
 * for a driver to pass everything else while doing the wrong thing:
 *
 *   - it must REFINE. A driver that parsed [adaptivity], solved once and wrote
 *     the answer would produce a correct file and satisfy every assertion about
 *     agreement, because agreement with one library cycle is agreement. The
 *     element count is what catches that.
 *   - it must refine ADAPTIVELY. Marking every element is uniform refinement
 *     wearing an estimator, and it is what maximum marking degenerates to at
 *     small gamma -- so the marked count must stay under the element count.
 *   - it must use the COMPANION mesh on the curved path. Refining D_h alone
 *     leaves Gamma_h where it is while h_loc halves, and the transfer stops
 *     being optimal. The hand-rolled loop below uses meq::AdaptiveDomain, so a
 *     driver that reached for a plain SubMesh would disagree at once.
 */
namespace
{
	/*
	 * HOW FAR A DOERFLER MARKING IS FROM CHANGING, AGAINST HOW FAR ROUND-OFF
	 * MOVES THE INDICATORS IT IS DECIDED ON.
	 *
	 * meq::markDoerfler sorts eta_K and takes the largest until the sum of
	 * their squares reaches theta times the total. Two things decide the set,
	 * and either can be a tie:
	 *
	 *   - THE COUNT, decided by where the running sum crosses theta T. If it
	 *     crosses within round-off of the last element's square, a perturbation
	 *     marks one element more or one fewer;
	 *   - WHICH ELEMENTS, decided by the sort at the cut. If the last element
	 *     marked and the first left out are within round-off of each other, a
	 *     perturbation swaps them and the count does not move at all.
	 *
	 * Each margin is held against its own NOISE, which is measured rather than
	 * assumed: @a other is the same mesh's indicators from a second solve
	 * started elsewhere, which is the perturbation a warm start applies. The
	 * sort's noise is the largest |eta - eta'| among the ranks around the cut,
	 * and the count's is how far the same two margins move between the two
	 * sets of indicators.
	 */
	struct MarkingClearance
	{
		int marked = 0;
		double total = 0.0;      ///< sum of eta_K^2
		double cutEta = 0.0;     ///< eta of the last element marked
		double nextEta = 0.0;    ///< eta of the first element left out
		double sortNoise = 0.0;  ///< largest |eta - eta'| within ten ranks of the cut
		double bulkBelow = 0.0;  ///< theta T - S_{n-1}: how far one fewer falls short
		double bulkAbove = 0.0;  ///< S_n - theta T: how far the set overshoots
		double bulkNoise = 0.0;  ///< how far either moves, eta -> eta'

		/// Each gap in units of its noise, the smaller. Below one the other
		/// solve's indicators would mark a different set.
		double clearance() const
		{
			return std::min( ( cutEta - nextEta )/( 2.0*sortNoise ),
			                 std::min( bulkBelow, bulkAbove )/bulkNoise );
		}
	};

	MarkingClearance doerflerClearance( mfem::Vector const &eta,
	                                    mfem::Vector const &other, double theta )
	{
		int const count = eta.Size();
		std::vector<int> order( count );
		std::iota( order.begin(), order.end(), 0 );
		std::stable_sort( order.begin(), order.end(), [ &eta ]( int a, int b )
		{
			return eta( a ) > eta( b );
		} );

		MarkingClearance c;
		double otherTotal = 0.0;
		for ( int e = 0; e < count; ++e )
		{
			c.total += eta( e )*eta( e );
			otherTotal += other( e )*other( e );
		}

		// The same accumulation as markDoerfler's, carried for both sets of
		// indicators over ONE order -- so what moves is the margin and not the
		// set it is a margin of.
		double const wanted = theta*c.total, otherWanted = theta*otherTotal;
		double before = 0.0, at = 0.0, otherBefore = 0.0, otherAt = 0.0;
		while ( c.marked < count && at < wanted )
		{
			int const e = order[ c.marked ];
			before = at;
			otherBefore = otherAt;
			at += eta( e )*eta( e );
			otherAt += other( e )*other( e );
			++c.marked;
		}
		c.cutEta = eta( order[ c.marked - 1 ] );
		c.nextEta = c.marked < count ? eta( order[ c.marked ] ) : 0.0;
		for ( int i = std::max( 0, c.marked - 10 ); i < std::min( count, c.marked + 10 ); ++i )
			c.sortNoise = std::max( c.sortNoise,
			                        std::abs( static_cast<double>( eta( order[ i ] ) )
			                                  - static_cast<double>( other( order[ i ] ) ) ) );
		c.bulkBelow = wanted - before;
		c.bulkAbove = at - wanted;
		c.bulkNoise = std::max( std::abs( ( otherWanted - otherBefore ) - c.bulkBelow ),
		                        std::abs( ( otherAt - otherWanted ) - c.bulkAbove ) );

		// Two solves can agree to the last bit in double. One eps of the
		// quantity is then the noise, so the clearance stays finite.
		double const eps = std::numeric_limits<mfem::real_t>::epsilon();
		c.sortNoise = std::max( c.sortNoise, eps*c.cutEta );
		c.bulkNoise = std::max( c.bulkNoise, eps*c.total );
		return c;
	}
}

BOOST_AUTO_TEST_CASE( theDriverRunsTheAdaptiveLoop )
{
	/*
	 * THE SHIPPED EXAMPLE AT Theta = 0.45 AND NOT ITS OWN 0.6, BECAUSE 0.6
	 * MARKS ON A TIE IN SINGLE PRECISION.
	 *
	 * The driver warm-starts each cycle and the loop below starts cold, so the
	 * two mark from indicators that differ by the solve's round-off -- and in
	 * single that is not small: measured by the second solve below, eta_K near
	 * the cut moves by 0.13% to 0.15% of itself between two starts where it is
	 * 4e-05, and by 2% where it is 4e-06 -- the same absolute round-off --
	 * against gaps between the last element marked and the first left out that
	 * are typically 0.2% to 1%. At 0.6 the third marking's cut is at 4.4e-06,
	 * its gap is 0.067% of the cut and its bulk sum overshoots theta T by
	 * 3.5e-04 of T: a clearance of 0.017. So on one run the driver marked 49
	 * and the loop 50 ( 606 elements against 614 ), and on the next both
	 * marked 49 and refined a different one of the tied pair, and the answers
	 * parted by 0.109 dof by dof -- a diverged loop by every assertion below,
	 * from a fixture sitting on a tie.
	 *
	 * Swept over Theta = 0.300 to 0.700 in steps of 0.025, single, MKL
	 * 2026.2, the least clearance over the two warm cycles is 5.5 at 0.450,
	 * 4.2 at 0.550, 2.7 at 0.400 and 2.3 at 0.350, and below 2 at the other
	 * thirteen -- 0.017 at the shipped 0.6. 0.450 is the best of them and it
	 * is an ISLAND: 0.425 reads 0.80 and 0.475 reads 0.66. That is what a
	 * margin drawn from a hundred-odd sorted indicators looks like, and it is
	 * why the clearance is asserted below rather than trusted from this
	 * sweep. Cycle 0 is cold in both and clears by orders everywhere. In
	 * double the indicators move by 1e-10 of themselves and every value
	 * clears, the shipped 0.6 included.
	 *
	 * THE TOML IS THE SHIPPED ONE WITH ONE KEY CHANGED, by text, so that an
	 * example whose Theta moves is refused here rather than silently tested at
	 * a value it no longer has.
	 */
	double const theta = 0.45;
	std::string const config = "driver-acceptance-adaptive.toml";
	{
		std::string text = shippedConfig( "examples/miller-adaptive.toml" );
		std::string const shipped = "Theta = 0.6";
		std::size_t const at = text.find( shipped );
		BOOST_TEST_REQUIRE( at != std::string::npos,
			"examples/miller-adaptive.toml no longer sets Theta = 0.6, so this "
			"case would not know which value it replaces" );
		text.replace( at, shipped.size(), "Theta = 0.45" );
		std::ofstream out( config );
		out << text;
	}
	std::remove( "miller-adaptive.mesh" );
	std::remove( "miller-adaptive_psi.gf" );
	BOOST_TEST_REQUIRE( run( config ) == 0,
	                    "the driver did not exit 0 on the adaptive example" );

	BOOST_TEST_REQUIRE( exists( "miller-adaptive.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "miller-adaptive_psi.gf" ) );

	mfem::Mesh storedMesh( "miller-adaptive.mesh", 1, 1 );
	std::ifstream stream( "miller-adaptive_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same run, by hand. Numbers repeated from the example deliberately, so
	// that editing the example without editing this test is a failure and not a
	// silent divergence.
	int const order = 2;
	int const cycles = 4;
	double const minRadius = 0.7, maxRadius = 2.3, zMin = -1.9, zMax = 1.9;

	mfem::Mesh background = mfem::Mesh::MakeCartesian2D(
		8, 10, mfem::Element::TRIANGLE, false, maxRadius - minRadius, zMax - zMin );
	background.Transform( [ minRadius, zMin ]( mfem::Vector const &in, mfem::Vector &out )
	{
		out( 0 ) = in( 0 ) + minRadius;
		out( 1 ) = in( 1 ) + zMin;
	} );
	background.UniformRefinement();      // RefinementLevels = 1

	meq::BoundaryShape const shape =
		meq::BoundaryShape::miller( 1.5, 0.0, 0.5, 1.6, 0.35, 0.0 );
	meq::LevelSet const gamma = meq::shapeLevelSet( shape );
	mfem::PositionFunction const &levelSet = gamma.value;

	meq::SolovievSource const source( -0.52 );
	mfem::ConstantCoefficient zero( 0.0 );

	meq::AdaptiveDomain domain( background, levelSet );

	struct Turn
	{
		int elements;
		int marked;
		int widened;
		double eta;
		MarkingClearance clearance;
	};
	std::vector<Turn> history;
	std::unique_ptr<meq::GradShafranovSolver> solver;
	std::unique_ptr<mfem::VertexConePath> path;

	for ( int cycle = 0; cycle < cycles; ++cycle )
	{
		mfem::Array<int> marked;
		Turn turn{ 0, 0, 0, -1.0, {} };

		// Twelve times the LARGEST element, as the driver uses: on a graded mesh
		// the coarse part needs the long search.
		path = std::make_unique<mfem::VertexConePath>(
			domain.computational(), domain.gammaHAttribute(), levelSet,
			12.0*domain.largestElement() );
		path->SetLevelSetGradient( gamma.gradient );

		solver = std::make_unique<meq::GradShafranovSolver>(
			domain.computational(), order, 1.0 );
		solver->setSource( source );
		solver->setBoundaryData( zero );
		solver->setExtension( *path, domain.gammaHMarker() );
		solver->solve();

		// The driver's own choice of potential, reproduced rather than assumed:
		// psi*, the published estimator, which it could not use until MFEM's
		// reconstruction stopped skipping its mean-value close. See src/meq/Run.cpp.
		solver->postProcess();
		meq::ResidualEstimator estimator( *solver, source );

		// And the driver's treatment of Gamma_h, which is no longer to leave
		// those faces out: eta_5 compares psi* against the datum actually
		// imposed. Rebuilt per cycle for the reason src/meq/Run.cpp gives -- the
		// datum lifts the SOLVED flux, so last cycle's is the wrong boundary
		// condition. If this drifts from the driver the two etas part company
		// and this test says so, which is what it is for.
		std::unique_ptr<mfem::Coefficient> const datum =
			solver->transferredDatum();
		estimator.setTransferredBoundary( domain.gammaHMarker(), datum.get() );

		mfem::Vector const &local = estimator.GetLocalErrors();
		turn.elements = domain.numComputational();
		turn.widened = path->NumWidened();
		turn.eta = estimator.GetTotalError();

		if ( cycle + 1 < cycles )
		{
			meq::markDoerfler( local, theta, marked );
			turn.marked = marked.Size();

			/*
			 * THE SAME MESH, SOLVED AGAIN FROM WHERE THE DRIVER STARTS IT, FOR
			 * THE NOISE ALONE.
			 *
			 * Cold at cycle 0, which is where the driver starts too, so what
			 * is measured there is only whatever the two solves' arithmetic
			 * does not share. From cycle 1 on, at 0.99 of the answer: the
			 * problem is linear, so Newton lands on the same discrete
			 * solution to the solve's round-off from anywhere, and a start one
			 * percent off is the kind of perturbation the driver's warm start
			 * applies -- the previous cycle's answer, interpolated, which is
			 * off by that cycle's discretisation error. It steers nothing: the
			 * loop goes on from the cold solve's marking, and this solver is
			 * released at the end of the block. It is the hand loop's warm
			 * start only in the sense that a thermometer is the weather.
			 */
			mfem::GridFunction start( solver->potential() );
			start *= 0.99;
			meq::GradShafranovSolver again( domain.computational(), order, 1.0 );
			again.setSource( source );
			again.setBoundaryData( zero );
			again.setExtension( *path, domain.gammaHMarker() );
			if ( cycle > 0 )
				again.setInitialGuess( start );
			again.solve();
			again.postProcess();
			meq::ResidualEstimator againEstimator( again, source );
			std::unique_ptr<mfem::Coefficient> const againDatum =
				again.transferredDatum();
			againEstimator.setTransferredBoundary( domain.gammaHMarker(),
			                                       againDatum.get() );
			turn.clearance = doerflerClearance( local, againEstimator.GetLocalErrors(),
			                                    theta );
			BOOST_TEST_REQUIRE( turn.clearance.marked == marked.Size(),
				"doerflerClearance() marks " << turn.clearance.marked << " where "
				"meq::markDoerfler marks " << marked.Size() << " at cycle " << cycle
				<< ", so it is measuring the margin of some other criterion" );
		}
		history.push_back( turn );

		if ( cycle + 1 == cycles )
			break;

		BOOST_TEST_REQUIRE( marked.Size() > 0,
		                    "nothing was marked at cycle " << cycle );
		solver.reset();
		path.reset();
		domain.refine( marked );
	}

	std::printf( "\n  the driver's adaptive loop, reproduced by hand\n" );
	std::printf( "  %6s %8s %8s %6s %12s\n", "cycle", "elem", "marked", "wide", "eta" );
	for ( std::size_t c = 0; c < history.size(); ++c )
		std::printf( "  %6zu %8d %8d %6d %12.4e\n", c, history[ c ].elements,
		             history[ c ].marked, history[ c ].widened, history[ c ].eta );

	std::printf( "\n  the marking at each cycle, against its round-off (theta = %.3f)\n", theta );
	std::printf( "  %6s %7s %12s %12s %10s %10s %10s %10s %10s %9s\n", "cycle", "marked",
	             "eta cut", "eta next", "gap/cut", "noise/cut", "short/T", "over/T",
	             "noise/T", "clearance" );
	double leastClearance = std::numeric_limits<double>::infinity();
	for ( std::size_t c = 0; c + 1 < history.size(); ++c )
	{
		MarkingClearance const &m = history[ c ].clearance;
		std::printf( "  %6zu %7d %12.6e %12.6e %10.3e %10.3e %10.3e %10.3e %10.3e %9.3g\n",
		             c, m.marked, m.cutEta, m.nextEta, ( m.cutEta - m.nextEta )/m.cutEta,
		             m.sortNoise/m.cutEta, m.bulkBelow/m.total, m.bulkAbove/m.total,
		             m.bulkNoise/m.total, m.clearance() );
		leastClearance = std::min( leastClearance, m.clearance() );
	}
	std::fflush( stdout );

	// IT REFINED, AND IT REFINED ADAPTIVELY.
	BOOST_TEST( history.back().elements > 2*history.front().elements,
	            "the loop went from " << history.front().elements << " elements to "
	            << history.back().elements << ", which is not a refinement worth "
	            "four cycles -- check that the driver is not solving once and "
	            "calling it a loop" );
	for ( std::size_t c = 0; c + 1 < history.size(); ++c )
		BOOST_TEST( history[ c ].marked < history[ c ].elements,
		            "cycle " << c << " marked all " << history[ c ].elements
		            << " elements, which is uniform refinement" );

	// ETA CAME DOWN. Monotone here, and it is worth knowing that it is: the loop
	// would still be a loop without this, and it would be refining on an
	// indicator that is telling it nothing.
	for ( std::size_t c = 1; c < history.size(); ++c )
		BOOST_TEST( history[ c ].eta < history[ c - 1 ].eta,
		            "eta went from " << history[ c - 1 ].eta << " to "
		            << history[ c ].eta << " at cycle " << c );

	// ASSUMPTION P.1, on the graded Gamma_h the loop produces. VertexConePath
	// widens its fan rather than failing when a ray finds no root, and the method
	// still runs -- but the Cockburn-Solano estimate no longer covers it, so the
	// count is asserted rather than reported.
	for ( std::size_t c = 0; c < history.size(); ++c )
		BOOST_TEST( history[ c ].widened == 0,
		            "cycle " << c << ": " << history[ c ].widened
		            << " vertices of Gamma_h needed a widened fan" );

	/*
	 * AND NO MARKING SAT ON A TIE, which is the precondition of everything
	 * below: a mesh or a dof that differs from a marking round-off could have
	 * flipped says nothing about the loop. Clearance is each margin over its
	 * measured noise, the smaller -- below 1 the second solve's own indicators
	 * mark a different set -- and 2 is asked so that one sample of the noise
	 * is not taken as its bound. Measured at Theta = 0.45: 5.5 and 10 on the
	 * warm cycles in single, and in double every cycle clears by orders.
	 */
	double const wantedClearance = 2.0;
	BOOST_TEST_REQUIRE( leastClearance >= wantedClearance,
		"the fixture sits on a tie: at Theta = " << theta << " some cycle's "
		"Doerfler marking clears its round-off by only " << leastClearance
		<< " (the table above), so the driver's warm-started indicators and "
		"this loop's cold ones can mark different elements, and a mesh or dof "
		"mismatch below would be that tie and not a diverged loop. Move Theta "
		"to a value whose table clears " << wantedClearance << " in both "
		"precisions" );

	// AND THE DRIVER LANDED IN THE SAME PLACE.
	BOOST_TEST_REQUIRE( storedMesh.GetNE() == history.back().elements,
	                    "the driver wrote " << storedMesh.GetNE()
	                    << " elements where the same loop by hand ends at "
	                    << history.back().elements
	                    << ": the refinement sequences have diverged" );
	BOOST_TEST_REQUIRE( stored.Size() == solver->potential().Size() );

	mfem::Vector difference( stored );
	difference -= solver->potential();
	double const scale = std::max( 1.0e-300,
	                               static_cast<double>( solver->potential().Norml2() ) );
	double const relative = difference.Norml2()/scale;

	std::printf( "  adaptive driver vs library: %.3e relative over %d dofs\n",
	             relative, stored.Size() );
	std::fflush( stdout );

	/*
	 * AND THE TWO NO LONGER START THEIR CYCLES FROM THE SAME ITERATE, WHICH MAKES
	 * THIS A STRONGER STATEMENT THAN IT WAS RATHER THAN A WEAKER ONE.
	 *
	 * Since 2026-09-02 the driver interpolates each cycle's answer onto the
	 * refined mesh and starts the next one from it; the loop above deliberately
	 * still starts cold. So this no longer reads 1.7e-16 -- it reads about
	 * 4e-14 -- and what it now asserts is the property a warm start has to have:
	 * that it changes the WORK and not the ANSWER. The library's own
	 * aWarmStartCutsTheWorkAndNotTheAnswer says the same thing one level down.
	 *
	 * Mirroring the warm start here would restore bitwise agreement and assert
	 * less, since a difference in the starting iterate is exactly what this is
	 * now able to see.
	 */
	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver's adaptive solve differs from the library's by "
	            << relative << " relative. The driver warm-starts each cycle and "
	            "this loop does not, so a difference here is the warm start "
	            "changing the answer rather than only the work" );
}

/*
 * A ROTATING PLASMA, THROUGH THE DRIVER.
 *
 * The rotating source is a bigger piece of configuration
 * than anything else meq takes -- an array of tables, two profiles per species,
 * a scale on each, a derived density, a reference radius and a rotation
 * frequency -- and every one of those is a way for the file to reach the solver
 * as something other than what it says.
 *
 * THREE THINGS ARE PINNED HERE THAT NOTHING ELSE CAN SEE.
 *
 * psi ITSELF, against the same problem built by hand. That catches the whole
 * configuration path: a TemperatureScale or a DensityScale ignored, a
 * Neutralising species given the wrong sign, ReferenceRadius defaulted, Omega
 * dropped because toml11's find_or<double> returns the default for an integer
 * node, the wrong density table read. All of those reach psi, because the
 * example's n_D0 has a slope in psi and so mu0 R^2 dp/dpsi does not vanish --
 * which was not true of the first version of this example and is the whole
 * reason it was changed.
 *
 * THAT ROTATION REACHES psi AT ALL, by solving the same problem at omega = 0 and
 * requiring the two to differ. Every other assertion in this case passes whether
 * or not it does; see the block below.
 *
 * THE OUTPUT FIELDS, which are the new thing FL-8 adds. n_s and phi_0 are the
 * whole content of (96) and (97), and a rotating equilibrium is not
 * interpretable without them.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesARotatingEquilibrium )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/rotating-rectangle.toml" ) ) == 0,
	                    "the driver did not exit 0 on the rotating example" );

	BOOST_TEST_REQUIRE( exists( "rotating-rectangle.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "rotating-rectangle_psi.gf" ) );

	mfem::Mesh storedMesh( "rotating-rectangle.mesh", 1, 1 );
	std::ifstream stream( "rotating-rectangle_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same run, by hand, with the numbers repeated from the file.
	mfem::Mesh mesh = rotatingMesh();
	meq::RotatingSource const source(
		rotatingSpecies( sourcePath( "examples/rotating-density.dat" ) ),
		constantProfile( rotatingOmega ),
		constantProfile( rotatingGGPrime ),
		rotatingReferenceRadius );

	mfem::ConstantCoefficient zero( 0.0 );
	meq::GradShafranovSolver solver( mesh, 2, 1.0 );
	solver.setSource( source );
	solver.setBoundaryData( zero );
	solver.setNewtonControl( 1.0e-10,
		                  1.0e-14, 20 );
	solver.solve();

	BOOST_TEST_REQUIRE( stored.Size() == solver.potential().Size(),
	                    "the driver wrote " << stored.Size() << " potential dofs "
	                    "where the same configuration gives "
	                    << solver.potential().Size() );

	double const relative = relativeDifference( stored, solver.potential() );
	std::printf( "\n  rotating driver vs library: %.3e relative over %d dofs, "
	             "max psi = %.6e Wb/rad\n",
	             relative, stored.Size(), solver.potential().Max() );
	std::fflush( stdout );

	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver's rotating solve differs from the library's by "
	            << relative << " relative" );

	/*
	 * AND ROTATION REACHED psi, WHICH IS THE ONE THING THE EXAMPLE EXISTS TO
	 * SHOW AND THE ONE THING EVERY ASSERTION ABOVE WOULD PASS WITHOUT.
	 *
	 * The driver-against-library check is a plumbing check and is satisfied by
	 * any source at all. Nothing in it notices if the equilibrium is the
	 * NON-ROTATING one -- which is exactly what happens when every profile is a
	 * constant: p is then a function of R alone, dp/dpsi vanishes, F reduces to
	 * g g', and psi comes out BIT-IDENTICAL to the plasma at rest while n_s and
	 * phi_0 still look convincingly centrifugal. The example was written that way
	 * first. Its header quotes the number below, so the number is measured here
	 * rather than asserted there, and a later edit that shrinks the pressure term
	 * -- raising GGPrime, flattening the density -- fails instead of quietly
	 * making the example vacuous again.
	 *
	 * Same species, same mesh, same everything, and no rotation.
	 */
	meq::RotatingSource const still(
		rotatingSpecies( sourcePath( "examples/rotating-density.dat" ) ),
		nullptr,                              // omega = 0
		constantProfile( rotatingGGPrime ),
		rotatingReferenceRadius );

	meq::GradShafranovSolver rest( mesh, 2, 1.0 );
	rest.setSource( still );
	rest.setBoundaryData( zero );
	rest.setNewtonControl( 1.0e-10,
		                  1.0e-14, 20 );
	rest.solve();

	double const shift = relativeDifference( solver.potential(), rest.potential() );
	std::printf( "  rotation moves psi by %.4e relative in L2 over %d dofs; "
	             "max psi %.6e spinning against %.6e at rest\n",
	             shift, stored.Size(), solver.potential().Max(),
	             rest.potential().Max() );
	std::fflush( stdout );

	BOOST_TEST( shift > 5.0e-2,
	            "psi differs from the non-rotating answer by only " << shift
	            << " relative. The example is then documenting its own vacuity: "
	            "a reader who copies it and edits Omega will see nothing move. "
	            "The cause is the pressure term being small beside GGPrime -- "
	            "check that the density profile still has a slope in psi" );

	if ( !meq::hasNetCDF() )
	{
		BOOST_TEST_MESSAGE( "  built without netcdf-cxx4, skipping the fields" );
		return;
	}

	// THE FIELDS. Declared with the names the species were given, and with
	// source_type saying which physics produced the file -- without which two
	// runs differing only in [source] Type have identical headers.
	std::string const header = ncdumpHeader( "rotating-rectangle.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "ncdump could not read rotating-rectangle.nc" );

	for ( std::string const &needle :
	      { std::string( "double n_D(Z, R)" ), std::string( "double n_e(Z, R)" ),
	        std::string( "double e_phi_0(Z, R)" ),
	        std::string( "n_D:units = \"m^-3\"" ),
	        std::string( "e_phi_0:units = \"J\"" ),
	        std::string( ":source_type = \"rotating\"" ) } )
		BOOST_TEST( header.find( needle ) != std::string::npos,
		            "the file does not carry '" << needle << "'" );
}

/*
 * NORMALISED FLUX THROUGH THE DRIVER, WHICH IS A DIFFERENT SOLVE AND NOT A
 * DIFFERENT SET OF NUMBERS.
 *
 * Psi = psi/psi_ax makes psi_ax a functional of the solution, so the driver has
 * to reach setSource( NormalisedSource &, double ) rather than
 * setSource( Source const & ), and the solver closes the pair by a bordered
 * Newton. A driver that took the ordinary branch would still converge -- to the
 * equilibrium at whatever psi_ax the file happened to guess, which is a solved
 * equation for a plasma nobody asked for.
 *
 * SO psi_ax IS PINNED TWICE: against the library's own bordered Newton, and
 * against the value the driver WROTE to the file. The second is not redundant.
 * psi_ax is an answer here rather than an input, so a reader has nowhere else to
 * get it -- and a driver that solved correctly and then wrote the TOML's guess
 * into the attribute would pass every other assertion in this file.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesForPsiAxisAsAnUnknown )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/rotating-normalised.toml" ) ) == 0,
	                    "the driver did not exit 0 on the normalised example" );

	BOOST_TEST_REQUIRE( exists( "rotating-normalised.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "rotating-normalised_psi.gf" ) );

	mfem::Mesh storedMesh( "rotating-normalised.mesh", 1, 1 );
	std::ifstream stream( "rotating-normalised_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same run, by hand. PsiAxis = 0.3 is the file's GUESS, and the point of
	// the case is that the answer is not it.
	double const psiAxisGuess = 0.08;
	mfem::Mesh mesh = rotatingMesh();
	meq::NormalisedRotatingSource source(
		rotatingSpecies( sourcePath( "examples/rotating-density-normalised.dat" ) ),
		constantProfile( rotatingOmega ),
		constantProfile( rotatingNormalisedGGPrime ),
		rotatingReferenceRadius, psiAxisGuess );

	mfem::ConstantCoefficient zero( 0.0 );
	meq::GradShafranovSolver solver( mesh, 2, 1.0 );
	solver.setSource( source, psiAxisGuess );
	solver.setBoundaryData( zero );
	solver.setNewtonControl( 1.0e-10,
		                  1.0e-14, 20 );
	solver.solve();

	BOOST_TEST_REQUIRE( stored.Size() == solver.potential().Size() );

	double const relative = relativeDifference( stored, solver.potential() );
	std::printf( "\n  normalised driver vs library: %.3e relative over %d dofs\n"
	             "  psi_ax = %.9e, constraint psi_ax - max psi_h = %.3e, "
	             "%d Newton steps\n",
	             relative, stored.Size(), solver.psiAxis(),
	             solver.normalisationResidual(), solver.newtonIterations() );
	std::fflush( stdout );

	BOOST_TEST( relative < std::max( 1.0e-10,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver's normalised solve differs from the library's by "
	            << relative << " relative" );

	// It solved FOR psi_ax rather than accepting the guess. Without this the
	// case above would pass with the border doing nothing at all.
	BOOST_TEST( std::fabs( solver.psiAxis() - psiAxisGuess ) > 1.0e-2*psiAxisGuess,
	            "psi_ax came back at the initial guess " << psiAxisGuess
	            << ", so nothing solved for it" );

	if ( !meq::hasNetCDF() )
	{
		BOOST_TEST_MESSAGE( "  built without netcdf-cxx4, skipping the attributes" );
		return;
	}

	std::string const header = ncdumpHeader( "rotating-normalised.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "ncdump could not read rotating-normalised.nc" );

	double const written = headerAttribute( header, "psi_axis" );
	double const constraint = headerAttribute( header, "normalisation_residual" );

	std::printf( "  the file says psi_axis = %.9e, "
	             "normalisation_residual = %.3e\n", written, constraint );
	std::fflush( stdout );

	BOOST_TEST( std::isfinite( written ),
	            "the file carries no psi_axis attribute, so a reader has no way "
	            "to know the axis flux of an equilibrium whose psi_ax was an "
	            "unknown" );
	BOOST_TEST( std::isfinite( constraint ),
	            "the file carries no normalisation_residual attribute" );

	// The attribute is written at full precision, so this is the file round trip
	// and not a tolerance.
	// **THE FILE ROUND TRIP, NOT A TOLERANCE -- BUT THE RUN IS NOT THE SAME
	// RUN.** The attribute is written by the DRIVER and compared against a
	// library solve of the same configuration, so the two part by whatever the
	// two assemblies' summation orders cost: 2.7e-05 relative in single,
	// 1e-16 in double. exactAgreementFloor() is exactly zero there, so what
	// runs in the double build is the round trip it always was. M-221.
	BOOST_TEST( std::fabs( written - solver.psiAxis() )
	                <= std::max( 1.0e-12*std::fabs( solver.psiAxis() ),
	                             meq::tests::exactAgreementFloor(
		                             solver.psiAxis() ) ),
	            "the file says psi_axis = " << written << " where the same run "
	            "gives " << solver.psiAxis() );
	// The border closes this to the format's own epsilon on psi_ax and no
	// further -- M-204 measured -1.240e-07 and -1.863e-07 on the production
	// cases in single against -6.466e-12 in double. M-220, M-221.
	BOOST_TEST( std::fabs( constraint )
	            <= meq::tests::scalarAgreementFloor(
		            1.0e-8*std::fabs( solver.psiAxis() ), solver.psiAxis() ),
	            "the driver reports a normalisation residual of " << constraint
	            << " against psi_ax = " << solver.psiAxis()
	            << ", so the constraint psi_ax = max psi_h is not satisfied and "
	            "the border is not closing the system" );

	/*
	 * AND WHETHER THAT psi_axis IS A MAGNETIC AXIS AT ALL, WHICH
	 * normalisation_residual STRUCTURALLY CANNOT SAY.
	 *
	 * psi_ax is the largest NODAL value of psi_h by definition, so
	 * G = psi_ax - max psi_h is satisfied at machine zero by a spurious nodal
	 * spike exactly as it is by an axis -- the assertion two lines above passes
	 * either way. The guard is meq::CriticalPointFinder::checkAxis(), which reads
	 * the normalised flux at a zero of q_h and must find 1 there; what it catches
	 * is measured in AxisAgreement.cpp.
	 *
	 * THIS ASSERTS THE WIRING, which is the half that has no other home. A driver
	 * that computed nothing would leave the attribute absent and every other
	 * check in this file would still pass -- and this tree records the same gap
	 * shipping a defect once already, where the only driver test of a coupling
	 * was one that could not see the term.
	 */
	double const axisFlux = headerAttribute( header, "axis_normalised_flux" );
	double const axisR = headerAttribute( header, "axis_r" );

	std::printf( "  the file says axis_normalised_flux = %.6f at R = %.6f\n",
	             axisFlux, axisR );
	std::fflush( stdout );

	BOOST_TEST( std::isfinite( axisFlux ),
	            "the file carries no axis_normalised_flux attribute, so a reader "
	            "given psi_axis has nothing to judge it by. Either the driver did "
	            "not run the check or it could not locate an axis on a converged "
	            "single-hump equilibrium" );
	BOOST_TEST( std::fabs( axisFlux - 1.0 ) < 0.1,
	            "the driver's own example reports a normalised flux of " << axisFlux
	            << " at the located axis, where it must read 1. Either psi_ax is "
	            "not the axis flux on this example -- which is the defect the "
	            "check exists for -- or the check is reading the wrong quantity" );

	// The located axis and the largest nodal value must be the same object here,
	// so a coordinate the file could not have got from psi_axis alone is what
	// says the two halves of the wiring are joined.
	bool const axisInBand = axisR > 1.0 && axisR < 1.2;
	BOOST_TEST( axisInBand,
	            "the file puts the magnetic axis at R = " << axisR
	            << ", outside the band this example's single hump occupies" );
}

/*
 * THE COILS, THROUGH THE DRIVER.
 *
 * `[[coils]]` puts a current that is DATA into F. Nothing else in this suite
 * goes through that path from a file, and the two things it can get wrong are
 * both quiet:
 *
 *   * THE COIL TERM NEVER REACHING THE ASSEMBLY. F is built by quadrature over
 *     the elements, so a coil set parsed and then dropped changes nothing at
 *     all -- the run converges, writes its files, and reports `coil_current` in
 *     the `.nc` whether or not that current did any work. The first half below
 *     is the check that it did.
 *   * THE WRAPPER PERTURBING SOMETHING ELSE. Carrying the coils means the
 *     driver hands the solver a meq::CoilAugmentedSource around the plasma
 *     source rather than the plasma source itself, and that is a change to
 *     EVERY run with a coil block in it. The second half pins zero-current
 *     coils against no coils at all and requires BIT IDENTITY -- 0.000e+00 and
 *     not "agrees to round-off", because an empty contribution is exactly
 *     empty and anything else is the wrapper doing arithmetic it should not.
 *
 * The equilibrium itself is not compared against anything: examples/
 * coils-rectangle.toml is a fixed-boundary rectangle with the conductors inside
 * the plasma, so there is no closed form to hold it to.
 *
 * AND THE FILE SAYS SO. Plasma current inside copper is a fault in the
 * element record, and this example poses it on
 * purpose: its source is not normalised, so it has no support to keep out of
 * the coils. `region_faults` is pinned at the 32 elements M-267 measured, at
 * zero current as well, since a fault is geometry and not current, and at 0
 * with the coil blocks deleted. What the coils are
 * worth on a SOLVE is measured in FreeBoundaryCoupling.cpp, against Ampere's
 * law, on the half-disc geometry the technique is for.
 */
BOOST_AUTO_TEST_CASE( theDriverAddsTheCoilsToF )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/coils-rectangle.toml" ) ) == 0,
	                    "the driver did not exit 0 on its own shipped coil example" );

	// The provenance, so a reader differencing two files can tell a run with
	// conductors from one without.
	std::string const header = ncdumpHeader( "coils-rectangle.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "ncdump could not read coils-rectangle.nc" );
	BOOST_TEST( headerAttribute( header, "coils" ) == 2.0 );
	// 1.5e5 given as Current plus 1.5e7 A/m^2 over 0.01 m^2 as CurrentDensity,
	// so this also says the two spellings resolve to the same number.
	BOOST_TEST( headerAttribute( header, "coil_current" ) == 3.0e5,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	mfem::Mesh mesh( "coils-rectangle.mesh", 1, 1 );
	mfem::GridFunction driven = readGridFunction( "coils-rectangle_psi.gf", mesh );

	/*
	 * The same file with the two currents zeroed, and the same file with the
	 * coil blocks deleted outright. Written out here rather than shipped,
	 * because they are controls rather than examples -- and edited by text
	 * substitution on the shipped file so that they cannot drift away from it.
	 */
	std::string const shipped = shippedConfig( "examples/coils-rectangle.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );

	auto write = []( std::string const &path, std::string text,
	                 std::string const &prefix )
	{
		text = replaceAll( text, "Prefix = \"coils-rectangle\"",
		                   "Prefix = \"" + prefix + "\"" );
		std::ofstream file( path );
		file << text;
		return file.good();
	};

	std::string zeroed = replaceAll( shipped, "\nCurrent = 1.5e5", "\nCurrent = 0.0" );
	zeroed = replaceAll( zeroed, "\nCurrentDensity = 1.5e7", "\nCurrentDensity = 0.0" );
	BOOST_TEST_REQUIRE( zeroed != shipped, "the current substitution matched nothing" );

	// LINE-ANCHORED, because the file's own prose mentions [[coils]] and
	// [boundary] several times before either table appears -- the first
	// version of this cut the file at a COMMENT and produced a configuration
	// nobody wrote, which the driver then refused with exit 1.
	std::string stripped = shipped.substr( 0, shipped.find( "\n[[coils]]\n" ) + 1 )
	                       + shipped.substr( shipped.find( "\n[boundary]\n" ) + 1 );
	BOOST_TEST_REQUIRE( stripped.find( "\n[[coils]]\n" ) == std::string::npos );
	BOOST_TEST_REQUIRE( stripped.find( "\n[boundary]\n" ) != std::string::npos );

	BOOST_TEST_REQUIRE( write( "driver-acceptance-zerocoil.toml", zeroed, "zerocoil" ) );
	BOOST_TEST_REQUIRE( write( "driver-acceptance-nocoil.toml", stripped, "nocoil" ) );

	BOOST_TEST_REQUIRE( run( "driver-acceptance-zerocoil.toml", true ) == 0 );
	BOOST_TEST_REQUIRE( run( "driver-acceptance-nocoil.toml", true ) == 0 );

	mfem::Mesh zeroMesh( "zerocoil.mesh", 1, 1 );
	mfem::Mesh noMesh( "nocoil.mesh", 1, 1 );
	mfem::GridFunction zeroPsi = readGridFunction( "zerocoil_psi.gf", zeroMesh );
	mfem::GridFunction noPsi = readGridFunction( "nocoil_psi.gf", noMesh );

	// AN EMPTY CONTRIBUTION IS EXACTLY EMPTY.
	mfem::Vector control( zeroPsi );
	control -= noPsi;
	BOOST_TEST( control.Normlinf() == 0.0,
	            "coils carrying no current changed the answer by "
	            << control.Normlinf() << ", so the wrapper is not inert" );

	// THE FAULTS ARE THE EXAMPLE'S, AND THE FILE REPORTS THEM.
	for ( auto const &[ path, faults ] :
	      { std::pair< char const *, double >{ "coils-rectangle.nc", 32.0 },
	        std::pair< char const *, double >{ "zerocoil.nc", 32.0 },
	        std::pair< char const *, double >{ "nocoil.nc", 0.0 } } )
		BOOST_TEST( headerAttribute( ncdumpHeader( path ), "region_faults" ) == faults,
		            path << " does not report the plasma current inside its coils "
		            "that examples/coils-rectangle.toml poses" );

	// AND A REAL CURRENT DOES REAL WORK. 3.0e5 A moves psi by 22% in L2
	// on this configuration; the gate is well below that and well above the
	// round-off the control sits at.
	double const moved = relativeDifference( driven, noPsi );
	BOOST_TEST( moved > 1.0e-2,
	            "300 kA of coil current moved psi by only " << moved
	            << " relative, so the coil term is not reaching F" );
	std::printf( "\n  the coils through the driver\n"
	             "    zero current vs no coils   %.3e   (must be exactly zero)\n"
	             "    300 kA vs no coils         %.3e   relative in L2\n",
	             control.Normlinf(), moved );

	for ( char const *path : { "driver-acceptance-zerocoil.toml",
	                           "driver-acceptance-nocoil.toml" } )
		std::remove( path );
}

/*
 * `[conductors] Model = "subtracted"` -- THE SAME MACHINE WITH ITS CONDUCTORS
 * TAKEN OUT OF THE MESH, AND THE CASE EXISTS FOR THE DOUBLE COUNT.
 *
 * The split is an OPTION and the meshed route never stops working, so the two
 * must describe ONE machine. What
 * that leaves is a failure mode with no symptom of its own -- leaving
 * meq::CoilAugmentedSource in place beside psi_c puts the same amperes into the
 * equation TWICE, and the run converges, closes every border, and reports the
 * file's own `coil_current` while carrying double it. Nothing in any output
 * file could show that, which is why the control below is `psi_p + 2 psi_c`
 * rather than a tolerance.
 *
 * THE SOLVED FIELD IS A REMAINDER AND THE OUTPUT GRID IS NOT, and both halves
 * are asserted. What divides them: a `.gf` is the field's own coefficients,
 * so it keeps psi_p; the `.nc` grid is sampled
 * pointwise, so psi_c is EVALUATED there and the file carries the physical
 * flux. A reader of the interchange format must not have to know which route
 * produced it -- which is also why `conductor_model` is an attribute.
 *
 * WHAT IS *NOT* ASSERTED HERE IS A RATE. The library case
 * ConductorSubtraction.cpp holds that, on a fixture whose element edges lie on
 * the conductor edges; examples/coils-rectangle.toml's deliberately do not --
 * its own header says about three cells per coil are cut -- so the meshed arm
 * carries an O( h ) source error at the conductor boundary that no refinement
 * of THIS file removes cheaply. The gate below is set against that, and it is
 * the meshed route's error rather than the split's.
 */
BOOST_AUTO_TEST_CASE( theDriverTakesTheConductorsOutOfTheMesh )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/coils-rectangle.toml" ) ) == 0 );
	mfem::Mesh meshedMesh( "coils-rectangle.mesh", 1, 1 );
	mfem::GridFunction const meshed =
		readGridFunction( "coils-rectangle_psi.gf", meshedMesh );

	// THE SAME FILE WITH ONE TABLE ADDED, by text substitution on the shipped
	// one so that the two cannot drift apart. `[boundary]` is line-anchored for
	// the reason theDriverAddsTheCoilsToF records: this file's own prose names
	// the table several times before it appears.
	std::string const shipped = shippedConfig( "examples/coils-rectangle.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string split = replaceAll( shipped, "\n[boundary]\n",
	                                "\n[conductors]\nModel = \"subtracted\"\n"
	                                "\n[boundary]\n" );
	BOOST_TEST_REQUIRE( split != shipped,
	                    "the [boundary] substitution matched nothing" );
	split = replaceAll( split, "Prefix = \"coils-rectangle\"",
	                    "Prefix = \"subtracted\"" );
	{
		std::ofstream file( "driver-acceptance-subtracted.toml" );
		file << split;
		BOOST_TEST_REQUIRE( file.good() );
	}

	BOOST_TEST_REQUIRE( run( "driver-acceptance-subtracted.toml" ) == 0,
	                    "the driver did not exit 0 under [conductors]" );

	// THE PROVENANCE. A filament set and a rectangle set of the same currents
	// are different machines, so a file that does not say which produced it
	// cannot be differenced against another -- which is the one thing the
	// interchange format exists for.
	std::string const header = ncdumpHeader( "subtracted.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "ncdump could not read subtracted.nc" );
	BOOST_TEST( header.find( "conductor_model = \"subtracted\"" )
	            != std::string::npos,
	            "the .nc does not record which conductor model produced it" );
	BOOST_TEST( headerAttribute( header, "coils" ) == 2.0 );
	BOOST_TEST( headerAttribute( header, "coil_current" ) == 3.0e5,
	            boost::test_tools::tolerance( 1.0e-12 ) );

	mfem::Mesh splitMesh( "subtracted.mesh", 1, 1 );
	mfem::GridFunction remainder =
		readGridFunction( "subtracted_psi.gf", splitMesh );
	BOOST_TEST_REQUIRE( remainder.Size() == meshed.Size(),
	                    "the two routes did not produce the same space" );

	// psi_c AT THE SAME DOFS. The potential space is a nodal GaussLobatto L2
	// space, so a dof coefficient IS the value at its node and this projection
	// is interpolation -- O( h^{k+1} ), the solution's own order, which is what
	// makes the comparison below a statement about the discretisation rather
	// than about the projection.
	meq::ConductorField conductors;
	conductors.add( meq::Coil( 2.10, 0.60, 0.05, 0.05, 1.5e5 ) );
	conductors.add( meq::Coil( 2.10, -0.60, 0.05, 0.05, 1.5e5 ) );

	mfem::FunctionCoefficient psiC(
		[ &conductors ]( mfem::Vector const &x )
		{
			return conductors.psi( std::max( 0.0, static_cast<double>( x( 0 ) ) ),
			                        static_cast<double>( x( 1 ) ) );
		} );
	mfem::GridFunction analytic( remainder.FESpace() );
	analytic.ProjectCoefficient( psiC );

	// (1) THE SOLVED FIELD REALLY IS A REMAINDER. If the driver had quietly
	// solved the same problem the meshed route does, this would be small and
	// every other assertion here would pass for the wrong reason.
	double const untouched = relativeDifference( remainder, meshed );
	BOOST_TEST( untouched > 1.0e-1,
	            "the .gf written under [conductors] is not a remainder: it "
	            "differs from the meshed answer by only " << untouched );

	mfem::GridFunction recovered( remainder );
	recovered += analytic;
	double const restored = relativeDifference( recovered, meshed );

	// (2) AND ADDING psi_c BACK RECOVERS THE MESHED ANSWER.
	//
	// THE GATE IS THE MESHED ARM'S OWN ERROR AND NOT THE SPLIT'S, which is why
	// it is 8% against an observed 4.7e-02 rather than anything near round-off.
	// examples/coils-rectangle.toml's coils are 0.10 m square against cells of
	// 0.0625 x 0.0583, so about three cells per conductor are CUT and the meshed
	// source carries a jump inside an element -- its own header says so. Driving
	// that number down is a property of the mesh, and the margin is deliberate:
	// a case whose gate sits a few per cent above its reading goes red on an
	// unrelated change to the quadrature or the refinement rather than on a
	// defect. Measured at three refinement levels the difference falls at
	// observed rate 2.69, which is what says it is the discretisation --
	// MEASUREMENTS.md M-144 has that table.
	BOOST_TEST( restored < 8.0e-2,
	            "psi_p + psi_c does not reproduce the meshed equilibrium: "
	            << restored << " relative" );

	// (3) THE DOUBLE-COUNT CONTROL, which is the whole reason this case exists.
	// If `coils` were left wrapped around the source beside psi_c, the solved
	// remainder would be short by one conductor field and psi_p + 2 psi_c would
	// be the thing that matched. It must be much WORSE, not merely different.
	mfem::GridFunction doubled( recovered );
	doubled += analytic;
	double const twice = relativeDifference( doubled, meshed );
	BOOST_TEST( twice > 10.0*restored,
	            "psi_p + 2 psi_c is " << twice << " against psi_p + psi_c at "
	            << restored << ", which is not the separation a correctly "
	            "counted conductor gives" );

	std::printf( "\n  the conductors out of the mesh, through the driver\n"
	             "    the .gf against the meshed psi   %.3e   (a remainder)\n"
	             "    psi_p + psi_c                    %.3e   relative in L2\n"
	             "    psi_p + 2 psi_c (double count)   %.3e   must be far worse\n",
	             untouched, restored, twice );

	std::remove( "driver-acceptance-subtracted.toml" );
}

/*
 * CS-6: THE RESTART FILE SAYS WHAT IT HOLDS AND WHAT IT IS A REMAINDER FROM.
 *
 * CLAUDE_FB.md, *The `.gf` cannot say it holds a remainder, so the `.nc` is the
 * restart*, has the finding and its answer. The finding: a `.gf` written under
 * `[conductors] Model` holds `psi_p` and is INDISTINGUISHABLE from one that
 * holds `psi` -- GridFunction::Save writes the space header and the
 * coefficients, and there is nowhere for a third fact to go. The answer: the
 * `.nc` carries a second representation beside its rasterization -- every
 * coefficient, the space, `content`, and the conductor TABLE -- because a flag
 * would tell a reader they hold the wrong field without letting them fix it.
 *
 * **THE ASSERTION IS A RECONSTRUCTION AND NOT A PRESENCE CHECK, AND THAT IS
 * THE ONLY VERSION OF THIS TEST WORTH HAVING.** Asserting that the variables
 * exist would pass against a file whose conductor table was transposed, whose
 * currents were the wrong sign, or whose `mu0` was the wrong one. So this
 * builds a meq::ConductorField FROM THE FILE'S OWN NUMBERS -- nothing is
 * repeated from the TOML -- and requires that the coefficients plus that field
 * reproduce the physical flux. If any column is wrong the sum is wrong.
 *
 * The only thing taken from outside the `.nc` here is the mesh, read from the
 * `.mesh` the run wrote beside it under `--gf`. The `.nc` EMBEDS that mesh too,
 * as its `mesh` variable, as MFEM's own text rather than a serialiser of
 * MEQ's -- and OutputConversion is where the two are asserted to be the same
 * bytes.
 */
BOOST_AUTO_TEST_CASE( theRestartFileSaysWhatItHoldsAndWhatItIsARemainderFrom )
{
	std::string const shipped = shippedConfig( "examples/coils-rectangle.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string split = replaceAll( shipped, "\n[boundary]\n",
	                                "\n[conductors]\nModel = \"subtracted\"\n"
	                                "\n[boundary]\n" );
	BOOST_TEST_REQUIRE( split != shipped );
	split = replaceAll( split, "Prefix = \"coils-rectangle\"",
	                    "Prefix = \"cs6\"" );
	{
		std::ofstream file( "driver-acceptance-cs6.toml" );
		file << split;
		BOOST_TEST_REQUIRE( file.good() );
	}
	BOOST_TEST_REQUIRE( run( "driver-acceptance-cs6.toml" ) == 0 );

	std::string const header = ncdumpHeader( "cs6.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "ncdump could not read cs6.nc" );

	// (1) IT SAYS WHICH FIELD IT HOLDS. The one attribute that makes the
	// question answerable; a reader who does not look at it is exactly where
	// the `.gf` leaves them.
	BOOST_TEST( header.find( "content = \"remainder" ) != std::string::npos,
	            "the restart file does not say that it holds a remainder" );
	BOOST_TEST( header.find( "string mesh ;" ) != std::string::npos,
	            "the restart file does not carry the mesh its coefficients live on" );
	BOOST_TEST( header.find( "mesh_file = \"cs6.mesh\"" ) != std::string::npos,
	            "a run asked for --gf does not name the .mesh it wrote beside the .nc" );
	BOOST_TEST( header.find( "fe_collection" ) != std::string::npos,
	            "the restart file does not describe its finite element space" );

	// (2) THE CONDUCTORS, OUT OF THE FILE AND NOT OUT OF THE TOML.
	std::vector<double> const kind = ncdumpVariable( "cs6.nc", "conductor_kind" );
	std::vector<double> const cr = ncdumpVariable( "cs6.nc", "conductor_R" );
	std::vector<double> const cz = ncdumpVariable( "cs6.nc", "conductor_Z" );
	std::vector<double> const chw = ncdumpVariable( "cs6.nc", "conductor_half_width" );
	std::vector<double> const chh = ncdumpVariable( "cs6.nc", "conductor_half_height" );
	std::vector<double> const ci = ncdumpVariable( "cs6.nc", "conductor_current" );
	double const mu0 = headerAttribute( header, "mu0" );

	BOOST_TEST_REQUIRE( !kind.empty(),
	                    "the restart file carries no conductor table, so a "
	                    "reader cannot reconstruct what the remainder is a "
	                    "remainder from" );
	BOOST_TEST_REQUIRE( cr.size() == kind.size() );
	BOOST_TEST_REQUIRE( cz.size() == kind.size() );
	BOOST_TEST_REQUIRE( chw.size() == kind.size() );
	BOOST_TEST_REQUIRE( chh.size() == kind.size() );
	BOOST_TEST_REQUIRE( ci.size() == kind.size() );
	BOOST_TEST_REQUIRE( ( std::isfinite( mu0 ) && mu0 > 0.0 ),
	                    "the restart file carries no mu0, without which the "
	                    "conductor table is a set of ampere-turns and no field" );

	meq::ConductorField fromFile( mu0 );
	for ( std::size_t i = 0; i < kind.size(); ++i )
	{
		if ( kind[ i ] == 0.0 )
			fromFile.add( meq::Coil( cr[ i ], cz[ i ], chw[ i ], chh[ i ],
			                         ci[ i ] ) );
		else
			fromFile.add( meq::CurrentFilament( cr[ i ], cz[ i ], ci[ i ] ) );
	}

	// (3) THE COEFFICIENTS, ALSO OUT OF THE FILE, AGAINST THE .gf THE SAME RUN
	// WROTE. Equal to the last bit: the `.nc` holds the same doubles the `.gf`
	// does, so any difference at all is a layout or a precision fault rather
	// than a tolerance question.
	std::vector<double> const coefficients =
		ncdumpVariable( "cs6.nc", "psi_coefficients" );
	mfem::Mesh mesh( "cs6.mesh", 1, 1 );
	mfem::GridFunction const remainder = readGridFunction( "cs6_psi.gf", mesh );
	BOOST_TEST_REQUIRE( coefficients.size()
	                    == static_cast<std::size_t>( remainder.Size() ),
	                    "the .nc carries " << coefficients.size()
	                    << " coefficients where the .gf carries "
	                    << remainder.Size() );

	double worstCoefficient = 0.0;
	for ( int i = 0; i < remainder.Size(); ++i )
		worstCoefficient = std::max(
			worstCoefficient,
			std::fabs( coefficients[ static_cast<std::size_t>( i ) ]
			           - remainder( i ) ) );

	// ncdump prints at its own precision rather than round-tripping the bits,
	// so this is a layout check and not a bit-exactness one -- the assertion is
	// scaled to the field.
	double biggest = 0.0;
	for ( int i = 0; i < remainder.Size(); ++i )
		biggest = std::max( biggest,
		                    static_cast<double>( std::fabs( remainder( i ) ) ) );
	double const scale = std::max( 1.0e-300, biggest );
	BOOST_TEST( worstCoefficient/scale < 1.0e-6,
	            "the coefficients in the .nc are not the ones in the .gf: "
	            << worstCoefficient/scale << " relative, which is a layout "
	            "fault rather than a precision one" );

	// (4) AND THE RECONSTRUCTION, WHICH IS THE ACCEPTANCE. The file's own
	// conductor table, evaluated at the space's own nodes, added to the file's
	// own coefficients, must give the physical flux -- which the same run wrote
	// beside it as the viewing artefact.
	mfem::FunctionCoefficient psiC(
		[ &fromFile ]( mfem::Vector const &x )
		{
			return fromFile.psi( std::max( 0.0, static_cast<double>( x( 0 ) ) ),
			                     static_cast<double>( x( 1 ) ) );
		} );
	mfem::GridFunction rebuilt(
		const_cast<mfem::FiniteElementSpace *>( remainder.FESpace() ) );
	rebuilt.ProjectCoefficient( psiC );
	rebuilt += remainder;

	mfem::GridFunction const written =
		readGridFunction( "cs6_psi_total.gf", mesh );
	BOOST_TEST_REQUIRE( written.Size() == rebuilt.Size(),
	                    "the driver did not write cs6_psi_total.gf on the same "
	                    "space" );

	// TWO ROUTES TO ONE FIELD, so what separates them is round-off over a
	// projection and an addition rather than a tolerance. Measured in single:
	// 5.78e-08 relative, which is 0.49 of ONE eps. A table that did not
	// describe the field -- a wrong current, a transposed coordinate, a missing
	// coil -- is O( 1 ) here. exactAgreementFloor() is exactly zero in double,
	// where this stays the 1e-12 identity it has always been.
	double const agreement = relativeDifference( rebuilt, written );
	BOOST_TEST( agreement < 1.0e-12 + meq::tests::exactAgreementFloor( 1.0 ),
	            "the conductor table in the .nc does not reproduce the field "
	            "the same run wrote: " << agreement << " relative. The file is "
	            "then not enough to read itself, which is the whole of what "
	            "CS-6 is for" );

	// (5) AND THE CONTROL: THE REMAINDER IS NOT THE TOTAL. Without this the
	// four assertions above would all pass on a run where psi_c happened to be
	// negligible, and the test would be measuring nothing.
	double const shift = relativeDifference( written, remainder );
	BOOST_TEST( shift > 1.0e-1,
	            "psi_c is only " << shift << " of the field here, so this case "
	            "cannot tell a reconstructed total from the remainder it "
	            "started with" );

	std::printf( "\n  CS-6: the .nc read with nothing but itself\n"
	             "    conductors in the table               %d\n"
	             "    coefficients, .nc against .gf         %.3e relative\n"
	             "    rebuilt total against the written one %.3e relative\n"
	             "    and the remainder is %.3e from the total\n",
	             static_cast<int>( kind.size() ), worstCoefficient/scale,
	             agreement, shift );

	std::remove( "driver-acceptance-cs6.toml" );
}

/*
 * A MESH FROM A FILE, AND THE GRID EXTENT THAT USED TO BE LOST WITH IT.
 *
 * `[mesh] File` supplies no `RMin`..`ZMax`, and those four keys are what the
 * gridded output samples over -- so the extent came out empty, `meq::GridSampler`
 * refused, and a run that had ALREADY SOLVED was lost at the output stage. The
 * driver takes the mesh's own bounding box instead.
 *
 * NOT A CORNER CASE. The half-disc reaching the axis that free boundary needs
 * cannot come from `MakeCartesian2D` at all -- it is a semicircle centred on
 * R = 0, and the exterior expansion is a statement about exactly that geometry
 * -- so a free-boundary run ALWAYS reads its mesh from a file. See
 * tools/mesh/README.md and tools/mesh/halfdisc.py, which generates it.
 *
 * The mesh here is written by MFEM rather than by gmsh, deliberately: what is
 * being tested is the driver's handling of a mesh whose extent it did not
 * choose, and generating one needs gmsh, which the test suite does not require.
 * The gmsh path is exercised by `halfdisc.py --check`, which re-reads its own
 * output.
 */
BOOST_AUTO_TEST_CASE( theDriverTakesItsGridFromAMeshItDidNotBuild )
{
	// A box that is NOT at the origin and is NOT square, so a driver that fell
	// back to a default extent, or transposed the two directions, disagrees.
	double const minRadius = 1.3, maxRadius = 2.1, zMin = -0.55, zMax = 0.75;
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(
			6, 8, mfem::Element::TRIANGLE, false, maxRadius - minRadius, zMax - zMin );
		mesh.Transform( [ & ]( mfem::Vector const &in, mfem::Vector &out )
		{
			out = in;
			out( 0 ) += minRadius;
			out( 1 ) += zMin;
		} );
		std::ofstream file( "driver-acceptance-frommesh.mesh" );
		mesh.Print( file );
	}

	{
		std::ofstream file( "driver-acceptance-frommesh.toml" );
		file << "[mesh]\n"
		        "File = \"driver-acceptance-frommesh.mesh\"\n"
		        "\n[discretisation]\nPolynomialDegree = 2\n"
		        "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		        "\n[boundary]\nType = \"zero\"\n"
		        "\n[output]\nDirectory = \".\"\nPrefix = \"frommesh\"\n"
		        "GridNR = 33\nGridNZ = 33\n";
	}

	BOOST_TEST_REQUIRE( run( "driver-acceptance-frommesh.toml" ) == 0,
	                    "the driver did not exit 0 on a mesh read from a file" );
	BOOST_TEST_REQUIRE( exists( "frommesh.nc" ),
	                    "the gridded output was not written, which is the "
	                    "failure this case exists for -- the solve succeeded "
	                    "and the answer was lost at the output stage" );

	// The extent is the MESH's, read back through ncdump rather than through
	// MEQ's own writer.
	std::pair<double, double> const radius = coordinateRange( "frommesh.nc", "R" );
	std::pair<double, double> const z = coordinateRange( "frommesh.nc", "Z" );
	// THE EXTENT COMES OUT OF THE MESH'S OWN VERTICES, WHICH ARE real_t. A
	// corner written as 1.3 reads back 1.29999995231628 in single -- 3.67e-08
	// relative, a third of one eps -- so the tolerance is a relative
	// round-off and not a literal. The failure it guards is a grid taken from
	// a DIFFERENT mesh, which is O( 1 ) out. In double the historical 1e-12
	// dominates and nothing moves. M-220.
	double const extentTolerance =
		meq::tests::scalarAgreementFloor( 1.0e-12, 1.0 );
	BOOST_TEST( radius.first == minRadius,
	            boost::test_tools::tolerance( extentTolerance ) );
	BOOST_TEST( radius.second == maxRadius,
	            boost::test_tools::tolerance( extentTolerance ) );
	BOOST_TEST( z.first == zMin,
	            boost::test_tools::tolerance( extentTolerance ) );
	BOOST_TEST( z.second == zMax,
	            boost::test_tools::tolerance( extentTolerance ) );
	std::printf( "\n  a mesh MEQ did not build\n"
	             "    grid R [%.4f, %.4f]  Z [%.4f, %.4f]  from the mesh itself\n",
	             radius.first, radius.second, z.first, z.second );

	for ( char const *path : { "driver-acceptance-frommesh.toml",
	                           "driver-acceptance-frommesh.mesh" } )
		std::remove( path );
}

BOOST_AUTO_TEST_CASE( theDriverReportsConfigurationErrorsAsExitOne )
{
	BOOST_TEST( run( "examples/does-not-exist.toml" ) == 1,
	            "a missing configuration file must exit 1" );

	// A file that parses as TOML but is not a valid meq configuration.
	{
		std::ofstream bad( "driver-acceptance-bad.toml" );
		// Complete but for the one thing under test, so that exit 1 is earned by
		// the unknown source type and not by an unrelated missing table.
		bad << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		    << "NR = 3\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 2\n"
		    << "\n[source]\nType = \"not-a-source\"\n";
	}
	BOOST_TEST( run( "driver-acceptance-bad.toml" ) == 1,
	            "an unknown [source] Type must exit 1" );

	// An unknown key, which the parser rejects rather than ignores -- the
	// reason rejectUnknownKeys() exists is that a typo in a key name otherwise
	// becomes a silently defaulted value.
	{
		std::ofstream bad( "driver-acceptance-typo.toml" );
		bad << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		    << "NR = 3\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 2\n"
		    << "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		    << "\n[output]\nPrefix = \"typo\"\nGirdNR = 65\n";
	}
	BOOST_TEST( run( "driver-acceptance-typo.toml" ) == 1,
	            "a misspelled key must exit 1 rather than be silently ignored" );

	std::remove( "driver-acceptance-bad.toml" );
	std::remove( "driver-acceptance-typo.toml" );
}

/*
 * THE TWO PERFORMANCE KEYS, AND WHAT THE DRIVER REFUSES RATHER THAN
 * APPROXIMATES.
 *
 * `[solver] AssemblyMode` and `TraceSolver` are the only solver knobs exposed to
 * TOML, and they are exposed because neither can change the answer -- the two
 * assembly modes are asserted bit for bit and the three trace solvers agree to
 * 1e-14. That is also exactly why an unavailable one must be REFUSED rather than
 * substituted: a silent fallback would be invisible in the result.
 *
 * THIS CASE EXISTS BECAUSE EXERCISING THE KEYS FOUND A REAL BUG THAT REASONING
 * ABOUT THEM DID NOT. `TraceSolver = "cudss"` passed every check -- the spelling
 * is valid and this build genuinely has cuDSS -- and then aborted inside CUDA
 * with `cudaMemcpyDeviceToDevice ... invalid argument`, because cuDSS reads its
 * data through MFEM's device-aware accessors and the driver configures no
 * mfem::Device. The library had documented that requirement all along; putting
 * the choice in a config file is what made it reachable by somebody who had not
 * read it. The driver now refuses it with a message naming the reason, and this
 * is what stops that regressing.
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesASolverItCannotHonour )
{
	auto write = []( char const *path, char const *solverBody )
	{
		std::ofstream file( path );
		file << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		     << "NR = 4\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 1\n"
		     << "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		     << "\n[solver]\n" << solverBody
		     << "\n[output]\nPrefix = \"driver-acceptance-solver\"\n";
	};

	// A misspelling, refused at parse -- Config can check the string and does.
	write( "driver-acceptance-mode.toml", "AssemblyMode = \"parallel\"\n" );
	BOOST_TEST( run( "driver-acceptance-mode.toml" ) == 1,
	            "an unknown AssemblyMode spelling must exit 1" );

	// The capitalised spelling, which is the plausible mistake: TOML KEYS in
	// meq are UpperCamelCase, so a reader may expect the VALUES to be too.
	// There is no case folding anywhere in Config, deliberately.
	write( "driver-acceptance-case.toml", "AssemblyMode = \"Threaded\"\n" );
	BOOST_TEST( run( "driver-acceptance-case.toml" ) == 1,
	            "AssemblyMode values are lower case and are compared literally, "
	            "so \"Threaded\" must be refused rather than quietly accepted" );

	// cuDSS: a valid spelling, possibly present in the build, and refused by the
	// DRIVER because it needs an mfem::Device that the driver does not create.
	// Asserted unconditionally, because the refusal does not depend on whether
	// this build has cuDSS -- that is the point of it.
	// CompensatedResidual and CompensatedAssembly: refused where MFEM has no
	// SetCompensatedResidual() / SetCompensatedAssembly(), and solved where it
	// has, on the host as on a device: MFEM compensates the element loop
	// where CanCompensateElementLoop() holds (MEASUREMENTS.md M-552).
	write( "driver-acceptance-compensated.toml", "CompensatedResidual = true\n" );
	BOOST_TEST( run( "driver-acceptance-compensated.toml" )
	            == ( meq::GradShafranovSolver::compensatedResidualAvailable() ? 0 : 1 ),
	            "[solver] CompensatedResidual = true must exit 1 where MFEM has no "
	            "SetCompensatedResidual(), and solve where it has" );
	write( "driver-acceptance-compensated-assembly.toml", "CompensatedAssembly = true\n" );
	BOOST_TEST( run( "driver-acceptance-compensated-assembly.toml" )
	            == ( meq::GradShafranovSolver::compensatedAssemblyAvailable() ? 0 : 1 ),
	            "[solver] CompensatedAssembly = true must exit 1 where MFEM has no "
	            "SetCompensatedAssembly(), and solve where it has" );

	write( "driver-acceptance-cudss.toml", "TraceSolver = \"cudss\"\n" );
	BOOST_TEST( run( "driver-acceptance-cudss.toml" ) == 1,
	            "TraceSolver = \"cudss\" must exit 1 from the driver. If this "
	            "passes, the driver has started accepting it -- and without an "
	            "mfem::Device that is not a solve, it is a raw CUDA abort with "
	            "nothing in the message about the key that caused it" );

	/*
	 * And the defaults, plus an explicit HONOURABLE choice, must still SOLVE.
	 * A test that only checked refusals would pass with every value refused.
	 *
	 * **WHICH CHOICE IS HONOURABLE IS A PROPERTY OF THE BUILD, AND NAMING ONE
	 * HERE MADE THIS CASE UNRUNNABLE IN HALF OF THEM.** It asked for
	 * `"umfpack"`, and UMFPACK is DOUBLE ONLY -- SuiteSparse has no
	 * single-precision build -- so under `MFEM_PRECISION = single` the driver
	 * refused it, correctly, and the case read that refusal as the driver
	 * refusing something it can honour. The same absence took
	 * `examples/coils-rectangle.toml` and `examples/mhd-rectangle.toml` with
	 * it, six failing cases across this file and `DeviceParity` from one
	 * missing package. The two examples now name no solver at all; this case
	 * names whichever one THIS build has, which is the question it is really
	 * asking. M-221.
	 */
#if defined( MFEM_USE_SUITESPARSE )
	char const *const honourable = "umfpack";
#elif defined( MFEM_USE_MKL_PARDISO )
	char const *const honourable = "pardiso";
#else
	char const *const honourable = nullptr;
#endif
	if ( honourable == nullptr )
		BOOST_TEST_MESSAGE(
			"  *** SKIPPED the honoured-choice half: this build links no direct "
			"trace solver at all, so there is no value of TraceSolver it could "
			"accept and the refusals above are the whole of what it can do." );
	else
	{
		std::string const body =
			std::string( "TraceSolver = \"" ) + honourable + "\"\n";
		write( "driver-acceptance-ok.toml", body.c_str() );
		BOOST_TEST( run( "driver-acceptance-ok.toml" ) == 0,
		            "an explicit TraceSolver = \"" << honourable << "\" must "
		            "solve -- it is what this build links -- or the refusals "
		            "above are testing nothing" );
	}

	std::remove( "driver-acceptance-mode.toml" );
	std::remove( "driver-acceptance-case.toml" );
	std::remove( "driver-acceptance-cudss.toml" );
	std::remove( "driver-acceptance-ok.toml" );
}

/*
 * A FREE CURRENT WITH NOTHING TO DETERMINE IT IS REFUSED, AND SO IS AN INVERSE
 * SOLVE THE DRIVER CANNOT POSE.
 *
 * `Free = true` makes a current an unknown, and [inverse]'s targets are what
 * determine it (INVERSE-AND-RECONSTRUCTION-PLAN.md IV-5). A Free current with
 * no [inverse] would be a null direction of every Newton step, and run
 * forward it would solve with the seed Current as data -- the
 * accepted-and-ignored key. So the configuration refuses it with exit 1, on a
 * coil and on a circuit; it refuses [inverse] on a source that is not
 * normalised, since only the bordered Newton carries the currents; and the
 * same file with neither must SOLVE, or the case would pass with every coil
 * refused. Asserted on the PAIRING, as theDriverRefusesThreadedAssemblyOnADevice
 * is. The positive inverse case is InverseSolve.cpp's
 * theDriverSolvesAnInverseProblem, on the DIII-D machine.
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesAFreeCurrentWithNothingToDetermineIt )
{
	auto write = []( char const *path, char const *coilExtra, char const *circuits )
	{
		std::ofstream file( path );
		file << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		     << "NR = 4\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 1\n"
		     << "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		     << "\n[[coils]]\nName = \"PU\"\nCentreR = 1.5\nCentreZ = 1.2\n"
		     << "HalfWidth = 0.1\nHalfHeight = 0.1\n" << coilExtra
		     << "\n[[coils]]\nName = \"PL\"\nCentreR = 1.5\nCentreZ = -1.2\n"
		     << "HalfWidth = 0.1\nHalfHeight = 0.1\nCurrent = 1.0e3\n"
		     << circuits
		     << "\n[output]\nPrefix = \"driver-acceptance-free\"\n";
	};

	write( "driver-acceptance-free-coil.toml", "Current = 1.0e3\nFree = true\n", "" );
	BOOST_TEST( run( "driver-acceptance-free-coil.toml" ) == 1,
	            "a Free coil with no [inverse] must be refused" );

	// AND WITH TARGETS, on a source that is not normalised: there is no
	// bordered Newton to carry the current as an unknown.
	write( "driver-acceptance-free-inverse.toml", "Current = 1.0e3\nFree = true\n",
	       "\n[inverse]\n[[inverse.isoflux]]\nR1 = 1.0\nZ1 = 0.5\nR2 = 1.0\nZ2 = -0.5\n" );
	BOOST_TEST( run( "driver-acceptance-free-inverse.toml" ) == 1,
	            "[inverse] on a source that is not normalised must be refused" );

	write( "driver-acceptance-free-circuit.toml", "",
	       "\n[[circuits]]\nName = \"P\"\nCurrent = 1.0e3\nFree = true\n"
	       "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" );
	BOOST_TEST( run( "driver-acceptance-free-circuit.toml" ) == 1,
	            "a Free circuit with no [inverse] must be refused" );

	// The same circuit, NOT free, is a forward notation and solves.
	write( "driver-acceptance-circuit.toml", "",
	       "\n[[circuits]]\nName = \"P\"\nCurrent = 1.0e3\n"
	       "Coils = [ { Name = \"PU\", Multiplier = 1.0 } ]\n" );
	BOOST_TEST( run( "driver-acceptance-circuit.toml" ) == 0,
	            "a circuit that is not Free is data and must solve" );
}

/*
 * A DEVICE AND MEQ'S THREADED ASSEMBLY CANNOT BE COMBINED, AND THE ABORT THAT
 * RESULTS NAMES NEITHER OF THEM.
 *
 * MFEM registers buffers lazily in its memory manager once an mfem::Device
 * exists -- Memory<T>::MakeAlias(), SetDeviceMemoryType() and the device arms
 * of Read/Write/ReadWrite -- into general/mem_manager.cpp's `maps->memories`
 * and `maps->aliases`, two bare std::unordered_maps carrying no mutex, no
 * critical section and no atomic. MixedSystemForm's assembly element loops are
 * `#pragma omp parallel`, so with a Device configured those insertions arrive
 * from every thread at once and the container corrupts. Without a Device those
 * arms are never taken, which is why host threaded assembly has always been
 * safe and why this refusal is device-only.
 *
 * MEASURED with a thread count and not argued: OMP_NUM_THREADS=1 solves
 * machine-f-diiid and reproduces the host's own 7 / 3 / 2 Newton counts, and
 * OMP_NUM_THREADS=8 aborts in MemoryManager::CheckHostMemoryType_ with "alias
 * pointer is not registered". DEVICE-PLAN.md section 3.3, item 7.
 *
 * THE CASE ASSERTS THE PAIRING RATHER THAN THE REFUSAL, which is the standing
 * lesson from the reserved profile keys: a test that checked only the refusal
 * would pass equally against a driver that refused the combination everywhere,
 * including the two cells that must still run.
 *
 * --device debug is used rather than --device cuda deliberately. It carries
 * the device memory semantics that cause this and needs no GPU at all, so the
 * case is portable to a machine that has never built CUDA -- and it is the
 * same instrument section 4 of DEVICE-PLAN.md prescribes.
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesThreadedAssemblyOnADevice )
{
	if ( !meq::GradShafranovSolver::assemblyModeAvailable(
	         meq::GradShafranovSolver::AssemblyMode::Threaded ) )
	{
		// A stock MFEM has neither MFEM_USE_OPENMP nor MFEM_THREAD_SAFE, and
		// then "threaded" is already refused for a different reason by the
		// check above this one -- so every cell below would read 1 and the
		// pairing would be untestable rather than failing.
		BOOST_TEST_MESSAGE( "MFEM has no threaded assembly: SKIPPED" );
		return;
	}

	{
		std::ofstream file( "driver-acceptance-devthread.toml" );
		file << "[mesh]\nRMin = 0.1\nRMax = 1.9\nZMin = -1.7\nZMax = 1.7\n"
		     << "NR = 4\nNZ = 4\n\n[discretisation]\nPolynomialDegree = 1\n"
		     << "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		     << "\n[solver]\nAssemblyMode = \"threaded\"\n"
		     << "\n[output]\nPrefix = \"driver-acceptance-devthread\"\n";
	}

	/*
	 * EVERY CELL SETS OMP_NUM_THREADS ITSELF, and that is load bearing:
	 * tests/CMakeLists.txt pins MKL_NUM_THREADS and deliberately does NOT pin
	 * this one, so a single-core runner would otherwise turn the refusal cell
	 * into the honoured cell and the case would pass having tested nothing.
	 */
	auto runWith = []( char const *threads, char const *extra )
	{
		std::string const command = "OMP_NUM_THREADS=" + std::string( threads )
		                            + " " + std::string( driver() )
		                            + " driver-acceptance-devthread.toml "
		                            + extra + " > /dev/null 2>&1";
		int const status = std::system( command.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	};

	BOOST_TEST( runWith( "2", "--device debug" ) == 1,
	            "AssemblyMode = \"threaded\" under --device above one thread "
	            "must exit 1. If this passes, the driver has started accepting "
	            "the combination -- and what follows is not a solve but an "
	            "abort inside MFEM's memory manager, three frames down, with "
	            "nothing in the message naming this key or --device" );

	BOOST_TEST( runWith( "1", "--device debug" ) == 0,
	            "one OpenMP thread is measured to be safe and must still run, "
	            "or the refusal is broader than the defect it guards" );

	BOOST_TEST( runWith( "2", "" ) == 0,
	            "threaded assembly with no device must be untouched: the "
	            "unguarded registrations only happen under a Device, and a "
	            "refusal that reached the host path would cost MEQ its "
	            "default assembly mode" );

	std::remove( "driver-acceptance-devthread.toml" );
}

/*
 * [discretisation] TauFollowsReaction UNDER A DEVICE IS REFUSED, AND ON THE
 * HOST IT RUNS. Its residual and gradient take upstream's device seam, but its
 * border columns' face term, the frozen tau of the reconstruction and a
 * rotating source's residual are host loops, so under --device part of the
 * solve would run on one host core (DEVICE-PLAN.md section 8). Asserted on the
 * PAIRING, as theDriverRefusesThreadedAssemblyOnADevice
 * is, so a driver refusing the key everywhere fails too; the host cell is also
 * the key's one run through the driver on the plain, unbordered Newton.
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesAFollowingTauOnADevice )
{
	std::string const shipped = shippedConfig( "examples/manufactured-driver.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string text = replaceAll( shipped, "PolynomialDegree = 3\n",
	                               "PolynomialDegree = 3\nTauFollowsReaction = 10.0\n" );
	BOOST_TEST_REQUIRE( text != shipped, "the [discretisation] substitution matched nothing" );
	text = replaceAll( text, "Prefix = \"manufactured-driver\"",
	                   "Prefix = \"driver-acceptance-following\"" );
	{
		std::ofstream file( "driver-acceptance-following.toml" );
		file << text;
	}
	auto runWith = []( char const *extra )
	{
		std::string const command = std::string( driver() ) + " driver-acceptance-following.toml "
		                            + extra + " > /dev/null 2>&1";
		int const status = std::system( command.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	};
	BOOST_TEST( runWith( "--device debug" ) == 1,
	            "TauFollowsReaction under --device must exit 1: accepted, part of the "
	            "solve would run on one host core under the Device" );
	BOOST_TEST( runWith( "" ) == 0,
	            "TauFollowsReaction on the host must solve, or the refusal is broader "
	            "than the reason for it" );
	std::remove( "driver-acceptance-following.toml" );
}

/*
 * AN ADAPTIVE BOX WHOSE LABEL TERMS HAVE NO DEVICE ROUTE IS REFUSED UNDER A
 * DEVICE (ADAPTIVE-SESSION-PLAN.md AS-5). The rotating mirror runs under
 * --device only with CutRule = false, where no element is certified cut and
 * L1 and L2 would be zero without a word. Asserted on the PAIRING, by the
 * refusal's own words: the file with [adaptivity] is refused, exit 1, under
 * --device debug; the same file without it, and with it under --device cpu
 * (the host loop reads the terms there), passes the refusal and stops later
 * at the mesh this test does not make, which each asserts by the mesh's name. So the refusal is the adaptive loop's
 * and the named device's, and nothing broader.
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesAnAdaptiveBoxWhoseLabelTermsHaveNoDeviceRoute )
{
	std::string const shipped = shippedConfig( "examples/mirror-rotating.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string const plain = replaceAll( shipped, "[discretisation]\n", "[discretisation]\nCutRule = false\n" );
	BOOST_TEST_REQUIRE( plain != shipped, "the [discretisation] substitution matched nothing" );
	std::string const meshLine = "File = \"mirror-rotating.msh\"";
	BOOST_TEST_REQUIRE( plain.find( meshLine ) != std::string::npos, "the [mesh] File line moved" );
	std::string const unmade = replaceAll( plain, meshLine, "File = \"driver-acceptance-no-such.msh\"" );
	{
		std::ofstream file( "driver-acceptance-adaptive-box-plain.toml" );
		file << unmade;
	}
	{
		std::ofstream file( "driver-acceptance-adaptive-box.toml" );
		file << unmade << "\n[adaptivity]\nEnabled = true\nMaxIterations = 2\n";
	}
	auto runWith = []( char const *stem, char const *device, std::string &output )
	{
		std::string const log = std::string( stem ) + ".log";
		std::string const command = std::string( driver() ) + " " + stem + ".toml --mesh-ready --device " + device
		                            + " > " + log + " 2>&1";
		int const status = std::system( command.c_str() );
		output = slurp( log );
		std::remove( log.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	};
	std::string const phrase = "[adaptivity] beside a box is not run under --device";
	std::string output;
	BOOST_TEST( runWith( "driver-acceptance-adaptive-box", "debug", output ) == 1 );
	BOOST_TEST( output.find( phrase ) != std::string::npos,
	            "an adaptive rotating box under --device debug must be refused by name; it printed:\n" + output );
	std::string const unmadeMesh = "driver-acceptance-no-such.msh";
	runWith( "driver-acceptance-adaptive-box-plain", "debug", output );
	BOOST_TEST( output.find( phrase ) == std::string::npos,
	            "the refusal fired without [adaptivity], so it is broader than its reason" );
	BOOST_TEST( output.find( unmadeMesh ) != std::string::npos,
	            "without [adaptivity] the run must pass the refusal and stop at the unmade mesh; it printed:\n"
	                + output );
	runWith( "driver-acceptance-adaptive-box", "cpu", output );
	BOOST_TEST( output.find( phrase ) == std::string::npos,
	            "the refusal fired under --device cpu, where the host loop reads the label terms" );
	BOOST_TEST( output.find( unmadeMesh ) != std::string::npos,
	            "under --device cpu the run must pass the refusal and stop at the unmade mesh; it printed:\n"
	                + output );
	std::remove( "driver-acceptance-adaptive-box.toml" );
	std::remove( "driver-acceptance-adaptive-box-plain.toml" );
}

/*
 * [discretisation.cut] REACHES THE SOLVER. Off a box the driver does not
 * switch the cut rule on (EDGE-NEWTON-PLAN.md CE-5), so on this file the keys
 * move no answer; what shows
 * they are read is the PAIRING: an interface order meq::CutRule cannot build
 * (17, above its 16) is refused by the solver, exit 1, while the same file
 * with every key at a value the rule takes solves, exit 0. A driver that
 * dropped the table would solve both.
 */
BOOST_AUTO_TEST_CASE( theDriverHandsTheCutRulesParametersToTheSolver )
{
	std::string const shipped = shippedConfig( "examples/manufactured-driver.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string const base = replaceAll( shipped, "Prefix = \"manufactured-driver\"",
	                                     "Prefix = \"driver-acceptance-cut\"" );
	BOOST_TEST_REQUIRE( base != shipped, "the Prefix substitution matched nothing" );
	auto runWith = [ & ]( char const *table )
	{
		{
			std::ofstream file( "driver-acceptance-cut.toml" );
			file << base << "\n[discretisation.cut]\n" << table;
		}
		int const status = std::system( ( std::string( driver() ) + " driver-acceptance-cut.toml > /dev/null 2>&1" ).c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	};
	BOOST_TEST( runWith( "InterfaceOrder = 17\n" ) == 1,
	            "an interface order meq::CutRule cannot build must exit 1: accepted, the driver did not hand "
	            "[discretisation.cut] to the solver" );
	BOOST_TEST( runWith( "InterfaceOrder = 6\nVolumeDegree = 2\nMaximumDepth = 12\nInterfaceTolerance = 1e-10\n" ) == 0,
	            "[discretisation.cut] at values the rule takes must solve: the keys are not to move the answer "
	            "while the cut rule is off" );
	std::remove( "driver-acceptance-cut.toml" );
}

/*
 * --help and --version are the two things a user tries first, and a binary that
 * exits non-zero on --help is a binary that looks broken.
 */
BOOST_AUTO_TEST_CASE( theDriverHasAUsableCommandLine )
{
	BOOST_TEST( run( "--help" ) == 0 );
	BOOST_TEST( run( "--version" ) == 0 );

	// No arguments is a usage error, not success: a scan script that lost its
	// argument must not be told everything went fine.
	std::string const command = std::string( driver() ) + " > /dev/null 2>&1";
	int const status = std::system( command.c_str() );
	BOOST_TEST( WEXITSTATUS( status ) == 1,
	            "running with no arguments must exit 1" );
}


/*
 * THE FIRST FREE-BOUNDARY RUN FROM A CONFIGURATION FILE.
 *
 * Every other case in this file solves a FIXED boundary problem. Here Gamma
 * carries no prescribed datum at all: it is an artificial boundary in the
 * vacuum, and what closes the problem is meq::ExteriorDtN standing in for
 * everything outside it, with the Gegenbauer coefficients as unknowns of the
 * same bordered Newton psi_ax lives in.
 *
 * setExteriorCoupling() has been library capability since FB-5 and had NO ROUTE
 * FROM A TOML FILE -- neither it nor setBoundaryFluxPoint() appeared in
 * src/meq/Run.cpp or Config.cpp -- so a machine case was a library caller. This is
 * that gap closed, and the acceptance is the same one every other driver case
 * uses: the driver must reproduce the LIBRARY on the same configuration, not
 * merely converge.
 *
 * AND THE CONTROL IS WHAT MAKES IT MEAN ANYTHING. A coupling that silently did
 * nothing would still converge -- Gamma_h would carry a zero datum and the run
 * would report a plausible equilibrium -- which is precisely the failure
 * theDriverSolvesOnACurvedBoundary guards against for the transfer. So the same
 * problem is solved with the coupling REMOVED and the two are required to
 * differ materially.
 *
 * AND THE CONTROL IS ALSO THE FRAGILE ARM, WHICH IS NOT WHERE ANYONE LOOKS.
 * This case sat at a convergence knife edge and the natural reading was that
 * the free-boundary SOLVE was delicate. It is not. Swept over
 * ( n = 24, 32, 40 ) x ( degree 2, 3 ) x ( serial, batched ) trace assembly,
 * the coupled arm converges in 8 or 9 Newton steps in all twelve cells and
 * agrees between the two trace modes to every printed digit. The CONTROL is
 * what moves: at degree 2 its psi_ax reads 7.91e-02, 8.72e-02, -9.77e-02 at the
 * three meshes -- it changes SIGN, so it is picking a different branch each
 * time rather than converging -- and at ( 24, 2 ) it takes 39 steps under
 * serial trace assembly and DOES NOT CONVERGE under batched.
 *
 * That is the whole of the fragility, and it is not surprising once named: the
 * control is deliberately not an equilibrium. Removing the coupling leaves a
 * zero datum on an artificial boundary in the vacuum, a problem posed only to
 * be different from the real one.
 *
 * So the fixture moved to ( n = 32, degree 3 ), where the control is stable to
 * four figures across all three meshes and takes 9 steps under both trace
 * modes. The guess amplitude is NOT swept to achieve this: the example file
 * records that the bump amplitude CHOOSES WHICH of this problem's equilibria is
 * reported, so sweeping it compares the library at one branch against a driver
 * pinned to another. Measured -- at amplitude 0.06 the library converges to
 * psi_ax 9.43e-02 against the driver's 1.01e-01, 105% apart in L2. The
 * amplitude is part of the configuration and stays fixed at the file's 0.1.
 */
BOOST_AUTO_TEST_CASE( theDriverReachesTheExteriorCoupling )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/free-boundary-halfdisc.toml" ) ) == 0,
	                    "the driver did not exit 0 on the free-boundary example" );

	BOOST_TEST_REQUIRE( exists( "free-boundary-halfdisc.mesh" ) );
	BOOST_TEST_REQUIRE( exists( "free-boundary-halfdisc_psi.gf" ) );

	mfem::Mesh storedMesh( "free-boundary-halfdisc.mesh", 1, 1 );
	std::ifstream stream( "free-boundary-halfdisc_psi.gf" );
	BOOST_TEST_REQUIRE( stream.good() );
	mfem::GridFunction stored( &storedMesh, stream );

	// The same run, by hand. Numbers repeated from the example deliberately:
	// a test that read them from the file could not catch the file changing.
	double const maxRadius = 1.7;
	double const rhoGamma = 1.5;
	int const n = 32;
	int const degree = 3;
	double const h = maxRadius/static_cast<double>( n );

	mfem::Mesh background = mfem::Mesh::MakeCartesian2D(
		n, 2*n, mfem::Element::TRIANGLE, false, maxRadius, 2.0*maxRadius );
	background.Transform( []( mfem::Vector const &in, mfem::Vector &out )
	{
		out( 0 ) = in( 0 );
		out( 1 ) = in( 1 ) - 1.7;
	} );

	// THE SEMICIRCLE, WHICH IS NOT A meq::BoundaryShape AND CANNOT BE ONE: that
	// class refuses a surface reaching R <= 0, and this one's flat side IS the
	// axis. The exterior expansion is valid there and nowhere else.
	meq::LevelSet const gamma = meq::circleLevelSet( 0.0, 0.0, 1.5 );
	mfem::PositionFunction const &levelSet = gamma.value;

	mfem::Array<int> marker;
	BOOST_TEST_REQUIRE( mfem::MarkLevelSetSubdomain(
		background, levelSet, meq::markingOffset( 1.0, 2.3 ), marker, 1 ) > 0 );
	for ( int e = 0; e < background.GetNE(); ++e )
		background.SetAttribute( e, marker[ e ] ? 1 : 2 );
	background.SetAttributes();

	mfem::Array<int> domainAttribute( 1 );
	domainAttribute[ 0 ] = 1;
	mfem::SubMesh sub = mfem::SubMesh::CreateFromDomain( background, domainAttribute );

	BOOST_TEST_REQUIRE( sub.GetNE() == storedMesh.GetNE(),
	                    "the driver solved on " << storedMesh.GetNE()
	                    << " elements where the same semicircle gives "
	                    << sub.GetNE() );

	// TWO boundary attributes here and not one: the arc is GENERATED by SubMesh
	// and the flat side is INHERITED from the box's R = 0 edge. That is the
	// geometry buildSubdomain() had to be relaxed for, and asserting it is what
	// says the axis was not swallowed into Gamma_h.
	BOOST_TEST_REQUIRE( sub.bdr_attributes.Size() >= 2,
	                    "D_h has one boundary attribute, so the axis was "
	                    "absorbed into Gamma_h and would carry a transferred "
	                    "datum it must not have" );

	int const gammaH = sub.bdr_attributes.Max();
	mfem::VertexConePath path( sub, gammaH, levelSet, 6.0*h );
	path.SetLevelSetGradient( gamma.gradient );
	mfem::Array<int> gammaHMarker( gammaH );
	gammaHMarker = 0;
	gammaHMarker[ gammaH - 1 ] = 1;

	auto pPrime = std::make_shared<meq::SplineProfile const>(
		meq::SplineProfile::fromFile( sourcePath( "examples/fb-pprime.dat" ) ) );
	auto ggPrime = std::make_shared<meq::SplineProfile const>(
		meq::SplineProfile::fromFile( sourcePath( "examples/fb-ggprime.dat" ) ) );

	mfem::ConstantCoefficient zero( 0.0 );
	mfem::FunctionCoefficient bump( []( mfem::Vector const &x )
	{
		double const dr = ( x( 0 ) - 0.75 )/0.40;
		double const dz = ( x( 1 ) - 0.0 )/0.40;
		double const t = 1.0 - ( dr*dr + dz*dz );
		return t > 0.0 ? 0.1*t : 0.0;
	} );

	meq::ExteriorDtN const dtn( 0.0, rhoGamma, 16 );

	auto solveOnce = [ & ]( bool coupled )
	{
		struct Answer
		{
			mfem::Vector potential;
			std::vector<double> coefficients;
			double axis = 0.0;
			int iterations = 0;
		};

		meq::NormalisedMHDSource source( pPrime, ggPrime, 0.1, 1.0 );
		meq::GradShafranovSolver solver( sub, degree, 1.0 );
		// The example's [discretisation] TauFollowsReaction, before the source
		// as the driver sets it.
		solver.setTauFollowsReaction( 10.0 );
		solver.setInitialGuess( bump );
		solver.setSource( source, 0.1 );
		solver.setBoundaryData( zero );
		solver.setExtension( path, gammaHMarker );
		if ( coupled )
			solver.setExteriorCoupling( dtn );
		solver.setNewtonControl( 1.0e-8,
		                  1.0e-12, 150 );
		solver.solve();

		Answer out;
		out.potential = solver.potential();
		out.coefficients = solver.exteriorCoefficients();
		out.axis = solver.psiAxis();
		out.iterations = solver.newtonIterations();
		return out;
	};

	auto const coupled = solveOnce( true );
	auto const uncoupled = solveOnce( false );

	BOOST_TEST_REQUIRE( stored.Size() == coupled.potential.Size() );

	mfem::Vector difference( stored );
	difference -= coupled.potential;
	double const scale = std::max( 1.0e-300,
	                               static_cast<double>( coupled.potential.Norml2() ) );
	double const relative = difference.Norml2()/scale;

	mfem::Vector control( coupled.potential );
	control -= uncoupled.potential;
	double const controlRelative = control.Norml2()/scale;

	std::printf( "\n  FREE BOUNDARY THROUGH THE DRIVER ( %d elements, degree %d, "
	             "%d modes )\n", sub.GetNE(), degree, dtn.modeCount() );
	std::printf( "    driver against library      %.3e relative over %d dofs\n",
	             relative, stored.Size() );
	std::printf( "    psi_ax                      %.9e, %d Newton steps\n",
	             coupled.axis, coupled.iterations );
	std::printf( "    exterior coefficients      " );
	for ( std::size_t m = 0; m < coupled.coefficients.size(); ++m )
		std::printf( " a%d=%+.4e", static_cast<int>( m ) + 2,
		             coupled.coefficients[ m ] );
	std::printf( "\n    CONTROL, coupling removed   %.3e relative\n",
	             controlRelative );
	std::fflush( stdout );

	// THE DRIVER IS THE LIBRARY. Anything above round-off here is the driver
	// building a different problem from the one the file describes.
	BOOST_TEST( relative < std::max( 1.0e-12,
	                                 meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the driver and the library disagree by " << relative );

	// AND THE COUPLING DOES REAL WORK. Without this the case would pass with
	// setExteriorCoupling() never called: Gamma_h would carry a zero datum, the
	// run would converge, and the answer would be an equilibrium in a box rather
	// than one in a vacuum.
	BOOST_TEST( controlRelative > 1.0e-2,
	            "removing the exterior coupling moved psi by only "
	            << controlRelative << ", so the coupling is not doing anything" );

	// The coefficients are the exterior solution in full, so a run that
	// converged with all of them at zero has truncated the vacuum rather than
	// represented it.
	BOOST_TEST_REQUIRE( static_cast<int>( coupled.coefficients.size() )
	                    == dtn.modeCount() );
	double largest = 0.0;
	for ( double const a : coupled.coefficients )
		largest = std::max( largest, std::abs( a ) );
	BOOST_TEST( largest > 1.0e-3,
	            "every exterior coefficient came back at round-off ( largest "
	            << largest << " ), so the transmission condition is inert" );

	/*
	 * AND THE ONE PRECONDITION Config CANNOT CHECK IS CHECKED AT STARTUP.
	 * Whether the mesh reaches the axis is a question about [mesh], not about
	 * [boundary.exterior], so it is refused by the driver rather than at parse
	 * -- and it is refused BEFORE a mesh exists, so a run that cannot be
	 * honoured costs milliseconds.
	 *
	 * IT IS NOT A TOLERANCE. A domain stopping at R = 0.05 is not a slightly
	 * worse semicircle: the Gegenbauer modes do not span its exterior at all,
	 * and the run would converge at full order to a machine nobody described.
	 * tools/mesh/halfdisc.py asserts R == 0.0 without a tolerance for the same
	 * reason.
	 */
	{
		std::ofstream file( "driver-acceptance-axis.toml" );
		file << "[mesh]\nRMin = 0.05\nRMax = 1.7\nZMin = -1.7\nZMax = 1.7\n"
		     << "NR = 8\nNZ = 16\n\n[discretisation]\nPolynomialDegree = 1\n"
		     << "\n[source]\nType = \"mhd\"\nNormalised = true\nPsiAxis = 0.1\n"
		     << "Mu0 = 1.0\n"
		     << "PPrimeFile = \"" << sourcePath( "examples/fb-pprime.dat" ) << "\"\n"
		     << "GGPrimeFile = \"" << sourcePath( "examples/fb-ggprime.dat" ) << "\"\n"
		     << "\n[boundary.exterior]\nRadius = 1.0\nModes = 4\n"
		     << "\n[output]\nPrefix = \"driver-acceptance-axis\"\n";
	}
	BOOST_TEST( run( "driver-acceptance-axis.toml" ) == 1,
	            "[boundary.exterior] on a mesh with RMin != 0 must exit 1: the "
	            "exterior expansion is valid only on a semicircle centred on "
	            "the axis" );
	std::remove( "driver-acceptance-axis.toml" );
}


/*
 * THE ADAPTIVE LOOP OVER AN EXTERIOR COUPLING, WHICH HAD NO DRIVER TEST AND
 * WAS BROKEN THE WHOLE TIME IT DID NOT.
 *
 * theDriverReachesTheExteriorCoupling above is a single solve, so nothing
 * exercised the loop against a coupling -- and the loop was passing eta_5 the
 * WRONG DATUM. transferredDatum()'s default `g` is the zero function, right for
 * every fixed-boundary case and wrong the moment Gamma carries the Gegenbauer
 * trace instead of psi = 0.
 *
 * IT DID NOT MERELY BIAS eta, IT MADE IT DIVERGE. eta_5^2 carries an h_e^-1
 * weight, so an O(1) per-face mismatch contributes one copy of its square per
 * face and the term grows as sqrt( faces ): 2.864e-01, 4.262e-01, 6.151e-01,
 * 8.787e-01 over 71, 142, 282, 570 faces under near-uniform refinement, settling
 * on a ratio of 1.429 against sqrt( 2 ). eta ROSE, 3.100e-01 -> 5.519e-01, while
 * every cycle's Newton converged cleanly -- and the marking was driven by the
 * spurious term, spending the refinement budget crowding Gamma_h.
 *
 * SO THE ASSERTION IS MONOTONICITY, and it is a real one rather than a
 * formality: the defect this replaces produced a strictly INCREASING sequence.
 */
BOOST_AUTO_TEST_CASE( theDriverRefinesOverAnExteriorCoupling )
{
	{
		std::string text = shippedConfig( "examples/free-boundary-halfdisc.toml" );
		BOOST_TEST_REQUIRE( !text.empty() );

		std::string const marker = "[output]";
		std::size_t const at = text.find( marker );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.insert( at, "[adaptivity]\nEnabled = true\nMaxIterations = 4\n"
		                 "Theta = 0.6\n\n" );
		text += "\n";

		std::ofstream out( "driver-acceptance-fb-adaptive.toml" );
		out << text;
	}

	// The prefix comes from the example, so the loop writes over the same stem
	// the non-adaptive case uses. That is fine -- both are regenerated -- and it
	// is why this case reads eta from the REPORT rather than from a file.
	std::string const command = std::string( driver() )
		+ formats + " driver-acceptance-fb-adaptive.toml > driver-acceptance-fb-adaptive.log 2>&1";
	int const status = std::system( command.c_str() );
	BOOST_TEST_REQUIRE( ( WIFEXITED( status ) && WEXITSTATUS( status ) == 0 ),
	                    "the driver did not exit 0 on an adaptive free-boundary run" );

	// Parse the cycle table: "  cycle  elem  trace  marked  wide  eta  it".
	std::string const log = slurp( "driver-acceptance-fb-adaptive.log" );
	std::size_t at = log.find( "the adaptive loop" );
	BOOST_TEST_REQUIRE( at != std::string::npos,
	                    "the run did not report an adaptive loop at all" );

	std::vector<double> etas;
	std::istringstream stream( log.substr( at ) );
	std::string line;
	while ( std::getline( stream, line ) )
	{
		std::istringstream fields( line );
		int cycle = 0, elements = 0, trace = 0, marked = 0, wide = 0;
		double eta = 0.0;
		if ( fields >> cycle >> elements >> trace >> marked >> wide >> eta )
			etas.push_back( eta );
	}

	BOOST_TEST_REQUIRE( etas.size() >= 3,
	                    "only " << etas.size() << " cycles were parsed from the "
	                    "report, so the assertion below would be vacuous" );

	std::printf( "\n  ADAPTIVE OVER AN EXTERIOR COUPLING, eta by cycle:" );
	for ( double const eta : etas )
		std::printf( " %.4e", eta );
	std::printf( "\n" );
	std::fflush( stdout );

	/*
	 * **AN ESTIMATOR DIFFERENTIATES, SO ITS FLOOR RISES AS THE MESH FALLS, AND
	 * PAST THE CROSSING AN ADAPTIVE LOOP STOPS BEING A DESCENT.** M-220's
	 * fourth law, and this is the case that shows what it costs: eta reads
	 * 4.46e-03, 1.08e-02, 2.68e-02, 7.29e-02 over four cycles in single --
	 * monotone UPWARD, and by almost exactly the factor each refinement adds to
	 * eps/h. It is the estimator reporting what the arithmetic gives it, not
	 * the estimator failing, and the same loop in double comes down over the
	 * same cycles.
	 *
	 * So the MONOTONICITY is skipped BY FORMAT, and the notice says so --
	 * estimatorDescentIsMeasurable() carries the reasoning and the reason it
	 * cannot be a threshold, which is that the loop refines adaptively and no
	 * caller knows the h that sets the floor. What is not skipped is everything
	 * around it -- that the loop refined, that it refined ADAPTIVELY, and that
	 * the exterior coupling survived it. residualEstimatorFloor() is 512 eps/h
	 * and reads 1.9e-12 in double at this h, ten orders under the coarsest eta
	 * in that column, so the double build asserts the descent exactly as it did.
	 */
	bool const descentIsMeasurable = meq::tests::estimatorDescentIsMeasurable();
	if ( !descentIsMeasurable )
		BOOST_TEST_MESSAGE(
			"  *** SKIPPED the monotone descent of eta: this format is past the "
			"crossing where the estimator's own eps/h floor overtakes the "
			"truncation, so the column above rises by construction. The finest "
			"cycle reads " << etas.back() << " against a coarsest of "
			<< etas.front() << ". M-220, M-222" );

	for ( std::size_t c = 1; descentIsMeasurable && c < etas.size(); ++c )
		BOOST_TEST( etas[ c ] < etas[ c - 1 ],
		            "eta rose from " << etas[ c - 1 ] << " to " << etas[ c ]
		            << " at cycle " << c << ". The first suspect is the datum "
		            "eta_5 is compared against: on the coupled path Gamma carries "
		            "the Gegenbauer trace, not zero, and transferredDatum()'s "
		            "default g is the zero function" );

	std::remove( "driver-acceptance-fb-adaptive.toml" );
	std::remove( "driver-acceptance-fb-adaptive.log" );
}


/*
 * A LIMITED TOKAMAK, AND THE ONLY CASE IN THIS TREE CHECKED AGAINST A CODE THAT
 * IS NOT MEQ.
 *
 * Everything else in this file pins the DRIVER against the LIBRARY, for the
 * reason theDriverSolvesTheSolovievBenchmarkAndWritesIt records: the same
 * configuration must reach the same answer through a TOML file as through the
 * API, and the closed forms in tests/analytic/ are where the discretisation is
 * measured. This case does something neither of those can. It takes an
 * equilibrium computed by freegs4e -- free boundary by von Hagenow Green's
 * functions, fourth-order finite differences on a uniform (R, Z) grid, Picard
 * with adaptive blending, in Python -- and requires MEQ to reproduce it from
 * the same inputs. The two codes share the equation and essentially no code.
 *
 * WHY THAT IS WORTH MORE THAN A FINER MESH. Every other check MEQ makes shares
 * MEQ's conventions, and this file's own history records three occasions where
 * a convention was misread and the fixture checking it was misread the same way
 * -- the Solov'ev coefficients, tau in eq (8e), MixedSystemForm's -q. A
 * self-consistent tree cannot find that class of error at all.
 *
 * WHY THIS CASE AND NOT A DIVERTED ONE. meq::NormalisedSource::insidePlasma is
 * a POINTWISE test on the value, with no connectivity, so across an X-point it
 * switches the source on in the private flux region as well as in the plasma.
 * freegs4e's H_limited_circular has vertical-field coils only, so no X-point
 * exists in range and the boundary is the surface through the limiter contact.
 * It is the one configuration of the seven in that benchmark MEQ can represent.
 *
 * WHAT IS ACTUALLY BEING SOLVED, because "free boundary" understates it. Gamma
 * carries no prescribed datum: it is an artificial semicircle in the vacuum and
 * meq::ExteriorDtN stands in for everything outside it. psi_ax, psi_bnd, the
 * profile amplitude and TEN Gegenbauer coefficients are all unknowns of ONE
 * bordered Newton beside the field. The amplitude is set by the plasma current
 * asked for rather than given, the plasma support moves with the iterate, and
 * the mesh is a gmsh half-disc reaching R = 0 exactly with the four conductors
 * meshed to. Thirteen scalars and a field, in seven Newton steps.
 *
 * =====================================================================
 * WHAT THE REFERENCE IS, AND WHAT IT IS NOT
 * =====================================================================
 *
 * The numbers below are freegs4e's own, from its H_limited_circular case at
 * 129^2 -- tools/freegs4e-benchmark/fgsref.py writes it and that directory's
 * README.md is the recipe. They are REPEATED here rather than read, because the
 * .npz and .json carrying them are gitignored: they are regenerated by rerunning
 * freegs4e, which needs a Python environment this suite cannot assume.
 *
 * THE REFERENCE IS NOT CONVERGED AT 129^2, AND THAT IS WHY THE COMPARISON
 * PRESCRIBES A POINT. Over its own grid scan psi_ax reads 9.483141e-02,
 * 9.337971e-02, 9.308752e-02 at 129^2, 257^2 and 513^2, successive differences
 * falling by 4.98 -- so Richardson gives psi_ax ~ 9.3014e-02 and psi_bnd ~
 * 2.6158e-02, against which 129^2 is 2.0% and 6.3% out. The DIVERTED cases in
 * that benchmark are converged at 129^2 to six figures; a limited boundary is a
 * maximum over the limiter ring, a pointwise operation on a discrete set, and
 * converges more slowly in the grid than a saddle located by interpolation.
 *
 * The mechanism is that freegs4e's limiter is a RING OF GRID CELLS: it takes
 * psi_bndry to be the maximum over the innermost layer inside the wall, which on
 * this case is attained at ( 1.3375, -0.0125 ) -- one cell in R and one in Z
 * inside a wall circle of R0 = 1.00, a = 0.35. Interpolating the reference's own
 * saved psi there returns 2.781829e-02, its reported psi_bndry to every digit.
 * On the TRUE circle the maximum is 2.574498e-02 at ( 0.8157, 0.2976 ), on the
 * INBOARD side and 7.5% lower, so the reference's plasma does not touch its
 * limiter anywhere.
 *
 * So the comparison hands BOTH codes that same point -- MEQ's
 * [boundary.limiter] is at ( 1.3375, 0 ) -- rather than a limiter curve. That
 * takes the contact-finding out of the comparison and leaves a problem both
 * codes solve identically.
 *
 * SO THE COMPARISON IS AGAINST THE 129^2 RUN DELIBERATELY. Comparing against the
 * Richardson limit would be comparing against a number neither code computed.
 *
 * =====================================================================
 * WHAT LIMITS THE AGREEMENT, IN ORDER
 * =====================================================================
 *
 * MEQ reads psi_ax = 9.455354e-02 here, 2.9e-03 relative from the reference, and
 * on a mesh of 3802 elements with the same configuration it reads 9.484390e-02,
 * 1.3e-04. The shipped fixture is the COARSE mesh -- 1601 elements -- because it
 * lands on the same branch, agrees to a part in three hundred, and costs a third
 * of the time. What is left, largest first:
 *
 *   - MEQ's own mesh. 1601 elements over a half-disc of radius 2.6 is coarse,
 *     and MEQ's answer moves by 0.3% between its two meshes.
 *   - the reference's own 2.0% at 129^2, above.
 *   - the conductor model. freegs4e's coils are FILAMENTS and MEQ's are
 *     rectangles of half-width 0.05, differing by a quadrupole term of order
 *     ( w/d )^2 ~ 3e-3 at the corner of the reference's box, which is where the
 *     pointwise disagreement is worst.
 *   - the limiter dof. MEQ pins psi_bnd at the nearest POTENTIAL DOF to the
 *     requested point, which differs from it by O( h ) and moves psi_bnd by
 *     about 0.25 h. That is a first-order error in the boundary condition, not
 *     an O( h^{k+1} ) one.
 *
 * None of them is the solver, and the tolerances below are set from the coarse
 * mesh's measured 2.9e-03 with a factor of about three in hand. THEY ARE NOT
 * TIGHTENED UNTIL THEY PASS: a run agreeing to 1e-05 here would be agreeing
 * better than either code knows its own answer.
 *
 * AND THEY ARE PINNED TO THE SHIPPED MESH RATHER THAN TO THE RESOLUTION, WHICH
 * IS MEASURED. Two meshes regenerated by tools/mesh/halfdisc.py at the same
 * nominal sizes -- 1716 and 1807 triangles against the fixture's 1775 -- read
 * psi_ax = 9.337595e-02 and 9.317576e-02, i.e. 1.5e-02 and 1.7e-02 from the
 * reference, and both would fail the bound below. Both converge cleanly, both
 * satisfy every border at machine zero, and both are the same equilibrium: this
 * is MEQ's own mesh scatter at 1600 elements, and the shipped mesh's 0.29% is
 * fortune as much as resolution. So examples/limited-tokamak.msh IS the fixture.
 * If it is ever regenerated, that is a RE-MEASUREMENT -- run the 3802-element
 * mesh beside it, which reads 9.484390e-02, to separate scatter from a real
 * change, and move the bound to what the new fixture measures rather than
 * relaxing it to whatever passes.
 *
 * =====================================================================
 * THE FIELD IS NOT COMPARED HERE, AND THAT IS A LIMITATION
 * =====================================================================
 *
 * tools/freegs4e-benchmark/ compares psi node by node over the reference's box
 * and reads rel L2 = 7.1e-03 on this mesh ( 5.3e-03 on the finer one ). Doing
 * that needs the reference's grid, which is in the gitignored .npz, so this case
 * asserts the five SCALARS the two codes both publish and leaves the field to
 * the benchmark script. What it does assert about the field is the one thing it
 * can check without the reference at all -- see the psi_ax-against-its-own-peak
 * assertion below, which is a self-consistency check on MEQ's output rather than
 * a comparison.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesALimitedTokamak )
{
	// freegs4e's H_limited_circular at 129^2. See the header above for what
	// these are, and for why they are transcribed rather than read.
	double const referencePsiAxis = 9.483140879792246e-02;      // Wb/rad
	double const referencePsiBoundary = 2.78182873510414e-02;   // Wb/rad
	double const referenceCurrent = 3.0e5;                      // A, the target

	// The profile tables were built to freegs4e's own amplitude, so the scale
	// MEQ solves for is 1 BY CONSTRUCTION. It is the sharpest of the five:
	// nothing about the mesh or the limiter enters it, and it is the only number
	// here that a units or normalisation error moves by orders rather than by
	// percents. A table written as dp/dpsi where meq wants dp/dPsi comes back as
	// scale ~ span, i.e. 6.7e-02 rather than 1, and with [source] PlasmaCurrent
	// set there is no other symptom at all -- both profiles carry the same wrong
	// factor and the current border absorbs it.
	double const referenceScale = 1.0;

	BOOST_TEST_REQUIRE( run( sourcePath( "examples/limited-tokamak.toml" ) ) == 0,
	                    "the driver did not exit 0 on the limited tokamak" );

	std::string const header = ncdumpHeader( "limited-tokamak.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "limited-tokamak.nc is unreadable" );

	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const psiBoundary = headerAttribute( header, "psi_boundary" );
	double const current = headerAttribute( header, "plasma_current" );
	double const scale = headerAttribute( header, "profile_scale" );
	double const iterations = headerAttribute( header, "newton_iterations" );
	double const border = headerAttribute( header, "normalisation_residual" );
	double const modes = headerAttribute( header, "exterior_modes" );
	double const coils = headerAttribute( header, "coils" );

	// EVERY ONE OF THESE IS A PIECE OF DRIVER WIRING THAT DID NOT EXIST BEFORE
	// FB-6, so an absent attribute is a configuration that silently did not
	// reach the solver rather than a missing line in a header.
	BOOST_TEST_REQUIRE( std::isfinite( psiAxis ),
	                    "the run reported no psi_axis, so the bordered Newton "
	                    "did not reach the solve" );
	BOOST_TEST_REQUIRE( std::isfinite( psiBoundary ),
	                    "the run reported no psi_boundary, so "
	                    "[boundary.limiter] did not reach the solve" );
	BOOST_TEST_REQUIRE( modes == 10.0,
	                    "[boundary.exterior] Modes did not reach the solve: the "
	                    "run reports " << modes << " exterior modes" );
	BOOST_TEST_REQUIRE( coils == 4.0,
	                    "[[coils]] did not reach the solve: the run reports "
	                    << coils << " coils" );

	double const axisError = std::fabs( psiAxis - referencePsiAxis )
	                         /std::fabs( referencePsiAxis );
	double const boundaryError = std::fabs( psiBoundary - referencePsiBoundary )
	                             /std::fabs( referencePsiBoundary );
	double const scaleError = std::fabs( scale - referenceScale );
	double const currentError = std::fabs( current - referenceCurrent )
	                            /referenceCurrent;

	std::printf( "\n  A LIMITED TOKAMAK, MEQ AGAINST freegs4e\n"
	             "                          freegs4e              MEQ      apart\n"
	             "    psi_ax        %16.9e %16.9e  %9.1e\n"
	             "    psi_bnd       %16.9e %16.9e  %9.1e\n"
	             "    profile scale %16.9e %16.9e  %9.1e\n"
	             "    I_p           %16.9e %16.9e  %9.1e\n"
	             "    Newton steps %5d, psi_ax border %9.1e\n",
	             referencePsiAxis, psiAxis, axisError,
	             referencePsiBoundary, psiBoundary, boundaryError,
	             referenceScale, scale, scaleError,
	             referenceCurrent, current, currentError,
	             static_cast<int>( iterations ), border );
	std::fflush( stdout );

	BOOST_TEST( axisError < 1.0e-2,
	            "psi_ax is " << axisError << " from freegs4e's "
	            << referencePsiAxis << ". MEASURED 1.33e-04 on the shipped mesh "
	            "since LimiterConstraint::ExactPoint became the default on "
	            "2026-09-07; it read 2.9e-03 while psi_bnd was snapped to the "
	            "nearest dof. Uniform refinement of this fixture takes it to "
	            "7.9e-05 at order 2.93, so a percent is a hundred times the "
	            "expected gap. If examples/limited-tokamak.msh has NOT changed, "
	            "look at the profile tables and the limiter before the solver; "
	            "if it HAS, this bound is pinned to that fixture -- re-measure "
	            "rather than relax" );
	BOOST_TEST( boundaryError < 1.0e-2,
	            "psi_bnd is " << boundaryError << " from freegs4e's "
	            << referencePsiBoundary << ". MEASURED 1.66e-04. psi_bnd is now "
	            "psi_h AT ( 1.3375, 0 ) rather than at the nearest dof to it, "
	            "which is what took this term from 2.8e-03: snapping is O( h ) "
	            "at every degree, not O( h^{k+1} ), and it made the whole solve "
	            "bit-identical over a 0.025 m plateau in the requested point. "
	            "CLAUDE_FB.md, FB-6 is beaten" );

	// The amplitude is the number a conversion error moves by ORDERS, so it
	// gets a tolerance of its own reasoning: measured 1.24e-03 from 1, and a
	// span-factor slip reads 6.7e-02.
	BOOST_TEST( scaleError < 2.0e-2,
	            "the profile scale came back as " << scale << " where the tables "
	            "were built to make it 1. Measured 1.0012 on this mesh. A "
	            "scale that is not O( 1 ) is the ONLY tell that the tables hold "
	            "dp/dpsi where meq wants dp/dPsi -- with PlasmaCurrent set the "
	            "border absorbs the factor and the equilibrium is right anyway" );

	// I_p is the constraint rather than an outcome, so this checks that the
	// border closed and is not a comparison against freegs4e. Measured 3.3e-06.
	// I_p IS A CONSTRAINT AND IT CLOSES TO THE FORMAT. Measured 3.4e-04
	// relative in single against 3.3e-06 in double: the border row is a
	// differenced column and the current it drives is an integral over a
	// support that moves, so the two compound. A border that did NOT close
	// leaves O( 1 ). M-221.
	BOOST_TEST( currentError < std::max( 1.0e-4,
	                                     meq::tests::exactAgreementFloor( 1.0 ) ),
	            "the delivered plasma current is " << current << " A against the "
	            << referenceCurrent << " A [source] PlasmaCurrent asked for. "
	            "That is a constraint, so this is the border failing to close "
	            "rather than a disagreement with freegs4e" );

	// psi_ax's OWN border, a separate statement from the agreement: psi_ax =
	// max psi_h has to hold exactly whatever equilibrium was found.
	// psi_ax's own border closes to round-off on psi_ax -- -2.13e-07 in single
	// against 1e-16 in double, which is M-204's measurement on the production
	// cases. M-220, M-221.
	BOOST_TEST( std::fabs( border )
	            < meq::tests::scalarAgreementFloor( 1.0e-12, psiAxis ),
	            "psi_ax - max psi_h is " << border << ", so the normalisation "
	            "border did not close" );

	/*
	 * AND IT GETS THERE IN THE NUMBER OF STEPS IT TAKES, because the iteration
	 * count is the one symptom of two defects that move no answer. Measured 12
	 * in double at MKL_NUM_THREADS 1 and 4, and 9 in single. psi_bnd seeded at
	 * the limiter's starting flux -- the mirror's rule, widened past the box --
	 * takes this file to 129 steps at the same psi_ax to every printed digit,
	 * which is the drift a psi_bnd started near its answer gives (CLAUDE_FB.md,
	 * The diverted machine's support); a locator that warm
	 * starts from the wrong element took it to 32, MEASUREMENTS.md M-176. Both
	 * left every assertion above green.
	 */
	BOOST_TEST( iterations <= 20.0,
	            "the bordered Newton took " << iterations << " steps on the "
	            "limited tokamak, measured 12. If the log says 'psi_bnd starts at', "
	            "the mirror's psi_bnd seed has reached a tokamak: it is the box "
	            "path's rule and only the box's, makeSolver() in src/meq/Run.cpp. "
	            "Otherwise look at the warm start's point location" );

	/*
	 * AND THE REPORTED psi_ax HAS TO BE A VALUE A CONSUMER OF THE ANSWER CAN
	 * SEE. This is the assertion that is NOT a comparison with freegs4e, and it
	 * is here because psi_ax is the largest NODAL value of psi_h -- a definition
	 * chosen so the bordered Newton's row is exactly -e_j, and one that says
	 * nothing whatever about magnetic axes.
	 *
	 * A solve can satisfy every border at machine zero, deliver its current to
	 * seven figures, and report a psi_ax that is a single spiking dof on the
	 * plasma edge -- with the span inflated to match, Psi collapsed to a few per
	 * cent over the real plasma, and the profile amplitude raised by the same
	 * factor to hold int F/R. That was measured on an earlier state of this
	 * code, at psi_ax = 2.73e+00 against a field
	 * whose psi* peaked at 8.64e-02: THE THREE UNKNOWNS CONSPIRE, and nothing in
	 * the residual, the constraint residuals or the convergence history tells
	 * that run apart from this one.
	 *
	 * What DOES tell them apart is the field the run wrote. Measured here, the
	 * reported psi_ax and the peak of psi* on the output grid agree to 3.9e-04 at
	 * degree 3 and 3.4e-03 at degree 2 -- what separates them being the
	 * post-processing and the 129^2 sampling, not the equilibrium -- against a
	 * factor of THIRTY on the spike. So 5% is loose by two orders on one side and
	 * tight by nearly two on the other, which is what a discriminator should
	 * look like.
	 *
	 * THIS IS A TEST ASSERTION AND NOT THE LIBRARY GUARD. A guard belongs in
	 * meq, comparing psi_ax against meq::CriticalPointFinder's O-point, which
	 * IN-A built and no free-boundary path consults.
	 */
	double const peak = gridPeak( "limited-tokamak.nc", "psi" );
	BOOST_TEST_REQUIRE( std::isfinite( peak ), "could not read psi from the .nc" );
	double const spike = std::fabs( peak - psiAxis )/std::fabs( psiAxis );
	std::printf( "    reported psi_ax %.6e against the written field's peak "
	             "%.6e, %.1e apart\n", psiAxis, peak, spike );
	std::fflush( stdout );

	BOOST_TEST( spike < 5.0e-2,
	            "the run reports psi_ax = " << psiAxis << " and wrote a field "
	            "peaking at " << peak << ", " << spike << " apart. psi_ax is the "
	            "largest NODAL value of psi_h and nothing makes it an axis: a "
	            "single spiking dof satisfies the border exactly and inflates the "
	            "span and the scale with it. Read _psi.gf and find which element "
	            "carries the value" );

	// ER-1: WHAT EACH ELEMENT IS MADE OF. Four unwired coils, meshed to by
	// halfdisc.py, so each is in `default` and covers its rectangle.
	{
		std::vector<ExpectedCoil> coils;
		for ( char const *name : { "P1U", "P1L", "P2U", "P2L" } )
			coils.push_back( ExpectedCoil{ name, "default", 4.0*0.05*0.05 } );
		ElementTables const tables = checkElementTables( "limited-tokamak", coils );
		BOOST_TEST( tables.faults == 0.0 );
		BOOST_TEST( tables.plasmaArea > 0.0 );
	}

	/*
	 * =================================================================
	 * THE CONTROL: THE SAME EVERYTHING AT DEGREE 2
	 * =================================================================
	 *
	 * ONE KEY CHANGED. Same mesh, same guess, same coils, same profiles, same
	 * limiter, same ten modes.
	 *
	 * WHY A CONTROL IS NEEDED AT ALL. Every assertion above would pass if the
	 * answer were a property of the FIXTURE rather than of the solve -- if the
	 * guess were being handed back, say, or if the limiter and the current
	 * between them pinned psi_ax whatever the discretisation did. The degree is
	 * the cheapest variable that must move the answer, and must move it the
	 * right way:
	 *
	 *            psi_ax          from the reference   profile scale
	 *     k = 2  9.634577e-02    1.60e-02             1.0108
	 *     k = 3  9.455354e-02    2.93e-03             0.9945
	 *
	 * so p-refinement is worth 5.5x in psi_ax and 4.1x in psi_bnd here, and 5.2x
	 * in the field L2 the benchmark script measures ( 3.7e-02 against 7.1e-03 ).
	 * THAT IS WHY THE EXAMPLE SHIPS AT DEGREE 3, and this is what stops it being
	 * lowered to 2 to save two seconds.
	 *
	 * TWO THINGS ARE ASSERTED AND THEY GUARD OPPOSITE FAILURES. That degree 2
	 * still lands on the SAME BRANCH is the guard against the spike above coming
	 * back -- degree 2 on this mesh was measured converging in 17 steps to psi_ax = 2.73e+00, twenty-eight times the
	 * reference, which fails the first bound by two orders. That degree 3 is
	 * MATERIALLY better is the guard against the control going empty.
	 *
	 * MEASURED, AND WORTH SAYING PLAINLY: this fixture does NOT reproduce that
	 * degree-2 runaway on the code as it stands. The recorded configuration was
	 * rerun verbatim -- same TOML, same 128^2 guess, same mesh, same profile
	 * tables -- and converges in 8 steps to 9.676040e-02, on the physical branch.
	 * What this case does is fail if it returns.
	 */
	std::string const shipped = shippedConfig( "examples/limited-tokamak.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );

	// LINE-ANCHORED, because the file's own prose discusses degree 2 and degree
	// 3 several times before the key appears -- the same trap
	// theDriverAddsTheCoilsToF records for [[coils]].
	std::string degreeTwo = replaceAll( shipped, "\nPolynomialDegree = 3\n",
	                                    "\nPolynomialDegree = 2\n" );
	BOOST_TEST_REQUIRE( degreeTwo != shipped,
	                    "the PolynomialDegree substitution matched nothing, so "
	                    "the control below would rerun the shipped example" );
	degreeTwo = replaceAll( degreeTwo, "Prefix = \"limited-tokamak\"",
	                        "Prefix = \"driver-acceptance-limited-k2\"" );
	{
		std::ofstream file( "driver-acceptance-limited-k2.toml" );
		file << degreeTwo;
	}

	BOOST_TEST_REQUIRE( run( "driver-acceptance-limited-k2.toml" ) == 0,
	                    "the degree-2 control did not exit 0" );

	std::string const twoHeader = ncdumpHeader( "driver-acceptance-limited-k2.nc" );
	BOOST_TEST_REQUIRE( !twoHeader.empty() );
	double const twoAxis = headerAttribute( twoHeader, "psi_axis" );
	double const twoPeak = gridPeak( "driver-acceptance-limited-k2.nc", "psi" );
	BOOST_TEST_REQUIRE( std::isfinite( twoAxis ) );
	BOOST_TEST_REQUIRE( std::isfinite( twoPeak ) );

	double const twoError = std::fabs( twoAxis - referencePsiAxis )
	                        /std::fabs( referencePsiAxis );
	double const twoSpike = std::fabs( twoPeak - twoAxis )/std::fabs( twoAxis );

	std::printf( "    CONTROL, degree 2 on the same mesh and guess: psi_ax "
	             "%.6e, %.2e from the reference against degree 3's %.2e ( %.1fx )\n",
	             twoAxis, twoError, axisError,
	             twoError/std::max( 1.0e-300, axisError ) );
	std::fflush( stdout );

	BOOST_TEST( twoError < 1.0e-1,
	            "degree 2 reports psi_ax = " << twoAxis << ", " << twoError
	            << " from freegs4e's " << referencePsiAxis << ", so it is not on "
	            "the same branch as degree 3 at all. Measured 1.6e-02. "
	            "This configuration was measured "
	            "converging to 2.73e+00 with every border at machine zero and "
	            "the equilibrium nonsense, which is what this bound exists to "
	            "catch coming back" );
	BOOST_TEST( twoSpike < 5.0e-2,
	            "the degree-2 control reports psi_ax = " << twoAxis << " and "
	            "wrote a field peaking at " << twoPeak << ". Measured 3.4e-03" );

	BOOST_TEST( axisError*2.0 < twoError,
	            "degree 3 is " << axisError << " from the reference and degree 2 "
	            "is " << twoError << ", so p-refinement bought less than a factor "
	            "of two where it measures 5.5. Either the answer stopped "
	            "depending on the discretisation -- which would mean the fixture "
	            "and not the solve is deciding it, and would empty every "
	            "assertion above -- or degree 2 improved, in which case measure it "
	            "and raise the shipped example rather than relaxing this" );

	std::remove( "driver-acceptance-limited-k2.toml" );
}

/*
 * THE I_p PROFILE SCALE CROSSES EVERY HAND-OFF, AND THE TABLES' AMPLITUDE IS A
 * GAUGE THE PRESCRIBED CURRENT REMOVES. MEASUREMENTS.md M-312.
 *
 * With [source] PlasmaCurrent the profile tables give the current's shape and
 * the scale, a border unknown, gives its size, so tables twice as large are the
 * same problem at half the scale. Only a cold start may see the difference:
 * it starts the scale at one, which is the tables' own amplitude. Every later
 * start is handed a field solved at some scale -- the previous adaptive cycle's
 * answer, or the Picard pre-stage's state -- and must start the scale there,
 * or it is solving the tables' amplitude from a field that is not at it. A
 * fresh solver starts the scale at one and tells the shared source so, so the
 * hand-off goes to the solver: src/meq/Run.cpp's profileScaleSeed, through
 * GradShafranovSolver::setPlasmaCurrentScaleInitial().
 *
 * So each case runs a configuration twice, on the shipped tables and on the
 * same tables doubled, and asks the stage after the hand-off to take the same
 * Newton steps to the same psi_ax. Reset to one, the doubled limited tokamak
 * takes 10 steps in each adaptive cycle after the first against 8 (double),
 * and the doubled DIII-D's bordered solve after one Picard sweep crawls, fails
 * the retry rung too and exits 2 (both precisions).
 */
namespace
{
	/// The shipped profile table @a relative with its value and derivative
	/// columns multiplied by @a factor, written to @a out in the working
	/// directory. Comment and blank lines are kept as they are.
	void writeScaledTable( std::string const &relative, double factor,
	                       std::string const &out )
	{
		std::ifstream in( sourcePath( relative ) );
		BOOST_TEST_REQUIRE( in.good(), "cannot read " << relative );
		std::ofstream file( out );
		file << std::setprecision( 17 );
		std::string line;
		int rows = 0;
		while ( std::getline( in, line ) )
		{
			std::istringstream fields( line );
			double psi = 0.0, value = 0.0, derivative = 0.0;
			if ( line.empty() || line[ 0 ] == '#' || !( fields >> psi >> value >> derivative ) )
			{
				file << line << "\n";
				continue;
			}
			file << psi << " " << factor*value << " " << factor*derivative << "\n";
			++rows;
		}
		BOOST_TEST_REQUIRE( rows > 0, relative << " has no data rows" );
	}

	/// A driver command's whole log, standard error included: the ladder
	/// reports a retry there.
	std::string driverLog( std::string const &command, int &status )
	{
		std::string const scratch = "driver-acceptance-log.txt";
		int const raw = std::system( ( command + " > " + scratch + " 2>&1" ).c_str() );
		status = WIFEXITED( raw ) ? WEXITSTATUS( raw ) : -1;
		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );
		return text;
	}

	/// Column @a column of a table whose header line contains @a header and
	/// whose rows start with an index: the Newton steps are the adaptive
	/// loop's seventh and the support loop's second.
	std::vector<int> tableColumn( std::string const &log, std::string const &header,
	                              std::size_t column )
	{
		std::vector<int> counts;
		std::size_t const at = log.find( header );
		if ( at == std::string::npos )
			return counts;
		std::istringstream in( log.substr( log.find( '\n', at ) + 1 ) );
		std::string line;
		while ( std::getline( in, line ) )
		{
			std::istringstream fields( line );
			std::vector<std::string> words;
			for ( std::string word; fields >> word; )
				words.push_back( word );
			if ( words.size() <= column || words[ 0 ].find_first_not_of( "0123456789" )
			                               != std::string::npos )
				break;
			std::string const &its = words[ column ];
			if ( its.find_first_not_of( "0123456789" ) != std::string::npos )
				break;
			counts.push_back( std::stoi( its ) );
		}
		return counts;
	}

	/// The converged psi_ax as the summary prints it, or empty.
	std::string summaryPsiAxis( std::string const &log )
	{
		std::string const key = "     psi_ax = ";
		std::size_t const at = log.find( key );
		if ( at == std::string::npos )
			return std::string();
		std::size_t const from = at + key.size();
		return log.substr( from, log.find( ' ', from ) - from );
	}

	/// The Picard pre-stage's table rows, verbatim, or empty.
	std::string picardRows( std::string const &log )
	{
		std::size_t const at = log.find( "Picard sweep" );
		if ( at == std::string::npos )
			return std::string();
		std::size_t const end = log.find( "MEQ: the plasma support", at );
		std::istringstream in( log.substr( at, end == std::string::npos ? std::string::npos
		                                                                  : end - at ) );
		std::string rows, line;
		while ( std::getline( in, line ) )
			if ( line.size() > 6 && line.compare( 0, 5, "     " ) == 0
			     && std::isdigit( static_cast<unsigned char>( line[ 5 ] ) ) )
				rows += line + "\n";
		return rows;
	}
}

namespace
{
	/// limited-tokamak with three Doerfler cycles, the configuration both
	/// adaptive cases below run.
	std::string adaptiveLimitedTokamak()
	{
		return shippedConfig( "examples/limited-tokamak.toml" )
			+ "\n[adaptivity]\nEnabled = true\nMaxIterations = 3\nStrategy = \"doerfler\"\n"
			  "Theta = 0.6\nTargetError = 1.0e-12\n";
	}

	/// The adaptive cycle table's header: the Newton steps are its seventh
	/// column, and a fallback is marked after the count.
	std::string const adaptiveHeader = "cycle     elem    trace";

	/// One run of the driver: its exit status and everything it printed.
	struct DriverRun
	{
		int status = -1;
		std::string text;
	};

	/// That configuration's run on the shipped tables, made once for both cases.
	///
	/// **THE CACHE HOLDS THE OUTCOME AND DOES NOT ASSERT IT**, and each caller
	/// requires the status itself, as qDrivenExampleRan() does. A REQUIRE inside
	/// the static's initialiser throws out of it, and C++ runs an initialiser
	/// that threw again on the next call -- so a failing run was made once per
	/// case, and in single that is a second copy of the whole adaptive crawl.
	DriverRun const &shippedAdaptiveRun()
	{
		static DriverRun const outcome = []
		{
			std::string const name = "adaptive-limited-tokamak";
			std::ofstream( name + ".toml" )
				<< replaceAll( adaptiveLimitedTokamak(), "Prefix = \"limited-tokamak\"",
				               "Prefix = \"" + name + "\"" );
			DriverRun made;
			// Reproducible: theProfileScaleCrossesEachAdaptiveCycle compares
			// another run with this one to the printed digit.
			made.text = driverLog( std::string( driver() ) + " " + name + ".toml" + reproducibleFlag(),
			                       made.status );
			return made;
		}();
		return outcome;
	}

	/// The cycle table's rows, verbatim, one per cycle.
	std::vector<std::string> adaptiveRows( std::string const &log )
	{
		std::vector<std::string> rows;
		std::size_t const at = log.find( adaptiveHeader );
		if ( at == std::string::npos )
			return rows;
		std::istringstream in( log.substr( log.find( '\n', at ) + 1 ) );
		for ( std::string line; std::getline( in, line ) && !line.empty(); )
			rows.push_back( line );
		return rows;
	}
}

/*
 * A WARM ADAPTIVE CYCLE CONVERGES ON THE NEWTON RUNG, IN NO MORE STEPS THAN THE
 * COLD ONE, TO THE ANSWER. RED IN SINGLE: MEASUREMENTS.md M-312, TODO's "what
 * the round-off stop does not reach".
 *
 * Each cycle after the first starts from the previous cycle's answer
 * interpolated onto a mesh refined in a few places, which is a better start
 * than the cold one, so it may not need more steps than cycle 0 and may not
 * need the retry rung at all. Double takes 10, 7 and 7. In single, cycle 2's
 * bordered Newton stalls at 7.0e-2 of its first residual -- the stall limit
 * hands it to the retry rung after 8 steps under 1/64 of the Newton step --
 * and the retry rung's Picard stage runs its 200 iterations without reaching
 * its hand-off tolerance, so the driver exits 2 and this case fails at its
 * status REQUIRE before the step counts and psi_ax below are read; it does so
 * under every warm-start hand-off tried (MEASUREMENTS.md M-562). Those stand for a run that does finish:
 * single's own gap to double on this machine, non-adaptive, is 1.3e-04 (M-221's
 * table), and 2.5e-04 is the bound on a crawl's answer. What fixes it is a
 * stop that sees a floor above the round-off gate, or a cycle 1 that does not
 * stall there.
 */
BOOST_AUTO_TEST_CASE( aWarmAdaptiveCycleConvergesOnTheNewtonRung )
{
	DriverRun const &adaptive = shippedAdaptiveRun();
	BOOST_TEST_REQUIRE( adaptive.status == 0,
	                    "adaptive-limited-tokamak exited " << adaptive.status << ": an "
	                    "adaptive cycle's retry rung did not converge either "
	                    "(MEASUREMENTS.md M-312):\n" << adaptive.text );
	std::string const &log = adaptive.text;
	std::vector<std::string> const rows = adaptiveRows( log );
	std::vector<int> const steps = tableColumn( log, adaptiveHeader, 6 );
	BOOST_TEST_REQUIRE( rows.size() == 3u, log );
	BOOST_TEST_REQUIRE( steps.size() == 3u, log );
	for ( std::size_t c = 1; c < rows.size(); ++c )
	{
		BOOST_TEST( rows[ c ].find( "P->N" ) == std::string::npos,
		            "adaptive cycle " << c << " needed the retry rung: " << rows[ c ]
		            << ". Its bordered Newton stalled from the previous cycle's answer "
		            "(MEASUREMENTS.md M-312)" );
		BOOST_TEST( steps[ c ] <= steps[ 0 ],
		            "adaptive cycle " << c << " took " << steps[ c ] << " Newton steps "
		            "from a warm start against " << steps[ 0 ] << " from the cold one: a "
		            "crawl (MEASUREMENTS.md M-312)" );
	}
	// Double's answer, printed by this configuration at 867c640.
	double const reference = 9.483095e-02;
	std::string const printed = summaryPsiAxis( log );
	BOOST_TEST_REQUIRE( !printed.empty(), log );
	double const psiAxis = std::stod( printed );
	BOOST_TEST( std::abs( psiAxis - reference ) <= 2.5e-4*reference,
	            "psi_ax " << printed << " is " << std::abs( psiAxis - reference )/reference
	            << " from double's " << reference << ", against single's own 1.3e-04 on "
	            "this machine: the crawl's answer and not the format's (MEASUREMENTS.md "
	            "M-312)" );
}

BOOST_AUTO_TEST_CASE( theProfileScaleCrossesEachAdaptiveCycle )
{
	std::string const adaptive = adaptiveLimitedTokamak();

	writeScaledTable( "examples/limited-tokamak-pprime.dat", 2.0, "scale-gauge-pprime.dat" );
	writeScaledTable( "examples/limited-tokamak-ggprime.dat", 2.0, "scale-gauge-ggprime.dat" );

	auto solve = [ & ]( std::string const &name, bool doubled )
	{
		std::string text = replaceAll( adaptive, "Prefix = \"limited-tokamak\"",
		                               "Prefix = \"" + name + "\"" );
		if ( doubled )
		{
			std::string const before = text;
			text = replaceAll( text, sourcePath( "examples/limited-tokamak-pprime.dat" ),
			                   "scale-gauge-pprime.dat" );
			text = replaceAll( text, sourcePath( "examples/limited-tokamak-ggprime.dat" ),
			                   "scale-gauge-ggprime.dat" );
			BOOST_TEST_REQUIRE( text != before, "the table substitution matched nothing" );
		}
		std::ofstream( name + ".toml" ) << text;
		int status = -1;
		std::string const log = driverLog( std::string( driver() ) + " " + name + ".toml"
		                                   + reproducibleFlag(), status );
		BOOST_TEST_REQUIRE( status == 0, name << " exited " << status << ":\n" << log );
		return log;
	};
	std::string const &header = adaptiveHeader;
	DriverRun const &shipped = shippedAdaptiveRun();
	BOOST_TEST_REQUIRE( shipped.status == 0,
	                    "adaptive-limited-tokamak exited " << shipped.status << " on the "
	                    "shipped tables, so there is no hand-off to read. "
	                    "aWarmAdaptiveCycleConvergesOnTheNewtonRung names the defect "
	                    "(MEASUREMENTS.md M-312):\n" << shipped.text );
	std::string const &one = shipped.text;
	std::vector<int> const oneSteps = tableColumn( one, header, 6 );
	BOOST_TEST_REQUIRE( oneSteps.size() == 3u, one );

	/*
	 * THE PRECONDITION: on the shipped tables every cycle after the first
	 * converges on the Newton rung, so a step count is the hand-off's and not
	 * a fallback's. The table marks a fallback after the count. In SINGLE it
	 * does not hold, and that is a defect of its own and not this hand-off's:
	 * cycle 2's bordered Newton stalls and the retry rung fails (MEASUREMENTS.md
	 * M-312, M-562, TODO), which aWarmAdaptiveCycleConvergesOnTheNewtonRung
	 * asserts. So single says so and poses nothing here.
	 */
	bool const firstRung = [ & ]
	{
		std::size_t const at = one.find( header );
		std::istringstream in( one.substr( one.find( '\n', at ) + 1 ) );
		std::string line;
		for ( int c = 0; c < 3 && std::getline( in, line ); ++c )
			if ( c > 0 && line.find( "P->N" ) != std::string::npos )
				return false;
		return true;
	}();
	if ( std::is_same_v<mfem::real_t, float> && !firstRung )
	{
		std::printf( "    NOT POSED IN SINGLE: limited-tokamak's adaptive cycles after "
		             "the first need the retry rung on the shipped tables, so a step "
		             "count is not the hand-off's. MEASUREMENTS.md M-312.\n" );
		std::fflush( stdout );
		return;
	}
	BOOST_TEST_REQUIRE( firstRung,
	                    "on the shipped tables an adaptive cycle after the first needed "
	                    "the retry rung, so this case cannot read the hand-off:\n" << one );

	std::string const two = solve( "scale-gauge-adaptive-doubled", true );
	std::vector<int> const twoSteps = tableColumn( two, header, 6 );
	BOOST_TEST_REQUIRE( twoSteps.size() == 3u, two );
	for ( std::size_t c = 1; c < oneSteps.size(); ++c )
		BOOST_TEST( twoSteps[ c ] == oneSteps[ c ],
		            "adaptive cycle " << c << " took " << twoSteps[ c ] << " Newton steps on "
		            "tables twice the size against " << oneSteps[ c ] << " on the shipped "
		            "ones. The amplitude is a gauge PlasmaCurrent removes, so only cycle 0 "
		            "may see it: the hand-off started the profile scale at one rather than "
		            "at the previous cycle's answer (src/meq/Run.cpp, profileScaleSeed)" );
	BOOST_TEST( !summaryPsiAxis( one ).empty() );
	BOOST_TEST( summaryPsiAxis( two ) == summaryPsiAxis( one ) );
	BOOST_TEST( two.find( "P->N" ) == std::string::npos,
	            "on tables twice the size an adaptive cycle needed the retry rung:\n" << two );
}

BOOST_AUTO_TEST_CASE( theProfileScaleCrossesThePicardPreStage )
{
	std::string const shipped = shippedConfig( "examples/machine-f-diiid.toml" );
	std::string const picard = replaceAll( shipped, "\nPlasmaSupportSweeps = 4\n",
	                                       "\nPlasmaSupportSweeps = 4\nPicardSweeps = 1\n" );
	BOOST_TEST_REQUIRE( picard != shipped, "the PicardSweeps substitution matched nothing" );

	writeScaledTable( "examples/machine-f-diiid-pprime.dat", 2.0, "scale-gauge-diiid-pprime.dat" );
	writeScaledTable( "examples/machine-f-diiid-ggprime.dat", 2.0,
	                  "scale-gauge-diiid-ggprime.dat" );

	auto solve = [ & ]( std::string const &name, bool doubled )
	{
		std::string text = replaceAll( picard, "Prefix = \"machine-f-diiid\"",
		                               "Prefix = \"" + name + "\"" );
		if ( doubled )
		{
			std::string const before = text;
			text = replaceAll( text, sourcePath( "examples/machine-f-diiid-pprime.dat" ),
			                   "scale-gauge-diiid-pprime.dat" );
			text = replaceAll( text, sourcePath( "examples/machine-f-diiid-ggprime.dat" ),
			                   "scale-gauge-diiid-ggprime.dat" );
			BOOST_TEST_REQUIRE( text != before, "the table substitution matched nothing" );
		}
		std::ofstream( name + ".toml" ) << text;
		// The wrapper: the file carries [mesh.generate], and both runs share
		// the mesh it makes.
		int status = -1;
		std::string const log = driverLog( std::string( wrapper() ) + " " + name + ".toml"
		                                   + reproducibleFlag(), status );
		BOOST_TEST_REQUIRE( status == 0, name << " exited " << status << ":\n" << log );
		return log;
	};
	std::string const one = solve( "scale-gauge-picard", false );
	std::string const two = solve( "scale-gauge-picard-doubled", true );

	// THE PRECONDITION: the pre-stage itself sees no gauge. Its first estimate
	// rescales the tables to the target on the guess, so its sweep is the
	// shipped run's to the printed digit.
	BOOST_TEST_REQUIRE( !picardRows( one ).empty(), one );
	BOOST_TEST_REQUIRE( picardRows( two ) == picardRows( one ),
	                    "the pre-stage is not gauge invariant, so this case cannot "
	                    "separate the hand-off from it:\n" << picardRows( one ) << "against\n"
	                    << picardRows( two ) );

	std::string const message =
		"the bordered solve after the Picard pre-stage did not start at the "
		"pre-stage's profile scale (src/meq/Run.cpp, profileScaleSeed): on tables "
		"twice the size it started at one, twice the scale the field it was handed "
		"was solved at";
	BOOST_TEST( two.find( "Retrying" ) == std::string::npos, message << ":\n" << two );
	std::string const header = "sweep     its         psi_ax        psi_bnd        X-point";
	std::vector<int> const oneSweeps = tableColumn( one, header, 1 );
	BOOST_TEST_REQUIRE( !oneSweeps.empty(), one );
	BOOST_TEST( tableColumn( two, header, 1 ) == oneSweeps, message );
	BOOST_TEST( !summaryPsiAxis( one ).empty() );
	BOOST_TEST( summaryPsiAxis( two ) == summaryPsiAxis( one ) );
}

/*
 * XP-4: A DIVERTED MACHINE AGAINST freegs4e, DRIVEN FROM A FILE. M-87.
 *
 * WHAT IS NEW HERE AND NOT IN XPointBorder.cpp. That case establishes XP-3's
 * BORDER -- that the three rows close, that they close on the saddle of the
 * solved q_h, and that they reach XP-2's equilibrium to 1.9e-14 m -- in one
 * process, by assembling the machine through the API. None of that exercises a
 * single line of configuration or of src/meq/Run.cpp, and the free-boundary
 * campaign's own history is that EVERY defect found wiring FB-6 was driver
 * side: keys describing a box the run never built, a plasma support set on the
 * wrong handle, a limiter block that parsed and did not reach the solver. A
 * library test would have caught none of them.
 *
 * So this asserts the two things only a driver test can. That [boundary.xpoint]
 * and [solver] PlasmaSupportSweeps REACH THE SOLVE at all -- an attribute that
 * is absent is a configuration that silently did not arrive -- and that what
 * comes out the other end is freegs4e's diverted equilibrium.
 *
 *
 * AND THE COMPARISON IS SHARPER THAN THE LIMITED ONE, FOR A STRUCTURAL REASON.
 *
 * theDriverSolvesALimitedTokamak hands BOTH codes the same limiter point,
 * because freegs4e's own contact is a grid artefact that moves to the other
 * side of the machine between 129^2 and 513^2 -- so that case deliberately
 * takes the contact-finding out of the comparison. Here nothing is handed over:
 * the X-point is an unknown of MEQ's Newton and an output of freegs4e's
 * critical-point search, found independently by two codes that share no code,
 * and the agreement in its POSITION is a result rather than a precondition.
 *
 * WHAT IS NOT COMPARABLE, AND IT IS NAMED RATHER THAN TOLERATED. fgsref.py fits
 * a UnivariateSpline to its own analytic profile shape before solving and the
 * fit MOVES it -- 2.5e-05 of the amplitude in p' and 1.7e-02 in ff' -- while
 * this file's tables are the analytic shape, for the reasons
 * examples/diverted-tokamak.toml records. So the two codes are solving sources
 * that differ at the per-cent level in ff', and an agreement much tighter than
 * that would be evidence of a shared mistake rather than of two right answers.
 * The bounds below are set at 1e-2 for exactly that reason and the measured
 * numbers sit an order inside them.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesADivertedTokamak )
{
	/*
	 * freegs4e's A_testtokamak_classic at 129^2, from
	 * tools/freegs4e-benchmark/A_testtokamak_classic.json. TRANSCRIBED rather
	 * than read, for theDriverSolvesALimitedTokamak's reason: the .npz and the
	 * .json are gitignored and need freegs4e, scipy and a Picard solve to
	 * recreate, so a test that read them would skip wherever they are absent --
	 * which is every checkout but this one.
	 *
	 * THE ACTIVE NULL IS THE LOWER ONE. This machine is an up-down asymmetric
	 * DOUBLE null and the upper saddle sits at ( 1.109128, +0.796088 ) carrying
	 * psi = 2.891019e-02, which is 3.5e-03 further out -- so psi_bnd is the
	 * lower one's flux to every digit and the seed in the TOML is what selects
	 * it. A run that reported the upper null would agree with nothing below.
	 */
	double const referenceXPointR = 1.093144118182931;          // m
	double const referenceXPointZ = -0.6039650838688502;        // m
	double const referencePsiAxis = 8.271751444840184e-02;      // Wb/rad
	double const referencePsiBoundary = 3.240412550738516e-02;  // Wb/rad
	double const referenceCurrent = 2.0e5;                      // A, the target

	// The seed the file carries, repeated here rather than parsed: a driver that
	// read [boundary.xpoint] and then ignored it would agree with a test that
	// also read the file, and disagree with this one.
	double const seedR = 1.143144118182931;
	double const seedZ = -0.5539650838688502;

	BOOST_TEST_REQUIRE( run( sourcePath( "examples/diverted-tokamak-xpoint.toml" ) ) == 0,
	                    "the driver did not exit 0 on the diverted tokamak" );

	std::string const header = ncdumpHeader( "diverted-tokamak-xpoint.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "diverted-tokamak-xpoint.nc is unreadable" );

	double const xR = headerAttribute( header, "xpoint_r" );
	double const xZ = headerAttribute( header, "xpoint_z" );
	double const located = headerAttribute( header, "xpoint_located" );
	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const psiBoundary = headerAttribute( header, "psi_boundary" );
	double const current = headerAttribute( header, "plasma_current" );
	double const scale = headerAttribute( header, "profile_scale" );
	double const border = headerAttribute( header, "normalisation_residual" );
	double const axisFlux = headerAttribute( header, "axis_normalised_flux" );
	double const sweeps = headerAttribute( header, "plasma_support_sweeps" );
	double const settled = headerAttribute( header, "plasma_support_settled" );

	/*
	 * EVERY ONE OF THESE IS A PIECE OF WIRING THAT DID NOT EXIST BEFORE XP-4, so
	 * an absent attribute is a key that silently did not reach the solver rather
	 * than a missing line in a header. They are REQUIREs because every number
	 * below is meaningless without them: a run where [boundary.xpoint] never
	 * arrived would pin psi_bnd at zero and still converge, to an equilibrium
	 * the file did not describe.
	 */
	BOOST_TEST_REQUIRE( std::isfinite( xR ),
	                    "the run reported no xpoint_r, so [boundary.xpoint] did "
	                    "not reach the solve" );
	BOOST_TEST_REQUIRE( std::isfinite( xZ ),
	                    "the run reported no xpoint_z, so [boundary.xpoint] did "
	                    "not reach the solve" );
	BOOST_TEST_REQUIRE( std::isfinite( sweeps ),
	                    "the run reported no plasma_support_sweeps, so [solver] "
	                    "PlasmaSupportSweeps did not reach the solve" );
	BOOST_TEST_REQUIRE( located == 1.0,
	                    "the X-point left the mesh during the solve, so the "
	                    "reported position is the last one inside it rather "
	                    "than a converged null" );

	double const apart = std::hypot( xR - referenceXPointR,
	                                 xZ - referenceXPointZ );
	double const travelled = std::hypot( xR - seedR, xZ - seedZ );
	double const seedApart = std::hypot( seedR - referenceXPointR,
	                                     seedZ - referenceXPointZ );
	double const axisError = std::fabs( psiAxis - referencePsiAxis )
	                         /std::fabs( referencePsiAxis );
	double const boundaryError = std::fabs( psiBoundary - referencePsiBoundary )
	                             /std::fabs( referencePsiBoundary );
	double const currentError = std::fabs( current - referenceCurrent )
	                            /referenceCurrent;

	std::printf( "\n  A DIVERTED TOKAMAK, MEQ AGAINST freegs4e\n"
	             "                          freegs4e              MEQ      apart\n"
	             "    X-point R     %16.9e %16.9e\n"
	             "    X-point Z     %16.9e %16.9e  %9.1e m\n"
	             "    psi_ax        %16.9e %16.9e  %9.1e\n"
	             "    psi_bnd       %16.9e %16.9e  %9.1e\n"
	             "    I_p           %16.9e %16.9e  %9.1e\n"
	             "    profile scale %16s %16.9e\n"
	             "    the seed was %.3e m away and the border moved it %.3e m\n"
	             "    the support took %d sweep%s and %s, psi_ax border %9.1e\n",
	             referenceXPointR, xR,
	             referenceXPointZ, xZ, apart,
	             referencePsiAxis, psiAxis, axisError,
	             referencePsiBoundary, psiBoundary, boundaryError,
	             referenceCurrent, current, currentError,
	             "-", scale,
	             seedApart, travelled,
	             static_cast<int>( sweeps ), sweeps == 1.0 ? "" : "s",
	             settled == 1.0 ? "settled" : "DID NOT SETTLE", border );
	std::fflush( stdout );

	/*
	 * THE HEADLINE, AND IT IS THE ONE NUMBER NEITHER CODE WAS TOLD.
	 *
	 * MEQ finds the null as three rows of its Newton; freegs4e finds it by a
	 * critical-point search on a 129^2 finite-difference field. Nothing is
	 * handed over. 5 mm is a per cent of this machine's 0.467 m minor radius and
	 * a third of the reference's own cell diagonal, which is the floor a 129^2
	 * search sits on.
	 */
	BOOST_TEST( apart < 5.0e-3,
	            "MEQ puts the X-point at ( " << xR << ", " << xZ << " ) and "
	            "freegs4e at ( " << referenceXPointR << ", "
	            << referenceXPointZ << " ), " << apart << " m apart. MEASURED "
	            "4.4e-04 m. This is the number neither code was told, so a "
	            "disagreement here is the equilibrium and not the constraint. "
	            "If it has grown, check WHICH null was found before anything "
	            "else -- the upper saddle is at ( 1.109128, +0.796088 ) and a "
	            "run that converged to it would land about 1.4 m away" );

	/*
	 * AND THE CONTROL, WHICH IS WHAT SAYS THE BORDER DID ANY WORK.
	 *
	 * The seed is deliberately 7.1e-02 m from the answer -- about two thirds of
	 * an element, and roughly what a machine's drawings would get you to -- so a
	 * border that were inert, or a driver that echoed the configuration back
	 * into the .nc, would report the seed. Every assertion above would then be
	 * satisfied by the FILE rather than by the solve, since the seed is itself
	 * within 7.1e-02 m of the reference.
	 *
	 * Stated as "it ended up closer than it started" rather than as a distance,
	 * because that is the property that cannot be met by accident.
	 */
	BOOST_TEST( apart < 0.1*seedApart,
	            "the reported X-point is " << apart << " m from freegs4e's and "
	            "the SEED was " << seedApart << " m from it, so the border "
	            "improved on the file by less than a factor of ten. MEASURED a "
	            "factor of 161. A border that never moved the point would report "
	            "the seed and satisfy every other bound here" );
	BOOST_TEST( travelled > 1.0e-2,
	            "the X-point moved " << travelled << " m from its seed, where the "
	            "file puts the seed 7.1e-02 m from the answer. MEASURED 7.0e-02. "
	            "A point that has not moved is a border that is not solving for "
	            "it" );

	BOOST_TEST( axisError < 1.0e-2,
	            "psi_ax is " << axisError << " from freegs4e's "
	            << referencePsiAxis << ". MEASURED 7.0e-04. The profile tables "
	            "here are the ANALYTIC shape and the reference solved a spline "
	            "fit of it, 1.7e-02 of the amplitude away in ff', so a per cent "
	            "is the floor this comparison can mean -- see "
	            "examples/diverted-tokamak.toml's header. Look at the tables and "
	            "at which null was found before the solver" );
	BOOST_TEST( boundaryError < 1.0e-2,
	            "psi_bnd is " << boundaryError << " from freegs4e's "
	            << referencePsiBoundary << ". MEASURED 7.7e-04. On a diverted "
	            "plasma psi_bnd IS the active null's flux, so this and the "
	            "X-point position are two views of one disagreement rather than "
	            "two independent checks" );

	// The amplitude is the number a units or conversion error moves by ORDERS
	// rather than by percents, and the tables were built to freegs4e's own
	// amplitude so it is 1 by construction. Measured 9.986e-01.
	BOOST_TEST( std::fabs( scale - 1.0 ) < 2.0e-2,
	            "the profile scale came back as " << scale << " where the tables "
	            "were built to make it 1. A scale that is not O( 1 ) is the ONLY "
	            "tell that the tables hold dp/dpsi where meq wants dp/dPsi -- "
	            "with PlasmaCurrent set the border absorbs the factor and the "
	            "equilibrium comes out right anyway" );

	// I_p is the constraint rather than an outcome, so this is the border
	// closing and not a comparison with freegs4e.
	BOOST_TEST( currentError < 1.0e-4,
	            "the delivered plasma current is " << current << " A against the "
	            << referenceCurrent << " A [source] PlasmaCurrent asked for, "
	            "which is a constraint: this is the border failing to close" );
	BOOST_TEST( std::fabs( border )
	            < meq::tests::scalarAgreementFloor( 1.0e-9, psiAxis ),
	            "psi_ax - max psi_h is " << border << ", so the normalisation "
	            "border did not close" );

	/*
	 * THE SUPPORT'S OUTER LOOP HAS TO HAVE REACHED A FIXED POINT, and this is
	 * the assertion that is not about freegs4e at all.
	 *
	 * The equilibrium written is the solution of the problem the LAST sweep
	 * posed -- that support, that threshold -- and the driver deliberately does
	 * not thaw afterwards. So an UNSETTLED loop has written an answer whose own
	 * support disagrees with it, which is a different object from a converged
	 * equilibrium however small its residual is.
	 */
	BOOST_TEST( settled == 1.0,
	            "the plasma support did not settle in " << sweeps << " sweeps. "
	            "MEASURED 3 on this fixture. Either raise [solver] "
	            "PlasmaSupportSweeps, or look at whether it is ALTERNATING "
	            "between two supports rather than converging -- "
	            "a real possibility for a discrete outer state, and the cap is "
	            "what bounds it" );
	BOOST_TEST( sweeps > 1.0,
	            "the support loop ran " << sweeps << " sweep, so nothing was "
	            "re-decided and the key is doing the work of a plain solve. "
	            "MEASURED 3" );

	/*
	 * AND THE REPORTED psi_ax HAS TO BE THE FLUX AT A MAGNETIC AXIS, which is
	 * theDriverSolvesALimitedTokamak's own final check and is not a comparison
	 * with anything: psi_ax is the largest NODAL value of psi_h, a definition
	 * chosen so the border's row is exactly -e_j and one that says nothing
	 * whatever about magnetic axes. A single spiking dof satisfies it exactly.
	 */
	BOOST_TEST_REQUIRE( std::isfinite( axisFlux ),
	                    "the run located no magnetic axis at all" );
	BOOST_TEST( std::fabs( axisFlux - 1.0 ) < 1.0e-2,
	            "the normalised flux at the located O-point is " << axisFlux
	            << " where a magnetic axis reads 1 by definition, so psi_ax is "
	            "not the flux at one" );
}

/*
 * THE MESH THE CONFIGURATION MAKES -- one file, one command.
 *
 * A free-boundary machine is described in two places today and it used to be
 * three: [[coils]] says where the conductors are, [mesh] names a .msh, and the
 * command that made that .msh lived in a COMMENT saying the same rectangles
 * again in a different convention. examples/diverted-tokamak.toml's header
 * still carries that comment, and the four `--coil 0.95 -1.15 0.10 0.10`
 * rectangles in it agree with its four [[coils]] blocks because somebody kept
 * them in step by hand.
 *
 * [mesh.generate] closes that: the generator's rectangles are DERIVED from the
 * [[coils]] blocks, so there is one statement of where each conductor is.
 *
 * WHAT THIS TEST ASSERTS, IN ORDER, AND WHY EACH ONE IS NOT IMPLIED BY THE
 * NEXT:
 *
 *   1. `meq --mesh-command` prints a command derived from the FILE, with a
 *      --coil for each [[coils]] block, converted. A driver that emitted the
 *      generator's defaults would print something plausible and wrong.
 *   2. It prints NOTHING, and exits 0, on a file with no mesh to make -- which
 *      is what lets the wrapper tell "nothing to do" from "I could not read
 *      that", and is the whole of the wrapper's control flow.
 *   3. `meq` REFUSES such a configuration without --mesh-ready. Without this
 *      an edited geometry is answered from the previous geometry's mesh, at
 *      full order, with every printed number looking as it should.
 *   4. The wrapper makes the mesh, and a second run does NOT remake it -- the
 *      stamp, which is what makes this cheap enough to leave on.
 *   5. The solve on the generated mesh reaches the same equilibrium as the
 *      solve on the committed one. THIS is the assertion that the TOML block
 *      and the comment describe the same machine.
 *
 * IT NEEDS gmsh, on the same footing as every ncdump read in this file: the
 * meshing path cannot be tested without the mesher, and a test that skipped
 * when it was absent would report green on a machine that had never run it.
 */
BOOST_AUTO_TEST_CASE( theDriverMeshesTheMachineItSolves )
{
	// The configuration is read from the source tree; the mesh it generates is
	// an OUTPUT, so [mesh] File names it relative to the working directory.
	std::string const config = sourcePath( "examples/diverted-tokamak-generated.toml" );
	std::string const mesh = "diverted-tokamak-generated.msh";
	std::string const stamp = mesh + ".meq-mesh";

	// ---- 1. the command, derived from the file ------------------------
	int status = -1;
	std::string const command = captureStdout(
		std::string( driver() ) + " --mesh-command " + config, &status );

	BOOST_TEST_REQUIRE( status == 0,
	                    "meq --mesh-command exited " << status << " on "
	                    << config );
	std::printf( "\n  THE MESH %s DESCRIBES\n    %s\n",
	             config.c_str(), command.c_str() );
	std::fflush( stdout );

	BOOST_TEST( command.find( "halfdisc " ) == 0u,
	            "the command does not start with the generator's name: "
	            << command );
	BOOST_TEST( command.find( "--rho 2.6" ) != std::string::npos,
	            "[mesh.generate] Radius did not reach the command: " << command );
	BOOST_TEST( command.find( "-o " + mesh ) != std::string::npos,
	            "the generator was not pointed at [mesh] File: " << command );
	BOOST_TEST( command.find( "--check" ) != std::string::npos,
	            "Check defaults ON for a generated mesh -- nobody is looking at "
	            "the report -- and it is not in: " << command );

	/*
	 * THE FOUR CONDUCTORS, CONVERTED. [[coils]] carries a CENTRE and
	 * HALF-extents, because that is what meq::Coil takes; halfdisc.py takes a
	 * corner and two extents. A wrapper that passed the numbers through
	 * unconverted would put every coil in the wrong place by half its own size
	 * and the mesh would still generate, still check, and still solve.
	 *
	 * The spellings are the EXACT doubles: CentreZ - HalfHeight for P1L is
	 * -1.10 - 0.05 = -1.1500000000000001, not the -1.15 the hand-written
	 * comment in examples/diverted-tokamak.toml carries. That is the rectangle
	 * meq::Coil's own quadrature uses, to the ulp, which is a thing a copied
	 * command line cannot be.
	 */
	std::size_t coilCount = 0;
	for ( std::size_t at = command.find( "--coil " ); at != std::string::npos;
	      at = command.find( "--coil ", at + 1 ) )
		++coilCount;
	BOOST_TEST( coilCount == 4u,
	            "the command carries " << coilCount << " --coil rectangles and "
	            "the file has four [[coils]] blocks. The mesh is only aligned to "
	            "the conductors the solve integrates over if these agree, and "
	            "FB-2 measured what alignment is worth: 1.99 / 2.88 / 3.01 "
	            "against 1.33 / 1.27 / 1.09" );
	BOOST_TEST( command.find( "--coil 0.95 -1.1500000000000001 0.1 0.1" )
	            != std::string::npos,
	            "P1L's rectangle is not the conversion of its [[coils]] block. "
	            "CentreR 1.00 HalfWidth 0.05 CentreZ -1.10 HalfHeight 0.05 is "
	            "the corner ( 0.95, -1.15 ) and the extents ( 0.1, 0.1 ): "
	            << command );
	BOOST_TEST( command.find( "--coil 1.7 0.5499999999999999 0.1 0.1" )
	            != std::string::npos,
	            "P2U's rectangle is not the conversion of its [[coils]] block: "
	            << command );

	// The refined box is four BOUNDS in the file and a corner plus two extents
	// on the command line, which is the other conversion.
	BOOST_TEST( command.find( "--plasma 0.75 -0.8 1.2 1.8" ) != std::string::npos,
	            "PlasmaRMin 0.75 PlasmaRMax 1.95 PlasmaZMin -0.80 PlasmaZMax "
	            "1.00 is the corner ( 0.75, -0.8 ) and the extents ( 1.2, 1.8 ): "
	            << command );

	// ---- 2. nothing to make is not an error ---------------------------
	//
	// This is what the wrapper's control flow rests on: empty output and exit 0
	// means "this file names a mesh that already exists", and a non-zero exit
	// means the question was bad. Collapsing the two would make every
	// ordinary configuration look like a broken one.
	int borrowedStatus = -1;
	std::string const nothing = captureStdout(
		std::string( driver() ) + " --mesh-command "
		+ sourcePath( "examples/diverted-tokamak-xpoint.toml" ),
		&borrowedStatus );
	BOOST_TEST( borrowedStatus == 0,
	            "meq --mesh-command exited " << borrowedStatus << " on a file "
	            "with no [mesh.generate], where nothing to make is not an error" );
	BOOST_TEST( nothing.find_first_not_of( " \t\n" ) == std::string::npos,
	            "meq --mesh-command printed something for a file that names a "
	            "mesh somebody else made: \"" << nothing << "\"" );

	// ---- 3. the refusal -----------------------------------------------
	BOOST_TEST( run( config ) == 1,
	            "meq solved a configuration whose mesh is its own build product "
	            "without being told the mesh had been made. That is how an "
	            "edited geometry gets answered from the previous geometry's "
	            "mesh -- at full order, with every printed number looking "
	            "exactly as it should" );

	// ---- 4. the mesh, and the stamp -----------------------------------
	std::remove( mesh.c_str() );
	std::remove( stamp.c_str() );

	std::string const meshOnly = std::string( wrapper() ) + " --mesh-only " + config;
	BOOST_TEST_REQUIRE( std::system( ( meshOnly + " > /dev/null 2>&1" ).c_str() ) == 0,
	                    "the wrapper could not make the mesh. gmsh's python "
	                    "module is what this needs, and it is on the same "
	                    "footing as the ncdump every other case here reads "
	                    "through: the meshing path cannot be tested without "
	                    "the mesher" );
	BOOST_TEST_REQUIRE( exists( mesh ), mesh << " was not written" );
	BOOST_TEST_REQUIRE( exists( stamp ), stamp << " was not written" );

	BOOST_TEST( slurp( stamp ).find( "--rho 2.6" ) != std::string::npos,
	            "the stamp does not hold the command that made the mesh, so "
	            "nothing downstream can tell whether the geometry has changed "
	            "since" );

	/*
	 * AND A SECOND RUN MUST NOT REMAKE IT. The stamp holds the COMMAND rather
	 * than the configuration file's modification time, which is the behaviour
	 * wanted rather than a shortcut: editing a coil re-meshes and editing
	 * PolynomialDegree does not.
	 */
	long long const firstWrite = modifiedAt( mesh );
	BOOST_TEST_REQUIRE( std::system( ( meshOnly + " > /dev/null 2>&1" ).c_str() ) == 0 );
	BOOST_TEST( modifiedAt( mesh ) == firstWrite,
	            "the wrapper remade the mesh on a run where nothing had "
	            "changed. The stamp is what makes meshing-on-every-run cheap "
	            "enough to leave on" );

	BOOST_TEST_REQUIRE( std::system(
		( std::string( wrapper() ) + " --remesh --mesh-only " + config
		  + " > /dev/null 2>&1" ).c_str() ) == 0 );
	BOOST_TEST( modifiedAt( mesh ) != firstWrite,
	            "--remesh did not remake the mesh, so there is no way to force "
	            "one and the stamp is a one-way door" );

	// ---- 5. the same machine ------------------------------------------
	//
	// MEQ's OWN ANSWER ON THE COMMITTED MESH, from theDriverSolvesADivertedTokamak
	// above. Transcribed rather than read out of that test's .nc, which would
	// make this case depend on the order the two run in.
	double const committedXPointR = 1.093103369;        // m
	double const committedXPointZ = -0.603529197;       // m
	double const committedPsiAxis = 8.266003630e-02;    // Wb/rad
	double const committedPsiBoundary = 3.237931762e-02;

	BOOST_TEST_REQUIRE( std::system(
		( std::string( wrapper() ) + " " + config + formats + " > /dev/null 2>&1" ).c_str() ) == 0,
		"the wrapper did not solve the machine it had just meshed" );

	std::string const header = ncdumpHeader( "diverted-tokamak-generated.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "diverted-tokamak-generated.nc is unreadable" );

	double const xR = headerAttribute( header, "xpoint_r" );
	double const xZ = headerAttribute( header, "xpoint_z" );
	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const psiBoundary = headerAttribute( header, "psi_boundary" );
	double const settled = headerAttribute( header, "plasma_support_settled" );

	double const apart = std::hypot( xR - committedXPointR, xZ - committedXPointZ );
	double const axisError = std::fabs( psiAxis - committedPsiAxis )
	                         /std::fabs( committedPsiAxis );
	double const boundaryError = std::fabs( psiBoundary - committedPsiBoundary )
	                             /std::fabs( committedPsiBoundary );

	std::printf( "\n  THE GENERATED MESH AGAINST THE COMMITTED ONE\n"
	             "                       committed        generated      apart\n"
	             "    X-point R   %16.9e %16.9e\n"
	             "    X-point Z   %16.9e %16.9e  %9.1e m\n"
	             "    psi_ax      %16.9e %16.9e  %9.1e\n"
	             "    psi_bnd     %16.9e %16.9e  %9.1e\n",
	             committedXPointR, xR,
	             committedXPointZ, xZ, apart,
	             committedPsiAxis, psiAxis, axisError,
	             committedPsiBoundary, psiBoundary, boundaryError );
	std::fflush( stdout );

	/*
	 * THE BOUNDS ARE LOOSE ON PURPOSE AND THE REASON IS NOT SOLVER ERROR.
	 *
	 * These are two DIFFERENT meshes of one machine: the committed .msh was
	 * written by whatever gmsh was installed the day it was made and this one
	 * by whatever is installed now, so the element counts differ -- 2870
	 * against 2854 here -- and the discretisation error differs with them.
	 * What is being asserted is that the [mesh.generate] block and the comment
	 * in examples/diverted-tokamak.toml describe the SAME machine, not that
	 * gmsh is deterministic across versions.
	 *
	 * MEASURED: 1.6e-06 m in the X-point, 3.1e-06 in psi_ax, 2.6e-06 in
	 * psi_bnd -- three orders inside these bounds, which is what says the
	 * looseness is headroom rather than tolerance for a real disagreement. A
	 * wrong conversion in any --coil would move psi_ax by percents.
	 */
	BOOST_TEST( apart < 5.0e-3,
	            "the generated mesh puts the X-point " << apart << " m from "
	            "where the committed mesh does. MEASURED 1.6e-06. The mesh is "
	            "regenerated here, so a small difference is resolution; this "
	            "one is large enough to be a different machine -- check the "
	            "--coil conversion first" );
	BOOST_TEST( axisError < 1.0e-3,
	            "psi_ax is " << axisError << " from the committed mesh's "
	            << committedPsiAxis << ". MEASURED 3.1e-06" );
	BOOST_TEST( boundaryError < 1.0e-3,
	            "psi_bnd is " << boundaryError << " from the committed mesh's "
	            << committedPsiBoundary << ". MEASURED 2.6e-06" );
	BOOST_TEST( settled == 1.0,
	            "the plasma support did not settle on the generated mesh, where "
	            "it settles in 3 sweeps on the committed one" );
}

/// The ( Psi, theta ) flux-surface file, through the driver, on the CURVED
/// path: stage IN-6.
///
/// A DRIVER TEST AND NOT A LIBRARY ONE, for the reason this file exists at all:
/// every defect found building the free-boundary case was driver-side, in keys
/// describing a box the run never built, and a library test would have caught
/// none of them. The two things that can only go wrong here are the ORDER --
/// the extraction has to happen before the VTK step bends the boundary onto
/// Gamma, because that changes the map the tracer reads geometry through -- and
/// the BAND, which needs the transfer paths the driver holds and a library
/// caller supplies for itself.
BOOST_AUTO_TEST_CASE( theDriverWritesTheFluxSurfaceGrid )
{
	{
		std::ofstream file( "driver-acceptance-surfaces.toml" );
		file << "[mesh]\n"
		        "RMin = 0.7\nRMax = 2.3\nZMin = -1.9\nZMax = 1.9\n"
		        "NR = 8\nNZ = 10\nRefinementLevels = 2\n"
		        "\n[discretisation]\nPolynomialDegree = 2\nTau = 1.0\n"
		        "\n[source]\nType = \"soloviev\"\nA = -0.52\n"
		        "\n[boundary]\nType = \"zero\"\n"
		        "\n[boundary.shape]\n"
		        "Type = \"miller\"\nR0 = 1.5\nZ0 = 0.0\nMinorRadius = 0.5\n"
		        "Elongation = 1.6\nTriangularity = 0.35\nSquareness = 0.0\n"
		        "\n[output]\nDirectory = \".\"\nPrefix = \"driver-surfaces\"\n"
		        "GridNR = 33\nGridNZ = 33\n"
		        "FluxSurfaces = true\nFluxSurfaceCount = 16\n"
		        "FluxAngleCount = 64\n";
	}

	BOOST_TEST_REQUIRE( run( "driver-acceptance-surfaces.toml" ) == 0,
	                    "the driver did not exit 0 with [output] FluxSurfaces" );
	BOOST_TEST_REQUIRE( exists( "driver-surfaces_surfaces.nc" ),
	                    "no flux-surface file was written" );

	std::string const header = ncdumpHeader( "driver-surfaces_surfaces.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "ncdump could not read the file" );

	for ( char const *needle :
	      { "flux = 16", "theta = 64", "double R(flux, theta)",
	        "byte extrapolated(flux, theta)", "double V_prime(flux)",
	        ":flux_label", ":band_extension = \"transfer lift\"" } )
		BOOST_TEST( header.find( needle ) != std::string::npos,
		            "the driver's flux-surface file does not declare '"
		            << needle << "'" );

	/*
	 * AND `safety_factor` IS ABSENT, WHICH IS A CONTRACT AND NOT AN OMISSION.
	 *
	 * `V' g < R^-2 >/4 pi^2` needs `g = R B_phi`, and a meq::Source carries
	 * g g' and not g -- recovering g from a PRESCRIBED field needs a constant
	 * of integration no [ source ] key supplies. A column of zeroes, which is
	 * what a "sensible default" gives, is indistinguishable from a machine
	 * with no toroidal field, so the file says which by not having the
	 * variable. This is the negative half of
	 * theQDrivenRunReportsTheSafetyFactorItReached, and it exists because the
	 * wiring that made that case pass could just as easily have installed a
	 * g( psi ) here that means nothing.
	 */
	BOOST_TEST( header.find( "double safety_factor(flux)" ) == std::string::npos,
		"a Soloviev run declares a safety_factor column. There is no g to "
		"build it from on this route, so whatever is in it is not a safety "
		"factor -- and absent rather than zero is how this file says so" );
	BOOST_TEST( header.find( ":toroidal_field_driven" ) == std::string::npos,
		"a run that PRESCRIBES its source claims to have solved for the "
		"toroidal field" );

	// The band mask has to be non-trivial on this path, or the case is testing
	// the fitted one under a curved name. Omega_h is inscribed in Gamma, so the
	// outer surfaces are partly outside the mesh and the extension answers for
	// them; a zero here would mean the driver never configured the band and the
	// tracer was quietly refusing those nodes instead.
	std::size_t const at = header.find( ":extrapolated_nodes = " );
	BOOST_TEST_REQUIRE( at != std::string::npos );
	int const banded = std::atoi( header.c_str() + at
	                              + std::string( ":extrapolated_nodes = " ).size() );
	std::printf( "\n  the driver's flux-surface grid\n"
	             "    16 surfaces x 64 nodes, %d of 1024 are band data\n",
	             banded );
	BOOST_TEST( banded > 0,
	            "no node of the family is band data on a CURVED boundary, so "
	            "the driver did not give the tracer its transfer paths" );
	BOOST_TEST( banded < 16*64,
	            "every node is band data, which would mean the family is "
	            "entirely outside the mesh" );

	// AND PUSHING THE CUT OUT DOES NOT FAIL -- IT JUST STOPS BEING SOLVED DATA,
	// WHICH IS THE WHOLE REASON THE CUT IS A DECISION.
	//
	// The obvious sub-case here would be "an impossible cut is a warning and not
	// an exit". It was written, and it was VACUOUS: at Psi_N = 0.999999 the
	// trace still closes, the fit still converges and the file is still written,
	// because the band extension answers for the nodes outside Omega_h as
	// confidently as an element does. Nothing gives out, which is exactly what
	// tests/convergence/FluxGridConvergence.cpp measures at seven levels on two
	// meshes -- so the cut cannot be discovered from a failure and the per-node
	// mask is the only signal there is. Asserting the mask saturates is the
	// honest version of the sub-case.
	std::remove( "driver-surfaces_surfaces.nc" );
	{
		std::ofstream file( "driver-acceptance-surfaces.toml", std::ios::app );
		file << "FluxOuterCut = 0.999\n";
	}
	BOOST_TEST_REQUIRE( run( "driver-acceptance-surfaces.toml" ) == 0 );
	BOOST_TEST_REQUIRE( exists( "driver-surfaces_surfaces.nc" ) );

	std::string const pushed = ncdumpHeader( "driver-surfaces_surfaces.nc" );
	std::size_t const pushedAt = pushed.find( ":extrapolated_nodes = " );
	BOOST_TEST_REQUIRE( pushedAt != std::string::npos );
	int const pushedBand = std::atoi(
		pushed.c_str() + pushedAt
		+ std::string( ":extrapolated_nodes = " ).size() );

	std::printf( "    outer cut 0.95 -> %d band nodes, 0.999 -> %d\n",
	             banded, pushedBand );

	// STRICTLY MORE, AND NOT A FACTOR. This mesh is refined enough that the band
	// is thin -- 95 of 1024 nodes at the shipped cut and 128 at 0.999, measured
	// -- so a factor written down from intuition fails here and says nothing
	// when it does. What is entailed is the direction.
	BOOST_TEST( pushedBand > banded,
	            "pushing the outer cut from 0.95 to 0.999 did not move the band "
	            "share, so either the mask is not per node or the cut is not "
	            "reaching Gamma" );

	std::remove( "driver-acceptance-surfaces.toml" );
	std::remove( "driver-surfaces_surfaces.nc" );
}

/*
 * THE LIMITER AS A CURVE, THROUGH THE DRIVER: [boundary.limiter]
 * SurfaceAttribute, on a mesh fitted to the limiter.
 *
 * A DRIVER TEST AND NOT A LIBRARY ONE, FOR A REASON THIS FILE HAS PAID FOR
 * BEFORE. `tests/convergence/LimiterCurve.cpp` covers the constraint on a plain
 * mesh whose regions it paints itself, and it could not see the defect this
 * case exists to keep fixed: buildSubdomain() selected Omega_h by overwriting
 * every element attribute, so a `.msh`'s own regions were gone before SubMesh
 * copied them and SurfaceAttribute refused a mesh that plainly carried
 * attribute 20. Between a file mesh and the solver stands a cut, and only a
 * driver test has one.
 *
 * THE CONTACT IS AN OUTPUT, SO THE ASSERTIONS ARE ABOUT WHERE IT LANDED. The
 * limiter is the polygon inscribed in the circle by the 19 faces the mesh gives
 * it, so a contact ON it lies between the polygon's inradius and the circle --
 * a band 4.8e-03 wide, which a dof, an element centre or the circle's own
 * outboard point would all miss.
 */
BOOST_AUTO_TEST_CASE( theDriverFindsTheLimiterContact )
{
	// examples/limiter-halfdisc.msh: halfdisc.py --limiter 1.00 0.0 0.35 at
	// --size 0.12, which gives the limiter 19 faces.
	double const centreR = 1.00;
	double const centreZ = 0.00;
	double const wall = 0.35;
	int const segments = 19;
	double const inradius = wall*std::cos( M_PI/segments );

	BOOST_TEST_REQUIRE( run( sourcePath( "examples/limiter-halfdisc.toml" ) ) == 0,
	                    "the driver did not exit 0 on the meshed limiter" );

	std::string const header = ncdumpHeader( "limiter-halfdisc.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "limiter-halfdisc.nc is unreadable" );

	double const located = headerAttribute( header, "limiter_contact_located" );
	double const contactR = headerAttribute( header, "limiter_r" );
	double const contactZ = headerAttribute( header, "limiter_z" );
	double const psiBoundary = headerAttribute( header, "psi_boundary" );
	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const distance = std::hypot( contactR - centreR, contactZ - centreZ );

	std::printf( "\n  THE LIMITER AS A CURVE, THROUGH THE DRIVER\n" );
	std::printf( "    contact ( %.6f, %.6f ), %.6f from the limiter centre\n",
	             contactR, contactZ, distance );
	std::printf( "    the polygon lies between %.6f and %.6f\n", inradius, wall );
	std::printf( "    psi_ax %.6e, psi_bnd %.6e\n", psiAxis, psiBoundary );

	BOOST_TEST( located == 1.0,
		"the run did not report a located contact, so [boundary.limiter] "
		"SurfaceAttribute did not reach the solve. The first thing to suspect is "
		"the mesh's regions being destroyed between the file and the solver: see "
		"buildSubdomain()." );

	// ON THE POLYGON. The band is 4.8e-03 wide, so this is a real statement
	// about where the search looked and not a bounding box.
	BOOST_TEST( distance >= inradius - 1.0e-9,
		"the contact is " << distance << " from the limiter centre, inside the "
		"polygon's own inradius of " << inradius << " -- so it is not on the "
		"limiter at all" );
	BOOST_TEST( distance <= wall + 1.0e-9,
		"the contact is " << distance << " from the limiter centre, outside the "
		"circle of " << wall << " the polygon is inscribed in" );

	// AND psi_ax AGREES WITH THE FIELD THE RUN WROTE, which is the one health
	// check here that is not phrased in terms of the plasma and so cannot be
	// satisfied by an artefact -- see theDriverSolvesALimitedTokamak.
	double const peak = gridPeak( "limiter-halfdisc.nc", "psi" );
	BOOST_TEST_REQUIRE( std::isfinite( peak ), "could not read psi from the .nc" );
	BOOST_TEST( std::abs( psiAxis/peak - 1.0 ) < 0.02,
		"psi_ax is " << psiAxis << " against a written peak of " << peak
		<< ", a ratio of " << psiAxis/peak << ". A reported axis well above the "
		"field's own maximum is the spike branch." );

	/*
	 * THE CONTROL, AND IT IS A FIXED-POINT STATEMENT. Prescribing the contact
	 * the search FOUND must reproduce the same solve: psi_bnd = max psi_h over
	 * the polygon is attained THERE, so LimiterConstraint::ExactPoint at that
	 * point is the same constraint. A search returning a point that is merely
	 * on the polygon -- an endpoint, a quadrature node, the nearest vertex --
	 * would land here and NOT be a fixed point.
	 *
	 * The second run is what makes this a control rather than a restatement:
	 * without it every assertion above is satisfied by a search that returns
	 * any point of the curve at all.
	 */
	{
		std::string const config = "driver-acceptance-limiter-point.toml";
		std::string text = shippedConfig( "examples/limiter-halfdisc.toml" );
		std::string const from = "SurfaceAttribute = 20";
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos,
			"examples/limiter-halfdisc.toml no longer names SurfaceAttribute" );

		std::ostringstream point;
		point << "R = " << std::setprecision( 17 ) << contactR
		      << "\nZ = " << std::setprecision( 17 ) << contactZ;
		text.replace( at, from.size(), point.str() );

		std::size_t const prefix = text.find( "Prefix = \"limiter-halfdisc\"" );
		BOOST_TEST_REQUIRE( prefix != std::string::npos, "no output prefix" );
		text.replace( prefix, std::string( "Prefix = \"limiter-halfdisc\"" ).size(),
		              "Prefix = \"limiter-halfdisc-point\"" );

		std::ofstream out( config );
		out << text;
		out.close();

		BOOST_TEST_REQUIRE( run( config ) == 0,
		                    "the prescribed-point control did not exit 0" );
		std::string const control = ncdumpHeader( "limiter-halfdisc-point.nc" );
		BOOST_TEST_REQUIRE( !control.empty(), "the control .nc is unreadable" );

		double const controlBoundary = headerAttribute( control, "psi_boundary" );
		double const controlAxis = headerAttribute( control, "psi_axis" );
		double const located2 = headerAttribute( control, "limiter_contact_located" );

		std::printf( "    prescribed AT the found contact: psi_ax %.6e, "
		             "psi_bnd %.6e\n", controlAxis, controlBoundary );
		std::printf( "    apart: psi_ax %.3e, psi_bnd %.3e\n",
		             std::abs( controlAxis - psiAxis )/std::abs( psiAxis ),
		             std::abs( controlBoundary - psiBoundary )
		                 /std::abs( psiBoundary ) );

		BOOST_TEST( located2 == 0.0,
			"the control reported a LOCATED contact, so it did not take the "
			"prescribed-point path and is not a control at all" );
		// TWO RUNS OF THE SAME CONSTRAINT, so they agree to round-off on the
		// quantity: 6.3e-06 relative in single against 1e-15 in double. A
		// search returning a point that is on the curve but is NOT the
		// maximum moves psi_bnd by O( the span ). M-221.
		BOOST_TEST( std::abs( controlBoundary - psiBoundary )
		            < std::max( 1.0e-8*std::abs( psiBoundary ),
		                        meq::tests::exactAgreementFloor( psiBoundary ) ),
			"prescribing the contact the search found gives psi_bnd "
			<< controlBoundary << " against the found " << psiBoundary
			<< ". The maximum over the polygon is attained AT that point, so the "
			"two are the same constraint and must agree; a gap means the search "
			"returned a point that is on the curve but is not the maximum." );
		BOOST_TEST( std::abs( controlAxis - psiAxis )
		            < std::max( 1.0e-8*std::abs( psiAxis ),
		                        meq::tests::exactAgreementFloor( psiAxis ) ),
			"the same two runs disagree on psi_ax: " << controlAxis
			<< " against " << psiAxis );
	}
}

/*
 * DRIVING THE EQUILIBRIUM BY q( Psi ) -- ROADMAP.md item 10, through a file.
 *
 * Every other example in examples/ PRESCRIBES the toroidal field and reports
 * the safety factor. This one inverts the direction: [ source ] SafetyFactorFile
 * gives a target q, gg' becomes an OUTPUT, and a Gauss-Newton on g^2's values
 * at knots that follow the mesh wraps the whole solve -- one equilibrium per
 * evaluation, the Jacobian from the linearised solve's exact tangent.
 *
 * WHAT MAKES THIS AN ACCEPTANCE AND NOT A SMOKE TEST IS THAT THE ANSWER IS
 * KNOWN INDEPENDENTLY OF THE LOOP. examples/q-driven-q.dat is not an invented
 * profile: it is the q of an equilibrium built from the CLOSED FORM
 * g( Psi ) = 2.20 + 0.55 Psi on that box and that mesh, measured through
 * q = V' g < R^-2 >/4 pi^2 at the run's own knots. So g^2 is exactly quadratic,
 * which the knots' cubic reproduces, and the loop has to come back with it. A
 * target invented rather than measured would only have shown that the loop
 * reaches SOME fixed point: an outer loop here once converged, correctly, to a
 * fixed point that was not the answer.
 *
 * THE MESH IS THE SAME ONE THE TARGET WAS MEASURED ON, deliberately. The
 * discretisation error is then common to the measurement and to the loop that
 * inverts it, so what is read here is the LOOP's accuracy rather than the
 * mesh's -- which is the quantity this case is about. FluxGridConvergence is
 * where the extraction is measured against a closed form.
 */
namespace
{
	/*
 * A q-DRIVEN RUN ON THE FOLLOWING tau. examples/q-driven.toml with its Tau
 * key removed takes the host's default, theta = 10, and converges. The
 * example's reaction is weak, so the margin is also forced to theta = 100,
 * where it moves the delivered toroidal flux in its eighth digit. Its
 * tangents' psi* and q* carry tau's derivative (MEASUREMENTS.md M-575), and
 * that run converges as the fixed tau's does: exit 0, the outer loop
 * converged, in at most one Gauss-Newton iteration more.
 */
BOOST_AUTO_TEST_CASE( aQDrivenRunConvergesOnTheFollowingTau )
{
	std::string const shipped = shippedConfig( "examples/q-driven.toml" );
	std::string const fixedKey = "[discretisation]\nPolynomialDegree = 2\nTau = 1.0\n";
	BOOST_TEST_REQUIRE( shipped.find( fixedKey ) != std::string::npos,
		"examples/q-driven.toml no longer fixes tau = 1 under [discretisation]" );
	struct Outcome
	{
		int status = -1;
		int iterations = -1;
		std::string psiAxis, toroidalFlux, text;
		bool following = false, converged = false;
	};
	auto solve = [ & ]( std::string const &name, std::string const &key )
	{
		std::string text = replaceAll( shipped, fixedKey, "[discretisation]\nPolynomialDegree = 2\n" + key );
		text = replaceAll( text, "Prefix = \"q-driven\"", "Prefix = \"" + name + "\"" );
		std::ofstream( name + ".toml" ) << text;
		Outcome out;
		out.text = driverLog( std::string( driver() ) + " " + name + ".toml", out.status );
		out.psiAxis = summaryPsiAxis( out.text );
		// The delivered Phi, which the scale line prints to ten digits.
		std::size_t const phi = out.text.find( "ToroidalFlux = " );
		if ( phi != std::string::npos )
			out.toroidalFlux = out.text.substr( phi + 15, out.text.find( ' ', phi + 15 ) - phi - 15 );
		out.following = out.text.find( "MEQ: tau follows the reaction" ) != std::string::npos;
		out.converged = out.text.find( "q-driven outer loop: converged" ) != std::string::npos;
		std::size_t const at = out.text.find( " Gauss-Newton iterations" );
		if ( at != std::string::npos )
		{
			std::size_t const from = out.text.rfind( ' ', at - 1 ) + 1;
			out.iterations = std::atoi( out.text.substr( from, at - from ).c_str() );
		}
		std::remove( ( name + ".toml" ).c_str() );
		for ( char const *suffix : { ".nc", "_surfaces.nc" } )
			std::remove( ( name + suffix ).c_str() );
		return out;
	};
	Outcome const fixed = solve( "driver-acceptance-q-fixed-tau", "Tau = 1.0\n" );
	Outcome const byDefault = solve( "driver-acceptance-q-default-tau", "" );
	Outcome const forced = solve( "driver-acceptance-q-forced-tau", "TauFollowsReaction = 100.0\n" );
	std::printf( "\n  A q-DRIVEN RUN: fixed tau = 1 Phi %s in %d Gauss-Newton iterations; the host's default "
	             "Phi %s in %d; theta = 100 Phi %s in %d\n", fixed.toroidalFlux.c_str(), fixed.iterations,
	             byDefault.toroidalFlux.c_str(), byDefault.iterations, forced.toroidalFlux.c_str(),
	             forced.iterations );
	for ( Outcome const *o : { &fixed, &byDefault, &forced } )
		BOOST_TEST_REQUIRE( o->status == 0, "a run exited " << o->status << ":\n" << o->text );
	BOOST_TEST( !fixed.following );
	BOOST_TEST( byDefault.following, "with no Tau key the q-driven run did not take the following tau" );
	BOOST_TEST( byDefault.converged, "the outer loop did not converge on the host's default:\n" << byDefault.text );
	BOOST_TEST( forced.following );
	BOOST_TEST( forced.converged, "the outer loop did not converge at theta = 100:\n" << forced.text );
	BOOST_TEST( forced.iterations >= 0 );
	BOOST_TEST( forced.iterations <= fixed.iterations + 1, "at theta = 100 the outer loop took "
		<< forced.iterations << " Gauss-Newton iterations against the fixed tau's " << fixed.iterations
		<< ": a Jacobian missing tau's derivative crawls" );
	BOOST_TEST_REQUIRE( !fixed.toroidalFlux.empty() );
	BOOST_TEST( forced.toroidalFlux != fixed.toroidalFlux, "theta = 100 does not bind on this case, so it "
		"cannot show the loop runs on the following tau" );
}

/*
	 * THE q-DRIVEN EXAMPLE, RUN AT MOST ONCE PER BINARY.
	 *
	 * It is about forty seconds -- one equilibrium per map evaluation, and the
	 * outer Newton differences its Jacobian -- and the two cases below are the
	 * two halves of ONE round trip read off ONE run: the loop recovers the g
	 * its target was measured from, and the file then reports the q that g
	 * delivers. Running it twice would buy nothing but wall clock, and would
	 * also make the second case's numbers those of a different run.
	 */
	bool qDrivenExampleRan()
	{
		static bool const outcome = []
		{
			std::remove( "q-driven.nc" );
			std::remove( "q-driven_surfaces.nc" );
			return run( sourcePath( "examples/q-driven.toml" ) ) == 0;
		}();
		return outcome;
	}
}

BOOST_AUTO_TEST_CASE( theDriverSolvesForTheToroidalField )
{
	BOOST_TEST_REQUIRE( qDrivenExampleRan(),
		"the q-driven example did not solve. The outer loop has no fallback: "
		"psi_ax is a border unknown, so GradShafranovSolver refuses every "
		"globalisation but None and the outer step length is the only control "
		"there is" );
	BOOST_TEST_REQUIRE( exists( "q-driven.nc" ) );

	std::string const header = ncdumpHeader( "q-driven.nc" );
	BOOST_TEST_REQUIRE( !header.empty() );

	// THE ANSWER IS IN THE INTERCHANGE FORMAT, which for this route is not a
	// convenience: the toroidal field is what the run FOUND, so there is no
	// GGPrimeFile beside the output for a consumer to look it up in.
	BOOST_TEST( headerAttribute( header, "toroidal_field_driven" ) == 1.0,
		"the .nc does not record that this run solved FOR the toroidal field, "
		"so a reader cannot tell g was an output rather than an input" );

	auto attributeNumbers = [ &header ]( std::string const &name )
	{
		std::string const needle = ":" + name + " = \"";
		std::size_t const at = header.find( needle );
		std::vector<double> out;
		if ( at == std::string::npos )
			return out;
		char const *cursor = header.c_str() + at + needle.size();
		char *end = nullptr;
		for ( double value = std::strtod( cursor, &end ); end != cursor;
		      value = std::strtod( cursor, &end ) )
		{
			out.push_back( value );
			cursor = end;
		}
		return out;
	};
	std::vector<double> const knots = attributeNumbers( "g_squared_knots" );
	std::vector<double> const recovered = attributeNumbers( "g_squared" );
	BOOST_TEST_REQUIRE( !recovered.empty(),
		"the .nc carries no g^2 at the knots, which is the answer" );
	BOOST_TEST_REQUIRE( recovered.size() == knots.size() );

	double const g0 = 2.20, g1 = 0.55;
	std::printf( "\n  DRIVING BY q( Psi ) THROUGH THE DRIVER: %zu knots\n", knots.size() );
	double worst = 0.0;
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		double const psi = 1.0 - knots[ i ];
		double const exact = ( g0 + g1*psi )*( g0 + g1*psi );
		worst = std::max( worst, std::abs( recovered[ i ] - exact )/exact );
	}
	std::printf( "    worst |g^2/g^2_exact - 1| at the knots %.3e\n", worst );

	/*
	 * WHAT THE LOOP OWES. examples/q-driven-q.dat is measured at the example's
	 * own knots on its own mesh from g = 2.20 + 0.55 Psi, whose g^2 the knots'
	 * cubic reproduces, so the closed form meets every row and only the loop's
	 * convergence stands between it and the answer: 1e-7 in double, a tenth of
	 * what MEQ owes. In single the evaluation's own floor sets it: the map's q at
	 * the closed form is 1.5e-6 from double's, and the recovered g^2 reads
	 * 1.3e-6 to 2.6e-6 (11 to 21 eps) by the take, so the bound is the
	 * user-approved 50 eps, as QDrivenScalePin's (M-413). A loop that converged
	 * to the WRONG fixed point is what this case is for, and it is O( 1 ) out.
	 */
	double const bound = std::max( 1.0e-7,
		50.0*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() ) );
	BOOST_TEST( worst < bound,
		"the loop did not recover the closed-form g its target was measured "
		"from: worst relative error " << worst << " against " << bound << ". A loop "
		"that converged to the WRONG fixed point reports success and looks exactly "
		"like this" );

	/*
	 * AND THE SHEAR DIRECTION, which a reflected target would reverse: g rises
	 * toward the axis here. A q table read in the family's Psi_N rather than
	 * the source's Psi does not fail -- it converges, at full order, to an
	 * equilibrium with its shear the other way round. And the loop OPENS at a
	 * constant g = R0B0, so a g^2 still flat says it never moved.
	 */
	BOOST_TEST( recovered.front() > recovered.back() + 0.5,
		"g^2 at the innermost knot is " << recovered.front() << " and at the outermost "
		<< recovered.back() << ": nearly constant is where the loop STARTED, and falling "
		"toward the axis is the reversed shear of a target read in the family's Psi_N "
		"(meq::SafetyFactorSystem)" );
}

/*
 * AND THE RUN REPORTS THE q IT REACHED, WHICH IS THE OTHER HALF OF THE ROUND
 * TRIP AND THE HALF A USER CAN READ.
 *
 * The case above asserts the loop recovered the CLOSED FORM its target was
 * measured from, which is the strongest statement available -- and it is a
 * statement about g^2 at the knots in an attribute. A consumer of this run
 * wants the q itself, on the surfaces, beside the geometry it goes with, and
 * until `options.toroidalField` was wired the file did not carry it: MEQ
 * computed the safety factor, had a column ready for it, and never wrote one.
 *
 * THIS IS THE ONE ROUTE THAT CAN CARRY IT AND THAT IS NOT AN OVERSIGHT. A
 * meq::Source holds g g' and not g, so a PRESCRIBED-field run cannot recover
 * `g = sqrt( g_edge^2 + 2 int g g' dPsi )` without a constant of integration no
 * key supplies, and its file correctly has no safety_factor variable at all --
 * absent rather than zero, since zero is a real machine. The driven run solves
 * for g^2 at its knots, so here g is known.
 *
 * THE ASSERTION IS AGAINST THE TARGET TABLE, EVALUATED THROUGH THE SAME SPLINE
 * THE RUN WAS GIVEN, and the reflection is the whole hazard: the table's
 * abscissa is the SOURCE's Psi, one on the axis, and the file's
 * `normalised_flux` is the family's Psi_N, zero there. A wiring that dropped
 * the reflection would report a q that is smooth, plausible, and the profile
 * read backwards -- so this case also pins that, by construction, through
 * numbers that are not symmetric in Psi.
 */
BOOST_AUTO_TEST_CASE( theQDrivenRunReportsTheSafetyFactorItReached )
{
	BOOST_TEST_REQUIRE( qDrivenExampleRan() );
	BOOST_TEST_REQUIRE( exists( "q-driven_surfaces.nc" ),
		"the q-driven example wrote no surfaces file, so [ output ] "
		"FluxSurfaces is not set on it and there is nothing to read q from" );

	std::string const header = ncdumpHeader( "q-driven_surfaces.nc" );
	BOOST_TEST_REQUIRE( !header.empty() );

	// THE PROVENANCE FIRST. safety_factor is only as good as the g behind it,
	// and on this route that g is a polynomial the run SOLVED for rather than
	// anything given -- a reader differencing two files has to be able to tell
	// that from a prescribed field.
	BOOST_TEST( headerAttribute( header, "toroidal_field_driven" ) == 1.0,
		"the surfaces file does not record that g was an output of this run, "
		"so a reader cannot tell where its safety factor came from" );
	BOOST_TEST( header.find( ":g_squared_knots = \"" )
	            != std::string::npos );

	std::vector<double> const reached =
		ncdumpVariable( "q-driven_surfaces.nc", "safety_factor" );
	std::vector<double> const label =
		ncdumpVariable( "q-driven_surfaces.nc", "normalised_flux" );

	BOOST_TEST_REQUIRE( !reached.empty(),
		"the surfaces file carries no safety_factor variable. MEQ computes it "
		"-- FluxSurface::safetyFactor and SurfaceAverages::safetyFactor() -- "
		"and Output.cpp has the column, gated on "
		"FluxSurfaceFamily::safetyFactorAvailable, which is set from "
		"FluxFamilyOptions::toroidalField. Something stopped supplying it" );
	BOOST_TEST_REQUIRE( reached.size() == label.size() );

	meq::SplineProfile const target(
		meq::SplineProfile::fromFile( sourcePath( "examples/q-driven-q.dat" ) ) );

	std::printf( "\n  THE q THE RUN REACHED, AGAINST THE q IT WAS ASKED FOR\n" );
	std::printf( "      Psi_N    Psi_source      reached       target"
	             "     relative\n" );
	/*
	 * OVER THE KNOTS' CUT, WHERE THE REQUEST IS IMPOSED. Outside the innermost
	 * and the outermost knot g^2 is the end cubic continued and the table is
	 * not imposed -- a layer one knot spacing wide that shrinks with the mesh
	 * (meq::toroidalKnotCut()); the surfaces file's family reaches past it to
	 * Psi_N = 0.95, where q is the continuation's, 3.6% off the table here.
	 */
	std::string const knotHeader = ncdumpHeader( "q-driven_surfaces.nc" );
	std::vector<double> knots;
	{
		std::string const needle = ":g_squared_knots = \"";
		std::size_t const at = knotHeader.find( needle );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		char const *cursor = knotHeader.c_str() + at + needle.size();
		char *end = nullptr;
		for ( double value = std::strtod( cursor, &end ); end != cursor;
		      value = std::strtod( cursor, &end ) )
		{
			knots.push_back( value );
			cursor = end;
		}
	}
	BOOST_TEST_REQUIRE( knots.size() >= 4u );
	double worstQ = 0.0;
	std::size_t inside = 0;
	for ( std::size_t i = 0; i < reached.size(); ++i )
	{
		if ( label[ i ] < knots.front() || label[ i ] > knots.back() )
			continue;
		++inside;
		// THE REFLECTION. meq::normalisedFlux is zero on the axis and the
		// source's Psi is one there; meq::SafetyFactorSystem owns the same
		// conversion on the way in.
		double const sourcePsi = 1.0 - label[ i ];
		double const wanted = target( sourcePsi );
		double const relative = std::abs( reached[ i ] - wanted )
		                        /std::abs( wanted );
		worstQ = std::max( worstQ, relative );
		if ( i % 4 == 0 || i + 1 == reached.size() )
			std::printf( "   %9.4f    %9.4f  %11.6f  %11.6f    %.3e\n",
			             label[ i ], sourcePsi, reached[ i ], wanted,
			             relative );
	}
	std::printf( "    worst over the %zu surfaces inside the knots' cut %.3e\n", inside, worstQ );
	BOOST_TEST_REQUIRE( inside >= 12u );

	/*
	 * WHAT THE TOLERANCE IS AND WHY IT IS NOT TIGHTER. Three errors are in
	 * here and none of them is the column's: the loop's own convergence (the
	 * case above bounds g^2 at 1e-7 at the knots), the target table's
	 * interpolation between its rows -- dense, the knots and three labels
	 * between each pair -- and the extraction of V' and < R^-2 > on THIS mesh,
	 * at labels the target was not measured at. The target was measured on the
	 * same mesh, so the third is largely common.
	 */
	// AND THE THIRD OF THE THREE ERRORS NAMED ABOVE IS THE ONE THE FORMAT
	// MOVES. The extraction of V' and < R^-2 > is a flux-surface average, whose
	// floor rises as eps/h^2 -- M-220's fourth law -- so what is "largely
	// common" between the target and the answer in double stops being so once
	// the average itself is at round-off. Measured in single, over both MKLs
	// and one, two and four MKL threads: 1.9e-06 to 5.3e-06 over 24 surfaces
	// against a floor of 1.9e-04 at this example's h = 0.05, where the double
	// build reads 4.4e-07. Before the outer loop was held to its own floor
	// the single figure was 3.6e-05 to 4.1e-04 and failed this bound on three
	// draws in six -- the loop stopping at MFEM's default tolerance, 4.9e-03,
	// and not the average. A reversed Psi, which is what the message below
	// warns about, is O( 1 ) and smooth. averagedMetricFloor() is 3.6e-13 in
	// double at the same h, so the 1e-05 there is untouched.
	double const qDrivenH = 0.8/8.0/2.0;   // NR = 8 over 0.8, RefinementLevels = 1
	BOOST_TEST( worstQ < std::max( 1.0e-05,
	                               meq::tests::averagedMetricFloor( qDrivenH ) ),
		"the reported safety factor is not the one that was asked for: worst "
		"relative " << worstQ << " over " << reached.size() << " surfaces. If "
		"it is large and SMOOTH, suspect the Psi reflection before the solve -- "
		"the target is in the source's Psi and the file's label is the family's "
		"Psi_N, and reading one as the other reverses the profile without "
		"making anything look wrong" );

	/*
	 * AND THE COLUMN IS NOT FLAT, WHICH A REFLECTED OR CONSTANT g WOULD ALSO
	 * SATISFY THE TOLERANCE WITH IF THE TARGET WERE FLAT. It is not: q rises
	 * toward the axis on this equilibrium, so the innermost surface carries a
	 * larger q than the outermost. Asserted on the data rather than assumed,
	 * because a column of one repeated value is exactly what a broken lambda
	 * that ignored its argument would write.
	 */
	BOOST_TEST( reached.back() > 1.05*reached.front(),
		"the safety factor barely varies across the family, which is what a "
		"g( psi ) lambda ignoring its argument would produce" );
}

/*
 * A q-DRIVEN RUN WHOSE OUTER LOOP DOES NOT CONVERGE EXITS 2 AND WRITES NOTHING.
 *
 * The run solves FOR g, so the equilibrium it owes is the one at the g its
 * outer loop converged to. The bordered retry rung re-solves ONE equilibrium at
 * whatever g g' the loop last installed, and it converges -- so with the rung
 * run, an outer failure became an exit 0. Measured on examples/q-driven.toml in
 * single under --trace-refinement-cap 2, where KINSOL's line search stalls at
 * 1.29e-02 after 11 iterations: the rung converged in 4 Newton steps, the run
 * exited 0, and the file's g^2 was the guess's ( 4.84, 0, 0 ) against the
 * answer's ( 4.84, 2.42, 0.3025 ), with q 21% from the target and the header
 * saying g had been solved for.
 *
 * THAT STALL WAS THE OUTER NEWTON'S AND IS REPAIRED -- a Jacobian kept from
 * the start and differenced at a step the map's noise swamped; the same run
 * now converges in 4 iterations to 1.7e-04 against its floor of 3.8e-04 -- so
 * it is not the fixture. The
 * failure is made the plainest way instead: --q-iteration-cap 1, one KINSOL
 * iteration from a constant g, which no precision can converge in -- the first
 * step from gg' = 0 is a differenced Newton step on a non-linear map, and the
 * loop's threshold is 1e-09 in double and its floor, 1.6e-04, in single;
 * measured, the max norm after it is 0.251 in single and 0.252 in double, from
 * 8 equilibria. Everything else is the shipped file, so
 * the cap is the only thing between this run and
 * theDriverSolvesForTheToroidalField's.
 *
 * THE EXIT CODE IS THE ASSERTION THAT MATTERS: putting the rung back for this
 * failure turns it into an exit 0 with a q-driven-capped.nc. The rung's own
 * messages are asserted absent so that a red here says which way it went.
 */
BOOST_AUTO_TEST_CASE( aQDrivenRunWhoseOuterLoopFailsExitsTwo )
{
	std::string text = shippedConfig( "examples/q-driven.toml" );
	std::string const prefix = "Prefix = \"q-driven\"";
	std::size_t const at = text.find( prefix );
	BOOST_TEST_REQUIRE( at != std::string::npos,
		"examples/q-driven.toml no longer names its output prefix" );
	text.replace( at, prefix.size(), "Prefix = \"q-driven-capped\"" );

	std::string const config = "driver-acceptance-q-capped.toml";
	{
		std::ofstream out( config );
		out << text;
	}
	for ( char const *stale : { "q-driven-capped.nc", "q-driven-capped_surfaces.nc" } )
		std::remove( stale );

	std::string const logFile = "driver-acceptance-q-capped.log";
	int const raw = std::system( ( std::string( driver() ) + " --q-iteration-cap 1 "
	                               + config + " > " + logFile + " 2>&1" ).c_str() );
	int const status = WIFEXITED( raw ) ? WEXITSTATUS( raw ) : -1;
	std::string const log = slurp( logFile );
	auto says = [ &log ]( char const *phrase )
	{
		return log.find( phrase ) != std::string::npos;
	};

	// THE PRECONDITION: the failure is the outer loop's, at the cap. Anything
	// else stopping the run would make every assertion below about a
	// different failure.
	BOOST_TEST_REQUIRE( says( "q-driven outer loop: did not converge" ),
		"the capped run did not report an outer loop that failed to converge, "
		"so this case is not testing what it says. Its log:\n" << log );

	std::printf( "\n  A q-DRIVEN RUN CAPPED AT ONE OUTER ITERATION: exit %d\n", status );
	BOOST_TEST( status == 2,
		"meq exited " << status << " on a q-driven run whose outer loop did not "
		"converge. An exit 0 is the bordered retry rung run for an outer "
		"failure: it re-solves one equilibrium at the g g' the loop last tried "
		"and reports it, a g nobody asked for and a q that is not the target. "
		"See ToroidalLoopFailed in src/meq/Run.cpp. Its log:\n" << log );
	BOOST_TEST( says( "MEQ: the q-driven outer loop did not converge" ),
		"the driver did not say the outer loop is why the run failed:\n" << log );
	BOOST_TEST( says( "retry is not run" ),
		"the driver did not say why the retry rung was skipped:\n" << log );
	for ( char const *phrase : { "Retrying", "bordered-picard-then-newton",
	                             "MEQ: converged in" } )
		BOOST_TEST( !says( phrase ),
			"the driver said '" << phrase << "' of a q-driven run whose outer "
			"loop did not converge:\n" << log );
	for ( char const *written : { "q-driven-capped.nc", "q-driven-capped_surfaces.nc" } )
		BOOST_TEST( !exists( written ),
			"a q-driven run whose outer loop did not converge wrote " << written
			<< ", an equilibrium at a g the loop never converged to" );

	// AND THE CAP IS REFUSED WHERE THERE IS NO OUTER LOOP TO CAP, and where
	// it is not a count -- exit 1 in both, before any solve.
	for ( char const *bad : { " --q-iteration-cap 0 ", " --q-iteration-cap x ",
	                          " --q-iteration-cap 1 --q-iteration-cap " } )
	{
		int const refused = std::system( ( std::string( driver() ) + bad + config
		                                   + " > /dev/null 2>&1" ).c_str() );
		BOOST_TEST( ( WIFEXITED( refused ) ? WEXITSTATUS( refused ) : -1 ) == 1,
			"meq" << bad << config << " was not refused as a usage error" );
	}
	int const refusedRaw = std::system( ( std::string( driver() ) + " --q-iteration-cap 1 "
	                                      + sourcePath( "examples/soloviev-nstx.toml" )
	                                      + " > /dev/null 2>&1" ).c_str() );
	BOOST_TEST( ( WIFEXITED( refusedRaw ) ? WEXITSTATUS( refusedRaw ) : -1 ) == 1,
		"--q-iteration-cap was not refused on a run with no SafetyFactorFile" );
}


/**
 * A FREE-BOUNDARY MACHINE WITH ITS CONDUCTORS SUBTRACTED, STARTED COLD, AND
 * THE ANSWER IS WHAT THIS ASSERTS ON.
 *
 * examples/machine-f-diiid-filament.toml is the only shipped file that puts a
 * free boundary and a SUBTRACTING conductor model together, and that pairing is
 * where the split's consumers live. Four have now been found reading `psi_p`
 * where the physics wants `psi_p + psi_c` -- the X-point border and the plasma
 * current (M-148), `psi_bnd` and `psi_ax` at their own bounding points
 * (M-154a), and the first plasma-support freeze (M-160) -- and no fixture
 * covered any of them, because the configuration that reaches them was
 * synthesised by tools/freegs4e-benchmark/race.py and never committed.
 *
 * **IT ASSERTS THE ANSWER AND NOT AN ITERATION COUNT, AND THAT IS THE WHOLE
 * DESIGN OF THIS CASE.** M-160's defect made this exact configuration take 184
 * Newton iterations, fail, fall back to bordered-Picard-then-Newton and
 * converge in 61 more -- to `psi_ax = 3.770208e-01`, which is 3.1e-03 from the
 * reference where it now reads 2.8e-05. **A hundred times worse, reported as a
 * success, with exit code 0.** So a case that only asked "did it converge"
 * would have been green throughout, and one that asked "was it quick" would
 * have been red for a reason a reader could dismiss as tuning. The reference's
 * own converged numbers are the only thing that separates the two runs.
 *
 * THE REFERENCE IS freegs4e's F_diiid_conventional AND ITS CONDUCTORS ARE
 * FILAMENTS AT EXACTLY THESE POSITIONS, which is what makes an absolute
 * tolerance legitimate here rather than a self-comparison: under
 * `Model = "filament"` the two codes are the same machine rather than two
 * approximations to one. M-154.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesACoilSubtractedMachine )
{
	// [mesh.generate] writes the mesh into the working directory.
	std::string const config = sourcePath( "examples/machine-f-diiid-filament.toml" );
	std::string const mesh = "machine-f-diiid-filament.msh";

	// The reference's own answer, out of that file's header.
	double const referencePsiAxis = 3.758545304947274e-01;   // Wb/rad
	double const referenceAxisR = 1.768397;                  // m
	double const referenceAxisZ = -0.000155;
	double const referenceXPointR = 1.199930264;
	double const referenceXPointZ = -1.000001142;

	/*
	 * THE WRAPPER, BECAUSE THIS FILE CARRIES [mesh.generate] AND meq REFUSES
	 * THAT WITHOUT --mesh-ready. gmsh's python module is what it needs, and it
	 * is on the same footing as the ncdump every other case here reads
	 * through -- theDriverMeshesTheMachineItSolves says the same thing.
	 */
	int status = -1;
	std::string const log = captureStdout(
		std::string( wrapper() ) + " " + config + formats, &status );

	BOOST_TEST_REQUIRE( status == 0,
	                    "the wrapper exited " << status << " on " << config
	                    << ". captureStdout() discards stderr, so re-run it by "
	                    "hand for the diagnosis. Its stdout was:\n" << log );
	BOOST_TEST_REQUIRE( exists( mesh ), mesh << " was not made" );

	std::string const header = ncdumpHeader( "machine-f-diiid-filament.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "machine-f-diiid-filament.nc is unreadable" );

	BOOST_TEST_REQUIRE( header.find( "filament" ) != std::string::npos,
	                    "the run did not record a subtracting conductor model, "
	                    "so whatever it solved is not what this case is about" );

	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const axisR = headerAttribute( header, "axis_r" );
	double const axisZ = headerAttribute( header, "axis_z" );
	double const xR = headerAttribute( header, "xpoint_r" );
	double const xZ = headerAttribute( header, "xpoint_z" );
	double const settled = headerAttribute( header, "plasma_support_settled" );
	double const sweeps = headerAttribute( header, "plasma_support_sweeps" );

	double const axisError = std::fabs( psiAxis - referencePsiAxis )
	                         /std::fabs( referencePsiAxis );
	double const axisApart = std::hypot( axisR - referenceAxisR,
	                                     axisZ - referenceAxisZ );
	double const xApart = std::hypot( xR - referenceXPointR,
	                                  xZ - referenceXPointZ );

	std::printf( "\n  A COLD, COIL-SUBTRACTED MACHINE AGAINST ITS REFERENCE\n"
	             "    psi_ax        %.9e  vs %.9e   rel %.3e\n"
	             "    magnetic axis ( %.6f, %+.6f )   %.3e m apart\n"
	             "    X-point       ( %.6f, %+.6f )   %.3e m apart\n"
	             "    support        %g sweeps, settled %g\n",
	             psiAxis, referencePsiAxis, axisError,
	             axisR, axisZ, axisApart, xR, xZ, xApart, sweeps, settled );
	std::fflush( stdout );

	/*
	 * 2.0e-04, AGAINST A RUN THAT READS 2.8e-05 AND A DEFECTIVE ONE THAT READ
	 * 3.1e-03. The bound sits an order below the defect and an order above the
	 * answer, so it is neither a transcription of today's digits nor loose
	 * enough to pass the thing it exists to catch.
	 */
	BOOST_TEST( axisError < 2.0e-04,
		"a cold, coil-subtracted DIII-D reports psi_ax " << psiAxis
		<< " against the reference's " << referencePsiAxis << ", relative "
		<< axisError << ". This converged and exited 0, so look at the ANSWER "
		"and not at the iteration count: the failure mode here is a consumer "
		"of the psi = psi_p + psi_c split reading the REMAINDER. MEASUREMENTS "
		"M-148, M-154a and M-160 are the three that have been found, and the "
		"one that costs accuracy rather than correctness is the first support "
		"freeze -- edgeFluxOf() in src/meq/Run.cpp, whose value is paired with a "
		"psi_ax that is a total" );

	BOOST_TEST( axisApart < 2.0e-03,
		"the magnetic axis is " << axisApart << " m from the reference's" );
	BOOST_TEST( xApart < 2.0e-03,
		"the X-point is " << xApart << " m from the reference's" );

	/*
	 * AND THE SUPPORT FIXED POINT CLOSES, WHICH IS A SECOND AND INDEPENDENT
	 * READING OF THE SAME PROPERTY. A first sweep posed at the wrong psi_bnd
	 * freezes a support that the sweeps after it have to walk away from, so the
	 * loop spends its cap moving rather than repeating: measured, this
	 * configuration reported `settled 0` before M-160 and reports `1` after.
	 * It is not a tolerance and cannot be tuned -- the element count is an
	 * integer and the test is that a sweep changed nothing.
	 */
	BOOST_TEST( settled == 1.0,
		"the plasma support did not settle in the sweeps allowed. On this "
		"machine that is the first freeze having been posed at a psi_bnd the "
		"later sweeps then have to undo" );
	BOOST_TEST( sweeps < 4.0,
		"the support loop used every sweep it was given, so nothing says it "
		"converged rather than stopped" );

	/*
	 * AND IT MUST NOT HAVE NEEDED THE LADDER. CLAUDE.md's reactive fallback is
	 * for a solve that would otherwise not happen at all, and M-26 measures
	 * three routes reaching solutions 9.4% apart -- so a run that silently
	 * takes it is reporting an equilibrium chosen by a globalisation. This
	 * configuration took it before M-160 and does not now.
	 */
	BOOST_TEST( log.find( "bordered-picard-then-newton" ) == std::string::npos,
		"the bordered Newton failed and the run was rescued by the "
		"Picard-then-Newton fallback. It is not a tuning matter: M-26 has "
		"three solve routes landing on solutions 9.4% apart, so which one "
		"answered decides which equilibrium is reported" );
}

/*
 * THE SAME SPLIT ON THE OTHER TOPOLOGY, WHICH IS WHERE THE FOURTH REMAINDER
 * DEFECT LIVED.
 *
 * theDriverSolvesACoilSubtractedMachine above is DIVERTED, so its psi_bnd
 * border is constrained at an X-point that is itself an unknown and
 * limiterTotal() takes XP-3's branch. This one is LIMITED and its contact is
 * PRESCRIBED, which is a fourth route to the same point that had no conductor
 * term at all -- MEASUREMENTS.md M-161. Nothing else in the tree is free
 * boundary, limited and subtracting at once.
 *
 * IT ASSERTS THE ANSWER AND NOT AN ITERATION COUNT, for the reason the
 * diverted case does: the defective run CONVERGED, in 27 Newton steps with
 * every border at machine zero and the plasma current met to seven figures,
 * and exited on a check of the source rather than of the solve.
 */
BOOST_AUTO_TEST_CASE( theDriverSolvesACoilSubtractedLimitedMachine )
{
	// [mesh.generate] writes the mesh into the working directory.
	std::string const config = sourcePath( "examples/limited-tokamak-filament.toml" );
	std::string const mesh = "limited-tokamak-filament.msh";

	// ref-n513/H_limited_circular's own answer, out of that file's header.
	double const referencePsiAxis = 9.308752051236113e-02;   // Wb/rad
	double const referencePsiBoundary = 2.622461848992344e-02;
	double const referenceAxisR = 1.054988269;               // m
	double const referenceAxisZ = 0.0;

	int status = -1;
	std::string const log = captureStdout(
		std::string( wrapper() ) + " " + config + formats, &status );

	BOOST_TEST_REQUIRE( status == 0,
	                    "the wrapper exited " << status << " on " << config
	                    << ". captureStdout() discards stderr, so re-run it by "
	                    "hand for the diagnosis. Its stdout was:\n" << log );
	BOOST_TEST_REQUIRE( exists( mesh ), mesh << " was not made" );

	std::string const header = ncdumpHeader( "limited-tokamak-filament.nc" );
	BOOST_TEST_REQUIRE( !header.empty(),
	                    "limited-tokamak-filament.nc is unreadable" );
	BOOST_TEST_REQUIRE( header.find( "filament" ) != std::string::npos,
	                    "the run did not record a subtracting conductor model, "
	                    "so whatever it solved is not what this case is about" );

	double const psiAxis = headerAttribute( header, "psi_axis" );
	double const psiBoundary = headerAttribute( header, "psi_boundary" );
	double const axisR = headerAttribute( header, "axis_r" );
	double const axisZ = headerAttribute( header, "axis_z" );
	double const scale = headerAttribute( header, "profile_scale" );
	double const settled = headerAttribute( header, "plasma_support_settled" );

	double const axisError = std::fabs( psiAxis - referencePsiAxis )
	                         /std::fabs( referencePsiAxis );
	double const boundaryError = std::fabs( psiBoundary
	                                        - referencePsiBoundary )
	                             /std::fabs( referencePsiBoundary );
	double const axisApart = std::hypot( axisR - referenceAxisR,
	                                     axisZ - referenceAxisZ );

	std::printf( "\n  A COLD, COIL-SUBTRACTED LIMITED MACHINE\n"
	             "    psi_ax        %.9e  vs %.9e   rel %.3e\n"
	             "    psi_bnd       %.9e  vs %.9e   rel %.3e\n"
	             "    magnetic axis ( %.6f, %+.6f )   %.3e m apart\n"
	             "    profile scale %.9f\n"
	             "    support        settled %g\n",
	             psiAxis, referencePsiAxis, axisError,
	             psiBoundary, referencePsiBoundary, boundaryError,
	             axisR, axisZ, axisApart, scale, settled );
	std::fflush( stdout );

	/*
	 * A TOKAMAK'S psi_bnd STARTS AT ZERO, the mirror's seed at the outer label
	 * being the box path's rule and nothing else's. Asserted on the log because
	 * on this file the seed costs one Newton step ( 3 against 2 ), which no
	 * bound on the count separates from scatter; theDriverSolvesALimitedTokamak
	 * asserts what it costs where it costs 129.
	 */
	BOOST_TEST( log.find( "psi_bnd starts at" ) == std::string::npos,
		"the driver seeded psi_bnd from the starting state on a limited tokamak. "
		"That is a mirror's rule, gated on [source] SupportShape = \"box\" in "
		"makeSolver() in src/meq/Run.cpp; on examples/limited-tokamak.toml it "
		"takes the bordered Newton from 12 steps to 129" );

	/*
	 * THE SPAN'S SIGN IS THE ASSERTION WITH THE MOST TEETH AND IT IS NOT A
	 * TOLERANCE. The defective run reported psi_ax = 2.73e-03 BELOW a psi_bnd
	 * of 9.51e-03 -- a negative span, which is a plasma whose flux rises
	 * outward and which contains R = 0. No bound on |psi_ax| catches that as
	 * cleanly as asking which of the two is larger.
	 */
	BOOST_TEST( psiAxis > psiBoundary,
		"psi_ax " << psiAxis << " is not above psi_bnd " << psiBoundary
		<< ", so the span is negative and this is not a confined plasma. That "
		"is the signature of the psi_bnd border reading psi_p at the limiter "
		"contact where it wants psi_p + psi_c -- MEASUREMENTS.md M-161. On "
		"this machine the missing term is 0.50 of the span" );

	/*
	 * 2.0e-04, against a run that reads 3.5e-05. The defective one was 97%
	 * out, so anything at all would separate them; this bound is set by what
	 * the discretisation delivers rather than by what the defect cost.
	 */
	BOOST_TEST( axisError < 2.0e-04,
		"a cold, coil-subtracted limited tokamak reports psi_ax " << psiAxis
		<< " against the reference's " << referencePsiAxis << ", relative "
		<< axisError );
	BOOST_TEST( boundaryError < 2.0e-04,
		"psi_bnd is " << psiBoundary << " against the reference's "
		<< referencePsiBoundary << ", relative " << boundaryError
		<< ". This is the quantity the M-161 border constrains directly" );
	BOOST_TEST( axisApart < 2.0e-03,
		"the magnetic axis is " << axisApart << " m from the reference's" );

	/*
	 * AND THE PROFILE SCALE, WHICH IS THE SPLIT'S OWN FREE DIAGNOSTIC.
	 * `scale` is the unknown [source] PlasmaCurrent closes, so it lands on 1
	 * exactly when the profile tables carry the amplitudes the reference
	 * converged to. It read -2.15e-04 on the defective run -- a NEGATIVE
	 * current density with the prescribed I_p still met to seven figures,
	 * because the span had gone negative too and the two signs cancelled.
	 */
	BOOST_TEST( std::fabs( scale - 1.0 ) < 1.0e-03,
		"the profile scale is " << scale << " and not 1. Either the tables' "
		"amplitudes are not this reference's -- examples/limited-tokamak-*.dat "
		"are the 129^2 grid's and are 6.03% away, MEASUREMENTS.md M-162 -- or "
		"the solve is on a branch where scale and the span are both negative" );

	BOOST_TEST( settled == 1.0,
		"the plasma support did not settle in the sweeps allowed" );
	BOOST_TEST( log.find( "bordered-picard-then-newton" ) == std::string::npos,
		"the bordered Newton failed and the run was rescued by the "
		"Picard-then-Newton fallback, so which equilibrium is reported was "
		"chosen by a globalisation -- M-26" );
}

/*
 * `[conductors] FilamentSize` -- A RECTANGLE DIVIDED INTO A STACK, AND THE
 * ACCEPTANCE IS THAT IT MOVES TOWARDS THE RECTANGLE.
 *
 * `Model = "filament"` collapses each `[[coils]]` block to ONE point at its
 * centre carrying the total current, which is a different conductor model
 * rather than an approximation -- and which bounds the
 * coarse-filaments-then-meshed-coils pathway, because MAST-U's solenoid is
 * 0.012 x 3.180 m beside the plasma and one point at its centre is not that
 * machine. MEASUREMENTS.md M-166 sizes it:
 * a factor of 5.3 from the rectangle at MAST-U's own plasma.
 *
 * THE THIRD ARM IS WHAT MAKES THIS AN ACCEPTANCE AND NOT A SMOKE TEST. Three
 * runs of one file -- meshed, one filament per block, and a stack -- and the
 * claim is an ORDERING: the stack must sit closer to the meshed answer than the
 * lone filament does, because the stack is the midpoint rule for the integral
 * the mesh is resolving. A run that merely exits 0 with more filaments in its
 * `.nc` would satisfy every other assertion here.
 *
 * AND THE MESHED ARM IS THE REFERENCE ON PURPOSE, not `Model = "subtracted"`.
 * Both are the rectangle; the meshed one is the route this file's own header
 * says never stops working, so an ordering against it is a statement about the
 * machine rather than about two spellings of one library call.
 *
 * THE GATE IS DELIBERATELY LOOSE AND THE FIXTURE IS WHY, WHICH IS MEASURED
 * RATHER THAN ALLOWED FOR. examples/coils-rectangle.toml's element edges
 * deliberately do not lie on its conductor edges -- its own header records
 * about three cells per coil being cut -- so the MESHED arm carries an O( h )
 * source error at the conductor boundary that no stack closes and no
 * refinement of this file removes cheaply. Measured, the lone filament sits
 * 5.53e-02 from it and the 5 x 5 stack 4.67e-02: a ratio of 1.18, where the
 * same two models differ by 5.0e+04 against the rectangle's own exact field.
 * **The reference here is 5% wrong, so the ratio this fixture can show is
 * bounded by the reference and not by the stack.**
 *
 * SO THE SHARP STATEMENT IS NOT THIS CASE'S. It is
 * theFilamentStackConvergesToTheRectangleAtOrderTwo in
 * tests/unit/ConductorFieldTests.cpp, which differences against meq::coilPsi()
 * rather than against a discretisation and reads order 2.000 over four
 * refinements. What THIS case is for is the half that no unit test can reach:
 * that the two keys survive the parser, reach meq::makeConductorField, change
 * the field the driver solves against, and are written into the interchange
 * format -- and that the direction of the change is towards the rectangle
 * rather than away from it.
 */
BOOST_AUTO_TEST_CASE( theFilamentStackMovesTowardsTheRectangleItDivides )
{
	BOOST_TEST_REQUIRE( run( sourcePath( "examples/coils-rectangle.toml" ) ) == 0 );
	mfem::Mesh meshedMesh( "coils-rectangle.mesh", 1, 1 );
	mfem::GridFunction const meshed =
		readGridFunction( "coils-rectangle_psi.gf", meshedMesh );

	std::string const shipped = shippedConfig( "examples/coils-rectangle.toml" );
	BOOST_TEST_REQUIRE( !shipped.empty() );

	// ONE ARM PER CONDUCTOR MODEL, from the SAME shipped text, so the only
	// difference between the three runs is the table substituted in.
	auto solveWith = [ & ]( std::string const &table, std::string const &prefix )
	{
		std::string derived = replaceAll( shipped, "\n[boundary]\n",
		                                  "\n[conductors]\n" + table
		                                  + "\n[boundary]\n" );
		BOOST_TEST_REQUIRE( derived != shipped,
		                    "the [boundary] substitution matched nothing" );
		derived = replaceAll( derived, "Prefix = \"coils-rectangle\"",
		                      "Prefix = \"" + prefix + "\"" );
		std::string const path = "driver-acceptance-" + prefix + ".toml";
		{
			std::ofstream file( path );
			file << derived;
			BOOST_TEST_REQUIRE( file.good() );
		}
		BOOST_TEST_REQUIRE( run( path.c_str() ) == 0,
		                    "the driver did not exit 0 on " << path );
	};

	solveWith( "Model = \"filament\"\n", "onefilament" );
	solveWith( "Model = \"filament\"\nFilamentSize = 0.02\n", "stacked" );

	// THE PHYSICAL FIELD AND NOT THE REMAINDER, which is what makes the three
	// arms comparable at all: the two filament runs solve for psi_p and the
	// meshed one for psi, so psi_c has to be added back at the same dofs. The
	// potential space is nodal GaussLobatto, so this projection is
	// interpolation at the solution's own order.
	auto physical = [ & ]( std::string const &prefix,
	                       std::vector<meq::CurrentFilament> const &set )
	{
		mfem::Mesh mesh( ( prefix + ".mesh" ).c_str(), 1, 1 );
		mfem::GridFunction remainder =
			readGridFunction( ( prefix + "_psi.gf" ).c_str(), mesh );

		meq::ConductorField conductors;
		for ( meq::CurrentFilament const &one : set )
			conductors.add( one );

		mfem::FunctionCoefficient psiC(
			[ &conductors ]( mfem::Vector const &x )
			{
				return conductors.psi( std::max( 0.0, static_cast<double>( x( 0 ) ) ),
			                        static_cast<double>( x( 1 ) ) );
			} );
		mfem::GridFunction total( remainder.FESpace() );
		total.ProjectCoefficient( psiC );
		total += remainder;
		return total;
	};

	// examples/coils-rectangle.toml's own two blocks.
	meq::Coil const upper( 2.10, 0.60, 0.05, 0.05, 1.5e5 );
	meq::Coil const lower( 2.10, -0.60, 0.05, 0.05, 1.5e5 );

	std::vector<meq::CurrentFilament> lone = meq::filamentStack( upper, 1, 1 );
	for ( meq::CurrentFilament const &one : meq::filamentStack( lower, 1, 1 ) )
		lone.push_back( one );

	int nR = 0, nZ = 0;
	meq::filamentStackSize( upper, 0.02, nR, nZ );
	std::vector<meq::CurrentFilament> stack = meq::filamentStack( upper, nR, nZ );
	for ( meq::CurrentFilament const &one : meq::filamentStack( lower, nR, nZ ) )
		stack.push_back( one );

	mfem::GridFunction const loneField = physical( "onefilament", lone );
	mfem::GridFunction const stackField = physical( "stacked", stack );

	double const loneGap = relativeDifference( loneField, meshed );
	double const stackGap = relativeDifference( stackField, meshed );

	std::printf( "\n  THE FILAMENT STACK AGAINST THE MESHED RECTANGLE\n" );
	std::printf( "    %-28s %5s %14s\n", "model", "stack", "rel to meshed" );
	std::printf( "    %-28s %2d x %-2d %14.6e\n", "one filament per block",
	             1, 1, loneGap );
	std::printf( "    %-28s %2d x %-2d %14.6e\n", "FilamentSize = 0.02",
	             nR, nZ, stackGap );
	std::printf( "    the key is worth %.1fx on this machine\n",
	             loneGap/stackGap );

	// THE DIRECTION, WITH A MARGIN THE FIXTURE CAN CARRY. 0.95 rather than 0.5:
	// the meshed reference is itself 5% from the rectangle here, so a stack
	// that is exact would still read about 1.2x. What this rules out is the
	// key reaching the field and moving it the WRONG WAY, or not at all --
	// which is what a stack at cell corners, or one carrying a density where a
	// share belongs, would do.
	BOOST_TEST( stackGap < 0.95*loneGap,
		"the " << nR << " x " << nZ << " stack sits " << stackGap
		<< " from the meshed rectangle where one filament per block sits "
		<< loneGap << ". The stack is the midpoint rule for the integral the "
		"mesh resolves, so it has to be NEARER -- a stack that is not is the "
		"key reaching the field while the stack is not the rule it claims to "
		"be. The margin is small because this fixture's meshed arm carries its "
		"own O( h ) cut-cell error; the sharp version of this claim is "
		"ConductorFieldTests' order 2.000." );

	// THE FILAMENTS ARE IN THE FILE, INDIVIDUALLY, which is what lets a reader
	// rebuild the physical flux -- and a stack is the one thing that could put
	// a block's current in twice. CS-6's own reconstruction sums every row.
	std::string const header = ncdumpHeader( "stacked.nc" );
	BOOST_TEST_REQUIRE( !header.empty(), "ncdump could not read stacked.nc" );
	BOOST_TEST( header.find( "conductor_model = \"filament\"" )
	            != std::string::npos,
	            "the .nc does not record which conductor model produced it" );

	std::vector<double> const currents =
		ncdumpVariable( "stacked.nc", "conductor_current" );
	BOOST_TEST_REQUIRE( currents.size() == stack.size(),
		"the .nc carries " << currents.size() << " conductors where the "
		"stack has " << stack.size() << ": a divided block must appear as its "
		"filaments, or the file cannot regenerate the field it describes" );

	double total = 0.0;
	for ( double one : currents )
		total += one;
	BOOST_TEST( std::fabs( total - 3.0e5 ) <= 1.0e-6*3.0e5,
		"the .nc's conductor table sums to " << total << " where the file asks "
		"for 3.0e5 A. A stack divides a block's current and does not change "
		"it; a sum that has moved is a share applied to the wrong count." );
}

namespace
{
	/// One shipped machine file from cold through the wrapper, and its answer
	/// against freegs4e's reference out of the file's header.
	struct ColdCase
	{
		/// The shipped file's stem; the run's own where @a variant is given.
		char const *stem;
		double psiAxis;
		double axisR;
		double axisZ;
		double relative;
		double distance;
		/// Where given, the configuration to run in place of the shipped
		/// file, written into the working directory, its outputs under
		/// @a stem.
		std::string variant = {};
	};

	/// Runs it, asserts the answer and the settled support, and returns the
	/// wrapper's stdout for the caller's assertion on the route.
	std::string runColdCase( ColdCase const &c )
	{
		std::string config = sourcePath( std::string( "examples/" ) + c.stem + ".toml" );
		if ( !c.variant.empty() )
		{
			config = std::string( c.stem ) + ".toml";
			std::ofstream( config ) << c.variant;
		}
		int status = -1;
		std::string const log = captureStdout(
			std::string( wrapper() ) + " " + config + formats, &status );
		BOOST_TEST( status == 0,
		            "the wrapper exited " << status << " on " << config
		            << ". captureStdout() discards stderr, so re-run it by "
		            "hand for the diagnosis. Its stdout was:\n" << log );
		if ( status != 0 )
			return log;

		std::string const header = ncdumpHeader( std::string( c.stem ) + ".nc" );
		BOOST_TEST_REQUIRE( !header.empty(), c.stem << ".nc is unreadable" );
		double const psiAxis = headerAttribute( header, "psi_axis" );
		double const axisR = headerAttribute( header, "axis_r" );
		double const axisZ = headerAttribute( header, "axis_z" );
		BOOST_TEST_REQUIRE( std::isfinite( axisR ),
		                    c.stem << " reports no magnetic axis -- the annulus" );
		double const relative = std::abs( psiAxis - c.psiAxis )/c.psiAxis;
		double const distance = std::hypot( axisR - c.axisR, axisZ - c.axisZ );
		std::printf( "  %-24s psi_ax %.6e, %.2e from the reference; axis %.2e m off\n",
		             c.stem, psiAxis, relative, distance );
		BOOST_TEST( relative < c.relative );
		BOOST_TEST( distance < c.distance );

		/*
		 * AND THE SUPPORT IS SWEPT TO A SETTLED ANSWER, on either route. Both
		 * files ask for PlasmaSupportSweeps, and a retry rung that solves once
		 * reports the support frozen from the COLD guess -- every row met, and
		 * on F shaped 8e-03 from the settled answer in the free currents at
		 * every rung of the inverse race. It wrote no sweep count at all,
		 * which is what the first assertion reads.
		 */
		double const sweeps = headerAttribute( header, "plasma_support_sweeps" );
		double const settled = headerAttribute( header, "plasma_support_settled" );
		BOOST_TEST( std::isfinite( sweeps ),
			c.stem << " reported no support loop: the solve ran once on the "
			"support frozen from the cold guess and never re-decided it, so the "
			"answer is not the configured problem's. runSolveWithSupportLoop() in "
			"src/meq/Run.cpp is the route" );
		BOOST_TEST( settled == 1.0,
			c.stem << "'s support did not settle, in " << sweeps << " sweeps" );
		return log;
	}
}

/*
 * A AND E FIND THE REFERENCE'S AXIS FROM COLD ON THE FIRST ATTEMPT.
 *
 * Both used to need the retry rung (M-247, M-248), and both for the same
 * reason, which was not the one recorded there: the first support sweep's
 * fill was seeded at a coil's O-point. No axis has been located before the
 * first solve, so refreshPlasmaComponent() picked the largest Psi off the
 * conductors, and a coil carrying current of the plasma's sign wins that. E's
 * first attempt then carried its X-point off its seed in one step; A's
 * converged to an annulus with no interior extremum. Seeded at the local
 * maximum nearest Psi = 1 -- the extremum the normalisation is anchored to --
 * both converge without the rung, to the answer the rung used to give, to
 * every printed digit, in a fifth of the time (MEASUREMENTS.md M-313).
 *
 * ASSERTED ON THE ANSWER, against freegs4e's reference out of each file's
 * header, and on the rung NOT having run. The tolerances are about four times
 * the measured errors, and A's is the looser because its reference was made by
 * an inverse solve that MEQ's forward one is not (M-112's mode mismatch).
 */
BOOST_AUTO_TEST_CASE( theColdStartFindsTheAxisWithoutTheRetryRung )
{
	for ( ColdCase const &c : { ColdCase{ "machine-e-diamagnetic", 8.376562158930125e-02,
	                                      1.335940, 0.0, 2.0e-03, 5.0e-03 },
	                            ColdCase{ "machine-a-testtokamak", 8.271751444840184e-02,
	                                      1.351273, 0.062226, 1.0e-01, 1.2e-01 } } )
	{
		std::string const log = runColdCase( c );
		BOOST_TEST( log.find( "the retry holds the X-point" ) == std::string::npos,
		            c.stem << " needed the retry rung from cold. Its first sweep's "
		            "fill is seeded before any axis is located, and a seed at a "
		            "coil's O-point rather than the plasma's is what sent both of "
		            "these to the rung: see refreshPlasmaComponentMask()'s "
		            "local-maximum tier" );
	}
}

/*
 * TCV SHAPED SOLVES FROM COLD ON THREE NEARBY MESHES, ON THE FIRST ATTEMPT OR
 * THROUGH THE RETRY RUNG, AND THE ANSWER IS THE REFERENCE'S. BS-5,
 * MEASUREMENTS.md M-247, M-248, M-313 and M-786.
 *
 * The shipped file at PlasmaSize 0.975, 1 and 1.025 times its own, each its
 * own gmsh mesh. Whether the cold first attempt stalls is the mesh's: over
 * PlasmaSize 0.95 to 1.05 it stalls on about half of the meshes either gmsh
 * build makes, and the rung closes most stalls and not all (M-786). A run
 * that ends at exit 2 on a mesh beside one that solves is a solver defect,
 * so nothing here asserts which route a mesh takes: each must solve, by
 * either, to the reference's psi_ax and axis. Tolerances about four times
 * the rung's measured 1.3e-04 and 7.3e-05 m on the shipped mesh.
 *
 * THE RUNG'S OTHER TRIGGER HAS NO SHIPPED CASE. A first attempt that
 * converges to an annulus with no interior extremum was machine A's, and A no
 * longer does (theColdStartFindsTheAxisWithoutTheRetryRung). The branch in
 * src/meq/Run.cpp stands and nothing in this suite reaches it.
 */
BOOST_AUTO_TEST_CASE( theTcvShapedSolvesFromColdOnThreeNearbyMeshes )
{
	std::string const shipped = shippedConfig( "examples/machine-d-tcv-shaped.toml" );
	for ( char const *scale : { "0.975", "1", "1.025" } )
	{
		std::string const stem = std::string( "machine-d-tcv-shaped-x" ) + scale;
		std::string text = shipped;
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos,
			                    "examples/machine-d-tcv-shaped.toml no longer says " << from );
			text.replace( at, from.size(), to );
		};
		char size[ 64 ];
		std::snprintf( size, sizeof size, "PlasmaSize = %.6g\n", 0.0429*std::stod( scale ) );
		replace( "PlasmaSize = 0.0429\n", size );
		replace( "File = \"machine-d-tcv-shaped.msh\"", "File = \"" + stem + ".msh\"" );
		replace( "Prefix = \"machine-d-tcv-shaped\"", "Prefix = \"" + stem + "\"" );
		ColdCase c{ nullptr, 2.250790117808095e-02, 0.915041, -0.002277, 6.0e-04, 3.0e-04, text };
		c.stem = stem.c_str();
		std::string const log = runColdCase( c );
		bool const rung = log.find( "the retry holds the X-point" ) != std::string::npos;
		bool const solved = log.find( "MEQ: converged in" ) != std::string::npos;
		std::printf( "    PlasmaSize %s of the file's: %s\n", scale,
		             !solved ? ( rung ? "the first attempt stalled and so did the retry rung" : "did not solve" )
		             : rung  ? "the first attempt stalled and the retry rung solved it"
		                     : "solved on the first attempt" );
	}
}

/*
 * A SYMMETRIC MESH OF MAST LABELS ITS VACUUM AS THE VACUUM.
 *
 * halfdisc.py tells which conductor a surface belongs to by its centre of mass,
 * and under --symmetric the vacuum is a quarter disc whose centroid is
 * ( 4 rho/3 pi, 4 rho/3 pi ) -- on MAST, at Radius 2.65, inside P3U's square.
 * The whole upper vacuum took P3U's attribute and --check refused the file, so
 * every MEQ run of C shaped in the inverse race, which turns Symmetric on
 * because C's rows are consistent only by symmetry, exited 1 in a second.
 * The generator's own --check is the assertion: every coil must cover its
 * rectangle and nothing more.
 */
BOOST_AUTO_TEST_CASE( theSymmetricMeshOfMastKeepsItsVacuum )
{
	std::string const config = "machine-c-mast-shaped-symmetric.toml";
	std::string const mesh = "machine-c-mast-shaped-symmetric.msh";

	std::string text = shippedConfig( "examples/machine-c-mast-shaped.toml" );
	std::string const file = "File = \"machine-c-mast-shaped.msh\"";
	std::size_t const at = text.find( file );
	BOOST_TEST_REQUIRE( at != std::string::npos,
	                    "examples/machine-c-mast-shaped.toml no longer names its "
	                    "mesh as this case expects" );
	text.replace( at, file.size(), "File = \"" + mesh + "\"" );
	std::string const table = "[mesh.generate]\n";
	std::size_t const generate = text.find( table );
	BOOST_TEST_REQUIRE( generate != std::string::npos );
	text.insert( generate + table.size(), "Symmetric = true\n" );
	{
		std::ofstream out( config );
		out << text;
	}
	std::remove( mesh.c_str() );

	int status = -1;
	std::string const log = captureStdout(
		std::string( wrapper() ) + " --remesh --mesh-only " + config + " 2>&1",
		&status );
	BOOST_TEST( status == 0,
		"the symmetric mesh of MAST was refused by halfdisc.py --check. A "
		"surface whose centroid falls in a conductor is that conductor only if "
		"its area fits as well; the vacuum's quarter-disc centroid is inside "
		"P3U. Its report was:\n" << log );
	BOOST_TEST( log.find( "FAIL" ) == std::string::npos, log );

	std::remove( config.c_str() );
	std::remove( mesh.c_str() );
	std::remove( ( mesh + ".meq-mesh" ).c_str() );
}

/*
 * A MIRROR POSED UP-DOWN SYMMETRIC IS MESHED SO: [mesh.generate] Symmetric =
 * true beside a box support meshes z >= 0 with the upper end's plane and
 * reflects it, the lower end and the vacuum beyond it (attribute 40) the
 * reflection's. The generator's own --check and symmetry check are the
 * assertion, as for MAST above: every node paired, every element imaged, and
 * attribute 40 its own image. MEASUREMENTS.md M-769 says why a mirror wants it.
 */
BOOST_AUTO_TEST_CASE( aSymmetricMirrorIsMeshedAsItsOwnImage )
{
	std::string const config = "mirror-rotating-symmetric.toml";
	std::string const mesh = "mirror-rotating-symmetric.msh";

	std::string text = shippedConfig( "examples/mirror-rotating.toml" );
	std::string const file = "File = \"mirror-rotating.msh\"";
	std::size_t const at = text.find( file );
	BOOST_TEST_REQUIRE( at != std::string::npos,
	                    "examples/mirror-rotating.toml no longer names its mesh as this case expects" );
	text.replace( at, file.size(), "File = \"" + mesh + "\"" );
	std::string const table = "[mesh.generate]\n";
	std::size_t const generate = text.find( table );
	BOOST_TEST_REQUIRE( generate != std::string::npos );
	text.insert( generate + table.size(), "Symmetric = true\n" );
	{
		std::ofstream out( config );
		out << text;
	}
	std::remove( mesh.c_str() );

	int status = -1;
	std::string const log = captureStdout(
		std::string( wrapper() ) + " --remesh --mesh-only " + config + " 2>&1", &status );
	BOOST_TEST( status == 0, "the symmetric mirror's mesh was not made; its report was:\n" << log );
	BOOST_TEST( log.find( "FAIL" ) == std::string::npos, log );
	BOOST_TEST( log.find( "reflected about z = 0" ) != std::string::npos,
	            "the generator did not reflect the mirror's mesh:\n" << log );
	BOOST_TEST( log.find( "(0 unpaired" ) != std::string::npos,
	            "the symmetric mirror's nodes are not all paired about z = 0:\n" << log );
	BOOST_TEST( log.find( "2D 40 -> 40" ) != std::string::npos,
	            "the vacuum beyond the ends is not its own image, attribute 40 to 40:\n" << log );

	std::remove( config.c_str() );
	std::remove( mesh.c_str() );
	std::remove( ( mesh + ".meq-mesh" ).c_str() );
}

/*
 * ER-1: THE `.nc` SAYS WHAT EACH ELEMENT IS MADE OF, ON A WIRED MACHINE AND ON
 * A MIRROR. The limited tokamak's read-back is in
 * theDriverSolvesALimitedTokamak, beside the run it reads.
 *
 * THE DIVERTED TOKAMAK IS WIRED HERE, NOT IN examples/: P2L and P2U go on one
 * supply, `P2`, at the multiplier that reproduces the shipped currents, and
 * P1L and P1U stay unwired -- so both kinds of circuit row appear, a supplied
 * `P2` and the `default` grouping. Text substitution on the shipped file, for
 * the reason the other variants here are made that way: a copy would drift.
 *
 * THE MIRROR'S COILS ARE SUBTRACTED, so its mesh is not aligned to them and
 * their areas are not asserted; what is asserted is that its plasma is there
 * and touches no copper.
 */
BOOST_AUTO_TEST_CASE( theFileSaysWhatEachElementIsMadeOf )
{
	if ( !meq::hasNetCDF() )
	{
		BOOST_TEST_MESSAGE( "  built without netcdf-cxx4, skipping" );
		return;
	}

	// ---- the diverted tokamak, two coils on one supply ----
	{
		// The shipped currents, as the file spells them.
		std::string const p2lText = "-99444.48228215592";
		std::string const p2uText = "-67660.81780068338";
		double const p2l = std::strtod( p2lText.c_str(), nullptr );
		double const p2u = std::strtod( p2uText.c_str(), nullptr );
		std::string text = shippedConfig( "examples/diverted-tokamak.toml" );
		BOOST_TEST_REQUIRE( !text.empty() );
		for ( std::string const &value : { p2lText, p2uText } )
		{
			std::string const line = "Current = " + value + "\n";
			std::size_t const at = text.find( line );
			BOOST_TEST_REQUIRE( at != std::string::npos,
			                    "examples/diverted-tokamak.toml no longer carries '"
			                    << line << "'" );
			text.erase( at, line.size() );
		}
		std::string const prefix = "Prefix = \"diverted-tokamak\"";
		BOOST_TEST_REQUIRE( text.find( prefix ) != std::string::npos );
		text = replaceAll( text, prefix, "Prefix = \"driver-acceptance-circuits\"" );
		std::ostringstream circuit;
		circuit << std::setprecision( 17 )
		        << "\n[[circuits]]\nName = \"P2\"\nCurrent = " << p2lText
		        << "\nCoils = [ { Name = \"P2L\", Multiplier = 1.0 }, "
		           "{ Name = \"P2U\", Multiplier = " << p2u/p2l << " } ]\n";
		text += circuit.str();

		std::string const config = "driver-acceptance-circuits.toml";
		{
			std::ofstream out( config );
			out << text;
		}
		BOOST_TEST_REQUIRE( run( config ) == 0,
		                    "the wired diverted tokamak did not solve; run meq on "
		                    << config << " for the diagnosis" );

		double const square = 4.0*0.05*0.05;
		ElementTables const tables = checkElementTables(
			"driver-acceptance-circuits",
			{ ExpectedCoil{ "P1L", "default", square }, ExpectedCoil{ "P1U", "default", square },
			  ExpectedCoil{ "P2L", "P2", square }, ExpectedCoil{ "P2U", "P2", square } } );
		BOOST_TEST( tables.faults == 0.0 );
		BOOST_TEST( tables.plasmaArea > 0.0 );

		// THE SUPPLY'S ROW: its current, and the grouping's fill beside it.
		std::vector<std::string> const names =
			ncdumpTokens( "driver-acceptance-circuits.nc", "circuit_name" );
		std::vector<double> const currents =
			ncdumpNumbers( "driver-acceptance-circuits.nc", "circuit_current" );
		std::vector<double> const supplied =
			ncdumpNumbers( "driver-acceptance-circuits.nc", "circuit_supplied" );
		BOOST_TEST_REQUIRE( names.size() == 2u );
		BOOST_TEST_REQUIRE( currents.size() == 2u );
		BOOST_TEST_REQUIRE( supplied.size() == 2u );
		BOOST_TEST( names[ 0 ] == "P2" );
		BOOST_TEST( currents[ 0 ] == p2l );
		BOOST_TEST( supplied[ 0 ] == 1.0 );
		BOOST_TEST( names[ 1 ] == "default" );
		BOOST_TEST( std::isnan( currents[ 1 ] ) );
		BOOST_TEST( supplied[ 1 ] == 0.0 );

		// ER-2: the answer's VTK carries the same record, cell for cell.
		std::vector<double> const regions =
			checkVtuAgainstRecord( "driver-acceptance-circuits" );
		BOOST_TEST( std::count( regions.begin(), regions.end(), 5.0 ) > 0,
		            "the diverted tokamak's VTK has no plasma_boundary cell" );

		std::remove( config.c_str() );
	}

	// ---- the rotating mirror, through the wrapper that meshes it ----
	{
		int status = -1;
		std::string const log = captureStdout(
			std::string( wrapper() ) + " " + sourcePath( "tests/data/mirror-rotating.toml" ) + formats,
			&status );
		BOOST_TEST_REQUIRE( status == 0,
		                    "the wrapper exited " << status << " on "
		                    "tests/data/mirror-rotating.toml. Its stdout was:\n" << log );

		double const unaligned = std::nan( "" );
		ElementTables const tables = checkElementTables(
			"mirror-rotating",
			{ ExpectedCoil{ "lower", "default", unaligned },
			  ExpectedCoil{ "upper", "default", unaligned } } );
		BOOST_TEST( tables.faults == 0.0,
		            "the mirror's plasma reaches its copper in " << tables.faults
		            << " elements" );
		BOOST_TEST( tables.plasmaArea > 0.0, "the mirror's plasma is empty" );
		BOOST_TEST( tables.plasmaElements > 0.0 );

		// ER-2: and its VTK, which holds plasma_boundary and
		// conductor_boundary cells both -- the subtracted packs cut elements.
		std::vector<double> const regions = checkVtuAgainstRecord( "mirror-rotating" );
		BOOST_TEST( std::count( regions.begin(), regions.end(), 5.0 ) > 0 );
		BOOST_TEST( std::count( regions.begin(), regions.end(), 6.0 ) > 0 );

		checkMirrorNodeMaterial( "mirror-rotating.nc" );
	}
}

/*
 * ER-2 UNDER ADAPTIVITY: EVERY CYCLE'S FRAME SAYS WHAT EACH ELEMENT IS MADE
 * OF, so the plasma boundary can be watched under refinement.
 *
 * The rotating mirror with [adaptivity] added by text substitution, because
 * it is the shipped run with a confined support and conductors both -- so a
 * frame holds plasma_boundary AND conductor_boundary cells -- and it solves
 * in seconds. Each frame's cells are that cycle's mesh, one value per cell at
 * points no cell shares; and the LAST frame is the answer's record, element
 * for element, since the answer is that cycle's solve.
 */
BOOST_AUTO_TEST_CASE( everyAdaptiveFrameSaysWhatEachElementIsMadeOf )
{
	if ( !meq::hasNetCDF() )
	{
		BOOST_TEST_MESSAGE( "  built without netcdf-cxx4, skipping" );
		return;
	}

	std::string const stem = "driver-acceptance-mirror-adaptive";
	std::string const config = stem + ".toml";
	{
		std::string text = shippedConfig( "tests/data/mirror-rotating.toml" );
		std::string const prefix = "Prefix = \"mirror-rotating\"";
		std::size_t const at = text.find( prefix );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.replace( at, prefix.size(), "Prefix = \"" + stem + "\"" );
		std::size_t const output = text.find( "[output]" );
		BOOST_TEST_REQUIRE( output != std::string::npos );
		text.insert( output, "[adaptivity]\nEnabled = true\nMaxIterations = 3\n"
		                     "Theta = 0.5\n\n" );
		std::ofstream out( config );
		out << text;
	}

	int status = -1;
	std::string const log = captureStdout( std::string( wrapper() ) + " " + config + formats, &status );
	BOOST_TEST_REQUIRE( status == 0, "the adaptive mirror exited " << status
	                    << ". Its stdout was:\n" << log );

	std::vector<int> cycleElements;
	{
		std::size_t const at = log.find( "cycle     elem" );
		BOOST_TEST_REQUIRE( at != std::string::npos, "no cycle table in:\n" << log );
		std::istringstream stream( log.substr( at ) );
		std::string line;
		std::getline( stream, line );
		while ( std::getline( stream, line ) )
		{
			std::istringstream fields( line );
			int cycle = 0, elements = 0;
			if ( !( fields >> cycle >> elements ) )
				break;
			cycleElements.push_back( elements );
		}
	}
	BOOST_TEST_REQUIRE( cycleElements.size() == 3u );
	BOOST_TEST( cycleElements.back() > cycleElements.front(), "the loop did not refine" );

	for ( std::size_t c = 0; c < cycleElements.size(); ++c )
	{
		char directory[ 64 ];
		std::snprintf( directory, sizeof( directory ), "Cycle%06zu", c );
		std::string const vtu = stem + "_cycles/" + directory + "/proc000000.vtu";
		int spread = 0, shared = 0;
		std::vector<double> const region = vtuCellValues( vtu, "region", spread, shared );
		BOOST_TEST( spread == 0 );
		BOOST_TEST( shared == 0, shared << " points of frame " << c << " are shared" );
		std::vector<double> const plasma =
			vtuCellValues( vtu, "plasma_fraction", spread, shared );
		BOOST_TEST( spread == 0 );
		std::vector<double> const conductor =
			vtuCellValues( vtu, "conductor_material", spread, shared );
		BOOST_TEST( spread == 0 );
		BOOST_TEST_REQUIRE( region.size() == plasma.size() );
		BOOST_TEST_REQUIRE( region.size() == conductor.size() );
		BOOST_TEST( static_cast<int>( region.size() ) == cycleElements[ c ],
		            "frame " << c << " has " << region.size() << " cells and the cycle "
		            << cycleElements[ c ] << " elements" );

		int plasmaBoundary = 0, conductorBoundary = 0, inconsistent = 0;
		for ( std::size_t e = 0; e < region.size(); ++e )
		{
			plasmaBoundary += region[ e ] == 5.0 ? 1 : 0;
			conductorBoundary += region[ e ] == 6.0 ? 1 : 0;
			// What the region says, against the two fractions beside it.
			bool const agrees =
				region[ e ] == 0.0 ? plasma[ e ] == 0.0 && conductor[ e ] < 0.0
				: region[ e ] == 1.0 ? plasma[ e ] == 1.0
				: region[ e ] == 5.0 ? plasma[ e ] > 0.0 && plasma[ e ] < 1.0
				                       && conductor[ e ] < 0.0
				: region[ e ] == 6.0 ? plasma[ e ] == 0.0 && conductor[ e ] >= 2.0
				: false;
			inconsistent += agrees ? 0 : 1;
		}
		std::printf( "    frame %zu: %zu cells, %d plasma_boundary, %d conductor_boundary\n",
		             c, region.size(), plasmaBoundary, conductorBoundary );
		BOOST_TEST( plasmaBoundary > 0, "frame " << c << " has no plasma_boundary cell" );
		BOOST_TEST( conductorBoundary > 0 );
		BOOST_TEST( inconsistent == 0, inconsistent << " cells of frame " << c
		            << " carry a region their fractions do not give" );

		if ( c + 1 == cycleElements.size() )
			BOOST_TEST( ( region == ncdumpNumbers( stem + ".nc", "element_region" ) ),
			            "the last frame's regions are not the answer's element_region" );
	}

	// And the answer's own VTK, which is the last cycle's mesh bent onto Gamma.
	checkVtuAgainstRecord( stem );

	std::remove( config.c_str() );
	std::filesystem::remove_all( stem );
	std::filesystem::remove_all( stem + "_cycles" );
	for ( char const *suffix : { ".nc", ".mesh", "_psi.gf", "_grad_psi.gf",
	                             "_psistar.gf", "_psi_total.gf" } )
		std::remove( ( stem + suffix ).c_str() );
}

/*
 * THE HOST'S DEFAULT TAU FOLLOWS THE REACTION, AT theta = 10, AND THE FILE
 * OVERRIDES IT. limited-tokamak, whose answer the following tau moves (it
 * binds there, M-564): with no Tau key the run takes theta = 10 and says so,
 * to the same digits as the key at 10; the key at 8, off the default, is
 * read and moves the answer; a fixed Tau and --device each give the fixed tau
 * and print no following tau. DiscretisationConfig::defaultTauFollowsReaction
 * is the number, an empirical margin (M-348, M-349).
 */
BOOST_AUTO_TEST_CASE( theHostsDefaultTauFollowsTheReaction )
{
	std::string const shipped = shippedConfig( "examples/limited-tokamak.toml" );
	BOOST_TEST_REQUIRE( shipped.find( "[discretisation]\nPolynomialDegree = 3\n" ) != std::string::npos );
	BOOST_TEST_REQUIRE( shipped.find( "\nTau" ) == std::string::npos, "the example sets tau itself" );
	struct Outcome
	{
		int status = -1;
		std::string psiAxis;
		bool following = false, saidDefault = false;
		std::string text;
	};
	auto solve = [ & ]( std::string const &name, std::string const &key, std::string const &extra )
	{
		std::string text = replaceAll( shipped, "[discretisation]\nPolynomialDegree = 3\n",
		                               "[discretisation]\nPolynomialDegree = 3\n" + key );
		text = replaceAll( text, "Prefix = \"limited-tokamak\"", "Prefix = \"" + name + "\"" );
		std::ofstream( name + ".toml" ) << text;
		Outcome out;
		out.text = driverLog( std::string( driver() ) + " " + name + ".toml " + extra + reproducibleFlag(),
		                      out.status );
		out.psiAxis = summaryPsiAxis( out.text );
		out.following = out.text.find( "MEQ: tau follows the reaction" ) != std::string::npos;
		out.saidDefault = out.text.find( "the host's default" ) != std::string::npos;
		std::remove( ( name + ".toml" ).c_str() );
		std::remove( ( name + ".nc" ).c_str() );
		return out;
	};
	Outcome const byDefault = solve( "driver-acceptance-tau-default", "", "" );
	Outcome const atTen = solve( "driver-acceptance-tau-ten", "TauFollowsReaction = 10.0\n", "" );
	Outcome const atEight = solve( "driver-acceptance-tau-eight", "TauFollowsReaction = 8.0\n", "" );
	Outcome const fixed = solve( "driver-acceptance-tau-fixed", "Tau = 1.0\n", "" );
	Outcome const device = solve( "driver-acceptance-tau-device", "", "--device debug" );
	std::printf( "\n  THE HOST'S DEFAULT TAU: psi_ax default %s, theta = 10 %s, theta = 8 %s, fixed tau = 1 %s, "
	             "--device debug %s\n", byDefault.psiAxis.c_str(), atTen.psiAxis.c_str(), atEight.psiAxis.c_str(),
	             fixed.psiAxis.c_str(), device.psiAxis.c_str() );
	for ( Outcome const *o : { &byDefault, &atTen, &atEight, &fixed, &device } )
		BOOST_TEST_REQUIRE( ( o->status == 0 && !o->psiAxis.empty() ), "a run exited " << o->status << ":\n" << o->text );
	BOOST_TEST( byDefault.following, "with no Tau key the host run did not take the following tau" );
	BOOST_TEST( byDefault.saidDefault, "the run did not say the following tau was the host's default" );
	BOOST_TEST( atTen.following );
	BOOST_TEST( !atTen.saidDefault, "the key at 10 was reported as the default" );
	BOOST_TEST( byDefault.psiAxis == atTen.psiAxis, "the default is not theta = 10" );
	BOOST_TEST( atEight.text.find( "max( tau_b, 8 " ) != std::string::npos, "the key at 8 was not read" );
	BOOST_TEST( atEight.psiAxis != atTen.psiAxis, "theta = 8 and 10 give one answer, so the case cannot see the margin" );
	BOOST_TEST( !fixed.following, "a fixed Tau in the file took the following tau" );
	BOOST_TEST( fixed.psiAxis != byDefault.psiAxis, "the following tau does not bind on this case" );
	BOOST_TEST( !device.following, "under --device the run took the following tau" );
}

/*
 * AN ANSWER PAST THE ELEMENT FOLD IS REFUSED, AND THE SAME RUNG ON THE
 * FOLLOWING TAU IS NOT. GF1's L1 k = 3 at the box default, tau0 = 3 on the
 * exact cut rule, converges to a spurious
 * equilibrium 6.1e-4 from the resolved answer, with an element past the fold
 * criterion (MEASUREMENTS.md M-560); the driver must exit 2 and write
 * nothing. TauFollowsReaction = 10 on the same rung reaches the resolved
 * answer, and the driver must accept it. Through the wrapper, since the case
 * carries [mesh.generate].
 */
BOOST_AUTO_TEST_CASE( theDriverRefusesAnAnswerPastTheElementFold )
{
	std::string const directory = "tools/geq-benchmark/cases/gf1/";
	std::ifstream in( sourcePath( directory + "meq.toml" ) );
	std::string const shipped( ( std::istreambuf_iterator<char>( in ) ), std::istreambuf_iterator<char>() );
	BOOST_TEST_REQUIRE( !shipped.empty() );
	std::string base = shipped;
	for ( char const *table : { "omega.dat", "T_electron.dat", "T_deuterium.dat", "T_carbon.dat",
	                            "n_electron.dat", "n_carbon.dat" } )
	{
		std::string const from = std::string( "\"" ) + table + "\"";
		BOOST_TEST_REQUIRE( base.find( from ) != std::string::npos, table );
		base = replaceAll( base, from, "\"" + sourcePath( directory + table ) + "\"" );
	}
	std::string const levels = replaceAll( base, "File = \"mirror-gf1.msh\"",
	                                       "File = \"driver-acceptance-fold.msh\"\nRefinementLevels = 1" );
	std::string const degree = replaceAll( levels, "PolynomialDegree = 2", "PolynomialDegree = 3" );
	BOOST_TEST_REQUIRE( degree != levels );

	auto runWith = [ & ]( std::string const &name, std::string const &stabilisation )
	{
		std::string text = replaceAll( degree, "Tau = 30.0", stabilisation );
		BOOST_TEST_REQUIRE( text != degree, "the [discretisation] Tau substitution matched nothing" );
		text = replaceAll( text, "Prefix = \"mirror-gf1\"", "Prefix = \"" + name + "\"" );
		{
			std::ofstream file( name + ".toml" );
			file << text;
		}
		std::string const command = std::string( wrapper() ) + " " + name + ".toml > " + name + ".log 2>&1";
		int const status = std::system( command.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	};

	int const folded = runWith( "driver-acceptance-fold", "Tau = 3.0" );
	BOOST_TEST( folded == 2, "GF1 L1 k = 3 at the box default exited " << folded << ": its answer has an "
	            "element past the fold criterion and is a spurious equilibrium (M-560), which the driver "
	            "must refuse with exit 2" );
	BOOST_TEST( !std::filesystem::exists( "driver-acceptance-fold.nc" ), "the refused answer was written" );

	int const following = runWith( "driver-acceptance-follow", "Tau = 3.0\nTauFollowsReaction = 10.0" );
	BOOST_TEST( following == 0, "the same rung on TauFollowsReaction = 10 exited " << following
	            << ": the refusal is broader than the fold" );
	for ( char const *stem : { "driver-acceptance-fold", "driver-acceptance-follow" } )
		for ( char const *suffix : { ".toml", ".nc", ".log" } )
			std::remove( ( std::string( stem ) + suffix ).c_str() );
}
