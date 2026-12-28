/*
 * THE `.nc` IS THE OUTPUT, AND THE OTHER FORMATS ARE MADE FROM IT.
 *
 * `meq` writes one file by default -- `<stem>.nc` -- because it carries the
 * whole discrete answer: the solve's mesh as MFEM's own text, every
 * coefficient of psi_h, q and psi*, and the boundary curve. `--gf`/`--vtk` (or
 * `[output] GridFunctions`/`VTK`) ask the run for the GLVis and ParaView files
 * as well, and `meq-convert` makes the same files from the `.nc` afterwards.
 * MEASUREMENTS.md M-297 is what that buys.
 *
 * WHAT HAS TO HOLD FOR THAT TO BE A REPRESENTATION AND NOT A LOSS, and each
 * case below is one clause:
 *
 *   * a default run writes the `.nc` and nothing else, and the `.nc` carries
 *     what the formats need;
 *   * the file's keys ask for the formats exactly as the flags do;
 *   * `meq-convert` on a run's own `.nc` writes BYTE FOR BYTE the files that
 *     run wrote -- the `.mesh`, the three `.gf`s and the VTK, bent onto Gamma
 *     -- on a curved case and on one with conductors;
 *   * the `.nc` restarts a run at its answer, from the solver's whole iterate.
 *
 * BYTES AND NOT A TOLERANCE, because nothing in the conversion should touch a
 * number: the mesh text is stored verbatim, the coefficients as doubles, and
 * the VTK stage is one library call both programs make. A tolerance would hide
 * the first defect that does touch one. THE COMPARISON IS OF ONE RUN WITH ITS
 * OWN `.nc` -- two runs are two solves, and threaded assembly makes those
 * differ in the last bits, which is the solve's business and not this file's.
 */

#define BOOST_TEST_MODULE OutputConversion
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include <sys/wait.h>

#include "SourceTree.hpp"
#include "convergence/ReproducibleTrace.hpp"
#include "convergence/RoundOffFloor.hpp"

namespace
{
	char const *driver() { return MEQ_DRIVER_PATH; }

	/// The driver in PARDISO's reproducible mode at the suite's N, for runs a
	/// case compares with another to the printed digit: threaded, PARDISO's
	/// bits move from run to run (ReproducibleTrace.hpp, M-620).
	std::string reproducibleDriver()
	{
		return std::string( driver() ) + " --trace-solver-reproducible "
		       + std::to_string( meq::tests::reproducibleTraceThreads );
	}
	char const *converter() { return MEQ_CONVERT_PATH; }

	std::string slurp( std::string const &path )
	{
		std::ifstream stream( path, std::ios::binary );
		return std::string( ( std::istreambuf_iterator<char>( stream ) ),
		                    std::istreambuf_iterator<char>() );
	}

	bool exists( std::string const &path ) { return std::filesystem::exists( path ); }

	/// A fresh directory under the build tree's working directory.
	std::string fresh( std::string const &name )
	{
		std::string const directory = "output-conversion/" + name;
		std::filesystem::remove_all( directory );
		std::filesystem::create_directories( directory );
		return directory;
	}

	/// Run @a command in @a directory, its output into @a directory/log.
	int runIn( std::string const &directory, std::string const &command )
	{
		std::string const line = "cd " + directory + " && " + command + " > log 2>&1";
		int const status = std::system( line.c_str() );
		return WIFEXITED( status ) ? WEXITSTATUS( status ) : -1;
	}

	std::string header( std::string const &nc )
	{
		std::string const scratch = nc + ".header";
		if ( std::system( ( "ncdump -h " + nc + " > " + scratch + " 2>&1" ).c_str() ) != 0 )
			return std::string();
		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );
		return text;
	}

	/// Every file the formats write for @a stem, relative to the run directory.
	std::vector<std::string> formatFiles( std::string const &stem )
	{
		return { stem + ".mesh", stem + "_psi.gf", stem + "_grad_psi.gf",
		         stem + "_psistar.gf", stem + "/" + stem + ".pvd",
		         stem + "/Cycle000000/data.pvtu", stem + "/Cycle000000/proc000000.vtu" };
	}

	/// The shipped @a example with its profile tables made absolute and
	/// @a edit applied, written into @a directory; the path of the copy.
	std::string variant( std::string const &directory, std::string const &example,
	                     std::string const &name,
	                     std::string ( *edit )( std::string const & ) )
	{
		std::string text = slurp( meq::test::sourcePath( "examples/" + example + ".toml" ) );
		std::string const examples = meq::test::sourcePath( "examples" ) + "/";
		text = std::regex_replace( text,
		                           std::regex( "(File = \")([^\"/]+\\.(dat|msh|mesh|gf)\")" ),
		                           "$1" + examples + "$2" );
		text = edit( text );
		std::string const path = directory + "/" + name + ".toml";
		std::ofstream( path ) << text;
		return name + ".toml";
	}

	/// The integer after "converged in " in a driver log, or -1.
	int newtonSteps( std::string const &log )
	{
		std::smatch match;
		if ( std::regex_search( log, match, std::regex( "converged in ([0-9]+) Newton" ) ) )
			return std::stoi( match[ 1 ] );
		return -1;
	}

	/// The residual history a driver log prints under "it  ||r||", in order.
	std::vector<double> newtonHistory( std::string const &log )
	{
		std::vector<double> out;
		std::size_t const at = log.find( "||r||/||r_0||" );
		if ( at == std::string::npos )
			return out;
		std::regex const row( "^ +[0-9]+ +([-+0-9.eE]+) +[-+0-9.eE]+" );
		std::istringstream in( log.substr( at ) );
		std::string line;
		std::getline( in, line );
		while ( std::getline( in, line ) )
		{
			std::smatch m;
			if ( !std::regex_search( line, m, row ) )
				break;
			out.push_back( std::stod( m[ 1 ] ) );
		}
		return out;
	}

	/// Newton steps over a whole run: the sum of the support sweeps' `its`
	/// where the run swept, which is what a restart is meant to save, and the
	/// single solve's count where it did not, plus the steps of a cold
	/// diverted solve's branch stage (solveChoosingBranch()), which can do all
	/// of the work and leave the answer's own solve none.
	int totalSteps( std::string const &log )
	{
		int branch = 0;
		std::smatch match;
		if ( std::regex_search( log, match, std::regex( "the branch stage took ([0-9]+) Newton steps" ) ) )
			branch = std::stoi( match[ 1 ] );
		std::size_t at = log.find( "sweep     its" );
		if ( at == std::string::npos )
			return branch + newtonSteps( log );
		int total = branch;
		std::regex const row( "^ {5}(\\d+) +(\\d+) " );
		std::istringstream in( log.substr( at ) );
		std::string line;
		std::getline( in, line );
		while ( std::getline( in, line ) )
		{
			std::smatch m;
			if ( !std::regex_search( line, m, row ) )
				break;
			total += std::stoi( m[ 2 ] );
		}
		return total;
	}

	/// Whether the driver under test is a single-precision build, from its own
	/// --version. A re-solve from another start lands within the format's
	/// floor of the first, and in single that floor is measured and not
	/// assumed to be double's (CLAUDE_DEVICE.md, The reds in single).
	bool singlePrecision()
	{
		std::string const scratch = "output-conversion-version.txt";
		if ( std::system( ( std::string( driver() ) + " --version > " + scratch ).c_str() ) != 0 )
			return false;
		bool const single = slurp( scratch ).find( ", single," ) != std::string::npos;
		std::remove( scratch.c_str() );
		return single;
	}

	/// The same psi_ax from a re-solve that does NOT start at the answer: the
	/// same printed digits in double, and in single within 1e-5 relative.
	/// Measured on MKL 2026.2 and 2026.1, the one such re-solve that moves is
	/// fixed-h-circular restarted from psi_h alone, its .gf, which takes a
	/// step and lands 3.5e-06 and 3.0e-06 from the first (30 and 25 eps); the
	/// axis on a mesh line moves by nothing. A restart AT the answer -- the
	/// .nc's whole state -- takes no step and is asserted to the digit, not
	/// through this.
	bool sameAxis( std::string const &a, std::string const &b )
	{
		if ( a.empty() || b.empty() )
			return a == b;
		if ( !singlePrecision() )
			return a == b;
		double const x = std::stod( a ), y = std::stod( b );
		return std::abs( x - y ) <= 1.0e-5*std::abs( y );
	}

	/// The plasma current as the driver prints it, or empty without one.
	std::string plasmaCurrentValue( std::string const &log )
	{
		std::smatch match;
		if ( std::regex_search( log, match, std::regex( "I_p = ([^ ]+) A against" ) ) )
			return match[ 1 ];
		return std::string();
	}

	/// How far the support loop's LAST sweep moved psi_ax, from the table
	/// the driver prints, or -1 for a run that did not sweep. The digits are
	/// the table's, which are psi_ax's own.
	double lastSweepMove( std::string const &log )
	{
		std::size_t const at = log.find( "sweep     its" );
		if ( at == std::string::npos )
			return -1.0;
		std::regex const row( "^ {5}\\d+ +\\d+ +([^ ]+) " );
		std::istringstream in( log.substr( at ) );
		std::string line;
		std::getline( in, line );
		std::vector<double> axes;
		while ( std::getline( in, line ) )
		{
			std::smatch m;
			if ( !std::regex_search( line, m, row ) )
				break;
			axes.push_back( std::stod( m[ 1 ] ) );
		}
		return axes.size() < 2 ? -1.0
		                       : std::abs( axes.back() - axes[ axes.size() - 2 ] );
	}

	/// The converged psi_ax as the driver prints it, without the constraint
	/// residual beside it: that is round-off, and differs with the start.
	std::string psiAxisValue( std::string const &log )
	{
		std::smatch match;
		if ( std::regex_search( log, match, std::regex( "psi_ax = ([^ ]+) Wb/rad" ) ) )
			return match[ 1 ];
		return std::string();
	}
}

// A DEFAULT RUN WRITES THE `.nc` AND NOTHING ELSE, AND THE `.nc` CARRIES WHAT
// THE OTHER FORMATS ARE MADE OF: the mesh, psi* beside psi_h and q, and the
// curve the VTK is bent onto. And it names no `mesh_file`, there being none.
BOOST_AUTO_TEST_CASE( theDefaultRunWritesTheNetCDFAndNothingElse )
{
	std::string const directory = fresh( "default" );
	BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " "
	                           + meq::test::sourcePath( "examples/miller-curved.toml" ) ) == 0 );

	BOOST_TEST_REQUIRE( exists( directory + "/miller-curved.nc" ) );
	for ( std::string const &file : formatFiles( "miller-curved" ) )
		BOOST_TEST( !exists( directory + "/" + file ),
		            file << " was written by a run that asked for no format beside the .nc" );

	std::string const text = header( directory + "/miller-curved.nc" );
	for ( char const *needed : { "string mesh ;", "double psi_coefficients(",
	                             "double flux_coefficients(", "double psistar_coefficients(",
	                             ":psistar_collection", ":shape_minor_radius" } )
		BOOST_TEST( text.find( needed ) != std::string::npos,
		            "the default .nc lacks " << needed
		            << ", which meq-convert and the restart need" );
	BOOST_TEST( text.find( ":mesh_file" ) == std::string::npos,
	            "the .nc names a mesh_file that no run wrote" );
}

// THE FILE ASKS FOR THE FORMATS EXACTLY AS THE COMMAND LINE DOES.
BOOST_AUTO_TEST_CASE( theConfigurationKeysAskForTheFormats )
{
	std::string const directory = fresh( "keys" );
	std::string const config = variant( directory, "miller-curved", "keys",
		[]( std::string const &text )
		{
			return std::regex_replace( text, std::regex( "\n\\[output\\]\n" ),
			                           "\n[output]\nGridFunctions = true\nVTK = true\n" );
		} );
	BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " " + config ) == 0,
	                    slurp( directory + "/log" ) );
	for ( std::string const &file : formatFiles( "miller-curved" ) )
		BOOST_TEST( exists( directory + "/" + file ),
		            file << " was not written under [output] GridFunctions and VTK" );
	BOOST_TEST( header( directory + "/miller-curved.nc" ).find( ":mesh_file" )
	            != std::string::npos,
	            "a run that wrote its .mesh does not name it in the .nc" );
}

// THE CONVERTER WRITES THE RUN'S OWN FILES, BYTE FOR BYTE. A curved case, whose
// VTK is bent onto Gamma from the curve the .nc records, and a case with
// conductors, whose VTK carries the element record's cells.
BOOST_AUTO_TEST_CASE( theConverterWritesTheRunsOwnFiles )
{
	for ( char const *example : { "miller-curved", "coils-rectangle" } )
	{
		std::string const stem = example;
		std::string const directory = fresh( "convert-" + stem );
		std::filesystem::create_directories( directory + "/converted" );
		BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " --gf --vtk "
		                           + meq::test::sourcePath( "examples/" + stem + ".toml" ) )
		                    == 0 );
		BOOST_TEST_REQUIRE( runIn( directory, std::string( converter() ) + " " + stem
		                           + ".nc --output converted/" + stem ) == 0,
		                    slurp( directory + "/log" ) );

		for ( std::string const &file : formatFiles( stem ) )
		{
			std::string const ran = directory + "/" + file;
			std::string const made = directory + "/converted/" + file;
			BOOST_TEST_REQUIRE( exists( ran ), ran << " was not written by --gf --vtk" );
			BOOST_TEST_REQUIRE( exists( made ), "meq-convert did not write " << file );
			BOOST_TEST( slurp( ran ) == slurp( made ),
			            "meq-convert's " << file << " is not the run's: the .nc does "
			            "not carry what that file holds, or the conversion touched a "
			            "number" );
		}
	}
}

// THE `.nc` RESTARTS A RUN AT ITS ANSWER. It carries the solver's whole
// iterate ( q, psi, psihat ), so a restart on the mesh it was solved on starts
// there: no Newton step, and the run that results writes the same psi_h and
// psi* to the byte. The `.gf` pair carries psi_h alone -- q is re-derived and
// psihat projected -- and still takes a step or two to the same answer, which
// is the control. On a non-linear case, so that a restart that is not exact
// costs iterations and shows. MEASUREMENTS.md M-298.
BOOST_AUTO_TEST_CASE( theNetCDFRestartsAtTheAnswer )
{
	std::string const directory = fresh( "restart" );
	BOOST_TEST_REQUIRE( runIn( directory, reproducibleDriver() + " --gf "
	                           + meq::test::sourcePath( "examples/fixed-h-circular.toml" ) )
	                    == 0 );
	std::string const original = slurp( directory + "/log" );
	int const cold = newtonSteps( original );
	BOOST_TEST_REQUIRE( cold > 0 );
	std::string const here = std::filesystem::absolute( directory ).string();

	static std::string guessBlock, prefix;
	auto restart = [ & ]( std::string const &name, std::string const &block )
	{
		guessBlock = block;
		prefix = name;
		std::string const config = variant( directory, "fixed-h-circular", name,
			[]( std::string const &text )
			{
				std::string out = std::regex_replace(
					text, std::regex( "\n\\[initialguess\\]\n(?:[A-Za-z]+ = [^\n]*\n)+" ), "\n" );
				out = std::regex_replace( out, std::regex( "\n\\[source\\]\n" ),
				                          "\n" + guessBlock + "\n[source]\n" );
				return std::regex_replace( out, std::regex( "Prefix = \"[^\"]*\"" ),
				                           "Prefix = \"" + prefix + "\"" );
			} );
		BOOST_TEST_REQUIRE( runIn( directory, reproducibleDriver() + " --gf " + config )
		                    == 0, slurp( directory + "/log" ) );
		return slurp( directory + "/log" );
	};

	std::string const fromNc = restart( "from-nc",
		"[initialguess]\nType = \"gridfunction\"\nFile = \"" + here
		+ "/fixed-h-circular.nc\"\n" );
	std::string const fromGf = restart( "from-gf",
		"[initialguess]\nType = \"gridfunction\"\nFile = \"" + here
		+ "/fixed-h-circular_psi.gf\"\nMeshFile = \"" + here
		+ "/fixed-h-circular.mesh\"\nContent = \"total\"\n" );

	BOOST_TEST( fromNc.find( "psi_ax starts at the file's" ) != std::string::npos,
	            "the .nc restart did not start psi_ax from the file's psi_axis" );
	BOOST_TEST( fromNc.find( "an exact restart" ) != std::string::npos,
	            "the .nc restart did not take the file's whole iterate:\n" << fromNc );
	BOOST_TEST( fromNc.find( "the inputs are the ones" ) != std::string::npos,
	            "the restart did not read its own inputs as the file's: the inputs' "
	            "fingerprint (MEASUREMENTS.md M-480):\n" << fromNc );
	BOOST_TEST( newtonSteps( fromNc ) == 0,
	            "a restart from the file's own iterate took " << newtonSteps( fromNc )
	            << " Newton steps; at the answer it takes none" );
	for ( char const *suffix : { "_psi.gf", "_grad_psi.gf", "_psistar.gf" } )
		BOOST_TEST( slurp( directory + "/from-nc" + suffix )
		            == slurp( directory + "/fixed-h-circular" + suffix ),
		            "the run restarted at the answer did not write the answer's "
		            << suffix );

	// The control: psi_h alone is a restart, and not an exact one.
	BOOST_TEST( newtonSteps( fromGf ) > 0 );
	BOOST_TEST( newtonSteps( fromGf ) < cold );
	BOOST_TEST( !psiAxisValue( fromNc ).empty() );
	BOOST_TEST( psiAxisValue( fromNc ) == psiAxisValue( original ) );
	BOOST_TEST( sameAxis( psiAxisValue( fromGf ), psiAxisValue( original ) ),
	            "the .gf restart reached psi_ax = " << psiAxisValue( fromGf )
	            << " where the run it came from reached " << psiAxisValue( original ) );
}

// AND THE REST OF THE STATE: a run whose only unknowns are the field, on the
// plain Newton path; a free-boundary run whose border carries psi_bnd and the
// I_p profile scale as well as psi_ax; and a diverted one, with an X-point and
// coils, whose first support sweep is seeded at the file's axis. MEASUREMENTS.md
// M-298.
//
// THE TWO THAT DO NOT SWEEP RESTART AT THEIR ANSWER, IN EITHER PRECISION: no
// Newton step, and the psi_ax and I_p the run that wrote the file printed, to
// the digit. That is what a whole state is. The stored iterate reads back at
// exactly the field residual the run ended on, 1.433e-07 on limited-tokamak
// in single, and every border row at the same value; what a restart can still
// get wrong is a border unknown the file holds and the solver is not given.
// The profile scale is the one measured: started at one rather than at the
// file's 1.0009 (GradShafranovSolver::setPlasmaCurrentScaleInitial()), the
// first field residual is 2.6e-05, the restart takes two steps, and psi_ax
// moves by 3.1e-05 and 5.6e-05 relative (MKL 2026.2, 2026.1) -- inside a
// 5e-05 band on one MKL and not the other, so no band is asserted here.
//
// THE DIVERTED ONE IS ONE MORE SUPPORT SWEEP, and is bounded by the loop's own
// convergence rather than by a tolerance. Its first sweep starts at the answer
// and takes no step; the second re-decides the support at the answer's labels,
// where the cold run's last sweep froze it at the sweep before's, so it is a
// different frozen problem and takes a step or two. It may move psi_ax by no
// more than the cold run's last sweep did, or than the 64 eps of |psi_ax| a
// solve stopped at its round-off floor is worth on this machine, whichever is
// larger: each sweep is one draw of that floor's noise (M-306), so the last
// sweep's move alone is a coin toss -- measured in single, the restart moved
// 3.8e-07 against a last sweep of 8.0e-08 and a 64 eps of 6.3e-07. In double
// the last sweep moved no printed digit, and nor does the restart.
/*
 * A WARM RESOLVE AFTER A SMALL TABLE STEP MOVES THE ANSWER LINEARLY IN THE
 * STEP, IN BOTH BUILDS. p' scaled by 1 + h, h = 1e-5 and 2e-5, each restarted
 * from the unscaled answer's .nc: the inputs differ from the ones the file's
 * state answers, so each takes a Newton step, psi_ax moves, and the two moves
 * are in the ratio 2. In single the round-off stop's gate is ten eps, 1.2e-6,
 * and a warm start under it took no step at all however far the input had
 * moved -- fixed-d-tcv's psi_ax kept its old value to every digit at
 * h = 1e-4, where double moves it 2e-5 -- and a rule that judged the step by
 * the merit put back the change at h = 1e-5, under twice single's floor
 * (MEASUREMENTS.md M-480). The inputs' fingerprint is what tells a changed
 * restart from an unchanged one, which theNetCDFRestartsAtTheAnswer asserts.
 */
BOOST_AUTO_TEST_CASE( aWarmResolveMovesTheAnswerLinearlyInATableStep )
{
	std::string const directory = fresh( "warm-step" );
	std::string const here = std::filesystem::absolute( directory ).string();
	BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " "
	                           + meq::test::sourcePath( "examples/fixed-h-circular.toml" ) )
	                    == 0, slurp( directory + "/log" ) );
	auto psiAxis = [ & ]( std::string const &stem )
	{
		std::smatch match;
		std::string const text = header( directory + "/" + stem + ".nc" );
		BOOST_TEST_REQUIRE( std::regex_search( text, match,
			std::regex( ":psi_axis = ([-+0-9.eE]+)" ) ), text );
		return std::stod( match[ 1 ] );
	};
	double const base = psiAxis( "fixed-h-circular" );

	static double scale;
	static std::string table, stem;
	auto resolve = [ & ]( double h )
	{
		// p' scaled by 1 + h: every column after the abscissa.
		std::istringstream in( slurp( meq::test::sourcePath(
			"examples/fixed-h-circular-pprime.dat" ) ) );
		std::ostringstream out;
		out.precision( 17 );
		for ( std::string line; std::getline( in, line ); )
		{
			std::istringstream fields( line );
			std::vector<double> values;
			for ( double v; fields >> v; )
				values.push_back( v );
			if ( line.empty() || line[ 0 ] == '#' || values.size() < 2 )
			{
				out << line << "\n";
				continue;
			}
			out << values[ 0 ];
			for ( std::size_t i = 1; i < values.size(); ++i )
				out << " " << values[ i ]*( 1.0 + h );
			out << "\n";
		}
		scale = h;
		stem = "warm-" + std::to_string( static_cast<int>( std::lround( h*1.0e6 ) ) );
		table = here + "/" + stem + "-pprime.dat";
		std::ofstream( table ) << out.str();
		std::string const config = variant( directory, "fixed-h-circular", stem,
			[]( std::string const &text )
			{
				std::string t = std::regex_replace( text,
					std::regex( "\nPPrimeFile = \"[^\"]*\"" ), "\nPPrimeFile = \"" + table + "\"" );
				t = std::regex_replace( t,
					std::regex( "\n\\[initialguess\\]\n(?:[A-Za-z]+ = [^\n]*\n)+" ), "\n" );
				t = std::regex_replace( t, std::regex( "\n\\[source\\]\n" ),
					"\n[initialguess]\nType = \"gridfunction\"\nFile = \""
					+ std::filesystem::absolute( "output-conversion/warm-step/fixed-h-circular.nc" ).string()
					+ "\"\n\n[source]\n" );
				return std::regex_replace( t, std::regex( "Prefix = \"[^\"]*\"" ),
				                           "Prefix = \"" + stem + "\"" );
			} );
		BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " " + config ) == 0,
		                    slurp( directory + "/log" ) );
		std::string const log = slurp( directory + "/log" );
		BOOST_TEST( log.find( "an exact restart" ) != std::string::npos, log );
		BOOST_TEST( log.find( "the inputs are not the ones" ) != std::string::npos,
		            "p' scaled by 1 + " << h << " was taken for the file's own inputs:\n" << log );
		BOOST_TEST( newtonSteps( log ) > 0,
		            "p' scaled by 1 + " << h << " and restarted from the unscaled answer took "
		            << newtonSteps( log ) << " Newton steps (MEASUREMENTS.md M-480):\n" << log );
		// AND THE FIRST STEP DOES NOT CRAWL: the answer's neighbour is inside
		// Newton's quadratic region, so the first step either is the last or
		// takes the residual down by Newton's factor. Decoupled from psi_ax
		// at iteration 0 it was cut to 1/256 and moved the residual by 1e-4
		// of itself (M-480, M-542). Halving is the line search's own test.
		std::vector<double> const history = newtonHistory( log );
		BOOST_TEST_REQUIRE( history.size() >= 2, log );
		BOOST_TEST( ( history.size() == 2 || history[ 1 ] < 0.5*history[ 0 ] ),
		            "p' scaled by 1 + " << h << ": the warm resolve's first step took the residual from "
		            << history[ 0 ] << " to " << history[ 1 ] << " and was not the last, a crawl "
		            "(MEASUREMENTS.md M-542):\n" << log );
		return psiAxis( stem ) - base;
	};
	double const one = resolve( 1.0e-5 );
	double const two = resolve( 2.0e-5 );
	std::printf( "  warm resolve after p' x ( 1 + h ): psi_ax %.12e; h = 1e-5 moves it %.6e, "
	             "2e-5 %.6e, ratio %.6f\n", base, one, two, two/one );
	// 1e-5 of p' moves this psi_ax by 2.6e-6 of itself; a resolve that kept
	// the old answer moves it by nothing.
	BOOST_TEST( std::abs( one ) > 1.0e-6*std::abs( base ),
	            "h = 1e-5 moved psi_ax by " << one << " of " << base );
	// Within 10%: a changed restart's first step from single's floor moves
	// psi_ax by about 1.5e-7 of itself, single's own distance from double's
	// answer here, and h = 1e-5 moves it 2.6e-6 (MEASUREMENTS.md M-480).
	BOOST_TEST( std::abs( two/one - 2.0 ) < 0.2,
	            "the warm resolve's move is not linear in the table step: " << two/one );
}

BOOST_AUTO_TEST_CASE( theRestartCarriesTheWholeState )
{
	struct Case { char const *example; int most; };
	for ( Case const &c : { Case{ "coils-rectangle", 0 }, Case{ "limited-tokamak", 0 },
	                        Case{ "diverted-tokamak-xpoint", 2 } } )
	{
		std::string const stem = c.example;
		std::string const directory = fresh( "state-" + stem );
		std::string const original = variant( directory, stem, "original",
			[]( std::string const &text ) { return text; } );
		BOOST_TEST_REQUIRE( runIn( directory, reproducibleDriver() + " " + original ) == 0,
		                    slurp( directory + "/log" ) );
		std::string const cold = slurp( directory + "/log" );
		std::string const here = std::filesystem::absolute( directory ).string();

		static std::string guessBlock;
		guessBlock = "[initialguess]\nType = \"gridfunction\"\nFile = \"" + here + "/"
		             + stem + ".nc\"\n";
		auto restartAs = [ & ]( std::string const &name,
		                        std::string ( *edit )( std::string const & ) )
		{
			static std::string prefix;
			prefix = name;
			static std::string ( *more )( std::string const & );
			more = edit;
			std::string const config = variant( directory, stem, name,
				[]( std::string const &text )
				{
					std::string out = std::regex_replace(
						text, std::regex( "\n\\[initialguess\\]\n(?:[A-Za-z]+ = [^\n]*\n)+" ), "\n" );
					out = std::regex_replace( out, std::regex( "\n\\[source\\]\n" ),
					                          "\n" + guessBlock + "\n[source]\n" );
					out = std::regex_replace( out, std::regex( "Prefix = \"[^\"]*\"" ),
					                          "Prefix = \"" + prefix + "\"" );
					return more( out );
				} );
			BOOST_TEST_REQUIRE( runIn( directory, reproducibleDriver() + " " + config ) == 0,
			                    slurp( directory + "/log" ) );
			return slurp( directory + "/log" );
		};
		std::string const warm = restartAs( "restarted",
			[]( std::string const &text ) { return text; } );

		BOOST_TEST( warm.find( "an exact restart" ) != std::string::npos,
		            stem << ": the restart did not take the whole iterate:\n" << warm );
		BOOST_TEST( totalSteps( warm ) <= c.most,
		            stem << ": restarted from its own answer it took " << totalSteps( warm )
		            << " Newton steps, against " << totalSteps( cold ) << " cold" );
		BOOST_TEST( totalSteps( warm ) < totalSteps( cold ) );
		// A restart at the answer that needs the retry rung has left the branch
		// on its first sweep: diverted-tokamak-xpoint did, when its first plasma
		// fill was seeded at a coil rather than at the file's axis.
		BOOST_TEST( warm.find( "Retrying" ) == std::string::npos,
		            stem << ": restarted at its own answer, the run needed the retry "
		            "rung:\n" << warm );

		double const sweepMove = lastSweepMove( cold );
		if ( sweepMove < 0.0 )
		{
			BOOST_TEST( psiAxisValue( warm ) == psiAxisValue( cold ),
			            stem << ": the restart reached psi_ax = " << psiAxisValue( warm )
			            << " where the run it came from reached " << psiAxisValue( cold ) );
			BOOST_TEST( plasmaCurrentValue( warm ) == plasmaCurrentValue( cold ),
			            stem << ": the restart reports I_p = " << plasmaCurrentValue( warm )
			            << " where the run it came from reported "
			            << plasmaCurrentValue( cold ) );
		}
		else
		{
			BOOST_TEST_REQUIRE( !psiAxisValue( warm ).empty() );
			double const moved = std::abs( std::stod( psiAxisValue( warm ) )
			                               - std::stod( psiAxisValue( cold ) ) );
			double const noise = meq::tests::scalarAgreementFloor(
				0.0, std::stod( psiAxisValue( cold ) ) );
			BOOST_TEST( moved <= std::max( sweepMove, noise ),
			            stem << ": the restart moved psi_ax by " << moved << " ( "
			            << psiAxisValue( cold ) << " -> " << psiAxisValue( warm )
			            << " ), more than the cold run's last support sweep did, "
			            << sweepMove << ", and more than 64 eps of it, " << noise );
		}

		/*
		 * AND AT ANOTHER CURRENT THE FILE IS NOT THE ANSWER. The field rows do
		 * not read the target, so a restart at the answer meets every one of
		 * them and only the current row can say the problem has changed --
		 * which it did not, at the first iterate, until it was evaluated there:
		 * limited-tokamak restarted at 3.3e5 A "converged in 0 Newton
		 * iterations" to the 3.0e5 equilibrium and reported I_p = 0. Measured
		 * since, 6 steps to 3.300000e+05 in single.
		 */
		if ( stem == "limited-tokamak" )
		{
			std::string const other = restartAs( "other-current",
				[]( std::string const &text )
				{
					return std::regex_replace( text, std::regex( "\nPlasmaCurrent = [^\n]*\n" ),
					                           "\nPlasmaCurrent = 3.3e5\n" );
				} );
			BOOST_TEST( other.find( "an exact restart" ) != std::string::npos, other );
			BOOST_TEST( newtonSteps( other ) > 0,
			            "restarted at another plasma current, the solve took no step:\n"
			            << other );
			BOOST_TEST_REQUIRE( !plasmaCurrentValue( other ).empty(), other );
			BOOST_TEST( std::abs( std::stod( plasmaCurrentValue( other ) ) - 3.3e5 )
			            <= 1.0e-5*3.3e5,
			            "restarted at 3.3e5 A, the solve reports I_p = "
			            << plasmaCurrentValue( other ) );
		}
	}
}

// AN AXIS ON A MESH LINE IS ONE POINT ON EVERY ROUTE. examples/rotating-
// normalised.toml is up-down symmetric on a box whose mesh has the line z = 0,
// so its axis sits on a face and q_h's jump gives it a twin in each neighbour,
// O( h^(k+1) ) apart in psi. The bordered solve's warm search, the sweep that
// reports the axis afterwards, and a restart's cold search must all name the
// same twin, or the equilibrium reported depends on where the solve started:
// it did, 2.7e-05 apart in psi_ax. MEASUREMENTS.md M-299.
BOOST_AUTO_TEST_CASE( anAxisOnAMeshLineIsOnePointOnEveryRoute )
{
	std::string const directory = fresh( "axis-on-a-line" );
	std::string const original = variant( directory, "rotating-normalised", "original",
		[]( std::string const &text ) { return text; } );
	BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " " + original ) == 0,
	                    slurp( directory + "/log" ) );
	std::string const cold = slurp( directory + "/log" );

	// The constrained psi_ax against the sweep's axis, as the run reports both.
	std::smatch reported;
	BOOST_TEST_REQUIRE( std::regex_search( cold, reported,
		std::regex( "the axis, as a zero of q_h: psi = ([^ ]+) at \\([^)]*\\), normalised flux ([0-9.]+)" ) ),
		cold );
	BOOST_TEST( sameAxis( reported[ 1 ].str(), psiAxisValue( cold ) ),
	            "the solve constrained psi_ax = " << psiAxisValue( cold ) << " and the "
	            "sweep finds the axis at psi = " << reported[ 1 ].str() << ": the two "
	            "routes took different twins of an axis on a mesh line" );
	BOOST_TEST( reported[ 2 ].str() == "1.0000" );
	BOOST_TEST( cold.find( "NO O-point was reachable" ) == std::string::npos );

	std::string const here = std::filesystem::absolute( directory ).string();
	static std::string guessBlock;
	guessBlock = "[initialguess]\nType = \"gridfunction\"\nFile = \"" + here
	             + "/rotating-normalised.nc\"\n";
	std::string const restarted = variant( directory, "rotating-normalised", "restarted",
		[]( std::string const &text )
		{
			std::string out = std::regex_replace( text, std::regex( "\n\\[source\\]\n" ),
			                                      "\n" + guessBlock + "\n[source]\n" );
			return std::regex_replace( out, std::regex( "Prefix = \"[^\"]*\"" ),
			                           "Prefix = \"restarted\"" );
		} );
	BOOST_TEST_REQUIRE( runIn( directory, std::string( driver() ) + " " + restarted ) == 0,
	                    slurp( directory + "/log" ) );
	std::string const warm = slurp( directory + "/log" );
	BOOST_TEST( newtonSteps( warm ) <= ( singlePrecision() ? 1 : 0 ),
	            "restarted at its own answer, the run took " << newtonSteps( warm )
	            << " Newton steps: its axis constraint is not the cold run's" );
	BOOST_TEST( sameAxis( psiAxisValue( warm ), psiAxisValue( cold ) ),
	            "restarted, psi_ax = " << psiAxisValue( warm ) << " against the cold "
	            "run's " << psiAxisValue( cold ) );
	// And a solve that converged at once still says where its axis is.
	BOOST_TEST( warm.find( "NO O-point was reachable" ) == std::string::npos,
	            "a solve converged on its first residual reports the nodal fallback:\n"
	            << warm );
}

/*
 * [discretisation] LabelReading THROUGH THE DRIVER, ON fixed-h-circular k = 2
 * AS SHIPPED (level 0, 1086 elements).
 *
 * Absent and "potential" are one discretisation: the same psi_axis to the bit
 * (17 significant digits, which round-trip a double), with label_reading =
 * "potential" in both files. "post-processed" reads the located axis's label
 * from psi* (GradShafranovSolver::LabelReading::PostProcessed): psi_axis
 * moves, toward the converged value -- MEQ's k = 5 level 3 on this file,
 * 6.354531983544490e-02 (MEASUREMENTS.md M-623), where the potential's label
 * reads -8.00e-05 relative at this level and psi*'s -2.04e-05 -- and the file
 * says how it was read. The console's line after the axis's prints psi* at the
 * zero of q_h beside psi_ax, which agree, where the axis line's psi_h does not.
 *
 * AND THE CHOICE IS AN INPUT OF THE FINGERPRINT. Restarted from the
 * post-processed file with the same key, the inputs are the file's; with the
 * key removed they are not, and the run takes the potential's answer.
 * A matched restart is not exact under the passes: it begins them from no
 * correction, and lands within round-off of the file's psi_axis rather than
 * on it, 3 ulp measured in double; the unmatched one lands 1 ulp from the
 * default's cold answer. 64 eps of psi_axis bounds both here, 1e-5 relative
 * in single, which is not measured.
 *
 * What this does NOT cover: a limited-at-point run's psi_bnd, [source.axis]
 * and a mirror's labels under the key, a q-driven or [inverse] run, an
 * adaptive one, and single precision's floor, none of which is measured here.
 */
BOOST_AUTO_TEST_CASE( aLabelReadFromPsiStarMovesPsiAxisAndTheDefaultDoesNot )
{
	std::string const directory = fresh( "label-reading" );
	std::string const here = std::filesystem::absolute( directory ).string();
	static std::string keyLine, guessBlock, prefix;
	auto solve = [ & ]( std::string const &name, std::string const &key, std::string const &guess )
	{
		keyLine = key;
		guessBlock = guess;
		prefix = name;
		std::string const config = variant( directory, "fixed-h-circular", name,
			[]( std::string const &text )
			{
				std::string const degree = "\n[discretisation]\nPolynomialDegree = 2\n";
				std::string out = text;
				std::size_t const at = out.find( degree );
				if ( at != std::string::npos )
					out.insert( at + degree.size(), keyLine );
				if ( !guessBlock.empty() )
					out = std::regex_replace( out,
						std::regex( "\n\\[initialguess\\]\n(?:[A-Za-z]+ = [^\n]*\n)+" ),
						"\n" + guessBlock );
				return std::regex_replace( out, std::regex( "Prefix = \"[^\"]*\"" ),
				                           "Prefix = \"" + prefix + "\"" );
			} );
		BOOST_TEST_REQUIRE( slurp( directory + "/" + config ).find( keyLine ) != std::string::npos,
		                    "the shipped file no longer opens [discretisation] with PolynomialDegree = 2" );
		BOOST_TEST_REQUIRE( runIn( directory, reproducibleDriver() + " " + config ) == 0,
		                    slurp( directory + "/log" ) );
		return slurp( directory + "/log" );
	};
	// One attribute's text from the header at 17 significant digits.
	auto attribute = [ & ]( std::string const &stem, std::string const &name )
	{
		std::string const nc = directory + "/" + stem + ".nc";
		std::string const scratch = nc + ".exact";
		if ( std::system( ( "ncdump -h -p 9,17 " + nc + " > " + scratch + " 2>&1" ).c_str() ) != 0 )
			return std::string();
		std::string const text = slurp( scratch );
		std::remove( scratch.c_str() );
		std::smatch m;
		if ( !std::regex_search( text, m, std::regex( "\n\t\t:" + name + " = \"?([^\";]*)\"? ;" ) ) )
			return std::string();
		return m[ 1 ].str();
	};

	std::string const absentLog = solve( "absent", "", "" );
	std::string const potentialLog = solve( "potential", "LabelReading = \"potential\"\n", "" );
	std::string const starLog = solve( "star", "LabelReading = \"post-processed\"\n", "" );

	std::string const absent = attribute( "absent", "psi_axis" );
	std::string const potential = attribute( "potential", "psi_axis" );
	std::string const star = attribute( "star", "psi_axis" );
	BOOST_TEST_REQUIRE( !absent.empty() );
	BOOST_TEST_REQUIRE( !star.empty() );
	BOOST_TEST( potential == absent, "LabelReading = \"potential\" gave psi_axis " << potential
	            << " where the default gave " << absent );
	BOOST_TEST( attribute( "absent", "label_reading" ) == "potential" );
	BOOST_TEST( attribute( "potential", "label_reading" ) == "potential" );
	BOOST_TEST( attribute( "absent", "label_reading_passes" ).empty() );
	BOOST_TEST( attribute( "star", "label_reading" ) == "post-processed" );
	int const passes = std::atoi( attribute( "star", "label_reading_passes" ).c_str() );
	BOOST_TEST( passes >= 2 );
	BOOST_TEST( passes <= 12 );
	BOOST_TEST( !attribute( "star", "axis_label_correction" ).empty() );

	double const converged = 6.354531983544490e-02;
	double const offError = ( std::stod( absent ) - converged )/converged;
	double const onError = ( std::stod( star ) - converged )/converged;
	std::printf( "\n  LabelReading on fixed-h-circular k = 2 level 0: psi_axis %s (potential, %+.3e) "
	             "against %s (post-processed, %+.3e, %d passes)\n",
	             absent.c_str(), offError, star.c_str(), onError, passes );
	BOOST_TEST( star != absent );
	BOOST_TEST( std::abs( onError ) < 0.5*std::abs( offError ),
	            "read from psi*, psi_axis is " << onError << " from the converged value, "
	            "and read from psi_h " << offError );

	// The console: psi* at the zero beside psi_ax, which agree; and the
	// default prints no such line.
	std::smatch line;
	BOOST_TEST_REQUIRE( std::regex_search( starLog, line, std::regex(
		"and psi\\* there, which LabelReading = \"post-processed\" reads the label from: "
		"psi = ([^ ,]+), psi_ax = ([^ ]+) \\(([0-9]+) passes\\)" ) ), starLog );
	BOOST_TEST( std::abs( std::stod( line[ 1 ] ) - std::stod( line[ 2 ] ) )
	            <= 1.5e-6*std::abs( std::stod( line[ 2 ] ) ) );
	BOOST_TEST( std::stoi( line[ 3 ] ) == passes );
	BOOST_TEST( absentLog.find( "and psi* there" ) == std::string::npos );
	BOOST_TEST( potentialLog.find( "and psi* there" ) == std::string::npos );

	// The restarts.
	std::string const fromStar = "[initialguess]\nType = \"gridfunction\"\nFile = \"" + here + "/star.nc\"\n";
	std::string const sameLog = solve( "same", "LabelReading = \"post-processed\"\n", fromStar );
	std::string const otherLog = solve( "other", "", fromStar );
	BOOST_TEST( sameLog.find( "the inputs are the ones" ) != std::string::npos,
	            "a restart at the same LabelReading did not read its inputs as the file's:\n" << sameLog );
	BOOST_TEST( otherLog.find( "the inputs are not the ones" ) != std::string::npos,
	            "a restart at another LabelReading read its inputs as the file's:\n" << otherLog );
	double const roundOff = ( singlePrecision() ? 1.0e-5 : 64.0*2.220446049250313e-16 )*std::stod( star );
	BOOST_TEST( std::abs( std::stod( attribute( "same", "psi_axis" ) ) - std::stod( star ) ) <= roundOff,
	            "restarted at the same LabelReading, psi_axis = " << attribute( "same", "psi_axis" )
	            << " against the file's " << star );
	BOOST_TEST( attribute( "other", "label_reading" ) == "potential" );
	BOOST_TEST( std::abs( std::stod( attribute( "other", "psi_axis" ) ) - std::stod( absent ) )
	            <= ( singlePrecision() ? 1.0e-5 : 64.0*2.220446049250313e-16 )*std::stod( absent ),
	            "restarted with the key removed, psi_axis = " << attribute( "other", "psi_axis" )
	            << " against the default's " << absent );
}

// AND THE CONVERTER REFUSES WHAT IT CANNOT READ, with meq's own exit codes.
BOOST_AUTO_TEST_CASE( theConverterRefusesWhatItCannotRead )
{
	std::string const directory = fresh( "refusals" );
	BOOST_TEST( runIn( directory, converter() ) == 1, "no file named is a usage error" );
	BOOST_TEST( runIn( directory, std::string( converter() ) + " absent.nc" ) == 3,
	            "an unreadable .nc is meq's exit 3" );
	BOOST_TEST( runIn( directory, std::string( converter() ) + " --nonsense x.nc" ) == 1 );
}
