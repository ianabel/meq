// ADAPTIVE-SESSION-PLAN.md AS-2: THE DRIVER'S ADAPTIVE LOOP STOPS ON
// [accuracy] Target, AND THE SERVED SLOTS MEET IT.
//
// With [accuracy] Target and no [adaptivity] TargetError the loop stops on
// E = max( the interior term, the label term ) at or below SessionMargin
// times Target (docs/adaptivity.rst, Adapting to [accuracy] Target), the
// interior term the root mean square of eta_K/|| B ||_K over the elements
// wholly inside the plasma and cut by no label, the one-shot marking off as
// by default. On `gf1-jump` (Gf1Jump.hpp), whose F jumps at both
// labels, through meq::Run at k = 3, PlasmaSize 0.1, five served lines at
// psi_N = 0, 1/4, 1/2, 3/4, 1 and 33 nodes each (MB-1's), every slot judged
// on its own scale (tools/adaptive-session/slots.py, ADAPTIVE-SESSION-PLAN.md
// section 1):
//
//   1. AT Target 1e-3 AND 1e-4 THE LOOP STOPS ON THE TARGET, not on
//      MaxIterations, and EVERY SERVED SLOT ON EVERY LINE MEETS THE TARGET
//      against the judge.
//   2. A LOOSER TARGET RUNS ON A COARSER MESH: the 1e-3 run has fewer
//      elements than the 1e-4 run.
//   3. OFF ITS DEFAULT MARGIN: SessionMargin 1/4 at Target 1e-3 stops on the
//      target and meets it, on at least as many elements as the default.
//   4. A SESSION ADAPTS AT ITS TARGET (AS-3): unchanged at or below Target,
//      the hysteresis above SessionMargin x Target included, and above it
//      adapted from the opening mesh to SessionMargin x Target, meeting
//      Target in every served slot against the judge.
//
// THE JUDGE is the same loop at Target 5e-5, whose served slots sit within
// 1.2e-5 of the loop at 2.5e-5 and of the 12-cycle TargetError run, and
// within 2.3e-5 of the independent 2 mm graded reference, which carries
// 3.5e-5 of its own in the outer midplane field (MEASUREMENTS.md M-682,
// M-685). Every run here meets its Target against the 2 mm reference too.
//
// WHAT IT DOES NOT COVER. k = 2; the jump cases' other forms (jump, the
// reduced-jump twin); the session's adapt (AS-3), which runs this loop from
// the opening mesh; the band's own cap on adapted meshes (M-683), which
// these runs reach and report; the gap of 3.6e-6 to 8.3e-6 in L_parallel
// and Z on every line between the adapted runs and the graded rungs
// (M-685), under a tenth of the tighter Target.

#define BOOST_TEST_MODULE AdaptiveTarget
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "Gf1Jump.hpp"
#include "SourceTree.hpp"

#include "meq/Dataset.hpp"
#include "meq/Run.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "AdaptiveTarget makes its mesh with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "adaptive-target-scratch";
	char const *const writer = "tests/convergence/AdaptiveTarget.cpp";
	char const *const mesh = "adaptive-target-gf1-jump.msh";
	int const degree = 3;
	/// The loop's cycles at most: past what the runs measured take, so that
	/// a run stopping on MaxIterations is a red, not a cap.
	int const cycleCap = 14;
	/// The judge's Target: see the header.
	double const judgeTarget = 5.0e-5;
	/// MB-1's served lines.
	std::vector<double> const lines = { 0.0, 0.25, 0.5, 0.75, 1.0 };

	void replace( std::string &text, std::string const &from, std::string const &to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the configuration has no " << from );
		text.replace( at, from.size(), to );
	}

	/// gf1-jump at degree 3, PlasmaSize 0.1, the loop stopping on Target
	/// @a target at SessionMargin @a margin (0: its default), the served
	/// lines MB-1's, and @a extra appended (a table of its own, such as
	/// [initialguess]).
	std::string configText( double target, double margin, std::string const &extra = {} )
	{
		std::string text = meq::test::gf1jump::configText( scratch, writer );
		replace( text, "File = \"mirror-gf1.msh\"", "File = \"" + std::string( mesh ) + "\"" );
		replace( text, "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( text, "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n"
		                                        "FluxSurfaces = true\nMirrorLineCount = 5\nMirrorNodeCount = 33\n" );
		char block[ 256 ];
		std::snprintf( block, sizeof block,
		               "\n[adaptivity]\nEnabled = true\nMaxIterations = %d\nStrategy = \"doerfler\"\nTheta = 0.6\n",
		               cycleCap );
		text += block;
		if ( margin > 0.0 )
		{
			std::snprintf( block, sizeof block, "SessionMargin = %.17g\n", margin );
			text += block;
		}
		std::snprintf( block, sizeof block, "\n[accuracy]\nTarget = %.17g\n", target );
		return text + block + extra;
	}

	/// One run: its mesh's size, how it stopped, and its served slots.
	struct Answer
	{
		std::string tag;
		int elements = 0;
		int cycles = 0;
		double interior = -1.0;
		double label = -1.0;
		std::string stop;
		meq::Run::MirrorSurfaces served;
	};

	double attribute( meq::Dataset const &data, char const *name )
	{
		meq::DatasetAttribute const *a = data.attribute( name );
		BOOST_TEST_REQUIRE( a != nullptr, "the file has no " << name );
		if ( auto const *whole = std::get_if<std::vector<int>>( &a->value ) )
			return whole->at( 0 );
		return std::get<std::vector<double>>( a->value ).at( 0 );
	}

	/// The case's electron and carbon densities times @a factor, as a session
	/// hands tables over: the cut tables' knots, in Psi.
	meq::ProfileTables densities( double factor )
	{
		meq::ProfileTables out;
		for ( auto const &[ slot, stem ] : { std::pair<char const *, char const *>{ "species.electron.Density",
		                                                                              "n_electron" },
		                                     std::pair<char const *, char const *>{ "species.carbon.Density",
		                                                                              "n_carbon" } } )
		{
			meq::ProfileTable table;
			table.abscissa = meq::ProfileAbscissa::Psi;
			for ( meq::Knot const &k : meq::test::gf1jump::cutKnotsOf( stem ) )
				table.knots.push_back( meq::Knot{ k.psi, factor*k.value, factor*k.derivative } );
			out[ slot ] = table;
		}
		return out;
	}

	/// gf1-jump solved, the loop stopping on Target @a target at margin
	/// @a margin, the densities @a profiles if given, @a extra appended to
	/// the configuration; @a tag names its files.
	std::unique_ptr<meq::Run> open( std::string const &tag, double target, double margin,
	                                meq::ProfileTables const &profiles = {}, std::string const &extra = {} )
	{
		std::filesystem::create_directories( scratch );
		std::string const text = configText( target, margin, extra );
		std::string const config = std::string( scratch ) + "/" + tag + ".toml";
		std::ofstream( config ) << text;
		// meq-run, every time: its stamp keeps a current mesh and remakes one
		// the configuration's mesh command no longer describes, which a file's
		// existence cannot say.
		{
			int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
			                                  + config + " > " + scratch + "/" + tag + "-mesh.log 2>&1" ).c_str() );
			BOOST_TEST_REQUIRE( status == 0, "meq-run did not make " << mesh << "; see " << scratch << "/" << tag
			                                 << "-mesh.log" );
		}
		meq::RunOptions options;
		options.configPath = config;
		options.configText = text;
		options.meshReady = true;
		options.profiles = profiles;
		options.version = "AdaptiveTarget";
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == 0, tag << " did not prepare" );
		BOOST_TEST_REQUIRE( run->solve() == 0, tag << " did not solve" );
		return run;
	}

	/// One run of the loop, as open(); @a name, if given, names its files in
	/// place of the target and margin.
	Answer solve( double target, double margin = 0.0, std::string const &name = {},
	              meq::ProfileTables const &profiles = {}, std::string const &extra = {} )
	{
		char tag[ 96 ];
		std::snprintf( tag, sizeof tag, "gf1-jump-k%d-T%g-m%g", degree, target, margin );
		if ( !name.empty() )
			std::snprintf( tag, sizeof tag, "%s", name.c_str() );
		std::unique_ptr<meq::Run> const opened = open( tag, target, margin, profiles, extra );
		meq::Run &run = *opened;
		std::string const stem = std::string( scratch ) + "/" + tag;
		BOOST_TEST_REQUIRE( run.writeRestart( stem ) == 0, tag << " did not write" );

		meq::Dataset const &data = *run.dataset();
		Answer out;
		out.tag = tag;
		out.elements = static_cast<int>( attribute( data, "elements" ) );
		out.cycles = static_cast<int>( attribute( data, "adaptive_cycles" ) );
		out.interior = attribute( data, "adaptive_interior_estimate" );
		out.label = attribute( data, "adaptive_label_estimate" );
		meq::DatasetAttribute const *stop = data.attribute( "adaptive_stop" );
		BOOST_TEST_REQUIRE( stop != nullptr );
		out.stop = std::get<std::string>( stop->value );
		out.served = run.mirrorSurfacesAt( lines, "psi_n", stem + "_surfaces.nc" );
		return out;
	}

	std::vector<double> const &column( std::vector<std::pair<std::string, std::vector<double>>> const &columns,
	                                   std::string const &name )
	{
		for ( auto const &c : columns )
			if ( c.first == name )
				return c.second;
		BOOST_TEST_REQUIRE( false, "no served column " << name );
		return columns.front().second;
	}

	/// The worst served slot of @a run against @a judge, every line, on
	/// slots.py's scales, and which slot and line.
	struct Worst
	{
		double error = 0.0;
		std::string slot;
		double psiN = -1.0;
	};

	Worst worst( Answer const &run, Answer const &judge )
	{
		Worst out;
		std::size_t const count = lines.size();
		for ( char const *name : { "R_mid", "V", "V_prime", "L_parallel", "L_parallel_lower", "L_parallel_upper",
		                           "R_max", "R_min", "B_midplane", "B_throat_lower", "B_throat_upper" } )
		{
			std::vector<double> const &a = column( run.served.lines, name );
			std::vector<double> const &b = column( judge.served.lines, name );
			double largest = 0.0;
			for ( double v : b )
				largest = std::max( largest, std::fabs( v ) );
			for ( std::size_t i = 0; i < count; ++i )
			{
				// V is zero on the inner line to its quadrature: read against
				// its largest there (slots.py).
				double const scale = std::fabs( b[ i ] ) > 1.0e-6*largest ? std::fabs( b[ i ] ) : largest;
				double const e = std::fabs( a[ i ] - b[ i ] )/scale;
				if ( e > out.error )
					out = { e, name, lines[ i ] };
			}
		}
		std::size_t const nodes = run.served.s.size();
		for ( char const *name : { "R", "Z", "B", "dR_dV" } )
		{
			std::vector<double> const &a = column( run.served.nodes, name );
			std::vector<double> const &b = column( judge.served.nodes, name );
			BOOST_TEST_REQUIRE( a.size() == count*nodes );
			BOOST_TEST_REQUIRE( b.size() == count*nodes );
			for ( std::size_t i = 0; i < count; ++i )
			{
				double scale = 0.0, gap = 0.0;
				for ( std::size_t j = 0; j < nodes; ++j )
				{
					scale = std::max( scale, std::fabs( b[ i*nodes + j ] ) );
					gap = std::max( gap, std::fabs( a[ i*nodes + j ] - b[ i*nodes + j ] ) );
				}
				if ( gap/scale > out.error )
					out = { gap/scale, name, lines[ i ] };
			}
		}
		return out;
	}
}

namespace
{
	/// The judge, solved once for every case below.
	Answer const &theJudge()
	{
		static Answer const judge = solve( judgeTarget );
		return judge;
	}

	using Outcome = meq::Run::AdaptReport::Outcome;

	/// R_mid on psi_N 1/4, served: where M-771's off-field band shows.
	double servedMidplaneRadius( Answer const &a )
	{
		return column( a.served.lines, "R_mid" )[ 1 ];
	}
}

/*
 * 1 TO 3 ABOVE.
 */
BOOST_AUTO_TEST_CASE( theLoopStopsOnTheTargetAndTheServedSlotsMeetIt )
{
	Answer const &judge = theJudge();
	BOOST_TEST_REQUIRE( judge.stop == "target" );
	BOOST_TEST_REQUIRE( judge.cycles < cycleCap, "the judge ran out of cycles above its target" );

	struct Row
	{
		double target;
		double margin;
	};
	std::vector<Answer> runs;
	std::printf( "\n  gf1-jump, k = %d, the loop stopping on Target; the judge at Target %g (%d elements, %d cycles)\n"
	             "     Target  margin  elements  cycles   interior  label term  worst served slot\n",
	             degree, judgeTarget, judge.elements, judge.cycles );
	for ( Row const row : { Row{ 1.0e-3, 0.0 }, Row{ 1.0e-4, 0.0 }, Row{ 1.0e-3, 0.25 } } )
	{
		Answer const a = solve( row.target, row.margin );
		Worst const w = worst( a, judge );
		double const margin = row.margin > 0.0 ? row.margin : 0.5;
		std::printf( "    %7.0e  %6.2f  %8d  %6d  %.3e  %.3e  %.2e %s on psi_N %g\n", row.target, margin, a.elements,
		             a.cycles, a.interior, a.label, w.error, w.slot.c_str(), w.psiN );
		BOOST_TEST( a.stop == "target" );
		BOOST_TEST( a.cycles < cycleCap, a.tag << " ran out of cycles above its target" );
		BOOST_TEST( std::max( a.interior, a.label ) <= margin*row.target,
		            a.tag << ": E = max( " << a.interior << ", " << a.label << " ) above its aim" );
		BOOST_TEST( w.error <= row.target, a.tag << ": " << w.slot << " on psi_N " << w.psiN << " is " << w.error
		            << " off the judge, above Target " << row.target );
		runs.push_back( a );
	}
	std::fflush( stdout );
	BOOST_TEST( runs[ 0 ].elements < runs[ 1 ].elements, "Target 1e-3 ran on " << runs[ 0 ].elements
	            << " elements, not fewer than Target 1e-4's " << runs[ 1 ].elements );
	BOOST_TEST( runs[ 2 ].elements >= runs[ 0 ].elements, "SessionMargin 1/4 ran on " << runs[ 2 ].elements
	            << " elements, fewer than the default margin's " << runs[ 0 ].elements );
}

/*
 * THE PROBE BEHIND sessionFactor: a session opened at the densities times f,
 * the loop stopping on Target 1e-3, and E on that mesh after a resolve at
 * each factor up to the case's own. Printed; run by name.
 */
BOOST_AUTO_TEST_CASE( probeTheSessionsFactor, *boost::unit_test::disabled() )
{
	for ( double f : { 0.25, 0.4, 0.5, 0.7 } )
	{
		auto run = open( "probe-session", 1.0e-3, 0.0, densities( f ) );
		meq::Run::AdaptReport const opened = run->adapt();
		std::printf( "\n  opened at x %.2f: E %.4e on %d elements\n", f, opened.estimateBefore, opened.elementsBefore );
		for ( double g : { 1.25*f, 1.6*f, 2.0*f, 1.0 } )
		{
			if ( g > 1.0 + 1.0e-12 )
				continue;
			BOOST_TEST_REQUIRE( run->resolve( densities( g ) ) == meq::Solved );
			meq::Run::AdaptReport const report = run->adapt();
			std::printf( "    resolved to x %.2f: E %.4e (%s)\n", g, report.estimateBefore,
			             report.outcome == Outcome::Adapted ? "adapted" : "unchanged" );
			if ( report.outcome == Outcome::Adapted )
				break;
		}
	}
}

/*
 * 4. A SESSION ADAPTS AT ITS TARGET AND MEETS IT (ADAPTIVE-SESSION-PLAN.md
 * AS-3, section 2.1): a session opened at the densities times sessionFactor,
 * the loop stopping on Target 1e-3, then resolved on its own mesh.
 *   - At or below Target an adapt changes nothing, BETWEEN SessionMargin x
 *     Target AND Target INCLUDED (the hysteresis): at the densities times
 *     hysteresisFactor, E sits there.
 *   - Above it, at the case's own densities, the adapt runs the loop from the
 *     opening mesh to SessionMargin x Target, the next generation at the same
 *     inputs, and every served slot meets Target against the judge, which
 *     solved those inputs on its own.
 * probeTheSessionsFactor measures both factors on the plane ends (M-691):
 * opened at 0.25, E 3.50e-4 on the opened mesh, 6.95e-4 at 0.5 and 1.36e-3
 * at the case's own. Opened at 0.4 the mesh is good enough that E reaches
 * only 8.94e-4 at the case's own, under Target, and nothing adapts
 * (MEASUREMENTS.md M-771).
 *
 * THE JUDGE, the cold one: the session's slots are within Target of the
 * equilibrium a cold solve of the same inputs finds. Here the session's band
 * at half the densities, Newton-Krylov from the opening band, converges 0.10
 * of its extent off its own field and is solved again from the rays
 * (meq::Run's band-off-field check); without that check this fails, by 0.29
 * in dR_dV (MEASUREMENTS.md M-771). Which of the two it was -- served lines
 * off the session's own field, or a session on another equilibrium -- is
 * theWarmJudgeSaysWhich's, run by name.
 */
namespace
{
	double const sessionTarget = 1.0e-3;

	/// The session of case 4, adapted at its own densities, its slots served
	/// and its .nc written to scratch/session.
	Answer adaptedSession()
	{
		double const target = sessionTarget;
		double const sessionFactor = 0.25;
		double const hysteresisFactor = 0.5;
		double const aim = 0.5*target;

		auto run = open( "session", target, 0.0, densities( sessionFactor ) );
		meq::Run::AdaptReport const opened = run->adapt();
		BOOST_TEST_REQUIRE( ( opened.outcome == Outcome::Unchanged ), "E " << opened.estimateBefore << ": "
		                    << opened.reason );
		BOOST_TEST( opened.target == target );
		BOOST_TEST( opened.aim == aim );
		BOOST_TEST( opened.estimateBefore <= aim, "the opening solve stopped above its aim" );

		BOOST_TEST_REQUIRE( run->resolve( densities( hysteresisFactor ) ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const between = run->snapshot();
		meq::Run::AdaptReport const kept = run->adapt();
		BOOST_TEST( ( kept.outcome == Outcome::Unchanged ), "E " << kept.estimateBefore << " between the aim and "
		            "Target moved the mesh: " << kept.reason );
		BOOST_TEST( kept.estimateBefore > aim, "the hysteresis case's E " << kept.estimateBefore
		            << " is not above the aim: re-measure hysteresisFactor" );
		BOOST_TEST( kept.estimateBefore <= target );
		BOOST_TEST( run->snapshot() == between );

		BOOST_TEST_REQUIRE( run->resolve( densities( 1.0 ) ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const before = run->snapshot();
		meq::Run::AdaptReport const report = run->adapt();
		std::printf( "\n  a session's adapt at Target %g: E %.3e -> %.3e (aim %.3e), %d -> %d elements in %d cycles\n",
		             target, report.estimateBefore, report.estimateAfter, report.aim, report.elementsBefore,
		             report.elementsAfter, report.cycles );
		BOOST_TEST_REQUIRE( ( report.outcome == Outcome::Adapted ), "E " << report.estimateBefore << ": "
		                    << report.reason );
		BOOST_TEST( report.estimateBefore > target );
		BOOST_TEST( report.estimateAfter <= aim );
		BOOST_TEST( run->generation() == 1u );
		BOOST_TEST( run->snapshot()->inputFingerprint == before->inputFingerprint, "the adapt changed the inputs" );

		Answer adapted;
		adapted.served = run->mirrorSurfacesAt( lines, "psi_n", std::string( scratch ) + "/session_surfaces.nc" );
		BOOST_TEST_REQUIRE( run->writeRestart( std::string( scratch ) + "/session" ) == 0, "the session did not write" );
		return adapted;
	}
}

BOOST_AUTO_TEST_CASE( aSessionAdaptsAtItsTargetAndMeetsIt )
{
	double const target = sessionTarget;
	Answer const &judge = theJudge();
	Answer const adapted = adaptedSession();
	std::printf( "  R_mid on psi_N 0.25: session %.6f, judge %.6f\n", servedMidplaneRadius( adapted ),
	             servedMidplaneRadius( judge ) );
	Worst const w = worst( adapted, judge );
	std::printf( "  its worst served slot against the judge: %.2e %s on psi_N %g\n", w.error, w.slot.c_str(),
	             w.psiN );
	BOOST_TEST( w.error <= target, w.slot << " on psi_N " << w.psiN << " is " << w.error << " off the judge, "
	            "above Target " << target << ": a served band off its field, or the session on another equilibrium; "
	            "theWarmJudgeSaysWhich tells them apart (MEASUREMENTS.md M-771)" );
}

/*
 * WHICH, IF case 4 IS RED. THE WARM JUDGE, the judge's own loop at its Target
 * from the session's answer ([initialguess] from the session's .nc: an exact
 * restart on the session's mesh, refined from there): the slots are within
 * Target of the equilibrium the session holds, wherever its state came from.
 * Within it while case 4 is red, the session is on another equilibrium than
 * the cold solve's; off it, its served lines are off its own field. Printed
 * beside the cold judge; run by name.
 */
BOOST_AUTO_TEST_CASE( theWarmJudgeSaysWhich, *boost::unit_test::disabled() )
{
	double const target = sessionTarget;
	Answer const &judge = theJudge();
	Answer const adapted = adaptedSession();

	// The warm judge: the judge's loop from the session's answer. The run
	// is handed its configuration as text with no baseDirectory, so the
	// path is the working directory's, as the mesh's is.
	Answer const warm = solve( judgeTarget, 0.0, "warm-judge", densities( 1.0 ),
	                           "\n[initialguess]\nType = \"gridfunction\"\nFile = \"" + std::string( scratch )
	                           + "/session.nc\"\n" );
	std::printf( "  the warm judge at Target %g: %d elements, %d cycles, stopped on %s\n"
	             "  R_mid on psi_N 0.25: session %.6f, warm judge %.6f, cold judge %.6f\n",
	             judgeTarget, warm.elements, warm.cycles, warm.stop.c_str(), servedMidplaneRadius( adapted ), servedMidplaneRadius( warm ),
	             servedMidplaneRadius( judge ) );
	BOOST_TEST( warm.stop == "target" );
	BOOST_TEST( warm.cycles < cycleCap, "the warm judge ran out of cycles above its target" );

	Worst const accuracy = worst( adapted, warm );
	std::printf( "  its worst served slot against the warm judge: %.2e %s on psi_N %g\n", accuracy.error,
	             accuracy.slot.c_str(), accuracy.psiN );
	BOOST_TEST( accuracy.error <= target, accuracy.slot << " on psi_N " << accuracy.psiN << " is " << accuracy.error
	            << " off the warm judge, above Target " << target
	            << ": the session's served lines are not its own field's (M-771)" );

	Worst const w = worst( adapted, judge );
	std::printf( "  its worst served slot against the cold judge: %.2e %s on psi_N %g\n", w.error, w.slot.c_str(),
	             w.psiN );
	BOOST_TEST( w.error <= target, w.slot << " on psi_N " << w.psiN << " is " << w.error << " off the cold judge, "
	            "above Target " << target << ": a served band off its field, if the warm judge is off too (MEASUREMENTS.md "
	            "M-771)" );
}
