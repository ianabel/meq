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
	/// lines MB-1's.
	std::string configText( double target, double margin )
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
		return text + block;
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

	Answer solve( double target, double margin = 0.0 )
	{
		std::filesystem::create_directories( scratch );
		char tag[ 96 ];
		std::snprintf( tag, sizeof tag, "gf1-jump-k%d-T%g-m%g", degree, target, margin );
		std::string const text = configText( target, margin );
		std::string const config = std::string( scratch ) + "/" + tag + ".toml";
		std::ofstream( config ) << text;
		if ( !std::filesystem::exists( mesh ) )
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
		options.version = "AdaptiveTarget";
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0, tag << " did not prepare" );
		BOOST_TEST_REQUIRE( run.solve() == 0, tag << " did not solve" );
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

/*
 * 1 TO 3 ABOVE.
 */
BOOST_AUTO_TEST_CASE( theLoopStopsOnTheTargetAndTheServedSlotsMeetIt )
{
	Answer const judge = solve( judgeTarget );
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
