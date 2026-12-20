// SMOOTH-LABEL-EXTENSION-PLAN.md SL-1: THE FIELD AT A MIRROR'S LABELS
// CONVERGES AT THE EXTENSION'S RATE WHERE F WOULD JUMP THERE.
//
// The case is `gf1-jump` (tools/mirror-band/mb1.py): GF1
// (tools/geq-benchmark/cases/gf1, three species in the midplane gauge) with
// every table cut to Psi in [ 0.08, 0.92 ] and stretched to [ 0, 1 ], so that
// every density, temperature and omega stands sloped at both labels and F
// jumps there. Without the extension B converges in the elements a label cuts
// at O(h) whatever the degree (M-636). With [source.extension] Type =
// "smooth" at LabelOrder = 1 the profiles continue past the labels to zero,
// C^1 across them, so F, which carries their slopes, no longer jumps there
// (it is C^0), and the field at the inner label converges at the
// design min( k + 1, l + 1 ) = 2 once h is under half the extension's width
// there (MEASUREMENTS.md M-669, M-670).
//
// THE RUNGS' INNER WIDTH IS SET, InnerWidthFraction = 0.6, because a rate
// needs h below the ramp it reads. A ramp ends near its own slope's width,
// smoothly capped at InnerWidthFraction times the vacuum's room past the
// inner label (SMOOTH-LABEL-EXTENSION-PLAN.md section 2). At the default
// third the cap takes gf1-jump's inner ramp to 0.027 in Psi, unresolved on
// every rung this test can afford, and its ratios read 3.7 and then 1.6; at
// 0.6 the ramp is its slope's, near 0.043, and they read 6.4 and then 9.5
// (M-670). The default's convergence at the labels is a matter of
// resolution, for adaptivity there (TODO, Adaptivity at a mirror's labels).
// The table handed in, below, runs at the default.
//
// THE RUNGS' MESHES ARE THEIR OWN MIRROR IMAGES, [mesh.generate] Symmetric =
// true. GF1 is up-down symmetric, so the field's part odd in z is the
// triangulation's error alone, and an asymmetric triangulation converges it
// unevenly from one mesh realisation to the next: on the plane ends the
// inner label's even part reads 6.4 and then 5.3, its odd part 4.6 and then
// 2.7 (MEASUREMENTS.md M-769). A symmetric mesh has no odd part to scatter.
//
// THE MEASURE needs no reference: the four rungs' B at fixed points in a
// strip of the finest rung's Psi, the three successive differences' largest
// against the strip's largest |B|, and their two ratios, 4 at rate 2, BOTH
// asserted: a steady rate. One ratio does not separate the extension from
// the jump on these rungs: on the cut rule without the extension the inner
// label's ratios are 2.0 and then 7.4 (MEASUREMENTS.md M-670). The points
// are a fixed (R, z) lattice, |z| <= 1 to keep the throat's own cut out.
//
// WHAT IT DOES NOT COVER. The outer label's extension is 6.4 mm at the
// midplane, under h/2 on no rung this test can afford, so the outer label is
// printed and not asserted: the user's accepted cost (the plan's decision 2).
// The ratios are read on the fixed rule at 2k + 4, the one the extension
// runs on (QuadratureExtraOrder's default; SL-2 is not built), and its
// quadrature across the extension's kinks is of
// the discretisation's size on these rungs (M-670): they are the rule's and
// the discretisation's together. Two ratios do not show the asymptotic rate.

#define BOOST_TEST_MODULE MirrorLabelExtension
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "SourceTree.hpp"

#include "meq/Accuracy.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/Profiles.hpp"
#include "meq/Run.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "MirrorLabelExtension makes its meshes with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "label-extension-scratch";
	char const *const caseDirectory = "tools/geq-benchmark/cases/gf1";
	char const *const tables[] = { "n_electron", "n_carbon", "T_electron", "T_deuterium", "T_carbon", "omega" };
	/// mb1.py's cut: Psi in [ alpha, 1 - alpha ] stretched to [ 0, 1 ].
	double const alpha = 0.08;
	int const cutKnots = 1025;
	int const degree = 3;
	std::array<double, 4> const plasmaSizes = { 0.1, 0.05, 0.025, 0.0125 };
	double const stripHalfWidth = 0.002;
	/// The ladders' InnerWidthFraction: a ramp the rungs resolve (above).
	double const rateInnerWidthFraction = 0.6;

	/// The case's table @a stem cut and stretched as mb1.py cuts it, the
	/// table's own cubic Hermite interpolant read at 1025 uniform knots.
	std::vector<meq::Knot> cutKnotsOf( std::string const &stem )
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

	/// cutKnotsOf( @a stem ) written into the scratch directory; its
	/// absolute path.
	std::string cutTable( std::string const &stem )
	{
		std::string const path = std::filesystem::absolute( std::string( scratch ) + "/" + stem + ".dat" ).string();
		std::ofstream out( path );
		out << "# " << stem << " of GF1 cut to [ " << alpha << ", " << 1.0 - alpha
		    << " ] and stretched: tests/convergence/MirrorLabelExtension.cpp\n";
		char buffer[ 96 ];
		for ( meq::Knot const &k : cutKnotsOf( stem ) )
		{
			std::snprintf( buffer, sizeof buffer, "%.17e %.17e %.17e\n", k.psi, k.value, k.derivative );
			out << buffer;
		}
		return path;
	}

	/// The arms: the extension at LabelOrder 1 on the fixed rule, the one it
	/// runs on; without it on the fixed rule, one thing apart; and
	/// without it on the exact cut rule, the box's default.
	enum class Arm
	{
		Extended,
		ExtendedThird,
		FixedRule,
		CutRule
	};

	/// gf1-jump's configuration at @a plasmaSize, k = 3, its mesh @a mesh, as
	/// @a arm has it; an extended arm at @a innerWidthFraction where given,
	/// the default otherwise.
	std::string configText( double plasmaSize, std::string const &mesh, Arm arm,
	                        std::optional<double> innerWidthFraction )
	{
		std::string text = meq::test::shippedConfig( std::string( caseDirectory ) + "/meq.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		for ( char const *stem : tables )
		{
			std::string const name = std::string( stem ) + ".dat\"";
			std::size_t const at = text.find( name );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration names no " << name );
			std::size_t const open = text.rfind( '"', at );
			text.replace( open + 1, at + name.size() - 1 - ( open + 1 ), cutTable( stem ) );
		}
		replace( "File = \"mirror-gf1.msh\"", "File = \"" + mesh + "\"" );
		char size[ 64 ];
		std::snprintf( size, sizeof size, "PlasmaSize = %.17g\n", plasmaSize );
		replace( "PlasmaSize = 0.1\n", size );
		// Each rung's mesh its own mirror image (MEASUREMENTS.md M-769).
		replace( "AlignPlasma = true\n", "AlignPlasma = true\nSymmetric = true\n" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\nCutRule = "
		                                         + ( arm == Arm::CutRule ? "true" : "false" ) + "\n" );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n" );
		if ( arm == Arm::Extended || arm == Arm::ExtendedThird )
		{
			text += std::string( "\n[source.extension]\nType = \"smooth\"\nLabelOrder = " )
			        + ( arm == Arm::Extended ? "1" : "3" ) + "\n";
			if ( innerWidthFraction )
			{
				char fraction[ 64 ];
				std::snprintf( fraction, sizeof fraction, "InnerWidthFraction = %.17g\n", *innerWidthFraction );
				text += fraction;
			}
		}
		return text;
	}

	struct Rung
	{
		meq::Run::Samples field;
		double psiInner = 0.0, psiBoundary = 0.0, upper = 1.0;
		int newton = 0;
	};

	/// The lattice B is read at: R in [ 0.002, 0.5 ] every 0.5 mm, z in
	/// [ -1, 1 ] every 0.05 m.
	void lattice( std::vector<double> &radius, std::vector<double> &z )
	{
		for ( int j = 0; j <= 40; ++j )
			for ( int i = 0; i <= 996; ++i )
			{
				radius.push_back( 0.002 + 0.0005*i );
				z.push_back( -1.0 + 0.05*j );
			}
	}

	char const *armName( Arm arm )
	{
		return arm == Arm::Extended ? "extended" : arm == Arm::ExtendedThird ? "extended3"
		       : arm == Arm::FixedRule ? "fixed" : "cut";
	}

	/// The run's options at @a plasmaSize as @a arm has it, its mesh made
	/// by meq-run every time: its stamp keeps a current mesh and remakes one
	/// the configuration's mesh command no longer describes, which a file's
	/// existence cannot say.
	meq::RunOptions rungOptions( double plasmaSize, Arm arm, std::string const &tag,
	                             std::optional<double> innerWidthFraction )
	{
		std::string const mesh = std::string( "gf1-jump-h" ) + std::to_string( plasmaSize ) + ".msh";
		std::string const text = configText( plasmaSize, mesh, arm, innerWidthFraction );
		std::string const config = std::string( scratch ) + "/" + tag + ".toml";
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/" + tag + "-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make " << mesh << "; see " << scratch << "/" << tag
		                                 << "-mesh.log" );
		meq::RunOptions options;
		options.configPath = config;
		options.configText = text;
		options.meshReady = true;
		options.version = "MirrorLabelExtension";
		return options;
	}

	Rung solveRung( double plasmaSize, Arm arm, std::optional<int> extraOrder = std::nullopt )
	{
		char tag[ 64 ];
		std::snprintf( tag, sizeof tag, "%s-h%g-q%d", armName( arm ), plasmaSize, extraOrder.value_or( -1 ) );
		meq::RunOptions options = rungOptions( plasmaSize, arm, tag, rateInnerWidthFraction );
		options.sourceQuadratureExtraOrder = extraOrder;
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0, tag << " did not prepare" );
		BOOST_TEST_REQUIRE( run.solve() == 0, tag << " did not solve" );
		Rung out;
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run.snapshot();
		out.psiInner = state->psiInner;
		out.psiBoundary = state->psiBoundary;
		out.newton = state->newtonIterations;
		std::vector<double> radius, z;
		lattice( radius, z );
		out.field = run.sampleAt( radius, z );
		return out;
	}

	/// The largest |B_a - B_b| in the strip |Psi - centre| < stripHalfWidth
	/// of @a b, against the strip's largest |B| there.
	double difference( Rung const &a, Rung const &b, double centre )
	{
		double const span = b.psiInner - b.psiBoundary;
		double worst = 0.0, scale = 0.0;
		int points = 0;
		for ( std::size_t i = 0; i < b.field.psi.size(); ++i )
		{
			if ( !( a.field.inside[ i ] && b.field.inside[ i ] && !a.field.extrapolated[ i ]
			        && !b.field.extrapolated[ i ] && std::isfinite( a.field.bR[ i ] ) && std::isfinite( b.field.bR[ i ] ) )
			     || !( std::fabs( ( b.field.psi[ i ] - b.psiBoundary )/span - centre ) < stripHalfWidth ) )
				continue;
			++points;
			scale = std::max( scale, std::hypot( b.field.bR[ i ], b.field.bZ[ i ] ) );
			worst = std::max( worst, std::hypot( a.field.bR[ i ] - b.field.bR[ i ], a.field.bZ[ i ] - b.field.bZ[ i ] ) );
		}
		BOOST_TEST_REQUIRE( points > 10, "the strip at Psi = " << centre << " holds " << points << " points" );
		return worst/scale;
	}

	/// The successive differences of B in the strip |Psi - centre| <
	/// stripHalfWidth of the finest rung, each against the strip's largest
	/// |B| there.
	std::array<double, 3> successive( std::array<Rung, 4> const &rungs, double centre, int &points )
	{
		Rung const &fine = rungs.back();
		double const span = fine.psiInner - fine.psiBoundary;
		std::array<double, 3> worst{ 0.0, 0.0, 0.0 };
		double scale = 0.0;
		points = 0;
		for ( std::size_t i = 0; i < fine.field.psi.size(); ++i )
		{
			bool usable = true;
			for ( Rung const &r : rungs )
				usable = usable && r.field.inside[ i ] && !r.field.extrapolated[ i ] && std::isfinite( r.field.bR[ i ] );
			if ( !usable || !( std::fabs( ( fine.field.psi[ i ] - fine.psiBoundary )/span - centre ) < stripHalfWidth ) )
				continue;
			++points;
			scale = std::max( scale, std::hypot( fine.field.bR[ i ], fine.field.bZ[ i ] ) );
			for ( std::size_t d = 0; d < worst.size(); ++d )
				worst[ d ] = std::max( worst[ d ], std::hypot( rungs[ d ].field.bR[ i ] - rungs[ d + 1 ].field.bR[ i ],
				                                               rungs[ d ].field.bZ[ i ] - rungs[ d + 1 ].field.bZ[ i ] ) );
		}
		BOOST_TEST_REQUIRE( points > 10, "the strip at Psi = " << centre << " holds " << points << " points" );
		return { worst[ 0 ]/scale, worst[ 1 ]/scale, worst[ 2 ]/scale };
	}

	/// The ladder with or without the extension; the inner label's two
	/// ratios.
	std::array<double, 2> ladder( Arm arm )
	{
		std::filesystem::create_directories( scratch );
		std::array<Rung, 4> rungs;
		for ( std::size_t r = 0; r < plasmaSizes.size(); ++r )
			rungs[ r ] = solveRung( plasmaSizes[ r ], arm );
		std::printf( "\n  gf1-jump at k = %d, PlasmaSize %g to %g, %s: B's successive differences against the "
		             "strip's |B| (Newton %d, %d, %d, %d)\n", degree, plasmaSizes.front(), plasmaSizes.back(),
		             arm == Arm::Extended ? "the extension at LabelOrder 1, InnerWidthFraction 0.6, on the fixed rule"
		             : arm == Arm::FixedRule ? "no extension, the fixed rule" : "no extension, the cut rule",
		             rungs[ 0 ].newton,
		             rungs[ 1 ].newton, rungs[ 2 ].newton, rungs[ 3 ].newton );
		std::array<double, 2> inner{ 0.0, 0.0 };
		for ( double centre : { 0.0, 0.01, 0.5, 0.99, 1.0 } )
		{
			int points = 0;
			std::array<double, 3> const d = successive( rungs, centre, points );
			std::printf( "    Psi = %-5g %10.2e %10.2e %10.2e   ratios %6.2f %6.2f   (%d points)\n", centre, d[ 0 ],
			             d[ 1 ], d[ 2 ], d[ 0 ]/d[ 1 ], d[ 1 ]/d[ 2 ], points );
			if ( centre == 1.0 )
				inner = { d[ 0 ]/d[ 1 ], d[ 1 ]/d[ 2 ] };
		}
		std::fflush( stdout );
		return inner;
	}
}

/*
 * THE INNER LABEL AT THE EXTENSION'S RATE. Design 4 a halving (rate 2);
 * asserted at 3, a rate of 1.58, above the jump's O(h), 2 a halving.
 */
BOOST_AUTO_TEST_CASE( theInnerLabelConvergesAtTheExtensionsRate )
{
	std::array<double, 2> const ratio = ladder( Arm::Extended );
	for ( double r : ratio )
		BOOST_TEST( r >= 3.0, "B at gf1-jump's inner label converges by " << ratio[ 0 ] << ", then " << ratio[ 1 ]
		                      << " a halving with the extension; each should be at least 3 (design 4, rate 2): the "
		                         "extension does not make F continuous across the label, or h is not yet under half its "
		                         "width there" );
}

namespace
{
	/// A MirrorState as one vector, the state then psi_inner, psi_bnd and the
	/// gauge's knots.
	std::vector<double> flat( meq::Run::MirrorState const &s )
	{
		std::vector<double> out = s.state;
		out.push_back( s.psiInner );
		out.push_back( s.psiBoundary );
		out.insert( out.end(), s.gaugeCrossings.begin(), s.gaugeCrossings.end() );
		return out;
	}
}

/*
 * A TABLE HANDED IN IS EXTENDED, AND THE STATE'S RESPONSE TO IT IS THE
 * RESOLVES DIFFERENCED. The electrons' density handed in (the deuterons are
 * its neutralising complement, so the table reaches the extension through
 * both ions' label data and the electrons' quasineutral continuation),
 * PlasmaSize 0.1; stateResponse() along a shape change of the table against
 * a Richardson difference of four warm resolves, each its own extension
 * decided afresh, within the accuracy target of the response's scale -- the
 * plan's "linearise() against differenced solves" for a table, route A's
 * contents aside.
 */
BOOST_AUTO_TEST_CASE( aTableHandedInIsExtendedAndItsResponseIsTheResolvesDifferenced )
{
	std::filesystem::create_directories( scratch );
	std::string const slot = "species.electron.Density";
	std::vector<meq::Knot> const knots = cutKnotsOf( "n_electron" );
	auto tablesAt = [ & ]( std::vector<double> const &direction, double e )
	{
		std::vector<meq::Knot> moved = knots;
		for ( std::size_t i = 0; i < moved.size(); ++i )
		{
			moved[ i ].value += e*direction[ 2*i ];
			moved[ i ].derivative += e*direction[ 2*i + 1 ];
		}
		meq::ProfileTable table;
		table.knots = std::move( moved );
		return meq::ProfileTables{ { slot, table } };
	};
	meq::RunOptions options = rungOptions( 0.1, Arm::Extended, "session-h0.1", std::nullopt );
	std::vector<double> const none( 2*knots.size(), 0.0 );
	options.profiles = tablesAt( none, 0.0 );
	meq::Run run( options );
	BOOST_TEST_REQUIRE( run.prepare() == 0 );
	BOOST_TEST_REQUIRE( run.solve() == 0, "gf1-jump with the electrons' density handed in did not solve" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const base = run.snapshot();
	// A smooth change of shape, n( 1 + c ) with c = cos( 4.1 Psi + 0.2 )/2,
	// that moves the value and the slope at both labels: its entries are
	// n c and ( n c )' at each knot. A direction that alternates from knot to
	// knot is not a profile the mesh can carry, and does not solve cold.
	BOOST_TEST_REQUIRE( run.tableEntries( slot ).size() == 2*knots.size() );
	std::vector<double> direction( 2*knots.size() );
	for ( std::size_t i = 0; i < knots.size(); ++i )
	{
		double const x = knots[ i ].psi;
		double const c = 0.5*std::cos( 4.1*x + 0.2 ), dc = -0.5*4.1*std::sin( 4.1*x + 0.2 );
		direction[ 2*i ] = knots[ i ].value*c;
		direction[ 2*i + 1 ] = knots[ i ].derivative*c + knots[ i ].value*dc;
	}
	std::vector<double> const response = flat( run.stateResponse( { { slot, direction } } ) );
	std::size_t const borders = 2 + run.mirrorState().gaugeCrossings.size();

	// The difference's own floor: 8.4e-7 of the scale at a step of 1e-3 (the
	// resolves' convergence over the step), 3.3e-7 at 2e-3 and 5.8e-6 at 4e-3
	// (Richardson's step^4); with the extension's weights dropped, 2.4e-2.
	double const eps = 2.0e-3;
	std::vector<std::vector<double>> states;
	for ( double e : { 2.0*eps, -2.0*eps, eps, -eps } )
	{
		BOOST_TEST_REQUIRE( run.resolve( tablesAt( direction, e ), base ) == meq::Solved );
		states.push_back( flat( run.mirrorState() ) );
		BOOST_TEST_REQUIRE( states.back().size() == response.size(),
		                    "a resolve's state has another length: the gauge's knots moved with the support" );
	}
	double scale = 0.0, error = 0.0, labelScale = 0.0, labels = 0.0;
	for ( std::size_t i = 0; i < response.size(); ++i )
	{
		double const r = ( 4.0*( states[ 2 ][ i ] - states[ 3 ][ i ] )/( 2.0*eps )
		                   - ( states[ 0 ][ i ] - states[ 1 ][ i ] )/( 4.0*eps ) )/3.0;
		double &s = i + borders < response.size() ? scale : labelScale;
		double &d = i + borders < response.size() ? error : labels;
		s = std::max( s, std::abs( response[ i ] ) );
		d = std::max( d, std::abs( r - response[ i ] ) );
	}
	std::printf( "\n  gf1-jump, the electrons' density handed in, extended: the state's response against four "
	             "resolves differenced, %.2e of its scale %.3e; the borders %.2e of %.3e\n", error/scale, scale,
	             labels/labelScale, labelScale );
	BOOST_TEST( error <= meq::defaultAccuracyTarget*scale );
	BOOST_TEST( labels <= meq::defaultAccuracyTarget*labelScale );
}

/*
 * THE CONTROLS, RUN BY NAME: the same ladder and the same assertion with the
 * key off, on the fixed rule (one thing apart) and on the cut rule (the
 * box's default). Both are red: on the fixed rule the finest rung's Newton
 * stalls near 4e-7 of its first residual, the jump with no edge term in its
 * Jacobian, and on the cut rule the ratios are 2.0 and then 7.4, F's jump
 * holding B to O(h) at the label on the coarser pair (MEASUREMENTS.md
 * M-670).
 */
BOOST_AUTO_TEST_CASE( theInnerLabelWithoutTheExtensionOnTheFixedRule, *boost::unit_test::disabled() )
{
	std::array<double, 2> const ratio = ladder( Arm::FixedRule );
	for ( double r : ratio )
		BOOST_TEST( r >= 3.0, "B at gf1-jump's inner label converges by " << ratio[ 0 ] << ", then " << ratio[ 1 ]
		                      << " a halving without the extension: F jumps there, and [source.extension] Type = "
		                         "\"smooth\" is what removes the jump" );
}

BOOST_AUTO_TEST_CASE( theInnerLabelWithoutTheExtensionOnTheCutRule, *boost::unit_test::disabled() )
{
	std::array<double, 2> const ratio = ladder( Arm::CutRule );
	for ( double r : ratio )
		BOOST_TEST( r >= 3.0, "B at gf1-jump's inner label converges by " << ratio[ 0 ] << ", then " << ratio[ 1 ]
		                      << " a halving without the extension: F jumps there, and [source.extension] Type = "
		                         "\"smooth\" is what removes the jump" );
}

/*
 * AN INSTRUMENT, RUN BY NAME: IS THE FIXED RULE WHAT LIMITS THE EXTENSION?
 * With the extension the profiles are C^l at the labels and C^3 at the zeros,
 * so F, which carries their slopes, C^{l-1} and C^2, and the
 * fixed rule integrates both kinks inside whatever element they cross. Its
 * order raised from 2k + 4 to 2k + 16 (the triangles' positive rules end at
 * 25) cannot change the continuous problem, so B's change with it, against
 * B's change with h, says how much of the discretisation's error at each
 * strip is the rule's: an exact rule would buy at most that.
 */
namespace
{
	void ruleShare( Arm arm, std::vector<double> const &sizes )
	{
	std::filesystem::create_directories( scratch );
	std::array<double, 7> const centres = { -0.05, 0.0, 0.01, 0.5, 0.99, 1.0, 1.05 };
	std::vector<Rung> low, high;
	for ( double size : sizes )
	{
		low.push_back( solveRung( size, arm, 4 ) );
		high.push_back( solveRung( size, arm, 16 ) );
	}
	std::printf( "\n  gf1-jump, the extension at LabelOrder %d on the fixed rule, k = %d: B's change from the rule "
	             "at 2k + 4 to 2k + 16, and from h to h/2 (at 2k + 4), against the strip's |B|\n"
	             "  %-7s", arm == Arm::Extended ? 1 : 3, degree, "Psi" );
	for ( double size : sizes )
		std::printf( "   rule, h %-7g", size );
	for ( std::size_t r = 0; r + 1 < sizes.size(); ++r )
		std::printf( "   h %g to %g", sizes[ r ], sizes[ r + 1 ] );
	std::printf( "   (Newton at 2k + 4, 2k + 16:" );
	for ( std::size_t r = 0; r < sizes.size(); ++r )
		std::printf( " %d, %d;", low[ r ].newton, high[ r ].newton );
	std::printf( ")\n" );
	for ( double centre : centres )
	{
		std::printf( "  %-7g", centre );
		for ( std::size_t r = 0; r < sizes.size(); ++r )
			std::printf( "   %15.2e", difference( high[ r ], low[ r ], centre ) );
		for ( std::size_t r = 0; r + 1 < sizes.size(); ++r )
			std::printf( "   %15.2e", difference( low[ r ], low[ r + 1 ], centre ) );
		std::printf( "\n" );
	}
	std::fflush( stdout );
	}
}

BOOST_AUTO_TEST_CASE( theFixedRulesShareOfTheExtensionsError, *boost::unit_test::disabled() )
{
	ruleShare( Arm::Extended, { 0.05, 0.025, 0.0125 } );
}

/*
 * THE SAME AT LabelOrder 3, F C^2 at the label rather than C^0 (F carries the
 * profiles' slopes): whether a smoother label shrinks the rule's share. Two
 * rungs.
 */
BOOST_AUTO_TEST_CASE( theFixedRulesShareAtLabelOrderThree, *boost::unit_test::disabled() )
{
	ruleShare( Arm::ExtendedThird, { 0.05, 0.025 } );
}
