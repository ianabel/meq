#ifndef MEQ_TESTS_SESSION_CASES_HPP
#define MEQ_TESTS_SESSION_CASES_HPP

/*
 * THE SESSION'S CASES, shared by RunSession, SessionSmoothness (the
 * assertion) and SessionJumps (the instrument behind M-364), so that each
 * poses the same equilibria: rotating-normalised's rectangle and fixed-d-tcv's
 * MXH boundary with the same RotatingSource, the D density as a table, and
 * the Newton run to the tolerance asked for; and the rotating mirror,
 * tests/data/mirror-rotating.toml -- examples/mirror-rotating.toml at the
 * suite's resolution, the rotating source beside a box on the cut rule by
 * default -- with its four tables handed in, in psi_n, the session's label
 * (MANTA-EQUILIBRIUM-PLAN.md section 8.3, DM1), in the midplane gauge, a
 * mirror session's (DM3): the fixture's ReferenceRadius taken out, so the
 * box's default gauge reads its tables where each surface crosses z = 0 --
 * another plasma than the fixed radius's, as RotatingMirror's midplane
 * variant is, and one the bordered Newton solves quadratically (M-284).
 */

#include <boost/test/unit_test.hpp>

#include <cstdio>
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <regex>
#include <string>
#include <vector>

#include "meq/BandTable.hpp"
#include "meq/ContentSource.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Profiles.hpp"
#include "meq/Run.hpp"

#include "ReproducibleTrace.hpp"
#include "SourceTree.hpp"

namespace meq::test::session
{
	inline meq::ProfileTable omega( double value )
	{
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.5, value, 0.0 }, meq::Knot{ 1.5, value, 0.0 } };
		return table;
	}

	/// rotating-density-normalised.dat, with the knot at Psi = 0.5 moved by
	/// the relative step h.
	inline meq::ProfileTable density( double h )
	{
		double const scale = 1.0e20;
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.2, 0.1*scale, 2.0*scale }, meq::Knot{ 0.0, 0.5*scale, 2.0*scale },
		                meq::Knot{ 0.5, 1.5*scale*( 1.0 + h ), 2.0*scale },
		                meq::Knot{ 1.0, 2.5*scale, 2.0*scale }, meq::Knot{ 1.5, 3.5*scale, 2.0*scale } };
		return table;
	}

	inline std::string tcvRotating()
	{
		// examples/fixed-d-tcv.toml's machine -- an MXH boundary, curved, so
		// the outer surfaces cross the band -- with rotating-normalised's
		// source: RotatingSource is the one MaNTA's tables feed.
		std::string text = meq::test::shippedConfig( "examples/fixed-d-tcv.toml" );
		std::string const density = meq::test::sourcePath( "examples/rotating-density-normalised.dat" );
		std::string const source =
			"[source]\n"
			"Type = \"rotating\"\n"
			"Normalised = true\n"
			"PsiAxis = 0.043\n"
			"ReferenceRadius = 0.9\n"
			"Omega = 4.0e5\n"
			"GGPrime = 0.02\n\n"
			"[[source.species]]\n"
			"Name = \"D\"\n"
			"Mass = 3.3435837768e-27\n"
			"Charge = 1.0\n"
			"Temperature = 1.0\n"
			"TemperatureScale = 1.602176634e-16\n"
			"DensityFile = \"" + density + "\"\n"
			"DensityScale = 1.0e20\n\n"
			"[[source.species]]\n"
			"Name = \"e\"\n"
			"Mass = 9.1093837015e-31\n"
			"Charge = -1.0\n"
			"Temperature = 0.8\n"
			"TemperatureScale = 1.602176634e-16\n"
			"Neutralising = true\n\n";
		text = std::regex_replace( text, std::regex( R"(\n\[source\]\n[\s\S]*?\n(?=\[solver\]))" ),
		                           "\n" + source );
		text = std::regex_replace( text, std::regex( R"(RefinementLevels = 2)" ),
		                           "RefinementLevels = 1" );
		text = std::regex_replace( text, std::regex( R"(\nAmplitude = [0-9.eE+-]+)" ),
		                           "\nAmplitude = 0.043" );
		return text;
	}

	/// The configuration with the D density's scale taken into its table, so
	/// the table can be handed in, and the Newton's relative tolerance set.
	inline std::string adapted( std::string text, double tolerance )
	{
		text = std::regex_replace( text, std::regex( R"(\nDensityScale = 1.0e20\n)" ), "\n" );
		char line[ 64 ];
		std::snprintf( line, sizeof line, "\nNewtonRelativeTolerance = %.1e\n", tolerance );
		return std::regex_replace( text, std::regex( R"(\nNewtonRelativeTolerance = [0-9.eE+-]+\n)" ),
		                           line );
	}

	inline std::unique_ptr<meq::Run> solvedRun( std::string const &path, std::string const &text )
	{
		meq::RunOptions options;
		options.configPath = path;
		options.configText = text;
		options.profiles = { { "species.D.Density", density( 0.0 ) } };
		options.version = "session";
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}

	// ---- the rotating mirror ------------------------------------------------

	/// The mirror's four tables, by slot: Omega, both temperatures and the
	/// electron density (the deuterium is the neutralising species).
	inline std::vector<std::string> const &mirrorSlots()
	{
		static std::vector<std::string> const slots = { "Omega", "species.electron.Density",
		                                                "species.electron.Temperature",
		                                                "species.deuterium.Temperature" };
		return slots;
	}

	/// The reference table behind @a slot, tools/geq-benchmark's, in Psi.
	inline std::string mirrorTableFile( std::string const &slot )
	{
		std::string const directory = "tools/geq-benchmark/reference/rotating/";
		if ( slot == "Omega" )
			return meq::test::sourcePath( directory + "omega.dat" );
		if ( slot == "species.electron.Density" )
			return meq::test::sourcePath( directory + "n_electron.dat" );
		if ( slot == "species.electron.Temperature" )
			return meq::test::sourcePath( directory + "T_electron.dat" );
		return meq::test::sourcePath( directory + "T_deuterium.dat" );
	}

	/// The table for @a slot scaled by @a factor, re-knotted in psi_n = 1 - Psi
	/// exactly (the knots reversed, each slope's sign changed): the label a
	/// session is handed its tables in.
	inline meq::ProfileTable mirrorTable( std::string const &slot, double factor = 1.0 )
	{
		std::vector<meq::Knot> const knots = meq::SplineProfile::fromFile( mirrorTableFile( slot ) ).knots();
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::PsiN;
		for ( auto knot = knots.rbegin(); knot != knots.rend(); ++knot )
			table.knots.push_back( meq::Knot{ 1.0 - knot->psi, factor*knot->value,
			                                  -factor*knot->derivative } );
		return table;
	}

	/// The table for @a slot scaled by @a factor ON THE BAND, the whole
	/// plasma psi_N in [ 0, 1 ], as MaNTA hands a profile over: its value and
	/// slope in psi_n at @a knots equal steps, the ends 0 and 1 exactly.
	inline meq::BandProfile mirrorBand( std::string const &slot, double factor = 1.0, int knots = 129 )
	{
		meq::SplineProfile const inPsi = meq::SplineProfile::fromFile( mirrorTableFile( slot ) );
		meq::BandProfile band;
		for ( int i = 0; i < knots; ++i )
		{
			double const x = i == knots - 1 ? 1.0 : i/static_cast<double>( knots - 1 );
			band.x.push_back( x );
			band.value.push_back( factor*inPsi( 1.0 - x ) );
			band.derivative.push_back( -factor*inPsi.prime( 1.0 - x ) );
		}
		return band;
	}

	/**
	 * ROUTE A's INPUTS FOR THE MIRROR (MANTA-EQUILIBRIUM-PLAN.md section 8.5):
	 * the deuterons' content and the angular momentum as their moments on
	 * @a knots equal face knots, and both temperatures on the same knots. The
	 * content is the electron density's shape at 0.06 m^3 times @a factor,
	 * per unit psi_N; the angular momentum omega m_D Ntilde R^2, R^2 from the
	 * electrode's 0.1 m to the limiter's 0.35 m linear in psi_N, as a
	 * uniform-field mirror's surfaces cross the midplane, times
	 * @a momentumFactor. The electrons state their temperature alone: their
	 * content is MEQ's.
	 *
	 * @a outerEdgeRatio > 0 makes the content fall steeply into the outer
	 * label: its last knot's value a twentieth of the shape's, and its slope
	 * there that many times the value per knot spacing, -h f' = ratio f --
	 * what a transport code's small, steep boundary value looks like. The
	 * content stays positive on the whole band, which is the contract
	 * (MIRROR-BAND-PLAN.md MB-0).
	 */
	inline meq::SessionInput routeAInput( double factor = 1.0, double momentumFactor = 1.0, int knots = 17,
	                                      double outerEdgeRatio = 0.0 )
	{
		meq::BandProfile content = mirrorBand( "species.electron.Density", 0.06*factor, knots );
		if ( outerEdgeRatio > 0.0 )
		{
			std::size_t const last = content.size() - 1;
			content.value.back() *= 0.05;
			content.derivative.back() = -outerEdgeRatio*content.value.back()/( content.x[ last ] - content.x[ last - 1 ] );
			meq::BandMinimum const low = meq::bandProfileMinimum( content );
			BOOST_TEST_REQUIRE( low.value > 0.0, "the steep content reaches " << low.value << " at psi_N = "
			                    << low.at << ": a test input must be positive on the band" );
		}
		meq::BandProfile const omega = mirrorBand( "Omega", 1.0, knots );
		double const deuteronMass = 3.3435837768e-27;
		double const r2Inner = 0.1*0.1, r2Outer = 0.35*0.35;
		meq::BandProfile momentum = content;
		for ( std::size_t i = 0; i < content.size(); ++i )
		{
			double const x = content.x[ i ];
			double const r2 = r2Inner + ( r2Outer - r2Inner )*x;
			double const c = momentumFactor*deuteronMass;
			momentum.value[ i ] = c*omega.value[ i ]*content.value[ i ]*r2;
			momentum.derivative[ i ] = c*( omega.derivative[ i ]*content.value[ i ]*r2
			                               + omega.value[ i ]*content.derivative[ i ]*r2
			                               + omega.value[ i ]*content.value[ i ]*( r2Outer - r2Inner ) );
		}
		meq::ContentBasis const basis( content.x );
		meq::SessionInput in;
		meq::AnalyticMaxwellian deuterium;
		deuterium.content = basis.momentsOf( content );
		deuterium.temperature = mirrorBand( "species.deuterium.Temperature", 1.0, knots );
		meq::AnalyticMaxwellian electron;
		electron.temperature = mirrorBand( "species.electron.Temperature", 1.0, knots );
		in.species[ "deuterium" ].maxwellians = { deuterium };
		in.species[ "electron" ].maxwellians = { electron };
		in.angularMomentum = basis.momentsOf( momentum );
		return in;
	}

	/// All four tables, @a slot's scaled by @a factor.
	inline meq::ProfileTables mirrorTables( std::string const &slot = "", double factor = 1.0 )
	{
		meq::ProfileTables out;
		for ( std::string const &name : mirrorSlots() )
			out[ name ] = mirrorTable( name, name == slot ? factor : 1.0 );
		return out;
	}

	/// Where the mirror cases write, and the mesh they share: the fixture's
	/// own, made once by meq-run under a name no other suite uses.
	inline char const *mirrorScratch()
	{
		return "session-mirror";
	}

	/*
	 * THE BAND'S COUNTS IN THE SESSION FIXTURES: fixed at 25 psi by 25 sigma
	 * nodes, as meq.manta fixes them for a coupled run at a target of 1e-3 or
	 * looser, so that a case asserting a session contract -- bits, a resolve,
	 * the spare, a hold, a response -- does not pay for the counts ladder:
	 * derived, the ladder reaches its cap of 65 on both fixtures, and a dense
	 * band at 65 takes 60 times the cold solve (TEST-SPEED-PLAN.md, Tier 5).
	 * A case whose assertion reads the derived counts or the ladder takes
	 * ladderBand(): the counts derived, the ladder capped at 17.
	 */
	inline constexpr int sessionBandNodes = 25;

	inline std::string withBandNodes( std::string text, int nodes )
	{
		std::size_t const at = text.find( "\n[output]\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the fixture has no [output] table" );
		text.insert( at + 10, "MirrorBandPsiNodes = " + std::to_string( nodes ) + "\nMirrorBandSigmaNodes = "
		                      + std::to_string( nodes ) + "\n" );
		return text;
	}

	/// @a text with the band's counts left to the ladder, as a run's are.
	inline std::string derivedBand( std::string text )
	{
		std::string const lines = "MirrorBandPsiNodes = " + std::to_string( sessionBandNodes )
		                          + "\nMirrorBandSigmaNodes = " + std::to_string( sessionBandNodes ) + "\n";
		std::size_t const at = text.find( lines );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the fixture's band counts are not the session's" );
		text.erase( at, lines.size() );
		return text;
	}

	/// @a text with the band's counts derived on the ladder from 9, capped at
	/// 17: the ladder's two rungs, the decisions it freezes, at a band's
	/// cost a 65 cap would multiply by about 60.
	inline std::string ladderBand( std::string text )
	{
		text = derivedBand( text );
		text.insert( text.find( "\n[output]\n" ) + 10, "MirrorBandMaxNodes = 17\n" );
		return text;
	}

	/// The fixture at degree @a degree, on the cut rule or the fixed rule, its
	/// Newton to @a relative and @a absolute (unchanged where negative), its
	/// output under mirrorScratch().
	inline std::string mirrorText( int degree, bool cutRule, double relative = -1.0,
	                               double absolute = -1.0 )
	{
		std::string text = meq::test::shippedConfig( "tests/data/mirror-rotating.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the mirror fixture has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nFile = \"mirror-rotating.msh\"\n", "\nFile = \"session-mirror.msh\"\n" );
		replace( "\nReferenceRadius = 0.213\n", "\n" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree )
		                                      + ( cutRule ? "\n" : "\nCutRule = false\n" ) );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( mirrorScratch() ) + "\"\n" );
		char line[ 96 ];
		if ( relative > 0.0 )
		{
			std::snprintf( line, sizeof line, "\nNewtonRelativeTolerance = %.1e\n", relative );
			replace( "\nNewtonRelativeTolerance = 1.0e-12\n", line );
		}
		if ( absolute > 0.0 )
		{
			std::snprintf( line, sizeof line, "\nNewtonAbsoluteTolerance = %.1e\n", absolute );
			replace( "\nNewtonAbsoluteTolerance = 1.0e-14\n", line );
		}
		return withBandNodes( text, sessionBandNodes );
	}

	/*
	 * GF1, THREE SPECIES (tests/data/mirror-three-species.toml: electrons,
	 * deuterons and fully stripped carbon on mirror-rotating's machine at
	 * M = 6, the midplane gauge, PlasmaSize 0.1), the route-A content-driven
	 * session's fixture (MANTA-EQUILIBRIUM-PLAN.md section 8.5): at degree
	 * @a degree, its lines at @a knots equal steps on the band, which are the
	 * route-A inputs' knots too.
	 */
	inline char const *gf1Scratch()
	{
		return "session-gf1";
	}

	/**
	 * GF1'S BOUNDARY VALUES. The shipped three-species profiles taper to
	 * 1e-7 of their peak at the labels, which no knot spacing a session uses
	 * represents positively: a content state on 17 knots dips below zero
	 * between the last two (MIRROR-BAND-PLAN.md MB-0, where a density is never
	 * negative or zero). A transport code hands over nonzero boundary values,
	 * so the session's GF1 is the shipped profiles on psi_N in
	 * [ gf1EdgeCut, 1 - gf1EdgeCut ] stretched to the whole band: the band
	 * MaNTA's GF1 ran on before the band was the whole plasma, its densities
	 * 4e-3 of their peak at the labels and rising, and F jumping there.
	 */
	inline constexpr double gf1EdgeCut = 0.08;

	inline std::string gf1Text( int degree, bool temperaturesAsTables = true )
	{
		std::string text = meq::test::shippedConfig( "tests/data/mirror-three-species.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the GF1 fixture has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nFile = \"mirror-three-species.msh\"\n", "\nFile = \"session-gf1.msh\"\n" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( gf1Scratch() ) + "\"\n" );
		// The temperatures are handed in as tables in J (gf1Tables()), as a
		// session's band tables are later: a scale in the file beside a
		// table is refused.
		for ( int i = 0; temperaturesAsTables && i < 3; ++i )
			replace( "\nTemperatureScale = 1.602176634e-19\n", "\n" );
		return withBandNodes( text, sessionBandNodes );
	}

	/// The band's knots, psi_N, @a count equal steps from 0 to 1.
	inline std::vector<double> bandKnots( int count )
	{
		std::vector<double> out;
		for ( int i = 0; i < count; ++i )
			out.push_back( i == count - 1 ? 1.0 : i/static_cast<double>( count - 1 ) );
		return out;
	}

	/// @a values on @a x as a band profile with second-order slopes.
	inline meq::BandProfile withSlopes( std::vector<double> const &x, std::vector<double> const &values )
	{
		meq::BandProfile out;
		out.x = x;
		out.value = values;
		std::size_t const n = x.size();
		out.derivative.resize( n );
		for ( std::size_t i = 0; i < n; ++i )
		{
			std::size_t const a = i == 0 ? 0 : ( i == n - 1 ? n - 3 : i - 1 );
			double const x0 = x[ a ], x1 = x[ a + 1 ], x2 = x[ a + 2 ];
			double const f0 = values[ a ], f1 = values[ a + 1 ], f2 = values[ a + 2 ];
			double const t = x[ i ];
			// The quadratic through three neighbours, differentiated at t.
			out.derivative[ i ] = f0*( 2.0*t - x1 - x2 )/( ( x0 - x1 )*( x0 - x2 ) )
			                      + f1*( 2.0*t - x0 - x2 )/( ( x1 - x0 )*( x1 - x2 ) )
			                      + f2*( 2.0*t - x0 - x1 )/( ( x2 - x0 )*( x2 - x1 ) );
		}
		return out;
	}

	/// A table file in Psi, times @a scale, on psi_N knots with its slopes.
	inline meq::BandProfile fileBand( std::string const &relative, double scale, std::vector<double> const &x )
	{
		meq::SplineProfile const t = meq::SplineProfile::fromFile( meq::test::sourcePath( relative ) );
		double const width = 1.0 - 2.0*gf1EdgeCut;
		meq::BandProfile out;
		out.x = x;
		for ( double v : x )
		{
			double const psiN = gf1EdgeCut + width*v;
			out.value.push_back( scale*t( 1.0 - psiN ) );
			out.derivative.push_back( -scale*width*t.prime( 1.0 - psiN ) );
		}
		return out;
	}

	/**
	 * ROUTE A's INPUTS FOR GF1, from the table state @a table, whose lines are
	 * at the knots: each ion's content and the angular momentum the table
	 * state delivers on each line (deliveredContents,
	 * deliveredAngularMomentum), times @a factor and @a momentumFactor; T_i
	 * and T_e from the tables. At both factors 1 the content-driven state is
	 * the table state's to the rows' Galerkin error.
	 */
	inline meq::SessionInput gf1RouteAInput( meq::EquilibriumSnapshot const &table, double factor = 1.0,
	                                         double momentumFactor = 1.0 )
	{
		meq::MirrorGeometry const &family = *table.mirror;
		std::vector<double> x;
		for ( meq::MirrorFieldLine const &line : family.lines )
			x.push_back( line.normalisedFlux );
		// The table state's own contents and angular momentum, line by line,
		// scaled: the content-driven state they pose is the table state's at
		// factor = momentumFactor = 1, to the rows' Galerkin error.
		std::string const d = "examples/";
		std::vector<double> contentD, contentC, momentum;
		for ( std::size_t i = 0; i < x.size(); ++i )
		{
			contentD.push_back( factor*table.deliveredContents.at( "deuterium" )[ i ] );
			contentC.push_back( factor*table.deliveredContents.at( "carbon" )[ i ] );
			momentum.push_back( momentumFactor*table.deliveredAngularMomentum[ i ] );
		}
		meq::ContentBasis const basis( x );
		double const eV = 1.602176634e-19;
		meq::BandProfile const ti = fileBand( d + "mirror-three-species-T-ion.dat", eV, x );
		meq::SessionInput in;
		meq::AnalyticMaxwellian deuterium, carbonM, electron;
		deuterium.content = basis.momentsOf( withSlopes( x, contentD ) );
		deuterium.temperature = ti;
		carbonM.content = basis.momentsOf( withSlopes( x, contentC ) );
		carbonM.temperature = ti;
		electron.temperature = fileBand( d + "mirror-three-species-T-electron.dat", eV, x );
		in.species[ "deuterium" ].maxwellians = { deuterium };
		in.species[ "carbon" ].maxwellians = { carbonM };
		in.species[ "electron" ].maxwellians = { electron };
		in.angularMomentum = basis.momentsOf( withSlopes( x, momentum ) );
		return in;
	}

#ifdef MEQ_RUN_PATH
	/// The mirror's mesh, made by meq-run once per process.
	inline void makeMirrorMesh()
	{
		static bool made = false;
		if ( made )
			return;
		std::filesystem::create_directories( mirrorScratch() );
		std::string const config = std::string( mirrorScratch() ) + "/mesh.toml";
		std::ofstream( config ) << mirrorText( 2, true );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " "
		                                  + config + " > " + mirrorScratch() + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make the mirror's mesh; see "
		                    << mirrorScratch() << "/mesh.log" );
		made = true;
	}

	/// The fixture's mesh at another PlasmaSize, under its own name.
	inline std::string mirrorMeshAt( double plasmaSize )
	{
		char name[ 64 ];
		std::snprintf( name, sizeof name, "session-mirror-h%.4g.msh", plasmaSize );
		return name;
	}

	/// mirrorText() on the mesh at @a plasmaSize: the file's PlasmaSize, and
	/// the mesh's name, replaced.
	inline std::string mirrorTextAt( int degree, bool cutRule, double plasmaSize )
	{
		std::string text = mirrorText( degree, cutRule );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the mirror fixture has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nFile = \"session-mirror.msh\"\n", "\nFile = \"" + mirrorMeshAt( plasmaSize ) + "\"\n" );
		char line[ 64 ];
		std::snprintf( line, sizeof line, "\nPlasmaSize = %.17g\n", plasmaSize );
		replace( "\nPlasmaSize = 0.1\n", line );
		return text;
	}

	/// The mesh at @a plasmaSize, made by meq-run once per process.
	inline void makeMirrorMeshAt( double plasmaSize )
	{
		static std::vector<double> made;
		if ( std::find( made.begin(), made.end(), plasmaSize ) != made.end() )
			return;
		std::filesystem::create_directories( mirrorScratch() );
		std::string const stem = std::string( mirrorScratch() ) + "/" + mirrorMeshAt( plasmaSize );
		std::ofstream( stem + ".toml" ) << mirrorTextAt( 2, true, plasmaSize );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " " + stem
		                                  + ".toml > " + stem + ".log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make the mirror's mesh at PlasmaSize " << plasmaSize
		                    << "; see " << stem << ".log" );
		made.push_back( plasmaSize );
	}

	/// The mirror's options: @a text, its four tables (with @a tables over
	/// them), the mesh made.
	inline meq::RunOptions mirrorOptions( std::string const &text,
	                                      meq::ProfileTables const &tables = {} )
	{
		makeMirrorMesh();
		meq::RunOptions options;
		options.configPath = std::string( mirrorScratch() ) + "/session.toml";
		options.configText = text;
		options.profiles = mirrorTables();
		for ( auto const &entry : tables )
			options.profiles[ entry.first ] = entry.second;
		options.meshReady = true;
		options.version = "session";
		return options;
	}

	/// mirrorOptions() for mirrorTextAt( ..., @a plasmaSize )'s text.
	inline meq::RunOptions mirrorOptionsAt( std::string const &text, double plasmaSize )
	{
		makeMirrorMeshAt( plasmaSize );
		meq::RunOptions options = mirrorOptions( text );
		return options;
	}

	/// GF1's mesh, made by meq-run once per process.
	inline void makeGf1Mesh()
	{
		static bool made = false;
		if ( made )
			return;
		std::filesystem::create_directories( gf1Scratch() );
		std::string const config = std::string( gf1Scratch() ) + "/mesh.toml";
		std::ofstream( config ) << gf1Text( 2, false );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " " + config + " > "
		                                  + gf1Scratch() + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make GF1's mesh; see " << gf1Scratch() << "/mesh.log" );
		made = true;
	}

	/// A table file in Psi, times @a scale, as a table in psi_N on the whole
	/// band: the file's psi_N in [ gf1EdgeCut, 1 - gf1EdgeCut ] stretched to
	/// [ 0, 1 ], on the file's own knot count.
	inline meq::ProfileTable fileTable( std::string const &relative, double scale )
	{
		meq::SplineProfile const t = meq::SplineProfile::fromFile( meq::test::sourcePath( relative ) );
		std::size_t const count = t.knots().size();
		double const width = 1.0 - 2.0*gf1EdgeCut;
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::PsiN;
		for ( std::size_t i = 0; i < count; ++i )
		{
			double const x = i + 1 == count ? 1.0 : static_cast<double>( i )/static_cast<double>( count - 1 );
			double const psiN = gf1EdgeCut + width*x;
			table.knots.push_back( meq::Knot{ x, scale*t( 1.0 - psiN ), -scale*width*t.prime( 1.0 - psiN ) } );
		}
		return table;
	}

	/// GF1's profiles on the whole band, by slot, the temperatures in J: every
	/// profile its configuration names, so that none is read from a file.
	inline meq::ProfileTables gf1Tables()
	{
		double const eV = 1.602176634e-19;
		meq::ProfileTables out;
		out[ "species.electron.Temperature" ] = fileTable( "examples/mirror-three-species-T-electron.dat", eV );
		out[ "species.deuterium.Temperature" ] = fileTable( "examples/mirror-three-species-T-ion.dat", eV );
		out[ "species.carbon.Temperature" ] = fileTable( "examples/mirror-three-species-T-ion.dat", eV );
		out[ "species.electron.Density" ] = fileTable( "examples/mirror-three-species-n-electron.dat", 1.0 );
		out[ "species.carbon.Density" ] = fileTable( "examples/mirror-three-species-n-carbon.dat", 1.0 );
		out[ "Omega" ] = fileTable( "examples/mirror-three-species-omega.dat", 1.0 );
		return out;
	}

	/// GF1's options at degree @a degree, its lines at @a knots band knots.
	inline meq::RunOptions gf1Options( int degree, int knots = 17 )
	{
		makeGf1Mesh();
		meq::RunOptions options;
		options.configPath = std::string( gf1Scratch() ) + "/session.toml";
		options.configText = gf1Text( degree );
		options.profiles = gf1Tables();
		options.meshReady = true;
		options.version = "session";
		options.mirrorDecisions.lines = bandKnots( knots );
		return options;
	}

	/// @a options in PARDISO's reproducible mode at the suite's N
	/// (ReproducibleTrace.hpp), for a case that compares two separate solves
	/// to the bit.
	inline meq::RunOptions reproducible( meq::RunOptions options )
	{
		options.traceSolverReproducible = meq::tests::reproducibleTraceThreads;
		return options;
	}

	inline std::unique_ptr<meq::Run> solvedMirror( meq::RunOptions const &options )
	{
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}
#endif
}

#endif // MEQ_TESTS_SESSION_CASES_HPP
