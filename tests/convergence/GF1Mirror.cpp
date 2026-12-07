// GF1 THROUGH meq::Run (tools/geq-benchmark/cases/gf1, gf1.py's docstring):
// the rotating source in the midplane gauge, three species, on the box, on
// the exact cut rule (the box's default), at k = 2 on the case's own mesh --
// a working point that converges from the vacuum. Its tables are 1025 knots
// uniform in Psi.
//
// gf1ResolvesWarmInTheMidplaneGauge is the case the suite runs: a session's
// warm resolve against a cold run. The rest are instruments, disabled and run
// by name: the midplane field against refinement, the coupling's resolution
// ladder in both gauges, and the fixed-radius gauge's stall.

#define BOOST_TEST_MODULE GF1Mirror
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "SourceTree.hpp"

#include "meq/Config.hpp"
#include "meq/Dataset.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Run.hpp"
#include "meq/SourceFactory.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "GF1Mirror makes GF1's mesh with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "gf1-scratch";
	char const *const caseDirectory = "tools/geq-benchmark/cases/gf1";
	double const electronVolt = 1.602176634e-19;

	/// The case's profiles: slot, file stem, and whether its file is in eV
	/// (TemperatureScale in the case's [source]).
	struct Slot
	{
		char const *slot;
		char const *file;
		bool inElectronVolts;
	};
	Slot const slots[] = {
		{ "species.electron.Density", "n_electron", false },
		{ "species.carbon.Density", "n_carbon", false },
		{ "species.electron.Temperature", "T_electron", true },
		{ "species.deuterium.Temperature", "T_deuterium", true },
		{ "species.carbon.Temperature", "T_carbon", true },
		{ "Omega", "omega", false },
	};

	/// A case table: Psi, f and df/dPsi, ascending in Psi.
	std::vector<meq::Knot> readTable( std::string const &stem )
	{
		std::ifstream in( meq::test::sourcePath( std::string( caseDirectory ) + "/" + stem + ".dat" ) );
		BOOST_TEST_REQUIRE( static_cast<bool>( in ), "no table " << stem );
		std::vector<meq::Knot> out;
		std::string line;
		while ( std::getline( in, line ) )
		{
			if ( line.empty() || line[ 0 ] == '#' )
				continue;
			std::istringstream row( line );
			meq::Knot k{};
			row >> k.psi >> k.value >> k.derivative;
			out.push_back( k );
		}
		return out;
	}

	/// The case's configuration, its inputs absolute, at the given prefix,
	/// with the lines written at a fixed node count and the band they are
	/// read off at counts fixed too (a derived count can differ between two
	/// neighbouring states), and, for a band run, TemperatureScale taken into
	/// the tables.
	std::string configText( std::string const &prefix, bool band,
	                        std::string const &sourceKeys = std::string() )
	{
		std::string text = meq::test::shippedConfig( std::string( caseDirectory ) + "/meq.toml" );
		auto replace = [ &text ]( std::string const &from, std::string const &to, bool all )
		{
			std::size_t at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			while ( at != std::string::npos )
			{
				text.replace( at, from.size(), to );
				at = all ? text.find( from, at + to.size() ) : std::string::npos;
			}
		};
		replace( "File = \"mirror-gf1.msh\"", "File = \"gf1-mirror.msh\"", false );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n", false );
		replace( "\nPrefix = \"mirror-gf1\"\n",
		         "\nPrefix = \"" + prefix + "\"\nFluxSurfaces = true\nMirrorLineCount = 17\n"
		         "MirrorNodeCount = 33\nMirrorBandPsiNodes = 33\nMirrorBandSigmaNodes = 33\n", false );
		if ( band )
			replace( "TemperatureScale = 1.602176634e-19\n", "", true );
		if ( !sourceKeys.empty() )
			replace( "\nGauge = \"midplane\"\n", "\nGauge = \"midplane\"\n" + sourceKeys, false );
		return text;
	}

	/// Clenshaw-Curtis weights on [ 0, 1 ] at the N + 1 Chebyshev-Gauss-
	/// Lobatto points ( 1 - cos( k pi/N ) )/2, k = 0 .. N.
	std::vector<double> clenshawCurtis( int n )
	{
		std::vector<double> w( n + 1, 0.0 );
		for ( int k = 0; k <= n; ++k )
		{
			double sum = 0.0;
			for ( int j = 1; j <= n/2; ++j )
			{
				double const b = ( 2*j == n ) ? 1.0 : 2.0;
				sum += b/( 4.0*j*j - 1.0 )*std::cos( 2.0*j*k*M_PI/n );
			}
			double const c = ( k == 0 || k == n ) ? 1.0 : 2.0;
			w[ k ] = 0.5*c/n*( 1.0 - sum );
		}
		return w;
	}

	/// Gauss-Legendre nodes and weights on [ a, b ].
	void gaussLegendre( int n, double a, double b, std::vector<double> &x, std::vector<double> &w )
	{
		x.assign( n, 0.0 );
		w.assign( n, 0.0 );
		for ( int i = 0; i < n; ++i )
		{
			double z = std::cos( M_PI*( i + 0.75 )/( n + 0.5 ) );
			double dp = 0.0;
			for ( int it = 0; it < 100; ++it )
			{
				double p0 = 1.0, p1 = z;
				for ( int k = 2; k <= n; ++k )
				{
					double const p2 = ( ( 2.0*k - 1.0 )*z*p1 - ( k - 1.0 )*p0 )/k;
					p0 = p1;
					p1 = p2;
				}
				dp = n*( z*p1 - p0 )/( z*z - 1.0 );
				double const step = p1/dp;
				z -= step;
				if ( std::fabs( step ) < 1e-15 )
					break;
			}
			x[ i ] = a + ( b - a )*0.5*( 1.0 - z );
			w[ i ] = ( b - a )/( ( 1.0 - z*z )*dp*dp );
		}
	}

	/// The interior band the field instruments read, and the Gauss lines
	/// the coupling's ladder reads.
	double const bandLow = 0.15, bandHigh = 0.85;
	int const lineCount = 12;

	double attribute( meq::Dataset const &file, std::string const &name )
	{
		meq::DatasetAttribute const *a = file.attribute( name );
		BOOST_TEST_REQUIRE( a != nullptr, "the .nc has no attribute " << name );
		if ( auto const *d = std::get_if<std::vector<double>>( &a->value ) )
			return d->front();
		return std::get<std::vector<int>>( a->value ).front();
	}

}

/*
 * AN INSTRUMENT, RUN BY NAME: q_h ALONG GF1's MIDPLANE AGAINST REFINEMENT
 * (MEASUREMENTS.md M-SESSION-9). One solve per level, k = 2 and 3. B_Z is
 * read on z = +-1e-9 at 100001 radii across the interior band's crossing:
 *
 *   * across z = 0 -- the two sides' difference, nonzero where an element
 *     face lies along the midplane and q_h's tangential part jumps across it;
 *   * along it, on each side -- the second differences, h^2 B'' where the
 *     field is smooth and a face jump where a face crosses the midplane
 *     between two samples;
 *   * at 41 fixed radii, the two sides' mean, against the finest level's;
 *
 * each against max |B_Z|; and the two labels, against the finest level's.
 */
BOOST_AUTO_TEST_CASE( theMidplaneFieldAgainstRefinement, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << configText( "mesh", false );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make GF1's mesh; see " << scratch << "/mesh.log" );
	}
	struct Level
	{
		int degree, refinements;
	};
	std::vector<Level> const levels = { { 2, 0 }, { 2, 1 }, { 2, 2 }, { 3, 0 }, { 3, 1 } };
	std::vector<double> radii;
	double inner = 0.0, outer = 0.0;
	std::vector<std::vector<double>> fieldAt;
	std::vector<double> innerLabel, outerLabel;
	std::printf( "\n  GF1's midplane, B_Z( R, +-1e-9 ) over the interior band's crossing, against max |B_Z|\n"
	             "  %-8s %12s %12s %10s %14s %14s\n", "k, level", "across z = 0", "along z = 0", "q dofs",
	             "psi_inner", "psi_bnd" );
	double const offset = 1.0e-9;
	for ( Level const &level : levels )
	{
		std::string const prefix = "midplane-k" + std::to_string( level.degree ) + "l"
		                           + std::to_string( level.refinements );
		std::string text = configText( prefix, false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( level.degree ) + "\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = " + std::to_string( level.refinements ) + "\n" );
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "GF1Mirror";
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0, prefix << " did not prepare" );
		BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run.snapshot();
		innerLabel.push_back( state->psiInner );
		outerLabel.push_back( state->psiBoundary );
		if ( radii.empty() )
		{
			meq::SplineProfile const crossing( run.midplaneCrossing() );
			inner = crossing( 1.0 - bandLow );
			outer = crossing( 1.0 - bandHigh );
			for ( int i = 0; i <= 40; ++i )
				radii.push_back( inner + ( outer - inner )*i/40.0 );
		}
		std::vector<double> const above = run.sampleAt( radii, std::vector<double>( radii.size(), offset ) ).bZ;
		std::vector<double> const below = run.sampleAt( radii, std::vector<double>( radii.size(), -offset ) ).bZ;
		std::vector<double> mean( radii.size() );
		for ( std::size_t i = 0; i < radii.size(); ++i )
			mean[ i ] = 0.5*( above[ i ] + below[ i ] );
		fieldAt.push_back( mean );

		int const samples = 100001;
		std::vector<double> dense;
		for ( int i = 0; i < samples; ++i )
			dense.push_back( inner + ( outer - inner )*i/static_cast<double>( samples - 1 ) );
		std::vector<double> const up = run.sampleAt( dense, std::vector<double>( dense.size(), offset ) ).bZ;
		std::vector<double> const down = run.sampleAt( dense, std::vector<double>( dense.size(), -offset ) ).bZ;
		double scale = 0.0, across = 0.0, along = 0.0;
		for ( std::size_t i = 0; i < up.size(); ++i )
		{
			scale = std::max( scale, std::fabs( up[ i ] ) );
			across = std::max( across, std::fabs( up[ i ] - down[ i ] ) );
		}
		for ( std::vector<double> const *side : { &up, &down } )
			for ( std::size_t i = 1; i + 1 < side->size(); ++i )
				along = std::max( along, std::fabs( ( *side )[ i + 1 ] - 2.0*( *side )[ i ] + ( *side )[ i - 1 ] ) );
		std::printf( "  %d, %d     %12.2e %12.2e %10zu %14.8e %14.8e\n", level.degree, level.refinements,
		             across/scale, along/scale, state->fluxSize, state->psiInner, state->psiBoundary );
		std::fflush( stdout );
	}
	std::printf( "  against the finest (k = 3, level 1): B_Z at 41 fixed radii (the two sides' mean), "
	             "psi_inner, psi_bnd, relative\n" );
	for ( std::size_t l = 0; l + 1 < levels.size(); ++l )
	{
		double worst = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < radii.size(); ++i )
		{
			worst = std::max( worst, std::fabs( fieldAt[ l ][ i ] - fieldAt.back()[ i ] ) );
			scale = std::max( scale, std::fabs( fieldAt.back()[ i ] ) );
		}
		std::printf( "    k = %d, level %d: %.2e, %.2e, %.2e\n", levels[ l ].degree, levels[ l ].refinements,
		             worst/scale, std::fabs( innerLabel[ l ] - innerLabel.back() )/std::fabs( innerLabel.back() ),
		             std::fabs( outerLabel[ l ] - outerLabel.back() )/std::fabs( outerLabel.back() ) );
	}
}

namespace
{
	/*
	 * GF1'S PLASMA IN THE FIXED-RADIUS GAUGE: the case as it ships (the
	 * midplane gauge), solved at k = 3 on one refinement of the mesh
	 * ladder-gf1.msh, and each tabled density read at @a referenceRadius off
	 * its closure on every table knot: the tables that state the same plasma
	 * on R = R_ref. That answer is written to @a warm (an absolute .nc path),
	 * for a run to start from.
	 */
	/// How the fixed radius's tables are read off the midplane answer: that
	/// answer's degree and refinements, and the tables' slopes -- central
	/// differences of the knot values, or the closure's own analytic slopes
	/// (meq::densityOnCurve() on the constant curve R = R_ref).
	struct GaugeReading
	{
		int degree = 3;
		int refinements = 1;
		bool analyticSlopes = false;
	};

	meq::ProfileTables gf1InTheFixedRadiusGauge( double referenceRadius, std::string *warm = nullptr,
	                                             GaugeReading const &reading = {},
	                                             std::pair<double, double> *labels = nullptr,
	                                             std::function<void( meq::Run & )> const &inspect = {} )
	{
		meq::ProfileTables gauged;
		std::string text = configText( "ladder-gauge", false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "File = \"gf1-mirror.msh\"", "File = \"ladder-gf1.msh\"" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( reading.degree ) + "\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = " + std::to_string( reading.refinements ) + "\n" );
		meq::RunOptions options;
		options.configPath = "ladder-gauge.toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "GF1Mirror";
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		BOOST_TEST_REQUIRE( run.solve() == 0, "GF1 as it ships did not solve" );
		if ( warm != nullptr )
		{
			std::string const stem = std::filesystem::absolute( std::string( scratch ) + "/ladder-gauge" ).string();
			BOOST_TEST_REQUIRE( run.writeRestart( stem ) == 0 );
			*warm = stem + ".nc";
		}
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run.snapshot();
		if ( labels != nullptr )
			*labels = { state->psiInner, state->psiBoundary };
		if ( inspect )
			inspect( run );
		meq::Configuration const config = meq::Configuration::fromString( text, options.configPath, "" );
		std::shared_ptr<meq::NormalisedSource> const made
			= meq::makeNormalisedSource( config.getSource(), options.configPath, {} );
		auto *source = dynamic_cast<meq::NormalisedRotatingSource *>( made.get() );
		BOOST_TEST_REQUIRE( source != nullptr );
		source->setNormalisation( state->psiInner, state->psiBoundary );
		source->setMidplaneCrossing( std::make_shared<meq::SplineProfile const>( run.midplaneCrossing() ) );
		auto const &species = config.getSource().getRotating().species;
		std::vector<meq::Knot> const knots = readTable( "n_electron" );
		std::vector<meq::Knot> constant;
		for ( meq::Knot const &k : knots )
			constant.push_back( meq::Knot{ k.psi, referenceRadius, 0.0 } );
		meq::SplineProfile const atReference( constant );
		for ( std::size_t sp = 0; sp < species.size(); ++sp )
		{
			if ( species[ sp ].neutralising )
				continue;
			if ( reading.analyticSlopes )
			{
				meq::ProfileTable table;
				table.abscissa = meq::ProfileAbscissa::Psi;
				table.knots = meq::densityOnCurve( source->unnormalised(), sp, atReference )->knots();
				gauged[ "species." + species[ sp ].name + ".Density" ] = table;
				continue;
			}
			std::vector<double> values;
			for ( meq::Knot const &k : knots )
				values.push_back( source->density( sp, referenceRadius,
				                                   state->psiBoundary + k.psi*( state->psiInner - state->psiBoundary ) ) );
			meq::ProfileTable table;
			table.abscissa = meq::ProfileAbscissa::Psi;
			for ( std::size_t i = 0; i < knots.size(); ++i )
			{
				std::size_t const a = i == 0 ? 0 : i - 1, b = i + 1 == knots.size() ? i : i + 1;
				table.knots.push_back( meq::Knot{ knots[ i ].psi, values[ i ],
				                                  ( values[ b ] - values[ a ] )/( knots[ b ].psi - knots[ a ].psi ) } );
			}
			gauged[ "species." + species[ sp ].name + ".Density" ] = table;
		}
		std::printf( "\n  GF1 in the fixed-radius gauge: its densities at R_ref = %.2f m off the k = %d, level %d "
		             "answer in the midplane gauge (psi_inner %.8e, psi_bnd %.8e), %s slopes\n", referenceRadius,
		             reading.degree, reading.refinements, state->psiInner, state->psiBoundary,
		             reading.analyticSlopes ? "the closure's analytic" : "central-difference" );
		return gauged;
	}

}

/*
 * AN INSTRUMENT, RUN BY NAME: THE COUPLED RUNS' RESOLUTION (MEASUREMENTS.md
 * M-SESSION-11; MANTA-EQUILIBRIUM-PLAN.md section 8.3, DM5). GF1 as the
 * coupling poses it -- the fixed-radius gauge (DM3), the cut rule, the
 * following tau (the host's default; the case's fixed Tau taken out). THE
 * SAME PLASMA: GF1's densities are stated where each surface crosses the
 * midplane, and the same tables read on R = R_ref are another plasma, one the
 * cold solve does not reach (both labels meet in elements). So the case is
 * solved first as it ships, at k = 3 on one refinement, and its electron and
 * carbon densities at R_ref = 0.2 m read off that answer's closure on every
 * table knot become the tables of the gauge the coupling runs in, and that
 * answer is every rung's warm start (from the vacuum the fixed-radius gauge
 * does not solve). Then it is solved
 * on a ladder, warm (below): k = 2 to 4 on uniform refinements of the case's mesh, k = 3
 * on MaNTA's loop mesh (PlasmaSize 0.01), and k = 3 adaptive. Each run reads
 * the slots MaNTA reads at 12 Gauss labels on its band, the whole plasma,
 * the lines there exactly (their decisions frozen, the nodes fixed at 33): psi_inner,
 * psi_bnd, V', B_mid, L_par, B and R at the nodes, and the contents -- each
 * species' particle content and the angular momentum between the band's
 * surfaces. Each is printed against the ladder's last run, its reference,
 * as the largest difference over its values against their largest; and the
 * prepare-and-solve time.
 */
static void resolutionLadder( bool const fixedRadius )
{
	std::filesystem::create_directories( scratch );
	std::string warmFrom;
	auto coupled = [ & ]( std::string const &prefix, int degree, int refinements, char const *mesh,
	                      double plasmaSize, bool adaptive )
	{
		std::string text = configText( prefix, false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "File = \"gf1-mirror.msh\"", std::string( "File = \"" ) + mesh + "\"" );
		char size[ 64 ];
		std::snprintf( size, sizeof size, "%.17g", plasmaSize );
		replace( "\nPlasmaSize = 0.1\n", std::string( "\nPlasmaSize = " ) + size + "\n" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( "\nTauScaling = \"diffusion\"\nTau = 30.0\n", "\n" );
		if ( fixedRadius )
			replace( "\nGauge = \"midplane\"\n", "\nReferenceRadius = 0.2\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = " + std::to_string( refinements ) + "\n" );
		if ( adaptive )
			text += "\n[adaptivity]\nEnabled = true\nMaxIterations = 6\nStrategy = \"doerfler\"\n"
			        "Theta = 0.6\nTargetError = 1.0e-9\n";
		// WARM, from the same plasma's answer in the midplane gauge, carried
		// across meshes by the warm start: from the vacuum, the fixed-radius
		// gauge does not solve (theCoupledGF1AgainstGaugeAndTau).
		if ( !warmFrom.empty() )
			text += "\n[initialguess]\nType = \"gridfunction\"\nFile = \"" + warmFrom + "\"\n";
		return text;
	};
	auto makeMesh = [ & ]( char const *mesh, double plasmaSize )
	{
		std::string const config = std::string( scratch ) + "/" + mesh + ".toml";
		std::ofstream( config ) << coupled( "mesh", 2, 0, mesh, plasmaSize, false );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/" + mesh + ".log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make " << mesh );
	};
	makeMesh( "ladder-gf1.msh", 0.1 );
	makeMesh( "ladder-gf1-manta.msh", 0.01 );

	// The fixed radius reads the re-posed tables and starts warm; the
	// midplane gauge reads the case's own tables and starts cold.
	meq::ProfileTables gauged;
	if ( fixedRadius )
	{
		std::string warm;
		gauged = gf1InTheFixedRadiusGauge( 0.2, &warm );
		warmFrom = warm;
	}

	std::vector<double> labels, weights;
	gaussLegendre( lineCount, 0.0, 1.0, labels, weights );
	meq::SplineProfile const omega( readTable( "omega" ) );

	struct Rung
	{
		std::string name;
		int degree, refinements;
		char const *mesh;
		double plasmaSize;
		bool adaptive;
	};
	std::vector<Rung> const rungs = {
		{ "k=2 L0", 2, 0, "ladder-gf1.msh", 0.1, false },
		{ "k=2 L1", 2, 1, "ladder-gf1.msh", 0.1, false },
		{ "k=2 L2", 2, 2, "ladder-gf1.msh", 0.1, false },
		{ "k=3 L0", 3, 0, "ladder-gf1.msh", 0.1, false },
		{ "k=3 L1", 3, 1, "ladder-gf1.msh", 0.1, false },
		{ "k=3 L2", 3, 2, "ladder-gf1.msh", 0.1, false },
		{ "k=3 adaptive", 3, 0, "ladder-gf1.msh", 0.1, true },
		{ "k=3 PlasmaSize 0.01", 3, 0, "ladder-gf1-manta.msh", 0.01, false },
		{ "k=4 L0", 4, 0, "ladder-gf1.msh", 0.1, false },
		{ "k=4 L1", 4, 1, "ladder-gf1.msh", 0.1, false },
		{ "k=4 L2", 4, 2, "ladder-gf1.msh", 0.1, false },
	};
	std::vector<std::map<std::string, std::vector<double>>> readings;
	std::vector<double> seconds, extracting;
	std::vector<std::size_t> dofs;
	// MEQ_LADDER_SKIP: rung names, comma-separated, left out of this run.
	std::string const skip = std::getenv( "MEQ_LADDER_SKIP" ) ? std::getenv( "MEQ_LADDER_SKIP" ) : "";
	for ( Rung const &rung : rungs )
	{
		if ( !skip.empty() && ( "," + skip + "," ).find( "," + rung.name + "," ) != std::string::npos )
		{
			std::printf( "  %-20s skipped\n", rung.name.c_str() );
			readings.emplace_back();
			seconds.push_back( 0.0 );
			extracting.push_back( 0.0 );
			dofs.push_back( 0 );
			continue;
		}
		std::string const prefix = "ladder-k" + std::to_string( rung.degree ) + "l"
		                           + std::to_string( rung.refinements ) + ( rung.adaptive ? "a" : "" )
		                           + ( rung.plasmaSize < 0.1 ? "m" : "" );
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = coupled( prefix, rung.degree, rung.refinements, rung.mesh, rung.plasmaSize,
		                              rung.adaptive );
		options.meshReady = true;
		options.version = "GF1Mirror";
		options.profiles = gauged;
		options.mirrorDecisions.lines = labels;
		options.mirrorDecisions.nodes = 33;
		auto const started = std::chrono::steady_clock::now();
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0, prefix << " did not prepare" );
		int const solved = run.solve();
		seconds.push_back( std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count() );
		// A rung that does not solve -- on GF1's coarse meshes the cut rule
		// refuses elements both labels cut -- is reported and left out.
		if ( !( solved == 0 || solved == meq::TargetsNotMet ) )
		{
			std::printf( "  %-20s did not solve (exit %d) in %8.1f s\n", rung.name.c_str(), solved,
			             seconds.back() );
			std::fflush( stdout );
			readings.emplace_back();
			extracting.push_back( 0.0 );
			dofs.push_back( 0 );
			continue;
		}
		auto const solvedAt = std::chrono::steady_clock::now();
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run.snapshot();
		extracting.push_back( std::chrono::duration<double>( std::chrono::steady_clock::now() - solvedAt ).count() );
		dofs.push_back( state->state.size() );
		meq::MirrorGeometry const &family = *state->mirror;
		std::map<std::string, std::vector<double>> r;
		r[ "psi_inner" ] = { state->psiInner };
		r[ "psi_bnd" ] = { state->psiBoundary };
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			r[ "V'" ].push_back( line.vPrime );
			r[ "B_mid" ].push_back( line.bMidplane );
			r[ "L_par" ].push_back( line.lengthLower );
			r[ "L_par" ].push_back( line.lengthUpper );
			r[ "B_j" ].insert( r[ "B_j" ].end(), line.field.begin(), line.field.end() );
			r[ "R_j" ].insert( r[ "R_j" ].end(), line.radius.begin(), line.radius.end() );
		}
		// The contents: each half of
		// a line CGL in s on its own arc length, the band by Gauss in psi_N.
		meq::Configuration const config = meq::Configuration::fromString( options.configText, options.configPath, "" );
		std::shared_ptr<meq::NormalisedSource> const made
			= meq::makeNormalisedSource( config.getSource(), options.configPath, gauged );
		auto *source = dynamic_cast<meq::NormalisedRotatingSource *>( made.get() );
		BOOST_TEST_REQUIRE( source != nullptr );
		source->setNormalisation( state->psiInner, state->psiBoundary );
		if ( !fixedRadius )
			source->setMidplaneCrossing( std::make_shared<meq::SplineProfile const>( run.midplaneCrossing() ) );
		std::size_t const species = config.getSource().getRotating().species.size();
		std::size_t const nodes = family.s.size();
		int const half = static_cast<int>( ( nodes - 1 )/2 );
		std::vector<double> const cc = clenshawCurtis( half );
		double const span = state->psiBoundary - state->psiInner;
		std::vector<double> particles( species, 0.0 );
		double angular = 0.0;
		for ( std::size_t l = 0; l < family.lines.size(); ++l )
		{
			meq::MirrorFieldLine const &line = family.lines[ l ];
			double const psi = state->psiInner + span*labels[ l ];
			std::vector<double> n( species, 0.0 );
			double momentum = 0.0;
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double w = 0.0;
				if ( static_cast<int>( j ) <= half )
					w += line.lengthLower*cc[ static_cast<std::size_t>( half ) - j ];
				if ( static_cast<int>( j ) >= half )
					w += line.lengthUpper*cc[ j - static_cast<std::size_t>( half ) ];
				for ( std::size_t sp = 0; sp < species; ++sp )
				{
					double const density = source->density( sp, line.radius[ j ], psi );
					n[ sp ] += w*density/line.field[ j ];
					momentum += w*config.getSource().getRotating().species[ sp ].mass*density
					            *line.radius[ j ]*line.radius[ j ]/line.field[ j ];
				}
			}
			double const dpsi = std::fabs( span )*weights[ l ];
			for ( std::size_t sp = 0; sp < species; ++sp )
				particles[ sp ] += 2.0*M_PI*dpsi*n[ sp ];
			angular += 2.0*M_PI*dpsi*omega( 1.0 - labels[ l ] )*momentum;
		}
		r[ "contents" ] = particles;
		r[ "contents" ].push_back( angular );
		readings.push_back( r );
		std::printf( "  %-20s solved in %8.1f s, %9zu unknowns, snapshot (the extraction) %8.1f s\n",
		             rung.name.c_str(), seconds.back(), dofs.back(), extracting.back() );
		std::printf( "  %-20s each line's band nodes:", "" );
		for ( meq::MirrorFieldLine const &line : family.lines )
			std::printf( " %zu", line.modes );
		std::printf( "\n" );
		std::fflush( stdout );
	}

	std::vector<std::string> const slots = { "psi_inner", "psi_bnd", "V'", "B_mid", "L_par", "B_j", "R_j",
	                                         "contents" };
	std::printf( "\n  GF1 as the coupling poses it, against %s: the largest difference over each slot's "
	             "values against their largest\n  %-20s", rungs.back().name.c_str(), "" );
	for ( std::string const &slot : slots )
		std::printf( " %10s", slot.c_str() );
	std::printf( " %10s %10s\n", "worst", "seconds" );
	BOOST_TEST_REQUIRE( !readings.back().empty(), "the reference, " << rungs.back().name << ", did not solve" );
	for ( std::size_t i = 0; i + 1 < rungs.size(); ++i )
	{
		std::printf( "  %-20s", rungs[ i ].name.c_str() );
		if ( readings[ i ].empty() )
		{
			std::printf( " did not solve\n" );
			continue;
		}
		double worstSlot = 0.0;
		for ( std::string const &slot : slots )
		{
			std::vector<double> const &a = readings[ i ].at( slot );
			std::vector<double> const &b = readings.back().at( slot );
			double worst = 0.0, scale = 0.0;
			for ( std::size_t j = 0; j < b.size(); ++j )
			{
				worst = std::max( worst, std::fabs( a[ j ] - b[ j ] ) );
				scale = std::max( scale, std::fabs( b[ j ] ) );
			}
			std::printf( " %10.2e", worst/scale );
			worstSlot = std::max( worstSlot, worst/scale );
		}
		std::printf( " %10.2e %10.1f\n", worstSlot, seconds[ i ] );
	}
	std::printf( "  %-20s %10s ... solved in %.1f s\n", rungs.back().name.c_str(), "(reference)",
	             seconds.back() );
}

BOOST_AUTO_TEST_CASE( theCouplingsResolutionLadder, *boost::unit_test::disabled() )
{
	resolutionLadder( true );
}

/*
 * THE SAME LADDER IN THE MIDPLANE GAUGE, cold, on the case's own tables and
 * the following tau: the gauge the coupling's fixed radius re-poses, solved
 * where the fixed radius stalls (theCoupledGF1AgainstGaugeAndTau).
 */
BOOST_AUTO_TEST_CASE( theCouplingsResolutionLadderInTheMidplaneGauge, *boost::unit_test::disabled() )
{
	resolutionLadder( false );
}

/*
 * AN INSTRUMENT, RUN BY NAME: WHY GF1 DOES NOT SOLVE COLD AS THE COUPLING
 * POSES IT (M-SESSION-11). The same plasma at k = 2 on the case's mesh, cold
 * from the vacuum, on the cut rule, in the 3 x 2 of gauge -- the midplane
 * gauge as it ships, the fixed radius with the same plasma's tables, or the
 * vacuum's midplane crossing with the case's tables -- and stabilisation --
 * the case's fixed Tau = 30, or the host's following tau.
 */
BOOST_AUTO_TEST_CASE( theCoupledGF1AgainstGaugeAndTau, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/ladder-mesh.toml";
		std::string text = configText( "mesh", false );
		std::size_t const at = text.find( "File = \"gf1-mirror.msh\"" );
		text.replace( at, std::strlen( "File = \"gf1-mirror.msh\"" ), "File = \"ladder-gf1.msh\"" );
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/ladder-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0 );
	}
	meq::ProfileTables const gauged = gf1InTheFixedRadiusGauge( 0.2 );
	std::printf( "\n  GF1, k = 2, the case's mesh, cold, the cut rule:\n" );
	for ( int const gauge : { 0, 1, 2 } )   // midplane, fixed radius, vacuum midplane
		for ( bool const following : { false, true } )
		{
			bool const fixedRadius = gauge == 1;
			std::string text = configText( "cross", false );
			auto replace = [ &text ]( std::string const &from, std::string const &to )
			{
				std::size_t const at = text.find( from );
				BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
				text.replace( at, from.size(), to );
			};
			replace( "File = \"gf1-mirror.msh\"", "File = \"ladder-gf1.msh\"" );
			if ( following )
				replace( "\nTauScaling = \"diffusion\"\nTau = 30.0\n", "\n" );
			if ( fixedRadius )
				replace( "\nGauge = \"midplane\"\n", "\nReferenceRadius = 0.2\n" );
			if ( gauge == 2 )
				replace( "\nGauge = \"midplane\"\n", "\nGauge = \"vacuum-midplane\"\n" );
			meq::RunOptions options;
			options.configPath = "cross.toml";
			options.configText = text;
			options.meshReady = true;
			options.version = "GF1Mirror";
			if ( fixedRadius )
				options.profiles = gauged;
			auto const started = std::chrono::steady_clock::now();
			meq::Run run( options );
			BOOST_TEST_REQUIRE( run.prepare() == 0 );
			int const code = run.solve();
			double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
			std::printf( "  %-16s %-17s exit %d, %d Newton steps, %.1f s",
			             gauge == 0 ? "midplane" : gauge == 1 ? "fixed radius" : "vacuum midplane",
			             following ? "following tau" : "Tau = 30", code,
			             code == 0 ? run.snapshot()->newtonIterations : -1, seconds );
			if ( code == 0 )
				std::printf( ", psi_inner %.8e, psi_bnd %.8e", run.snapshot()->psiInner, run.snapshot()->psiBoundary );
			std::printf( "\n" );
			std::fflush( stdout );
		}
}

/*
 * AN INSTRUMENT, RUN BY NAME: THE FIXED RADIUS'S STALL AGAINST ITS TABLES
 * (MEASUREMENTS.md M-SESSION-11). GF1 re-posed in the fixed-radius gauge, k = 2
 * on the case's mesh, cold, Tau = 30, stalls at a residual near 1e-6 that the
 * midplane gauge passes in 7 steps. Each arm changes ONE thing in how the
 * re-posed tables are read against the first: the slopes (the closure's
 * analytic ones for central differences), or the answer they are read off
 * (k = 4 for k = 3). A floor that moves with the tables is theirs.
 */
BOOST_AUTO_TEST_CASE( theFixedRadiusStallAgainstItsTables, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/ladder-mesh.toml";
		std::string text = configText( "mesh", false );
		std::size_t const at = text.find( "File = \"gf1-mirror.msh\"" );
		text.replace( at, std::strlen( "File = \"gf1-mirror.msh\"" ), "File = \"ladder-gf1.msh\"" );
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/ladder-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0 );
	}
	struct Arm
	{
		char const *name;
		GaugeReading reading;
	};
	std::vector<Arm> const arms = {
		{ "k=3 L1, central slopes", { 3, 1, false } },
		{ "k=3 L1, analytic slopes", { 3, 1, true } },
		{ "k=4 L1, central slopes", { 4, 1, false } },
	};
	for ( Arm const &arm : arms )
	{
		meq::ProfileTables const gauged = gf1InTheFixedRadiusGauge( 0.2, nullptr, arm.reading );
		std::string text = configText( "stall", false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "File = \"gf1-mirror.msh\"", "File = \"ladder-gf1.msh\"" );
		replace( "\nGauge = \"midplane\"\n", "\nReferenceRadius = 0.2\n" );
		meq::RunOptions options;
		options.configPath = "stall.toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "GF1Mirror";
		options.profiles = gauged;
		auto const started = std::chrono::steady_clock::now();
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		int const code = run.solve();
		double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - started ).count();
		std::printf( "  STALL ARM %-26s exit %d, %d Newton steps, %.1f s\n", arm.name, code,
		             code == 0 ? run.snapshot()->newtonIterations : -1, seconds );
		std::fflush( stdout );
	}
}

/*
 * AN INSTRUMENT, RUN BY NAME: IS THE RE-POSED PROBLEM THE SAME PLASMA?
 * (MEASUREMENTS.md M-SESSION-11.) The fixed radius's tables are read off the
 * k = 3, level 1 answer in the midplane gauge, so on that mesh and degree that
 * answer should solve the re-posed problem to the tables' interpolation: its
 * first residual there small, and Newton home in a step or two. Each run
 * starts from that answer's .nc on its own mesh and degree, Tau = 30 as it
 * was solved: the midplane gauge (an exact restart, the baseline) and the
 * fixed radius, each capped at one Newton step to print its first residual,
 * and the fixed radius uncapped.
 */
BOOST_AUTO_TEST_CASE( theFixedRadiusAtItsReference, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/ladder-mesh.toml";
		std::string text = configText( "mesh", false );
		std::size_t const at = text.find( "File = \"gf1-mirror.msh\"" );
		text.replace( at, std::strlen( "File = \"gf1-mirror.msh\"" ), "File = \"ladder-gf1.msh\"" );
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/ladder-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0 );
	}
	std::string warm;
	meq::ProfileTables const gauged = gf1InTheFixedRadiusGauge( 0.2, &warm );
	std::fflush( stdout );
	struct Arm
	{
		char const *name;
		bool fixedRadius;
		int cap;
		bool cutRule;
	};
	for ( Arm const &arm : { Arm{ "midplane, one step", false, 1, true }, Arm{ "fixed radius, one step", true, 1, true },
	                         Arm{ "fixed radius", true, 0, true }, Arm{ "midplane, fixed rule", false, 0, false },
	                         Arm{ "fixed radius, fixed rule", true, 0, false } } )
	{
		// MEQ_REFERENCE_ARMS=fixed-rule runs the last two alone.
		char const *only = std::getenv( "MEQ_REFERENCE_ARMS" );
		if ( only != nullptr && std::string( only ) == "fixed-rule" && arm.cutRule )
			continue;
		std::string text = configText( "reference", false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "File = \"gf1-mirror.msh\"", "File = \"ladder-gf1.msh\"" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = 3\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = 1\n" );
		if ( arm.fixedRadius )
			replace( "\nGauge = \"midplane\"\n", "\nReferenceRadius = 0.2\n" );
		if ( arm.cap > 0 )
			replace( "\nNewtonMaxIterations = 30\n", "\nNewtonMaxIterations = " + std::to_string( arm.cap ) + "\n" );
		if ( !arm.cutRule )
			replace( "\n[discretisation]\n", "\n[discretisation]\nCutRule = false\n" );
		text += "\n[initialguess]\nType = \"gridfunction\"\nFile = \"" + warm + "\"\n";
		meq::RunOptions options;
		options.configPath = "reference.toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "GF1Mirror";
		if ( arm.fixedRadius )
			options.profiles = gauged;
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		int const code = run.solve();
		std::printf( "  REFERENCE ARM %-24s exit %d, %d Newton steps", arm.name, code,
		             code == 0 ? run.snapshot()->newtonIterations : -1 );
		if ( code == 0 )
			std::printf( ", psi_inner %.10e, psi_bnd %.10e", run.snapshot()->psiInner, run.snapshot()->psiBoundary );
		std::printf( "\n" );
		std::fflush( stdout );
	}
}

/*
 * AN INSTRUMENT, RUN BY NAME: THE FIXED RADIUS'S SOURCE AGAINST ITS OWN
 * DIFFERENCES (MEASUREMENTS.md M-SESSION-11). GF1 in the fixed-radius gauge
 * takes a Newton step that is not one -- from the reference answer, where its
 * residual is 5e-5, one step leaves a third of it. The pointwise derivatives
 * the Jacobian is built from, dF/dpsi and dF/dpsi_inner, dF/dpsi_bnd, against
 * central differences of F at the reference's labels, over the box.
 */
BOOST_AUTO_TEST_CASE( theFixedRadiusSourceAgainstItsDifferences, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/ladder-mesh.toml";
		std::string text = configText( "mesh", false );
		std::size_t const at = text.find( "File = \"gf1-mirror.msh\"" );
		text.replace( at, std::strlen( "File = \"gf1-mirror.msh\"" ), "File = \"ladder-gf1.msh\"" );
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/ladder-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0 );
	}
	std::pair<double, double> labels;
	std::vector<double> gridR, gridZ;
	for ( double r = 0.0025; r < 0.6; r += 0.005 )
		for ( double z = -1.5; z <= 1.5; z += 0.01 )
		{
			gridR.push_back( r );
			gridZ.push_back( z );
		}
	meq::Run::Samples solved;
	std::shared_ptr<meq::SplineProfile const> crossing;
	meq::ProfileTables const gauged = gf1InTheFixedRadiusGauge( 0.2, nullptr, {}, &labels,
		[ & ]( meq::Run &run )
		{
			solved = run.sampleAt( gridR, gridZ );
			crossing = std::make_shared<meq::SplineProfile const>( run.midplaneCrossing() );
		} );
	std::string text = configText( "differences", false );
	std::size_t const at = text.find( "\nGauge = \"midplane\"\n" );
	BOOST_TEST_REQUIRE( at != std::string::npos );
	text.replace( at, std::strlen( "\nGauge = \"midplane\"\n" ), "\nReferenceRadius = 0.2\n" );
	meq::Configuration const config = meq::Configuration::fromString( text, "differences.toml", "" );
	std::shared_ptr<meq::NormalisedSource> const made
		= meq::makeNormalisedSource( config.getSource(), "differences.toml", gauged );
	auto *source = dynamic_cast<meq::NormalisedRotatingSource *>( made.get() );
	BOOST_TEST_REQUIRE( source != nullptr );
	double const inner = labels.first, outer = labels.second, span = inner - outer;
	auto at3 = [ & ]( double a, double b, double r, double z, double psi )
	{
		source->setNormalisation( a, b );
		return source->fInsidePlasma( r, z, psi );
	};
	double worstPsi = 0.0, worstInner = 0.0, worstOuter = 0.0, scale = 0.0;
	char wherePsi[ 160 ] = "", whereInner[ 160 ] = "", whereOuter[ 160 ] = "";
	for ( double r = 0.105; r < 0.35; r += 0.01 )
		for ( double z : { 0.0, 0.3, 0.7, 1.1, 1.4 } )
			for ( double x = 0.01; x < 1.0; x += 0.0123 )
			{
				double const psi = outer + x*span;
				double const h = 1.0e-6*std::fabs( span );
				source->setNormalisation( inner, outer );
				double const value = source->fInsidePlasma( r, z, psi );
				double const dPsi = source->dFdPsiInsidePlasma( r, z, psi );
				double dInner = 0.0, dOuter = 0.0;
				source->normalisationDerivativesInsidePlasma( r, z, psi, dInner, dOuter );
				double const fdPsi = ( at3( inner, outer, r, z, psi + h ) - at3( inner, outer, r, z, psi - h ) )/( 2.0*h );
				double const fdInner = ( at3( inner + h, outer, r, z, psi ) - at3( inner - h, outer, r, z, psi ) )/( 2.0*h );
				double const fdOuter = ( at3( inner, outer + h, r, z, psi ) - at3( inner, outer - h, r, z, psi ) )/( 2.0*h );
				scale = std::max( { scale, std::fabs( value )/std::fabs( span ), std::fabs( fdPsi ) } );
				auto note = [ & ]( double analytic, double difference, double &worst, char *where )
				{
					double const gap = std::fabs( analytic - difference );
					if ( gap > worst )
					{
						worst = gap;
						std::snprintf( where, 160, "R %.3f z %.2f Psi %.4f: %.6e against %.6e", r, z, x, analytic,
						               difference );
					}
				};
				note( dPsi, fdPsi, worstPsi, wherePsi );
				note( dInner, fdInner, worstInner, whereInner );
				note( dOuter, fdOuter, worstOuter, whereOuter );
			}
	source->setNormalisation( inner, outer );
	// F on the solved state, in both gauges: the same plasma point by point,
	// and the spread of |F| the residual sums.
	{
		std::string mid = configText( "differences-mid", false );
		meq::Configuration const midConfig = meq::Configuration::fromString( mid, "differences-mid.toml", "" );
		std::shared_ptr<meq::NormalisedSource> const midMade
			= meq::makeNormalisedSource( midConfig.getSource(), "differences-mid.toml", {} );
		auto *midSource = dynamic_cast<meq::NormalisedRotatingSource *>( midMade.get() );
		BOOST_TEST_REQUIRE( midSource != nullptr );
		midSource->setNormalisation( inner, outer );
		midSource->setMidplaneCrossing( crossing );
		std::vector<double> fixedValues, midValues;
		double worstGap = 0.0, largest = 0.0;
		char where[ 200 ] = "";
		for ( std::size_t i = 0; i < gridR.size(); ++i )
		{
			if ( !solved.inside[ i ] || solved.extrapolated[ i ] || !std::isfinite( solved.psi[ i ] ) )
				continue;
			double const x = ( solved.psi[ i ] - outer )/span;
			if ( !( x > 0.0 && x <= 1.0 ) )
				continue;
			double const a = source->fInsidePlasma( gridR[ i ], gridZ[ i ], solved.psi[ i ] );
			double const b = midSource->fInsidePlasma( gridR[ i ], gridZ[ i ], solved.psi[ i ] );
			fixedValues.push_back( std::fabs( a ) );
			midValues.push_back( std::fabs( b ) );
			largest = std::max( largest, std::fabs( b ) );
			if ( std::fabs( a - b ) > worstGap )
			{
				worstGap = std::fabs( a - b );
				std::snprintf( where, sizeof where, "R %.4f z %.3f Psi %.4f: %.6e against %.6e", gridR[ i ],
				               gridZ[ i ], x, a, b );
			}
		}
		auto spread = []( std::vector<double> v )
		{
			std::sort( v.begin(), v.end() );
			char out[ 160 ];
			std::snprintf( out, sizeof out, "median %.3e, 99%% %.3e, max %.3e, max/median %.3e", v[ v.size()/2 ],
			               v[ static_cast<std::size_t>( 0.99*v.size() ) ], v.back(), v.back()/v[ v.size()/2 ] );
			return std::string( out );
		};
		std::printf( "\n  F ON THE SOLVED STATE, %zu grid points in the plasma:\n    fixed radius  |F| %s\n"
		             "    midplane      |F| %s\n    worst |F_fixed - F_mid| %.3e (%.2e of max |F_mid|), %s\n",
		             fixedValues.size(), spread( fixedValues ).c_str(), spread( midValues ).c_str(), worstGap,
		             worstGap/largest, where );
	}
	std::printf( "\n  THE FIXED RADIUS'S SOURCE AGAINST ITS DIFFERENCES, at psi_inner %.8e, psi_bnd %.8e; "
	             "the scale max( |F|/|span|, |dF/dpsi| ) %.3e\n", inner, outer, scale );
	std::printf( "    dF/dpsi        worst gap %.3e (%.2e of the scale), %s\n", worstPsi, worstPsi/scale, wherePsi );
	std::printf( "    dF/dpsi_inner  worst gap %.3e (%.2e of the scale), %s\n", worstInner, worstInner/scale, whereInner );
	std::printf( "    dF/dpsi_bnd    worst gap %.3e (%.2e of the scale), %s\n", worstOuter, worstOuter/scale, whereOuter );
}

/*
 * AN INSTRUMENT, RUN BY NAME: THE FIXED RADIUS'S STALL AGAINST R_ref
 * (MEASUREMENTS.md M-SESSION-11). One thing changes: where the re-posed
 * tables are read. Each R_ref's tables are read off the same k = 3, level 1
 * answer in the midplane gauge, and the fixed radius starts from that answer
 * on its own mesh and degree, Tau = 30. Beside each, the carbon table's
 * spread (its largest knot value over its smallest) -- how far the gauge
 * carries the centrifugal factor away from where the plasma is.
 */
BOOST_AUTO_TEST_CASE( theFixedRadiusStallAgainstTheReferenceRadius, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/ladder-mesh.toml";
		std::string text = configText( "mesh", false );
		std::size_t const at = text.find( "File = \"gf1-mirror.msh\"" );
		text.replace( at, std::strlen( "File = \"gf1-mirror.msh\"" ), "File = \"ladder-gf1.msh\"" );
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/ladder-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0 );
	}
	// MEQ_REFERENCE_RADII: the radii, comma-separated, in place of these.
	std::vector<double> radii = { 0.12, 0.2, 0.3 };
	if ( char const *given = std::getenv( "MEQ_REFERENCE_RADII" ) )
	{
		radii.clear();
		std::stringstream list( given );
		std::string item;
		while ( std::getline( list, item, ',' ) )
			radii.push_back( std::stod( item ) );
	}
	for ( double const referenceRadius : radii )
	{
		std::string warm;
		meq::ProfileTables const gauged = gf1InTheFixedRadiusGauge( referenceRadius, &warm );
		meq::ProfileTable const &carbon = gauged.at( "species.carbon.Density" );
		double low = std::numeric_limits<double>::infinity(), high = 0.0;
		for ( meq::Knot const &k : carbon.knots )
		{
			low = std::min( low, std::fabs( k.value ) );
			high = std::max( high, std::fabs( k.value ) );
		}
		std::string text = configText( "radius", false );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
			text.replace( at, from.size(), to );
		};
		char radius[ 64 ];
		std::snprintf( radius, sizeof radius, "%.17g", referenceRadius );
		replace( "File = \"gf1-mirror.msh\"", "File = \"ladder-gf1.msh\"" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = 3\n" );
		replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = 1\n" );
		replace( "\nGauge = \"midplane\"\n", std::string( "\nReferenceRadius = " ) + radius + "\n" );
		text += "\n[initialguess]\nType = \"gridfunction\"\nFile = \"" + warm + "\"\n";
		meq::RunOptions options;
		options.configPath = "radius.toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "GF1Mirror";
		options.profiles = gauged;
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0 );
		int const code = run.solve();
		std::printf( "  R_REF ARM %.2f: carbon's table spans %.3e (%.3e to %.3e), exit %d, %d Newton steps\n",
		             referenceRadius, high/low, low, high, code, code == 0 ? run.snapshot()->newtonIterations : -1 );
		std::fflush( stdout );
	}
}

/*
 * GF1 THROUGH A SESSION IN THE MIDPLANE GAUGE (MANTA-EQUILIBRIUM-PLAN.md, DM3,
 * MC-0): the gauge's knots ride the snapshot as border unknowns. k = 2 on the
 * case's mesh, the cut rule and the host's following tau, as a coupled run
 * poses it: an unchanged resolve takes no step and keeps the state and the
 * knots to the bit; Omega 1% up, resolved warm, reaches a cold run's state,
 * labels and knots to MEQ's 5e-7.
 */
BOOST_AUTO_TEST_CASE( gf1ResolvesWarmInTheMidplaneGauge )
{
	std::filesystem::create_directories( scratch );
	std::string text = configText( "session", false );
	{
		std::size_t const at = text.find( "\nTauScaling = \"diffusion\"\nTau = 30.0\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.replace( at, std::strlen( "\nTauScaling = \"diffusion\"\nTau = 30.0\n" ), "\n" );
		// AT GF1'S OWN 1e-14 AN UNCHANGED RESTART TAKES A STEP: it starts at
		// the converged residual, 2.3e-13, which the first solve accepted on
		// its relative tolerance (M-493's class). At 1e-12 the first solve
		// stops on the same step and the restart starts under it.
		std::size_t const tolerance = text.find( "\nNewtonAbsoluteTolerance = 1.0e-14\n" );
		BOOST_TEST_REQUIRE( tolerance != std::string::npos );
		text.replace( tolerance, std::strlen( "\nNewtonAbsoluteTolerance = 1.0e-14\n" ),
		              "\nNewtonAbsoluteTolerance = 1.0e-12\n" );
		std::string const mesh = std::string( scratch ) + "/session-mesh.toml";
		std::ofstream( mesh ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + mesh + " > " + scratch + "/session-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make GF1's mesh" );
	}
	meq::ProfileTable faster;
	faster.abscissa = meq::ProfileAbscissa::Psi;
	for ( meq::Knot k : readTable( "omega" ) )
	{
		k.value *= 1.01;
		k.derivative *= 1.01;
		faster.knots.push_back( k );
	}
	auto options = [ & ]()
	{
		meq::RunOptions o;
		o.configPath = "session.toml";
		o.configText = text;
		o.meshReady = true;
		o.version = "GF1Mirror";
		return o;
	};
	meq::Run run( options() );
	BOOST_TEST_REQUIRE( run.prepare() == 0 );
	BOOST_TEST_REQUIRE( run.solve() == 0 );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run.snapshot();
	BOOST_TEST_REQUIRE( !first->midplaneGaugeCrossings.empty(), "GF1 is in the midplane gauge" );

	BOOST_TEST_REQUIRE( run.resolve( {} ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const again = run.snapshot();
	BOOST_TEST( again->newtonIterations == 0 );
	BOOST_TEST( again->state == first->state );
	BOOST_TEST( again->midplaneGaugeCrossings == first->midplaneGaugeCrossings );

	BOOST_TEST_REQUIRE( run.resolve( { { "Omega", faster } } ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run.snapshot();
	meq::RunOptions coldOptions = options();
	coldOptions.profiles[ "Omega" ] = faster;
	meq::Run cold( coldOptions );
	BOOST_TEST_REQUIRE( cold.prepare() == 0 );
	BOOST_TEST_REQUIRE( cold.solve() == 0 );
	std::shared_ptr<meq::EquilibriumSnapshot const> const reference = cold.snapshot();
	auto gap = []( std::vector<double> const &a, std::vector<double> const &b )
	{
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		double worst = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
		{
			worst = std::max( worst, std::abs( a[ i ] - b[ i ] ) );
			scale = std::max( scale, std::abs( b[ i ] ) );
		}
		return worst/scale;
	};
	double const state = gap( warm->state, reference->state );
	double const knots = gap( warm->midplaneGaugeCrossings, reference->midplaneGaugeCrossings );
	double const labels = std::max( std::abs( warm->psiInner - reference->psiInner )/std::abs( reference->psiInner ),
	                                 std::abs( warm->psiBoundary - reference->psiBoundary )/std::abs( reference->psiBoundary ) );
	std::printf( "\n  GF1 THROUGH A SESSION, midplane gauge, Omega 1%% up: warm %d Newton steps, cold %d; "
	             "warm against cold: state %.3e, labels %.3e, knots %.3e\n", warm->newtonIterations,
	             reference->newtonIterations, state, labels, knots );
	BOOST_TEST( state < 5.0e-7, "the warm resolve's state is " << state << " of its max from the cold run's" );
	BOOST_TEST( labels < 5.0e-7, "a label is " << labels << " from the cold run's" );
	BOOST_TEST( knots < 5.0e-7, "a knot is " << knots << " from the cold run's" );
}
