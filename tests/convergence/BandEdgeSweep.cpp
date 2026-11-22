// PYTHON-PLAN.md PY-6's acceptance for MEQ's band-edge extension: ON A SWEEP
// OF alpha, THE KEY RESULTS ARE NEARLY INDEPENDENT OF alpha.
//
// THE PROBLEM is GF1 (tools/geq-benchmark/cases/gf1, gf1.py's docstring):
// the rotating source in the midplane gauge, three species, on the box, on
// the exact cut rule (the box's default), at k = 2 on the case's own mesh --
// a working point that converges from the vacuum. Its tables are 1025 knots
// uniform in Psi.
//
// EACH alpha hands the case's tables over on the band psi_N in [ alpha,
// 1 - alpha ] alone, as MaNTA would, at the tables' own knots -- alpha a
// multiple of their spacing, 1/1024, so the band is the case's profile
// unchanged -- through meq::RunOptions::bandProfiles, as the Python module
// runs it; and EACH IS COMPARED WITH ITS CONTROL, the case's own tables on
// all of [ 0, 1 ] at the same MirrorBandEdge, so that the extension beyond
// the band is the only difference between the two.
//
// WHAT MOVES, on a fixed interior band psi_N in [ 0.15, 0.85 ] inside every
// alpha's, as the largest change relative to the control's largest value:
//
//   profiles  the true-midplane density of each species at fixed midplane
//             radii, n_s( R, 0 ), the closure's at the solved psi;
//   geometry  PY-5's lines at fixed psi_N: V', L_par, B at the midplane and
//             the throats, R_max, and R and B at every node;
//   field     B_Z along z = 0 at fixed radii;
//   contents  each species' particle content and the angular momentum
//             between the band's surfaces, as tube contents, int dpsi
//             2 pi int n dl/B and int dpsi 2 pi omega int sum m n R^2 dl/B.
//
// THE BOUND: each moves by at most C r( alpha ), r the largest edge ratio the
// run reports (band_edge_*: each n_s and |F|/R at both band edges against its
// peak), C the measured multiple -> MEASUREMENTS.md M-570.

#define BOOST_TEST_MODULE BandEdgeSweep
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "SourceTree.hpp"

#include "meq/BandEdge.hpp"
#include "meq/Config.hpp"
#include "meq/Dataset.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Run.hpp"
#include "meq/SourceFactory.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <variant>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "BandEdgeSweep makes GF1's mesh with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "band-edge-scratch";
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
	/// with the lines written at a node count fixed across the sweep, alpha
	/// and, for a band run, TemperatureScale taken into the tables.
	std::string configText( std::string const &prefix, double alpha, bool band,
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
		replace( "File = \"mirror-gf1.msh\"", "File = \"band-edge-gf1.msh\"", false );
		replace( "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n", false );
		char number[ 64 ];
		std::snprintf( number, sizeof number, "%.17g", alpha );
		replace( "\nPrefix = \"mirror-gf1\"\n",
		         "\nPrefix = \"" + prefix + "\"\nFluxSurfaces = true\nMirrorLineCount = 17\n"
		         "MirrorNodeCount = 33\nMirrorBandEdge = " + number + "\n", false );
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

	double attribute( meq::Dataset const &file, std::string const &name )
	{
		meq::DatasetAttribute const *a = file.attribute( name );
		BOOST_TEST_REQUIRE( a != nullptr, "the .nc has no attribute " << name );
		if ( auto const *d = std::get_if<std::vector<double>>( &a->value ) )
			return d->front();
		return std::get<std::vector<int>>( a->value ).front();
	}

	/// One run's readings on the interior band.
	struct Reading
	{
		double edgeRatio = 0.0;
		std::map<std::string, std::vector<double>> groups;  // quantity -> values
		std::map<std::string, std::string> groupOf;
	};

	double const bandLow = 0.15, bandHigh = 0.85;

	/// C, the multiple of the edge ratio the key results may move by: the
	/// largest over the sweep is 8.2e-3, at alpha = 123/1024 (M-570).
	double const bandEdgeSweepMultiple = 1.0e-2;
	int const lineCount = 12;

	/// Solve one configuration with these tables, and read it. Empty
	/// @a radii are set to this run's crossings of the interior band, which
	/// the reference's run does for the sweep.
	Reading solveAndRead( std::string const &prefix, double alpha, meq::ProfileTables const &tables,
	                      meq::BandProfiles const &bands, std::vector<double> &radii,
	                      std::string const &sourceKeys = std::string() )
	{
		meq::RunOptions options;
		options.configPath = prefix + ".toml";
		options.configText = configText( prefix, alpha, !bands.empty(), sourceKeys );
		options.meshReady = true;
		options.version = "BandEdgeSweep";
		options.profiles = tables;
		options.bandProfiles = bands;
		meq::Run run( options );
		BOOST_TEST_REQUIRE( run.prepare() == 0, prefix << " did not prepare" );
		BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
		BOOST_TEST_REQUIRE( run.write() == 0, prefix << " did not write" );
		std::shared_ptr<meq::Dataset const> const file = run.dataset();

		Reading out;
		for ( std::string const side : { "inner", "outer" } )
		{
			for ( std::string const species : { "electron", "deuterium", "carbon" } )
				out.edgeRatio = std::max( out.edgeRatio,
				                          attribute( *file, "band_edge_density_ratio_" + side + "_" + species ) );
			out.edgeRatio = std::max( out.edgeRatio, attribute( *file, "band_edge_source_ratio_" + side ) );
		}
		double const psiInner = attribute( *file, "psi_axis" );
		double const psiBoundary = attribute( *file, "psi_boundary" );
		double const span = psiBoundary - psiInner;  // psi = psi_inner + span psi_N

		// The source this run solved with, rebuilt from the same tables, the
		// band ones extended as the run extends them, at the answer's labels
		// and crossing: the closure's densities wherever they are wanted.
		meq::Configuration const config = meq::Configuration::fromString( options.configText, options.configPath, "" );
		meq::ProfileTables all = tables;
		for ( auto const &entry : bands )
		{
			meq::BandEdgeOptions o;
			o.alpha = alpha;
			o.edgeOrder = config.getSource().bandEdgeOrder.value_or( config.getDiscretisation().polynomialDegree );
			o.smoothness = config.getSource().bandEdgeSmoothness;
			o.intervals = config.getSource().bandEdgeIntervals;
			all[ entry.first ] = meq::BandEdgeExtension( o, meq::bandEdgeKindOfSlot( entry.first ) )
			                         .table( entry.second, meq::bandEdgeSignFree( entry.first ) );
		}
		std::shared_ptr<meq::NormalisedSource> const made
			= meq::makeNormalisedSource( config.getSource(), options.configPath, all );
		auto *source = dynamic_cast<meq::NormalisedRotatingSource *>( made.get() );
		BOOST_TEST_REQUIRE( source != nullptr );
		source->setNormalisation( psiInner, psiBoundary );
		source->setMidplaneCrossing( std::make_shared<meq::SplineProfile const>( run.midplaneCrossing() ) );
		std::size_t const species = config.getSource().getRotating().species.size();
		if ( radii.empty() )
		{
			meq::SplineProfile const crossing( run.midplaneCrossing() );
			double const inner = crossing( 1.0 - bandLow ), outer = crossing( 1.0 - bandHigh );
			for ( int i = 0; i <= 40; ++i )
				radii.push_back( inner + ( outer - inner )*i/40.0 );
			std::printf( "\n  GF1, k = 2: the interior band psi_N in [ %.2f, %.2f ] crosses z = 0 at R = %.4f "
			             "to %.4f m on the reference\n", bandLow, bandHigh, inner, outer );
		}

		// profiles: n_s( R, 0 ) at fixed radii; field: B_Z there.
		meq::Run::Samples const midplane = run.sampleAt( radii, std::vector<double>( radii.size(), 0.0 ) );
		for ( std::size_t i = 0; i < radii.size(); ++i )
		{
			for ( std::size_t sp = 0; sp < species; ++sp )
			{
				std::string const name = "n_" + config.getSource().getRotating().species[ sp ].name + "(R)";
				out.groups[ name ].push_back( source->density( sp, radii[ i ], midplane.psi[ i ] ) );
				out.groupOf[ name ] = "profiles";
			}
			out.groups[ "B_Z(R,0)" ].push_back( midplane.bZ[ i ] );
			out.groupOf[ "B_Z(R,0)" ] = "field";
		}

		// geometry: PY-5's lines at Gauss-Legendre psi_N on the interior
		// band, which the contents integrate over.
		std::vector<double> labels, weights;
		gaussLegendre( lineCount, bandLow, bandHigh, labels, weights );
		run.fluxSurfaces( std::string( scratch ) + "/" + prefix + "_surfaces.nc" );
		meq::Run::MirrorSurfaces const lines
			= run.mirrorSurfacesAt( labels, "psi_n", std::string( scratch ) + "/" + prefix + "_surfaces.nc" );
		std::map<std::string, std::vector<double>> line, node;
		for ( auto const &q : lines.lines )
			line[ q.first ] = q.second;
		for ( auto const &q : lines.nodes )
			node[ q.first ] = q.second;
		for ( std::string const name : { "V_prime", "L_parallel", "B_midplane", "B_throat_lower",
		                                 "B_throat_upper", "R_max" } )
		{
			BOOST_TEST_REQUIRE( line.count( name ) == 1u, "the lines have no " << name );
			out.groups[ name ] = line[ name ];
			out.groupOf[ name ] = "geometry";
		}
		for ( std::string const name : { "R", "B" } )
		{
			out.groups[ name + "(psi,s)" ] = node[ name ];
			out.groupOf[ name + "(psi,s)" ] = "geometry";
		}

		// contents: each half of a line is CGL in s on its own arc length, so
		// int g dl = L_lower int_{-1}^{0} g ds + L_upper int_0^1 g ds.
		std::size_t const nodes = lines.s.size();
		int const half = static_cast<int>( ( nodes - 1 )/2 );
		std::vector<double> const cc = clenshawCurtis( half );
		std::vector<double> particles( species, 0.0 );
		double angular = 0.0;
		// omega on the interior band, which every run reads unchanged: the
		// case's own table, in Psi.
		meq::SplineProfile const omega( readTable( "omega" ) );
		for ( int l = 0; l < lineCount; ++l )
		{
			double const psi = psiInner + span*labels[ l ];
			double const lower = line[ "L_parallel_lower" ][ l ];
			double const upper = line[ "L_parallel_upper" ][ l ];
			std::vector<double> n( species, 0.0 );
			double momentum = 0.0;
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				// Node j's weight in s: the lower half's CGL nodes are
				// j = 0 .. half, the upper's half .. 2 half, sharing s = 0.
				double w = 0.0;
				if ( static_cast<int>( j ) <= half )
					w += lower*cc[ static_cast<std::size_t>( half ) - j ];
				if ( static_cast<int>( j ) >= half )
					w += upper*cc[ j - static_cast<std::size_t>( half ) ];
				double const radius = node[ "R" ][ l*nodes + j ];
				double const field = node[ "B" ][ l*nodes + j ];
				for ( std::size_t sp = 0; sp < species; ++sp )
				{
					double const density = source->density( sp, radius, psi );
					n[ sp ] += w*density/field;
					momentum += w*config.getSource().getRotating().species[ sp ].mass*density*radius*radius/field;
				}
			}
			double const dpsi = std::fabs( span )*weights[ l ];
			for ( std::size_t sp = 0; sp < species; ++sp )
				particles[ sp ] += 2.0*M_PI*dpsi*n[ sp ];
			angular += 2.0*M_PI*dpsi*omega( 1.0 - labels[ l ] )*momentum;
		}
		for ( std::size_t sp = 0; sp < species; ++sp )
		{
			std::string const name = "N_" + config.getSource().getRotating().species[ sp ].name;
			out.groups[ name ] = { particles[ sp ] };
			out.groupOf[ name ] = "contents";
		}
		out.groups[ "L" ] = { angular };
		out.groupOf[ "L" ] = "contents";
		return out;
	}

	/// The largest relative change of each quantity, against the reference's
	/// largest magnitude of it.
	std::map<std::string, double> changes( Reading const &a, Reading const &reference )
	{
		std::map<std::string, double> out;
		for ( auto const &q : reference.groups )
		{
			std::vector<double> const &x = a.groups.at( q.first );
			double scale = 0.0, worst = 0.0;
			for ( std::size_t i = 0; i < x.size(); ++i )
			{
				scale = std::max( scale, std::fabs( q.second[ i ] ) );
				worst = std::max( worst, std::fabs( x[ i ] - q.second[ i ] ) );
			}
			out[ q.first ] = worst/scale;
		}
		return out;
	}
}

/*
 * THE SWEEP. The reference, then each alpha; printed as the edge ratio r and,
 * per group, the largest relative change and its multiple of r; asserted
 * against the measured multiple. The meshes are meq-run's, made once.
 */
BOOST_AUTO_TEST_CASE( theKeyResultsMoveByAMeasuredMultipleOfTheEdgeRatios )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << configText( "mesh", 0.05, false );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make GF1's mesh; see " << scratch << "/mesh.log" );
	}

	std::map<std::string, std::vector<meq::Knot>> files;
	for ( Slot const &s : slots )
		files[ s.slot ] = readTable( s.file );

	// The midplane radii the profiles and the field are read at: the first
	// control's own crossings of the interior band, fixed for the sweep.
	std::vector<double> radii;

	// The case's tables on the band [ m/1024, 1 - m/1024 ], at their own knots.
	auto bandsAt = [ & ]( int m )
	{
		double const alpha = m/1024.0;
		meq::BandProfiles bands;
		for ( Slot const &s : slots )
		{
			std::vector<meq::Knot> const &k = files[ s.slot ];
			meq::BandProfile b;
			// psi_N = 1 - Psi: knot i of the file is psi_N = 1 - i/1024, so the
			// band is knots 1024 - m down to m.
			for ( int i = 1024 - m; i >= m; --i )
			{
				double const scale = s.inElectronVolts ? electronVolt : 1.0;
				b.x.push_back( i == 1024 - m ? alpha : ( i == m ? 1.0 - alpha : 1.0 - k[ i ].psi ) );
				b.value.push_back( scale*k[ i ].value );
				b.derivative.push_back( -scale*k[ i ].derivative );
			}
			bands[ s.slot ] = b;
		}
		return bands;
	};

	/*
	 * EACH alpha AGAINST ITS OWN CONTROL: the case's own tables, no band
	 * table, solved at the same MirrorBandEdge. The two runs' line families
	 * then span one [ alpha, 1 - alpha ] and are read at the interior band
	 * through the same interpolation, which on this mesh is not negligible --
	 * B is read from q_h, which jumps at element faces, so two families over
	 * different bands disagree by about 1e-3 with nothing moved (M-570) --
	 * and the extension is the only difference.
	 */
	std::vector<int> const steps = { 20, 41, 61, 82, 102, 123 };  // alpha = m/1024
	std::map<std::string, double> worstMultiple;
	std::map<std::string, std::string> groupOf;
	bool headed = false;
	auto row = [ & ]( std::string const &label, Reading const &band, Reading const &control )
	{
		std::map<std::string, double> const d = changes( band, control );
		if ( !headed )
		{
			std::printf( "  %10s %10s", "alpha", "r" );
			for ( auto const &q : control.groups )
				std::printf( " %12.12s", q.first.c_str() );
			std::printf( "\n" );
			headed = true;
			groupOf = control.groupOf;
		}
		std::printf( "  %10s %10.3e", label.c_str(), band.edgeRatio );
		for ( auto const &q : d )
			std::printf( " %12.3e", q.second );
		std::printf( "\n  %10s %10s", "", "x r" );
		for ( auto const &q : d )
			std::printf( " %12.3e", q.second/band.edgeRatio );
		std::printf( "\n" );
		std::fflush( stdout );
		return d;
	};

	std::vector<std::pair<double, std::map<std::string, double>>> rows;
	std::map<int, Reading> controls;
	for ( int m : steps )
	{
		double const alpha = m/1024.0;
		char name[ 32 ];
		std::snprintf( name, sizeof name, "control%03d", m );
		controls[ m ] = solveAndRead( name, alpha, meq::ProfileTables(), meq::BandProfiles(), radii );
		std::snprintf( name, sizeof name, "alpha%03d", m );
		Reading const band = solveAndRead( name, alpha, meq::ProfileTables(), bandsAt( m ), radii );
		char label[ 32 ];
		std::snprintf( label, sizeof label, "%.5f", alpha );
		std::map<std::string, double> const d = row( label, band, controls[ m ] );
		for ( auto const &q : d )
			worstMultiple[ q.first ] = std::max( worstMultiple[ q.first ], q.second/band.edgeRatio );
		rows.push_back( { band.edgeRatio, d } );
	}

	// THE EXTENSION'S PARAMETERS OFF THEIR DEFAULTS, through the solve, at
	// alpha = 82/1024: the edge order j = 3 against the default k = 2, and a
	// C^2 join against C^1, each against the same control.
	std::vector<std::pair<double, std::map<std::string, double>>> offDefault;
	for ( std::string const keys : { std::string( "BandEdgeOrder = 3\n" ), std::string( "BandEdgeSmoothness = 2\n" ) } )
	{
		int const m = 82;
		bool const order = keys.find( "Order" ) != std::string::npos;
		Reading const band = solveAndRead( order ? "order3" : "smooth2", m/1024.0, meq::ProfileTables(),
		                                   bandsAt( m ), radii, keys );
		std::map<std::string, double> const d = row( order ? "j = 3" : "C^2", band, controls[ m ] );
		offDefault.push_back( { band.edgeRatio, d } );
	}

	/*
	 * THE BOUND, the same in both builds: each quantity's change at most
	 * C r + 1e-6, C the measured multiple with room (M-570) and 1e-6 two
	 * runs' worth of MEQ's 5e-7 accuracy target for a final quantity, below
	 * which a difference between two solves is not a claim either build
	 * makes.
	 */
	double const multiple = bandEdgeSweepMultiple;
	double const resolution = 2.0*5.0e-7;
	auto bounded = [ & ]( std::string const &label, double r, std::map<std::string, double> const &d )
	{
		for ( auto const &q : d )
			BOOST_TEST( q.second <= multiple*r + resolution,
				label << ": " << q.first << " moves by " << q.second << " at the edge ratio " << r
				<< ", above " << multiple << " r + " << resolution );
	};
	for ( std::size_t i = 0; i < rows.size(); ++i )
		bounded( "alpha = " + std::to_string( steps[ i ] ) + "/1024", rows[ i ].first, rows[ i ].second );
	bounded( "j = 3", offDefault[ 0 ].first, offDefault[ 0 ].second );
	bounded( "C^2", offDefault[ 1 ].first, offDefault[ 1 ].second );

	std::map<std::string, double> byGroup;
	for ( auto const &q : worstMultiple )
		byGroup[ groupOf.at( q.first ) ] = std::max( byGroup[ groupOf.at( q.first ) ], q.second );
	std::printf( "  largest multiple of r by group:" );
	for ( auto const &g : byGroup )
		std::printf( " %s %.3e;", g.first.c_str(), g.second );
	std::printf( "\n" );
}

/*
 * AN INSTRUMENT, RUN BY NAME: WHAT THE ~1e-3 BETWEEN TWO FAMILIES OVER
 * DIFFERENT BANDS IS (M-570's control-to-control row; MEASUREMENTS.md
 * M-SESSION-9). GF1 at k = 2 and 3 and uniform refinements of its mesh, each
 * solved twice -- the same tables, so the same state -- with 65 lines over
 * [ 0.05, 0.95 ] and over [ 123/1024, 1 - 123/1024 ]. Read, per level:
 *
 *   * the two families at 12 Gauss labels on [ 0.15, 0.85 ], by the family's
 *     monotone cubic across lines: B at the midplane and the throats, B at the
 *     33 nodes, V', and R at the midplane -- which is a root of the continuous
 *     psi~, the control for a smooth quantity under the same interpolation;
 *   * B_Z along z = 0, the field the lines read, on 100001 radii across the
 *     interior band's crossing: its second differences are h^2 B'' where the
 *     field is smooth and a face jump where an element face falls between the
 *     samples, so their largest against max |B_Z| is q_h's largest face jump
 *     there;
 *   * B_Z at 41 fixed radii, against the finest run's: q_h's own error.
 */
BOOST_AUTO_TEST_CASE( theFamiliesDisagreeByTheFieldsFaceJumps, *boost::unit_test::disabled() )
{
	std::filesystem::create_directories( scratch );
	{
		std::string const config = std::string( scratch ) + "/mesh.toml";
		std::ofstream( config ) << configText( "mesh", 0.05, false );
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
		                                  + config + " > " + scratch + "/mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run did not make GF1's mesh; see " << scratch << "/mesh.log" );
	}
	std::vector<double> labels, weights;
	gaussLegendre( lineCount, bandLow, bandHigh, labels, weights );

	struct Level
	{
		int degree, refinements;
	};
	std::vector<Level> const levels = { { 2, 0 }, { 2, 1 }, { 2, 2 }, { 3, 0 }, { 3, 1 } };
	std::vector<double> radii;           // 41 fixed radii, the first run's crossings
	double inner = 0.0, outer = 0.0;
	std::vector<std::vector<double>> fieldAt;
	std::printf( "\n  GF1: two families of 65 lines over [ 0.05, 0.95 ] and [ 0.120, 0.880 ], one state\n"
	             "  %-8s %10s %10s %10s %10s %10s %10s\n", "k, level", "B_mid", "B_throat", "B(psi,s)",
	             "V'", "R_mid", "face jump" );
	for ( Level const &level : levels )
	{
		std::map<std::string, std::vector<double>> family[ 2 ];
		double jump = 0.0;
		for ( int which = 0; which < 2; ++which )
		{
			double const alpha = which == 0 ? 0.05 : 123.0/1024.0;
			std::string const prefix = "jumps-k" + std::to_string( level.degree ) + "l"
			                           + std::to_string( level.refinements ) + ( which ? "b" : "a" );
			std::string text = configText( prefix, alpha, false );
			auto replace = [ &text ]( std::string const &from, std::string const &to )
			{
				std::size_t const at = text.find( from );
				BOOST_TEST_REQUIRE( at != std::string::npos, "GF1's configuration has no " << from );
				text.replace( at, from.size(), to );
			};
			replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( level.degree ) + "\n" );
			replace( "\n[mesh]\n", "\n[mesh]\nRefinementLevels = " + std::to_string( level.refinements ) + "\n" );
			replace( "MirrorLineCount = 17", "MirrorLineCount = 65" );
			meq::RunOptions options;
			options.configPath = prefix + ".toml";
			options.configText = text;
			options.meshReady = true;
			options.version = "BandEdgeSweep";
			meq::Run run( options );
			BOOST_TEST_REQUIRE( run.prepare() == 0, prefix << " did not prepare" );
			BOOST_TEST_REQUIRE( run.solve() == 0, prefix << " did not solve" );
			std::string const file = std::string( scratch ) + "/" + prefix + "_surfaces.nc";
			run.fluxSurfaces( file );
			meq::Run::MirrorSurfaces const lines = run.mirrorSurfacesAt( labels, "psi_n", file );
			for ( auto const &q : lines.lines )
				family[ which ][ q.first ] = q.second;
			for ( auto const &q : lines.nodes )
				family[ which ][ q.first + "(psi,s)" ] = q.second;
			if ( which == 1 )
				continue;
			if ( radii.empty() )
			{
				meq::SplineProfile const crossing( run.midplaneCrossing() );
				inner = crossing( 1.0 - bandLow );
				outer = crossing( 1.0 - bandHigh );
				for ( int i = 0; i <= 40; ++i )
					radii.push_back( inner + ( outer - inner )*i/40.0 );
			}
			fieldAt.push_back( run.sampleAt( radii, std::vector<double>( radii.size(), 0.0 ) ).bZ );
			std::vector<double> dense;
			int const samples = 100001;
			for ( int i = 0; i < samples; ++i )
				dense.push_back( inner + ( outer - inner )*i/static_cast<double>( samples - 1 ) );
			std::vector<double> const bZ = run.sampleAt( dense, std::vector<double>( dense.size(), 0.0 ) ).bZ;
			double scale = 0.0;
			for ( double const b : bZ )
				scale = std::max( scale, std::fabs( b ) );
			for ( std::size_t i = 1; i + 1 < bZ.size(); ++i )
				jump = std::max( jump, std::fabs( bZ[ i + 1 ] - 2.0*bZ[ i ] + bZ[ i - 1 ] )/scale );
		}
		auto gap = [ & ]( std::string const &name )
		{
			std::vector<double> const &a = family[ 0 ].at( name );
			std::vector<double> const &b = family[ 1 ].at( name );
			double worst = 0.0, scale = 0.0;
			for ( std::size_t i = 0; i < a.size(); ++i )
			{
				worst = std::max( worst, std::fabs( a[ i ] - b[ i ] ) );
				scale = std::max( scale, std::fabs( b[ i ] ) );
			}
			return worst/scale;
		};
		std::printf( "  %d, %d     %10.2e %10.2e %10.2e %10.2e %10.2e %10.2e\n", level.degree, level.refinements,
		             gap( "B_midplane" ), std::max( gap( "B_throat_lower" ), gap( "B_throat_upper" ) ),
		             gap( "B(psi,s)" ), gap( "V_prime" ), gap( "R_midplane" ), jump );
		std::fflush( stdout );
	}
	std::printf( "  B_Z( R, 0 ) at 41 fixed radii against the finest (k = 3, level 1), relative to its max:\n" );
	for ( std::size_t l = 0; l + 1 < levels.size(); ++l )
	{
		double worst = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < radii.size(); ++i )
		{
			worst = std::max( worst, std::fabs( fieldAt[ l ][ i ] - fieldAt.back()[ i ] ) );
			scale = std::max( scale, std::fabs( fieldAt.back()[ i ] ) );
		}
		std::printf( "    k = %d, level %d: %.2e\n", levels[ l ].degree, levels[ l ].refinements, worst/scale );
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
		std::ofstream( config ) << configText( "mesh", 0.05, false );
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
		std::string text = configText( prefix, 0.05, false );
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
		options.version = "BandEdgeSweep";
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
