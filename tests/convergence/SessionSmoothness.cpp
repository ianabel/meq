#define BOOST_TEST_MODULE SessionSmoothness
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <regex>
#include <string>
#include <vector>

#include "meq/EquilibriumSnapshot.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"
#include "SessionContract.hpp"
#include "SourceTree.hpp"

/*
 * IS THE EQUILIBRIUM A SMOOTH FUNCTION OF ITS TABLES? -- MANTA-EQUILIBRIUM-
 * PLAN.md section 4.6, measured through the session before any derivative is
 * built on it.
 *
 * MaNTA differences its equilibrium model at relative steps of 1e-8, and its
 * Newton is pinned to the model being smooth and deterministic there. So: one
 * table entry perturbed by +-h, h from 1e-2 to 1e-10, each a resolve() warm
 * from the SAME snapshot (the answer is then a function of the table alone),
 * and the central difference of the geometry MaNTA would read at fixed
 * rho = sqrt( Psi_N ):
 *
 *     V'_rho = dV/drho,  < |grad rho|^2 >,  < R^-2 >,  < |grad psi|^2/R^2 >
 *
 * on the family's innermost, middle and outermost surfaces, and psi_ax.
 *
 * A smooth map gives the V: the difference settles as h^2 and then rises as
 * noise/h. A piecewise one plateaus or jumps. The noise is read separately,
 * as the spread of the same tables solved from two warm starts -- the floor
 * below which no difference means anything.
 */
namespace
{
	std::string tcvRotating()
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
	std::string adapted( std::string text, double tolerance )
	{
		text = std::regex_replace( text, std::regex( R"(\nDensityScale = 1.0e20\n)" ), "\n" );
		char line[ 64 ];
		std::snprintf( line, sizeof line, "\nNewtonRelativeTolerance = %.1e\n", tolerance );
		return std::regex_replace( text, std::regex( R"(\nNewtonRelativeTolerance = [0-9.eE+-]+\n)" ),
		                           line );
	}

	meq::ProfileTable density( double h );

	std::unique_ptr<meq::Run> solvedRun( std::string const &path, std::string const &text )
	{
		meq::RunOptions options;
		options.configPath = path;
		options.configText = text;
		options.profiles = { { "species.D.Density", density( 0.0 ) } };
		options.version = "SessionSmoothness";
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}

	struct Output
	{
		std::vector<std::string> names;
		std::vector<double> values;
	};

	Output geometry( meq::EquilibriumSnapshot const &snapshot )
	{
		Output out;
		BOOST_TEST_REQUIRE( snapshot.family );
		meq::FluxSurfaceFamily const &family = *snapshot.family;
		std::size_t const n = family.surfaces.size();
		double const span = family.psiBoundary - family.psiAxis;
		for ( std::size_t i : { std::size_t( 0 ), n/2, n - 1 } )
		{
			meq::FluxSurface const &s = family.surfaces[ i ];
			double const rho = std::sqrt( s.normalisedFlux );
			double const dRhoDPsi = 1.0/( 2.0*rho*span );
			char label[ 16 ];
			std::snprintf( label, sizeof label, "%.3f", rho );
			out.names.push_back( std::string( "V'_rho@" ) + label );
			out.values.push_back( s.vPrime/std::abs( dRhoDPsi ) );
			out.names.push_back( std::string( "<|grad rho|^2>@" ) + label );
			out.values.push_back( s.gradPsiSquared*dRhoDPsi*dRhoDPsi );
			out.names.push_back( std::string( "<R^-2>@" ) + label );
			out.values.push_back( s.inverseRSquared );
			out.names.push_back( std::string( "<|grad psi|^2/R^2>@" ) + label );
			out.values.push_back( s.gradPsiSquaredOverRSquared );
		}
		out.names.push_back( "psi_ax" );
		out.values.push_back( snapshot.psiAxis );
		return out;
	}

	using Perturbed = std::function<meq::ProfileTables( double )>;

	using Reader = std::function<Output( meq::EquilibriumSnapshot const & )>;

	/// An extraction's discrete decisions on a state, per line, so that a
	/// departure can be laid beside them: empty where none is read.
	using DecisionReader = std::function<std::vector<double>( meq::EquilibriumSnapshot const & )>;

	/// The line an output is of: the digits after its '@', or none.
	std::optional<std::size_t> lineOf( std::string const &name )
	{
		std::size_t const at = name.find( '@' );
		if ( at == std::string::npos )
			return std::nullopt;
		return static_cast<std::size_t>( std::stoul( name.substr( at + 1 ) ) );
	}

	struct Result
	{
		std::string name;
		double floor;
		double spike;
		std::string spikeOutput;
		std::vector<std::vector<double>> differences;
		/// Per output: its name, the noise across warm starts and the fine
		/// scan's departure, each relative to the value.
		std::vector<std::string> names;
		std::vector<double> floors;
		std::vector<double> spikes;
		/// The fine scan's departure split by whether a decision of the
		/// output's line (any line, for an output of none) changed across the
		/// three states its second difference reads, and how many of the
		/// scan's steps changed one.
		std::vector<double> spikesWithChange;
		std::vector<double> spikesWithout;
		std::size_t decisionChanges = 0;
		/// What the decision reader read.
		std::string decisionName = "traced points";
	};
	std::vector<Result> results;

	/// The steps differenced, largest first.
	std::vector<double> const steps = { 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10 };

	/// The table of differences for one input, and the floor: what it prints
	/// is MEASUREMENTS.md's M-SESSION-4, and on the mirror its M-number of
	/// MC-2.
	void measure( char const *name, meq::Run &run, Perturbed const &tables,
	              Reader const &read = geometry, DecisionReader const &decide = {},
	              char const *decisionName = "traced points" )
	{
		auto at = [ & ]( double h, std::shared_ptr<meq::EquilibriumSnapshot const> const &warm )
		{
			BOOST_TEST_REQUIRE( run.resolve( tables( h ), warm ) == meq::Solved );
			return run.snapshot();
		};

		// The base is the tables at h = 0, solved as every perturbed state is.
		std::shared_ptr<meq::EquilibriumSnapshot const> const base = at( 0.0, run.snapshot() );
		Output const g0 = read( *base );

		// THE FLOOR: the base tables, solved warm from the base and from a
		// state one 1e-4 step away.
		std::shared_ptr<meq::EquilibriumSnapshot const> const away = at( 1.0e-4, base );
		Output const fromBase = read( *at( 0.0, base ) );
		Output const fromAway = read( *at( 0.0, away ) );
		double floor = 0.0;
		std::vector<double> floors( g0.values.size(), 0.0 );
		for ( std::size_t k = 0; k < g0.values.size(); ++k )
		{
			BOOST_TEST( fromBase.values[ k ] == g0.values[ k ] );
			floors[ k ] = std::abs( fromAway.values[ k ] - fromBase.values[ k ] )/std::abs( g0.values[ k ] );
			floor = std::max( floor, floors[ k ] );
		}

		std::printf( "\n  %s\n", name );
		std::printf( "    the same tables from two warm starts differ by %.2e "
		             "(relative, worst output): the map's noise\n", floor );
		std::printf( "    %8s %12s %12s %12s  %s\n", "h", "max |dD|/|D|",
		             "worst", "Newton +/-", "|D| at the worst" );

		std::vector<std::vector<double>> differences;
		for ( double h : steps )
		{
			std::shared_ptr<meq::EquilibriumSnapshot const> const plus = at( h, base );
			std::shared_ptr<meq::EquilibriumSnapshot const> const minus = at( -h, base );
			Output const up = read( *plus );
			Output const down = read( *minus );
			std::vector<double> d( g0.values.size() );
			for ( std::size_t k = 0; k < d.size(); ++k )
				d[ k ] = ( up.values[ k ] - down.values[ k ] )/( 2.0*h );
			double worst = 0.0;
			std::size_t which = 0;
			if ( !differences.empty() )
				for ( std::size_t k = 0; k < d.size(); ++k )
				{
					double const scale = std::max( std::abs( d[ k ] ), 1.0e-300 );
					double const change = std::abs( d[ k ] - differences.back()[ k ] )/scale;
					if ( change > worst )
					{
						worst = change;
						which = k;
					}
				}
			std::printf( "    %8.0e %12.3e %12s %6d %5d  %.6e\n", h, worst,
			             differences.empty() ? "-" : g0.names[ which ].c_str(),
			             plus->newtonIterations, minus->newtonIterations, d[ which ] );
			differences.push_back( d );
		}
		if ( g0.values.size() <= 32 )
		{
			std::printf( "    the derivative at h = 1e-4, by output:\n" );
			for ( std::size_t k = 0; k < g0.values.size(); ++k )
				std::printf( "      %-26s %14.6e  (value %.6e)\n", g0.names[ k ].c_str(),
				             differences[ 2 ][ k ], g0.values[ k ] );
		}

		/*
		 * THE FINE SCAN: G at h = j * 1e-4, j = -10 ... 10, and its second
		 * differences. Smooth, those are h^2 G'' -- 1e-8 of G'' -- changing
		 * along the scan as h^3 G''' j, plus the noise; a jump J between two
		 * samples puts +J and -J into two neighbouring ones. So the spike is
		 * each second difference's departure from their least-squares line in
		 * j, which takes the smooth h^3 G''' away and leaves the noise, h^4 G''''
		 * and any jump.
		 */
		double const spacing = 1.0e-4;
		std::vector<Output> scan;
		std::vector<std::vector<double>> decided;
		for ( int j = -10; j <= 10; ++j )
		{
			std::shared_ptr<meq::EquilibriumSnapshot const> const state = at( j*spacing, base );
			scan.push_back( read( *state ) );
			if ( decide )
				decided.push_back( decide( *state ) );
		}
		// Whether line l's decisions differ between scan states a and b.
		auto changed = [ & ]( std::size_t a, std::size_t b, std::optional<std::size_t> line )
		{
			if ( decided.empty() )
				return false;
			if ( line )
				return decided[ a ][ *line ] != decided[ b ][ *line ];
			return decided[ a ] != decided[ b ];
		};
		std::size_t decisionChanges = 0;
		for ( std::size_t j = 1; j < decided.size(); ++j )
			decisionChanges += decided[ j ] != decided[ j - 1 ] ? 1 : 0;
		double spike = 0.0;
		std::vector<double> spikes( g0.values.size(), 0.0 );
		std::vector<double> spikesWithChange( g0.values.size(), 0.0 );
		std::vector<double> spikesWithout( g0.values.size(), 0.0 );
		std::size_t spikeOutput = 0;
		int spikeAt = 0;
		for ( std::size_t k = 0; k < g0.values.size(); ++k )
		{
			std::vector<double> second;
			for ( std::size_t j = 1; j + 1 < scan.size(); ++j )
				second.push_back( ( scan[ j + 1 ].values[ k ] - 2.0*scan[ j ].values[ k ]
				                    + scan[ j - 1 ].values[ k ] )/std::abs( g0.values[ k ] ) );
			// The line a + b x through ( x_j, second_j ), x_j centred on zero.
			double const count = static_cast<double>( second.size() );
			double const centre = 0.5*( count - 1.0 );
			double mean = 0.0, slopeTop = 0.0, slopeBottom = 0.0;
			for ( double d : second )
				mean += d/count;
			for ( std::size_t j = 0; j < second.size(); ++j )
			{
				double const x = static_cast<double>( j ) - centre;
				slopeTop += x*( second[ j ] - mean );
				slopeBottom += x*x;
			}
			double const slope = slopeTop/slopeBottom;
			for ( std::size_t j = 0; j < second.size(); ++j )
			{
				double const departure = std::abs( second[ j ] - mean
				                                   - slope*( static_cast<double>( j ) - centre ) );
				spikes[ k ] = std::max( spikes[ k ], departure );
				std::optional<std::size_t> const line = lineOf( g0.names[ k ] );
				double &split = changed( j, j + 1, line ) || changed( j + 1, j + 2, line )
				                ? spikesWithChange[ k ] : spikesWithout[ k ];
				split = std::max( split, departure );
				if ( departure > spike )
				{
					spike = departure;
					spikeOutput = k;
					spikeAt = static_cast<int>( j + 1 ) - 10;
				}
			}
		}
		std::printf( "    fine scan over +-1e-3: the largest departure of a second difference "
		             "from their line is %.2e of the value, %s at h = %+.0e\n", spike,
		             g0.names[ spikeOutput ].c_str(), spikeAt*spacing );
		if ( decide )
			std::printf( "    the extraction's decisions changed on %zu of the scan's %zu steps\n",
			             decisionChanges, decided.size() - 1 );
		results.push_back( Result{ name, floor, spike, g0.names[ spikeOutput ], differences, g0.names,
		                           floors, spikes, spikesWithChange, spikesWithout, decisionChanges,
		                           decisionName } );

		// Back to the base, so the next input starts where this one did.
		BOOST_TEST_REQUIRE( run.resolve( tables( 0.0 ), base ) == meq::Solved );
	}

	meq::ProfileTable omega( double value )
	{
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.5, value, 0.0 }, meq::Knot{ 1.5, value, 0.0 } };
		return table;
	}

	/// rotating-density-normalised.dat, with the knot at Psi = 0.5 moved by
	/// the relative step h.
	meq::ProfileTable density( double h )
	{
		double const scale = 1.0e20;
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.2, 0.1*scale, 2.0*scale }, meq::Knot{ 0.0, 0.5*scale, 2.0*scale },
		                meq::Knot{ 0.5, 1.5*scale*( 1.0 + h ), 2.0*scale },
		                meq::Knot{ 1.0, 2.5*scale, 2.0*scale }, meq::Knot{ 1.5, 3.5*scale, 2.0*scale } };
		return table;
	}

	void measureCase( char const *name, meq::Run &run )
	{
		measure( ( std::string( name ) + ": Omega, a constant table, scaled by 1 + h" ).c_str(),
		         run, []( double h )
		         {
			         return meq::ProfileTables{ { "Omega", omega( 4.0e5*( 1.0 + h ) ) },
			                                    { "species.D.Density", density( 0.0 ) } };
		         } );
		measure( ( std::string( name ) + ": n_D's knot at Psi = 0.5 moved by h" ).c_str(),
		         run, []( double h )
		         {
			         return meq::ProfileTables{ { "Omega", omega( 4.0e5 ) },
			                                    { "species.D.Density", density( h ) } };
		         } );
	}
}

namespace
{
	/*
	 * WHAT IS WANTED, the contract in the format's own units
	 * (SessionContract.hpp): the map's noise -- the same tables from two warm
	 * starts -- below C kappa eps of the value, a resolve converged to
	 * round-off and not to a tolerance; and no departure from a smooth G
	 * larger than the noise can make, C' times that. In double that is MaNTA's
	 * step of 1e-8; in single a step near 1e-3.
	 */
	void requireSmooth( std::string const &open =
		"M-SESSION-4. The extraction roots the continuous psi~ (M-365), so this is not the face crossing's jump "
		"in psi*; what makes it is open (MANTA-EQUILIBRIUM-PLAN.md section 4.6)." )
	{
		double const noise = meq::test::session::noiseBound( meq::test::session::geometryAmplification );
		double const departure = meq::test::session::jumpBound();
		for ( Result const &r : results )
		{
			BOOST_TEST( r.floor < noise,
				r.name << ": the same tables solved from two warm starts differ "
				"by " << r.floor << " of the value, above the format's noise bound " << noise
				<< " (C kappa eps). A session must converge to round-off, not to a relative "
				"tolerance (NewtonRelativeTolerance below ten eps stops at the round-off floor, "
				"M-306)." );
			BOOST_TEST( r.spike < departure,
				r.name << ": G departs from a smooth function by " << r.spike << " of "
				<< r.spikeOutput << " between tables 1e-4 apart (a second difference off "
				"their line), above the " << departure << " the format's noise can make, so "
				"a central difference whose step straddles the place is wrong by the departure "
				"over the step. " << open );
		}
		results.clear();
	}
}

BOOST_AUTO_TEST_CASE( theRectangleIsSmoothInItsTables )
{
	std::string const path = meq::test::sourcePath( "examples/rotating-normalised.toml" );
	// TO ROUND-OFF, as a session serving MaNTA solves: at the shipped 1e-10
	// the noise across warm starts is 4.1e-11 on the box, and a perturbation
	// under ~1e-9 takes no Newton step at all, so G is flat there
	// (M-SESSION-4).
	for ( double tolerance : { 1.0e-16 } )
	{
		auto run = solvedRun( path, adapted( meq::test::shippedConfig(
			"examples/rotating-normalised.toml" ), tolerance ) );
		char name[ 96 ];
		std::snprintf( name, sizeof name, "rotating-normalised (rectangle), "
		               "NewtonRelativeTolerance %.0e", tolerance );
		measureCase( name, *run );
		if ( tolerance < 1.0e-12 )
			requireSmooth();
		results.clear();
	}
}

BOOST_AUTO_TEST_CASE( theShapedMachineIsSmoothInItsTables )
{
	std::string const path = meq::test::sourcePath( "examples/fixed-d-tcv.toml" );
	for ( double tolerance : { 1.0e-16 } )
	{
		auto run = solvedRun( path, adapted( tcvRotating(), tolerance ) );
		char name[ 96 ];
		std::snprintf( name, sizeof name, "fixed-d-tcv's MXH boundary, rotating source, "
		               "NewtonRelativeTolerance %.0e", tolerance );
		measureCase( name, *run );
		if ( tolerance < 1.0e-12 )
			requireSmooth();
		results.clear();
	}
}

// ===========================================================================
// THE ROTATING MIRROR'S OPEN FIELD LINES: MC-2 (MANTA-EQUILIBRIUM-PLAN.md
// section 8.4).
// ===========================================================================

#ifdef MEQ_RUN_PATH

namespace
{
	/// The band edge both codes read (DM1): the fixture's [output]
	/// MirrorBandEdge, its default.
	double const mirrorAlpha = meq::mirrorBandEdgeDefault;

	/// MaNTA's label points on its x in [ 0, 1 ], affine onto psi_n in
	/// [ alpha, 1 - alpha ] as a front end computes it: four cells' faces and
	/// two Gauss points in each.
	std::vector<double> mirrorLabels()
	{
		std::vector<double> x;
		double const g = 0.5/std::sqrt( 3.0 );
		for ( int cell = 0; cell < 4; ++cell )
		{
			x.push_back( 0.25*cell );
			x.push_back( 0.25*( cell + 0.5 - g ) );
			x.push_back( 0.25*( cell + 0.5 + g ) );
		}
		x.push_back( 1.0 );
		std::vector<double> out;
		for ( double const v : x )
			out.push_back( mirrorAlpha + ( 1.0 - 2.0*mirrorAlpha )*v );
		return out;
	}

	/*
	 * EVERY DM4 SLOT, per line at the session's labels: psi; V' = dV/dpsi;
	 * R and B at the midplane, and dR/dx there (dR/dV at s = 0 times V' times
	 * dpsi/dx); B and R at each throat; each half's L_par; B and R at every s
	 * node. Beside them dpsi/dx = ( 1 - 2 alpha )( psi_bnd - psi_inner ), and
	 * the two labels, which are the solve's and not the extraction's: a
	 * departure in them is the solve's, one in B_j alone is B's read off q_h.
	 * Each named `<slot>@<line>` or `<slot>@<line>.<node>`.
	 */
	Output dm4Slots( meq::EquilibriumSnapshot const &snapshot )
	{
		Output out;
		BOOST_TEST_REQUIRE( snapshot.mirror );
		meq::MirrorGeometry const &family = *snapshot.mirror;
		double const dPsiDx = ( 1.0 - 2.0*family.bandEdge )*( family.psiBoundary - family.psiInner );
		auto add = [ & ]( std::string const &name, double value )
		{
			out.names.push_back( name );
			out.values.push_back( value );
		};
		add( "psi_inner", snapshot.psiInner );
		add( "psi_bnd", snapshot.psiBoundary );
		add( "dpsi_dx", dPsiDx );
		std::size_t const middle = ( family.s.size() - 1 )/2;
		for ( std::size_t l = 0; l < family.lines.size(); ++l )
		{
			meq::MirrorFieldLine const &line = family.lines[ l ];
			std::string const at = "@" + std::to_string( l );
			add( "psi" + at, line.psi );
			add( "Vprime" + at, line.vPrime );
			add( "R_mid" + at, line.rMidplane );
			add( "B_mid" + at, line.bMidplane );
			add( "dR_mid_dx" + at, line.dRdV[ middle ]*line.vPrime*dPsiDx );
			add( "B_throat_lower" + at, line.bThroatLower );
			add( "B_throat_upper" + at, line.bThroatUpper );
			add( "R_throat_lower" + at, line.radius.front() );
			add( "R_throat_upper" + at, line.radius.back() );
			add( "L_par_lower" + at, line.lengthLower );
			add( "L_par_upper" + at, line.lengthUpper );
			for ( std::size_t j = 0; j < line.field.size(); ++j )
			{
				add( "B_j" + at + "." + std::to_string( j ), line.field[ j ] );
				add( "R_j" + at + "." + std::to_string( j ), line.radius[ j ] );
			}
		}
		return out;
	}

	/// Each line's traced point count: the tracer's adaptive steps.
	std::vector<double> tracedPoints( meq::EquilibriumSnapshot const &snapshot )
	{
		std::vector<double> out;
		for ( meq::MirrorFieldLine const &line : snapshot.mirror->lines )
			out.push_back( static_cast<double>( line.tracedPoints ) );
		return out;
	}

	/// Each line's clipped ends' polygon segments, one number a line.
	std::vector<double> endSegments( meq::EquilibriumSnapshot const &snapshot )
	{
		std::vector<double> out;
		for ( meq::MirrorFieldLine const &line : snapshot.mirror->lines )
			out.push_back( 100000.0*line.lowerEndSegment + line.upperEndSegment );
		return out;
	}

	/// The elements each line's samples were read in, one number a line.
	std::vector<double> sampleElements( meq::EquilibriumSnapshot const &snapshot )
	{
		std::vector<double> out;
		for ( meq::MirrorFieldLine const &line : snapshot.mirror->lines )
		{
			std::size_t code = line.sampleElements.size();
			for ( int const e : line.sampleElements )
				code = code*1000003u ^ static_cast<std::size_t>( e + 1 );
			out.push_back( static_cast<double>( code % 4503599627370496u ) );
		}
		return out;
	}

	/// The slot a name is of: what precedes its '@'.
	std::string slotOf( std::string const &name )
	{
		return name.substr( 0, name.find( '@' ) );
	}

	/*
	 * BY SLOT, what the contract reads: the noise across warm starts and the
	 * fine scan's departure from smooth, each the worst over the slot's
	 * outputs relative to the value; and the central difference at MaNTA's
	 * step h = 1e-8 against the settled one at h = 1e-5, as the worst
	 * |D(1e-8) - D(1e-5)| over the slot's largest |D(1e-5)| (what a Jacobian
	 * column of that slot is off by), and over each output's own |D(1e-5)|
	 * where that is at least a hundredth of the slot's largest (a derivative
	 * near zero has no relative error to speak of). The departure is also
	 * split by whether one of the line's discrete choices the reader names --
	 * its traced point count, by default -- changed in the second
	 * difference's window ("decided") or not ("not"). MEASUREMENTS.md
	 * M-SESSION-8.
	 */
	void printBySlot( Result const &r )
	{
		struct Worst
		{
			double noise = 0.0, departure = 0.0, scale = 0.0, gap = 0.0, own = 0.0, with = 0.0,
			       without = 0.0;
		};
		std::vector<std::string> order;
		std::map<std::string, Worst> worst;
		std::size_t const settled = 3, manta = 6;   // h = 1e-5 and 1e-8 in `steps`
		for ( std::size_t k = 0; k < r.names.size(); ++k )
		{
			std::string const slot = slotOf( r.names[ k ] );
			if ( worst.count( slot ) == 0 )
				order.push_back( slot );
			Worst &w = worst[ slot ];
			w.noise = std::max( w.noise, r.floors[ k ] );
			w.departure = std::max( w.departure, r.spikes[ k ] );
			w.with = std::max( w.with, r.spikesWithChange[ k ] );
			w.without = std::max( w.without, r.spikesWithout[ k ] );
			w.scale = std::max( w.scale, std::abs( r.differences[ settled ][ k ] ) );
			w.gap = std::max( w.gap, std::abs( r.differences[ manta ][ k ] - r.differences[ settled ][ k ] ) );
		}
		for ( std::size_t k = 0; k < r.names.size(); ++k )
		{
			Worst &w = worst[ slotOf( r.names[ k ] ) ];
			double const d = std::abs( r.differences[ settled ][ k ] );
			if ( d > 0.0 && d >= 1.0e-2*w.scale )
				w.own = std::max( w.own, std::abs( r.differences[ manta ][ k ]
				                                   - r.differences[ settled ][ k ] )/d );
		}
		std::printf( "    by slot, worst over its outputs (decided: the line's %s changed in the "
		             "window, or not):\n", r.decisionName.c_str() );
		std::printf( "      %-34s %10s %10s %10s %10s %12s %12s\n", "", "noise",
		             "departure", "decided", "not", "D8-D5/slot", "D8-D5/own" );
		for ( std::string const &slot : order )
		{
			Worst const &w = worst[ slot ];
			std::printf( "      %-34s %10.2e %10.2e %10.2e %10.2e %12.2e %12.2e\n", slot.c_str(), w.noise,
			             w.departure, w.with, w.without, w.scale > 0.0 ? w.gap/w.scale : 0.0, w.own );
		}
	}
}

namespace
{
	/// The lines' own measures on a state: the worst corrector or root
	/// residual against the labels' span, the worst fit distance against the
	/// line's length, and how many lines' frozen samples and modes held.
	void printLineMeasures( char const *when, meq::EquilibriumSnapshot const &snapshot )
	{
		meq::MirrorGeometry const &family = *snapshot.mirror;
		double const span = std::abs( family.psiBoundary - family.psiInner );
		double residual = 0.0, distance = 0.0;
		std::size_t samplesHeld = 0, modesHeld = 0;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			residual = std::max( residual, line.worstResidual/span );
			distance = std::max( distance, line.fitDistance/line.length );
			samplesHeld += line.samplesHold ? 1 : 0;
			modesHeld += line.modesHold ? 1 : 0;
		}
		std::printf( "  %s: the samples' worst residual %.2e of the labels' span, the fit's worst "
		             "distance from them %.2e of the line's length; frozen samples held on %zu and the "
		             "modes' ladder on %zu of %zu lines\n", when, residual, distance, samplesHeld,
		             modesHeld, family.lines.size() );
	}

	/*
	 * THE MIRROR'S SCAN: the fixture at k = 3 -- the coupling's degree, D8 --
	 * on the cut rule, the session's lines at MaNTA's labels with every
	 * decision frozen (MC-1), its Newton to round-off; each of its four tables
	 * scaled by 1 + h through the session. @a retrace traces every line afresh
	 * on every state, the instrument for what freezing the samples removes.
	 */
	void scanTheMirror( bool retrace, bool brokenField = false )
	{
		using namespace meq::test::session;
		meq::RunOptions options = mirrorOptions( mirrorText( 3, true, 1.0e-16, 1.0e-16 ) );
		options.mirrorDecisions.lines = mirrorLabels();
		options.mirrorDecisions.retrace = retrace;
		options.mirrorDecisions.fieldFromBrokenFlux = brokenField;
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		printLineMeasures( "at the start", *run->snapshot() );
		std::size_t const before = results.size();
		char const *how = retrace ? "lines traced on every state"
		                          : brokenField ? "the session's frozen samples, B from q_h"
		                                        : "the session's frozen samples";
		for ( std::string const &slot : mirrorSlots() )
		{
			measure( ( std::string( "the rotating mirror, k = 3, cut rule, " ) + how + ": " + slot
			           + " scaled by 1 + h" ).c_str(),
			         *run, [ slot ]( double h ) { return mirrorTables( slot, 1.0 + h ); }, dm4Slots,
			         tracedPoints );
			printBySlot( results.back() );
		}
		BOOST_TEST( results.size() == before + mirrorSlots().size() );
		printLineMeasures( "at the end", *run->snapshot() );
	}
}

/*
 * MC-2: IS THE MIRROR'S GEOMETRY A SMOOTH FUNCTION OF ITS TABLES? At frozen
 * decisions -- lines, nodes, modes and the samples each line is fitted
 * through, rooted along fixed normals on every state -- and B read from the
 * continuous flux q~ (D9 for the lines), it must be, to the format's
 * contract: MC-6's analytic E' differentiates it.
 */
BOOST_AUTO_TEST_CASE( theMirrorIsSmoothInItsTables )
{
	scanTheMirror( false );
	requireSmooth( "The extraction's decisions are frozen, its samples rooted along fixed normals and B "
	               "read from q~: what still departs is read by slot above (M-SESSION-8; "
	               "MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-2)." );
}

/*
 * THE INSTRUMENT: the same scan with every line traced afresh on every state
 * (MirrorDecisions::retrace) and B from q_h, as the extraction is without a
 * session and without D9. Its departure is what freezing the samples removed
 * (M-SESSION-8). Run by name.
 */
BOOST_AUTO_TEST_CASE( theTracedLinesDepartFromSmooth, *boost::unit_test::disabled() )
{
	scanTheMirror( true, true );
	results.clear();
}

/*
 * THE CONTROL FOR D9 ON THE LINES: the frozen scan with B read from q_h
 * (MirrorDecisions::fieldFromBrokenFlux), which jumps at element faces, in
 * place of q~. What departs here and not in the asserted scan is B's read off
 * q_h (M-SESSION-8). Run by name.
 */
BOOST_AUTO_TEST_CASE( theLinesOnTheBrokenFluxDepartFromSmooth, *boost::unit_test::disabled() )
{
	scanTheMirror( false, true );
	results.clear();
}

/*
 * THE Omega SCAN'S RESIDUE, LAID BESIDE THE LINES' REMAINING CHOICES
 * (M-SESSION-8): the asserted scan's Omega table alone, twice, its departure
 * split by whether each line's clipped ends changed polygon segment, then by
 * whether any of its samples changed element, in the second difference's
 * window. Run by name.
 */
BOOST_AUTO_TEST_CASE( theOmegaResidueAgainstTheLinesChoices, *boost::unit_test::disabled() )
{
	using namespace meq::test::session;
	meq::RunOptions options = mirrorOptions( mirrorText( 3, true, 1.0e-16, 1.0e-16 ) );
	options.mirrorDecisions.lines = mirrorLabels();
	auto run = std::make_unique<meq::Run>( options );
	BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
	BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
	auto omegaScaled = []( double h ) { return mirrorTables( "Omega", 1.0 + h ); };
	measure( "the rotating mirror, k = 3, cut rule: Omega scaled by 1 + h, against the ends' segments",
	         *run, omegaScaled, dm4Slots, endSegments, "end polygon segments" );
	printBySlot( results.back() );
	measure( "the rotating mirror, k = 3, cut rule: Omega scaled by 1 + h, against the samples' elements",
	         *run, omegaScaled, dm4Slots, sampleElements, "samples' elements" );
	printBySlot( results.back() );
	results.clear();
}

#endif
