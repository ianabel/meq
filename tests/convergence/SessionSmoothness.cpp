#define BOOST_TEST_MODULE SessionSmoothness
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "meq/EquilibriumSnapshot.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"
#include "SessionContract.hpp"
#include "SourceTree.hpp"

/*
 * IS THE GEOMETRY A CONTINUOUS FUNCTION OF THE TABLES? -- MANTA-EQUILIBRIUM-
 * PLAN.md sections 4.5 and 4.6.
 *
 * MaNTA differences its equilibrium model at relative steps of 1e-8, so G
 * must be continuous there, and the noise of a resolve below 1e-12 of its
 * value. What breaks continuity is measured (M-364): a flux-surface node
 * whose ray root crosses an element face, onto a broken field's other
 * polynomial. A scan that happens to straddle no crossing passes whatever the
 * extraction does, so this test FINDS one: Omega is stepped from the base
 * until some node of some surface changes element (FluxSurface::elements),
 * the step is bisected on that node's element to 1e-9, and G on that surface
 * must not jump across it -- its change there, less the smooth change, below
 * what the format's noise can make. And the same tables from two warm starts
 * must agree to the format's noise (SessionContract.hpp).
 *
 * On rotating-normalised's box alone, about a minute. fixed-d-tcv's MXH
 * boundary, its band and the long sweep M-SESSION-4 was taken from are
 * SessionJumps' cases (sweepBox, sweepTcv), built and not registered.
 */
namespace
{
	using namespace meq::test::session;

	using Family = std::shared_ptr<meq::FluxSurfaceFamily const>;

	std::vector<double> quantities( meq::FluxSurfaceFamily const &family, std::size_t i )
	{
		meq::FluxSurface const &s = family.surfaces[ i ];
		double const rho = std::sqrt( s.normalisedFlux );
		double const dRhoDPsi = 1.0/( 2.0*rho*( family.psiBoundary - family.psiAxis ) );
		return { s.vPrime/std::abs( dRhoDPsi ), s.gradPsiSquared*dRhoDPsi*dRhoDPsi, s.inverseRSquared,
		         s.gradPsiSquaredOverRSquared };
	}

	/// max |a - b| over max |b|, on [ begin, end ) of two solved states.
	double blockGap( std::vector<double> const &a, std::vector<double> const &b,
	                 std::size_t begin, std::size_t end )
	{
		BOOST_TEST_REQUIRE( ( begin < end && end <= a.size() && a.size() == b.size() ) );
		double gap = 0.0, scale = 0.0;
		for ( std::size_t i = begin; i < end; ++i )
		{
			gap = std::max( gap, std::abs( a[ i ] - b[ i ] ) );
			scale = std::max( scale, std::abs( b[ i ] ) );
		}
		return gap/scale;
	}

	char const *quantityName( std::size_t q )
	{
		static char const *const names[] = { "V'_rho", "<|grad rho|^2>", "<R^-2>", "<|grad psi|^2/R^2>" };
		return names[ q ];
	}

	meq::ProfileTables tables( double h )
	{
		return meq::ProfileTables{ { "Omega", omega( 4.0e5*( 1.0 + h ) ) },
		                           { "species.D.Density", density( 0.0 ) } };
	}

	/// The first node, on any surface, whose element differs between @a a
	/// and @a b; false if none does.
	bool crossing( meq::FluxSurfaceFamily const &a, meq::FluxSurfaceFamily const &b,
	               std::size_t &surface, std::size_t &node )
	{
		for ( surface = 0; surface < a.surfaces.size(); ++surface )
			for ( node = 0; node < a.surfaces[ surface ].count(); ++node )
				if ( a.surfaces[ surface ].elements[ node ] != b.surfaces[ surface ].elements[ node ] )
					return true;
		return false;
	}
}

BOOST_AUTO_TEST_CASE( theGeometryIsContinuousWhereANodeCrossesAFace )
{
	std::string const path = meq::test::sourcePath( "examples/rotating-normalised.toml" );
	// TO ROUND-OFF, as a session serving MaNTA solves: at the shipped 1e-10 the
	// noise across warm starts reaches 2.8e-11 (M-SESSION-4).
	auto run = solvedRun( path, adapted( meq::test::shippedConfig( "examples/rotating-normalised.toml" ),
	                                     1.0e-16 ) );
	auto at = [ & ]( double h, std::shared_ptr<meq::EquilibriumSnapshot const> const &warm )
	{
		BOOST_TEST_REQUIRE( run->resolve( tables( h ), warm ) == meq::Solved );
		return run->snapshot();
	};
	std::shared_ptr<meq::EquilibriumSnapshot const> const base = at( 0.0, run->snapshot() );

	// THE NOISE: the base tables from the base and from a state 1e-4 away.
	std::shared_ptr<meq::EquilibriumSnapshot const> const stateFromBase = at( 0.0, base );
	std::shared_ptr<meq::EquilibriumSnapshot const> const stateFromAway = at( 0.0, at( 1.0e-4, base ) );
	Family const fromBase = stateFromBase->family;
	Family const fromAway = stateFromAway->family;
	double floor = 0.0;
	for ( std::size_t i = 0; i < fromBase->surfaces.size(); ++i )
	{
		std::vector<double> const a = quantities( *fromBase, i ), b = quantities( *fromAway, i );
		for ( std::size_t q = 0; q < a.size(); ++q )
			floor = std::max( floor, std::abs( b[ q ] - a[ q ] )/std::abs( a[ q ] ) );
	}
	std::printf( "\n  the same tables from two warm starts differ by %.2e of the value\n", floor );
	std::vector<double> const &stateA = stateFromAway->state, &stateB = stateFromBase->state;
	BOOST_TEST_REQUIRE( ( stateFromAway->fluxEnd == stateFromBase->fluxEnd
	                      && stateFromAway->potentialEnd == stateFromBase->potentialEnd ) );
	std::size_t const fluxEnd = stateFromBase->fluxEnd, potentialEnd = stateFromBase->potentialEnd;
	double const fluxGap = blockGap( stateA, stateB, 0, fluxEnd );
	double const potentialGap = blockGap( stateA, stateB, fluxEnd, potentialEnd );
	double const traceGap = blockGap( stateA, stateB, potentialEnd, stateB.size() );
	std::printf( "  their states by block, each of its own max: trace %.3e, psi_h %.3e, q_h %.3e\n",
	             traceGap, potentialGap, fluxGap );
	/*
	 * THE CONTRACT IN THE FORMAT'S OWN UNITS (SessionContract.hpp): two warm
	 * starts reach the same tables to C kappa eps, the trace with kappa one
	 * and the geometry with the measured amplification from the trace -- a
	 * resolve converged to round-off. In double that is MaNTA's step of 1e-8;
	 * in single a step near 1e-3 (the plan's section 1).
	 */
	namespace contract = meq::test::session;
	double const traceNoise = contract::noiseBound( contract::traceAmplification );
	double const geometryNoise = contract::noiseBound( contract::geometryAmplification );
	std::printf( "  the format's bounds: trace %.2e, geometry %.2e, a jump %.2e; amplification "
	             "measured here %.1f (q_h) and %.1f (the geometry)\n", traceNoise, geometryNoise,
	             contract::jumpBound(), fluxGap/traceGap, floor/traceGap );
	BOOST_TEST( traceGap < traceNoise,
		"the same tables solved from two warm starts differ by " << traceGap
		<< " of the trace's max, above the format's " << traceNoise << " (C eps)" );
	BOOST_TEST( floor < geometryNoise,
		"the same tables solved from two warm starts differ by " << floor << " of the value, "
		"above the format's " << geometryNoise << " (C kappa eps). A session must converge to "
		"round-off, not to a relative tolerance (NewtonRelativeTolerance below ten eps stops at "
		"the round-off floor, M-306). Their states differ by: trace " << traceGap
		<< ", psi_h " << potentialGap << ", q_h " << fluxGap << ", each of its own max (M-SX-3)" );

	// A CROSSING: Omega stepped by 1e-4 until a node changes element. The box
	// meets about 1.4 a step (M-364), so twenty steps is a wide margin.
	double const step = 1.0e-4;
	double lo = 0.0, hi = 0.0;
	Family left = at( 0.0, base )->family, right;
	std::size_t surface = 0, node = 0;
	bool found = false;
	for ( int j = 1; j <= 20 && !found; ++j )
	{
		right = at( j*step, base )->family;
		found = crossing( *left, *right, surface, node );
		if ( !found )
		{
			left = right;
			lo = j*step;
		}
		hi = j*step;
	}
	BOOST_TEST_REQUIRE( found, "no node of any surface changed element over 2e-3 of Omega, so the "
	                           "test has no crossing to look at; widen the scan" );

	// BISECTED to 1e-9 on that node's element.
	int const leftElement = left->surfaces[ surface ].elements[ node ];
	std::vector<double> const coarseLeft = quantities( *left, surface );
	std::vector<double> const coarseRight = quantities( *right, surface );
	double const coarseWidth = hi - lo;
	while ( hi - lo > 1.0e-9 )
	{
		double const mid = 0.5*( lo + hi );
		Family const f = at( mid, base )->family;
		if ( f->surfaces[ surface ].elements[ node ] == leftElement )
		{
			left = f;
			lo = mid;
		}
		else
		{
			right = f;
			hi = mid;
		}
	}
	int const rightElement = right->surfaces[ surface ].elements[ node ];
	std::vector<double> const a = quantities( *left, surface ), b = quantities( *right, surface );
	double jump = 0.0;
	std::size_t worst = 0;
	for ( std::size_t q = 0; q < a.size(); ++q )
	{
		// Less the smooth change over the interval, from the coarse step's slope.
		double const smooth = ( coarseRight[ q ] - coarseLeft[ q ] )*( hi - lo )/coarseWidth;
		double const change = std::abs( b[ q ] - a[ q ] - smooth )/std::abs( a[ q ] );
		if ( change > jump )
		{
			jump = change;
			worst = q;
		}
	}
	std::printf( "  surface %zu's node %zu crosses from element %d to %d between Omega x ( 1 %+.10e ) "
	             "and ( 1 %+.10e ); across it G moves by %.2e of %s beyond its smooth change\n",
	             surface, node, leftElement, rightElement, lo, hi, jump, quantityName( worst ) );
	// CONTINUOUS: across the crossing G moves, beyond its smooth change, by
	// no more than the format's noise can make, C' C kappa eps. A jump from a
	// decision does not scale with the format: the extraction on psi* and q*
	// jumped by 4.65e-7 at this crossing (M-367).
	BOOST_TEST( jump < contract::jumpBound(),
		"G jumps by " << jump << " of " << quantityName( worst ) << " on surface " << surface
		<< " where its node " << node << " crosses from element " << leftElement << " to "
		<< rightElement << ", within 1e-9 of Omega; the map's noise is " << floor
		<< ". A central difference at MaNTA's 1.5e-8 straddling "
		"it is wrong by the jump over the step (M-364). What removes it is an extraction "
		"continuous in the solved state -- MANTA-EQUILIBRIUM-PLAN.md section 4.5, M-365." );
}

// ===========================================================================
// THE ROTATING MIRROR'S OPEN FIELD LINES: MC-2 (MANTA-EQUILIBRIUM-PLAN.md
// section 8.4), on the differencing machinery MaNTA's step is read against:
// the same tables from two warm starts, and a fine scan's departure from a
// smooth function (M-SESSION-4).
// ===========================================================================

#ifdef MEQ_RUN_PATH

namespace
{
namespace mirror_arm
{
	using namespace meq::test::session;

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

	/// Whether measure() differences the tables at every step of `steps`:
	/// the table MEASUREMENTS.md's M-SESSION-4 and M-SESSION-8 read. Nothing
	/// asserted reads it -- requireSmooth() reads the floor and the fine
	/// scan -- so the suite's case leaves it out and the study
	/// theMirrorsStepTable, run by name, prints it.
	bool stepTable = false;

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
		std::vector<std::vector<double>> differences;
		if ( stepTable )
			std::printf( "    %8s %12s %12s %12s  %s\n", "h", "max |dD|/|D|",
			             "worst", "Newton +/-", "|D| at the worst" );
		for ( double h : stepTable ? steps : std::vector<double>{} )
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
		if ( stepTable && g0.values.size() <= 32 )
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
		"in psi*; what makes it is open (MANTA-EQUILIBRIUM-PLAN.md section 4.6).",
		double amplification = meq::test::session::geometryAmplification )
	{
		double const noise = meq::test::session::noiseBound( amplification );
		double const departure = meq::test::session::jumpBound( amplification );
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

	/// MaNTA's label points on its x in [ 0, 1 ], which is psi_N: the band
	/// is the whole plasma (MIRROR-BAND-PLAN.md MB-0). Four cells' faces and
	/// two Gauss points in each, both labels among them.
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
		return x;
	}

	/*
	 * EVERY DM4 SLOT, per line at the session's labels: psi; V' = dV/dpsi;
	 * R and B at the midplane, and dR/dx there (dR/dV at s = 0 times V' times
	 * dpsi/dx); B and R at each throat; each half's L_par; B and R at every s
	 * node. Beside them dpsi/dx = psi_bnd - psi_inner, and
	 * the two labels, which are the solve's and not the extraction's: a
	 * departure in them is the solve's, one in B_j alone is B's read off q_h.
	 * Each named `<slot>@<line>` or `<slot>@<line>.<node>`.
	 */
	Output dm4Slots( meq::EquilibriumSnapshot const &snapshot )
	{
		Output out;
		BOOST_TEST_REQUIRE( snapshot.mirror );
		meq::MirrorGeometry const &family = *snapshot.mirror;
		double const dPsiDx = family.psiBoundary - family.psiInner;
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
		bool const differenced = r.differences.size() > manta;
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
			if ( !differenced )
				continue;
			w.scale = std::max( w.scale, std::abs( r.differences[ settled ][ k ] ) );
			w.gap = std::max( w.gap, std::abs( r.differences[ manta ][ k ] - r.differences[ settled ][ k ] ) );
		}
		for ( std::size_t k = 0; differenced && k < r.names.size(); ++k )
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

	/// The lines' own measures on a state: the worst corrector or root
	/// residual against the labels' span, and the worst fit distance against
	/// the line's length.
	void printLineMeasures( char const *when, meq::EquilibriumSnapshot const &snapshot )
	{
		meq::MirrorGeometry const &family = *snapshot.mirror;
		double const span = std::abs( family.psiBoundary - family.psiInner );
		double residual = 0.0, distance = 0.0;
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			residual = std::max( residual, line.worstResidual/span );
			distance = std::max( distance, line.fitDistance/line.length );
		}
		std::printf( "  %s: the band's worst residual %.2e of the labels' span, its worst distance "
		             "from the solved flux's contours %.2e of the line's length\n", when, residual,
		             distance );
	}

	/*
	 * THE MIRROR'S SCAN: the fixture at k = 3 -- the coupling's degree, D8 --
	 * on the cut rule, the session's lines at MaNTA's labels with every
	 * decision frozen (MC-1), its Newton to round-off; each of its four tables
	 * scaled by 1 + h through the session.
	 */
	void scanTheMirror()
	{
		using namespace meq::test::session;
		meq::RunOptions options = mirrorOptions( mirrorText( 3, true, 1.0e-16, 1.0e-16 ) );
		options.mirrorDecisions.lines = mirrorLabels();
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		printLineMeasures( "at the start", *run->snapshot() );
		std::size_t const before = results.size();
		for ( std::string const &slot : mirrorSlots() )
		{
			measure( ( std::string( "the rotating mirror, k = 3, cut rule, the session's band: " ) + slot
			           + " scaled by 1 + h" ).c_str(),
			         *run, [ slot ]( double h ) { return mirrorTables( slot, 1.0 + h ); },
			         dm4Slots );
			printBySlot( results.back() );
		}
		BOOST_TEST( results.size() == before + mirrorSlots().size() );
		printLineMeasures( "at the end", *run->snapshot() );
	}
}
}

/*
 * MC-2: IS THE MIRROR'S GEOMETRY A SMOOTH FUNCTION OF ITS TABLES? At frozen
 * decisions -- lines, nodes and the band's counts -- read off the band, it
 * must be, to the format's contract: MC-6's analytic E' differentiates it.
 */
BOOST_AUTO_TEST_CASE( theMirrorIsSmoothInItsTables )
{
	mirror_arm::stepTable = false;
	mirror_arm::scanTheMirror();
	// THE BAND'S ROUND-OFF AMPLIFIER, NOT ITS DISCRETISATION: the band's Newton
	// is converged to round-off (a further step moves X by 1.7e-15 of its
	// extent) and X does not respond to a relative 1e-13 perturbation of the
	// flux beyond its 5e-16 floor. B is the field's and reads 1e-15 across warm
	// starts; the slope dR_mid/dx is differenced along the band's psi axis,
	// which amplifies X's floor by the differentiation matrices to 1.3e-12
	// (SessionContract.hpp, bandAmplification).
	mirror_arm::requireSmooth( "The decisions are frozen and the lines are read off the band at its frozen counts: "
	               "what still departs is read by slot above (M-SESSION-8; "
	               "MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-2).",
	               meq::test::session::bandAmplification );
}

/*
 * THE SAME SCAN WITH THE STEP TABLE: each table differenced centrally at
 * every step from 1e-2 to 1e-10, which MEASUREMENTS.md's M-SESSION-4 and
 * M-SESSION-8 read (the by-slot D8-D5 columns). A study, run by name: it
 * asserts what theMirrorIsSmoothInItsTables does, at 72 more resolves.
 */
BOOST_AUTO_TEST_CASE( theMirrorsStepTable, *boost::unit_test::disabled() )
{
	mirror_arm::stepTable = true;
	mirror_arm::scanTheMirror();
	mirror_arm::stepTable = false;
	mirror_arm::requireSmooth( "The step table's study: see theMirrorIsSmoothInItsTables.",
	               meq::test::session::bandAmplification );
}

#endif
