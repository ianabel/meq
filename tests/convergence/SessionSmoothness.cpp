#define BOOST_TEST_MODULE SessionSmoothness
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <memory>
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
