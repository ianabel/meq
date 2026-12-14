/*
 * MC-6's E' ON THE ROTATING MIRROR'S FAMILY (MANTA-EQUILIBRIUM-PLAN.md section
 * 8.4; INVERSE-EQUILIBRIUM-PLAN.md IE-4): meq::Run::mirrorFamilyTangent()
 * applied to meq::Run::mirrorDataDirection() of a state direction, against
 * the frozen-state central difference -- meq::Run::mirrorFamilyOfState() at
 * the state moved along the direction both ways, the band re-solved at the
 * frozen counts and the family re-read at the frozen decisions, psi* and q*
 * reconstructed from the moved state and the source's labels and gauge
 * crossing moved with it. The direction is a real one: the difference of two
 * solved states, the second at one table scaled by 1 + 1e-3, so that every
 * part moves -- the HDG state, both labels and the midplane gauge's knots.
 *
 * WHAT THIS DOES NOT COVER: the state's own response to the tables (MC-5's
 * retained tangent), which the composed row G' dp adds; and E'^T beyond the
 * data level (D7).
 */

#define BOOST_TEST_MODULE MirrorFamilyTangent
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "meq/Run.hpp"

#include "MeshEdges.hpp"
#include "SessionCases.hpp"

namespace
{
	using namespace meq::test::session;

	/// Each kind of slot of a family as one list: R_mid, dR_mid/dpsi, B_mid,
	/// V', L per half, R_j, Z_j, B_j.
	std::vector<std::vector<double>> kindsOf( meq::MirrorGeometry const &family )
	{
		std::vector<std::vector<double>> out( 9 );
		for ( meq::MirrorFieldLine const &line : family.lines )
		{
			out[ 0 ].push_back( line.rMidplane );
			out[ 1 ].push_back( line.rMidplanePrime );
			out[ 2 ].push_back( line.bMidplane );
			out[ 3 ].push_back( line.vPrime );
			out[ 4 ].push_back( line.lengthLower );
			out[ 5 ].push_back( line.lengthUpper );
			out[ 6 ].insert( out[ 6 ].end(), line.radius.begin(), line.radius.end() );
			out[ 7 ].insert( out[ 7 ].end(), line.z.begin(), line.z.end() );
			out[ 8 ].insert( out[ 8 ].end(), line.field.begin(), line.field.end() );
		}
		return out;
	}

	std::vector<std::vector<double>> kindsOf( std::vector<meq::BandLineSlots> const &slots )
	{
		std::vector<std::vector<double>> out( 9 );
		for ( meq::BandLineSlots const &s : slots )
		{
			out[ 0 ].push_back( s.rMidplane );
			out[ 1 ].push_back( s.rMidplanePrime );
			out[ 2 ].push_back( s.bMidplane );
			out[ 3 ].push_back( s.vPrime );
			out[ 4 ].push_back( s.lengthLower );
			out[ 5 ].push_back( s.lengthUpper );
			out[ 6 ].insert( out[ 6 ].end(), s.radius.begin(), s.radius.end() );
			out[ 7 ].insert( out[ 7 ].end(), s.z.begin(), s.z.end() );
			out[ 8 ].insert( out[ 8 ].end(), s.field.begin(), s.field.end() );
		}
		return out;
	}

	char const *const kindName[ 9 ] = { "R_mid", "dR_mid/dpsi", "B_mid", "V'", "L_lower", "L_upper", "R_j", "Z_j",
		                                "B_j" };

	meq::Run::MirrorState along( meq::Run::MirrorState const &base, meq::Run::MirrorState const &direction,
	                             double t )
	{
		meq::Run::MirrorState out = base;
		for ( std::size_t i = 0; i < out.state.size(); ++i )
			out.state[ i ] += t*direction.state[ i ];
		out.psiInner += t*direction.psiInner;
		out.psiBoundary += t*direction.psiBoundary;
		for ( std::size_t k = 0; k < out.gaugeCrossings.size(); ++k )
			out.gaugeCrossings[ k ] += t*direction.gaugeCrossings[ k ];
		return out;
	}
}

BOOST_AUTO_TEST_CASE( theFamilysTangentIsTheFrozenStatesCentralDifference )
{
	std::string const text = mirrorText( 2, true );
	std::unique_ptr<meq::Run> const base = solvedMirror( mirrorOptions( text ) );
	std::string const slot = mirrorSlots().front();
	std::unique_ptr<meq::Run> const moved =
		solvedMirror( mirrorOptions( text, { { slot, mirrorTable( slot, 1.0 + 1.0e-3 ) } } ) );

	meq::Run::MirrorState const state = base->mirrorState();
	meq::Run::MirrorState direction = moved->mirrorState();
	BOOST_TEST_REQUIRE( direction.state.size() == state.state.size() );
	BOOST_TEST_REQUIRE( direction.gaugeCrossings.size() == state.gaugeCrossings.size() );
	for ( std::size_t i = 0; i < direction.state.size(); ++i )
		direction.state[ i ] -= state.state[ i ];
	direction.psiInner -= state.psiInner;
	direction.psiBoundary -= state.psiBoundary;
	for ( std::size_t k = 0; k < direction.gaugeCrossings.size(); ++k )
		direction.gaugeCrossings[ k ] -= state.gaugeCrossings[ k ];
	BOOST_TEST_MESSAGE( "the direction: d psi_inner " << direction.psiInner << ", d psi_bnd "
	                    << direction.psiBoundary << ", " << direction.gaugeCrossings.size() << " gauge knots" );

	meq::InverseBandFamilyTangent const &tangent = base->mirrorFamilyTangent();
	meq::Run::MirrorDataDirection const data = base->mirrorDataDirection( direction );
	std::vector<std::vector<double>> const exact = kindsOf( tangent.apply( data.data, data.bR, data.bZ ) );

	// The frozen state itself is the served family, to the band's Newton
	// started from its own answer: a step under the step tolerance.
	{
		std::vector<std::vector<double>> const served = kindsOf( *base->snapshot()->mirror );
		std::vector<std::vector<double>> const again = kindsOf( base->mirrorFamilyOfState( state ) );
		double apart = 0.0;
		for ( std::size_t k = 0; k < served.size(); ++k )
			for ( std::size_t m = 0; m < served[ k ].size(); ++m )
				apart = std::max( apart, std::abs( served[ k ][ m ] - again[ k ][ m ] )
				                         /std::max( 1.0, std::abs( served[ k ][ m ] ) ) );
		BOOST_TEST_MESSAGE( "the state's own family against the served one: " << apart );
		BOOST_TEST( apart <= meq::bandStepToleranceFor( meq::bandAccuracyTarget ) );
	}

	/*
	 * Central differences at 2s and s along the direction, and Richardson.
	 * The direction is small -- a table moved by 1e-3 moves the lines by about
	 * 4e-7 m -- and the difference's round-off goes as 1/s (MEASURED: at
	 * s = 0.5 and 1, V' 7.0e-8 and 6.4e-9 of its scale), so the state is moved
	 * along it by s = 64, the lines by about 3e-5 m: the frozen-state map is
	 * defined at any state. B IS q~'s, CONTINUOUS ACROSS ELEMENT FACES. Read
	 * from q_h it was not: at s = 64 B_j's difference was 7.5e-2 of its scale,
	 * at no rate, a read point crossing a face (MEASURED, 2026-11-25). From q~
	 * it is 5.3e-4 there (MEASURED, 2026-11-26): no jump, but q~'s gradient
	 * jumps across a face, so B_j kinks where its node crosses one and the
	 * difference across the kink is not E', the element's own derivative.
	 * B_j is held to the bound at s = 0.5, where no node crosses, and its
	 * kinks are measured below.
	 */
	// Which line nodes cross an element face over the widest stencil, +-2s:
	// where E' is one-sided (MEASUREMENTS.md M-673).
	std::vector<std::array<double, 4>> const edges = meshEdges();
	std::size_t const nodesPerLine = exact[ 6 ].size()/exact[ 0 ].size();
	auto richardson = [ & ]( double step )
	{
		std::vector<std::vector<std::vector<double>>> central;
		std::vector<bool> crosses( exact[ 6 ].size(), false );
		for ( double s : { 2.0*step, step } )
		{
			std::vector<std::vector<double>> const plus =
				kindsOf( base->mirrorFamilyOfState( along( state, direction, s ) ) );
			std::vector<std::vector<double>> const minus =
				kindsOf( base->mirrorFamilyOfState( along( state, direction, -s ) ) );
			if ( s == 2.0*step )
				for ( std::size_t m = 0; m < crosses.size(); ++m )
					crosses[ m ] = crossesAnEdge( edges, plus[ 6 ][ m ], plus[ 7 ][ m ], minus[ 6 ][ m ], minus[ 7 ][ m ] );
			std::vector<std::vector<double>> difference( plus.size() );
			for ( std::size_t k = 0; k < plus.size(); ++k )
				for ( std::size_t m = 0; m < plus[ k ].size(); ++m )
					difference[ k ].push_back( ( plus[ k ][ m ] - minus[ k ][ m ] )/( 2.0*s ) );
			central.push_back( difference );
		}
		std::vector<double> errors( exact.size() );
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			double scale = 0.0, coarse = 0.0, fine = 0.0, extrapolated = 0.0;
			std::size_t worstEntry = 0;
			for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
			{
				double const r = ( 4.0*central[ 1 ][ k ][ m ] - central[ 0 ][ k ][ m ] )/3.0;
				scale = std::max( scale, std::abs( exact[ k ][ m ] ) );
				coarse = std::max( coarse, std::abs( central[ 0 ][ k ][ m ] - exact[ k ][ m ] ) );
				fine = std::max( fine, std::abs( central[ 1 ][ k ][ m ] - exact[ k ][ m ] ) );
				if ( std::abs( r - exact[ k ][ m ] ) > extrapolated )
				{
					extrapolated = std::abs( r - exact[ k ][ m ] );
					worstEntry = m;
				}
			}
			// The worst entry's stencil: a node's own crossing, or for a
			// line's slot, how many of its line's nodes cross.
			std::size_t crossing = 0;
			if ( k >= 6 )
				crossing = crosses[ worstEntry ] ? 1 : 0;
			else
				for ( std::size_t j = 0; j < nodesPerLine; ++j )
					crossing += crosses[ worstEntry*nodesPerLine + j ] ? 1 : 0;
			BOOST_TEST_MESSAGE( "s = " << step << ", " << kindName[ k ] << ": scale " << scale << "; central at 2s "
			                    << coarse/scale << ", at s " << fine/scale << ", Richardson " << extrapolated/scale
			                    << "; worst at entry " << worstEntry << " (line "
			                    << ( k >= 6 ? worstEntry/nodesPerLine : worstEntry ) << "), "
			                    << ( k >= 6 ? ( crossing ? "its stencil crosses a face"
			                                             : "its stencil crosses no face" )
			                                : std::to_string( crossing ) + " of its line's nodes cross a face" ) );
			BOOST_TEST( scale > 0.0 );
			errors[ k ] = extrapolated/scale;
		}
		return errors;
	};
	std::vector<double> const large = richardson( 64.0 );
	std::vector<double> const small = richardson( 0.5 );
	double worst = 0.0;
	std::size_t worstKind = 0;
	for ( std::size_t k = 0; k < exact.size(); ++k )
		if ( ( k == 8 ? small[ k ] : large[ k ] ) > worst )
		{
			worst = k == 8 ? small[ k ] : large[ k ];
			worstKind = k;
		}

	/*
	 * B_j's KINKS. q~ is continuous across faces and its gradient is not, so
	 * B_j along the direction is C0 with a kink where its node crosses a face,
	 * and E' -- the element's own derivative -- is one-sided only there. At
	 * s = 64 the nodes move about 3e-5 m and some cross: B_j along t in
	 * [ -128, 128 ] at steps of 4, each such node's kink located by its
	 * largest second difference, and the slopes either side by central
	 * differences two steps away. What MaNTA reads: the jump in B_j's slope
	 * across a face, against the slope.
	 */
	{
		std::vector<double> ts;
		std::vector<std::vector<double>> path;
		for ( int k = 0; k <= 64; ++k )
		{
			ts.push_back( -128.0 + 4.0*k );
			path.push_back( kindsOf( base->mirrorFamilyOfState( along( state, direction, ts.back() ) ) )[ 8 ] );
		}
		double scale = 0.0;
		for ( double x : exact[ 8 ] )
			scale = std::max( scale, std::abs( x ) );
		int crossing = 0;
		double worstJump = 0.0;
		for ( std::size_t m = 0; m < exact[ 8 ].size(); ++m )
		{
			std::size_t at = 0;
			double curvature = 0.0, smooth = 0.0;
			for ( std::size_t k = 1; k + 1 < ts.size(); ++k )
			{
				double const d2 = std::abs( path[ k + 1 ][ m ] - 2.0*path[ k ][ m ] + path[ k - 1 ][ m ] );
				if ( d2 > curvature )
				{
					curvature = d2;
					at = k;
				}
			}
			std::vector<double> d2s;
			for ( std::size_t k = 1; k + 1 < ts.size(); ++k )
				d2s.push_back( std::abs( path[ k + 1 ][ m ] - 2.0*path[ k ][ m ] + path[ k - 1 ][ m ] ) );
			std::nth_element( d2s.begin(), d2s.begin() + static_cast<std::ptrdiff_t>( d2s.size()/2 ), d2s.end() );
			smooth = d2s[ d2s.size()/2 ];
			// A kink stands well above the path's own curvature, its median
			// second difference: MEASURED, a throat node's 50 and 13 times it.
			if ( !( curvature > 10.0*smooth ) || at < 3 || at + 3 >= ts.size() )
				continue;
			++crossing;
			double const left = ( path[ at - 1 ][ m ] - path[ at - 3 ][ m ] )/( ts[ at - 1 ] - ts[ at - 3 ] );
			double const right = ( path[ at + 3 ][ m ] - path[ at + 1 ][ m ] )/( ts[ at + 3 ] - ts[ at + 1 ] );
			double const slope = std::max( std::abs( exact[ 8 ][ m ] ), std::abs( left ) );
			double const jump = std::abs( right - left )/slope;
			worstJump = std::max( worstJump, jump );
			BOOST_TEST_MESSAGE( "B_j entry " << m << ": a kink near t = " << ts[ at ] << ", slope " << left << " then "
			                    << right << " (E' at t = 0: " << exact[ 8 ][ m ] << "), the jump " << jump
			                    << " of the slope, " << std::abs( right - left )/scale << " of B_j's scale" );
		}
		BOOST_TEST_MESSAGE( crossing << " of " << exact[ 8 ].size() << " nodes cross a face on t in [ -128, 128 ]; "
		                    "the largest slope jump " << worstJump << " of the slope" );
		// The entry whose s = 64 difference is furthest from E': its path.
		std::size_t worstEntry = 0;
		double worstError = -1.0;
		for ( std::size_t m = 0; m < exact[ 8 ].size(); ++m )
		{
			double const r = ( 4.0*( path[ 48 ][ m ] - path[ 16 ][ m ] )/128.0 - ( path[ 64 ][ m ] - path[ 0 ][ m ] )/256.0 )/3.0;
			double const error = std::abs( r - exact[ 8 ][ m ] );
			if ( error > worstError )
			{
				worstError = error;
				worstEntry = m;
			}
		}
		std::size_t const nodes = exact[ 8 ].size()/exact[ 0 ].size();
		BOOST_TEST_MESSAGE( "the worst B_j entry " << worstEntry << " (line " << worstEntry/nodes << ", node "
		                    << worstEntry%nodes << " of " << nodes << "): E' " << exact[ 8 ][ worstEntry ]
		                    << ", off by " << worstError );
		for ( std::size_t k = 0; k < ts.size(); ++k )
		{
			double const linear = path[ 32 ][ worstEntry ] + exact[ 8 ][ worstEntry ]*ts[ k ];
			double const d2 = ( k == 0 || k + 1 == ts.size() ) ? 0.0
				: path[ k + 1 ][ worstEntry ] - 2.0*path[ k ][ worstEntry ] + path[ k - 1 ][ worstEntry ];
			BOOST_TEST_MESSAGE( "  t " << ts[ k ] << ": B_j - ( B_j( 0 ) + E' t ) " << path[ k ][ worstEntry ] - linear
			                    << ", second difference " << d2 );
		}
	}
	BOOST_TEST_MESSAGE( "worst " << worst << ", " << kindName[ worstKind ] );
	// Red with the band at its cap: at s = 64 the outer lines miss by
	// Richardson's truncation, and below s = 32 the difference's round-off
	// rises past the bound (MEASUREMENTS.md M-676).
	BOOST_TEST( worst <= 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget ) );

	/*
	 * E'^T at the data level: < bar, E' d > = < E'^T bar, d >, to the band
	 * LU's round-off (MEASUREMENTS.md M-675). THE BOUND, C kappa eps size:
	 * each side carries one solve on the kept factors, E' a plain one and
	 * E'^T a transposed one, and a backward-stable LU's answer is off by up
	 * to kappa u of itself in norm, u = eps/2 -- so each side by up to
	 * kappa u of its sum's size, and the pair by kappa eps. kappa is the
	 * factors' own condition number, estimated by the code
	 * (InverseBandSolution::conditionEstimate(), Hager's estimator), which
	 * reads low by up to a factor of about three: C = 3. The sums' own
	 * round-off, n u of their size, is far below it.
	 */
	std::vector<meq::BandLineSlots> bar = tangent.apply( data.data, data.bR, data.bZ );
	double phase = 0.0;
	auto next = [ &phase ]() { return std::cos( phase += 0.37 ); };
	double left = 0.0, size = 0.0;
	{
		std::vector<std::vector<double>> const forward = kindsOf( bar );
		for ( meq::BandLineSlots &b : bar )
		{
			b.rMidplane = next();
			b.rMidplanePrime = next();
			b.bMidplane = next();
			b.vPrime = next();
			b.lengthLower = next();
			b.lengthUpper = next();
			for ( std::vector<double> *v : { &b.radius, &b.z, &b.field } )
				for ( double &x : *v )
					x = next();
		}
		std::vector<std::vector<double>> const weights = kindsOf( bar );
		for ( std::size_t k = 0; k < forward.size(); ++k )
			for ( std::size_t m = 0; m < forward[ k ].size(); ++m )
			{
				left += weights[ k ][ m ]*forward[ k ][ m ];
				size += std::abs( weights[ k ][ m ]*forward[ k ][ m ] );
			}
		// The derivatives across lines: V''s and the lengths' are in the
		// pair; the nodes' have no transpose (G'^T is deferred) and are
		// cleared.
		std::vector<meq::BandLineSlots> const moved = tangent.apply( data.data, data.bR, data.bZ );
		for ( std::size_t l = 0; l < bar.size(); ++l )
		{
			meq::BandLineSlots &b = bar[ l ];
			b.radiusPrime.clear();
			b.fieldPrime.clear();
			b.vPrimePrime = next();
			b.lengthLowerPrime = next();
			b.lengthUpperPrime = next();
			for ( double const term : { b.vPrimePrime*moved[ l ].vPrimePrime,
			                            b.lengthLowerPrime*moved[ l ].lengthLowerPrime,
			                            b.lengthUpperPrime*moved[ l ].lengthUpperPrime } )
			{
				left += term;
				size += std::abs( term );
			}
		}
	}
	meq::BandDataDirection dataBar;
	std::vector<double> bRBar, bZBar;
	tangent.applyTransposed( bar, dataBar, bRBar, bZBar );
	double right = dataBar.psiInner*data.data.psiInner + dataBar.psiOuter*data.data.psiOuter;
	for ( std::size_t k = 0; k < data.data.flux.size(); ++k )
		right += dataBar.flux[ k ]*data.data.flux[ k ];
	for ( std::size_t k = 0; k < data.data.source.size(); ++k )
		right += dataBar.source[ k ]*data.data.source[ k ];
	for ( std::size_t p = 0; p < data.bR.size(); ++p )
		right += bRBar[ p ]*data.bR[ p ] + bZBar[ p ]*data.bZ[ p ];
	// The round-off is the larger side's: the transposed side's terms carry
	// the second psi-derivative weights of V''s, far larger than the slots.
	double transposedSize = std::abs( dataBar.psiInner*data.data.psiInner )
	                        + std::abs( dataBar.psiOuter*data.data.psiOuter );
	for ( std::size_t k = 0; k < data.data.flux.size(); ++k )
		transposedSize += std::abs( dataBar.flux[ k ]*data.data.flux[ k ] );
	for ( std::size_t k = 0; k < data.data.source.size(); ++k )
		transposedSize += std::abs( dataBar.source[ k ]*data.data.source[ k ] );
	for ( std::size_t p = 0; p < data.bR.size(); ++p )
		transposedSize += std::abs( bRBar[ p ]*data.bR[ p ] ) + std::abs( bZBar[ p ]*data.bZ[ p ] );
	size = std::max( size, transposedSize );
	double const kappa = tangent.band().conditionEstimate();
	double const adjointBound = 3.0*kappa*std::numeric_limits<double>::epsilon()*size;
	BOOST_TEST_MESSAGE( "< bar, E' d > " << left << ", < E'^T bar, d > " << right << ", the sums' size " << size
	                    << ", the band LU's condition estimate " << kappa << ", the bound " << adjointBound );
	BOOST_TEST( std::abs( left - right ) <= adjointBound );
}
