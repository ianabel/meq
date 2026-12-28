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
 * retained tangent), which the composed row G' dp adds; E'^T beyond the
 * data level (D7); and the tangent at a node whose stencil crosses an
 * element face, and on its line, which is one-sided by design (M-673).
 */

#define BOOST_TEST_MODULE MirrorFamilyTangent
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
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

namespace
{
	/// The frozen state and a real direction from it: the difference of two
	/// solved states, the second at one table scaled by 1 + 1e-3, so that
	/// every part moves -- the HDG state, both labels and the gauge's knots.
	struct Frozen
	{
		std::unique_ptr<meq::Run> base;
		meq::Run::MirrorState state, direction;
	};

	/// @a marked: the coils marked their own image about z = 0, so that the
	/// band is solved on its upper half ([conductors] UpDownSymmetric).
	Frozen frozen( bool marked = false )
	{
		Frozen out;
		std::string text = mirrorText( 2, true );
		if ( marked )
		{
			std::string const table = "\n[conductors]\n";
			std::size_t const at = text.find( table );
			BOOST_TEST_REQUIRE( at != std::string::npos );
			text.insert( at + table.size(), "UpDownSymmetric = true\n" );
		}
		out.base = solvedMirror( mirrorOptions( text ) );
		std::string const slot = mirrorSlots().front();
		std::unique_ptr<meq::Run> const moved =
			solvedMirror( mirrorOptions( text, { { slot, mirrorTable( slot, 1.0 + 1.0e-3 ) } } ) );
		out.state = out.base->mirrorState();
		out.direction = moved->mirrorState();
		meq::Run::MirrorState &direction = out.direction;
		BOOST_TEST_REQUIRE( direction.state.size() == out.state.state.size() );
		BOOST_TEST_REQUIRE( direction.gaugeCrossings.size() == out.state.gaugeCrossings.size() );
		for ( std::size_t i = 0; i < direction.state.size(); ++i )
			direction.state[ i ] -= out.state.state[ i ];
		direction.psiInner -= out.state.psiInner;
		direction.psiBoundary -= out.state.psiBoundary;
		for ( std::size_t k = 0; k < direction.gaugeCrossings.size(); ++k )
			direction.gaugeCrossings[ k ] -= out.state.gaugeCrossings[ k ];
		BOOST_TEST_MESSAGE( "the direction: d psi_inner " << direction.psiInner << ", d psi_bnd "
		                    << direction.psiBoundary << ", " << direction.gaugeCrossings.size() << " gauge knots" );
		return out;
	}
}

namespace
{
	/// The largest departure, of its kind's scale, of @a exact -- E' along the
	/// setup's direction -- from the frozen state's central differences; at the
	/// short steps alone, every slot compared, where @a shortSteps.
	double worstAgainstDifferences( Frozen const &setup, std::vector<std::vector<double>> const &exact,
	                                bool shortSteps = false )
	{
		meq::Run *const base = setup.base.get();
		meq::Run::MirrorState const &state = setup.state;
		meq::Run::MirrorState const &direction = setup.direction;
		/*
		 * Central differences at several steps s along the direction, and
		 * Richardson's extrapolation of them to s = 0 in s^2. The direction is
		 * small -- a table moved by 1e-3 moves the lines by about 4e-7 m -- and
		 * the difference's round-off goes as 1/s (MEASURED: at s = 0.5 and 1, V'
		 * 7.0e-8 and 6.4e-9 of its scale), so the state is moved along it by s
		 * = 32 and 64, the lines by up to about 3e-5 m: the frozen-state map is
		 * defined at any state. TWO STEPS, whose weights' sizes sum to 1.7: on
		 * the session band the s^4 term they leave is under the round-off (the
		 * worst kind reads 5.9e-10 of its scale at 32 and 64, 4.2e-10 at 48 and
		 * 96), where four steps in [ 32, 64 ], weights summing to 15, amplify
		 * the round-off to 4.5e-9 (MEASUREMENTS.md M-821). B IS q~'s, CONTINUOUS ACROSS ELEMENT FACES. Read
		 * from q_h it was not: at s = 64 B_j's difference was 7.5e-2 of its scale,
		 * at no rate, a read point crossing a face (MEASURED, 2026-11-25). From q~
		 * it is 5.3e-4 there (MEASURED, 2026-11-26): no jump, but q~'s gradient
		 * jumps across a face, so B_j kinks where its node crosses one and the
		 * difference across the kink is not E', the element's own derivative.
		 * B_j and B_mid are held to the bound at s = 0.5, where no node crosses,
		 * and B_j's kinks are measured below.
		 */
		/*
		 * A LINE NODE WHOSE STENCIL CROSSES AN ELEMENT FACE IS SET ASIDE, as in
		 * MirrorTableResponse (MEASUREMENTS.md M-673): the band reads psi~ and
		 * q~, continuous across faces with gradients that jump there, so a node
		 * whose stencil, out to the widest step, crosses a face moves with a kink, and E' -- the
		 * element's own derivative -- is one-sided there. Its own slots R_j, Z_j
		 * and B_j are not compared, nor its line's slots, which integrate along
		 * the line through it. Each is named. A missing term shows at every node
		 * and on every line, so at most a hundredth of the nodes and a fifth of
		 * the lines may be set aside: of the 25 lines, 3 at s = 64.
		 */
		std::vector<std::array<double, 4>> const edges = meshEdges();
		std::size_t const nodesPerLine = exact[ 6 ].size()/exact[ 0 ].size();
		std::size_t const lineCount = exact[ 0 ].size();
		std::vector<std::vector<double>> const atState = kindsOf( *base->snapshot()->mirror );
		auto richardson = [ & ]( std::vector<double> const &steps )
		{
			// The steps widest first; each central difference's weight in the
			// extrapolation to zero in s^2.
			std::vector<double> weight( steps.size(), 1.0 );
			double weightSize = 0.0;
			for ( std::size_t i = 0; i < steps.size(); ++i )
			{
				for ( std::size_t j = 0; j < steps.size(); ++j )
					if ( j != i )
						weight[ i ] *= steps[ j ]*steps[ j ]/( steps[ j ]*steps[ j ] - steps[ i ]*steps[ i ] );
				weightSize += std::abs( weight[ i ] );
			}
			std::ostringstream named;
			for ( double const s : steps )
				named << ( named.tellp() > 0 ? ", " : "" ) << s;
			std::string const step = "s = " + named.str();
			std::vector<std::vector<std::vector<double>>> central;
			std::vector<bool> crosses( exact[ 6 ].size(), false );
			for ( double const s : steps )
			{
				std::vector<std::vector<double>> const plus =
					kindsOf( base->mirrorFamilyOfState( along( state, direction, s ) ) );
				std::vector<std::vector<double>> const minus =
					kindsOf( base->mirrorFamilyOfState( along( state, direction, -s ) ) );
				if ( s == steps.front() )
					for ( std::size_t m = 0; m < crosses.size(); ++m )
						crosses[ m ] = crossesAnEdge( edges, plus[ 6 ][ m ], plus[ 7 ][ m ], minus[ 6 ][ m ], minus[ 7 ][ m ] );
				std::vector<std::vector<double>> difference( plus.size() );
				for ( std::size_t k = 0; k < plus.size(); ++k )
					for ( std::size_t m = 0; m < plus[ k ].size(); ++m )
						difference[ k ].push_back( ( plus[ k ][ m ] - minus[ k ][ m ] )/( 2.0*s ) );
				central.push_back( difference );
			}
			std::vector<bool> lineCrosses( lineCount, false );
			std::size_t crossingNodes = 0;
			for ( std::size_t m = 0; m < crosses.size(); ++m )
				if ( crosses[ m ] )
				{
					++crossingNodes;
					lineCrosses[ m/nodesPerLine ] = true;
					BOOST_TEST_MESSAGE( step << ": line " << m/nodesPerLine << " node " << m%nodesPerLine
					                    << " at ( " << atState[ 6 ][ m ] << ", " << atState[ 7 ][ m ]
					                    << " ) crosses an element face over the widest step, and is set aside with its line" );
				}
			std::size_t const crossingLines = static_cast<std::size_t>(
				std::count( lineCrosses.begin(), lineCrosses.end(), true ) );
			BOOST_TEST_MESSAGE( step << ": " << crossingNodes << " of " << crosses.size() << " nodes, on "
			                    << crossingLines << " of " << lineCount << " lines, set aside; the weights' sizes sum to "
			                    << weightSize );
			BOOST_TEST( ( shortSteps || crossingNodes*100 <= crosses.size() ), step << ": " << crossingNodes << " of "
			            << crosses.size() << " nodes cross a face: too many to set aside as the field's kinks" );
			BOOST_TEST( ( shortSteps || crossingLines*5 <= lineCount ), step << ": " << crossingLines << " of " << lineCount
			            << " lines hold a node that crosses a face: too many to set aside" );
			auto setAside = [ & ]( std::size_t k, std::size_t m )
			{
				return !shortSteps && ( k >= 6 ? bool( crosses[ m ] ) : bool( lineCrosses[ m ] ) );
			};
			std::vector<double> errors( exact.size() );
			for ( std::size_t k = 0; k < exact.size(); ++k )
			{
				double scale = 0.0, coarse = 0.0, fine = 0.0, extrapolated = 0.0, asideWorst = 0.0;
				std::size_t worstEntry = 0;
				for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
				{
					double r = 0.0;
					for ( std::size_t i = 0; i < steps.size(); ++i )
						r += weight[ i ]*central[ i ][ k ][ m ];
					scale = std::max( scale, std::abs( exact[ k ][ m ] ) );
					if ( setAside( k, m ) )
					{
						asideWorst = std::max( asideWorst, std::abs( r - exact[ k ][ m ] ) );
						continue;
					}
					coarse = std::max( coarse, std::abs( central[ 0 ][ k ][ m ] - exact[ k ][ m ] ) );
					fine = std::max( fine, std::abs( central.back()[ k ][ m ] - exact[ k ][ m ] ) );
					if ( std::abs( r - exact[ k ][ m ] ) > extrapolated )
					{
						extrapolated = std::abs( r - exact[ k ][ m ] );
						worstEntry = m;
					}
				}
				BOOST_TEST_MESSAGE( step << ", " << kindName[ k ] << ": scale " << scale << "; central at the widest "
				                    << coarse/scale << ", at the narrowest " << fine/scale << ", Richardson " << extrapolated/scale
				                    << " at entry " << worstEntry << " (line "
				                    << ( k >= 6 ? worstEntry/nodesPerLine : worstEntry ) << "); set aside, "
				                    << asideWorst/scale );
				BOOST_TEST( scale > 0.0 );
				errors[ k ] = extrapolated/scale;
			}
			return errors;
		};
		std::vector<double> const small = richardson( { 1.0, 0.5 } );
		std::vector<double> const large = shortSteps ? small : richardson( { 64.0, 32.0 } );
		double worst = 0.0;
		std::size_t worstKind = 0;
		for ( std::size_t k = 0; k < exact.size(); ++k )
		{
			// B at the midplane and at the nodes is the fit's, whose read
			// points cross faces over the wide steps on every line.
			double const error = k == 2 || k == 8 ? small[ k ] : large[ k ];
			if ( error > worst )
			{
				worst = error;
				worstKind = k;
			}
		}
		BOOST_TEST_MESSAGE( "worst " << worst << ", " << kindName[ worstKind ] );
		return worst;
	}
}

BOOST_AUTO_TEST_CASE( theFamilysTangentIsTheFrozenStatesCentralDifference )
{
	Frozen const setup = frozen();
	meq::Run *const base = setup.base.get();
	meq::Run::MirrorState const &state = setup.state;
	meq::Run::MirrorState const &direction = setup.direction;

	meq::InverseBandFamilyTangent const &tangent = setup.base->mirrorFamilyTangent();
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

	double const worst = worstAgainstDifferences( setup, exact );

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
	BOOST_TEST( worst <= 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget ) );
}

/// The same with the coils marked their own image about z = 0, the band and its
/// tangent on the upper half and the direction's odd part, the mesh's, in
/// neither: at the short steps alone, whose round-off is what is left (up to
/// 4.7e-8 of a kind's scale), and held to the accuracy the band is solved to.
BOOST_AUTO_TEST_CASE( theSymmetricFamilysTangentIsTheFrozenStatesCentralDifference )
{
	Frozen const setup = frozen( true );
	meq::InverseBandFamilyTangent const &tangent = setup.base->mirrorFamilyTangent();
	BOOST_TEST_REQUIRE( tangent.band().upDownSymmetric );
	meq::Run::MirrorDataDirection const data = setup.base->mirrorDataDirection( setup.direction );
	double const worst = worstAgainstDifferences( setup, kindsOf( tangent.apply( data.data, data.bR, data.bZ ) ),
	                                              true );
	BOOST_TEST( worst <= meq::defaultAccuracyTarget );
}

/*
 * E'^T AT THE DATA LEVEL: < bar, E' d > = < E'^T bar, d > for the frozen
 * state's direction and a fixed bar, to the band LU's round-off
 * (MEASUREMENTS.md M-675). THE BOUND, C kappa eps size: each side carries
 * one solve on the kept factors, E' a plain one and E'^T a transposed one,
 * and a backward-stable LU's answer is off by up to kappa u of itself in
 * norm, u = eps/2 -- so each side by up to kappa u of its sum's size, and
 * the pair by kappa eps. kappa is the factors' own condition number,
 * estimated by the code (InverseBandSolution::conditionEstimate(), Hager's
 * estimator), which reads low by up to a factor of about three: C = 3. The
 * sums' own round-off, n u of their size, is far below it.
 */
namespace
{
	/// @a withCurvature: V''s slots with the rest; @a curvatureAtItsTerms: their
	/// size that of the terms each is the sum of.
	void checkPairing( Frozen const &setup, bool withCurvature = true, bool curvatureAtItsTerms = false )
	{
		meq::InverseBandFamilyTangent const &tangent = setup.base->mirrorFamilyTangent();
		meq::Run::MirrorDataDirection const data = setup.base->mirrorDataDirection( setup.direction );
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
				b.zPrime.clear();
				b.fieldPrime.clear();
				b.vPrimePrime = withCurvature ? next() : 0.0;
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
		if ( curvatureAtItsTerms )
		{
			// V'' at a line is the psi axis's derivative row there times V' at
			// the nodes: the sum its round-off is of, each dV' its largest.
			std::vector<meq::MirrorFieldLine> const &lines = setup.base->snapshot()->mirror->lines;
			meq::BandAxis const &psiAxis = tangent.band().psiAxis;
			std::size_t const np = psiAxis.size();
			double largest = 0.0, terms = 0.0;
			for ( meq::BandLineSlots const &moved : tangent.apply( data.data, data.bR, data.bZ ) )
				largest = std::max( largest, std::abs( moved.vPrime ) );
			BOOST_TEST_REQUIRE( lines.size() == bar.size() );
			for ( std::size_t l = 0; l < bar.size(); ++l )
			{
				std::vector<double> const at = meq::bandInterpolationWeights( psiAxis, lines[ l ].psi );
				for ( std::size_t k = 0; k < np; ++k )
				{
					double weight = 0.0;
					for ( std::size_t i = 0; i < np; ++i )
						weight += at[ i ]*psiAxis.derivative[ i*np + k ];
					terms += std::abs( bar[ l ].vPrimePrime*weight )*largest;
				}
			}
			size = std::max( size, terms );
		}
		double const kappa = tangent.band().conditionEstimate();
		double const adjointBound = 3.0*kappa*std::numeric_limits<double>::epsilon()*size;
		BOOST_TEST_MESSAGE( "< bar, E' d > " << left << ", < E'^T bar, d > " << right << ", the sums' size " << size
		                    << ", the band LU's condition estimate " << kappa << ", the bound " << adjointBound );
		BOOST_TEST( std::abs( left - right ) <= adjointBound );
	}
}

/*
 * V'' IS HELD APART FROM THE OTHER SLOTS. It is differentiated along psi twice,
 * by weights that cancel, which multiply the band solves' round-off: the pair's
 * gap is V'' alone, 1e3 times the other slots' together, and one step of
 * iterative refinement in both solves takes it down about 10 to 100 times
 * (MEASUREMENTS.md M-827). C kappa eps size does not carry those weights where
 * size is V'' itself: over random cotangents the gap passes it by up to 1.7
 * times. So the other slots are held to the bound as it stands, and V'' with
 * them at the size of the terms it is the sum of, which is what the solves'
 * round-off is relative to.
 */
BOOST_AUTO_TEST_CASE( theFamilysTangentAndItsTransposeArePaired )
{
	Frozen const setup = frozen();
	checkPairing( setup, false );
	checkPairing( setup, true, true );
}

/// The same with the band solved on its upper half, whose Jacobian is an order
/// better conditioned (kappa 1.1e3 against 8.9e3), so that the bound is one too.
BOOST_AUTO_TEST_CASE( theSymmetricFamilysTangentAndItsTransposeArePaired )
{
	Frozen const setup = frozen( true );
	checkPairing( setup, false );
	checkPairing( setup, true, true );
}
