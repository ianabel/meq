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
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "meq/Run.hpp"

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
	 * Central differences at 2s and s along the direction, and Richardson,
	 * at two steps. The direction is small -- a table moved by 1e-3 moves the
	 * lines by about 4e-7 m -- and the difference's round-off goes as 1/s
	 * (MEASURED: at s = 0.5 and 1, V' 7.0e-8 and 6.4e-9 of its scale), so the
	 * geometry is differenced at s = 64, the lines moving by about 3e-5 m:
	 * the frozen-state map is defined at any state. B IS q_h's, PIECEWISE
	 * SMOOTH ACROSS ELEMENTS (INVERSE-EQUILIBRIUM-PLAN.md, B from q_h). At
	 * s = 64 B_j's difference was 7.5e-2 of its scale, at no rate between 2s
	 * and s (MEASURED), where B_mid's and the geometry's converge: a jump,
	 * the signature of a read point crossing a face (inferred; the elements
	 * were not logged). The tangent is the element's own derivative, so B is
	 * differenced at s = 0.5, where the points move by about 3e-7 m.
	 */
	auto richardson = [ & ]( double step )
	{
		std::vector<std::vector<std::vector<double>>> central;
		for ( double s : { 2.0*step, step } )
		{
			std::vector<std::vector<double>> const plus =
				kindsOf( base->mirrorFamilyOfState( along( state, direction, s ) ) );
			std::vector<std::vector<double>> const minus =
				kindsOf( base->mirrorFamilyOfState( along( state, direction, -s ) ) );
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
			for ( std::size_t m = 0; m < exact[ k ].size(); ++m )
			{
				double const r = ( 4.0*central[ 1 ][ k ][ m ] - central[ 0 ][ k ][ m ] )/3.0;
				scale = std::max( scale, std::abs( exact[ k ][ m ] ) );
				coarse = std::max( coarse, std::abs( central[ 0 ][ k ][ m ] - exact[ k ][ m ] ) );
				fine = std::max( fine, std::abs( central[ 1 ][ k ][ m ] - exact[ k ][ m ] ) );
				extrapolated = std::max( extrapolated, std::abs( r - exact[ k ][ m ] ) );
			}
			BOOST_TEST_MESSAGE( "s = " << step << ", " << kindName[ k ] << ": scale " << scale << "; central at 2s "
			                    << coarse/scale << ", at s " << fine/scale << ", Richardson " << extrapolated/scale );
			BOOST_TEST( scale > 0.0 );
			errors[ k ] = extrapolated/scale;
		}
		return errors;
	};
	std::vector<double> const geometry = richardson( 64.0 );
	std::vector<double> const field = richardson( 0.5 );
	double worst = 0.0;
	for ( std::size_t k = 0; k < exact.size(); ++k )
		worst = std::max( worst, ( k == 2 || k == 8 ) ? field[ k ] : geometry[ k ] );
	BOOST_TEST_MESSAGE( "worst " << worst );
	BOOST_TEST( worst <= 4.0*meq::bandStepToleranceFor( meq::bandAccuracyTarget ) );

	// E'^T at the data level: < bar, E' d > = < E'^T bar, d >.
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
	BOOST_TEST_MESSAGE( "< bar, E' d > " << left << ", < E'^T bar, d > " << right );
	BOOST_TEST( std::abs( left - right ) <= 4096.0*std::numeric_limits<double>::epsilon()*size );
}
