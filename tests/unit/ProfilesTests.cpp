// Unit tests for meq::Profile and the profile implementations in src/meq/Profiles.
//
// A profile is a user-supplied function of the normalised flux, and it is half of
// the Grad-Shafranov right hand side; the other half is geometry. Two properties
// of this file matter more than the rest:
//
//   * A Hermite cubic interpolates a value *and* a slope at each knot, so it
//     reproduces any cubic exactly. That is a sharp, exact test -- not a
//     convergence rate -- and it is the first thing here.
//   * prime() is the analytic derivative of operator(), and meq's Newton solve
//     depends on the two agreeing. The finite-difference tests below check that
//     for the profile; SourceTests.cpp checks it again for the full source term.

#define BOOST_TEST_MODULE ProfilesTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/Profiles.hpp"

#include "SlopeLadder.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

namespace
{

	// f( x ) = 2x^3 - x^2 + 3x - 1, with its exact derivative. A Hermite cubic
	// must reproduce this to round-off; note that it has a root near x = 0.34, so
	// comparisons use an absolute floor rather than a pure relative tolerance.
	double cubic( double x )
	{
		return 2.0*x*x*x - x*x + 3.0*x - 1.0;
	}

	double cubicPrime( double x )
	{
		return 6.0*x*x - 2.0*x + 3.0;
	}

	// Something a cubic cannot be: smooth, non-polynomial, and with a derivative
	// that changes sign several times over [ 0, 1 ].
	double wiggle( double x )
	{
		return std::exp( std::sin( 5.0*x ) ) + 0.3*x*x;
	}

	double wigglePrime( double x )
	{
		return 5.0*std::cos( 5.0*x )*std::exp( std::sin( 5.0*x ) ) + 0.6*x;
	}

	// Absolute comparison with a floor of one, so that a value passing through
	// zero does not make a relative tolerance meaningless.
	void checkClose( double actual, double expected, double tolerance, char const * what, double where )
	{
		double const scale = std::max( 1.0, std::fabs( expected ) );
		BOOST_CHECK_MESSAGE( std::fabs( actual - expected ) <= tolerance*scale,
			what << " at " << where << ": got " << actual << ", expected " << expected
			<< " (difference " << actual - expected << ", allowed " << tolerance*scale << ")" );
	}

	template<typename Function>
	double centralDifference( Function const & f, double x, double h )
	{
		return ( f( x + h ) - f( x - h ) )/( 2.0*h );
	}

	meq::SplineProfile makeCubicSpline( unsigned int intervals )
	{
		return meq::SplineProfile( cubic, cubicPrime, intervals );
	}

}

BOOST_AUTO_TEST_SUITE( constant_profile_tests )

BOOST_AUTO_TEST_CASE( returns_its_value_everywhere_and_a_zero_derivative )
{
	meq::ConstantProfile const profile( 2.5 );

	BOOST_CHECK_EQUAL( profile.value(), 2.5 );

	for ( double psi : { -3.0, -1e-12, 0.0, 0.25, 1.0, 1.0 + 1e-12, 7.5 } )
	{
		BOOST_CHECK_EQUAL( profile( psi ), 2.5 );
		// Exactly zero, not merely small: a Solov'ev-like profile must contribute
		// nothing at all to the Newton Jacobian.
		BOOST_CHECK_EQUAL( profile.prime( psi ), 0.0 );
		BOOST_CHECK_EQUAL( profile.doublePrime( psi ), 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( is_usable_through_the_base_class )
{
	std::shared_ptr<meq::Profile> const profile = std::make_shared<meq::ConstantProfile>( -1.25 );
	meq::Profile const & base = *profile;

	BOOST_CHECK_EQUAL( base( 0.4 ), -1.25 );
	BOOST_CHECK_EQUAL( base.prime( 0.4 ), 0.0 );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( hermite_cubic_tests )

BOOST_AUTO_TEST_CASE( reproduces_a_cubic_exactly_on_one_interval )
{
	double const lower = 0.25, upper = 0.75;
	meq::HermiteCubicSpline const spline( lower, upper, cubic( lower ), cubic( upper ), cubicPrime( lower ), cubicPrime( upper ) );

	for ( int i = 0; i <= 100; ++i )
	{
		double const x = lower + ( upper - lower )*i/100.0;
		checkClose( spline( x ), cubic( x ), 1e-14, "value", x );
		checkClose( spline.prime( x ), cubicPrime( x ), 1e-13, "derivative", x );
	}
}

BOOST_AUTO_TEST_CASE( matches_the_data_at_both_endpoints )
{
	meq::HermiteCubicSpline const spline( -1.0, 2.0, 3.0, -4.0, 0.5, 7.0 );

	checkClose( spline( -1.0 ), 3.0, 1e-15, "value", -1.0 );
	checkClose( spline( 2.0 ), -4.0, 1e-15, "value", 2.0 );
	checkClose( spline.prime( -1.0 ), 0.5, 1e-13, "derivative", -1.0 );
	checkClose( spline.prime( 2.0 ), 7.0, 1e-13, "derivative", 2.0 );

	BOOST_CHECK_EQUAL( spline.interval().first, -1.0 );
	BOOST_CHECK_EQUAL( spline.interval().second, 2.0 );
	BOOST_CHECK_EQUAL( spline.values().first, 3.0 );
	BOOST_CHECK_EQUAL( spline.values().second, -4.0 );
	BOOST_CHECK_EQUAL( spline.derivatives().first, 0.5 );
	BOOST_CHECK_EQUAL( spline.derivatives().second, 7.0 );
}

BOOST_AUTO_TEST_CASE( clamps_to_a_constant_outside_its_interval )
{
	// The documented policy: outside the interval the interpolant is extended by
	// a constant, so the value is the nearer endpoint's and the derivative is
	// zero. The class this replaces returned f( x_l ) -- a *value* -- from
	// prime(), which is both the wrong number and the wrong units.
	meq::HermiteCubicSpline const spline( 0.0, 1.0, 3.0, -4.0, 0.5, 7.0 );

	BOOST_CHECK_EQUAL( spline( -1.0 ), 3.0 );
	BOOST_CHECK_EQUAL( spline( 2.0 ), -4.0 );
	BOOST_CHECK_EQUAL( spline.prime( -1.0 ), 0.0 );
	BOOST_CHECK_EQUAL( spline.prime( 2.0 ), 0.0 );
}

BOOST_AUTO_TEST_CASE( rejects_a_degenerate_interval )
{
	BOOST_CHECK_THROW( meq::HermiteCubicSpline( 1.0, 1.0, 0.0, 0.0, 0.0, 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::HermiteCubicSpline( 1.0, 0.5, 0.0, 0.0, 0.0, 0.0 ), std::invalid_argument );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE( spline_profile_tests )

BOOST_AUTO_TEST_CASE( reproduces_a_cubic_exactly )
{
	// Seven intervals, so most sample points are interior to an interval and some
	// land on knots. A piecewise Hermite cubic through exact cubic data is that
	// cubic, everywhere, to round-off.
	meq::SplineProfile const profile = makeCubicSpline( 7 );

	for ( int i = 0; i <= 500; ++i )
	{
		double const psi = i/500.0;
		checkClose( profile( psi ), cubic( psi ), 1e-14, "value", psi );
		checkClose( profile.prime( psi ), cubicPrime( psi ), 1e-12, "derivative", psi );
	}
}

BOOST_AUTO_TEST_CASE( interpolates_the_data_at_every_knot )
{
	std::vector<meq::Knot> data;
	for ( int i = 0; i <= 11; ++i )
	{
		double const psi = i/11.0;
		data.push_back( meq::Knot{ psi, wiggle( psi ), wigglePrime( psi ) } );
	}

	meq::SplineProfile const profile( data );

	BOOST_REQUIRE_EQUAL( profile.numIntervals(), data.size() - 1 );
	BOOST_CHECK_EQUAL( profile.domain().first, data.front().psi );
	BOOST_CHECK_EQUAL( profile.domain().second, data.back().psi );

	for ( auto const & knot : data )
	{
		// Both endpoints of every interior knot's two intervals; the interpolant
		// has to agree with the data, not merely be close to it.
		checkClose( profile( knot.psi ), knot.value, 1e-14, "value at knot", knot.psi );
		checkClose( profile.prime( knot.psi ), knot.derivative, 1e-12, "derivative at knot", knot.psi );
	}
}

BOOST_AUTO_TEST_CASE( is_continuous_across_interior_knots )
{
	meq::SplineProfile const profile( wiggle, wigglePrime, 11 );
	double const eps = 1e-9;

	for ( std::size_t i = 1; i < profile.knots().size() - 1; ++i )
	{
		double const psi = profile.knots()[ i ].psi;

		// C^0 across the knot...
		checkClose( profile( psi - eps ), profile( psi + eps ), 1e-8, "one-sided values", psi );
		// ...and C^1, which is the point of tabulating the slope as well as the
		// value.
		checkClose( profile.prime( psi - eps ), profile.prime( psi + eps ), 1e-7, "one-sided derivatives", psi );
	}
}

BOOST_AUTO_TEST_CASE( evaluates_on_knots_and_at_both_endpoints )
{
	// The interval lookup this replaces was a hand-rolled bisection that could
	// only be shown correct by an invariant argument about its up-front test of
	// interval zero. These are the cases that argument turned on: psi exactly on
	// an interior knot, and psi exactly at each end of the table.
	meq::SplineProfile const profile = makeCubicSpline( 8 );

	for ( auto const & knot : profile.knots() )
	{
		BOOST_CHECK_NO_THROW( profile( knot.psi ) );
		checkClose( profile( knot.psi ), cubic( knot.psi ), 1e-14, "value on knot", knot.psi );
		checkClose( profile.prime( knot.psi ), cubicPrime( knot.psi ), 1e-12, "derivative on knot", knot.psi );
	}

	checkClose( profile( 0.0 ), cubic( 0.0 ), 1e-14, "value at the lower end", 0.0 );
	checkClose( profile( 1.0 ), cubic( 1.0 ), 1e-14, "value at the upper end", 1.0 );
	checkClose( profile.prime( 0.0 ), cubicPrime( 0.0 ), 1e-12, "derivative at the lower end", 0.0 );
	checkClose( profile.prime( 1.0 ), cubicPrime( 1.0 ), 1e-12, "derivative at the upper end", 1.0 );

	// And a psi just inside each end, which the lookup must not push out of range.
	checkClose( profile( 1e-15 ), cubic( 0.0 ), 1e-13, "value just above the lower end", 1e-15 );
	checkClose( profile( 1.0 - 1e-15 ), cubic( 1.0 ), 1e-13, "value just below the upper end", 1.0 );
}

BOOST_AUTO_TEST_CASE( prime_agrees_with_a_central_difference )
{
	// prime() is the derivative of the *interpolant*, so the comparison is against
	// a difference of the interpolant, not of wiggle. Sample away from the knots:
	// the interpolant is only C^1 there, so a stencil straddling a knot carries an
	// O( h ) term from the jump in the second derivative.
	meq::SplineProfile const profile( wiggle, wigglePrime, 40 );
	double const h = 1e-6;

	for ( int i = 0; i < 40; ++i )
	{
		double const psi = ( i + 0.5 )/40.0;
		double const difference = centralDifference( profile, psi, h );
		checkClose( profile.prime( psi ), difference, 1e-7, "prime against a central difference", psi );
	}

	// Independently of the derivative check: the interpolant should also be a good
	// approximation to the function it was sampled from. Hermite cubic
	// interpolation is O( h^4 ) in the value and O( h^3 ) in the derivative, so
	// halving h twice from the 40 intervals above buys a factor of 256 and 64
	// respectively -- these tolerances are set from that, not from watching the
	// test pass.
	meq::SplineProfile const fine( wiggle, wigglePrime, 160 );

	for ( int i = 0; i < 160; ++i )
	{
		double const psi = ( i + 0.5 )/160.0;
		checkClose( fine( psi ), wiggle( psi ), 1e-7, "spline against the sampled function", psi );
		checkClose( fine.prime( psi ), wigglePrime( psi ), 1e-5, "spline derivative against the exact one", psi );
	}
}

BOOST_AUTO_TEST_CASE( double_prime_reproduces_a_cubic_exactly )
{
	// A Hermite cubic reproduces cubics exactly, so its second derivative must
	// reproduce theirs -- 12x - 2 -- and not merely approximate it. This is the
	// check that doublePrime() is the analytic second derivative of the
	// interpolant rather than a difference of prime().
	meq::SplineProfile const profile = makeCubicSpline( 7 );

	for ( int i = 0; i < 7; ++i )
	{
		double const psi = ( i + 0.5 )/7.0;
		checkClose( profile.doublePrime( psi ), 12.0*psi - 2.0, 1e-12, "second derivative of a cubic", psi );
	}
}

BOOST_AUTO_TEST_CASE( double_prime_agrees_with_a_central_difference_of_prime )
{
	// Sampled away from the knots for the same reason prime() is: the interpolant
	// is C^1 and no more, so a stencil straddling a knot picks up the jump the
	// next test asserts.
	meq::SplineProfile const profile( wiggle, wigglePrime, 40 );
	double const h = 1e-6;

	for ( int i = 0; i < 40; ++i )
	{
		double const psi = ( i + 0.5 )/40.0;
		double const difference = ( profile.prime( psi + h ) - profile.prime( psi - h ) )/( 2.0*h );
		checkClose( profile.doublePrime( psi ), difference, 1e-6, "doublePrime against a difference of prime", psi );
	}
}

BOOST_AUTO_TEST_CASE( the_second_derivative_jumps_at_an_interior_knot )
{
	// ASSERTING THE CAVEAT, not working round it. A piecewise Hermite cubic is
	// C^1, so doublePrime() is piecewise linear and genuinely discontinuous at
	// every interior knot. Anything built on it -- meq::RotatingSource's Jacobian
	// is -- inherits that, and a test that pretended otherwise would be asserting
	// a property the class does not have.
	meq::SplineProfile const profile( wiggle, wigglePrime, 10 );
	double const knot = profile.knots()[ 5 ].psi;
	double const eps = 1e-9;

	double const below = profile.doublePrime( knot - eps );
	double const above = profile.doublePrime( knot + eps );

	BOOST_CHECK_MESSAGE( std::fabs( above - below ) > 1e-3,
		"the second derivative is continuous at the knot " << knot << " (" << below << " against "
		<< above << "), which a piecewise Hermite cubic has no reason to be -- either the "
		"interpolant has changed or doublePrime() is not reading the local interval" );

	// The value and the first derivative are continuous there, which is what C^1
	// means and what separates this jump from a bug.
	checkClose( profile( knot + eps ), profile( knot - eps ), 1e-7, "the value across a knot", knot );
	checkClose( profile.prime( knot + eps ), profile.prime( knot - eps ), 1e-7, "prime across a knot", knot );
}

BOOST_AUTO_TEST_CASE( continues_and_then_flattens_outside_the_table_rather_than_throwing )
{
	// The documented policy, and it matters: a Newton iterate overshoots [ 0, 1 ]
	// routinely, and an exception out of a quadrature loop would abandon a solve
	// that was going to converge. Past an end the end knot's value and slope
	// carry on, tapered flat over w = tableContinuationWidth of the span, so
	// value and slope are continuous at the end and at w (M-360).
	meq::SplineProfile const profile( wiggle, wigglePrime, 10 );
	meq::Knot const first = profile.knots().front();
	meq::Knot const last = profile.knots().back();
	double const w = meq::tableContinuationWidth*( last.psi - first.psi );

	// Inside the taper: f_e + f_e' d ( 1 - |d|/2w ), slope f_e' ( 1 - |d|/w ).
	for ( double const d : { -0.5*w, 0.5*w } )
	{
		meq::Knot const end = d < 0.0 ? first : last;
		double const psi = end.psi + d;
		checkClose( profile( psi ), end.value + end.derivative*d*( 1.0 - 0.5*std::abs( d )/w ), 1e-14,
		            "the taper's value", psi );
		checkClose( profile.prime( psi ), end.derivative*( 1.0 - std::abs( d )/w ), 1e-14,
		            "the taper's slope", psi );
	}

	// Beyond it, flat at f_e +- f_e' w/2.
	for ( double psi : { -5.0, -1.0 } )
	{
		checkClose( profile( psi ), first.value - 0.5*first.derivative*w, 1e-14, "flat below", psi );
		BOOST_CHECK_EQUAL( profile.prime( psi ), 0.0 );
		BOOST_CHECK_EQUAL( profile.doublePrime( psi ), 0.0 );
	}
	for ( double psi : { 2.0, 17.0 } )
	{
		checkClose( profile( psi ), last.value + 0.5*last.derivative*w, 1e-14, "flat above", psi );
		BOOST_CHECK_EQUAL( profile.prime( psi ), 0.0 );
		BOOST_CHECK_EQUAL( profile.doublePrime( psi ), 0.0 );
	}

	// Continuous through each end and through each end of the taper, value
	// and slope.
	for ( double const at : { first.psi, last.psi, first.psi - w, last.psi + w } )
	{
		checkClose( profile( at - 1e-9 ), profile( at + 1e-9 ), 1e-7, "the value across", at );
		checkClose( profile.prime( at - 1e-9 ), profile.prime( at + 1e-9 ), 1e-6, "the slope across", at );
	}

	// At the end knots themselves the tabulated derivative is still returned.
	checkClose( profile.prime( 0.0 ), wigglePrime( 0.0 ), 1e-13, "derivative at psi = 0", 0.0 );
	checkClose( profile.prime( 1.0 ), wigglePrime( 1.0 ), 1e-13, "derivative at psi = 1", 1.0 );
}

BOOST_AUTO_TEST_CASE( write_then_read_round_trips )
{
	meq::SplineProfile const original( wiggle, wigglePrime, 9 );

	std::ostringstream out;
	original.write( out );

	std::istringstream in( out.str() );
	meq::SplineProfile const copy = meq::SplineProfile::fromStream( in );

	BOOST_REQUIRE_EQUAL( copy.knots().size(), original.knots().size() );

	for ( std::size_t i = 0; i < original.knots().size(); ++i )
	{
		// write() emits max_digits10 significant figures, so this is exact.
		BOOST_CHECK_EQUAL( copy.knots()[ i ].psi, original.knots()[ i ].psi );
		BOOST_CHECK_EQUAL( copy.knots()[ i ].value, original.knots()[ i ].value );
		BOOST_CHECK_EQUAL( copy.knots()[ i ].derivative, original.knots()[ i ].derivative );
	}

	for ( int i = 0; i <= 100; ++i )
	{
		double const psi = i/100.0;
		BOOST_CHECK_EQUAL( copy( psi ), original( psi ) );
		BOOST_CHECK_EQUAL( copy.prime( psi ), original.prime( psi ) );
	}

	// operator<< is write().
	std::ostringstream streamed;
	streamed << original;
	BOOST_CHECK_EQUAL( streamed.str(), out.str() );
}

BOOST_AUTO_TEST_CASE( reads_comments_and_stops_at_a_blank_line )
{
	// The blank-line terminator is what lets several profiles share one stream.
	std::istringstream in(
		"# a comment\n"
		"0.0\t1.0\t0.0\n"
		"   # an indented comment\n"
		"0.5\t2.0\t1.0\n"
		"1.0\t0.0\t-1.0\n"
		"\n"
		"0.0 -1.0 0.0\n"
		"1.0 -2.0 0.0\n" );

	meq::SplineProfile const first = meq::SplineProfile::fromStream( in );
	BOOST_REQUIRE_EQUAL( first.knots().size(), 3u );
	BOOST_CHECK_EQUAL( first( 0.5 ), 2.0 );
	BOOST_CHECK_EQUAL( first.prime( 0.5 ), 1.0 );

	meq::SplineProfile const second = meq::SplineProfile::fromStream( in );
	BOOST_REQUIRE_EQUAL( second.knots().size(), 2u );
	BOOST_CHECK_EQUAL( second( 0.0 ), -1.0 );
	BOOST_CHECK_EQUAL( second( 1.0 ), -2.0 );
}

BOOST_AUTO_TEST_CASE( rejects_input_it_cannot_turn_into_a_spline )
{
	// Not two knots.
	{
		std::istringstream in( "0.0 1.0 0.0\n" );
		BOOST_CHECK_THROW( meq::SplineProfile::fromStream( in ), std::runtime_error );
	}

	// Nothing at all.
	{
		std::istringstream in( "" );
		BOOST_CHECK_THROW( meq::SplineProfile::fromStream( in ), std::runtime_error );
	}

	// A line that is not three numbers.
	{
		std::istringstream in( "0.0 1.0 0.0\nthis is not data\n" );
		BOOST_CHECK_THROW( meq::SplineProfile::fromStream( in ), std::runtime_error );
	}

	// Two numbers where three are needed: the derivative is data, not optional.
	{
		std::istringstream in( "0.0 1.0 0.0\n1.0 2.0\n" );
		BOOST_CHECK_THROW( meq::SplineProfile::fromStream( in ), std::runtime_error );
	}

	// Knots out of order, or repeated, would give an interval of zero or negative
	// width.
	{
		std::vector<meq::Knot> const backwards{ { 1.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0 } };
		BOOST_CHECK_THROW( meq::SplineProfile{ backwards }, std::invalid_argument );

		std::vector<meq::Knot> const repeated{ { 0.0, 0.0, 0.0 }, { 0.5, 1.0, 0.0 }, { 0.5, 2.0, 0.0 } };
		BOOST_CHECK_THROW( meq::SplineProfile{ repeated }, std::invalid_argument );
	}

	// One knot, or none, is not a spline.
	{
		std::vector<meq::Knot> const single{ { 0.0, 1.0, 0.0 } };
		BOOST_CHECK_THROW( meq::SplineProfile{ single }, std::invalid_argument );
		BOOST_CHECK_THROW( meq::SplineProfile( std::vector<meq::Knot>{} ), std::invalid_argument );
	}

	// Non-finite data.
	{
		std::vector<meq::Knot> const notFinite{ { 0.0, 1.0, 0.0 }, { 1.0, std::nan( "" ), 0.0 } };
		BOOST_CHECK_THROW( meq::SplineProfile{ notFinite }, std::invalid_argument );
	}

	// And the sampling constructor needs at least one interval.
	BOOST_CHECK_THROW( meq::SplineProfile( cubic, cubicPrime, 0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::SplineProfile( meq::SplineProfile::RealFunction(), cubicPrime, 4 ), std::invalid_argument );

	// intervalAt is bounds checked.
	meq::SplineProfile const profile = makeCubicSpline( 3 );
	BOOST_CHECK_THROW( profile.intervalAt( profile.numIntervals() ), std::out_of_range );
	BOOST_CHECK_NO_THROW( profile.intervalAt( profile.numIntervals() - 1 ) );
}

BOOST_AUTO_TEST_CASE( from_file_reads_a_table_and_fails_loudly_when_it_cannot )
{
	// The constructor this replaces had a body of `return;`: it silently produced
	// an empty spline table, and every configured profile then indexed out of
	// bounds on its first evaluation.
	BOOST_CHECK_THROW( meq::SplineProfile::fromFile( "/no/such/directory/no-such-profile.dat" ), std::runtime_error );

	std::filesystem::path const path = std::filesystem::temp_directory_path() / "meq-profile-round-trip.dat";
	meq::SplineProfile const original( wiggle, wigglePrime, 6 );

	{
		std::ofstream file( path );
		BOOST_REQUIRE( file.good() );
		original.write( file );
	}

	meq::SplineProfile const fromFile = meq::SplineProfile::fromFile( path.string() );
	BOOST_CHECK_EQUAL( fromFile.knots().size(), original.knots().size() );
	for ( int i = 0; i <= 50; ++i )
	{
		double const psi = i/50.0;
		BOOST_CHECK_EQUAL( fromFile( psi ), original( psi ) );
		BOOST_CHECK_EQUAL( fromFile.prime( psi ), original.prime( psi ) );
	}

	// A file that exists but holds nothing usable must throw, not produce an
	// empty profile.
	{
		std::ofstream file( path );
		file << "# only a comment\n";
	}
	BOOST_CHECK_THROW( meq::SplineProfile::fromFile( path.string() ), std::runtime_error );

	std::filesystem::remove( path );
}

BOOST_AUTO_TEST_CASE( copies_and_moves_are_value_semantics )
{
	// The special members are compiler generated -- the hand-written "move"
	// constructor this replaces copied its argument, which a nothrow move
	// constructor cannot do for a vector member.
	static_assert( std::is_copy_constructible_v<meq::SplineProfile>, "a profile should be copyable" );
	static_assert( std::is_nothrow_move_constructible_v<meq::SplineProfile>, "the move constructor should not be a copy" );

	meq::SplineProfile original = makeCubicSpline( 5 );
	meq::SplineProfile const copy = original;
	meq::SplineProfile const moved = std::move( original );

	for ( int i = 0; i <= 50; ++i )
	{
		double const psi = i/50.0;
		checkClose( copy( psi ), cubic( psi ), 1e-14, "copied profile", psi );
		checkClose( moved( psi ), cubic( psi ), 1e-14, "moved profile", psi );
		checkClose( moved.prime( psi ), cubicPrime( psi ), 1e-12, "moved profile derivative", psi );
	}
}

BOOST_AUTO_TEST_CASE( is_usable_through_the_base_class )
{
	std::vector<std::shared_ptr<meq::Profile>> profiles;
	profiles.push_back( std::make_shared<meq::ConstantProfile>( 4.0 ) );
	profiles.push_back( std::make_shared<meq::SplineProfile>( makeCubicSpline( 4 ) ) );

	BOOST_CHECK_EQUAL( ( *profiles[ 0 ] )( 0.3 ), 4.0 );
	checkClose( ( *profiles[ 1 ] )( 0.3 ), cubic( 0.3 ), 1e-14, "spline through Profile&", 0.3 );
	checkClose( profiles[ 1 ]->prime( 0.3 ), cubicPrime( 0.3 ), 1e-12, "spline derivative through Profile&", 0.3 );
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_CASE( theResamplingErrorIsBoundedAndMeasured )
{
	// meq::SplineProfile::resampledUniform() BUYS AN O(1) INTERVAL LOOKUP AND
	// PAYS AN INTERPOLATION ERROR, and this case exists so that the trade is a
	// number rather than a paragraph.
	//
	// The resampled profile matches the original's VALUE and DERIVATIVE at
	// every new knot, so it is exact there whatever the spacing. What it cannot
	// reproduce is an interval that STRADDLES an original knot: one cubic then
	// stands in for two, across a point where the third derivative jumps.
	//
	// So the error is concentrated near the original knots and falls quickly
	// with refinement, which is the property worth asserting -- an error that
	// did NOT fall would mean the resampling was reproducing something other
	// than this function.
	// THE ABSCISSAE ARE DELIBERATELY NOT MULTIPLES OF ANY ROUND SPACING. A
	// first version of this case used knots at 0.6, 0.8 and 0.95, every one of
	// which lands exactly on a 40-interval uniform grid -- so no new interval
	// straddled an old knot, the error came out at 1.8e-15 for every
	// refinement, and the case measured round-off while appearing to measure
	// interpolation. The knots below divide into nothing.
	std::vector<meq::Knot> graded = {
		{ 0.00, 1.0, 0.0 },
		{ 0.37, 1.0, 0.0 },
		{ 0.61, 3.0, 4.0 },
		{ 0.83, 5.0, 0.0 },
		{ 1.00, 5.0, 0.0 } };
	meq::SplineProfile original( graded );
	BOOST_TEST( !original.uniformKnots() );

	auto worstError = []( meq::SplineProfile const & a,
	                      meq::SplineProfile const & b )
	{
		double worst = 0.0;
		int const samples = 4001;
		for ( int i = 0; i < samples; ++i )
		{
			double const x = i/static_cast<double>( samples - 1 );
			worst = std::max( worst, std::abs( a( x ) - b( x ) ) );
		}
		return worst;
	};

	// 50, 150 AND 450 RATHER THAN 40, 400, 4000, AND THE REASON IS THE FINDING
	// THIS CASE EXISTS FOR. What decides the error is not how FINE the new grid
	// is, it is whether the original knots LAND on it: a new interval lying
	// inside an old one reproduces that cubic exactly, so a grid that happens
	// to align has no straddled intervals and no error at all. With knots at
	// two decimal places, every multiple of 100 intervals over [ 0, 1 ] aligns
	// exactly -- which is why an earlier version of this case read 2.1e-3 at 40
	// intervals and 2.7e-15 at 400, a hundredfold REFINEMENT that looked like
	// twelve orders of convergence and was alignment.
	//
	// None of 50, 150, 450 is a multiple of 100, so all three straddle and the
	// sequence measures the interpolation error it claims to.
	meq::SplineProfile coarse = original.resampledUniform( 50 );
	meq::SplineProfile fine   = original.resampledUniform( 150 );
	meq::SplineProfile finer  = original.resampledUniform( 450 );

	BOOST_TEST( coarse.uniformKnots() );
	BOOST_TEST( fine.uniformKnots() );

	double const coarseError = worstError( original, coarse );
	double const fineError   = worstError( original, fine );
	double const finerError  = worstError( original, finer );

	BOOST_TEST_MESSAGE( "resampling error: 50 intervals " << coarseError
	                    << ", 150 " << fineError << ", 450 " << finerError );

	// It falls, and it keeps falling -- the property that says the limit is
	// this function and not a nearby one.
	BOOST_TEST( fineError < coarseError );
	BOOST_TEST( finerError < fineError );

	// AND IT IS A RATE RATHER THAN A TOLERANCE, per this project's testing
	// stance. Measured at 2.02 and 2.07 over the two triplings -- second order,
	// which is what a cubic straddling a jump in the THIRD derivative gets: the
	// interpolant has no way to represent the kink, so the error on that one
	// interval is set by how much of it the kink occupies.
	//
	// A first version asserted "at least an order per tripling" and read 9.2
	// where it wanted 10. The rate is the honest statement of the same thing
	// and does not need re-tuning when the fixture moves.
	double const firstRate = std::log( coarseError/fineError )/std::log( 3.0 );
	double const secondRate = std::log( fineError/finerError )/std::log( 3.0 );
	BOOST_TEST_MESSAGE( "resampling convergence rate: " << firstRate
	                    << " then " << secondRate );
	BOOST_TEST( firstRate > 1.8 );
	BOOST_TEST( secondRate > 1.8 );

	// AND THE ERROR IS A STRADDLING EFFECT RATHER THAN A GLOBAL ONE, which is
	// what makes resampling far better here than interpolation theory alone
	// would say. A cubic is determined by its value and derivative at two
	// points, so a new interval lying INSIDE an old one reproduces that old
	// cubic exactly -- not approximately. Only the intervals containing an
	// original knot carry any error at all, and there are at most as many of
	// those as the original has interior knots.
	//
	// Measured on the sample sweep: the error is confined to neighbourhoods of
	// 0.37, 0.61 and 0.83, and is round-off everywhere else.
	int awayFromKnots = 0;
	double worstAway = 0.0;
	double const reach = 1.5/150.0;      // one new interval either side
	for ( int i = 0; i < 4001; ++i )
	{
		double const x = i/4000.0;
		bool nearKnot = false;
		for ( double const k : { 0.37, 0.61, 0.83 } )
			if ( std::abs( x - k ) < reach )
				nearKnot = true;
		if ( nearKnot )
			continue;
		worstAway = std::max( worstAway, std::abs( fine( x ) - original( x ) ) );
		++awayFromKnots;
	}
	BOOST_TEST( awayFromKnots > 3000 );
	BOOST_TEST( worstAway < 1.0e-12 );
	BOOST_TEST_MESSAGE( "away from the original knots the resampling error is "
	                    << worstAway << " over " << awayFromKnots << " samples" );
}

BOOST_AUTO_TEST_CASE( resamplingAUniformProfileIsAlreadyExactAtItsOwnSpacing )
{
	// A profile already uniform, resampled onto the SAME knots, must come back
	// unchanged -- otherwise resampledUniform() is doing something to every
	// uniform profile it is handed.
	std::vector<meq::Knot> uniform = {
		{ 0.00, 1.0, 0.0 },
		{ 0.25, 1.0, 0.0 },
		{ 0.50, 3.0, 4.0 },
		{ 0.75, 5.0, 0.0 },
		{ 1.00, 5.0, 0.0 } };
	meq::SplineProfile original( uniform );
	BOOST_TEST( original.uniformKnots() );

	meq::SplineProfile same = original.resampledUniform( 4 );
	for ( int i = 0; i <= 400; ++i )
	{
		double const x = i/400.0;
		BOOST_TEST( same( x ) == original( x ),
		            "a uniform profile moved under resampling at x = " << x );
	}
}

// ---------------------------------------------------------------------------
// meq::CardinalSpline: the not-a-knot cubic through knot values, as a linear
// map of them -- the bordered midplane gauge's interpolant, whose columns are
// the chain rule through its cardinal basis.
// ---------------------------------------------------------------------------

/*
 * ONE INTERVAL SEARCH FOR ALL THREE LEVELS, AND THE SAME DOUBLES AS BEFORE.
 * Profile::valueAndDerivatives() must be operator(), prime() and
 * doublePrime() to the bit on every profile that overrides it, and a
 * SplineProfile's interval -- found from one multiply on equally spaced
 * knots -- must be std::upper_bound's, so that every value is the
 * HermiteCubicSpline's that intervalAt() builds: at the knots, at their
 * neighbouring doubles, at the ends, past them and between.
 */
namespace
{
	std::vector< double > probePoints( std::vector< meq::Knot > const &knots )
	{
		std::vector< double > out;
		double const lower = knots.front().psi, upper = knots.back().psi, span = upper - lower;
		for ( meq::Knot const &k : knots )
		{
			out.push_back( k.psi );
			out.push_back( std::nextafter( k.psi, -1.0e300 ) );
			out.push_back( std::nextafter( k.psi, 1.0e300 ) );
		}
		for ( int i = -400; i <= 1400; ++i )
			out.push_back( lower + span*i/1000.0 );
		for ( int i = 0; i < 997; ++i )
			out.push_back( lower + span*( 0.5 + i )/997.0 );
		out.push_back( lower - 5.0*span );
		out.push_back( upper + 5.0*span );
		return out;
	}

	void checkFused( meq::Profile const &profile, std::vector< double > const &points )
	{
		std::size_t mismatches = 0;
		for ( double psi : points )
		{
			double v = 0.0, s = 0.0, c = 0.0;
			profile.valueAndDerivatives( psi, v, s, c );
			if ( !( v == profile( psi ) && s == profile.prime( psi ) && c == profile.doublePrime( psi ) ) )
				++mismatches;
		}
		BOOST_TEST( mismatches == 0u );
	}

	// The interval by a linear scan, upper_bound's answer clamped as
	// findInterval() documents it.
	std::size_t scanInterval( std::vector< meq::Knot > const &knots, double psi )
	{
		std::size_t i = 0;
		while ( i + 1 < knots.size() && knots[ i + 1 ].psi <= psi )
			++i;
		return std::min( i, knots.size() - 2 );
	}

	void checkAgainstCubics( meq::SplineProfile const &profile )
	{
		std::vector< meq::Knot > const &knots = profile.knots();
		std::size_t mismatches = 0, checked = 0;
		for ( double psi : probePoints( knots ) )
		{
			if ( psi < knots.front().psi || psi > knots.back().psi )
				continue;
			meq::HermiteCubicSpline const cubic = profile.intervalAt( scanInterval( knots, psi ) );
			bool const valueFromCubic = psi > knots.front().psi && psi < knots.back().psi;
			++checked;
			if ( ( valueFromCubic && !( profile( psi ) == cubic( psi ) ) ) || !( profile.prime( psi ) == cubic.prime( psi ) )
			     || !( profile.doublePrime( psi ) == cubic.doublePrime( psi ) ) )
				++mismatches;
		}
		BOOST_TEST( checked > 1000u );
		BOOST_TEST( mismatches == 0u );
	}
}

BOOST_AUTO_TEST_CASE( theThreeLevelsComeFromOneSearchAndAreTheCubicsToTheBit )
{
	// Equally spaced, at a spacing a third that rounds: the multiply's guess
	// lands beside a knot and is corrected.
	auto f = []( double x ) { return std::exp( -3.0*x )*std::sin( 7.0*x ) + x*x*x; };
	auto fp = []( double x ) { return std::exp( -3.0*x )*( 7.0*std::cos( 7.0*x ) - 3.0*std::sin( 7.0*x ) ) + 3.0*x*x; };
	meq::SplineProfile const uniform( f, fp, 33 );
	BOOST_TEST( uniform.uniformKnots() );
	checkAgainstCubics( uniform );
	checkFused( uniform, probePoints( uniform.knots() ) );

	// Off [ 0, 1 ], and resampled: the same answer from a shifted range.
	std::vector< meq::Knot > shifted;
	for ( int i = 0; i <= 50; ++i )
	{
		double const x = -0.37 + 1.91*i/50.0;
		shifted.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	}
	meq::SplineProfile const offset( shifted );
	checkAgainstCubics( offset );
	checkFused( offset, probePoints( offset.knots() ) );

	// Unequally spaced, the narrowest interval 1/13 of the mean: past the
	// lattice's reach, the binary search.
	std::vector< meq::Knot > ragged;
	for ( int i = 0; i <= 40; ++i )
	{
		double const x = std::pow( i/40.0, 1.7 );
		ragged.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	}
	meq::SplineProfile const unequal( ragged );
	BOOST_TEST( !unequal.uniformKnots() );
	checkAgainstCubics( unequal );
	checkFused( unequal, probePoints( unequal.knots() ) );

	// The shipped fixed-boundary tables' shape: a first interval a quarter of
	// the rest, which are equal (examples/fixed-*-pprime.dat), at a spacing
	// that rounds, so buckets and knots interleave.
	std::vector< meq::Knot > shipped;
	shipped.push_back( meq::Knot{ 0.0, f( 0.0 ), fp( 0.0 ) } );
	for ( int i = 0; i <= 242; ++i )
	{
		double const x = 1.0 - ( 242 - i )*( 1.0 - 0.00103199 )/242.0;
		shipped.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	}
	meq::SplineProfile const shippedShape( shipped );
	BOOST_TEST( !shippedShape.uniformKnots() );
	checkAgainstCubics( shippedShape );
	checkFused( shippedShape, probePoints( shippedShape.knots() ) );

	// Clustered towards one end, off [ 0, 1 ], the narrowest interval 1/5.5
	// of the mean: the bucket's guess, corrected.
	std::vector< meq::Knot > clustered;
	for ( int i = 0; i <= 30; ++i )
	{
		double const x = -0.2 + 1.3*std::pow( i/30.0, 1.5 );
		clustered.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	}
	meq::SplineProfile const clusteredProfile( clustered );
	checkAgainstCubics( clusteredProfile );
	checkFused( clusteredProfile, probePoints( clusteredProfile.knots() ) );

	// Far too uneven for the lattice: the binary search.
	std::vector< meq::Knot > steep;
	for ( int i = 0; i <= 20; ++i )
	{
		double const x = std::pow( i/20.0, 6.0 );
		steep.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	}
	meq::SplineProfile const steepProfile( steep );
	checkAgainstCubics( steepProfile );
	checkFused( steepProfile, probePoints( steepProfile.knots() ) );

	// Two knots, one interval.
	meq::SplineProfile const single( std::vector< meq::Knot >{ { 0.0, 1.0, -2.0 }, { 1.0, 0.5, 3.0 } } );
	checkAgainstCubics( single );
	checkFused( single, probePoints( single.knots() ) );

	// The overrides that forward or carry on past an end.
	meq::ScaledProfile const scaled( std::make_shared< meq::SplineProfile const >( uniform ), -1.7e19 );
	checkFused( scaled, probePoints( uniform.knots() ) );
	meq::EndPieceSplineProfile const endPiece( uniform.knots(), 1.25 );
	checkFused( endPiece, probePoints( uniform.knots() ) );
	meq::EndPieceSplineProfile const endless( ragged );
	checkFused( endless, probePoints( ragged ) );
	auto basis = std::make_shared< meq::CardinalSpline const >( 0.0, 1.0, 9 );
	std::vector< double > values;
	for ( std::size_t k = 0; k < 9; ++k )
		values.push_back( f( basis->knot( k ) ) );
	meq::CardinalSplineProfile const cardinal( basis, values );
	checkFused( cardinal, probePoints( uniform.knots() ) );
	// And the default, through a profile that does not override it.
	meq::ConstantProfile const constant( 2.5 );
	checkFused( constant, probePoints( uniform.knots() ) );
}

BOOST_AUTO_TEST_SUITE( cardinal_spline )

/*
 * EXACT PROPERTIES FIRST. phi_k is one at knot k and zero at every other; the
 * basis sums to one with derivatives summing to zero, since a constant is
 * reproduced; and NOT-A-KNOT REPRODUCES ANY CUBIC, so a cubic's knot values
 * give back the cubic and its two derivatives everywhere -- the sharp test, as
 * the Hermite cubic's is above. A natural spline fails the last: its end
 * curvature is zero.
 */
BOOST_AUTO_TEST_CASE( theBasisIsCardinalAndReproducesACubic )
{
	for ( std::size_t knots : { std::size_t( 4 ), std::size_t( 7 ), std::size_t( 33 ) } )
	{
		meq::CardinalSpline const spline( -0.5, 1.5, knots );
		std::vector<double> value( knots ), slope( knots ), curvature( knots );
		for ( std::size_t j = 0; j < knots; ++j )
		{
			spline.basis( spline.knot( j ), value.data(), nullptr, nullptr );
			for ( std::size_t k = 0; k < knots; ++k )
				BOOST_TEST( std::fabs( value[ k ] - ( j == k ? 1.0 : 0.0 ) ) < 1.0e-13 );
		}
		for ( double x : { -0.5, -0.31, 0.2, 0.77, 1.5 } )
		{
			spline.basis( x, value.data(), slope.data(), curvature.data() );
			double sum = 0.0, slopeSum = 0.0, curvatureSum = 0.0;
			for ( std::size_t k = 0; k < knots; ++k )
			{
				sum += value[ k ];
				slopeSum += slope[ k ];
				curvatureSum += curvature[ k ];
			}
			BOOST_TEST( sum == 1.0, boost::test_tools::tolerance( 1.0e-13 ) );
			BOOST_TEST( std::fabs( slopeSum ) < 1.0e-10*knots*knots );
			BOOST_TEST( std::fabs( curvatureSum ) < 1.0e-8*knots*knots*knots );
		}

		std::vector<double> values( knots );
		for ( std::size_t k = 0; k < knots; ++k )
			values[ k ] = cubic( spline.knot( k ) );
		std::shared_ptr<meq::CardinalSpline const> const shared =
			std::make_shared<meq::CardinalSpline const>( spline );
		meq::CardinalSplineProfile const profile( shared, values );
		for ( double x = -0.5; x <= 1.5; x += 0.0173 )
		{
			BOOST_TEST( std::fabs( profile( x ) - cubic( x ) ) < 1.0e-11 );
			BOOST_TEST( std::fabs( profile.prime( x ) - cubicPrime( x ) ) < 1.0e-10 );
			BOOST_TEST( std::fabs( profile.doublePrime( x ) - ( 12.0*x - 2.0 ) ) < 1.0e-8 );
			// And the basis route agrees with the profile's.
			spline.basis( x, value.data(), slope.data(), nullptr );
			double v = 0.0, s = 0.0;
			for ( std::size_t k = 0; k < knots; ++k )
			{
				v += values[ k ]*value[ k ];
				s += values[ k ]*slope[ k ];
			}
			BOOST_TEST( std::fabs( v - profile( x ) ) < 1.0e-12 );
			BOOST_TEST( std::fabs( s - profile.prime( x ) ) < 1.0e-11 );
		}
	}
}

/*
 * C^2 AT EVERY KNOT, which is what the Hermite table is not, and h^4 on a
 * smooth function at the ends as in the interior, which is what not-a-knot is
 * for.
 */
BOOST_AUTO_TEST_CASE( theSplineIsTwiceContinuousAndFourthOrder )
{
	auto f = []( double x ) { return std::sin( 3.0*x ) + 0.3*x*x; };
	std::vector<double> errors;
	for ( std::size_t knots : { std::size_t( 9 ), std::size_t( 17 ), std::size_t( 33 ), std::size_t( 65 ) } )
	{
		auto const spline = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, knots );
		std::vector<double> values( knots );
		for ( std::size_t k = 0; k < knots; ++k )
			values[ k ] = f( spline->knot( k ) );
		meq::CardinalSplineProfile const profile( spline, values );
		double const h = 1.0/( knots - 1.0 );
		for ( std::size_t k = 1; k + 1 < knots; ++k )
		{
			double const x = spline->knot( k );
			double const left = profile.doublePrime( x - 1.0e-9*h );
			double const right = profile.doublePrime( x + 1.0e-9*h );
			BOOST_TEST( std::fabs( left - right ) < 1.0e-6,
				"the curvature jumps by " << left - right << " at knot " << k << " of " << knots );
		}
		double worst = 0.0;
		for ( double x = 0.0; x <= 1.0; x += 1.0/2048.0 )
			worst = std::max( worst, std::fabs( profile( x ) - f( x ) ) );
		errors.push_back( worst );
	}
	for ( std::size_t i = 1; i < errors.size(); ++i )
	{
		double const rate = std::log2( errors[ i - 1 ]/errors[ i ] );
		BOOST_TEST( rate > 3.7, "the not-a-knot spline converges at " << rate << ", not h^4" );
	}
}

BOOST_AUTO_TEST_CASE( theSplineClampsOutsideAndRefusesWhatItCannotBuild )
{
	auto const spline = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, std::size_t( 9 ) );
	std::vector<double> values( 9 );
	for ( std::size_t k = 0; k < values.size(); ++k )
		values[ k ] = cubic( spline->knot( k ) );
	meq::CardinalSplineProfile const profile( spline, values );
	BOOST_TEST( profile( -0.3 ) == profile( 0.0 ) );
	BOOST_TEST( profile( 1.7 ) == profile( 1.0 ) );
	BOOST_TEST( profile.prime( -0.3 ) == 0.0 );
	BOOST_TEST( profile.doublePrime( 1.7 ) == 0.0 );

	BOOST_CHECK_THROW( meq::CardinalSpline( 0.0, 1.0, 3 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::CardinalSpline( 1.0, 0.0, 8 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::CardinalSpline( 0.0, std::numeric_limits<double>::infinity(), 8 ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::CardinalSplineProfile( nullptr, values ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::CardinalSplineProfile( spline, std::vector<double>( 8, 1.0 ) ),
	                   std::invalid_argument );
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * A TABLE IN ANOTHER ABSCISSA IS THE SAME FUNCTION OF Psi (PYTHON-PLAN.md, PY-2).
 *
 * Both maps are checked against closed forms a Hermite cubic reproduces
 * exactly, so the comparisons are round-off and not tabulation.
 */

// psi_n = 1 - Psi is affine, so a cubic in psi_n is a cubic in Psi and the
// re-knotted table reproduces it, with each derivative carrying the chain
// rule's sign -- and it is still a SplineProfile, which the device path reads.
BOOST_AUTO_TEST_CASE( aTableInPsiNIsTheSameCubicInPsi )
{
	auto const f = []( double x ) { return 2.0*x*x*x - x*x + 3.0*x - 1.0; };
	auto const fp = []( double x ) { return 6.0*x*x - 2.0*x + 3.0; };
	auto const fpp = []( double x ) { return 12.0*x - 2.0; };

	meq::ProfileTable table;
	table.abscissa = meq::ProfileAbscissa::PsiN;
	for ( double const x : { 0.0, 0.3, 0.55, 1.0 } )
		table.knots.push_back( meq::Knot{ x, f( x ), fp( x ) } );

	std::shared_ptr<meq::Profile const> const profile = meq::profileFromTable( table );
	BOOST_TEST( dynamic_cast<meq::SplineProfile const *>( profile.get() ) != nullptr );

	for ( double const psi : { 0.02, 0.2, 0.45, 0.6, 0.9, 0.99 } )
	{
		double const x = 1.0 - psi;
		BOOST_TEST( ( *profile )( psi ) == f( x ), boost::test_tools::tolerance( 1.0e-13 ) );
		BOOST_TEST( profile->prime( psi ) == -fp( x ), boost::test_tools::tolerance( 1.0e-13 ) );
		BOOST_TEST( profile->doublePrime( psi ) == fpp( x ),
		            boost::test_tools::tolerance( 1.0e-12 ) );
	}
}

// sqrt( psi_n ) is not affine, so a table in it is re-knotted at its own knots
// mapped to Psi = 1 - x^2: exact there, value and slope, and between them to
// the tabulation. f( x ) = cos x is even, as a profile smooth in the flux is,
// so g( Psi ) = cos( sqrt( 1 - Psi ) ) is analytic in Psi and the cubic in Psi
// closes on it at fourth order; its slope is sin( sqrt s )/( 2 sqrt s ), 1/2 at
// the axis, where the knot's slope is the limit -f''( 0 )/2 read off the table.
BOOST_AUTO_TEST_CASE( aTableInSqrtPsiNIsReKnottedInPsi )
{
	auto const g = []( double psi ) { return std::cos( std::sqrt( 1.0 - psi ) ); };
	auto const gp = []( double psi )
	{
		double const r = std::sqrt( 1.0 - psi );
		return r > 0.0 ? std::sin( r )/( 2.0*r ) : 0.5;
	};
	auto const build = []( int intervals )
	{
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::SqrtPsiN;
		for ( int i = 0; i <= intervals; ++i )
		{
			double const x = static_cast<double>( i )/intervals;
			table.knots.push_back( meq::Knot{ x, std::cos( x ), -std::sin( x ) } );
		}
		return meq::profileFromTable( table );
	};

	std::shared_ptr<meq::Profile const> const coarse = build( 8 );
	BOOST_TEST( dynamic_cast<meq::SplineProfile const *>( coarse.get() ) != nullptr );

	// AT THE KNOTS, exact: the value carried over, the slope mapped.
	for ( int i = 1; i <= 8; ++i )
	{
		double const x = i/8.0;
		double const psi = 1.0 - x*x;
		BOOST_TEST( ( *coarse )( psi ) == std::cos( x ), boost::test_tools::tolerance( 1.0e-14 ) );
		BOOST_TEST( coarse->prime( psi ) == gp( psi ), boost::test_tools::tolerance( 1.0e-13 ) );
	}
	// At the axis, the limit -f''( 0 )/2, read off the first interval as an
	// even function: exact through x^4, so cos x's x^6 term is all that is
	// left on an interval of 1/8 -- about 3e-7 of the slope.
	BOOST_TEST( ( *coarse )( 1.0 ) == 1.0 );
	BOOST_TEST( coarse->prime( 1.0 ) == 0.5, boost::test_tools::tolerance( 1.0e-6 ) );

	// PAST THE AXIS, which rho cannot name: continued linearly with the axis
	// value and slope to sqrtPsiNBeyondAxis, and beyond that table end as
	// every table is -- tapered flat over a tenth of its span.
	double const axisSlope = coarse->prime( 1.0 );
	BOOST_TEST( ( *coarse )( 1.2 ) == 1.0 + 0.2*axisSlope, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( coarse->prime( 1.2 ) == axisSlope, boost::test_tools::tolerance( 1.0e-14 ) );
	double const reach = meq::sqrtPsiNBeyondAxis - 1.0;
	double const width = meq::tableContinuationWidth*meq::sqrtPsiNBeyondAxis;
	BOOST_TEST( ( *coarse )( 3.0 ) == 1.0 + ( reach + 0.5*width )*axisSlope,
	            boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( coarse->prime( 3.0 ) == 0.0 );

	// BETWEEN THEM, fourth order: the worst error at 64 points between the
	// knots falls about 16x from 8 to 16 intervals.
	auto const worst = [ & ]( std::shared_ptr<meq::Profile const> const &profile )
	{
		double error = 0.0;
		for ( int j = 0; j < 64; ++j )
		{
			double const psi = ( j + 0.5 )/64.0;
			error = std::max( error, std::fabs( ( *profile )( psi ) - g( psi ) ) );
		}
		return error;
	};
	double const e8 = worst( coarse );
	double const e16 = worst( build( 16 ) );
	BOOST_TEST( e8 < 1.0e-5 );
	BOOST_TEST( e8/e16 > 12.0, "the re-knotted table converges at " << std::log2( e8/e16 )
	            << " a halving rather than the cubic's 4" );
}

// A slope at sqrt( psi_n ) = 0 is a derivative in the flux unbounded at the
// axis, and is refused; one that is round-off against the table's steepest is
// zero, and is taken. A table that starts away from the axis is not asked.
BOOST_AUTO_TEST_CASE( aSqrtPsiNTableWithASlopeAtTheAxisIsRefused )
{
	auto const tableWith = []( double slopeAtAxis, double first )
	{
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::SqrtPsiN;
		table.knots = { { first, 1.0, slopeAtAxis }, { 1.0, 0.0, -2.0 } };
		return table;
	};
	BOOST_CHECK_THROW( meq::profileFromTable( tableWith( 0.5, 0.0 ) ), std::invalid_argument );
	BOOST_CHECK_NO_THROW( meq::profileFromTable( tableWith( 1.0e-12, 0.0 ) ) );
	BOOST_CHECK_NO_THROW( meq::profileFromTable( tableWith( 0.5, 0.1 ) ) );
	BOOST_CHECK_THROW( meq::profileFromTable( tableWith( 0.0, -0.1 ) ), std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( theAbscissaeAreNamedAndNothingElseIs )
{
	for ( meq::ProfileAbscissa const abscissa : { meq::ProfileAbscissa::Psi,
	                                              meq::ProfileAbscissa::PsiN,
	                                              meq::ProfileAbscissa::SqrtPsiN,
	                                              meq::ProfileAbscissa::PoloidalFlux,
	                                              meq::ProfileAbscissa::RMidplane } )
		BOOST_TEST( ( meq::profileAbscissaNamed( meq::profileAbscissaName( abscissa ) )
		              == abscissa ) );
	BOOST_TEST( ( meq::profileAbscissaNamed( "psi" ) == meq::ProfileAbscissa::PoloidalFlux ) );
	BOOST_TEST( ( meq::profileAbscissaNamed( "R_midplane" ) == meq::ProfileAbscissa::RMidplane ) );
	BOOST_CHECK_THROW( meq::profileAbscissaNamed( "rho" ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::profileAbscissaNamed( "PSI" ), std::invalid_argument );
}

// A table in psi read through a source's labels: g( Psi ) = span^k f( psi ) at
// psi = psi_bnd + span Psi, each derivative another factor of the span, and
// the labels read when evaluated, not when made.
BOOST_AUTO_TEST_CASE( aTableInPsiReadsItsLabels )
{
	auto const f = []( double x ) { return 2.0*x*x*x - x*x + 3.0*x - 1.0; };
	auto const fp = []( double x ) { return 6.0*x*x - 2.0*x + 3.0; };
	auto const fpp = []( double x ) { return 12.0*x - 2.0; };
	std::vector<meq::Knot> knots;
	for ( double const x : { -0.2, 0.1, 0.4, 0.7 } )
		knots.push_back( meq::Knot{ x, f( x ), fp( x ) } );
	auto const table = std::make_shared<meq::SplineProfile const>( knots );
	auto labels = std::make_shared<meq::FluxLabels>();

	for ( int const k : { 0, 1 } )
	{
		meq::FluxTableProfile const g( table, labels, k );
		for ( auto const &at : { std::pair<double, double>{ 0.6, 0.1 },
		                         std::pair<double, double>{ -0.1, 0.5 } } )
		{
			labels->axis = at.first;
			labels->boundary = at.second;
			double const span = at.first - at.second;
			double const scale = k == 1 ? span : 1.0;
			for ( double const psiN : { 0.1, 0.5, 0.9 } )
			{
				double const x = at.second + span*psiN;
				BOOST_TEST( g( psiN ) == scale*f( x ), boost::test_tools::tolerance( 1.0e-13 ) );
				BOOST_TEST( g.prime( psiN ) == scale*span*fp( x ),
				            boost::test_tools::tolerance( 1.0e-13 ) );
				BOOST_TEST( g.doublePrime( psiN ) == scale*span*span*fpp( x ),
				            boost::test_tools::tolerance( 1.0e-12 ) );
			}
		}
	}
	BOOST_CHECK_THROW( meq::FluxTableProfile( table, labels, 2 ), std::invalid_argument );
}

// A profile of a profile: outer( inner( x ) ) and its first two derivatives by
// the chain rule, against the closed form of sin( x^2 + x ). Both splines are
// fine enough that the comparison is of the composition, not the tables.
BOOST_AUTO_TEST_CASE( aCompositeProfileIsTheChainRule )
{
	auto const table = []( auto f, auto fp, double from, double to, int n )
	{
		std::vector<meq::Knot> knots;
		for ( int i = 0; i <= n; ++i )
		{
			double const x = from + ( to - from )*i/n;
			knots.push_back( meq::Knot{ x, f( x ), fp( x ) } );
		}
		return std::make_shared<meq::SplineProfile const>( knots );
	};
	auto const outer = table( []( double u ) { return std::sin( u ); },
	                          []( double u ) { return std::cos( u ); }, -0.5, 2.5, 400 );
	auto const inner = table( []( double x ) { return x*x + x; },
	                          []( double x ) { return 2.0*x + 1.0; }, 0.0, 1.0, 4 );
	meq::CompositeProfile const g( outer, inner );

	for ( double const x : { 0.05, 0.3, 0.55, 0.8, 0.97 } )
	{
		double const u = x*x + x, du = 2.0*x + 1.0, ddu = 2.0;
		BOOST_TEST( g( x ) == std::sin( u ), boost::test_tools::tolerance( 1.0e-10 ) );
		BOOST_TEST( g.prime( x ) == std::cos( u )*du, boost::test_tools::tolerance( 1.0e-6 ) );
		BOOST_TEST( g.doublePrime( x ) == -std::sin( u )*du*du + std::cos( u )*ddu,
		            boost::test_tools::tolerance( 1.0e-4 ) );
	}

	// Past inner's range inner continues and flattens -- u = 2 + 3 w/2 beyond
	// w = 0.1 -- and g is outer there, with no slope.
	BOOST_TEST( g( 1.3 ) == ( *outer )( 2.0 + 1.5*meq::tableContinuationWidth ),
	            boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( g.prime( 1.3 ) == 0.0 );

	BOOST_CHECK_THROW( meq::CompositeProfile( nullptr, inner ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::CompositeProfile( outer, nullptr ), std::invalid_argument );
}

/*
 * THE TABLE DERIVATIVE, MANTA-EQUILIBRIUM-PLAN.md section 4.2, AT THE PROFILE
 * LEVEL: every profile is linear in its table's entries, so the weights
 * Profile::tableWeights() reports are not an approximation of anything --
 * f( entries + delta ) - f( entries ) is sum_e w_e delta_e EXACTLY, for any
 * delta, and the same for prime(). That is the check, at interior points, on
 * the knots themselves, and in both clamped extensions, for the table and for
 * every wrapper that carries a table on.
 */
namespace
{
	std::vector<meq::Knot> wavyKnots()
	{
		std::vector<meq::Knot> knots;
		for ( double x : { 0.0, 0.13, 0.31, 0.5, 0.72, 1.0 } )
			knots.push_back( meq::Knot{ x, std::cos( 3.0*x ) + 0.2*x, -3.0*std::sin( 3.0*x ) + 0.2 } );
		return knots;
	}

	std::vector<double> deltaFor( std::size_t count, double seed )
	{
		std::vector<double> delta( count );
		for ( std::size_t e = 0; e < count; ++e )
			delta[ e ] = 0.1*std::sin( 1.7*static_cast<double>( e ) + seed );
		return delta;
	}

	/// sum_e w_e delta_e for the weights @a profile reports at x against
	/// @a table: the predicted change in value and in slope.
	std::pair<double, double> predicted( meq::Profile const &profile, double x,
	                                     meq::SplineProfile const &table,
	                                     std::vector<double> const &delta )
	{
		meq::TableWeights weights;
		profile.tableWeights( x, table, 1.0, 1.0, weights );
		double value = 0.0, slope = 0.0;
		for ( std::size_t i = 0; i < weights.size(); ++i )
		{
			value += weights[ i ].value*delta[ weights[ i ].entry ];
			slope += weights[ i ].slope*delta[ weights[ i ].entry ];
		}
		return { value, slope };
	}

	std::vector<double> plus( std::vector<double> a, std::vector<double> const &b )
	{
		for ( std::size_t i = 0; i < a.size(); ++i )
			a[ i ] += b[ i ];
		return a;
	}
}

BOOST_AUTO_TEST_SUITE( table_derivative )

BOOST_AUTO_TEST_CASE( aSplineProfileIsLinearInItsEntriesExactly )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	std::vector<double> const delta = deltaFor( table->entryCount(), 0.3 );
	auto const moved = table->withEntries( plus( table->entries(), delta ) );

	double worst = 0.0;
	for ( double x : { -0.2, 0.0, 0.05, 0.13, 0.2, 0.31, 0.4999, 0.5, 0.66, 0.72, 0.9, 1.0, 1.3 } )
	{
		auto const [ value, slope ] = predicted( *table, x, *table, delta );
		double const dv = ( *moved )( x ) - ( *table )( x );
		double const ds = moved->prime( x ) - table->prime( x );
		worst = std::max( { worst, std::abs( dv - value ), std::abs( ds - slope ) } );
		BOOST_TEST( std::abs( dv - value ) < 1.0e-14, "value at x = " << x << ": " << dv << " against " << value );
		BOOST_TEST( std::abs( ds - slope ) < 1.0e-13, "slope at x = " << x << ": " << ds << " against " << slope );
	}
	std::printf( "  SplineProfile weights against a moved table: worst %.2e\n", worst );

	// A table it is not is not read: identity, not equality of contents.
	meq::SplineProfile const twin( wavyKnots() );
	meq::TableWeights none;
	table->tableWeights( 0.4, twin, 1.0, 1.0, none );
	BOOST_TEST( none.size() == 0u );

	std::vector<meq::SplineProfile const *> listed;
	table->tables( listed );
	BOOST_TEST( listed.size() == 1u );
	BOOST_TEST( listed.front() == table.get() );
	BOOST_CHECK_THROW( table->withEntries( std::vector<double>( 3, 0.0 ) ), std::invalid_argument );
}

/*
 * meq::EndPieceSplineProfile -- the q-driven solve's g g' -- is evaluated past
 * its end knots by the end interval's Taylor polynomial and past its right
 * limit by that polynomial's tangent line, not by SplineProfile's flattening
 * continuation, so its weights are its own. The same exact check at a point
 * in every branch: left of the first knot, inside, on both end knots, between
 * the last knot and the right limit, on the limit and past it. And a moved
 * table is still an end-piece profile with the same limit, or the check would
 * be comparing the weights with a different function.
 */
BOOST_AUTO_TEST_CASE( anEndPieceSplineProfileIsLinearInItsEntriesThroughItsEndPieces )
{
	double const limit = 1.2;
	auto const table = std::make_shared<meq::EndPieceSplineProfile const>( wavyKnots(), limit );
	std::vector<double> const delta = deltaFor( table->entryCount(), 0.7 );
	auto const moved = table->withEntries( plus( table->entries(), delta ) );
	auto const kept = std::dynamic_pointer_cast<meq::EndPieceSplineProfile const>( moved );
	BOOST_REQUIRE_MESSAGE( kept, "withEntries() of an EndPieceSplineProfile made another kind of profile" );
	BOOST_TEST( kept->rightLimit() == limit );

	double worst = 0.0;
	for ( double x : { -0.3, -0.05, 0.0, 0.2, 0.5, 1.0, 1.05, 1.2, 1.25, 1.6 } )
	{
		auto const [ value, slope ] = predicted( *table, x, *table, delta );
		double const dv = ( *moved )( x ) - ( *table )( x );
		double const ds = moved->prime( x ) - table->prime( x );
		// The end pieces' cubic terms reach entries with weights of tens, so
		// the round-off is relative to the change's own size.
		double const scale = 1.0 + std::abs( dv ) + std::abs( ds );
		worst = std::max( { worst, std::abs( dv - value )/scale, std::abs( ds - slope )/scale } );
		BOOST_TEST( std::abs( dv - value ) < 1.0e-13*scale, "value at x = " << x << ": " << dv
		            << " against the weights' " << value );
		BOOST_TEST( std::abs( ds - slope ) < 1.0e-13*scale, "slope at x = " << x << ": " << ds
		            << " against the weights' " << slope );
	}
	std::printf( "  EndPieceSplineProfile weights against a moved table: worst %.2e\n", worst );

	meq::EndPieceSplineProfile const twin( wavyKnots(), limit );
	meq::TableWeights none;
	table->tableWeights( -0.3, twin, 1.0, 1.0, none );
	BOOST_TEST( none.size() == 0u );
}

BOOST_AUTO_TEST_CASE( theWrappersCarryTheirTableOn )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	std::vector<double> const delta = deltaFor( table->entryCount(), 1.1 );
	auto const moved = table->withEntries( plus( table->entries(), delta ) );

	auto labels = std::make_shared<meq::FluxLabels>();
	labels->axis = 0.8;
	labels->boundary = 0.1;
	auto const inner = std::make_shared<meq::SplineProfile const>( std::vector<meq::Knot>{
		{ 0.0, 0.2, 0.5 }, { 1.0, 0.9, 0.6 } } );

	struct Pair
	{
		char const *name;
		std::shared_ptr<meq::Profile const> base, shifted;
	};
	std::vector<Pair> const pairs = {
		{ "scaled", std::make_shared<meq::ScaledProfile const>( table, -2.5 ),
		  std::make_shared<meq::ScaledProfile const>( moved, -2.5 ) },
		{ "in psi, k = 0", std::make_shared<meq::FluxTableProfile const>( table, labels, 0 ),
		  std::make_shared<meq::FluxTableProfile const>( moved, labels, 0 ) },
		{ "in psi, k = 1", std::make_shared<meq::FluxTableProfile const>( table, labels, 1 ),
		  std::make_shared<meq::FluxTableProfile const>( moved, labels, 1 ) },
		{ "composite", std::make_shared<meq::CompositeProfile const>( table, inner ),
		  std::make_shared<meq::CompositeProfile const>( moved, inner ) } };

	for ( Pair const &pair : pairs )
		for ( double x : { -0.1, 0.0, 0.2, 0.55, 0.9, 1.0, 1.4 } )
		{
			auto const [ value, slope ] = predicted( *pair.base, x, *table, delta );
			double const dv = ( *pair.shifted )( x ) - ( *pair.base )( x );
			double const ds = pair.shifted->prime( x ) - pair.base->prime( x );
			BOOST_TEST( std::abs( dv - value ) < 1.0e-13, pair.name << " value at " << x << ": " << dv << " against " << value );
			BOOST_TEST( std::abs( ds - slope ) < 1.0e-13, pair.name << " slope at " << x << ": " << ds << " against " << slope );
		}

	// The composite's inner map is not a table it is linear in.
	meq::CompositeProfile const composite( table, inner );
	meq::TableWeights weights;
	BOOST_CHECK_THROW( composite.tableWeights( 0.5, *inner, 1.0, 1.0, weights ), std::logic_error );
}

/*
 * THE THIRD LEVEL: Profile::curvatureWeights() is doublePrime()'s weights,
 * exact as tableWeights()' are -- doublePrime( entries + delta ) -
 * doublePrime( entries ) is sum_e w_e delta_e, w_e each weight's value +
 * slope -- for the table, the end pieces in every branch and every wrapper
 * that carries a table on; and a profile that reads a table and gives no
 * curvature weights is refused, not read as zero.
 */
BOOST_AUTO_TEST_CASE( theCurvatureWeightsAreTheCurvaturesExactly )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	std::vector<double> const delta = deltaFor( table->entryCount(), 0.9 );
	auto const moved = table->withEntries( plus( table->entries(), delta ) );
	auto const ends = std::make_shared<meq::EndPieceSplineProfile const>( wavyKnots(), 1.2 );
	auto const endsMoved = ends->withEntries( plus( ends->entries(), delta ) );

	auto labels = std::make_shared<meq::FluxLabels>();
	labels->axis = 0.8;
	labels->boundary = 0.1;
	auto const inner = std::make_shared<meq::SplineProfile const>( std::vector<meq::Knot>{
		{ 0.0, 0.2, 0.5 }, { 0.6, 0.45, 0.4 }, { 1.0, 0.9, 1.6 } } );

	struct Pair
	{
		char const *name;
		meq::SplineProfile const *table;
		std::shared_ptr<meq::Profile const> base, shifted;
	};
	std::vector<Pair> const pairs = {
		{ "the table", table.get(), table, moved },
		{ "end pieces", ends.get(), ends, endsMoved },
		{ "scaled", table.get(), std::make_shared<meq::ScaledProfile const>( table, -2.5 ),
		  std::make_shared<meq::ScaledProfile const>( moved, -2.5 ) },
		{ "in psi, k = 0", table.get(), std::make_shared<meq::FluxTableProfile const>( table, labels, 0 ),
		  std::make_shared<meq::FluxTableProfile const>( moved, labels, 0 ) },
		{ "in psi, k = 1", table.get(), std::make_shared<meq::FluxTableProfile const>( table, labels, 1 ),
		  std::make_shared<meq::FluxTableProfile const>( moved, labels, 1 ) },
		{ "composite", table.get(), std::make_shared<meq::CompositeProfile const>( table, inner ),
		  std::make_shared<meq::CompositeProfile const>( moved, inner ) } };

	double worst = 0.0;
	for ( Pair const &pair : pairs )
		for ( double x : { -0.3, -0.05, 0.0, 0.2, 0.31, 0.55, 0.9, 1.0, 1.05, 1.25, 1.4 } )
		{
			meq::TableWeights weights;
			pair.base->curvatureWeights( x, *pair.table, 1.0, weights );
			double predictedChange = 0.0;
			for ( std::size_t i = 0; i < weights.size(); ++i )
				predictedChange += ( weights[ i ].value + weights[ i ].slope )*delta[ weights[ i ].entry ];
			double const change = pair.shifted->doublePrime( x ) - pair.base->doublePrime( x );
			double const scale = 1.0 + std::abs( change ) + std::abs( pair.base->doublePrime( x ) );
			worst = std::max( worst, std::abs( change - predictedChange )/scale );
			BOOST_TEST( std::abs( change - predictedChange ) < 1.0e-13*scale, pair.name << " curvature at " << x
			            << ": " << change << " against the weights' " << predictedChange );
		}
	std::printf( "  curvature weights against a moved table: worst %.2e\n", worst );

	// Not this table: nothing. The composite's inner map: refused.
	meq::SplineProfile const twin( wavyKnots() );
	meq::TableWeights none;
	table->curvatureWeights( 0.4, twin, 1.0, none );
	BOOST_TEST( none.size() == 0u );
	meq::CompositeProfile const composite( table, inner );
	BOOST_CHECK_THROW( composite.curvatureWeights( 0.5, *inner, 1.0, none ), std::logic_error );

	// A wrapper that reads the table and forwards no curvature weights.
	class Opaque : public meq::Profile
	{
		public:
			explicit Opaque( std::shared_ptr<meq::SplineProfile const> t ) : held( std::move( t ) ) {}
			double operator()( double x ) const override { return ( *held )( x ); }
			double prime( double x ) const override { return held->prime( x ); }
			double doublePrime( double x ) const override { return held->doublePrime( x ); }
			void tables( std::vector<meq::SplineProfile const *> &out ) const override { held->tables( out ); }
		private:
			std::shared_ptr<meq::SplineProfile const> held;
	};
	Opaque const opaque( table );
	BOOST_CHECK_THROW( opaque.curvatureWeights( 0.5, *table, 1.0, none ), std::logic_error );
	opaque.curvatureWeights( 0.5, twin, 1.0, none );
	BOOST_CHECK_THROW( opaque.thirdPrime( 0.5 ), std::logic_error );
}

/*
 * Profile::thirdPrime() IS doublePrime()'s SLOPE, against a ladder of
 * fourth-order differences (tests/unit/SlopeLadder.hpp) at points away from
 * every knot, where each profile is smooth, for every profile a source's
 * d2F/dpsi2 reads: the table inside and in its continuation, the end pieces in
 * every branch, the cardinal spline and the crossing made from it, and the
 * wrappers. A constant's is zero.
 */
BOOST_AUTO_TEST_CASE( theThirdDerivativeIsTheCurvaturesSlope )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	auto const ends = std::make_shared<meq::EndPieceSplineProfile const>( wavyKnots(), 1.2 );
	auto labels = std::make_shared<meq::FluxLabels>();
	labels->axis = 0.8;
	labels->boundary = 0.1;
	auto const inner = std::make_shared<meq::SplineProfile const>( std::vector<meq::Knot>{
		{ 0.0, 0.2, 0.5 }, { 1.0, 0.9, 1.6 } } );
	auto const basis = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, 6 );
	auto const cardinal = std::make_shared<meq::CardinalSplineProfile const>(
		basis, std::vector<double>{ 0.3, 0.7, 0.4, 0.9, 1.1, 0.6 } );

	struct Case
	{
		char const *name;
		std::shared_ptr<meq::Profile const> profile;
		std::vector<double> points;
	};
	std::vector<Case> const cases = {
		{ "the table", table, { -0.2, 0.07, 0.22, 0.4, 0.6, 0.85, 1.03, 1.3 } },
		{ "end pieces", ends, { -0.2, 0.07, 0.4, 0.85, 1.1, 1.5 } },
		{ "scaled", std::make_shared<meq::ScaledProfile const>( table, -2.5 ), { 0.07, 0.4, 0.85 } },
		{ "in psi, k = 0", std::make_shared<meq::FluxTableProfile const>( table, labels, 0 ), { 0.2, 0.6, 0.9 } },
		{ "in psi, k = 1", std::make_shared<meq::FluxTableProfile const>( table, labels, 1 ), { 0.2, 0.6, 0.9 } },
		{ "composite", std::make_shared<meq::CompositeProfile const>( table, inner ), { 0.05, 0.35, 0.75 } },
		{ "cardinal", cardinal, { 0.1, 0.3, 0.5, 0.7, 0.9 } },
		{ "constant", std::make_shared<meq::ConstantProfile const>( 2.0 ), { 0.3 } } };
	for ( Case const &c : cases )
		for ( double x : c.points )
		{
			double const exact = c.profile->thirdPrime( x );
			meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
				[ & ]( double d ) { return c.profile->doublePrime( x + d ); }, 1.0e-2 );
			BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << " at x = " << x << ": thirdPrime() " << exact << " is "
			                     << r.miss << " from the ladder against its spread " << r.spread );
		}
}

/*
 * profileFromTable() AS A LINEAR MAP: the entries of the profile it makes from
 * a moved table are the map applied to the move, for every abscissa, and the
 * transpose is the transpose. The sqrt_psi_n table reaching the axis is the
 * one MaNTA's label makes (D1), and its axis slope and continuation knot are
 * the two places the map is not a permutation.
 */
BOOST_AUTO_TEST_CASE( profileFromTableIsTheLinearMapItsEntryMapSays )
{
	auto evenTable = []( meq::ProfileAbscissa abscissa, double first )
	{
		meq::ProfileTable table;
		table.abscissa = abscissa;
		for ( int k = 0; k <= 6; ++k )
		{
			double const x = first + ( 1.0 - first )*k/6.0;
			double const u = 1.0 - x*x;
			table.knots.push_back( meq::Knot{ x, 0.3 + 0.7*u + 0.2*u*u, -2.0*x*( 0.7 + 0.4*u ) } );
		}
		return table;
	};

	for ( auto const &[ name, table ] : std::vector<std::pair<char const *, meq::ProfileTable>>{
		      { "Psi", evenTable( meq::ProfileAbscissa::Psi, 0.0 ) },
		      { "psi", evenTable( meq::ProfileAbscissa::PoloidalFlux, 0.0 ) },
		      { "psi_n", evenTable( meq::ProfileAbscissa::PsiN, 0.0 ) },
		      { "sqrt_psi_n to the axis", evenTable( meq::ProfileAbscissa::SqrtPsiN, 0.0 ) },
		      { "sqrt_psi_n off it", evenTable( meq::ProfileAbscissa::SqrtPsiN, 0.2 ) } } )
	{
		meq::TableEntryMap const map = meq::tableEntryMap( table );
		auto const base = std::dynamic_pointer_cast<meq::SplineProfile const>( meq::profileFromTable( table ) );
		BOOST_REQUIRE( base );
		BOOST_TEST( map.profileEntries == base->entryCount() );
		BOOST_TEST( map.tableEntries == 2*table.knots.size() );

		std::vector<double> delta = deltaFor( map.tableEntries, 0.7 );
		// The axis slope of a table reaching x = 0 is held at zero by the table's
		// own rule; a move there is refused, not mapped.
		if ( table.abscissa == meq::ProfileAbscissa::SqrtPsiN && table.knots.front().psi == 0.0 )
			delta[ 1 ] = 0.0;

		meq::ProfileTable moved = table;
		for ( std::size_t k = 0; k < moved.knots.size(); ++k )
		{
			moved.knots[ k ].value += delta[ 2*k ];
			moved.knots[ k ].derivative += delta[ 2*k + 1 ];
		}
		auto const shifted = std::dynamic_pointer_cast<meq::SplineProfile const>( meq::profileFromTable( moved ) );
		std::vector<double> const mapped = map.apply( delta );
		std::vector<double> const a = base->entries(), b = shifted->entries();
		double worst = 0.0;
		for ( std::size_t e = 0; e < a.size(); ++e )
			worst = std::max( worst, std::abs( ( b[ e ] - a[ e ] ) - mapped[ e ] ) );
		std::printf( "  tableEntryMap, %s: worst %.2e\n", name, worst );
		BOOST_TEST( worst < 1.0e-12, name << ": the map misses profileFromTable() by " << worst );

		std::vector<double> const w = deltaFor( map.profileEntries, 2.9 );
		std::vector<double> const back = map.applyTranspose( w );
		double left = 0.0, right = 0.0;
		for ( std::size_t e = 0; e < w.size(); ++e )
			left += w[ e ]*mapped[ e ];
		for ( std::size_t e = 0; e < delta.size(); ++e )
			right += back[ e ]*delta[ e ];
		BOOST_TEST( std::abs( left - right ) < 1.0e-14*( std::abs( left ) + 1.0 ), name );
	}
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * Profile::continuousCurvature(): THE CURVATURE A REACTION-FOLLOWING tau's
 * c READS, continuous where doublePrime() jumps -- at every knot of a C^1
 * table -- equal to it where it does not, with an exact slope and exact
 * weights, read through meq::ContinuousCurvature's scope on its own thread
 * only (MEASUREMENTS.md M-634).
 */
BOOST_AUTO_TEST_SUITE( continuous_curvature )

namespace
{
	/// The profiles a source reads a table through, each with the points in
	/// its own argument where the table's curvature jumps: the knots, and
	/// the two ends of the continuation's taper.
	struct Wrapped
	{
		char const *name;
		std::shared_ptr<meq::Profile const> profile;
		std::vector<double> seams;
	};

	std::shared_ptr<meq::FluxLabels> wavyLabels()
	{
		auto labels = std::make_shared<meq::FluxLabels>();
		labels->axis = 0.8;
		labels->boundary = 0.1;
		return labels;
	}

	std::shared_ptr<meq::SplineProfile const> wavyInner()
	{
		return std::make_shared<meq::SplineProfile const>( std::vector<meq::Knot>{
			{ 0.0, 0.2, 0.5 }, { 0.6, 0.45, 0.4 }, { 1.0, 0.9, 1.6 } } );
	}

	std::vector<Wrapped> wrappedTables( std::shared_ptr<meq::SplineProfile const> const &table )
	{
		std::vector<double> seams;
		for ( meq::Knot const &knot : table->knots() )
			seams.push_back( knot.psi );
		double const width = meq::tableContinuationWidth*( seams.back() - seams.front() );
		seams.push_back( seams.front() - width );
		seams.push_back( seams.back() + width );
		auto const labels = wavyLabels();
		auto const inPsiN = [ & ]( std::vector<double> const &psi )
		{
			std::vector<double> out;
			for ( double p : psi )
				out.push_back( ( p - labels->boundary )/( labels->axis - labels->boundary ) );
			return out;
		};
		// The composite's seams are the inner map's knot and where it
		// reaches the outer table's knots inside its range, by bisection.
		auto const inner = wavyInner();
		std::vector<double> composite{ 0.6 };
		for ( double knot : seams )
		{
			double lo = 0.0, hi = 1.0;
			if ( !( ( *inner )( lo ) < knot && knot < ( *inner )( hi ) ) )
				continue;
			for ( int i = 0; i < 200; ++i )
			{
				double const mid = 0.5*( lo + hi );
				( ( *inner )( mid ) < knot ? lo : hi ) = mid;
			}
			composite.push_back( 0.5*( lo + hi ) );
		}
		return {
			{ "the table", table, seams },
			{ "scaled", std::make_shared<meq::ScaledProfile const>( table, -2.5 ), seams },
			{ "in psi, k = 0", std::make_shared<meq::FluxTableProfile const>( table, labels, 0 ), inPsiN( seams ) },
			{ "in psi, k = 1", std::make_shared<meq::FluxTableProfile const>( table, labels, 1 ), inPsiN( seams ) },
			{ "composite", std::make_shared<meq::CompositeProfile const>( table, inner ), composite } };
	}

	struct Level
	{
		double curvature = 0.0, slope = 0.0;
	};

	Level levelOf( meq::Profile const &profile, double x )
	{
		Level out;
		profile.continuousCurvature( x, out.curvature, out.slope );
		return out;
	}
}

/*
 * CONTINUOUS ACROSS EVERY SEAM, WHERE doublePrime() JUMPS. Either side of
 * each knot, and of each end of the taper past the table, by d: the two
 * reads differ by no more than twice what the one-sided slopes carry them
 * over the step, 2 d ( |S_-| + |S_+| ) -- room for the slopes' own change
 * within it on the composite -- and the reads' rounding. The control:
 * doublePrime() across every interior knot of the plain table jumps by more
 * than that bound, so the check can see a jump.
 */
BOOST_AUTO_TEST_CASE( theContinuousCurvatureIsContinuousAcrossEverySeam )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	double const d = 1.0e-7;
	double const eps = std::numeric_limits<double>::epsilon();
	double worst = 0.0, smallestJump = std::numeric_limits<double>::infinity();
	for ( Wrapped const &w : wrappedTables( table ) )
		for ( double seam : w.seams )
		{
			Level const below = levelOf( *w.profile, seam - d ), above = levelOf( *w.profile, seam + d );
			double const step = std::abs( above.curvature - below.curvature );
			double const rounding = 16.0*eps*( std::abs( above.curvature ) + std::abs( below.curvature )
			                                   + ( std::abs( above.slope ) + std::abs( below.slope ) )
			                                     *( 1.0 + std::abs( seam ) ) );
			double const bound = 2.0*d*( std::abs( above.slope ) + std::abs( below.slope ) ) + rounding;
			worst = std::max( worst, step/bound );
			BOOST_TEST( step <= bound, w.name << " at " << seam << ": the continuous curvature steps by " << step
			            << " across 2 d = " << 2.0*d << ", against " << bound );
		}
	std::vector<meq::Knot> const knots = table->knots();
	for ( std::size_t j = 1; j + 1 < knots.size(); ++j )
	{
		double const x = knots[ j ].psi;
		Level const below = levelOf( *table, x - d ), above = levelOf( *table, x + d );
		double const bound = 2.0*d*( std::abs( above.slope ) + std::abs( below.slope ) )
		                     + 16.0*eps*( std::abs( above.curvature ) + std::abs( below.curvature ) );
		double const jump = std::abs( table->doublePrime( x + d ) - table->doublePrime( x - d ) );
		smallestJump = std::min( smallestJump, jump/bound );
		BOOST_TEST( jump > bound, "doublePrime() at the knot " << x << " moves by " << jump << ", under the bound "
		            << bound << ": the check could not see a jump there" );
	}
	std::printf( "  continuous curvature across every seam: worst step/bound %.2e; doublePrime()'s smallest "
	             "jump/bound %.2e\n", worst, smallestJump );
}

/*
 * EQUAL TO doublePrime() WHEREVER THAT IS CONTINUOUS: on a table sampled
 * from one cubic every interval's curvature is the cubic's, so every meeting
 * value is, and the interpolant is the cubic's linear curvature -- inside
 * the table to rounding, its slope thirdPrime().
 */
BOOST_AUTO_TEST_CASE( theContinuousCurvatureIsTheCubicsWhereThatIsContinuous )
{
	meq::SplineProfile const spline = makeCubicSpline( 5 );
	for ( double x : { 0.0, 0.05, 0.2, 0.33, 0.4, 0.61, 0.8, 0.97, 1.0 } )
	{
		Level const level = levelOf( spline, x );
		checkClose( level.curvature, spline.doublePrime( x ), 1.0e-12, "continuous curvature", x );
		checkClose( level.slope, spline.thirdPrime( x ), 1.0e-12, "its slope", x );
	}
}

/*
 * THE SLOPE IS THE CURVATURE'S DERIVATIVE: against a ladder of fourth-order
 * differences (tests/unit/SlopeLadder.hpp) at points away from every seam,
 * inside the table and in the taper, for the table and each wrapper, and
 * through the default for a profile whose curvature is continuous (the
 * cardinal spline, a constant).
 */
BOOST_AUTO_TEST_CASE( theContinuousCurvaturesSlopeIsItsDerivative )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	std::vector<Wrapped> cases = wrappedTables( table );
	auto const basis = std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, 6 );
	// The cardinal spline is C^2, its slope here its third derivative,
	// which steps at its knots.
	cases.push_back( { "cardinal", std::make_shared<meq::CardinalSplineProfile const>(
		basis, std::vector<double>{ 0.3, 0.7, 0.4, 0.9, 1.1, 0.6 } ), { 0.0, 0.2, 0.4, 0.6, 0.8, 1.0 } } );
	cases.push_back( { "constant", std::make_shared<meq::ConstantProfile const>( 2.0 ), {} } );
	double const scale = 1.0e-2;
	for ( Wrapped const &c : cases )
		for ( double x : { -0.08, 0.07, 0.22, 0.4, 0.6, 0.85, 1.04 } )
		{
			bool near = false;
			for ( double seam : c.seams )
				near = near || std::abs( x - seam ) < 4.0*scale;
			if ( near )
				continue;
			double const exact = levelOf( *c.profile, x ).slope;
			meq::tests::SlopeMiss const r = meq::tests::slopeAgainstLadder( exact,
				[ & ]( double d ) { return levelOf( *c.profile, x + d ).curvature; }, scale );
			BOOST_CHECK_MESSAGE( r.miss <= r.spread, c.name << " at x = " << x << ": the slope " << exact << " is "
			                     << r.miss << " from the ladder against its spread " << r.spread );
		}
}

/*
 * THE WEIGHTS ARE EXACT: continuousCurvatureWeights()' value + slope summed
 * against a move of the table's entries is the move of continuousCurvature(),
 * as curvatureWeights() is doublePrime()'s -- inside, on the knots, in the
 * taper and beyond it -- for the table and every wrapper; and local, eight
 * entries at most for the table.
 */
BOOST_AUTO_TEST_CASE( theContinuousCurvatureWeightsAreExact )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	std::vector<double> const delta = deltaFor( table->entryCount(), 0.9 );
	auto const moved = table->withEntries( plus( table->entries(), delta ) );
	std::vector<Wrapped> const base = wrappedTables( table );
	std::vector<Wrapped> const shifted = wrappedTables( moved );
	double worst = 0.0;
	std::size_t most = 0;
	for ( std::size_t c = 0; c < base.size(); ++c )
		for ( double x : { -0.3, -0.05, 0.0, 0.13, 0.2, 0.31, 0.55, 0.72, 0.9, 1.0, 1.05, 1.25, 1.4 } )
		{
			meq::TableWeights weights;
			base[ c ].profile->continuousCurvatureWeights( x, *table, 1.0, weights );
			if ( c == 0 )
				most = std::max( most, weights.size() );
			double predicted = 0.0;
			for ( std::size_t i = 0; i < weights.size(); ++i )
				predicted += ( weights[ i ].value + weights[ i ].slope )*delta[ weights[ i ].entry ];
			double const at = levelOf( *base[ c ].profile, x ).curvature;
			double const change = levelOf( *shifted[ c ].profile, x ).curvature - at;
			double const scale = 1.0 + std::abs( change ) + std::abs( at );
			worst = std::max( worst, std::abs( change - predicted )/scale );
			BOOST_TEST( std::abs( change - predicted ) < 1.0e-13*scale, base[ c ].name << " at " << x << ": "
			            << change << " against the weights' " << predicted );
		}
	BOOST_TEST( most <= 8u, "the table's weights at a point read " << most << " entries, not its interval's own "
	            "and its neighbours'" );
	std::printf( "  continuous curvature weights against a moved table: worst %.2e, at most %zu entries\n", worst,
	             most );

	// Not this table: nothing. The composite's inner map: refused.
	meq::SplineProfile const twin( wavyKnots() );
	meq::TableWeights none;
	table->continuousCurvatureWeights( 0.4, twin, 1.0, none );
	BOOST_TEST( none.size() == 0u );
	auto const inner = wavyInner();
	meq::CompositeProfile const composite( table, inner );
	BOOST_CHECK_THROW( composite.continuousCurvatureWeights( 0.5, *inner, 1.0, none ), std::logic_error );
}

/*
 * WHAT NO SOURCE READS IS REFUSED, NOT GUESSED: an end-piece table, which
 * only a q-driven g g' holds and reads through its slope; and a wrapper that
 * reads a table and forwards neither curvature nor its weights.
 */
BOOST_AUTO_TEST_CASE( theContinuousCurvatureRefusesWhatItCannotRead )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	meq::EndPieceSplineProfile const ends( wavyKnots(), 1.2 );
	double c = 0.0, s = 0.0;
	meq::TableWeights none;
	BOOST_CHECK_THROW( ends.continuousCurvature( 0.4, c, s ), std::logic_error );
	BOOST_CHECK_THROW( ends.continuousCurvatureWeights( 0.4, ends, 1.0, none ), std::logic_error );

	class Opaque : public meq::Profile
	{
		public:
			explicit Opaque( std::shared_ptr<meq::SplineProfile const> t ) : held( std::move( t ) ) {}
			double operator()( double x ) const override { return ( *held )( x ); }
			double prime( double x ) const override { return held->prime( x ); }
			double doublePrime( double x ) const override { return held->doublePrime( x ); }
			void tables( std::vector<meq::SplineProfile const *> &out ) const override { held->tables( out ); }
		private:
			std::shared_ptr<meq::SplineProfile const> held;
	};
	Opaque const opaque( table );
	BOOST_CHECK_THROW( opaque.continuousCurvature( 0.5, c, s ), std::logic_error );
	BOOST_CHECK_THROW( opaque.continuousCurvatureWeights( 0.5, *table, 1.0, none ), std::logic_error );
}

/*
 * THE SCOPE: curvatureLevel() and curvatureLevelWeights() are doublePrime()
 * and curvatureWeights() to the bit outside a meq::ContinuousCurvature and
 * the continuous pair inside one; scopes nest and each restores what it
 * found; and the state is the thread's own, so a face loop's threads each
 * open their own.
 */
BOOST_AUTO_TEST_CASE( theScopeSwitchesTheLevelOnItsOwnThreadOnly )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wavyKnots() );
	double const x = 0.4;
	Level const continuous = levelOf( *table, x );
	BOOST_TEST_REQUIRE( continuous.curvature != table->doublePrime( x ), "the point does not tell the two apart" );
	auto const read = [ & ]
	{
		Level out;
		meq::curvatureLevel( *table, x, out.curvature, out.slope );
		BOOST_TEST( meq::curvatureLevel( *table, x ) == out.curvature );
		return out;
	};
	auto const weightsAt = [ & ]
	{
		meq::TableWeights weights;
		meq::curvatureLevelWeights( *table, x, *table, 1.0, weights );
		return weights;
	};
	auto const same = []( meq::TableWeights const &a, meq::TableWeights const &b )
	{
		bool equal = a.size() == b.size();
		for ( std::size_t i = 0; equal && i < a.size(); ++i )
			equal = a[ i ].entry == b[ i ].entry && a[ i ].value == b[ i ].value && a[ i ].slope == b[ i ].slope;
		return equal;
	};
	meq::TableWeights own, continuousWeights;
	table->curvatureWeights( x, *table, 1.0, own );
	table->continuousCurvatureWeights( x, *table, 1.0, continuousWeights );

	BOOST_TEST( !meq::ContinuousCurvature::inForce() );
	BOOST_TEST( read().curvature == table->doublePrime( x ) );
	BOOST_TEST( read().slope == table->thirdPrime( x ) );
	BOOST_TEST( same( weightsAt(), own ) );
	{
		meq::ContinuousCurvature const scope;
		BOOST_TEST( meq::ContinuousCurvature::inForce() );
		BOOST_TEST( read().curvature == continuous.curvature );
		BOOST_TEST( read().slope == continuous.slope );
		BOOST_TEST( same( weightsAt(), continuousWeights ) );
		{
			meq::ContinuousCurvature const nested;
			BOOST_TEST( read().curvature == continuous.curvature );
		}
		BOOST_TEST( meq::ContinuousCurvature::inForce() );
		bool other = true;
		std::thread( [ & ] { other = meq::ContinuousCurvature::inForce(); } ).join();
		BOOST_TEST( !other, "a scope opened on one thread is in force on another" );
	}
	BOOST_TEST( !meq::ContinuousCurvature::inForce() );
	BOOST_TEST( read().curvature == table->doublePrime( x ) );
}

BOOST_AUTO_TEST_SUITE_END()

/*
 * A READ PAST A TABLE IS ANSWERED BY THE CONTINUATION AND REPORTED BY
 * tableReach(): how far below the first knot and above the last, in the
 * table's own argument, and the larger over the span -- through the wrappers
 * that map the argument on the way.
 */
BOOST_AUTO_TEST_CASE( a_read_past_a_table_is_reported_with_how_far )
{
	auto const table = std::make_shared<meq::SplineProfile const>( wiggle, wigglePrime, 10 );

	meq::TableReach inside;
	table->tableReach( 0.1, 0.9, inside );
	BOOST_TEST( inside.below == 0.0 );
	BOOST_TEST( inside.above == 0.0 );
	BOOST_TEST( inside.relative == 0.0 );

	meq::TableReach outside;
	table->tableReach( -0.2, 1.05, outside );
	BOOST_TEST( outside.below == 0.2, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( outside.above == 0.05, boost::test_tools::tolerance( 1.0e-14 ) );
	BOOST_TEST( outside.relative == 0.2, boost::test_tools::tolerance( 1.0e-14 ) );

	meq::ScaledProfile const scaled( table, -3.0 );
	meq::TableReach throughScale;
	scaled.tableReach( -0.2, 1.05, throughScale );
	BOOST_TEST( throughScale.relative == outside.relative );

	// A table in psi read at Psi through labels psi_ax = 2, psi_bnd = 1:
	// Psi in [ -0.5, 0.2 ] is psi in [ 0.5, 1.2 ], 0.2 above the table.
	auto labels = std::make_shared<meq::FluxLabels>();
	labels->axis = 2.0;
	labels->boundary = 1.0;
	meq::FluxTableProfile const inFlux( table, labels, 0 );
	meq::TableReach throughLabels;
	inFlux.tableReach( -0.5, 0.2, throughLabels );
	BOOST_TEST( throughLabels.below == 0.0 );
	BOOST_TEST( throughLabels.above == 0.2, boost::test_tools::tolerance( 1.0e-14 ) );
}

/*
 * hermiteKnots() TURNS A PIECEWISE CUBIC INTO THE SplineProfile IT IS: value
 * and slope at the breaks, which Hermite interpolation reproduces exactly
 * between them -- gg' of a cubic spline in g^2 is the case it is for, a
 * piecewise quadratic, and its device form follows (M-386).
 */
BOOST_AUTO_TEST_CASE( hermiteKnotsReproduceAPiecewiseCubic )
{
	// A spline-like piecewise cubic, C2 across its break at 0.4: the second
	// piece is the first plus 2 ( x - 0.4 )^3.
	class PiecewiseCubic : public meq::Profile
	{
		public:
			double operator()( double x ) const override
			{
				double const d = x < 0.4 ? 0.0 : x - 0.4;
				return 1.0 + 2.0*x - 3.0*x*x + 0.5*x*x*x + 2.0*d*d*d;
			}
			double prime( double x ) const override
			{
				double const d = x < 0.4 ? 0.0 : x - 0.4;
				return 2.0 - 6.0*x + 1.5*x*x + 6.0*d*d;
			}
			double doublePrime( double x ) const override
			{
				double const d = x < 0.4 ? 0.0 : x - 0.4;
				return -6.0 + 3.0*x + 12.0*d;
			}
	};
	PiecewiseCubic const exact;
	meq::SplineProfile const spline( meq::hermiteKnots( exact, { 0.0, 0.25, 0.4, 0.7, 1.0 } ) );
	double worst = 0.0;
	for ( int i = 0; i <= 200; ++i )
	{
		double const x = i/200.0;
		worst = std::max( worst, std::abs( spline( x ) - exact( x ) ) );
	}
	BOOST_TEST( worst < 1.0e-14, "the Hermite spline misses the piecewise cubic by " << worst );
	BOOST_CHECK_THROW( meq::hermiteKnots( exact, { 0.5 } ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::hermiteKnots( exact, { 0.5, 0.5 } ), std::invalid_argument );
}
