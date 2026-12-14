// Unit tests for the smooth extension past a mirror's labels,
// meq::labelBlend(), meq::LabelExtensionProfile and meq::LabelPiecewiseProfile
// (SMOOTH-LABEL-EXTENSION-PLAN.md, SL-0).
//
// What is asserted, against closed forms written out here:
//
//   * C( x ) is SMOOTH-LABEL-EXTENSION-PLAN.md section 1's polynomial at each
//     order m: zero to order m at 0, x to order m - 1 at 1, non-negative and
//     non-decreasing, and its derivatives the polynomial's;
//   * on [ 0, 1 ] the extended profile IS the table, to the bit;
//   * past a label it meets the table to order LabelOrder and not beyond;
//   * it vanishes at its zero at order ZeroOrder, is exactly zero beyond, and
//     is never negative, for a falling, a flat and a rising profile; a flat
//     one ends at exactly Width;
//   * a temperature falls to its floor and holds; omega's is its Taylor
//     continuation;
//   * every derivative against a central difference of the level below.

#define BOOST_TEST_MODULE LabelExtensionTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/LabelExtension.hpp"
#include "meq/Profiles.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <optional>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
	/// A table of f on [ 0, 1 ] at 65 knots: value and slope exact.
	std::shared_ptr<meq::Profile const> table( double ( *f )( double ), double ( *df )( double ) )
	{
		std::vector<meq::Knot> knots;
		for ( int i = 0; i <= 64; ++i )
		{
			double const x = i/64.0;
			knots.push_back( meq::Knot{ x, f( x ), df( x ) } );
		}
		return std::make_shared<meq::SplineProfile const>( std::move( knots ) );
	}

	// A peaked density, falling at both labels: 1 + 4 x ( 1 - x ) + x^3/2.
	double peaked( double x ) { return 1.0 + 4.0*x*( 1.0 - x ) + 0.5*x*x*x; }
	double peakedPrime( double x ) { return 4.0 - 8.0*x + 1.5*x*x; }
	// A profile flat at both labels: 2 + x^2 ( 1 - x )^2.
	double flat( double x ) { return 2.0 + x*x*( 1.0 - x )*( 1.0 - x ); }
	double flatPrime( double x ) { return 2.0*x*( 1.0 - x )*( 1.0 - 2.0*x ); }
	// Rising outward at both labels: 3 - 4 x ( 1 - x ).
	double valley( double x ) { return 3.0 - 4.0*x*( 1.0 - x ); }
	double valleyPrime( double x ) { return -4.0 + 8.0*x; }

	std::array<double, 4> levels( meq::Profile const &p, double x )
	{
		return { p( x ), p.prime( x ), p.doublePrime( x ), p.thirdPrime( x ) };
	}

	double polynomial( std::vector<double> const &c, double x, int derivative )
	{
		double out = 0.0;
		for ( std::size_t p = 0; p < c.size(); ++p )
		{
			if ( static_cast<int>( p ) < derivative )
				continue;
			double term = c[ p ];
			for ( int d = 0; d < derivative; ++d )
				term *= static_cast<double>( p ) - d;
			out += term*std::pow( x, static_cast<double>( p ) - derivative );
		}
		return out;
	}
}

BOOST_AUTO_TEST_CASE( theBlendIsThePlansPolynomialAtEveryOrder )
{
	std::vector<std::vector<double>> const closed = {
		{ 0.0, 0.0, 2.0, -1.0 },
		{ 0.0, 0.0, 0.0, 6.0, -8.0, 3.0 },
		{ 0.0, 0.0, 0.0, 0.0, 20.0, -45.0, 36.0, -10.0 },
		{ 0.0, 0.0, 0.0, 0.0, 0.0, 70.0, -224.0, 280.0, -160.0, 35.0 } };
	for ( int m = 2; m <= 5; ++m )
	{
		std::vector<double> const &c = closed[ static_cast<std::size_t>( m - 2 ) ];
		std::array<double, 4> out{};
		for ( double x : { 0.1, 0.37, 0.5, 0.83, 0.999 } )
		{
			meq::labelBlend( m, x, out );
			for ( int d = 0; d < 4; ++d )
				// Two evaluations of a degree-9 polynomial with coefficients to
				// 280 agree to its round-off, about 1e-12 of 1, not to 1e-13.
				BOOST_CHECK_CLOSE( out[ static_cast<std::size_t>( d ) ] + 1.0, polynomial( c, x, d ) + 1.0, 1e-9 );
		}
		// Zero to order m at 0: every coefficient below x^m vanishes, and the
		// x^m one does not.
		for ( int p = 0; p < m; ++p )
			BOOST_CHECK_EQUAL( c[ static_cast<std::size_t>( p ) ], 0.0 );
		BOOST_CHECK( c[ static_cast<std::size_t>( m ) ] != 0.0 );
		// x to order m - 1 at 1.
		BOOST_CHECK_SMALL( polynomial( c, 1.0, 0 ) - 1.0, 1e-13 );
		BOOST_CHECK_SMALL( polynomial( c, 1.0, 1 ) - 1.0, 1e-13 );
		for ( int d = 2; d < m; ++d )
			BOOST_CHECK_SMALL( polynomial( c, 1.0, d ), 1e-11 );
		// Outside ( 0, 1 ).
		meq::labelBlend( m, -0.3, out );
		BOOST_CHECK( out == ( std::array<double, 4>{ 0.0, 0.0, 0.0, 0.0 } ) );
		meq::labelBlend( m, 1.7, out );
		BOOST_CHECK( out == ( std::array<double, 4>{ 1.7, 1.0, 0.0, 0.0 } ) );
		// Non-negative and non-decreasing.
		for ( int i = 1; i <= 20000; ++i )
		{
			meq::labelBlend( m, i/20000.0, out );
			BOOST_REQUIRE( out[ 0 ] > 0.0 );
			BOOST_REQUIRE( out[ 1 ] > 0.0 );
		}
	}
	std::array<double, 4> out{};
	BOOST_CHECK_THROW( meq::labelBlend( 1, 0.5, out ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::labelBlend( 6, 0.5, out ), std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( onTheBandTheExtendedProfileIsTheTableToTheBit )
{
	auto const t = table( peaked, peakedPrime );
	meq::LabelExtensionOptions options;
	for ( auto kind : { meq::LabelExtensionKind::Density, meq::LabelExtensionKind::Temperature,
	                    meq::LabelExtensionKind::Free } )
	{
		meq::LabelExtensionProfile const e( t, kind, options );
		for ( int i = 0; i <= 1000; ++i )
		{
			double const x = i/1000.0;
			BOOST_REQUIRE( levels( e, x ) == levels( *t, x ) );
			double a = 0, b = 0, c = 0, d = 0, f = 0, g = 0;
			e.valueAndDerivatives( x, a, b, c );
			t->valueAndDerivatives( x, d, f, g );
			BOOST_REQUIRE( a == d && b == f && c == g );
		}
	}
}

BOOST_AUTO_TEST_CASE( pastALabelTheTableIsMetToTheLabelOrderAndNoFurther )
{
	auto const t = table( peaked, peakedPrime );
	for ( int order = 1; order <= 3; ++order )
	{
		meq::LabelExtensionOptions options;
		options.labelOrder = order;
		meq::LabelExtensionProfile const e( t, meq::LabelExtensionKind::Density, options );
		for ( double label : { 0.0, 1.0 } )
		{
			double const sense = label == 0.0 ? -1.0 : 1.0;
			// Close enough that the backstop's fourth derivative, 24 ( v - f )/w^4,
			// moves the third by less than the bound.
			double const eps = 1e-14;
			std::array<double, 4> const inside = levels( *t, label );
			std::array<double, 4> const outside = levels( e, label + sense*eps );
			for ( int d = 0; d <= order; ++d )
				BOOST_TEST( std::abs( outside[ static_cast<std::size_t>( d ) ] - inside[ static_cast<std::size_t>( d ) ] )
				                <= 1e-8*( 1.0 + std::abs( inside[ static_cast<std::size_t>( d ) ] ) ),
				            "order " << order << " label " << label << " level " << d << ": "
				                     << outside[ static_cast<std::size_t>( d ) ] << " outside, "
				                     << inside[ static_cast<std::size_t>( d ) ] << " inside" );
			// The next level jumps: the quartic backstop's, which at order 3
			// is the fourth derivative and not a level the profile carries.
			if ( order < 3 )
				BOOST_CHECK( std::abs( outside[ static_cast<std::size_t>( order + 1 ) ]
				                       - inside[ static_cast<std::size_t>( order + 1 ) ] ) > 1e-3 );
		}
	}
}

BOOST_AUTO_TEST_CASE( aDensityVanishesAtItsZeroAtTheZeroOrderAndIsNeverNegative )
{
	for ( auto pair : { std::make_pair( peaked, peakedPrime ), std::make_pair( flat, flatPrime ),
	                    std::make_pair( valley, valleyPrime ) } )
	{
		auto const t = table( pair.first, pair.second );
		for ( int m = 2; m <= 5; ++m )
			for ( int order = 1; order <= 3; ++order )
			{
				meq::LabelExtensionOptions options;
				options.zeroOrder = m;
				options.labelOrder = order;
				meq::LabelExtensionProfile const e( t, meq::LabelExtensionKind::Density, options );
				for ( bool upper : { false, true } )
				{
					double const s0 = e.reach( upper );
					BOOST_REQUIRE( s0 > 0.0 && std::isfinite( s0 ) );
					auto at = [ & ]( double s ) { return upper ? 1.0 + s : -s; };
					for ( int i = 1; i <= 4000; ++i )
						BOOST_REQUIRE( e( at( 3.0*s0*i/4000.0 ) ) >= 0.0 );
					BOOST_CHECK_EQUAL( e( at( s0*1.0001 ) ), 0.0 );
					BOOST_CHECK_EQUAL( e.prime( at( s0*1.0001 ) ), 0.0 );
					// E( s0 - t ) ~ t^m: halving t divides it by 2^m.
					double const t1 = 1e-3*s0, t2 = 0.5e-3*s0;
					double const ratio = e( at( s0 - t1 ) )/e( at( s0 - t2 ) );
					BOOST_CHECK_CLOSE( std::log2( ratio ), static_cast<double>( m ), 1.0 );
				}
			}
	}
}

BOOST_AUTO_TEST_CASE( aFlatProfileEndsAtTheWidthAndAFallingOneWhereItsSlopeSays )
{
	meq::LabelExtensionOptions options;
	options.width = 0.07;
	meq::LabelExtensionProfile const flatOne( table( flat, flatPrime ), meq::LabelExtensionKind::Density, options );
	// Flat to order 1: A = v ( 1 - ( s/w )^4 ).
	BOOST_CHECK_CLOSE( flatOne.reach( true ), 0.07, 1e-9 );
	BOOST_CHECK_CLOSE( flatOne.reach( false ), 0.07, 1e-9 );
	// The inner label's own width (InnerWidthFraction's), the outer's as it was.
	meq::LabelExtensionOptions inner = options;
	inner.innerWidth = 0.03;
	meq::LabelExtensionProfile const flatInner( table( flat, flatPrime ), meq::LabelExtensionKind::Density, inner );
	BOOST_CHECK_CLOSE( flatInner.reach( true ), 0.03, 1e-9 );
	BOOST_CHECK_CLOSE( flatInner.reach( false ), 0.07, 1e-9 );
	BOOST_TEST( flatInner( 1.0 + 0.03 ) == 0.0 );
	BOOST_TEST( flatInner( 1.0 + 0.029 ) > 0.0 );
	// Falling: 1 + g s - ( s/w )^4 = 0 with v = 1.5, g = -2.5 at x = 1.
	options.width = 10.0;
	meq::LabelExtensionProfile const falling( table( peaked, peakedPrime ), meq::LabelExtensionKind::Density,
	                                          options );
	double const s = falling.reach( true );
	BOOST_CHECK_SMALL( 1.5 - 2.5*s - 1.5*std::pow( s/10.0, 4 ), 1e-12 );
	BOOST_CHECK_CLOSE( s, 1.5/2.5, 0.01 );
}

BOOST_AUTO_TEST_CASE( aTemperatureFallsToItsFloorAndOmegaContinues )
{
	auto const t = table( peaked, peakedPrime );
	meq::LabelExtensionOptions options;
	options.temperatureFloor = 0.25;
	meq::LabelExtensionProfile const temperature( t, meq::LabelExtensionKind::Temperature, options );
	for ( int i = 1; i <= 2000; ++i )
		BOOST_REQUIRE( temperature( 1.0 + i*1e-3 ) >= 0.25*1.5 );
	BOOST_CHECK_EQUAL( temperature( 1.0 + 1.0001*temperature.reach( true ) ), 0.25*1.5 );
	meq::LabelExtensionProfile const omega( t, meq::LabelExtensionKind::Free, options );
	// Order 1: the tangent line.
	BOOST_CHECK_CLOSE( omega( 1.3 ), 1.5 - 2.5*0.3, 1e-9 );
	BOOST_CHECK_CLOSE( omega( -0.2 ), 1.0 - 4.0*0.2, 1e-9 );
	BOOST_CHECK( std::isinf( omega.reach( true ) ) );
}

BOOST_AUTO_TEST_CASE( everyDerivativeIsTheLevelBelowsDifferenceOutsideTheBand )
{
	auto const t = table( peaked, peakedPrime );
	for ( int order = 1; order <= 3; ++order )
	{
		meq::LabelExtensionOptions options;
		options.labelOrder = order;
		for ( auto kind : { meq::LabelExtensionKind::Density, meq::LabelExtensionKind::Temperature,
		                    meq::LabelExtensionKind::Free } )
		{
			meq::LabelExtensionProfile const e( t, kind, options );
			for ( double x : { -0.31, -0.2, -0.11, -0.04, -0.01, 1.01, 1.05, 1.13, 1.27 } )
			{
				double const h = 1e-6;
				std::array<double, 4> const plus = levels( e, x + h ), minus = levels( e, x - h ), here = levels( e, x );
				for ( int d = 1; d < 4; ++d )
				{
					double const difference = ( plus[ static_cast<std::size_t>( d - 1 ) ]
					                            - minus[ static_cast<std::size_t>( d - 1 ) ] )/( 2.0*h );
					BOOST_CHECK_SMALL( here[ static_cast<std::size_t>( d ) ] - difference,
					                   1e-5*( 1.0 + std::abs( here[ static_cast<std::size_t>( d ) ] ) ) );
				}
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( aPiecewiseProfileIsItsInsideOnTheBandAndItsOutsideBeyond )
{
	auto const inside = table( peaked, peakedPrime );
	auto const outside = std::make_shared<meq::ConstantProfile const>( 7.0 );
	meq::LabelPiecewiseProfile const p( inside, outside );
	BOOST_CHECK( levels( p, 0.0 ) == levels( *inside, 0.0 ) );
	BOOST_CHECK( levels( p, 1.0 ) == levels( *inside, 1.0 ) );
	BOOST_CHECK_EQUAL( p( -1e-15 ), 7.0 );
	BOOST_CHECK_EQUAL( p( 1.0 + 1e-15 ), 7.0 );
	BOOST_CHECK_THROW( meq::LabelPiecewiseProfile( nullptr, outside ), std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( aDensityThatIsNotPositiveAtALabelIsRefused )
{
	auto const t = table( []( double x ) { return x; }, []( double ) { return 1.0; } );
	BOOST_CHECK_THROW( meq::LabelExtensionProfile( t, meq::LabelExtensionKind::Density, meq::LabelExtensionOptions{} ),
	                   std::invalid_argument );
	BOOST_CHECK_NO_THROW( meq::LabelExtensionProfile( t, meq::LabelExtensionKind::Free, meq::LabelExtensionOptions{} ) );
}

BOOST_AUTO_TEST_CASE( theContinuousCurvatureIsContinuousAtTheLabelAtEveryOrder )
{
	auto const t = table( peaked, peakedPrime );
	for ( int order = 1; order <= 3; ++order )
		for ( auto kind : { meq::LabelExtensionKind::Density, meq::LabelExtensionKind::Temperature,
		                    meq::LabelExtensionKind::Free } )
		{
			meq::LabelExtensionOptions options;
			options.labelOrder = order;
			meq::LabelExtensionProfile const e( t, kind, options );
			for ( double label : { 0.0, 1.0 } )
			{
				double inside = 0.0, insideSlope = 0.0, outside = 0.0, outsideSlope = 0.0;
				t->continuousCurvature( label, inside, insideSlope );
				e.continuousCurvature( label + ( label == 0.0 ? -1e-12 : 1e-12 ), outside, outsideSlope );
				BOOST_CHECK_SMALL( outside - inside, 1e-8 );
				// And its slope is the difference of its value.
				double const x = label == 0.0 ? -0.03 : 1.03, h = 1e-6;
				double cp = 0.0, cm = 0.0, s = 0.0, dummy = 0.0;
				e.continuousCurvature( x + h, cp, dummy );
				e.continuousCurvature( x - h, cm, dummy );
				e.continuousCurvature( x, dummy, s );
				BOOST_CHECK_SMALL( s - ( cp - cm )/( 2.0*h ), 1e-5*( 1.0 + std::abs( s ) ) );
			}
		}
}

BOOST_AUTO_TEST_CASE( pastAnInactiveLabelTheTableIsReadAsItStands )
{
	auto const t = table( peaked, peakedPrime );
	meq::LabelExtensionOptions const options;
	for ( int side = 0; side < 2; ++side )
	{
		std::array<bool, 2> active{ true, true };
		active[ static_cast<std::size_t>( side ) ] = false;
		meq::LabelExtensionProfile const e( t, meq::LabelExtensionKind::Density, options, active );
		BOOST_TEST( !e.extends( side == 1 ) );
		BOOST_TEST( e.extends( side == 0 ) );
		BOOST_TEST( e.reach( side == 1 ) == 0.0 );
		BOOST_TEST( e.reach( side == 0 ) > 0.0 );
		for ( double s : { 1e-3, 0.02, 0.2 } )
		{
			double const off = side == 0 ? -s : 1.0 + s;
			BOOST_TEST( e( off ) == ( *t )( off ) );
			BOOST_TEST( e.prime( off ) == t->prime( off ) );
			BOOST_TEST( e.doublePrime( off ) == t->doublePrime( off ) );
			// and the active side is the extension still
			double const on = side == 0 ? 1.0 + s : -s;
			meq::LabelExtensionProfile const both( t, meq::LabelExtensionKind::Density, options );
			BOOST_TEST( e( on ) == both( on ) );
		}
	}
	// A density that is not positive at an INACTIVE label is not refused:
	// nothing falls from it.
	auto const valley = table( []( double x ) { return x*( 1.0 - x ); },
	                           []( double x ) { return 1.0 - 2.0*x; } );
	BOOST_CHECK_NO_THROW( meq::LabelExtensionProfile( valley, meq::LabelExtensionKind::Density, options,
	                                                  { false, false } ) );
	BOOST_CHECK_THROW( meq::LabelExtensionProfile( valley, meq::LabelExtensionKind::Density, options,
	                                               { true, false } ), std::invalid_argument );

	// The piecewise profile reads its outside past the labels it is told to.
	auto const outside = std::make_shared<meq::ConstantProfile const>( 7.0 );
	meq::LabelPiecewiseProfile const lower( t, outside, { true, false } );
	BOOST_TEST( lower( -0.1 ) == 7.0 );
	BOOST_TEST( lower( 1.1 ) == ( *t )( 1.1 ) );
}

/*
 * THE TABLE WEIGHTS PAST A LABEL ARE THE EXTENSION'S DERIVATIVES IN THE
 * TABLE: for every kind, at LabelOrder 1 and 2, at points inside the
 * extension at both labels, the value-and-slope weights, the curvature's and
 * the continuous curvature's, each summed along a direction in the table's
 * entries, against central differences of the profile rebuilt on the moved
 * table. LabelOrder 3 is refused for a table it reads.
 */
BOOST_AUTO_TEST_CASE( pastALabelTheTableWeightsAreTheExtensionsDerivatives )
{
	auto const base = std::dynamic_pointer_cast<meq::SplineProfile const>( table( peaked, peakedPrime ) );
	BOOST_TEST_REQUIRE( base != nullptr );
	std::vector<double> const entries = base->entries();
	std::vector<double> direction( entries.size() );
	for ( std::size_t i = 0; i < direction.size(); ++i )
		direction[ i ] = std::cos( 0.7*static_cast<double>( i ) + 0.3 );
	// Near a zero E'' is steep in the data: the difference's own error at a
	// step of 1e-6 is 3e-5 there, and falls as the step squared (1e-5 gives
	// 100 times it); 1e-7 holds every point well inside the tolerance.
	double const eps = 1.0e-7;
	auto moved = [ & ]( double sign )
	{
		std::vector<double> e = entries;
		for ( std::size_t i = 0; i < e.size(); ++i )
			e[ i ] += sign*eps*direction[ i ];
		return base->withEntries( e );
	};
	std::shared_ptr<meq::Profile const> const plus = moved( 1.0 ), minus = moved( -1.0 );
	for ( meq::LabelExtensionKind kind : { meq::LabelExtensionKind::Density, meq::LabelExtensionKind::Temperature,
	                                       meq::LabelExtensionKind::Free } )
		for ( int order : { 1, 2, 0 } )
		{
			meq::LabelExtensionOptions options;
			options.labelOrder = std::max( order, 1 );
			// Order "0": LabelOrder 1 under MinimumWidth, whose relaxing ramp
			// acts at both labels of the peaked table (slope widths 0.25 and
			// 0.6), with a backstop wide enough that the ramp shapes the zero.
			if ( order == 0 )
			{
				options.minimumWidth = 1.0;
				options.width = 10.0;
			}
			// The inner label's width apart from the outer's.
			options.innerWidth = 0.08;
			meq::LabelExtensionProfile const at( base, kind, options );
			meq::LabelExtensionProfile const up( plus, kind, options );
			meq::LabelExtensionProfile const down( minus, kind, options );
			for ( bool upper : { false, true } )
			{
				double const reach = std::isfinite( at.reach( upper ) ) ? at.reach( upper ) : 0.05;
				for ( double fraction : { 0.2, 0.6, 0.95, 1.3 } )
				{
					double const s = fraction*reach;
					double const psi = upper ? 1.0 + s : -s;
					auto along = [ & ]( meq::TableWeights const &w, bool sum )
					{
						double total = 0.0;
						for ( std::size_t i = 0; i < w.size(); ++i )
							total += ( sum ? w[ i ].value + w[ i ].slope : w[ i ].value )*direction[ w[ i ].entry ];
						return total;
					};
					meq::TableWeights value, slope, curvature, continuous;
					at.tableWeights( psi, *base, 1.0, 0.0, value );
					at.tableWeights( psi, *base, 0.0, 1.0, slope );
					at.curvatureWeights( psi, *base, 1.0, curvature );
					at.continuousCurvatureWeights( psi, *base, 1.0, continuous );
					double c0 = 0.0, s0 = 0.0, c1 = 0.0, s1 = 0.0;
					up.continuousCurvature( psi, c0, s0 );
					down.continuousCurvature( psi, c1, s1 );
					std::array<double, 4> const differenced = {
						( up( psi ) - down( psi ) )/( 2.0*eps ), ( up.prime( psi ) - down.prime( psi ) )/( 2.0*eps ),
						( up.doublePrime( psi ) - down.doublePrime( psi ) )/( 2.0*eps ), ( c0 - c1 )/( 2.0*eps ) };
					std::array<double, 4> const weighed = {
						along( value, true ), along( slope, true ), along( curvature, true ),
						along( continuous, true ) };
					for ( std::size_t l = 0; l < 4; ++l )
						BOOST_TEST_CONTEXT( "kind " << static_cast<int>( kind ) << ", LabelOrder " << order
						                    << ( order == 0 ? " (MinimumWidth)" : "" )
						                    << ", psi " << psi << ", level " << l )
							BOOST_TEST( weighed[ l ] == differenced[ l ], boost::test_tools::tolerance( 1.0e-6 ) );
				}
			}
		}
	meq::LabelExtensionOptions third;
	third.labelOrder = 3;
	meq::LabelExtensionProfile const at( base, meq::LabelExtensionKind::Density, third );
	meq::TableWeights w;
	BOOST_CHECK_THROW( at.tableWeights( -0.5*at.reach( false ), *base, 1.0, 0.0, w ), std::logic_error );
	std::vector<meq::SplineProfile const *> held;
	at.tables( held );
	BOOST_TEST( ( held.size() == 1u && held.front() == base.get() ) );
}

/*
 * THE MINIMUM WIDTH (SMOOTH-LABEL-EXTENSION-PLAN.md section 2): OPT-IN, AND
 * WHERE IT DOES NOT ACT THE EXTENSION IS TODAY'S TO THE BIT. The peaked
 * table falls past its labels over slope widths a = v/|v'| of 0.25 (outer,
 * v = 1, v' = -4) and 0.6 (inner, v = 1.5, v' = -2.5). At w_min = 0.2 the
 * ramp acts at neither, and every reading equals the key-off profile's
 * bits. At w_min = 1 it acts at both: the zero is the root of the closed
 * form v + s_min s + ( v' - s_min ) lambda ( 1 - e^{-s/lambda} ) - v ( s/w )^4,
 * lambda = a/2, s_min = -v/( 2 w_min - a ), found here by its own bisection;
 * the profile is C^1 at the label, never below the slope-derived one (the
 * ramp never steepens), and never negative.
 */
BOOST_AUTO_TEST_CASE( aMinimumWidthRelaxesOnlyASteeperRampAndKeepsItPositive )
{
	std::shared_ptr<meq::Profile const> const base = table( peaked, peakedPrime );
	meq::LabelExtensionOptions off;
	off.width = 10.0;
	meq::LabelExtensionProfile const today( base, meq::LabelExtensionKind::Density, off );
	meq::LabelExtensionOptions narrow = off;
	narrow.minimumWidth = 0.2;
	meq::LabelExtensionProfile const untouched( base, meq::LabelExtensionKind::Density, narrow );
	for ( int i = 1; i <= 400; ++i )
		for ( bool upper : { false, true } )
		{
			double const s = 0.002*i;
			double const psi = upper ? 1.0 + s : -s;
			double c0 = 0.0, s0 = 0.0, c1 = 0.0, s1 = 0.0;
			today.continuousCurvature( psi, c0, s0 );
			untouched.continuousCurvature( psi, c1, s1 );
			BOOST_TEST( ( today( psi ) == untouched( psi ) && today.prime( psi ) == untouched.prime( psi )
			              && today.doublePrime( psi ) == untouched.doublePrime( psi ) && c0 == c1 && s0 == s1 ),
			            "psi " << psi );
		}
	BOOST_TEST( today.reach( false ) == untouched.reach( false ) );
	BOOST_TEST( today.reach( true ) == untouched.reach( true ) );

	meq::LabelExtensionOptions wide = off;
	wide.minimumWidth = 1.0;
	meq::LabelExtensionProfile const relaxed( base, meq::LabelExtensionKind::Density, wide );
	for ( bool upper : { false, true } )
	{
		double const x = upper ? 1.0 : 0.0, sense = upper ? 1.0 : -1.0;
		double const v = peaked( x ), slope = sense*peakedPrime( x );
		double const a = -v/slope, lambda = 0.5*a, floorSlope = -v/( 2.0*wide.minimumWidth.value() - a );
		auto closed = [ & ]( double s )
		{
			return v + floorSlope*s + ( slope - floorSlope )*lambda*( 1.0 - std::exp( -s/lambda ) )
			       - v*std::pow( s/off.width, 4 );
		};
		double low = 0.0, high = 2.0;
		BOOST_TEST_REQUIRE( closed( high ) < 0.0 );
		for ( int i = 0; i < 200; ++i )
			( closed( 0.5*( low + high ) ) > 0.0 ? low : high ) = 0.5*( low + high );
		std::printf( "  MinimumWidth 1 at x = %g: slope width %g, the zero at %.12f (closed form %.12f), "
		             "without it %.6f\n", x, a, relaxed.reach( upper ), high, today.reach( upper ) );
		BOOST_TEST( relaxed.reach( upper ) == high, boost::test_tools::tolerance( 1.0e-10 ) );
		BOOST_TEST( relaxed.reach( upper ) > today.reach( upper ) );
		// C^1 at the label, from outside against the table's own.
		double const h = 1.0e-7;
		double const edge = upper ? 1.0 + h : -h;
		BOOST_TEST( relaxed( edge ) == v + slope*h, boost::test_tools::tolerance( 1.0e-9 ) );
		BOOST_TEST( relaxed.prime( edge ) == peakedPrime( x ), boost::test_tools::tolerance( 1.0e-5 ) );
		for ( int i = 1; i <= 2000; ++i )
		{
			double const s = 0.001*i;
			double const psi = upper ? 1.0 + s : -s;
			BOOST_TEST( relaxed( psi ) >= 0.0, "psi " << psi );
			BOOST_TEST( relaxed( psi ) >= today( psi ), "psi " << psi );
			if ( s >= relaxed.reach( upper ) )
				BOOST_TEST( relaxed( psi ) == 0.0, "psi " << psi );
		}
	}

	meq::LabelExtensionOptions third = wide;
	third.labelOrder = 2;
	BOOST_CHECK_THROW( meq::LabelExtensionProfile( base, meq::LabelExtensionKind::Density, third ),
	                   std::invalid_argument );
	meq::LabelExtensionOptions zero = off;
	zero.minimumWidth = 0.0;
	BOOST_CHECK_THROW( meq::LabelExtensionProfile( base, meq::LabelExtensionKind::Density, zero ),
	                   std::invalid_argument );
}
