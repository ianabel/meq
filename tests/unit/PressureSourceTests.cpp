// Unit tests for the source of an equilibrium posed by one pressure function
// P( psi_N, R, z, B ): meq::PressureSource, ANISOTROPY-PLAN.md AN-7c.
//
// What is asserted:
//
//   * at the manufactured solution, F is -R div q and 1/( 1 - Delta ) is what
//     turns q back into grad psi/R;
//   * every derivative returned is the returned value's, by difference: in
//     |q|, in psi and in either label, with the labels either way round;
//   * the flux law's slope in psi and F's in |q| are one number, which is what
//     makes the Jacobian's cross blocks transposes;
//   * with nothing anisotropic F is meq::NormalisedMHDSource's;
//   * outside the plasma, by the box's own test, there is no F and Delta is
//     zero, and the ungated read is the inside one;
//   * past the mirror limit the point says so, and carries the isotropic law
//     at B = |q| with derivatives of its own;
//   * F without a field strength is refused by name, and so is a scale;
//   * a coil-augmented source hands its plasma's pressure source over.

#define BOOST_TEST_MODULE PressureSourceTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "analytic/ManufacturedPressure.hpp"
#include "meq/Coils.hpp"
#include "meq/PressureSource.hpp"

#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

namespace
{
	using meq::FieldStrength;
	using meq::PressureFunction;
	using meq::PressurePoint;
	using meq::PressureSource;
	using meq::PressureValue;
	using meq::tests::ManufacturedPressure;

	/// The derivative of @a f at @a x, of fourth order.
	double slope( std::function<double( double )> const &f, double x, double step )
	{
		return ( 8.0*( f( x + step ) - f( x - step ) ) - ( f( x + 2.0*step ) - f( x - 2.0*step ) ) )/( 12.0*step );
	}

	void checkSlope( double claimed, double measured, double scale, char const *what )
	{
		BOOST_TEST( std::abs( claimed - measured ) < 1.0e-9*scale, what << ": " << claimed << " against " << measured );
	}

	std::shared_ptr<ManufacturedPressure const> pressure( double strength, double inner = 0.1, double outer = 1.0,
	                                                      double mu0 = 1.0 )
	{
		return std::make_shared<ManufacturedPressure const>( strength, inner, outer, mu0 );
	}

	/// P = a( psi_N ), no B in it.
	class IsotropicPressure : public PressureFunction
	{
		public:
			PressureValue at( double n, double, double, double ) const override
			{
				PressureValue out;
				out.value = 3.0e4*( 1.0 - n )*( 1.0 - n );
				out.byPsi = -6.0e4*( 1.0 - n );
				out.psiPsi = 6.0e4;
				return out;
			}

			FieldStrength fieldStrength( double n, double r, double z, double flux, double ) const override
			{
				FieldStrength out;
				out.field = flux;
				out.byFlux = 1.0;
				out.stiffness = 1.0;
				out.found = true;
				out.pressure = at( n, r, z, flux );
				return out;
			}
	};

	/// A DG pressure: P' twice as large above psi_N = 1/2, and with more of B
	/// in it.
	class JumpingPressure : public PressureFunction
	{
		public:
			PressureValue at( double n, double, double, double b ) const override
			{
				double const more = n < 0.5 ? 1.0 : 2.0;
				PressureValue out;
				out.value = 1.0e4*more*n + 1.0e3*more*b*b;
				out.byPsi = 1.0e4*more;
				out.byField = 2.0e3*more*b;
				out.fieldField = 2.0e3*more;
				return out;
			}

			PressureValue withSlopes( double n, double r, double z, double b, meq::PressureSlopes &slopes ) const override
			{
				slopes = {};
				return at( n, r, z, b );
			}

			FieldStrength fieldStrength( double, double, double, double, double ) const override { return {}; }

			std::vector<double> jumps() const override { return { 0.5 }; }
	};

	/// f' for f = 3e4 Psi^2: IsotropicPressure's dp/dPsi, Psi = 1 - psi_N.
	class LinearProfile : public meq::Profile
	{
		public:
			double operator()( double psi ) const override { return 6.0e4*psi; }
			double prime( double ) const override { return 6.0e4; }
			double doublePrime( double ) const override { return 0.0; }
	};
}

BOOST_AUTO_TEST_CASE( theManufacturedSolutionSolvesItsEquation )
{
	for ( double const strength : { -0.25, 0.25 } )
	{
		auto const function = pressure( strength );
		PressureSource const source( function, function->inner(), function->outer(), 1.0 );
		for ( double const r : { 0.65, 0.9, 1.15 } )
			for ( double const z : { -0.4, 0.1, 0.45 } )
			{
				auto const q = [ & ]( double x, double y )
				{
					std::array<double, 2> out{};
					function->flux( x, y, out[ 0 ], out[ 1 ] );
					return out;
				};
				double const divergence = slope( [ & ]( double x ) { return q( x, z )[ 0 ]; }, r, 1.0e-3 )
				                          + slope( [ & ]( double y ) { return q( r, y )[ 1 ]; }, z, 1.0e-3 );
				ManufacturedPressure::Solution const s = ManufacturedPressure::solution( r, z );
				std::array<double, 2> const flux = q( r, z );
				PressurePoint const at = source.evaluate( r, z, s.psi, std::hypot( flux[ 0 ], flux[ 1 ] ) );
				BOOST_TEST_REQUIRE( at.found );
				BOOST_TEST( std::abs( at.source + r*divergence ) < 1.0e-9, "F " << at.source << " against " << -r*divergence );
				BOOST_TEST( std::abs( at.weight*flux[ 0 ] - s.byR/r ) < 1.0e-13 );
				BOOST_TEST( std::abs( at.weight*flux[ 1 ] - s.byZ/r ) < 1.0e-13 );
				BOOST_TEST( std::abs( at.field - std::hypot( s.byR, s.byZ )/r ) < 1.0e-13 );
				BOOST_TEST( ( strength > 0.0 ? at.weight < 1.0 : at.weight > 1.0 ) );
			}
	}
}

BOOST_AUTO_TEST_CASE( everyDerivativeIsTheValuesOwn )
{
	double const r = 0.9, z = 0.3, flux = 1.4;
	for ( double const strength : { -0.25, 0.25 } )
		for ( std::array<double, 2> const labels : { std::array<double, 2>{ 0.1, 1.0 }, std::array<double, 2>{ 0.9, 0.2 } } )
		{
			// The labels the source carries are not the ones the function was
			// made at: nothing here rests on the solution.
			PressureSource source( pressure( strength ), labels[ 0 ], labels[ 1 ], 1.0 );
			double const psi = 0.55;
			PressurePoint const at = source.evaluate( r, z, psi, flux );
			auto const read = [ & ]( double PressurePoint::*member, char which, double x )
			{
				PressureSource moved( pressure( strength ), which == 'a' ? x : labels[ 0 ], which == 'b' ? x : labels[ 1 ], 1.0 );
				return moved.evaluate( r, z, which == 'p' ? x : psi, which == 'q' ? x : flux ).*member;
			};
			auto const check = [ & ]( double PressurePoint::*value, char which, double x, double claimed, char const *what )
			{
				checkSlope( claimed, slope( [ & ]( double y ) { return read( value, which, y ); }, x, 1.0e-3 ), 10.0, what );
			};
			check( &PressurePoint::weight, 'q', flux, at.weightByFlux, "weight in |q|" );
			check( &PressurePoint::weight, 'p', psi, at.weightByPsi, "weight in psi" );
			check( &PressurePoint::weight, 'a', labels[ 0 ], at.weightByAxis, "weight in the inner label" );
			check( &PressurePoint::weight, 'b', labels[ 1 ], at.weightByBoundary, "weight in the outer label" );
			check( &PressurePoint::source, 'q', flux, at.sourceByFlux, "F in |q|" );
			check( &PressurePoint::source, 'p', psi, at.sourceByPsi, "F in psi" );
			check( &PressurePoint::source, 'a', labels[ 0 ], at.sourceByAxis, "F in the inner label" );
			check( &PressurePoint::source, 'b', labels[ 1 ], at.sourceByBoundary, "F in the outer label" );

			// The flux row's slope in psi is R w_psi u and the potential row's
			// in u is -F_|q| u/( R |q| ).
			BOOST_TEST( std::abs( r*at.weightByPsi*flux - at.sourceByFlux/r ) < 1.0e-14 );
		}
}

BOOST_AUTO_TEST_CASE( withNothingAnisotropicItIsTheMHDSource )
{
	PressureSource source( std::make_shared<IsotropicPressure const>(), 0.3, 1.1 );
	meq::NormalisedMHDSource mhd( std::make_shared<LinearProfile const>(), std::make_shared<meq::ConstantProfile const>( 0.0 ), 1.0 );
	mhd.setNormalisation( 0.3, 1.1 );
	for ( double const psi : { 0.35, 0.7, 1.05 } )
	{
		PressurePoint const at = source.evaluate( 0.8, 0.1, psi, 1.3 );
		double axis = 0.0, boundary = 0.0;
		BOOST_TEST_REQUIRE( mhd.normalisationDerivatives( 0.8, 0.1, psi, axis, boundary ) );
		double const f = mhd.f( 0.8, 0.1, psi );
		BOOST_TEST( std::abs( at.source - f ) < 1.0e-14*std::abs( f ) );
		BOOST_TEST( std::abs( at.sourceByPsi - mhd.dFdPsi( 0.8, 0.1, psi ) ) < 1.0e-14 );
		BOOST_TEST( std::abs( at.sourceByAxis - axis ) < 1.0e-14 );
		BOOST_TEST( std::abs( at.sourceByBoundary - boundary ) < 1.0e-14 );
		BOOST_TEST( at.weight == 1.0 );
		BOOST_TEST( at.weightByFlux == 0.0 );
		BOOST_TEST( at.weightByPsi == 0.0 );
		BOOST_TEST( at.sourceByFlux == 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( outsideThePlasmaThereIsNoneOfIt )
{
	PressureSource source( pressure( 0.25 ), 0.1, 1.0, 1.0 );
	source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 0.4 );
	struct Where { double z, psi; bool inside; };
	for ( Where const w : { Where{ 0.1, 0.5, true }, Where{ 0.1, 0.05, false }, Where{ 0.1, 1.05, false }, Where{ 0.45, 0.5, false } } )
	{
		PressurePoint const at = source.evaluate( 0.9, w.z, w.psi, 1.4 );
		PressurePoint const ungated = source.evaluateInside( 0.9, w.z, w.psi, 1.4 );
		BOOST_TEST( at.plasma == w.inside );
		BOOST_TEST( ungated.plasma );
		BOOST_TEST( ungated.source != 0.0 );
		BOOST_TEST( ungated.weight != 1.0 );
		if ( w.inside )
		{
			BOOST_TEST( at.source == ungated.source );
			BOOST_TEST( at.weight == ungated.weight );
			continue;
		}
		BOOST_TEST( at.weight == 1.0 );
		BOOST_TEST( at.field == 1.4 );
		BOOST_TEST( at.found );
		for ( double const none : { at.source, at.sourceByFlux, at.sourceByPsi, at.sourceByAxis, at.sourceByBoundary, at.weightByFlux,
		                            at.weightByPsi, at.weightByAxis, at.weightByBoundary } )
			BOOST_TEST( none == 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( pastTheMirrorLimitThePointSaysSo )
{
	auto const function = pressure( 0.25 );
	PressureSource const source( function, 0.1, 1.0, 1.0 );
	double const r = 0.9, z = 0.3, psi = 0.55;
	// c = 0.25( 1 + 0.4 N + 0.3 N^2 + 0.2 R z ) at N = 1/2: |q| = B + c/B is
	// least, 2 sqrt( c ), at B = sqrt( c ), where Delta = -1.
	double const least = 2.0*std::sqrt( 0.25*( 1.275 + 0.2*r*z ) );
	BOOST_TEST( source.evaluate( r, z, psi, least*( 1.0 + 1.0e-12 ) ).found );
	// Held there below it, so that the law runs on through the limit.
	PressurePoint const above = source.evaluate( r, z, psi, least*( 1.0 + 1.0e-12 ) );
	for ( double const flux : { least*( 1.0 - 1.0e-12 ), 0.5*least, 0.0 } )
	{
		PressurePoint const at = source.evaluate( r, z, psi, flux );
		BOOST_TEST( !at.found );
		BOOST_TEST( at.plasma );
		BOOST_TEST( std::abs( at.field - 0.5*least ) < 1.0e-14 );
		BOOST_TEST( std::abs( at.weight - 0.5 ) < 1.0e-14 );
		BOOST_TEST( std::abs( at.weight - above.weight ) < 1.0e-5 );
		BOOST_TEST( std::abs( at.source - above.source ) < 1.0e-5 );
		BOOST_TEST( at.weightByFlux == 0.0 );
		BOOST_TEST( at.weightByPsi == 0.0 );
		BOOST_TEST( at.weightByAxis == 0.0 );
		BOOST_TEST( at.sourceByFlux == 0.0 );
	}
}

/// At a B given outright Delta is the one its own |q| has.
BOOST_AUTO_TEST_CASE( deltaAtAFieldIsTheOneItsFluxHas )
{
	for ( double const strength : { -0.25, 0.25 } )
	{
		PressureSource const source( pressure( strength ), 0.1, 1.0, 1.0 );
		double const r = 0.9, z = 0.3, psi = 0.55, field = 1.4;
		double const delta = source.deltaAtField( r, z, psi, field );
		BOOST_TEST( std::abs( delta ) > 0.05 );
		PressurePoint const at = source.evaluate( r, z, psi, ( 1.0 - delta )*field );
		BOOST_TEST( std::abs( at.field - field ) < 1.0e-13 );
		BOOST_TEST( std::abs( at.weight*( 1.0 - delta ) - 1.0 ) < 1.0e-13 );
	}
	// Past the firehose limit, and at no field, there is none to give.
	PressureSource const source( pressure( -0.25 ), 0.1, 1.0, 1.0 );
	BOOST_TEST( source.deltaAtField( 0.9, 0.3, 0.55, 0.3 ) == 0.0 );
	BOOST_TEST( source.deltaAtField( 0.9, 0.3, 0.55, 0.0 ) == 0.0 );
	PressureSource gated( pressure( -0.25 ), 0.1, 1.0, 1.0 );
	gated.setPlasmaSupport( true );
	BOOST_TEST( gated.deltaAtField( 0.9, 0.3, 1.2, 1.4 ) == 0.0 );
}

BOOST_AUTO_TEST_CASE( whatItCannotAnswerIsRefused )
{
	auto const names = []( char const *what )
	{
		return [ what ]( std::exception const &e ) { return std::string( e.what() ).find( what ) != std::string::npos; };
	};
	PressureSource source( pressure( 0.25 ), 0.1, 1.0, 1.0 );
	BOOST_CHECK_EXCEPTION( source.f( 0.9, 0.1, 0.5 ), std::logic_error, names( "reads B" ) );
	BOOST_CHECK_EXCEPTION( source.dFdPsi( 0.9, 0.1, 0.5 ), std::logic_error, names( "reads B" ) );
	source.setCurrentScale( 1.0 );
	BOOST_CHECK_EXCEPTION( source.setCurrentScale( 1.5 ), std::logic_error, names( "scale" ) );
	BOOST_CHECK_EXCEPTION( source.setNormalisation( 0.5, 0.5 ), std::invalid_argument, names( "differ" ) );
	BOOST_CHECK_EXCEPTION( source.setNormalisation( std::numeric_limits<double>::quiet_NaN(), 0.5 ), std::invalid_argument, names( "finite" ) );
	BOOST_CHECK_EXCEPTION( PressureSource( nullptr, 0.1, 1.0 ), std::invalid_argument, names( "null" ) );
	BOOST_CHECK_EXCEPTION( PressureSource( pressure( 0.25 ), 0.1, 1.0, 0.0 ), std::invalid_argument, names( "mu0" ) );
}

BOOST_AUTO_TEST_CASE( aCoilAugmentedSourceHandsItOver )
{
	auto const plasma = std::make_shared<PressureSource>( pressure( 0.25 ), 0.1, 1.0, 1.0 );
	auto const coils = std::make_shared<meq::CoilSet>();
	meq::CoilAugmentedNormalisedSource const wrapped( plasma, coils );
	BOOST_TEST( wrapped.pressureSource() == plasma.get() );
	BOOST_TEST( plasma->pressureSource() == plasma.get() );
	meq::NormalisedMHDSource const mhd( std::make_shared<LinearProfile const>(), std::make_shared<meq::ConstantProfile const>( 0.0 ), 1.0 );
	BOOST_TEST( mhd.pressureSource() == nullptr );
}

/*
 * ON A JUMP THE LAW IS ITS TWO SIDES' MEAN: which side a node there is on is
 * the last bit of its psi, so atField() is one side or the other and
 * meanAtField() the same from both; off the jump it is atField() to the bit.
 */
BOOST_AUTO_TEST_CASE( onAJumpTheLawIsTheMeanOfItsSides )
{
	double const inner = 0.3, outer = -0.4, span = outer - inner, r = 0.7, z = 0.2, b = 1.5;
	PressureSource const source( std::make_shared<JumpingPressure const>(), inner, outer, 0.01 );
	double const jump = inner + 0.5*span;
	meq::PressureAtField const below = source.atField( r, z, jump - 1.0e-3*span, b ), above = source.atField( r, z, jump + 1.0e-3*span, b );
	BOOST_TEST( std::abs( above.source/below.source - 2.0 ) < 1.0e-12 );
	for ( double const off : { -1.0e-14, 0.0, 1.0e-14 } )
	{
		meq::PressureAtField const mean = source.meanAtField( r, z, jump + off*span, b );
		BOOST_TEST( std::abs( mean.source/below.source - 1.5 ) < 1.0e-12 );
		BOOST_TEST( std::abs( mean.sourceByRadius/below.sourceByRadius - 1.5 ) < 1.0e-12 );
		BOOST_TEST( std::abs( ( 1.0 - mean.tension )/( 1.0 - below.tension ) - 1.5 ) < 1.0e-12 );
	}
	for ( double const off : { -1.0e-6, 1.0e-6 } )
	{
		meq::PressureAtField const one = source.meanAtField( r, z, jump + off*span, b ), other = source.atField( r, z, jump + off*span, b );
		BOOST_TEST( one.source == other.source );
		BOOST_TEST( one.tension == other.tension );
	}
}
