#define BOOST_TEST_MODULE ClosureTableTests
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "meq/ClosureTable.hpp"

/*
 * meq::ClosureTable (ANISOTROPY-PLAN.md AN-6e), the closure's Delta_p and
 * source bracket as MEQ reads them. A not-a-knot bicubic reproduces every
 * polynomial of degree three in each variable, at every derivative, on any
 * knots: which pins the interpolant, its end rows and its derivatives at once.
 */
namespace
{
	double cubic( double x, double z )
	{
		return ( 1.0 - 2.0*x + 3.0*x*x - 1.5*x*x*x )*( 0.7 + z - 0.4*z*z + 0.3*z*z*z );
	}
	double cubicPsi( double x, double z )
	{
		return ( -2.0 + 6.0*x - 4.5*x*x )*( 0.7 + z - 0.4*z*z + 0.3*z*z*z );
	}
	double cubicPsiPsi( double x, double z )
	{
		return ( 6.0 - 9.0*x )*( 0.7 + z - 0.4*z*z + 0.3*z*z*z );
	}
	double cubicZ( double x, double z )
	{
		return ( 1.0 - 2.0*x + 3.0*x*x - 1.5*x*x*x )*( 1.0 - 0.8*z + 0.9*z*z );
	}

	/// Uneven knots, so that a rule for equal ones is caught.
	std::vector<double> fluxKnots( int cells )
	{
		std::vector<double> x;
		for ( int i = 0; i <= cells; ++i )
		{
			double const t = static_cast<double>( i )/cells;
			x.push_back( t + 0.3*t*( 1.0 - t ) );
		}
		return x;
	}
	std::vector<double> axialKnots( int cells )
	{
		std::vector<double> z;
		for ( int j = 0; j <= cells; ++j )
			z.push_back( 1.5*std::pow( static_cast<double>( j )/cells, 2.0 ) );
		return z;
	}

	std::vector<double> sample( std::vector<double> const &x, std::vector<double> const &z,
	                            std::function<double( double, double )> const &f )
	{
		std::vector<double> values;
		for ( double a : x )
			for ( double b : z )
				values.push_back( f( a, b ) );
		return values;
	}

	meq::ClosureTable tableOf( int cells, std::function<double( double, double )> const &f )
	{
		std::vector<double> const x = fluxKnots( cells ), z = axialKnots( cells );
		return meq::ClosureTable( x, z, sample( x, z, f ) );
	}
}

BOOST_AUTO_TEST_CASE( aBicubicIsReproducedWithItsDerivativesOnBothSidesOfZZero )
{
	for ( int cells : { 3, 4, 9 } )
	{
		meq::ClosureTable const table = tableOf( cells, cubic );
		for ( double x : { 0.0, 0.013, 0.31, 0.5, 0.77, 1.0 } )
			for ( double z : { 0.0, 0.004, 0.3, 1.1, 1.5 } )
				for ( double side : { 1.0, -1.0 } )
				{
					meq::ClosureTable::Point const p = table.at( x, side*z );
					BOOST_TEST_CONTEXT( cells << " cells, Psi = " << x << ", z = " << side*z )
					{
						BOOST_TEST( std::fabs( p.value - cubic( x, z ) ) < 1.0e-12 );
						BOOST_TEST( std::fabs( p.slope - cubicPsi( x, z ) ) < 1.0e-11 );
						BOOST_TEST( std::fabs( p.curvature - cubicPsiPsi( x, z ) ) < 1.0e-9 );
						double const sign = z > 0.0 ? side : 1.0;
						BOOST_TEST( std::fabs( p.axialSlope - sign*cubicZ( x, z ) ) < 1.0e-9 );
					}
				}
	}
}

/// A function that is no cubic: fourth order, C^2 across a knot.
BOOST_AUTO_TEST_CASE( theSplineIsFourthOrderAndItsCurvatureIsContinuous )
{
	auto const wave = []( double x, double z ) { return std::sin( 5.0*x )*std::exp( -2.0*z ); };
	auto const error = [ & ]( int cells )
	{
		meq::ClosureTable const table = tableOf( cells, wave );
		double worst = 0.0;
		for ( int i = 0; i <= 97; ++i )
			for ( int j = 0; j <= 89; ++j )
			{
				double const x = i/97.0, z = 1.5*j/89.0;
				worst = std::max( worst, std::fabs( table.at( x, z ).value - wave( x, z ) ) );
			}
		return worst;
	};
	double const coarse = error( 32 ), fine = error( 64 );
	BOOST_TEST( std::log2( coarse/fine ) > 3.7, "order " << std::log2( coarse/fine ) );

	meq::ClosureTable const table = tableOf( 16, wave );
	double const knot = fluxKnots( 16 )[ 7 ];
	double const before = table.at( knot - 1.0e-9, 0.4 ).curvature, after = table.at( knot + 1.0e-9, 0.4 ).curvature;
	BOOST_TEST( std::fabs( before - after ) < 1.0e-5*std::fabs( before ) );
}

BOOST_AUTO_TEST_CASE( outsideItsKnotsTheTableIsHeldInPsiAndZeroInZ )
{
	meq::ClosureTable const table = tableOf( 6, cubic );
	for ( double x : { -0.2, 1.3 } )
	{
		meq::ClosureTable::Point const p = table.at( x, 0.3 );
		BOOST_TEST( p.value == table.at( x < 0.0 ? 0.0 : 1.0, 0.3 ).value );
		BOOST_TEST( p.slope == 0.0 );
		BOOST_TEST( p.curvature == 0.0 );
	}
	for ( double z : { 1.6, -1.6 } )
	{
		BOOST_TEST( table.at( 0.5, z ).value == 0.0 );
		BOOST_TEST( table.at( 0.5, z ).axialSlope == 0.0 );
	}
	BOOST_TEST( table.axialEdge() == 1.5 );
	BOOST_TEST( table.psiRange().second == 1.0 );
}

BOOST_AUTO_TEST_CASE( theFileIsTheTable )
{
	std::vector<double> const x = fluxKnots( 5 ), z = axialKnots( 4 );
	std::vector<double> const values = sample( x, z, cubic );
	std::ostringstream out;
	out.precision( 17 );
	out << "# a comment\n" << x.size() << " " << z.size() << "\n";
	for ( std::vector<double> const *block : { &x, &z, &values } )
	{
		for ( double v : *block )
			out << v << " ";
		out << "\n";
	}
	std::istringstream in( out.str() );
	meq::ClosureTable const read = meq::ClosureTable::fromStream( in );
	meq::ClosureTable const built( x, z, values );
	BOOST_TEST( read.at( 0.37, -0.6 ).value == built.at( 0.37, -0.6 ).value );
	BOOST_TEST( read.at( 0.37, -0.6 ).slope == built.at( 0.37, -0.6 ).slope );

	std::istringstream shorter( out.str().substr( 0, out.str().size() - 30 ) );
	BOOST_CHECK_THROW( meq::ClosureTable::fromStream( shorter ), std::runtime_error );
	std::istringstream longer( out.str() + " 1.0" );
	BOOST_CHECK_THROW( meq::ClosureTable::fromStream( longer ), std::runtime_error );
	std::istringstream empty( "# nothing\n" );
	BOOST_CHECK_THROW( meq::ClosureTable::fromStream( empty ), std::runtime_error );
	BOOST_CHECK_THROW( meq::ClosureTable::fromFile( "no-such-table.dat" ), std::runtime_error );
}

BOOST_AUTO_TEST_CASE( whatIsNoTableIsRefused )
{
	std::vector<double> const x = fluxKnots( 4 ), z = axialKnots( 4 );
	std::vector<double> const values = sample( x, z, cubic );
	std::vector<double> broken = values;
	broken[ 3 ] = std::nan( "" );
	std::vector<double> lifted = z;
	lifted[ 0 ] = 1.0e-3;
	std::vector<double> repeated = x;
	repeated[ 2 ] = repeated[ 1 ];
	BOOST_CHECK_THROW( meq::ClosureTable( x, z, broken ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ClosureTable( x, lifted, values ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ClosureTable( repeated, z, values ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ClosureTable( x, z, std::vector<double>( 3, 1.0 ) ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::ClosureTable( { 0.0, 0.5, 1.0 }, z, std::vector<double>( 15, 1.0 ) ), std::invalid_argument );
}

/// The anisotropy is the table's, times its fraction, inside the labels alone.
BOOST_AUTO_TEST_CASE( theAnisotropyIsTheTableInsideTheLabels )
{
	auto const table = std::make_shared<meq::ClosureTable const>( tableOf( 9, cubic ) );
	meq::TabulatedFieldAnisotropy const half( table, 0.5 );
	BOOST_TEST( ( half.argument() == meq::Anisotropy::Argument::NormalisedFlux ) );
	BOOST_TEST( half.pressure( 0.2, -0.4, 0.3 ) == 0.5*table->at( 0.3, 0.4 ).value );
	BOOST_TEST( half.dPressureDPsi( 0.2, 0.4, 0.3 ) == 0.5*table->at( 0.3, 0.4 ).slope );
	for ( double x : { 0.0, 1.0, -0.1, 1.1 } )
	{
		BOOST_TEST( half.pressure( 0.2, 0.4, x ) == 0.0 );
		BOOST_TEST( half.dPressureDPsi( 0.2, 0.4, x ) == 0.0 );
	}
	BOOST_TEST( half.pressure( 0.2, 1.6, 0.3 ) == 0.0 );
	BOOST_CHECK_THROW( meq::TabulatedFieldAnisotropy( nullptr ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::TabulatedFieldAnisotropy( table, std::nan( "" ) ), std::invalid_argument );
}

namespace
{
	/// The central difference of f over 2 step.
	template <typename F>
	double slopeOf( F const &f, double at, double step = 1.0e-5 )
	{
		return ( f( at + step ) - f( at - step ) )/( 2.0*step );
	}

	/// Two anisotropies of ( psi, z ), one a Delta and one a numerator, with
	/// slopes a test can difference.
	meq::AnisotropyPoint pointOf( bool readsField, double sign, double radius, double z, double psi )
	{
		meq::AnisotropyPoint p;
		p.readsField = readsField;
		double const size = sign*( readsField ? 0.12 : 0.3 );
		p.value = size*std::sin( psi )*std::exp( -z*z )*( 1.0 + radius );
		p.byPsi = size*std::cos( psi )*std::exp( -z*z )*( 1.0 + radius );
		p.byZ = -2.0*z*p.value;
		p.byRadius = p.value/( 1.0 + radius );
		return p;
	}
}

/// Both anisotropies' slopes in the place, against their own differences.
BOOST_AUTO_TEST_CASE( theAnisotropiesSlopesInThePlaceAreTheirDifferences )
{
	auto const table = std::make_shared<meq::ClosureTable const>( tableOf( 9, cubic ) );
	meq::TabulatedFieldAnisotropy const half( table, 0.5 );
	std::vector<meq::Knot> f, h;
	for ( double x : { 0.0, 0.4, 1.0 } )
		f.push_back( { x, x*( 1.0 - x ), 1.0 - 2.0*x } );
	for ( double z : { -1.0, 0.1, 1.0 } )
		h.push_back( { z, 1.0 - z*z, -2.0*z } );
	meq::SeparableAnisotropy const separable( -0.3, meq::SplineProfile( f ), meq::SplineProfile( h ) );
	for ( double z : { 0.4, -0.7 } )
	{
		meq::AnisotropySlopes const tabulated = half.positionSlopes( 0.2, z, 0.3 );
		BOOST_TEST( tabulated.byRadius == 0.0 );
		BOOST_TEST( tabulated.byZ == slopeOf( [ & ]( double at ) { return half.pressure( 0.2, at, 0.3 ); }, z ),
		            boost::test_tools::tolerance( 1.0e-7 ) );
		meq::AnisotropySlopes const product = separable.positionSlopes( 0.2, z, 0.3 );
		BOOST_TEST( product.byRadius == 0.0 );
		BOOST_TEST( product.byZ == slopeOf( [ & ]( double at ) { return separable.delta( 0.2, at, 0.3 ); }, z ),
		            boost::test_tools::tolerance( 1.0e-7 ) );
	}
	for ( meq::Anisotropy const *one : { static_cast<meq::Anisotropy const *>( &half ),
	                                     static_cast<meq::Anisotropy const *>( &separable ) } )
	{
		BOOST_TEST( one->positionSlopes( 0.2, 0.4, 1.1 ).byZ == 0.0 );
		BOOST_TEST( one->positionSlopes( 0.2, 1.6, 0.3 ).byZ == 0.0 );
	}
}

/// B FROM |q| AND BACK: |q| = ( 1 - Delta ) B, whichever Delta is given, and
/// both maps' slopes against their own differences.
BOOST_AUTO_TEST_CASE( theFieldAtAFluxAndTheAnisotropyAtAFieldAreOneRelation )
{
	double const radius = 0.3, z = 0.45, psi = 0.8, flux = 1.3;
	auto const close = boost::test_tools::tolerance( 1.0e-7 );
	for ( bool const readsField : { false, true } )
		for ( double const sign : { 1.0, -1.0 } )
		{
			auto field = [ & ]( double r, double zz, double p, double q )
			{ return meq::fieldAtFlux( pointOf( readsField, sign, r, zz, p ), q ); };
			auto delta = [ & ]( double r, double zz, double p, double b )
			{ return meq::anisotropyAtField( pointOf( readsField, sign, r, zz, p ), b ); };
			meq::FieldAtFlux const b = field( radius, z, psi, flux );
			meq::AnisotropyAtField const d = delta( radius, z, psi, b.field );
			BOOST_TEST( b.found );
			BOOST_TEST( std::abs( d.delta ) > 0.01 );
			BOOST_TEST( ( 1.0 - d.delta )*b.field == flux, boost::test_tools::tolerance( 1.0e-14 ) );
			BOOST_TEST( meq::anisotropyAtFlux( pointOf( readsField, sign, radius, z, psi ), flux ) == d.delta,
			            boost::test_tools::tolerance( 1.0e-13 ) );
			BOOST_TEST( b.byFlux == slopeOf( [ & ]( double q ) { return field( radius, z, psi, q ).field; }, flux ), close );
			BOOST_TEST( b.byPsi == slopeOf( [ & ]( double p ) { return field( radius, z, p, flux ).field; }, psi ), close );
			BOOST_TEST( b.byRadius == slopeOf( [ & ]( double r ) { return field( r, z, psi, flux ).field; }, radius ), close );
			BOOST_TEST( b.byZ == slopeOf( [ & ]( double at ) { return field( radius, at, psi, flux ).field; }, z ), close );
			BOOST_TEST( d.byPsi == slopeOf( [ & ]( double p ) { return delta( radius, z, p, 1.1 ).delta; }, psi )
			            *( readsField ? 1.21/( b.field*b.field ) : 1.0 ), close );
			BOOST_TEST( d.byRadius == slopeOf( [ & ]( double r ) { return delta( r, z, psi, b.field ).delta; }, radius ), close );
			BOOST_TEST( d.byZ == slopeOf( [ & ]( double at ) { return delta( radius, at, psi, b.field ).delta; }, z ), close );
			if ( readsField )
				BOOST_TEST( d.byField == slopeOf( [ & ]( double at ) { return delta( radius, z, psi, at ).delta; }, b.field ), close );
			else
				BOOST_TEST( d.byField == 0.0 );
		}
	// Past the fold there is no B, and nothing where there is no plasma.
	meq::AnisotropyPoint deep;
	deep.readsField = true;
	deep.value = -0.5;
	BOOST_TEST( !meq::fieldAtFlux( deep, 1.0 ).found );
	BOOST_TEST( meq::fieldAtFlux( meq::AnisotropyPoint{}, flux ).field == flux );
}
