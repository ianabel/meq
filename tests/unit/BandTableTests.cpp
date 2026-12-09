// Unit tests for a mirror's band tables, meq::bandTable() and
// meq::BandSplineProfile (MIRROR-BAND-PLAN.md MB-0): the band is the whole
// plasma, psi_N in [ 0, 1 ], and nothing is invented beyond it.
//
// What is asserted, against closed forms written out here:
//
//   * which slots a band table fills, and which must be positive;
//   * hermiteMinimum() at an interior minimum and at an end, exactly;
//   * bandTable() refuses a band whose ends are not 0 and 1, sets ends within
//     bandEdgeAbscissaTolerance to 0 and 1 exactly, and refuses a density or
//     a temperature whose Hermite cubic reaches zero anywhere on the band --
//     at a knot or between two -- while omega's sign is free;
//   * a band table's profile is a BandSplineProfile, equal to the plain
//     SplineProfile on the band to the bit, and a read beyond an end is read
//     at the end and counted, with how far it went.

#define BOOST_TEST_MODULE BandTableTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/BandTable.hpp"
#include "meq/Profiles.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
	/// A width-one band on @a x with values and derivatives.
	meq::BandProfile band( std::vector<double> x, std::vector<double> v, std::vector<double> d )
	{
		meq::BandProfile b;
		b.x = std::move( x );
		b.value = std::move( v );
		b.derivative = std::move( d );
		return b;
	}

	/// Whether calling @a f throws std::invalid_argument whose message
	/// contains @a needle.
	template <class F>
	bool refuses( F &&f, std::string const &needle )
	{
		try
		{
			f();
		}
		catch ( std::invalid_argument const &e )
		{
			return std::string( e.what() ).find( needle ) != std::string::npos;
		}
		return false;
	}
}

BOOST_AUTO_TEST_CASE( theSlotsAndTheirSigns )
{
	BOOST_TEST( meq::bandSlotIsPositive( "species.D.Density" ) );
	BOOST_TEST( meq::bandSlotIsPositive( "species.electron.Temperature" ) );
	BOOST_TEST( meq::bandSlotIsPositive( "species.D.Distribution" ) );
	BOOST_TEST( !meq::bandSlotIsPositive( "Omega" ) );
	BOOST_TEST( meq::bandSlotIsRead( "species.D.Density" ) );
	BOOST_TEST( meq::bandSlotIsRead( "Omega" ) );
	BOOST_TEST( !meq::bandSlotIsRead( "species.D.Distribution" ) );
	for ( char const *slot : { "GGPrime", "Potential", "species..Density", "Density" } )
		BOOST_TEST( refuses( [ & ] { meq::bandSlotIsPositive( slot ); }, slot ), slot );
}

/// H( s ) = 1 - 3 s + 3 s^2 on [ 0, 1 ] (f0 = f1 = 1, d0 = -3, d1 = 3) has its
/// least value 1/4 at s = 1/2; on [ 2, 4 ] the same cubic is stretched, its
/// derivatives halved. A monotone piece has its least value at an end.
BOOST_AUTO_TEST_CASE( theHermiteMinimumIsExact )
{
	BOOST_TEST( meq::hermiteMinimum( 0.0, 1.0, -3.0, 1.0, 1.0, 3.0 ) == 0.25 );
	BOOST_TEST( std::abs( meq::hermiteMinimum( 2.0, 1.0, -1.5, 4.0, 1.0, 1.5 ) - 0.25 ) <= 1.0e-15 );
	BOOST_TEST( meq::hermiteMinimum( 0.0, 2.0, 1.0, 1.0, 3.0, 1.0 ) == 2.0 );
	BOOST_TEST( meq::hermiteMinimum( 0.0, 3.0, -1.0, 1.0, 2.0, -1.0 ) == 2.0 );

	meq::BandMinimum const low = meq::bandProfileMinimum( band( { 0.0, 0.5, 1.0 }, { 2.0, 1.0, 1.0 },
	                                                            { 0.0, -1.5, 1.5 } ) );
	// The first piece falls monotonically to 1; the second is
	// 1 - 0.75 s + 0.75 s^2, least at its middle, 0.8125.
	BOOST_TEST( std::abs( low.value - 0.8125 ) <= 1.0e-15 );
	BOOST_TEST( std::abs( low.at - 0.75 ) <= 1.0e-15 );
}

BOOST_AUTO_TEST_CASE( aBandTableSpansTheWholePlasma )
{
	std::string const slot = "species.D.Density";
	// Ends within the abscissa tolerance are set to 0 and 1 exactly.
	meq::ProfileTable const t =
		meq::bandTable( band( { 0.5e-12, 0.5, 1.0 - 0.5e-12 }, { 1.0, 2.0, 1.0 }, { 0.0, 0.0, 0.0 } ), slot );
	BOOST_TEST( t.band );
	BOOST_TEST( ( t.abscissa == meq::ProfileAbscissa::PsiN ) );
	BOOST_TEST( t.knots.front().psi == 0.0 );
	BOOST_TEST( t.knots.back().psi == 1.0 );
	BOOST_TEST( t.knots[ 1 ].psi == 0.5 );
	// Ends any further off are refused, naming both: an alpha band is not a band.
	for ( double alpha : { 0.08, 1.0e-6, 3.0e-12 } )
	{
		BOOST_TEST( refuses( [ & ] { meq::bandTable( band( { alpha, 0.5, 1.0 }, { 1.0, 1.0, 1.0 }, { 0.0, 0.0, 0.0 } ), slot ); },
		                     "spans the whole plasma" ) );
		BOOST_TEST( refuses( [ & ] { meq::bandTable( band( { 0.0, 0.5, 1.0 - alpha }, { 1.0, 1.0, 1.0 }, { 0.0, 0.0, 0.0 } ), slot ); },
		                     "spans the whole plasma" ) );
	}
	meq::BandProfile wide = band( { 0.0, 1.0 }, { 1.0, 1.0, 1.0, 1.0 }, { 0.0, 0.0, 0.0, 0.0 } );
	wide.width = 2;
	BOOST_TEST( refuses( [ & ] { meq::bandTable( wide, slot ); }, "one component per knot" ) );
}

/// A DENSITY OR A TEMPERATURE IS NEVER NEGATIVE OR ZERO: refused at a knot and
/// between knots where the cubic dips (the theHermiteMinimumIsExact cubic
/// lowered by 1/4 + delta), accepted at 1/4 - delta, and omega either way.
BOOST_AUTO_TEST_CASE( aDensityOrTemperatureIsPositiveOnTheWholeBand )
{
	double const delta = 1.0e-3;
	auto dip = [ & ]( double lower )
	{
		return band( { 0.0, 1.0 }, { 1.0 - lower, 1.0 - lower }, { -3.0, 3.0 } );
	};
	for ( std::string slot : { "species.D.Density", "species.electron.Temperature", "species.D.Distribution" } )
	{
		BOOST_TEST( refuses( [ & ] { meq::bandTable( dip( 0.25 + delta ), slot ); }, "psi_N = 0.5" ), slot );
		BOOST_TEST( refuses( [ & ] { meq::bandTable( dip( 0.25 ), slot ); }, "reaches 0 at psi_N = 0.5" ), slot );
		BOOST_TEST( meq::bandTable( dip( 0.25 - delta ), slot ).knots.size() == 2u, slot );
		BOOST_TEST( refuses( [ & ] { meq::bandTable( band( { 0.0, 1.0 }, { 1.0, 0.0 }, { -1.0, 0.0 } ), slot ); },
		                     "psi_N = 1" ),
		            slot );
	}
	BOOST_TEST( meq::bandTable( dip( 2.0 ), "Omega" ).knots.size() == 2u );
}

BOOST_AUTO_TEST_CASE( aBandTablesProfileIsReadOnTheBandAlone )
{
	meq::ProfileTable table =
		meq::bandTable( band( { 0.0, 0.3, 1.0 }, { 1.0, 2.0, 0.5 }, { 0.7, -0.4, -2.0 } ), "species.D.Density" );
	std::shared_ptr<meq::Profile const> const inBand = meq::profileFromTable( table );
	table.band = false;
	std::shared_ptr<meq::Profile const> const plain = meq::profileFromTable( table );
	auto const *b = dynamic_cast<meq::BandSplineProfile const *>( inBand.get() );
	BOOST_REQUIRE( b != nullptr );
	BOOST_TEST( dynamic_cast<meq::BandSplineProfile const *>( plain.get() ) == nullptr );

	meq::BandSplineProfile::resetOutsideReads();
	// On the band, the plain spline's every value to the bit, ends included.
	for ( int i = 0; i <= 64; ++i )
	{
		double const psi = i/64.0;
		BOOST_TEST( ( *inBand )( psi ) == ( *plain )( psi ) );
		BOOST_TEST( inBand->prime( psi ) == plain->prime( psi ) );
		BOOST_TEST( inBand->doublePrime( psi ) == plain->doublePrime( psi ) );
	}
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u );
	BOOST_TEST( meq::BandSplineProfile::outsideReach() == 0.0 );

	// Beyond an end, the end's value, counted with its reach.
	BOOST_TEST( ( *inBand )( -0.25 ) == ( *plain )( 0.0 ) );
	BOOST_TEST( ( *inBand )( 1.125 ) == ( *plain )( 1.0 ) );
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 2u );
	BOOST_TEST( meq::BandSplineProfile::outsideReach() == 0.25 );

	// A re-entered band (a Newton's table update) is a band too.
	std::shared_ptr<meq::SplineProfile const> const moved = b->withEntries( b->entries() );
	BOOST_TEST( dynamic_cast<meq::BandSplineProfile const *>( moved.get() ) != nullptr );
	( *moved )( 2.0 );
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 3u );
	BOOST_TEST( meq::BandSplineProfile::outsideReach() == 1.0 );
	meq::BandSplineProfile::resetOutsideReads();
	BOOST_TEST( meq::BandSplineProfile::outsideReads() == 0u );
}
