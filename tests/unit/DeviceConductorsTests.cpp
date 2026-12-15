// THE CONDUCTORS' FIELD ON THE DEVICE (src/meq/DeviceConductors.hpp,
// ADAPTIVE-SESSION-PLAN.md AS-5): the label indicator L1 reads B at the cut
// rule's surface points, which move with the state and which no conductor
// cache holds, so the filaments' and rectangles' field is evaluated there.
//
//   * Carlson's R_F( 0, y, 1 ) and R_D( 0, y, 1 ), transcribed from Boost's
//     AGM branches, against boost::math::ellint_rf and ellint_rd TO THE BIT
//     on the host (MEQ's host C++ is built -ffp-contract=off, and the
//     transcription is Boost's operations in Boost's order), over y from
//     1e-15 to 1 and over every y the shipped mirror's twenty filaments give
//     across its domain, near-singular points beside a filament included.
//   * The field, evaluated inline on the host, against
//     meq::ConductorField::poloidalField() to the bit; and through the
//     kernel under the Device MEQ_TEST_DEVICE configures, within 16 eps of
//     |B| (the card's sqrt and division are IEEE and the file is compiled
//     without contraction, so the bound is a margin, not a measured floor).
//     A point on a filament is refused on both.

#define BOOST_TEST_MODULE DeviceConductorsTests
#include <boost/test/unit_test.hpp>

#include <boost/math/special_functions/ellint_rd.hpp>
#include <boost/math/special_functions/ellint_rf.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>

#include "mfem.hpp"

#include "meq/Coils.hpp"
#include "meq/ConductorField.hpp"
#include "meq/DeviceConductors.hpp"

#include "DeviceKernels.hpp"

namespace
{
	struct DeviceFromEnvironment
	{
		DeviceFromEnvironment()
		{
			if ( char const *const requested = std::getenv( "MEQ_TEST_DEVICE" ) )
				device = std::make_unique< mfem::Device >( requested );
		}
		std::unique_ptr< mfem::Device > device;
	};

	using Policy = boost::math::policies::policy< boost::math::policies::promote_double< false > >;

	bool sameBits( double a, double b )
	{
		return std::memcmp( &a, &b, sizeof a ) == 0;
	}

	/// examples/mirror-rotating.toml's two packs, ten filaments each, as the
	/// driver stacks them (meq::filamentStack()).
	meq::ConductorField mirrorFilaments()
	{
		meq::ConductorField field;
		for ( double const centreZ : { -1.5, 1.5 } )
		{
			meq::Coil const pack( 0.82078441790868473, centreZ, 0.035284417908684695, 0.5, 5927782.2086590333 );
			for ( meq::CurrentFilament const &f : meq::filamentStack( pack, 1, 10 ) )
				field.add( f );
		}
		return field;
	}

	/// The filaments plus two rectangles, one of them with points inside it,
	/// so the cross-section's panel split is reached.
	meq::ConductorField mixedConductors()
	{
		meq::ConductorField field = mirrorFilaments();
		field.add( meq::Coil( 0.9, 0.0, 0.05, 0.2, 1.5e5 ) );
		field.add( meq::Coil( 0.3, 2.4, 0.1, 0.1, -7.0e4 ) );
		return field;
	}

	/// The field points: the mirror's domain on a grid, points 1e-3, 1e-6
	/// and 1e-9 m from a filament, and points inside and on the edges of the
	/// first rectangle.
	void fieldPoints( meq::ConductorField const &field, std::vector< double > &radius, std::vector< double > &z )
	{
		for ( int i = 0; i < 40; ++i )
			for ( int j = 0; j < 61; ++j )
			{
				radius.push_back( 0.002 + 0.748*i/39.0 );
				z.push_back( -1.45 + 2.9*j/60.0 );
			}
		for ( std::size_t f = 0; f < field.filamentCount(); f += 3 )
			for ( double const gap : { 1e-3, 1e-6, 1e-9 } )
			{
				radius.push_back( field.filament( f ).radius() - gap );
				z.push_back( field.filament( f ).height() + 0.5*gap );
			}
		for ( double const r : { 0.85, 0.87, 0.9, 0.93, 0.95 } )
			for ( double const h : { -0.2, -0.05, 0.0, 0.11, 0.2 } )
			{
				radius.push_back( r );
				z.push_back( h );
			}
	}

	/// k'^2 as Coils.cpp's loopGeometry() forms it.
	double complementaryModulus( double radius, double z, double loopRadius, double loopHeight )
	{
		double const dz = z - loopHeight;
		double const sum = loopRadius + radius;
		double const difference = loopRadius - radius;
		double const dSquared = sum*sum + dz*dz;
		return ( difference*difference + dz*dz )/dSquared;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

// R_F( 0, y, 1 ) AND R_D( 0, y, 1 ) ARE BOOST'S, BIT FOR BIT, ON THE HOST.
BOOST_AUTO_TEST_CASE( theTranscribedCarlsonIntegralsAreBoostsToTheBit )
{
	std::vector< double > arguments;
	for ( int i = 0; i <= 600; ++i )
		arguments.push_back( std::pow( 10.0, -15.0 + 15.0*i/600.0 ) );
	arguments.push_back( std::nextafter( 1.0, 0.0 ) );
	arguments.push_back( 1.0 - 1e-9 );
	arguments.push_back( std::numeric_limits< double >::min() );
	meq::ConductorField const field = mirrorFilaments();
	std::vector< double > radius;
	std::vector< double > z;
	fieldPoints( field, radius, z );
	for ( std::size_t p = 0; p < radius.size(); ++p )
		for ( meq::CurrentFilament const &f : field.filaments() )
		{
			double const y = complementaryModulus( radius[ p ], z[ p ], f.radius(), f.height() );
			if ( y > 0.0 )
				arguments.push_back( y );
		}

	int differRF = 0;
	int differRD = 0;
	double smallest = 1.0;
	for ( double const y : arguments )
	{
		smallest = std::min( smallest, y );
		double const rf = boost::math::ellint_rf( 0.0, y, 1.0, Policy() );
		double const rd = boost::math::ellint_rd( 0.0, y, 1.0, Policy() );
		if ( !sameBits( meq::deviceCarlsonRF0( y ), rf ) )
		{
			if ( differRF++ < 5 )
				std::printf( "  R_F( 0, %.17g, 1 ): %.17g against Boost's %.17g\n", y, meq::deviceCarlsonRF0( y ), rf );
		}
		if ( !sameBits( meq::deviceCarlsonRD0( y ), rd ) )
		{
			if ( differRD++ < 5 )
				std::printf( "  R_D( 0, %.17g, 1 ): %.17g against Boost's %.17g\n", y, meq::deviceCarlsonRD0( y ), rd );
		}
	}
	std::printf( "\n  CARLSON'S R_F AND R_D AGAINST BOOST: %zu arguments, y from %.3e to 1; %d and %d differ\n",
	             arguments.size(), smallest, differRF, differRD );
	BOOST_CHECK_EQUAL( differRF, 0 );
	BOOST_CHECK_EQUAL( differRD, 0 );
}

// THE FIELD EVALUATED INLINE ON THE HOST IS meq::ConductorField's, BIT FOR BIT.
BOOST_AUTO_TEST_CASE( theTranscribedFieldIsTheConductorFieldsToTheBit )
{
	meq::ConductorField const field = mixedConductors();
	meq::DeviceConductorField device;
	device.build( field );
	// The host's view: the uploaded arrays' host copies.
	std::vector< meq::DeviceFilament > filaments;
	for ( meq::CurrentFilament const &f : field.filaments() )
		filaments.push_back( { f.radius(), f.height(), f.current() } );
	std::vector< meq::DeviceRectangle > rectangles;
	for ( std::size_t c = 0; c < field.coils().size(); ++c )
	{
		meq::Coil const &coil = field.coils().coil( c );
		rectangles.push_back( { coil.minRadius(), coil.maxRadius(), coil.zMin(), coil.zMax(), coil.currentDensity() } );
	}
	std::vector< double > abscissa;
	std::vector< double > weight;
	meq::coilQuadratureRule( field.quadratureOrder(), abscissa, weight );
	meq::ConductorFieldView view{ filaments.data(), static_cast< int >( filaments.size() ), rectangles.data(),
	                              static_cast< int >( rectangles.size() ), abscissa.data(), weight.data(),
	                              field.quadratureOrder(), field.mu0(), field.coils().mu0() };

	std::vector< double > radius;
	std::vector< double > z;
	fieldPoints( field, radius, z );
	int differ = 0;
	for ( std::size_t p = 0; p < radius.size(); ++p )
	{
		double hostR = 0.0;
		double hostZ = 0.0;
		field.poloidalField( radius[ p ], z[ p ], hostR, hostZ );
		double bR = 0.0;
		double bZ = 0.0;
		BOOST_REQUIRE( meq::deviceConductorPoloidalField( view, radius[ p ], z[ p ], bR, bZ ) );
		if ( !sameBits( bR, hostR ) || !sameBits( bZ, hostZ ) )
			if ( differ++ < 5 )
				std::printf( "  ( %.6f, %.6f ): ( %.17g, %.17g ) against ( %.17g, %.17g )\n", radius[ p ], z[ p ], bR,
				             bZ, hostR, hostZ );
	}
	std::printf( "\n  THE CONDUCTORS' FIELD, INLINE ON THE HOST: %zu points, %d differ from ConductorField's\n",
	             radius.size(), differ );
	BOOST_CHECK_EQUAL( differ, 0 );

	// On a filament: the host throws, the transcription refuses.
	meq::CurrentFilament const &on = field.filament( 4 );
	double bR = 0.0;
	double bZ = 0.0;
	BOOST_CHECK( !meq::deviceConductorPoloidalField( view, on.radius(), on.height(), bR, bZ ) );
	BOOST_CHECK( std::isnan( bR ) && std::isnan( bZ ) );
	BOOST_CHECK_THROW( field.poloidalField( on.radius(), on.height(), bR, bZ ), std::invalid_argument );
}

// THE KERNEL, AS THE CONFIGURED DEVICE COMPILES AND RUNS IT.
BOOST_AUTO_TEST_CASE( theKernelReadsTheConductorField, *meq::tests::requiresDeviceKernels() )
{
	if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
	{
		std::printf( "\n  theKernelReadsTheConductorField: SKIPPED -- no Device configured; MEQ_TEST_DEVICE=debug "
		             "or cuda runs it\n" );
		return;
	}
	meq::ConductorField const field = mixedConductors();
	meq::DeviceConductorField device;
	device.build( field );
	std::vector< double > radiusList;
	std::vector< double > zList;
	fieldPoints( field, radiusList, zList );
	int const count = static_cast< int >( radiusList.size() );
	mfem::Vector radius( count );
	mfem::Vector z( count );
	radius.UseDevice( true );
	z.UseDevice( true );
	for ( int p = 0; p < count; ++p )
	{
		radius( p ) = radiusList[ static_cast< std::size_t >( p ) ];
		z( p ) = zList[ static_cast< std::size_t >( p ) ];
	}
	mfem::Vector bR( count );
	mfem::Vector bZ( count );
	bR.UseDevice( true );
	bZ.UseDevice( true );
	BOOST_REQUIRE( meq::conductorFieldKernel( device.view(), radius, z, bR, bZ ) );
	double const *const outR = bR.HostRead();
	double const *const outZ = bZ.HostRead();

	double worst = 0.0;
	int equal = 0;
	for ( int p = 0; p < count; ++p )
	{
		double hostR = 0.0;
		double hostZ = 0.0;
		field.poloidalField( radiusList[ static_cast< std::size_t >( p ) ], zList[ static_cast< std::size_t >( p ) ],
		                     hostR, hostZ );
		double const size = std::hypot( hostR, hostZ );
		double const gap = std::hypot( outR[ p ] - hostR, outZ[ p ] - hostZ )/size;
		worst = std::max( worst, gap );
		equal += sameBits( outR[ p ], hostR ) && sameBits( outZ[ p ], hostZ ) ? 1 : 0;
	}
	double const eps = std::numeric_limits< double >::epsilon();
	std::printf( "\n  THE CONDUCTORS' FIELD THROUGH THE KERNEL: %d points, %d to the bit, worst |dB|/|B| %.3e "
	             "(%.2f eps)\n", count, equal, worst, worst/eps );
	BOOST_CHECK_LE( worst, 16.0*eps );
}
