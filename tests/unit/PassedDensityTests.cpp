// Unit tests for the density of what has got to a place from the midplane:
// meq::PassedDensity, ANISOTROPY-PLAN.md AN-7.
//
// The ions' potential energy peaks inside the line and the electrons' does not.
// What is asserted:
//
//   * at the lines' own nodes the density is the moment of f_s above every
//     place passed, and far under the pressure's own, which counts what is held
//     on the other side of the peak;
//   * between nodes, in z and across surfaces, it converges to that;
//   * its slopes are its own, by difference;
//   * short of the peak, and everywhere for a species without one, it is the
//     pressure's own to the bit, and so is a Maxwellian stated as one;
//   * the two sides of a symmetric line are one another's, and of one that is
//     not are their own;
//   * one thread and four make the same table to the bit;
//   * lines it cannot read are refused.

#define BOOST_TEST_MODULE PassedDensityTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/PassedDensity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace
{
	using meq::DensityReading;
	using meq::DistributionCell;
	using meq::DistributionPressure;
	using meq::DistributionSurface;
	using meq::HeldPlasma;
	using meq::HeldSpecies;
	using meq::PassedDensity;
	using meq::PassedLine;
	using meq::PassedPlace;
	using meq::TransportCells;

	double constexpr edge = 1.5, pi = std::numbers::pi;

	// The line at psi_N: R falls and B rises to the throat, and phi peaks
	// at | z | = 0.9 + skew z/10.
	double fieldAt( double x, double z ) { return ( 1.0 + 0.1*x )*( 1.0 + 0.9*( 1.0 - std::cos( pi*z/edge ) ) ); }
	double radiusAt( double x, double z ) { return 0.5*std::sqrt( ( 1.0 + x )/fieldAt( x, z ) ); }
	double potentialAt( double x, double z, double skew )
	{
		double const y = z/( 0.9 + 0.1*skew*z );
		return ( 1.0 - 0.3*x )*y*y*std::exp( 1.0 - y*y );
	}

	/// A loss-cone-like f_s, zero at the top of its cells:
	/// ( 1 - E/top )^2 ( 1 + 0.2 mu ), a cubic.
	DistributionSurface surface( double mass, double x )
	{
		double const top = 2.5;
		std::vector<DistributionCell> const cells = { { 0.0, 1.5, -0.5, 0.55, top, top, false }, { 1.5, 30.0/7.0, 0.55, top, top, top, false } };
		std::vector<double> const nodes = meq::distributionNodes( 3 );
		std::vector<double> value, slope;
		for ( DistributionCell const &cell : cells )
			for ( double const eta : nodes )
				for ( double const xi : nodes )
				{
					double const mu = cell.momentLow + eta*( cell.momentHigh - cell.momentLow );
					double const lower = cell.lowerAtLow + eta*( cell.lowerAtHigh - cell.lowerAtLow );
					double const E = lower + xi*( top - lower ), f = std::pow( 1.0 - E/top, 2 )*( 1.0 + 0.2*mu );
					value.push_back( ( 1.0 - 0.5*x )*f );
					slope.push_back( -0.5*f );
				}
		return DistributionSurface( mass, 3, cells, value, slope );
	}

	std::shared_ptr<DistributionPressure const> plasma( int cellCount, double skew = 0.0 )
	{
		std::vector<double> faces;
		for ( int i = 0; i <= cellCount; ++i )
			faces.push_back( double( i )/cellCount );
		TransportCells const cells( faces, 3 );
		std::vector<double> const zero( cells.nodeCount(), 0.0 ), half( cells.nodeCount(), 0.5 );
		HeldPlasma out{ cells, {}, { zero, zero }, { half, zero }, {} };
		std::size_t const heights = 201;
		out.potential.low = -edge;
		out.potential.high = edge;
		out.potential.count = heights;
		for ( double const x : cells.nodes() )
			for ( std::size_t i = 0; i < heights; ++i )
			{
				double const z = -edge + 2.0*edge*double( i )/double( heights - 1 );
				out.potential.profile.value.push_back( potentialAt( x, z, skew ) );
				out.potential.profile.slope.push_back( potentialAt( 1.0, z, skew ) - potentialAt( 0.0, z, skew ) );
			}
		for ( auto const &[ mass, charge ] : { std::pair{ 1.3, 1.0 }, { 0.2, -0.1 } } )
		{
			HeldSpecies one;
			one.mass = mass;
			one.charge = charge;
			for ( double const x : cells.nodes() )
				one.surfaces.push_back( surface( mass, x ) );
			out.species.push_back( one );
		}
		// A third, as the first and a Maxwellian beside it; a fourth of it alone.
		HeldSpecies both = out.species.front(), alone = both;
		both.maxwellians.push_back( { { half, zero }, { half, zero } } );
		alone.surfaces.clear();
		alone.maxwellians = both.maxwellians;
		out.species.push_back( both );
		out.species.push_back( alone );
		auto const made = std::make_shared<DistributionPressure>( out );
		meq::PressureRange range;
		for ( int i = 0; i < 25; ++i )
			range.field.push_back( 0.9*std::pow( 4.0, i/24.0 ) );
		for ( int s = 0; s < 4; ++s )
			for ( int i = 0; i < 25; ++i )
			{
				range.potentialLow.push_back( -0.3 );
				range.potentialHigh.push_back( 1.2 );
			}
		made->tabulate( std::vector<meq::PressureRange>( static_cast<std::size_t>( cellCount ), range ), 33 );
		return made;
	}

	/// Nodes at Chebyshev's points on each half, as a family's are.
	std::vector<PassedLine> lines( DistributionPressure const &of, std::size_t half )
	{
		std::vector<PassedLine> out;
		for ( double const x : of.held().cells.nodes() )
		{
			PassedLine line;
			for ( std::size_t i = 0; i <= 2*half; ++i )
			{
				double const along = 0.5*( 1.0 - std::cos( pi*double( i <= half ? i : i - half )/double( half ) ) );
				double const z = edge*( i <= half ? along - 1.0 : along );
				line.z.push_back( z );
				line.radius.push_back( radiusAt( x, z ) );
				line.field.push_back( fieldAt( x, z ) );
			}
			out.push_back( line );
		}
		return out;
	}

	/// The density of species @a index at ( x, z ), x a psi_N whose surface is
	/// made here: f_s above 4000 places passed.
	double passedDensity( double mass, double charge, double x, double z, double skew = 0.0 )
	{
		std::vector<PassedPlace> places;
		for ( int i = 0; i < 4000; ++i )
			places.push_back( { charge*potentialAt( x, z*i/4000.0, skew ), fieldAt( x, z*i/4000.0 ) } );
		meq::DistributionMoments value, slope;
		surface( mass, x ).moments( fieldAt( x, z ), charge*potentialAt( x, z, skew ), value, slope, places );
		return value.density;
	}

	double ownDensity( double mass, double charge, double x, double z )
	{
		meq::DistributionMoments value, slope;
		surface( mass, x ).moments( fieldAt( x, z ), charge*potentialAt( x, z, 0.0 ), value, slope );
		return value.density;
	}

	DensityReading read( PassedDensity const &from, std::size_t index, double x, double z )
	{
		return from.density( index, x, radiusAt( x, z ), z, fieldAt( x, z ) );
	}

	/// The worst miss, of the midplane's, over places between the nodes.
	double worst( int cells, std::size_t half, double skew = 0.0 )
	{
		auto const held = plasma( cells, skew );
		PassedDensity const passed( held, lines( *held, half ) );
		double out = 0.0;
		for ( double const x : { 0.07, 0.31, 0.58, 0.93 } )
			for ( double const z : { -1.47, -1.2, -1.01, 1.05, 1.13, 1.31, 1.44 } )
				out = std::max( out, std::abs( read( passed, 0, x, z ).value - passedDensity( 1.3, 1.0, x, z, skew ) )
				                     /ownDensity( 1.3, 1.0, x, 0.0 ) );
		return out;
	}
}

BOOST_AUTO_TEST_CASE( beyondThePeakOnlyWhatPassedItCounts )
{
	auto const held = plasma( 2 );
	std::vector<PassedLine> const along = lines( *held, 24 );
	PassedDensity const passed( held, along );
	std::vector<double> const nodes = held->held().cells.nodes();
	int beyond = 0;
	for ( std::size_t l = 0; l < nodes.size(); ++l )
		for ( double const z : along[ l ].z )
		{
			if ( std::abs( z ) < 1.0 )
				continue;
			++beyond;
			double const midplane = ownDensity( 1.3, 1.0, nodes[ l ], 0.0 ), want = passedDensity( 1.3, 1.0, nodes[ l ], z );
			BOOST_TEST_CONTEXT( "psi_N " << nodes[ l ] << ", z " << z )
			{
				BOOST_TEST( passed.beyondPeak( 0, nodes[ l ], z ) );
				BOOST_TEST( std::abs( read( passed, 0, nodes[ l ], z ).value - want ) < 2.0e-4*midplane );
				if ( std::abs( z ) > 1.3 )
					BOOST_TEST( held->density( 0, nodes[ l ], radiusAt( nodes[ l ], z ), z, fieldAt( nodes[ l ], z ) ).value > 1.5*want );
			}
		}
	BOOST_TEST( beyond > 50 );
}

BOOST_AUTO_TEST_CASE( betweenTheNodesItConverges )
{
	double const coarse = worst( 1, 16 ), fine = worst( 2, 48 );
	BOOST_TEST_MESSAGE( "worst miss " << coarse << " and " << fine );
	BOOST_TEST( fine < 1.0e-3 );
	BOOST_TEST( fine < 0.25*coarse );
	BOOST_TEST( worst( 2, 48, 1.0 ) < 1.0e-3 );
}

BOOST_AUTO_TEST_CASE( itsSlopesAreItsOwn )
{
	auto const held = plasma( 2 );
	PassedDensity const passed( held, lines( *held, 24 ) );
	double const h = 1.0e-5;
	for ( std::size_t const index : { 0u, 2u } )
		for ( double const z : { -1.23, 1.07, 1.41 } )
		{
			double const x = 0.31, radius = radiusAt( x, z ), field = fieldAt( x, z );
			DensityReading const at = passed.density( index, x, radius, z, field );
			double const byPsi = ( passed.density( index, x + h, radius, z, field ).value - passed.density( index, x - h, radius, z, field ).value )/( 2.0*h );
			double const byZ = ( passed.density( index, x, radius, z + h, field ).value - passed.density( index, x, radius, z - h, field ).value )/( 2.0*h );
			BOOST_TEST( std::abs( at.byPsi - byPsi ) < 1.0e-6*( 1.0 + std::abs( byPsi ) ) );
			BOOST_TEST( std::abs( at.byZ - byZ ) < 1.0e-6*( 1.0 + std::abs( byZ ) ) );
			BOOST_TEST( at.byField == 0.0 );
		}
}

BOOST_AUTO_TEST_CASE( withoutAHigherPlaceBeforeItIsThePressuresOwn )
{
	auto const held = plasma( 2 );
	PassedDensity const passed( held, lines( *held, 24 ) );
	auto const same = [ & ]( std::size_t index, double x, double z )
	{
		DensityReading const a = read( passed, index, x, z ), b = held->density( index, x, radiusAt( x, z ), z, fieldAt( x, z ) );
		BOOST_TEST( !passed.beyondPeak( index, x, z ) );
		BOOST_TEST( a.value == b.value );
		BOOST_TEST( a.byPsi == b.byPsi );
		BOOST_TEST( a.byZ == b.byZ );
		BOOST_TEST( a.byField == b.byField );
	};
	for ( double const x : { 0.0, 0.31, 0.77, 1.0 } )
	{
		for ( double const z : { -0.85, -0.2, 0.0, 0.5, 0.88 } )
			same( 0, x, z );
		for ( double const z : { -1.5, -1.1, 0.0, 0.7, 1.3, 1.5 } )
			same( 3, x, z );
		// A Maxwellian beside f_s is whole.
		double const more = read( passed, 2, x, 1.3 ).value - read( passed, 0, x, 1.3 ).value;
		double const alone = held->density( 3, x, radiusAt( x, 1.3 ), 1.3, fieldAt( x, 1.3 ) ).value;
		BOOST_TEST( std::abs( more - alone ) < 1.0e-12*alone );
	}
}

BOOST_AUTO_TEST_CASE( theTwoSidesAndTheThreads )
{
	for ( double const skew : { 0.0, 1.0 } )
	{
		auto const held = plasma( 2, skew );
		PassedDensity const one( held, lines( *held, 24 ), 1 ), four( held, lines( *held, 24 ), 4 );
		double apart = 0.0;
		for ( double const x : { 0.1, 0.6 } )
			for ( double const z : { 1.15, 1.35 } )
			{
				for ( double const side : { -1.0, 1.0 } )
					BOOST_TEST( read( one, 0, x, side*z ).value == read( four, 0, x, side*z ).value );
				apart = std::max( apart, std::abs( read( one, 0, x, z ).value/read( one, 0, x, -z ).value - 1.0 ) );
			}
		if ( skew == 0.0 )
			BOOST_TEST( apart < 1.0e-12 );
		else
			BOOST_TEST( apart > 1.0e-2 );
	}
}

BOOST_AUTO_TEST_CASE( linesItCannotReadAreRefused )
{
	auto const held = plasma( 1 );
	std::vector<PassedLine> const good = lines( *held, 12 );
	auto const refused = [ & ]( std::function<void( std::vector<PassedLine> & )> const &spoil )
	{
		std::vector<PassedLine> bad = good;
		spoil( bad );
		BOOST_CHECK_THROW( PassedDensity( held, bad ), std::invalid_argument );
	};
	BOOST_CHECK_THROW( PassedDensity( nullptr, good ), std::invalid_argument );
	refused( []( auto &bad ) { bad.pop_back(); } );
	refused( []( auto &bad ) { bad.front().z.pop_back(); } );
	refused( []( auto &bad ) { bad.front().field[ 3 ] = 0.0; } );
	refused( []( auto &bad ) { std::swap( bad.front().z[ 2 ], bad.front().z[ 3 ] ); } );
	refused( []( auto &bad ) { bad.front().radius[ 1 ] = std::nan( "" ); } );
	refused( []( auto &bad )
	{
		for ( PassedLine &line : bad )
			for ( std::vector<double> *list : { &line.radius, &line.z, &line.field } )
				list->pop_back();
	} );
	BOOST_CHECK_NO_THROW( PassedDensity( held, good ) );
}
