// Unit tests for the parallel pressure of a plasma whose distributions are
// given, as one function P( psi_N, R, z, B ), and the field strength it
// leaves: meq::DistributionPressure, ANISOTROPY-PLAN.md AN-7b.
//
// What is asserted:
//
//   * a Maxwellian handed as cells is the Maxwellian handed as such, P and
//     its derivatives, across transport cells and with phi, omega and R_0
//     all moving with psi_N;
//   * every derivative returned is the returned function's, by difference;
//   * the table converges to the cells it was made from, at order four in P,
//     three in its first derivatives and two in its second;
//   * ranges() hold their samples, B moved by the margin, on stretches of U
//     that follow the lines;
//   * the species' densities are -dP/dU: the force along z balances;
//   * the field strength solves its equation, is the closed form's root on
//     the branch from Delta = 0 with the pressure anisotropic either way, and
//     past the mirror limit there is none;
//   * its derivatives, by difference;
//   * one thread and four build the same table to the bit;
//   * beyond its range the table goes on as one C^1 function, and says so;
//   * slopes that do not belong to the values are reported, and none at all
//     are refused, with the rest it cannot read, and a read before the table.

#define BOOST_TEST_MODULE DistributionPressureTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/DistributionPressure.hpp"
#include "meq/PressureSource.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
	using meq::DistributionCell;
	using meq::DistributionPressure;
	using meq::DistributionSurface;
	using meq::FieldStrength;
	using meq::HeldMaxwellian;
	using meq::HeldPlasma;
	using meq::HeldSpecies;
	using meq::NodalProfile;
	using meq::PressureRange;
	using meq::PressureSample;
	using meq::PressureSlopes;
	using meq::PressureValue;
	using meq::TransportCells;

	/// A function of psi_N and its slope.
	struct Smooth
	{
		std::function<double( double )> value;
		std::function<double( double )> slope;
	};

	Smooth const density = { []( double x ) { return 1.0 + 0.8*std::sin( 3.0*x ); }, []( double x ) { return 2.4*std::cos( 3.0*x ); } };
	Smooth const temperature = { []( double x ) { return 1.2 - 0.6*x*x; }, []( double x ) { return -1.2*x; } };
	Smooth const rotation = { []( double x ) { return 0.9 + 0.5*x*( 1.0 - x ); }, []( double x ) { return 0.5 - x; } };
	Smooth const midplane = { []( double x ) { return 0.3 + 0.4*std::sqrt( 0.2 + x ); }, []( double x ) { return 0.2/std::sqrt( 0.2 + x ); } };
	/// phi = amplitude( psi_N ) z^2 ( 1 + z/3 ): a cubic in z.
	Smooth const amplitude = { []( double x ) { return 0.5 + 0.3*std::cos( 2.0*x ); }, []( double x ) { return -0.6*std::sin( 2.0*x ); } };
	double shapeInZ( double z ) { return z*z*( 1.0 + z/3.0 ); }

	double const ionMass = 1.3, electronMass = 0.2;

	NodalProfile sample( TransportCells const &cells, Smooth const &f )
	{
		NodalProfile out;
		for ( double const x : cells.nodes() )
		{
			out.value.push_back( f.value( x ) );
			out.slope.push_back( f.slope( x ) );
		}
		return out;
	}

	std::vector<double> uniform( int count )
	{
		std::vector<double> faces;
		for ( int i = 0; i <= count; ++i )
			faces.push_back( double( i )/count );
		return faces;
	}

	/// f = N ( m/( 2 pi T ) )^{3/2} ( 1 + tilt mu ) exp( -E/T ) on one
	/// surface, on two triangles to 24 T, so its moments are closed forms:
	/// p_par = N T ( 1 + tilt T/B ) exp( -U/T ).
	DistributionSurface surface( double mass, double x, double tilt, double slopeScale = 1.0, bool withSlopes = true )
	{
		double const T = temperature.value( x ), dT = temperature.slope( x );
		double const N = density.value( x )*std::pow( mass/( 2.0*std::numbers::pi*T ), 1.5 );
		double const rate = density.slope( x )/density.value( x ) - 1.5*dT/T;
		double const top = 24.0*T;
		// The wedge E >= mu/2 - 2, under every turning surface of B from 0.8
		// and U from -1.6 up.
		std::vector<DistributionCell> cells( 2 );
		cells[ 0 ] = { 0.0, 0.6*top, -2.0, 0.3*top - 2.0, top, top };
		cells[ 1 ] = { 0.6*top, 2.0*top + 4.0, 0.3*top - 2.0, top, top, top };
		std::vector<double> const nodes = meq::distributionNodes( 2 );
		std::vector<double> value, slope;
		for ( DistributionCell const &cell : cells )
			for ( double const eta : nodes )
				for ( double const xi : nodes )
				{
					double const mu = cell.momentLow + eta*( cell.momentHigh - cell.momentLow );
					double const lower = cell.lowerAtLow + eta*( cell.lowerAtHigh - cell.lowerAtLow );
					double const E = lower + xi*( top - lower );
					value.push_back( N*( 1.0 + tilt*mu ) );
					slope.push_back( slopeScale*N*( 1.0 + tilt*mu )*( rate + E*dT/( T*T ) ) );
				}
		return DistributionSurface( mass, 2, cells, value, withSlopes ? slope : std::vector<double>(), T );
	}

	struct Options
	{
		int cells = 6;
		double tilt = 0.0;
		bool asCells = true;
		double slopeScale = 1.0;
		bool still = false;
		double scale = 1.0;
	};

	/// Ions and electrons, both of the same N and T.
	HeldPlasma plasma( Options const &options )
	{
		TransportCells const cells( uniform( options.cells ), 3 );
		HeldPlasma out{ cells, {}, sample( cells, rotation ), sample( cells, midplane ), {} };
		if ( options.still )
			for ( std::vector<double> *list : { &out.rotation.value, &out.rotation.slope } )
				std::fill( list->begin(), list->end(), 0.0 );
		out.potential.low = -1.5;
		out.potential.high = 1.5;
		out.potential.count = 9;
		for ( double const x : cells.nodes() )
			for ( int i = 0; i < 9; ++i )
			{
				double const z = -1.5 + 3.0*i/8.0;
				out.potential.profile.value.push_back( options.still ? 0.0 : amplitude.value( x )*shapeInZ( z ) );
				out.potential.profile.slope.push_back( options.still ? 0.0 : amplitude.slope( x )*shapeInZ( z ) );
			}
		for ( auto const &[ mass, charge ] : { std::pair{ ionMass, 1.0 }, { electronMass, -1.0 } } )
		{
			HeldSpecies one;
			one.mass = mass;
			one.charge = charge;
			if ( options.asCells )
				for ( double const x : cells.nodes() )
					one.surfaces.push_back( surface( mass, x, options.tilt, options.slopeScale ) );
			else
				one.maxwellians.push_back( HeldMaxwellian{ sample( cells, density ), sample( cells, temperature ) } );
			out.species.push_back( one );
		}
		return out;
	}

	/// B from 0.8 to 6 and U from -1.6 to 1.6 on every transport cell.
	std::vector<PressureRange> ranges( int cells, std::size_t nodes )
	{
		PressureRange one;
		for ( std::size_t i = 0; i < nodes; ++i )
			one.field.push_back( i + 1 == nodes ? 6.0 : 0.8*std::pow( 7.5, double( i )/double( nodes - 1 ) ) );
		one.potentialLow.assign( 2*nodes, -1.6 );
		one.potentialHigh.assign( 2*nodes, 1.6 );
		return std::vector<PressureRange>( static_cast<std::size_t>( cells ), one );
	}

	/// The plasma's pressure, its table on those ranges.
	DistributionPressure tabulated( Options const &options, std::size_t fieldNodes, std::size_t potentialNodes, std::size_t threads = 0 )
	{
		DistributionPressure out( plasma( options ) );
		out.tabulate( ranges( options.cells, fieldNodes ), potentialNodes, threads );
		return out;
	}

	/// Points ( psi_N, R, z, B ) with every U inside ranges().
	std::vector<std::array<double, 4>> const points = {
		{ 0.03, 0.2, 0.1, 1.1 }, { 0.21, 0.55, -0.6, 1.7 }, { 0.48, 0.7, 0.9, 2.9 }, { 0.76, 0.4, -0.3, 5.1 }, { 0.97, 0.8, 0.7, 0.9 } };

	double relative( double a, double b, double size )
	{
		return std::abs( a - b )/size;
	}
}

BOOST_AUTO_TEST_CASE( aMaxwellianOnCellsIsTheMaxwellian )
{
	int const count = 12;
	DistributionPressure const cells( plasma( { .cells = count } ) );
	DistributionPressure const closed( plasma( { .cells = count, .asCells = false } ) );
	for ( auto const &[ x, R, z, B ] : points )
	{
		PressureValue const a = cells.exact( x, R, z, B ), b = closed.at( x, R, z, B );
		double const T = temperature.value( x );
		double sum = 0.0;
		BOOST_TEST( std::abs( closed.rotation( x ) - rotation.value( x ) ) < 1.0e-6 );
		for ( std::size_t s = 0; s < 2; ++s )
		{
			double const mass = s == 0 ? ionMass : electronMass, charge = s == 0 ? 1.0 : -1.0;
			double const U = charge*amplitude.value( x )*shapeInZ( z )
			                 - 0.5*mass*std::pow( rotation.value( x ), 2 )*( R*R - std::pow( midplane.value( x ), 2 ) );
			BOOST_TEST( std::abs( closed.potentialEnergy( s, x, R, z ).value - U ) < 1.0e-6 );
			BOOST_TEST( std::abs( closed.potential( x, z ) - amplitude.value( x )*shapeInZ( z ) ) < 1.0e-6 );
			sum += density.value( x )*T*std::exp( -U/T );
		}
		BOOST_TEST_CONTEXT( "psi_N " << x )
		{
			BOOST_TEST( relative( b.value, sum, sum ) < 1.0e-5 );
			BOOST_TEST( relative( a.value, b.value, sum ) < 1.0e-5 );
			BOOST_TEST( relative( a.byPsi, b.byPsi, sum ) < 1.0e-3 );
			BOOST_TEST( relative( a.psiPsi, b.psiPsi, sum ) < 5.0e-2 );
			BOOST_TEST( std::abs( a.byField ) < 1.0e-11*sum );
			BOOST_TEST( std::abs( a.psiField ) < 1.0e-10*sum );
			BOOST_TEST( std::abs( a.fieldField ) < 1.0e-9*sum );
			BOOST_TEST( b.byField == 0.0 );
			BOOST_TEST( b.inside );
		}
	}
}

BOOST_AUTO_TEST_CASE( everyDerivativeIsTheFunctionsOwn )
{
	DistributionPressure const p = tabulated( { .tilt = 0.4 }, 12, 12 );
	DistributionPressure const closed( plasma( { .asCells = false } ) );
	double const h = 1.0e-5;
	for ( DistributionPressure const *one : { &p, &closed } )
		for ( auto const &[ x, R, z, B ] : points )
		{
			PressureValue const m = one->at( x, R, z, B );
			PressureValue const right = one->at( x + h, R, z, B ), left = one->at( x - h, R, z, B );
			PressureValue const up = one->at( x, R, z, B + h ), down = one->at( x, R, z, B - h );
			BOOST_TEST_CONTEXT( ( one == &p ? "cells" : "closed" ) << ", psi_N " << x )
			{
				BOOST_TEST( m.value > 0.1 );
				BOOST_TEST( m.inside );
				BOOST_TEST( std::abs( ( right.value - left.value )/( 2.0*h ) - m.byPsi ) < 1.0e-7 );
				BOOST_TEST( std::abs( ( right.byPsi - left.byPsi )/( 2.0*h ) - m.psiPsi ) < 1.0e-6 );
				BOOST_TEST( std::abs( ( right.byField - left.byField )/( 2.0*h ) - m.psiField ) < 1.0e-7 );
				BOOST_TEST( std::abs( ( up.value - down.value )/( 2.0*h ) - m.byField ) < 1.0e-7 );
				BOOST_TEST( std::abs( ( up.byField - down.byField )/( 2.0*h ) - m.fieldField ) < 1.0e-7 );
				BOOST_TEST( std::abs( ( up.byPsi - down.byPsi )/( 2.0*h ) - m.psiField ) < 1.0e-7 );
				PressureSlopes slopes;
				PressureValue const same = one->withSlopes( x, R, z, B, slopes );
				BOOST_TEST( same.byPsi == m.byPsi );
				PressureValue const out = one->at( x, R + h, z, B ), in = one->at( x, R - h, z, B );
				PressureValue const above = one->at( x, R, z + h, B ), below = one->at( x, R, z - h, B );
				BOOST_TEST( std::abs( ( out.byPsi - in.byPsi )/( 2.0*h ) - slopes.psiRadius ) < 1.0e-6 );
				BOOST_TEST( std::abs( ( above.byPsi - below.byPsi )/( 2.0*h ) - slopes.psiZ ) < 1.0e-6 );
				BOOST_TEST( std::abs( ( out.byField - in.byField )/( 2.0*h ) - slopes.fieldRadius ) < 1.0e-6 );
				BOOST_TEST( std::abs( ( above.byField - below.byField )/( 2.0*h ) - slopes.fieldZ ) < 1.0e-6 );
				BOOST_TEST( std::abs( slopes.psiRadius ) > 1.0e-4 );
				BOOST_TEST( std::abs( slopes.psiZ ) > 1.0e-4 );
			}
		}
}

/*
 * A SPECIES' DENSITY READS WITH ITS SLOPES in psi_N, R, z and B, each the
 * difference of its values with the others held; at no potential energy it is
 * the density where phi and the rotation leave E alone; and phi, omega and R_0
 * read with theirs.
 */
BOOST_AUTO_TEST_CASE( theDensitiesAndWhatWasHandedReadWithTheirSlopes )
{
	DistributionPressure const p = tabulated( { .tilt = 0.4 }, 12, 12 );
	DistributionPressure const closed( plasma( { .asCells = false } ) );
	double const h = 1.0e-5;
	auto const agrees = [ & ]( char const *what, double right, double left, double slope, double least )
	{
		BOOST_TEST( std::abs( ( right - left )/( 2.0*h ) - slope ) < 1.0e-6, what << ": " << slope << " against " << ( right - left )/( 2.0*h ) );
		BOOST_TEST( std::abs( slope ) >= least, what << " is " << slope );
	};
	for ( DistributionPressure const *one : { &p, &closed } )
		for ( auto const &[ x, R, z, B ] : points )
			for ( std::size_t s = 0; s < 2; ++s )
				BOOST_TEST_CONTEXT( ( one == &p ? "cells" : "closed" ) << ", species " << s << ", psi_N " << x )
				{
					auto const n = [ & ]( double psiN, double radius, double height, double field )
					{
						return one->density( s, psiN, radius, height, field ).value;
					};
					meq::DensityReading const at = one->density( s, x, R, z, B );
					BOOST_TEST( std::abs( at.value - one->species( s, x, R, z, B ).density ) < 1.0e-14 );
					agrees( "dn/dpsi_N", n( x + h, R, z, B ), n( x - h, R, z, B ), at.byPsi, 1.0e-3 );
					agrees( "dn/dR", n( x, R + h, z, B ), n( x, R - h, z, B ), at.byRadius, 1.0e-3 );
					agrees( "dn/dz", n( x, R, z + h, B ), n( x, R, z - h, B ), at.byZ, 1.0e-3 );
					agrees( "dn/dB", n( x, R, z, B + h ), n( x, R, z, B - h ), at.byField, one == &p ? 1.0e-3 : 0.0 );
					meq::DensityReading const rest = one->densityAtRest( s, x, B );
					// n = N ( 1 + tilt T/B ) at U = 0.
					double const exact = density.value( x )*( 1.0 + ( one == &p ? 0.4*temperature.value( x )/B : 0.0 ) );
					BOOST_TEST( std::abs( rest.value - exact ) < 2.0e-3*exact );
					BOOST_TEST( rest.byRadius == 0.0 );
					BOOST_TEST( rest.byZ == 0.0 );
					agrees( "dn/dpsi_N at rest", one->densityAtRest( s, x + h, B ).value, one->densityAtRest( s, x - h, B ).value, rest.byPsi, 1.0e-3 );
					agrees( "dn/dB at rest", one->densityAtRest( s, x, B + h ).value, one->densityAtRest( s, x, B - h ).value, rest.byField, one == &p ? 1.0e-3 : 0.0 );
				}
	for ( auto const &[ x, R, z, B ] : points )
	{
		meq::PotentialReading const phi = closed.potentialReading( x, z );
		BOOST_TEST( phi.value == closed.potential( x, z ) );
		agrees( "dphi/dpsi_N", closed.potential( x + h, z ), closed.potential( x - h, z ), phi.byPsi, 1.0e-4 );
		agrees( "dphi/dz", closed.potential( x, z + h ), closed.potential( x, z - h ), phi.byZ, 1.0e-2 );
		agrees( "domega/dpsi_N", closed.rotation( x + h ), closed.rotation( x - h ), closed.rotationReading( x ).slope, 1.0e-2 );
		BOOST_TEST( closed.rotationReading( x ).value == closed.rotation( x ) );
		BOOST_TEST( std::abs( closed.midplaneReading( x ).value - midplane.value( x ) ) < 1.0e-5 );
		agrees( "dR_0/dpsi_N", closed.midplaneReading( x + h ).value, closed.midplaneReading( x - h ).value, closed.midplaneReading( x ).slope, 1.0e-2 );
	}
}

BOOST_AUTO_TEST_CASE( theTableConvergesToTheCellsItWasMadeFrom )
{
	DistributionPressure p( plasma( { .cells = 1, .tilt = 0.4 } ) );
	std::vector<std::array<double, 4>> where;
	std::vector<PressureValue> cells;
	for ( int i = 0; i < 200; ++i )
	{
		where.push_back( { std::fmod( 0.618034*i, 1.0 ), 0.2 + 0.6*std::fmod( 0.414214*i, 1.0 ), -0.8 + 1.6*std::fmod( 0.732051*i, 1.0 ),
		                   0.85 + 5.0*std::fmod( 0.236068*i, 1.0 ) } );
		auto const &[ x, R, z, B ] = where.back();
		cells.push_back( p.exact( x, R, z, B ) );
	}
	std::vector<std::array<double, 3>> errors;
	for ( std::size_t const nodes : { 9, 17, 33, 65 } )
	{
		p.tabulate( ranges( 1, nodes ), nodes );
		std::array<double, 3> worst{};
		for ( std::size_t i = 0; i < where.size(); ++i )
		{
			auto const &[ x, R, z, B ] = where[ i ];
			PressureValue const a = p.at( x, R, z, B ), &b = cells[ i ];
			BOOST_TEST_REQUIRE( a.inside );
			worst[ 0 ] = std::max( worst[ 0 ], relative( a.value, b.value, b.value ) );
			worst[ 1 ] = std::max( { worst[ 1 ], relative( a.byField, b.byField, b.value ), relative( a.byPsi, b.byPsi, b.value ) } );
			worst[ 2 ] = std::max( { worst[ 2 ], relative( a.fieldField, b.fieldField, b.value ), relative( a.psiField, b.psiField, b.value ),
			                         relative( a.psiPsi, b.psiPsi, b.value ) } );
		}
		BOOST_TEST_MESSAGE( nodes << " nodes a side: P " << worst[ 0 ] << ", first derivatives " << worst[ 1 ] << ", second " << worst[ 2 ] );
		errors.push_back( worst );
	}
	// Over the ladder: the worst of a sample is uneven from rung to rung.
	double const order[ 3 ] = { 4.0, 3.0, 2.0 };
	for ( std::size_t i = 0; i < 3; ++i )
		BOOST_TEST( std::log2( errors.front()[ i ]/errors.back()[ i ] )/3.0 > order[ i ] - 0.3, "derivative " << i );
}

BOOST_AUTO_TEST_CASE( theRangesHoldTheirSamplesAndLittleElse )
{
	// Lines R^2 B = psi_N + 0.1 through a well of depth six, sampled at 33 z.
	DistributionPressure p( plasma( { .cells = 3, .tilt = 0.4 } ) );
	std::vector<PressureSample> samples;
	for ( int line = 0; line < 12; ++line )
		for ( int i = 0; i <= 32; ++i )
		{
			double const psiN = ( line + 0.5 )/12.0, z = -1.4 + 2.8*i/32.0;
			double const field = 1.0 + 5.0*std::pow( std::sin( 0.5*std::numbers::pi*z/1.4 ), 2 );
			samples.push_back( { psiN, std::sqrt( ( psiN + 0.1 )/field ), z, field } );
		}
	double const margin = 0.05;
	std::vector<PressureRange> const found = p.ranges( samples, 17, margin );
	BOOST_TEST_REQUIRE( found.size() == 3u );
	BOOST_TEST( std::abs( found[ 0 ].field.front() - 1.0/1.05 ) < 1.0e-12 );
	BOOST_TEST( std::abs( found[ 0 ].field.back() - 6.0*1.05 ) < 1.0e-12 );
	p.tabulate( found, 9 );
	double worst = 0.0;
	for ( std::size_t i = 0; i < samples.size(); i += 5 )
		for ( double const factor : { 1.0/1.049, 1.0, 1.049 } )
		{
			auto const &[ psiN, radius, z, field ] = samples[ i ];
			PressureValue const a = p.at( psiN, radius, z, factor*field ), b = p.exact( psiN, radius, z, factor*field );
			BOOST_TEST( a.inside );
			worst = std::max( { worst, relative( a.byField, b.byField, b.value ), relative( a.byPsi, b.byPsi, b.value ) } );
		}
	// U is given the margin too: 0.05 of p/n = T, which this z does not move
	// it by.
	for ( std::size_t i = 2; i < samples.size(); i += 33 )
		for ( double const step : { -0.004, 0.004 } )
			BOOST_TEST( p.at( samples[ i ].psiN, samples[ i ].radius, samples[ i ].z + step, samples[ i ].field ).inside );
	BOOST_TEST_MESSAGE( "nine nodes in U on the samples' own stretch: first derivatives " << worst );
	BOOST_TEST( worst < 5.0e-4 );
	// The stretches take under half of the rectangle that holds them, though
	// phi is lopsided in z and two values of U share a B.
	for ( PressureRange const &range : found )
		for ( std::size_t s = 0; s < 2; ++s )
		{
			auto const first = static_cast<std::ptrdiff_t>( 17*s );
			auto const low = range.potentialLow.begin() + first, high = range.potentialHigh.begin() + first;
			double const whole = *std::max_element( high, high + 17 ) - *std::min_element( low, low + 17 );
			double sum = 0.0;
			for ( std::ptrdiff_t i = 0; i < 17; ++i )
				sum += high[ i ] - low[ i ];
			BOOST_TEST( sum/( 17.0*whole ) < 0.5 );
		}

	BOOST_CHECK_THROW( p.ranges( samples, 1, margin ), std::invalid_argument );
	BOOST_CHECK_THROW( p.ranges( samples, 17, 0.0 ), std::invalid_argument );
	samples.resize( 200 );
	BOOST_CHECK_THROW( p.ranges( samples, 17, margin ), std::invalid_argument );
	samples.back().field = 0.0;
	BOOST_CHECK_THROW( p.ranges( samples, 17, margin ), std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( aSteepPotentialIsHeldBetweenItsSamples )
{
	// phi climbs ten temperatures and more along a line, so between two
	// samples, and between two lines of them, U moves by far more than the
	// margin's fraction of T: what holds it there is the margin's fraction of
	// the stretch itself. Ions alone, which the potential keeps in the well.
	HeldPlasma steep = plasma( { .cells = 3 } );
	steep.species.pop_back();
	for ( std::vector<double> *list : { &steep.potential.profile.value, &steep.potential.profile.slope } )
		for ( double &v : *list )
			v *= 6.0;
	DistributionPressure p( steep );
	auto const at = []( double psiN, double z )
	{
		double const field = 1.0 + 5.0*std::pow( std::sin( 0.5*std::numbers::pi*z/1.4 ), 2 );
		return PressureSample{ psiN, std::sqrt( ( psiN + 0.1 )/field ), z, field };
	};
	int const lines = 9, heights = 24;
	std::vector<PressureSample> samples;
	for ( int line = 0; line < lines; ++line )
		for ( int i = 0; i <= heights; ++i )
			samples.push_back( at( ( line + 0.5 )/lines, -1.4 + 2.8*i/heights ) );
	p.tabulate( p.ranges( samples, 17, 0.2 ), 9 );
	int outside = 0, asked = 0;
	for ( int line = 0; line < 4*lines; ++line )
		for ( int i = 0; i <= 8*heights; ++i )
		{
			PressureSample const s = at( ( line + 0.5 )/( 4*lines ), -1.4 + 2.8*i/( 8*heights ) );
			outside += !p.at( s.psiN, s.radius, s.z, s.field ).inside;
			++asked;
		}
	BOOST_TEST( outside == 0, outside << " of " << asked << " points between the samples are off the table" );
}

BOOST_AUTO_TEST_CASE( aDeepPotentialIsReadOnNineNodes )
{
	// U climbs a hundred temperatures along a line, so the table's nine nodes in
	// U are ten temperatures and more apart, and p falls by exp( -10 ) from one
	// to the next. What is read is the cells' own to its LOCAL size, wherever
	// f_s has anything of note: within fifteen temperatures of the bottom.
	HeldPlasma deep = plasma( { .cells = 3, .tilt = 0.4 } );
	deep.species.pop_back();
	for ( std::vector<double> *list : { &deep.potential.profile.value, &deep.potential.profile.slope } )
		for ( double &v : *list )
			v *= 45.0;
	DistributionPressure p( deep );
	auto const at = []( double psiN, double z )
	{
		double const field = 1.0 + 5.0*std::pow( std::sin( 0.5*std::numbers::pi*z/1.4 ), 2 );
		return PressureSample{ psiN, std::sqrt( ( psiN + 0.1 )/field ), z, field };
	};
	std::vector<PressureSample> samples;
	for ( int line = 0; line < 12; ++line )
		for ( int i = 0; i <= 64; ++i )
			samples.push_back( at( ( line + 0.5 )/12.0, -1.4 + 2.8*i/64.0 ) );
	std::vector<PressureRange> const found = p.ranges( samples, 17, 0.2 );
	// No stretch goes further under the transport cell's least U than the
	// margin's fraction of a temperature, however long it is: under the least U
	// of the plasma f_s need not be.
	for ( std::size_t c = 0; c < found.size(); ++c )
	{
		double least = 1.0e30;
		for ( PressureSample const &s : samples )
			if ( deep.cells.cell( s.psiN ) == c )
				least = std::min( least, p.potentialEnergy( 0, s.psiN, s.radius, s.z ).value );
		for ( double const low : found[ c ].potentialLow )
			BOOST_TEST( low > least - 0.2*1.3 );
	}
	p.tabulate( found, 9 );
	double worst = 0.0, worstByPsi = 0.0;
	int read = 0, past = 0;
	for ( PressureSample const &s : samples )
	{
		// f_s's cells end at 24 T, the hottest surface's highest: the table
		// says so, and is not left.
		if ( p.potentialEnergy( 0, s.psiN, s.radius, s.z ).value > 24.0*1.2 )
		{
			PressureValue const none = p.at( s.psiN, s.radius, s.z, s.field );
			BOOST_TEST( none.inside );
			BOOST_TEST( none.value == 0.0 );
			BOOST_TEST( none.byPsi == 0.0 );
			++past;
			continue;
		}
		if ( p.potentialEnergy( 0, s.psiN, s.radius, s.z ).value > 15.0*temperature.value( s.psiN ) )
			continue;
		PressureValue const a = p.at( s.psiN, s.radius, s.z, s.field ), b = p.exact( s.psiN, s.radius, s.z, s.field );
		worst = std::max( worst, std::abs( a.value/b.value - 1.0 ) );
		worstByPsi = std::max( worstByPsi, relative( a.byPsi, b.byPsi, b.value ) );
		++read;
	}
	BOOST_TEST_MESSAGE( "a hundred temperatures on nine nodes: p " << worst << " of itself and dp/dpsi " << worstByPsi << ", at " << read << " points" );
	BOOST_TEST( read > 100 );
	BOOST_TEST( past > 100 );
	BOOST_TEST( worst < 1.0e-2 );
	BOOST_TEST( worstByPsi < 1.0e-1 );
}

BOOST_AUTO_TEST_CASE( aRootARoundOffFromTheFluxIsFound )
{
	// Isotropic f_s: dP/dB is the moments' round-off, of either sign, so B is
	// |q| to round-off, from either side of it, and nowhere else.
	DistributionPressure p( plasma( { .cells = 3 } ) );
	std::vector<PressureSample> samples;
	for ( int line = 0; line < 12; ++line )
		for ( int i = 0; i <= 32; ++i )
		{
			double const psiN = ( line + 0.5 )/12.0, z = -1.0 + 2.0*i/32.0, field = 1.0 + 5.0*z*z;
			samples.push_back( { psiN, std::sqrt( ( psiN + 0.1 )/field ), z, field } );
		}
	p.tabulate( p.ranges( samples, 17, 0.2 ), 9 );
	double worst = 0.0;
	for ( PressureSample const &s : samples )
		for ( int i = 0; i < 200; ++i )
			for ( double const permeability : { 1.0e-3, 1.0e-1, 1.0 } )
			{
				double const flux = s.field*( 1.0 + 0.0004*i );
				worst = std::max( worst, std::abs( p.fieldStrength( s.psiN, s.radius, s.z, flux, permeability ).field/flux - 1.0 ) );
			}
	BOOST_TEST( worst < 1.0e-12 );
}

BOOST_AUTO_TEST_CASE( theForceAlongTheFieldBalances )
{
	// At fixed ( psi_N, B ), dP/dz = -sum_s n_s dU_s/dz; and p_perp = p_par -
	// B dP/dB, which for this f is N T ( 1 + 2 tilt T/B ) exp( -U/T ).
	double const tilt = 0.4, h = 1.0e-5;
	DistributionPressure const p = tabulated( { .tilt = tilt }, 17, 25 );
	for ( auto const &[ x, R, z, B ] : points )
	{
		double force = 0.0, parallel = 0.0, perpendicular = 0.0;
		for ( std::size_t s = 0; s < 2; ++s )
		{
			meq::SpeciesPressure const m = p.species( s, x, R, z, B );
			force -= m.density*( p.potentialEnergy( s, x, R, z + h ).value - p.potentialEnergy( s, x, R, z - h ).value )/( 2.0*h );
			parallel += m.parallel;
			perpendicular += m.perpendicular;
			double const T = temperature.value( x ), U = p.potentialEnergy( s, x, R, z ).value;
			double const base = density.value( x )*std::exp( -U/T );
			BOOST_TEST( relative( m.density, base*( 1.0 + tilt*T/B ), base ) < 2.0e-4 );
			BOOST_TEST( relative( m.perpendicular, base*T*( 1.0 + 2.0*tilt*T/B ), base*T ) < 2.0e-4 );
		}
		PressureValue const m = p.at( x, R, z, B );
		BOOST_TEST_CONTEXT( "psi_N " << x )
		{
			BOOST_TEST( std::abs( ( p.at( x, R, z + h, B ).value - p.at( x, R, z - h, B ).value )/( 2.0*h ) - force ) < 1.0e-7 );
			BOOST_TEST( relative( parallel, m.value, m.value ) < 1.0e-13 );
			BOOST_TEST( relative( perpendicular, m.value - B*m.byField, m.value ) < 1.0e-13 );
		}
	}
}

BOOST_AUTO_TEST_CASE( theFieldStrengthIsTheClosedFormsRoot )
{
	// With phi and omega zero, P = 2 N T ( 1 + tilt T/B ), so |q| = B + K/B^2,
	// K = 2 mu0 N T^2 tilt. K > 0 has a least |q|, 3 ( K/4 )^{1/3}, the mirror
	// limit, and the branch from K = 0 is the larger root.
	double const x = 0.31;
	double const T = temperature.value( x ), N = density.value( x );
	for ( double const tilt : { 0.4, -0.4 } )
	{
		DistributionPressure const p = tabulated( { .cells = 4, .tilt = tilt, .still = true }, 65, 3 );
		for ( double const permeability : { 0.0, 0.1, 1.0, 2.0 } )
		{
			double const K = 2.0*permeability*N*T*T*tilt;
			for ( double const B : { 1.9, 2.4, 3.7, 5.5 } )
			{
				double const flux = B + K/( B*B );
				if ( flux <= 0.0 || 1.0 - 2.0*K/( B*B*B ) < 0.05 )
					continue;
				FieldStrength const f = p.fieldStrength( x, 0.5, 0.2, flux, permeability );
				BOOST_TEST_CONTEXT( "tilt " << tilt << " mu0 " << permeability << " B " << B )
				{
					BOOST_TEST_REQUIRE( f.found );
					BOOST_TEST( f.inside );
					BOOST_TEST( relative( f.field, B, B ) < 1.0e-5 );
					BOOST_TEST( std::abs( f.stiffness - ( 1.0 - 2.0*K/( B*B*B ) ) ) < 1.0e-2 );
					PressureValue const m = p.at( x, 0.5, 0.2, f.field );
					BOOST_TEST( std::abs( f.field - permeability*m.byField - flux ) < 1.0e-13*flux );
					BOOST_TEST( std::abs( f.stiffness - 1.0 + permeability*m.fieldField ) < 1.0e-13 );
				}
			}
		}
		if ( tilt > 0.0 )
		{
			double const K = 2.0*2.0*N*T*T*tilt, least = 3.0*std::cbrt( 0.25*K );
			BOOST_TEST_REQUIRE( std::cbrt( 2.0*K ) > 0.8 );
			BOOST_TEST( p.fieldStrength( x, 0.5, 0.2, least*( 1.0 + 1.0e-4 ), 2.0 ).found );
			FieldStrength const none = p.fieldStrength( x, 0.5, 0.2, least*( 1.0 - 1.0e-4 ), 2.0 );
			BOOST_TEST( !none.found );
			// Held where the branch ends, d|q|/dB = 0, at any lower |q|.
			for ( double const flux : { least*( 1.0 - 1.0e-4 ), 0.5*least, 0.0 } )
			{
				FieldStrength const held = p.fieldStrength( x, 0.5, 0.2, flux, 2.0 );
				BOOST_TEST( !held.found );
				BOOST_TEST( relative( held.field, std::cbrt( 2.0*K ), 1.0 ) < 1.0e-2 );
				BOOST_TEST( std::abs( held.field - 2.0*held.pressure.byField - least ) < 1.0e-4*least );
				BOOST_TEST( held.byFlux == 0.0 );
				BOOST_TEST( held.byPsi == 0.0 );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theFieldStrengthsDerivativesAreItsOwn )
{
	double const h = 1.0e-5, permeability = 0.3;
	for ( double const tilt : { 0.4, -0.4 } )
	{
		DistributionPressure const p = tabulated( { .tilt = tilt }, 14, 14 );
		for ( auto const &[ x, R, z, B ] : points )
		{
			double const flux = B - permeability*p.at( x, R, z, B ).byField;
			FieldStrength const f = p.fieldStrength( x, R, z, flux, permeability );
			BOOST_TEST_CONTEXT( "tilt " << tilt << " psi_N " << x )
			{
				BOOST_TEST_REQUIRE( f.found );
				BOOST_TEST( std::abs( f.field - B ) < 1.0e-12 );
				double const byFlux = ( p.fieldStrength( x, R, z, flux + h, permeability ).field
				                        - p.fieldStrength( x, R, z, flux - h, permeability ).field )/( 2.0*h );
				double const byPsi = ( p.fieldStrength( x + h, R, z, flux, permeability ).field
				                       - p.fieldStrength( x - h, R, z, flux, permeability ).field )/( 2.0*h );
				BOOST_TEST( std::abs( byFlux - f.byFlux ) < 1.0e-7 );
				BOOST_TEST( std::abs( byPsi - f.byPsi ) < 1.0e-7 );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( theEquationAtAFieldIsTheOneAtItsFlux )
{
	// Labels not 0 and 1, so that the psi scale is in every slope.
	double const h = 1.0e-5, permeability = 0.05, inner = 0.3, outer = -0.4;
	auto const p = std::make_shared<DistributionPressure const>( tabulated( { .tilt = 0.4 }, 12, 12 ) );
	meq::PressureSource const source( p, inner, outer, permeability );
	for ( auto const &[ x, R, z, B ] : points )
	{
		double const psi = inner + x*( outer - inner );
		meq::PressureAtField const m = source.atField( R, z, psi, B );
		BOOST_TEST( std::abs( m.tension - 1.0 ) > 1.0e-4 );
		meq::PressurePoint const there = source.evaluateInside( R, z, psi, m.tension*B );
		BOOST_TEST( std::abs( there.field - B ) < 1.0e-12 );
		BOOST_TEST( std::abs( there.source - m.source ) < 1.0e-12 );
		auto const slope = [ & ]( auto const &of, double claimed, char const *what )
		{
			BOOST_TEST( std::abs( ( of( h ) - of( -h ) )/( 2.0*h ) - claimed ) < 1.0e-6, what << " at psi_N " << x << ": " << claimed );
		};
		slope( [ & ]( double d ) { return source.atField( R + d, z, psi, B ).tension; }, m.tensionByRadius, "1 - Delta in R" );
		slope( [ & ]( double d ) { return source.atField( R, z + d, psi, B ).tension; }, m.tensionByZ, "1 - Delta in z" );
		slope( [ & ]( double d ) { return source.atField( R, z, psi, B + d ).tension; }, m.tensionByField, "1 - Delta in B" );
		slope( [ & ]( double d ) { return source.atField( R, z, psi + d, B ).tension; }, m.tensionByPsi, "1 - Delta in psi" );
		slope( [ & ]( double d ) { return source.atField( R + d, z, psi, B ).source; }, m.sourceByRadius, "F in R" );
		slope( [ & ]( double d ) { return source.atField( R, z + d, psi, B ).source; }, m.sourceByZ, "F in z" );
		slope( [ & ]( double d ) { return source.atField( R, z, psi, B + d ).source; }, m.sourceByField, "F in B" );
		double const flux = m.tension*B;
		meq::FieldAtFlux const f = source.fieldAtFlux( R, z, psi, flux );
		BOOST_TEST( f.found );
		BOOST_TEST( std::abs( f.field - B ) < 1.0e-12 );
		slope( [ & ]( double d ) { return source.fieldAtFlux( R, z, psi, flux + d ).field; }, f.byFlux, "B in |q|" );
		slope( [ & ]( double d ) { return source.fieldAtFlux( R, z, psi + d, flux ).field; }, f.byPsi, "B in psi" );
		slope( [ & ]( double d ) { return source.fieldAtFlux( R + d, z, psi, flux ).field; }, f.byRadius, "B in R" );
		slope( [ & ]( double d ) { return source.fieldAtFlux( R, z + d, psi, flux ).field; }, f.byZ, "B in z" );

		// B as a vector, along a flux and a psi that are linear through the point.
		meq::PoloidalVector const q{ 0.6*flux, -0.8*flux, 0.7, -0.4, 0.3, 0.9 };
		double const psiR = 0.2, psiZ = -0.35;
		auto const vector = [ & ]( double dR, double dZ )
		{
			meq::PoloidalVector moved = q;
			moved.r += q.rByR*dR + q.rByZ*dZ;
			moved.z += q.zByR*dR + q.zByZ*dZ;
			return source.fieldOf( R + dR, z + dZ, psi + psiR*dR + psiZ*dZ, psiR, psiZ, moved );
		};
		meq::PoloidalVector const b = vector( 0.0, 0.0 );
		BOOST_TEST( std::abs( b.r - 0.6*B ) < 1.0e-12 );
		BOOST_TEST( std::abs( b.z + 0.8*B ) < 1.0e-12 );
		slope( [ & ]( double d ) { return vector( d, 0.0 ).r; }, b.rByR, "B_R in R along the fields" );
		slope( [ & ]( double d ) { return vector( 0.0, d ).r; }, b.rByZ, "B_R in z along the fields" );
		slope( [ & ]( double d ) { return vector( d, 0.0 ).z; }, b.zByR, "B_Z in R along the fields" );
		slope( [ & ]( double d ) { return vector( 0.0, d ).z; }, b.zByZ, "B_Z in z along the fields" );
	}

	// Its jumps are the transport cells' interior faces.
	std::vector<double> const jumps = p->jumps();
	BOOST_TEST_REQUIRE( jumps.size() == 5u );
	for ( std::size_t i = 0; i < jumps.size(); ++i )
		BOOST_TEST( std::abs( jumps[ i ] - static_cast<double>( i + 1 )/6.0 ) < 1.0e-15 );

	// Past the mirror limit no B gives | q |, and none is made up.
	meq::PressureSource const past( p, inner, outer, 1.0e3 );
	std::size_t refused = 0;
	for ( auto const &[ x, R, z, B ] : points )
	{
		double const psi = inner + x*( outer - inner );
		if ( past.fieldAtFlux( R, z, psi, B ).found )
			continue;
		++refused;
		BOOST_CHECK_THROW( past.fieldOf( R, z, psi, 0.0, 0.0, { 0.6*B, -0.8*B } ), std::runtime_error );
	}
	BOOST_TEST( refused > 0u );
}

BOOST_AUTO_TEST_CASE( theTableIsTheSameToTheBitAtAnyThreadCount )
{
	DistributionPressure const one = tabulated( { .tilt = 0.4 }, 6, 6, 1 );
	DistributionPressure const four = tabulated( { .tilt = 0.4 }, 6, 6, 4 );
	for ( auto const &[ x, R, z, B ] : points )
	{
		PressureValue const a = one.at( x, R, z, B ), b = four.at( x, R, z, B );
		BOOST_TEST( a.value > 0.1 );
		BOOST_TEST( a.value == b.value );
		BOOST_TEST( a.psiPsi == b.psiPsi );
		BOOST_TEST( a.fieldField == b.fieldField );
	}
	BOOST_TEST( one.disagreement().relative == four.disagreement().relative );
}

BOOST_AUTO_TEST_CASE( beyondItsRangeTheTableGoesOnAndSaysSo )
{
	DistributionPressure const p = tabulated( { .tilt = 0.4 }, 8, 8 );
	double const x = 0.4, R = 0.5, z = 0.2, h = 1.0e-9;
	for ( double const edge : { 0.8, 6.0 } )
	{
		PressureValue const in = p.at( x, R, z, edge + ( edge < 1.0 ? h : -h ) ), out = p.at( x, R, z, edge + ( edge < 1.0 ? -h : h ) );
		BOOST_TEST( in.inside );
		BOOST_TEST( !out.inside );
		BOOST_TEST( std::abs( in.value - out.value ) < 1.0e-7 );
		BOOST_TEST( std::abs( in.byField - out.byField ) < 1.0e-7 );
		BOOST_TEST( out.fieldField == 0.0 );
		PressureValue const far = p.at( x, R, z, edge < 1.0 ? 0.5 : 8.0 );
		BOOST_TEST( std::abs( far.byField - out.byField ) < 1.0e-12 );
	}
	// U beyond its range: z far out, where phi is large.
	PressureValue const steep = p.at( x, R, 1.49, 2.0 );
	BOOST_TEST( p.potentialEnergy( 0, x, R, 1.49 ).value > 1.6 );
	BOOST_TEST( !steep.inside );
	double const step = 1.0e-5;
	BOOST_TEST( std::abs( ( p.at( x + step, R, 1.49, 2.0 ).value - p.at( x - step, R, 1.49, 2.0 ).value )/( 2.0*step ) - steep.byPsi ) < 1.0e-7 );
	BOOST_TEST( !p.fieldStrength( x, R, z, 7.0, 0.1 ).inside );
}

BOOST_AUTO_TEST_CASE( theContinuationIsTheSurfacesOwn )
{
	// The ions' lower edges stand for v_par = 0 and lie on E = mu/2 - 2; at B
	// and U the turning surface is E = mu B + U, lowest against the edge at
	// mu = 0, so f is read a gap of -2 - U below it.
	HeldPlasma held = plasma( { .cells = 2 } );
	double const top = 24.0;
	std::size_t const node = 5;
	DistributionCell const cell{ 0.0, 0.6*top, -2.0, 0.3*top - 2.0, top, top, true };
	held.species[ 0 ].surfaces[ node ] = DistributionSurface( ionMass, 0, { cell }, { 1.0 }, { 0.0 } );
	DistributionPressure const p( held );
	double const x = held.cells.nodes()[ node ], z = 0.1, B = 1.1;
	// A radius where the ions' energy is under the edge, and one where not.
	for ( double const R : { 0.4, 6.0 } )
	{
		double const U = p.potentialEnergy( 0, x, R, z ).value;
		BOOST_TEST( std::abs( p.continuation( 0, node, R, z, B ) - std::max( 0.0, -2.0 - U )/( top + 2.0 ) ) < 1.0e-14 );
	}
	BOOST_TEST( p.continuation( 0, node, 6.0, z, B ) > 0.1 );
	BOOST_TEST( p.continuation( 1, node, 6.0, z, B ) == 0.0 );
	DistributionPressure const closed( plasma( { .cells = 2, .asCells = false } ) );
	BOOST_TEST( closed.continuation( 0, node, 6.0, z, B ) == 0.0 );
}

BOOST_AUTO_TEST_CASE( slopesThatDoNotBelongToTheValuesAreReported )
{
	BOOST_TEST( tabulated( { .cells = 12 }, 4, 4 ).disagreement().relative < 1.0e-4 );
	BOOST_TEST( tabulated( { .cells = 12, .slopeScale = 1.2 }, 4, 4 ).disagreement().relative > 1.0e-2 );
	// One surface's, in transport cell 7.
	HeldPlasma held = plasma( { .cells = 12 } );
	held.species[ 1 ].surfaces[ 29 ] = surface( electronMass, held.cells.nodes()[ 29 ], 0.0, 1.5 );
	DistributionPressure p( held );
	p.tabulate( ranges( 12, 4 ), 4 );
	BOOST_TEST( p.disagreement().relative > 1.0e-3 );
	BOOST_TEST( p.disagreement().cell == 7u );
}

BOOST_AUTO_TEST_CASE( whatItCannotReadIsRefused )
{
	auto const refused = []( std::function<void( HeldPlasma & )> const &change, bool asCells = true )
	{
		HeldPlasma held = plasma( { .cells = 2, .asCells = asCells } );
		change( held );
		BOOST_CHECK_THROW( DistributionPressure{ held }, std::invalid_argument );
	};
	refused( []( HeldPlasma &p ) { p.species.clear(); } );
	refused( []( HeldPlasma &p ) { p.species[ 0 ].mass = 0.0; } );
	refused( []( HeldPlasma &p ) { p.species[ 0 ].surfaces.pop_back(); } );
	refused( []( HeldPlasma &p ) { p.species[ 0 ].surfaces.clear(); } );
	refused( []( HeldPlasma &p ) { p.species[ 1 ].surfaces[ 3 ] = surface( electronMass, 0.3, 0.0, 1.0, false ); } );
	refused( []( HeldPlasma &p ) { p.rotation.slope.pop_back(); } );
	refused( []( HeldPlasma &p ) { p.midplaneRadius.value[ 2 ] = 0.0; } );
	refused( []( HeldPlasma &p ) { p.potential.profile.value.pop_back(); } );
	refused( []( HeldPlasma &p ) { p.potential.high = p.potential.low; } );
	refused( []( HeldPlasma &p ) { p.species[ 0 ].maxwellians[ 0 ].temperature.value[ 1 ] = -1.0; }, false );
	refused( []( HeldPlasma &p ) { p.species[ 0 ].maxwellians[ 0 ].density.slope.clear(); }, false );

	DistributionPressure p( plasma( { .cells = 2 } ) );
	BOOST_CHECK_THROW( p.at( 0.3, 0.5, 0.1, 2.0 ), std::logic_error );
	BOOST_CHECK_THROW( p.species( 0, 0.3, 0.5, 0.1, 2.0 ), std::logic_error );
	BOOST_CHECK_THROW( p.fieldStrength( 0.3, 0.5, 0.1, 2.0 ), std::logic_error );
	auto const rangeRefused = [ & ]( std::function<void( std::vector<PressureRange> & )> const &change )
	{
		std::vector<PressureRange> range = ranges( 2, 3 );
		change( range );
		BOOST_CHECK_THROW( p.tabulate( range, 3 ), std::invalid_argument );
	};
	using Ranges = std::vector<PressureRange>;
	rangeRefused( []( Ranges &r ) { r.pop_back(); } );
	rangeRefused( []( Ranges &r ) { r[ 1 ].field[ 0 ] = 0.0; } );
	rangeRefused( []( Ranges &r ) { r[ 1 ].field[ 2 ] = r[ 1 ].field[ 1 ]; } );
	rangeRefused( []( Ranges &r ) { r[ 1 ].field.pop_back(); } );
	rangeRefused( []( Ranges &r ) { r[ 1 ].potentialHigh[ 4 ] = r[ 1 ].potentialLow[ 4 ]; } );
	rangeRefused( []( Ranges &r ) { r[ 1 ].potentialLow.pop_back(); } );
	BOOST_CHECK_THROW( p.tabulate( ranges( 2, 1 ), 3 ), std::invalid_argument );
	BOOST_CHECK_THROW( p.tabulate( ranges( 2, 3 ), 1 ), std::invalid_argument );
	BOOST_CHECK_NO_THROW( p.tabulate( ranges( 2, 2 ), 2 ) );
	BOOST_CHECK_NO_THROW( p.at( 0.3, 0.5, 0.1, 2.0 ) );
}
