// Unit tests for a function of psi_N handed over on MaNTA's discontinuous
// Galerkin nodes, values and slopes: meq::TransportCells, ANISOTROPY-PLAN.md
// AN-7b.
//
// What is asserted:
//
//   * the nodes are MaNTA's: the Chebyshev nodes of the first kind;
//   * a polynomial of degree k + 1 comes back exactly with its derivatives;
//   * a smooth function's value converges at k + 2, its slope at k + 1;
//   * the slope read at a node is the handed one whatever the values are, and
//     the values fix the constant alone;
//   * the value, slope and curvature are one function's;
//   * disagreement() is zero for data that agree and the variation across a
//     cell for slopes that are zero;
//   * a point is read on its own cell, and what cannot be read is refused.

#define BOOST_TEST_MODULE TransportCellsTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/TransportCells.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <vector>

namespace
{
	using meq::CellwiseValue;
	using meq::NodalProfile;
	using meq::TransportCells;

	using Function = std::function<double( double )>;

	NodalProfile sample( TransportCells const &cells, Function const &value, Function const &slope )
	{
		NodalProfile profile;
		for ( double const x : cells.nodes() )
		{
			profile.value.push_back( value( x ) );
			profile.slope.push_back( slope( x ) );
		}
		return profile;
	}

	std::vector<double> uniform( int count )
	{
		std::vector<double> faces;
		for ( int i = 0; i <= count; ++i )
			faces.push_back( double( i )/count );
		return faces;
	}

	/// Faces gathered at both ends, as MaNTA's are.
	std::vector<double> const gathered = { 0.0, 0.0028, 0.013, 0.1, 0.45, 0.9, 0.98, 1.0 };
}

BOOST_AUTO_TEST_CASE( theNodesAreMantasOwn )
{
	double const pi = std::numbers::pi;
	TransportCells const cells( gathered, 3 );
	BOOST_TEST( cells.cellCount() == 7u );
	BOOST_TEST( cells.nodesPerCell() == 4u );
	BOOST_TEST_REQUIRE( cells.nodes().size() == 28u );
	BOOST_TEST( cells.nodeCount() == 28u );
	// The fourth cell, [ 0.1, 0.45 ].
	double const t[ 4 ] = { -std::cos( pi/8.0 ), -std::cos( 3.0*pi/8.0 ), std::cos( 3.0*pi/8.0 ), std::cos( pi/8.0 ) };
	for ( std::size_t j = 0; j < 4; ++j )
		BOOST_TEST( std::abs( cells.nodes()[ 12 + j ] - ( 0.275 + 0.175*t[ j ] ) ) < 1.0e-15 );
	BOOST_TEST( std::is_sorted( cells.nodes().begin(), cells.nodes().end() ) );
	BOOST_TEST( TransportCells( { 0.2, 0.6 }, 0 ).nodes()[ 0 ] == 0.4 );
}

BOOST_AUTO_TEST_CASE( aPolynomialOneDegreeHigherComesBackExactly )
{
	for ( int const degree : { 0, 1, 2, 3, 6 } )
	{
		TransportCells const cells( gathered, degree );
		int const power = degree + 1;
		Function const value = [ & ]( double x ) { return 0.7 + 2.0*std::pow( x - 0.4, power ); };
		Function const slope = [ & ]( double x ) { return 2.0*power*std::pow( x - 0.4, power - 1 ); };
		Function const curvature = [ & ]( double x ) { return power < 2 ? 0.0 : 2.0*power*( power - 1 )*std::pow( x - 0.4, power - 2 ); };
		NodalProfile const profile = sample( cells, value, slope );
		for ( double const x : { 0.0, 0.001, 0.05, 0.31, 0.45, 0.77, 0.995, 1.0 } )
		{
			CellwiseValue const g = cells.evaluate( profile, x );
			double const width = 0.0028;
			BOOST_TEST_CONTEXT( "degree " << degree << " x " << x )
			{
				BOOST_TEST( std::abs( g.value - value( x ) ) < 1.0e-13 );
				BOOST_TEST( std::abs( g.slope - slope( x ) ) < 1.0e-12 );
				BOOST_TEST( std::abs( g.curvature - curvature( x ) ) < 1.0e-13*( degree + 1 )*( degree + 1 )/width );
			}
		}
		BOOST_TEST( cells.disagreement( profile ).relative < 1.0e-13 );
	}
}

BOOST_AUTO_TEST_CASE( aSmoothFunctionConvergesAtMantasOwnOrders )
{
	Function const value = []( double x ) { return std::exp( std::sin( 5.0*x ) ); };
	Function const slope = [ & ]( double x ) { return 5.0*std::cos( 5.0*x )*value( x ); };
	for ( int const degree : { 1, 2, 3 } )
	{
		std::vector<double> values, slopes, misses;
		for ( int const count : { 8, 16, 32 } )
		{
			TransportCells const cells( uniform( count ), degree );
			NodalProfile const profile = sample( cells, value, slope );
			double worst = 0.0, worstSlope = 0.0;
			for ( int i = 0; i <= 1000; ++i )
			{
				double const x = i/1000.0;
				CellwiseValue const g = cells.evaluate( profile, x );
				worst = std::max( worst, std::abs( g.value - value( x ) ) );
				worstSlope = std::max( worstSlope, std::abs( g.slope - slope( x ) ) );
			}
			values.push_back( worst );
			slopes.push_back( worstSlope );
			misses.push_back( cells.disagreement( profile ).relative );
		}
		BOOST_TEST_CONTEXT( "degree " << degree )
		{
			BOOST_TEST( std::log2( values[ 1 ]/values[ 2 ] ) > degree + 1.8 );
			BOOST_TEST( std::log2( slopes[ 1 ]/slopes[ 2 ] ) > degree + 0.8 );
			BOOST_TEST( std::log2( misses[ 1 ]/misses[ 2 ] ) > degree + 1.8 );
		}
	}
}

BOOST_AUTO_TEST_CASE( theSlopeIsTheHandedOneAndTheValuesFixTheConstantAlone )
{
	std::mt19937 engine( 5 );
	std::uniform_real_distribution<double> random( -1.0, 1.0 );
	TransportCells const cells( gathered, 3 );
	NodalProfile profile;
	for ( std::size_t j = 0; j < cells.nodeCount(); ++j )
	{
		profile.value.push_back( random( engine ) );
		profile.slope.push_back( random( engine ) );
	}
	double sum = 0.0;
	for ( double const weight : cells.mean() )
	{
		BOOST_TEST( weight > 0.0 );
		sum += weight;
	}
	BOOST_TEST( std::abs( sum - 1.0 ) < 1.0e-15 );
	for ( std::size_t c = 0; c < cells.cellCount(); ++c )
	{
		double total = 0.0;
		std::vector<double> miss( 4 );
		cells.misses( c, profile.value.data() + 4*c, profile.slope.data() + 4*c, miss.data() );
		for ( std::size_t j = 0; j < 4; ++j )
		{
			CellwiseValue const g = cells.evaluate( profile, cells.nodes()[ 4*c + j ] );
			BOOST_TEST( std::abs( g.slope - profile.slope[ 4*c + j ] ) < 1.0e-13 );
			BOOST_TEST( std::abs( g.value - profile.value[ 4*c + j ] - miss[ j ] ) < 1.0e-14 );
			total += cells.mean()[ j ]*miss[ j ];
		}
		BOOST_TEST( std::abs( total ) < 1.0e-15 );
	}

	// One function: inside a cell the slope and curvature are differences'.
	for ( double const x : { 0.05, 0.3, 0.7, 0.95 } )
	{
		double const h = 1.0e-4;
		CellwiseValue const g = cells.evaluate( profile, x ), up = cells.evaluate( profile, x + h ), down = cells.evaluate( profile, x - h );
		BOOST_TEST( std::abs( ( up.value - down.value )/( 2.0*h ) - g.slope ) < 1.0e-4 );
		BOOST_TEST( std::abs( ( up.slope - down.slope )/( 2.0*h ) - g.curvature ) < 1.0e-2*( 1.0 + std::abs( g.curvature ) ) );
	}
}

BOOST_AUTO_TEST_CASE( slopesThatDoNotBelongToTheValuesAreSeen )
{
	// v = 1 + x with its slope left at zero: g is the cell's mean, and misses
	// by half a cell's variation at the outermost node.
	TransportCells const cells( { 0.0, 0.5, 1.0 }, 1 );
	NodalProfile const profile = sample( cells, []( double x ) { return 1.0 + x; }, []( double ) { return 0.0; } );
	TransportCells::Disagreement const found = cells.disagreement( profile );
	double const reach = 0.25*std::cos( std::numbers::pi/4.0 );
	BOOST_TEST( found.cell == 0u );
	BOOST_TEST( std::abs( found.relative - reach/( 1.25 + reach ) ) < 1.0e-15 );
}

BOOST_AUTO_TEST_CASE( aPointIsReadOnItsOwnCell )
{
	TransportCells const cells( { 0.0, 0.25, 0.5, 1.0 }, 1 );
	BOOST_TEST( cells.cell( 0.0 ) == 0u );
	BOOST_TEST( cells.cell( 0.2499 ) == 0u );
	BOOST_TEST( cells.cell( 0.25 ) == 1u );
	BOOST_TEST( cells.cell( 0.75 ) == 2u );
	BOOST_TEST( cells.cell( 1.0 ) == 2u );
	BOOST_TEST( cells.cell( -0.1 ) == 0u );
	BOOST_TEST( cells.cell( 1.1 ) == 2u );
}

BOOST_AUTO_TEST_CASE( whatItCannotReadIsRefused )
{
	double const nan = std::numeric_limits<double>::quiet_NaN();
	BOOST_CHECK_THROW( TransportCells( { 0.0 }, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( TransportCells( {}, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( TransportCells( { 0.0, 0.5, 0.5 }, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( TransportCells( { 0.0, nan }, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( TransportCells( { 0.0, 1.0 }, -1 ), std::invalid_argument );
	BOOST_CHECK_THROW( TransportCells( { 0.0, 1.0 }, int( meq::transportMaxNodes ) ), std::invalid_argument );
	TransportCells const cells( { 0.0, 1.0 }, 1 );
	BOOST_CHECK_THROW( cells.evaluate( { { 1.0 }, { 1.0, 1.0 } }, 0.5 ), std::invalid_argument );
	BOOST_CHECK_THROW( cells.disagreement( { { 1.0, 1.0 }, { 1.0 } } ), std::invalid_argument );
	BOOST_CHECK_THROW( cells.check( { { 1.0, nan }, { 1.0, 1.0 } }, "a profile" ), std::invalid_argument );
	BOOST_CHECK_NO_THROW( cells.check( { { 1.0, 1.0 }, { 1.0, 1.0 } }, "a profile" ) );
}
