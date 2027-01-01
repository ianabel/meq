// Unit tests for the velocity moments of a distribution given as polynomials
// on cells of ( E, mu ): meq::DistributionSurface, ANISOTROPY-PLAN.md AN-7a.
//
// What is asserted:
//
//   * f_s = 1 below an energy, whatever B and U: the sphere's density and
//     pressure and their derivatives, in closed form;
//   * on a random f_s that jumps across every cell edge, dp_par/dB =
//     ( p_par - p_perp )/B and dp_par/dU = -n, which hold for ANY f_s, and
//     the four derivatives returned, each against a central difference;
//   * more points in mu change nothing above round-off, with the turning
//     surface through cells, along an edge and through a vertex;
//   * a cell cut in two is the cell;
//   * a bi-Maxwellian's closed form, at order k + 1 or better in the mesh;
//   * with the factor exp( -E/T ), a Maxwellian on cells many T high is its
//     closed form, and so is its psi_N-slope, whose cells hold dT/dpsi_N; and
//     every assertion above holds of a jumping f_s with the factor;
//   * f_s below an open edge is its cell's polynomial on that edge, times the
//     factor, how far is reported, and below any other edge it is zero; and at
//     a triangle's apex that magnifies no error in the coefficients;
//   * behind places a particle has to have passed, f_s counts above all of
//     them alone: the moments of the same polynomial on cells that end on
//     their envelope; the derivatives hold them still, and the two relations
//     above hold; places that never rise over the point change no bit;
//   * the slope set is the value set's arithmetic;
//   * a cell, a coefficient list, a mass or a field it cannot read is refused.

#define BOOST_TEST_MODULE DistributionMomentsTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/DistributionMoments.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numbers>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace
{
	using meq::DistributionCell;
	using meq::DistributionMoments;
	using meq::DistributionSurface;

	using Shape = std::function<double( double energy, double moment )>;

	/// T of the factor exp( -E/T ): none, and one a cell of the random
	/// f_s's mesh is up to two of.
	constexpr double noFactor = std::numeric_limits<double>::infinity();
	constexpr std::array<double, 2> factors = { noFactor, 0.6 };

	/// @a shape at every cell's nodes, in DistributionSurface's order.
	std::vector<double> sample( std::vector<DistributionCell> const &cells, int degree, Shape const &shape )
	{
		std::vector<double> const nodes = meq::distributionNodes( degree );
		std::vector<double> values;
		for ( DistributionCell const &cell : cells )
			for ( double const eta : nodes )
				for ( double const xi : nodes )
				{
					double const lower = cell.lowerAtLow + eta*( cell.lowerAtHigh - cell.lowerAtLow );
					double const upper = cell.upperAtLow + eta*( cell.upperAtHigh - cell.upperAtLow );
					values.push_back( shape( lower + xi*( upper - lower ),
					                         cell.momentLow + eta*( cell.momentHigh - cell.momentLow ) ) );
				}
		return values;
	}

	/// The wedge B0 mu <= E <= top, 0 <= mu <= top/B0, in @a columns by
	/// @a rows cells graded towards the origin, its lower edge v_par = 0 at
	/// B0 and the last column's cells triangles.
	std::vector<DistributionCell> wedge( double field, double top, int columns, int rows, bool open )
	{
		std::vector<DistributionCell> cells;
		double const momentMax = top/field;
		auto const graded = []( int i, int n ) { double const t = double( i )/n; return t*t; };
		for ( int c = 0; c < columns; ++c )
		{
			double const low = momentMax*graded( c, columns );
			double const high = momentMax*graded( c + 1, columns );
			for ( int r = 0; r < rows; ++r )
			{
				auto const energy = [ & ]( double moment, int row )
				{
					return row == rows ? top : field*moment + graded( row, rows )*( top - field*moment );
				};
				DistributionCell cell;
				cell.momentLow = low;
				cell.momentHigh = high;
				cell.lowerAtLow = energy( low, r );
				cell.lowerAtHigh = energy( high, r );
				cell.upperAtLow = energy( low, r + 1 );
				cell.upperAtHigh = energy( high, r + 1 );
				cell.openBelow = open && r == 0;
				cells.push_back( cell );
			}
		}
		return cells;
	}

	DistributionMoments at( DistributionSurface const &surface, double field, double potential )
	{
		DistributionMoments value, slope;
		surface.moments( field, potential, value, slope );
		return value;
	}

	std::array<double, 7> list( DistributionMoments const &m )
	{
		return { m.density, m.pressureParallel, m.pressurePerpendicular, m.densityByField,
		         m.densityByPotential, m.perpendicularByField, m.perpendicularByPotential };
	}

	/// A random f_s on the wedge at B0 = 1, top 3: nothing continuous.
	std::vector<double> randomValues( std::size_t count, unsigned seed )
	{
		std::mt19937 engine( seed );
		std::uniform_real_distribution<double> uniform( 0.2, 1.8 );
		std::vector<double> values( count );
		for ( double &v : values )
			v = uniform( engine );
		return values;
	}

	std::size_t countOf( std::vector<DistributionCell> const &cells, int degree )
	{
		return cells.size()*static_cast<std::size_t>( ( degree + 1 )*( degree + 1 ) );
	}
}

BOOST_AUTO_TEST_CASE( aConstantBelowAnEnergyIsTheSphere )
{
	double const pi = std::numbers::pi;
	double const mass = 1.7, top = 3.0;
	for ( int const degree : { 0, 1, 3 } )
	{
		std::vector<DistributionCell> const cells = wedge( 0.9, top, 3, 4, false );
		DistributionSurface const surface( mass, degree, cells, std::vector<double>( countOf( cells, degree ), 1.0 ) );
		for ( double const field : { 0.9, 0.9001, 1.3, 7.0, 40.0 } )
			for ( double const potential : { 0.0, 0.01, 1.1, 2.9 } )
			{
				double const kinetic = top - potential;
				double const speed = std::sqrt( 2.0*kinetic/mass );
				double const density = 4.0*pi/3.0*speed*speed*speed;
				double const pressure = density*mass*speed*speed/5.0;
				DistributionMoments const m = at( surface, field, potential );
				BOOST_TEST_CONTEXT( "degree " << degree << " B " << field << " U " << potential )
				{
					BOOST_TEST( std::abs( m.density/density - 1.0 ) < 2.0e-13 );
					BOOST_TEST( std::abs( m.pressureParallel/pressure - 1.0 ) < 2.0e-13 );
					BOOST_TEST( std::abs( m.pressurePerpendicular/pressure - 1.0 ) < 2.0e-13 );
					// Isotropic: nothing depends on B at fixed U.
					BOOST_TEST( std::abs( m.densityByField )*field < 2.0e-11*density );
					BOOST_TEST( std::abs( m.perpendicularByField )*field < 2.0e-11*pressure );
					BOOST_TEST( std::abs( m.densityByPotential*kinetic/( -1.5*density ) - 1.0 ) < 2.0e-11 );
					BOOST_TEST( std::abs( m.perpendicularByPotential/( -density ) - 1.0 ) < 2.0e-11 );
				}
			}
	}
}

BOOST_AUTO_TEST_CASE( theDerivativesAreTheIntegralsOwnOnAJumpingDistribution )
{
	int const degree = 3;
	std::vector<DistributionCell> const cells = wedge( 1.0, 3.0, 4, 4, false );

	// Away from a vertex the moments are smooth over the step, so a
	// Richardson-extrapolated difference reaches about 1e-9.
	auto const difference = []( std::function<double( double )> const &g, double x, double h )
	{
		double const coarse = ( g( x + h ) - g( x - h ) )/( 2.0*h );
		double const fine = ( g( x + 0.5*h ) - g( x - 0.5*h ) )/h;
		return ( 4.0*fine - coarse )/3.0;
	};
	double const step = 1.0e-4;
	for ( double const temperature : factors )
	{
		DistributionSurface const surface( 1.3, degree, cells, randomValues( countOf( cells, degree ), 7 ), {}, temperature );
		for ( double const field : { 1.21, 1.77, 5.3 } )
			for ( double const potential : { 0.037, 0.41, 1.63 } )
			{
				DistributionMoments const m = at( surface, field, potential );
				auto const byField = [ & ]( double DistributionMoments::*member )
				{
					return difference( [ & ]( double b ) { return at( surface, b, potential ).*member; }, field, step );
				};
				auto const byPotential = [ & ]( double DistributionMoments::*member )
				{
					return difference( [ & ]( double u ) { return at( surface, field, u ).*member; }, potential, step );
				};
				BOOST_TEST_CONTEXT( "T " << temperature << " B " << field << " U " << potential )
				{
					double const density = m.density, pressure = m.pressureParallel;
					BOOST_TEST( std::abs( byField( &DistributionMoments::pressureParallel )
					                      - ( m.pressureParallel - m.pressurePerpendicular )/field ) < 1.0e-8*pressure );
					BOOST_TEST( std::abs( byPotential( &DistributionMoments::pressureParallel ) + density ) < 1.0e-8*density );
					BOOST_TEST( std::abs( byField( &DistributionMoments::density ) - m.densityByField ) < 1.0e-6*density );
					BOOST_TEST( std::abs( byPotential( &DistributionMoments::density ) - m.densityByPotential ) < 1.0e-6*density );
					BOOST_TEST( std::abs( byField( &DistributionMoments::pressurePerpendicular ) - m.perpendicularByField ) < 1.0e-6*pressure );
					BOOST_TEST( std::abs( byPotential( &DistributionMoments::pressurePerpendicular ) - m.perpendicularByPotential ) < 1.0e-6*density );
				}
			}
	}
}

BOOST_AUTO_TEST_CASE( morePointsChangeNothing )
{
	int const degree = 3;
	std::vector<DistributionCell> const cells = wedge( 1.0, 3.0, 4, 4, false );
	std::vector<double> const values = randomValues( countOf( cells, degree ), 11 );

	// U = 0 at B = 1 lays the turning surface along the lower edge; the
	// others put it through a vertex, next to one, and across cells.
	DistributionCell const &inner = cells[ 5 ];
	double const vertexField = 1.4;
	double const vertexPotential = inner.lowerAtHigh - vertexField*inner.momentHigh;
	std::vector<std::array<double, 2>> const points = {
		{ 1.0, 0.0 }, { 1.0, 1.0e-9 }, { 1.0 + 1.0e-9, 0.0 }, { 1.31, 0.29 }, { 2.6, 0.0 }, { 11.0, 0.8 },
		{ vertexField, vertexPotential }, { vertexField, vertexPotential + 1.0e-7 }, { vertexField, vertexPotential - 1.0e-12 } };
	// The coldest factor's cells are up to 26 T high.
	for ( double const temperature : { noFactor, 0.6, 0.05 } )
	{
		DistributionSurface const surface( 1.0, degree, cells, values, {}, temperature );
		DistributionSurface finer( 1.0, degree, cells, values, {}, temperature );
		finer.setExtraPoints( 16 );
		for ( auto const &[ field, potential ] : points )
		{
			DistributionMoments const coarse = at( surface, field, potential );
			std::array<double, 7> const a = list( coarse ), b = list( at( finer, field, potential ) );
			BOOST_TEST_CONTEXT( "T " << temperature << " B " << field << " U " << potential )
			{
				for ( std::size_t i = 0; i < 3; ++i )
					BOOST_TEST( std::abs( a[ i ] - b[ i ] ) < 1.0e-12*std::abs( b[ i ] ) );
				for ( std::size_t i = 3; i < 7; ++i )
					BOOST_TEST( std::abs( a[ i ] - b[ i ] ) < 1.0e-10*( std::abs( b[ i ] ) + coarse.density ) );
			}
		}
	}
}

BOOST_AUTO_TEST_CASE( aCellCutInTwoIsTheCell )
{
	int const degree = 2;
	Shape const shape = []( double energy, double moment )
	{
		return 1.0 + 0.3*energy - 0.2*moment + 0.11*energy*moment - 0.07*energy*energy + 0.05*moment*moment;
	};
	// Fixed-mu sides and parallel edges: the shape is in every piece's space.
	DistributionCell whole;
	whole.momentLow = 0.2;
	whole.momentHigh = 1.4;
	whole.lowerAtLow = 0.5;
	whole.lowerAtHigh = 1.1;
	whole.upperAtLow = 2.0;
	whole.upperAtHigh = 2.6;
	DistributionCell low = whole, high = whole;
	low.momentHigh = high.momentLow = 0.8;
	low.lowerAtHigh = high.lowerAtLow = 0.8;
	low.upperAtHigh = high.upperAtLow = 2.3;
	DistributionCell under = high, over = high;
	under.upperAtLow = over.lowerAtLow = 1.3;
	under.upperAtHigh = over.lowerAtHigh = 1.6;

	std::vector<DistributionCell> const one = { whole }, three = { low, under, over };
	for ( double const temperature : factors )
	{
		DistributionSurface const a( 1.0, degree, one, sample( one, degree, shape ), {}, temperature );
		DistributionSurface const b( 1.0, degree, three, sample( three, degree, shape ), {}, temperature );
		for ( double const field : { 0.3, 1.0, 1.5, 2.2 } )
			for ( double const potential : { -1.13, 0.1, 0.6 } )
			{
				std::array<double, 7> const p = list( at( a, field, potential ) ), q = list( at( b, field, potential ) );
				BOOST_TEST_CONTEXT( "T " << temperature << " B " << field << " U " << potential )
					for ( std::size_t i = 0; i < 7; ++i )
						BOOST_TEST( std::abs( p[ i ] - q[ i ] ) < 1.0e-11*( std::abs( p[ i ] ) + p[ 0 ] ) );
			}
	}
}

BOOST_AUTO_TEST_CASE( aMaxwellianIsItsClosedFormOnCellsManyTemperaturesHigh )
{
	// f = N exp( -E/T ) and its slope, N and T both moving with psi_N:
	// df/dpsi_N = ( N' + N T' E/T^2 ) exp( -E/T ), linear in E on each cell.
	// At ( B, U ), n = N ( 2 pi T/m )^{3/2} exp( -U/T ) and both pressures n T.
	double const mass = 1.3, temperature = 0.8, amount = 1.7, amountSlope = -0.9, temperatureSlope = 0.35;
	double const top = 48.0*temperature;
	Shape const value = [ & ]( double, double ) { return amount; };
	Shape const slope = [ & ]( double energy, double )
	{
		return amountSlope + amount*temperatureSlope*energy/( temperature*temperature );
	};
	// One triangle 48 T high, and a mesh whose outermost cells are 17 T.
	for ( auto const &[ degree, side ] : { std::pair{ 1, 1 }, { 3, 1 }, { 1, 5 }, { 2, 5 }, { 4, 5 } } )
	{
		std::vector<DistributionCell> const cells = wedge( 0.9, top, side, side, false );
		DistributionSurface const surface( mass, degree, cells, sample( cells, degree, value ), sample( cells, degree, slope ), temperature );
		for ( double const field : { 0.9, 1.3, 6.0, 40.0 } )
			for ( double const potential : { 0.0, 0.01, 0.7, 3.1 } )
			{
				double const density = amount*std::pow( 2.0*std::numbers::pi*temperature/mass, 1.5 )*std::exp( -potential/temperature );
				double const pressure = density*temperature;
				double const densitySlope = density*( amountSlope/amount + ( 1.5 + potential/temperature )*temperatureSlope/temperature );
				double const pressureSlope = densitySlope*temperature + density*temperatureSlope;
				DistributionMoments f, fSlope;
				surface.moments( field, potential, f, fSlope );
				BOOST_TEST_CONTEXT( "degree " << degree << ", " << side << " a side, B " << field << " U " << potential )
				{
					BOOST_TEST( std::abs( f.density/density - 1.0 ) < 1.0e-12 );
					BOOST_TEST( std::abs( f.pressureParallel/pressure - 1.0 ) < 1.0e-12 );
					BOOST_TEST( std::abs( f.pressurePerpendicular/pressure - 1.0 ) < 1.0e-12 );
					BOOST_TEST( std::abs( f.densityByPotential*temperature/density + 1.0 ) < 1.0e-10 );
					BOOST_TEST( std::abs( f.perpendicularByPotential/density + 1.0 ) < 1.0e-10 );
					BOOST_TEST( std::abs( f.densityByField )*field < 1.0e-10*density );
					BOOST_TEST( std::abs( f.perpendicularByField )*field < 1.0e-10*pressure );
					BOOST_TEST( std::abs( fSlope.density - densitySlope ) < 1.0e-12*density );
					BOOST_TEST( std::abs( fSlope.pressureParallel - pressureSlope ) < 1.0e-12*pressure );
					BOOST_TEST( std::abs( fSlope.pressurePerpendicular - pressureSlope ) < 1.0e-12*pressure );
				}
			}
	}
}

BOOST_AUTO_TEST_CASE( aBiMaxwellianConvergesToItsClosedForm )
{
	// f = N exp( -( E - mu B0 )/Tpar - mu B0/Tperp ). At ( B, U ), with
	// c = ( B - B0 )/Tpar + B0/Tperp, n = N exp( -U/Tpar )( 2 pi B/( m c ) )
	// ( 2 pi Tpar/m )^1/2, p_par = n Tpar and p_perp = n B/c.
	double const pi = std::numbers::pi;
	double const mass = 1.0, reference = 1.0, parallel = 1.0, perpendicular = 1.6, top = 48.0;
	Shape const shape = [ & ]( double energy, double moment )
	{
		return std::exp( -( energy - moment*reference )/parallel - moment*reference/perpendicular );
	};
	for ( int const degree : { 1, 2, 3 } )
	{
		// The rate is over the whole ladder: a rung's own is uneven, since a
		// point's turning surface meets each mesh's cells differently.
		std::vector<double> moments, derivatives;
		for ( int const cells : { 16, 32, 64, 128 } )
		{
			std::vector<DistributionCell> const mesh = wedge( reference, top, cells, cells, false );
			DistributionSurface const surface( mass, degree, mesh, sample( mesh, degree, shape ) );
			double worst = 0.0, worstDerivative = 0.0;
			for ( double const field : { 1.0, 1.7, 6.0 } )
				for ( double const potential : { 0.0, 0.8 } )
				{
					double const c = ( field - reference )/parallel + reference/perpendicular;
					double const density = std::exp( -potential/parallel )*2.0*pi*field/( mass*c )*std::sqrt( 2.0*pi*parallel/mass );
					double const byField = density*( 1.0/field - 1.0/( parallel*c ) );
					double const across = density*field/c;
					double const acrossByField = byField*field/c + density/c - density*field/( parallel*c*c );
					DistributionMoments const m = at( surface, field, potential );
					worst = std::max( { worst, std::abs( m.density/density - 1.0 ),
					                    std::abs( m.pressureParallel/( density*parallel ) - 1.0 ),
					                    std::abs( m.pressurePerpendicular/across - 1.0 ) } );
					worstDerivative = std::max( { worstDerivative, std::abs( m.densityByPotential*parallel/density + 1.0 ),
					                              std::abs( m.densityByField - byField )*field/density,
					                              std::abs( m.perpendicularByPotential*parallel/across + 1.0 ),
					                              std::abs( m.perpendicularByField - acrossByField )*field/across } );
				}
			BOOST_TEST_MESSAGE( "degree " << degree << ", " << cells << " cells a side: worst moment error " << worst
			                    << ", worst derivative error " << worstDerivative );
			moments.push_back( worst );
			derivatives.push_back( worstDerivative );
		}
		BOOST_TEST_CONTEXT( "degree " << degree )
		{
			BOOST_TEST( std::log2( moments.front()/moments.back() )/3.0 > degree + 1.0 );
			BOOST_TEST( std::log2( derivatives.front()/derivatives.back() )/3.0 > degree );
		}
	}
}

BOOST_AUTO_TEST_CASE( belowAnOpenEdgeTheEdgesValueGoesOn )
{
	int const degree = 2;
	Shape const shape = []( double energy, double moment ) { return 1.0 + 0.2*energy + 0.1*moment*moment; };
	Shape const onTheEdge = [ & ]( double, double moment ) { return shape( 0.5 + moment, moment ); };
	DistributionCell cell;
	cell.momentLow = 0.0;
	cell.momentHigh = 1.0;
	cell.lowerAtLow = 0.5;
	cell.lowerAtHigh = 1.5;
	cell.upperAtLow = 2.5;
	cell.upperAtHigh = 3.5;
	// The continuation as a cell of its own under the first.
	DistributionCell under = cell;
	under.upperAtLow = 0.5;
	under.upperAtHigh = 1.5;
	under.lowerAtLow = -0.5;
	under.lowerAtHigh = 0.5;
	std::vector<DistributionCell> open = { cell }, closed = { cell }, two = { cell, under };
	open[ 0 ].openBelow = true;
	std::vector<double> stacked = sample( closed, degree, shape );
	std::vector<double> const below = sample( { under }, degree, onTheEdge );
	stacked.insert( stacked.end(), below.begin(), below.end() );

	for ( double const temperature : factors )
	{
		DistributionSurface const a( 1.0, degree, open, sample( open, degree, shape ), {}, temperature );
		DistributionSurface const b( 1.0, degree, two, stacked, {}, temperature );
		DistributionSurface const c( 1.0, degree, closed, sample( closed, degree, shape ), {}, temperature );

		// The turning surface under the edge everywhere, and across it either way.
		for ( auto const &[ field, potential ] : { std::pair{ 0.8, 0.1 }, { 0.8, 0.6 }, { 1.3, 0.3 } } )
		{
			std::array<double, 7> const p = list( at( a, field, potential ) ), q = list( at( b, field, potential ) );
			for ( std::size_t i = 0; i < 7; ++i )
				BOOST_TEST( std::abs( p[ i ] - q[ i ] ) < 1.0e-11*( std::abs( q[ i ] ) + q[ 0 ] ) );
			BOOST_TEST( at( c, field, potential ).density < 0.999*at( a, field, potential ).density );
		}

		// The gap is 0.4 at mu = 0 and 0.6 at mu = 1, of a cell 2 high.
		BOOST_TEST( std::abs( a.continuation( 0.8, 0.1 ) - 0.3 ) < 1.0e-14 );
		BOOST_TEST( a.continuation( 1.2, 0.6 ) == 0.0 );
		BOOST_TEST( c.continuation( 0.8, 0.1 ) == 0.0 );
	}
}

BOOST_AUTO_TEST_CASE( aTrianglesOpenEdgeDoesNotMagnifyItsCoefficients )
{
	// The apex is at mu = 1, where any step below the edge is many of the
	// cell's heights: what a coefficient is off by must come out as itself.
	int const degree = 3;
	DistributionCell cell;
	cell.momentHigh = 1.0;
	cell.lowerAtHigh = cell.upperAtHigh = 1.0;
	cell.upperAtLow = 0.05;
	cell.openBelow = true;
	std::vector<double> const one( countOf( { cell }, degree ), 1.0 );
	std::vector<double> off = one;
	for ( std::size_t i = 0; i < off.size(); ++i )
		off[ i ] += i%2 == 0 ? 1.0e-6 : -1.0e-6;
	for ( double const temperature : factors )
		for ( double const field : { 0.999, 0.98, 0.9 } )
		{
			std::array<double, 7> const p = list( at( DistributionSurface( 1.0, degree, { cell }, one, {}, temperature ), field, 0.0 ) );
			std::array<double, 7> const q = list( at( DistributionSurface( 1.0, degree, { cell }, off, {}, temperature ), field, 0.0 ) );
			for ( std::size_t i = 0; i < 3; ++i )
				BOOST_TEST( std::abs( q[ i ]/p[ i ] - 1.0 ) < 1.0e-4 );
		}
}

namespace
{
	/// Places between the point at ( B, U ) = ( 1.8, 0.1 ) and the midplane:
	/// the first is the highest to mu = 1/3, the second to 5/6, and the third
	/// nowhere.
	std::array<meq::PassedPlace, 3> const passed = { { { 0.55, 0.9 }, { 0.35, 1.5 }, { 0.2, 1.1 } } };
	constexpr double pointField = 1.8, pointPotential = 0.1;

	double envelope( double moment )
	{
		double out = 0.0;
		for ( meq::PassedPlace const &place : passed )
			out = std::max( out, place.potentialEnergy + place.field*moment );
		return out;
	}
}

BOOST_AUTO_TEST_CASE( behindABarrierOnlyWhatPassedItCounts )
{
	// One polynomial on the wedge, and on cells whose lower edges are the
	// envelope of the places and the turning surface, which need no places.
	Shape const shape = []( double E, double mu ) { return 1.0 + 0.7*E - 0.4*mu + 0.3*E*mu + 0.2*E*E; };
	double const top = 3.0;
	auto const floor = [ & ]( double mu ) { return std::max( envelope( mu ), pointPotential + pointField*mu ); };
	std::vector<DistributionCell> above;
	// The envelope's corners, and its end on the top.
	std::vector<double> const corners = { 0.0, 1.0/3.0, 5.0/6.0, ( top - pointPotential )/pointField };
	for ( std::size_t i = 0; i + 1 < corners.size(); ++i )
		above.push_back( { corners[ i ], corners[ i + 1 ], floor( corners[ i ] ), i + 2 == corners.size() ? top : floor( corners[ i + 1 ] ), top, top, false } );
	for ( double const T : factors )
		for ( bool const open : { false, true } )
		{
			std::vector<DistributionCell> const cells = wedge( 1.0, top, 5, 4, open );
			DistributionSurface const whole( 1.3, 2, cells, sample( cells, 2, shape ), {}, T );
			DistributionSurface const cut( 1.3, 2, above, sample( above, 2, shape ), {}, T );
			DistributionMoments value, slope;
			whole.moments( pointField, pointPotential, value, slope, passed );
			auto const have = list( value ), want = list( at( cut, pointField, pointPotential ) ), free = list( at( whole, pointField, pointPotential ) );
			// The cut cells' own derivatives carry their lower edges, which
			// stand still too.
			for ( std::size_t i = 0; i < 7; ++i )
				BOOST_TEST_CONTEXT( "moment " << i << ", T " << T << ", open " << open )
				{
					BOOST_TEST( std::abs( have[ i ] - want[ i ] ) < 1.0e-12*std::abs( want[ i ] ) );
					BOOST_TEST( std::abs( have[ i ] - free[ i ] ) > 5.0e-3*std::abs( free[ i ] ) );
				}
		}
}

BOOST_AUTO_TEST_CASE( behindABarrierTheDerivativesAreTheIntegralsOwn )
{
	// A jumping f_s, on a mesh made at a field above the point's in its open
	// part, so that the stretch under an open edge ends on the barrier too.
	for ( double const T : factors )
		for ( double const made : { 1.0, 2.1 } )
		{
			std::vector<DistributionCell> const cells = wedge( made, 3.0, 5, 4, true );
			DistributionSurface surface( 1.3, 2, cells, randomValues( countOf( cells, 2 ), 11 ), {}, T );
			DistributionMoments unused;
			auto const moments = [ & ]( double B, double U )
			{
				DistributionMoments out;
				surface.moments( B, U, out, unused, passed );
				return out;
			};
			double const B = pointField, U = pointPotential, h = 1.0e-5;
			DistributionMoments const m = moments( B, U );
			auto const byB = [ & ]( double DistributionMoments::*of ) { return ( moments( B + h, U ).*of - moments( B - h, U ).*of )/( 2.0*h ); };
			auto const byU = [ & ]( double DistributionMoments::*of ) { return ( moments( B, U + h ).*of - moments( B, U - h ).*of )/( 2.0*h ); };
			BOOST_TEST_CONTEXT( "T " << T << ", made at " << made )
			{
				double const n = m.density, p = m.pressureParallel;
				BOOST_TEST( std::abs( byU( &DistributionMoments::pressureParallel ) + n ) < 1.0e-6*n );
				BOOST_TEST( std::abs( byB( &DistributionMoments::pressureParallel ) - ( p - m.pressurePerpendicular )/B ) < 1.0e-6*p );
				BOOST_TEST( std::abs( byU( &DistributionMoments::density ) - m.densityByPotential ) < 1.0e-5*n );
				BOOST_TEST( std::abs( byB( &DistributionMoments::density ) - m.densityByField ) < 1.0e-5*n );
				BOOST_TEST( std::abs( byU( &DistributionMoments::pressurePerpendicular ) - m.perpendicularByPotential ) < 1.0e-5*n );
				BOOST_TEST( std::abs( byB( &DistributionMoments::pressurePerpendicular ) - m.perpendicularByField ) < 1.0e-5*p );
				surface.setExtraPoints( 6 );
				auto const more = list( moments( B, U ) ), few = list( m );
				for ( std::size_t i = 0; i < 7; ++i )
					BOOST_TEST( std::abs( more[ i ] - few[ i ] ) < 1.0e-12*std::max( n, p ) );
			}
		}
}

BOOST_AUTO_TEST_CASE( placesUnderThePointChangeNoBit )
{
	std::vector<DistributionCell> const cells = wedge( 1.0, 3.0, 5, 4, true );
	DistributionSurface const surface( 1.3, 2, cells, randomValues( countOf( cells, 2 ), 5 ), {}, 0.6 );
	std::array<meq::PassedPlace, 3> const under = { { { 0.0, 1.0 }, { 0.1, 1.8 }, { 0.05, 1.7 } } };
	DistributionMoments value, slope;
	surface.moments( pointField, pointPotential, value, slope, under );
	BOOST_TEST( list( value ) == list( at( surface, pointField, pointPotential ) ), boost::test_tools::per_element() );
}

BOOST_AUTO_TEST_CASE( theSlopeSetIsTheValueSetsArithmetic )
{
	int const degree = 2;
	std::vector<DistributionCell> const cells = wedge( 1.0, 3.0, 3, 3, true );
	std::vector<double> const f = randomValues( countOf( cells, degree ), 3 ), g = randomValues( countOf( cells, degree ), 5 );
	DistributionSurface const both( 1.0, degree, cells, f, g ), first( 1.0, degree, cells, f ), second( 1.0, degree, cells, g );
	DistributionMoments value, slope, none;
	both.moments( 1.6, 0.3, value, slope );
	BOOST_TEST( slope.density > 0.0 );
	BOOST_TEST( list( value ) == list( at( first, 1.6, 0.3 ) ), boost::test_tools::per_element() );
	BOOST_TEST( list( slope ) == list( at( second, 1.6, 0.3 ) ), boost::test_tools::per_element() );
	first.moments( 1.6, 0.3, value, none );
	BOOST_TEST( list( none ) == list( DistributionMoments() ), boost::test_tools::per_element() );
}

BOOST_AUTO_TEST_CASE( whatItCannotReadIsRefused )
{
	std::vector<DistributionCell> const cells = wedge( 1.0, 3.0, 2, 2, false );
	std::vector<double> const values( countOf( cells, 1 ), 1.0 );
	BOOST_CHECK_THROW( DistributionSurface( 0.0, 1, cells, values ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, -1, cells, values ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 2, cells, values ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, cells, values, { 1.0 } ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, {}, {} ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, cells, values, {}, 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, cells, values, {}, -1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, cells, values, {}, std::nan( "" ) ), std::invalid_argument );

	auto const broken = [ & ]( auto const &change )
	{
		std::vector<DistributionCell> bad = cells;
		change( bad[ 1 ] );
		BOOST_CHECK_THROW( DistributionSurface( 1.0, 1, bad, values ), std::invalid_argument );
	};
	broken( []( DistributionCell &cell ) { cell.momentHigh = cell.momentLow; } );
	broken( []( DistributionCell &cell ) { cell.momentLow = -0.1; } );
	broken( []( DistributionCell &cell ) { cell.upperAtLow = cell.lowerAtLow - 0.1; } );
	broken( []( DistributionCell &cell ) { cell.upperAtLow = cell.lowerAtLow; cell.upperAtHigh = cell.lowerAtHigh; } );
	broken( []( DistributionCell &cell ) { cell.upperAtHigh = std::nan( "" ); } );

	DistributionSurface const surface( 1.0, 1, cells, values );
	DistributionMoments value, slope;
	BOOST_CHECK_THROW( surface.moments( 0.0, 0.0, value, slope ), std::invalid_argument );
	BOOST_CHECK_THROW( surface.moments( 1.0, std::nan( "" ), value, slope ), std::invalid_argument );
}
