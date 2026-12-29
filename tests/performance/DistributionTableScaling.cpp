// What a given distribution's pressure costs a solve: the table's build and
// its reads, and the table's error against the ( E, mu ) cells it was made
// from (MEASUREMENTS.md M-790; ANISOTROPY-PLAN.md AN-7b).
//
// NOT a ctest: every figure is a timing. The size is GF1's as MaNTA hands it
// over: 24 transport cells at k = 3, so 96 surfaces, two species, 432 cells of
// ( E, mu ) a surface at degree 3, B from 1.45 to 6 T along a line and a
// barrier of 1.45 T at the throats. f_s is a Maxwellian less its value on the
// loss boundary, zero beyond it.
//
//   OMP_NUM_THREADS=15 ./DistributionTableScaling

#include "meq/DistributionPressure.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <functional>
#include <numbers>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace
{
	constexpr double charge = 1.602176634e-19;
	constexpr double ionMass = 3.3435837768e-27, electronMass = 9.1093837e-31;
	constexpr double centre = 1.45, throat = 6.0, halfLength = 1.5, barrier = 1.45;

	double temperature( double x ) { return 1.0e3*charge*( 0.3 + 14.0*std::pow( std::sin( std::numbers::pi*std::pow( x, 0.7 ) ), 2 ) ); }
	double density( double x ) { return 1.0e19*( 0.1 + 2.5*std::sin( std::numbers::pi*std::pow( x, 0.8 ) ) ); }
	double midplaneSquared( double x ) { return 0.02 + 0.18*x; }
	double fieldAt( double z ) { return centre + ( throat - centre )*std::pow( std::sin( 0.5*std::numbers::pi*z/halfLength ), 4 ); }
	double radiusSquared( double x, double z ) { return midplaneSquared( x )*centre/fieldAt( z ); }
	/// Both species' U is barrier T at the throat: the ions' centrifugal well
	/// is twice as deep, and phi halves it.
	double rotation( double x )
	{
		return std::sqrt( 4.0*barrier*temperature( x )/( ionMass*( midplaneSquared( x ) - radiusSquared( x, halfLength ) ) ) );
	}
	double potential( double x, double z )
	{
		return -0.25*ionMass*std::pow( rotation( x ), 2 )*( midplaneSquared( x ) - radiusSquared( x, z ) )/charge;
	}

	/// The harness's own data: a slope by a fourth-order difference.
	double slopeOf( std::function<double( double )> const &f, double x )
	{
		double const h = 1.0e-5*std::min( { 1.0, 100.0*x, 100.0*( 1.0 - x ) } );
		return ( 8.0*( f( x + h ) - f( x - h ) ) - ( f( x + 2.0*h ) - f( x - 2.0*h ) ) )/( 12.0*h );
	}

	meq::NodalProfile sample( meq::TransportCells const &cells, std::function<double( double )> const &f )
	{
		meq::NodalProfile out;
		for ( double const x : cells.nodes() )
		{
			out.value.push_back( f( x ) );
			out.slope.push_back( slopeOf( f, x ) );
		}
		return out;
	}

	meq::DistributionSurface surface( double mass, double x )
	{
		constexpr int columns = 24, inner = 8, rows = 18, degree = 3;
		double const T = temperature( x ), top = 14.0*T, corner = ( top - barrier*T )/throat;
		auto const edge = [ & ]( int column )
		{
			return column <= inner ? corner*std::pow( double( column )/inner, 1.5 )
			                       : corner + ( top/centre - corner )*double( column - inner )/( columns - inner );
		};
		auto const upper = [ & ]( double mu ) { return std::min( top, barrier*T + throat*mu ); };
		std::vector<meq::DistributionCell> cells;
		for ( int c = 0; c < columns; ++c )
			for ( int r = 0; r < rows; ++r )
			{
				double const low = edge( c ), high = edge( c + 1 );
				auto const energy = [ & ]( double mu, int row )
				{
					double const share = std::pow( double( row )/rows, 1.5 );
					return centre*mu + share*( ( mu == top/centre || c >= inner ? top : upper( mu ) ) - centre*mu );
				};
				meq::DistributionCell cell{ low, high, energy( low, r ), energy( high, r ), energy( low, r + 1 ), energy( high, r + 1 ), r == 0 };
				if ( c + 1 == columns )
					cell.lowerAtHigh = cell.upperAtHigh = top;
				cells.push_back( cell );
			}
		// f exp( E/T ) at fixed ( E, mu ), and df/dpsi_N times the same.
		auto const shape = [ & ]( double at, double E, double mu )
		{
			double const t = temperature( at );
			return density( at )*std::pow( mass/( 2.0*std::numbers::pi*t ), 1.5 )
			       *( std::exp( E/T - E/t ) - std::exp( E/T - barrier - mu*throat/t ) );
		};
		std::vector<double> value, slope;
		std::vector<double> const nodes = meq::distributionNodes( degree );
		for ( meq::DistributionCell const &cell : cells )
			for ( double const eta : nodes )
				for ( double const xi : nodes )
				{
					double const mu = cell.momentLow + eta*( cell.momentHigh - cell.momentLow );
					double const low = cell.lowerAtLow + eta*( cell.lowerAtHigh - cell.lowerAtLow );
					double const high = cell.upperAtLow + eta*( cell.upperAtHigh - cell.upperAtLow );
					double const E = low + xi*( high - low );
					value.push_back( shape( x, E, mu ) );
					slope.push_back( slopeOf( [ & ]( double at ) { return shape( at, E, mu ); }, x ) );
				}
		return meq::DistributionSurface( mass, degree, cells, value, slope, T );
	}

	double seconds()
	{
		return std::chrono::duration<double>( std::chrono::steady_clock::now().time_since_epoch() ).count();
	}
}

int main()
{
	// GF1's faces, 2026-12-26.
	meq::TransportCells const cells( { 0.0, 0.00279936, 0.0046656, 0.007776, 0.01296, 0.0216, 0.036, 0.06, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6,
	                                   0.7, 0.8, 0.9, 0.94, 0.964, 0.9784, 0.98704, 0.992224, 0.9953344, 0.99720064, 1.0 }, 3 );
	meq::HeldPlasma held{ cells, {}, sample( cells, rotation ), sample( cells, []( double x ) { return std::sqrt( midplaneSquared( x ) ); } ), {} };
	constexpr std::size_t knots = 65;
	held.potential.low = -halfLength;
	held.potential.high = halfLength;
	held.potential.count = knots;
	for ( double const x : cells.nodes() )
		for ( std::size_t i = 0; i < knots; ++i )
		{
			double const z = halfLength*( 2.0*double( i )/double( knots - 1 ) - 1.0 );
			held.potential.profile.value.push_back( potential( x, z ) );
			held.potential.profile.slope.push_back( slopeOf( [ z ]( double at ) { return potential( at, z ); }, x ) );
		}
	for ( auto const &[ mass, sign ] : { std::pair{ ionMass, 1.0 }, { electronMass, -1.0 } } )
	{
		meq::HeldSpecies one;
		one.mass = mass;
		one.charge = sign*charge;
		for ( double const x : cells.nodes() )
			one.surfaces.push_back( surface( mass, x ) );
		held.species.push_back( one );
	}
	meq::DistributionPressure pressure( held );

	// The lines at the nodes and, just inside each cell, at its faces.
	std::vector<double> lines = cells.nodes();
	for ( std::size_t c = 0; c < cells.cellCount(); ++c )
		for ( double const share : { 1.0e-9, 1.0 - 1.0e-9 } )
			lines.push_back( cells.faces()[ c ] + share*( cells.faces()[ c + 1 ] - cells.faces()[ c ] ) );
	constexpr std::size_t along = 513;
	std::vector<meq::PressureSample> samples;
	for ( double const x : lines )
		for ( std::size_t i = 0; i < along; ++i )
		{
			double const z = halfLength*( 2.0*double( i )/double( along - 1 ) - 1.0 );
			samples.push_back( { x, std::sqrt( radiusSquared( x, z ) ), z, fieldAt( z ) } );
		}

	// The points the error is measured at: each cell's, off the nodes, B moved
	// within the margin, and short of the throat, where f_s runs out.
	constexpr double margin = 0.05;
	std::vector<meq::PressureSample> points;
	std::vector<meq::PressureValue> exact;
	std::vector<double> size;
	for ( int i = 0; i < 480; ++i )
	{
		std::size_t const c = static_cast<std::size_t>( i )%cells.cellCount();
		double const x = cells.faces()[ c ] + std::fmod( 0.618034*i, 1.0 )*( cells.faces()[ c + 1 ] - cells.faces()[ c ] );
		double const z = 0.93*halfLength*( 2.0*std::fmod( 0.414214*i, 1.0 ) - 1.0 );
		points.push_back( { x, std::sqrt( radiusSquared( x, z ) ), z, fieldAt( z )*( 1.0 + 0.95*margin*( 2.0*std::fmod( 0.236068*i, 1.0 ) - 1.0 ) ) } );
	}
	exact.resize( points.size() );
	double const exactStart = seconds();
#ifdef _OPENMP
	#pragma omp parallel for schedule( dynamic, 1 )
#endif
	for ( std::size_t i = 0; i < points.size(); ++i )
		exact[ i ] = pressure.exact( points[ i ].psiN, points[ i ].radius, points[ i ].z, points[ i ].field );
	double const exactWall = seconds() - exactStart;
#ifdef _OPENMP
	int const threads = omp_get_max_threads();
#else
	int const threads = 1;
#endif
	std::printf( "%d threads; off the cells, %.2f ms of one core a point ( 8 surfaces )\n", threads, 1.0e3*exactWall*threads/double( points.size() ) );
	double const rangeStart = seconds();
	std::size_t const spanned = pressure.ranges( samples, 17, margin ).size();
	std::printf( "%zu transport cells' ranges from %zu samples in %.3f s\n", spanned, samples.size(), seconds() - rangeStart );
	std::printf( "%8s %10s %8s %8s %6s | %9s %9s %9s %9s | %8s %10s | %s\n", "B x U", "build s", "busy", "us/node", "MB", "dP/dB", "dP/dpsi",
	             "d2P/dB2", "d2P/dBdpsi", "read ns", "|q|->B ns", "handed slopes miss" );

	for ( auto const &[ inField, inPotential ] : { std::pair<std::size_t, std::size_t>{ 9, 5 }, { 17, 5 }, { 17, 9 }, { 33, 9 }, { 33, 17 } } )
	{
		std::vector<meq::PressureRange> const ranges = pressure.ranges( samples, inField, margin );
		double const start = seconds();
		std::clock_t const cpu = std::clock();
		pressure.tabulate( ranges, inPotential );
		double const wall = seconds() - start, busy = double( std::clock() - cpu )/CLOCKS_PER_SEC/wall;
		double const nodes = double( 96*2*inField*inPotential );

		// Every error is over its cell's largest pressure or largest slope:
		// towards the throat the pressure itself runs out.
		std::vector<double> steepest( cells.cellCount(), 0.0 ), highest( cells.cellCount(), 0.0 );
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			steepest[ i%cells.cellCount() ] = std::max( steepest[ i%cells.cellCount() ], std::abs( exact[ i ].byPsi ) );
			highest[ i%cells.cellCount() ] = std::max( highest[ i%cells.cellCount() ], exact[ i ].value );
		}
		double byField = 0.0, byPsi = 0.0, second = 0.0, cross = 0.0;
		std::size_t outside = 0;
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			meq::PressureSample const &p = points[ i ];
			meq::PressureValue const a = pressure.at( p.psiN, p.radius, p.z, p.field ), &b = exact[ i ];
			outside += a.inside ? 0 : 1;
			byField = std::max( byField, std::abs( a.byField - b.byField )*p.field/highest[ i%cells.cellCount() ] );
			byPsi = std::max( byPsi, std::abs( a.byPsi - b.byPsi )/steepest[ i%cells.cellCount() ] );
			second = std::max( second, std::abs( a.fieldField - b.fieldField )*p.field*p.field/highest[ i%cells.cellCount() ] );
			cross = std::max( cross, std::abs( a.psiField - b.psiField )*p.field/steepest[ i%cells.cellCount() ] );
		}

		double sum = 0.0;
		int const repeats = 200;
		double const readStart = seconds();
		for ( int r = 0; r < repeats; ++r )
			for ( meq::PressureSample const &p : points )
				sum += pressure.at( p.psiN, p.radius, p.z, p.field ).byPsi;
		double const read = seconds() - readStart, rootStart = seconds();
		for ( int r = 0; r < repeats; ++r )
			for ( meq::PressureSample const &p : points )
				sum += pressure.fieldStrength( p.psiN, p.radius, p.z, 0.99*p.field ).field;
		double const root = seconds() - rootStart;
		double const reads = double( repeats )*double( points.size() );
		std::printf( "%4zu x%2zu %10.3f %8.1f %8.0f %6.1f | %9.1e %9.1e %9.1e %9.1e | %8.0f %10.0f | %.1e%s%s\n", inField, inPotential, wall, busy,
		             1.0e6*wall*busy/nodes, 5.0*4.0*8.0*nodes/4.0/1.0e6, byField, byPsi, second, cross, 1.0e9*read/reads, 1.0e9*root/reads,
		             pressure.disagreement().relative, outside > 0 ? "  OUTSIDE ITS RANGE" : "", std::isfinite( sum ) ? "" : "  NOT FINITE" );
	}
	return 0;
}
