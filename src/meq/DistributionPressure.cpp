#include "DistributionPressure.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace meq
{
	namespace
	{
		/// The data at a table's node, in storage order.
		constexpr std::size_t dataCount = 4;

		[[noreturn]] void refuse( std::string const &what )
		{
			throw std::invalid_argument( "meq::DistributionPressure: " + what );
		}

		/// THE CUBIC HERMITE FUNCTIONS ON ONE INTERVAL, and their first two
		/// derivatives, as the weights of the data ( f, f' ) at its two ends.
		/// Beyond the table the function goes on linearly from its end.
		struct Hermite
		{
			std::size_t interval = 0;
			bool inside = true;
			/// [ derivative ][ f_0, f_1, f'_0, f'_1 ].
			std::array<std::array<double, 4>, 3> weight{};

			Hermite( std::size_t where, double x, double low, double high ) : interval( where )
			{
				double const width = high - low, held = std::clamp( x, low, high );
				double const t = ( held - low )/width, u = 1.0 - t;
				weight[ 0 ] = { u*u*( 1.0 + 2.0*t ), t*t*( 3.0 - 2.0*t ), width*t*u*u, -width*t*t*u };
				weight[ 1 ] = { -6.0*t*u/width, 6.0*t*u/width, u*( 1.0 - 3.0*t ), t*( 3.0*t - 2.0 ) };
				weight[ 2 ] = { ( 12.0*t - 6.0 )/( width*width ), ( 6.0 - 12.0*t )/( width*width ), ( 6.0*t - 4.0 )/width, ( 6.0*t - 2.0 )/width };
				if ( x != held )
				{
					inside = false;
					for ( std::size_t i = 0; i < 4; ++i )
						weight[ 0 ][ i ] += ( x - held )*weight[ 1 ][ i ];
					weight[ 2 ] = {};
				}
			}

			double operator()( std::size_t derivative, double f0, double f1, double slope0, double slope1 ) const
			{
				std::array<double, 4> const &w = weight[ derivative ];
				return w[ 0 ]*f0 + w[ 1 ]*f1 + w[ 2 ]*slope0 + w[ 3 ]*slope1;
			}
		};
	}

	struct DistributionPressure::Point
	{
		std::size_t cell = 0;
		TransportCells::Weights weights;
		double radius = 0.0;
		CellwiseValue potential, rotation, midplane;
		/// phi's z-slope, and its psi_N-slope's.
		double potentialByZ = 0.0, potentialByPsiZ = 0.0;
	};

	struct DistributionPressure::Local
	{
		double p = 0.0, byU = 0.0, byUU = 0.0;
		double byPsi = 0.0, byPsiU = 0.0, byPsiPsi = 0.0;
		double byB = 0.0, byBU = 0.0, byPsiB = 0.0, byBB = 0.0;
		bool inside = true;
	};

	struct DistributionPressure::Column
	{
		/// p, p_U, p_UU, p_psi, p_psiU and p_psipsi; and each one's B-slope.
		std::array<double, 6> value{}, slope{};
		bool inside = true;
	};

	DistributionPressure::DistributionPressure( HeldPlasma held ) : plasma( std::move( held ) )
	{
		check();

		std::size_t const knots = plasma.potential.count, nodes = plasma.cells.nodeCount();
		CardinalSpline const axial( plasma.potential.low, plasma.potential.high, knots );
		valueCurvature.reserve( nodes*knots );
		slopeCurvature.reserve( nodes*knots );
		for ( std::size_t j = 0; j < nodes; ++j )
		{
			auto const curvatures = [ & ]( std::vector<double> const &from, std::vector<double> &to )
			{
				auto const first = from.begin() + static_cast<std::ptrdiff_t>( j*knots );
				std::vector<double> const found = axial.curvatures( std::vector<double>( first, first + static_cast<std::ptrdiff_t>( knots ) ) );
				to.insert( to.end(), found.begin(), found.end() );
			};
			curvatures( plasma.potential.profile.value, valueCurvature );
			curvatures( plasma.potential.profile.slope, slopeCurvature );
		}
		for ( HeldSpecies const &one : plasma.species )
			kinetic = kinetic || !one.surfaces.empty();
	}

	void DistributionPressure::check() const
	{
		TransportCells const &cells = plasma.cells;
		std::size_t const nodes = cells.nodeCount();
		cells.check( plasma.rotation, "the rotation" );
		cells.check( plasma.midplaneRadius, "the midplane radius" );
		for ( double const radius : plasma.midplaneRadius.value )
			if ( !( radius > 0.0 ) )
				refuse( "the midplane radius must be positive at every node" );

		HeldPotential const &phi = plasma.potential;
		if ( phi.count < 4 || !std::isfinite( phi.low ) || !std::isfinite( phi.high ) || !( phi.high > phi.low ) )
			refuse( "the potential needs four or more z between two that increase" );
		if ( phi.profile.value.size() != nodes*phi.count || phi.profile.slope.size() != nodes*phi.count )
			refuse( "the potential needs a value and a psi_N-slope at every z of every node, " + std::to_string( nodes*phi.count ) );
		for ( std::vector<double> const *list : { &phi.profile.value, &phi.profile.slope } )
			for ( double const entry : *list )
				if ( !std::isfinite( entry ) )
					refuse( "the potential has an entry that is not finite" );

		if ( plasma.species.empty() )
			refuse( "no species" );
		for ( std::size_t s = 0; s < plasma.species.size(); ++s )
		{
			HeldSpecies const &one = plasma.species[ s ];
			std::string const name = "species " + std::to_string( s );
			if ( !( one.mass > 0.0 ) || !std::isfinite( one.mass ) || !std::isfinite( one.charge ) )
				refuse( name + " needs a positive mass and a finite charge" );
			if ( one.surfaces.empty() && one.maxwellians.empty() )
				refuse( name + " states neither a distribution nor a Maxwellian" );
			if ( !one.surfaces.empty() && one.surfaces.size() != nodes )
				refuse( name + " needs its distribution at every node, " + std::to_string( nodes ) + ", and states "
				        + std::to_string( one.surfaces.size() ) );
			for ( std::size_t j = 0; j < one.surfaces.size(); ++j )
				if ( !one.surfaces[ j ].hasSlopes() )
					refuse( name + " states no df/dpsi_N at node " + std::to_string( j ) + ": it is the caller's to give" );
			for ( HeldMaxwellian const &maxwellian : one.maxwellians )
			{
				cells.check( maxwellian.density, "a Maxwellian's density" );
				cells.check( maxwellian.temperature, "a Maxwellian's temperature" );
				for ( double const temperature : maxwellian.temperature.value )
					if ( !( temperature > 0.0 ) )
						refuse( name + "'s Maxwellian needs a positive temperature at every node" );
			}
		}
	}

	void DistributionPressure::needTable() const
	{
		if ( kinetic && tables.empty() )
			throw std::logic_error( "meq::DistributionPressure: a species has a distribution and tabulate() has not run" );
	}

	double DistributionPressure::energyEnd( std::size_t c, std::size_t s ) const
	{
		std::size_t const count = plasma.cells.nodesPerCell();
		double out = -std::numeric_limits<double>::infinity();
		for ( std::size_t j = 0; j < count; ++j )
			out = std::max( out, plasma.species[ s ].surfaces[ c*count + j ].energyEnd() );
		return out;
	}

	std::vector<PressureRange> DistributionPressure::ranges( std::vector<PressureSample> const &samples, std::size_t fieldNodes, double margin ) const
	{
		if ( fieldNodes < 2 )
			refuse( "the table needs two nodes or more in B" );
		if ( !( margin > 0.0 ) || !std::isfinite( margin ) )
			refuse( "the table's margin must be positive" );
		constexpr double infinite = std::numeric_limits<double>::infinity();
		std::size_t const cellCount = plasma.cells.cellCount(), count = plasma.cells.nodesPerCell(), speciesCount = plasma.species.size();
		double const factor = 1.0 + margin;

		std::vector<double> low( cellCount, infinite ), high( cellCount, 0.0 );
		for ( PressureSample const &sample : samples )
		{
			if ( !( sample.field > 0.0 ) || !std::isfinite( sample.field ) )
				refuse( "a sample's B must be positive" );
			std::size_t const c = plasma.cells.cell( sample.psiN );
			low[ c ] = std::min( low[ c ], sample.field/factor );
			high[ c ] = std::max( high[ c ], sample.field*factor );
		}
		std::vector<PressureRange> out( cellCount );
		for ( std::size_t c = 0; c < cellCount; ++c )
		{
			if ( !( high[ c ] > 0.0 ) )
				refuse( "transport cell " + std::to_string( c ) + " has no sample" );
			for ( std::size_t i = 0; i < fieldNodes; ++i )
				out[ c ].field.push_back( i + 1 == fieldNodes ? high[ c ]
				                          : low[ c ]*std::pow( high[ c ]/low[ c ], static_cast<double>( i )/static_cast<double>( fieldNodes - 1 ) ) );
			out[ c ].potentialLow.assign( speciesCount*fieldNodes, infinite );
			out[ c ].potentialHigh.assign( speciesCount*fieldNodes, -infinite );
		}

		// Each sample's U, species by species: all a sample costs. What is
		// left is least and most over them, the same in any order.
		std::vector<double> potential( samples.size()*speciesCount, 0.0 );
#ifdef _OPENMP
		#pragma omp parallel for schedule( static )
#endif
		for ( std::size_t i = 0; i < samples.size(); ++i )
		{
			Point const at = point( samples[ i ].psiN, samples[ i ].radius, samples[ i ].z );
			for ( std::size_t s = 0; s < speciesCount; ++s )
				potential[ i*speciesCount + s ] = energy( plasma.species[ s ], at ).value;
		}

		// U's margin is of p_par/n where U is least, which is where f_s has
		// most of its particles.
		constexpr std::size_t unset = std::numeric_limits<std::size_t>::max();
		std::vector<std::size_t> deepest( cellCount*speciesCount, unset );
		for ( std::size_t i = 0; i < samples.size(); ++i )
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				std::size_t &best = deepest[ plasma.cells.cell( samples[ i ].psiN )*speciesCount + s ];
				if ( best == unset || potential[ i*speciesCount + s ] < potential[ best*speciesCount + s ] )
					best = i;
			}
		std::vector<double> pad( cellCount*speciesCount, 0.0 );
		for ( std::size_t c = 0; c < cellCount; ++c )
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				HeldSpecies const &one = plasma.species[ s ];
				if ( one.surfaces.empty() )
					continue;
				std::size_t const i = deepest[ c*speciesCount + s ];
				DistributionMoments value, slope;
				one.surfaces[ c*count + count/2 ].moments( samples[ i ].field, potential[ i*speciesCount + s ], value, slope );
				if ( !( value.density > 0.0 ) || !( value.pressureParallel > 0.0 ) )
					refuse( "species " + std::to_string( s ) + "'s distribution is empty where its U is least in transport cell " + std::to_string( c ) );
				pad[ c*speciesCount + s ] = margin*value.pressureParallel/value.density;
			}

		// A sample asks its U of every node of every interval its B may reach.
		for ( std::size_t i = 0; i < samples.size(); ++i )
		{
			std::size_t const c = plasma.cells.cell( samples[ i ].psiN );
			PressureRange &range = out[ c ];
			auto const interval = [ & ]( double field )
			{
				return static_cast<std::size_t>( std::upper_bound( range.field.begin() + 1, range.field.end() - 1, field ) - range.field.begin() ) - 1;
			};
			std::size_t const first = interval( samples[ i ].field/factor ), last = interval( samples[ i ].field*factor ) + 1;
			for ( std::size_t s = 0; s < speciesCount; ++s )
				for ( std::size_t node = first; node <= last; ++node )
				{
					double const potentialHere = potential[ i*speciesCount + s ];
					double &least = range.potentialLow[ s*fieldNodes + node ], &most = range.potentialHigh[ s*fieldNodes + node ];
					least = std::min( least, potentialHere );
					most = std::max( most, potentialHere );
				}
		}

		// The margins: of p_par/n, and of the stretch itself, which is what U
		// moves by from one sample to the next where the potential is steep. A
		// node no sample reaches takes the stretch of the nearest that one does.
		for ( std::size_t c = 0; c < cellCount; ++c )
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				if ( plasma.species[ s ].surfaces.empty() )
					continue;
				double *const least = out[ c ].potentialLow.data() + s*fieldNodes, *const most = out[ c ].potentialHigh.data() + s*fieldNodes;
				// f_s need not be anywhere under the plasma's least U.
				double const end = energyEnd( c, s );
				double const bottom = potential[ deepest[ c*speciesCount + s ]*speciesCount + s ] - pad[ c*speciesCount + s ];
				std::vector<std::size_t> reached;
				for ( std::size_t i = 0; i < fieldNodes; ++i )
					if ( most[ i ] >= least[ i ] )
					{
						double const wider = pad[ c*speciesCount + s ] + margin*( std::max( least[ i ], std::min( most[ i ], end ) ) - least[ i ] );
						least[ i ] = std::max( least[ i ] - wider, bottom );
						most[ i ] += wider;
						if ( least[ i ] < end )
							most[ i ] = std::min( most[ i ], end );
						reached.push_back( i );
					}
				for ( std::size_t i = 0; i < fieldNodes; ++i )
				{
					std::size_t nearest = reached.front();
					for ( std::size_t const r : reached )
						if ( std::max( r, i ) - std::min( r, i ) < std::max( nearest, i ) - std::min( nearest, i ) )
							nearest = r;
					if ( nearest != i )
					{
						least[ i ] = least[ nearest ];
						most[ i ] = most[ nearest ];
					}
				}
			}
		return out;
	}

	void DistributionPressure::tabulate( std::vector<PressureRange> const &ranges, std::size_t potentialNodes, std::size_t threads )
	{
		if ( !kinetic )
			return;
		TransportCells const &cells = plasma.cells;
		std::size_t const cellCount = cells.cellCount(), count = cells.nodesPerCell(), functions = 2*count;
		std::size_t const speciesCount = plasma.species.size();
		if ( ranges.size() != cellCount )
			refuse( "one range a transport cell is needed, " + std::to_string( cellCount ) );
		std::size_t const nodesInField = ranges.front().field.size();
		if ( nodesInField < 2 || potentialNodes < 2 )
			refuse( "the table needs two nodes or more in B and in U" );
		for ( std::size_t c = 0; c < cellCount; ++c )
		{
			PressureRange const &range = ranges[ c ];
			std::string const name = "transport cell " + std::to_string( c ) + "'s range";
			if ( range.field.size() != nodesInField || range.potentialLow.size() != speciesCount*nodesInField
			     || range.potentialHigh.size() != speciesCount*nodesInField )
				refuse( name + " needs as many nodes in B as the first's, and both ends in U at each for every species" );
			for ( std::size_t i = 0; i < nodesInField; ++i )
				if ( !( range.field[ i ] > ( i == 0 ? 0.0 : range.field[ i - 1 ] ) ) || !std::isfinite( range.field[ i ] ) )
					refuse( name + " in B must be positive and increasing" );
			for ( std::size_t s = 0; s < speciesCount; ++s )
				for ( std::size_t i = 0; i < nodesInField && !plasma.species[ s ].surfaces.empty(); ++i )
				{
					double const low = range.potentialLow[ s*nodesInField + i ], high = range.potentialHigh[ s*nodesInField + i ];
					if ( !std::isfinite( low ) || !std::isfinite( high ) || !( high > low ) )
						refuse( name + " in U must be finite and increasing for species " + std::to_string( s ) );
				}
		}

		fieldCount = nodesInField;
		potentialCount = potentialNodes;
		worstDisagreement = {};
		fields.clear();
		tables.assign( cellCount*speciesCount, {} );
		for ( std::size_t c = 0; c < cellCount; ++c )
		{
			PressureRange const &range = ranges[ c ];
			fields.insert( fields.end(), range.field.begin(), range.field.end() );
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				if ( plasma.species[ s ].surfaces.empty() )
					continue;
				Table &table = tables[ c*speciesCount + s ];
				for ( std::size_t i = 0; i < fieldCount; ++i )
				{
					double const low = range.potentialLow[ s*fieldCount + i ], high = range.potentialHigh[ s*fieldCount + i ];
					table.potentialLow.push_back( low );
					table.potentialStep.push_back( ( high - low )/static_cast<double>( potentialCount - 1 ) );
				}
				table.data.assign( fieldCount*potentialCount*dataCount*functions, 0.0 );
				table.potentialOrigin = *std::min_element( table.potentialLow.begin(), table.potentialLow.end() );
				table.potentialEnd = energyEnd( c, s );
				table.rate.assign( count, 0.0 );
			}
		}
#ifdef _OPENMP
		int const team = threads == 0 ? omp_get_max_threads() : static_cast<int>( threads );
#else
		static_cast<void>( threads );
#endif

		// Each surface's T, off f_s itself: p_par/n at the cell's least U. One
		// unit is a surface, which writes its own rate.
		std::size_t const surfaces = cellCount*speciesCount*count;
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 1 ) num_threads( team )
#endif
		for ( std::size_t unit = 0; unit < surfaces; ++unit )
		{
			std::size_t const j = unit%count, which = unit/count;
			std::size_t const c = which/speciesCount, s = which%speciesCount;
			Table &table = tables[ which ];
			if ( table.data.empty() )
				continue;
			std::size_t const deepest = static_cast<std::size_t>(
				std::min_element( table.potentialLow.begin(), table.potentialLow.end() ) - table.potentialLow.begin() );
			DistributionMoments value, slope;
			plasma.species[ s ].surfaces[ c*count + j ].moments( fields[ c*fieldCount + deepest ], table.potentialOrigin, value, slope );
			if ( value.density > 0.0 && value.pressureParallel > 0.0 )
				table.rate[ j ] = value.density/value.pressureParallel;
		}

		// ONE UNIT IS A TRANSPORT CELL, A SPECIES AND A NODE IN B: every
		// surface of the cell at every U. It writes its own stretch of the
		// table and its own miss, so the bits do not depend on who takes it.
		struct Miss
		{
			double largest = 0.0;
			double pressure = 0.0;
		};
		std::size_t const units = cellCount*speciesCount*fieldCount;
		std::vector<Miss> misses( units );
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 1 ) num_threads( team )
#endif
		for ( std::size_t unit = 0; unit < units; ++unit )
		{
			std::size_t const node = unit%fieldCount, which = unit/fieldCount;
			std::size_t const c = which/speciesCount, s = which%speciesCount;
			Table &table = tables[ which ];
			if ( table.data.empty() )
				continue;
			double const field = fields[ c*fieldCount + node ];
			std::array<double, transportMaxNodes> values, slopes, miss;
			for ( std::size_t u = 0; u < potentialCount; ++u )
			{
				double const potential = table.potentialLow[ node ] + static_cast<double>( u )*table.potentialStep[ node ];
				double *const first = table.data.data() + ( node*potentialCount + u )*dataCount*functions;
				for ( std::size_t j = 0; j < count; ++j )
				{
					// Past 600 temperatures f_s holds nothing a double shows.
					double const rate = table.rate[ j ], depth = rate*( potential - table.potentialOrigin );
					double const over = depth < 600.0 ? std::exp( depth ) : 0.0;
					DistributionMoments value, slope;
					plasma.species[ s ].surfaces[ c*count + j ].moments( field, potential, value, slope );
					auto const data = [ field, rate, over ]( DistributionMoments const &m )
					{
						double const byField = ( m.pressureParallel - m.pressurePerpendicular )/field;
						return std::array<double, dataCount>{ over*m.pressureParallel, over*byField,
						                                      over*( rate*m.pressureParallel - m.density ),
						                                      over*( rate*byField - m.densityByField ) };
					};
					std::array<double, dataCount> const ofValue = data( value ), ofSlope = data( slope );
					for ( std::size_t d = 0; d < dataCount; ++d )
					{
						first[ d*functions + j ] = cells.mean()[ j ]*ofValue[ d ];
						first[ d*functions + count + j ] = ofSlope[ d ];
					}
					values[ j ] = value.pressureParallel;
					slopes[ j ] = slope.pressureParallel;
				}
				cells.misses( c, values.data(), slopes.data(), miss.data() );
				for ( std::size_t j = 0; j < count; ++j )
				{
					misses[ unit ].largest = std::max( misses[ unit ].largest, std::abs( miss[ j ] ) );
					misses[ unit ].pressure = std::max( misses[ unit ].pressure, std::abs( values[ j ] ) );
				}
			}
		}
		for ( std::size_t which = 0; which < cellCount*speciesCount; ++which )
		{
			double largest = 0.0, pressure = 0.0;
			for ( std::size_t node = 0; node < fieldCount; ++node )
			{
				largest = std::max( largest, misses[ which*fieldCount + node ].largest );
				pressure = std::max( pressure, misses[ which*fieldCount + node ].pressure );
			}
			if ( pressure > 0.0 && largest/pressure > worstDisagreement.relative )
				worstDisagreement = { largest/pressure, which/speciesCount };
		}
	}

	DistributionPressure::Point DistributionPressure::point( double psiN, double radius, double z ) const
	{
		Point at;
		at.cell = plasma.cells.cell( psiN );
		at.weights = plasma.cells.weights( at.cell, psiN );
		at.radius = radius;
		at.rotation = read( plasma.rotation, at );
		at.midplane = read( plasma.midplaneRadius, at );

		// phi: one interval's cubic in z, its weights the same at every node.
		HeldPotential const &phi = plasma.potential;
		std::size_t const knots = phi.count, count = plasma.cells.nodesPerCell();
		double const step = ( phi.high - phi.low )/static_cast<double>( knots - 1 );
		double const along = ( std::clamp( z, phi.low, phi.high ) - phi.low )/step;
		std::size_t const interval = std::min( static_cast<std::size_t>( along ), knots - 2 );
		double const b = along - static_cast<double>( interval ), a = 1.0 - b;
		double const bendLow = step*step/6.0*( a*a*a - a ), bendHigh = step*step/6.0*( b*b*b - b );
		// Held level beyond its ends, as its value is.
		double const rise = z >= phi.low && z <= phi.high ? 1.0/step : 0.0;
		double const tiltLow = -rise*step*step/6.0*( 3.0*a*a - 1.0 ), tiltHigh = rise*step*step/6.0*( 3.0*b*b - 1.0 );
		auto const inZ = [ & ]( std::vector<double> const &values, std::vector<double> const &curvatures, std::size_t node )
		{
			std::size_t const first = node*knots + interval;
			return a*values[ first ] + b*values[ first + 1 ] + bendLow*curvatures[ first ] + bendHigh*curvatures[ first + 1 ];
		};
		auto const byZ = [ & ]( std::vector<double> const &values, std::vector<double> const &curvatures, std::size_t node )
		{
			std::size_t const first = node*knots + interval;
			return rise*( values[ first + 1 ] - values[ first ] ) + tiltLow*curvatures[ first ] + tiltHigh*curvatures[ first + 1 ];
		};
		for ( std::size_t j = 0; j < count; ++j )
		{
			std::size_t const node = at.cell*count + j;
			double const slope = inZ( phi.profile.slope, slopeCurvature, node );
			double const slopeByZ = byZ( phi.profile.slope, slopeCurvature, node );
			at.potentialByZ += plasma.cells.mean()[ j ]*byZ( phi.profile.value, valueCurvature, node ) + at.weights.value[ j ]*slopeByZ;
			at.potentialByPsiZ += at.weights.slope[ j ]*slopeByZ;
			at.potential.value += plasma.cells.mean()[ j ]*inZ( phi.profile.value, valueCurvature, node ) + at.weights.value[ j ]*slope;
			at.potential.slope += at.weights.slope[ j ]*slope;
			at.potential.curvature += at.weights.curvature[ j ]*slope;
		}
		return at;
	}

	CellwiseValue DistributionPressure::read( NodalProfile const &profile, Point const &at ) const
	{
		std::size_t const count = plasma.cells.nodesPerCell(), first = at.cell*count;
		CellwiseValue out;
		for ( std::size_t j = 0; j < count; ++j )
		{
			double const slope = profile.slope[ first + j ];
			out.value += plasma.cells.mean()[ j ]*profile.value[ first + j ] + at.weights.value[ j ]*slope;
			out.slope += at.weights.slope[ j ]*slope;
			out.curvature += at.weights.curvature[ j ]*slope;
		}
		return out;
	}

	CellwiseValue DistributionPressure::energy( HeldSpecies const &one, Point const &at ) const
	{
		double const w = at.rotation.value, dw = at.rotation.slope, d2w = at.rotation.curvature;
		double const r = at.midplane.value, dr = at.midplane.slope, d2r = at.midplane.curvature;
		double const arm = at.radius*at.radius - r*r;
		CellwiseValue out;
		out.value = one.charge*at.potential.value - 0.5*one.mass*w*w*arm;
		out.slope = one.charge*at.potential.slope - one.mass*w*( dw*arm - w*r*dr );
		out.curvature = one.charge*at.potential.curvature
		                - one.mass*( ( dw*dw + w*d2w )*arm - 4.0*w*dw*r*dr - w*w*( dr*dr + r*d2r ) );
		return out;
	}

	DistributionPressure::Column DistributionPressure::column( Table const &table, Point const &at, std::size_t node, double potential ) const
	{
		std::size_t const count = plasma.cells.nodesPerCell(), functions = 2*count;
		if ( potential >= table.potentialEnd )
		{
			Column none{};
			none.inside = true;
			return none;
		}
		double const last = static_cast<double>( potentialCount - 2 );
		double const start = table.potentialLow[ node ], step = table.potentialStep[ node ];
		double const along = std::clamp( std::floor( ( potential - start )/step ), 0.0, last );
		std::size_t const interval = static_cast<std::size_t>( along );
		double const low = start + along*step, high = start + ( along + 1.0 )*step;
		Hermite const inU( interval, potential, low, high );

		// A surface at a time, its data contracted over its value and its slope:
		// the value, the slope and the curvature in psi_N, each one's U-cubic
		// under its own factor. Data 0 and 2 are g and its U-slope, 1 and 3
		// dg/dB and its.
		double const *const lower = table.data.data() + ( node*potentialCount + interval )*dataCount*functions;
		double const *const upper = lower + dataCount*functions;
		// ( psi-derivative, U-derivative, datum ).
		std::array<std::array<std::array<double, 2>, 3>, 3> sum{};
		for ( std::size_t j = 0; j < count; ++j )
		{
			double const rate = table.rate[ j ], factor = std::exp( -rate*( potential - table.potentialOrigin ) );
			std::array<double, 3> const weight = { at.weights.value[ j ], at.weights.slope[ j ], at.weights.curvature[ j ] };
			for ( std::size_t d = 0; d < 2; ++d )
				for ( std::size_t which = 0; which < 2; ++which )
				{
					std::size_t const f = which*count + j, g = d*functions + f, gByU = ( d + 2 )*functions + f;
					auto const smooth = [ & ]( std::size_t derivative )
					{
						return inU( derivative, lower[ g ], upper[ g ], lower[ gByU ], upper[ gByU ] );
					};
					double const value = smooth( 0 ), slope = smooth( 1 ), curvature = smooth( 2 );
					std::array<double, 3> const p = { factor*value, factor*( slope - rate*value ),
					                                  factor*( curvature - 2.0*rate*slope + rate*rate*value ) };
					for ( std::size_t u = 0; u < 3; ++u )
						if ( which == 0 )
							sum[ 0 ][ u ][ d ] += p[ u ];
						else
							for ( std::size_t psi = 0; psi < 3; ++psi )
								sum[ psi ][ u ][ d ] += weight[ psi ]*p[ u ];
				}
		}
		auto const take = [ & ]( std::size_t psi, std::size_t derivative, std::size_t d ) { return sum[ psi ][ derivative ][ d ]; };
		Column out;
		out.inside = inU.inside;
		out.value = { take( 0, 0, 0 ), take( 0, 1, 0 ), take( 0, 2, 0 ), take( 1, 0, 0 ), take( 1, 1, 0 ), take( 2, 0, 0 ) };
		out.slope = { take( 0, 0, 1 ), take( 0, 1, 1 ), take( 0, 2, 1 ), take( 1, 0, 1 ), take( 1, 1, 1 ), take( 2, 0, 1 ) };
		return out;
	}

	DistributionPressure::Local DistributionPressure::tabulated( Table const &table, Point const &at, double potential, double field ) const
	{
		double const *const b = fields.data() + at.cell*fieldCount;
		std::size_t const interval = static_cast<std::size_t>( std::upper_bound( b + 1, b + fieldCount - 1, field ) - b ) - 1;
		Column const low = column( table, at, interval, potential ), high = column( table, at, interval + 1, potential );
		Hermite const inB( interval, field, b[ interval ], b[ interval + 1 ] );
		auto const take = [ & ]( std::size_t derivative, std::size_t which )
		{
			return inB( derivative, low.value[ which ], high.value[ which ], low.slope[ which ], high.slope[ which ] );
		};
		Local out;
		out.p = take( 0, 0 );
		out.byU = take( 0, 1 );
		out.byUU = take( 0, 2 );
		out.byPsi = take( 0, 3 );
		out.byPsiU = take( 0, 4 );
		out.byPsiPsi = take( 0, 5 );
		out.byB = take( 1, 0 );
		out.byBU = take( 1, 1 );
		out.byPsiB = take( 1, 3 );
		out.byBB = take( 2, 0 );
		out.inside = low.inside && high.inside && inB.inside;
		return out;
	}

	DistributionPressure::Local DistributionPressure::direct( HeldSpecies const &one, Point const &at, double potential, double field ) const
	{
		std::size_t const count = plasma.cells.nodesPerCell();
		Local out;
		for ( std::size_t j = 0; j < count; ++j )
		{
			DistributionMoments value, slope;
			one.surfaces[ at.cell*count + j ].moments( field, potential, value, slope );
			double const mean = plasma.cells.mean()[ j ], w = at.weights.value[ j ];
			auto const both = [ & ]( double DistributionMoments::*m ) { return mean*value.*m + w*slope.*m; };
			out.p += both( &DistributionMoments::pressureParallel );
			out.byU -= both( &DistributionMoments::density );
			out.byUU -= both( &DistributionMoments::densityByPotential );
			out.byBU -= both( &DistributionMoments::densityByField );
			out.byB += ( both( &DistributionMoments::pressureParallel ) - both( &DistributionMoments::pressurePerpendicular ) )/field;
			out.byBB -= both( &DistributionMoments::perpendicularByField )/field;
			out.byPsi += at.weights.slope[ j ]*slope.pressureParallel;
			out.byPsiU -= at.weights.slope[ j ]*slope.density;
			out.byPsiB += at.weights.slope[ j ]*( slope.pressureParallel - slope.pressurePerpendicular )/field;
			out.byPsiPsi += at.weights.curvature[ j ]*slope.pressureParallel;
		}
		return out;
	}

	PressureValue DistributionPressure::sum( Point const &at, double field, bool offTheCells, PressureSlopes *slopes ) const
	{
		PressureValue out;
		if ( slopes )
			*slopes = {};
		for ( std::size_t s = 0; s < plasma.species.size(); ++s )
		{
			HeldSpecies const &one = plasma.species[ s ];
			CellwiseValue const potentialHere = energy( one, at );
			// U's slopes in R and z, and its psi_N-slope's: energy()'s.
			double const w = at.rotation.value;
			double const byR = -one.mass*w*w*at.radius, byPsiR = -2.0*one.mass*w*at.rotation.slope*at.radius;
			double const byZ = one.charge*at.potentialByZ, byPsiZ = one.charge*at.potentialByPsiZ;
			// dp/dpsi = p_psi + p_U U_psi and dp/dB read the place through U.
			auto const place = [ & ]( double byU, double byUU, double byPsiU, double byFieldU )
			{
				double const along = byPsiU + byUU*potentialHere.slope;
				slopes->psiRadius += along*byR + byU*byPsiR;
				slopes->psiZ += along*byZ + byU*byPsiZ;
				slopes->fieldRadius += byFieldU*byR;
				slopes->fieldZ += byFieldU*byZ;
			};
			if ( !one.surfaces.empty() )
			{
				Local const m = offTheCells ? direct( one, at, potentialHere.value, field )
				                            : tabulated( tables[ at.cell*plasma.species.size() + s ], at, potentialHere.value, field );
				out.value += m.p;
				out.byPsi += m.byPsi + m.byU*potentialHere.slope;
				out.byField += m.byB;
				out.psiPsi += m.byPsiPsi + 2.0*m.byPsiU*potentialHere.slope + m.byUU*potentialHere.slope*potentialHere.slope + m.byU*potentialHere.curvature;
				out.psiField += m.byPsiB + m.byBU*potentialHere.slope;
				out.fieldField += m.byBB;
				out.inside = out.inside && m.inside;
				if ( slopes )
					place( m.byU, m.byUU, m.byPsiU, m.byBU );
			}
			for ( HeldMaxwellian const &maxwellian : one.maxwellians )
			{
				// p = n G( T, U ), G = T exp( -U/T ), n the density at U = 0.
				CellwiseValue const density = read( maxwellian.density, at ), temperature = read( maxwellian.temperature, at );
				double const y = potentialHere.value/temperature.value, factor = std::exp( -y );
				double const byT = factor*( 1.0 + y );
				double const slope = byT*temperature.slope - factor*potentialHere.slope;
				double const curvature = factor*( std::pow( y*temperature.slope - potentialHere.slope, 2 )/temperature.value - potentialHere.curvature ) + byT*temperature.curvature;
				out.value += density.value*temperature.value*factor;
				out.byPsi += density.slope*temperature.value*factor + density.value*slope;
				out.psiPsi += density.curvature*temperature.value*factor + 2.0*density.slope*slope + density.value*curvature;
				if ( slopes )
					place( -density.value*factor, density.value*factor/temperature.value,
					       -factor*( density.slope + density.value*y*temperature.slope/temperature.value ), 0.0 );
			}
		}
		return out;
	}

	PressureValue DistributionPressure::at( double psiN, double radius, double z, double field ) const
	{
		needTable();
		return sum( point( psiN, radius, z ), field, false );
	}

	PressureValue DistributionPressure::withSlopes( double psiN, double radius, double z, double field, PressureSlopes &slopes ) const
	{
		needTable();
		return sum( point( psiN, radius, z ), field, false, &slopes );
	}

	std::vector<double> DistributionPressure::jumps() const
	{
		std::vector<double> const &faces = plasma.cells.faces();
		return { faces.begin() + 1, faces.end() - 1 };
	}

	PressureValue DistributionPressure::exact( double psiN, double radius, double z, double field ) const
	{
		return sum( point( psiN, radius, z ), field, true );
	}

	CellwiseValue DistributionPressure::potentialEnergy( std::size_t index, double psiN, double radius, double z ) const
	{
		return energy( plasma.species.at( index ), point( psiN, radius, z ) );
	}

	double DistributionPressure::potential( double psiN, double z ) const
	{
		return point( psiN, 0.0, z ).potential.value;
	}

	double DistributionPressure::rotation( double psiN ) const
	{
		return plasma.cells.evaluate( plasma.rotation, psiN ).value;
	}

	PotentialReading DistributionPressure::potentialReading( double psiN, double z ) const
	{
		Point const at = point( psiN, 0.0, z );
		return { at.potential.value, at.potential.slope, at.potentialByZ };
	}

	CellwiseValue DistributionPressure::rotationReading( double psiN ) const
	{
		return plasma.cells.evaluate( plasma.rotation, psiN );
	}

	CellwiseValue DistributionPressure::midplaneReading( double psiN ) const
	{
		return plasma.cells.evaluate( plasma.midplaneRadius, psiN );
	}

	DensityReading DistributionPressure::densityWhere( std::size_t index, Point const &at, CellwiseValue const &potentialHere,
	                                                   double byR, double byZ, double field, bool cells ) const
	{
		HeldSpecies const &one = plasma.species.at( index );
		DensityReading out;
		double byPotential = 0.0;
		if ( cells && !one.surfaces.empty() )
		{
			Local const m = tabulated( tables[ at.cell*plasma.species.size() + index ], at, potentialHere.value, field );
			out.value = -m.byU;
			out.byPsi = -m.byPsiU;
			out.byField = -m.byBU;
			byPotential = -m.byUU;
		}
		for ( HeldMaxwellian const &maxwellian : one.maxwellians )
		{
			CellwiseValue const density = read( maxwellian.density, at ), temperature = read( maxwellian.temperature, at );
			double const y = potentialHere.value/temperature.value, factor = std::exp( -y );
			out.value += density.value*factor;
			out.byPsi += factor*( density.slope + density.value*y*temperature.slope/temperature.value );
			byPotential -= density.value*factor/temperature.value;
		}
		out.byPsi += byPotential*potentialHere.slope;
		out.byRadius = byPotential*byR;
		out.byZ = byPotential*byZ;
		return out;
	}

	DensityReading DistributionPressure::density( std::size_t index, double psiN, double radius, double z, double field ) const
	{
		needTable();
		HeldSpecies const &one = plasma.species.at( index );
		Point const at = point( psiN, radius, z );
		double const w = at.rotation.value;
		return densityWhere( index, at, energy( one, at ), -one.mass*w*w*radius, one.charge*at.potentialByZ, field );
	}

	DensityReading DistributionPressure::maxwellianDensity( std::size_t index, double psiN, double radius, double z ) const
	{
		HeldSpecies const &one = plasma.species.at( index );
		Point const at = point( psiN, radius, z );
		double const w = at.rotation.value;
		return densityWhere( index, at, energy( one, at ), -one.mass*w*w*radius, one.charge*at.potentialByZ, 0.0, false );
	}

	DensityReading DistributionPressure::densityAtRest( std::size_t index, double psiN, double field ) const
	{
		needTable();
		return densityWhere( index, point( psiN, 0.0, 0.0 ), {}, 0.0, 0.0, field );
	}

	double DistributionPressure::continuation( std::size_t index, std::size_t node, double radius, double z, double field ) const
	{
		HeldSpecies const &one = plasma.species.at( index );
		if ( one.surfaces.empty() )
			return 0.0;
		return one.surfaces.at( node ).continuation( field, potentialEnergy( index, plasma.cells.nodes().at( node ), radius, z ).value );
	}

	SpeciesPressure DistributionPressure::species( std::size_t index, double psiN, double radius, double z, double field ) const
	{
		needTable();
		HeldSpecies const &one = plasma.species.at( index );
		Point const at = point( psiN, radius, z );
		double const potentialHere = energy( one, at ).value;
		SpeciesPressure out;
		if ( !one.surfaces.empty() )
		{
			Local const m = tabulated( tables[ at.cell*plasma.species.size() + index ], at, potentialHere, field );
			out.density = -m.byU;
			out.parallel = m.p;
			out.perpendicular = m.p - field*m.byB;
		}
		for ( HeldMaxwellian const &maxwellian : one.maxwellians )
		{
			double const temperature = read( maxwellian.temperature, at ).value;
			double const density = read( maxwellian.density, at ).value*std::exp( -potentialHere/temperature );
			out.density += density;
			out.parallel += density*temperature;
			out.perpendicular += density*temperature;
		}
		return out;
	}

	FieldStrength DistributionPressure::fieldStrength( double psiN, double radius, double z, double flux, double permeability ) const
	{
		needTable();
		Point const at = point( psiN, radius, z );
		FieldStrength out;
		double root = flux;
		if ( kinetic )
		{
			// The species' p and dp/dB at a node in B, summed.
			std::size_t const speciesCount = plasma.species.size();
			std::vector<HeldSpecies> const &all = plasma.species;
			auto const node = [ & ]( std::size_t i )
			{
				std::array<double, 2> total{};
				for ( std::size_t s = 0; s < speciesCount; ++s )
					if ( !all[ s ].surfaces.empty() )
					{
						Column const m = column( tables[ at.cell*speciesCount + s ], at, i, energy( all[ s ], at ).value );
						total[ 0 ] += m.value[ 0 ];
						total[ 1 ] += m.slope[ 0 ];
					}
				return total;
			};
			double const *const b = fields.data() + at.cell*fieldCount;
			// THE RESIDUAL r( B ) = B - mu0 dP/dB - |q| IS A QUADRATIC ON EACH
			// INTERVAL, and beyond the table a line of slope one. At B = |q| it
			// is -mu0 dP/dB: negative, and the root is above; positive, and
			// below.
			bool settled = false;
			int direction = 0;
			std::ptrdiff_t i = std::upper_bound( b, b + fieldCount, flux ) - b - 1;
			std::ptrdiff_t const top = static_cast<std::ptrdiff_t>( fieldCount ) - 1;
			while ( !settled )
			{
				if ( i < 0 || i >= top )
				{
					double const line = flux + permeability*node( i < 0 ? 0 : static_cast<std::size_t>( top ) )[ 1 ];
					bool const onIt = i < 0 ? line <= b[ 0 ] : line >= b[ top ];
					if ( onIt || ( i < 0 && direction < 0 ) || ( i >= top && direction > 0 ) )
					{
						root = line;
						settled = true;
						break;
					}
					direction = i < 0 ? 1 : -1;
					i += direction;
					continue;
				}
				double const width = b[ i + 1 ] - b[ i ];
				std::array<double, 2> const low = node( static_cast<std::size_t>( i ) ), high = node( static_cast<std::size_t>( i + 1 ) );
				double const rise = ( high[ 0 ] - low[ 0 ] )/width;
				double const square = -permeability*( 3.0*( low[ 1 ] + high[ 1 ] ) - 6.0*rise );
				double const linear = width - permeability*( 6.0*rise - 4.0*low[ 1 ] - 2.0*high[ 1 ] );
				double const constant = b[ i ] - flux - permeability*low[ 1 ];
				double from = direction > 0 ? 0.0 : 1.0;
				if ( direction == 0 )
				{
					from = ( flux - b[ i ] )/width;
					double const start = constant + from*( linear + from*square );
					if ( start == 0.0 )
						break;
					direction = start < 0.0 ? 1 : -1;
				}
				double const to = direction > 0 ? 1.0 : 0.0;
				double const end = constant + to*( linear + to*square );
				double best = std::numeric_limits<double>::infinity();
				double const discriminant = linear*linear - 4.0*square*constant;
				if ( discriminant >= 0.0 )
				{
					double const half = -0.5*( linear + std::copysign( std::sqrt( discriminant ), linear ) );
					// A root a round-off behind where the walk starts is there:
					// where Delta is one itself, the start is its own root.
					double const slack = 16.0*std::numeric_limits<double>::epsilon()*b[ i + 1 ]/width;
					for ( double const found : { square != 0.0 ? half/square : best, half != 0.0 ? constant/half : best } )
					{
						double const t = std::abs( found - from ) <= slack ? from : found;
						if ( direction*( t - from ) >= 0.0 && direction*( to - t ) >= 0.0 && std::abs( t - from ) < std::abs( best - from ) )
							best = t;
					}
				}
				if ( std::isfinite( best ) || direction*end >= 0.0 )
				{
					root = b[ i ] + width*( std::isfinite( best ) ? best : to );
					settled = true;
				}
				i += direction;
			}
			// WHERE THE BRANCH ENDS: down from the table's top, where the
			// residual's slope first reaches zero, or the table's foot.
			auto const held = [ & ]()
			{
				double end = b[ 0 ];
				for ( std::ptrdiff_t j = top - 1; j >= 0; --j )
				{
					double const width = b[ j + 1 ] - b[ j ];
					std::array<double, 2> const low = node( static_cast<std::size_t>( j ) ), high = node( static_cast<std::size_t>( j + 1 ) );
					double const rise = ( high[ 0 ] - low[ 0 ] )/width;
					double const square = -permeability*( 3.0*( low[ 1 ] + high[ 1 ] ) - 6.0*rise );
					double const linear = width - permeability*( 6.0*rise - 4.0*low[ 1 ] - 2.0*high[ 1 ] );
					if ( linear + 2.0*square <= 0.0 )
						end = b[ j + 1 ];
					else if ( linear <= 0.0 )
						end = b[ j ] - width*linear/( 2.0*square );
					else
						continue;
					break;
				}
				FieldStrength limit;
				limit.field = end;
				limit.pressure = sum( at, end, false );
				limit.inside = limit.pressure.inside;
				return limit;
			};
			if ( !( root > 0.0 ) )
				return held();
			out.pressure = sum( at, root, false );
			out.stiffness = 1.0 - permeability*out.pressure.fieldField;
			if ( !( out.stiffness > 0.0 ) )
				return held();
		}
		else
		{
			out.pressure = sum( at, root, false );
			out.stiffness = 1.0;
		}
		out.found = true;
		out.inside = out.pressure.inside;
		out.field = root;
		out.byFlux = 1.0/out.stiffness;
		out.byPsi = permeability*out.pressure.psiField/out.stiffness;
		return out;
	}
}
