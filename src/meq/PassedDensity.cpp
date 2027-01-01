#include "PassedDensity.hpp"

#include <algorithm>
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
		/// The places a line is taken at between two of its nodes: the peak, and
		/// near the throat the place just passed, are between nodes.
		constexpr std::size_t placesBetween = 8;
		/// The most places a line's density is read at beyond its peak.
		constexpr std::size_t mostKnots = 25;
		/// asinh( n/d )'s d, of the largest midplane density: what is under it is
		/// interpolated as it is and not by its logarithm.
		constexpr double linearShare = 1.0e-5;
		/// A place is higher than another by more than this share of the line's
		/// largest | U |, or of B: less is a line's round-off.
		constexpr double higherShare = 1.0e-8;
		/// Two sides this near are mirror images.
		constexpr double sameShare = 1.0e-12;

		[[noreturn]] void refuse( std::string const &what )
		{
			throw std::invalid_argument( "meq::PassedDensity: " + what );
		}

		/// The weights, and their derivatives, at @a x of the polynomial through
		/// @a count abscissae.
		void lagrange( double const *at, std::size_t count, double x, double *value, double *slope )
		{
			for ( std::size_t i = 0; i < count; ++i )
			{
				double product = 1.0, derivative = 0.0;
				for ( std::size_t j = 0; j < count; ++j )
					if ( j != i )
					{
						double const over = 1.0/( at[ i ] - at[ j ] );
						derivative = derivative*( x - at[ j ] )*over + product*over;
						product *= ( x - at[ j ] )*over;
					}
				value[ i ] = product;
				slope[ i ] = derivative;
			}
		}

		/// The first of the four of @a count nodes around the interval @a i.
		std::size_t around( std::size_t i, std::size_t count )
		{
			return std::min( i == 0 ? 0 : i - 1, count - 4 );
		}
	}

	PassedDensity::PassedDensity( std::shared_ptr<DistributionPressure const> pressure, std::vector<PassedLine> const &lines,
	                              std::size_t threads )
		: plasma( std::move( pressure ) )
	{
		if ( !plasma )
			refuse( "no plasma" );
		HeldPlasma const &held = plasma->held();
		TransportCells const &cells = held.cells;
		if ( lines.size() != cells.nodeCount() )
			refuse( "a line at every transport node is needed, " + std::to_string( cells.nodeCount() ) );
		std::size_t const nodes = lines.front().z.size(), middle = nodes/2;
		if ( nodes < 9 || nodes % 2 == 0 )
			refuse( "a line needs an odd count of nodes, nine or more" );
		for ( PassedLine const &line : lines )
		{
			if ( line.z.size() != nodes || line.radius.size() != nodes || line.field.size() != nodes )
				refuse( "every line needs R, z and B at as many nodes" );
			for ( std::size_t j = 0; j < nodes; ++j )
				if ( !std::isfinite( line.radius[ j ] ) || !std::isfinite( line.z[ j ] ) || !std::isfinite( line.field[ j ] )
				     || !( line.field[ j ] > 0.0 ) || ( j > 0 && !( line.z[ j ] > line.z[ j - 1 ] ) ) )
					refuse( "a line needs finite R, a positive B and a z that increases" );
		}

		std::size_t const cellCount = cells.cellCount(), count = cells.nodesPerCell(), speciesCount = held.species.size();
		table.resize( cellCount*speciesCount*2 );
		for ( std::size_t c = 0; c < cellCount; ++c )
			middles.push_back( lines[ c*count ].z[ middle ] );

		// THE PLACES of each line, side and species, from the midplane out:
		// placesBetween of them an interval, R and B the cubic through four nodes
		// in z.
		std::size_t const places = middle*placesBetween + 1;
		struct Walk
		{
			std::vector<PassedPlace> place;
			/// Each one's | z - z_mid |.
			std::vector<double> distance;
			/// The first with a higher one before it, or as many as there are.
			std::size_t first = 0;
			bool mirrored = false;
		};
		std::vector<Walk> walks( lines.size()*speciesCount*2 );
		auto const walkOf = [ & ]( std::size_t line, std::size_t s, std::size_t side ) -> Walk & { return walks[ ( line*speciesCount + s )*2 + side ]; };
		auto const nodeAt = [ & ]( std::size_t side, std::size_t i ) { return side == 0 ? middle - i : middle + i; };
#ifdef _OPENMP
		int const team = threads == 0 ? omp_get_max_threads() : static_cast<int>( threads );
		#pragma omp parallel for schedule( static ) num_threads( team )
#else
		static_cast<void>( threads );
#endif
		for ( std::size_t l = 0; l < lines.size(); ++l )
		{
			PassedLine const &line = lines[ l ];
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				if ( held.species[ s ].surfaces.empty() )
					continue;
				for ( std::size_t side = 0; side < 2; ++side )
				{
					Walk &walk = walkOf( l, s, side );
					walk.place.resize( places );
					for ( std::size_t p = 0; p < places; ++p )
					{
						// The four nodes around it, the first interval's across the
						// midplane, where B and U are even.
						std::size_t const i = std::min( p/placesBetween, middle - 1 );
						std::array<std::size_t, 4> node{};
						std::array<double, 4> at{}, value{}, slope{};
						for ( std::size_t q = 0; q < 4; ++q )
						{
							std::size_t const shifted = std::min( i, middle - 2 ) + q;
							node[ q ] = side == 0 ? middle + 1 - shifted : middle + shifted - 1;
							at[ q ] = line.z[ node[ q ] ];
						}
						double const from = line.z[ nodeAt( side, i ) ], to = line.z[ nodeAt( side, i + 1 ) ];
						double const z = from + ( to - from )*static_cast<double>( p - i*placesBetween )/static_cast<double>( placesBetween );
						lagrange( at.data(), 4, z, value.data(), slope.data() );
						double radius = 0.0, field = 0.0;
						for ( std::size_t q = 0; q < 4; ++q )
						{
							radius += value[ q ]*line.radius[ node[ q ] ];
							field += value[ q ]*line.field[ node[ q ] ];
						}
						walk.distance.push_back( std::abs( z - line.z[ middle ] ) );
						walk.place[ p ] = { plasma->potentialEnergy( s, cells.nodes()[ l ], radius, z ).value, field };
					}
					walk.first = places;
					double highest = walk.place[ 0 ].potentialEnergy, strongest = walk.place[ 0 ].field;
					double size = 0.0;
					for ( PassedPlace const &one : walk.place )
						size = std::max( size, std::abs( one.potentialEnergy ) );
					for ( std::size_t p = 1; p < places && walk.first == places; ++p )
					{
						PassedPlace const &here = walk.place[ p ];
						if ( highest - here.potentialEnergy > higherShare*size || strongest - here.field > higherShare*strongest )
							walk.first = p;
						highest = std::max( highest, here.potentialEnergy );
						strongest = std::max( strongest, here.field );
					}
				}
				// A line that is its own mirror image is read on one side.
				Walk const &lower = walkOf( l, s, 0 );
				Walk &upper = walkOf( l, s, 1 );
				double size = 0.0;
				for ( PassedPlace const &one : lower.place )
					size = std::max( size, std::abs( one.potentialEnergy ) );
				upper.mirrored = lower.first == upper.first;
				for ( std::size_t p = 0; p < places; ++p )
					upper.mirrored = upper.mirrored
						&& std::abs( lower.place[ p ].potentialEnergy - upper.place[ p ].potentialEnergy ) <= sameShare*size
						&& std::abs( lower.place[ p ].field - upper.place[ p ].field ) <= sameShare*lower.place[ p ].field;
			}
		}

		// WHAT IS TO BE READ: each cell's lines all from the one place, four at
		// least, and each line's midplane density.
		struct Read
		{
			std::size_t line, species, side, place;
			double *into;
		};
		std::vector<Read> reads;
		std::vector<double> central( lines.size()*speciesCount, 0.0 );
		std::vector<std::size_t> starts( table.size(), places );
		for ( std::size_t c = 0; c < cellCount; ++c )
			for ( std::size_t s = 0; s < speciesCount; ++s )
			{
				if ( held.species[ s ].surfaces.empty() )
					continue;
				bool any = false;
				for ( std::size_t side = 0; side < 2; ++side )
				{
					std::size_t &start = starts[ ( c*speciesCount + s )*2 + side ];
					for ( std::size_t j = 0; j < count; ++j )
						start = std::min( start, walkOf( c*count + j, s, side ).first );
					if ( start == places )
						continue;
					start = std::min( start, places - 4 );
					std::size_t const knots = std::min( mostKnots, places - start );
					any = true;
					Cell &cell = table[ ( c*speciesCount + s )*2 + side ];
					cell.lines.resize( count );
					for ( std::size_t j = 0; j < count; ++j )
					{
						std::size_t const l = c*count + j;
						Side &one = cell.lines[ j ];
						one.value.assign( knots, 0.0 );
						for ( std::size_t i = 0; i < knots; ++i )
						{
							std::size_t const p = start + ( i*( places - 1 - start ) )/( knots - 1 );
							one.distance.push_back( walkOf( l, s, side ).distance[ p ] );
							if ( side == 0 || !walkOf( l, s, 1 ).mirrored || starts[ ( c*speciesCount + s )*2 ] != start )
								reads.push_back( { l, s, side, p, &one.value[ i ] } );
						}
						cell.start = std::max( cell.start, one.distance.front() );
					}
				}
				for ( std::size_t j = 0; j < count && any; ++j )
					reads.push_back( { c*count + j, s, 1, 0, &central[ ( c*count + j )*speciesCount + s ] } );
			}
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic ) num_threads( team )
#endif
		for ( std::size_t r = 0; r < reads.size(); ++r )
		{
			Read const &read = reads[ r ];
			std::vector<PassedPlace> const &place = walkOf( read.line, read.species, read.side ).place;
			std::size_t const here = read.place;
			DistributionMoments value, slope;
			held.species[ read.species ].surfaces[ read.line ].moments( place[ here ].field, place[ here ].potentialEnergy, value, slope,
			                                                           { place.data(), here } );
			*read.into = value.density;
		}

		for ( std::size_t c = 0; c < cellCount; ++c )
			for ( std::size_t s = 0; s < speciesCount; ++s )
				for ( std::size_t side = 0; side < 2; ++side )
				{
					std::size_t const where = ( c*speciesCount + s )*2 + side;
					Cell &cell = table[ where ];
					for ( std::size_t j = 0; j < cell.lines.size(); ++j )
					{
						cell.scale = std::max( cell.scale, linearShare*std::abs( central[ ( c*count + j )*speciesCount + s ] ) );
						if ( side == 1 && walkOf( c*count + j, s, 1 ).mirrored && starts[ where ] == starts[ where - 1 ] )
							cell.lines[ j ].value = table[ where - 1 ].lines[ j ].value;
					}
				}
		// The lower side's table is of densities until its upper one has them.
		for ( Cell &cell : table )
		{
			if ( !( cell.scale > 0.0 ) )
				cell.scale = std::numeric_limits<double>::min();
			for ( Side &one : cell.lines )
			{
				std::size_t const knots = one.value.size();
				for ( double &value : one.value )
					value = std::asinh( value/cell.scale );
				for ( std::size_t i = 0; i < knots; ++i )
				{
					std::size_t const from = around( i, knots );
					std::array<double, 4> value{}, slope{};
					lagrange( one.distance.data() + from, 4, one.distance[ i ], value.data(), slope.data() );
					double sum = 0.0;
					for ( std::size_t q = 0; q < 4; ++q )
						sum += slope[ q ]*one.value[ from + q ];
					one.slope.push_back( sum );
				}
			}
		}
	}

	PassedDensity::Cell const *PassedDensity::serving( std::size_t index, double psiN, double z ) const
	{
		std::size_t const c = plasma->held().cells.cell( psiN );
		double const from = z - middles[ c ];
		Cell const &cell = table[ ( c*plasma->held().species.size() + index )*2 + ( from < 0.0 ? 0 : 1 ) ];
		return !cell.lines.empty() && std::abs( from ) > cell.start ? &cell : nullptr;
	}

	bool PassedDensity::beyondPeak( std::size_t index, double psiN, double z ) const
	{
		static_cast<void>( plasma->held().species.at( index ) );
		return serving( index, psiN, z ) != nullptr;
	}

	DensityReading PassedDensity::density( std::size_t index, double psiN, double radius, double z, double field ) const
	{
		HeldPlasma const &held = plasma->held();
		HeldSpecies const &species = held.species.at( index );
		Cell const *const cell = serving( index, psiN, z );
		if ( cell == nullptr )
			return plasma->density( index, psiN, radius, z, field );

		std::size_t const c = held.cells.cell( psiN ), count = held.cells.nodesPerCell();
		double const from = z - middles[ c ], outwards = from < 0.0 ? -1.0 : 1.0;
		std::array<double, transportMaxNodes> weight{}, weightSlope{};
		lagrange( held.cells.nodes().data() + c*count, count, psiN, weight.data(), weightSlope.data() );
		double value = 0.0, byPsi = 0.0, byZ = 0.0;
		for ( std::size_t j = 0; j < count; ++j )
		{
			Side const &line = cell->lines[ j ];
			// The ends are the lines' own: nothing is read beyond them.
			double const at = std::clamp( std::abs( from ), line.distance.front(), line.distance.back() );
			std::size_t const i = static_cast<std::size_t>( std::upper_bound( line.distance.begin() + 1, line.distance.end() - 1, at )
			                                                - line.distance.begin() ) - 1;
			double const width = line.distance[ i + 1 ] - line.distance[ i ], t = ( at - line.distance[ i ] )/width, u = 1.0 - t;
			double const here = u*u*( 1.0 + 2.0*t )*line.value[ i ] + t*t*( 3.0 - 2.0*t )*line.value[ i + 1 ]
				+ width*t*u*( u*line.slope[ i ] - t*line.slope[ i + 1 ] );
			double const along = 6.0*t*u*( line.value[ i + 1 ] - line.value[ i ] )/width
				+ u*( 1.0 - 3.0*t )*line.slope[ i ] + t*( 3.0*t - 2.0 )*line.slope[ i + 1 ];
			value += weight[ j ]*here;
			byPsi += weightSlope[ j ]*here;
			byZ += weight[ j ]*along*outwards;
		}
		DensityReading out;
		double const chain = cell->scale*std::cosh( value );
		out.value = cell->scale*std::sinh( value );
		out.byPsi = chain*byPsi;
		out.byZ = chain*byZ;
		if ( !species.maxwellians.empty() )
		{
			DensityReading const whole = plasma->maxwellianDensity( index, psiN, radius, z );
			out.value += whole.value;
			out.byPsi += whole.byPsi;
			out.byRadius += whole.byRadius;
			out.byZ += whole.byZ;
		}
		return out;
	}
}
