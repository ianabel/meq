#include "HeldInput.hpp"

#include "Digest.hpp"

#include <boost/math/interpolators/barycentric_rational.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace meq
{
	namespace
	{
		/// The order Floater and Hormann's interpolant blends polynomials of:
		/// the value's error is one order higher in the nodes' spacing.
		constexpr std::size_t blendedDegree = 5;

		[[noreturn]] void refuse( std::string const &what )
		{
			throw std::invalid_argument( "a held plasma: " + what );
		}

		/// @a given as the profile it is, on the transport cells' own nodes.
		NodalProfile onNodes( BandProfile const &given, TransportCells const &cells, std::size_t width, std::string const &what )
		{
			if ( given.x.empty() )
				refuse( what + " is not stated" );
			if ( given.width != width )
				refuse( what + " is " + std::to_string( given.width ) + " values a node and not " + std::to_string( width ) );
			// The nodes are the caller's own arithmetic, so equal to round-off.
			bool same = given.x.size() == cells.nodeCount();
			for ( std::size_t i = 0; same && i < given.x.size(); ++i )
				same = std::abs( given.x[ i ] - cells.nodes()[ i ] ) <= 1.0e-12;
			if ( !same )
				refuse( what + " is not on the transport cells' own nodes, k + 1 Chebyshev nodes of the first kind in each" );
			std::size_t const entries = width*cells.nodeCount();
			if ( given.value.size() != entries || given.derivative.size() != entries )
				refuse( what + " is not one value and one slope an entry" );
			return { given.value, given.derivative };
		}

		std::vector<DistributionSurface> surfaces( NumericalDistribution const &given, double mass, std::size_t count,
		                                           std::string const &name )
		{
			std::size_t const cells = given.openBelow.size();
			std::size_t const nodes = static_cast<std::size_t>( std::max( given.degree, 0 ) ) + 1;
			std::size_t const entries = cells*nodes*nodes;
			if ( cells == 0 || given.cells.size() != 6*cells*count || given.values.size() != entries*count
			     || given.slopes.size() != entries*count || ( !given.temperature.empty() && given.temperature.size() != count ) )
				refuse( "species \"" + name + "\" states f_s on " + std::to_string( cells ) + " cells of degree "
				        + std::to_string( given.degree ) + ", which on " + std::to_string( count ) + " surfaces is "
				        + std::to_string( 6*cells*count ) + " cell entries, " + std::to_string( entries*count )
				        + " values and as many slopes, and one temperature a surface or none; it states "
				        + std::to_string( given.cells.size() ) + ", " + std::to_string( given.values.size() ) + ", "
				        + std::to_string( given.slopes.size() ) + " and " + std::to_string( given.temperature.size() ) );
			std::vector<DistributionSurface> out;
			out.reserve( count );
			for ( std::size_t i = 0; i < count; ++i )
			{
				std::vector<DistributionCell> own( cells );
				for ( std::size_t c = 0; c < cells; ++c )
				{
					double const *const e = given.cells.data() + 6*( cells*i + c );
					own[ c ] = { e[ 0 ], e[ 1 ], e[ 2 ], e[ 3 ], e[ 4 ], e[ 5 ], given.openBelow[ c ] != 0 };
				}
				auto const block = [ & ]( std::vector<double> const &from )
				{
					auto const start = from.begin() + static_cast<std::ptrdiff_t>( entries*i );
					return std::vector<double>( start, start + static_cast<std::ptrdiff_t>( entries ) );
				};
				try
				{
					out.emplace_back( mass, given.degree, std::move( own ), block( given.values ), block( given.slopes ),
					                  given.temperature.empty() ? std::numeric_limits<double>::infinity() : given.temperature[ i ] );
				}
				catch ( std::invalid_argument const &error )
				{
					refuse( "species \"" + name + "\" on surface " + std::to_string( i ) + ": " + error.what() );
				}
			}
			return out;
		}
	}

	HeldPlasma heldPlasma( SessionInput const &input, std::vector<HeldIdentity> const &named )
	{
		HeldFields const &held = input.held;
		if ( held.empty() )
			refuse( "no transport cells are stated" );
		if ( held.faces.front() != 0.0 || held.faces.back() != 1.0 )
			refuse( "the transport cells' faces are in psi_N and run from 0 to 1, label to label" );
		// What a held plasma does not read is not taken in silence.
		auto const beside = []( std::string const &slot )
		{
			refuse( "the table \"" + slot + "\" is stated beside it, which its source does not read" );
		};
		for ( auto const &entry : input.profiles )
			beside( entry.first );
		for ( auto const &entry : input.bandProfiles )
			beside( entry.first );
		if ( !input.angularMomentum.x.empty() )
			refuse( "an angular momentum is stated beside it: omega is given, and the angular momentum is read off the answer" );
		for ( auto const &entry : input.species )
			if ( std::none_of( named.begin(), named.end(), [ & ]( HeldIdentity const &one ) { return one.name == entry.first; } ) )
				refuse( "\"" + entry.first + "\" is no species of the configuration" );

		HeldPlasma out{ TransportCells( held.faces, held.degree ), {}, {}, {}, {} };
		if ( held.potential.width < 2 )
			refuse( "the potential is on fewer than two heights" );
		out.potential = { held.low, held.high, held.potential.width,
		                  onNodes( held.potential, out.cells, held.potential.width, "the potential" ) };
		out.rotation = onNodes( held.rotation, out.cells, 1, "the rotation" );
		out.midplaneRadius = onNodes( held.midplaneRadius, out.cells, 1, "the midplane radius" );
		for ( HeldIdentity const &one : named )
		{
			auto const found = input.species.find( one.name );
			if ( found == input.species.end() || ( found->second.maxwellians.empty() && found->second.numerical.empty() ) )
				refuse( "species \"" + one.name + "\" states no distribution, and every species states its own" );
			HeldSpecies species;
			species.mass = one.mass;
			species.charge = one.charge;
			for ( AnalyticMaxwellian const &given : found->second.maxwellians )
			{
				std::string const whose = "species \"" + one.name + "\"'s Maxwellian";
				if ( !given.content.x.empty() )
					refuse( whose + " states a content: its density is given, and its content is read off the answer" );
				if ( !given.rotation.x.empty() )
					refuse( whose + " states a rotation: omega is one for every species, HeldFields' own" );
				species.maxwellians.push_back( { onNodes( given.density, out.cells, 1, whose + ", its density," ),
				                                 onNodes( given.temperature, out.cells, 1, whose + ", its temperature," ) } );
			}
			if ( !found->second.numerical.empty() )
				species.surfaces = surfaces( found->second.numerical, one.mass, out.cells.nodeCount(), one.name );
			out.species.push_back( std::move( species ) );
		}
		return out;
	}

	std::uint64_t heldDigest( SessionInput const &input )
	{
		std::uint64_t digest = digestSeed();
		auto const count = [ & ]( auto n ) { digest = digestAppend( digest, static_cast<std::int64_t>( n ) ); };
		// Each array behind its length, so that no two inputs run together.
		auto const numbers = [ & ]( std::vector<double> const &values )
		{
			count( values.size() );
			for ( double const v : values )
				digest = digestAppend( digest, v );
		};
		auto const profile = [ & ]( BandProfile const &one )
		{
			count( one.width );
			numbers( one.x );
			numbers( one.value );
			numbers( one.derivative );
		};
		HeldFields const &held = input.held;
		numbers( held.faces );
		count( held.degree );
		numbers( { held.low, held.high, held.margin } );
		count( held.fieldNodes );
		count( held.potentialNodes );
		profile( held.potential );
		profile( held.rotation );
		profile( held.midplaneRadius );
		count( input.species.size() );
		for ( auto const &entry : input.species )
		{
			count( entry.first.size() );
			for ( char const c : entry.first )
				count( c );
			count( entry.second.maxwellians.size() );
			for ( AnalyticMaxwellian const &one : entry.second.maxwellians )
			{
				profile( one.density );
				profile( one.temperature );
			}
			NumericalDistribution const &f = entry.second.numerical;
			count( f.degree );
			count( f.openBelow.size() );
			for ( int const open : f.openBelow )
				count( open != 0 );
			numbers( f.cells );
			numbers( f.values );
			numbers( f.slopes );
			numbers( f.temperature );
		}
		return digest;
	}

	std::vector<PressureSample> pressureSamples( TransportCells const &cells,
	                                             std::vector<std::vector<StatePoint>> const &elements )
	{
		std::vector<PressureSample> out;
		std::vector<double> const nodes = cells.nodes();
		std::size_t const count = cells.nodesPerCell();
		for ( std::vector<StatePoint> const &points : elements )
		{
			if ( points.empty() )
				continue;
			auto const [ least, most ] = std::minmax_element( points.begin(), points.end(),
				[]( StatePoint const &a, StatePoint const &b ) { return a.psiN < b.psiN; } );
			double const pad = 0.5*( most->psiN - least->psiN );
			double const low = least->psiN - pad, high = most->psiN + pad;
			for ( std::size_t c = 0; c < cells.cellCount(); ++c )
			{
				double const from = cells.faces()[ c ], to = cells.faces()[ c + 1 ];
				if ( to < low || from > high )
					continue;
				// A face is a cell's own where TransportCells::cell() says so, and
				// the table is made a cell at a time: the upper one is taken just
				// inside.
				double const upper = cells.cell( to ) == c ? to : std::nextafter( to, from );
				std::vector<double> places = { from, upper };
				places.insert( places.end(), nodes.begin() + static_cast<std::ptrdiff_t>( c*count ),
				               nodes.begin() + static_cast<std::ptrdiff_t>( ( c + 1 )*count ) );
				for ( StatePoint const &p : points )
				{
					if ( p.psiN >= from && p.psiN <= upper )
						out.push_back( { p.psiN, p.radius, p.z, p.field } );
					for ( double const psiN : places )
					{
						double const square = p.radius*p.radius + 2.0*( psiN - p.psiN )/p.byHalfSquare;
						// Past the axis, or where psi_N does not move with R,
						// there is no such point.
						if ( psiN != p.psiN && square > 0.0 && std::isfinite( square ) )
							out.push_back( { psiN, std::sqrt( square ), p.z, p.field } );
					}
				}
			}
		}
		return out;
	}

	PotentialOnHeights potentialOnHeights( LinePotentials const &lines, double low, double high, std::size_t count )
	{
		std::size_t const n = lines.nodes;
		if ( count < 2 || !( high > low ) )
			throw std::invalid_argument( "meq::potentialOnHeights: at least two heights, from the lower to the higher" );
		if ( n < 4 || lines.z.empty() || lines.z.size() % n != 0 || lines.zSlope.size() != lines.z.size()
		     || lines.value.size() != lines.z.size() || lines.slope.size() != lines.z.size() )
			throw std::invalid_argument( "meq::potentialOnHeights: at least four nodes a line, and one entry a node in every array" );
		for ( std::vector<double> const *one : { &lines.z, &lines.zSlope, &lines.value, &lines.slope } )
			if ( !std::all_of( one->begin(), one->end(), []( double v ) { return std::isfinite( v ); } ) )
				throw std::invalid_argument( "meq::potentialOnHeights: an entry is not finite" );
		std::size_t const lineCount = lines.z.size()/n;
		PotentialOnHeights out;
		out.value.resize( lineCount*count );
		out.slope.resize( lineCount*count );
		using Interpolant = boost::math::interpolators::barycentric_rational<double>;
		std::size_t const degree = std::min( blendedDegree, n - 1 );
		for ( std::size_t l = 0; l < lineCount; ++l )
		{
			double const *const z = lines.z.data() + l*n;
			if ( std::adjacent_find( z, z + n, []( double a, double b ) { return !( b > a ); } ) != z + n )
				throw std::invalid_argument( "meq::potentialOnHeights: z does not increase along line " + std::to_string( l ) );
			Interpolant const value( z, lines.value.data() + l*n, n, degree );
			std::vector<double> atHeight( n );
			for ( std::size_t j = 0; j < n; ++j )
				atHeight[ j ] = lines.slope[ l*n + j ] - value.prime( z[ j ] )*lines.zSlope[ l*n + j ];
			Interpolant const slope( z, atHeight.data(), n, degree );
			for ( std::size_t i = 0; i < count; ++i )
			{
				double const height = low + ( high - low )*double( i )/double( count - 1 );
				double const on = std::clamp( height, z[ 0 ], z[ n - 1 ] ), past = height - on;
				out.value[ l*count + i ] = value( on ) + ( past != 0.0 ? past*value.prime( on ) : 0.0 );
				out.slope[ l*count + i ] = slope( on ) + ( past != 0.0 ? past*slope.prime( on ) : 0.0 );
				out.continued = std::max( out.continued, std::abs( past ) );
			}
		}
		return out;
	}
}
