#include "MeshSizing.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "Anisotropy.hpp"
#include "Config.hpp"
#include "Digest.hpp"
#include "RotatingSource.hpp"
#include "SourceFactory.hpp"

namespace meq
{
	namespace
	{
		/// body( row ) for every row, threaded; the first failing row's
		/// exception is the one thrown, at every thread count.
		void overRows( std::size_t rows, std::function<void( std::size_t )> const &body )
		{
			std::vector<std::exception_ptr> failures( rows );
#ifdef _OPENMP
			#pragma omp parallel for schedule( dynamic, 4 )
#endif
			for ( long row = 0; row < static_cast<long>( rows ); ++row )
			{
				std::size_t const at = static_cast<std::size_t>( row );
				try
				{
					body( at );
				}
				catch ( ... )
				{
					failures[ at ] = std::current_exception();
				}
			}
			for ( std::exception_ptr const &failure : failures )
				if ( failure )
					std::rethrow_exception( failure );
		}

		/// A point past an end, reflected about it.
		std::size_t reflected( long at, std::size_t count )
		{
			long const last = static_cast<long>( count ) - 1;
			if ( last == 0 )
				return 0;
			at = std::abs( at ) % ( 2*last );
			return static_cast<std::size_t>( at > last ? 2*last - at : at );
		}

		/// @a values under a Gaussian of deviation @a width grid spacings.
		std::vector<double> smoothed( std::vector<double> const &values, std::size_t radii, std::size_t heights,
		                              double width )
		{
			long const reach = static_cast<long>( std::ceil( 4.0*width ) );
			std::vector<double> weight( static_cast<std::size_t>( reach ) + 1 );
			double total = 0.0;
			for ( long n = 0; n <= reach; ++n )
			{
				double const x = static_cast<double>( n )/width;
				weight[ static_cast<std::size_t>( n ) ] = std::exp( -0.5*x*x );
				total += ( n == 0 ? 1.0 : 2.0 )*weight[ static_cast<std::size_t>( n ) ];
			}
			for ( double &w : weight )
				w /= total;

			std::vector<double> across( values.size() ), out( values.size() );
			overRows( heights, [ & ]( std::size_t j )
			{
				for ( std::size_t i = 0; i < radii; ++i )
				{
					double sum = weight[ 0 ]*values[ j*radii + i ];
					for ( long n = 1; n <= reach; ++n )
						sum += weight[ static_cast<std::size_t>( n ) ]
						       *( values[ j*radii + reflected( static_cast<long>( i ) - n, radii ) ]
						          + values[ j*radii + reflected( static_cast<long>( i ) + n, radii ) ] );
					across[ j*radii + i ] = sum;
				}
			} );
			overRows( heights, [ & ]( std::size_t j )
			{
				for ( std::size_t i = 0; i < radii; ++i )
					out[ j*radii + i ] = weight[ 0 ]*across[ j*radii + i ];
				for ( long n = 1; n <= reach; ++n )
				{
					std::size_t const below = reflected( static_cast<long>( j ) - n, heights )*radii;
					std::size_t const above = reflected( static_cast<long>( j ) + n, heights )*radii;
					for ( std::size_t i = 0; i < radii; ++i )
						out[ j*radii + i ] += weight[ static_cast<std::size_t>( n ) ]*( across[ below + i ] + across[ above + i ] );
				}
			} );
			return out;
		}

		void require( bool holds, char const *what )
		{
			if ( !holds )
				throw std::invalid_argument( std::string( "meq::meshSizes: " ) + what );
		}

		/// The size as the table's text carries it, so that the digest is of
		/// what the generator reads.
		std::string written( double size )
		{
			char text[ 32 ];
			std::snprintf( text, sizeof text, "%.6g", size );
			return text;
		}

		/// The fraction of the largest source below which the smoothed values
		/// are the Gaussian's own tail and their ratio is its curvature.
		constexpr double tailFraction = 1.0e-4;

		/// The labels' separation over the smoothing length.
		constexpr double smoothingsAcross = 20.0;
	}

	double MeshSizeTable::at( double radius, double z ) const
	{
		double const x = std::clamp( radius/spacing, 0.0, static_cast<double>( radii - 1 ) );
		double const y = std::clamp( ( z - zMin )/spacing, 0.0, static_cast<double>( heights - 1 ) );
		std::size_t const i = std::min( static_cast<std::size_t>( x ), radii - 2 );
		std::size_t const j = std::min( static_cast<std::size_t>( y ), heights - 2 );
		double const s = x - static_cast<double>( i ), t = y - static_cast<double>( j );
		std::size_t const n = j*radii + i;
		return ( 1.0 - t )*( ( 1.0 - s )*size[ n ] + s*size[ n + 1 ] )
		       + t*( ( 1.0 - s )*size[ n + radii ] + s*size[ n + radii + 1 ] );
	}

	std::string MeshSizeTable::digest() const
	{
		std::uint64_t value = digestSeed();
		for ( double const g : { spacing, zMin } )
			value = digestAppend( value, g );
		for ( std::size_t const count : { radii, heights } )
			value = digestAppend( value, static_cast<std::int64_t>( count ) );
		for ( double const h : size )
			value = digestAppend( value, std::stod( written( h ) ) );
		char text[ 20 ];
		std::snprintf( text, sizeof text, "%016llx", static_cast<unsigned long long>( value ) );
		return text;
	}

	void MeshSizeTable::write( std::ostream &out, std::vector<std::string> const &notes ) const
	{
		out << "# meq mesh sizes, for halfdisc.py --size-table: R from 0 and z, then a row of sizes per z\n";
		for ( std::string const &note : notes )
			out << "# " << note << "\n";
		char text[ 128 ];
		std::snprintf( text, sizeof text, "%.17g %.17g %zu %zu\n", spacing, zMin, radii, heights );
		out << "\ndigest " << digest() << "\n" << text;
		for ( std::size_t j = 0; j < heights; ++j )
			for ( std::size_t i = 0; i < radii; ++i )
				out << written( size[ j*radii + i ] ) << ( i + 1 < radii ? ' ' : '\n' );
	}

	MeshSizeTable meshSizes( SizingField const &field, MeshSizingRule const &rule )
	{
		auto const positive = []( double x ) { return std::isfinite( x ) && x > 0.0; };
		require( rule.degree >= 1, "the degree must be at least 1" );
		require( positive( rule.tolerance ), "the tolerance must be finite and positive" );
		require( positive( rule.outerSize ) && positive( rule.radius ) && positive( rule.growth ),
		         "the outer size, the disc's radius and the growth must be finite and positive" );
		require( positive( field.spacing ) && positive( field.smoothing ), "the grid's spacing and the smoothing length must be positive" );
		require( std::isfinite( field.span ) && field.span != 0.0, "the span between the labels must be finite and not zero" );
		require( field.radii >= 3 && field.heights >= 3, "the grid needs at least three points each way" );
		std::size_t const points = field.radii*field.heights;
		require( field.source.size() == points && field.inside.size() == points && field.gap.size() == field.heights,
		         "the field is not of the grid's size" );

		std::size_t const nR = field.radii, nZ = field.heights;
		double const width = field.smoothing/field.spacing;
		std::vector<double> const mean = smoothed( field.source, nR, nZ, width );
		std::vector<double> magnitude( points ), bend( points );
		overRows( nZ, [ & ]( std::size_t j )
		{
			// The one-sided ends take their neighbour's second difference.
			std::size_t const row = std::clamp<std::size_t>( j, 1, nZ - 2 );
			for ( std::size_t i = 0; i < nR; ++i )
			{
				std::size_t const n = j*nR + i;
				std::size_t const c = j*nR + std::clamp<std::size_t>( i, 1, nR - 2 ), r = row*nR + i;
				double const byR = mean[ c + 1 ] - 2.0*mean[ c ] + mean[ c - 1 ];
				double const byZ = mean[ r + nR ] - 2.0*mean[ r ] + mean[ r - nR ];
				magnitude[ n ] = std::abs( field.source[ n ] );
				bend[ n ] = ( byR*byR + byZ*byZ )/std::pow( field.spacing, 4 );
			}
		} );
		magnitude = smoothed( magnitude, nR, nZ, width );
		bend = smoothed( bend, nR, nZ, width );

		double const largest = *std::max_element( magnitude.begin(), magnitude.end() );
		require( std::isfinite( largest ), "the source is not finite" );
		// No feature is longer than the plasma: half its length.
		double const longest = 0.5*field.spacing*static_cast<double>( nZ - 1 );
		double const k = rule.degree;
		std::vector<double> wanted( points );
		std::vector<char> below( nZ, 0 );
		overRows( nZ, [ & ]( std::size_t j )
		{
			double const z = field.zMin + field.spacing*static_cast<double>( j );
			bool const onMidplane = field.readsMidplane && std::abs( z ) <= 0.5*field.spacing;
			for ( std::size_t i = 0; i < nR; ++i )
			{
				std::size_t const n = j*nR + i;
				double h = std::numeric_limits<double>::infinity();
				if ( largest > 0.0 && magnitude[ n ] > tailFraction*largest )
				{
					double const second = std::sqrt( bend[ n ] );
					double const length = second > 0.0 ? std::min( std::sqrt( magnitude[ n ]/second ), longest ) : longest;
					h = std::pow( rule.tolerance*std::abs( field.span )*std::pow( length, k )/magnitude[ n ], 1.0/( k + 2.0 ) );
				}
				if ( field.inside[ n ] )
				{
					h = std::min( h, field.gap[ j ] );
					if ( onMidplane )
						h = std::min( h, std::pow( std::pow( h, k + 2.0 )/( ( k + 2.0 )*field.gap[ j ] ), 1.0/( k + 1.0 ) ) );
				}
				h = std::min( h, rule.outerSize );
				if ( h < field.smoothing )
					below[ j ] = 1;
				wanted[ n ] = std::max( h, field.smoothing );
			}
		} );

		MeshSizeTable out;
		out.floorReached = std::any_of( below.begin(), below.end(), []( char b ) { return b != 0; } );
		// Two smoothing lengths: the grading makes anything finer redundant.
		std::size_t const intervals = static_cast<std::size_t>( std::ceil( rule.radius/( 2.0*field.smoothing ) ) );
		out.spacing = rule.radius/static_cast<double>( intervals );
		out.zMin = -rule.radius;
		out.radii = intervals + 1;
		out.heights = 2*intervals + 1;
		out.size.assign( out.radii*out.heights, rule.outerSize );
		// The least of the field's points in the node's cell, so a narrow
		// feature between two nodes is not stepped over.
		for ( std::size_t j = 0; j < nZ; ++j )
		{
			double const z = field.zMin + field.spacing*static_cast<double>( j );
			long const row = std::lround( ( z - out.zMin )/out.spacing );
			if ( row < 0 || row >= static_cast<long>( out.heights ) )
				continue;
			for ( std::size_t i = 0; i < nR; ++i )
			{
				long const column = std::lround( field.spacing*static_cast<double>( i )/out.spacing );
				if ( column >= static_cast<long>( out.radii ) )
					break;
				double &h = out.size[ static_cast<std::size_t>( row )*out.radii + static_cast<std::size_t>( column ) ];
				h = std::min( h, wanted[ j*nR + i ] );
			}
		}

		// THE GRADING: h( x ) = min_y ( h( y ) + growth |x - y| ) by sweeps over
		// the eight neighbours, to a fixed point.
		double const step = rule.growth*out.spacing, diagonal = std::sqrt( 2.0 )*step;
		long const columns = static_cast<long>( out.radii ), rows = static_cast<long>( out.heights );
		auto const relax = [ & ]( long i, long j, long di, long dj, double rise )
		{
			long const a = i + di, b = j + dj;
			if ( a < 0 || a >= columns || b < 0 || b >= rows )
				return false;
			double &h = out.size[ static_cast<std::size_t>( j*columns + i ) ];
			double const bound = out.size[ static_cast<std::size_t>( b*columns + a ) ] + rise;
			if ( !( bound < h ) )
				return false;
			h = bound;
			return true;
		};
		for ( bool moved = true; moved; )
		{
			moved = false;
			for ( long const way : { 1L, -1L } )
				for ( long m = 0; m < rows*columns; ++m )
				{
					long const at = way > 0 ? m : rows*columns - 1 - m;
					long const i = at % columns, j = at/columns;
					bool changed = relax( i, j, -way, 0, step );
					changed = relax( i, j, 0, -way, step ) || changed;
					changed = relax( i, j, -way, -way, diagonal ) || changed;
					changed = relax( i, j, way, -way, diagonal ) || changed;
					moved = moved || changed;
				}
		}

		// Equilateral triangles of side h: h^2 sqrt( 3 )/4 each.
		for ( std::size_t j = 0; j < out.heights; ++j )
			for ( std::size_t i = 0; i < out.radii; ++i )
			{
				double const r = out.spacing*static_cast<double>( i ), z = out.zMin + out.spacing*static_cast<double>( j );
				if ( std::hypot( r, z ) > rule.radius )
					continue;
				double const h = out.size[ j*out.radii + i ];
				out.elements += ( i == 0 ? 0.5 : 1.0 )*out.spacing*out.spacing/( 0.25*std::sqrt( 3.0 )*h*h );
			}
		return out;
	}

	double meshSizingTolerance( double target, int degree )
	{
		if ( degree < 2 )
			throw std::invalid_argument( "meq::meshSizingTolerance: calibrated from degree 2, not "
			                             + std::to_string( degree ) );
		// The envelope of the five cases' errors is C_k tau^( 3/4 ), and the
		// margin is on the error.
		constexpr double envelope[] = { 7.0e-4, 7.0e-5, 1.1e-5 };
		constexpr double margin = 2.0;
		double const c = envelope[ std::min( degree, 4 ) - 2 ];
		return std::pow( target/( margin*c ), 4.0/3.0 );
	}

	SizingField startingSource( Configuration const &config )
	{
		SourceConfig const &posed = config.getSource();
		MeshGeneratorConfig const &g = config.getMesh().generate;
		std::string const &file = config.getFileName();
		std::string const key = "mesh.generate.SizeFromSource";
		auto const refuse = [ & ]( std::string const &why )
		{
			throw ConfigError( file, key, "reads the source on the vacuum's flux, and " + why
			                   + ". Give PlasmaSize instead" );
		};

		std::shared_ptr<ConductorField const> const coils = vacuumField( config );
		if ( coils->empty() )
			refuse( "the configuration has no [[coils]]" );
		double const innerR = posed.axisPoint.radius, innerZ = posed.axisPoint.z;
		double const outerR = config.getBoundary().limiter.radius, outerZ = config.getBoundary().limiter.z;
		double const inner = coils->psi( innerR, innerZ ), outer = coils->psi( outerR, outerZ );

		std::shared_ptr<NormalisedSource> const source = makeNormalisedSource( posed, file );
		std::unique_ptr<Anisotropy const> const anisotropy = makeAnisotropy( posed, file );
		try
		{
			source->setNormalisation( inner, outer );
			MidplaneField const midplane = [ &coils ]( double radius, double &psi, double &slope )
			{
				double byZ = 0.0;
				psi = coils->psi( radius, 0.0 );
				if ( radius > 0.0 )
					coils->gradPsi( radius, 0.0, slope, byZ );
				else
					slope = 0.0;
				return true;
			};
			if ( source->readsVacuumMidplane() )
				source->setVacuumMidplaneField( midplane, 0.0, g.plasmaRMax, inner, outer, true );
			else if ( source->readsMidplane() )
			{
				auto *const rotating = dynamic_cast<NormalisedRotatingSource *>( source.get() );
				if ( rotating == nullptr )
					refuse( "this source reads the midplane and takes no crossing" );
				rotating->setMidplaneField( midplane, 0.0, g.plasmaRMax );
			}
		}
		catch ( ConfigError const & )
		{
			throw;
		}
		catch ( std::exception const &error )
		{
			refuse( std::string( "it cannot be posed there: " ) + error.what() );
		}

		SizingField out;
		out.span = inner - outer;
		out.readsMidplane = source->readsMidplane();
		out.smoothing = std::hypot( outerR - innerR, outerZ - innerZ )/smoothingsAcross;
		std::size_t const intervals = static_cast<std::size_t>( std::ceil( posed.axialEdge/( 0.5*out.smoothing ) ) );
		out.spacing = posed.axialEdge/static_cast<double>( intervals );
		out.zMin = -posed.axialEdge;
		out.heights = 2*intervals + 1;
		out.radii = static_cast<std::size_t>( std::floor( g.plasmaRMax/out.spacing ) ) + 1;
		std::size_t const nR = out.radii, nZ = out.heights;
		out.source.assign( nR*nZ, 0.0 );
		out.inside.assign( nR*nZ, 0 );
		out.gap.assign( nZ, 0.0 );

		double const lower = source->plasmaSupportLower(), upper = source->plasmaSupportUpper();
		std::vector<double> flux( nR*nZ ), fluxR( nR*nZ ), fluxZ( nR*nZ ), delta( nR*nZ, 0.0 );
		auto const heightOf = [ &out ]( std::size_t j ) { return out.zMin + out.spacing*static_cast<double>( j ); };
		try
		{
			overRows( nZ, [ & ]( std::size_t j )
			{
				double const z = heightOf( j );
				double enters = -1.0, leaves = -1.0, before = 0.0;
				bool entered = false, left = false;
				for ( std::size_t i = 0; i < nR; ++i )
				{
					std::size_t const n = j*nR + i;
					double const r = out.spacing*static_cast<double>( i );
					flux[ n ] = coils->psi( r, z );
					double const label = ( flux[ n ] - outer )/( inner - outer );
					if ( i > 0 )
					{
						coils->gradPsi( r, z, fluxR[ n ], fluxZ[ n ] );
						// The labels' crossings, outward from the axis, whose
						// label is past the inner one's.
						if ( enters < 0.0 && before > 1.0 && label <= 1.0 )
							enters = r - out.spacing*( 1.0 - label )/( before - label );
						if ( leaves < 0.0 && before > 0.0 && label <= 0.0 )
							leaves = r + out.spacing*label/( before - label );
					}
					before = label;
					// The first run outward: past the coils' ridge the flux
					// comes back through the labels.
					bool const within = i > 0 && !left && label > lower && label < upper;
					left = left || ( entered && !within );
					entered = entered || within;
					if ( !within )
						continue;
					out.inside[ n ] = 1;
					out.source[ n ] = source->fInsidePlasma( r, z, flux[ n ] );
					if ( anisotropy )
					{
						double const argument = anisotropy->argument() == Anisotropy::Argument::NormalisedFlux ? label : flux[ n ];
						auto const *const reads = dynamic_cast<FieldAnisotropy const *>( anisotropy.get() );
						double const field = std::hypot( fluxR[ n ], fluxZ[ n ] )/r;
						delta[ n ] = reads ? reads->pressure( r, z, argument )/( field*field ) : anisotropy->delta( r, z, argument );
						if ( !( delta[ n ] < 1.0 ) )
							throw std::runtime_error( "Delta is " + std::to_string( delta[ n ] ) + " at ( "
							                          + std::to_string( r ) + ", " + std::to_string( z )
							                          + " ), past the firehose limit" );
					}
				}
				if ( enters < 0.0 || leaves < 0.0 )
					throw std::runtime_error( "at z = " + std::to_string( z ) + " the vacuum's two labels do not both "
					                          "cross R < PlasmaRMax = " + std::to_string( g.plasmaRMax ) );
				out.gap[ j ] = leaves - enters;
			} );
			if ( anisotropy )
				overRows( nZ, [ & ]( std::size_t j )
				{
					// Differences between points of the plasma only: Delta's
					// jump at a label is not a slope.
					auto const slope = [ & ]( std::size_t n, std::size_t stride, bool low, bool high )
					{
						bool const down = low && out.inside[ n - stride ], up = high && out.inside[ n + stride ];
						double const a = down ? delta[ n - stride ] : delta[ n ], b = up ? delta[ n + stride ] : delta[ n ];
						return down || up ? ( b - a )/( out.spacing*( down && up ? 2.0 : 1.0 ) ) : 0.0;
					};
					for ( std::size_t i = 0; i < nR; ++i )
					{
						std::size_t const n = j*nR + i;
						if ( out.inside[ n ] )
							out.source[ n ] = ( out.source[ n ] - slope( n, 1, i > 0, i + 1 < nR )*fluxR[ n ]
							                    - slope( n, nR, j > 0, j + 1 < nZ )*fluxZ[ n ] )/( 1.0 - delta[ n ] );
					}
				} );
		}
		catch ( std::exception const &error )
		{
			refuse( std::string( "it does not evaluate there: " ) + error.what() );
		}
		return out;
	}

	MeshSizeTable meshSizes( Configuration const &config )
	{
		MeshGeneratorConfig const &g = config.getMesh().generate;
		MeshSizingRule rule;
		rule.degree = config.getDiscretisation().polynomialDegree;
		rule.tolerance = meshSizingTolerance( config.getAccuracy().target, rule.degree );
		rule.outerSize = g.size;
		rule.radius = g.radius;
		return meshSizes( startingSource( config ), rule );
	}

	std::vector<std::string> meshSizeNotes( Configuration const &config, MeshSizeTable const &table )
	{
		char text[ 256 ];
		std::snprintf( text, sizeof text, "sized for [accuracy] Target = %g at degree %d: about %.0f triangles, h from %.3g to %.3g m",
		               config.getAccuracy().target, config.getDiscretisation().polynomialDegree, table.elements,
		               *std::min_element( table.size.begin(), table.size.end() ),
		               *std::max_element( table.size.begin(), table.size.end() ) );
		std::vector<std::string> out{ text };
		if ( table.floorReached )
			out.push_back( "WARNING: somewhere the target wants elements below the least size, a twentieth of the labels' "
			               "separation, and is not reached there: raise [discretisation] PolynomialDegree or loosen Target" );
		return out;
	}
}
