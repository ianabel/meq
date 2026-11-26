#include "BandLineCoordinates.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		/// The polynomial through a psi-major nodal array at ( psi, sigma ).
		double interpolate( InverseBandSolution const &band, std::vector<double> const &nodal, double psi,
		                    double sigma )
		{
			std::size_t const np = band.psiAxis.size();
			std::size_t const ns = band.sigmaAxis.size();
			std::vector<double> row( ns ), along( np );
			for ( std::size_t i = 0; i < np; ++i )
			{
				for ( std::size_t j = 0; j < ns; ++j )
					row[ j ] = nodal[ i*ns + j ];
				along[ i ] = chebyshevInterpolate( band.sigmaAxis, row, sigma );
			}
			return chebyshevInterpolate( band.psiAxis, along, psi );
		}

		/// A psi-major nodal array differentiated along sigma, or along psi.
		std::vector<double> differentiate( InverseBandSolution const &band, std::vector<double> const &nodal,
		                                   bool alongSigma )
		{
			std::size_t const np = band.psiAxis.size();
			std::size_t const ns = band.sigmaAxis.size();
			std::vector<double> out( nodal.size(), 0.0 );
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					double total = 0.0;
					if ( alongSigma )
						for ( std::size_t l = 0; l < ns; ++l )
							total += band.sigmaAxis.derivative[ j*ns + l ]*nodal[ i*ns + l ];
					else
						for ( std::size_t l = 0; l < np; ++l )
							total += band.psiAxis.derivative[ i*np + l ]*nodal[ l*ns + j ];
					out[ i*ns + j ] = total;
				}
			return out;
		}
	}

	BandLineCoordinates::BandLineCoordinates( InverseBandProblem const &problem, InverseBandSolution const &band,
	                                          double accuracyTarget )
		: problemRef( problem ), bandRef( band ), target( accuracyTarget )
	{
		radiusSigma = differentiate( band, band.radius, true );
		zSigma = differentiate( band, band.z, true );
		radiusPsi = differentiate( band, band.radius, false );
		zPsi = differentiate( band, band.z, false );

		// sigma_0 at each psi node: Z( psi_i, sigma ) = 0 on the line's own
		// polynomial, bracketed between nodes and closed by Newton.
		std::size_t const np = band.psiAxis.size();
		std::size_t const ns = band.sigmaAxis.size();
		midplaneSigma.assign( np, 0.0 );
		std::vector<double> row( ns ), slope( ns );
		for ( std::size_t i = 0; i < np; ++i )
		{
			for ( std::size_t j = 0; j < ns; ++j )
			{
				row[ j ] = band.z[ i*ns + j ];
				slope[ j ] = zSigma[ i*ns + j ];
			}
			std::size_t at = ns;
			for ( std::size_t j = 0; j + 1 < ns; ++j )
				if ( band.sigmaAxis.nodes[ j + 1 ] > band.sigmaAxis.nodes[ j ]
				     && ( ( row[ j ] <= 0.0 && row[ j + 1 ] > 0.0 ) || ( row[ j ] < 0.0 && row[ j + 1 ] >= 0.0 )
				          || ( row[ j ] >= 0.0 && row[ j + 1 ] < 0.0 ) || ( row[ j ] > 0.0 && row[ j + 1 ] <= 0.0 ) ) )
				{
					at = j;
					break;
				}
			if ( at == ns )
				throw std::runtime_error( "meq::BandLineCoordinates: the band's line at psi node "
				                          + std::to_string( i ) + " does not cross z = 0" );
			// Bisection on the line's own polynomial, the signs read at the
			// ends of the bracket as they move, then Newton's step to polish.
			double low = band.sigmaAxis.nodes[ at ], high = band.sigmaAxis.nodes[ at + 1 ];
			double fLow = chebyshevInterpolate( band.sigmaAxis, row, low );
			for ( int iteration = 0; iteration < 80 && high - low > 0.0; ++iteration )
			{
				double const middle = 0.5*( low + high );
				double const f = chebyshevInterpolate( band.sigmaAxis, row, middle );
				if ( ( f < 0.0 ) == ( fLow < 0.0 ) && f != 0.0 )
				{
					low = middle;
					fLow = f;
				}
				else
					high = middle;
			}
			double sigma = 0.5*( low + high );
			double const d = chebyshevInterpolate( band.sigmaAxis, slope, sigma );
			if ( d != 0.0 )
				sigma -= chebyshevInterpolate( band.sigmaAxis, row, sigma )/d;
			midplaneSigma[ i ] = sigma;
		}
	}

	void BandLineCoordinates::partials( double psi, double sigma, double out[ 6 ] ) const
	{
		bandRef.at( psi, sigma, out[ 0 ], out[ 1 ] );
		out[ 2 ] = interpolate( bandRef, radiusPsi, psi, sigma );
		out[ 3 ] = interpolate( bandRef, radiusSigma, psi, sigma );
		out[ 4 ] = interpolate( bandRef, zPsi, psi, sigma );
		out[ 5 ] = interpolate( bandRef, zSigma, psi, sigma );
	}

	void BandLineCoordinates::midplane( double psi, double &sigma0, double &slope ) const
	{
		sigma0 = chebyshevInterpolate( bandRef.psiAxis, midplaneSigma, psi );
		std::size_t const np = bandRef.psiAxis.size();
		std::vector<double> derivative( np, 0.0 );
		for ( std::size_t i = 0; i < np; ++i )
			for ( std::size_t l = 0; l < np; ++l )
				derivative[ i ] += bandRef.psiAxis.derivative[ i*np + l ]*midplaneSigma[ l ];
		slope = chebyshevInterpolate( bandRef.psiAxis, derivative, psi );
	}

	std::size_t BandLineCoordinates::PointHash::operator()( PointKey const &k ) const noexcept
	{
		std::uint64_t a = 0, b = 0;
		std::memcpy( &a, &k.radius, sizeof a );
		std::memcpy( &b, &k.z, sizeof b );
		return static_cast<std::size_t>( a*0x9E3779B97F4A7C15ULL ^ ( b + 0x632BE59BD9B4E019ULL + ( a << 6 ) + ( a >> 2 ) ) );
	}

	void BandLineCoordinates::coordinates( double radius, double z, double &psi, double &sigma ) const
	{
		try
		{
			BandCoordinates const found = bandCoordinatesAt( bandRef, { radius }, { z }, target );
			psi = found.psi.front();
			sigma = found.sigma.front();
			return;
		}
		catch ( std::domain_error const & )
		{
		}
		// Beyond the band: Newton on the extrapolated map from the nearest
		// edge node, to bandCoordinatesAt()'s step in each coordinate.
		std::size_t const np = bandRef.psiAxis.size();
		std::size_t const ns = bandRef.sigmaAxis.size();
		double const psiA = bandRef.psiAxis.nodes.front(), psiB = bandRef.psiAxis.nodes.back();
		double const width = std::abs( psiB - psiA );
		double best = std::numeric_limits<double>::infinity();
		for ( std::size_t i : { std::size_t( 0 ), np - 1 } )
			for ( std::size_t j = 0; j < ns; ++j )
			{
				double const d = std::hypot( bandRef.radius[ i*ns + j ] - radius, bandRef.z[ i*ns + j ] - z );
				if ( d < best )
				{
					best = d;
					psi = bandRef.psiAxis.nodes[ i ];
					sigma = bandRef.sigmaAxis.nodes[ j ];
				}
			}
		double const step = bandStepToleranceFor( target > 0.0 ? target : bandAccuracyTarget );
		for ( int iteration = 0; iteration < 50; ++iteration )
		{
			double x[ 6 ];
			partials( psi, sigma, x );
			double const fr = x[ 0 ] - radius, fz = x[ 1 ] - z;
			double const det = x[ 2 ]*x[ 5 ] - x[ 3 ]*x[ 4 ];
			if ( !( det != 0.0 ) || !std::isfinite( det ) )
				break;
			double const dPsi = -( x[ 5 ]*fr - x[ 3 ]*fz )/det;
			double const dSigma = -( -x[ 4 ]*fr + x[ 2 ]*fz )/det;
			psi += dPsi;
			sigma += dSigma;
			if ( std::abs( dPsi ) <= step*width && std::abs( dSigma ) <= step )
			{
				if ( sigma < -1.0 - step || sigma > 1.0 + step )
					break;
				return;
			}
		}
		throw std::domain_error( "meq::BandLineCoordinates: the point ( " + std::to_string( radius ) + ", "
		                         + std::to_string( z ) + " ) is not on the band nor on its map extrapolated in psi" );
	}

	void BandLineCoordinates::prime( std::vector<double> const &radius, std::vector<double> const &z )
	{
		if ( radius.size() != z.size() )
			throw std::invalid_argument( "meq::BandLineCoordinates::prime: as many z as R" );
		primed.clear();
		primed.reserve( radius.size() );
		for ( std::size_t p = 0; p < radius.size(); ++p )
		{
			PointKey const key{ radius[ p ], z[ p ] };
			if ( primed.count( key ) )
				continue;
			double psi = 0.0, sigma = 0.0;
			coordinates( radius[ p ], z[ p ], psi, sigma );
			std::array<double, 3> value{};
			halfArcAt( psi, sigma, value[ 0 ], value[ 1 ], value[ 2 ] );
			primed.emplace( key, value );
		}
	}

	void BandLineCoordinates::at( double radius, double z, double, double &s, double &dSdR, double &dSdZ ) const
	{
		auto const found = primed.find( PointKey{ radius, z } );
		if ( found != primed.end() )
		{
			s = found->second[ 0 ];
			dSdR = found->second[ 1 ];
			dSdZ = found->second[ 2 ];
			return;
		}
		double psi = 0.0, sigma = 0.0;
		coordinates( radius, z, psi, sigma );
		halfArcAt( psi, sigma, s, dSdR, dSdZ );
	}

	void BandLineCoordinates::halfArcAt( double psi, double sigma, double &s, double &dSdR, double &dSdZ ) const
	{
		double x[ 6 ];
		partials( psi, sigma, x );
		double const det = x[ 2 ]*x[ 5 ] - x[ 3 ]*x[ 4 ];
		double const dPsiDR = x[ 5 ]/det, dPsiDZ = -x[ 3 ]/det;
		double const dSigmaDR = -x[ 4 ]/det, dSigmaDZ = x[ 2 ]/det;
		double sigma0 = 0.0, sigma0Slope = 0.0;
		midplane( psi, sigma0, sigma0Slope );
		bool const upper = sigma >= sigma0;
		double const scale = upper ? 1.0 - sigma0 : 1.0 + sigma0;
		s = ( sigma - sigma0 )/scale;
		double const bySigma = 1.0/scale;
		double const bySigma0 = upper ? ( sigma - 1.0 )/( scale*scale ) : -( 1.0 + sigma )/( scale*scale );
		dSdR = bySigma*dSigmaDR + bySigma0*sigma0Slope*dPsiDR;
		dSdZ = bySigma*dSigmaDZ + bySigma0*sigma0Slope*dPsiDZ;
	}

	namespace
	{
		BandCoordinates coordinatesOf( BandLineCoordinates const &map, std::vector<double> const &radius,
		                               std::vector<double> const &z )
		{
			BandCoordinates out;
			out.psi.resize( radius.size() );
			out.sigma.resize( radius.size() );
			for ( std::size_t p = 0; p < radius.size(); ++p )
				map.coordinates( radius[ p ], z[ p ], out.psi[ p ], out.sigma[ p ] );
			return out;
		}
	}

	BandLineCoordinates::PointTangent::PointTangent( BandLineCoordinates const &map, std::vector<double> const &radius,
	                                                 std::vector<double> const &z )
		: mapRef( map ), points( coordinatesOf( map, radius, z ) ),
		  coordinates( map.problemRef, map.bandRef, points )
	{
		double const psiA = map.bandRef.psiAxis.nodes.front();
		double const psiB = map.bandRef.psiAxis.nodes.back();
		std::size_t const count = radius.size();
		bySigma.resize( count );
		bySigma0.resize( count );
		sigma0Slope.resize( count );
		levelWeight.resize( count );
		for ( std::size_t p = 0; p < count; ++p )
		{
			double const psi = points.psi[ p ];
			double const sigma = points.sigma[ p ];
			double sigma0 = 0.0, slope = 0.0;
			map.midplane( psi, sigma0, slope );
			bool const upper = sigma >= sigma0;
			double const scale = upper ? 1.0 - sigma0 : 1.0 + sigma0;
			bySigma[ p ] = 1.0/scale;
			bySigma0[ p ] = upper ? ( sigma - 1.0 )/( scale*scale ) : -( 1.0 + sigma )/( scale*scale );
			sigma0Slope[ p ] = slope;
			levelWeight[ p ] = ( psi - psiA )/( psiB - psiA );
		}
	}

	std::vector<double> BandLineCoordinates::PointTangent::apply( BandDataDirection const &direction ) const
	{
		std::vector<double> dR, dZ;
		inverseBandTangent( mapRef.problemRef, mapRef.bandRef, direction, dR, dZ );
		return applyToNodes( dR, dZ, direction.psiInner, direction.psiOuter );
	}

	std::vector<double> BandLineCoordinates::PointTangent::applyToNodes( std::vector<double> const &dR,
	                                                                     std::vector<double> const &dZ,
	                                                                     double dPsiInner, double dPsiOuter ) const
	{
		/*
		 * sigma_0 AS THE MAP DEFINES IT: each psi node's root of its line's
		 * Z, interpolated in the band's normalised psi, w = ( psi - psi_a )/
		 * ( psi_b - psi_a ), on nodes that ride the levels. So a node's root
		 * moves by d sigma_0i = -dZ( sigma_0i )/Z_sigma along its row, dZ the
		 * band's node motion (inverseBandTangent()), and at a fixed psi the
		 * interpolant moves by those and by w's own motion with the levels.
		 */
		InverseBandSolution const &band = mapRef.bandRef;
		std::size_t const np = band.psiAxis.size();
		std::size_t const ns = band.sigmaAxis.size();
		std::vector<double> nodeMotion( np ), row( ns ), slopeRow( ns );
		for ( std::size_t i = 0; i < np; ++i )
		{
			for ( std::size_t j = 0; j < ns; ++j )
			{
				row[ j ] = dZ[ i*ns + j ];
				slopeRow[ j ] = mapRef.zSigma[ i*ns + j ];
			}
			double const moved = chebyshevInterpolate( band.sigmaAxis, row, mapRef.midplaneSigma[ i ] );
			double const slope = chebyshevInterpolate( band.sigmaAxis, slopeRow, mapRef.midplaneSigma[ i ] );
			nodeMotion[ i ] = -moved/slope;
		}
		BandCoordinates const dPoint = coordinates.applyToNodes( dR, dZ, dPsiInner, dPsiOuter );
		std::vector<double> out( points.psi.size() );
		for ( std::size_t p = 0; p < out.size(); ++p )
		{
			double const w = levelWeight[ p ];
			double const ownMotion = chebyshevInterpolate( band.psiAxis, nodeMotion, points.psi[ p ] )
			                         - sigma0Slope[ p ]*( ( 1.0 - w )*dPsiInner + w*dPsiOuter );
			out[ p ] = bySigma[ p ]*dPoint.sigma[ p ] + bySigma0[ p ]*( sigma0Slope[ p ]*dPoint.psi[ p ] + ownMotion );
		}
		return out;
	}

	std::vector<double> BandLineCoordinates::tangent( std::vector<double> const &radius, std::vector<double> const &z,
	                                                  BandDataDirection const &direction ) const
	{
		return PointTangent( *this, radius, z ).apply( direction );
	}
}
