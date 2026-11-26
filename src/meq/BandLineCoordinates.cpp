#include "BandLineCoordinates.hpp"

#include <cmath>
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

	void BandLineCoordinates::at( double radius, double z, double, double &s, double &dSdR, double &dSdZ ) const
	{
		BandCoordinates const found = bandCoordinatesAt( bandRef, { radius }, { z }, target );
		double const psi = found.psi.front();
		double const sigma = found.sigma.front();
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

	std::vector<double> BandLineCoordinates::tangent( std::vector<double> const &radius, std::vector<double> const &z,
	                                                  BandDataDirection const &direction ) const
	{
		/*
		 * sigma_0 AS THE MAP DEFINES IT: each psi node's root of its line's
		 * Z, interpolated in the band's normalised psi, w = ( psi - psi_a )/
		 * ( psi_b - psi_a ), on nodes that ride the levels. So a node's root
		 * moves by d sigma_0i = -dZ( sigma_0i )/Z_sigma along its row, dZ the
		 * band's node motion (inverseBandTangent()), and at a fixed psi the
		 * interpolant moves by those and by w's own motion with the levels.
		 */
		std::size_t const np = bandRef.psiAxis.size();
		std::size_t const ns = bandRef.sigmaAxis.size();
		std::vector<double> dR, dZ;
		inverseBandTangent( problemRef, bandRef, direction, dR, dZ );
		std::vector<double> nodeMotion( np ), row( ns ), slopeRow( ns );
		for ( std::size_t i = 0; i < np; ++i )
		{
			for ( std::size_t j = 0; j < ns; ++j )
			{
				row[ j ] = dZ[ i*ns + j ];
				slopeRow[ j ] = zSigma[ i*ns + j ];
			}
			double const moved = chebyshevInterpolate( bandRef.sigmaAxis, row, midplaneSigma[ i ] );
			double const slope = chebyshevInterpolate( bandRef.sigmaAxis, slopeRow, midplaneSigma[ i ] );
			nodeMotion[ i ] = -moved/slope;
		}
		double const psiA = bandRef.psiAxis.nodes.front();
		double const psiB = bandRef.psiAxis.nodes.back();

		BandCoordinates const points = bandCoordinatesAt( bandRef, radius, z, target );
		BandCoordinates const dPoint = BandCoordinatesTangent( problemRef, bandRef, points ).apply( direction );
		std::vector<double> out( radius.size() );
		for ( std::size_t p = 0; p < radius.size(); ++p )
		{
			double const psi = points.psi[ p ];
			double const sigma = points.sigma[ p ];
			double sigma0 = 0.0, sigma0Slope = 0.0;
			midplane( psi, sigma0, sigma0Slope );
			bool const upper = sigma >= sigma0;
			double const scale = upper ? 1.0 - sigma0 : 1.0 + sigma0;
			double const bySigma = 1.0/scale;
			double const bySigma0 = upper ? ( sigma - 1.0 )/( scale*scale ) : -( 1.0 + sigma )/( scale*scale );
			// At fixed psi: the nodes' roots moved, and w moved with the levels,
			// d w = -( ( 1 - w ) d psi_a + w d psi_b )/( psi_b - psi_a ).
			double const w = ( psi - psiA )/( psiB - psiA );
			double const ownMotion = chebyshevInterpolate( bandRef.psiAxis, nodeMotion, psi )
			                         - sigma0Slope*( ( 1.0 - w )*direction.psiInner + w*direction.psiOuter );
			out[ p ] = bySigma*dPoint.sigma[ p ] + bySigma0*( sigma0Slope*dPoint.psi[ p ] + ownMotion );
		}
		return out;
	}
}
