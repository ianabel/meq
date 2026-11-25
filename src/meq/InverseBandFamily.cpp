#include "InverseBandFamily.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		constexpr double pi = 3.14159265358979323846;

		/// The band's nodal arrays and their first derivatives, psi-major.
		struct BandData
		{
			InverseBandSolution const &band;
			std::size_t np, ns;
			std::vector<double> rp, zp, rs, zs;

			explicit BandData( InverseBandSolution const &solution )
				: band( solution ), np( solution.psiAxis.size() ), ns( solution.sigmaAxis.size() ),
				  rp( np*ns ), zp( np*ns ), rs( np*ns ), zs( np*ns )
			{
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < ns; ++j )
					{
						double sumRp = 0.0, sumZp = 0.0, sumRs = 0.0, sumZs = 0.0;
						for ( std::size_t k = 0; k < np; ++k )
						{
							double const d = band.psiAxis.derivative[ i*np + k ];
							sumRp += d*band.radius[ k*ns + j ];
							sumZp += d*band.z[ k*ns + j ];
						}
						for ( std::size_t l = 0; l < ns; ++l )
						{
							double const d = band.sigmaAxis.derivative[ j*ns + l ];
							sumRs += d*band.radius[ i*ns + l ];
							sumZs += d*band.z[ i*ns + l ];
						}
						rp[ i*ns + j ] = sumRp;
						zp[ i*ns + j ] = sumZp;
						rs[ i*ns + j ] = sumRs;
						zs[ i*ns + j ] = sumZs;
					}
			}
		};

		/// One line at psi: its arrays at the band's sigma nodes, any sigma
		/// read from them by each domain's polynomial.
		struct Line
		{
			BandAxis const *sigmaAxis = nullptr;
			std::vector<double> r, z, rp, zp, rs, zs, rss;

			double at( std::vector<double> const &values, double sigma ) const
			{
				return chebyshevInterpolate( *sigmaAxis, values, sigma );
			}

			double field( double sigma ) const
			{
				double const radius = at( r, sigma ), rS = at( rs, sigma ), zS = at( zs, sigma );
				double const d = at( rp, sigma )*zS - rS*at( zp, sigma );
				return std::hypot( rS, zS )/( radius*std::abs( d ) );
			}
		};

		Line lineAt( BandData const &data, double psi )
		{
			Line line;
			line.sigmaAxis = &data.band.sigmaAxis;
			std::size_t const np = data.np, ns = data.ns;
			auto column = [ & ]( std::vector<double> const &all, std::size_t j )
			{
				std::vector<double> c( np );
				for ( std::size_t i = 0; i < np; ++i )
					c[ i ] = all[ i*ns + j ];
				return chebyshevInterpolate( data.band.psiAxis, c, psi );
			};
			for ( std::vector<double> *v : { &line.r, &line.z, &line.rp, &line.zp, &line.rs, &line.zs, &line.rss } )
				v->resize( ns );
			for ( std::size_t j = 0; j < ns; ++j )
			{
				line.r[ j ] = column( data.band.radius, j );
				line.z[ j ] = column( data.band.z, j );
				line.rp[ j ] = column( data.rp, j );
				line.zp[ j ] = column( data.zp, j );
				line.rs[ j ] = column( data.rs, j );
				line.zs[ j ] = column( data.zs, j );
			}
			for ( std::size_t j = 0; j < ns; ++j )
			{
				double sum = 0.0;
				for ( std::size_t l = 0; l < ns; ++l )
					sum += data.band.sigmaAxis.derivative[ j*ns + l ]*line.rs[ l ];
				line.rss[ j ] = sum;
			}
			return line;
		}

		/// sigma_0: Z( sigma_0 ) = 0 by Newton from the node nearest z = 0.
		double midplaneOf( Line const &line, double psiN )
		{
			std::size_t const ns = line.z.size();
			bool crosses = false;
			std::size_t nearest = 0;
			for ( std::size_t j = 0; j < ns; ++j )
			{
				if ( std::abs( line.z[ j ] ) < std::abs( line.z[ nearest ] ) )
					nearest = j;
				if ( j > 0 && line.z[ j - 1 ]*line.z[ j ] <= 0.0 )
					crosses = true;
			}
			if ( !crosses )
			{
				std::ostringstream message;
				message << "meq::inverseBandFamily: the line psi_N = " << psiN << " does not cross z = 0";
				throw std::runtime_error( message.str() );
			}
			double sigma = line.sigmaAxis->nodes[ nearest ];
			for ( int iteration = 0; iteration < 50; ++iteration )
			{
				double const step = line.at( line.z, sigma )/line.at( line.zs, sigma );
				sigma = std::clamp( sigma - step, -1.0, 1.0 );
				if ( std::abs( step ) <= 4.0*std::numeric_limits<double>::epsilon() )
					break;
			}
			return sigma;
		}

		/// Everything a line's columns need, and R_mid's psi-derivative.
		struct Reading
		{
			Line line;
			double sigmaMidplane = 0.0;
			double sigmaMidplanePrime = 0.0;   ///< d sigma_0/d psi
			double rMidplane = 0.0, rMidplanePrime = 0.0;
			double vPrime = 0.0, length = 0.0, rawVolume = 0.0;
		};

		Reading read( BandData const &data, double psi, double psiN, double sign, BandEnds const &ends )
		{
			Reading out;
			out.line = lineAt( data, psi );
			Line const &line = out.line;
			out.sigmaMidplane = midplaneOf( line, psiN );
			double const s0 = out.sigmaMidplane;
			double const zS0 = line.at( line.zs, s0 );
			out.sigmaMidplanePrime = -line.at( line.zp, s0 )/zS0;
			out.rMidplane = line.at( line.r, s0 );
			out.rMidplanePrime = line.at( line.rp, s0 ) + line.at( line.rs, s0 )*out.sigmaMidplanePrime;

			std::vector<double> const weights = bandAxisWeights( *line.sigmaAxis );
			double inverseField = 0.0, length = 0.0, volume = 0.0;
			for ( std::size_t j = 0; j < weights.size(); ++j )
			{
				double const d = line.rp[ j ]*line.zs[ j ] - line.rs[ j ]*line.zp[ j ];
				inverseField += weights[ j ]*line.r[ j ]*std::abs( d );
				length += weights[ j ]*std::hypot( line.rs[ j ], line.zs[ j ] );
				volume += weights[ j ]*line.r[ j ]*line.r[ j ]*line.zs[ j ];
			}
			out.vPrime = sign*2.0*pi*inverseField;
			out.length = length;
			out.rawVolume = pi*( volume + endCap( ends.lowerRadius, ends.lowerZ, ends.smooth, line.r.front() )
			                     - endCap( ends.upperRadius, ends.upperZ, ends.smooth, line.r.back() ) );
			return out;
		}

		/*
		 * THE BAND'S psi_N RANGE IS [ alpha, 1 - alpha ] AS GIVEN, the values
		 * the band was built from (meq::Run::Impl::bandProblem()), and so the
		 * family's first and last default labels to the bit. Recovered from
		 * the band's psi nodes, psi_N -> psi -> psi_N, it lost the last bit:
		 * 0.1 came back 0.10000000000000002. The nodes are read only to refuse
		 * an alpha that is not the band's.
		 */
		void bandRange( InverseBandSolution const &band, double psiInner, double psiBoundary, double alpha,
		                double &low, double &high )
		{
			if ( !( alpha > 0.0 && alpha < 0.5 ) )
				throw std::invalid_argument( "meq::inverseBandFamily: the band edge alpha must lie in ( 0, 1/2 )" );
			low = alpha;
			high = 1.0 - alpha;
			double const a = ( band.psiAxis.nodes.front() - psiInner )/( psiBoundary - psiInner );
			double const b = ( band.psiAxis.nodes.back() - psiInner )/( psiBoundary - psiInner );
			double const tolerance = 1.0e-9*( high - low );
			if ( !( std::abs( std::min( a, b ) - low ) <= tolerance && std::abs( std::max( a, b ) - high ) <= tolerance ) )
				throw std::invalid_argument( "meq::inverseBandFamily: the band's edges are psi_N = "
				                             + std::to_string( std::min( a, b ) ) + " and "
				                             + std::to_string( std::max( a, b ) ) + ", not alpha = "
				                             + std::to_string( alpha ) + " and 1 - alpha" );
		}
	}

	double polygonCap( std::vector<double> const &r, std::vector<double> const &z, double radius )
	{
		double sum = 0.0;
		for ( std::size_t i = 1; i < r.size() && r[ i - 1 ] < radius; ++i )
		{
			double const b = std::min( r[ i ], radius );
			double const slope = ( z[ i ] - z[ i - 1 ] )/( r[ i ] - r[ i - 1 ] );
			sum += slope*( b*b*b - r[ i - 1 ]*r[ i - 1 ]*r[ i - 1 ] )/3.0;
		}
		return sum;
	}

	double endCap( std::vector<double> const &r, std::vector<double> const &z, bool smooth, double radius )
	{
		if ( !smooth || r.size() < 3 )
			return polygonCap( r, z, radius );
		BandEnd const end = splineEnd( r, z );
		double const node = std::sqrt( 0.6 );
		double const weights[ 3 ] = { 5.0/9.0, 8.0/9.0, 5.0/9.0 };
		double sum = 0.0;
		for ( std::size_t i = 1; i < r.size() && r[ i - 1 ] < radius; ++i )
		{
			double const a = r[ i - 1 ], b = std::min( r[ i ], radius );
			double const middle = 0.5*( a + b ), half = 0.5*( b - a );
			int k = 0;
			for ( double const x : { -node, 0.0, node } )
			{
				double const at = middle + half*x;
				double height = 0.0, slope = 0.0;
				end( at, height, slope );
				sum += weights[ k++ ]*half*at*at*slope;
			}
		}
		return sum;
	}

	double bandLineVolume( BandAxis const &sigmaAxis, std::vector<double> const &radius,
	                       std::vector<double> const &z, BandEnds const &ends )
	{
		std::size_t const ns = sigmaAxis.size();
		if ( radius.size() != ns || z.size() != ns )
			throw std::invalid_argument( "meq::bandLineVolume: one value per sigma node" );
		std::vector<double> const weights = bandAxisWeights( sigmaAxis );
		double volume = 0.0;
		for ( std::size_t j = 0; j < ns; ++j )
		{
			double zS = 0.0;
			for ( std::size_t l = 0; l < ns; ++l )
				zS += sigmaAxis.derivative[ j*ns + l ]*z[ l ];
			volume += weights[ j ]*radius[ j ]*radius[ j ]*zS;
		}
		return pi*( volume + endCap( ends.lowerRadius, ends.lowerZ, ends.smooth, radius.front() )
		            - endCap( ends.upperRadius, ends.upperZ, ends.smooth, radius.back() ) );
	}

	MirrorGeometry inverseBandFamily( InverseBandSolution const &band, double psiInner, double psiBoundary,
	                                  double bandEdge, double axialEdge, double innerVolumeOffset,
	                                  BandEnds const &ends, BandFamilyOptions const &options )
	{
		if ( psiBoundary == psiInner )
			throw std::invalid_argument( "meq::inverseBandFamily: the two labels carry one flux" );
		if ( !( options.statusTolerance >= 0.0 && options.statusTolerance < 1.0 ) )
			throw std::invalid_argument( "meq::inverseBandFamily: the status threshold delta must be in [ 0, 1 )" );
		if ( options.nodes != 0 && ( options.nodes < 3 || options.nodes % 2 == 0 ) )
			throw std::invalid_argument( "meq::inverseBandFamily: the s nodes must be odd and at least 3" );
		if ( options.labels.empty() && options.lines == 1 )
			throw std::invalid_argument( "meq::inverseBandFamily: at least two lines" );

		double low = 0.0, high = 0.0;
		bandRange( band, psiInner, psiBoundary, bandEdge, low, high );
		double const slack = 1.0e-12*( high - low );
		std::vector<double> labels = options.labels;
		if ( labels.empty() )
		{
			std::size_t const count = options.lines > 0 ? options.lines : band.psiAxis.size();
			for ( std::size_t k = 0; k < count; ++k )
				labels.push_back( k + 1 == count ? high
				                                 : low + ( high - low )*static_cast<double>( k )
				                                       /static_cast<double>( count - 1 ) );
		}
		for ( std::size_t k = 0; k < labels.size(); ++k )
		{
			if ( !( labels[ k ] >= low - slack && labels[ k ] <= high + slack ) )
				throw std::invalid_argument( "meq::inverseBandFamily: psi_N = " + std::to_string( labels[ k ] )
				                             + " is outside the band" );
			if ( k > 0 && !( labels[ k ] > labels[ k - 1 ] ) )
				throw std::invalid_argument( "meq::inverseBandFamily: the labels must ascend strictly" );
		}

		std::size_t const domainNodes = band.sigmaAxis.size()/( band.sigmaAxis.interfaces.size() + 1 );
		std::size_t nodes = options.nodes;
		if ( nodes == 0 )
		{
			nodes = band.sigmaAxis.interfaces.size() == 1 ? 2*domainNodes - 1 : domainNodes;
			if ( nodes % 2 == 0 )
				++nodes;
		}

		MirrorGeometry family;
		family.psiInner = psiInner;
		family.psiBoundary = psiBoundary;
		family.axialEdge = axialEdge;
		family.bandEdge = bandEdge;
		family.statusThreshold = options.statusTolerance;
		family.innerVolumeOffset = innerVolumeOffset;
		family.s = mirrorNodes( nodes );
		family.bandPsiNodes = band.psiAxis.size();
		family.bandSigmaNodes = domainNodes;
		family.bandSigmaDomains = band.sigmaAxis.interfaces.size() + 1;

		BandData const data( band );
		double const sign = psiBoundary > psiInner ? 1.0 : -1.0;
		std::size_t const midplaneNode = ( nodes - 1 )/2;
		for ( double const psiN : labels )
		{
			double const psi = psiInner + psiN*( psiBoundary - psiInner );
			Reading const reading = read( data, psi, psiN, sign, ends );
			Line const &line = reading.line;
			double const s0 = reading.sigmaMidplane;

			MirrorFieldLine out;
			out.psi = psi;
			out.normalisedFlux = psiN;
			out.rMidplane = reading.rMidplane;
			out.vPrime = reading.vPrime;
			out.volume = reading.rawVolume - innerVolumeOffset;
			out.length = reading.length;
			out.lengthLower = reading.length*( s0 + 1.0 )/2.0;
			out.lengthUpper = reading.length*( 1.0 - s0 )/2.0;
			out.modes = domainNodes;

			// A dense sampling of each domain: R's extremes and B's shape.
			std::vector<double> samples;
			{
				std::vector<double> bounds{ -1.0 };
				for ( std::size_t left : band.sigmaAxis.interfaces )
					bounds.push_back( band.sigmaAxis.nodes[ left ] );
				bounds.push_back( 1.0 );
				std::size_t const per = 8*domainNodes;
				for ( std::size_t d = 0; d + 1 < bounds.size(); ++d )
					for ( std::size_t k = 0; k <= per; ++k )
						samples.push_back( bounds[ d ] + ( bounds[ d + 1 ] - bounds[ d ] )*static_cast<double>( k )
						                                   /static_cast<double>( per ) );
			}
			auto extreme = [ & ]( bool largest )
			{
				double bestSigma = samples.front(), best = line.at( line.r, bestSigma );
				for ( double sigma : samples )
				{
					double const r = line.at( line.r, sigma );
					if ( largest ? r > best : r < best )
					{
						best = r;
						bestSigma = sigma;
					}
				}
				double sigma = bestSigma;
				for ( int iteration = 0; iteration < 30; ++iteration )
				{
					double const rss = line.at( line.rss, sigma );
					if ( !( rss != 0.0 ) )
						break;
					double const next = sigma - line.at( line.rs, sigma )/rss;
					if ( !( next > -1.0 && next < 1.0 ) )
						break;
					double const moved = std::abs( next - sigma );
					sigma = next;
					if ( moved <= 4.0*std::numeric_limits<double>::epsilon() )
						break;
				}
				double const r = line.at( line.r, sigma );
				return largest ? std::max( best, r ) : std::min( best, r );
			};
			out.rMax = extreme( true );
			out.rMin = extreme( false );

			// The nodes' sigma.
			std::vector<double> nodeSigma( nodes ), nodeSigmaPrime( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const s = family.s[ j ];
				nodeSigma[ j ] = j <= midplaneNode ? s0 + s*( 1.0 + s0 ) : s0 + s*( 1.0 - s0 );
				nodeSigmaPrime[ j ] = reading.sigmaMidplanePrime*( j <= midplaneNode ? 1.0 + s : 1.0 - s );
			}

			/*
			 * EVERY B THE LINE IS READ FOR, AT ONCE: the midplane, the two
			 * throats, the nodes, the band's own sigma nodes (the status's
			 * floor) and the dense samples (the status). From the solved
			 * field at the line's points where one is given, off the map
			 * otherwise.
			 */
			std::vector<double> sigmas{ s0, -1.0, 1.0 };
			sigmas.insert( sigmas.end(), nodeSigma.begin(), nodeSigma.end() );
			std::size_t const bandAt = sigmas.size();
			sigmas.insert( sigmas.end(), band.sigmaAxis.nodes.begin(), band.sigmaAxis.nodes.end() );
			std::size_t const samplesAt = sigmas.size();
			sigmas.insert( sigmas.end(), samples.begin(), samples.end() );
			std::vector<double> fieldAt( sigmas.size() );
			if ( options.field )
			{
				/*
				 * THE THROATS FROM INSIDE THE BOX. A line's ends lie on the
				 * box's ends, which on a fitted mesh are element faces, and
				 * q_h is two-valued there: the sampler takes whichever
				 * element it locates the point in. Beyond the end, outside
				 * the support, q_h converges at 1.3 to 2.7 against 3.5 to
				 * 4.8 on the support's side (MEASUREMENTS.md M-586), and
				 * the band lies on that side. So a point at sigma = -+1 is
				 * read by quadratic extrapolation from three points inside,
				 * at 1, 2 and 3 times endStep of sigma: in the element on
				 * the support's side, O( endStep^3 ) from the end, and a
				 * distance a single build's coordinates resolve -- a nudge
				 * of 1e-9, under float's resolution of z, located on the
				 * face again.
				 */
				double constexpr endStep = 1.0e-4;
				std::vector<double> radius, z, bR, bZ;
				// An end to round-off: a node's s = -+1 maps to sigma within an ulp.
				auto atEnd = [ & ]( std::size_t m ) { return std::abs( sigmas[ m ] ) >= 1.0 - 1.0e-12; };
				for ( std::size_t m = 0; m < sigmas.size(); ++m )
				{
					if ( !atEnd( m ) )
					{
						radius.push_back( line.at( line.r, sigmas[ m ] ) );
						z.push_back( line.at( line.z, sigmas[ m ] ) );
						continue;
					}
					for ( int k = 1; k <= 3; ++k )
					{
						double const at = std::copysign( 1.0 - k*endStep, sigmas[ m ] );
						radius.push_back( line.at( line.r, at ) );
						z.push_back( line.at( line.z, at ) );
					}
				}
				options.field( radius, z, bR, bZ );
				if ( bR.size() != radius.size() || bZ.size() != radius.size() )
					throw std::invalid_argument( "meq::inverseBandFamily: the field gave " + std::to_string( bR.size() )
					                             + " values for " + std::to_string( radius.size() ) + " points" );
				std::size_t at = 0;
				for ( std::size_t m = 0; m < sigmas.size(); ++m )
				{
					auto magnitude = [ & ]( std::size_t i )
					{
						double const b = std::hypot( bR[ i ], bZ[ i ] );
						if ( !std::isfinite( b ) )
							throw std::runtime_error( "meq::inverseBandFamily: the field is not finite at ( "
							                          + std::to_string( radius[ i ] ) + ", " + std::to_string( z[ i ] )
							                          + " ), on the line at psi_N = " + std::to_string( psiN ) );
						return b;
					};
					if ( !atEnd( m ) )
						fieldAt[ m ] = magnitude( at++ );
					else
					{
						fieldAt[ m ] = 3.0*magnitude( at ) - 3.0*magnitude( at + 1 ) + magnitude( at + 2 );
						at += 3;
					}
				}
			}
			else
				for ( std::size_t m = 0; m < sigmas.size(); ++m )
					fieldAt[ m ] = line.field( sigmas[ m ] );

			out.bMidplane = fieldAt[ 0 ];
			out.bThroatLower = fieldAt[ 1 ];
			out.bThroatUpper = fieldAt[ 2 ];
			out.ratioLower = out.bThroatLower/out.bMidplane;
			out.ratioUpper = out.bThroatUpper/out.bMidplane;

			// The nodes.
			out.radius.resize( nodes );
			out.z.resize( nodes );
			out.field.resize( nodes );
			out.dRdV.resize( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = nodeSigma[ j ];
				out.radius[ j ] = line.at( line.r, sigma );
				out.z[ j ] = line.at( line.z, sigma );
				out.field[ j ] = fieldAt[ 3 + j ];
				out.dRdV[ j ] = ( line.at( line.rp, sigma ) + line.at( line.rs, sigma )*nodeSigmaPrime[ j ] )/out.vPrime;
			}

			// THE STATUS, off B along the line; its floor the tail of B's
			// interpolant at the band's nodes, domain by domain.
			double residual = 0.0;
			{
				std::size_t first = 0;
				std::vector<std::size_t> lasts = band.sigmaAxis.interfaces;
				lasts.push_back( band.sigmaAxis.size() - 1 );
				for ( std::size_t last : lasts )
				{
					std::vector<double> const b( fieldAt.begin() + static_cast<std::ptrdiff_t>( bandAt + first ),
					                             fieldAt.begin() + static_cast<std::ptrdiff_t>( bandAt + last + 1 ) );
					std::vector<double> const c = chebyshevCoefficients( b );
					residual = std::max( residual, std::abs( c.back() ) );
					first = last + 1;
				}
			}
			out.fieldFitResidual = residual;
			out.statusTolerance = std::max( options.statusTolerance, residual/out.bMidplane );
			double const below = 1.0 - out.statusTolerance;
			double least = std::min( { out.bThroatLower, out.bThroatUpper, out.bMidplane } );
			double mostLower = std::max( out.bThroatLower, out.bMidplane );
			double mostUpper = std::max( out.bThroatUpper, out.bMidplane );
			for ( std::size_t k = 0; k < samples.size(); ++k )
			{
				double const sigma = samples[ k ];
				double const b = fieldAt[ samplesAt + k ];
				least = std::min( least, b );
				if ( sigma <= s0 )
					mostLower = std::max( mostLower, b );
				else
					mostUpper = std::max( mostUpper, b );
			}
			out.status = 0;
			if ( least < below*out.bMidplane )
				out.status |= MirrorMinimumOffMidplane;
			if ( out.bThroatLower < below*mostLower || out.bThroatUpper < below*mostUpper )
				out.status |= MirrorMaximumOffThroat;
			family.lines.push_back( std::move( out ) );
		}
		return family;
	}

	double bandLabelToPsiN( InverseBandSolution const &band, MirrorGeometry const &family, MirrorLabel label,
	                        double value, BandEnds const &ends )
	{
		double const psiInner = family.psiInner, psiBoundary = family.psiBoundary;
		double low = 0.0, high = 0.0;
		bandRange( band, psiInner, psiBoundary, family.bandEdge, low, high );
		double psiN = 0.0;
		switch ( label )
		{
			case MirrorLabel::PsiN:
				psiN = value;
				break;
			case MirrorLabel::Psi:
				psiN = 1.0 - value;
				break;
			case MirrorLabel::SqrtPsiN:
				psiN = value*value;
				break;
			case MirrorLabel::PoloidalFlux:
				psiN = ( value - psiInner )/( psiBoundary - psiInner );
				break;
			case MirrorLabel::RMidplane:
			case MirrorLabel::Volume:
			{
				// From the family's monotone cubic, then Newton on the band's own.
				psiN = family.at( value, label, []( MirrorFieldLine const &line ) { return line.normalisedFlux; } );
				BandData const data( band );
				double const sign = psiBoundary > psiInner ? 1.0 : -1.0;
				double const span = psiBoundary - psiInner;
				for ( int iteration = 0; iteration < 50; ++iteration )
				{
					Reading const r = read( data, psiInner + psiN*span, psiN, sign, ends );
					double const f = label == MirrorLabel::RMidplane ? r.rMidplane - value
					                                                 : r.rawVolume - family.innerVolumeOffset - value;
					double const df = label == MirrorLabel::RMidplane ? r.rMidplanePrime*span : r.vPrime*span;
					double const step = f/df;
					psiN = std::clamp( psiN - step, low, high );
					if ( std::abs( step ) <= 4.0*std::numeric_limits<double>::epsilon() )
						break;
				}
				break;
			}
		}
		double const slack = 1.0e-12*( high - low );
		if ( !( psiN >= low - slack && psiN <= high + slack ) )
			throw std::domain_error( "meq::bandLabelToPsiN: the label is outside the band" );
		return std::clamp( psiN, low, high );
	}
}
