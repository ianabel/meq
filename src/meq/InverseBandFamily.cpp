#include "InverseBandFamily.hpp"

#include <algorithm>
#include <array>
#include <exception>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		constexpr double pi = 3.14159265358979323846;

		/*
		 * A VALUE ACROSS THE LINES AT psi: the axis's interpolant, except on
		 * an element interface in psi (BandPsiBasis::Elements), where the
		 * two elements' lines share X but each has its own X_psi and
		 * X_psi-psi: there the right element's, whatever side of the node
		 * round-off puts psi. The left element's last line carries the
		 * interface's rows (D continuous, its arc length) and no equation,
		 * and its derivatives there are the poorer: on the circle's closed
		 * form, dV'/dpsi on the interface is 1.5, 1.1e-2 and 1.9e-6 off read
		 * from the left at 5 x 2, 9 x 4 and 17 x 4 nodes x elements, 0.12,
		 * 1.7e-4 and 2.2e-9 from the right, as in the element's middle
		 * (M-694; InverseBandFamilyTests printInterfaceReading).
		 */
		double acrossLines( BandAxis const &axis, std::vector<double> const &values, double psi )
		{
			double const width = axis.nodes.back() - axis.nodes.front();
			for ( std::size_t left : axis.interfaces )
				if ( std::abs( psi - axis.nodes[ left ] ) <= 64.0*std::numeric_limits<double>::epsilon()*std::abs( width ) )
				{
					if ( char const *side = std::getenv( "MEQ_PROBE_ACROSS" ) ) // PROBE: left, right or mean
					{
						if ( side[ 0 ] == 'l' )
							return values[ left ];
						if ( side[ 0 ] == 'm' )
							return 0.5*( values[ left ] + values[ left + 1 ] );
					}
					return values[ left + 1 ];
				}
			return chebyshevInterpolate( axis, values, psi );
		}

		/// The band's nodal arrays and their first derivatives, psi-major.
		struct BandData
		{
			InverseBandSolution const &band;
			std::size_t np, ns;
			/// rpp, zpp: the second psi-derivatives, for the map's dB/dpsi.
			std::vector<double> rp, zp, rs, zs, rpp, zpp;

			explicit BandData( InverseBandSolution const &solution )
				: band( solution ), np( solution.psiAxis.size() ), ns( solution.sigmaAxis.size() ),
				  rp( np*ns ), zp( np*ns ), rs( np*ns ), zs( np*ns ), rpp( np*ns ), zpp( np*ns )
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
				// Each node writes its own entries: threaded, bit for bit at
				// any count; host work, as the band is (InverseBand.hpp).
				#pragma omp parallel for schedule( static )
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < ns; ++j )
					{
						double sumR = 0.0, sumZ = 0.0;
						for ( std::size_t k = 0; k < np; ++k )
						{
							double const d = band.psiAxis.derivative[ i*np + k ];
							sumR += d*rp[ k*ns + j ];
							sumZ += d*zp[ k*ns + j ];
						}
						rpp[ i*ns + j ] = sumR;
						zpp[ i*ns + j ] = sumZ;
					}
			}
		};

		/// One line at psi: its arrays at the band's sigma nodes, any sigma
		/// read from them by each domain's polynomial.
		struct Line
		{
			BandAxis const *sigmaAxis = nullptr;
			/// X, X_psi, X_sigma, X_sigma-sigma, X_psi-psi and X_psi-sigma.
			std::vector<double> r, z, rp, zp, rs, zs, rss, zss, rpp, zpp, rps, zps;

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
				return acrossLines( data.band.psiAxis, c, psi );
			};
			for ( std::vector<double> *v : { &line.r, &line.z, &line.rp, &line.zp, &line.rs, &line.zs, &line.rss,
			                                 &line.zss, &line.rpp, &line.zpp, &line.rps, &line.zps } )
				v->resize( ns );
			for ( std::size_t j = 0; j < ns; ++j )
			{
				line.r[ j ] = column( data.band.radius, j );
				line.z[ j ] = column( data.band.z, j );
				line.rp[ j ] = column( data.rp, j );
				line.zp[ j ] = column( data.zp, j );
				line.rs[ j ] = column( data.rs, j );
				line.zs[ j ] = column( data.zs, j );
				line.rpp[ j ] = column( data.rpp, j );
				line.zpp[ j ] = column( data.zpp, j );
			}
			for ( std::size_t j = 0; j < ns; ++j )
			{
				double sumR = 0.0, sumZ = 0.0, sumRp = 0.0, sumZp = 0.0;
				for ( std::size_t l = 0; l < ns; ++l )
				{
					double const d = data.band.sigmaAxis.derivative[ j*ns + l ];
					sumR += d*line.rs[ l ];
					sumZ += d*line.zs[ l ];
					sumRp += d*line.rp[ l ];
					sumZp += d*line.zp[ l ];
				}
				line.rss[ j ] = sumR;
				line.zss[ j ] = sumZ;
				line.rps[ j ] = sumRp;
				line.zps[ j ] = sumZp;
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

		/*
		 * V'' = dV'/dpsi ON THE BAND'S OWN PSI LINES, FROM THE EQUATION. V' = 2 pi int
		 * | P |/R . R dsigma with P = R D, so V'' = sign 2 pi int sgn( D ) P_psi dsigma,
		 * and the equation has P_psi in it: with q = | X_sigma |^2, m = X_sigma . X_psi,
		 * T = 1 - Delta and B = sqrt( q )/| P |,
		 *
		 *   ( T q/P )_psi = ( T m/P )_sigma - F D/R,
		 *
		 * whose left side is ( T_psi + T_R R_psi + T_Z Z_psi + T_B B q_psi/( 2 q ) ) q/P
		 * + T q_psi/P - ( T + T_B B ) q P_psi/P^2, q_psi = 2 X_sigma . X_psi-sigma. Every
		 * term but P_psi's has one psi-derivative of X at most. The polynomial's own
		 * X_psi-psi is no substitute on the label lines: the equation is imposed at
		 * the interior nodes, a label's rows hold its flux and arc length alone, and
		 * its second derivative there is what the interior's polynomial leaves
		 * (MEASUREMENTS.md M-826). A line between the nodes interpolates V'' in psi.
		 */
		struct LineCurvature
		{
			/// V'' at each psi node.
			std::vector<double> value;
			/// ITS DERIVATIVE, node-major over the band's nodes, line i's V'' in
			/// line i's own X, X_psi and dF (at fixed psi, R and Z), and in the edge
			/// levels: filled where asked, and of a source, not a law.
			std::vector<double> byR, byZ, byRp, byZp, byF, byInner, byOuter;

			LineCurvature( BandData const &data, InverseBandProblem const &problem, double sign, bool derivative )
			{
				InverseBandSolution const &band = data.band;
				std::size_t const np = data.np, ns = data.ns, n = np*ns;
				std::vector<double> const &radius = band.radius, &height = band.z;
				BandAxis const &axis = band.sigmaAxis;
				std::vector<double> psi( n ), sigma( n ), field( n );
				for ( std::size_t node = 0; node < n; ++node )
				{
					psi[ node ] = band.psiAxis.nodes[ node/ns ];
					sigma[ node ] = axis.nodes[ node%ns ];
					double const d = data.rp[ node ]*data.zs[ node ] - data.rs[ node ]*data.zp[ node ];
					field[ node ] = std::hypot( data.rs[ node ], data.zs[ node ] )/( radius[ node ]*std::abs( d ) );
				}
				BandLawValues law;
				std::vector<double> forcing, forcingByR, forcingByZ, forcingByPsi;
				if ( problem.law )
				{
					if ( derivative )
						throw std::invalid_argument( "meq::InverseBandFamilyTangent: the problem's 1 - Delta and F are a "
						                             "law's, and the lines have no tangent beside one" );
					problem.law( psi, sigma, radius, height, field, law );
					forcing = law.source;
				}
				else if ( problem.source )
					problem.source( psi, sigma, radius, height, forcing, forcingByR, forcingByZ );
				else
					throw std::invalid_argument( "meq::inverseBandFamily: the band's problem has neither a source nor a law, "
					                             "and dV'/dpsi is read from its equation" );
				if ( derivative )
				{
					if ( !problem.sourcePsiSlope )
						throw std::invalid_argument( "meq::InverseBandFamilyTangent: the edge levels move every line's psi, and "
						                             "the problem has no sourcePsiSlope to say how F moves with it" );
					problem.sourcePsiSlope( psi, sigma, radius, height, forcingByPsi );
					for ( std::vector<double> *one : { &byR, &byZ, &byRp, &byZp, &byF } )
						one->assign( n, 0.0 );
					byInner.assign( np, 0.0 );
					byOuter.assign( np, 0.0 );
				}
				value.assign( np, 0.0 );
				std::vector<double> const weights = bandAxisWeights( axis );
				double const first = band.psiAxis.nodes.front(), width = band.psiAxis.nodes.back() - first;
				// Each psi line its own entries: threaded, bit for bit at any
				// count; host work, as the band is.
				#pragma omp parallel for schedule( static )
				for ( std::size_t i = 0; i < np; ++i )
				{
					std::size_t const at = i*ns;
					std::vector<double> rps( ns, 0.0 ), zps( ns, 0.0 ), area( ns ), q( ns ), m( ns ), b( ns ), tension( ns, 1.0 );
					for ( std::size_t j = 0; j < ns; ++j )
					{
						std::size_t const node = at + j;
						for ( std::size_t l = 0; l < ns; ++l )
						{
							rps[ j ] += axis.derivative[ j*ns + l ]*data.rp[ at + l ];
							zps[ j ] += axis.derivative[ j*ns + l ]*data.zp[ at + l ];
						}
						area[ j ] = radius[ node ]*( data.rp[ node ]*data.zs[ node ] - data.rs[ node ]*data.zp[ node ] );
						q[ j ] = data.rs[ node ]*data.rs[ node ] + data.zs[ node ]*data.zs[ node ];
						m[ j ] = data.rs[ node ]*data.rp[ node ] + data.zs[ node ]*data.zp[ node ];
						if ( problem.law )
							tension[ j ] = law.tension[ node ];
						b[ j ] = tension[ j ]*m[ j ]/area[ j ];
					}
					// The cotangents of m/P, q_psi, P (area), q and D at each node, for
					// the derivative.
					std::vector<double> bBar( ns, 0.0 ), qpBar( ns ), fluxBar( ns ), qBar( ns ), dBar( ns );
					double sum = 0.0;
					for ( std::size_t j = 0; j < ns; ++j )
					{
						std::size_t const node = at + j;
						double along = 0.0;
						for ( std::size_t l = 0; l < ns; ++l )
							along += axis.derivative[ j*ns + l ]*b[ l ];
						double const r = band.radius[ node ], d = area[ j ]/r;
						double const qp = 2.0*( data.rs[ node ]*rps[ j ] + data.zs[ node ]*zps[ j ] );
						double const wanted = along - forcing[ node ]*d/r;
						double known = tension[ j ]*qp/area[ j ], stiffness = tension[ j ];
						if ( problem.law )
						{
							double const lean = law.tensionByField[ node ]*field[ node ];
							known += ( law.tensionByPsi[ node ] + law.tensionByRadius[ node ]*data.rp[ node ]
							           + law.tensionByZ[ node ]*data.zp[ node ] + lean*qp/( 2.0*q[ j ] ) )*q[ j ]/area[ j ];
							stiffness += lean;
						}
						double const slope = ( known - wanted )*area[ j ]*area[ j ]/( q[ j ]*stiffness );
						double const c = sign*2.0*pi*weights[ j ]*( d < 0.0 ? -1.0 : 1.0 );
						sum += c*slope;
						if ( !derivative )
							continue;
						// Isotropic: slope = q_psi P/q - wanted P^2/q.
						double const wantedBar = -c*area[ j ]*area[ j ]/q[ j ];
						for ( std::size_t l = 0; l < ns; ++l )
							bBar[ l ] += wantedBar*axis.derivative[ j*ns + l ];
						qpBar[ j ] = c*area[ j ]/q[ j ];
						fluxBar[ j ] = c*( qp - 2.0*wanted*area[ j ] )/q[ j ];
						qBar[ j ] = -c*slope/q[ j ];
						dBar[ j ] = -wantedBar*forcing[ node ]/r;
						byF[ node ] = -wantedBar*d/r;
						byR[ node ] = wantedBar*forcing[ node ]*d/( r*r );
					}
					value[ i ] = sum;
					if ( !derivative )
						continue;
					std::vector<double> rsBar( ns ), zsBar( ns );
					double const outer = ( band.psiAxis.nodes[ i ] - first )/width;
					double scale = 0.0, level = 0.0;
					for ( std::size_t j = 0; j < ns; ++j )
					{
						std::size_t const node = at + j;
						double const mBar = bBar[ j ]/area[ j ];
						fluxBar[ j ] -= bBar[ j ]*m[ j ]/( area[ j ]*area[ j ] );
						byR[ node ] += fluxBar[ j ]*area[ j ]/radius[ node ] + byF[ node ]*forcingByR[ node ];
						byZ[ node ] += byF[ node ]*forcingByZ[ node ];
						dBar[ j ] += fluxBar[ j ]*radius[ node ];
						byRp[ node ] += dBar[ j ]*data.zs[ node ] + mBar*data.rs[ node ];
						byZp[ node ] += -dBar[ j ]*data.rs[ node ] + mBar*data.zs[ node ];
						rsBar[ j ] = -dBar[ j ]*data.zp[ node ] + mBar*data.rp[ node ] + 2.0*qBar[ j ]*data.rs[ node ]
						             + 2.0*qpBar[ j ]*rps[ j ];
						zsBar[ j ] = dBar[ j ]*data.rp[ node ] + mBar*data.zp[ node ] + 2.0*qBar[ j ]*data.zs[ node ]
						             + 2.0*qpBar[ j ]*zps[ j ];
						level += byF[ node ]*forcingByPsi[ node ];
					}
					for ( std::size_t l = 0; l < ns; ++l )
						for ( std::size_t j = 0; j < ns; ++j )
						{
							double const w = axis.derivative[ j*ns + l ];
							byR[ at + l ] += w*rsBar[ j ];
							byZ[ at + l ] += w*zsBar[ j ];
							byRp[ at + l ] += 2.0*w*qpBar[ j ]*data.rs[ at + j ];
							byZp[ at + l ] += 2.0*w*qpBar[ j ]*data.zs[ at + j ];
						}
					// The levels: each line's psi rides them, and X_psi scales as
					// 1/( psi_b - psi_a ).
					for ( std::size_t node = at; node < at + ns; ++node )
						scale += ( byRp[ node ]*data.rp[ node ] + byZp[ node ]*data.zp[ node ] )/width;
					byInner[ i ] = level*( 1.0 - outer ) + scale;
					byOuter[ i ] = level*outer - scale;
				}
			}
			/// V'' on the line at @a psi.
			double at( BandAxis const &psiAxis, double psi ) const { return acrossLines( psiAxis, value, psi ); }
		};

		/// Everything a line's columns need, and R_mid's psi-derivative.
		struct Reading
		{
			Line line;
			double sigmaMidplane = 0.0;
			double sigmaMidplanePrime = 0.0;   ///< d sigma_0/d psi
			double rMidplane = 0.0, rMidplanePrime = 0.0;
			double vPrime = 0.0, length = 0.0, rawVolume = 0.0;
			/// dL/dpsi: L's integrand differentiated in psi under the same rule,
			/// so the psi-derivative of the value served, the band's polynomial
			/// in psi read exactly.
			double lengthPrime = 0.0;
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
			double inverseField = 0.0, length = 0.0, volume = 0.0, lengthPrime = 0.0;
			for ( std::size_t j = 0; j < weights.size(); ++j )
			{
				double const d = line.rp[ j ]*line.zs[ j ] - line.rs[ j ]*line.zp[ j ];
				double const speed = std::hypot( line.rs[ j ], line.zs[ j ] );
				inverseField += weights[ j ]*line.r[ j ]*std::abs( d );
				length += weights[ j ]*speed;
				lengthPrime += weights[ j ]*( line.rs[ j ]*line.rps[ j ] + line.zs[ j ]*line.zps[ j ] )/speed;
				volume += weights[ j ]*line.r[ j ]*line.r[ j ]*line.zs[ j ];
			}
			out.vPrime = sign*2.0*pi*inverseField;
			out.length = length;
			out.lengthPrime = lengthPrime;
			out.rawVolume = pi*( volume + endCap( ends.lowerRadius, ends.lowerZ, ends.smooth, line.r.front() )
			                     - endCap( ends.upperRadius, ends.upperZ, ends.smooth, line.r.back() ) );
			return out;
		}

		/// The nodes' sigma on a line whose midplane is @a s0, and each one's
		/// d sigma/d sigma_0: sigma = sigma_0 + s ( 1 + sigma_0 ) on the lower
		/// half, sigma_0 + s ( 1 - sigma_0 ) on the upper.
		void nodeSigmas( double s0, std::vector<double> const &s, std::vector<double> &sigma,
		                 std::vector<double> &shift )
		{
			std::size_t const nodes = s.size(), mid = ( nodes - 1 )/2;
			sigma.resize( nodes );
			shift.resize( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				shift[ j ] = j <= mid ? 1.0 + s[ j ] : 1.0 - s[ j ];
				sigma[ j ] = j <= mid ? s0 + s[ j ]*( 1.0 + s0 ) : s0 + s[ j ]*( 1.0 - s0 );
			}
		}

		/*
		 * B ALONG A LINE, FITTED TO THE FIELD'S (the user, 2026-12-23). |B| is
		 * read at fitSamples Gauss-Chebyshev points t of sigma in ( -1, 1 ) and its Chebyshev coefficients to a degree are their cosine sums,
		 * the least-squares fit under that weight. q~ is continuous across an
		 * element's face and its slope is not, so |B| read node by node carries
		 * the mesh's error at the mesh's own wavelength, which makes wells no
		 * deeper than it is; the modes kept are the ones above it
		 * (fitDegreeOf()). No point is on the box's end, an element face where
		 * q_h is two-valued: a throat's B is the fit's own there, the nearest
		 * sample 7.5e-5 of the half length inside.
		 *
		 * In sigma B is smooth across the midplane whatever the halves'
		 * lengths. On a band solved on its upper half (InverseBandSolution::
		 * upDownSymmetric) sigma is s and the fit is EVEN, its odd modes zero:
		 * B is even about z = 0 to the bit.
		 *
		 * WITH A CORNER AT THE MIDPLANE (BandFamilyOptions::midplaneCorner) t is
		 * s, which is zero there, and the points are Gauss-Chebyshev's of each
		 * half, in u = 2 | s | - 1. The even part of B is a series in T_k( u ) and the
		 * odd one sign( s ) times a series in T_k( u ) - T_k( -1 ), so the halves
		 * meet at the midplane and their slopes need not. Coefficient 2 k is the
		 * even part's k-th and 2 k - 1 the odd one's, so a degree holds the same
		 * wavelength as the one series', and fitDegreeOf() reads both alike.
		 */
		std::size_t constexpr fitDegreeCap = bandFieldDegreeCap, fitSamples = 2*fitDegreeCap, fitBlock = 8;

		/// T_k( t ), and where asked T_k' and T_k'', for k to @a degree, by their
		/// recurrences: at -t each is its parity's sign times itself, to the bit.
		void chebyshevRow( double t, std::size_t degree, std::vector<double> &value,
		                   std::vector<double> *slope = nullptr, std::vector<double> *curvature = nullptr )
		{
			std::vector<double> first( degree + 1, 0.0 ), second( degree + 1, 0.0 );
			value.assign( degree + 1, 1.0 );
			if ( degree > 0 )
			{
				value[ 1 ] = t;
				first[ 1 ] = 1.0;
			}
			for ( std::size_t k = 1; k < degree; ++k )
			{
				value[ k + 1 ] = 2.0*t*value[ k ] - value[ k - 1 ];
				first[ k + 1 ] = 2.0*value[ k ] + 2.0*t*first[ k ] - first[ k - 1 ];
				second[ k + 1 ] = 4.0*first[ k ] + 2.0*t*second[ k ] - second[ k - 1 ];
			}
			if ( slope != nullptr )
				slope->swap( first );
			if ( curvature != nullptr )
				curvature->swap( second );
		}

		double sumOver( std::vector<double> const &coefficients, std::vector<double> const &row )
		{
			double sum = 0.0;
			for ( std::size_t k = 0; k < coefficients.size(); ++k )
				sum += coefficients[ k ]*row[ k ];
			return sum;
		}

		/// A fit's value at @a t, by Clenshaw's recurrence: with the odd
		/// coefficients zero, the same number at -t to the bit.
		double fitAt( std::vector<double> const &coefficients, double t )
		{
			double next = 0.0, afterNext = 0.0;
			for ( std::size_t k = coefficients.size() - 1; k > 0; --k )
			{
				double const here = coefficients[ k ] + 2.0*t*next - afterNext;
				afterNext = next;
				next = here;
			}
			return coefficients[ 0 ] + t*next - afterNext;
		}

		/// The samples' t, and what takes samples to coefficients: mode k's
		/// weight on sample i, w_k T_k( t_i ), to the cap.
		struct FitRule
		{
			bool corner;
			std::vector<double> t, analysis;

			explicit FitRule( bool even, bool cornerIn = false )
				: corner( cornerIn ), t( fitSamples ), analysis( ( fitDegreeCap + 1 )*fitSamples )
			{
				if ( corner )
				{
					onHalves( even );
					return;
				}
				double const count = static_cast<double>( fitSamples );
				std::vector<double> row;
				for ( std::size_t i = 0; i < fitSamples; ++i )
				{
					// Mirrored to the bit: sin is odd, where cos of the
					// complement is so to an ulp.
					t[ i ] = std::sin( pi*( static_cast<double>( 2*i + 1 ) - count )/( 2.0*count ) );
					chebyshevRow( t[ i ], fitDegreeCap, row );
					for ( std::size_t k = 0; k <= fitDegreeCap; ++k )
						analysis[ k*fitSamples + i ] = even && k % 2 == 1 ? 0.0 : ( k == 0 ? 1.0 : 2.0 )/count*row[ k ];
				}
			}

			void onHalves( bool even )
			{
				std::size_t const half = fitSamples/2;
				double const count = static_cast<double>( half );
				std::vector<double> row;
				for ( std::size_t i = 0; i < half; ++i )
				{
					double const u = std::sin( pi*( static_cast<double>( 2*i + 1 ) - count )/( 2.0*count ) );
					std::size_t const above = half + i, below = half - 1 - i;
					t[ above ] = 0.5*( 1.0 + u );
					t[ below ] = -t[ above ];
					chebyshevRow( u, fitDegreeCap/2, row );
					for ( std::size_t k = 0; k <= fitDegreeCap/2; ++k )
					{
						// Each parity's part is half the two samples' sum or difference.
						double const weight = ( k == 0 ? 0.5 : 1.0 )/count*row[ k ];
						analysis[ 2*k*fitSamples + above ] = analysis[ 2*k*fitSamples + below ] = weight;
						if ( k == 0 || even )
							continue;
						analysis[ ( 2*k - 1 )*fitSamples + above ] = weight;
						analysis[ ( 2*k - 1 )*fitSamples + below ] = -weight;
					}
				}
			}

			/// Sample @a i's sigma on a line whose midplane is at @a s0.
			double sigma( std::size_t i, double s0 ) const
			{
				return corner ? s0 + t[ i ]*( t[ i ] < 0.0 ? 1.0 + s0 : 1.0 - s0 ) : t[ i ];
			}

			/// @a coefficients' series at @a sigma of that line.
			double at( std::vector<double> const &coefficients, double sigma, double s0 ) const
			{
				if ( !corner )
					return fitAt( coefficients, sigma );
				std::vector<double> row;
				rowOf( ( sigma - s0 )/( sigma < s0 ? 1.0 + s0 : 1.0 - s0 ), coefficients.size() - 1, row );
				return sumOver( coefficients, row );
			}

			/// The corner's basis at @a s, to @a degree.
			static void rowOf( double s, std::size_t degree, std::vector<double> &out )
			{
				std::vector<double> row;
				chebyshevRow( 2.0*std::abs( s ) - 1.0, ( degree + 1 )/2, row );
				out.assign( degree + 1, 1.0 );
				for ( std::size_t k = 1; k <= degree; ++k )
				{
					std::size_t const mode = ( k + 1 )/2;
					double const odd = row[ mode ] - ( mode % 2 == 0 ? 1.0 : -1.0 );
					out[ k ] = k % 2 == 0 ? row[ mode ] : s < 0.0 ? -odd : odd;
				}
			}

			/// The coefficients of @a samples to @a degree.
			std::vector<double> coefficients( std::vector<double> const &samples, std::size_t degree ) const
			{
				std::vector<double> c( degree + 1, 0.0 );
				for ( std::size_t k = 0; k <= degree; ++k )
					for ( std::size_t i = 0; i < fitSamples; ++i )
						c[ k ] += analysis[ k*fitSamples + i ]*samples[ i ];
				return c;
			}
		};

		/*
		 * THE DEGREE, ONE FOR THE FAMILY, FROM THE LINES' OWN COEFFICIENTS: they
		 * decay until the field's noise, and there they stop. In blocks of
		 * fitBlock degrees, each its coefficients' magnitudes summed and rms
		 * over the lines relative to B_midplane's size, the noise is the median
		 * of the upper half's; the fit ends one block past the last that stands
		 * twice above it. A field with none decays to round-off and keeps what
		 * it has. A session freezes the first state's (MirrorDecisions).
		 */
		std::size_t fitDegreeOf( std::vector<std::vector<double>> const &coefficients )
		{
			std::size_t const blocks = fitDegreeCap/fitBlock;
			std::vector<double> size( blocks, 0.0 );
			for ( std::size_t b = 0; b < blocks; ++b )
			{
				for ( std::vector<double> const &c : coefficients )
				{
					double sum = 0.0;
					for ( std::size_t k = b*fitBlock + 1; k <= ( b + 1 )*fitBlock; ++k )
						sum += std::abs( c[ k ] );
					size[ b ] += ( sum/c[ 0 ] )*( sum/c[ 0 ] );
				}
				size[ b ] = std::sqrt( size[ b ]/static_cast<double>( coefficients.size() ) );
			}
			std::vector<double> upper( size.begin() + static_cast<std::ptrdiff_t>( blocks/2 ), size.end() );
			std::sort( upper.begin(), upper.end() );
			double const noise = 0.5*( upper[ upper.size()/2 - 1 ] + upper[ upper.size()/2 ] );
			std::size_t last = 0;
			for ( std::size_t b = 0; b < blocks; ++b )
				if ( size[ b ] > 2.0*noise )
					last = b;
			return std::min( fitDegreeCap, ( last + 2 )*fitBlock );
		}

		/// Whether @a b, B in order along a line, has exactly one minimum
		/// between its ends: a fall then a rise, with at most one rise before
		/// them and one fall after (a throat beyond its coil's peak). NO
		/// THRESHOLD: a second well of any depth is one (MirrorNotOneWell).
		/// Equal neighbours, an interface's two nodes, are one point. Of -R it
		/// is whether the line has one bulge.
		bool hasOneWell( std::vector<double>::const_iterator b, std::vector<double>::const_iterator end )
		{
			int minima = 0;
			bool falling = false;
			for ( auto previous = b++; b != end; previous = b++ )
			{
				if ( *b == *previous )
					continue;
				bool const falls = *b < *previous;
				minima += falling && !falls ? 1 : 0;
				falling = falls;
			}
			return minima == 1;
		}

		/// Gauss-Legendre on [ 0, 1 ], eight points: dR/dV's quadrature along a
		/// line, between consecutive nodes.
		std::size_t constexpr gaussPoints = 8;
		double gaussNode( std::size_t q )
		{
			static double const x[ gaussPoints ] = { -0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
			                                          -0.1834346424956498, 0.1834346424956498, 0.5255324099163290,
			                                          0.7966664774136267, 0.9602898564975363 };
			return 0.5*( x[ q ] + 1.0 );
		}
		double gaussWeight( std::size_t q )
		{
			static double const w[ gaussPoints ] = { 0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
			                                          0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
			                                          0.2223810344533745, 0.1012285362903763 };
			return 0.5*w[ q ];
		}

		/// Points and weights along a line from its first node to its last,
		/// Gauss on each interval between nodes, split at the band's sigma
		/// interfaces; interval[ k ] is the node interval point k lies in.
		struct Quadrature
		{
			std::vector<double> sigma, weight;
			std::vector<std::size_t> interval;
		};

		Quadrature alongTheLine( std::vector<double> const &nodeSigma, BandAxis const &sigmaAxis )
		{
			Quadrature out;
			for ( std::size_t j = 0; j + 1 < nodeSigma.size(); ++j )
			{
				std::vector<double> cuts{ nodeSigma[ j ] };
				for ( std::size_t left : sigmaAxis.interfaces )
				{
					double const at = sigmaAxis.nodes[ left ];
					if ( at > nodeSigma[ j ] && at < nodeSigma[ j + 1 ] )
						cuts.push_back( at );
				}
				cuts.push_back( nodeSigma[ j + 1 ] );
				for ( std::size_t k = 0; k + 1 < cuts.size(); ++k )
					for ( std::size_t q = 0; q < gaussPoints; ++q )
					{
						out.sigma.push_back( cuts[ k ] + ( cuts[ k + 1 ] - cuts[ k ] )*gaussNode( q ) );
						out.weight.push_back( gaussWeight( q )*( cuts[ k + 1 ] - cuts[ k ] ) );
						out.interval.push_back( j );
					}
			}
			return out;
		}

		/// The ends as curves, for their slopes at the throats.
		struct EndCurves
		{
			BandEnd lower, upper;
		};

		/*
		 * dR/dV AT FIXED s FROM q_h (the user, 2026-11-25; MEASUREMENTS.md M-591).
		 * At fixed s a line's point moves, as psi does, by X_psi = a n + c t:
		 * a = 1/| grad psi | = 1/( R | B | ) from q_h, n the line's normal
		 * toward rising psi, t its tangent. Each half's s is its arc length over
		 * its length, so c_s = a kappa | X_s | + L_half', where kappa | X_s | ds
		 * = a ( X_sigma-sigma . n )/| X_sigma | dsigma. c is pinned twice on
		 * each half: on the box's end, z = g( R ), X_psi . ( -g', 1 ) = 0, and on
		 * the midplane Z_psi = 0. That fixes L_half', and c at every node by the
		 * integral from the end (lower half) or the midplane (upper). Read off
		 * the map instead, ( R_psi + R_sigma sigma_0' )/V' differentiates the
		 * band across psi nodes, which at its edge lines amplifies the data's
		 * round-off by about N^2: 3.8e-5 between single and double where q_h
		 * and the nodes agree to 1e-8 (M-591). The tangent t, kappa and V' stay
		 * the band's, read along the line only.
		 */
		void fieldDRdV( Line const &line, double s0, std::vector<double> const &nodeSigma,
		                std::vector<double> const &s, std::vector<double> const &fieldAt, std::size_t quadratureAt,
		                Quadrature const &quadrature, EndCurves const &ends, MirrorFieldLine &out )
		{
			std::size_t const nodes = nodeSigma.size();
			std::size_t const mid = ( nodes - 1 )/2;
			struct Local
			{
				double a = 0.0, tR = 0.0, tZ = 0.0, nR = 0.0, nZ = 0.0, g = 0.0;
			};
			auto local = [ & ]( double sigma, double b )
			{
				Local l;
				double const rS = line.at( line.rs, sigma ), zS = line.at( line.zs, sigma );
				double const speed = std::hypot( rS, zS );
				l.tR = rS/speed;
				l.tZ = zS/speed;
				// The normal toward rising psi: the map's own X_psi says which way.
				double nR = l.tZ, nZ = -l.tR;
				if ( nR*line.at( line.rp, sigma ) + nZ*line.at( line.zp, sigma ) < 0.0 )
				{
					nR = -nR;
					nZ = -nZ;
				}
				l.nR = nR;
				l.nZ = nZ;
				l.a = 1.0/( line.at( line.r, sigma )*b );
				l.g = l.a*( line.at( line.rss, sigma )*nR + line.at( line.zss, sigma )*nZ )/speed;
				return l;
			};
			// The integral of g from the lower throat to each node.
			std::vector<double> step( nodes, 0.0 ), integral( nodes, 0.0 );
			for ( std::size_t k = 0; k < quadrature.sigma.size(); ++k )
				step[ quadrature.interval[ k ] + 1 ] += quadrature.weight[ k ]
				                                        *local( quadrature.sigma[ k ], fieldAt[ quadratureAt + k ] ).g;
			for ( std::size_t j = 1; j < nodes; ++j )
				integral[ j ] = integral[ j - 1 ] + step[ j ];
			auto onEnd = [ & ]( double sigma, double b, BandEnd const &end )
			{
				Local const l = local( sigma, b );
				double height = 0.0, slope = 0.0;
				end( line.at( line.r, sigma ), height, slope );
				// X_psi . ( -g', 1 ) = 0
				return -l.a*( -slope*l.nR + l.nZ )/( -slope*l.tR + l.tZ );
			};
			Local const atMid = local( s0, fieldAt[ 0 ] );
			double const cMid = -atMid.a*atMid.nZ/atMid.tZ;
			double const cLower = onEnd( -1.0, fieldAt[ 1 ], ends.lower );
			double const cUpper = onEnd( 1.0, fieldAt[ 2 ], ends.upper );
			double const lowerPrime = cMid - cLower - integral[ mid ];
			double const upperPrime = cUpper - cMid - ( integral[ nodes - 1 ] - integral[ mid ] );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double c = 0.0;
				if ( j <= mid )
					c = cLower + integral[ j ] + lowerPrime*( s[ j ] + 1.0 );
				else
					c = cMid + ( integral[ j ] - integral[ mid ] ) + upperPrime*s[ j ];
				Local const l = local( nodeSigma[ j ], fieldAt[ 3 + j ] );
				out.dRdV[ j ] = ( l.a*l.nR + c*l.tR )/out.vPrime;
			}
		}

		/*
		 * dB/dpsi AT FIXED s FROM THE FIELD: the fit's own derivative. A
		 * sample's |B| moves by grad| B | . X_psi, its sigma being held, and
		 * grad| B | = ( B_R grad B_R + B_Z grad B_Z )/| B | from the field's
		 * gradient; the coefficients are linear in the samples; and a node at
		 * fixed s moves through the fit by sigma_j'. With a corner the samples
		 * hold s instead, moving by X_sigma sigma_i' too, and so do the nodes.
		 */
		void fieldDerivative( FitRule const &rule, Line const &line, std::vector<double> const &readBR, std::vector<double> const &readBZ,
		                      std::vector<double> const &bRR, std::vector<double> const &bRZ,
		                      std::vector<double> const &bZR, std::vector<double> const &bZZ,
		                      std::vector<double> const &fit, std::vector<double> const &nodeSigma,
		                      std::vector<double> const &nodeSigmaPrime, double s0, double s0Prime, MirrorFieldLine &out )
		{
			std::vector<double> moved( fitSamples );
			for ( std::size_t i = 0; i < fitSamples; ++i )
			{
				double const bR = readBR[ i ], bZ = readBZ[ i ], b = std::hypot( bR, bZ );
				double const gR = ( bR*bRR[ i ] + bZ*bZR[ i ] )/b, gZ = ( bR*bRZ[ i ] + bZ*bZZ[ i ] )/b;
				if ( !( std::isfinite( gR ) && std::isfinite( gZ ) ) )
					throw std::runtime_error( "meq::inverseBandFamily: the field's gradient is not finite on the line "
					                          "at psi_N = " + std::to_string( out.normalisedFlux ) );
				double const sigma = rule.sigma( i, s0 );
				moved[ i ] = gR*line.at( line.rp, sigma ) + gZ*line.at( line.zp, sigma );
				if ( rule.corner )
					moved[ i ] += ( gR*line.at( line.rs, sigma ) + gZ*line.at( line.zs, sigma ) )
					              *( 1.0 - std::abs( rule.t[ i ] ) )*s0Prime;
			}
			std::vector<double> const across = rule.coefficients( moved, fit.size() - 1 );
			out.fieldPrime.resize( nodeSigma.size() );
			std::vector<double> row, slope;
			for ( std::size_t j = 0; j < nodeSigma.size(); ++j )
			{
				if ( rule.corner )
				{
					out.fieldPrime[ j ] = rule.at( across, nodeSigma[ j ], s0 );
					continue;
				}
				chebyshevRow( nodeSigma[ j ], fit.size() - 1, row, &slope );
				out.fieldPrime[ j ] = sumOver( across, row ) + sumOver( fit, slope )*nodeSigmaPrime[ j ];
			}
		}

		/*
		 * dB/dpsi AT FIXED s OFF THE MAP, where no field is given: B = | X_sigma |
		 * /( R | D | ) at sigma_j( psi ), so d ln B/dpsi = d_psi ln B + sigma_j'
		 * d_sigma ln B, each of ln | X_sigma | - ln R - ln | D |.
		 */
		void mapFieldDerivative( Line const &line, std::vector<double> const &nodeSigma,
		                         std::vector<double> const &nodeSigmaPrime, MirrorFieldLine &out )
		{
			std::size_t const nodes = nodeSigma.size();
			out.fieldPrime.resize( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = nodeSigma[ j ];
				double const r = line.at( line.r, sigma ), rp = line.at( line.rp, sigma ),
				             zp = line.at( line.zp, sigma ), rs = line.at( line.rs, sigma ),
				             zs = line.at( line.zs, sigma ), rss = line.at( line.rss, sigma ),
				             zss = line.at( line.zss, sigma ), rpp = line.at( line.rpp, sigma ),
				             zpp = line.at( line.zpp, sigma ), rps = line.at( line.rps, sigma ),
				             zps = line.at( line.zps, sigma );
				double const d = rp*zs - rs*zp;
				double const dPsi = rpp*zs + rp*zps - rps*zp - rs*zpp;
				double const dSigma = rps*zs + rp*zss - rss*zp - rs*zps;
				double const speed2 = rs*rs + zs*zs;
				double const inPsi = ( rs*rps + zs*zps )/speed2 - rp/r - dPsi/d;
				double const inSigma = ( rs*rss + zs*zss )/speed2 - rs/r - dSigma/d;
				double const b = std::sqrt( speed2 )/( r*std::abs( d ) );
				out.fieldPrime[ j ] = b*( inPsi + nodeSigmaPrime[ j ]*inSigma );
			}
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
			if ( !( alpha >= 0.0 && alpha < 0.5 ) )
				throw std::invalid_argument( "meq::inverseBandFamily: the band edge alpha must lie in [ 0, 1/2 )" );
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

	MirrorGeometry inverseBandFamily( InverseBandProblem const &problem, InverseBandSolution const &band,
	                                  double psiInner, double psiBoundary, double bandEdge, double axialEdge,
	                                  double innerVolumeOffset, BandEnds const &ends,
	                                  BandFamilyOptions const &options )
	{
		if ( psiBoundary == psiInner )
			throw std::invalid_argument( "meq::inverseBandFamily: the two labels carry one flux" );
		if ( !( options.statusTolerance >= 0.0 && options.statusTolerance < 1.0 ) )
			throw std::invalid_argument( "meq::inverseBandFamily: the status threshold delta must be in [ 0, 1 )" );
		if ( options.nodes != 0 && ( options.nodes < 3 || options.nodes % 2 == 0 ) )
			throw std::invalid_argument( "meq::inverseBandFamily: the s nodes must be odd and at least 3" );
		if ( options.labels.empty() && options.lines == 1 )
			throw std::invalid_argument( "meq::inverseBandFamily: at least two lines" );
		if ( options.fieldDegree > fitDegreeCap )
			throw std::invalid_argument( "meq::inverseBandFamily: B's fit has degree " + std::to_string( fitDegreeCap )
			                             + " at most, and " + std::to_string( options.fieldDegree ) + " is asked" );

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
		family.bandPsiNodes = band.psiAxis.size()/( band.psiAxis.interfaces.size() + 1 );
		family.bandPsiEdges = inverseBandPsiEdgesOf( band.psiAxis );
		for ( double &at : family.bandPsiEdges )
			at = bandEdge + ( 1.0 - 2.0*bandEdge )*at;
		family.bandSigmaNodes = domainNodes;
		family.bandSigmaDomains = band.sigmaAxis.interfaces.size() + 1;
		family.bandNewtonSteps = band.steps.size();

		BandData const data( band );
		double const sign = psiBoundary > psiInner ? 1.0 : -1.0;
		LineCurvature const curvature( data, problem, sign, false );
		EndCurves const endsOf{ ends.smooth ? splineEnd( ends.lowerRadius, ends.lowerZ )
		                                    : polygonEnd( ends.lowerRadius, ends.lowerZ ),
		                        ends.smooth ? splineEnd( ends.upperRadius, ends.upperZ )
		                                    : polygonEnd( ends.upperRadius, ends.upperZ ) };
		/*
		 * THREE PASSES, THE LINES SHARED OUT OVER THREADS IN THE FIRST AND THE
		 * LAST, AND THE FIELD READ ONCE FOR EVERY LINE BETWEEN THEM: each
		 * line's reading and the points B is fitted to; then B at all of them
		 * in one call, so a sampler locates every line's points in one pass
		 * over the mesh rather than one pass a line (MEASUREMENTS.md M-609);
		 * then each line's slots from its own points. A point's B is its
		 * own -- the first element containing it, whatever else is asked --
		 * so the batch gives each line the bits its own call did. Every line
		 * writes its own entry and nothing else; the first line to fail, in
		 * label order, is the one reported, as when they ran in turn.
		 */
		struct Pending
		{
			Reading reading;
			MirrorFieldLine out;
			std::vector<double> samples, nodeSigma, nodeSigmaPrime, sigmas;
			std::size_t bandAt = 0, samplesAt = 0, quadratureAt = 0;
			Quadrature quadrature;
			/// The fit's points, the field and its gradient there, and the
			/// fit's coefficients.
			std::vector<double> radius, z, bR, bZ, b, gRR, gRZ, gZR, gZZ, fit;
		};
		FitRule const rule( band.upDownSymmetric, options.midplaneCorner );
		std::size_t const count = labels.size();
		std::vector<Pending> pending( count );
		std::vector<std::exception_ptr> failed( count );
		auto const rethrowFirst = [ & ]()
		{
			for ( std::exception_ptr const &failure : failed )
				if ( failure )
					std::rethrow_exception( failure );
		};
#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 1 )
#endif
		for ( std::size_t index = 0; index < count; ++index )
		{
			double const psiN = labels[ index ];
			try
			{
				double const psi = psiInner + psiN*( psiBoundary - psiInner );
				Pending &p = pending[ index ];
				p.reading = read( data, psi, psiN, sign, ends );
				Reading const &reading = p.reading;
				Line const &line = reading.line;
				double const s0 = reading.sigmaMidplane;

				MirrorFieldLine &out = p.out;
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
				std::vector<double> &samples = p.samples;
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
				std::vector<double> &nodeSigma = p.nodeSigma, &nodeSigmaPrime = p.nodeSigmaPrime;
				nodeSigmas( s0, family.s, nodeSigma, nodeSigmaPrime );
				for ( double &prime : nodeSigmaPrime )
					prime *= reading.sigmaMidplanePrime;

				/*
				 * EVERY B THE LINE IS READ FOR, AT ONCE: the midplane, the two
				 * throats, the nodes, the band's own sigma nodes (the status's
				 * floor) and the dense samples (the status). Off the fit to the
				 * solved field where one is given, off the map otherwise.
				 */
				std::vector<double> &sigmas = p.sigmas;
				sigmas = { s0, -1.0, 1.0 };
				sigmas.insert( sigmas.end(), nodeSigma.begin(), nodeSigma.end() );
				// dR/dV's quadrature along the line, Gauss on each interval
				// between consecutive nodes (fieldDRdV below).
				// Split at the band's sigma interfaces, where X_sigma-sigma jumps.
				p.quadratureAt = sigmas.size();
				Quadrature &quadrature = p.quadrature;
				if ( options.field )
				{
					quadrature = alongTheLine( nodeSigma, band.sigmaAxis );
					sigmas.insert( sigmas.end(), quadrature.sigma.begin(), quadrature.sigma.end() );
				}
				p.bandAt = sigmas.size();
				sigmas.insert( sigmas.end(), band.sigmaAxis.nodes.begin(), band.sigmaAxis.nodes.end() );
				p.samplesAt = sigmas.size();
				sigmas.insert( sigmas.end(), samples.begin(), samples.end() );
				if ( options.field )
				{
					for ( std::size_t i = 0; i < fitSamples; ++i )
					{
						double const sigma = rule.sigma( i, s0 );
						p.radius.push_back( line.at( line.r, sigma ) );
						p.z.push_back( line.at( line.z, sigma ) );
					}
				}
			}
			catch ( ... )
			{
				failed[ index ] = std::current_exception();
			}
		}
		rethrowFirst();

		// B AT EVERY LINE'S POINTS, in one call, in label order.
		if ( options.field )
		{
			std::vector<double> radius, z, bR, bZ;
			for ( Pending const &p : pending )
			{
				radius.insert( radius.end(), p.radius.begin(), p.radius.end() );
				z.insert( z.end(), p.z.begin(), p.z.end() );
			}
			options.field( radius, z, bR, bZ );
			if ( bR.size() != radius.size() || bZ.size() != radius.size() )
				throw std::invalid_argument( "meq::inverseBandFamily: the field gave " + std::to_string( bR.size() )
				                             + " values for " + std::to_string( radius.size() ) + " points" );
			std::size_t first = 0;
			for ( Pending &p : pending )
			{
				auto const from = bR.begin() + static_cast<std::ptrdiff_t>( first );
				auto const fromZ = bZ.begin() + static_cast<std::ptrdiff_t>( first );
				std::ptrdiff_t const size = static_cast<std::ptrdiff_t>( p.radius.size() );
				p.bR.assign( from, from + size );
				p.bZ.assign( fromZ, fromZ + size );
				first += p.radius.size();
			}
			// ITS GRADIENT AT THE SAME POINTS, in one call, in label order:
			// what B_j's derivative across lines reads.
			if ( options.gradient )
			{
				std::vector<double> gRR, gRZ, gZR, gZZ;
				options.gradient( radius, z, gRR, gRZ, gZR, gZZ );
				for ( std::vector<double> const *v : { &gRR, &gRZ, &gZR, &gZZ } )
					if ( v->size() != radius.size() )
						throw std::invalid_argument( "meq::inverseBandFamily: the field's gradient gave "
						                             + std::to_string( v->size() ) + " values for "
						                             + std::to_string( radius.size() ) + " points" );
				std::size_t from = 0;
				for ( Pending &p : pending )
				{
					auto const begin = static_cast<std::ptrdiff_t>( from );
					auto const end = begin + static_cast<std::ptrdiff_t>( fitSamples );
					p.gRR.assign( gRR.begin() + begin, gRR.begin() + end );
					p.gRZ.assign( gRZ.begin() + begin, gRZ.begin() + end );
					p.gZR.assign( gZR.begin() + begin, gZR.begin() + end );
					p.gZZ.assign( gZZ.begin() + begin, gZZ.begin() + end );
					from += fitSamples;
				}
			}

			// THE FIT: each line's coefficients to the cap, then one degree
			// for them all, theirs or the one asked.
			std::vector<std::vector<double>> whole( count );
#ifdef _OPENMP
			#pragma omp parallel for schedule( static )
#endif
			for ( std::size_t index = 0; index < count; ++index )
			{
				try
				{
					Pending &p = pending[ index ];
					for ( std::size_t i = 0; i < fitSamples; ++i )
					{
						p.b.push_back( std::hypot( p.bR[ i ], p.bZ[ i ] ) );
						if ( !std::isfinite( p.b[ i ] ) )
							throw std::runtime_error( "meq::inverseBandFamily: the field is not finite at ( "
							                          + std::to_string( p.radius[ i ] ) + ", " + std::to_string( p.z[ i ] )
							                          + " ), on the line at psi_N = "
							                          + std::to_string( p.out.normalisedFlux ) );
					}
					whole[ index ] = rule.coefficients( p.b, fitDegreeCap );
				}
				catch ( ... )
				{
					failed[ index ] = std::current_exception();
				}
			}
			rethrowFirst();
			family.fieldDegree = options.fieldDegree != 0 ? options.fieldDegree : fitDegreeOf( whole );
			for ( std::size_t index = 0; index < count; ++index )
				pending[ index ].fit.assign( whole[ index ].begin(),
				                             whole[ index ].begin()
				                                 + static_cast<std::ptrdiff_t>( family.fieldDegree + 1 ) );
		}

#ifdef _OPENMP
		#pragma omp parallel for schedule( dynamic, 1 )
#endif
		for ( std::size_t index = 0; index < count; ++index )
		{
			try
			{
				Pending &p = pending[ index ];
				Reading const &reading = p.reading;
				Line const &line = reading.line;
				double const s0 = reading.sigmaMidplane;
				MirrorFieldLine &out = p.out;
				std::vector<double> const &samples = p.samples, &nodeSigma = p.nodeSigma,
				                          &nodeSigmaPrime = p.nodeSigmaPrime, &sigmas = p.sigmas;
				std::size_t const bandAt = p.bandAt, samplesAt = p.samplesAt, quadratureAt = p.quadratureAt;
				Quadrature const &quadrature = p.quadrature;
				std::vector<double> fieldAt( sigmas.size() );
				for ( std::size_t m = 0; m < sigmas.size(); ++m )
					fieldAt[ m ] = options.field ? rule.at( p.fit, sigmas[ m ], s0 ) : line.field( sigmas[ m ] );

				out.bMidplane = fieldAt[ 0 ];
				// dR_mid/dpsi off the map, as the nodes' are: the midplane
				// node's own radiusPrime (s = 0, sigma_j = sigma_0), so R_mid
				// and its x-derivative are the s = 0 node's to the bit.
				out.rMidplanePrime = reading.rMidplanePrime;
				out.bThroatLower = fieldAt[ 1 ];
				out.bThroatUpper = fieldAt[ 2 ];
				out.ratioLower = out.bThroatLower/out.bMidplane;
				out.ratioUpper = out.bThroatUpper/out.bMidplane;

				// The nodes.
				out.radius.resize( nodes );
				out.z.resize( nodes );
				out.field.resize( nodes );
				out.dRdV.resize( nodes );
				out.radiusPrime.resize( nodes );
				out.zPrime.resize( nodes );
				for ( std::size_t j = 0; j < nodes; ++j )
				{
					double const sigma = nodeSigma[ j ];
					out.radius[ j ] = line.at( line.r, sigma );
					out.z[ j ] = line.at( line.z, sigma );
					out.field[ j ] = fieldAt[ 3 + j ];
					out.radiusPrime[ j ] = line.at( line.rp, sigma ) + line.at( line.rs, sigma )*nodeSigmaPrime[ j ];
					out.zPrime[ j ] = line.at( line.zp, sigma ) + line.at( line.zs, sigma )*nodeSigmaPrime[ j ];
					out.dRdV[ j ] = out.radiusPrime[ j ]/out.vPrime;
				}
				if ( options.field )
					fieldDRdV( line, s0, nodeSigma, family.s, fieldAt, quadratureAt, quadrature, endsOf, out );

				/*
				 * THE LINE'S DERIVATIVES ACROSS LINES, per unit psi: V''s and
				 * each half's length, L_lower = L ( 1 + sigma_0 )/2 and L_upper =
				 * L ( 1 - sigma_0 )/2, sigma being arc length's; and B_j's at
				 * fixed s, through the field's gradient or off the map.
				 */
				out.vPrimePrime = curvature.at( band.psiAxis, out.psi );
				out.lengthLowerPrime = reading.lengthPrime*( 1.0 + s0 )/2.0
				                       + reading.length*reading.sigmaMidplanePrime/2.0;
				out.lengthUpperPrime = reading.lengthPrime*( 1.0 - s0 )/2.0
				                       - reading.length*reading.sigmaMidplanePrime/2.0;
				if ( !options.field )
					mapFieldDerivative( line, nodeSigma, nodeSigmaPrime, out );
				else if ( options.gradient )
					fieldDerivative( rule, line, p.bR, p.bZ, p.gRR, p.gRZ, p.gZR, p.gZZ, p.fit, nodeSigma,
					                 nodeSigmaPrime, s0, reading.sigmaMidplanePrime, out );
				// THE LOWER HALF IS THE UPPER'S IMAGE TO THE BIT: read off
				// the band's two halves, it was that to round-off.
				if ( band.upDownSymmetric )
					for ( std::size_t j = 0; j < ( nodes - 1 )/2; ++j )
					{
						std::size_t const image = nodes - 1 - j;
						for ( std::vector<double> *v : { &out.radius, &out.field, &out.dRdV, &out.radiusPrime,
						                                 &out.fieldPrime } )
							if ( !v->empty() )
								( *v )[ j ] = ( *v )[ image ];
						out.z[ j ] = -out.z[ image ];
						out.zPrime[ j ] = -out.zPrime[ image ];
					}

				// THE STATUS, off B along the line; its floor the fit's worst
				// residual, or off the map the tail of B's interpolant at the
				// band's nodes, domain by domain.
				double residual = 0.0;
				if ( options.field )
					for ( std::size_t i = 0; i < fitSamples; ++i )
						residual = std::max( residual, std::abs( p.b[ i ] - rule.at( p.fit, rule.sigma( i, s0 ), s0 ) ) );
				else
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
				// One well of B and one bulge of R, along the line and on the
				// nodes served, whatever the depth of another.
				std::vector<double> inward, inwardNodes;
				for ( double sigma : samples )
					inward.push_back( -line.at( line.r, sigma ) );
				for ( double r : out.radius )
					inwardNodes.push_back( -r );
				if ( !hasOneWell( fieldAt.begin() + static_cast<std::ptrdiff_t>( samplesAt ), fieldAt.end() )
				     || !hasOneWell( out.field.begin(), out.field.end() )
				     || !hasOneWell( inward.begin(), inward.end() )
				     || !hasOneWell( inwardNodes.begin(), inwardNodes.end() ) )
					out.status |= MirrorNotOneWell;
			}
			catch ( ... )
			{
				failed[ index ] = std::current_exception();
			}
		}
		rethrowFirst();
		family.lines.reserve( count );
		for ( Pending &p : pending )
			family.lines.push_back( std::move( p.out ) );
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
	namespace
	{
		/// One line's base state for its slots' tangent: the line, sigma_0,
		/// the nodes, and the points the field is read at with it and its gradient
		/// there.
		struct LineBase
		{
			Line line;
			double s0 = 0.0, rs0 = 0.0, zs0 = 0.0, rss0 = 0.0, zss0 = 0.0, r0 = 0.0;
			double sign = 0.0, width = 0.0, length = 0.0;
			/// L', sigma_0' and Z_psi, Z_psi-sigma at sigma_0: the lengths'
			/// derivatives across lines.
			double lengthPrime = 0.0, s0Prime = 0.0, zp0 = 0.0, zps0 = 0.0, rp0 = 0.0, rps0 = 0.0;
			std::vector<double> nodeSigma, shift, nodeRs, nodeZs;
			/// The read points, B's fit's: sigma, held as the line moves, and
			/// each one's interpolation weights over the band's sigma nodes,
			/// by row.
			std::vector<double> sigma, weightsAt;
			/// B_j AS THE FIT HAS IT: node by point, B_j's weight on each
			/// point's |B| and B_sigma's; and B_sigma and B_sigma-sigma there.
			std::vector<double> fromPoints, slopeFromPoints, slope, curvature;
			std::vector<double> bR, bZ, b, gRR, gRZ, gZR, gZZ;
			/// The field's second derivatives at the read points, where given:
			/// B_R,RR, B_R,RZ, B_R,ZZ, B_Z,RR, B_Z,RZ, B_Z,ZZ.
			std::array<std::vector<double>, 6> h;
			/// At the band's sigma nodes: Clenshaw-Curtis weights, D, | X_sigma |.
			std::vector<double> weights, d, speed;
		};

		/// The per-line slots, then the derivatives across lines, then the
		/// nodes: y's layout.
		std::size_t constexpr lineSlots = 9;
		std::size_t slotCount( std::size_t nodes ) { return lineSlots + 3*nodes; }

		/*
		 * ONE LINE'S SLOTS' DIRECTION, LINEAR IN u = ( dR, dZ, dR_psi, dZ_psi
		 * on the line at the band's sigma nodes, d( psi_b - psi_a ), dB_R and
		 * dB_Z at the read points ), into
		 * y = ( R_mid, dR_mid/dpsi, B_mid, V', L_lower, L_upper, dV'/dpsi,
		 * dL_lower/dpsi, dL_upper/dpsi, R_j, Z_j, B_j ), dV'/dpsi's row zero:
		 * LineCurvature has it. The psi-derivatives are at fixed node index, the
		 * psi scale's motion added here: X_psi moves by -X_psi d( psi_b - psi_a )/
		 * ( psi_b - psi_a ). InverseBandFamilyTangent's matrices are this map's
		 * columns.
		 */
		void lineForward( LineBase const &base, BandAxis const &axis, double const *u, double *y )
		{
			std::size_t const ns = axis.size(), nodes = base.nodeSigma.size();
			std::vector<double> const dR( u, u + ns ), dZ( u + ns, u + 2*ns ), dRp( u + 2*ns, u + 3*ns ),
			    dZp( u + 3*ns, u + 4*ns );
			double const dWidth = u[ 4*ns ];
			auto derivative = [ & ]( std::vector<double> const &v )
			{
				std::vector<double> out( ns, 0.0 );
				for ( std::size_t j = 0; j < ns; ++j )
					for ( std::size_t l = 0; l < ns; ++l )
						out[ j ] += axis.derivative[ j*ns + l ]*v[ l ];
				return out;
			};
			std::vector<double> const dRs = derivative( dR ), dZs = derivative( dZ );
			auto at = [ & ]( std::vector<double> const &v, double sigma ) { return chebyshevInterpolate( axis, v, sigma ); };
			double const s0 = base.s0;
			double const ds0 = -at( dZ, s0 )/base.zs0;

			// R_mid; dR_mid/dpsi below, with the derivatives across lines.
			y[ 0 ] = at( dR, s0 ) + base.rs0*ds0;
			y[ 2 ] = 0.0;

			// V' = sign 2 pi int R | D |, X_psi's scale 1/( psi_b - psi_a ) moving with the levels.
			double dLength = 0.0;
			{
				Line const &line = base.line;
				double sum = 0.0;
				for ( std::size_t j = 0; j < ns; ++j )
				{
					double const dD = dRp[ j ]*line.zs[ j ] + line.rp[ j ]*dZs[ j ] - dRs[ j ]*line.zp[ j ]
					                  - line.rs[ j ]*dZp[ j ] - base.d[ j ]*dWidth/base.width;
					sum += base.weights[ j ]*( dR[ j ]*std::abs( base.d[ j ] )
					                           + line.r[ j ]*( base.d[ j ] < 0.0 ? -dD : dD ) );
					dLength += base.weights[ j ]*( line.rs[ j ]*dRs[ j ] + line.zs[ j ]*dZs[ j ] )/base.speed[ j ];
				}
				y[ 3 ] = base.sign*2.0*pi*sum;
				y[ 4 ] = dLength*( 1.0 + s0 )/2.0 + base.length*ds0/2.0;
				y[ 5 ] = dLength*( 1.0 - s0 )/2.0 - base.length*ds0/2.0;
			}

			/*
			 * THE DERIVATIVES ACROSS LINES but dV'/dpsi's, which reads the band
			 * across the line (LineCurvature): dL/dpsi = int ( X_sigma .
			 * X_psi-sigma )/| X_sigma |, and each half's L' ( 1 -+ sigma_0 )/2 -+ L sigma_0'/2,
			 * every factor moved; the psi-derivatives' totals t carry the psi
			 * scale's motion.
			 */
			{
				Line const &line = base.line;
				double const w = dWidth/base.width;
				std::vector<double> tRp( ns ), tZp( ns );
				for ( std::size_t j = 0; j < ns; ++j )
				{
					tRp[ j ] = dRp[ j ] - line.rp[ j ]*w;
					tZp[ j ] = dZp[ j ] - line.zp[ j ]*w;
				}
				std::vector<double> const tRps = derivative( tRp ), tZps = derivative( tZp );
				double dLengthPrime = 0.0;
				for ( std::size_t j = 0; j < ns; ++j )
				{
					double const speed = base.speed[ j ];
					double const along = line.rs[ j ]*line.rps[ j ] + line.zs[ j ]*line.zps[ j ];
					double const dAlong = dRs[ j ]*line.rps[ j ] + line.rs[ j ]*tRps[ j ] + dZs[ j ]*line.zps[ j ]
					                      + line.zs[ j ]*tZps[ j ];
					double const dSpeed = ( line.rs[ j ]*dRs[ j ] + line.zs[ j ]*dZs[ j ] )/speed;
					dLengthPrime += base.weights[ j ]*( dAlong - along*dSpeed/speed )/speed;
				}
				y[ 6 ] = 0.0;
				double const dS0Prime = -( at( tZp, s0 ) + base.zps0*ds0 )/base.zs0
				                        + base.zp0*( at( dZs, s0 ) + base.zss0*ds0 )/( base.zs0*base.zs0 );
				y[ 7 ] = dLengthPrime*( 1.0 + s0 )/2.0 + base.lengthPrime*ds0/2.0 + dLength*base.s0Prime/2.0
				         + base.length*dS0Prime/2.0;
				y[ 8 ] = dLengthPrime*( 1.0 - s0 )/2.0 - base.lengthPrime*ds0/2.0 - dLength*base.s0Prime/2.0
				         - base.length*dS0Prime/2.0;
				// dR_mid/dpsi = R_psi + R_sigma sigma_0' at sigma_0, the midplane
				// node's own motion (nodesAcross() at s = 0), every factor moved.
				y[ 1 ] = at( tRp, s0 ) + base.rps0*ds0 + ( at( dRs, s0 ) + base.rss0*ds0 )*base.s0Prime
				         + base.rs0*dS0Prime;
			}

			// The nodes' places; B's rows are fieldRows()'s.
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = base.nodeSigma[ j ];
				y[ lineSlots + j ] = at( dR, sigma ) + base.nodeRs[ j ]*base.shift[ j ]*ds0;
				y[ lineSlots + nodes + j ] = at( dZ, sigma ) + base.nodeZs[ j ]*base.shift[ j ]*ds0;
				y[ lineSlots + 2*nodes + j ] = 0.0;
			}
		}

		/*
		 * B_mid's AND B_j's ROWS OF THE SAME MATRIX, product by product rather
		 * than column by column: a read point's |B| moves by ( B . ( dB + grad B .
		 * dX ) )/| B |, dX at its sigma, and B_j by the fit's weights on them and
		 * its own slope times its dsigma_j.
		 */
		void fieldRows( LineBase const &base, BandAxis const &axis, std::size_t inputs, std::vector<double> &matrix )
		{
			std::size_t const ns = axis.size(), points = base.sigma.size(), nodes = base.nodeSigma.size();
			std::vector<double> const midplane = bandInterpolationWeights( axis, base.s0 );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double *const row = matrix.data() + ( lineSlots + 2*nodes + j )*inputs;
				double const onMidplane = base.slope[ j ]*base.shift[ j ];
				for ( std::size_t p = 0; p < points; ++p )
				{
					double const w = base.fromPoints[ j*points + p ];
					double const gR = ( base.bR[ p ]*base.gRR[ p ] + base.bZ[ p ]*base.gZR[ p ] )/base.b[ p ];
					double const gZ = ( base.bR[ p ]*base.gRZ[ p ] + base.bZ[ p ]*base.gZZ[ p ] )/base.b[ p ];
					double const *const at = base.weightsAt.data() + p*ns;
					for ( std::size_t l = 0; l < ns; ++l )
					{
						row[ l ] += w*gR*at[ l ];
						row[ ns + l ] += w*gZ*at[ l ];
					}
					row[ 4*ns + 1 + p ] = w*base.bR[ p ]/base.b[ p ];
					row[ 4*ns + 1 + points + p ] = w*base.bZ[ p ]/base.b[ p ];
				}
				// dsigma_0 = -dZ( sigma_0 )/Z_sigma.
				for ( std::size_t l = 0; l < ns; ++l )
					row[ ns + l ] -= onMidplane*midplane[ l ]/base.zs0;
			}
			double const *const middle = matrix.data() + ( lineSlots + 2*nodes + ( nodes - 1 )/2 )*inputs;
			std::copy( middle, middle + inputs, matrix.data() + 2*inputs );
		}

		/*
		 * E'' OF THE NODES' MOTION AND OF B_j's x-DERIVATIVE, for one line and
		 * one direction: u is lineForward()'s input, y its output (the nodes'
		 * own motion at fixed s, R_j then Z_j). At a node at sigma_j = sigma_0
		 * + s ( 1 -+ sigma_0 ), with s' = 1 -+ s,
		 *
		 *   v = X_psi + X_sigma s' sigma_0',
		 *   dv = t( X_psi ) + X_psi-sigma dsigma_j + ( dX_sigma + X_sigma-sigma
		 *        dsigma_j ) s' sigma_0' + X_sigma s' d( sigma_0' ),
		 *
		 * dsigma_j = s' dsigma_0, t( X_psi ) the psi-derivative's direction with
		 * the psi scale's motion; a throat has s' = 0. And dB_j/dpsi is the
		 * fit's (fieldDerivative()): f_i = g . X_psi at each read point, whose
		 * sigma is held, and g = grad| B | = ( B_R grad B_R + B_Z grad B_Z )/
		 * | B |, moving by
		 *
		 *   d( g . X_psi ) = dg . X_psi + g . t( X_psi ),
		 *   dg = ( dB_R grad B_R + B_R d grad B_R + dB_Z grad B_Z + B_Z d grad B_Z
		 *        - g ( B . dB )/| B | )/| B |,
		 *
		 * each dB the direction's plus grad B . dX, each d grad B the direction's
		 * gradient plus the field's second derivatives times dX; then the fit's
		 * weights on the f_i, and its slope and curvature times the node's own
		 * motion through it.
		 */
		void nodesAcross( LineBase const &base, BandAxis const &axis, double const *u, std::size_t nodes, BandFieldGradient const *gradient, std::size_t firstPoint,
		                  BandLineSlots &slots )
		{
			std::size_t const ns = axis.size(), points = base.sigma.size();
			Line const &line = base.line;
			std::vector<double> const dR( u, u + ns ), dZ( u + ns, u + 2*ns );
			double const w = u[ 4*ns ]/base.width;
			double const *const dBR = u + 4*ns + 1;
			double const *const dBZ = dBR + points;
			std::vector<double> tRp( ns ), tZp( ns );
			for ( std::size_t j = 0; j < ns; ++j )
			{
				tRp[ j ] = u[ 2*ns + j ] - line.rp[ j ]*w;
				tZp[ j ] = u[ 3*ns + j ] - line.zp[ j ]*w;
			}
			auto derivative = [ & ]( std::vector<double> const &v )
			{
				std::vector<double> d( ns, 0.0 );
				for ( std::size_t j = 0; j < ns; ++j )
					for ( std::size_t k = 0; k < ns; ++k )
						d[ j ] += axis.derivative[ j*ns + k ]*v[ k ];
				return d;
			};
			std::vector<double> const dRs = derivative( dR ), dZs = derivative( dZ );
			auto at = [ & ]( std::vector<double> const &v, double sigma ) { return chebyshevInterpolate( axis, v, sigma ); };
			double const s0 = base.s0;
			double const ds0 = -at( dZ, s0 )/base.zs0;
			double const dS0Prime = -( at( tZp, s0 ) + base.zps0*ds0 )/base.zs0
			                        + base.zp0*( at( dZs, s0 ) + base.zss0*ds0 )/( base.zs0*base.zs0 );

			// grad| B | at read point p, and its direction for the point's motion.
			auto slope = [ & ]( std::size_t p, double &gR, double &gZ )
			{
				gR = ( base.bR[ p ]*base.gRR[ p ] + base.bZ[ p ]*base.gZR[ p ] )/base.b[ p ];
				gZ = ( base.bR[ p ]*base.gRZ[ p ] + base.bZ[ p ]*base.gZZ[ p ] )/base.b[ p ];
			};
			auto slopeDirection = [ & ]( std::size_t p, double dPR, double dPZ, double &dgR, double &dgZ, double &db )
			{
				std::size_t const q = firstPoint + p;
				double const bR = base.bR[ p ], bZ = base.bZ[ p ], b = base.b[ p ];
				double const totalR = dBR[ p ] + base.gRR[ p ]*dPR + base.gRZ[ p ]*dPZ;
				double const totalZ = dBZ[ p ] + base.gZR[ p ]*dPR + base.gZZ[ p ]*dPZ;
				double const dRR = gradient->bRR[ q ] + base.h[ 0 ][ p ]*dPR + base.h[ 1 ][ p ]*dPZ;
				double const dRZ = gradient->bRZ[ q ] + base.h[ 1 ][ p ]*dPR + base.h[ 2 ][ p ]*dPZ;
				double const dZR = gradient->bZR[ q ] + base.h[ 3 ][ p ]*dPR + base.h[ 4 ][ p ]*dPZ;
				double const dZZ = gradient->bZZ[ q ] + base.h[ 4 ][ p ]*dPR + base.h[ 5 ][ p ]*dPZ;
				double gR = 0.0, gZ = 0.0;
				slope( p, gR, gZ );
				db = ( bR*totalR + bZ*totalZ )/b;
				dgR = ( totalR*base.gRR[ p ] + bR*dRR + totalZ*base.gZR[ p ] + bZ*dZR - gR*db )/b;
				dgZ = ( totalR*base.gRZ[ p ] + bR*dRZ + totalZ*base.gZZ[ p ] + bZ*dZZ - gZ*db )/b;
			};

			slots.radiusPrime.assign( nodes, 0.0 );
			slots.zPrime.assign( nodes, 0.0 );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = base.nodeSigma[ j ], shift = base.shift[ j ];
				double const dSigma = shift*ds0, sigmaPrime = shift*base.s0Prime;
				slots.radiusPrime[ j ] = at( tRp, sigma ) + at( line.rps, sigma )*dSigma
				                         + ( at( dRs, sigma ) + at( line.rss, sigma )*dSigma )*sigmaPrime
				                         + base.nodeRs[ j ]*shift*dS0Prime;
				slots.zPrime[ j ] = at( tZp, sigma ) + at( line.zps, sigma )*dSigma
				                    + ( at( dZs, sigma ) + at( line.zss, sigma )*dSigma )*sigmaPrime
				                    + base.nodeZs[ j ]*shift*dS0Prime;
			}
			if ( gradient == nullptr )
				return;

			// f_i, its direction, and |B|_i's, at the read points.
			std::vector<double> f( points ), df( points ), db( points );
			for ( std::size_t p = 0; p < points; ++p )
			{
				double const *const w = base.weightsAt.data() + p*ns;
				auto here = [ w, ns ]( std::vector<double> const &v )
				{
					double sum = 0.0;
					for ( std::size_t l = 0; l < ns; ++l )
						sum += w[ l ]*v[ l ];
					return sum;
				};
				double const vR = here( line.rp ), vZ = here( line.zp );
				double gR = 0.0, gZ = 0.0, dgR = 0.0, dgZ = 0.0;
				slope( p, gR, gZ );
				slopeDirection( p, here( dR ), here( dZ ), dgR, dgZ, db[ p ] );
				f[ p ] = gR*vR + gZ*vZ;
				df[ p ] = dgR*vR + dgZ*vZ + gR*here( tRp ) + gZ*here( tZp );
			}
			slots.fieldPrime.assign( nodes, 0.0 );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double value = 0.0, slopeAcross = 0.0, dSlope = 0.0;
				for ( std::size_t p = 0; p < points; ++p )
				{
					value += base.fromPoints[ j*points + p ]*df[ p ];
					slopeAcross += base.slopeFromPoints[ j*points + p ]*f[ p ];
					dSlope += base.slopeFromPoints[ j*points + p ]*db[ p ];
				}
				double const shift = base.shift[ j ], dSigma = shift*ds0;
				slots.fieldPrime[ j ] = value + slopeAcross*dSigma
				                        + ( dSlope + base.curvature[ j ]*dSigma )*shift*base.s0Prime
				                        + base.slope[ j ]*shift*dS0Prime;
			}
		}

		std::vector<double> slotsToVector( BandLineSlots const &slots, std::size_t nodes )
		{
			if ( slots.radius.size() != nodes || slots.z.size() != nodes || slots.field.size() != nodes )
				throw std::invalid_argument( "meq::InverseBandFamilyTangent: a line's cotangent has "
				                             + std::to_string( slots.radius.size() ) + " nodes, where the family has "
				                             + std::to_string( nodes ) );
			std::vector<double> y{ slots.rMidplane, slots.rMidplanePrime, slots.bMidplane, slots.vPrime,
				                   slots.lengthLower, slots.lengthUpper, slots.vPrimePrime, slots.lengthLowerPrime,
				                   slots.lengthUpperPrime };
			for ( std::vector<double> const *v : { &slots.radius, &slots.z, &slots.field } )
				y.insert( y.end(), v->begin(), v->end() );
			return y;
		}

		BandLineSlots vectorToSlots( std::vector<double> const &y, std::size_t nodes )
		{
			BandLineSlots slots;
			slots.rMidplane = y[ 0 ];
			slots.rMidplanePrime = y[ 1 ];
			slots.bMidplane = y[ 2 ];
			slots.vPrime = y[ 3 ];
			slots.lengthLower = y[ 4 ];
			slots.lengthUpper = y[ 5 ];
			slots.vPrimePrime = y[ 6 ];
			slots.lengthLowerPrime = y[ 7 ];
			slots.lengthUpperPrime = y[ 8 ];
			auto const begin = y.begin() + static_cast<std::ptrdiff_t>( lineSlots );
			auto const n = static_cast<std::ptrdiff_t>( nodes );
			slots.radius.assign( begin, begin + n );
			slots.z.assign( begin + n, begin + 2*n );
			slots.field.assign( begin + 2*n, begin + 3*n );
			return slots;
		}
	}

	struct InverseBandFamilyTangent::Impl
	{
		InverseBandProblem const *problem = nullptr;
		InverseBandSolution const *band = nullptr;
		std::size_t np = 0, ns = 0, nodes = 0;
		std::vector<double> readRadius, readZ;
		struct LineMap
		{
			/// The line's place across the band: psi-interpolation weights
			/// over the psi nodes, and their psi-derivatives'.
			std::vector<double> across, acrossPrime;
			std::size_t firstPoint = 0, points = 0, inputs = 0;
			std::vector<double> matrix;   ///< slots x inputs, row-major
		};
		std::vector<LineMap> lines;
		/// Each line's base state: what E'' of the nodes' motion reads.
		std::vector<LineBase> bases;
		bool hessian = false;
		/// dV'/dpsi's own map, on the band's psi lines, and where F is read:
		/// the equation's nodes, then the rest.
		std::unique_ptr<LineCurvature const> curvature;
		std::vector<std::size_t> solvedNodes, unsolvedNodes;

		/// dV'/dpsi's direction on the band's psi lines, for the band's motion
		/// @a dX, @a dY and the data's own.
		std::vector<double> curvatureDirection( BandDataDirection const &data, std::vector<double> const &dX,
		                                        std::vector<double> const &dY ) const
		{
			LineCurvature const &c = *curvature;
			std::vector<double> dF( np*ns );
			for ( std::size_t k = 0; k < solvedNodes.size(); ++k )
				dF[ solvedNodes[ k ] ] = data.source[ k ];
			for ( std::size_t k = 0; k < unsolvedNodes.size(); ++k )
				dF[ unsolvedNodes[ k ] ] = data.unsolvedSource[ k ];
			std::vector<double> out( np );
			#pragma omp parallel for schedule( static )
			for ( std::size_t i = 0; i < np; ++i )
			{
				double sum = c.byInner[ i ]*data.psiInner + c.byOuter[ i ]*data.psiOuter;
				for ( std::size_t j = 0; j < ns; ++j )
				{
					std::size_t const node = i*ns + j;
					double dRp = 0.0, dZp = 0.0;
					for ( std::size_t k = 0; k < np; ++k )
					{
						dRp += band->psiAxis.derivative[ i*np + k ]*dX[ k*ns + j ];
						dZp += band->psiAxis.derivative[ i*np + k ]*dY[ k*ns + j ];
					}
					sum += c.byR[ node ]*dX[ node ] + c.byZ[ node ]*dY[ node ] + c.byRp[ node ]*dRp + c.byZp[ node ]*dZp
					       + c.byF[ node ]*dF[ node ];
				}
				out[ i ] = sum;
			}
			return out;
		}

		/// Its transpose: @a bar on the psi lines added to the band's motion's
		/// cotangent, and the data's own in @a dataBar.
		void curvatureTransposed( std::vector<double> const &bar, std::vector<double> &xBar, std::vector<double> &yBar,
		                          BandDataDirection &dataBar ) const
		{
			LineCurvature const &c = *curvature;
			dataBar.psiInner = dataBar.psiOuter = 0.0;
			for ( std::size_t i = 0; i < np; ++i )
			{
				dataBar.psiInner += c.byInner[ i ]*bar[ i ];
				dataBar.psiOuter += c.byOuter[ i ]*bar[ i ];
				for ( std::size_t j = 0; j < ns; ++j )
				{
					std::size_t const node = i*ns + j;
					xBar[ node ] += c.byR[ node ]*bar[ i ];
					yBar[ node ] += c.byZ[ node ]*bar[ i ];
					for ( std::size_t k = 0; k < np; ++k )
					{
						double const w = band->psiAxis.derivative[ i*np + k ]*bar[ i ];
						xBar[ k*ns + j ] += w*c.byRp[ node ];
						yBar[ k*ns + j ] += w*c.byZp[ node ];
					}
				}
			}
			for ( std::size_t node : solvedNodes )
				dataBar.source.push_back( c.byF[ node ]*bar[ node/ns ] );
			for ( std::size_t node : unsolvedNodes )
				dataBar.unsolvedSource.push_back( c.byF[ node ]*bar[ node/ns ] );
		}
	};

	InverseBandFamilyTangent::InverseBandFamilyTangent( InverseBandProblem const &problem,
	                                                    InverseBandSolution const &band,
	                                                    MirrorGeometry const &family, BandEnds const &ends,
	                                                    BandFamilyOptions const &options,
	                                                    BandFamilyFieldGradient const &gradient )
		: impl( std::make_unique<Impl>() )
	{
		if ( !options.field || !gradient )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent: B is the field's, so the tangent needs the field "
			                             "and its gradient" );
		std::size_t const nodes = family.s.size();
		if ( nodes < 3 || ( options.nodes != 0 && options.nodes != nodes ) )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent: the family is not of these options' nodes" );
		Impl &m = *impl;
		m.problem = &problem;
		m.band = &band;
		m.np = band.psiAxis.size();
		m.ns = band.sigmaAxis.size();
		m.nodes = nodes;
		std::size_t const np = m.np, ns = m.ns;

		BandData const data( band );
		double const sign = family.psiBoundary > family.psiInner ? 1.0 : -1.0;
		m.curvature = std::make_unique<LineCurvature const>( data, problem, sign, true );
		m.solvedNodes = inverseBandSourceNodes( band );
		m.unsolvedNodes = inverseBandUnsolvedNodes( band );
		double const width = band.psiAxis.nodes.back() - band.psiAxis.nodes.front();
		std::vector<double> const weights = bandAxisWeights( band.sigmaAxis );
		if ( options.midplaneCorner )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent: the tangent of a line fitted on its halves "
			                             "(BandFamilyOptions::midplaneCorner) is not built" );
		FitRule const rule( band.upDownSymmetric );
		std::size_t const degree = family.fieldDegree;
		if ( degree == 0 || degree > fitDegreeCap )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent: the family's B is no fit to a field" );
		std::vector<LineBase> bases;
		for ( MirrorFieldLine const &familyLine : family.lines )
		{
			Reading const reading = read( data, familyLine.psi, familyLine.normalisedFlux, sign, ends );
			LineBase base;
			base.line = reading.line;
			Line const &line = base.line;
			base.s0 = reading.sigmaMidplane;
			base.rs0 = line.at( line.rs, base.s0 );
			base.zs0 = line.at( line.zs, base.s0 );
			base.rss0 = line.at( line.rss, base.s0 );
			base.zss0 = line.at( line.zss, base.s0 );
			base.r0 = line.at( line.r, base.s0 );
			base.sign = sign;
			base.width = width;
			base.length = reading.length;
			base.lengthPrime = reading.lengthPrime;
			base.s0Prime = reading.sigmaMidplanePrime;
			base.zp0 = line.at( line.zp, base.s0 );
			base.zps0 = line.at( line.zps, base.s0 );
			base.rp0 = line.at( line.rp, base.s0 );
			base.rps0 = line.at( line.rps, base.s0 );
			base.weights = weights;
			base.d.resize( ns );
			base.speed.resize( ns );
			for ( std::size_t j = 0; j < ns; ++j )
			{
				base.d[ j ] = line.rp[ j ]*line.zs[ j ] - line.rs[ j ]*line.zp[ j ];
				base.speed[ j ] = std::hypot( line.rs[ j ], line.zs[ j ] );
			}
			nodeSigmas( base.s0, family.s, base.nodeSigma, base.shift );
			// The read points, B's fit's.
			base.sigma = rule.t;
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				base.nodeRs.push_back( line.at( line.rs, base.nodeSigma[ j ] ) );
				base.nodeZs.push_back( line.at( line.zs, base.nodeSigma[ j ] ) );
			}
			Impl::LineMap map;
			map.firstPoint = m.readRadius.size();
			map.points = base.sigma.size();
			for ( double const sigma : base.sigma )
			{
				m.readRadius.push_back( line.at( line.r, sigma ) );
				m.readZ.push_back( line.at( line.z, sigma ) );
			}
			map.across.resize( np );
			map.acrossPrime.assign( np, 0.0 );
			for ( std::size_t k = 0; k < np; ++k )
			{
				std::vector<double> unit( np, 0.0 );
				unit[ k ] = 1.0;
				map.across[ k ] = acrossLines( band.psiAxis, unit, familyLine.psi );
			}
			for ( std::size_t i = 0; i < np; ++i )
				for ( std::size_t k = 0; k < np; ++k )
					map.acrossPrime[ k ] += map.across[ i ]*band.psiAxis.derivative[ i*np + k ];
			m.lines.push_back( std::move( map ) );
			bases.push_back( std::move( base ) );
		}

		// The field and its gradient at every read point, in one call each.
		std::vector<double> bR, bZ, gRR, gRZ, gZR, gZZ;
		options.field( m.readRadius, m.readZ, bR, bZ );
		gradient( m.readRadius, m.readZ, gRR, gRZ, gZR, gZZ );
		std::size_t const total = m.readRadius.size();
		std::array<std::vector<double>, 6> hessian;
		m.hessian = static_cast<bool>( options.hessian );
		if ( m.hessian )
		{
			options.hessian( m.readRadius, m.readZ, hessian );
			for ( std::vector<double> const &v : hessian )
				if ( v.size() != total )
					throw std::invalid_argument( "meq::InverseBandFamilyTangent: the field's second derivatives gave "
					                             + std::to_string( v.size() ) + " values for "
					                             + std::to_string( total ) + " points" );
		}
		for ( std::vector<double> const *v : { &bR, &bZ, &gRR, &gRZ, &gZR, &gZZ } )
			if ( v->size() != total )
				throw std::invalid_argument( "meq::InverseBandFamilyTangent: the field or its gradient gave "
				                             + std::to_string( v->size() ) + " values for " + std::to_string( total )
				                             + " points" );

		/*
		 * EACH LINE'S MAP, threaded over the lines, each writing its own base
		 * and matrix; host work, as the band is.
		 */
		std::exception_ptr failure;
		#pragma omp parallel for schedule( dynamic, 1 )
		for ( std::size_t l = 0; l < bases.size(); ++l )
		try
		{
			LineBase &base = bases[ l ];
			Impl::LineMap &map = m.lines[ l ];
			auto const from = static_cast<std::ptrdiff_t>( map.firstPoint );
			auto const to = from + static_cast<std::ptrdiff_t>( map.points );
			if ( m.hessian )
				for ( std::size_t c = 0; c < 6; ++c )
					base.h[ c ].assign( hessian[ c ].begin() + from, hessian[ c ].begin() + to );
			base.bR.assign( bR.begin() + from, bR.begin() + to );
			base.bZ.assign( bZ.begin() + from, bZ.begin() + to );
			base.gRR.assign( gRR.begin() + from, gRR.begin() + to );
			base.gRZ.assign( gRZ.begin() + from, gRZ.begin() + to );
			base.gZR.assign( gZR.begin() + from, gZR.begin() + to );
			base.gZZ.assign( gZZ.begin() + from, gZZ.begin() + to );
			for ( std::size_t p = 0; p < map.points; ++p )
			{
				base.b.push_back( std::hypot( base.bR[ p ], base.bZ[ p ] ) );
				if ( !( std::isfinite( base.b[ p ] ) && base.b[ p ] > 0.0 ) )
					throw std::runtime_error( "meq::InverseBandFamilyTangent: | B | is not finite and positive at ( "
					                          + std::to_string( m.readRadius[ map.firstPoint + p ] ) + ", "
					                          + std::to_string( m.readZ[ map.firstPoint + p ] ) + " )" );
			}

			for ( double const sigma : base.sigma )
			{
				std::vector<double> const at = bandInterpolationWeights( band.sigmaAxis, sigma );
				base.weightsAt.insert( base.weightsAt.end(), at.begin(), at.end() );
			}

			// The fit's weights at the nodes, and its slope and curvature.
			{
				std::vector<double> const fit = rule.coefficients( base.b, degree );
				std::vector<double> value, slope, curvature;
				base.fromPoints.assign( nodes*fitSamples, 0.0 );
				base.slopeFromPoints.assign( nodes*fitSamples, 0.0 );
				for ( std::size_t j = 0; j < nodes; ++j )
				{
					chebyshevRow( base.nodeSigma[ j ], degree, value, &slope, &curvature );
					for ( std::size_t k = 0; k <= degree; ++k )
						for ( std::size_t i = 0; i < fitSamples; ++i )
						{
							base.fromPoints[ j*fitSamples + i ] += value[ k ]*rule.analysis[ k*fitSamples + i ];
							base.slopeFromPoints[ j*fitSamples + i ] += slope[ k ]*rule.analysis[ k*fitSamples + i ];
						}
					base.slope.push_back( sumOver( fit, slope ) );
					base.curvature.push_back( sumOver( fit, curvature ) );
				}
			}

			// The map's columns, the field's own direction's in B's rows alone.
			std::size_t const slots = slotCount( nodes );
			map.inputs = 4*ns + 1 + 2*map.points;
			map.matrix.assign( slots*map.inputs, 0.0 );
			std::vector<double> u( map.inputs, 0.0 ), y( slots );
			for ( std::size_t c = 0; c <= 4*ns; ++c )
			{
				u[ c ] = 1.0;
				lineForward( base, band.sigmaAxis, u.data(), y.data() );
				u[ c ] = 0.0;
				for ( std::size_t r = 0; r < slots; ++r )
					map.matrix[ r*map.inputs + c ] = y[ r ];
			}
			fieldRows( base, band.sigmaAxis, map.inputs, map.matrix );
		}
		catch ( ... )
		{
			#pragma omp critical( meqBandFamilyTangent )
			{
				if ( !failure )
					failure = std::current_exception();
			}
		}
		if ( failure )
			std::rethrow_exception( failure );
		m.bases = std::move( bases );
	}

	InverseBandFamilyTangent::~InverseBandFamilyTangent() = default;
	InverseBandFamilyTangent::InverseBandFamilyTangent( InverseBandFamilyTangent && ) noexcept = default;
	InverseBandFamilyTangent &InverseBandFamilyTangent::operator=( InverseBandFamilyTangent && ) noexcept = default;

	std::vector<double> const &InverseBandFamilyTangent::readRadius() const { return impl->readRadius; }
	std::vector<double> const &InverseBandFamilyTangent::readZ() const { return impl->readZ; }
	InverseBandSolution const &InverseBandFamilyTangent::band() const { return *impl->band; }

	std::vector<BandLineSlots> InverseBandFamilyTangent::apply( BandDataDirection const &data,
	                                                            std::vector<double> const &dBR,
	                                                            std::vector<double> const &dBZ,
	                                                            BandFieldGradient const *gradient ) const
	{
		Impl const &m = *impl;
		std::size_t const total = m.readRadius.size();
		if ( dBR.size() != total || dBZ.size() != total )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent::apply: the field's direction at "
			                             + std::to_string( dBR.size() ) + " points, where it is read at "
			                             + std::to_string( total ) );
		if ( gradient != nullptr )
			for ( std::vector<double> const *v : { &gradient->bRR, &gradient->bRZ, &gradient->bZR, &gradient->bZZ } )
				if ( v->size() != total )
					throw std::invalid_argument( "meq::InverseBandFamilyTangent::apply: the field's direction's gradient "
					                             "at " + std::to_string( v->size() ) + " points, where it is read at "
					                             + std::to_string( total ) );
		if ( data.unsolvedSource.size() != m.unsolvedNodes.size() )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent::apply: F's direction at "
			                             + std::to_string( data.unsolvedSource.size() ) + " of the "
			                             + std::to_string( m.unsolvedNodes.size() ) + " nodes that hold no equation, "
			                             "which the lines' dV'/dpsi reads" );
		std::vector<double> dX, dY;
		inverseBandTangent( *m.problem, *m.band, data, dX, dY );
		std::size_t const np = m.np, ns = m.ns;
		std::vector<double> const dCurvature = m.curvatureDirection( data, dX, dY );
		BandAxis const &axis = m.band->sigmaAxis;
		std::vector<BandLineSlots> out( m.lines.size() );
		// Threaded over the lines, each writing its own slots.
		#pragma omp parallel for schedule( dynamic, 1 )
		for ( std::size_t l = 0; l < m.lines.size(); ++l )
		{
			Impl::LineMap const &map = m.lines[ l ];
			std::vector<double> u( map.inputs, 0.0 );
			for ( std::size_t k = 0; k < np; ++k )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					u[ j ] += map.across[ k ]*dX[ k*ns + j ];
					u[ ns + j ] += map.across[ k ]*dY[ k*ns + j ];
					u[ 2*ns + j ] += map.acrossPrime[ k ]*dX[ k*ns + j ];
					u[ 3*ns + j ] += map.acrossPrime[ k ]*dY[ k*ns + j ];
				}
			u[ 4*ns ] = data.psiOuter - data.psiInner;
			for ( std::size_t p = 0; p < map.points; ++p )
			{
				u[ 4*ns + 1 + p ] = dBR[ map.firstPoint + p ];
				u[ 4*ns + 1 + map.points + p ] = dBZ[ map.firstPoint + p ];
			}
			std::size_t const slots = slotCount( m.nodes );
			std::vector<double> y( slots, 0.0 );
			for ( std::size_t r = 0; r < slots; ++r )
				for ( std::size_t c = 0; c < map.inputs; ++c )
					y[ r ] += map.matrix[ r*map.inputs + c ]*u[ c ];
			out[ l ] = vectorToSlots( y, m.nodes );
			for ( std::size_t k = 0; k < np; ++k )
				out[ l ].vPrimePrime += map.across[ k ]*dCurvature[ k ];
			nodesAcross( m.bases[ l ], axis, u.data(), m.nodes,
			             m.hessian && gradient != nullptr ? gradient : nullptr, map.firstPoint, out[ l ] );
		}
		return out;
	}

	void InverseBandFamilyTangent::applyTransposed( std::vector<BandLineSlots> const &bar, BandDataDirection &dataBar,
	                                                std::vector<double> &bRBar, std::vector<double> &bZBar ) const
	{
		Impl const &m = *impl;
		if ( bar.size() != m.lines.size() )
			throw std::invalid_argument( "meq::InverseBandFamilyTangent::applyTransposed: "
			                             + std::to_string( bar.size() ) + " lines' cotangents, where the family has "
			                             + std::to_string( m.lines.size() ) );
		std::size_t const np = m.np, ns = m.ns;
		std::vector<double> xBar( np*ns, 0.0 ), yBar( np*ns, 0.0 );
		bRBar.assign( m.readRadius.size(), 0.0 );
		bZBar.assign( m.readRadius.size(), 0.0 );
		double widthBar = 0.0;
		std::vector<double> curvatureBar( np, 0.0 );
		for ( std::size_t l = 0; l < m.lines.size(); ++l )
		{
			Impl::LineMap const &map = m.lines[ l ];
			if ( !bar[ l ].radiusPrime.empty() || !bar[ l ].zPrime.empty() || !bar[ l ].fieldPrime.empty() )
				throw std::logic_error( "meq::InverseBandFamilyTangent::applyTransposed: the nodes' dX/dpsi and "
				                        "dB/dpsi have no transpose (G'^T is deferred)" );
			std::vector<double> const y = slotsToVector( bar[ l ], m.nodes );
			std::vector<double> u( map.inputs, 0.0 );
			for ( std::size_t r = 0; r < y.size(); ++r )
				for ( std::size_t c = 0; c < map.inputs; ++c )
					u[ c ] += map.matrix[ r*map.inputs + c ]*y[ r ];
			for ( std::size_t k = 0; k < np; ++k )
				for ( std::size_t j = 0; j < ns; ++j )
				{
					xBar[ k*ns + j ] += map.across[ k ]*u[ j ] + map.acrossPrime[ k ]*u[ 2*ns + j ];
					yBar[ k*ns + j ] += map.across[ k ]*u[ ns + j ] + map.acrossPrime[ k ]*u[ 3*ns + j ];
				}
			for ( std::size_t k = 0; k < np; ++k )
				curvatureBar[ k ] += map.across[ k ]*bar[ l ].vPrimePrime;
			widthBar += u[ 4*ns ];
			for ( std::size_t p = 0; p < map.points; ++p )
			{
				bRBar[ map.firstPoint + p ] = u[ 4*ns + 1 + p ];
				bZBar[ map.firstPoint + p ] = u[ 4*ns + 1 + map.points + p ];
			}
		}
		BandDataDirection own;
		m.curvatureTransposed( curvatureBar, xBar, yBar, own );
		dataBar = inverseBandTangentTranspose( *m.problem, *m.band, xBar, yBar );
		dataBar.psiOuter += widthBar + own.psiOuter;
		dataBar.psiInner += own.psiInner - widthBar;
		for ( std::size_t k = 0; k < own.source.size(); ++k )
			dataBar.source[ k ] += own.source[ k ];
		dataBar.unsolvedSource = std::move( own.unsolvedSource );
	}
}
