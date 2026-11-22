#include "MirrorExtraction.hpp"
#include "BandEdge.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include <Eigen/Dense>

#include "mfem.hpp"

#include "FluxSurfaces.hpp"
#include "SurfaceFit.hpp"

namespace meq
{
	int mirrorQuadraturePoints( int polynomialDegree )
	{
		return polynomialDegree + 2;
	}

	namespace
	{
		double const pi = 3.14159265358979323846;

		std::string number( double value )
		{
			std::ostringstream out;
			out.precision( 9 );
			out << value;
			return out.str();
		}

		std::string lineName( double psiN )
		{
			return "the field line at psi_N = " + number( psiN );
		}

		/// A Chebyshev series and its first two derivatives at t in [ -1, 1 ].
		void chebyshev( std::vector<double> const &c, double t, double &f, double &df,
		                double &d2f )
		{
			double t0 = 1.0, t1 = t;
			double d0 = 0.0, d1 = 1.0;
			double s0 = 0.0, s1 = 0.0;
			f = c.size() > 0 ? c[ 0 ] : 0.0;
			df = 0.0;
			d2f = 0.0;
			if ( c.size() > 1 )
			{
				f += c[ 1 ]*t1;
				df += c[ 1 ]*d1;
			}
			for ( std::size_t n = 2; n < c.size(); ++n )
			{
				double const t2 = 2.0*t*t1 - t0;
				double const d2 = 2.0*t1 + 2.0*t*d1 - d0;
				double const s2 = 4.0*d1 + 2.0*t*s1 - s0;
				f += c[ n ]*t2;
				df += c[ n ]*d2;
				d2f += c[ n ]*s2;
				t0 = t1;
				t1 = t2;
				d0 = d1;
				d1 = d2;
				s0 = s1;
				s1 = s2;
			}
		}

		/// The curve of an OpenSurfaceFit at sigma in [ 0, 1 ], with its
		/// sigma derivatives: t = 2 sigma - 1.
		struct CurvePoint
		{
			double r, z, rS, zS, rSS, zSS;
		};

		CurvePoint curveAt( OpenSurfaceFit const &fit, double s )
		{
			CurvePoint p;
			double const t = 2.0*s - 1.0;
			chebyshev( fit.radius, t, p.r, p.rS, p.rSS );
			chebyshev( fit.z, t, p.z, p.zS, p.zSS );
			p.rS *= 2.0;
			p.zS *= 2.0;
			p.rSS *= 4.0;
			p.zSS *= 4.0;
			return p;
		}

		/// Least-squares Chebyshev coefficients of y( sigma ), sigma in [ 0, 1 ].
		std::vector<double> chebyshevFit( std::vector<double> const &s,
		                                  std::vector<double> const &y, std::size_t modes )
		{
			Eigen::MatrixXd design( static_cast<Eigen::Index>( s.size() ),
			                        static_cast<Eigen::Index>( modes ) );
			Eigen::VectorXd rhs( static_cast<Eigen::Index>( s.size() ) );
			for ( std::size_t i = 0; i < s.size(); ++i )
			{
				double const t = 2.0*s[ i ] - 1.0;
				double t0 = 1.0, t1 = t;
				for ( std::size_t k = 0; k < modes; ++k )
				{
					double value = 0.0;
					if ( k == 0 )
						value = 1.0;
					else if ( k == 1 )
						value = t;
					else
					{
						value = 2.0*t*t1 - t0;
						t0 = t1;
						t1 = value;
					}
					design( static_cast<Eigen::Index>( i ), static_cast<Eigen::Index>( k ) ) = value;
				}
				rhs( static_cast<Eigen::Index>( i ) ) = y[ i ];
			}
			Eigen::VectorXd const solution = design.colPivHouseholderQr().solve( rhs );
			return std::vector<double>( solution.data(), solution.data() + solution.size() );
		}

		double chebyshevValue( std::vector<double> const &c, double s )
		{
			double f = 0.0, df = 0.0, d2f = 0.0;
			chebyshev( c, 2.0*s - 1.0, f, df, d2f );
			return f;
		}

		/// A line traced, clipped and fitted: everything phase 1 knows.
		struct Traced
		{
			double level = 0.0;
			double psiN = 0.0;
			double seedR = 0.0;
			double lowR = 0.0;      ///< the clipped point on the lower end
			double highR = 0.0;     ///< the clipped point on the upper end
			double lowZ = 0.0;      ///< its z: -a on the plane
			double highZ = 0.0;
			double lowSlope = 0.0;  ///< dz/dR of the end there: 0 on the plane
			double highSlope = 0.0;
			OpenSurfaceFit fit;     ///< in sigma, the normalised arc length
			std::vector<double> s;  ///< the traced points' sigma, the panels
			double sMidplane = 0.0; ///< sigma_0, where the fit's Z vanishes
			double worstResidual = 0.0;
			double nominalStep = 0.0;
			bool modesHold = true;  ///< MirrorFieldLine::modesHold
			std::size_t points = 0; ///< MirrorFieldLine::tracedPoints
			MirrorLineSamples samples;  ///< MirrorFieldLine::samples
			bool samplesHold = true;    ///< MirrorFieldLine::samplesHold
			std::vector<int> sampleElements;  ///< MirrorFieldLine's provenance
			int lowSegment = -1;
			int highSegment = -1;
		};

		/// The R on z = 0 in [ low, high ] where psi = level: bracketed
		/// Newton on psi( R, 0 ), d psi/dR = R q_r.
		double midplaneRoot( ContourTracer const &tracer, double level, double low,
		                     double high, double slack, double psiN )
		{
			int hint = -1;
			double psi = 0.0, qR = 0.0, qZ = 0.0;
			auto value = [ & ]( double radius, double &slope )
			{
				if ( !tracer.sampleAt( radius, 0.0, psi, qR, qZ, hint ) )
					throw std::runtime_error( "meq::extractMirrorGeometry: R = " + number( radius )
					                          + " on z = 0 is not in the mesh, so the midplane "
					                          "bracket is not inside it" );
				slope = radius*qR;
				return psi - level;
			};
			double slope = 0.0;
			double fLow = value( low, slope );
			double fHigh = value( high, slope );
			if ( std::abs( fLow ) <= slack )
				return low;
			if ( std::abs( fHigh ) <= slack )
				return high;
			// A LABEL AT THE BRACKET'S END: the caller's bracket is the
			// solve's own crossing, and the traced field's level there differs
			// from it by the discretisation, so the bracket is widened by its
			// own width at a time, inside the mesh, until it straddles.
			double width = high - low;
			while ( fLow*fHigh > 0.0 )
			{
				bool moved = false;
				int inner = -1;
				double const wider = std::max( 0.0, low - width );
				if ( wider < low && tracer.sampleAt( wider, 0.0, psi, qR, qZ, inner ) )
				{
					low = wider;
					fLow = value( low, slope );
					moved = true;
				}
				int outer = -1;
				if ( fLow*fHigh > 0.0 && tracer.sampleAt( high + width, 0.0, psi, qR, qZ, outer ) )
				{
					high += width;
					fHigh = value( high, slope );
					moved = true;
				}
				if ( !moved )
					break;
				width *= 2.0;
			}
			if ( fLow*fHigh > 0.0 )
				throw std::runtime_error(
					"meq::extractMirrorGeometry: " + lineName( psiN ) + " does not cross z = 0 "
					"inside R in [ " + number( low ) + ", " + number( high ) + " ]: psi - level "
					"is " + number( fLow ) + " and " + number( fHigh ) + " at its ends" );
			double radius = 0.5*( low + high );
			for ( int iteration = 0; iteration < 200; ++iteration )
			{
				double const f = value( radius, slope );
				if ( f == 0.0 )
					return radius;
				if ( ( f < 0.0 ) == ( fLow < 0.0 ) )
				{
					low = radius;
					fLow = f;
				}
				else
					high = radius;
				double next = radius - f/slope;
				if ( !( next > low && next < high ) || !std::isfinite( next ) )
					next = 0.5*( low + high );
				double const moved = std::abs( next - radius );
				radius = next;
				if ( moved <= 4.0*std::numeric_limits<double>::epsilon()*std::abs( radius )
				     || high - low <= 4.0*std::numeric_limits<double>::epsilon()*std::abs( radius ) )
					return radius;
			}
			return radius;
		}

		/// One end of the box: the plane z = plane, or a polygon z = g( R ).
		struct End
		{
			MirrorEnd const *polygon = nullptr;
			double plane = 0.0;

			/// The end's height g( R ) and its slope dg/dR: linear between
			/// vertices, level beyond the last.
			double height( double radius, double &slope ) const
			{
				slope = 0.0;
				if ( polygon == nullptr )
					return plane;
				std::vector<double> const &r = polygon->radius;
				std::vector<double> const &z = polygon->z;
				if ( radius >= r.back() )
					return z.back();
				std::size_t i = static_cast<std::size_t>(
					std::upper_bound( r.begin(), r.end(), radius ) - r.begin() );
				i = std::clamp<std::size_t>( i, 1, r.size() - 1 );
				slope = ( z[ i ] - z[ i - 1 ] )/( r[ i ] - r[ i - 1 ] );
				return z[ i - 1 ] + slope*( radius - r[ i - 1 ] );
			}

			/// The polygon's segment holding @a radius, as height() reads it;
			/// -1 on a plane.
			int segment( double radius ) const
			{
				if ( polygon == nullptr )
					return -1;
				std::vector<double> const &r = polygon->radius;
				if ( radius >= r.back() )
					return static_cast<int>( r.size() ) - 1;
				std::size_t i = static_cast<std::size_t>(
					std::upper_bound( r.begin(), r.end(), radius ) - r.begin() );
				return static_cast<int>( std::clamp<std::size_t>( i, 1, r.size() - 1 ) ) - 1;
			}

			/// int_0^radius R^2 g'( R ) dR: what the end adds to pi oint R^2 dz
			/// round the region between the axis, a line and the ends. Zero
			/// on the plane.
			double cap( double radius ) const
			{
				if ( polygon == nullptr )
					return 0.0;
				std::vector<double> const &r = polygon->radius;
				std::vector<double> const &z = polygon->z;
				double sum = 0.0;
				for ( std::size_t i = 1; i < r.size() && r[ i - 1 ] < radius; ++i )
				{
					double const b = std::min( r[ i ], radius );
					double const slope = ( z[ i ] - z[ i - 1 ] )/( r[ i ] - r[ i - 1 ] );
					sum += slope*( b*b*b - r[ i - 1 ]*r[ i - 1 ]*r[ i - 1 ] )/3.0;
				}
				return sum;
			}

			/// z less the end's height: of the sign of the end's own z
			/// beyond it.
			double beyond( double radius, double z ) const
			{
				double slope = 0.0;
				double const offset = z - height( radius, slope );
				return plane < 0.0 ? -offset : offset;
			}
		};

		/// The point on @a end where psi = level, between two traced points
		/// straddling it: Newton in R along the end, psi( R, g( R ) ), from
		/// their chord. @a z and @a slope are the end's height and slope there.
		double endRoot( ContourTracer const &tracer, double level, End const &end,
		                ContourPoint const &outside, ContourPoint const &inside, double psiN,
		                double &z, double &slope )
		{
			double const dOut = end.beyond( outside.radius, outside.z );
			double const dIn = end.beyond( inside.radius, inside.z );
			double const fraction = dOut != dIn ? dIn/( dIn - dOut ) : 0.5;
			double radius = inside.radius + fraction*( outside.radius - inside.radius );
			double const reach = std::hypot( outside.radius - inside.radius, outside.z - inside.z );
			int hint = inside.element;
			double psi = 0.0, qR = 0.0, qZ = 0.0;
			for ( int iteration = 0; iteration < 60; ++iteration )
			{
				z = end.height( radius, slope );
				if ( !tracer.sampleAt( radius, z, psi, qR, qZ, hint ) )
					throw std::runtime_error( "meq::extractMirrorGeometry: " + lineName( psiN )
					                          + " meets its end at ( " + number( radius ) + ", "
					                          + number( z ) + " ), outside the mesh" );
				// d psi/dR along the end: R ( q_R + q_Z g' ).
				double const derivative = radius*( qR + qZ*slope );
				if ( !( derivative != 0.0 ) )
					throw std::runtime_error( "meq::extractMirrorGeometry: " + lineName( psiN )
					                          + " runs along its end at z = " + number( z ) );
				double step = ( psi - level )/derivative;
				step = std::clamp( step, -reach, reach );
				radius -= step;
				if ( std::abs( step ) <= 4.0*std::numeric_limits<double>::epsilon()*std::abs( radius ) )
					break;
			}
			z = end.height( radius, slope );
			return radius;
		}

		/// The traced point at ( radius, z ) on the level, its tangent from q
		/// oriented along @a like.
		ContourPoint pointAt( ContourTracer const &tracer, double radius, double z,
		                      ContourPoint const &like )
		{
			ContourPoint p = like;
			double psi = 0.0, qR = 0.0, qZ = 0.0;
			int hint = like.element;
			tracer.sampleAt( radius, z, psi, qR, qZ, hint );
			double const magnitude = std::hypot( qR, qZ );
			double tR = -qZ/magnitude, tZ = qR/magnitude;
			if ( tR*like.tangentR + tZ*like.tangentZ < 0.0 )
			{
				tR = -tR;
				tZ = -tZ;
			}
			p.radius = radius;
			p.z = z;
			p.tangentR = tR;
			p.tangentZ = tZ;
			p.fluxMagnitude = magnitude;
			p.element = hint;
			return p;
		}

		/// Gauss-Legendre on [ 0, 1 ], @a points of them.
		mfem::IntegrationRule const &gauss( int points )
		{
			return mfem::IntRules.Get( mfem::Geometry::SEGMENT, 2*points - 1 );
		}

		/*
		 * A FROZEN SAMPLE ROOTED ON THIS FIELD'S LEVEL SET: Newton on
		 * psi( x + t n ) = level in t along the fixed normal n, from t = 0, to
		 * round-off -- d psi/dt = R ( q_R n_R + q_Z n_Z ). By the implicit
		 * function theorem the root is a smooth function of the field, which a
		 * fresh trace's points are not. False where the normal leaves the mesh
		 * or runs along the level set.
		 */
		bool rootAlongNormal( ContourTracer const &tracer, double level, double anchorR, double anchorZ,
		                      double normalR, double normalZ, int &hint, double &radius, double &z,
		                      double &residual )
		{
			double t = 0.0;
			double psi = 0.0, qR = 0.0, qZ = 0.0;
			for ( int iteration = 0; iteration < 60; ++iteration )
			{
				radius = anchorR + t*normalR;
				z = anchorZ + t*normalZ;
				if ( !tracer.sampleAt( radius, z, psi, qR, qZ, hint ) )
					return false;
				double const derivative = radius*( qR*normalR + qZ*normalZ );
				if ( !( derivative != 0.0 ) )
					return false;
				double const step = ( psi - level )/derivative;
				t -= step;
				if ( std::abs( step ) <= 4.0*std::numeric_limits<double>::epsilon()*std::hypot( radius, z ) )
					break;
			}
			radius = anchorR + t*normalR;
			z = anchorZ + t*normalZ;
			if ( !tracer.sampleAt( radius, z, psi, qR, qZ, hint ) )
				return false;
			residual = std::abs( psi - level );
			return true;
		}

		/// One line traced, clipped and fitted, at @a givenModes Chebyshev
		/// modes, or by the doubling ladder where it is zero; with
		/// @a checkLadder, whether the ladder would choose the given count
		/// (Traced::modesHold). Through @a frozen's samples, rooted on this
		/// field, where they are given and still bracket the line's ends, and
		/// traced afresh otherwise; either way the samples used are returned
		/// in Traced::samples.
		Traced traceLine( ContourTracer const &tracer, double level, double psiN,
		                  MirrorGeometryOptions const &options, double slack, int quadrature,
		                  std::size_t givenModes, bool checkLadder = false,
		                  MirrorLineSamples const *frozen = nullptr )
		{
			Traced out;
			out.level = level;
			out.psiN = psiN;
			out.seedR = midplaneRoot( tracer, level, options.midplaneLow, options.midplaneHigh,
			                          slack, psiN );

			double const a = options.axialEdge;
			End const lower{ options.lowerEnd ? &*options.lowerEnd : nullptr, -a };
			End const upper{ options.upperEnd ? &*options.upperEnd : nullptr, a };

			Contour contour;
			std::vector<ContourPoint> &points = contour.points;
			bool fromFrozen = frozen != nullptr && !frozen->empty();
			if ( fromFrozen )
			{
				// THE FROZEN SAMPLES, each rooted along its normal; kept only
				// where the first and last still lie beyond the line's ends and
				// their neighbours inside, so that each end is bracketed.
				std::size_t const count = frozen->radius.size();
				int hint = -1;
				double worst = 0.0;
				for ( std::size_t i = 0; fromFrozen && i < count; ++i )
				{
					double radius = 0.0, z = 0.0, residual = 0.0;
					fromFrozen = rootAlongNormal( tracer, level, frozen->radius[ i ], frozen->z[ i ],
					                              frozen->normalR[ i ], frozen->normalZ[ i ], hint, radius, z,
					                              residual );
					if ( !fromFrozen )
						break;
					worst = std::max( worst, residual );
					ContourPoint like;
					like.tangentR = frozen->tangentR[ i ];
					like.tangentZ = frozen->tangentZ[ i ];
					like.element = hint;
					points.push_back( pointAt( tracer, radius, z, like ) );
					hint = points.back().element;
				}
				fromFrozen = fromFrozen && count >= 4 && frozen->pieces.size() + 1 == count
				             && lower.beyond( points.front().radius, points.front().z ) > 0.0
				             && !( lower.beyond( points[ 1 ].radius, points[ 1 ].z ) > 0.0 )
				             && upper.beyond( points.back().radius, points.back().z ) > 0.0
				             && !( upper.beyond( points[ count - 2 ].radius, points[ count - 2 ].z ) > 0.0 );
				if ( fromFrozen )
				{
					contour.level = level;
					contour.status = ContourStatus::Open;
					out.worstResidual = worst;
				}
				else
				{
					out.samplesHold = false;
					points.clear();
				}
			}
			if ( !fromFrozen )
			{
				contour = tracer.traceOpen( level, out.seedR, 0.0 );
				if ( contour.status != ContourStatus::Open )
					throw std::runtime_error( "meq::extractMirrorGeometry: " + lineName( psiN )
					                          + " is not open between the throats: its trace ended "
					                          + contourStatusName( contour.status ) );
				out.nominalStep = contour.nominalStep;
				out.worstResidual = contour.worstResidual;
				if ( points.front().z > points.back().z )
				{
					std::reverse( points.begin(), points.end() );
					for ( ContourPoint &p : points )
					{
						p.tangentR = -p.tangentR;
						p.tangentZ = -p.tangentZ;
					}
				}
			}
			if ( !( lower.beyond( points.front().radius, points.front().z ) > 0.0 )
			     || !( upper.beyond( points.back().radius, points.back().z ) > 0.0 ) || points.size() < 4 )
				throw std::runtime_error(
					"meq::extractMirrorGeometry: " + lineName( psiN ) + " does not run from one "
					"throat to the other: from its crossing at R = " + number( out.seedR )
					+ " it leaves the box at z = " + number( points.front().z ) + " and z = "
					+ number( points.back().z ) + ", where the throats are z = -+"
					+ number( a ) + ( options.lowerEnd || options.upperEnd ? " on the axis" : "" ) );
			// The trace runs to the axial window, which holds both ends: every
			// point but the last beyond each end is dropped, so that the first
			// and last segments straddle the ends.
			while ( points.size() > 4 && lower.beyond( points[ 1 ].radius, points[ 1 ].z ) > 0.0 )
				points.erase( points.begin() );
			while ( points.size() > 4
			        && upper.beyond( points[ points.size() - 2 ].radius, points[ points.size() - 2 ].z ) > 0.0 )
				points.pop_back();

			// THE SAMPLES THIS LINE IS FITTED THROUGH, as a session freezes
			// them: each point, the normal its level set is rooted along, and
			// its tangent's orientation.
			for ( ContourPoint const &p : points )
			{
				out.samples.radius.push_back( p.radius );
				out.samples.z.push_back( p.z );
				out.samples.normalR.push_back( p.tangentZ );
				out.samples.normalZ.push_back( -p.tangentR );
				out.samples.tangentR.push_back( p.tangentR );
				out.samples.tangentZ.push_back( p.tangentZ );
			}

			// THE CLIP: each end onto its end, on the level set itself.
			out.lowR = endRoot( tracer, level, lower, points[ 0 ], points[ 1 ], psiN, out.lowZ, out.lowSlope );
			std::size_t const last = points.size() - 1;
			out.highR = endRoot( tracer, level, upper, points[ last ], points[ last - 1 ], psiN, out.highZ,
			                     out.highSlope );
			points.front() = pointAt( tracer, out.lowR, out.lowZ, points[ 1 ] );
			points.back() = pointAt( tracer, out.highR, out.highZ, points[ last - 1 ] );
			out.lowSegment = lower.segment( out.lowR );
			out.highSegment = upper.segment( out.highR );
			// A clipped end that lands exactly on its neighbour leaves a
			// segment of no length, which the fit refuses: drop the neighbour.
			// That changes the segments, so frozen pieces no longer apply.
			if ( points[ 1 ].radius == points[ 0 ].radius && points[ 1 ].z == points[ 0 ].z )
			{
				points.erase( points.begin() + 1 );
				fromFrozen = false;
			}
			if ( points[ points.size() - 2 ].radius == points.back().radius
			     && points[ points.size() - 2 ].z == points.back().z )
			{
				points.erase( points.end() - 2 );
				fromFrozen = false;
			}

			/*
			 * THE FIT'S SAMPLES: the traced points, and between them, where a
			 * segment is longer than the trace's median segment, points on its
			 * Hermite cubic at equal parameter spacing, so that no stretch of
			 * the line is sampled more sparsely than the trace resolves it.
			 * The trace steps long where the line is straight -- towards the
			 * throats -- and that is exactly where Chebyshev modes are most
			 * closely spaced: on sparse samples a fit of the mode count the
			 * line needs rings between them, the ladder below rejects it, and
			 * which count it settles on then turns on the mesh (M-492). Each
			 * sample is ( segment, t ), its R, z and Hermite arc length.
			 */
			mfem::IntegrationRule const &rule = gauss( quadrature );
			std::size_t const segments = points.size() - 1;
			auto partialLength = [ & ]( std::size_t segment, double t )
			{
				double length = 0.0;
				for ( int g = 0; g < rule.GetNPoints(); ++g )
				{
					double dr = 0.0, dz = 0.0;
					contour.tangentOnSegment( segment, t*rule.IntPoint( g ).x, dr, dz );
					length += t*rule.IntPoint( g ).weight*std::hypot( dr, dz );
				}
				return length;
			};
			// The trace's own spacing: the median of its segments' lengths.
			std::vector<double> lengths( segments );
			for ( std::size_t i = 0; i < segments; ++i )
				lengths[ i ] = partialLength( i, 1.0 );
			std::vector<double> sorted = lengths;
			std::nth_element( sorted.begin(), sorted.begin() + static_cast<std::ptrdiff_t>( segments/2 ), sorted.end() );
			double const spacing = sorted[ segments/2 ];
			std::vector<std::size_t> sampleSegment;
			std::vector<double> sampleT, hermite, radius, z;
			sampleSegment.push_back( 0 );
			sampleT.push_back( 0.0 );
			hermite.push_back( 0.0 );
			radius.push_back( points[ 0 ].radius );
			z.push_back( points[ 0 ].z );
			for ( std::size_t i = 0; i < segments; ++i )
			{
				// THE PIECES: frozen with the samples, or one per median
				// spacing the segment spans.
				std::size_t const pieces = fromFrozen && frozen->pieces.size() == segments
					? frozen->pieces[ i ]
					: spacing > 0.0
					  ? std::max<std::size_t>( 1, static_cast<std::size_t>( std::ceil( lengths[ i ]/spacing ) ) )
					  : 1;
				out.samples.pieces.push_back( pieces );
				for ( std::size_t j = 1; j <= pieces; ++j )
				{
					double const t = static_cast<double>( j )/static_cast<double>( pieces );
					double r = 0.0, height = 0.0;
					if ( j == pieces )
					{
						r = points[ i + 1 ].radius;
						height = points[ i + 1 ].z;
					}
					else
						contour.pointOnSegment( i, t, r, height );
					sampleSegment.push_back( i );
					sampleT.push_back( t );
					hermite.push_back( hermite[ hermite.size() - j ] + partialLength( i, t ) );
					radius.push_back( r );
					z.push_back( height );
				}
			}
			std::size_t const n = hermite.size();
			out.points = n;
			for ( ContourPoint const &p : points )
				out.sampleElements.push_back( p.element );

			// THE FIT IS JUDGED OFF ITS SAMPLES TOO: at the trace's own Hermite
			// midpoint between every two samples, which a fit that has started
			// to oscillate between them misses even where it passes through
			// them.
			std::vector<double> middleR( n - 1 ), middleZ( n - 1 ), middleAt( n - 1 );
			for ( std::size_t i = 1; i < n; ++i )
			{
				std::size_t const segment = sampleSegment[ i ];
				double const from = sampleSegment[ i - 1 ] == segment ? sampleT[ i - 1 ] : 0.0;
				double const middle = 0.5*( from + sampleT[ i ] );
				contour.pointOnSegment( segment, middle, middleR[ i - 1 ], middleZ[ i - 1 ] );
				middleAt[ i - 1 ] = hermite[ i ] - partialLength( segment, sampleT[ i ] ) + partialLength( segment, middle );
			}
			auto distance = [ & ]( OpenSurfaceFit const &fit, std::vector<double> const &abscissa,
			                       std::vector<double> const &middle )
			{
				double worst = fit.worstDistance;
				for ( std::size_t i = 0; i + 1 < n; ++i )
				{
					double r = 0.0, height = 0.0;
					evaluateOpenSurface( fit, 2.0*( middle[ i ] - abscissa.front() )
					                          /( abscissa.back() - abscissa.front() ) - 1.0,
					                     r, height );
					double const d = std::hypot( r - middleR[ i ], height - middleZ[ i ] );
					worst = std::max( worst, d );
				}
				return worst;
			};

			// THE MODE COUNT: the caller's, or the doubling ladder's.
			auto fitAt = [ & ]( std::vector<double> const &abscissa, std::size_t modes )
			{
				return fitOpenSurface( abscissa, radius, z, modes );
			};
			// THE DOUBLING LADDER: from four modes, doubling while the fit's
			// distance halves; the last rung taken where it still improves.
			auto ladder = [ & ]()
			{
				std::size_t modes = 4;
				OpenSurfaceFit chosen = fitAt( hermite, std::min( modes, n ) );
				double best = distance( chosen, hermite, middleAt );
				for ( modes *= 2; modes <= n; modes *= 2 )
				{
					OpenSurfaceFit const next = fitAt( hermite, modes );
					double const reached = distance( next, hermite, middleAt );
					bool const halved = reached <= 0.5*best;
					if ( reached < best )
					{
						chosen = next;
						best = reached;
					}
					if ( !halved )
						break;
				}
				return chosen;
			};
			OpenSurfaceFit first;
			if ( givenModes > 0 )
			{
				if ( givenModes > n )
					throw std::invalid_argument(
						"meq::extractMirrorGeometry: " + std::to_string( givenModes )
						+ " modes asked of " + lineName( psiN ) + ", which has "
						+ std::to_string( n ) + " traced points" );
				// A FROZEN COUNT IS CHECKED AGAINST THE LADDER ON THIS STATE:
				// it holds where the ladder would choose it again.
				if ( checkLadder )
				{
					OpenSurfaceFit const chosen = ladder();
					out.modesHold = chosen.modes() == givenModes;
					first = out.modesHold ? chosen : fitAt( hermite, givenModes );
				}
				else
					first = fitAt( hermite, givenModes );
			}
			else
				first = ladder();

			// THE SECOND FIT, IN THE FIRST FIT'S OWN ARC LENGTH.
			std::vector<double> arc( n, 0.0 );
			for ( std::size_t i = 1; i < n; ++i )
			{
				double const t0 = 2.0*hermite[ i - 1 ]/hermite.back() - 1.0;
				double const t1 = 2.0*hermite[ i ]/hermite.back() - 1.0;
				double length = 0.0;
				for ( int g = 0; g < rule.GetNPoints(); ++g )
				{
					double const t = t0 + ( t1 - t0 )*rule.IntPoint( g ).x;
					double f = 0.0, dr = 0.0, dz = 0.0, d2 = 0.0;
					chebyshev( first.radius, t, f, dr, d2 );
					chebyshev( first.z, t, f, dz, d2 );
					length += rule.IntPoint( g ).weight*( t1 - t0 )*std::hypot( dr, dz );
				}
				arc[ i ] = arc[ i - 1 ] + length;
			}
			out.fit = fitAt( arc, first.modes() );
			std::vector<double> middleArc( n - 1 );
			for ( std::size_t i = 1; i < n; ++i )
				middleArc[ i - 1 ] = arc[ i - 1 ] + ( arc[ i ] - arc[ i - 1 ] )
				                                    *( middleAt[ i - 1 ] - hermite[ i - 1 ] )
				                                    /( hermite[ i ] - hermite[ i - 1 ] );
			out.fit.worstDistance = distance( out.fit, arc, middleArc );
			out.s.resize( n );
			for ( std::size_t i = 0; i < n; ++i )
				out.s[ i ] = arc[ i ]/arc.back();
			out.s.front() = 0.0;
			out.s.back() = 1.0;

			// THE MIDPLANE: Z( sigma ) = 0, by Newton from the nearest point.
			std::size_t nearest = 0;
			for ( std::size_t i = 1; i < n; ++i )
				if ( std::abs( z[ i ] ) < std::abs( z[ nearest ] ) )
					nearest = i;
			double s = out.s[ nearest ];
			for ( int iteration = 0; iteration < 50; ++iteration )
			{
				CurvePoint const p = curveAt( out.fit, s );
				double const step = p.z/p.zS;
				s = std::clamp( s - step, 0.0, 1.0 );
				if ( std::abs( step ) <= 4.0*std::numeric_limits<double>::epsilon() )
					break;
			}
			out.sMidplane = s;
			return out;
		}

		/// The volume between the axis, a line and the box's ends: by Green,
		/// pi oint R^2 dz round that region -- the line's pi int R^2 dz,
		/// panelled on its own trace, and each end's from the axis to the
		/// line's end on the fit (End::cap(); zero on a plane). On fitted
		/// ends the caps are what make dV/dpsi = V' = 2 pi int dl/B hold.
		double endCaps( Traced const &line, End const &lower, End const &upper )
		{
			return lower.cap( curveAt( line.fit, 0.0 ).r ) - upper.cap( curveAt( line.fit, 1.0 ).r );
		}

		double lineVolume( Traced const &line, int quadrature, End const &lower, End const &upper )
		{
			mfem::IntegrationRule const &rule = gauss( quadrature );
			double volume = 0.0;
			for ( std::size_t i = 1; i < line.s.size(); ++i )
			{
				double const width = line.s[ i ] - line.s[ i - 1 ];
				for ( int g = 0; g < rule.GetNPoints(); ++g )
				{
					CurvePoint const p = curveAt( line.fit, line.s[ i - 1 ]
					                                        + width*rule.IntPoint( g ).x );
					volume += rule.IntPoint( g ).weight*width*p.r*p.r*p.zS;
				}
			}
			return pi*( volume + endCaps( line, lower, upper ) );
		}
	}

	MirrorGeometry extractMirrorGeometry( ContourTracer const &tracerIn, MirrorField const &field,
	                                      double psiInner, double psiBoundary,
	                                      MirrorGeometryOptions const &options )
	{
		if ( !field )
			throw std::invalid_argument( "meq::extractMirrorGeometry: no field to sample B from" );
		if ( !( options.axialEdge > 0.0 ) || !std::isfinite( options.axialEdge ) )
			throw std::invalid_argument( "meq::extractMirrorGeometry: the throat |z| = axialEdge "
			                             "must be finite and positive" );
		if ( !( options.bandEdge > 0.0 && options.bandEdge < 0.5 ) )
			throw std::invalid_argument( "meq::extractMirrorGeometry: alpha must be in ( 0, 1/2 ): "
			                             "the lines span psi_N in [ alpha, 1 - alpha ]" );
		if ( !( options.midplaneHigh > options.midplaneLow ) || options.midplaneLow < 0.0 )
			throw std::invalid_argument( "meq::extractMirrorGeometry: the midplane bracket must be "
			                             "0 <= low < high" );
		if ( options.polynomialDegree < 1 )
			throw std::invalid_argument( "meq::extractMirrorGeometry: the polynomial degree, which "
			                             "the defaults are derived from, must be at least 1" );
		if ( options.lines == 1 || options.quadraturePoints < 0 )
			throw std::invalid_argument( "meq::extractMirrorGeometry: at least two lines, and no "
			                             "negative count" );
		if ( options.nodes != 0 && ( options.nodes < 3 || options.nodes % 2 == 0 ) )
			throw std::invalid_argument( "meq::extractMirrorGeometry: " + std::to_string( options.nodes )
			                             + " nodes asked, and the count is 0, which derives it, "
			                             "or odd and at least 3: Chebyshev-Gauss-Lobatto points "
			                             "on each half of the line, sharing s = 0" );
		if ( !options.lineLabels.empty() )
		{
			bool valid = options.lineLabels.size() >= 2;
			for ( std::size_t i = 0; valid && i < options.lineLabels.size(); ++i )
				valid = options.lineLabels[ i ] >= options.bandEdge - bandEdgeAbscissaTolerance
				        && options.lineLabels[ i ] <= 1.0 - options.bandEdge + bandEdgeAbscissaTolerance
				        && ( i == 0 || options.lineLabels[ i ] > options.lineLabels[ i - 1 ] );
			if ( !valid )
				throw std::invalid_argument( "meq::extractMirrorGeometry: the given line labels must "
				                             "be at least two, strictly ascending in psi_N, and in "
				                             "the band [ alpha, 1 - alpha ]" );
			if ( !options.lineModes.empty() && options.lineModes.size() != options.lineLabels.size() )
				throw std::invalid_argument( "meq::extractMirrorGeometry: "
					+ std::to_string( options.lineModes.size() ) + " mode counts for "
					+ std::to_string( options.lineLabels.size() ) + " given lines" );
		}
		else if ( !options.lineModes.empty() && options.lines != 0
		          && options.lineModes.size() != options.lines )
			throw std::invalid_argument( "meq::extractMirrorGeometry: "
				+ std::to_string( options.lineModes.size() ) + " mode counts for "
				+ std::to_string( options.lines ) + " lines" );
		if ( !options.lineSamples.empty() && options.lineSamples.size() != options.lineLabels.size() )
			throw std::invalid_argument( "meq::extractMirrorGeometry: "
				+ std::to_string( options.lineSamples.size() ) + " lines' samples for "
				+ std::to_string( options.lineLabels.size() ) + " given lines: frozen samples go with "
				"the lines they were traced on" );
		for ( std::size_t const modes : options.lineModes )
			if ( modes == 0 )
				throw std::invalid_argument( "meq::extractMirrorGeometry: a given line's mode count "
				                             "is zero; leave lineModes empty to derive them" );
		if ( !( options.statusTolerance >= 0.0 && options.statusTolerance < 1.0 ) )
			throw std::invalid_argument( "meq::extractMirrorGeometry: the status threshold delta "
			                             "must be in [ 0, 1 ): a bit is set where a ratio of two "
			                             "field strengths is below 1 - delta" );
		if ( !( psiBoundary != psiInner ) )
			throw std::invalid_argument( "meq::extractMirrorGeometry: psi_inner equals psi_bnd, so "
			                             "there is no span to label lines by" );

		// THE ENDS, and an axial window that holds both.
		double window = options.axialEdge;
		for ( std::optional<MirrorEnd> const *end : { &options.lowerEnd, &options.upperEnd } )
		{
			if ( !end->has_value() )
				continue;
			MirrorEnd const &e = **end;
			bool const isLower = end == &options.lowerEnd;
			bool valid = e.radius.size() >= 2 && e.radius.size() == e.z.size() && e.radius.front() == 0.0;
			for ( std::size_t i = 0; valid && i < e.radius.size(); ++i )
				valid = std::isfinite( e.radius[ i ] ) && std::isfinite( e.z[ i ] )
				        && ( isLower ? e.z[ i ] < 0.0 : e.z[ i ] > 0.0 )
				        && ( i == 0 || e.radius[ i ] > e.radius[ i - 1 ] );
			if ( !valid )
				throw std::invalid_argument( std::string( "meq::extractMirrorGeometry: the " )
				                             + ( isLower ? "lower" : "upper" ) + " end is not a "
				                             "polygon from the axis, R = 0, with R increasing and "
				                             "z on its own side of the midplane" );
			for ( double const z : e.z )
				window = std::max( window, std::abs( z ) );
		}
		ContourTracer tracer( tracerIn );
		tracer.setAxialWindow( window );
		End const lowerEnd{ options.lowerEnd ? &*options.lowerEnd : nullptr, -options.axialEdge };
		End const upperEnd{ options.upperEnd ? &*options.upperEnd : nullptr, options.axialEdge };

		int const quadrature = options.quadraturePoints > 0
			? options.quadraturePoints : mirrorQuadraturePoints( options.polynomialDegree );
		double const span = psiBoundary - psiInner;
		double const slack = 64.0*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() )
		                     *( std::abs( psiInner ) + std::abs( psiBoundary ) );
		auto levelAt = [ & ]( double psiN ) { return psiInner + psiN*span; };
		double const alpha = options.bandEdge;

		// THE MODES OF LINE i: given per line, given for all, or the ladder's.
		auto modesOf = [ & ]( std::size_t i )
		{
			return options.lineModes.empty() ? options.modes : options.lineModes[ i ];
		};
		bool const frozen = !options.lineModes.empty();

		// PHASE 1: every line traced, clipped and fitted. At given labels,
		// each at its own; otherwise the band's two edges first, since the
		// derived line count reads them.
		std::vector<Traced> traced;
		std::size_t count = options.lineLabels.size();
		if ( count > 0 )
		{
			traced.resize( count );
			for ( std::size_t i = 0; i < count; ++i )
				traced[ i ] = traceLine( tracer, levelAt( options.lineLabels[ i ] ),
				                         options.lineLabels[ i ], options, slack, quadrature,
				                         modesOf( i ), frozen,
				                         options.lineSamples.empty() ? nullptr : &options.lineSamples[ i ] );
		}
		else
		{
			count = options.lines;
			Traced const lowEdge = traceLine( tracer, levelAt( alpha ), alpha, options, slack,
			                                  quadrature, modesOf( 0 ), frozen );
			if ( count == 0 )
			{
				Traced const probe = traceLine( tracer, levelAt( 1.0 - alpha ), 1.0 - alpha,
				                                options, slack, quadrature, options.modes );
				double const h = 2.0*std::min( lowEdge.nominalStep, probe.nominalStep );
				double const width = std::abs( probe.seedR - lowEdge.seedR );
				count = static_cast<std::size_t>( options.polynomialDegree + 1 )
				        *static_cast<std::size_t>( std::max( 1.0, std::ceil( width/h ) ) ) + 1;
				if ( !options.lineModes.empty() && options.lineModes.size() != count )
					throw std::invalid_argument( "meq::extractMirrorGeometry: "
						+ std::to_string( options.lineModes.size() ) + " mode counts for "
						+ std::to_string( count ) + " derived lines" );
				traced.resize( count );
				traced.back() = options.lineModes.empty()
					? probe
					: traceLine( tracer, levelAt( 1.0 - alpha ), 1.0 - alpha, options, slack,
					             quadrature, modesOf( count - 1 ), frozen );
			}
			else
			{
				traced.resize( count );
				traced.back() = traceLine( tracer, levelAt( 1.0 - alpha ), 1.0 - alpha, options,
				                           slack, quadrature, modesOf( count - 1 ), frozen );
			}
			traced.front() = lowEdge;
			for ( std::size_t i = 1; i + 1 < count; ++i )
			{
				double const psiN = alpha + ( 1.0 - 2.0*alpha )*static_cast<double>( i )
				                            /static_cast<double>( count - 1 );
				traced[ i ] = traceLine( tracer, levelAt( psiN ), psiN, options, slack, quadrature,
				                         modesOf( i ), frozen );
			}
		}

		MirrorGeometry family;
		family.psiInner = psiInner;
		family.psiBoundary = psiBoundary;
		family.axialEdge = options.axialEdge;
		family.bandEdge = alpha;
		family.statusThreshold = options.statusTolerance;
		{
			Traced const inner = traceLine( tracer, psiInner, 0.0, options, slack, quadrature,
			                                options.innerModes > 0 ? options.innerModes : options.modes,
			                                options.innerModes > 0, &options.innerSamples );
			family.innerVolumeOffset = lineVolume( inner, quadrature, lowerEnd, upperEnd );
			family.innerModes = inner.fit.modes();
			family.innerModesHold = inner.modesHold;
			family.innerSamples = inner.samples;
			family.innerSamplesHold = inner.samplesHold;
		}

		std::size_t nodes = options.nodes;
		if ( nodes == 0 )
		{
			std::size_t modes = 2;
			for ( Traced const &line : traced )
				modes = std::max( modes, line.fit.modes() );
			nodes = 2*modes - 1;
		}
		family.s = mirrorNodes( nodes );
		std::size_t const midplaneNode = ( nodes - 1 )/2;
		// sigma at a node s, on a line whose midplane is sigma_0: each half
		// mapped linearly onto its own part of [ 0, 1 ], the three pinned
		// points exactly.
		auto sigmaAt = [ & ]( Traced const &line, std::size_t j )
		{
			if ( j == 0 )
				return 0.0;
			if ( j == midplaneNode )
				return line.sMidplane;
			if ( j + 1 == nodes )
				return 1.0;
			double const s = family.s[ j ];
			return j < midplaneNode ? line.sMidplane*( 1.0 + s )
			                        : line.sMidplane + s*( 1.0 - line.sMidplane );
		};

		// PHASE 2: every point B is wanted at, every line at once.
		mfem::IntegrationRule const &rule = gauss( quadrature );
		int const g = rule.GetNPoints();
		struct Offsets
		{
			std::size_t panels, nodes, partial, ends;
			std::vector<std::size_t> nodePanel;
		};
		std::vector<Offsets> offsets( count );
		std::vector<double> radius, z;
		auto add = [ & ]( double r, double height )
		{
			radius.push_back( r );
			z.push_back( height );
		};
		for ( std::size_t l = 0; l < count; ++l )
		{
			Traced const &line = traced[ l ];
			Offsets &o = offsets[ l ];
			o.panels = radius.size();
			for ( std::size_t i = 1; i < line.s.size(); ++i )
				for ( int q = 0; q < g; ++q )
				{
					CurvePoint const p = curveAt( line.fit, line.s[ i - 1 ]
					                                        + ( line.s[ i ] - line.s[ i - 1 ] )
					                                          *rule.IntPoint( q ).x );
					add( p.r, p.z );
				}
			o.nodes = radius.size();
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				CurvePoint const p = curveAt( line.fit, sigmaAt( line, j ) );
				add( p.r, p.z );
			}
			o.partial = radius.size();
			o.nodePanel.resize( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = sigmaAt( line, j );
				std::size_t panel = static_cast<std::size_t>(
					std::upper_bound( line.s.begin(), line.s.end(), sigma ) - line.s.begin() );
				panel = std::clamp<std::size_t>( panel, 1, line.s.size() - 1 ) - 1;
				o.nodePanel[ j ] = panel;
				for ( int q = 0; q < g; ++q )
				{
					CurvePoint const p = curveAt( line.fit, line.s[ panel ]
					                                        + ( sigma - line.s[ panel ] )
					                                          *rule.IntPoint( q ).x );
					add( p.r, p.z );
				}
			}
			o.ends = radius.size();
			add( line.seedR, 0.0 );
			add( line.lowR, line.lowZ );
			add( line.highR, line.highZ );
		}
		std::vector<double> bR, bZ;
		field( radius, z, bR, bZ );
		if ( bR.size() != radius.size() || bZ.size() != radius.size() )
			throw std::logic_error( "meq::extractMirrorGeometry: the field returned "
			                        + std::to_string( bR.size() ) + " values for "
			                        + std::to_string( radius.size() ) + " points" );
		for ( std::size_t i = 0; i < radius.size(); ++i )
			if ( !std::isfinite( bR[ i ] ) || !std::isfinite( bZ[ i ] ) )
				throw std::runtime_error( "meq::extractMirrorGeometry: no field at ( "
				                          + number( radius[ i ] ) + ", " + number( z[ i ] )
				                          + " ), which a line passes through" );

		// PHASE 3: each line's quantities.
		double const sign = span > 0.0 ? 1.0 : -1.0;
		family.lines.resize( count );
		for ( std::size_t l = 0; l < count; ++l )
		{
			Traced const &line = traced[ l ];
			Offsets const &o = offsets[ l ];
			MirrorFieldLine &out = family.lines[ l ];
			out.psi = line.level;
			out.normalisedFlux = line.psiN;
			out.rMidplane = line.seedR;
			out.length = line.fit.length;
			out.lengthLower = line.sMidplane*line.fit.length;
			out.lengthUpper = line.fit.length - out.lengthLower;
			out.modes = line.fit.modes();
			out.modesHold = line.modesHold;
			out.tracedPoints = line.points;
			out.samples = line.samples;
			out.samplesHold = line.samplesHold;
			out.sampleElements = line.sampleElements;
			out.lowerEndSegment = line.lowSegment;
			out.upperEndSegment = line.highSegment;
			out.fitDistance = line.fit.worstDistance;
			out.worstResidual = line.worstResidual;

			auto magnitude = [ & ]( std::size_t i ) { return std::hypot( bR[ i ], bZ[ i ] ); };
			// N = grad psi/| grad psi |^2 = ( B_Z, -B_R )/( R B^2 ).
			auto normal = [ & ]( std::size_t i, double &nR, double &nZ )
			{
				double const b2 = bR[ i ]*bR[ i ] + bZ[ i ]*bZ[ i ];
				nR = bZ[ i ]/( radius[ i ]*b2 );
				nZ = -bR[ i ]/( radius[ i ]*b2 );
			};
			// - N . kappa | x_s |, the stretch of arc length per unit s.
			auto stretch = [ & ]( std::size_t i, double s )
			{
				CurvePoint const p = curveAt( line.fit, s );
				double const speed = std::hypot( p.rS, p.zS );
				double const tR = p.rS/speed, tZ = p.zS/speed;
				double const along = p.rSS*tR + p.zSS*tZ;
				double const kR = ( p.rSS - along*tR )/( speed*speed );
				double const kZ = ( p.zSS - along*tZ )/( speed*speed );
				double nR = 0.0, nZ = 0.0;
				normal( i, nR, nZ );
				return -( nR*kR + nZ*kZ )*speed;
			};

			// The panels: V', the line's volume, E at each panel's end, and
			// the samples B's fit is made from.
			std::size_t const panels = line.s.size() - 1;
			std::vector<double> stretchAt( panels + 1, 0.0 );
			std::vector<double> fitS, fitB;
			double inverseField = 0.0, volume = 0.0;
			double rMax = -std::numeric_limits<double>::infinity();
			double rMin = std::numeric_limits<double>::infinity();
			double sMax = 0.0, sMin = 0.0;
			for ( std::size_t i = 0; i < panels; ++i )
			{
				double const width = line.s[ i + 1 ] - line.s[ i ];
				double e = 0.0;
				for ( int q = 0; q < g; ++q )
				{
					std::size_t const at = o.panels + i*static_cast<std::size_t>( g )
					                       + static_cast<std::size_t>( q );
					double const s = line.s[ i ] + width*rule.IntPoint( q ).x;
					double const w = rule.IntPoint( q ).weight*width;
					CurvePoint const p = curveAt( line.fit, s );
					double const b = magnitude( at );
					inverseField += w*std::hypot( p.rS, p.zS )/b;
					volume += w*p.r*p.r*p.zS;
					e += w*stretch( at, s );
					fitS.push_back( s );
					fitB.push_back( b );
					if ( p.r > rMax )
					{
						rMax = p.r;
						sMax = s;
					}
					if ( p.r < rMin )
					{
						rMin = p.r;
						sMin = s;
					}
				}
				stretchAt[ i + 1 ] = stretchAt[ i ] + e;
			}
			out.vPrime = sign*2.0*pi*inverseField;
			out.volume = pi*( volume + endCaps( line, lowerEnd, upperEnd ) ) - family.innerVolumeOffset;

			// R_max and R_min: the ends, and Newton on R_s = 0 from the best
			// panel point.
			auto refine = [ & ]( double s, double best, bool largest )
			{
				for ( double const end : { 0.0, 1.0 } )
				{
					double const r = curveAt( line.fit, end ).r;
					if ( largest ? r > best : r < best )
						best = r;
				}
				for ( int iteration = 0; iteration < 30; ++iteration )
				{
					CurvePoint const p = curveAt( line.fit, s );
					if ( !( p.rSS != 0.0 ) )
						break;
					double const next = s - p.rS/p.rSS;
					if ( !( next > 0.0 && next < 1.0 ) )
						break;
					double const moved = std::abs( next - s );
					s = next;
					if ( moved <= 4.0*std::numeric_limits<double>::epsilon() )
						break;
				}
				double const r = curveAt( line.fit, s ).r;
				return largest ? std::max( best, r ) : std::min( best, r );
			};
			out.rMax = refine( sMax, rMax, true );
			out.rMin = refine( sMin, rMin, false );

			// The midplane and the throats.
			out.bMidplane = magnitude( o.ends );
			out.bThroatLower = magnitude( o.ends + 1 );
			out.bThroatUpper = magnitude( o.ends + 2 );
			out.ratioLower = out.bThroatLower/out.bMidplane;
			out.ratioUpper = out.bThroatUpper/out.bMidplane;

			// The nodes: R, Z, B, and dR/dV at fixed s. E at every node first,
			// since the midplane node's is in both halves' slide.
			std::vector<double> stretchAtNode( nodes, 0.0 );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const sigma = sigmaAt( line, j );
				std::size_t const panel = o.nodePanel[ j ];
				double e = stretchAt[ panel ];
				double const width = sigma - line.s[ panel ];
				for ( int q = 0; q < g; ++q )
				{
					std::size_t const at = o.partial + j*static_cast<std::size_t>( g )
					                       + static_cast<std::size_t>( q );
					e += rule.IntPoint( q ).weight*width
					     *stretch( at, line.s[ panel ] + width*rule.IntPoint( q ).x );
				}
				stretchAtNode[ j ] = e;
			}
			// c_e = - ( N . n )/( t . n ) at each pinned point, n the normal of
			// the curve it is pinned to, ( - g', 1 ): the throats from B at the
			// clipped ends on their ends, the midplane from B at the rooted
			// crossing on z = 0, each with the fit's tangent there. On a plane
			// end this is - N_z/t_z.
			auto pin = [ & ]( std::size_t at, double sigma, double endSlope )
			{
				double nR = 0.0, nZ = 0.0;
				normal( at, nR, nZ );
				CurvePoint const p = curveAt( line.fit, sigma );
				double const normalR = -endSlope;
				return -( nR*normalR + nZ )*std::hypot( p.rS, p.zS )/( p.rS*normalR + p.zS );
			};
			double const c0 = pin( o.ends + 1, 0.0, line.lowSlope );
			double const cM = pin( o.ends, line.sMidplane, 0.0 );
			double const cL = pin( o.ends + 2, 1.0, line.highSlope );
			double const eM = stretchAtNode[ midplaneNode ];
			double const eL = stretchAt.back();
			out.radius.resize( nodes );
			out.z.resize( nodes );
			out.field.resize( nodes );
			out.dRdV.resize( nodes );
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				double const s = family.s[ j ];
				double const e = stretchAtNode[ j ];
				std::size_t const at = o.nodes + j;
				CurvePoint const p = curveAt( line.fit, sigmaAt( line, j ) );
				double const speed = std::hypot( p.rS, p.zS );
				double nR = 0.0, nZ = 0.0;
				normal( at, nR, nZ );
				double const c = j <= midplaneNode
					? c0 - e + ( 1.0 + s )*( eM + cM - c0 )
					: cM - ( e - eM ) + s*( eL - eM + cL - cM );
				out.radius[ j ] = p.r;
				out.z[ j ] = p.z;
				out.field[ j ] = magnitude( at );
				out.dRdV[ j ] = ( nR + c*p.rS/speed )/out.vPrime;
			}

			// THE STATUS, off B's fit at the line's own mode count.
			std::vector<double> const coefficients = chebyshevFit( fitS, fitB, out.modes );
			double residual = 0.0;
			std::vector<double> smooth( fitS.size() );
			for ( std::size_t i = 0; i < fitS.size(); ++i )
			{
				smooth[ i ] = chebyshevValue( coefficients, fitS[ i ] );
				residual = std::max( residual, std::abs( smooth[ i ] - fitB[ i ] ) );
			}
			out.fieldFitResidual = residual;
			// delta_line: the caller's delta, floored at the fit's resolution.
			out.statusTolerance = std::max( options.statusTolerance, residual/out.bMidplane );
			double const below = 1.0 - out.statusTolerance;
			double const atMidplane = chebyshevValue( coefficients, line.sMidplane );
			double const atLower = chebyshevValue( coefficients, 0.0 );
			double const atUpper = chebyshevValue( coefficients, 1.0 );
			double least = std::min( { atLower, atUpper, atMidplane } );
			double mostLower = std::max( atLower, atMidplane );
			double mostUpper = std::max( atUpper, atMidplane );
			for ( std::size_t i = 0; i < fitS.size(); ++i )
			{
				least = std::min( least, smooth[ i ] );
				if ( fitS[ i ] <= line.sMidplane )
					mostLower = std::max( mostLower, smooth[ i ] );
				else
					mostUpper = std::max( mostUpper, smooth[ i ] );
			}
			out.status = 0;
			if ( least < below*atMidplane )
				out.status |= MirrorMinimumOffMidplane;
			if ( atLower < below*mostLower || atUpper < below*mostUpper )
				out.status |= MirrorMaximumOffThroat;
		}
		return family;
	}
}
