#ifndef MEQ_TESTS_TWOLABELEDGE_HPP
#define MEQ_TESTS_TWOLABELEDGE_HPP

/*
 * A MANUFACTURED EQUILIBRIUM WHOSE SOURCE JUMPS AT TWO LABELS: a mirror's box
 * support (EDGE-NEWTON-PLAN.md section 1.9, CE-8) with everything else about a
 * mirror removed.
 *
 * A box's plasma lies between two flux surfaces, psi_bnd and psi_inner, and at
 * j = 0 the source jumps at both. Take the circular level-set function of
 * MovingPlasmaEdge (tests/analytic/PlasmaEdge.hpp),
 *
 *     phi( R, z ) = a_o^2 - ( R - R_0 )^2 - ( z - z_0 )^2 ,
 *
 * and an annulus a_i < r < a_o, i.e. 0 < phi < T with T = a_o^2 - a_i^2. The
 * exact solution is
 *
 *     psi = phi + c G( phi )  on the annulus,  psi = phi elsewhere,
 *     G( t ) = t^m ( T - t )^m ,  m = j + 2 ,
 *
 * so G and its first m - 1 derivatives vanish at both t = 0 and t = T: psi is
 * C^( m-1 ), and F = -Delta* psi vanishes at each label to order j. Since
 * G( 0 ) = G( T ) = 0 the labels are psi_bnd = 0 on r = a_o and psi_inner = T
 * on r = a_i, and psi is monotone in phi on the annulus where 1 + c G' > 0
 * (the constructor sets c from that margin), so
 *
 *     { 0 < psi < T } = { 0 < phi < T }
 *
 * IDENTICALLY: the support is read off the solution, at both labels, and
 * nothing tells the solver where either edge is.
 *
 * F OUTSIDE THE ANNULUS IS ONE FUNCTION OF POSITION on both sides, -Delta* phi
 * = 4 - 2( R - R_0 )/R, because G vanishes there: the core r < a_i and the
 * exterior r > a_o see the same background, which is what lets
 * NormalisedSource::fOutsidePlasma( R, z ) carry it. Inside,
 *
 *     F_in = b( R )( 1 + c G'( t ) ) - 4 c G''( t )( a_o^2 - t ),   b = -Delta* phi,
 *
 * t = phi recovered from psi by inverting t + c G( t ) = psi, since
 * |grad phi|^2 = 4( a_o^2 - phi ). The jumps at j = 0, G'' = 2 T^2 at both ends:
 *
 *     [F]_bnd   = -8 c T^2 a_o^2 ,      [F]_inner = -8 c T^2 a_i^2 .
 *
 * AND IT CHECKS ITS OWN TRANSCRIPTION: deltaStarFD() against -F away from both
 * labels (TwoLabelEdgeFixture in MirrorBoxCutRule).
 */

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace meq
{
namespace analytic
{

class TwoLabelEdge
{
	public:
		/// @param vanishingOrderIn  j at both labels; 0 jumps.
		/// @param marginIn          c max|G'|, in ( 0, 1 ): how far the plasma
		///                          term bends psi against phi; it keeps psi
		///                          monotone in phi. And it sets the reaction:
		///                          at 0.5 dF/dpsi reaches about 2.5e3, past the
		///                          annulus's own first eigenvalue, and the
		///                          bordered solve crawls from the exact
		///                          solution even on the fixed rule at j = 1;
		///                          0.02 solves in four full steps.
		TwoLabelEdge( int vanishingOrderIn, double centreRIn = 1.01, double centreZIn = 0.013,
		              double outerRadiusIn = 0.3, double innerRadiusIn = 0.15, double marginIn = 0.02 )
			: jOrder( vanishingOrderIn ), mOrder( vanishingOrderIn + 2 ), centreR( centreRIn ),
			  centreZ( centreZIn ), outerRadius( outerRadiusIn ), innerRadius( innerRadiusIn )
		{
			if ( vanishingOrderIn < 0 )
				throw std::invalid_argument( "meq::analytic::TwoLabelEdge: the vanishing order must be non-negative" );
			if ( !( innerRadiusIn > 0.0 && innerRadiusIn < outerRadiusIn ) )
				throw std::invalid_argument( "meq::analytic::TwoLabelEdge: the annulus needs 0 < a_i < a_o" );
			if ( !( marginIn > 0.0 && marginIn < 1.0 ) )
				throw std::invalid_argument( "meq::analytic::TwoLabelEdge: the margin c max|G'| must lie in ( 0, 1 )" );
			span = outerRadius*outerRadius - innerRadius*innerRadius;
			double largest = 0.0;
			for ( int i = 0; i <= 4000; ++i )
				largest = std::max( largest, std::abs( dG( span*i/4000.0, 1 ) ) );
			amplitude = marginIn/largest;
		}

		double levelSet( double radius, double z ) const
		{
			double const dr = radius - centreR, dz = z - centreZ;
			return outerRadius*outerRadius - dr*dr - dz*dz;
		}

		/// T, psi_inner; psi_bnd is zero.
		double innerLabel() const { return span; }

		double psi( double radius, double z ) const
		{
			double const t = levelSet( radius, z );
			return t + ( t > 0.0 && t < span ? amplitude*dG( t, 0 ) : 0.0 );
		}

		/// q = grad psi/R, the convention of MovingPlasmaEdge::flux().
		void flux( double radius, double z, double &qR, double &qZ ) const
		{
			double const t = levelSet( radius, z );
			double const dr = radius - centreR, dz = z - centreZ;
			double const scale = 1.0 + ( t > 0.0 && t < span ? amplitude*dG( t, 1 ) : 0.0 );
			qR = scale*( -2.0*dr )/radius;
			qZ = scale*( -2.0*dz )/radius;
		}

		/// -Delta* phi: F on both sides of the annulus.
		double outside( double radius ) const
		{
			return 4.0 - 2.0*( radius - centreR )/radius;
		}

		/// phi from psi on the annulus: the root of t + c G( t ) = psi, by a
		/// safeguarded Newton from t = psi. The polynomial's own continuation
		/// a hair outside [ 0, T ], where the cut rule's points can sit.
		double supportVariable( double psiValue ) const
		{
			double t = psiValue;
			for ( int i = 0; i < 100; ++i )
			{
				double const g = t + amplitude*dG( t, 0 ) - psiValue;
				double const gp = 1.0 + amplitude*dG( t, 1 );
				if ( !( gp > 0.0 ) )
					break;
				double const next = t - g/gp;
				if ( std::abs( next - t ) <= 1.0e-16*std::max( std::abs( next ), span ) )
					return next;
				t = next;
			}
			return t;
		}

		/// F inside the annulus, at psi with no gate.
		double inside( double radius, double psiValue ) const
		{
			double const t = supportVariable( psiValue );
			return outside( radius )*( 1.0 + amplitude*dG( t, 1 ) )
			       - 4.0*amplitude*dG( t, 2 )*( outerRadius*outerRadius - t );
		}

		/// dF_in/dpsi.
		double insideSlope( double radius, double psiValue ) const
		{
			double const t = supportVariable( psiValue );
			double const dFdt = outside( radius )*amplitude*dG( t, 2 )
			                    - 4.0*amplitude*( dG( t, 3 )*( outerRadius*outerRadius - t ) - dG( t, 2 ) );
			return dFdt/( 1.0 + amplitude*dG( t, 1 ) );
		}

		/// d2F_in/dpsi2: insideSlope()'s dF/dt over dpsi/dt = 1 + c G'
		/// differentiated once more in psi.
		double insideCurvature( double radius, double psiValue ) const
		{
			double const t = supportVariable( psiValue );
			double const a2 = outerRadius*outerRadius;
			double const dFdt = outside( radius )*amplitude*dG( t, 2 )
			                    - 4.0*amplitude*( dG( t, 3 )*( a2 - t ) - dG( t, 2 ) );
			double const d2Fdt2 = outside( radius )*amplitude*dG( t, 3 )
			                      - 4.0*amplitude*( dG( t, 4 )*( a2 - t ) - 2.0*dG( t, 3 ) );
			double const g = 1.0 + amplitude*dG( t, 1 );
			return ( d2Fdt2*g - dFdt*amplitude*dG( t, 2 ) )/( g*g*g );
		}

		/// d outside/dR, and d inside/dR at fixed psi: inside has R only
		/// through outside's factor, and neither has z.
		double outsideSlope( double radius ) const
		{
			return -2.0*centreR/( radius*radius );
		}
		double insideRadialSlope( double radius, double psiValue ) const
		{
			double const t = supportVariable( psiValue );
			return outsideSlope( radius )*( 1.0 + amplitude*dG( t, 1 ) );
		}
		/// d( insideSlope() )/dR at fixed psi: dF/dt reads R only through
		/// outside()'s factor of c G''.
		double insideSlopeRadialSlope( double radius, double psiValue ) const
		{
			double const t = supportVariable( psiValue );
			return outsideSlope( radius )*amplitude*dG( t, 2 )/( 1.0 + amplitude*dG( t, 1 ) );
		}

		/// [F] at psi_bnd and at psi_inner.
		double outerJump( double radius ) const { return inside( radius, 0.0 ) - outside( radius ); }
		double innerJump( double radius ) const { return inside( radius, span ) - outside( radius ); }

		/// F( R, z ) of the exact solution: the gate is the annulus.
		double f( double radius, double z ) const
		{
			double const t = levelSet( radius, z );
			return t > 0.0 && t < span ? inside( radius, psi( radius, z ) ) : outside( radius );
		}

		/// Delta* psi by Richardson-extrapolated central differences, valid
		/// at least @a margin from both labels.
		double deltaStarFD( double radius, double z, double h = 1.0e-3 ) const
		{
			auto raw = [ & ]( double step )
			{
				double const dRR = ( psi( radius + step, z ) - 2.0*psi( radius, z ) + psi( radius - step, z ) )/( step*step );
				double const dZZ = ( psi( radius, z + step ) - 2.0*psi( radius, z ) + psi( radius, z - step ) )/( step*step );
				double const dR = ( psi( radius + step, z ) - psi( radius - step, z ) )/( 2.0*step );
				return dRR - dR/radius + dZZ;
			};
			return ( 4.0*raw( 0.5*h ) - raw( h ) )/3.0;
		}

		bool awayFromLabels( double radius, double z, double margin ) const
		{
			double const r = std::hypot( radius - centreR, z - centreZ );
			return std::abs( r - outerRadius ) > margin && std::abs( r - innerRadius ) > margin;
		}

		int vanishingOrder() const { return jOrder; }
		double centre( int component ) const { return component == 0 ? centreR : centreZ; }
		double outer() const { return outerRadius; }
		double inner() const { return innerRadius; }
		double coefficient() const { return amplitude; }

	private:
		/// The n-th derivative of G( t ) = t^m ( T - t )^m, n = 0 ... 3, as
		/// the polynomial it is everywhere.
		double dG( double t, int n ) const
		{
			auto power = []( double x, int e ) { return e < 0 ? 0.0 : std::pow( x, e ); };
			double const m = mOrder;
			double const u = span - t;
			// A^( a ) and B^( b ), A = t^m, B = u^m.
			auto a = [ & ]( int k )
			{
				double c = 1.0;
				for ( int i = 0; i < k; ++i )
					c *= m - i;
				return c*power( t, mOrder - k );
			};
			auto b = [ & ]( int k )
			{
				double c = 1.0;
				for ( int i = 0; i < k; ++i )
					c *= -( m - i );
				return c*power( u, mOrder - k );
			};
			double const binomial[ 5 ][ 5 ] = { { 1, 0, 0, 0, 0 }, { 1, 1, 0, 0, 0 }, { 1, 2, 1, 0, 0 },
			                                    { 1, 3, 3, 1, 0 }, { 1, 4, 6, 4, 1 } };
			double sum = 0.0;
			for ( int k = 0; k <= n; ++k )
				sum += binomial[ n ][ k ]*a( n - k )*b( k );
			return sum;
		}

		int jOrder, mOrder;
		double centreR, centreZ, outerRadius, innerRadius;
		double span = 0.0;
		double amplitude = 0.0;
};

}
}

#endif
