#ifndef MEQ_TESTS_BORDERED_EDGE_SOURCE_HPP
#define MEQ_TESTS_BORDERED_EDGE_SOURCE_HPP

// meq::analytic::MovingPlasmaEdge as a bordered, confined source: what
// CutBorderJacobian's bordered Newton and PlasmaEdgeConvergence's
// prescribed-current study solve on the cut rule.

#include <cmath>
#include <vector>

#include "analytic/PlasmaEdge.hpp"
#include "meq/Source.hpp"

namespace meq
{
namespace tests
{

/**
 * MovingPlasmaEdge AS A BORDERED SOURCE: the plasma { psi > psi_b }
 * of its own solution, the plasma term F_in - b scaled by the current
 * scale and the background b not, as a coil term is
 * (meq::CoilAugmentedNormalisedSource). F reads psi and not the labels,
 * so its normalisation derivatives are zero and analytic; only the edge
 * moves with psi_bnd. The exact solution is the root at scale one with
 * psi_bnd = 0, which the bordered solve reaches with psi_bnd read on the
 * edge.
 *
 * THE BACKGROUND b IS F_out EVERYWHERE BY DEFAULT, AND THEN THE PLASMA TERM
 * CARRIES NO NET CURRENT. F_in - F_out is -Delta*( c phi^m ), m >= 2, whose
 * flux through the edge phi = 0 vanishes, so int_{Omega_p} ( F_in - F_out )/R
 * is zero whatever c and j: a prescribed current of what the exact solution
 * delivers is a target of zero, the scale's own column dI/dlambda = I/lambda
 * vanishes with it, and the scale is decided only at second order (M-441).
 * With @a carriedRadius > 0 the background is withdrawn from a disc of that
 * radius about the centre, b = F_out ( 1 - w ), w = ( 1 - rho^2/r0^2 )^8 for
 * rho < r0 and zero beyond: smooth (C^7), unchanged at the edge so long as
 * r0 is inside it, and the plasma term then carries int F_out w/R of
 * current. The exact solution, the jump [F] and the edge are the same.
 */
class BorderedEdgeSource : public meq::NormalisedSource
{
	public:
		explicit BorderedEdgeSource( meq::analytic::MovingPlasmaEdge const &eqIn, double carriedRadiusIn = 0.0,
		                             double centreRIn = 1.0, double centreZIn = 0.0 )
			: eq( eqIn ), carriedRadius( carriedRadiusIn ), centreR( centreRIn ), centreZ( centreZIn )
		{
			setPlasmaSupport( true );
		}
		/// The carried disc's radius r0; zero is none.
		double carriedDiscRadius() const
		{
			return carriedRadius;
		}
		/// b( R, z ), the background: F_out less what the plasma carries.
		double background( double radius, double z ) const
		{
			double weight = 0.0;
			if ( carriedRadius > 0.0 )
			{
				double const dr = radius - centreR, dz = z - centreZ;
				double const t = 1.0 - ( dr*dr + dz*dz )/( carriedRadius*carriedRadius );
				if ( t > 0.0 )
					weight = std::pow( t, 8 );
			}
			return eq.outside( radius )*( 1.0 - weight );
		}
		/// background()'s slopes in R and z.
		void backgroundSlopes( double radius, double z, double &dR, double &dZ ) const
		{
			double weight = 0.0, weightR = 0.0, weightZ = 0.0;
			if ( carriedRadius > 0.0 )
			{
				double const dr = radius - centreR, dz = z - centreZ;
				double const r2 = carriedRadius*carriedRadius;
				double const t = 1.0 - ( dr*dr + dz*dz )/r2;
				if ( t > 0.0 )
				{
					weight = std::pow( t, 8 );
					double const dWeight = 8.0*std::pow( t, 7 );
					weightR = dWeight*( -2.0*dr/r2 );
					weightZ = dWeight*( -2.0*dz/r2 );
				}
			}
			double const out = eq.outside( radius );
			dR = eq.outsideSlope( radius )*( 1.0 - weight ) - out*weightR;
			dZ = -out*weightZ;
		}
		double f( double radius, double z, double psi ) const override
		{
			return background( radius, z ) + ( insidePlasma( radius, z, psi ) ? scaledFInsidePlasma( radius, z, psi ) : 0.0 );
		}
		double dFdPsi( double radius, double z, double psi ) const override
		{
			return insidePlasma( radius, z, psi ) ? scaledDFdPsiInsidePlasma( radius, z, psi ) : 0.0;
		}
		double fOutsidePlasma( double radius, double z ) const override
		{
			return background( radius, z );
		}
		bool admitsCutEdge() const override
		{
			return true;
		}
		double fInsidePlasma( double radius, double z, double psi ) const override
		{
			return background( radius, z ) + scaledFInsidePlasma( radius, z, psi );
		}
		double dFdPsiInsidePlasma( double radius, double z, double psi ) const override
		{
			return scaledDFdPsiInsidePlasma( radius, z, psi );
		}
		double scaledF( double radius, double z, double psi ) const override
		{
			return insidePlasma( radius, z, psi ) ? scaledFInsidePlasma( radius, z, psi ) : 0.0;
		}
		double scaledDFdPsi( double radius, double z, double psi ) const override
		{
			return dFdPsi( radius, z, psi );
		}
		double scaledFInsidePlasma( double radius, double z, double psi ) const override
		{
			return currentScale()*( eq.inside( radius, z, psi ) - background( radius, z ) );
		}
		double scaledDFdPsiInsidePlasma( double radius, double z, double psi ) const override
		{
			return currentScale()*eq.insideSlope( radius, z, psi );
		}
		void scaledFInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
		                                double &dFdZ ) const override
		{
			double dR = 0.0, dZ = 0.0;
			backgroundSlopes( radius, z, dR, dZ );
			dFdR = currentScale()*( eq.insideRadialSlope( radius, z, psi ) - dR );
			dFdZ = -currentScale()*dZ;
		}
		void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR, double &dFdZ ) const override
		{
			double dR = 0.0, dZ = 0.0;
			backgroundSlopes( radius, z, dR, dZ );
			scaledFInsidePlasmaSlopes( radius, z, psi, dFdR, dFdZ );
			dFdR += dR;
			dFdZ += dZ;
		}
		void fOutsidePlasmaSlopes( double radius, double z, double &dFdR, double &dFdZ ) const override
		{
			backgroundSlopes( radius, z, dFdR, dFdZ );
		}
		double edgeJump( double radius, double z ) const override
		{
			return scaledFInsidePlasma( radius, z, boundaryNormalisation() );
		}
		bool normalisationDerivatives( double, double, double, double &dFdAxis, double &dFdBoundary ) const override
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
			return true;
		}
		void normalisationDerivativesInsidePlasma( double, double, double, double &dFdAxis,
		                                           double &dFdBoundary ) const override
		{
			dFdAxis = 0.0;
			dFdBoundary = 0.0;
		}
		void setNormalisation( double psiAxis, double psiBoundary ) override
		{
			axis = psiAxis;
			boundary = psiBoundary;
		}
		using meq::NormalisedSource::setNormalisation;
		double normalisation() const override
		{
			return axis;
		}
		double boundaryNormalisation() const override
		{
			return boundary;
		}

	private:
		meq::analytic::MovingPlasmaEdge eq;
		double carriedRadius;
		double centreR, centreZ;
		double axis = 1.0;
		double boundary = 0.0;
};

/**
 * THE CURRENT THE EXACT SOLUTION DELIVERS: int_{Omega_p} ( F_in( psi ) - b )/R
 * over the disc { phi > 0 }, the current row's integrand at scale one. In
 * polar coordinates about the disc's centre, Gauss-Legendre in the radius
 * and the trapezoid in the angle: the integrand is analytic on the closed
 * disc, the radius split at the carried disc's rim, so both converge
 * geometrically and the counts below reach the working precision's
 * round-off.
 */
inline double deliveredCurrent( meq::analytic::MovingPlasmaEdge const &eq, BorderedEdgeSource const &source,
                                double centreR = 1.0, double centreZ = 0.0, int radial = 48, int angular = 256 )
{
	// Gauss-Legendre on [ -1, 1 ] by Newton on P_n from Chebyshev guesses.
	std::vector< double > nodes( static_cast< std::size_t >( radial ) );
	std::vector< double > weights( nodes.size() );
	for ( int i = 0; i < radial; ++i )
	{
		double x = std::cos( M_PI*( i + 0.75 )/( radial + 0.5 ) );
		double derivative = 1.0;
		for ( int iteration = 0; iteration < 100; ++iteration )
		{
			double p0 = 1.0, p1 = x;
			for ( int n = 2; n <= radial; ++n )
			{
				double const p2 = ( ( 2.0*n - 1.0 )*x*p1 - ( n - 1.0 )*p0 )/n;
				p0 = p1;
				p1 = p2;
			}
			derivative = radial*( x*p1 - p0 )/( x*x - 1.0 );
			double const dx = p1/derivative;
			x -= dx;
			if ( std::abs( dx ) < 1.0e-16 )
				break;
		}
		nodes[ static_cast< std::size_t >( i ) ] = x;
		weights[ static_cast< std::size_t >( i ) ] = 2.0/( ( 1.0 - x*x )*derivative*derivative );
	}
	// Split at the carried disc's rim, where b has its C^7 seam, so that each
	// piece is analytic and the radial rule converges geometrically.
	double const a = eq.edgeRadius();
	std::vector< double > breaks = { 0.0 };
	if ( source.carriedDiscRadius() > 0.0 && source.carriedDiscRadius() < a )
		breaks.push_back( source.carriedDiscRadius() );
	breaks.push_back( a );
	double total = 0.0;
	for ( std::size_t piece = 0; piece + 1 < breaks.size(); ++piece )
	{
		double const low = breaks[ piece ];
		double const high = breaks[ piece + 1 ];
		for ( std::size_t i = 0; i < nodes.size(); ++i )
		{
			double const r = low + 0.5*( high - low )*( nodes[ i ] + 1.0 );
			double ring = 0.0;
			for ( int j = 0; j < angular; ++j )
			{
				double const theta = 2.0*M_PI*j/angular;
				double const radius = centreR + r*std::cos( theta );
				double const z = centreZ + r*std::sin( theta );
				double const psi = eq.psi( radius, z );
				ring += ( eq.inside( radius, z, psi ) - source.background( radius, z ) )/radius;
			}
			total += 0.5*( high - low )*weights[ i ]*r*ring*2.0*M_PI/angular;
		}
	}
	return total;
}

}
}

#endif
