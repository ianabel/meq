#ifndef MEQ_SAFETY_FACTOR_SHAPE_KERNEL_HPP
#define MEQ_SAFETY_FACTOR_SHAPE_KERNEL_HPP

#include "mfem.hpp"

/*
 * THE SHAPE DERIVATIVE'S PER-NODE ARITHMETIC, ONCE, FOR THE HOST LOOP AND THE
 * KERNEL (SafetyFactorShape.cpp, SafetyFactorShapeDevice.cpp).
 *
 * One ( surface i, direction j ) entry of d( q/g )/du is a sum over the
 * surface's nodes of each node's df, in node order, in double:
 *
 *     da  = ( dc_i - dpsi - grad psi . dO_j )/( grad psi . u ),
 *     dx  = dO_j + da u,
 *     d( u . Q ) = u . ( dQ + ( grad Q ) dx ),
 *     df  = f ( da/a - d( u . Q )/( u . Q ) - 2 dR/R ),
 *
 * divided by the surface's node count. The host loop calls shapeEntry() for
 * every pair and the kernel calls it once per thread, so the two are the same
 * operations in the same order: equal to the bit under `debug`.
 */

namespace meq
{

	/// Where each of a node's twelve base values sits in ShapeView::node.
	enum ShapeNodeValue
	{
		ShapeA = 0,      ///< the ray root's distance from the origin
		ShapeR,          ///< the node's R
		ShapeCosine,     ///< u's R component
		ShapeSine,       ///< u's z component
		ShapeF,          ///< a/( | u . Q | R^2 )
		ShapeGradAlong,  ///< grad psi . u
		ShapeFluxAlong,  ///< u . Q
		ShapePsiR,
		ShapePsiZ,
		ShapeQRR,        ///< d Q_R/d R
		ShapeQRZ,        ///< d Q_R/d z
		ShapeQZR,
		ShapeQZZ,
		ShapeNodeValues  ///< the count
	};

	/// Everything shapeEntry() reads, as raw pointers to wherever the data
	/// lives -- host or device.
	struct ShapeView
	{
		double const *node;          ///< ShapeNodeValues per node
		int const *gathered;         ///< per node: its row in `tangent`, or -1
		int const *band;             ///< per node: its row in `bandTangent`, or -1
		int const *surfaceStart;     ///< m + 1: each surface's first node
		double const *surfaceFlux;   ///< m: each surface's Psi_N
		double const *direction;     ///< 4 per direction: dpsi_ax, dpsi_bnd, dO_R, dO_z
		mfem::real_t const *tangent; ///< 3 per ( direction, gathered row ), direction-major
		double const *bandTangent;   ///< 3 per ( direction, band row ), direction-major
		int m;                       ///< surfaces, and directions
		int interior;                ///< gathered rows per direction
		int bands;                   ///< band rows per direction
	};

	/// The ( @a i, @a j ) entry of d( q/g )/du.
	MFEM_HOST_DEVICE inline double shapeEntry( ShapeView const &v, int i, int j )
	{
		double const *d = v.direction + 4*j;
		double const normalised = v.surfaceFlux[ i ];
		double const dLevel = ( 1.0 - normalised )*d[ 0 ] + normalised*d[ 1 ];
		double sum = 0.0;
		int const first = v.surfaceStart[ i ];
		int const last = v.surfaceStart[ i + 1 ];
		for ( int n = first; n < last; ++n )
		{
			double const *b = v.node + ShapeNodeValues*n;
			double dPsi = 0.0, dQR = 0.0, dQZ = 0.0;
			if ( v.gathered[ n ] >= 0 )
			{
				mfem::real_t const *row = v.tangent + 3*( j*v.interior + v.gathered[ n ] );
				dPsi = row[ 0 ];
				dQR = row[ 1 ];
				dQZ = row[ 2 ];
			}
			else
			{
				double const *row = v.bandTangent + 3*( j*v.bands + v.band[ n ] );
				dPsi = row[ 0 ];
				dQR = row[ 1 ];
				dQZ = row[ 2 ];
			}
			double const dA = ( dLevel - dPsi - b[ ShapePsiR ]*d[ 2 ] - b[ ShapePsiZ ]*d[ 3 ] )/b[ ShapeGradAlong ];
			double const dR = d[ 2 ] + dA*b[ ShapeCosine ];
			double const dZ = d[ 3 ] + dA*b[ ShapeSine ];
			double const dFluxAlong = b[ ShapeCosine ]*( dQR + b[ ShapeQRR ]*dR + b[ ShapeQRZ ]*dZ )
			                          + b[ ShapeSine ]*( dQZ + b[ ShapeQZR ]*dR + b[ ShapeQZZ ]*dZ );
			sum += b[ ShapeF ]*( dA/b[ ShapeA ] - dFluxAlong/b[ ShapeFluxAlong ] - 2.0*dR/b[ ShapeR ] );
		}
		return sum/static_cast<double>( last - first );
	}

	/**
	 * Every ( i, j ) entry into @a out ( m x m, row-major ) by a kernel over
	 * the pairs, reading @a view's pointers on the device. False where it
	 * cannot run: no Device, or a build whose device files are host stubs.
	 */
	bool shapeEntriesOnDevice( ShapeView const &view, double *out );

}

#endif
