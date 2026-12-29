#ifndef MEQ_DEVICECONDUCTORS_HPP
#define MEQ_DEVICECONDUCTORS_HPP

#include "mfem.hpp"

#include <cmath>

/**
 * THE CONDUCTORS' POLOIDAL FIELD AT A POINT, ON THE DEVICE
 * (ADAPTIVE-SESSION-PLAN.md AS-5).
 *
 * meq::ConductorField::poloidalField() in the host's expressions and order:
 * the filaments' grad psi summed in the order they were added, then the
 * rectangles' (meq::CoilSet::gradPsi()), each rectangle's cross-section
 * quadrature split at the field point as crossSectionGradient() splits it,
 * then q = grad psi/R and B = ( -q_z, q_R ). It exists for the points no
 * cache holds: CS-C caches psi_c at the potential dofs and the fixed rules'
 * points and q_c at the flux nodes, and the cut rule's surface points move
 * with the state, so the label indicator L1 reads the field where nothing
 * was precomputed.
 *
 * CARLSON'S R_F AND R_D ARE BOOST'S ALGORITHMS TRANSCRIBED, NOT CALLED.
 * Boost.Math 1.90 marks them GPU-enabled, but under nvcc it compiles them
 * with BOOST_MATH_NO_EXCEPTIONS, so the same template would be instantiated
 * two ways in one program, an ODR hazard with no symptom. The kernels need
 * only R_F( 0, y, 1 ) and R_D( 0, y, 1 ), 0 < y <= 1, which Boost evaluates
 * on its AGM branches (after its argument swaps); those branches are what is
 * transcribed here, operation for operation, and DeviceConductorTests holds
 * them to Boost's values over the arguments the coils produce.
 *
 * Plain data and MFEM_HOST_DEVICE functions; meq::DeviceConductorField
 * builds and uploads the view.
 */
namespace meq
{
	class ConductorField;

	/// One filament: its ring's radius and height, and mu0 times its current.
	struct DeviceFilament
	{
		double radius;
		double height;
		double current;  ///< the current; mu0 is the view's
	};

	/// One rectangle carrying a uniform current density.
	struct DeviceRectangle
	{
		double minRadius;
		double maxRadius;
		double zMin;
		double zMax;
		double density;  ///< the current density; mu0 is the view's
	};

	/// The conductors, as a kernel captures them. Device pointers.
	struct ConductorFieldView
	{
		DeviceFilament const *filaments;
		int filamentCount;
		DeviceRectangle const *rectangles;
		int rectangleCount;
		double const *abscissa;  ///< the rectangles' Gauss-Legendre rule on [ -1, 1 ]
		double const *weight;
		int order;
		double filamentMu0;      ///< meq::ConductorField::mu0()
		double rectangleMu0;     ///< meq::CoilSet::mu0()
	};

	constexpr double deviceConductorPi = 3.14159265358979323846;

	/// Boost's tools::root_epsilon< double >(), 2^-26: the AGM's stopping scale.
	constexpr double deviceAgmRootEpsilon = 1.4901161193847656e-08;

	/**
	 * R_F( 0, y, 1 ), 0 < y <= 1, as boost::math::ellint_rf evaluates it:
	 * y = 1 is DLMF 19.20's two-equal case, pi/( 2 sqrt y ); otherwise Boost
	 * swaps the zero to the third argument and runs the AGM on sqrt( 1 ) and
	 * sqrt( y ).
	 */
	MFEM_HOST_DEVICE inline double deviceCarlsonRF0( double y )
	{
		if ( y == 1.0 )
			return deviceConductorPi/( 2*std::sqrt( y ) );
		double xn = std::sqrt( 1.0 );
		double yn = std::sqrt( y );
		while ( std::fabs( xn - yn ) >= 2.7*deviceAgmRootEpsilon*std::fabs( xn ) )
		{
			double const t = std::sqrt( xn*yn );
			xn = ( xn + yn )/2;
			yn = t;
		}
		return deviceConductorPi/( xn + yn );
	}

	/**
	 * R_D( 0, y, 1 ), 0 < y <= 1, as boost::math::ellint_rd evaluates it:
	 * y = 1 is 3 pi/( 4 y sqrt y ); otherwise Carlson's eq. 47, the AGM with
	 * its sum of squared differences, combined as Boost combines it against
	 * the cancellation at y near 1.
	 */
	MFEM_HOST_DEVICE inline double deviceCarlsonRD0( double y )
	{
		double const z = 1.0;
		if ( y == z )
			return 3*deviceConductorPi/( 4*y*std::sqrt( y ) );
		double xn = std::sqrt( y );
		double yn = std::sqrt( z );
		double const x0 = xn;
		double const y0 = yn;
		double sum = 0;
		double sumPow = 0.25;
		while ( std::fabs( xn - yn ) >= 2.7*deviceAgmRootEpsilon*std::fabs( xn ) )
		{
			double const t = std::sqrt( xn*yn );
			xn = ( xn + yn )/2;
			yn = t;
			sumPow *= 2;
			double const temp = ( xn - yn );
			sum += sumPow*temp*temp;
		}
		double const rf = deviceConductorPi/( xn + yn );
		double pt = ( x0 + 3*y0 )/( 4*z*( x0 + y0 ) );
		pt -= sum/( z*( y - z ) );
		return pt*rf*3;
	}

	/**
	 * grad_bar of one ring's kernel, per unit current and per unit mu0, at
	 * ( @a radius, @a z ): Coils.cpp's loopGeometry(), kernelBrackets() and
	 * filamentGradKernel() in one. False, nothing written, on the ring
	 * itself (k'^2 not positive), where the host's filament throws and its
	 * rectangle skips the point.
	 */
	MFEM_HOST_DEVICE inline bool deviceRingGradient( double radius, double z, double loopRadius,
	                                                 double loopHeight, double &dR, double &dZ )
	{
		double const dz = z - loopHeight;
		double const sum = loopRadius + radius;
		double const difference = loopRadius - radius;
		double const dSquared = sum*sum + dz*dz;
		double const d = std::sqrt( dSquared );
		double const kSquared = 4.0*loopRadius*radius/dSquared;
		double const complementary = ( difference*difference + dz*dz )/dSquared;
		if ( !( complementary > 0.0 ) )
			return false;

		double const rf = deviceCarlsonRF0( complementary );
		double const rd = deviceCarlsonRD0( complementary );
		double const bracketA = kSquared*( rd/3.0 - rf/2.0 );
		double const bracketB = kSquared*( rf - rd/3.0 )/complementary;

		double const dCubed = d*d*d;
		double const radial =
			loopRadius*( loopRadius*loopRadius - radius*radius + dz*dz )/dCubed;
		dR = ( ( sum/d )*bracketA + radial*bracketB )/( 2.0*deviceConductorPi );
		dZ = ( ( dz/d )*bracketA
		       - ( 2.0*loopRadius*radius*dz/dCubed )*bracketB )/( 2.0*deviceConductorPi );
		return true;
	}

	/// One rectangle's cross-section integral of the ring gradient:
	/// Coils.cpp's crossSectionGradient(), its panels split at the field
	/// point and graded towards it by u^3.
	MFEM_HOST_DEVICE inline void deviceRectangleGradient( ConductorFieldView const &view,
	                                                      DeviceRectangle const &coil, double radius,
	                                                      double z, double &outR, double &outZ )
	{
		double const lowRadius = coil.minRadius;
		double const highRadius = coil.maxRadius;
		double const zLow = coil.zMin;
		double const zHigh = coil.zMax;

		double const splitRadius = fmin( fmax( radius, lowRadius ), highRadius );
		double const zSplit = fmin( fmax( z, zLow ), zHigh );

		double edgeRadius[ 3 ] = { lowRadius, highRadius, highRadius };
		int rPanels = 1;
		if ( splitRadius > lowRadius && splitRadius < highRadius )
		{
			edgeRadius[ 1 ] = splitRadius;
			edgeRadius[ 2 ] = highRadius;
			rPanels = 2;
		}
		double zEdge[ 3 ] = { zLow, zHigh, zHigh };
		int zPanels = 1;
		if ( zSplit > zLow && zSplit < zHigh )
		{
			zEdge[ 1 ] = zSplit;
			zEdge[ 2 ] = zHigh;
			zPanels = 2;
		}

		double totalR = 0.0;
		double totalZ = 0.0;
		for ( int pr = 0; pr < rPanels; ++pr )
		{
			double const radiusA = edgeRadius[ pr ];
			double const radiusB = edgeRadius[ pr + 1 ];
			double const radiusLength = radiusB - radiusA;
			bool const rFromLow = ( std::fabs( radiusA - splitRadius ) <= std::fabs( radiusB - splitRadius ) );
			for ( int pz = 0; pz < zPanels; ++pz )
			{
				double const zA = zEdge[ pz ];
				double const zB = zEdge[ pz + 1 ];
				double const zLength = zB - zA;
				bool const zFromLow = ( std::fabs( zA - zSplit ) <= std::fabs( zB - zSplit ) );
				for ( int i = 0; i < view.order; ++i )
				{
					double const u = 0.5*( view.abscissa[ i ] + 1.0 );
					double const uCubed = u*u*u;
					double const uJacobian = 3.0*u*u;
					double const source = rFromLow ? radiusA + radiusLength*uCubed : radiusB - radiusLength*uCubed;
					double const rWeight = 0.5*view.weight[ i ]*radiusLength*uJacobian;
					for ( int j = 0; j < view.order; ++j )
					{
						double const v = 0.5*( view.abscissa[ j ] + 1.0 );
						double const vCubed = v*v*v;
						double const vJacobian = 3.0*v*v;
						double const height = zFromLow ? zA + zLength*vCubed : zB - zLength*vCubed;
						double const zWeight = 0.5*view.weight[ j ]*zLength*vJacobian;
						double gradR = 0.0;
						double gradZ = 0.0;
						if ( !deviceRingGradient( radius, z, source, height, gradR, gradZ ) )
							continue;
						double const w = rWeight*zWeight;
						totalR += w*gradR;
						totalZ += w*gradZ;
					}
				}
			}
		}
		outR = totalR;
		outZ = totalZ;
	}

	/**
	 * B_R and B_z of every conductor at ( @a radius, @a z ), R > 0:
	 * meq::ConductorField::poloidalField(). False, with B a quiet NaN, at a
	 * point on a filament, where the host throws.
	 */
	MFEM_HOST_DEVICE inline bool deviceConductorPoloidalField( ConductorFieldView const &view, double radius,
	                                                           double z, double &bR, double &bZ )
	{
		double dPsiDr = 0.0;
		double dPsiDz = 0.0;
		for ( int f = 0; f < view.filamentCount; ++f )
		{
			DeviceFilament const filament = view.filaments[ f ];
			double gradR = 0.0;
			double gradZ = 0.0;
			if ( !deviceRingGradient( radius, z, filament.radius, filament.height, gradR, gradZ ) )
			{
				bR = bZ = NAN;
				return false;
			}
			dPsiDr += view.filamentMu0*filament.current*gradR;
			dPsiDz += view.filamentMu0*filament.current*gradZ;
		}
		double coilR = 0.0;
		double coilZ = 0.0;
		for ( int c = 0; c < view.rectangleCount; ++c )
		{
			double gradR = 0.0;
			double gradZ = 0.0;
			deviceRectangleGradient( view, view.rectangles[ c ], radius, z, gradR, gradZ );
			double const scale = view.rectangleMu0*view.rectangles[ c ].density;
			coilR += scale*gradR;
			coilZ += scale*gradZ;
		}
		dPsiDr += coilR;
		dPsiDz += coilZ;
		double const qR = dPsiDr/radius;
		double const qZ = dPsiDz/radius;
		bR = -qZ;
		bZ = qR;
		return true;
	}

	/**
	 * THE CONDUCTORS UPLOADED, once per machine: meq::ConductorField's
	 * filaments, rectangles and cross-section rule. view() is for a kernel
	 * (device pointers); an empty field gives a view with no conductors.
	 */
	class DeviceConductorField
	{
		public:
			void build( ConductorField const &field );
			bool built() const { return isBuilt; }
			ConductorFieldView view() const;

		private:
			bool isBuilt = false;
			mfem::Array< DeviceFilament > filaments;
			mfem::Array< DeviceRectangle > rectangles;
			mfem::Array< double > abscissa;
			mfem::Array< double > weight;
			int order = 0;
			double filamentMu0 = 0.0;
			double rectangleMu0 = 0.0;
	};

	/**
	 * deviceConductorPoloidalField() at @a count points, under the
	 * configured Device: DeviceConductorTests' instrument for the kernel as
	 * the card compiles it. False, nothing written, without device kernels.
	 */
	bool conductorFieldKernel( ConductorFieldView const &view, mfem::Vector const &radius, mfem::Vector const &z,
	                           mfem::Vector &bR, mfem::Vector &bZ );
}

#endif
