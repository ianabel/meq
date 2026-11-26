#ifndef MEQ_BANDLINECOORDINATES_HPP
#define MEQ_BANDLINECOORDINATES_HPP

/*
 * THE LINE MAP'S PRODUCTION IMPLEMENTATION: MaNTA's s at a point, read off
 * the inverse band (MANTA-EQUILIBRIUM-PLAN.md section 8.5.2, DM6;
 * INVERSE-EQUILIBRIUM-PLAN.md IE-3).
 *
 * The band's sigma is each line's normalised arc length over the WHOLE line,
 * -1 at the lower throat and +1 at the upper; MaNTA's s is normalised on each
 * half, 0 at the midplane. With sigma_0( psi ) the midplane's sigma, z = 0 on
 * the line,
 *
 *     s = ( sigma - sigma_0 )/( 1 - sigma_0 )   for sigma >= sigma_0,
 *     s = ( sigma - sigma_0 )/( 1 + sigma_0 )   below,
 *
 * which is sigma itself only on an up-down symmetric line. ( psi, sigma ) at
 * a point is meq::bandCoordinatesAt()'s; sigma_0 is tabulated on the band's psi
 * nodes and read by its Chebyshev interpolant.
 *
 * THE STATE DERIVATIVE IS THE BAND'S TANGENT (meq::BandCoordinatesTangent),
 * along a meq::BandDataDirection: mapping a direction of MEQ's state to one is
 * MC-6's wiring. The tangent's kept LU is the Jacobian one step before the
 * band's answer, so what is read through it carries a lag of about 1e-10 of
 * the band's extent; no bound tighter than that is set on it.
 *
 * MFEM-FREE, as InverseBand.hpp and ContentSource.hpp are.
 */

#include <cstddef>
#include <memory>
#include <vector>

#include "ContentSource.hpp"
#include "InverseBand.hpp"

namespace meq
{
	class BandLineCoordinates : public LineCoordinateMap
	{
		public:
			/**
			 * @param problem, band  the band and the problem it solved, held
			 *                by reference: both must outlive this.
			 * @param accuracyTarget  bandCoordinatesAt()'s; zero, its default.
			 * @throws std::runtime_error naming a psi node whose line does not
			 *         cross z = 0.
			 */
			BandLineCoordinates( InverseBandProblem const &problem, InverseBandSolution const &band,
			                     double accuracyTarget = 0.0 );

			/// s at ( R, z ) and its slopes at the band in hand. @a
			/// psiNormalised is not read: the band's own psi is.
			/// @throws std::domain_error outside the band.
			void at( double radius, double z, double psiNormalised, double &sigma, double &dSigmaDR,
			         double &dSigmaDZ ) const override;

			/// The midplane's sigma on the line psi, and its psi-slope.
			void midplane( double psi, double &sigma0, double &slope ) const;

			/// ds at each point along @a direction, the points fixed in space.
			std::vector<double> tangent( std::vector<double> const &radius, std::vector<double> const &z,
			                             BandDataDirection const &direction ) const;

		private:
			/// X and its psi and sigma partials at ( psi, sigma ).
			void partials( double psi, double sigma, double out[ 6 ] ) const;

			InverseBandProblem const &problemRef;
			InverseBandSolution const &bandRef;
			double target;
			std::vector<double> midplaneSigma;
			std::vector<double> radiusPsi, radiusSigma, zPsi, zSigma;
	};
}

#endif // MEQ_BANDLINECOORDINATES_HPP
