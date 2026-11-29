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
 * BEYOND THE BAND IN psi -- psi_N within alpha of a label, where the plasma's
 * quadrature points reach and the band does not -- ( psi, sigma ) is the
 * band's polynomial map extrapolated, inverted by Newton from the nearest
 * edge node: a stated limit, the extrapolation alpha/( 1 - 2 alpha ) of the
 * band's width beyond each edge, where each N_s vanishes towards its label.
 * A point whose inversion does not settle is refused by name.
 *
 * A RESIDUAL READS A POINT'S s SEVERAL TIMES: prime() inverts a set of
 * points once and at() reads them from the table, exact in ( R, z ).
 *
 * MFEM-FREE, as InverseBand.hpp and ContentSource.hpp are.
 */

#include <array>
#include <cstddef>
#include <unordered_map>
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

			/// ( psi, sigma ) at a point, inside the band by
			/// bandCoordinatesAt(), beyond it in psi by the extrapolated map.
			/// @throws std::domain_error naming a point not inverted.
			void coordinates( double radius, double z, double &psi, double &sigma ) const;

			/// Invert these points once, for at() to read. Not reentrant:
			/// call it before the threads read.
			void prime( std::vector<double> const &radius, std::vector<double> const &z );

			/// The midplane's sigma on the line psi, and its psi-slope.
			void midplane( double psi, double &sigma0, double &slope ) const;

			/// ds at each point along @a direction, the points fixed in space.
			std::vector<double> tangent( std::vector<double> const &radius, std::vector<double> const &z,
			                             BandDataDirection const &direction ) const;

			/// tangent() at a set of points, built once and applied to any
			/// number of directions: each point's coordinates, weights and
			/// sigma_0 read once. Holds this map by reference.
			class PointTangent
			{
				public:
					PointTangent( BandLineCoordinates const &map, std::vector<double> const &radius,
					              std::vector<double> const &z );
					std::vector<double> apply( BandDataDirection const &direction ) const;
					/// The same from a node motion in hand and the levels'.
					std::vector<double> applyToNodes( std::vector<double> const &dRadius,
					                                  std::vector<double> const &dZ, double dPsiInner,
					                                  double dPsiOuter ) const;

				private:
					BandLineCoordinates const &mapRef;
					BandCoordinates points;
					BandCoordinatesTangent coordinates;
					std::vector<double> bySigma, bySigma0, sigma0Slope, levelWeight;
			};

		private:
			/// X and its psi and sigma partials at ( psi, sigma ).
			void partials( double psi, double sigma, double out[ 6 ] ) const;

			/// s and its slopes at a point from its ( psi, sigma ).
			void halfArcAt( double psi, double sigma, double &s, double &dSdR, double &dSdZ ) const;

			friend class PointTangent;
			struct PointKey
			{
				double radius, z;
				bool operator==( PointKey const & ) const = default;
			};
			struct PointHash
			{
				std::size_t operator()( PointKey const &k ) const noexcept;
			};
			std::unordered_map<PointKey, std::array<double, 3>, PointHash> primed;

			InverseBandProblem const &problemRef;
			InverseBandSolution const &bandRef;
			double target;
			std::vector<double> midplaneSigma;
			std::vector<double> radiusPsi, radiusSigma, zPsi, zSigma;
	};
}

#endif // MEQ_BANDLINECOORDINATES_HPP
