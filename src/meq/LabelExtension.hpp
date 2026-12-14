#ifndef MEQ_LABELEXTENSION_HPP
#define MEQ_LABELEXTENSION_HPP

#include "Profiles.hpp"

#include <array>
#include <memory>
#include <optional>

namespace meq
{
	/**
	 * THE BLEND C( x ) OF SMOOTH-LABEL-EXTENSION-PLAN.md section 1, AND ITS
	 * FIRST THREE DERIVATIVES, into @a out: C, C', C'', C'''.
	 *
	 * C = 0 for x <= 0, C = x for x >= 1, and on ( 0, 1 ) the polynomial of
	 * degree 2m - 1 that vanishes to order @a order ( m ) at 0 and meets x to
	 * order m - 1 at 1. So C is C^{m-1} on the whole line, non-negative and
	 * non-decreasing. m = 4: 20x^4 - 45x^5 + 36x^6 - 10x^7.
	 *
	 * @throws std::invalid_argument for an order outside [ 2, 5 ].
	 */
	void labelBlend( int order, double x, std::array<double, 4> &out );

	/// The smallest and largest ZeroOrder labelBlend() takes.
	inline constexpr int labelBlendMinimumOrder = 2;
	inline constexpr int labelBlendMaximumOrder = 5;
	/// The largest LabelOrder: a Hermite cubic has nothing past its third
	/// derivative, and the backstop is quartic so that it leaves the label's
	/// derivatives to the third untouched.
	inline constexpr int labelExtensionMaximumMatch = 3;

	/**
	 * `[source.extension]`'s parameters, SMOOTH-LABEL-EXTENSION-PLAN.md
	 * section 2. Each is a MODEL parameter: it says what the profiles are
	 * beyond the labels, so none follows the discretisation.
	 */
	struct LabelExtensionOptions
	{
		/// m: C vanishes to order m at its zero, so F is C^{m-2} there.
		int zeroOrder = 4;
		/// l: the Taylor continuation's order, so the label is C^l.
		int labelOrder = 1;
		/// beta: C acts over the last beta of the label's height above the
		/// floor; 0 < beta <= 1 keeps it off the label.
		double blend = 0.5;
		/// w: the quartic backstop's width, in the profile's own argument;
		/// a profile flat at its label ends at exactly w.
		double width = 0.1;
		/// The backstop's width at the label x = 1 -- a mirror's inner label
		/// -- where given; width otherwise.
		std::optional<double> innerWidth;
		/// w_min, OPT-IN: a density falling past a label faster than
		/// v/w_min (its slope's width a = v/|v'| under w_min) takes the
		/// relaxing slope s_min + ( v' - s_min ) e^{-s/lambda} in place of
		/// its Taylor line, lambda = a/2 and s_min = -v/( 2 w_min - a ), so
		/// that it ends near w_min (SMOOTH-LABEL-EXTENSION-PLAN.md section 2,
		/// The minimum ramp width). Absent, every ramp is its slope's.
		/// LabelOrder 1 only.
		std::optional<double> minimumWidth;
		/// theta: a temperature falls to theta T_L and holds; 0 < theta < 1.
		double temperatureFloor = 0.5;
	};

	/// What a profile does beyond the labels.
	enum class LabelExtensionKind
	{
		/// Falls to zero through C (a density).
		Density,
		/// Falls to its floor, theta of its label value, through C (a
		/// temperature).
		Temperature,
		/// The Taylor continuation alone: any sign, no backstop (omega).
		Free
	};

	/**
	 * A PROFILE ON [ 0, 1 ] CONTINUED PAST BOTH ENDS, SMOOTH-LABEL-EXTENSION-
	 * PLAN.md section 2. On [ 0, 1 ] it IS the profile it wraps -- the same
	 * calls, so the same bits; outside it reads only the wrapped profile's
	 * value and three derivatives at the nearer end, taken once here:
	 *
	 *     A( s ) = sum_{i <= l} v^(i) s^i/i! - ( v - f )( s/w )^4
	 *     E( s ) = f + delta C( ( A( s ) - f )/delta ),  delta = beta ( v - f ),
	 *
	 * s the outward distance, up to A's first root s0 and f beyond it. Free
	 * is A's Taylor part alone. E >= f for every input.
	 *
	 * Reads no table beyond [ 0, 1 ] but at its ends. Its table weights
	 * past a label are E's derivatives in the label's data, chained through
	 * the wrapped profile's own weights at the label: exact derivatives at
	 * the table it was built from, not a linear map (E is not linear in the
	 * data). The zero moves with the data and adds nothing there, E being
	 * f to all orders past it. LabelOrder 3 reads the label's third
	 * derivative, which no profile gives weights for, and is refused there.
	 */
	class LabelExtensionProfile : public Profile
	{
		public:
			/// @throws std::invalid_argument for a null profile, an option
			///         out of range, or a Density or Temperature whose value
			///         at a label is not above its floor.
			///
			/// @param active  which labels it extends past, [ 0 ] x = 0 and
			///                [ 1 ] x = 1. Past an inactive label it IS the
			///                wrapped profile, as on [ 0, 1 ] (SMOOTH-LABEL-
			///                EXTENSION-PLAN.md section 3, Where it acts).
			LabelExtensionProfile( std::shared_ptr<Profile const> inner, LabelExtensionKind kind,
			                       LabelExtensionOptions const &options,
			                       std::array<bool, 2> active = { true, true } );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;
			void tableReach( double low, double high, TableReach &out ) const override;
			void tableWeights( double psi, SplineProfile const &table, double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			void tables( std::vector<SplineProfile const *> &out ) const override;

			/// The outward distance to the zero (to the floor, for a
			/// Temperature) past @a upper's label: 1 for x = 1, 0 for x = 0.
			/// Infinite for Free; zero past an inactive label.
			double reach( bool upper ) const;
			/// Whether it extends past @a upper's label.
			bool extends( bool upper ) const { return activeSides[ upper ? 1 : 0 ]; }
			/// The profile it extends.
			std::shared_ptr<Profile const> const &inner() const { return innerProfile; }

			/// E's value and first three x-derivatives at @a psi outside
			/// [ 0, 1 ] (the extension alone; inside it is not read).
			void extension( double psi, std::array<double, 4> &out ) const;

		private:
			struct Side
			{
				std::array<double, 4> taylor{};  ///< v, and outward v', v'', v'''
				double floor = 0.0;
				double delta = 0.0;
				double width = 0.0;              ///< w at this label
				/// The minimum width's relaxing slope acts at this label
				/// (LabelExtensionOptions::minimumWidth).
				bool ramp = false;
				double zero = 0.0;               ///< s0
				/// The table's continuous curvature at the label less the
				/// extension's curvature there: continuousCurvature() carries
				/// it to zero over the extension, so a following tau's c is
				/// continuous at the label at every LabelOrder.
				double curvatureGap = 0.0;
			};

			/// A( s ) - f and its three s-derivatives.
			void argument( Side const &side, double s, std::array<double, 4> &out ) const;
			/// The partials of A - f and its first two s-derivatives in the
			/// label's data ( v and its outward derivatives to the third ) at
			/// @a s.
			void argumentPartials( Side const &side, double s, std::array<std::array<double, 4>, 3> &out ) const;
			/// The partials of E, E' and E'' in psi at @a psi past an active
			/// label in that label's data.
			void extensionPartials( double psi, std::array<std::array<double, 4>, 3> &out ) const;
			/// sum_p @a weights[ p ] d( data_p )/d( e ) for the label nearer
			/// @a psi, appended to @a out through the wrapped profile's
			/// weights at that label.
			void chain( double psi, std::array<double, 4> const &weights, SplineProfile const &table,
			            TableWeights &out ) const;

			std::shared_ptr<Profile const> innerProfile;
			LabelExtensionKind kindValue;
			LabelExtensionOptions optionsValue;
			std::array<Side, 2> sides;  ///< [ 0 ] below x = 0, [ 1 ] above x = 1
			std::array<bool, 2> activeSides;
			/// Whether @a psi is read from the wrapped profile: on [ 0, 1 ],
			/// or past an inactive label.
			bool wrapped( double psi ) const;
	};

	/**
	 * @a inside on [ 0, 1 ] and @a outside beyond it: the electrons' density
	 * under the extension, the configured one on the band and quasineutrality's
	 * of the extended ions past it (SMOOTH-LABEL-EXTENSION-PLAN.md section 3).
	 */
	class LabelPiecewiseProfile : public Profile
	{
		public:
			/// @param outsideAt  past which labels @a outside is read, [ 0 ]
			///                   x = 0 and [ 1 ] x = 1; @a inside elsewhere.
			/// @throws std::invalid_argument for a null profile.
			LabelPiecewiseProfile( std::shared_ptr<Profile const> inside, std::shared_ptr<Profile const> outside,
			                       std::array<bool, 2> outsideAt = { true, true } );

			double operator()( double psi ) const override;
			double prime( double psi ) const override;
			double doublePrime( double psi ) const override;
			double thirdPrime( double psi ) const override;
			void continuousCurvature( double psi, double &curvature, double &slope ) const override;
			void valueAndDerivatives( double psi, double &value, double &slope,
			                          double &curvature ) const override;
			void tableReach( double low, double high, TableReach &out ) const override;
			void tableWeights( double psi, SplineProfile const &table, double valueScale, double slopeScale,
			                   TableWeights &out ) const override;
			void curvatureWeights( double psi, SplineProfile const &table, double scale,
			                       TableWeights &out ) const override;
			void continuousCurvatureWeights( double psi, SplineProfile const &table, double scale,
			                                 TableWeights &out ) const override;
			void tables( std::vector<SplineProfile const *> &out ) const override;

		private:
			Profile const &at( double psi ) const;

			std::shared_ptr<Profile const> insideProfile;
			std::shared_ptr<Profile const> outsideProfile;
			std::array<bool, 2> outsideSides;
	};
}

#endif
