#ifndef MEQ_BANDEDGE_HPP
#define MEQ_BANDEDGE_HPP

/*
 * A MIRROR'S PROFILES FROM THE BAND [ alpha, 1 - alpha ] TO THE LABELS.
 * PYTHON-PLAN.md PY-6, *The edge*; MANTA-COUPLING.md section 3, *The mirror's
 * domain*.
 *
 * MaNTA solves a mirror on psi_N in [ alpha, 1 - alpha ], psi_N = 0 at the
 * inner label and 1 at psi_bnd, and a box needs its source on all of
 * [ 0, 1 ]. This file is the map from the profile values and slopes MaNTA
 * hands over on the band to the Hermite knots MEQ's source reads on
 * [ 0, 1 ]: the IDENTITY ON THE BAND, and outside it a fixed combination of
 * the band edge's value and slope. **IT IS LINEAR**, so its derivative is
 * itself and its transpose is its matrix's transpose, applied here without
 * forming the matrix: that is what lets a tight coupling carry a
 * linearisation through it in both directions.
 *
 *
 * THE EXTENSION, ON ONE SIDE
 * --------------------------
 *
 * With L the label (0 or 1), E the band's edge knot, D = E - L (signed),
 * t = ( psi_N - L )/D, so t = 0 at the label and 1 at the edge, u = t - 1,
 * and from the band at its edge the value v, the slope in t, w = D f', and at
 * C^2 the curvature in t, kappa = D^2 f'', read off the band's own Hermite
 * cubic on its edge interval:
 *
 *   VANISHING (a density), p = j + 1:
 *       C^1:  f = t^p ( v + ( w - p v ) u )
 *       C^2:  f = t^p ( v + ( w - p v ) u + c2 u^2 ),
 *             c2 = ( kappa - p ( p - 1 ) v - 2 p ( w - p v ) )/2
 *   HELD (a temperature, omega):
 *       C^1:  f = v + w ( u + u^2/2 )
 *       C^2:  f = v + w ( u - u^3/3 ) + kappa ( u^2/2 + u^3/3 )
 *
 * Each matches the band edge's value, slope and, at C^2, curvature. A density
 * vanishes at its label as t^( j + 1 ), so F, which carries dp/dpsi, vanishes
 * as t^j: j IS THE EDGE ORDER OF EDGE-NEWTON-PLAN.md section 0, F ~ Psi^j at
 * the label, and its derived default (meq::Run) is the polynomial degree k,
 * the smallest at which the label leaves psi_h, q_h and psi* at their design
 * orders, min( k + 1, j + 1.5 ) and min( k + 2, j + 2.5 ). A held profile
 * reaches its label with zero slope and does not vanish, as gf1.py's taper
 * leaves the temperatures and omega.
 *
 * C^1 IS THE DEFAULT because a Hermite table, which is what MaNTA's values
 * and slopes are, is C^1 at every one of its own knots, so C^2 at the band
 * edge alone buys nothing; C^2 is there to be measured against it. C^0 is not
 * offered: every table becomes a C^1 SplineProfile, so a kink at the edge
 * would be smoothed over an interval and not be what was asked for.
 *
 * THE EXTENSION IS TABULATED, as Hermite knots at `intervals` equal steps in
 * t, because every table becomes a SplineProfile (meq::profileFromTable()). A
 * profile of degree three or less is reproduced exactly on one interval; the
 * derived count otherwise is the fewest equal intervals whose cubic holds each
 * shape function within bandEdgeTolerance, measured. Where a density
 * vanishes as t^p with p >= 3 the first knot off the label carries the slope
 * 3 f/( t D ), so the cubic from the label's double zero is f( t_1 ) tau^3
 * and cannot go negative, as the polynomial's own Hermite cubic there can
 * (t^p's is h^p tau^2 ( ( 3 - p ) + ( p - 2 ) tau )).
 *
 * THE EXTENSION IS AN INVENTION. Small edge ratios, n_s( alpha )/n_s,peak and
 * F( alpha )/F_peak, are a requirement on MaNTA's boundary conditions;
 * meq::Run reports both on every box solve and warns above a threshold.
 *
 *
 * A PER-SURFACE BLOCK (the user's decision DM3)
 * ---------------------------------------------
 *
 * Each knot carries `width` components, row-major, and the map acts on each
 * component alike. An isotropic profile is width 1; a distribution f_s on a
 * fixed ( E, mu ) grid, with its psi-derivative at fixed ( E, mu ), is the same
 * map at the grid's width, vanishing like the density it integrates to.
 *
 * MFEM-FREE: plain doubles in and out.
 */

#include <cstddef>
#include <map>
#include <string>
#include <vector>

#include "Accuracy.hpp"
#include "Profiles.hpp"

namespace meq
{
	/// How a profile reaches its label: a density vanishes, a temperature or
	/// omega is held.
	enum class BandEdgeKind
	{
		Vanishing,
		Held
	};

	/**
	 * THE KIND EACH QUANTITY THE COUPLING HANDS OVER TAKES, by its slot. Per
	 * species, a sum of analytic Maxwellians and a numerical part f_s (the
	 * user's decisions of 2026-11-13 and 2026-11-21); MEQ computes phi
	 * itself (route A), so no potential crosses the band:
	 *
	 *   "species.<Name>.Density"       vanishing: a Maxwellian's density
	 *   "species.<Name>.Temperature"   held: its temperature
	 *   "Omega"                        held, sign free: its rotation drift
	 *   "species.<Name>.Distribution"  vanishing: f_s on a fixed ( E, mu )
	 *                                  grid, a block of the grid's width,
	 *                                  vanishing with the density it carries
	 *
	 * ONE MAP SERVES EVERY QUANTITY, per component, so f_s needs no new
	 * signature. No source reads it yet, and meq::Run refuses it as a band
	 * table until one does; the isotropic Maxwellians' three are what runs.
	 * A temperature or Omega may vanish instead at its own order
	 * (BandEdgeOptions::slotOrders).
	 *
	 * @throws std::invalid_argument for any other slot, naming it: GGPrime
	 *         has no band (a mirror's g is zero).
	 */
	BandEdgeKind bandEdgeKindOfSlot( std::string const &slot );

	struct BandEdgeOptions;

	/// The kind a slot takes under @a options: bandEdgeKindOfSlot()'s, but
	/// Vanishing for a temperature or omega that BandEdgeOptions::slotOrders
	/// names.
	BandEdgeKind bandEdgeKindOfSlot( std::string const &slot, BandEdgeOptions const &options );

	/// Whether a slot's held profile may change sign through the extension:
	/// "Omega", whose sign is a direction. Every other held
	/// profile keeps its band edge's sign, and a vanishing one stays
	/// non-negative (BandEdgeExtension::extend()).
	bool bandEdgeSignFree( std::string const &slot );

	/// Whether a source reads the slot today: the isotropic Maxwellians'
	/// density, temperature and rotation, and not yet f_s.
	bool bandEdgeSlotIsRead( std::string const &slot );

	/// How closely the tabulated extension reproduces its polynomial, against
	/// |v| + |w|, when the interval count is derived: the accuracy target
	/// (`[accuracy] Target`), which is this value at its default. A run's own
	/// is BandEdgeOptions::tolerance.
	inline constexpr double bandEdgeTolerance = defaultAccuracyTarget;

	/// How far a band's first and last knots may sit from alpha and
	/// 1 - alpha: a front end computes psi_N = alpha + ( 1 - 2 alpha ) x in
	/// floating point, so the ends are equal to rounding and no further.
	inline constexpr double bandEdgeAbscissaTolerance = 1.0e-12;

	/**
	 * A PROFILE ON KNOTS IN psi_N, `width` components to a knot: on the band
	 * [ alpha, 1 - alpha ] as handed in, or on [ 0, 1 ] as extended.
	 * value[ i width + c ] and derivative[ i width + c ] are component c at
	 * knot i, the derivative in psi_N.
	 */
	struct BandProfile
	{
		std::vector<double> x;
		std::size_t width = 1;
		std::vector<double> value;
		std::vector<double> derivative;

		std::size_t size() const { return x.size(); }

		/// @throws std::invalid_argument for a width of zero, fewer than two
		///         knots, arrays of the wrong length, a non-finite entry, or
		///         abscissae not strictly increasing; @a who names the caller.
		void check( char const *who ) const;
	};

	/// Band tables by the slot they fill, as meq::ProfileTables are.
	using BandProfiles = std::map<std::string, BandProfile>;

	/// The edge ratio, n_s( alpha )/n_s,peak or F( alpha )/F_peak, above
	/// which a rotating box's solve warns, absent `[source]
	/// BandEdgeWarningRatio`: where the extension starts to show at MEQ's
	/// accuracy. IT IS A MEASUREMENT AT THE DEFAULT ACCURACY TARGET and is not
	/// scaled by `[accuracy] Target`: a modelling warning about the extension,
	/// whose own key is `[source] BandEdgeWarningRatio`. On GF1 the key
	/// results -- the profiles at fixed radii, PY-5's geometry, the midplane field and the tube contents -- move by
	/// MEQ's 5e-7 target for a final quantity at an edge ratio of 8.3e-3
	/// (MEASUREMENTS.md M-570), rounded down here.
	inline constexpr double bandEdgeWarningRatioDefault = 8.0e-3;

	/// The extension's parameters. `alpha` and `edgeOrder` have no default
	/// here: alpha is the coupling's, `[output] MirrorBandEdge`, and j's
	/// derived default is the run's polynomial degree, which meq::Run knows.
	struct BandEdgeOptions
	{
		double alpha = 0.0;
		/// j: F ~ t^j at the label, each density ~ t^( j + 1 ). >= 0.
		int edgeOrder = -1;
		/// 1 or 2: the join at the band edge is C^smoothness.
		int smoothness = 1;
		/// Hermite intervals on each side, >= 1; 0 derives it
		/// (bandEdgeIntervals()).
		int intervals = 0;
		/// The derived interval count's tolerance, against |v| + |w|: zero
		/// takes bandEdgeTolerance, the accuracy target at its default.
		double tolerance = 0.0;
		/**
		 * THE HELD QUANTITIES' VANISHING ORDERS, by slot: a temperature
		 * ("species.<Name>.Temperature") or omega ("Omega") named here with
		 * q >= 1 vanishes at its label as t^q -- the Vanishing kind at the
		 * power q, edge order q - 1 -- and one not named is held, which is
		 * the default (`[source] BandEdgeIonTemperatureOrder`,
		 * `BandEdgeElectronTemperatureOrder`, `BandEdgeOmegaOrder`). The
		 * Boltzmann exponent then goes as omega^2/T ~ t^( 2 j_omega - j_T ),
		 * the Mach number as t^( j_omega - j_T/2 ): bounded where
		 * 2 j_omega >= j_T for every species, and otherwise infinite at the
		 * label, which only a plasma lying inside its midplane crossings
		 * there survives (meq::RotatingSource, maxBoltzmannExponent).
		 */
		std::map<std::string, int> slotOrders;
	};

	/// The derived interval count: one where the extension is a cubic or
	/// less, and otherwise the fewest equal intervals whose Hermite knots,
	/// the first one's slope as apply() sets it, hold each shape function
	/// within @a tolerance of the edge datum it multiplies, measured on 64
	/// points an interval.
	int bandEdgeIntervals( BandEdgeKind kind, int edgeOrder, int smoothness,
	                       double tolerance = bandEdgeTolerance );

	class BandEdgeExtension
	{
		public:
			/// @throws std::invalid_argument for alpha outside ( 0, 1/2 ), a
			///         negative edge order, a smoothness other than 1 or 2,
			///         or a negative interval count.
			BandEdgeExtension( BandEdgeOptions const &options, BandEdgeKind kind );

			BandEdgeOptions const &options() const { return given; }
			BandEdgeKind kind() const { return profileKind; }
			/// The interval count in force, derived or given.
			int intervals() const { return steps; }

			/**
			 * THE MAP: @a band, whose first knot is alpha and last 1 - alpha to
			 * bandEdgeAbscissaTolerance, as knots on [ 0, 1 ]: `intervals()`
			 * knots from each label up to the band, then the band's own,
			 * unchanged. Each side reads the band's edge knot, and at C^2 its
			 * neighbour too. Linear in the band's values and derivatives, so it is
			 * also the derivative's action (derivative()).
			 * @throws std::invalid_argument as BandProfile::check(), or for
			 *         ends away from alpha and 1 - alpha, naming both.
			 */
			BandProfile apply( BandProfile const &band ) const;

			/**
			 * apply() with the profile's sign checked first, on the knots the
			 * source will read: a VANISHING profile must be non-negative and a
			 * HELD one must keep its band edge's sign, through every extended
			 * interval's cubic. omega is held and may change sign
			 * (@a signFree): its sign is a direction, not a positivity.
			 * @throws std::invalid_argument naming the side, the component and
			 *         the edge's value and slope, and what would fix it.
			 */
			BandProfile extend( BandProfile const &band, bool signFree = false ) const;

			/// The derivative of apply() at @a band in @a direction: apply(
			/// direction ), the map being linear. @a band fixes the knots and
			/// must share @a direction's.
			BandProfile derivative( BandProfile const &band, BandProfile const &direction ) const;

			/**
			 * THE TRANSPOSE: for @a cotangent on apply( band )'s knots, the
			 * cotangent on @a band's, so that
			 * < cotangent, apply( u ) > = < transpose( band, cotangent ), u >
			 * with < , > the sum over knots and components of value times
			 * value plus derivative times derivative.
			 */
			BandProfile transpose( BandProfile const &band, BandProfile const &cotangent ) const;

			/// extend( band ) as a meq::ProfileTable in psi_N, for width 1.
			ProfileTable table( BandProfile const &band, bool signFree = false ) const;

			/// The vanishing power, edge order + 1, or zero where held.
			int power() const { return profileKind == BandEdgeKind::Vanishing ? given.edgeOrder + 1 : 0; }

		private:
			void checkEnds( BandProfile const &band, char const *who ) const;

			BandEdgeOptions given;
			BandEdgeKind profileKind;
			int steps;
			/// Knot i, t = i/n: its value and its slope in t from v, w and
			/// kappa, row-major, six to a knot.
			std::vector<double> weights;
	};

	/**
	 * THE EXTENSION A SLOT TAKES UNDER @a options: a density or a
	 * distribution vanishing as t^( j + 1 ), j the edge order; a temperature
	 * or omega held, or vanishing as t^q where options.slotOrders names it.
	 * @throws std::invalid_argument as bandEdgeKindOfSlot() does, for an
	 *         order below one, or for an order given to a slot that is not
	 *         a temperature or omega.
	 */
	BandEdgeExtension bandEdgeExtensionOf( BandEdgeOptions const &options, std::string const &slot );
}

#endif // MEQ_BANDEDGE_HPP
