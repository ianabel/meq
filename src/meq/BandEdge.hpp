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
 * [ 0, 1 ]: the IDENTITY ON THE BAND, and outside it a function of the band
 * edge's value and slope (and at C^2 its curvature). A density's and omega's
 * are LINEAR in those data; a temperature's, the knee below, is not, so
 * derivative() and transpose() are the map's exact linearisation at a band,
 * applied without forming a matrix: that is what lets a tight coupling
 * carry a linearisation through it in both directions.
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
 *   HELD, SIGN FREE (omega): f = v + P( u ), the polynomial
 *       C^1:  P = w ( u + u^2/2 )
 *       C^2:  P = w ( u - u^3/3 ) + kappa ( u^2/2 + u^3/3 )
 *   HELD, SIGN KEPT (a temperature), THE KNEE:
 *             f = v + c v tanh( P( u )/( c v ) ),  c = BandEdgeOptions::knee
 *
 * Each matches the band edge's value, slope and, at C^2, curvature -- the
 * knee too, tanh being odd, so tanh''( 0 ) = 0 -- and each held one reaches
 * its label with zero slope, P'( -1 ) = 0. A density vanishes at its label
 * as t^( j + 1 ), so F, which carries dp/dpsi, vanishes as t^j: j IS THE
 * EDGE ORDER OF EDGE-NEWTON-PLAN.md section 0, F ~ Psi^j at the label, and
 * its derived default (meq::Run) is the polynomial degree k, the smallest at
 * which the label leaves psi_h, q_h and psi* at their design orders,
 * min( k + 1, j + 1.5 ) and min( k + 2, j + 2.5 ). A held profile does not
 * vanish, as gf1.py's taper leaves the temperatures and omega.
 *
 * THE KNEE KEEPS A TEMPERATURE WITHIN ( 1 - c ) v AND ( 1 + c ) v FOR ANY
 * EDGE SLOPE, of either sign and any size, so no slope is refused: the
 * polynomial alone keeps its sign only while w < 2 v at C^1, and a steep
 * edge is physics (MaNTA's Dirichlet wall temperature), not an error. It is
 * smooth in ( v, w, kappa ) wherever v is not zero, through w = 0, and where
 * |P| << c |v| it is the polynomial, f = v + P - P^3/( 3 c^2 v^2 ) + ...;
 * where |w| >> c |v| it turns within about c |v|/|w| of the band edge and is
 * flat at v -/+ c |v| beyond. omega keeps the polynomial: its sign is a
 * direction, its edge value may be zero, where a bound relative to v would
 * be a step, and route A's ContentBasis needs its map linear.
 *
 * C^1 IS THE DEFAULT because a Hermite table, which is what MaNTA's values
 * and slopes are, is C^1 at every one of its own knots, so C^2 at the band
 * edge alone buys nothing; C^2 is there to be measured against it. C^0 is not
 * offered: every table becomes a C^1 SplineProfile, so a kink at the edge
 * would be smoothed over an interval and not be what was asked for.
 *
 * THE EXTENSION IS TABULATED as Hermite knots in t, because every table
 * becomes a SplineProfile (meq::profileFromTable()). The linear shapes sit
 * at `intervals` equal steps: a profile of degree three or less is
 * reproduced exactly on one interval, and the derived count otherwise is the
 * fewest equal intervals whose cubic holds each shape function within
 * bandEdgeTolerance, measured. Where a density vanishes as t^p with p >= 3
 * the first knot off the label carries the slope 3 f/( t D ), so the cubic
 * from the label's double zero is f( t_1 ) tau^3 and cannot go negative, as
 * the polynomial's own Hermite cubic there can (t^p's is
 * h^p tau^2 ( ( 3 - p ) + ( p - 2 ) tau )).
 *
 * THE KNEE'S KNOTS FOLLOW ITS DATA, since its scale, c |v|/|w| in t, does:
 * dyadic intervals in t, each halved until its cubic holds the knee within
 * the tolerance of |v| on bandEdgeSamples points, and while those points
 * are too far apart in tanh's argument to see a turn it could hide
 * (bandEdgeKneeKnots()). So the layout is piecewise constant in the data:
 * derivative() and transpose() hold it at their `band`'s, and are the exact
 * derivative of apply() wherever a small change of the band leaves the
 * layout where it is, which is everywhere but where an interval's measured
 * error crosses the tolerance; there apply() steps by at most twice the
 * tolerance of |v|. A run's tables in force and their linearisation share
 * one layout, the one their band makes.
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
	/// "Omega", whose sign is a direction, and which keeps the linear
	/// polynomial. Every other held profile takes the knee, which keeps its
	/// band edge's sign whatever the slope, and a vanishing one stays
	/// non-negative (BandEdgeExtension::extend()).
	bool bandEdgeSignFree( std::string const &slot );

	/// Whether a source reads the slot today: the isotropic Maxwellians'
	/// density, temperature and rotation, and not yet f_s.
	bool bandEdgeSlotIsRead( std::string const &slot );

	/// How closely the tabulated extension reproduces its closed form, where
	/// its knots are derived: a polynomial against |v| + |w|, the knee
	/// against |v|. The accuracy target (`[accuracy] Target`), which is this
	/// value at its default. A run's own is BandEdgeOptions::tolerance.
	inline constexpr double bandEdgeTolerance = defaultAccuracyTarget;

	/// The points an interval at which a derived layout measures its cubic
	/// against the closed form.
	inline constexpr int bandEdgeSamples = 64;

	/**
	 * THE KNEE'S BOUND, c, absent `[source] BandEdgeKnee`: a held
	 * temperature's extension stays within ( 1 - c ) v and ( 1 + c ) v of its
	 * band edge's value v, whatever the edge's slope. One half, so the
	 * extension can at most halve or half again the edge temperature: what it
	 * may do to the Boltzmann exponents m omega^2 R^2/( 2 T ) beyond the band
	 * is at most to double them, the Mach number by sqrt( 2 ), and a
	 * temperature MaNTA hands over at a cold wall cannot be taken towards
	 * zero, which MaNTA cannot take at a label. A gentle edge reads the
	 * polynomial's drop to a relative ( w/( 2 c v ) )^2/3 at the label at C^1,
	 * 1% at w = 0.17 v. Measured on GF1 against c = 1/4 and 3/4 in M-632.
	 */
	inline constexpr double bandEdgeKneeDefault = 0.5;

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
	/// MEQ's 5e-7 target for a final quantity at an edge ratio of 8.1e-3
	/// (MEASUREMENTS.md M-632), rounded down here.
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
		/// The derived layout's tolerance, against |v| + |w| for a
		/// polynomial and |v| for the knee: zero takes bandEdgeTolerance,
		/// the accuracy target at its default.
		double tolerance = 0.0;
		/// The knee's bound c, in ( 0, 1 ): a held temperature stays within
		/// ( 1 -/+ c ) v of its band edge's value (bandEdgeKneeDefault).
		double knee = bandEdgeKneeDefault;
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

	/**
	 * THE KNEE'S LAYOUT for one side: the knots in t from the label, t = 0
	 * first, ascending and short of the band edge at t = 1, for the edge data
	 * of each component, @a v (non-zero), @a w = D f' and @a kappa = D^2 f''
	 * (zeros at C^1). Dyadic intervals, each halved until its Hermite cubic,
	 * from the knee's own values and slopes at its ends, holds the knee within
	 * @a tolerance |v| at bandEdgeSamples + 1 points and in every component,
	 * and while the argument z = P/( c v ) may change by more than one
	 * between two of those points in an interval where |z| comes within
	 * that of the saturation z_s = log( 2 c/tolerance )/2, beyond which the
	 * knee is flat within the tolerance. A pass over the intervals runs on
	 * OpenMP, each interval's decision its own, so the layout does not depend
	 * on the thread count.
	 * @throws std::invalid_argument for a zero or non-finite v, a knee
	 *         outside ( 0, 1 ), a non-positive tolerance, or a knee narrower
	 *         than an interval of 1024 epsilon of the gap.
	 */
	std::vector<double> bandEdgeKneeKnots( std::vector<double> const &v, std::vector<double> const &w,
	                                       std::vector<double> const &kappa, int smoothness, double knee,
	                                       double tolerance = bandEdgeTolerance );

	/**
	 * THE SIGN OF ONE SIDE OF ONE COMPONENT'S EXTENSION, what extend() refuses
	 * on, read without refusing (BandEdgeExtension::signs()). Route A reports
	 * a density's (ContentSystem::densitySigns()), since its densities are
	 * MEQ's own unknowns and a refusal would stop the solve.
	 */
	struct BandEdgeSign
	{
		/// 0 the inner side, beside psi_N = 0; 1 the outer, beside psi_N = 1.
		int side = 0;
		std::size_t component = 0;
		/// The band edge's value v, its slope in psi_N, and w = D f', the
		/// slope across the gap D from the label to the edge: in t.
		double value = 0.0, slope = 0.0, slopeAcross = 0.0;
		/// THE EXTENSION'S LOWEST VALUE between the label and the band edge,
		/// in the profile's own sign (the highest, for a held profile below
		/// zero): the least of every tabulated Hermite piece the source reads
		/// (each piece's exact minimum, at an end or where its slope
		/// vanishes) and, for a vanishing profile, of the polynomial
		/// t^p g( u ) itself, exactly. Zero at most for a vanishing profile,
		/// which is zero at its label.
		double minimum = 0.0;
		/// The vanishing power p, the edge order plus one; zero where held.
		int power = 0;
		/// Whether the extension changes sign: for a vanishing profile, a
		/// tabulated piece or g( u ) on the gap below the round-off floor
		/// -64 epsilon |v|; for a held one, a piece reaching zero.
		bool changesSign = false;
	};

	class BandEdgeExtension
	{
		public:
			/// A HELD profile takes the knee unless @a signFree, when it keeps
			/// the polynomial (omega's); @a signFree means nothing to a
			/// vanishing one.
			/// @throws std::invalid_argument for alpha outside ( 0, 1/2 ), a
			///         negative edge order, a smoothness other than 1 or 2,
			///         a negative interval count, or a knee outside ( 0, 1 ).
			BandEdgeExtension( BandEdgeOptions const &options, BandEdgeKind kind, bool signFree = false );

			BandEdgeOptions const &options() const { return given; }
			BandEdgeKind kind() const { return profileKind; }
			/// Whether this is the knee, the one map not linear in the band.
			bool bounded() const { return knee; }
			/// The interval count a side where it does not depend on the
			/// band, derived or given; 0 for the knee's derived layout, whose
			/// count intervals( band ) gives.
			int intervals() const { return steps; }
			/// The larger of the two sides' interval counts at @a band.
			int intervals( BandProfile const &band ) const;

			/**
			 * THE MAP: @a band, whose first knot is alpha and last 1 - alpha to
			 * bandEdgeAbscissaTolerance, as knots on [ 0, 1 ]: `intervals()`
			 * knots from each label up to the band, then the band's own,
			 * unchanged. Each side reads the band's edge knot, and at C^2 its
			 * neighbour too. Linear in the band's values and derivatives but
			 * for the knee (bounded()).
			 * @throws std::invalid_argument as BandProfile::check(), for ends
			 *         away from alpha and 1 - alpha, naming both, or, for the
			 *         knee, as bandEdgeKneeKnots() does, a zero edge value
			 *         among them.
			 */
			BandProfile apply( BandProfile const &band ) const;

			/**
			 * apply() with the profile's sign checked, on the knots the source
			 * will read: a VANISHING profile must be non-negative and a HELD
			 * one must keep its band edge's sign, through every extended
			 * interval's cubic -- which the knee does by construction, for
			 * any slope. omega is held and may change sign (@a signFree): its
			 * sign is a direction, not a positivity.
			 * @throws std::invalid_argument naming the side, the component and
			 *         the edge's value and slope, and what would fix it.
			 */
			BandProfile extend( BandProfile const &band, bool signFree = false ) const;

			/**
			 * WHAT extend() CHECKS, REPORTED AND NOT REFUSED: each side's sign,
			 * inner then outer, each component in order. Read on the knots
			 * apply() makes, so it is the sign of the profile the source reads.
			 * @throws std::invalid_argument as apply() does; never for a sign.
			 */
			std::vector<BandEdgeSign> signs( BandProfile const &band ) const;

			/// The derivative of apply() at @a band in @a direction, on apply(
			/// band )'s knots: apply( direction ) where the map is linear, and
			/// the knee's exact Jacobian at @a band, its layout held, where it
			/// is not. @a direction must be on @a band's knots.
			BandProfile derivative( BandProfile const &band, BandProfile const &direction ) const;

			/**
			 * THE TRANSPOSE: for @a cotangent on apply( band )'s knots, the
			 * cotangent on @a band's, derivative()'s adjoint at @a band, so that
			 * < cotangent, derivative( band, u ) > = < transpose( band, cotangent ), u >
			 * with < , > the sum over knots and components of value times
			 * value plus derivative times derivative.
			 */
			BandProfile transpose( BandProfile const &band, BandProfile const &cotangent ) const;

			/// extend( band ) as a meq::ProfileTable in psi_N, for width 1.
			ProfileTable table( BandProfile const &band, bool signFree = false ) const;

			/// The vanishing power, edge order + 1, or zero where held.
			int power() const { return profileKind == BandEdgeKind::Vanishing ? given.edgeOrder + 1 : 0; }

		private:
			struct SideKnots;
			void checkEnds( BandProfile const &band, char const *who ) const;
			/// One side's knots off the band at @a band: their t, and for each
			/// component the value and slope in t and their derivatives in
			/// ( v, w, kappa ).
			SideKnots sideKnots( BandProfile const &band, int side ) const;
			/// The map's derivative at @a band applied to @a direction, which
			/// is @a band itself for apply().
			BandProfile map( BandProfile const &band, BandProfile const &direction, bool image,
			                 std::size_t *innerCount = nullptr, std::size_t *outerCount = nullptr ) const;
			/// signs() on @a extended, apply( @a band ), whose sides hold
			/// @a counts knots off the band.
			std::vector<BandEdgeSign> signsOf( BandProfile const &band, BandProfile const &extended,
			                                   std::size_t const ( &counts )[ 2 ] ) const;

			BandEdgeOptions given;
			BandEdgeKind profileKind;
			bool knee;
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
