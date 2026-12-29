#ifndef MEQ_ROTATINGSOURCE_HPP
#define MEQ_ROTATINGSOURCE_HPP

#include "ClosureTable.hpp"
#include "Profiles.hpp"
#include "Source.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <cstddef>
#include <memory>
#include <vector>

/*
 * The Grad-Shafranov source for a plasma in sonic toroidal rotation.
 *
 * The equation is refs/RotatingGK.pdf eq (136) -- Abel, Plunk, Wang, Barnes,
 * Cowley, Dorland & Schekochihin, Rep. Prog. Phys. 76 (2013) 116201 -- closed by
 * its (96) for the poloidal density variation and (97) for the electrostatic
 * potential phi_0 that holds quasineutrality against it. docs/rotation.rst is
 * the derivation -- the equation written out, the collapse below, and the unit
 * and sign conventions against the source paper.
 *
 * WHAT ROTATION CHANGES, AND IT IS ONE THING: the density is no longer a flux
 * function. Centrifugal force sweeps heavy species to the outboard side, and an
 * electrostatic potential arises to stop that separating the charges. So
 *
 *     n_s( R, psi ) = n_s0( psi ) exp[ m_s omega^2 ( R^2 - R_ref^2 )/2T_s
 *                                      - Z_s e phi_0/T_s ]          (96)
 *     Sum_s Z_s n_s( R, psi ) = 0                                   (97)
 *
 * and (97) is what determines phi_0 at each ( R, psi ). Everything else about
 * MEQ is untouched: the operator, the discretisation, tau, the hybridization,
 * the estimator, the adaptive loop and the curved boundary all stay as they are.
 * meq::Source's signature already carries R, which is the whole reason a
 * non-flux-function density needs no interface change anywhere in the solver.
 *
 * THE GAUGE IS FREE AND THIS CLASS TAKES THE LOCAL ONE. RoPP fixes phi_0 by
 * <phi_0>_psi = 0 and says at its (59) that this is a convention rather than a
 * closure -- "we can add any function of psi to it". That choice would make
 * phi_0 proportional to R^2 - <R^2>_psi, a flux-surface average of the unknown
 * on every surface, which MEQ has no machinery for and which buys nothing
 * physical. This class instead pins
 *
 *     phi_0( R_ref, psi ) = 0
 *
 * with R_ref a CONSTANT -- the geometric axis, given to the constructor, not the
 * magnetic axis and not an average. Two consequences, both good: F is a
 * pointwise function of ( R, z, psi ), and n_s0 is then the PHYSICAL density of
 * species s on the curve R = R_ref, which is a quantity a user can state and
 * another code can be compared against. Li & Zhu (Comput. Phys. Commun. 260
 * (2021) 107264) make the same choice independently, referencing their exponent
 * to the magnetic axis.
 *
 * A MIRROR TAKES THE OTHER LOCAL GAUGE, Gauge::Midplane:
 *
 *     phi_0( R_0( psi ), psi ) = 0
 *
 * with R_0( psi ) each surface's own crossing of z = 0, so n_s0 is the density
 * where the surface crosses the midplane. Why (docs/rotation.rst, The midplane
 * gauge): the fixed-radius transfer carries
 * exp( m_s omega^2 ( R_ref^2 - R_0^2 )/2T_s ),
 * an exponent LINEAR IN THE SPECIES MASS, and at M = 6 carbon's n_s0 spans 1e216
 * against a double's exp( 709.8 ); under the midplane gauge that exponent is
 * zero on every surface by construction. It is a mirror's gauge only, because
 * z = 0 crosses a tokamak surface twice and the condition is then not one per
 * surface; a mirror's psi is monotone along the midplane, which is the
 * PRECONDITION tabulateMidplaneCrossing() checks rather than assumes.
 *
 * WHAT IT COSTS IS THE PROPERTY THE PARAGRAPH ABOVE ADVERTISES. R_0( psi ) is a
 * functional of the solution, so F stops being a pointwise function of
 * ( R, z, psi ) alone. The solver makes it one again by making R_0 at a set of
 * knots unknowns of the Newton -- GradShafranovSolver::setMidplaneGaugeKnots()
 * -- with crossingThroughKnots() the table at every residual and
 * crossingDerivatives() the columns, so every derivative below is exact for
 * the table in hand and the Jacobian carries R_0's dependence on the field.
 * Freezing a table tabulated once per iteration instead leaves that dependence
 * out and makes Newton linear -- MEASURED and retired,
 * [M-283](MEASUREMENTS.md#m-283).
 *
 * A FIXED CURVE IS A GAUGE TOO, AND IT KEEPS F POINTWISE: Gauge::FixedCurve,
 *
 *     phi_0( R_g( psi ), psi ) = 0
 *
 * on a curve R_g given once and never moved. A gauge pin does not have to lie
 * on the surface it labels -- quasineutrality fixes phi_0( R, psi ) pointwise
 * for any ( R, psi ), which is why R = R_ref is a gauge on a mirror whose
 * surfaces never reach it -- so any KNOWN R_g( psi ) is one, F is again a
 * pointwise function of ( R, z, psi ), and the derivatives below are exact
 * for it with nothing frozen. The solver gives a curveless normalised source
 * the VACUUM field's own midplane crossing, R_0vac( Psi ), before its first
 * residual and never again: n_s0 is then the density where the vacuum's
 * surface crossed z = 0, and the transfer to the true midplane is
 * exp( m_s omega^2 ( R_0vac^2 - R_0^2 )/2T_s ) -- only the plasma's own
 * displacement of its surfaces, not the machine's span of radii.
 * docs/rotation.rst, The vacuum-midplane gauge;
 * [M-281](MEASUREMENTS.md#m-281).
 *
 * THE PRICE OF THE GAUGE IS THAT TWO SETS OF n_s0 DIFFERING BY IT DESCRIBE THE
 * SAME PLASMA. Anyone comparing profiles against RoPP's own notation, against a
 * gyrokinetic code or against a transport code has to know which convention each
 * is in. That is the one part of the gauge freedom that is not a simplification.
 *
 * WHAT F IS. Differentiating p = Sum_s n_s T_s at fixed R, the dphi_0/dpsi terms
 * collect into -e ( dphi_0/dpsi ) Sum_s Z_s n_s, which vanishes IDENTICALLY by
 * (97). What is left is exactly (136)'s brace plus its omega omega' term, so
 *
 *     F( R, z, psi ) = mu0 R^2 dp/dpsi|_r + g g'
 *
 * which is meq::MHDSource's shape with an R-dependent p. The residual therefore
 * needs phi_0 but never its psi-derivative; only the Jacobian does. Checked two
 * ways: it is RoPP's own force balance (128), and at omega -> 0 it gives RoPP
 * (243), which is the static equation MEQ already solves.
 *
 * UNITS AND SIGN, pinned deliberately because two sign errors have already been
 * found in the papers MEQ does follow. RoPP is Gaussian, with the 4 pi of (136)
 * and the c of (135); MEQ is SI, so 4 pi -> mu0 and RoPP's I is MEQ's g = R B_phi.
 * RoPP (135) is j.grad(phi) = -( c/4 pi R^2 ) Delta* psi, so (136) reads
 * Delta* psi = -4 pi R^2 { ... }, so F = -Delta* psi = +mu0 R^2 { ... } -- the
 * same positive convention meq::MHDSource uses. RoPP's psi is poloidal flux per
 * radian, from its (31) B = I grad(phi) + grad(psi) x grad(phi), which is what
 * MEQ's g g' in T^2 m^2 per Wb/rad already assumes and what EQDSK tabulates.
 */

namespace meq
{

	/// The most species meq::RotatingSource will carry. A cap rather than a
	/// vector so that the per-quadrature-point work allocates nothing and needs
	/// no mutable scratch, which a source evaluated from a threaded assembly
	/// must not have. Eight covers a main ion, a bulk impurity, a seeded
	/// impurity, an alpha population and electrons with room to spare.
	inline constexpr std::size_t maxSpecies = 8;

	/// (97)'s ROOT FIND STOPS where | Sum_s Z_s n_s | is this fraction of
	/// Sum_s | Z_s n_s |: 45 eps in double, so quasineutrality holds at every
	/// point to that, and phi with it (MANTA-EQUILIBRIUM-PLAN.md section 8.5).
	inline constexpr double quasineutralityRootTolerance = 1.0e-14;

	/**
	 * THE LARGEST BOLTZMANN EXPONENT A_s A POINT MAY CARRY: half the natural
	 * log of the largest double, so e^{A_s} times a density, a temperature and
	 * mu0 R^2 stays finite. Beyond it the source refuses the point by name
	 * rather than overflow. A_s is bounded wherever the Mach number is, so
	 * only an infinite Mach number at a label reaches it -- a table whose T
	 * vanishes there faster than omega^2 -- and only at a point outside its surface's midplane crossing, where
	 * the centrifugal energy is positive; inside, A_s goes to minus infinity
	 * and n_s e^{A_s} vanishes faster than any power of the distance to the
	 * label (docs/rotation.rst, *Vanishing temperatures and rotation*).
	 */
	inline double const maxBoltzmannExponent = 0.5*std::log( std::numeric_limits<double>::max() );

	/**
	 * One plasma species: its constants, its temperature and its density on the
	 * reference curve.
	 *
	 * A plain value type with no MFEM in it, for the same reason meq::Profile and
	 * meq::Source have none -- so that the physics can be unit tested without the
	 * library.
	 */
	struct Species
	{
		/// Particle mass in kg. Must be finite and positive.
		double mass = 0.0;

		/// Charge in units of e, signed and dimensionless: +1 for a proton, -1
		/// for an electron, +6 for fully stripped carbon. Must be non-zero.
		double charge = 0.0;

		/// T_s( psi ) in JOULES, not eV and not keV. Must not be null, and must
		/// be positive everywhere the solve reaches -- a species with a
		/// non-positive temperature has no Maxwellian.
		std::shared_ptr<Profile const> temperature;

		/// n_s0( psi ) in m^-3: the density of this species ON THE CURVE
		/// R = R_ref -- or, under RotatingSource::Gauge::Midplane, where each
		/// flux surface crosses z = 0, and under Gauge::FixedCurve on R = R_g
		/// ( psi ), the vacuum's crossing -- which in the local gauges of this file
		/// is what N_s of RoPP (96) reduces to. Must not be null.
		std::shared_ptr<Profile const> density;
	};

	/**
	 * THE MIDPLANE CROSSING R_0( x ) OF EVERY FLUX SURFACE x IN [ lower, upper ],
	 * as a Hermite table on uniform knots: each knot's R_0 by a ROOT FIND on
	 * x( R, 0 ) = x_i, and its slope by the inverse function theorem,
	 * dR_0/dx = 1/( dx/dR ) at R_0, with dx/dR read off the field rather than
	 * differenced.
	 *
	 * @param field  x( R, 0 ) and dx/dR in the flux variable the caller's
	 *               profiles take -- PHYSICAL psi for meq::RotatingSource, Psi
	 *               for the normalised one, which converts before calling this.
	 * @param rMin, rMax  the radii along z = 0 to search.
	 * @param lower, upper  the range of x to tabulate; [ 0, 1 ] for a support.
	 * @param intervals  the knot count less one. The Hermite error is
	 *               h^4 R_0''''/384, and R_0 behaves like sqrt( x ) near the
	 *               inner label; the default holds it far below the
	 *               discretisation's error, which RotatingMirror's midplane
	 *               suite measures by doubling it.
	 * @param samples  how many points along [ rMin, rMax ] bracket the roots
	 *               and judge monotonicity.
	 * @param threaded  the samples and the knots shared over the OpenMP
	 *               threads, which the caller asks only of a field that is
	 *               safe to call from several at once (and on the host loops'
	 *               terms, meq::hostLoopsAreSafe()). Each sample and each knot
	 *               is its own, and the first failure in the serial order is
	 *               the one thrown, so the table and its errors are the
	 *               serial ones at any thread count.
	 *
	 * **THE PRECONDITION IS CHECKED, NOT ASSUMED.** The samples carrying x in
	 * [ lower, upper ], with one beyond each end, must lie in the domain without
	 * a gap, x must be STRICTLY monotone across them, and dx/dR must carry that
	 * sense at every one inside: then each surface crosses z = 0 once and R_0 is
	 * a function. A tokamak fails it -- z = 0 crosses each surface inboard and
	 * outboard of the axis -- and so does a mirror whose midplane flux has
	 * folded.
	 *
	 * @throws std::invalid_argument for a non-finite or empty range, or fewer
	 *         than two intervals or samples.
	 * @throws std::runtime_error if the precondition fails, or if the midplane
	 *         inside [ rMin, rMax ] does not reach every x in [ lower, upper ].
	 */
	/// tabulateMidplaneCrossing()'s default knot intervals and samples.
	inline constexpr unsigned int midplaneCrossingIntervals = 1024;
	inline constexpr unsigned int midplaneCrossingSamples = 4096;

	std::shared_ptr<SplineProfile const> tabulateMidplaneCrossing(
		MidplaneField const &field, double rMin, double rMax,
		double lower, double upper,
		unsigned int intervals = midplaneCrossingIntervals, unsigned int samples = midplaneCrossingSamples,
		bool threaded = false );

	/**
	 * HOW LARGE F MAY STAND AT A LABEL, against its own peak, before a box
	 * run says so: the bound on RotatingSource::LabelCheck::relative, and the
	 * amplitude MR-4a accepts geq's own state at. Above it the run warns, on
	 * the answer's crossings, that the jump costs the order -- psi_h at
	 * min( k + 1, j + 1.5 ), j = 0 for a jump (EDGE-NEWTON-PLAN.md section 0,
	 * CE-8) -- and nothing else on the exact cut rule, which integrates the
	 * jump and whose Jacobian carries each label's edge term. Only with the
	 * cut rule off ([discretisation] CutRule = false, as a rotating box runs
	 * under a Device) is the edge term missing, and there
	 * NormalisedRotatingSource::setVacuumMidplaneField() refuses such a
	 * profile set on the vacuum's fixed curve before the solve. MEASURED on
	 * the fixed rule: F at a label at 1e-3 of its peak leaves Newton
	 * quadratic in three steps; [M-281](MEASUREMENTS.md#m-281).
	 */
	inline constexpr double labelTolerance = 1.0e-6;

	/**
	 * R_0( x ) THROUGH ITS VALUES AT @a basis's KNOTS, as the bordered midplane
	 * gauge's table (GradShafranovSolver::setMidplaneGaugeKnots()): the C^2
	 * spline of W = R_0^2/2 through W_k = R_0k^2/2, read back as
	 * R_0 = sqrt( 2W ), R_0' = W'/R_0 and R_0'' = ( W'' - R_0'^2 )/R_0. So
	 * RotatingSource's half-delta, which reads R_0^2/2, R_0 R_0' and
	 * R_0'^2 + R_0 R_0'', sees W, W' and W'' to round-off, and
	 * dW/dR_0k = R_0k phi_k exactly.
	 *
	 * W AND NOT R_0 BECAUSE W IS NEARLY LINEAR IN THE FLUX: psi ~ B R^2/2 in a
	 * uniform field, so the interpolant's h^4 error is set by the field's
	 * curvature and the plasma's own, not by the square root.
	 * [M-283](MEASUREMENTS.md#m-283) measures the two.
	 *
	 * @throws std::invalid_argument for a null basis, a count that is not its
	 *         size, or a crossing that is not finite and positive.
	 */
	std::shared_ptr<Profile const> crossingThroughKnots(
		std::shared_ptr<CardinalSpline const> basis, std::vector<double> const &crossings );

	/**
	 * Sum_s Z_s n_s0( psi ), which charge neutrality on R = R_ref requires to
	 * vanish.
	 *
	 * Exposed because it is the quantity meq::RotatingSource's constructor
	 * checks, so a caller can see why a set was refused, and because it is what a
	 * configuration layer should drive to zero rather than asking the user to.
	 */
	double chargeNeutralityResidual( std::vector<Species> const & species, double psi );

	/**
	 * The density profile that charge neutrality implies for one species, given
	 * all the others.
	 *
	 * WHY THIS EXISTS RATHER THAN A CHECK ALONE. Fixing the gauge removes exactly
	 * one function's worth of freedom from the set of densities -- the
	 * transformation phi_0 -> phi_0 + delta( psi ), n_s0 -> n_s0 exp( Z_s e
	 * delta/T_s ) leaves every physical quantity alone -- so for n species there
	 * are n - 1 independent density flux functions. For two species that is one,
	 * which is the familiar statement. Asking a user to supply n profiles that
	 * happen to satisfy a constraint invites them to supply n that do not.
	 *
	 * The returned profile is -( 1/Z_index ) Sum_{s != index} Z_s n_s0, and its
	 * prime() and doublePrime() are the matching combinations, so it is exact at
	 * every level rather than differenced.
	 *
	 * The nominated species' own density is never read, so it may be null when
	 * this is called -- which is what lets a caller fill the set in one pass.
	 *
	 * @throws std::out_of_range if @a index is not a species.
	 * @throws std::invalid_argument if the nominated species has zero charge, if
	 *         fewer than two species are given, or if any density OTHER than the
	 *         nominated one is null.
	 */
	std::shared_ptr<Profile const> neutralisingDensity( std::vector<Species> const & species, std::size_t index );

	class RotatingSource;

	/**
	 * ONE SPECIES' PRESSURE BRACKET READ FROM A KINETIC CLOSURE
	 * (ANISOTROPY-PLAN.md AN-6e), geq's fast_fraction and get_dp_par_dpsin().
	 *
	 * A species' part of F/( mu0 R^2 ) is its distribution's psi-derivative at
	 * fixed energy and magnetic moment and the drive of its rotation. For a
	 * Maxwellian n = N exp( -chi ), chi = ( Z e Phi - m omega^2 R^2/2 )/T, the
	 * first is the BRACKET
	 *
	 *     b = n T [ N'/N + ( 1 + chi ) T'/T ]
	 *       = ( n T )'|_R + Z n ( e Phi )'|_R - m n R^2 omega omega',
	 *
	 * and the second m n R^2 omega omega'. The closure takes @a fraction w of
	 * b out and puts w S( Psi, |z| ) in its place. The density stays the
	 * Boltzmann one in the quasineutrality and in the rotation's drive.
	 *
	 * ONE SPECIES' BRACKET DEPENDS ON THE POTENTIAL'S GAUGE, which the sum
	 * over species does not: Phi -> Phi + g( psi ) adds Z n e g', and only
	 * Sum_s Z_s n_s = 0 removes it. So the table has a gauge, and
	 * @a pinned says which: Phi is the potential in which that species'
	 * chi vanishes on the gauge's curve, so that its N is its density there,
	 *
	 *     e Phi = e phi_0 + m_p omega^2 R_*^2/( 2 Z_p ).
	 *
	 * geq pins the electrons.
	 */
	struct SpeciesClosure
	{
		/// The species whose bracket is replaced.
		std::size_t species = 0;
		/// The species whose flux density is its density on the gauge's curve.
		std::size_t pinned = 0;
		/// w.
		double fraction = 1.0;
		/// S, in Pa per unit of the flux variable the source's profiles are in.
		std::shared_ptr<ClosureTable const> bracket;
	};

	/**
	 * n_s( R_c( x ), x ) ALONG A CURVE, as a Hermite table on the curve's own
	 * knots: one species' density where the curve meets each surface, its
	 * slope the chain rule dn_s/dpsi + ( dn_s/dR ) R_c' with both partials
	 * analytic. On the solved state's own midplane crossing it is the TRUE
	 * midplane density whatever gauge the source was posed in -- which is the
	 * relabelling the output carries, and the table that poses the same
	 * plasma in Gauge::Midplane. [M-282](MEASUREMENTS.md#m-282).
	 *
	 * @param curve  R_c at each knot, in @a source's flux variable.
	 * @throws std::out_of_range if @a index is not a species.
	 */
	std::shared_ptr<SplineProfile const> densityOnCurve( RotatingSource const &source,
		std::size_t index, SplineProfile const &curve );

	/**
	 * The rotating Grad-Shafranov source.
	 *
	 * WHY THIS IS NOT A GENERALISED meq::MHDSource. That class stores the
	 * pre-multiplied PRODUCTS p' and g g' precisely so that no chain rule exists
	 * to get wrong: F is one profile evaluation and dF/dpsi is one prime(). The
	 * trick is unavailable here, because p depends on the density, the
	 * temperatures and omega separately and on R as well, so there is no product
	 * to pre-store. Two classes with different invariants, not one class with a
	 * flag -- and meq::MHDSource remains the omega = 0 path.
	 *
	 * IT COSTS A THIRD DERIVATIVE LEVEL, which is why meq::Profile grew
	 * doublePrime(). F is already dp/dpsi, so the Jacobian is d2p/dpsi2 and every
	 * input profile is asked for two derivatives. There is no reparametrisation
	 * that avoids it; see Profile::doublePrime.
	 *
	 * TWO CLOSURES, AND THE CHOICE IS NOT NUMERICAL. With exactly two species
	 * (97) is linear in phi_0 after taking logarithms, so the whole closure is a
	 * closed form: no root find, no inner tolerance, no implicit
	 * differentiation. Three or more needs a safeguarded scalar Newton per
	 * evaluation point and phi_0's two psi-derivatives by implicit
	 * differentiation. Both are implemented and Closure::Automatic picks the
	 * cheap one when it applies; Closure::RootFind can be forced at two species
	 * so that a test can drive the same problem down both paths and require the
	 * same answer, which is what says the general path is right.
	 */
	class RotatingSource : public Source
	{
		public:
			/// How (97) is solved for phi_0.
			enum class Closure
			{
				Automatic,  ///< ClosedForm at two species, RootFind above.
				ClosedForm, ///< Two species only; refused for more.
				RootFind    ///< Any number, and the cross-check at two.
			};

			/**
			 * WHERE phi_0 IS PINNED ON EACH FLUX SURFACE, and so where each
			 * n_s0 is the physical density. See the file comment.
			 */
			enum class Gauge
			{
				/// phi_0( R_ref, psi ) = 0 at a CONSTANT R_ref. The default,
				/// and every tokamak's.
				FixedRadius,
				/// phi_0( R_0( psi ), psi ) = 0 at each surface's own midplane
				/// crossing, tabulated by setMidplaneCrossing(). A mirror's.
				Midplane,
				/// phi_0( R_g( psi ), psi ) = 0 on a FIXED curve, given once by
				/// setMidplaneCrossing() and never replaced; the solver gives a
				/// normalised source the vacuum's midplane crossing. A mirror's,
				/// with an exact Jacobian.
				FixedCurve
			};

			/**
			 * THE BOX'S PRECONDITION ON A CURVE, F -> 0 AT BOTH LABELS, as
			 * labelCheck() measures it. |F|/R is mu0 j_phi.
			 */
			struct LabelCheck
			{
				/// max |F|/R along the curve, at ( R_g( x ), x ) for x in [ 0, 1 ].
				double peak = 0.0;
				/// max |F|/R at x = 0 and at x = 1, over R in ( 0, R_g( x ) ]: each label
				/// at every radius its surface can reach.
				double worst = 0.0;
				/// worst/peak; zero where both vanish.
				double relative = 0.0;
				/// Where worst is: the label, 0 or 1, and the radius.
				double label = 0.0;
				double radius = 0.0;
				/// worst at each label alone, [ 0 ] at x = 0 and [ 1 ] at x = 1.
				std::array<double, 2> worstAt{};
			};

			/**
			 * @param species  exactly two, of opposite charge sign, satisfying
			 *                 charge neutrality on R = R_ref.
			 * @param omega    the rigid rotation frequency omega( psi ) in rad/s.
			 *                 May be null, which means omega = 0 and reduces this
			 *                 source to meq::MHDSource's equation.
			 * @param ggPrime  the single product g dg/dpsi, in T^2 m^2 per Wb/rad,
			 *                 exactly as meq::MHDSource takes it. Must not be null.
			 * @param referenceRadius  R_ref in metres, where phi_0 vanishes and
			 *                 where each n_s0 is the physical density. Must be
			 *                 finite and positive.
			 * @param mu0      so that a run in normalised units can set it to 1.
			 *
			 * @param closure  which route through (97); see Closure.
			 * @param gauge    where phi_0 is pinned; see Gauge. Under
			 *                 Gauge::Midplane and Gauge::FixedCurve
			 *                 @a referenceRadius MUST BE ZERO: neither has a
			 *                 constant radius, and a radius accepted and not
			 *                 read would be a promise it does not keep. The
			 *                 source then answers nothing until
			 *                 setMidplaneCrossing() has given it its curve.
			 *
			 * @throws std::invalid_argument for a null profile, a non-finite or
			 *         non-positive mass, radius or mu0, a zero charge, fewer than
			 *         two species or more than maxSpecies, a species set whose
			 *         charges are all one sign, Closure::ClosedForm asked for
			 *         with more than two species, or a non-zero radius under
			 *         Gauge::Midplane or Gauge::FixedCurve.
			 * @throws std::invalid_argument if charge neutrality on R = R_ref is
			 *         violated. It is checked by sampling n_s0 over [ 0, 1 ], the
			 *         range meq::Profile documents itself on, because the closed
			 *         form below is derived from Z_1 n_10 = -Z_2 n_20 and is
			 *         simply wrong without it. Use neutralisingDensity() to build
			 *         a conforming set rather than hand-balancing one.
			 */
			RotatingSource( std::vector<Species> species,
				std::shared_ptr<Profile const> omega,
				std::shared_ptr<Profile const> ggPrime,
				double referenceRadius,
				double mu0 = vacuumPermeability,
				Closure closure = Closure::Automatic,
				Gauge gauge = Gauge::FixedRadius );

			/**
			 * R_0( psi ), THE MIDPLANE GAUGE'S CROSSINGS, in the flux variable
			 * this source takes, with its two derivatives -- which is what
			 * the midplane gauge differentiates: the exponent's centrifugal
			 * half is m_s omega^2 ( R^2 - R_0^2 )/2T_s, so dA_s/dpsi gains
			 * -m_s omega^2 R_0 R_0'/T_s, and d2A_s/dpsi2 the next term down.
			 * crossingThroughKnots() builds the one the solver installs;
			 * any meq::Profile serves, which is what lets a test install a
			 * closed form.
			 *
			 * Replaced at every residual by the solver -- its knots'
			 * interpolant -- on the master thread, between assemblies, so a
			 * threaded assembly never sees it move. Held by shared pointer so
			 * the replacement is one store.
			 *
			 * UNDER Gauge::FixedCurve IT IS THE CURVE R_g( psi ), given once:
			 * the solver installs the vacuum's crossing only where none has
			 * been given, and replaces nothing.
			 *
			 * @throws std::logic_error under Gauge::FixedRadius, which has no
			 *         crossing to be given.
			 * @throws std::invalid_argument for a null table.
			 */
			void setMidplaneCrossing( std::shared_ptr<Profile const> table );

			/**
			 * F AT BOTH LABELS, x = 0 AND x = 1, ON A CURVE, against its peak.
			 * Where F does not vanish at an edge of the support it jumps
			 * across a contour that cuts elements, which caps the order at
			 * min( k + 1, j + 1.5 ) with j = 0; on the exact cut rule that is
			 * the whole cost, and on the fixed rule the Jacobian also misses
			 * the edge term F delta( Psi ) (meq::labelTolerance).
			 *
			 * KNOWN BEFORE THE SOLVE ON A FIXED CURVE ONLY. In the gauge on
			 * R_g a density flat at a label still carries
			 * -n_s m_s omega^2 R_g R_g'/T_s in dn_s/dpsi wherever omega does
			 * not vanish there, and on a fixed curve R_g' is known in advance,
			 * so F at a label is too. Under Gauge::Midplane the R_0' at a
			 * label is the ANSWER's, and the vacuum's is not an estimate of it
			 * -- [M-281](MEASUREMENTS.md#m-281). Under Gauge::FixedRadius F is
			 * pointwise and reads no curve: the curve gives only the radii, the
			 * peak's along it and each label's over ( 0, R( label ) ].
			 *
			 * @param curve  R at each x, in this source's flux variable. The
			 *               source's own table is neither read nor replaced.
			 * @throws std::invalid_argument for a null curve.
			 */
			LabelCheck labelCheck( std::shared_ptr<Profile const> curve ) const;

			/**
			 * |F|/R ALONG A CURVE, at ( R_g( x ), 0, x ): its peak over
			 * x in [ 0, 1 ], on @a samples equal steps and at @a at, and its
			 * value at each of @a at. |F|/R is mu0 |j_phi|, as labelCheck()
			 * reads it. What the band-edge report reads at x = alpha and
			 * 1 - alpha on the solved midplane crossing (meq::Run,
			 * PYTHON-PLAN.md PY-6).
			 *
			 * In every gauge: Gauge::FixedRadius reads no curve and is
			 * evaluated as it stands; the crossing gauges on a copy carrying
			 * @a curve, as labelCheck() does.
			 *
			 * @throws std::invalid_argument for a null curve or fewer than two
			 *         samples.
			 */
			struct CurveReading
			{
				double peak = 0.0;
				std::vector<double> values;
			};
			CurveReading sourceAlong( std::shared_ptr<Profile const> curve, std::vector<double> const &at,
			                          int samples = 1024 ) const;

			/**
			 * READ ONE SPECIES' PRESSURE BRACKET FROM A CLOSURE, see
			 * meq::SpeciesClosure. It enters f(), dFdPsi(), d2FdPsi2(), the
			 * slopes in R and z and every derivative of F in a profile or in
			 * the crossing, each exact. pressure(), dPressureDPsi() and the
			 * densities stay the Maxwellian species'. The table is no profile:
			 * profileTables() does not list it.
			 * @throws std::invalid_argument for a species that does not exist,
			 *         a null table or a fraction that is not finite.
			 */
			void setSpeciesClosure( SpeciesClosure closureIn );

			/// What setSpeciesClosure() was given; its table null without one.
			SpeciesClosure const & speciesClosure() const;

			/// The table setMidplaneCrossing() last gave, or null.
			Profile const *midplaneCrossing() const;

			/**
			 * dF/dW AND dF/dW' AT FIXED ( R, psi ), W( psi ) = R_0( psi )^2/2
			 * the HALF SQUARED CROSSING -- the derivatives of f() with respect
			 * to the table's value and slope at this point's psi, the other
			 * profiles and R held -- the columns of
			 * the bordered midplane gauge, GradShafranovSolver::
			 * setMidplaneGaugeKnots(): with R_0 at a set of knots as border
			 * unknowns, F depends on each knot through W and W' alone, and the
			 * chain rule through the interpolant is the solver's.
			 *
			 * W AND NOT R_0, BECAUSE THE EXPONENT READS W. The half-delta is
			 * h = R^2/2 - W and h' = -W', so f() reads the table through W and W'
			 * and nothing else -- R_0'' enters dFdPsi() only. Analytic: the
			 * closed form's shared exponent is C h, and the root find's is
			 * differentiated implicitly through (97) as dPotentialDPsi() is.
			 *
			 * @throws std::logic_error under Gauge::FixedRadius, whose F reads no
			 *         crossing, and as halfDelta() does before a table is set.
			 */
			void crossingDerivatives( double radius, double psi, double &dFdW,
			                          double &dFdWPrime ) const;

			/**
			 * crossingDerivatives() OF dFdPsi(): d( dF/dpsi )/dW, /dW' and
			 * /dW'' at fixed ( R, psi ). dFdPsi() reads the table through
			 * h = R^2/2 - W, h' = -W' and h'' = -W'', so these are minus its
			 * derivatives in the three, by a forward-mode pass seeded on them
			 * through dFdPsi()'s own closure (dFdPsiDual()), the root find's
			 * potential by its implicit step.
			 *
			 * @throws std::logic_error as crossingDerivatives() does.
			 */
			void crossingDerivativesOfDFdPsi( double radius, double psi, double &dW, double &dWPrime,
			                                  double &dWDoublePrime ) const;

			/// F at ( R, z ) for the flux value psi, in the units of
			/// meq::Source::f: mu0 R^2 dp/dpsi|_r + g g', no 1/R applied.
			double f( double radius, double z, double psi ) const override;

			/// dF/dpsi at fixed ( R, z ), which is mu0 R^2 d2p/dpsi2|_r plus the
			/// derivative of g g'. Exact, and checked against a central difference
			/// of f() over a Mach sweep in RotatingSourceTests.
			double dFdPsi( double radius, double z, double psi ) const override;

			/**
			 * d2F/dpsi2 AT FIXED ( R, z ), EXACTLY: dFdPsi()'s closure run once
			 * more in a forward-mode dual whose tangent is every input's own
			 * psi-derivative -- each profile's value, slope and curvature
			 * seeded with its slope, curvature and Profile::thirdPrime(), the
			 * gauge's h, h' and h'' with h', h'' and h''' -- the root find's
			 * potential by its implicit step (dFdPsiDual()). So every profile
			 * must give its thirdPrime(), and a midplane crossing its own;
			 * one that does not is refused there, by name. Always true.
			 */
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;

			/**
			 * dF/d( VALUE ) AND dF/d( SLOPE ) OF EVERY PROFILE AT ( R, psi ),
			 * the others held: what F's dependence on its tables is made of
			 * (MANTA-EQUILIBRIUM-PLAN.md section 4.2). F reads each profile
			 * through its value and slope at psi -- doublePrime() enters
			 * dFdPsi() only -- so these and Profile::tableWeights() are the
			 * whole of dF/d( table entry ).
			 *
			 * EXACT, BY FORWARD-MODE AUTOMATIC DIFFERENTIATION OF THE SAME
			 * CODE f() RUNS: the closures and pressureFrom() are templates on
			 * the scalar, instantiated on double for f() and on Eigen's
			 * AutoDiffScalar here, so there is one expression of F and not a
			 * hand-derived second one to keep in step with it. The root
			 * find's potential is differentiated implicitly through (97) --
			 * one Newton step's worth of tangent at the converged root, the
			 * root itself untouched -- exactly as dPotentialDPsi() is.
			 *
			 * The neutralising species' density is a combination of the
			 * others' (neutralisingDensity()), and its entry here is its own
			 * profile's; Profile::tableWeights() carries it on to the tables
			 * it is made of.
			 */
			struct ProfileSensitivity
			{
				std::array<double, maxSpecies> temperatureValue{};
				std::array<double, maxSpecies> temperatureSlope{};
				std::array<double, maxSpecies> densityValue{};
				std::array<double, maxSpecies> densitySlope{};
				double omegaValue = 0.0;
				double omegaSlope = 0.0;
				/// One: g g' enters F added.
				double ggPrimeValue = 0.0;
			};
			ProfileSensitivity profileDerivatives( double radius, double psi ) const;

			/**
			 * dFdPsi()'S SENSITIVITIES TO EVERY PROFILE'S VALUE, SLOPE AND
			 * CURVATURE at ( R, psi ), unscaled, each other input held: species
			 * s's temperature at 6s to 6s + 2, its density at 6s + 3 to 6s + 5,
			 * omega at 6 maxSpecies to 6 maxSpecies + 2. One forward-mode pass
			 * through dFdPsi()'s own closure, the root find's potential by its
			 * implicit step (dFdPsiDual()). What appendTableDerivativesOfDFdPsiAt()
			 * maps onto tables, and what a source whose profiles are its own
			 * unknowns reads directly (meq::ContentSource).
			 */
			static constexpr std::size_t sensitivityOfDFdPsiWidth = 6*maxSpecies + 3;
			std::array<double, sensitivityOfDFdPsiWidth> profileDerivativesOfDFdPsi( double radius, double psi ) const;

			/**
			 * REPLACE EVERY SPECIES' DENSITY AND omega, the temperatures, g g',
			 * the gauge and its crossing held: what a source whose densities
			 * and rotation are unknowns of the Newton installs before each
			 * residual (meq::ContentSource). Charge neutrality on the gauge's
			 * curve is checked as the constructor checks it.
			 * @throws std::invalid_argument for a wrong count, a null density,
			 *         or a set that violates neutrality; nothing is replaced then.
			 */
			void replaceProfiles( std::vector<std::shared_ptr<Profile const>> densities,
			                      std::shared_ptr<Profile const> omega );

			/// profileDerivatives() at ( R, psi ), times @a scale, through
			/// each profile's tableWeights() at psi: appended to @a out. What
			/// tableDerivatives() here and meq::NormalisedRotatingSource's are.
			void appendTableDerivativesAt( double radius, double psi, double scale,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const;

			bool tableDerivatives( double radius, double z, double psi,
			                       std::vector<SplineProfile const *> const &tables,
			                       std::vector<TableDerivative> &out ) const override;

			/**
			 * appendTableDerivativesAt() OF dFdPsi(): d( dF/dpsi )/d( entry ),
			 * times @a scale, appended to @a out. dFdPsi() reads each profile
			 * through its value, slope and curvature, so a forward-mode pass
			 * through its closure seeded on all three (dFdPsiDual()) and each
			 * profile's tableWeights() and curvatureWeights() are the whole of
			 * it; g g' enters through its slope.
			 */
			void appendTableDerivativesOfDFdPsiAt( double radius, double psi, double scale,
			                                       std::vector<SplineProfile const *> const &tables,
			                                       std::vector<TableDerivative> &out ) const;

			bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const override;
			/// Each species' temperature then density, then omega, then g g'.
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

			/**
			 * dF/dR AND dF/dz AT FIXED psi, exactly. F has no z, and in R
			 *
			 *     dF/dR = 2 mu0 R p' + mu0 R^2 d p'/dR,
			 *     d p'/dR = d( dp/dR )/dpsi = R ( omega^2 rho )',  rho = Sum_s m_s n_s,
			 *
			 * since dp/dR = Sum_s n_s ( m_s omega^2 R - Z_s y_R ) = R omega^2 rho
			 * at fixed psi, the potential's term vanishing with Sum_s Z_s n_s:
			 * centrifugal force balance, in every gauge and closure, the psi
			 * derivative at fixed R. Checked against a fourth-order difference
			 * in RotatingSourceTests.
			 */
			void fSlopes( double radius, double z, double psi, double &dFdR, double &dFdZ ) const;

			/// f(), dFdPsi() and fSlopes() at one point: evaluate()'s answer.
			struct PointEvaluation
			{
				double f = 0.0;
				double dFdPsi = 0.0;
				double dFdR = 0.0;
				double dFdZ = 0.0;
			};

			/**
			 * f(), dFdPsi() AND, WITH @a slopes, fSlopes() AT ONE POINT, FROM ONE
			 * READ OF THE PROFILES, ONE CLOSURE AND ONE PRESSURE -- each equal to
			 * the separate call's to the bit, since those three are this. What a
			 * caller reading F and its derivatives at the same point calls (the
			 * cut rule's inside points, NormalisedRotatingSource::
			 * evaluateInsidePlasma()): the separate calls would each read every
			 * profile, solve the closure and sum the pressure again.
			 */
			void evaluate( double radius, double z, double psi, PointEvaluation &out, bool slopes = true ) const;

			/// Every species' temperature and density, omega and g g'.
			void tableReach( double psiLow, double psiHigh, TableReach &out ) const override;

			// ---- the closure, exposed because it is what FL-1 asserts on ----

			/// e phi_0( R, psi ) in JOULES -- the potential of (97) times the
			/// elementary charge, which is the combination that appears in every
			/// exponent and the one that carries no factor of e. Zero at R = R_ref
			/// -- on R_0( psi ) or R_g( psi ) under the other gauges -- by construction,
			/// exactly.
			double potential( double radius, double psi ) const;

			/// n_s( R, psi ) in m^-3, from (96). At R = R_ref, or R_0( psi ), this
			/// is n_s0( psi ).
			/// @throws std::out_of_range if @a index is not a species.
			double density( std::size_t index, double radius, double psi ) const;

			/// n_s( R, psi ) with its two partial derivatives, d/dR at fixed
			/// psi and d/dpsi at fixed R -- the first through d( e phi_0 )/dR,
			/// by implicit differentiation of (97) as dPotentialDPsi() is. What
			/// densityOnCurve() gives a table's slopes from.
			/// @throws std::out_of_range if @a index is not a species.
			void densityDerivatives( std::size_t index, double radius, double psi,
			                         double &value, double &dRadius,
			                         double &dPsi ) const;

			/// d( e phi_0 )/dpsi at fixed R, by implicit differentiation of (97)
			/// rather than by differencing it. Differencing an inner root find
			/// from outside gives a derivative whose accuracy is the inner
			/// tolerance, which is how a Newton iteration silently degrades from
			/// quadratic to linear with no wrong answer anywhere to point at.
			double dPotentialDPsi( double radius, double psi ) const;

			/// The total pressure Sum_s n_s T_s at ( R, psi ), in Pa. This is the
			/// p whose psi-derivative F is built from.
			double pressure( double radius, double psi ) const;

			/// dp/dpsi at fixed R, in Pa per Wb/rad. F is mu0 R^2 times this plus
			/// g g'; exposed separately so a test can see which half is wrong.
			double dPressureDPsi( double radius, double psi ) const;

			/// The exponent of (96) for one species. AT TWO SPECIES ALL SPECIES
			/// SHARE IT, which is what makes Sum_s Z_s n_s vanish at every R once
			/// it vanishes at R_ref; above two they differ, and the cancellation
			/// is the root find's job instead. Dimensionless, and equal to M^2/2
			/// at the outboard edge in the usual Mach-number sense.
			/// @throws std::out_of_range if @a index is not a species.
			double densityExponent( std::size_t index, double radius, double psi ) const;

			// ---- accessors ----

			std::vector<Species> const & species() const;
			Closure closure() const;
			Gauge gauge() const;
			Profile const * omega() const;
			Profile const & ggPrime() const;
			/// R_ref; zero under Gauge::Midplane and FixedCurve, which have none.
			double referenceRadius() const;
			double mu0() const;

		private:
			// Everything the source needs at one ( R, psi ), in one pass, on the
			// stack. f() and dFdPsi() are called at every quadrature point of
			// every element of every residual evaluation, so this allocates
			// nothing and holds no state between calls.
			//
			// A TEMPLATE ON THE SCALAR, double for f() and dFdPsi() and a
			// forward-mode dual for profileDerivatives(), so both run one
			// expression of F.
			template <typename T>
			struct StateOf
			{
				T potential;             // e phi_0
				T potentialPrime;        // and its two psi-derivatives
				T potentialDoublePrime;
				std::array<T, maxSpecies> exponent;          // A_s of (96)
				std::array<T, maxSpecies> exponentPrime;     // dA_s/dpsi
				std::array<T, maxSpecies> exponentDoublePrime;
			};
			using State = StateOf<double>;

			// Every profile's three levels at one psi: what the closures and
			// the pressure read, and nothing else. Defined in the .cpp.
			template <typename T>
			struct Samples;
			Samples<double> sampleAt( double psi ) const;

			State stateAt( double radius, double psi ) const;
			// The closure on @a x, the profiles' samples at psi, and
			// requireBoltzmannFinite(): what stateAt() and evaluate() read.
			State stateFrom( Samples<double> const & x, double radius, double psi ) const;
			// Refuses an exponent past maxBoltzmannExponent, by name.
			void requireBoltzmannFinite( State const & state, double radius, double psi ) const;
			// The closure alone, no refusal: what the diagnostics read that
			// form no F -- the potential, its slope, an exponent, a density,
			// which reads infinite where e^A passes a double's range.
			State closureAt( Samples<double> const & x, double radius, double psi ) const;
			State closedFormState( Samples<double> const & x, double radius, double psi ) const;
			State rootFindState( Samples<double> const & x, double radius, double psi ) const;

			template <typename T>
			StateOf<T> closedFormFrom( Samples<T> const & x, double radius, double psi ) const;
			// The same at a given half-delta and its two derivatives, which
			// dFdPsiDual() seeds: H is double, or the dual T.
			template <typename T, typename H>
			StateOf<T> closedFormWith( Samples<T> const & x, H const & h, H const & hPrime,
			                           H const & hDoublePrime ) const;
			// The root find proper, in double: e phi_0, and the shifted
			// n_s0 exp( A_s - top ) at it with the shift `top`.
			double rootFindPotential( Samples<double> const & x, double h, double psi,
				std::array<double, maxSpecies> & shifted, double & top ) const;
			// Everything after it: phi_0's derivatives and the exponents,
			// from the root y and the shifted densities there.
			template <typename T, typename H>
			StateOf<T> rootFindFrom( Samples<T> const & x, T const & y,
				std::array<T, maxSpecies> const & shifted, H const & h, H const & hPrime,
				H const & hDoublePrime ) const;
			template <typename T>
			void pressureFromSamples( StateOf<T> const & state, Samples<T> const & x,
				T & p, T & pPrime, T & pDoublePrime ) const;

			// TAKES w OF THE CLOSURE SPECIES' MAXWELLIAN BRACKET (SpeciesClosure)
			// out of p' and p''; nothing without a closure. The table's part is
			// added where F is formed, since it reads z and no profile.
			template <typename T, typename H>
			void removeBracket( StateOf<T> const & state, Samples<T> const & x, double radius, H const & h,
				H const & hPrime, H const & hDoublePrime, T & pPrime, T & pDoublePrime ) const;

			// d/dR of w times that bracket at fixed psi.
			double bracketSlope( State const & state, Samples<double> const & x, double radius, double psi ) const;

			// ( R^2 - R_*^2 )/2 and its two psi-derivatives at fixed R, R_* the
			// gauge's radius: the constant R_ref, whose derivatives vanish, or
			// the tabulated R_0( psi ), whose do not. The one place the two
			// gauges differ; everything downstream is the chain rule through it.
			void halfDelta( double radius, double psi, double & value,
				double & prime, double & doublePrime ) const;

			// h''' at fixed R: zero under a fixed radius, and
			// -( 3 R_0' R_0'' + R_0 R_0''' ) on a crossing, its thirdPrime().
			double halfDeltaThird( double radius, double psi ) const;

			// mu0 R^2 d2p/dpsi2 -- dFdPsi() less g g'' and a closure's table --
			// in the dual type D, @a slope if given mu0 R^2 dp/dpsi,
			// from samples @a x and a half-delta @a h, @a hPrime,
			// @a hDoublePrime seeded as the caller chooses, @a base and
			// @a hValue their values: dFdPsi()'s closure, the root find's
			// potential by its implicit step. What d2FdPsi2(),
			// appendTableDerivativesOfDFdPsiAt() and
			// crossingDerivativesOfDFdPsi() each seed differently.
			template <typename D>
			D dFdPsiDual( double radius, double psi, Samples<D> const & x, Samples<double> const & base,
			              D const & h, D const & hPrime, D const & hDoublePrime, double hValue,
			              D * slope = nullptr ) const;

			// dFdPsiDual() with three tangents, in h, h' and h'', the profiles
			// held: what the crossing's derivatives read.
			template <typename D>
			D crossingPass( double radius, double psi, D * slope = nullptr ) const;

			// p, dp/dpsi and d2p/dpsi2 at fixed R, from a State.
			void pressureFrom( State const & state, double psi,
				double & p, double & pPrime, double & pDoublePrime ) const;

			// Charge neutrality on the gauge's curve, sampled; throws.
			void checkNeutrality() const;

			std::vector<Species> speciesData;
			std::shared_ptr<Profile const> omegaProfile;
			std::shared_ptr<Profile const> ggPrimeProfile;
			double refRadius;
			double permeability;
			Closure closureChoice;
			Gauge gaugeChoice;
			std::shared_ptr<Profile const> midplaneTable;
			SpeciesClosure closureSpecies;
	};

	/**
	 * The rotating source with its profiles given against NORMALISED flux.
	 *
	 * Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd ), and MEQ is fixed boundary
	 * with psi = 0 on Gamma, so Psi = psi/psi_ax -- which makes psi_ax a
	 * functional of the solution and therefore an unknown of the non-linear
	 * system, not an input. meq::NormalisedSource is the interface the solver
	 * closes by a bordered Newton; see CLAUDE_HDGGS.md, "Newton, and the obligation it
	 * creates", before using this.
	 *
	 * IT IS A WRAPPER AND NOT A REIMPLEMENTATION, which is the whole design. A
	 * normalised source has the form F( R, z, psi ) = H( R, z, psi/psi_ax )/psi_ax,
	 * so with the profiles read at Psi the answer is the unnormalised source's,
	 * divided by psi_ax once for f() and TWICE for dFdPsi() -- once for the
	 * profile argument and once for the derivative itself. Every property
	 * RotatingSourceTests establishes for meq::RotatingSource therefore carries
	 * over unchanged, and there is no second copy of the closure to keep in step.
	 *
	 * The profiles mean what they always meant, read at Psi: n_s0( Psi ) is the
	 * density on R = R_ref, T_s( Psi ) is in Joules, omega( Psi ) is in rad/s, and
	 * ggPrime is d( g^2/2 )/dPsi -- note dPsi, not dpsi, which is what the second
	 * factor of 1/psi_ax accounts for.
	 */
	class NormalisedRotatingSource : public NormalisedSource
	{
		public:
			/// Arguments as meq::RotatingSource's, plus the starting psi_ax.
			/// @throws std::invalid_argument for anything RotatingSource refuses,
			///         or a psi_ax that is not finite or is zero.
			NormalisedRotatingSource( std::vector<Species> species,
				std::shared_ptr<Profile const> omega,
				std::shared_ptr<Profile const> ggPrime,
				double referenceRadius,
				double psiAxis,
				double mu0 = vacuumPermeability,
				RotatingSource::Closure closure = RotatingSource::Closure::Automatic,
				RotatingSource::Gauge gauge = RotatingSource::Gauge::FixedRadius );

			/// True under RotatingSource::Gauge::Midplane, which is what makes
			/// the solver's crossings border unknowns.
			bool readsMidplane() const override;

			/**
			 * TABULATE R_0( Psi ) OVER [ 0, 1 ] FROM A FIELD ALONG z = 0, at
			 * the normalisation in force, and hand it to the source underneath:
			 * a table read off a given field -- an answer's, to evaluate on it.
			 * The solver does not call it; its table is its knots'.
			 *
			 * IN Psi, NOT IN psi, AND THAT KEEPS THIS CLASS A PURE WRAPPER. The
			 * inner source's argument is Psi, so a table in Psi keeps
			 * F = S H( Psi )/span with H a function of Psi alone, and
			 * normalisationDerivatives() stays exact for the table in hand
			 * without a term in R_0.
			 *
			 * @throws std::logic_error under Gauge::FixedRadius.
			 * @throws std::runtime_error as tabulateMidplaneCrossing() does, for
			 *         a midplane on which psi is not monotone across the support.
			 */
			void setMidplaneField( MidplaneField const &field, double rMin,
			                       double rMax );

			/// R_0( Psi ) handed to the source underneath as it stands -- the
			/// bordered gauge's interpolant through its knots. In Psi, for the
			/// reason setMidplaneField() tabulates in Psi.
			/// @throws std::logic_error under Gauge::FixedRadius.
			void setMidplaneCrossing( std::shared_ptr<Profile const> crossing ) override;

			/// RotatingSource::crossingDerivatives() at Psi, times the scale and
			/// over the span as f() is; zero outside the plasma.
			/// @throws std::logic_error under Gauge::FixedRadius.
			bool crossingDerivatives( double radius, double z, double psi,
			                          double &dFdW, double &dFdWPrime ) const override;
			/// The same with the support's gate not applied: the cut rule's.
			bool crossingDerivativesInsidePlasma( double radius, double z, double psi,
			                                      double &dFdW, double &dFdWPrime ) const override;
			/// RotatingSource::crossingDerivativesOfDFdPsi() at Psi, times the
			/// scale and over the span squared as dFdPsi() is; zero outside
			/// the plasma. @throws std::logic_error under Gauge::FixedRadius.
			bool crossingDerivativesOfDFdPsi( double radius, double z, double psi, double &dW, double &dWPrime,
			                                  double &dWDoublePrime ) const override;
			bool crossingDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dW,
			                                              double &dWPrime, double &dWDoublePrime ) const override;

			/// RotatingSource::profileDerivatives() at Psi, times the scale
			/// and over the span as f() is, through each profile's table
			/// weights at Psi; zero outside the plasma. Profiles in psi
			/// (setProfilesInFlux()) reach their tables at psi through
			/// meq::FluxTableProfile, which carries its own span factors.
			bool tableDerivatives( double radius, double z, double psi,
			                       std::vector<SplineProfile const *> const &tables,
			                       std::vector<TableDerivative> &out ) const override;
			/// tableDerivatives() with the support's gate not applied: the
			/// cut rule's inside points (EDGE-NEWTON-PLAN.md section 5.1),
			/// where F is fInsidePlasma(). At fixed psi a table moves no edge,
			/// so dR/dT on the cut rule reads these and no edge term.
			bool tableDerivativesInsidePlasma( double radius, double z, double psi,
			                                   std::vector<SplineProfile const *> const &tables,
			                                   std::vector<TableDerivative> &out ) const override;
			/// RotatingSource::appendTableDerivativesOfDFdPsiAt() at Psi, times
			/// the scale and over the span squared as dFdPsi() is; zero
			/// outside the plasma.
			bool tableDerivativesOfDFdPsi( double radius, double z, double psi,
			                               std::vector<SplineProfile const *> const &tables,
			                               std::vector<TableDerivative> &out ) const override;
			bool tableDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi,
			                                           std::vector<SplineProfile const *> const &tables,
			                                           std::vector<TableDerivative> &out ) const override;
			void profileTables( std::vector<SplineProfile const *> &out ) const override;

			/// The source underneath's, over the Psi of [ psiLow, psiHigh ].
			void tableReach( double psiLow, double psiHigh, TableReach &out ) const override;

			/// Both honour setPlasmaSupport(): `F` and `dF/dpsi` are zero
			/// wherever `Psi <= 0`, as meq::NormalisedMHDSource's are -- and,
			/// under setPlasmaSupportShape( PlasmaSupportShape::Box ), wherever
			/// `Psi > 1` or `|z|` is beyond the throat, which is the support a
			/// MIRROR needs and the reason this source is the one the mirror
			/// path uses. normalisationDerivatives() is gated identically, so
			/// the three never disagree about where the plasma is.
			///
			/// THE DIAGNOSTICS BELOW DELIBERATELY DO NOT. potential(), density()
			/// and pressure() report what the profiles say at a flux value, which
			/// is a question about the profiles and not about where the plasma
			/// is; confining them would make a caller unable to ask.
			///
			/// BOTH CARRY setCurrentScale()'s FACTOR, as
			/// meq::NormalisedMHDSource's do. The contract is "scale the plasma
			/// term", and `[source] Type = "rotating"` accepts `PlasmaCurrent`,
			/// so a source that ignored it would give a current border that
			/// cannot respond to its own unknown.
			double f( double radius, double z, double psi ) const override;
			double dFdPsi( double radius, double z, double psi ) const override;

			/// ANALYTIC, AND THE CLOSURE IS NOT DIFFERENTIATED AGAIN TO GET IT.
			///
			/// This class is a pure wrapper -- `F = S H( Psi )/span` with
			/// `H = inner.f` and `inner.dFdPsi` already equal to `dH/dPsi` -- so
			/// the normalisation enters only through `Psi` and the overall
			/// `1/span`, and meq::NormalisedMHDSource's algebra applies verbatim.
			/// Whatever the species root find cost to differentiate has been
			/// paid inside `inner.dFdPsi()`.
			///
			/// It matters because the alternative is a DIFFERENCE, which
			/// perturbs the normalisation, which moves the edge, so it straddles
			/// a kink rather than measuring a derivative -- and because
			/// GradShafranovSolver::assembleCurrentNormalisationCorner() reaches
			/// for it too, where until it existed the fallback was a silent zero
			/// rather than a difference.
			bool normalisationDerivatives( double radius, double z, double psi,
			                               double &dFdAxis,
			                               double &dFdBoundary ) const override;

			/// S inner.d2FdPsi2( Psi )/span^3; zero outside the plasma.
			bool d2FdPsi2( double radius, double z, double psi, double &out ) const override;
			bool d2FdPsi2InsidePlasma( double radius, double z, double psi, double &out ) const override;

			/// normalisationDerivatives()' algebra one level up, with H' and
			/// H'' inner.dFdPsi() and inner.d2FdPsi2(): -S ( H'' Psi + 2 H' )/span^3
			/// and S ( H'' ( Psi - 1 ) + 2 H' )/span^3; zero for profiles in psi
			/// (setProfilesInFlux()), whose F no label enters, and outside the
			/// plasma.
			bool normalisationDerivativesOfDFdPsi( double radius, double z, double psi, double &dAxis,
			                                       double &dBoundary ) const override;
			bool normalisationDerivativesOfDFdPsiInsidePlasma( double radius, double z, double psi, double &dAxis,
			                                                   double &dBoundary ) const override;

			/// THE CUT RULE'S (EDGE-NEWTON-PLAN.md sections 5.1 and 1.9):
			/// f(), dFdPsi() and normalisationDerivatives() with the support's
			/// gate not applied, and F's slopes in R and z. The whole of F is
			/// the plasma term here, so the borders' scaled forms are these, and
			/// each label's jump is F at that label's flux. In Gauge::Midplane
			/// the knot columns read a cut element's inside rule through
			/// crossingDerivativesInsidePlasma().
			bool admitsCutEdge() const override;
			double fInsidePlasma( double radius, double z, double psi ) const override;
			double dFdPsiInsidePlasma( double radius, double z, double psi ) const override;
			void normalisationDerivativesInsidePlasma( double radius, double z, double psi,
			                                           double &dFdAxis, double &dFdBoundary ) const override;
			/// RotatingSource::fSlopes() at Psi, scaled as f() is.
			void fInsidePlasmaSlopes( double radius, double z, double psi, double &dFdR,
			                          double &dFdZ ) const override;
			/// The four above from one RotatingSource::evaluate() at Psi,
			/// each to the bit.
			void evaluateInsidePlasma( double radius, double z, double psi, unsigned parts,
			                           InsideEvaluation &out ) const override;

			/// @throws std::invalid_argument if psi_ax is not finite or is zero:
			///         Psi = psi/psi_ax is undefined there, and a solver that has
			///         wandered onto psi_ax = 0 should say so rather than return
			///         infinities.
			void setNormalisation( double psiAxis, double psiBoundary ) override;
			using NormalisedSource::setNormalisation;
			double normalisation() const override;
			double boundaryNormalisation() const override;

			// Diagnostics, taking PHYSICAL psi and converting internally, so that
			// a caller never has to remember which of the two it is holding.

			double potential( double radius, double psi ) const;
			double density( std::size_t index, double radius, double psi ) const;
			double pressure( double radius, double psi ) const;

			/// True under RotatingSource::Gauge::FixedCurve while the source
			/// underneath has no curve, which is what makes the solver call
			/// setVacuumMidplaneField() -- once.
			bool readsVacuumMidplane() const override;

			/**
			 * TABULATE THE GAUGE CURVE R_g( Psi ) OVER [ 0, 1 ] FROM THE
			 * VACUUM ALONG z = 0, NORMALISED BY THE VACUUM'S OWN LABELS, check
			 * F at the labels on it where the solve would miss their edge
			 * terms (@a labelEdgeTerms false: the cut rule off), and give it
			 * to the source underneath for good.
			 *
			 * In Psi, for setMidplaneField()'s reason: the class stays a pure
			 * wrapper, so normalisationDerivatives() is exact -- and with the
			 * curve fixed there is nothing frozen for it to leave out. Against
			 * @a psiAxis and @a psiBoundary, the vacuum's flux at the label
			 * points, so R_g( 1 ) and R_g( 0 ) ARE those points where they lie
			 * on z = 0, whatever normalisation the solve starts from.
			 *
			 * @throws std::logic_error under any gauge but FixedCurve, or once
			 *         the curve is in.
			 * @throws std::runtime_error as tabulateMidplaneCrossing() does.
			 * @throws std::invalid_argument without @a labelEdgeTerms, if
			 *         labelCheck() on the curve finds F at a label above
			 *         meq::labelTolerance of its peak, naming the label and
			 *         the cut rule; the curve is then NOT installed.
			 */
			void setVacuumMidplaneField( MidplaneField const &field, double rMin,
			                             double rMax, double psiAxis,
			                             double psiBoundary, bool labelEdgeTerms ) override;

			/// The source underneath, whose arguments are Psi rather than psi.
			RotatingSource const & unnormalised() const;

			/**
			 * RotatingSource::setSpeciesClosure() on the source underneath, the
			 * table in Psi and in Pa per unit Psi.
			 * @throws std::logic_error for profiles in psi (setProfilesInFlux()),
			 *         whose F no label enters: a table in Psi would put them in.
			 */
			void setSpeciesClosure( SpeciesClosure closure );

			/// The same, to install a midplane table by hand -- what a test of
			/// the gauge does where there is no solver to call
			/// setMidplaneField().
			RotatingSource & unnormalised();

			/**
			 * EVERY PROFILE IS A TABLE IN psi OR A CONSTANT, and `labels` is
			 * what the tables read their map through (meq::FluxTableProfile).
			 * setNormalisation() keeps them current from here on, and
			 * normalisationDerivatives() answers zero inside the plasma: at
			 * fixed psi such a source does not depend on the labels at all, the
			 * moving support aside, whose surface term this interface leaves
			 * out for every source on the precondition setPlasmaSupport()
			 * states. meq::makeNormalisedSource() calls it, having checked the
			 * premise and refused the midplane gauges, whose crossings are
			 * tabulated in Psi.
			 */
			void setProfilesInFlux( std::shared_ptr<FluxLabels> labels );

		private:
			RotatingSource inner;
			double psiAxisValue;
			double psiBoundaryValue = 0.0;
			std::shared_ptr<FluxLabels> fluxLabels;
	};

}

#endif // MEQ_ROTATINGSOURCE_HPP
