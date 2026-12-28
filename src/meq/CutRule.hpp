#ifndef MEQ_CUTRULE_HPP
#define MEQ_CUTRULE_HPP

#include <stdexcept>
#include <vector>

/*
 * AN EXACT RULE ON THE PART OF A TRIANGLE WHERE A POLYNOMIAL IS POSITIVE:
 * stage CE-0 of EDGE-NEWTON-PLAN.md, section 4.
 *
 * The plasma edge on element K is the zero set of the element's own
 * potential, s( psi_h|_K - psi_b ), a polynomial of degree k. With a fixed
 * Gauss rule the source integral JUMPS as quadrature points cross that set,
 * which is why a profile with p'( 0 ) != 0 is not solvable today
 * (CLAUDE_FB.md, *At j = 0*). This class integrates over the set itself.
 *
 *
 * THE METHOD IS FRIES & OMEROVIC (2016, doi:10.1002/nme.5121) AS PUBLISHED
 * ------------------------------------------------------------------------
 *
 * On a reference triangle with valid level-set data (each edge cut at most
 * once, exactly two edges cut), and in the order the paper gives:
 *
 *   1. RECONSTRUCTION. The two edge crossings A, B; an order-m interface
 *      element whose m - 1 inner nodes start equally spaced on the chord AB
 *      (the "linear reconstruction") and move to the zero set by the
 *      Newton-Raphson iteration of their eq. (3.1) along the chord's normal
 *      (their variant 13, which Fries et al. 2017 carry forward).
 *   2. DECOMPOSITION. The triangle falls into a sub-triangle at the lone
 *      corner and a sub-quadrilateral at the other two, each with the
 *      interface element as one side and every other side straight. Their
 *      order-m Lagrange nodes are placed by the transfinite map of Solin,
 *      Segeth and Dolezel (Fries et al. 2017, appendix 7.1, eq. 7.1-7.3; the
 *      quadrilateral's is Gordon and Hall's blending), and each sub-element
 *      is then isoparametric on those nodes.
 *   3. QUADRATURE. Standard Gauss rules mapped onto the sub-elements, and onto
 *      the interface element for the surface rule.
 *   4. RECURSION. Data that is not valid, and a sub-element whose Jacobian is
 *      not positive, are handled by refining the reference element and
 *      treating each child the same way.
 *
 * The interface element, the sub-elements and their nodes are equally spaced
 * Lagrange elements of one order m, as the paper's are.
 *
 *
 * WHAT EDGE-NEWTON-PLAN.md SECTION 4.3 ADDS AROUND IT, AND WHY
 * -----------------------------------------------------------
 *
 * The paper decides validity from the signs at a SAMPLE GRID, and says that
 * this does not guarantee the construction succeeds. A closed curve inside an
 * element is invisible to any grid coarser than it (M-421: a curve of radius
 * 0.04 missed outright). So validity here is CERTIFIED from the Bernstein form
 * of the polynomial, which is this class's input:
 *
 *   * ONE-SIGNED if every Bernstein coefficient is (the convex hull property).
 *   * VALID if the corners split one against two, the two edges at the lone
 *     corner each have exactly one sign change in their edge coefficients and
 *     the third edge none (Descartes' rule in Bernstein form: exactly one
 *     root, and none), and the derivative along the chord's normal is
 *     one-signed. The last makes every search line meet the zero set exactly
 *     once inside the triangle, so the zero set is ONE curve from A to B and
 *     the paper's iteration has a unique root to find. It is what rules out
 *     a closed curve that the corner and edge tests cannot see.
 *   * Anything else is refined, by the same four-way split the paper uses,
 *     each child's coefficients by blossoming (barycentric Bernstein
 *     subdivision, Reuter et al.).
 *
 * And four guards, each the plan's R-number:
 *
 *   * R1. A corner value within `vertexSnap` of the element's coefficient
 *     scale is OUTSIDE, which is insidePlasma()'s strict > 0. (The paper
 *     perturbs such a value by 1e-13.) An edge whose coefficients all are
 *     within it of the child's own scale is no cut: it takes the sign of
 *     the rest of the child where that is one sign, and is outside
 *     otherwise; refined, it would be followed to the depth cap. Two
 *     crossings closer than `chordFloor` are no cut.
 *   * R3. Refinement stops at `maximumDepth`, and a child there is classified
 *     by the sign of its mean (the sum of its coefficients): what is mislaid
 *     is inside a child of area 4^-depth of the element's, which the
 *     default puts at 16 epsilon -- depth 24 in double, 9 in single That
 *     is a cap for a tangency at a POINT, which the refinement follows with
 *     a few children a level. A level set that touches zero along a CURVE
 *     -- a double root, -( x - a )^2, psi_h - psi_b one-signed with a ridge
 *     at zero along an arc -- is one-signed in no child along it and has no
 *     crossing to construct, so the refinement would follow the whole curve
 *     to the cap: twice the children every level, 2^depth in all, which at
 *     depth 24 is more memory than a machine has. There is no zero set
 *     there to integrate to, and build() and classify() refuse it by name
 *     (meq::CutRuleRefusal) once more than `maximumCapped` children have
 *     reached the cap.
 *   * R4. A tiny piece is integrated, never dropped.
 *   * R5. After construction, |phi|/|grad phi| at the surface rule's points
 *     must be below `interfaceTolerance` (in the element's reference length),
 *     or the child is refined: curvature the interface element does not
 *     resolve is refined away rather than integrated wrongly.
 *
 *
 * WHAT IT RETURNS
 * ---------------
 *
 * Reference coordinates throughout, on the triangle (0,0), (1,0), (0,1),
 * which is MFEM's. Volume weights are reference area; the inside and outside
 * rules TILE the triangle exactly, since every sub-element shares the
 * interface element with its partner and every other side is straight. The
 * surface weights are reference arc length, with the unit reference normal
 * pointing INTO the positive side; the caller applies the map. For an affine
 * element `ds = w | A t |`, and for the edge term of EDGE-NEWTON-PLAN.md
 * section 1.4 the coarea form `ds_x/|grad_x psi| = |det J| ds_xi/|grad_xi psi|`
 * needs only the reference gradient.
 *
 * MFEM-FREE, like PlasmaComponent and ExteriorDtN, so CI gates it; and a
 * template on the scalar so that one suite runs in double and in single in
 * every build. The default tolerances scale with the scalar's epsilon.
 *
 * Reentrant: a CutRule is immutable after construction, and build() writes
 * only into the caller's CutQuadrature.
 */

namespace meq
{
	/// The certificate: wholly on the positive side, wholly on the negative
	/// side, or cut.
	enum class CutClass
	{
		Inside,
		Outside,
		Cut
	};

	/// A volume point in reference coordinates, with its reference-area weight.
	template< typename Real >
	struct CutVolumePoint
	{
		Real x;
		Real y;
		Real weight;
	};

	/// A surface point in reference coordinates, with its reference arc-length
	/// weight and the unit reference normal into the positive side.
	template< typename Real >
	struct CutSurfacePoint
	{
		Real x;
		Real y;
		Real weight;
		Real normalX;
		Real normalY;
	};

	/// What one build() did, for the cost table and the tests.
	struct CutRuleCounts
	{
		int levelSetEvaluations = 0;  ///< values and gradients of the polynomial
		int subdivisions = 0;         ///< children refined
		int deepest = 0;              ///< the deepest child reached
		int capped = 0;               ///< children classified at the depth cap (R3)
		int cutLeaves = 0;            ///< children integrated by the construction
		int uncutLeaves = 0;          ///< children certified one-signed
		int snappedCorners = 0;       ///< corner values put outside by R1
		int snappedEdges = 0;         ///< children with an edge on the level set, R1
		int interfaceRefinements = 0; ///< children refined by R5 or a Jacobian
	};

	/// The rules, and the certificate they came with.
	template< typename Real >
	struct CutQuadrature
	{
		CutClass classification = CutClass::Outside;
		std::vector< CutVolumePoint< Real > > inside;
		std::vector< CutVolumePoint< Real > > outside;
		std::vector< CutSurfacePoint< Real > > surface;
		CutRuleCounts counts;
		/// Which of its caller's level sets the rules were built on. CutRule
		/// neither reads nor writes it; meq::SourceIntegrator sets it, 0 for
		/// the support's edge psi_bnd and 1 for a box's inner label psi_inner
		/// (EDGE-NEWTON-PLAN.md section 1.9), so that the edge term and the
		/// borders' edge parts read the jump and the sign of the label that
		/// cuts the element.
		int levelSet = 0;
		/// The interface order m of the construction that built the rules;
		/// meq::SourceIntegrator sets it, where its order ladder chose among
		/// several (CutPlasmaEdge::orderLadder). Zero where nobody did.
		int interfaceOrder = 0;
		/**
		 * THE RULE'S OWN DERIVATIVE, where build() was asked for it
		 * (EDGE-NEWTON-PLAN.md section 1.4): motionCount is then the
		 * polynomial's coefficient count, and each inside and outside point,
		 * in the order of `inside` and `outside`, carries 3 motionCount
		 * entries -- d x/d c_k, then d y/d c_k, then d weight/d c_k, against
		 * each Bernstein coefficient c_k of the polynomial build() was handed.
		 * Exact for the construction: the crossings and the interface nodes
		 * by the implicit function theorem on the root polynomial, the
		 * sub-elements' points and weights by differentiating their maps.
		 * Zero on a child certified one-signed and on R1's and R3's leaves,
		 * whose points the construction does not move with the polynomial.
		 * Where R1 snapped a corner of a cut child (a corner within 45 eps of
		 * the level set) the construction reads the snapped value and the
		 * derivative is the unsnapped polynomial's. Empty, and motionCount
		 * zero, where it was not asked for. The surface rule carries none.
		 */
		int motionCount = 0;
		std::vector< Real > insideMotion;
		std::vector< Real > outsideMotion;
	};

	/**
	 * The construction's parameters. defaults() is the construction
	 * CutRuleTests measures (MEASUREMENTS.md M-424): m = 6, p = 8, and the
	 * guards' tolerances and the depth from the scalar's epsilon. The solver
	 * does not ship it: SourceIntegrator derives m and p for each element
	 * degree from meq::CutPlasmaEdge (meq::cutRuleOptions()), and takes the
	 * depth and R5's tolerance from there, defaulting to these.
	 */
	template< typename Real >
	struct CutRuleOptions
	{
		int interfaceOrder = 6;   ///< m, the interface and sub-element order
		int gaussPoints = 8;      ///< p, Gauss points per direction
		int maximumDepth = 24;    ///< R3; defaults() scales it with epsilon
		/// R3's refusal: the most children the cap may stop before the level
		/// set is refused as touching zero along a curve. 0 derives it at
		/// construction, cutCappedBound() of maximumDepth.
		int maximumCapped = 0;
		Real vertexSnap = 0;      ///< R1, relative to the coefficient scale
		Real chordFloor = 0;      ///< R1, in reference length
		Real interfaceTolerance = 0; ///< R5, in reference length; infinite disables it

		/// m = 6, p = 8; the depth whose children are 16 eps of the element
		/// (24 in double, 9 in single); vertexSnap 45 eps (1e-14 in double),
		/// chordFloor sqrt( eps )/100 (1.5e-10), interfaceTolerance
		/// max( 1e-12, 64 eps ).
		static CutRuleOptions defaults();
	};

	/**
	 * R3'S REFUSAL BOUND, derived where @a requested is 0: twice the leaves a
	 * tangency at a point costs, about eighteen a level (cutDevicePointBound(),
	 * EDGE-NEWTON-PLAN.md section 4.3), so 36 d for the depth cap d. A point's
	 * capped children do not grow with d -- at most 14 in one build() over
	 * CutRuleTests and CutRouteTests, at most 1 over CutSourceJacobian,
	 * CutBorderJacobian, LimiterCurve, CutRuleMultiArc and MirrorBoxCutRule
	 * -- and a curve's double every level, about 1.2 2^d: 300 at d = 8, 4900
	 * at d = 12, so about 600 at single's d = 9 against its bound of 324.
	 * @throws std::invalid_argument for a negative @a requested.
	 */
	int cutCappedBound( int requested, int maximumDepth );

	/// What build() and classify() throw for a level set the refinement would
	/// follow along a curve to the depth cap (R3). What it says names R3, the
	/// children capped and the bound.
	class CutRuleRefusal : public std::runtime_error
	{
		public:
			using std::runtime_error::runtime_error;
	};

	/**
	 * THE GAUSS POINTS PER DIRECTION THAT INTEGRATE A POLYNOMIAL OF DEGREE
	 * @a volumeDegree EXACTLY on the sub-elements of an interface element of
	 * order @a interfaceOrder, wherever the interface element is exact.
	 *
	 * Each sub-element is an order-m map from the square (the triangle's
	 * collapsed), so a degree-q integrand pulls back to degree q m in each
	 * direction and the map's Jacobian adds 2m - 1: p Gauss points are exact
	 * for q m + 2m - 1 <= 2p - 1. The same reading of "degree" as
	 * mfem::SimplexCutIntegrationRules' order, which places Order*m + 2m - 1
	 * along its curve.
	 *
	 * @throws std::invalid_argument for a negative degree or an order below 1.
	 */
	int cutGaussPoints( int volumeDegree, int interfaceOrder );

	/**
	 * THE GAUSS POINTS PER DIRECTION THAT INTEGRATE DEGREE @a volumeDegree TO
	 * THE TOLERANCE THE INTERFACE ELEMENT IS HELD TO, rather than exactly.
	 *
	 * An order-m interface element's degree-j part falls as r^j, which is what
	 * chooses m: r^m is R5's tolerance (cutInterfaceOrderFor()). A degree-q
	 * integrand on the nearly affine map is degree q; taking one of its
	 * factors from the interface's degree-j part raises that by j - 1 and
	 * costs r^j, so what lies past degree q + m - 1, the map's Jacobian aside,
	 * is under r^m, the tolerance. With the Jacobian's own degree that asks
	 * 2p - 1 >= q + m, p = ceil( ( q + m + 1 )/2 ), against cutGaussPoints()'s
	 * q m + 2m - 1, which counts every product of the interface's parts
	 * however small: 8 a direction against 31 at q = 8, m = 6. Equal to it at
	 * m = 1, where the map is affine, and never more
	 * (MEASUREMENTS.md M-823).
	 *
	 * @throws std::invalid_argument as cutGaussPoints() does.
	 */
	int cutGaussPointsWithin( int volumeDegree, int interfaceOrder );

	/*
	 * THE CONSTRUCTION FROM AN ACCURACY TARGET (MEASUREMENTS.md M-599): R5's
	 * tolerance from the target, and the interface order from the tolerance
	 * and the level set's degree, so that a cut element's quadrature error
	 * sits under the target's share and R5 has little to refine.
	 *
	 * THE TOLERANCE. R5 holds the interface element within tau of the level
	 * set, in the element's reference length, at its surface points. The
	 * area it can mislay is then at most tau times the interface's length,
	 * at most sqrt( 2 ) in the reference triangle, against the triangle's
	 * 1/2, and the integrand jumps across it by at most [F], which at
	 * j = 0 is of the size of F itself: the element's integral is off by at
	 * most 2 sqrt( 2 ) tau of its own size. A source perturbation of relative
	 * size e on the cut elements alone moves psi by at most e of its span
	 * (the operator's inverse is positive), so asking e <= share Target of
	 * every cut element gives tau = share Target/( 2 sqrt( 2 ) ), the share
	 * the quadrature takes of the target, cutQuadratureShare, the rest being
	 * the discretisation's. Floored at R5's own floor, max( 1e-12, 64 eps ),
	 * below which it refines round-off.
	 *
	 * THE ORDER. At k = 1 the level set is linear and the interface a chord,
	 * which m = 1 reproduces exactly at any tolerance. Above, an order-m
	 * interface element's distance from a smooth curve falls geometrically
	 * in m, as r^m with r ~ kappa L/4 for a curve of reference curvature
	 * kappa over a chord L, so the digits it reaches are proportional to m.
	 * The constant is M-429's: m = 2k + extraOrder (the uncut source rule's
	 * degree, @a referenceOrder) holds CE-1's element check at round-off
	 * with R5 at 1e-12, cutReferenceTolerance, refining on few elements.
	 * So m = ceil( referenceOrder log( tau )/log( 1e-12 ) ), at least k and
	 * at most referenceOrder: R5 then refines what an unusually curved
	 * element needs and no more, where an order too low for its tolerance
	 * refines every cut element many times over (M-428's m = k at 1e-12:
	 * 100 to 300 times the points). Where R5's floor binds -- single
	 * precision at every target, double below about 2.8e-11 -- m is the
	 * reference order itself, whose interface element sits far under any
	 * working floor: from the floor, single took m = 4 at k = 2, and m = 6
	 * from the unfloored share, and CutRuleMultiArc's refined solve crawled
	 * 20 steps and failed at both; at the reference 8 it converges in 8
	 * steps (M-600). In double the rule only names what the formula gives
	 * there anyway.
	 *
	 * THE VOLUME RULES. Through the sub-elements' order-m maps they
	 * integrate the uncut source rule's degree, 2k + extraOrder, to the
	 * tolerance the interface element is held to, cutGaussPointsWithin()
	 * a direction: a cut element is integrated as its neighbours are. A
	 * target tighter than MEQ's default asks more of them than the
	 * neighbours give, the integrand not being a polynomial: on the pieces,
	 * nearly affine, they integrate degree q_T = 2k + extraOrder + 2 per
	 * decade the target lies below meq::defaultAccuracyTarget
	 * (cutVolumeDegreeFor()), so p is cutGaussPointsWithin( q_T, m ). A Gauss rule's error on an analytic integrand falls
	 * geometrically in its degree; on CE-1's fixture at k = 1, m = 1 it
	 * falls 1.6 decades a degree (3.8e-9, 2.5e-12, 1.5e-15 at degrees 6, 8,
	 * 10, M-599), so two degrees a decade is a margin of three. At the
	 * default target and above the volume rules are the neighbours': 4
	 * points a direction at k = 1, against 24 when m was 2k + 4.
	 */

	/// The share of the accuracy target the cut rule's quadrature takes.
	inline constexpr double cutQuadratureShare = 0.1;

	/// R5's tolerance at which the reference construction, m = 2k + extraOrder,
	/// was measured (MEASUREMENTS.md M-429).
	inline constexpr double cutReferenceTolerance = 1.0e-12;

	/// R5's tolerance for @a target: share target/( 2 sqrt( 2 ) ), not below
	/// @a floor. @throws std::invalid_argument unless target is in ( 0, 1 ).
	double cutInterfaceToleranceFor( double target, double floor );

	/// The interface order m that reaches @a tolerance on a degree-@a degree
	/// level set: 1 at degree 1, ceil( referenceOrder log( tau )/log( 1e-12 ) )
	/// in [ degree, referenceOrder ] above. @throws std::invalid_argument for
	/// a degree below 1, a reference order below the degree or a tolerance
	/// that is not positive.
	int cutInterfaceOrderFor( int degree, double tolerance, int referenceOrder );

	/// The degree the volume rules integrate on a cut element's nearly affine
	/// pieces at @a target: @a uncutDegree at meq::defaultAccuracyTarget and
	/// above, and two more for each decade, or part of one, below it.
	/// @throws std::invalid_argument unless target is in ( 0, 1 ).
	int cutVolumeDegreeFor( int uncutDegree, double target );

	/// The tolerance an order-@a interfaceOrder interface element reaches on a
	/// degree-@a degree level set under the same model: zero at degree 1,
	/// 1e-12^( m/referenceOrder ) above. What R5's tolerance follows when the
	/// order is given and the tolerance is not, so that a low order is not
	/// held to a tolerance it reaches only by refining every element.
	double cutInterfaceToleranceReached( int degree, int interfaceOrder, int referenceOrder );

	/**
	 * THE CONSTRUCTION'S FIXED TABLES AND PARAMETERS AS PLAIN POINTERS: what
	 * meq::CutRule::tables() hands out and what EDGE-NEWTON-PLAN.md section
	 * 5.3's K3 copies to the device (meq::DeviceCutRoute), so that the device's
	 * rule is built from the same numbers in the same order as build()'s
	 * (src/meq/CutKernels.hpp). Host pointers into the CutRule, valid for its
	 * lifetime. Every table is at the Gauss points, `rows = p^2` per
	 * sub-element; the layouts are CutRule's private members'.
	 *
	 * No default member initialisers: a device copy of it must be trivial.
	 */
	template< typename Real >
	struct CutTables
	{
		int degree;                   ///< n
		int count;                    ///< ( n+1 )( n+2 )/2
		int order;                    ///< m
		int gauss;                    ///< p
		int rows;                     ///< p^2
		int maximumDepth;             ///< R3
		Real vertexSnap;              ///< R1
		Real chordFloor;              ///< R1
		Real interfaceTolerance;      ///< R5
		int checkInterface;           ///< whether R5's tolerance is finite
		/// Non-zero: an interface refinement stops the device construction as
		/// overflow, the element then the host's (CutRule::buildUnrefined());
		/// the order ladder's first rung on the device route. tables() sets 0.
		int stopAtRefinement;
		Real const *latticeInverse;   ///< count x count
		Real const *curveValue;       ///< p x ( m + 1 )
		Real const *curveDerivative;  ///< p x ( m + 1 )
		Real const *curveWeight;      ///< p
		Real const *trianglePosition; ///< rows x ( m + 2 )
		Real const *triangleDa;
		Real const *triangleDb;
		Real const *triangleWeight;   ///< rows
		Real const *quadPosition;     ///< rows x ( m + 3 )
		Real const *quadDa;
		Real const *quadDb;
		Real const *quadWeight;       ///< rows
		Real const *fullA;            ///< rows
		Real const *fullB;            ///< rows
	};

	/**
	 * Fries & Omerovic's rule for one polynomial degree. Construct once per
	 * degree; build() and classify() are then reentrant.
	 */
	template< typename Real >
	class CutRule
	{
		public:
			/// @throws std::invalid_argument for a degree outside [ 1, 12 ],
			///         an interface order outside [ 1, 16 ], a Gauss count
			///         below 1 or a negative depth.
			explicit CutRule( int degree,
			                  CutRuleOptions< Real > const &options = CutRuleOptions< Real >::defaults() );

			int degree() const;
			CutRuleOptions< Real > const &options() const;

			/// ( n+1 )( n+2 )/2.
			int coefficientCount() const;

			/// The lattice point ( j/n, l/n ) that bernsteinFromLattice()
			/// reads value @a index at. Indices run over l, then j.
			void latticePoint( int index, Real &x, Real &y ) const;

			/// Bernstein coefficients from values at the latticePoint()s.
			void bernsteinFromLattice( Real const *values, Real *coefficients ) const;

			/// The polynomial and its reference gradient at ( x, y ).
			Real evaluate( Real const *coefficients, Real x, Real y,
			               Real *dx = nullptr, Real *dy = nullptr ) const;

			/// The certificate alone: refined until each child is one-signed or
			/// valid, and nothing integrated. Cut as soon as one child is.
			CutClass classify( Real const *coefficients ) const;

			/// The certificate and the rules. The inside and outside rules
			/// tile the triangle whatever the classification. With
			/// @a motion, the rules' own derivative too
			/// (CutQuadrature::motionCount).
			CutClass build( Real const *coefficients, CutQuadrature< Real > &out, bool motion = false ) const;

			/// build(), where no child needs R5 (or a Jacobian) to refine it:
			/// true and the rules, or false as soon as one child does, the
			/// rules then incomplete. The order ladder's trial
			/// (meq::CutPlasmaEdge::orderLadder): a construction that would
			/// subdivide at the interface is abandoned there, not finished.
			bool buildUnrefined( Real const *coefficients, CutQuadrature< Real > &out, bool motion = false ) const;

			/// The fixed tables and parameters, as host pointers into this
			/// rule: what the device's construction reads (CutTables).
			CutTables< Real > tables() const;

			/**
			 * HOW MANY TIMES THE POLYNOMIAL CHANGES SIGN ALONG THE TRIANGLE'S
			 * BOUNDARY, exactly, from the Bernstein form: each edge's own
			 * coefficients, after R1's snapping (a corner within the snap is
			 * outside, an edge on the level set takes the rest's sign), by
			 * Descartes' rule in Bernstein form -- no sign change is no
			 * crossing, one is exactly one -- and de Casteljau's halving where
			 * it says more, to a piece shorter than `chordFloor`, where the
			 * sign change between the piece's ends decides, as R1 decides two
			 * crossings closer than the floor are no cut. Positive means
			 * strictly positive, insidePlasma()'s > 0. Always even.
			 *
			 * Half of it is the number of arcs of the zero set that reach the
			 * boundary. At degree 2 that is every arc: a conic's only closed
			 * component is an ellipse, which then has no other, so a cut
			 * element with no crossing is one closed arc. At degree 3 and
			 * above an oval beside an arc is not counted.
			 */
			int boundaryCrossings( Real const *coefficients ) const;

		private:
			struct Child
			{
				Real x[ 3 ];
				Real y[ 3 ];
				int depth;
			};

			int n;
			int count;
			CutRuleOptions< Real > settings;

			std::vector< Real > latticeInverse;   // count x count

			// The fixed tables of the decomposition, all at the Gauss points.
			int m;
			int p;
			std::vector< Real > curveValue;       // p x ( m + 1 )
			std::vector< Real > curveDerivative;  // p x ( m + 1 )
			std::vector< Real > curveWeight;      // p
			int triangleRows;
			std::vector< Real > trianglePosition; // rows x ( m + 2 ): [ L, X_0 .. X_m ]
			std::vector< Real > triangleDa;
			std::vector< Real > triangleDb;
			std::vector< Real > triangleWeight;
			int quadRows;
			std::vector< Real > quadPosition;     // rows x ( m + 3 ): [ P1, P2, Y_0 .. Y_m ]
			std::vector< Real > quadDa;
			std::vector< Real > quadDb;
			std::vector< Real > quadWeight;
			std::vector< Real > fullA;            // the collapsed rule on the triangle
			std::vector< Real > fullB;

			CutClass run( Real const *coefficients, CutQuadrature< Real > *out, bool stopAtRefinement = false ) const;
			/// R1 on one child's coefficients, @a snap the root's corner snap.
			void snapLevelSet( Real *c, Real snap, CutRuleCounts &counts ) const;
			void childCoefficients( Real const *root, Child const &child, Real *into ) const;
			bool construct( Real const *root, Real const *local, Child const &child,
			                CutQuadrature< Real > &out ) const;
			void uncutLeaf( Child const &child, bool inside, CutQuadrature< Real > &out ) const;
	};

	extern template struct CutRuleOptions< double >;
	extern template struct CutRuleOptions< float >;
	extern template class CutRule< double >;
	extern template class CutRule< float >;
}

#endif
