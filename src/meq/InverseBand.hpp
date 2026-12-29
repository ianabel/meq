#ifndef MEQ_INVERSEBAND_HPP
#define MEQ_INVERSEBAND_HPP

/*
 * A MIRROR'S BAND AS A FIELD-ALIGNED INVERSE EQUILIBRIUM.
 * INVERSE-EQUILIBRIUM-PLAN.md, stages IE-0 and IE-1.
 *
 * THE UNKNOWNS are the coordinates X( psi, sigma ) = ( R, Z ) of each point of
 * the band, at the tensor nodes of a collocation grid: psi itself is the
 * radial coordinate, on [ psi_a, psi_b ], and sigma in [ -1, 1 ] is each
 * line's normalised arc length. Each direction is a meq::BandAxis -- its
 * nodes and their differentiation matrix -- so that the basis is a choice:
 * Chebyshev-Gauss-Lobatto in both for a mirror's band, and a periodic basis in
 * sigma would drop the ends' rows and keep everything else.
 *
 * THE EQUATIONS, per node, two for the two unknowns. With
 * D = R_psi Z_sigma - R_sigma Z_psi, and F MEQ's source in its own sign
 * convention, -Delta* psi = F (Source.hpp):
 *
 *   interior   the inverse Grad-Shafranov equation, DeLucia, Jardin & Todd
 *              (refs/InverseEquilibrium.pdf) eq (3a) in these coordinates,
 *
 *                ( R/D ) [ d_psi( ( R_s^2 + Z_s^2 )/( R D ) )
 *                          - d_sigma( ( R_s R_psi + Z_s Z_psi )/( R D ) ) ] + F = 0,
 *
 *              s for sigma, the bracket being Delta* psi; and the angle
 *              condition, here the arc length's, d_sigma( R_s^2 + Z_s^2 ) = 0;
 *   edges      psi = psi_a and psi_b, sigma inside: the node is on the
 *              boundary flux's contour, psi_bd( X ) = psi, and the angle
 *              condition holds along the edge;
 *   ends       sigma = -1 and +1, every psi, corners included: the node is on
 *              its end curve z = g( R ) and on its flux surface,
 *              psi_bd( X ) = psi.
 *
 * UNDER AN ANISOTROPY (InverseBandProblem::law) each term of the divergence
 * carries 1 - Delta inside it,
 *
 *   ( R/D ) [ d_psi( ( 1 - Delta )( R_s^2 + Z_s^2 )/( R D ) )
 *             - d_sigma( ( 1 - Delta )( R_s R_psi + Z_s Z_psi )/( R D ) ) ] + F = 0,
 *
 * Delta and F both functions of ( psi, R, z, B ) at the map's own
 * B = | X_sigma |/( R | D | ), so nothing is rooted and nothing is read off the
 * solved field (ANISOTROPY-PLAN.md AN-7e).
 *
 * THE BOUNDARY FLUX ENTERS ONLY ON THE BOUNDARY: four curves, no interior
 * reading of a solved field.
 *
 * ONE NEWTON, WITH THE EXACT JACOBIAN: the collocation equations
 * differentiated in every R and Z, F's slopes in R and Z at fixed ( psi,
 * sigma ) supplied by the source, the boundary flux's gradient by its
 * sampler. psi is a coordinate, so F's psi-derivative never enters. A step
 * that would fold the map (D of the wrong sign at a node) is halved, and
 * nothing else damps it: from the warm start the full step is quadratic.
 *
 * A MACHINE ITS OWN IMAGE ABOUT Z = 0 IS SOLVED ON ITS UPPER HALF
 * (InverseBandProblem::upDownSymmetric): sigma in [ 0, 1 ], and at sigma = 0
 * the plane of symmetry's two conditions in place of a node's two equations,
 *
 *   midplane   Z = 0 and R_sigma = 0: the line crosses z = 0 at right angles,
 *              d/dl = 0 there, on the edges as inside,
 *
 * the lower half being the upper's image to the bit. Half the unknowns, so an
 * eighth of the dense LU.
 *
 * D's SIGN IS THE MAP's ORIENTATION: inner edge to outer and lower end to
 * upper, D ( psi_b - psi_a ) > 0 at every node. A warm start or an answer
 * with a node of the other sign is refused by name.
 *
 * MFEM-FREE ON PURPOSE: the band is a small dense problem in plain doubles.
 * The working precision is a choice (meq::BandPrecision) so that single's
 * floor can be measured; a solve's callbacks are double either way.
 */

#include "Accuracy.hpp"

#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <string>
#include <utility>
#include <vector>

namespace meq
{
	/// One direction of the collocation grid: its nodes, ascending in the
	/// direction's own parameter, and the matrix that differentiates nodal
	/// values with respect to that parameter (row-major, size x size).
	///
	/// AN AXIS MAY BE SPLIT INTO DOMAINS, each its own Chebyshev block: the
	/// matrix is then block-diagonal, and each interface is a PAIR of nodes at
	/// one parameter value, the left domain's last and the right's first,
	/// carrying separate unknowns that the solve patches together (C^1: the
	/// position and its derivative continuous). @a interfaces holds each
	/// pair's left index.
	struct BandAxis
	{
		std::vector<double> nodes;
		std::vector<double> derivative;
		bool periodic = false;
		std::vector<std::size_t> interfaces;
		/// A sigma axis that is a line's upper half (inverseBandUpperHalf()):
		/// its first node is the plane of symmetry.
		bool fromMidplane = false;

		std::size_t size() const { return nodes.size(); }

		/// The node range [ first, last ] of the domain holding @a at
		/// (an interface value: the right domain's).
		void domainOf( double at, std::size_t &first, std::size_t &last ) const;
	};

	/**
	 * @a count CHEBYSHEV-GAUSS-LOBATTO NODES mapped affinely onto
	 * [ @a first, @a last ], first to last -- descending if last < first --
	 * and the differentiation matrix with respect to that coordinate. The
	 * nodes are sin( pi ( 2 j - n )/( 2 n ) ), n = count - 1, exactly
	 * symmetric; the off-diagonal entries take their differences through the
	 * same identity, and each diagonal is minus its row's sum.
	 * @throws std::invalid_argument for a count below 2 or first == last.
	 */
	BandAxis chebyshevAxis( std::size_t count, double first, double last );

	/**
	 * ELEMENTS: one domain of @a count CGL nodes between each pair of
	 * consecutive @a edges, which run strictly monotone from the first to the
	 * last (ascending or descending), interfaces duplicated, as
	 * chebyshevDomainsAxis()'s.
	 * @throws std::invalid_argument for fewer than two edges, edges not
	 *         strictly monotone, or a count below 2.
	 */
	BandAxis chebyshevElementsAxis( std::vector<double> const &edges, std::size_t count );

	/// @a domains equal domains of @a count CGL nodes each on [ @a first,
	/// @a last ], interfaces duplicated: domains count nodes in all.
	/// chebyshevAxis()'s for one domain.
	/// @throws std::invalid_argument as chebyshevAxis() does, or for no domain.
	BandAxis chebyshevDomainsAxis( std::size_t domains, std::size_t count, double first, double last );

	/// Weights integrating over the axis's parameter: each domain's
	/// Clenshaw-Curtis weights, scaled to its length.
	std::vector<double> bandAxisWeights( BandAxis const &axis );

	/// The weights of chebyshevInterpolate() at @a at, one per node of @a axis
	/// and zero off the point's domain: values . weights is the interpolant.
	std::vector<double> bandInterpolationWeights( BandAxis const &axis, double at );

	/// Chebyshev coefficients, ascending in degree, of the polynomial that
	/// takes @a values at chebyshevAxis( values.size(), -1, 1 )'s nodes.
	std::vector<double> chebyshevCoefficients( std::vector<double> const &values );

	/// Clenshaw-Curtis weights on chebyshevAxis( count, -1, 1 )'s nodes.
	std::vector<double> clenshawCurtisWeights( std::size_t count );

	/// The polynomial through @a values at @a axis's nodes, at @a at, by the
	/// barycentric formula on Chebyshev-Gauss-Lobatto nodes: the polynomial of
	/// the domain holding @a at.
	double chebyshevInterpolate( BandAxis const &axis, std::vector<double> const &values, double at );

	/// psi_bd and its gradient at points: one call per batch, so that a
	/// sampler can locate the batch at once.
	using BandFlux = std::function<void( std::vector<double> const &radius,
	                                     std::vector<double> const &z,
	                                     std::vector<double> &psi,
	                                     std::vector<double> &dPsidR,
	                                     std::vector<double> &dPsidZ )>;

	/// F (-Delta* psi = F) and its slopes in R and z at fixed ( psi, sigma ),
	/// at nodes.
	using BandSource = std::function<void( std::vector<double> const &psi,
	                                       std::vector<double> const &sigma,
	                                       std::vector<double> const &radius,
	                                       std::vector<double> const &z,
	                                       std::vector<double> &value,
	                                       std::vector<double> &dFdR,
	                                       std::vector<double> &dFdZ )>;

	/// F's slope in psi at fixed ( sigma, R, z ), at nodes. Only the tangent
	/// reads it: the edge levels carry every interior node's psi with them.
	using BandSourcePsiSlope = std::function<void( std::vector<double> const &psi,
	                                               std::vector<double> const &sigma,
	                                               std::vector<double> const &radius,
	                                               std::vector<double> const &z,
	                                               std::vector<double> &dFdPsi )>;

	/// 1 - Delta and F at nodes, each with its slopes in R, z and B at the
	/// others and psi fixed; and 1 - Delta's in psi, which the lines' dV'/dpsi
	/// reads (inverseBandFamily()) and the band's Newton does not.
	struct BandLawValues
	{
		std::vector<double> tension, tensionByRadius, tensionByZ, tensionByField, tensionByPsi;
		std::vector<double> source, sourceByRadius, sourceByZ, sourceByField;

		void resize( std::size_t count );
	};

	/// The two at ( psi, sigma, R, z, B ), at nodes.
	using BandLaw = std::function<void( std::vector<double> const &psi,
	                                    std::vector<double> const &sigma,
	                                    std::vector<double> const &radius,
	                                    std::vector<double> const &z,
	                                    std::vector<double> const &field,
	                                    BandLawValues &values )>;

	/// An end curve z = g( R ): its height and slope at R.
	using BandEnd = std::function<void( double radius, double &z, double &slope )>;

	/// A polygon end, z linear between vertices, R ascending, held level
	/// beyond either end vertex (meq::MirrorEnd's and meq::ThroatPolygon's
	/// convention). At a vertex the slope is the outer segment's.
	/// @throws std::invalid_argument for fewer than one vertex, two lengths,
	///         or R not strictly ascending.
	BandEnd polygonEnd( std::vector<double> radius, std::vector<double> z );

	/// The natural cubic spline through a polygon's vertices, R ascending,
	/// held level beyond the end vertices: a C^2 end through the same points.
	/// @throws std::invalid_argument as polygonEnd() does.
	BandEnd splineEnd( std::vector<double> radius, std::vector<double> z );

	/// The condition that fixes sigma along each line. The arc length's is
	/// the decided one (INVERSE-EQUILIBRIUM-PLAN.md section 2).
	enum class AngleCondition
	{
		ArcLength   ///< d_sigma( R_s^2 + Z_s^2 ) = 0: sigma is normalised arc length
	};

	/**
	 * STORAGE ON A 64-BYTE BOUNDARY, for the band's Newton matrix: BLAS kernels
	 * may take another path, and so another order of sums, by the alignment of
	 * the matrix they are handed (MKL's reproducibility conditions), so the
	 * matrix's alignment is fixed rather than left to the allocator.
	 */
	template <typename T>
	struct BandAlignedAllocator
	{
		using value_type = T;   // NOLINT(readability-identifier-naming): the name std::allocator_traits reads
		static constexpr std::align_val_t alignment{ 64 };
		BandAlignedAllocator() = default;
		template <typename U>
		BandAlignedAllocator( BandAlignedAllocator<U> const & ) noexcept {}
		T *allocate( std::size_t count )
		{
			return static_cast<T *>( ::operator new( count*sizeof( T ), alignment ) );
		}
		void deallocate( T *p, std::size_t ) noexcept { ::operator delete( p, alignment ); }
		/// A resize default-initialises, so it does not zero: the assembly
		/// zeroes each row on the thread that writes it.
		template <typename U>
		void construct( U *p ) noexcept
		{
			::new( static_cast<void *>( p ) ) U;
		}
		template <typename U, typename... Arguments>
		void construct( U *p, Arguments &&... arguments )
		{
			::new( static_cast<void *>( p ) ) U( std::forward<Arguments>( arguments )... );
		}
		template <typename U>
		bool operator==( BandAlignedAllocator<U> const & ) const noexcept { return true; }
	};

	/// The band's Newton matrix as the dense solver takes it.
	template <typename T>
	using BandMatrixOf = std::vector<T, BandAlignedAllocator<T>>;
	using BandMatrix = BandMatrixOf<double>;

	/**
	 * A DENSE LU OF THE BAND'S NEWTON MATRIX, KEPT. factor() takes J, size x
	 * size and row-major, and keeps its factors; solve() then answers J x = b
	 * in place, as often as asked. The solve keeps its last one
	 * (InverseBandSolution::solveJacobian()), so that a tangent or an
	 * implicit-function step reuses it rather than factoring again.
	 */
	class BandDenseSolver
	{
		public:
			virtual ~BandDenseSolver() = default;
			virtual void factor( std::size_t size, BandMatrix &&matrix ) = 0;
			virtual void solve( double *rhs ) const = 0;
			/// J^T x = b in place, on the same factors: an adjoint's solve.
			virtual void solveTransposed( double *rhs ) const = 0;
			/// The matrix's storage back, the factors then gone: the next
			/// Newton step assembles into it, where a fresh one pays its page
			/// faults, as much as the assembly itself at 8580 unknowns
			/// (MEASUREMENTS.md M-584). Empty: nothing to give back.
			virtual BandMatrix release() { return {}; }
	};
	/// A fresh solver, whose LU may take @a threads threads
	/// (InverseBandOptions::threads, derived).
	using BandDenseSolverFactory = std::function<std::unique_ptr<BandDenseSolver>( std::size_t threads )>;

	/// Eigen's partial-pivoting LU, the MFEM-free default.
	std::unique_ptr<BandDenseSolver> eigenDenseSolver();

	/// Where a solve's time went, in seconds, summed over a ladder's rungs.
	struct InverseBandTimings
	{
		double warmStart = 0.0;      ///< the rays' root finds
		double residual = 0.0;       ///< X's derivatives, D and the fluxes, the residual's rows
		double flux = 0.0;           ///< the boundary flux's callback
		double source = 0.0;         ///< the source's callback
		double assembly = 0.0;       ///< the Jacobian's entries
		double equilibration = 0.0;  ///< the rows' scaling
		double factor = 0.0;         ///< the dense LU
		double triangular = 0.0;     ///< its triangular solves
		double folds = 0.0;          ///< D's sign at every node of each trial
		double krylov = 0.0;         ///< GMRES's own: its basis and least squares
		std::size_t factorisations = 0;
		std::size_t unknowns = 0;    ///< of the last factorisation
		/// The same phases' process CPU seconds: CPU over wall is the
		/// phase's busy cores.
		double warmStartCpu = 0.0, residualCpu = 0.0, fluxCpu = 0.0, sourceCpu = 0.0, assemblyCpu = 0.0,
		       equilibrationCpu = 0.0, factorCpu = 0.0, triangularCpu = 0.0, foldsCpu = 0.0, krylovCpu = 0.0;

		void add( InverseBandTimings const &other );
		double total() const;
	};

	/// The precision the Newton's linear algebra runs in.
	enum class BandPrecision
	{
		Double,
		Single
	};

	/// A KINK OF THE BAND'S DATA AT A FLUX: a label, where F jumps, or a
	/// table's knot, where its second derivative does. @a size is the kink's
	/// relative size, which InverseBandOptions::kinkThreshold reads (a
	/// table's: hermiteTableKinks()); a label's is infinite.
	struct BandKink
	{
		double psi = 0.0;
		double size = 0.0;
	};

	/**
	 * THE KINKS OF A HERMITE TABLE (meq::SplineProfile's knots): each
	 * interior knot, at psi = @a offset + @a scale x where x is its own
	 * abscissa, its size the jump of the table's second derivative there
	 * times the table's span over its largest slope -- dimensionless, so
	 * that one threshold serves every table. Each value is f, each slope f'
	 * in x.
	 * @throws std::invalid_argument for fewer than two knots, sizes that
	 *         differ, or abscissae not strictly ascending.
	 */
	std::vector<BandKink> hermiteTableKinks( std::vector<double> const &abscissae, std::vector<double> const &values,
	                                         std::vector<double> const &slopes, double offset, double scale );

	/// The basis in psi (INVERSE-EQUILIBRIUM-PLAN.md, *Elements in psi*).
	enum class BandPsiBasis
	{
		/// One Chebyshev domain over the band.
		Chebyshev,
		/// Elements, each a Chebyshev domain of InverseBandOptions::psiNodes,
		/// their edges on the data's kinks and graded toward the band's
		/// edges (meq::inverseBandPsiEdges()).
		Elements
	};

	struct InverseBandProblem
	{
		/// The edges' flux values: psi_a at the inner edge, psi_b at the outer.
		double psiInner = 0.0;
		double psiOuter = 0.0;

		BandFlux flux;
		BandSource source;
		/// F's psi slope, for the tangent along the edge levels; the tangent
		/// refuses a level direction (and the transpose its level cotangent)
		/// without it, so a source-free problem states its zero.
		BandSourcePsiSlope sourcePsiSlope;
		/// An anisotropic plasma's, in place of @a source and of its slope:
		/// asked at every node of the grid, whose fluxes the divergence reads.
		/// There is no tangent of the band beside it.
		BandLaw law;

		/// The ends at sigma = -1 and +1. Unused on a periodic sigma axis.
		BandEnd lowerEnd;
		BandEnd upperEnd;

		/// The data's kinks in psi, any order, inside the band or not: an
		/// element axis (BandPsiBasis::Elements) puts an edge at each inside
		/// the band whose size passes InverseBandOptions::kinkThreshold. The
		/// tangent (inverseBandTangent()) takes the edges to move with the
		/// levels, each a fixed fraction of the band, as the labels and a
		/// table's knots in the normalised flux do.
		std::vector<BandKink> psiKinks;

		/// The machine is its own image about Z = 0 and the callbacks are even
		/// about it: the band is solved on its upper half. Set by
		/// upDownSymmetricProblem(), which makes them so.
		bool upDownSymmetric = false;
	};

	/**
	 * @a problem'S EVEN PART ABOUT Z = 0, FOR A MACHINE ITS OWN IMAGE THERE: a
	 * solved field is that to its discretisation error alone, so the flux and F
	 * at ( R, Z ) are each the mean of theirs at ( R, Z ) and ( R, -Z ), the
	 * slopes in Z half their difference, and the ends' heights half their
	 * difference. The band it gives is solved on the upper half.
	 */
	InverseBandProblem upDownSymmetricProblem( InverseBandProblem problem );

	struct InverseBandSolution;

	/**
	 * WHAT THE LINES DELIVER, read off one rung's answer: groups of
	 * quantities, each group one kind (every line's R_mid, every line's V',
	 * every node's B, ...), the same layout on every rung.
	 */
	using BandDelivered = std::function<std::vector<std::vector<double>>( InverseBandSolution const & )>;

	/// What to solve with. A zero is DERIVED, as each says.
	/// The counts' ladder's first count and its cap where the options leave
	/// them zero (InverseBandOptions::startNodes, maxNodes).
	inline constexpr std::size_t inverseBandStartNodes = 9;
	inline constexpr std::size_t inverseBandMaxNodes = 65;
	/// The first count in psi where it is an element's, which holds a part of
	/// the band with no break in it (MEASUREMENTS.md M-829).
	inline constexpr std::size_t inverseBandElementStartNodes = 5;

	struct InverseBandSolution;

	struct InverseBandOptions
	{
		/// Nodes in psi, and in sigma per domain, each at least 3. Derived
		/// (by meq::solveInverseBand( problem, options, rays ) alone) FROM THE
		/// COEFFICIENT TAILS: each direction's count starts at startNodes and
		/// goes n -> 2 n - 1, nesting the CGL nodes, warm from the last
		/// rung, until its tail (bandTails()) is below tailTolerance, or
		/// stops falling fourfold in a rung -- the boundary data's own
		/// smoothness reached -- or is resolved past the data's error
		/// (gapFraction), or the count reaches maxNodes. Every free direction
		/// reaches its second rung first: a first rung's tail is too few
		/// coefficients to read. Past that a rung refines one direction, the
		/// one with the larger tail. A first rung whose Newton fails is too
		/// coarse to hold the answer: every free direction is refined and it
		/// is tried again, up to the cap (InverseBandRung records it, with
		/// infinite tails); a later one that fails leaves the last answer.
		std::size_t psiNodes = 0;
		std::size_t sigmaNodes = 0;

		/**
		 * ELEMENTS IN PSI (INVERSE-EQUILIBRIUM-PLAN.md, *Elements in psi*).
		 * Chebyshev's single domain by default. With Elements psiNodes is
		 * each element's nodes, and the ladder refines psi two ways where it
		 * reads the delivered quantities (delivered): p, every element's
		 * nodes n -> 2 n - 1, and h, the edge elements split once more
		 * (psiEdgeSplits). Double precision only.
		 */
		BandPsiBasis psiBasis = BandPsiBasis::Chebyshev;
		/// THE INTERIOR EDGES, GIVEN: fractions of the band from the inner edge
		/// to the outer, ascending strictly inside ( 0, 1 ). They are then all
		/// of the edges, whatever the problem's kinks and the three members
		/// below say, and the ladder refines every element's nodes alone: a
		/// transport code's cell faces, where its profiles break, or an axis a
		/// session froze. Empty: from the kinks.
		std::vector<double> psiEdges;
		/// The kinks an element edge sits on: those of size above this
		/// (BandKink::size). Derived: the accuracyTarget.
		double kinkThreshold = 0.0;
		/// Equal elements the band starts from, before the kinks: an edge at
		/// each k/psiElements of the band that no kink lies within a quarter
		/// of that spacing of. Derived: ( maxNodes - 1 )/( startNodes - 1 ),
		/// as many start-count elements as the cap's one domain spans, 8 at
		/// the defaults.
		std::size_t psiElements = 0;
		/// Times each edge element is split toward the band's edge, at
		/// psiEdgeRatio of its width: a geometric grading. Given with
		/// psiNodes; with psiNodes derived, the ladder's, from 0.
		std::size_t psiEdgeSplits = 0;
		/// The grading's ratio, in ( 0, 1 ). Derived: 1/2.
		double psiEdgeRatio = 0.0;
		/// The ladder's most splits. Derived: log2( maxNodes - 1 ), the
		/// doublings of the ladder's count, 6 at 65.
		std::size_t maxEdgeSplits = 0;

		/// The accuracy target the derived tolerances below follow
		/// (`[accuracy] Target`, meq::defaultAccuracyTarget). Zero takes the
		/// default.
		double accuracyTarget = 0.0;

		/// The ladder's tail tolerance, relative to the extent. Derived: a
		/// hundredth of the accuracyTarget, since a slot differentiates X
		/// once.
		double tailTolerance = 0.0;
		/// THE DATA'S OWN ERROR AS A FLOOR UNDER IT. A rung's gap -- the
		/// worst node's distance from the boundary flux's contour of its
		/// level, over the extent -- is HDG's error once the band is resolved,
		/// and the band's own truncation while it is not, when it moves with
		/// the counts. A gap that moved by at most gapHold of itself from the
		/// last rung's is the data's, and a direction whose tail is below
		/// gapFraction of it is resolved past what the data can tell: it is
		/// not refined further. Derived: a tenth, and a quarter.
		double gapFraction = 0.0;
		double gapHold = 0.0;
		/// The ladder's first count. Derived: 9, an element's in psi 5.
		std::size_t startNodes = 0;
		/// Its largest. Derived: 65, four rungs from 9. With elements neither direction is refined past twice the
		/// storage of one domain at this count in both, about 11 GB at 65.
		std::size_t maxNodes = 0;

		/// Domains in sigma, each of sigmaNodes nodes, patched C^1 at equal
		/// spacing. Derived: 2, split at the midplane sigma = 0 (the user's,
		/// INVERSE-EQUILIBRIUM-PLAN.md): Chebyshev's clustering where a
		/// rotating mirror's current bends its lines, and on an up-down
		/// symmetric line each half's sigma is MaNTA's s (DM6).
		std::size_t sigmaDomains = 0;

		AngleCondition angleCondition = AngleCondition::ArcLength;
		BandPrecision precision = BandPrecision::Double;

		/// The relative precision the problem's flux and source are
		/// evaluated in: a single build's psi~ is float, whatever the
		/// Newton's own precision. Derived: the working precision's epsilon.
		double dataEpsilon = 0.0;

		/// Newton stops on a step whose largest coordinate change, relative
		/// to the band's extent max( |R|, |Z| ), is at most this. Derived:
		/// a thousandth of the accuracyTarget, so that the iteration is never what limits
		/// X, or bandRoundOffSteps epsilon where the working or the data's precision is
		/// coarser than that -- a step that small is the data's round-off.
		double stepTolerance = 0.0;

		/// Newton steps before the solve is refused. Derived: 30, MEQ's own
		/// [solver] NewtonMaxIterations in the shipped examples.
		int maxIterations = 0;

		/// Halvings of a step before the solve is refused. Derived: 30, a
		/// step a billionth of Newton's.
		int maxHalvings = 0;

		/// The double-precision Newton's dense solver, one made per solve and
		/// factored once a step. Empty: meq::eigenDenseSolver(), Eigen's
		/// partial-pivoting LU, which is what single precision always takes.
		/// A caller holding a tuned LAPACK hands it in here.
		BandDenseSolverFactory denseSolver;

		/**
		 * NEWTON-KRYLOV ON ANOTHER STATE'S LU (MirrorBandNewtonKrylov, the
		 * default at fixed counts). Given a solution at the same axes whose
		 * factors were kept, each Newton step solves J( X ) d = -r( X ) by
		 * GMRES without restart, J v a forward difference of the residual,
		 * right-preconditioned by those factors. A step whose GMRES does not
		 * reach krylovTolerance in krylovMaxIterations REFACTORISES: the
		 * dense Newton step at that iterate, whose LU then preconditions the
		 * steps after it. So a stale preconditioner costs at most about one
		 * factorisation's worth of iterations before it is replaced. The
		 * answer keeps the last preconditioner's factors; where the last step
		 * was a Krylov one they are another state's, and solveJacobian()
		 * refuses (InverseBandSolution::factorsAtAnswer;
		 * refactorInverseBand() makes them the answer's). Double precision
		 * only.
		 */
		std::shared_ptr<InverseBandSolution const> krylovPreconditioner;
		/// GMRES's iterations a Newton step, no restart, before the step
		/// refactorises. Derived, step by step, from the measured prices:
		/// inverseBandKrylovCap().
		std::size_t krylovMaxIterations = 0;
		/// GMRES's stop, relative to the step's residual. Derived: 1e-3.
		double krylovTolerance = 0.0;

		/// The threads the Newton's assembly and row scaling share its nodes
		/// over, and a caller's dense solver is handed for its LU, which is
		/// most of a solve (MEASUREMENTS.md M-584). Derived: the OpenMP
		/// budget the process was given, omp_get_max_threads(). The answer
		/// is the same bits whatever it says (meq::lapackDenseSolver(),
		/// M-614). Eigen's LU is serial whatever it says.
		std::size_t threads = 0;

		/**
		 * THE LADDER'S STOP ON WHAT THE LINES DELIVER (MEASUREMENTS.md
		 * M-663: the coefficient tails under-read the delivered contents'
		 * error by four to five orders). With delivered set, the counts'
		 * ladder reads it on every rung and stops on it, not on the tails
		 * or the gap: a direction's change is the largest, over the groups,
		 * of a group's largest difference from the last rung over its
		 * largest value on this one, charged to the direction (or both)
		 * that rung refined; the coarser rung's error, and so a bound on
		 * the finer's where the counts converge. A direction is resolved
		 * once its change is at most deliveredShare of accuracyTarget, and
		 * each rung refines the unresolved direction with the larger change
		 * (unmeasured counts as infinite), up to maxNodes. With one
		 * direction unresolved at maxNodes, the other is refined only while
		 * its next change, falling as its last did, would be over a tenth of
		 * the one the first is left with (MEASUREMENTS.md M-828). The answer
		 * kept is the last rung's. Empty: the tails' stop above.
		 */
		BandDelivered delivered;
		/// The share of accuracyTarget the delivered change may take.
		/// Derived: a tenth, the cut rule's quadrature share
		/// (meq::cutQuadratureShare).
		double deliveredShare = 0.0;
	};

	/// The accuracy MEQ asks of a final quantity by default, in both builds:
	/// InverseBandOptions::accuracyTarget's default.
	inline constexpr double bandAccuracyTarget = defaultAccuracyTarget;

	/// THE BAND'S ROUND-OFF STEP, in epsilons of the extent: a Newton step
	/// no larger is the data's round-off, the floor under the step
	/// tolerance (InverseBandOptions::stepTolerance) and where a
	/// Newton-Krylov solve stops. Two solves of one state end within it of
	/// each other: the nodes' floor the session contract carries.
	inline constexpr double bandRoundOffSteps = 64.0;

	/// The Newton step the band stops on for an accuracy target, before the
	/// precisions' floor (InverseBandOptions::stepTolerance): a thousandth of
	/// it. The tangents' kept LU is the Jacobian one step before the answer,
	/// so their accuracy is this step's too.
	inline constexpr double bandStepToleranceFor( double target )
	{
		return 1.0e-3*target;
	}

	/// One Newton step, as the solve took it.
	struct InverseBandStep
	{
		double residual = 0.0;   ///< the equilibrated residual's max norm before the step
		double step = 0.0;       ///< the step's max coordinate change, relative to the extent
		double damping = 1.0;    ///< the fraction of the step taken
	};

	/// One rung of the counts' ladder.
	struct InverseBandRung
	{
		std::size_t psiNodes = 0;       ///< per element
		std::size_t sigmaNodes = 0;     ///< per domain
		std::size_t psiElements = 1;
		std::size_t psiEdgeSplits = 0;
		double psiTail = 0.0;
		double sigmaTail = 0.0;
		/// The worst node's distance from the boundary flux's contour of its
		/// level, over the extent.
		double gap = 0.0;
		/// With InverseBandOptions::delivered: the delivered quantities'
		/// change from the last rung (NaN on the first, and without it).
		double deliveredChange = std::numeric_limits<double>::quiet_NaN();
		std::size_t newtonSteps = 0;
	};

	struct InverseBandSolution
	{
		BandAxis psiAxis;
		BandAxis sigmaAxis;

		/// Solved on its upper half (InverseBandProblem::upDownSymmetric): the
		/// nodes, over the whole of sigma, are the upper half's and its image to
		/// the bit, sigma = 0 at Z = 0 exactly, and the kept factors are of the
		/// upper half's system.
		bool upDownSymmetric = false;

		/// The counts' ladder, where they were derived; one rung otherwise.
		std::vector<InverseBandRung> rungs;

		/// THE DELIVERED STOP UNMET (InverseBandOptions::delivered): where the
		/// cap stopped a direction whose last delivered change was above the
		/// tolerance, that change (of its group's largest), the tolerance,
		/// the group (the order InverseBandOptions::delivered gives them) and
		/// the entry in it where the change was largest. Zero change where the
		/// stop was met, or with no delivered quantities.
		double unmetDeliveredChange = 0.0;
		double deliveredTolerance = 0.0;
		std::size_t unmetGroup = 0;
		std::size_t unmetEntry = 0;
		std::size_t unmetGroupSize = 0;   ///< that group's entries

		/// At the nodes, psi-major: node ( i, j ) is i sigmaAxis.size() + j.
		std::vector<double> radius;
		std::vector<double> z;
		std::vector<double> jacobian;   ///< D at the nodes

		/// L( psi ) at each psi node: the integral of | X_sigma | over sigma.
		std::vector<double> length;

		std::vector<InverseBandStep> steps;
		double extent = 0.0;
		InverseBandTimings timings;

		/// The last Newton step's LU, at the iterate before the answer --
		/// within the step tolerance of it -- and its rows' scales: J x = @a
		/// rhs in place, J's rows and unknowns ordered as
		/// inverseBandResidual()'s. Kept in double precision only. Of a band
		/// solved on its upper half, @a rhs's even part is solved for: its rows
		/// at a node and at the node's image are averaged, and the answer is
		/// even, R at an image being the node's and Z minus it.
		/// @throws std::logic_error where none was kept.
		void solveJacobian( std::vector<double> &rhs ) const;
		/// J^T y = @a rhs in place on the same factors.
		void solveJacobianTransposed( std::vector<double> &rhs ) const;
		/// Mutable: refactorInverseBand() refreshes them, a cache of the
		/// answer, without moving it.
		mutable std::shared_ptr<BandDenseSolver const> lastFactors;
		mutable std::vector<double> lastRowScales;
		/// The infinity norm of the matrix the kept factors factor: J with
		/// its rows equilibrated, so each row's largest entry is one.
		mutable double lastScaledNorm = 0.0;
		/**
		 * THE KEPT FACTORS' CONDITION NUMBER, ESTIMATED: kappa_inf( J_s ) =
		 * || J_s ||_inf || J_s^-1 ||_inf, J_s the row-equilibrated J they
		 * factor, the inverse's norm by Hager's estimator (Higham, "Accuracy
		 * and Stability of Numerical Algorithms", Algorithm 15.4, LAPACK's
		 * dlacn2 less its sign-cycle test) run on the factors' own solves, with
		 * Higham's alternating vector as a second lower bound. A lower bound on
		 * the true kappa, almost always within a factor of three of it. What a
		 * solve on these factors may lose to round-off: its forward error is
		 * about kappa eps of its answer. Costs at most five pairs of solves.
		 * @throws std::logic_error where no double-precision factors are kept.
		 */
		double conditionEstimate() const;
		/// False where lastFactors are another state's (Newton-Krylov,
		/// InverseBandOptions::krylovPreconditioner): solveJacobian() and
		/// its transpose then refuse, and applyKeptFactors() serves a
		/// preconditioner.
		mutable bool factorsAtAnswer = true;
		/// The Newton steps whose GMRES missed its cap and refactorised.
		std::size_t krylovRefactorisations = 0;
		/// GMRES'S CAP'S TWO PRICES, measured and carried from band to band
		/// with the factors (inverseBandKrylovCap()): the wall seconds of
		/// the last dense Newton step, its Jacobian, row scaling, LU and
		/// solve (a refactorisation's price), and of one GMRES iteration,
		/// the mean over the last Newton-Krylov step. 0 where not measured
		/// yet. Mutable: refactorInverseBand() measures its own.
		mutable double factorSeconds = 0.0;
		double krylovIterationSeconds = 0.0;
		/// The kept factors applied, J_kept x = @a rhs in place, whatever
		/// state they are at: a preconditioner's use. @a rhs is the kept
		/// system's, the upper half's where that is what was solved.
		void applyKeptFactors( std::vector<double> &rhs ) const;
		/// Newton-Krylov's GMRES iterations over the solve; 0 on the dense
		/// Newton.
		std::size_t krylovIterations = 0;

		/// X at ( psi, sigma ) by the collocation polynomial.
		void at( double psi, double sigma, double &r, double &zOut ) const;
	};

	/**
	 * GMRES'S CAP A NEWTON STEP, DERIVED (InverseBandOptions::
	 * krylovMaxIterations): the iterations whose price matches one
	 * refactorisation's, so that a step whose GMRES misses costs at most
	 * twice what the better of the two would have (the rent-or-buy bound):
	 * ceil( @a factorSeconds/@a iterationSeconds ), the two prices as this
	 * process measured them (InverseBandSolution::factorSeconds,
	 * krylovIterationSeconds), so the cap follows the machine and its load.
	 * Before both are measured it is seeded: the ratio is N B/( 12 R ) for
	 * N = @a unknowns, B the sweeps' bandwidth and R the LU's flop rate,
	 * and the seed is ceil( N/170 ), what one workstation measured
	 * (MEASUREMENTS.md M-668). At most N. A cap that binds is a timing, so
	 * where it binds the answer's bits are the clock's; a comparison to the
	 * bit sets InverseBandOptions::krylovMaxIterations.
	 */
	std::size_t inverseBandKrylovCap( std::size_t unknowns, double factorSeconds = 0.0,
	                                  double iterationSeconds = 0.0 );

	/**
	 * THE KEPT FACTORS MADE THE ANSWER'S: where @a solution's factors are
	 * another state's (factorsAtAnswer false, after Newton-Krylov), the
	 * Jacobian at the answer is assembled, its rows scaled and factored with
	 * @a options' dense solver, and kept in their place; otherwise nothing.
	 * The answer does not move: the factors are a cache of it, which is why
	 * they are mutable. One dense factorisation, paid only where a tangent
	 * is asked for (meq::Run::mirrorFamilyTangent()). Not thread-safe on one
	 * solution.
	 */
	void refactorInverseBand( InverseBandProblem const &problem, InverseBandSolution const &solution,
	                          InverseBandOptions const &options );

	/// The axes a solve with @a options uses.
	BandAxis inverseBandPsiAxis( InverseBandProblem const &problem, InverseBandOptions const &options );

	/**
	 * THE ELEMENTS' EDGES IN PSI (BandPsiBasis::Elements), from the inner
	 * edge to the outer: the band's two edges; each of the problem's kinks
	 * strictly inside the band whose size is above the kinkThreshold; the
	 * psiElements equal elements' edges that no such kink is near; and,
	 * psiEdgeSplits times, an edge at psiEdgeRatio^s of the first and of the
	 * last element's width from the band's edge, those two elements as the
	 * kinks left them. One element where nothing splits the band.
	 */
	std::vector<double> inverseBandPsiEdges( InverseBandProblem const &problem, InverseBandOptions const &options );

	/// @a psiAxis's interior edges as InverseBandOptions::psiEdges takes them,
	/// fractions of the band; empty for one domain.
	std::vector<double> inverseBandPsiEdgesOf( BandAxis const &psiAxis );

	/**
	 * WHERE THE BAND'S NEWTON MATRIX HOLDS ITS ENTRIES: each row the columns
	 * of a window of psi lines, both coordinates, row-major -- row r's entry
	 * for unknown c ( c < n: R, else Z, node c mod n ) at rowOffset[ r ] +
	 * ( c/n ) lineCount ns + ( line - lineFirst ) ns + j. A row's window is
	 * its node's psi line's: its element's lines, and on an interface's left
	 * line the next element's too, on its right line the left line too. One
	 * psi domain holds every line in every window: the dense matrix, entry
	 * for entry.
	 */
	struct BandJacobianLayout
	{
		std::size_t np = 0;
		std::size_t ns = 0;
		std::vector<std::size_t> lineFirst;
		std::vector<std::size_t> lineCount;
		std::vector<std::size_t> rowOffset;   ///< 2 np ns + 1 entries
		std::size_t unknowns() const { return 2*np*ns; }
		std::size_t entries() const { return rowOffset.empty() ? 0 : rowOffset.back(); }
		bool dense() const;
		/// Entry ( @a row, @a column )'s place, or entries() outside its window.
		std::size_t at( std::size_t row, std::size_t column ) const;
	};

	/// @a psiAxis's layout with @a sigmaSize nodes a line (BandAxis::size());
	/// with @a dense, every window the whole axis.
	BandJacobianLayout bandJacobianLayout( BandAxis const &psiAxis, std::size_t sigmaSize, bool dense = false );

	/**
	 * THE ELEMENTS' LU (INVERSE-EQUILIBRIUM-PLAN.md, *Elements in psi*): a
	 * matrix in @a layout, @a psiAxis's element structure, factored by
	 * static condensation -- each element's interior lines by a dense LU,
	 * the elements over @a threads threads, each on one, so the factors are
	 * the same bits at every thread count; the interfaces' lines, each right
	 * line substituted by its left through its continuity rows, by a block
	 * LU of their block-tridiagonal Schur complement. factor()'s matrix must
	 * hold X continuous on each interface's right line, the only entries of
	 * those rows on the two lines' own unknowns (the band's rows do).
	 * @throws std::invalid_argument for an axis of one domain.
	 */
	std::unique_ptr<BandDenseSolver> elementsDenseSolver( BandAxis const &psiAxis, BandJacobianLayout layout,
	                                                      std::size_t threads );
	BandAxis inverseBandSigmaAxis( InverseBandOptions const &options );

	/// @a sigmaAxis's nodes from sigma = 0 up, as an axis of their own whose
	/// first node is the plane of symmetry (BandAxis::fromMidplane): what a
	/// band solved on its upper half is solved on.
	/// @throws std::invalid_argument where sigma = 0 is no interface of it: a
	///         periodic axis, or an odd number of domains.
	BandAxis inverseBandUpperHalf( BandAxis const &sigmaAxis );

	/// The residual and its Jacobian at a state, for a test to check the
	/// one against the other. @a residual has 2 N rows, the first and
	/// second equation of every node in turn (node-major, equation-minor
	/// within each block: rows [ 0, N ) the first, [ N, 2 N ) the second);
	/// @a jacobian is 2 N x 2 N row-major over the unknowns ( R, then Z ).
	void inverseBandResidual( InverseBandProblem const &problem, BandAxis const &psiAxis,
	                          BandAxis const &sigmaAxis, std::vector<double> const &radius,
	                          std::vector<double> const &z, std::vector<double> &residual,
	                          std::vector<double> *jacobian = nullptr );

	/*
	 * THE BAND'S TANGENT: how its nodes move with the data it reads
	 * (INVERSE-EQUILIBRIUM-PLAN.md, tier 1; MANTA-EQUILIBRIUM-PLAN.md MC-6). The
	 * counts are frozen, as a session freezes them, and so is each node's
	 * place in them: dX is at fixed node index, the psi nodes riding the
	 * edges' levels. The residual R( X; data ) = 0 gives J dX = - R_data
	 * d(data), J the converged Newton's, kept (InverseBandSolution::
	 * solveJacobian()), so a direction costs one pair of triangular solves.
	 */

	/// A direction of the data the band reads, as it reads it.
	struct BandDataDirection
	{
		/// d psi at inverseBandFluxNodes(), in that order: the boundary flux
		/// (psi~ + psi_c) where the edge and end rows read it, at the nodes'
		/// own positions.
		std::vector<double> flux;
		/// d F at inverseBandSourceNodes(), at each node's own psi, R and Z.
		std::vector<double> source;
		/// d F at inverseBandUnsolvedNodes(), the same: the lines' dV'/dpsi
		/// reads it (InverseBandFamilyTangent) and the band's own motion does
		/// not.
		std::vector<double> unsolvedSource;
		/// d psi_a and d psi_b, the band's edge levels.
		double psiInner = 0.0;
		double psiOuter = 0.0;
	};

	/// The nodes ( i ns + j ) whose rows read the boundary flux, and those
	/// whose rows read F, in BandDataDirection's order.
	std::vector<std::size_t> inverseBandFluxNodes( InverseBandSolution const &solution );
	std::vector<std::size_t> inverseBandSourceNodes( InverseBandSolution const &solution );

	/// The rest of the nodes: the labels' lines, the ends and the sigma
	/// interfaces, where no row holds the equation.
	std::vector<std::size_t> inverseBandUnsolvedNodes( InverseBandSolution const &solution );

	/// dX at the nodes (R then Z, node-major) for @a direction.
	/// @throws std::logic_error without kept double-precision factors.
	void inverseBandTangent( InverseBandProblem const &problem, InverseBandSolution const &solution,
	                         BandDataDirection const &direction, std::vector<double> &dRadius,
	                         std::vector<double> &dZ );

	/// Its transpose: the data cotangent of a cotangent ( @a radiusBar,
	/// @a zBar ) on the nodes, so that < bar, dX > = < data bar, direction >.
	BandDataDirection inverseBandTangentTranspose( InverseBandProblem const &problem,
	                                               InverseBandSolution const &solution,
	                                               std::vector<double> const &radiusBar,
	                                               std::vector<double> const &zBar );

	/*
	 * A POINT'S BAND COORDINATES (MANTA-EQUILIBRIUM-PLAN.md MC-7): ( psi, sigma )
	 * with X( psi, sigma ) = ( R, Z ), the band map inverted at a point inside
	 * it -- a point evaluation, like point location, by a 2 x 2 Newton per
	 * point from its nearest node. sigma is the band's normalised arc length
	 * along the line through the point, -1 to 1 end to end; each half's s, as
	 * MaNTA has it, is ( sigma - sigma_0 )/( 1 -+ sigma_0 ), sigma_0 that line's
	 * midplane, so s = sigma where sigma_0 = 0.
	 */
	struct BandCoordinates
	{
		std::vector<double> psi, sigma;
	};

	/// ( psi, sigma ) at each ( @a radius, @a z ). Newton stops once a step
	/// is a thousandth of @a accuracyTarget in each coordinate, psi's over
	/// the band's width, as the band's own Newton does (zero: the band's
	/// default target).
	/// @throws std::domain_error naming a point outside the band, or one
	///         Newton does not settle for.
	BandCoordinates bandCoordinatesAt( InverseBandSolution const &band, std::vector<double> const &radius,
	                                   std::vector<double> const &z, double accuracyTarget = 0.0 );

	/*
	 * THE COORDINATES' TANGENT AT FIXED ( R, Z ): X( psi, sigma ) = P gives
	 * [ X_psi X_sigma ] ( d psi_f, d sigma ) = -dX( psi, sigma ), dX the band's
	 * node motion at fixed node index (inverseBandTangent()), interpolated to
	 * the point; and since the nodes ride the edge levels, d psi = d psi_f +
	 * ( 1 - w ) d psi_a + w d psi_b, w = ( psi - psi_a )/( psi_b - psi_a ).
	 * Built once for a set of points (each point's interpolation weights and
	 * 2 x 2 inverse), applied to any number of directions; the transpose uses
	 * the same, so the pair is exactly adjoint. The problem and band are held
	 * by reference and must outlive it.
	 */
	class BandCoordinatesTangent
	{
	public:
		BandCoordinatesTangent( InverseBandProblem const &problem, InverseBandSolution const &band,
		                        BandCoordinates const &at );
		~BandCoordinatesTangent();
		BandCoordinatesTangent( BandCoordinatesTangent && ) noexcept;
		BandCoordinatesTangent &operator=( BandCoordinatesTangent && ) noexcept;

		/// d psi and d sigma at each point for the band's data direction.
		BandCoordinates apply( BandDataDirection const &data ) const;
		/// The same from a node motion already in hand (R then Z, as
		/// inverseBandTangent() gives it) and the levels' motion.
		BandCoordinates applyToNodes( std::vector<double> const &dRadius, std::vector<double> const &dZ,
		                              double dPsiInner, double dPsiOuter ) const;

		/// The transposes: the data's cotangent, and the nodes' and levels'.
		BandDataDirection applyTransposed( BandCoordinates const &bar ) const;
		void applyToNodesTransposed( BandCoordinates const &bar, std::vector<double> &radiusBar,
		                             std::vector<double> &zBar, double &psiInnerBar, double &psiOuterBar ) const;

	private:
		struct Impl;
		std::unique_ptr<Impl> impl;
	};

	/// Where each line starts, for the warm start's root finds.
	struct BandWarmStartOptions
	{
		/// The R bracket every ray's root lies in.
		double radiusLow = 0.0;
		double radiusHigh = 0.0;

		/// Samples along each ray, the first bracket from radiusLow taken.
		/// Derived: 2 psiNodes + 1, more than one per line.
		std::size_t raySamples = 0;
	};

	/**
	 * THE WARM START: the boundary flux's contours at the nodes, from root
	 * finds and no fit. Each line's end nodes are rooted along its end curve,
	 * psi_bd( R, g( R ) ) = psi; each interior node along the horizontal ray
	 * z = the Chebyshev point between its line's two end heights, at the
	 * sigma node's own position.
	 * @throws std::runtime_error naming the line and node where a ray holds
	 *         no root in the bracket.
	 */
	void inverseBandWarmStart( InverseBandProblem const &problem, BandAxis const &psiAxis,
	                           BandAxis const &sigmaAxis, BandWarmStartOptions const &options,
	                           std::vector<double> &radius, std::vector<double> &z );

	/**
	 * THE SOLVE, from ( @a radius, @a z ) at the nodes of the axes the
	 * options name: inverseBandPsiAxis() and inverseBandSigmaAxis().
	 * A symmetric problem starts from the nodes' even part.
	 * @throws std::invalid_argument for an option out of range, or an odd
	 *         number of sigma domains on a symmetric problem.
	 * @throws std::runtime_error, naming it, where D ( psi_b - psi_a ) <= 0
	 *         at a node of the start or the answer, where every halving of a
	 *         step still folds the map, or where the iterations run out.
	 */
	InverseBandSolution solveInverseBand( InverseBandProblem const &problem,
	                                      InverseBandOptions const &options,
	                                      std::vector<double> radius, std::vector<double> z );

	/**
	 * THE SOLVE WITH ITS COUNTS DERIVED where @a options leaves them zero
	 * (InverseBandOptions::psiNodes), warm from the rays at the first rung's
	 * counts and from the last rung's answer after.
	 * @throws as solveInverseBand() and inverseBandWarmStart() do.
	 */
	InverseBandSolution solveInverseBand( InverseBandProblem const &problem, InverseBandOptions const &options,
	                                      BandWarmStartOptions const &rays );

	/// The coefficient tails of a solution, relative to its extent: in psi,
	/// the largest | c_kl | of R or Z over the top quarter of psi degrees k
	/// (at least two) and every l; in sigma the same, domain by domain.
	void bandTails( InverseBandSolution const &solution, double &psiTail, double &sigmaTail );

	/// The boundary flux's contour of @a level at @a sigmaAxis's nodes, by the
	/// warm start's rays: one line, as inverseBandWarmStart() builds each.
	void inverseBandLine( InverseBandProblem const &problem, BandAxis const &sigmaAxis, double level,
	                      BandWarmStartOptions const &options, std::vector<double> &radius,
	                      std::vector<double> &z );

	/// The 2-D Chebyshev coefficients of nodal values on a psi-major grid,
	/// [ k ][ l ] row-major, k the psi degree.
	std::vector<double> chebyshevCoefficients2D( std::vector<double> const &values,
	                                             std::size_t psiNodes, std::size_t sigmaNodes );

	/// Their decay: for each psi degree k, max over l of | c_kl |, and for
	/// each sigma degree l, max over k.
	void chebyshevDecay( std::vector<double> const &coefficients, std::size_t psiNodes,
	                     std::size_t sigmaNodes, std::vector<double> &inPsi,
	                     std::vector<double> &inSigma );
}

#endif // MEQ_INVERSEBAND_HPP
