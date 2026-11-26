#ifndef MEQ_RESIDENTITERATE_HPP
#define MEQ_RESIDENTITERATE_HPP

#include "DeviceBasis.hpp"
#include "DeviceNPC.hpp"
#include "SourceView.hpp"

#include "mfem.hpp"

#include <cmath>
#include <vector>

/**
 * @file
 *
 * THE LAST HOST READERS OF THE BORDERED ITERATE, GIVEN DEVICE ROUTES.
 *
 * **WHAT THIS IS FOR, AND IT IS A COUNT RATHER THAN A LEG.**
 * With the axis and X-point routes forced open on
 * `machine-f-diiid` under `--device cuda`, the same 12.5 MB move
 * from the axis constraint to `refreshXPoint()` to `limiterValue()`: *a leg
 * ported in isolation does not remove a transfer, it RENAMES one*, and the
 * count falls only when the last host reader of the iterate goes. Watching the
 * iterate's own buffer through every funnel of that run named exactly ten:
 *
 *   * the five plasma element loops -- `assemblePlasmaCurrent()`,
 *     `assembleCurrentColumn()`, `assembleCurrentRow()`,
 *     `assembleCurrentNormalisationCorner()` and
 *     `assembleNormalisationColumn()` -- which are meq::DevicePlasmaLoops;
 *   * the transmission constraint's gather, which is meq::DeviceRows and was
 *     already built;
 *   * the `psi_bnd` row, `limiterValue()`, which is orderedDotOnDevice();
 *   * and three COPY CONSTRUCTIONS of the iterate, whose funnels were the
 *     read. A copy of a device-valid vector is born device-valid
 *     ([M-205](../MEASUREMENTS.md)), so those need no kernel at all -- only
 *     the funnel left out and every later reader of the copy device-aware,
 *     which is copyEntriesOnDevice() for the one that is masked afterwards.
 *
 * **NONE OF IT IS A SEARCH**, which is what `DEVICE-PLAN.md` said and what
 * makes this file short beside AxisSearch.hpp: every one is a reduction, a
 * scatter or a gather over indices the host already holds.
 *
 * **EVERY ROUTE IS GATED BY THE SOLVER ON THE SAME PREDICATE AS THE AXIS
 * ROUTE**, `DeviceIsValid() && !HostIsValid()` of the vector it is handed,
 * with `MEQ_AXIS_DEVICE=force` overriding it. That gate is a predicate about
 * the DATA and is shut on every shipped case today, so every host number is
 * unchanged by construction; what the routes buy shows only once something
 * keeps the iterate on the device -- and the force switch is how that is
 * measured before it does.
 *
 * WHAT THE PLASMA LOOPS REPRODUCE, AND HOW.
 *
 *   **THE RADII AND WEIGHTS ARE CONSTANTS OF THE MESH**, built once -- phase
 *   B. On an affine mesh of one geometry they are built on the device from a
 *   meq::CoordinateField's geometric factors, which interpolate the vertices
 *   where the host loops' `scratch.Transform( ip )` applies the affine map,
 *   so a radius or a weight can differ in the last bit; parity is on printed
 *   digits. Not from `mfem::Mesh::GetGeometricFactors()`, which calls
 *   `EnsureNodes()` on the solver's own mesh: a device run that gives the
 *   mesh nodes solves a different discrete problem from a host run that does
 *   not (meq::CoordinateField says how). Any other mesh keeps the host loop,
 *   taking those same calls.
 *
 *   **EVERY EXPRESSION IN THE HOST'S ORDER**, and the device file is compiled
 *   without FMA contraction for meq::DeviceRows' recorded reason: the host
 *   build carries no `-march`, so it rounds a multiply and an add twice.
 */

namespace meq
{

	/// Which of the five plasma element loops a launch is.
	enum class PlasmaQuantity : int
	{
		/// Per element: `sum_q ( w W ) scaledF / R`. `assemblePlasmaCurrent()`.
		Current = 0,
		/// Per element, TWO sums: `sum_q ( w W / R ) dF/dpsi_ax` and the same
		/// against `psi_bnd`. `assembleCurrentNormalisationCorner()`.
		NormalisationCorner = 1,
		/// Scattered: `-( w W )( scaledF/scale )/R phi_j`. `assembleCurrentColumn()`.
		CurrentColumn = 2,
		/// Scattered: `( w W ) scaledDFdPsi/R phi_j`. `assembleCurrentRow()`.
		CurrentRow = 3,
		/// Scattered: `-( w W ) dF/dpsi_ax/R phi_j`. `assembleNormalisationColumn()`.
		AxisColumn = 4,
		/// @copydoc AxisColumn, against `psi_bnd`.
		BoundaryColumn = 5,
		/// Scattered: `-( w W ) f( Psi )/R phi_j`, f the loop view's
		/// PsiIntegrandView: assembleSourceDerivative() of a function of the
		/// normalised flux with a device form (M-386).
		PsiIntegrandColumn = 6,
		/// Per element, TWO extremes: the least and the greatest psi (with
		/// psi_c) over the element's points inside the plasma.
		/// sourceTableReach().
		TableReach = 7,
		/// Scattered: `-( w W ) F t/R phi_j`, `t` the direction's potential at
		/// the point and 1 without one: addSourceColumns() with `F`, the
		/// retained linearisation's source term; with a substituted view, its
		/// derivative along a gg' direction (M-409).
		SourceValue = 8,
		/// Scattered: `-( w W ) dF/dpsi t/R phi_j`, addSourceColumns() with
		/// dF/dpsi along a direction: `S'( psi ) t` in the applied Jacobian.
		SourceSlope = 9,
		/// Per element, ONE extreme: the largest reaction ( 1/R ) dF/dpsi over
		/// the element's points, zero off the plasma, and never below zero.
		/// elementFold()'s c_K (MEASUREMENTS.md M-347).
		ReactionPeak = 10,
		/// Per element: `sum_q ( w W ) c+`, c = ( 1/R ) dF/dpsi as
		/// SourceIntegrator::reactionAtTotal() reads it, times the element's
		/// scale, and with the gradient asked, `sum_q ( w W ) ( dc/dpsi ) phi_j`
		/// where c > 0, times the same scale, element-major: the per-element
		/// tau's T_K and g_K (setTauFollowsReaction(); DevicePlasmaLoops::
		/// elementTau()).
		ElementTau = 11
	};

	/// Which function of `G = g^2` a PsiIntegrandView is.
	enum class PsiIntegrandKind : int
	{
		Root = 0,              ///< g
		SlopeOverRoot = 1,     ///< G'/( 2 g span )
		PsiSlopeOverRoot = 2,  ///< Psi G'/( 2 g span )
		RatioOverRoot = 3      ///< H/( 2 g ), H the numerator profile
	};

	/**
	 * A FUNCTION OF THE NORMALISED FLUX THAT A KERNEL CAN EVALUATE: the
	 * delivered toroidal flux's integrand `g( Psi )` and the three the q-driven
	 * pin rows differentiate it into, with `G = g^2` carried as a polynomial
	 * (ascending coefficients, the q loop's fit) or as a profile's knots
	 * (hermiteKnots(), a spline's). Zero where `Psi <= 0`, where `G <= 0` and
	 * where the span vanishes, as the host lambdas it replaces are. No default
	 * member initialisers, for meq::AxisCandidate's reason. M-386.
	 */
	struct PsiIntegrandView
	{
		int kind;
		mfem::real_t psiAxis;
		mfem::real_t psiBoundary;
		int polynomialCount;
		mfem::real_t polynomial[ 12 ];
		ProfileView square;
		ProfileView numerator;
	};

	/// The integrand at @a psi, without the 1/R the quadrature carries; the
	/// same arithmetic on the host and the device. With @a gated false, the
	/// support's Psi > 0 is not tested: a cut rule's inside points are inside
	/// by construction, as NormalisedSource::fInsidePlasma() reads them.
	MFEM_HOST_DEVICE inline mfem::real_t psiIntegrand( PsiIntegrandView const &v, KnotView const *knots,
	                                                   mfem::real_t psi, bool gated = true )
	{
		mfem::real_t const span = v.psiAxis - v.psiBoundary;
		if ( span == mfem::real_t( 0 ) )
			return mfem::real_t( 0 );
		mfem::real_t const x = ( psi - v.psiBoundary )/span;
		if ( gated && !( x > mfem::real_t( 0 ) ) )
			return mfem::real_t( 0 );
		mfem::real_t value = mfem::real_t( 0 );
		mfem::real_t slope = mfem::real_t( 0 );
		if ( v.polynomialCount > 0 )
		{
			mfem::real_t power = mfem::real_t( 1 );
			mfem::real_t lower = mfem::real_t( 1 );
			for ( int j = 0; j < v.polynomialCount; ++j )
			{
				value += v.polynomial[ j ]*power;
				if ( j > 0 )
				{
					slope += mfem::real_t( j )*v.polynomial[ j ]*lower;
					lower *= x;
				}
				power *= x;
			}
		}
		else
		{
			value = evaluateProfile( v.square, knots, x );
			if ( v.kind == static_cast<int>( PsiIntegrandKind::SlopeOverRoot )
			     || v.kind == static_cast<int>( PsiIntegrandKind::PsiSlopeOverRoot ) )
				slope = evaluateProfilePrime( v.square, knots, x );
		}
		if ( !( value > mfem::real_t( 0 ) ) )
			return mfem::real_t( 0 );
		mfem::real_t const g = std::sqrt( value );
		switch ( v.kind )
		{
			case static_cast<int>( PsiIntegrandKind::Root ):
				return g;
			case static_cast<int>( PsiIntegrandKind::SlopeOverRoot ):
				return slope/( mfem::real_t( 2 )*g*span );
			case static_cast<int>( PsiIntegrandKind::PsiSlopeOverRoot ):
				return x*slope/( mfem::real_t( 2 )*g*span );
			case static_cast<int>( PsiIntegrandKind::RatioOverRoot ):
				return evaluateProfile( v.numerator, knots, x )/( mfem::real_t( 2 )*g );
			default:
				return mfem::real_t( 0 );
		}
	}

	/**
	 * Everything one element's thread needs, as plain types and pointers.
	 *
	 * No default member initialisers, for the reason meq::AxisCandidate gives.
	 */
	struct PlasmaLoopView
	{
		SourceView source;
		KnotView const *knots;
		/// XP-1's per-element flag; zero skips the element whole.
		int const *flags;
		/// The exact cut rule's elements, integrated on their own rules
		/// (meq::DeviceCutRoute); non-zero skips the element whole. Null is
		/// none.
		int const *cut;
		/// `psi_c` per quadrature point, `shift[ shiftOffsets[ e ] + q ]`.
		int const *shiftOffsets;
		mfem::real_t const *shift;
		int hasShift;
		/// `shape[ q*dofs + j ]`: the reference element's shape functions at
		/// the rule's points, exactly `CalcShape()`'s.
		mfem::real_t const *shape;
		/// `radius[ e*quadPoints + q ]`, likewise `z` and `weight`.
		mfem::real_t const *radius;
		mfem::real_t const *z;
		mfem::real_t const *weight;
		/// `elementDofs[ e*dofs + j ]`, the potential-space dof of local `j`.
		int const *elementDofs;
		/// PsiIntegrandColumn's function, its knots in `knots`.
		PsiIntegrandView integrand;
		/// SourceValue's and SourceSlope's direction, in the state's layout and
		/// read where `state` is, or null.
		mfem::real_t const *along;
		int hasAlong;
		mfem::real_t const *state;
		int potentialStart;
		int elements;
		int quadPoints;
		int dofs;
		/// The current scale, which CurrentColumn divides by.
		mfem::real_t scale;
		int quantity;
	};

	/**
	 * The five plasma element loops of the bordered Newton, on the device.
	 *
	 * **PHASE B IS prepare() AND IT RUNS ONCE PER MESH.** It refuses -- and
	 * the caller keeps the host loop -- on anything the host loop handles and
	 * these cannot: a vector or non-L2 potential space (the scatter is
	 * race-free only because no two elements share a dof), or elements that do
	 * not share ONE finite element and ONE rule, since the host builds its rule
	 * per element from `2k + OrderW() + extra` and a curved mesh can disagree
	 * with itself.
	 *
	 * It is keyed on the space, the mesh and the mesh's sequence number, so an
	 * adaptive cycle that refines the mesh under a surviving solver rebuilds it
	 * rather than indexing a stale table -- which would not throw, it would
	 * name other elements.
	 */
	class DevicePlasmaLoops
	{
		public:
			/// Build or confirm phase B for @a potential at @a extraOrder.
			/// @return whether the routes are available.
			/// @param coordinates the geometry the device tables are built
			///        from; null builds one for this call. The mesh is never
			///        given nodes (meq::CoordinateField).
			bool prepare( mfem::FiniteElementSpace &potential, int extraOrder,
			              CoordinateField *coordinates = nullptr );

			/**
			 * One or two per-element partial sums, left DEVICE-VALID.
			 *
			 * Per element and not a total, for `assemblePlasmaCurrent()`'s
			 * reason: the host sums an array indexed by element, in element
			 * order, so that the answer does not depend on a thread count --
			 * and the caller does the same with these.
			 *
			 * @param second required for NormalisationCorner and ignored
			 *        otherwise.
			 */
			bool integrate( PlasmaQuantity quantity, SourceView const &source,
			                DeviceConstants const &constants,
			                mfem::Vector const &state, int potentialStart,
			                mfem::Vector &first, mfem::Vector *second ) const;

			/**
			 * A column or a row the size of @a state, zero outside the potential
			 * dofs of plasma elements, left DEVICE-VALID.
			 */
			bool scatter( PlasmaQuantity quantity, SourceView const &source,
			              DeviceConstants const &constants,
			              mfem::Vector const &state, int potentialStart,
			              mfem::real_t scale, mfem::Vector &out,
			              mfem::Vector const *along = nullptr,
			              mfem::Array<KnotView> const *knots = nullptr ) const;

			/**
			 * PsiIntegrandColumn: `-( w W ) f( Psi )/R phi_j` into a state-sized
			 * @a out, over the plasma's elements with psi_c, @a knots
			 * @a integrand's own table. Left DEVICE-VALID.
			 */
			bool scatterIntegrand( PsiIntegrandView const &integrand,
			                       mfem::Array<KnotView> const &knots,
			                       DeviceConstants const &constants,
			                       mfem::Vector const &state, int potentialStart,
			                       mfem::Vector &out ) const;

			/**
			 * `sum_q ( w W ) f( Psi )/R` per element over EVERY element, with
			 * no psi_c and no plasma flag -- integrateOverDomain()'s domain,
			 * at whatever rule these tables were prepared for -- each element
			 * summed in double in rule order and stored once. Left DEVICE-VALID.
			 */
			bool integrateIntegrand( PsiIntegrandView const &integrand,
			                         mfem::Array<KnotView> const &knots,
			                         mfem::Vector const &potential, int potentialStart,
			                         mfem::Vector &perElement ) const;

			/**
			 * The potential at every point of the rule prepare() built, beside
			 * the point tables themselves: entry `e*pointsPerElement + q`, the
			 * host loops' order. @a psi is left device-valid, and the tables
			 * are prepare()'s own; a host caller reads all four with
			 * HostRead(). Summed over the element's dofs in the host's order.
			 * @return false, having touched nothing, unless prepare() succeeded.
			 */
			/**
			 * `out[ potentialStart + dof_j( e ) ] += factors[ e*Q + q ] phi_j( q )`,
			 * point by point in rule order, element by element: the
			 * scatter a host loop over this rule does with a pointwise factor
			 * it computed itself. @a out keeps what it held and is left
			 * DEVICE-VALID. What lets a host-evaluated integrand -- a
			 * std::function nobody can run on a card -- have its element work
			 * on the device (M-386).
			 */
			bool scatterPointFactors( mfem::Vector const &factors, int potentialStart,
			                          mfem::Vector &out ) const;

			/**
			 * THE PER-ELEMENT tau's TABLE ON THE DEVICE (PlasmaQuantity::
			 * ElementTau): into @a follow, T_K = @a scale[ e ] sum_q ( w W ) c+
			 * per element, and with @a gradient, g_K = @a scale[ e ]
			 * sum_q ( w W ) ( dc/dpsi ) phi_j where c > 0, ( dofs x elements )
			 * element-major -- the layout DarcyHybridization::NPCGradient()'s
			 * `tau_grad` reads. dc/dpsi is SourceIntegrator::reactionAtTotal()'s
			 * central difference at its step. One thread per element, each
			 * writing its own entries; both left DEVICE-VALID. Every element
			 * the fixed rule integrates; the cut ones (excludeCutElements())
			 * are the caller's.
			 */
			bool elementTau( SourceView const &source, DeviceConstants const &constants,
			                 mfem::Vector const &state, int potentialStart, mfem::Vector const &scale,
			                 mfem::Vector &follow, mfem::Vector *gradient ) const;

			/// The cut elements the next launches leave to meq::DeviceCutRoute,
			/// borrowed (DeviceCutRoute::cutFlags()); null is none.
			void exclude( mfem::Array<int> const *cutFlags ) const;

			bool pointValues( mfem::Vector const &potential, int potentialStart,
			                  mfem::Vector &psi, mfem::Vector const *&radiusOut,
			                  mfem::Vector const *&zOut,
			                  mfem::Vector const *&weightOut,
			                  int &pointsPerElement ) const;

		private:
			PlasmaLoopView view( PlasmaQuantity quantity, SourceView const &source,
			                     DeviceConstants const &constants,
			                     mfem::Vector const &state, int potentialStart,
			                     mfem::real_t scale ) const;

			mfem::FiniteElementSpace const *space = nullptr;
			mfem::Mesh const *mesh = nullptr;
			long sequence = -1;
			int extra = 0;
			/// 0 not asked for this signature, 1 available, -1 refused.
			int status = 0;

			int elements = 0;
			int quadPoints = 0;
			int dofs = 0;
			mfem::Vector shape;
			mfem::Vector radius;
			mfem::Vector z;
			mfem::Vector weight;
			mfem::Array<int> elementDofs;
			mutable mfem::Array<int> const *excluded = nullptr;
	};

	/**
	 * The source at every node of an L2 potential space, scanned on the
	 * device: the largest `| F( R, z, psi ) |` over all of them, and which
	 * elements have a node exactly on `R = 0`.
	 *
	 * `F` is the WHOLE source, as `Source::f()` gives it: the plasma term
	 * through makePlasmaSourceView() plus, for a coil-augmented source, the
	 * conductors through makeCoilViews() -- the sum that class's `f()` is.
	 * The maximum is exact in any order, being a selection.
	 *
	 * @param maps one per element, from meq::affineTrianglesOf().
	 * @param onAxis resized to the element count and left host-valid: 1 where
	 *        a node of the element lies on the axis.
	 * @return false, having changed nothing the caller reads, with no Device;
	 *         on a source neither view describes; on a space that is not
	 *         scalar L2 of one finite element numbered element by element; or
	 *         on a mesh with an element `affineTrianglesOf()` could not map.
	 */
	bool axisSourceScanOnDevice( Source const &source,
	                             mfem::FiniteElementSpace &space,
	                             mfem::Vector const &potential,
	                             mfem::Array<AffineTriangle> const &maps,
	                             mfem::real_t &scale, mfem::Array<int> &onAxis );

	/**
	 * `v[ index ] = value`, or `v[ index ] += value` when @a add, on the
	 * device; @a v is left device-valid. One entry of a vector that lives
	 * there, changed without the vector coming over to have it changed.
	 * @return false, having touched nothing, with no `mfem::Device`.
	 */
	bool setEntryOnDevice( mfem::Vector &v, int index, mfem::real_t value,
	                       bool add );

	/**
	 * `out[ k ] = source[ indices[ k ] ]`, on the device; @a out is left
	 * device-valid. A support's worth of a device-valid vector, so that
	 * meq::CompressedRows can compress a row without the row coming over.
	 */
	bool gatherOnDevice( mfem::Vector const &source,
	                     mfem::Array<int> const &indices, mfem::Vector &out );

	/**
	 * `out[ 0 ] = sum_k weights[ k ] source[ indices[ k ] ]`, summed in @a k
	 * order from zero by ONE thread, which is the host's loop exactly. Used for
	 * the `psi_bnd` row, a handful of entries, where a parallel reduction would
	 * buy nothing and cost the order.
	 */
	bool orderedDotOnDevice( mfem::Vector const &source,
	                         mfem::Array<int> const &indices,
	                         mfem::Vector const &weights, mfem::Vector &out );

	/**
	 * `destination[ indices[ k ] ] = source[ indices[ k ] ]`, on the device.
	 * The cold state's mask, which keeps the essential trace entries of the
	 * iterate and nothing else.
	 */
	/// @copydoc plasmaElementKernel
	bool pointScatterKernel( mfem::Vector const &shape, mfem::Array<int> const &elementDofs,
	                         mfem::Vector const &factors, int elements, int quadPoints, int dofs,
	                         int potentialStart, mfem::Vector &out );

	/// @copydoc plasmaElementKernel
	bool domainIntegrandKernel( PsiIntegrandView const &integrand, KnotView const *knots,
	                            mfem::Vector const &shape, mfem::Array<int> const &elementDofs,
	                            mfem::Vector const &radius, mfem::Vector const &weight,
	                            mfem::Vector const &potential, int potentialStart,
	                            int elements, int quadPoints, int dofs, mfem::Vector &perElement );

	/**
	 * `v[ indices[ k ] ] = value` for every k, on the device; @a v is left
	 * device-valid. The essential trace rows of a right-hand side zeroed where
	 * it lives: the retained linearisation's back-solve (M-409).
	 */
	bool fillEntriesOnDevice( mfem::Vector &v, mfem::Array<int> const &indices,
	                          mfem::real_t value );
	/// @copydoc plasmaElementKernel
	bool fillEntriesKernel( mfem::Vector &v, mfem::Array<int> const &indices,
	                        mfem::real_t value );

	bool copyEntriesOnDevice( mfem::Vector const &source,
	                          mfem::Array<int> const &indices,
	                          mfem::Vector &destination );

	/**
	 * The largest of `source[ begin, end )` and the FIRST index holding it --
	 * the axis constraint's nodal fallback, which is a strict `>` walk from
	 * `-inf` and so keeps the earliest of equals and skips NaN. Two exact
	 * reductions rather than an arg-max: MFEM's `ArgMaxReducer` breaks a tie
	 * by join order, which is the one thing the walk does not. @a bestIndex is
	 * -1 and @a best `-inf` when nothing exceeds `-inf`, as the walk leaves
	 * them. Two scalars cross the bus; the vector does not.
	 */
	bool nodalPeakOnDevice( mfem::Vector const &source, int begin, int end,
	                        mfem::real_t &best, int &bestIndex );

	/**
	 * The kernel halves, in the device translation unit; no-ops returning
	 * false without a device language. See AxisSearch.hpp for why the split.
	 */
	bool plasmaElementKernel( PlasmaLoopView const &inputs,
	                          mfem::real_t *first, mfem::real_t *second );
	/// @copydoc plasmaElementKernel
	bool plasmaScatterKernel( PlasmaLoopView const &inputs, mfem::real_t *out );
	/// @copydoc plasmaElementKernel
	bool elementTauKernel( PlasmaLoopView const &inputs, mfem::real_t const *scale, mfem::real_t *follow,
	                       mfem::real_t *gradient );

	/**
	 * The cut elements' share of the per-element tau's table:
	 * `follow[ e ] += scale[ e ] cutFollow[ e ]`, and with @a gradient
	 * `gradient[ i ] += scale[ e ] cutGradient[ i ]` over each element's
	 * entries, @a cutFollow and @a cutGradient zero off the cut elements
	 * (meq::DeviceCutRoute's totals and rows, scattered). False without a
	 * device language.
	 */
	bool elementTauCutKernel( mfem::Vector const &scale, mfem::Vector const &cutFollow,
	                          mfem::Vector const *cutGradient, mfem::Vector &follow, mfem::Vector *gradient );
	/// @copydoc plasmaElementKernel
	bool gatherKernel( mfem::Vector const &source, mfem::Array<int> const &indices,
	                   mfem::Vector &out );
	/// @copydoc plasmaElementKernel
	bool nodalPeakKernel( mfem::Vector const &source, int begin, int end,
	                      mfem::real_t &best, int &bestIndex );
	/// @copydoc plasmaElementKernel
	bool orderedDotKernel( mfem::Vector const &source,
	                       mfem::Array<int> const &indices,
	                       mfem::Vector const &weights, mfem::Vector &out );
	/**
	 * `sum_k a( aBegin + k ) b( bBegin + k )`, or `sum_k a( aBegin + k )`
	 * with @a b null, over @a count entries, ACCUMULATED IN DOUBLE by an
	 * mfem::reduce on the device: what a quadrature feeding a q-driven pin row
	 * is contracted with (meq::SafetyFactorEquilibrium). A reduction
	 * reassociates, so it is not bit-identical to a host loop; no contract
	 * asks that of it. @copydoc plasmaElementKernel
	 */
	bool doubleDotKernel( mfem::Vector const &a, int aBegin, mfem::Vector const *b, int bBegin,
	                      int count, double &out );
	/// @copydoc plasmaElementKernel
	bool copyEntriesKernel( mfem::Vector const &source,
	                        mfem::Array<int> const &indices,
	                        mfem::Vector &destination );
	/**
	 * DevicePlasmaLoops' phase B tables out of MFEM's geometric factors:
	 * `radius`, `z` and `weight` at every point, and an L2 space's
	 * element-contiguous dof table, `e*dofs + j`.
	 * @copydoc plasmaElementKernel
	 */
	/// @copydoc plasmaElementKernel
	bool pointPotentialKernel( mfem::Vector const &shape,
	                           mfem::Array<int> const &elementDofs,
	                           mfem::Vector const &potential, int potentialStart,
	                           int elements, int quadPoints, int dofs,
	                           mfem::Vector &psi );
	/// @copydoc plasmaElementKernel
	bool axisSourceScanKernel( SourceView const &view,
	                           mfem::Array<KnotView> const &knots,
	                           mfem::Array<CoilView> const &coils, int coilCount,
	                           SourceReal permeability,
	                           mfem::Array<AffineTriangle> const &maps,
	                           mfem::Vector const &nodeXi,
	                           mfem::Vector const &nodeEta,
	                           mfem::Vector const &potential,
	                           int elements, int nodes,
	                           mfem::real_t &scale, mfem::Array<int> &onAxis );
	/// @copydoc plasmaElementKernel
	bool setEntryKernel( mfem::Vector &v, int index, mfem::real_t value,
	                     bool add );
	bool plasmaLoopGeometryKernel( mfem::Vector const &coordinates,
	                               mfem::Vector const &determinants,
	                               mfem::Vector const &quadWeights,
	                               int elements, int quadPoints, int dofs,
	                               mfem::Vector &radius, mfem::Vector &z,
	                               mfem::Vector &weight,
	                               mfem::Array<int> &elementDofs );

}

#endif // MEQ_RESIDENTITERATE_HPP
