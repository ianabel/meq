#ifndef MEQ_ESTIMATOR_HPP
#define MEQ_ESTIMATOR_HPP

#include <array>
#include <memory>

#include "mfem.hpp"

#include "ExteriorDtN.hpp"
#include "GradShafranov.hpp"
#include "Source.hpp"

/*
 * The residual error estimator of refs/HDG-GradShafranov-Adaptive.pdf eq (20),
 * and the two marking strategies of its section 3.2.
 *
 * The estimator is five terms. For an element K of the triangulation, with h_K
 * its diameter, h_e the length of an edge e, E the whole skeleton and E_I its
 * interior part:
 *
 *   eta_K^2 = h_K^2 || F( psi* )/R + div_bar q_h ||_K^2                 (eta_1)
 *           + || q_h - ( 1/R ) grad_bar psi* ||_K^2                     (eta_2)
 *           + ( 1/2 ) sum_{e in E_I, e in dK} h_e    || [[ q_h ]]  ||_e^2   (eta_3)
 *           + ( 1/2 ) sum_{e in E_I, e in dK} h_e^-1 || [[ psi* ]] ||_e^2   (eta_4)
 *           +         sum_{e in E,   e in dK} h_e^-1 || psihat_h - psi* ||_e^2  (eta_5)
 *
 * and eta^2 = sum_K eta_K^2. The jumps are the paper's own: [[ q ]] :=
 * q+ . n+ + q- . n- for the vector, [[ a ]] := a+ - a- for the scalar, so
 * [[ q ]] is a scalar and both are independent of which side is called plus.
 *
 * eta_1 is the residual of the strong divergence equation -div_bar q = F/R,
 * eta_2 that of the constitutive law q = ( 1/R ) grad_bar psi, eta_3 and eta_4
 * measure the loss of conformity of the flux and of the potential, and eta_5 the
 * disagreement between the hybrid unknown and the potential on element
 * boundaries. Each vanishes identically on the exact solution, which is the
 * property the rate table in tests/convergence/EstimatorConvergence.cpp checks:
 * a term whose sign or weight is wrong does not converge at all.
 *
 * PSI-STAR, NOT PSI-H, AND WHY THAT IS THE WHOLE POINT.
 *
 * The potential in eta_1, eta_2, eta_4 and eta_5 above is psi*, the
 * post-processed solution in P_(k+1) -- GradShafranovSolver::postProcess(). The
 * paper is explicit about eta_2: built on the raw psi_h it converges at REDUCED
 * order, because it differentiates the approximation, and substituting psi*
 * is what preserves k+1. MEQ's pre-modernisation estimator used raw psi_h
 * throughout and was a degraded copy of the published one.
 *
 * That is a claim, and this class is arranged so that it is a measurement:
 * setPotential( Potential::Raw ) rebuilds every psi-dependent term on psi_h, so
 * the two can be run side by side on the same solution and on the same
 * quadrature rule. Measured on the fitted Solov'ev benchmark, eta_2 converges at
 *
 *       k     on psi*   on psi_h
 *       1       2.002      0.998
 *       2       3.000      2.002
 *       3       3.992      2.981
 *
 * -- exactly the one order the paper predicts, at every k, and a factor of 124
 * to 407 in absolute size on the finest mesh. So the claim holds, and
 * Potential::Raw exists to keep on holding it rather than as an option anybody
 * should use.
 *
 * ETA_5 AS PRINTED DOES NOT VANISH ON THE EXACT SOLUTION.
 *
 * This is the one place MEQ departs from eq (20) as written, and the reason is
 * provable rather than a matter of taste. psihat_h lives in M_h = P_k( e );
 * psi*'s trace on e is a polynomial of degree k+1, which no element of M_h can
 * represent. Writing P_M for the L2( e ) projection onto M_h, orthogonality
 * splits the printed term as
 *
 *     || psihat_h - psi* ||_e^2 = || psihat_h - P_M psi* ||_e^2
 *                              + || ( I - P_M ) psi*   ||_e^2
 *
 * and the second piece is not an error at all: put the exact psi in for psi* and
 * its best trace P_M psi in for psihat_h, and it is still O( h^(k+3/2) ), which
 * h_e^-1 and O( h^-2 ) edges turn into an O( h^k ) floor. Measured, the printed
 * term does not merely sit above that floor, it IS the floor, agreeing with it
 * to between 0.05 and 1.8 per cent at every k and every mesh -- so it converges
 * at k, not k+1, and drags the total down with it.
 *
 * Taking the difference inside M_h removes exactly the piece that carries no
 * information, restores k+1, and reproduces the rates GS-2 Table 1 reports for
 * eta_5. It is also what the paper's own prose asks for: eta_5 compares the
 * hybrid variable and the post-processed solution "as approximations to the local
 * trace", and comparing a P_k( e ) function with a degree-(k+1) trace as
 * approximations to the same thing means comparing them in P_k( e ). So
 * TraceComparison::Projected is the default, and Literal is kept only so that
 * tests/convergence/EstimatorConvergence.cpp can keep measuring the difference.
 * That test carries the numbers and the argument in full.
 *
 * ON THE EXTENSION PATH, CALL setTransferredBoundary(), AND PASS IT THE DATUM.
 * Four of the five terms are fine there -- psi* still converges at k+2 even
 * though MixedSystemForm::Reconstruct() drops the boundary-face integrator carrying
 * the transferred datum, which was measured rather than assumed and came out
 * the opposite way round from the guess. eta_5 is not fine, for a different
 * reason: on Gamma_h psihat_h is pinned to zero and the condition actually
 * imposed is phi_h, which the trace never stores. eta_5 then compares psi*
 * against zero on those faces and the difference is
 * O( dist( Gamma_h, Gamma ) ) = O( h ). Unmitigated at k = 2, eta_5 alone is
 * 4.07e-1 against eta_1 at 2.12e-3 and eta is 4.09e-1 -- the two agree because
 * the estimator IS that one term by then -- and it converges at about a half.
 * An adaptive loop driven by that would have run, produced plausible pictures
 * and refined the wrong elements.
 *
 * THAT WAS AN OMISSION AND IT IS NOW A REPAIR, WHICH IS ONE ARGUMENT. The
 * one-argument call still leaves those faces out, restoring k+1 by deleting the
 * term exactly where the geometry error lives. Passing @a datumIn rebuilds
 * phi_h instead -- GradShafranovSolver::transferredDatum(), built on
 * mfem::TransferredDatumCoefficient, which did not exist when the exclusion was
 * written -- so eta_5 compares psi* against the condition actually imposed and
 * the faces stay in. Measured at k = 2 over h = 0.213 / 0.106 / 0.053, all
 * three treatments on one solve:
 *
 *                                coarsest      finest     rate
 *     eta_1, for scale          2.1161e-03  4.7256e-05      --
 *     eta_5 on the datum        9.5889e-05  2.0281e-06    2.78
 *     eta_5 on the pinned zero  4.0688e-01  2.3226e-01    0.40
 *
 * -- two per cent of eta_1 rather than four orders larger than it, at k+1
 * rather than at a half. eta itself barely moves, 2.1746e-03 to 4.8375e-05
 * against 2.1745e-03 to 4.8375e-05 with the faces excluded, AND THAT IS THE
 * POINT rather than a disappointment: a correctly evaluated eta_5 on Gamma_h is
 * small. What changes is that the boundary elements now have an eta_5
 * contribution instead of none, so the marking sees them.
 * ExtensionConvergence.cpp's theTransferredDatumRestoresEtaFive is that table
 * and keeps the pinned column as its control; setTransferredBoundary() carries
 * the rest, including the sign trap in building the datum.
 *
 * AND IT WORKS THROUGH NEWTON. This paragraph used to say the opposite: that
 * GradShafranovSolver::postProcess() refuses the semi-linear path because
 * MixedSystemForm::Reconstruct() silently returns ~1e15 there, so the estimator was
 * available on the linear path only. Both halves stopped being true at stage 6.
 * MFEM fixed the reconstruction; the refusal was retired on a MEASUREMENT
 * rather than on a code read, since a silent 1e15 is exactly what reading the
 * fix cannot confirm; and psi* converges at k+2 through Newton -- Example 5
 * over four dyadic meshes gives 3.05, 4.05 and 5.03 at k = 1, 2, 3, with psi*
 * 47x, 113x and 125x smaller than psi_h on the finest.
 * NewtonConvergence.cpp's thePostProcessedPotentialSurvivesNewton asserts it,
 * and postProcess() carries the history in full.
 *
 * So the eta_1 constructor's meq::Source is not there in anticipation of
 * anything. eta_1 is the residual of the semi-linear equation whatever solved
 * it, and the adaptive loop the driver runs in production is the non-linear
 * one.
 */

namespace meq
{

	/**
	 * eq (20), as an mfem::ErrorEstimator, with the five terms kept apart.
	 *
	 * Borrows the solver and the source; both must outlive it. The solver must
	 * have been solved, and postProcess() must have been called on it, before
	 * GetLocalErrors() -- which is checked rather than assumed, because a
	 * post-processed potential left at zero would give a plausible-looking
	 * estimator that was really just measuring psi_h.
	 *
	 * A single total can hide one term being wrong; five rates cannot, which is
	 * why component() and localSquares() are part of the interface rather than
	 * diagnostics bolted on.
	 *
	 * The estimator caches. It recomputes when the mesh sequence changes, or when
	 * one of the setters or Reset() is called -- and NOT when the borrowed solver
	 * is solved again on the same mesh, which the mesh sequence cannot see. Call
	 * Reset() after a second solve, or build a fresh estimator, which is what the
	 * adaptive loop in tests/convergence/AdaptiveRefinement.cpp does.
	 */
	class ResidualEstimator : public mfem::ErrorEstimator
	{
		public:
			/// The five terms of eq (20), in the order the paper numbers them.
			enum class Term
			{
				Divergence = 0,   ///< eta_1, the residual of -div_bar q = F/R
				Constitutive,     ///< eta_2, the residual of q = grad_bar psi / R
				FluxJump,         ///< eta_3, [[ q_h ]] across interior edges
				PotentialJump,    ///< eta_4, [[ psi* ]] across interior edges
				TraceMismatch,    ///< eta_5, psihat_h against psi* on dK
				Transmission      ///< eta_6, the exterior transmission residual
			};

			/// Which potential the psi-dependent terms are built on. See the file
			/// comment: PostProcessed is the published estimator, Raw is the
			/// degraded one, kept so that the difference stays measured.
			enum class Potential
			{
				PostProcessed,
				Raw
			};

			/// How eta_5 compares the hybrid unknown with the potential. See
			/// ETA_5 AS PRINTED DOES NOT VANISH ON THE EXACT SOLUTION in the file
			/// comment; Projected is the default and Literal is there to keep that
			/// finding measured.
			enum class TraceComparison
			{
				Projected,   ///< || psihat_h - P_M( psi* ) ||, inside M_h
				Literal      ///< || psihat_h - psi* ||, eq (20) as printed
			};

			/// SIX SINCE 2026-09-06, AND THE SIXTH IS NOT THE PAPER'S. eq (20)
			/// has five terms and they estimate the INTERIOR discretisation
			/// error. eta_6 is a BOUNDARY functional -- the transmission residual
			/// of the exterior coupling -- and it is identically zero unless
			/// setExteriorCoupling() is called, so every case written against the
			/// five is bit-unchanged.
			static constexpr int termCount = 6;

			/// @param solverIn  solved, and post-processed if the potential is
			///                  PostProcessed. Borrowed.
			/// @param sourceIn  F( R, z, psi ). Borrowed. eta_1 evaluates it at
			///                  the potential in use, which is what makes the
			///                  term the residual of the semi-linear equation
			///                  rather than of a frozen one.
			ResidualEstimator( GradShafranovSolver &solverIn, Source const &sourceIn );

			/// The same, for a source that does not depend on psi. F is then
			/// evaluated as the coefficient F( R, z ), so eta_1 is the residual of
			/// the linear equation -- which is the same thing when F is the same
			/// thing, and is what the Solov'ev benchmark needs.
			ResidualEstimator( GradShafranovSolver &solverIn, mfem::Coefficient &sourceIn );

			ResidualEstimator( ResidualEstimator const & ) = delete;
			ResidualEstimator &operator=( ResidualEstimator const & ) = delete;

			void setPotential( Potential potentialIn );
			Potential potential() const;

			void setTraceComparison( TraceComparison comparisonIn );
			TraceComparison traceComparison() const;

			/**
			 * Boundary attributes whose Dirichlet datum is TRANSFERRED rather than
			 * stored, so that eta_5 leaves their faces out.
			 *
			 * Pass GradShafranovSolver::setExtension()'s own Gamma_h marker. On
			 * such a face psihat_h is not the condition that was imposed: phi_h is,
			 * and phi_h is a line integral of the extended flux that nothing keeps
			 * -- the trace dofs there are pinned to zero because nothing references
			 * them. eta_5 on those faces therefore compares psi* against zero, and
			 * that difference is O( dist( Gamma_h, Gamma ) ) = O( h ), not
			 * O( h^(k+2) ).
			 *
			 * MEASURED, on the stage-5 benchmark at k = 2, h = 0.213 / 0.106 /
			 * 0.053: with those faces in, eta_5 is 4.09e-1, 3.21e-1, 2.24e-1 -- a
			 * rate of about a half -- against eta_1 at 2.12e-3, 3.39e-4, 4.74e-5.
			 * So the term is four orders larger than the rest of the estimator and
			 * converging at h^(1/2), and eta is nothing but that. The other four
			 * terms are unaffected and keep k+1.
			 *
			 * PASS @a datumIn AND THE FACES ARE NO LONGER LEFT OUT, WHICH IS THE
			 * REPAIR RATHER THAN THE OMISSION. The paper's eta_5 does sum over
			 * boundary edges, with b_h = phi_h there, and
			 * GradShafranovSolver::transferredDatum() rebuilds that phi_h --
			 * mfem::TransferredDatumCoefficient, which did not exist when this
			 * exclusion was written. eta_5 then compares psi* against the
			 * condition actually imposed instead of against a zero standing in
			 * for it, and the term converges with the rest.
			 *
			 * BOTH BEHAVIOURS ARE KEPT ON PURPOSE, and the difference is one
			 * argument, because that is what a convergence study of the change
			 * needs: theTransferredDatumRestoresEtaFive measures the two side by
			 * side over the same refinement sequence.
			 *
			 * @param markerIn  sized by the largest boundary attribute, 1 where the
			 *                  datum is transferred. Copied. An empty array, the
			 *                  default, excludes nothing.
			 * @param datumIn   phi_h on those faces, or null to leave them out as
			 *                  before. BORROWED, and must outlive this estimator;
			 *                  it also reads the solver's flux, so it goes stale
			 *                  the moment the solver is solved again.
			 */
			void setTransferredBoundary( mfem::Array<int> const &markerIn,
			                             mfem::Coefficient *datumIn = nullptr );

			/// Quadrature order added to twice the degree of the potential in use.
			/// The default of 4 matches the rule the convergence tests measure the
			/// L2 error on, for the same reason: neither F/R nor 1/R is a
			/// polynomial, and a rule chosen for the polynomial part alone would
			/// be what limited the measured rate.
			void setExtraQuadratureOrder( int extraIn );

			/// eta_K, per element. MFEM's spelling, from mfem::ErrorEstimator.
			mfem::Vector const &GetLocalErrors() override; // NOLINT(readability-identifier-naming)

			/// eta, the square root of the sum over the mesh. MFEM's spelling,
			/// from mfem::ErrorEstimator. Const, and the base class says so, so
			/// the cache is mutable; it will compute if it has to.
			mfem::real_t GetTotalError() const override; // NOLINT(readability-identifier-naming)

			/// MFEM's spelling, from mfem::ErrorEstimator.
			void Reset() override; // NOLINT(readability-identifier-naming)

			/// eta_i, one term, summed over the mesh and square rooted.
			double component( Term term ) const;

			/// The per-element contribution of one term, SQUARED -- which is the
			/// additive quantity, and the one Doerfler marking needs.
			mfem::Vector const &localSquares( Term term ) const;

			/**
			 * THE LABEL TERM, L1 (ADAPTIVE-SESSION-PLAN.md section 3.2): per
			 * element, where the solver's cut rule certifies the element cut
			 * by a label and F jumps there,
			 *
			 *     e_K = c h_K max_x |[F]( x )| / ( k R( x ) |B( x )| )
			 *
			 * over the cut rule's surface points x, [F] the jump across the
			 * label that cuts the element (NormalisedSource::edgeJump() at
			 * psi_bnd, innerEdgeJump() at a box's psi_inner) and B the
			 * poloidal field there, q_h's plus the conductors'. Zero on every
			 * other element. It is the leading term of q_h's pointwise error
			 * relative to the local field in an element a label cuts: psi is
			 * C^1 across the label and grad q jumps by [F/R] across it, which
			 * no polynomial on the element follows (MEASUREMENTS.md M-636), so
			 * a served slot on a label line carries it. The 1/k is the best
			 * uniform approximation's of a kink by degree-k polynomials
			 * (Bernstein: E_k( |x| ) ~ 0.28/k on [ -1, 1 ]), k psi_h's degree.
			 * Dimensionless, in the served slots' units, and KEPT APART FROM
			 * eta: the two are never summed (section 3.2, The composition).
			 * c is MEASURED, not derived (setLabelConstant()): the largest
			 * effectivity on MirrorBoxCutRule's closed form,
			 * theLabelJumpIndicatorReadsAClosedForm, so that e_K bounds the
			 * true error there and reads in [accuracy] Target's units.
			 *
			 * Zero where F is continuous across the labels (j >= 1), and on a
			 * source that does not admit the cut edge or a run off the cut
			 * rule, where no element is certified cut.
			 */
			mfem::Vector const &labelIndicator() const;

			/// c in labelIndicator(): the label term's constant.
			/// defaultLabelConstant is the largest true-over-estimated ratio
			/// h_K |[F]|/( k R |B| ) reads on the closed form at k = 1, 2, 3
			/// and n = 16 to 64 (0.116 to 0.149, MEASUREMENTS.md M-681),
			/// raised to the next hundredth past it, so that the term bounds
			/// the closed form's error off a knife edge.
			void setLabelConstant( double constantIn );
			static constexpr double defaultLabelConstant = 0.16;

			/// The largest labelIndicator() over the mesh: L1's estimate of the
			/// label slots' relative error.
			double labelEstimate() const;

			/**
			 * THE CUT ELEMENTS' TERMS UNDER A DEVICE (ADAPTIVE-SESSION-PLAN.md
			 * AS-5): with the cut rule's device route in force, L2's share of
			 * eta_1 and L1 on every cut element whose rule K3 built come from
			 * GradShafranovSolver::cutEstimatorTerms(), and the rest from the
			 * host loop as without a Device. On by default; off, every cut
			 * element takes the host loop, the instrument the parity cases
			 * compare the kernel against on one state.
			 */
			void setDeviceCutTerms( bool on );
			/// The cut elements the last estimate's device route served, and
			/// those the host loop took on the cut rule.
			int deviceCutElements() const;
			int hostCutElements() const;

			/**
			 * THE FIELD'S OWN NORM, in eta's: || B ||_{L2( Omega_h )}, B the
			 * poloidal field q_h rotated (meq::poloidalField()) plus, under the
			 * conductor split, the conductors' field, the total a served slot
			 * reads, on eta_2's rule: the scale eta is read against in
			 * [accuracy] Target's units (ADAPTIVE-SESSION-PLAN.md AS-2). The
			 * sum is over elements in order, so the bits do not change with
			 * the thread count.
			 */
			double fieldNorm() const;
			/// fieldNorm()'s squares per element: || B ||_K^2, so that eta_K
			/// over its root is the element's relative error.
			mfem::Vector const &localFieldSquares() const;

			/**
			 * COUPLE eta TO THE EXTERIOR, so that the marking can see the one
			 * error the five terms structurally cannot.
			 *
			 * FB-5's adaptive loop measured `eta` falling by a factor of eight
			 * over four cycles while the exterior coefficients sat at 1.3194e-03
			 * at EVERY cycle, to five digits, and `Gamma_h` kept its 34 faces
			 * while the element count doubled. Those 34 elements are 11% of the
			 * mesh and carry 0.00% of `eta^2`, so no threshold would mark them.
			 * The loop was refining the interior of a problem whose answer had
			 * stopped moving on its boundary.
			 *
			 * eta_6 is GradShafranovSolver::exteriorTransmissionResidual(), which
			 * is where the quantity and its scaling are described. Set this and
			 * the term joins `GetLocalErrors()`, so Doerfler marking over the sum
			 * sees `Gamma_h` without any change to the marking itself -- which is
			 * the point: a second threshold on a second quantity would be a knob
			 * to tune, and this is not.
			 *
			 * @param exteriorIn  the same DtN the solve was coupled to. BORROWED,
			 *                    and it must outlive this estimator. Null clears.
			 */
			void setExteriorCoupling( ExteriorDtN const *exteriorIn );

			/// "eta_1" ... "eta_6", for a table heading.
			static char const *name( Term term );

		private:
			void compute() const;

			/// The exterior coupling, or null. Borrowed; see setExteriorCoupling.
			ExteriorDtN const *exterior = nullptr;

			/// F at a point, from whichever of the two constructors was used.
			double sourceValue( mfem::ElementTransformation &tr,
			                    mfem::IntegrationPoint const &ip,
			                    double radius, double z, double psi ) const;

			GradShafranovSolver *solver;
			Source const *source;
			mfem::Coefficient *sourceCoeff;
			Potential potentialChoice;
			TraceComparison comparisonChoice;
			mfem::Array<int> transferredBoundary;
			mfem::Coefficient *transferredDatumCoefficient = nullptr;
			int extraQuadratureOrder;

			/// Mesh::GetSequence() at the last compute, so that a refinement
			/// invalidates the cache without anyone having to remember to.
			mutable long sequence;
			mutable mfem::Vector errors;
			mutable std::array<mfem::Vector, termCount> squares;
			mutable std::array<double, termCount> sums;
			mutable mfem::Vector label;
			mutable mfem::Vector fieldSquares;
			mutable double fieldSum = 0.0;
			double labelConstant = defaultLabelConstant;
			bool deviceCutTerms = true;
			mutable int deviceCutCount = 0;
			mutable int hostCutCount = 0;
	};

	/**
	 * Doerfler (bulk) marking, GS-2 section 3.2 criterion A.
	 *
	 * Marks a minimal set M with sum_{K in M} eta_K^2 >= gamma sum_K eta_K^2,
	 * obtained by sorting the elements by eta_K and taking the largest until the
	 * bulk is reached. gamma near zero marks few elements and refines very
	 * locally; gamma near one marks nearly all and approaches uniform refinement.
	 *
	 * This is the criterion the convergence proof assumes -- Cockburn, Nochetto
	 * and Zhang, refs/Refs.md -- which is the reason to have it even though the
	 * paper's own experiments used the maximum criterion below.
	 *
	 * @param localErrors  eta_K, as ResidualEstimator::GetLocalErrors() returns
	 *                     it. NOT the squares: this squares them itself, so that
	 *                     both marking functions take the same argument and
	 *                     neither can be fed the wrong one.
	 * @param gamma        the marking parameter, in ( 0, 1 ].
	 * @param marked       filled with the indices of the marked elements, in
	 *                     decreasing order of eta_K.
	 */
	void markDoerfler( mfem::Vector const &localErrors, double gamma,
	                   mfem::Array<int> &marked );

	/**
	 * Maximum marking, GS-2 section 3.2 criterion B.
	 *
	 * Marks every K with eta_K >= gamma max_K eta_K. The behaviour with gamma is
	 * the reverse of Doerfler's: large gamma refines locally, small gamma
	 * approaches uniform. GS-2's own experiments used this with gamma = 0.3, and
	 * note that its convergence analysis for HDG is still open.
	 *
	 * @param localErrors  eta_K, as GetLocalErrors() returns it.
	 * @param gamma        the marking parameter, in [ 0, 1 ].
	 * @param marked       filled with the indices of the marked elements, in
	 *                     increasing order of element index.
	 */
	void markMaximum( mfem::Vector const &localErrors, double gamma,
	                  mfem::Array<int> &marked );

	/**
	 * The computational and companion meshes of GS-2 section 3.3, and the local
	 * refinement that keeps dist( Gamma_h, Gamma ) = O( h_loc ).
	 *
	 * WHY THIS IS NOT STANDARD ADAPTIVE MESH REFINEMENT, which is the whole
	 * content of section 3.3. On the extension path Omega_h is a STRICT
	 * subdomain of Omega -- the background elements lying entirely inside it --
	 * and the transfer of the Dirichlet datum is only optimal while the gap
	 * between Gamma_h and Gamma stays of the order of the LOCAL element
	 * diameter. Refine an element of T_h and its children are still inside
	 * Omega, so Gamma_h does not move at all: the gap stays where it was while
	 * h_loc halves, and dist/h_loc doubles with every cycle. That is the paper's
	 * Figure 3, and tests/convergence/AdaptiveRefinement.cpp measures it: the
	 * ratio dist/h_loc goes 0.98, 1.97, 3.94, 7.88 over three cycles with the
	 * domain held fixed -- a clean factor of two each time -- against 0.98, 1.02,
	 * 1.39, 1.36 with the update in place.
	 *
	 * The fix needs a second mesh. The COMPANION mesh T_c^h is the minimal cover
	 * of Omega-bar: every background element that meets Omega, so T_h together
	 * with the band of elements that Gamma cuts through. Nothing is ever computed
	 * on it. Its only job is to be the thing that gets refined, so that the band
	 * subdivides and some of the children fall inside Omega -- which is how T_h
	 * grows towards Gamma instead of standing still.
	 *
	 * The five steps of section 3.3, and where each one is:
	 *
	 *   1) build T_h and T_c^h from the background mesh        the constructor
	 *   2) solve and estimate on T_h, giving a marked set M    the caller
	 *   3) mark the companion elements matching M, PLUS every  refine()
	 *      companion element that Gamma cuts and that shares
	 *      an edge with something in M -- giving M_c
	 *   4) refine M_c, with no hanging nodes                   refine()
	 *   5) re-select T_h and T_c^h from the refined mesh       refine()
	 *
	 * Step 3's second half is the part that does the work: it is what pushes the
	 * refinement out into the band, and without it steps 4 and 5 are just AMR on
	 * T_h.
	 *
	 * READ THE WARNING AT THE END OF SECTION 3.3 BEFORE READING A PICTURE OF THE
	 * OUTPUT. The refinement will look as though it is crowding the boundary.
	 * That is step 3's second half doing its job -- the local proximity condition
	 * forces new, necessarily smaller, elements to appear at Gamma whatever the
	 * indicator says -- and it is NOT the error estimator concentrating there.
	 * Reading it as the latter sends you looking for a bug in the estimator that
	 * is not there.
	 *
	 * ONE DELIBERATE SIMPLIFICATION. Step 5 in the paper discards the background
	 * elements that end up in neither mesh; this keeps the whole background box.
	 * That costs memory and nothing else, and it buys something: conforming
	 * refinement of triangles PROPAGATES, and a propagation that runs off the
	 * edge of a trimmed mesh has nowhere to go. Keeping the box means it always
	 * has somewhere.
	 *
	 * OMEGA NEED NOT BE STRICTLY INSIDE THE BOX, and this class used to require
	 * it. Boundary INHERITED from the box is fitted and needs no transfer, so it
	 * simply keeps its own attribute and is left out of gammaHMarker(). The case
	 * that needs this is free boundary's half-disc, whose flat side IS the box's
	 * R = 0 edge because the domain has to reach the axis exactly. What is still
	 * required is that some boundary be GENERATED -- that there is a Gamma_h at
	 * all -- and the constructor throws if there is not.
	 */
	class AdaptiveDomain
	{
		public:
			/// @param backgroundIn  a uniform, shape-regular triangulation of a box
			///                      strictly containing Omega. Copied, because
			///                      refine() mutates it.
			/// @param levelSetIn    negative inside Omega. Copied.
			/// @param extraRefineIn how deeply to sample each element when
			///                      deciding inside/meets, as
			///                      mfem::MarkLevelSetSubdomain's own argument:
			///                      0 tests the vertices, which is exact only for
			///                      a convex Omega. The default of 1 is the cheap
			///                      insurance ExtensionConvergence.cpp also takes.
			/// @param levelSetThreadSafeIn the caller's promise that
			///                      @a levelSetIn is reentrant, which lets
			///                      mfem::MarkLevelSetSubdomain thread its
			///                      lattice loop. MFEM does so only with no
			///                      Device configured. Off by default: only
			///                      the caller can know.
			AdaptiveDomain( mfem::Mesh const &backgroundIn,
			                mfem::PositionFunction levelSetIn,
			                int extraRefineIn = 1,
			                bool levelSetThreadSafeIn = false );

			AdaptiveDomain( AdaptiveDomain const & ) = delete;
			AdaptiveDomain &operator=( AdaptiveDomain const & ) = delete;

			/// T_h, as a SubMesh of the background. Invalidated by refine(),
			/// which builds a new one -- so a solver, a transfer path or a
			/// GridFunction built on it must be rebuilt too.
			mfem::SubMesh &computational();

			/// The boundary attribute of Gamma_h on that SubMesh: the part SubMesh
			/// had to generate, which is what
			/// GradShafranovSolver::setExtension() wants marked. Every other
			/// attribute is inherited from the background box and is fitted.
			int gammaHAttribute() const;

			/// A marker over the largest boundary attribute, with Gamma_h set,
			/// ready for setExtension().
			mfem::Array<int> const &gammaHMarker() const;

			int numComputational() const;
			int numCompanion() const;
			int numBackground() const;

			/// How many times refine() has been called.
			int refinements() const;

			/// The largest and smallest element diameter of T_h. On a locally
			/// refined mesh these are the two ends of a spread, and it is the
			/// small one that a transfer path's search length has to respect.
			double largestElement() const;
			double smallestElement() const;

			/// Steps 3 to 5. @a marked indexes elements of computational().
			void refine( mfem::Array<int> const &marked );

			/// The background mesh refine() refines, for a caller tracing
			/// computational() elements through a refinement: its
			/// GetRefinementTransforms() after refine(), and
			/// computational()'s GetParentElementIDMap() into it.
			mfem::Mesh const &background() const;

			/// Steps 4 and 5 with step 3's second half left out: refine only the
			/// background elements that carry the marked elements of T_h. This is
			/// plain AMR on the computational mesh, it is what section 3.3 says
			/// does not work, and it is here to be measured failing rather than
			/// argued about.
			void refineWithoutCompanion( mfem::Array<int> const &marked );

			/// How many elements the last refine() added to the marked set through
			/// step 3's second half -- the band Gamma cuts -- rather than through
			/// the indicator. This is the warning at the end of section 3.3 as a
			/// number: refinement that appears to crowd Gamma is this count at
			/// work, and it is not the estimator concentrating there.
			int lastProximityAdditions() const;

		private:
			void select();
			void refineBackground( mfem::Array<int> const &marked, bool useCompanion );

			mfem::Mesh backgroundMesh;
			mfem::PositionFunction levelSet;
			int extraRefine;
			bool levelSetThreadSafe;

			/// Over the background elements: 1 for T_h, 1 for T_c^h.
			mfem::Array<int> insideMarker;
			mfem::Array<int> companionMarker;

			std::unique_ptr<mfem::SubMesh> computationalMesh;
			int gammaH;
			mfem::Array<int> gammaHMarkerValue;
			int refinementCount;
			int proximityAdditions;
	};

	/// The diameter of a mesh element: the largest distance between two of its
	/// vertices, which for a simplex and for any convex element is the diameter
	/// itself. NOT mfem::Mesh::GetElementSize(), which is a Jacobian-derived
	/// length scale and is a different number on an anisotropic triangle. This is
	/// the h_K and h_e of eq (20) and the h_loc of section 3.3, so it is shared
	/// rather than written twice.
	double elementDiameter( mfem::Mesh &mesh, int element );

	/// The same for a face, which in two dimensions is its length.
	double faceDiameter( mfem::Mesh &mesh, int face );

}

#endif // MEQ_ESTIMATOR_HPP
