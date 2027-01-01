#ifndef MEQ_GRADSHAFRANOV_HPP
#define MEQ_GRADSHAFRANOV_HPP

#include <algorithm>
#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <vector>
#include <string>
#include <stdexcept>

#include "mfem.hpp"

#include "Anisotropy.hpp"
#include "Coils.hpp"
#include "ContentSource.hpp"
#include "ConductorStore.hpp"
#include "CutRoute.hpp"
#include "CutRule.hpp"
// Phase B's payload is a member, so its definition has to be visible here.
// It is MFEM types and PODs only -- no device language -- so a host build
// includes it exactly as a device build does.
#include "DeviceBasis.hpp"
#include "DeviceNPC.hpp"
#include "ExteriorDtN.hpp"
#include "FaceQuadratureTable.hpp"
#include "Materials.hpp"
#include "NewtonTail.hpp"
#include "PlasmaComponent.hpp"
#include "PointLocator.hpp"
#include "QuadratureTable.hpp"
#include "ResidentIterate.hpp"
#include "Source.hpp"

/*
 * The HDG discretisation of the Grad-Shafranov operator, on MFEM's MixedSystemForm.
 *
 * MEQ solves the fixed-boundary problem
 *
 *     -div_bar( ( 1/R ) grad_bar( psi ) ) = F( R, z, psi ) / R    in Omega
 *                                     psi = g_D                   on Gamma
 *
 * with the flux q := ( 1/R ) grad_bar( psi ) carried as an unknown in its own
 * right, so that the magnetic field is obtained at the same order as psi rather
 * than one order down. In first-order form,
 *
 *     R q - grad_bar( psi ) = 0,     -div_bar( q ) = F/R.
 *
 * This is the LDG-H method of refs/HDG-GradShafranov.pdf eq (8), restated with
 * the block structure explicit as refs/HDG-GradShafranov-Adaptive.pdf eq (13):
 *
 *     ( R q_h, v )_Th + ( psi_h, div_bar v )_Th - < psihat_h, v.n >_dTh  = 0
 *     ( q_h, grad_bar w )_Th - < qhat_h.n, w >_dTh                       = ( F/R, w )_Th
 *     < qhat_h.n, mu >_dTh\Gamma_h                                       = 0
 *     psihat_h = g_D  on Gamma_h
 *
 * with the numerical flux qhat_h.n := q_h.n -+ tau( psi_h - psihat_h ); the sign
 * there is the subject of a long comment in the .cpp, and it is not the one the
 * papers print.
 *
 * THREE PATHS THROUGH THIS CLASS, chosen by which setSource() is called.
 *
 * When F does not depend on psi the problem is linear: F goes to the right hand
 * side as a coefficient, the trace system is a matrix, and one direct solve
 * finishes it. When F does depend on psi the problem is semi-linear and is
 * closed by Newton, with the source moved off the right hand side and into the
 * operator as a non-linear potential mass term. Both papers use an
 * Anderson-accelerated Picard iteration instead; the reasons for departing are
 * in CLAUDE.md, and the price is that every Source must supply dF/dpsi.
 *
 * And when the source's profiles are functions of NORMALISED flux -- which is
 * how an equilibrium is actually specified -- psi on the magnetic axis is a
 * functional of the solution rather than data, and becomes an UNKNOWN of the
 * non-linear system: setSource( NormalisedSource &, double ) closes the trace
 * and psi_ax together by a bordered Newton. That is a structural change and not
 * an extra term, for the reason recorded on that overload.
 *
 * TWO BOUNDARY REGIMES, chosen by whether setExtension() is called.
 *
 * Without it the domain is polygonal and fitted, Gamma_h == Gamma, and psi = g_D
 * is an essential condition on the trace: setBoundaryData() supplies g_D,
 * MixedSystemHybridization::SetEssentialBC eliminates those trace dofs, and that is the
 * whole of it. That is stages 2 and 4, and it stays the simpler configuration.
 *
 * With it the true boundary Gamma is a curved level set that the mesh does not
 * follow, the mesh is a polygonal subdomain D_h of the region Gamma encloses, and
 * the datum is carried from Gamma to Gamma_h = dD_h along transferring paths, by
 * the technique of Cockburn and Solano -- refs/HDG-GradShafranov-Adaptive.pdf
 * sections 2.1-2.2. The transferred datum
 *
 *     phi_h( x ) = g( a( x ) ) + int_sigma C E_h( u_h ) . m ds
 *
 * -- with C = R, u_h the flux as MixedSystemForm holds it, which is -q, and m the unit
 * tangent of the path from x on Gamma_h to a( x ) on Gamma -- depends on the
 * unknown flux through the second term, so it is not data to be eliminated; it
 * is a coupling into the operator. See setExtension() for how that
 * changes the assembly, and note that the change is structural rather than an
 * extra term.
 *
 * There is no local post-processing (stage 3) and no adaptivity (stage 6).
 *
 * WHAT IS AND IS NOT MEQ'S SIGN CONVENTION FOR q -- read before using flux().
 *
 * MixedSystemForm is built for the mixed system
 *
 *     ┌         ┐ ┌   ┐   ┌    ┐
 *     | Mu  -Bt | | u |   | bu |
 *     | -B  -Mp | | p | = | bp |
 *     └         ┘ └   ┘   └    ┘
 *
 * whose flux obeys u = -k grad p, the opposite sign to the Grad-Shafranov q.
 * The MFEM integrators that make the hybridization consistent -- the constraint
 * NormalTraceJumpIntegrator and the trace rows of HDGDiffusionIntegrator -- have
 * that sign baked in and take no scaling argument, so the flux block of the
 * assembled system necessarily holds -q, not q. That negation is undone once,
 * in solve(), and only in the separate GridFunction that flux() returns; the
 * block vector itself stays in MixedSystemForm's convention throughout, because the
 * Newton residual is assembled by MixedSystemForm and expects it there. Do not "fix"
 * one without the other.
 */

namespace meq
{
	/// An equilibrium posed by one pressure function; meq/PressureIntegrator.hpp
	/// and meq/PressureSource.hpp have them.
	class PressureIntegrator;
	class PressureLaw;
	struct PressureReading;
	struct StatePoint;

	/// FB-7's exterior conductors; meq/Coils.hpp has it. Forward declared so
	/// that this header does not pull in a file it needs only by reference.
	///
	/// **IT IS `ExteriorCoilSet` AND NOT `CoilSet`, WHICH IS THE TYPE DOING THE
	/// WORK.** An exterior conductor contributes nothing to the interior
	/// equation, so the set that carries one has no `f()` -- and a `CoilSet`,
	/// whose `f()` IS the interior source term, is therefore the wrong thing to
	/// hand this class. Passing one is now a compile error rather than a run
	/// that converges having silently dropped a conductor's current from the
	/// source. See meq::ExteriorCoilSet.
	class ExteriorCoilSet;
	class ConductorField;

	/**
	 * A FUNCTION OF THE NORMALISED FLUX GIVEN AS DATA, so that it has a device
	 * form (meq::PsiIntegrandView): `g( Psi ) = sqrt( G )` with `G = g^2` a
	 * polynomial, ascending (`polynomial`, at most twelve coefficients) or a
	 * profile (`square`, which must have a POD form: hermiteKnots() makes one
	 * of a piecewise cubic exactly), or one of the three functions of it the
	 * q-driven pin rows differentiate into. Zero where `Psi <= 0` or `G <= 0`.
	 * MEASUREMENTS.md M-386.
	 */
	struct PsiIntegrand
	{
		PsiIntegrandKind kind = PsiIntegrandKind::Root;
		std::vector<double> polynomial;
		Profile const *square = nullptr;
		Profile const *numerator = nullptr;
	};
	class ContinuousInterpolant;
	class StateInterpolant;


	/**
	 * ONE FACE OF A LIMITER POLYGON: the mesh face, and the element on the side
	 * the limiter ENCLOSES -- the plasma side, whose polynomial is the one
	 * evaluated there.
	 */
	struct LimiterPolygonFace
	{
		int face;
		int element;
		/// TRUE when `element` is the face's Elem2, which decides which of the
		/// two integration points the face transformation carries is the one to
		/// read.
		bool second;
	};


	/**
	 * THE LIMITER POLYGON OF @a mesh: the faces separating @a attribute from
	 * everything else.
	 *
	 * A face is on the limiter exactly when it separates the enclosed region
	 * from anything else, which is a question with a yes-or-no answer per face
	 * and needs no geometry at all. Faces on the mesh BOUNDARY are skipped: the
	 * limiter is a closed curve inside Omega, and a boundary face carrying the
	 * attribute means the enclosed region runs off the edge of the mesh, which
	 * is a limiter that is not enclosing anything.
	 *
	 * @throws std::runtime_error if the attribute is absent from the mesh, or
	 *         present but bounding no interior face -- both of which would
	 *         otherwise leave an EMPTY polygon, whose maximum is minus infinity
	 *         and whose border row is all zeroes. That does not diverge: it
	 *         converges, to a `psi_bnd` pinned by nothing.
	 */
	std::vector<LimiterPolygonFace> collectLimiterPolygon( mfem::Mesh &mesh,
	                                                       int attribute );


	/**
	 * `max( psi_h + psi_c )` OVER THE POLYGON, AND THE BORDER ROW THAT GOES
	 * WITH IT -- the containing element, its potential shape functions at the
	 * contact, its dofs, and where the contact is.
	 *
	 * **THIS IS THE ONE IMPLEMENTATION OF THE CONSTRAINT `setLimiterSurface()`
	 * IMPOSES, AND IT IS FREE RATHER THAN A METHOD SO THAT IT CAN STAY THE
	 * ONLY ONE.** A caller holding a field and no solver needs the same number
	 * -- `GradShafranovSolver::psiBoundary()` is the CONVERGED value -- and a
	 * caller who cannot call this writes the constraint out again.
	 *
	 * **WHICH IS THE THING TO AVOID, BECAUSE THE WRONG RESTATEMENT CONVERGES.**
	 * "max psi over the meshed limiter surface" describes the maximum over the
	 * enclosed REGION as well as it describes this one, and the region contains
	 * the magnetic axis -- so that reading returns `psi_ax`, the driver's first
	 * plasma-support freeze is posed with a span of nearly zero, and the run
	 * reaches a wall-hugging annulus rather than failing. MEASUREMENTS.md M-165.
	 *
	 * @a values is read at `offset + dof` in @a space's numbering, so a bordered
	 * Newton's block state vector and a bare `mfem::GridFunction` both work.
	 * @a conductors may be null, and then `psi_c` is exactly zero and every
	 * meshed path is bit-identical.
	 *
	 * Per face: `psi_h` restricted to a straight face is a polynomial of degree
	 * `k` in one variable, so a coarse uniform scan brackets its maximum and a
	 * golden section closes on it. Deliberately derivative-free -- the bracket
	 * is what makes it robust against the several interior maxima a high-degree
	 * restriction may carry, and a Newton step on `psi'` would find whichever
	 * stationary point it started nearest, maximum or not.
	 *
	 * THE SCAN IS OVER THE WHOLE POLYGON AND NOT SEEDED FROM THE LAST CONTACT.
	 * AxisConstraint::LocatedAxis can seed, because it is rooting a field over a
	 * two-dimensional mesh where a sweep costs real time; this is a handful of
	 * faces -- 19 on the shipped fixture -- so an exhaustive scan is cheaper
	 * than the bookkeeping, and it cannot lose the contact to another lobe of
	 * the curve the way a seeded search can.
	 */
	/**
	 * The central-difference step for `mfem::ExtensionBoundaryQuadrature()` and
	 * `mfem::ExtensionRegionQuadrature()`: MFEM's own `ExtensionFDStep()`,
	 * `cbrt( eps )`, the optimum for a central difference in either format.
	 *
	 * **A PATH GIVEN ITS LEVEL SET'S GRADIENT IGNORES IT.** The driver gives
	 * every path one (meq::LevelSet), so its sweeps difference nothing and
	 * carry no step. The step still matters for a path built without a
	 * gradient, which differences its endpoints and so reads round-off divided
	 * by the step. Single needs a step that follows its own
	 * epsilon: a double-tuned one puts the sweep's degeneracy floor above
	 * every measure a real face can have, so every quadrature point is
	 * skipped and the exterior coupling drops out of the bordered Jacobian.
	 *
	 * **IT IS PUBLIC SO THAT A CALLER COMPUTING THE SAME QUANTITY TWO WAYS CAN
	 * GIVE BOTH HALVES THE SAME STEP.** A central difference's error is a
	 * deterministic function of its step, so it is common to two sweeps that
	 * share one and cancels exactly -- and appears in full the moment they do
	 * not (M-189). **A test that contracts against a differenced sweep must pass
	 * this too.**
	 */
	inline double extensionFdStep()
	{
		return static_cast<double>( mfem::ExtensionFDStep() );
	}


	/**
	 * A tolerance this build's `real_t` can actually reach, floored from the
	 * caller's own historical value at ten `eps`.
	 *
	 * **A TOLERANCE THAT DOES NOT SCALE WITH `real_t` IS A BUILD-CONFIGURATION
	 * BUG WEARING A NUMERICAL COSTUME**: single
	 * precision cannot get within seven orders of a `1e-12`, and an iteration
	 * asked for one is refused rather than answered (M-217).
	 *
	 * **IT IS NOT HOW GradShafranovSolver's NEWTON STOPS.** The two Newton
	 * paths -- the plain one and the bordered one -- take the request
	 * unfloored, use this floor as a GATE, and below it go on until a step
	 * stops halving the residual (GradShafranovSolver::newtonStoppedAtRoundOff()).
	 * A fixed `10 eps` is an ABSOLUTE residual, and the floors it stood in for
	 * are not one number: measured over the single suite they run from
	 * `0.07 eps` to `4.2 eps` (5th to 95th percentile), and `10 eps` sat over
	 * them by 17 at the median -- a quadratic step short. M-306.
	 *
	 * What still floors here: the iterations that have no measured floor of
	 * their own -- the contour tracer's corrector (a RELATIVE target, M-218),
	 * the KINSOL globalisations and the Picard fixed point (picardTolerance()),
	 * and the toroidal map's statement of its inner solve's accuracy. In double
	 * it is `2.2e-15`, under every historical value in the tree, so
	 * `std::max` returns the caller's own literal.
	 */
	inline double newtonTolerance( double historical )
	{
		return std::max( historical,
		                 10.0*static_cast<double>(
			                 std::numeric_limits<mfem::real_t>::epsilon() ) );
	}


	/**
	 * The same, for a FIXED-POINT iteration: the same floor, and the reason it
	 * can be the same is a measurement.
	 *
	 * **A QUADRATICALLY CONVERGENT ITERATION OVERSHOOTS ITS TARGET AND A
	 * LINEARLY CONVERGENT ONE STOPS AT IT.** Newton's last step squares the
	 * residual, so a target within an order of the arithmetic's own floor is
	 * met on the step that crosses it. Picard contracts by a fixed factor and
	 * approaches its floor from above, so a fixed-point target is only
	 * reachable if it sits clear of where the MAP's own error parks the
	 * iterate -- which is a property of how the map is evaluated, not of
	 * Picard.
	 *
	 * Evaluated as a correction on the NPC residual, as solveByPicard() does,
	 * that floor is Newton's. Measured in single, Anderson-Picard's scaled
	 * update stalls at **2.98e-07** on `NewtonConvergence`'s Example 5 at
	 * `k = 2, n = 16` and at **8.9e-08 to 1.2e-07** on GS-2 section 4.2 at
	 * `k = 1, n = 16 to 48` -- one to two and a half `eps` -- so the `10 eps`
	 * [[newtonTolerance]] floors at is reached with a margin of four, in 13
	 * and 31 to 117 iterations, where double takes 57 to 210 on the second.
	 * The map evaluated the other way -- the condensed system solved for the
	 * whole field each step, which solveByPicard() records -- stalls the same
	 * iteration at **5.80e-05**, 49 times short of `10 eps`, and needs a
	 * `4096 eps` floor to converge at all; there the Picard arms of Example 5
	 * reach an L2 error of 1.04e-04 and 2.16e-04 against Newton's 2.98e-05,
	 * where at this floor all four agree to 2.9846e-05. M-220.
	 *
	 * In double it is the caller's own value, since every caller in the tree
	 * passes more than `10 eps`.
	 */
	inline double picardTolerance( double historical )
	{
		return newtonTolerance( historical );
	}

	/**
	 * The relative tolerance at which a MESH POINT counts as lying on a
	 * filament, floored by what the mesh's own coordinates can resolve.
	 *
	 * **A COINCIDENCE TEST IS A TEST ABOUT TWO STORED NUMBERS, SO ITS
	 * TOLERANCE BELONGS TO THE FORMAT THEY ARE STORED IN.** `psi_c` is
	 * genuinely infinite on a line current, so a vertex ON one is a
	 * configuration error that no tolerance makes valid -- and a vertex placed
	 * there BY CONSTRUCTION is only there to an ulp. Measured: a box on
	 * `[ 0.6, 1.4 ]` at `n = 8` puts a vertex at `R = 1.0` exactly, and under
	 * `MFEM_PRECISION = single` the stored coordinate is one float ulp off it,
	 * `6.0e-08` -- forty-five thousand times `meq::ConductorField`'s own
	 * `1e-12` default, so the refusal does not fire and the error arrives
	 * later from inside a solve, naming a field point instead of a vertex.
	 *
	 * `std::max`'d, and in double `64 eps` is `1.4e-14` against that `1e-12`,
	 * so the double build refuses exactly what it always refused. The other
	 * half of the policy is untouched and is what says this is a coincidence
	 * test rather than a clearance test: a filament a millimetre off a vertex
	 * is `1e-03` away, which clears even the single floor by a hundred and
	 * thirty. `ConductorField` cannot express this itself -- it is MFEM-free
	 * so that CI can build it, and therefore cannot ask what `real_t` is --
	 * which is why it takes the number from the caller that owns the mesh.
	 * M-222.
	 */
	inline double meshCoincidenceTolerance( double historical )
	{
		return std::max( historical,
		                 64.0*static_cast<double>(
			                 std::numeric_limits<mfem::real_t>::epsilon() ) );
	}

	double limiterPolygonMaximum( mfem::FiniteElementSpace const &space,
	                              std::vector<LimiterPolygonFace> const &polygon,
	                              mfem::Vector const &values, int offset,
	                              ConductorField const *conductors,
	                              int &element, mfem::Vector &shape,
	                              mfem::Array<int> &dofs, double &radius, double &z );


	/**
	 * The same maximum, of a caller's own field, with nothing else wanted from
	 * it. Collects the polygon from @a field's own mesh, so it needs no solver
	 * and no ordering against one.
	 */
	double limiterPolygonMaximum( mfem::GridFunction const &field, int attribute,
	                              ConductorField const *conductors );


	/**
	 * The index of the first entry of @a v that is non-zero and is NOT listed in
	 * @a support, or -1 when there is none.
	 *
	 * @a support must be sorted ascending and free of duplicates; the search is
	 * a merge of the two, so it costs one pass over @a v.
	 *
	 * **THIS IS THE TEETH ON meq::CompressedRows AND IT IS NOT A FORMALITY.**
	 * Compressing a border row is exact only while the recorded support really
	 * does cover every non-zero the assembly wrote. A support list that falls
	 * out of step with the scatter it came from drops real terms from a dot
	 * product, and the bordered Newton then converges to something: a row that
	 * is wrong in magnitude does not diverge, it reaches a different
	 * equilibrium. So the list is checked against the thing it claims to
	 * describe rather than trusted.
	 */
	int firstNonzeroOutside( mfem::Vector const &v,
	                         std::vector<int> const &support );


	/**
	 * A set of border rows that share one support, stored as that support and
	 * the values on it.
	 *
	 * **THE BORDER ROWS ARE 99% ZERO AND THE DOT PRODUCTS WALKED ALL OF IT.**
	 * A transmission row is written only on the flux vdofs of the elements
	 * owning a `Gamma_h` boundary face -- at `k = 2` on the shipped machine
	 * case, at most 984 entries of about 109,200, a factor of 111 -- and the
	 * current row only on the potential dofs of elements the plasma fill
	 * reached. The bordered elimination contracts every row against every
	 * column, `( N + 4 )^2` times per Newton step, so the leg was streaming
	 * about 290 MB per call to multiply-add a quarter of a per cent of it.
	 *
	 * **AND COMPRESSING IT IS EXACT, WHICH A BLOCKED GEMM WOULD NOT BE.**
	 * `total += row( i )*v( i )` with `row( i )` exactly `0.0` leaves `total`
	 * bit-unchanged, so summing the surviving terms in ASCENDING INDEX ORDER
	 * reproduces the dense loop's every partial sum. That is why the support is
	 * sorted and why `dot()` walks it in order. The one thing it does not
	 * reproduce is the SIGN of a total that is exactly zero -- `-0.0 + 0.0` is
	 * `+0.0` -- and the second is a `v` carrying a NaN or an infinity outside
	 * the support, which the dense loop would propagate and this does not. Both
	 * are states in which the solve has already failed.
	 *
	 * **THE SUPPORT IS PLAIN HOST MEMORY AND THAT IS DELIBERATE.** `rowDot()`
	 * carries three `HostRead()` calls and a comment recording that
	 * `mfem::Array<int>` is device state on the same footing as an
	 * `mfem::Vector` -- an array handed to a device-aware operation comes back
	 * device-valid and `operator[]` is as raw as `Vector::operator()`. A
	 * `std::vector<int>` is never handed to one, so it cannot acquire a device
	 * copy and needs no sync. The vectors it gathers FROM still do.
	 */
	class CompressedRows
	{
		public:
			/// Forget everything.
			void clear();

			/// Compress @a rows onto @a support, which must be sorted ascending
			/// and free of duplicates. Every row must be at least as long as the
			/// largest support index.
			void compress( std::vector<mfem::Vector> const &rows,
			               std::vector<int> const &support );

			/// The one-row form.
			void compress( mfem::Vector const &row,
			               std::vector<int> const &support );

			/// How many rows.
			int rowCount() const;

			/// The shared support, ascending.
			std::vector<int> const &support() const;

			/// The compressed values, row major over support(), which is the
			/// layout meq::DeviceRows::upload() takes. Exposed so a device
			/// mirror can be built without a second copy of the rows; nothing
			/// on the host path needs it, and it is const for that reason.
			std::vector<double> const &values() const;

			/// @a v restricted to the support, in support order. One gather
			/// serves every row.
			void gather( mfem::Vector const &v, std::vector<double> &out ) const;

			/// Row @a row against a vector already restricted by gather().
			double dot( int row, std::vector<double> const &gathered ) const;

			/// Row @a row against @a v, gathering into @a scratch on the way.
			double dot( int row, mfem::Vector const &v,
			            std::vector<double> &scratch ) const;

		private:
			std::vector<int> supportIndices;
			/// rowCount() by supportIndices.size(), row major.
			std::vector<double> rowValues;
			int rows = 0;
	};


	/**
	 * A constant HDG stabilisation parameter tau.
	 *
	 * Both papers set tau = 1 and note that optimal order needs only tau = O(1).
	 * MFEM's HDGDiffusionIntegrator does not do that by default: its built-in
	 * stabilisation is ( beta +- ( alpha/2 )( u.n )/|u.n| ){ h^-1 Q }, scaled by
	 * the inverse local mesh size and by the diffusion coefficient. That is the
	 * LDG choice, and it is not harmless here -- measured on the Solov'ev
	 * benchmark it costs a full order in the flux, k instead of k+1, while psi
	 * still converges at k+1. See tests/convergence/SolovievConvergence.cpp,
	 * which carries the numbers.
	 *
	 * HDGDiffusionIntegrator::SetStabilization() is the designed way out.
	 * HDGStabilization::StabValue() divides the quadrature weight out before
	 * calling Eval() and multiplies it back afterwards, so returning a bare
	 * constant tau assembles exactly < tau psi, w >.
	 *
	 * IsConstant() is true, which means EvalGrad() is never called. That matters
	 * more than it looks: fem/mixed_system/bilininteg_hdg.hpp warns that omitting
	 * EvalGrad for a state-dependent stabilisation gives "no wrong answer, only
	 * slow Newton convergence -- a failure that survives a passing regression
	 * suite". A constant tau cannot fall into that hole, which is a further
	 * reason to prefer it now that the problem can be non-linear. Do not make
	 * tau solution dependent without supplying EvalGrad.
	 */
	class ConstantStabilization : public mfem::HDGStabilization
	{
		public:
			explicit ConstantStabilization( double tauIn );

			/// MFEM's spelling, from HDGStabilization.
			bool IsConstant() const override; // NOLINT(readability-identifier-naming)

			/// MFEM's spelling, from HDGStabilization. Every argument is ignored:
			/// that is the whole point of a constant tau.
			mfem::real_t Eval( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
			                   mfem::real_t uhat,
			                   mfem::ElementTransformation &tr ) const override;

			/// MFEM's spelling, from HDGStabilization: the constant tau as data,
			/// so upstream's batched face routes weigh their points on the
			/// device. Eval() returns the rule's value, so the claim is true by
			/// construction.
			bool GetRule( mfem::HDGStabilizationRule &rule ) const override; // NOLINT(readability-identifier-naming)

			double tau() const;

		private:
			double tauValue;
	};

	/**
	 * A HDG STABILISATION SCALED BY THE DIFFUSION COEFFICIENT, FLOORED AT THE
	 * AXIS: tau( x ) = tau0/max( R, R_f ), which is tau0 nu( x ) with
	 * nu = 1/R wherever R >= R_f.
	 *
	 * WHAT nu IS, EXACTLY. The flux equation is ( R q, v ) + ... = 0, so
	 * q = ( 1/R ) grad_bar( psi ) and the operator is -div_bar( nu grad_bar psi )
	 * with nu = 1/R -- in metres^-1, with no mu_0 in it: mu_0 lives in F. The
	 * face term < tau( psi_h - psihat_h ), w > has the units of q.n times psi,
	 * so tau is in m^-2 and tau0 here is in m^-1: it is the 1/ell of Nguyen,
	 * Peraire and Cockburn's tau = kappa/ell, a fixed length and not a mesh
	 * size. A constant tau = 1 is tau0 = R in this form, which is weakest
	 * relative to the operator exactly where nu is largest, at small R.
	 *
	 * WHY IT IS WANTED. The element-local problem is singular at tau = 0 on
	 * the degree-k modes orthogonal to P_{k-1}: those have no discrete gradient,
	 * so the face term is the whole of their energy, and the lowest local
	 * eigenvalue is ( k + 1 ) tau |dK|/|K| -- measured exact on any triangle --
	 * while tau h/nu is small; for k >= 3 it saturates at the cubic bubble's
	 * Dirichlet eigenvalue ~ nu/h^2 when tau h/nu is large. A reaction
	 * ( 1/R ) dF/dpsi = nu dF/dpsi > 0 reaching it makes the local solve
	 * singular, which is the element-local fold of the rotating mirror. With
	 * tau = tau0 nu the nu cancels: the criterion reads
	 * dF/dpsi < ( k + 1 ) tau0 |dK|/|K|, the same at every radius.
	 * CLAUDE_HDGGS.md has the derivation and MEASUREMENTS.md M-287 to
	 * M-289 the measurement.
	 *
	 * EXACT AT THE QUADRATURE POINT. Eval() reads the physical point off the
	 * transformation it is handed, which every MFEM route -- the per-face loop,
	 * the batched face tables and the nonlinear residual and gradient -- passes
	 * with the element's integration point set. The two sides of an interior
	 * face are the same physical point, so tau is single valued on a face.
	 *
	 * THE AXIS, AND WHY R IS FLOORED. Unbounded, tau0/R fails at the axis in
	 * two separate ways, and the floor removes both (MEASUREMENTS.md M-290,
	 * M-292):
	 *
	 *   * ON A FACE MEETING R = 0 AT A VERTEX, the integral of tau0/R against
	 *     a shape function that does not vanish there diverges like log( 1/R ),
	 *     so what is assembled is the face rule's sum, tau0 sum_q w_q/x_q
	 *     times |e|/h, and int_e tau ds -- tau h -- is a constant of 13 to 18
	 *     at tau0 = 3 that refinement never reduces and a finer rule makes
	 *     larger. HDG's flux estimate carries tau h^( k+1 ) | psi |_( k+1 )
	 *     beside h^( k+1 ) | q |_( k+1 ), so in that strip of elements q
	 *     converges at k, and a strip of width h makes that k + 1/2 in L2:
	 *     MFEM's h^-1 LDG cost, confined to the strip.
	 *   * ON A FACE LYING ON R = 0, the transformation puts quadrature points
	 *     at | R | ~ 1e-18 -- either sign -- rather than at zero on a gmsh
	 *     mesh, and tau0/R there is ~1e18: the face term then swamps the
	 *     residual in round-off and Newton stalls near 1e-2.
	 *
	 * Floored, tau <= tau0/R_f at every point whatever h and whatever the
	 * rule, tau h -> 0 under refinement, and what is left at the axis is what
	 * a constant tau has there: R_f sets the flux's constant near the axis --
	 * about as R_f^-1/2, the strip it covers being R_f wide -- not its order.
	 * It is a fixed LENGTH, not a number of elements: what restores the order
	 * is that tau's bound does not grow as h falls, and measured, q holds it
	 * with R_f from a fifth of an element to twenty-five. R_f > 0 is
	 * required: R_f = 0 is the unbounded form, and a stabilisation measured
	 * defective is not offered as an option. A face lying ON the axis is a fitted Dirichlet face with
	 * psihat = 0 exact, so the tau0/R_f it takes is consistent there, and the
	 * floor makes tau finite on it with no rule of its own. Off the axis --
	 * R >= R_f everywhere, as on every tokamak box -- the floor never binds
	 * and this is tau0/R exactly. GradShafranovSolver::setTauScaling()
	 * refuses a mesh with any vertex or node at R < 0, where nu < 0 and the
	 * operator itself is meaningless.
	 *
	 * IsConstant() is TRUE, and that is a statement about the STATE: MFEM's
	 * contract is "s depends on neither the potential nor its trace", and
	 * position is neither. So EvalGrad() is never called and is not needed,
	 * and the bilinear and batched assembly paths accept it.
	 *
	 * Thread safe in the sense GradShafranovSolver::setAssemblyMode() asks:
	 * two doubles, and stack storage per call on the caller's transformation.
	 */
	class DiffusionScaledStabilization : public mfem::HDGStabilization
	{
		public:
			/// @param tau0In        tau0, in m^-1.
			/// @param floorRadiusIn R_f, in m: tau = tau0/max( R, R_f ).
			/// @throws std::invalid_argument unless @a floorRadiusIn is
			///         finite and positive -- 0 would be the unbounded tau0/R
			///         that MEASUREMENTS.md M-290 measured defective at the
			///         axis, and a negative floor is no floor.
			explicit DiffusionScaledStabilization( double tau0In,
			                                       double floorRadiusIn = defaultFloorRadius );

			/// R_f's default, 0.1 m: the floor the mirror suites were swept to
			/// choose (MEASUREMENTS.md M-292, M-293).
			/// meq::MirrorStabilisation::floorRadius, the mirror's default and
			/// meq::DiscretisationConfig's TauFloorRadius default, is this
			/// number, which that MFEM-free header writes and this one cannot
			/// name; SolverContract holds the two equal.
			static constexpr double defaultFloorRadius = 0.1;

			/// MFEM's spelling, from HDGStabilization. True: position
			/// dependent, state independent.
			bool IsConstant() const override; // NOLINT(readability-identifier-naming)

			/// MFEM's spelling, from HDGStabilization. Only @a tr is read.
			mfem::real_t Eval( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
			                   mfem::real_t uhat,
			                   mfem::ElementTransformation &tr ) const override;

			/// MFEM's spelling, from HDGStabilization: tau0/max( x_0, R_f ) as
			/// data, which upstream's batched face routes evaluate on the
			/// device at the point the element's map gives. Eval() and at()
			/// both evaluate this rule, so the claim is true by construction.
			bool GetRule( mfem::HDGStabilizationRule &rule ) const override; // NOLINT(readability-identifier-naming)

			/// tau0, in m^-1.
			double tau0() const;

			/// R_f, in m.
			double floorRadius() const;

			/// tau at a face point of radius @a radius, tau0/max( R, R_f ) --
			/// the rule Eval() applies, exposed so that it can be tested
			/// without a mesh.
			double at( double radius ) const;

		private:
			double tau0Value;
			double floorRadiusValue;
	};

	/**
	 * The psi-dependent source, as a domain integrator on the potential space.
	 *
	 * This is the whole of what makes the problem semi-linear, and the only
	 * place dF/dpsi is used. It contributes
	 *
	 *     residual: -( F( R, z, psi_h ), w )/R
	 *     Jacobian: -( ( dF/dpsi )( R, z, psi_h ) w, v )/R
	 *
	 * on each element. The minus and the 1/R are the same pair that
	 * setSource( mfem::Coefficient & ) applies to the linear right hand side,
	 * and for a Source whose f() does not depend on psi the two paths assemble
	 * exactly the same numbers -- which is worth knowing, because it makes the
	 * Solov'ev benchmark usable as a cross-check of the Newton path.
	 *
	 * The sign is not a free choice. MixedSystemForm assembles the potential row as
	 * -B q - Mp psi = bp, and under hybridization the local solve is handed the
	 * negated datum, so the local potential residual reads
	 *
	 *     B u + D psi + E psihat = -bp.
	 *
	 * Moving -( F/R, w ) from bp into D is what puts the source under the
	 * Newton iteration, and it arrives with the sign it had on the right hand
	 * side. See the note in the .cpp for the arithmetic.
	 *
	 * The Jacobian is the exact derivative of the residual this same class
	 * assembles, evaluated on the same quadrature rule, so the two cannot drift
	 * apart through a rule change. What they can drift apart through is a wrong
	 * Source::dFdPsi, which is what tests/unit/SourceTests.cpp checks against a
	 * finite difference of f(), and what the finite-difference Jacobian check in
	 * tests/convergence/NewtonConvergence.cpp checks once more at the level of
	 * the assembled reduced operator.
	 */
	/**
	 * WHICH LINEARISATION THE FIELD BLOCK OF THE JACOBIAN CARRIES.
	 *
	 * The residual is the same function either way. This chooses only what the
	 * semi-linear term contributes to the DERIVATIVE of it, and so it chooses
	 * the iteration rather than the problem:
	 *
	 *     Newton   field block = A_lin - ( 1/R )( dF/dpsi ) M
	 *     Picard   field block = A_lin
	 *
	 * where A_lin is the hybridized HDG operator with no reaction term -- the
	 * flux mass, the divergence and the tau stabilisation, and nothing that
	 * depends on psi.
	 *
	 * **ONE STEP OF Picard IS THE CLASSICAL PICARD MAP, and that is why there is
	 * a Jacobian in a method that is not supposed to have one.** Undamped, from
	 * the current iterate u^k,
	 *
	 *     A_lin d = -( A_lin u^k - b( u^k ) )   =>   u^{k+1} = A_lin^-1 b( u^k ),
	 *
	 * which is `solve the linear problem with the source frozen at the last
	 * iterate` written as a defect correction. The increment form is used
	 * because it is what lets the bordered elimination, the Armijo loop and the
	 * augmented norm be reused unchanged; under hybridization applying
	 * A_lin^-1 is a ComputeH plus a trace solve either way, so it costs nothing
	 * extra.
	 *
	 * **THE RESIDUAL IS NEVER FROZEN, AND THAT IS DELIBERATE.** At the iterate
	 * F( R, z, psi_h ) and F( R, z, psi^k ) are the same numbers, so freezing it
	 * changes no step; it changes only what is evaluated AWAY from the iterate,
	 * which is the Armijo trials and the differenced border columns. Freezing it
	 * there would make the field part of the merit affine in the field, so the
	 * line search would stop seeing the field excursion it exists to catch, and
	 * it would put the border columns on a source the residual is not using.
	 * Both are avoided by leaving AssembleElementVector alone.
	 *
	 * **IT DOES NOT CHANGE WHICH EQUILIBRIUM IS REPORTED.** The fixed points of
	 *
	 *     Phi( x ) = x - alpha M( x )^-1 G( x )
	 *
	 * are the zeros of G whatever non-singular M is, and only the field block of
	 * M moves here. What does change is the iteration matrix,
	 * I - M^-1 J = M^-1 diag( K, 0 ) with K the reaction, so the convergence is
	 * linear at a rate set by the reaction against the elliptic operator instead
	 * of quadratic. That is the Picard trade, and this is a robustness route,
	 * not a faster one.
	 *
	 * Picard's other property here is structural rather than numerical.
	 * AssembleElementGrad gates its contribution on the plasma component and
	 * AssembleElementVector does not, so the reaction is the ONLY part of the
	 * field Jacobian that depends on the moving support -- and dropping it is
	 * what makes `a Jacobian assembled on a different support from its residual`
	 * unable to arise in that block at all.
	 */
	enum class FieldLinearisation
	{
		/// The exact derivative of the residual. The default, and what every
		/// rate in the suite is measured with.
		Newton,
		/// The reaction term omitted, leaving A_lin. See above.
		Picard
	};

	/**
	 * THE LINEARISATION ONE STEP OF THE BORDERED LOOP TAKES: EDGE-NEWTON-PLAN.md
	 * section 3.1's V_k, chosen per step by a meq::LinearisationPolicy.
	 *
	 * The residual, the merit and every decision of the loop are the same
	 * whatever is chosen here; only the direction moves. So the loop's fixed
	 * points are the zeros of the residual for any choice, and a choice that
	 * is not the exact derivative costs the order and not the answer.
	 *
	 * reaction = edge = 1 with slack 0 is Newton, the exact derivative and
	 * today's Armijo test; reaction = edge = 0 is the bordered Picard's A_lin
	 * (meq::FieldLinearisation::Picard). Anything between is a blend, which no
	 * shipped policy takes.
	 */
	struct LinearisationChoice
	{
		/// theta in [ 0, 1 ], on the source's reaction -( dF/dpsi )/R M.
		double reaction = 1.0;
		/// theta_Gamma in [ 0, 1 ], on the cut rule's edge term J^Gamma
		/// (meq::CutPlasmaEdge), multiplying CutPlasmaEdge::edgeWeight.
		double edge = 1.0;
		/// eta >= 0, the nonmonotone allowance of Li & Fukushima's
		/// derivative-free line search: a trial is accepted where
		/// m( u + alpha d ) <= ( 1 + eta ) m( u ) - sigma_1 || alpha d ||^2,
		/// sigma_1 the Armijo constant (meq::armijoConstant). Zero is today's
		/// Armijo test, to the bit. A Picard or blended direction need not
		/// descend the merit, which is what the allowance is for; it must be
		/// summable over the solve, which is the policy's obligation.
		double slack = 0.0;
		/**
		 * sigma >= 0, PSEUDO-TRANSIENT CONTINUATION'S SHIFT on the field
		 * block: sigma int phi_i phi_j/( R |K| ) over every element K, the
		 * mass on the potential divided by the element's area, so that
		 * sigma = 1 is the size of the element's own diffusion whatever the
		 * mesh (local time stepping). A pseudo-time step of the potential
		 * only: the border rows are algebraic and take none. Zero is the
		 * linearisation without it, to the bit (meq::PseudoTransientPolicy).
		 */
		double shift = 0.0;

		/// Newton: the exact derivative, no slack, no shift.
		bool isNewton() const
		{
			return reaction == 1.0 && edge == 1.0 && slack == 0.0 && shift == 0.0;
		}

		/// The bordered Picard's A_lin: no reaction and no edge term.
		bool isPicard() const
		{
			return reaction == 0.0 && edge == 0.0;
		}

		bool operator==( LinearisationChoice const & ) const = default;
	};

	/// The Armijo test's sufficient-decrease constant: the bordered loop's
	/// m( u + alpha d ) < ( 1 - c alpha ) m( u ), "the mildest useful constant"
	/// -- what is wanted is a step that does not make things worse, not an
	/// optimal one -- and Li & Fukushima's sigma_1 under a slack.
	inline constexpr double armijoConstant = 1.0e-4;

	/**
	 * WHAT A meq::LinearisationPolicy MAY READ: what the bordered loop has
	 * already measured when it asks, EDGE-NEWTON-PLAN.md section 3.1.
	 */
	struct StepRecord
	{
		/// Where in the loop the question is asked. Head is every iteration,
		/// before its step is computed. Stopping is an inverse solve's best
		/// fit reached under the linearisation in force, where the loop would
		/// stop. The other three are the loop's own failure sites: the step
		/// budget of one linearisation spent, a line search that found no
		/// finite trial, and a run of crawls reaching setStallLimit(). At
		/// every site but Head a policy that changes the linearisation keeps
		/// the solve going where the loop would otherwise end it.
		enum class Site
		{
			Head,
			Stopping,
			BudgetSpent,
			LineSearchFailed,
			Crawled
		};

		Site site = Site::Head;
		/// The loop's iteration, and the iterations taken since the
		/// linearisation last changed.
		int iteration = 0;
		int sameChoiceSteps = 0;
		/// setNewtonControl()'s cap on one linearisation's steps.
		int budget = 0;
		/// The merit -- the augmented norm the Armijo test and the history
		/// read -- at this iterate, at the cold iterate (the reference), and
		/// the solve's target.
		double merit = 0.0;
		double reference = 0.0;
		double target = 0.0;
		/// The merit history and its field block, per accepted iterate and
		/// this one last; the damping each accepted step took, one shorter.
		std::vector< double > const *meritHistory = nullptr;
		std::vector< double > const *fieldHistory = nullptr;
		std::vector< double > const *dampingHistory = nullptr;
		/// The linearisation the last step took.
		LinearisationChoice previous;
		/**
		 * THE LAST STEP'S ACTUAL AGAINST PREDICTED REDUCTION of the field
		 * block's residual: ||R_k|| - ||R_k+1||, and ||R_k|| - ||R_k + alpha J d||
		 * with J d one residual difference along the step's field direction.
		 * NaN on the first step and unless wantsPrediction().
		 */
		double actualReduction = std::numeric_limits< double >::quiet_NaN();
		double predictedReduction = std::numeric_limits< double >::quiet_NaN();
		/// Elements whose cut-rule certificate changed over the last step
		/// (inside, outside, cut); zero without the cut rule.
		int decisionFlips = 0;
		/**
		 * THE STIFFNESS, unless wantsStiffness() says no (NaN then): the
		 * source's reaction against the field block's diffusion on each
		 * element's own scale, max |dF/dpsi| h_K^2 over the plasma, and the
		 * edge term's, max |[F]| h_K/|grad psi_h| over the cut elements'
		 * surface points (zero without the cut rule).
		 */
		double reactionShare = std::numeric_limits< double >::quiet_NaN();
		double edgeShare = std::numeric_limits< double >::quiet_NaN();
	};

	/**
	 * EDGE-NEWTON-PLAN.md SECTION 3.1's HOOK: THE LINEARISATION OF EACH STEP
	 * OF THE BORDERED LOOP, CHOSEN BY THE CALLER. A library interface and,
	 * deliberately, not a TOML key: Globalisation is not exposed
	 * (CLAUDE.md), and a policy that moved a default would be a new decision
	 * with its own measurement.
	 *
	 * The loop asks choose() at the head of every iteration and at each of
	 * its failure sites (StepRecord::Site). Whatever it returns, the loop
	 * guarantees: the step is nonsingular wherever the bordered elimination
	 * is; the residual, the merit and the decisions do not depend on the
	 * choice; and acceptance is the Armijo test, or Li & Fukushima's under a
	 * slack. Convergence is declared on the merit whatever was chosen; the
	 * round-off stop only under Newton.
	 */
	class LinearisationPolicy
	{
		public:
			virtual ~LinearisationPolicy() = default;

			/// The linearisation in force before the first step: what the
			/// first StepRecord::previous holds.
			virtual LinearisationChoice initial() const
			{
				return LinearisationChoice{};
			}

			/// The linearisation of the step about to be computed.
			virtual LinearisationChoice choose( StepRecord const &record ) = 0;

			/// The merit at which the loop stops under the linearisation in
			/// force, given the solve's @a target and the cold @a reference: the
			/// target, unless a policy stops earlier to hand over (the loop then
			/// asks choose() again before stopping).
			virtual double stoppingTarget( double target, double reference ) const
			{
				(void)reference;
				return target;
			}

			/// How many times setNewtonControl()'s cap the loop may run in
			/// all: one per linearisation the policy hands through.
			virtual int budgetPhases() const
			{
				return 1;
			}

			/// Whether StepRecord's predicted reduction is wanted: it costs
			/// one residual evaluation a step.
			virtual bool wantsPrediction() const
			{
				return false;
			}

			/// Whether StepRecord's stiffness is wanted: it costs one pass
			/// over the plasma's quadrature points a step.
			virtual bool wantsStiffness() const
			{
				return false;
			}

		protected:
			LinearisationPolicy() = default;
			LinearisationPolicy( LinearisationPolicy const & ) = default;
			LinearisationPolicy & operator=( LinearisationPolicy const & ) = default;
	};

	/// The default and the semismooth method: the exact derivative at every
	/// step, no slack. Globalisation::None.
	class NewtonPolicy final : public LinearisationPolicy
	{
		public:
			LinearisationChoice choose( StepRecord const &record ) override;
	};

	/**
	 * Globalisation::BorderedPicardThenNewton AS A POLICY: A_lin -- no
	 * reaction, no edge term -- until the merit falls to
	 * max( target, tolerance x reference ), or a failure site is reached
	 * under it (its step budget spent, no finite trial, a stall); Newton from
	 * then on. Its budget is two phases of setNewtonControl()'s cap.
	 */
	class BorderedPicardThenNewtonPolicy final : public LinearisationPolicy
	{
		public:
			/// @throws std::invalid_argument unless @a tolerance is in ( 0, 1 ].
			explicit BorderedPicardThenNewtonPolicy( double tolerance );

			LinearisationChoice initial() const override;
			LinearisationChoice choose( StepRecord const &record ) override;
			double stoppingTarget( double target, double reference ) const override;
			int budgetPhases() const override;

			/// Whether the handoff came at the tolerance rather than at a
			/// failure site.
			bool handedOffAtTolerance() const;

		private:
			double tolerance;
			bool picard = true;
			bool atTolerance = false;
	};

	/**
	 * PSEUDO-TRANSIENT CONTINUATION AS A POLICY: Newton's linearisation with
	 * LinearisationChoice::shift, sigma, on the field block, by switched
	 * evolution relaxation (Mulder & van Leer; Kelley & Keyes 1998). sigma
	 * starts at @a initialShift and follows the merit, sigma_k+1 = sigma_k
	 * m_k+1/m_k within a factor of ten a step, halved after a whole step and
	 * multiplied by ten at a failure site (no finite trial, a crawl); it
	 * hands to Newton, one way, when sigma falls below
	 * @a handoffShift after a whole step, or when the merit reaches
	 * max( target, @a tolerance x reference ). The fixed points are the
	 * residual's zeros whatever sigma is: a shift moves the direction, never
	 * the answer. Two phases of setNewtonControl()'s cap. A last rung for a
	 * cold start the Newton model does not reach (MEASUREMENTS.md M-810).
	 */
	class PseudoTransientPolicy final : public LinearisationPolicy
	{
		public:
			/// @throws std::invalid_argument unless 0 < @a handoffShift <
			///         @a initialShift and @a tolerance is in ( 0, 1 ].
			PseudoTransientPolicy( double initialShift, double handoffShift, double tolerance );

			LinearisationChoice initial() const override;
			LinearisationChoice choose( StepRecord const &record ) override;
			double stoppingTarget( double target, double reference ) const override;
			int budgetPhases() const override;

			/// Whether the shift has been handed to Newton, and the shift in
			/// force.
			bool handedOff() const;
			double shiftInForce() const;

		private:
			double initialShift;
			double handoffShift;
			double tolerance;
			double shift;
			double lastMerit = -1.0;
			bool continuing = true;
	};

	/**
	 * EDGE-NEWTON-PLAN.md SECTION 2.5's SAFEGUARD AGAINST CYCLING, on the
	 * bordered loop's decisions: the plasma component (XP-1's fill, re-made at
	 * every residual) and the limiter contact's argmax
	 * (LimiterConstraint::LocatedContact). Each accepted iterate records a
	 * signature of them. Where a signature recurs within @a window accepted
	 * steps, a different one between, and the merit has not fallen by
	 * @a meritFactor since its last appearance, the recurring decisions are
	 * HELD -- not re-made at the trials -- until the merit falls by
	 * @a meritFactor from where the hold began: Newton on one smooth branch.
	 * A run that meets its tolerance on a held decision re-makes it live; if
	 * the live decision differs the hold is released and the loop continues,
	 * and past @a releaseCap releases the solve throws
	 * meq::DecisionCycleError, naming the decision. It never reports a held
	 * branch the live iterate does not take.
	 */
	struct DecisionSafeguard
	{
		/// false: every decision re-made at every residual, no hold.
		bool enabled = true;
		/// rho in ( 0, 1 ): the merit's fall that clears a recurrence.
		double meritFactor = 0.5;
		/// How many accepted steps back a recurrence is looked for, >= 2.
		int window = 2;
		/// Releases at convergence before the solve stops, >= 0.
		int releaseCap = 8;
	};

	/// A bordered solve whose held decision kept differing from the live one
	/// at convergence: DecisionSafeguard::releaseCap releases.
	class DecisionCycleError : public std::runtime_error
	{
		public:
			DecisionCycleError( std::string const &decision, std::string const &what )
				: std::runtime_error( what ), decisionValue( decision )
			{
			}
			/// "the plasma component" or "the limiter contact".
			std::string const &decision() const
			{
				return decisionValue;
			}
		private:
			std::string decisionValue;
	};

	/// One stage of a current continuation, as it ran.
	struct ContinuationStage
	{
		double fraction = 0.0;
		bool converged = false;
		int steps = 0;
		int crawl = 0;
		/// The labels and the X-point where the stage ended.
		double psiAxis = 0.0;
		double psiBoundary = 0.0;
		double xPointR = 0.0;
		double xPointZ = 0.0;
		/// Why it failed, empty where it converged.
		std::string failure;
	};

	/**
	 * THE COLD SOLVE'S CONTINUATION IN THE PLASMA CURRENT
	 * (GradShafranovSolver::solveContinuingInCurrent(), EDGE-NEWTON-PLAN.md
	 * section 9). The prescribed current is reached through stages
	 * `lambda I_p`, `lambda` from @a start to one, each stage one bordered
	 * Newton warm from the last, so the branch the run reports is the one
	 * that continues from the first stage's. On a free boundary with the coil
	 * currents held, the small-current equilibrium sits at a saddle of the
	 * vacuum field, which need not be where the requested plasma is, and
	 * there is one per saddle (MEASUREMENTS.md M-706); the first stage starts
	 * from the caller's guess, which says nothing about that saddle.
	 *
	 * THE SCHEDULE IS ADAPTIVE, NOT A COUNT. `lambda` grows by @a growth after
	 * each stage that converges; a stage that fails is retried from the last
	 * admitted one with the growth's square root, and the first stage, from
	 * the cold state, with `lambda` divided by the growth; each stage that
	 * converges squares a cut growth back, up to @a growth. The solve gives up,
	 * naming the stage, after @a retries such cuts in a row: below
	 * `growth^( 2^-retries )` or a start of `start/growth^retries`. A stage
	 * that converges after crawling is admitted and counted: the caller
	 * reports it as a defect.
	 *
	 * DERIVED DEFAULTS: three doublings to the request (start 1/8, growth 2),
	 * and six cuts before giving up. `start = 1` asks for the request at once,
	 * with the same retreat on failure.
	 */
	struct CurrentContinuation
	{
		bool enabled = false;
		double start = 1.0/8.0;
		double growth = 2.0;
		int retries = 6;
		/// Called with each stage as it ends, converged or not; may be empty.
		std::function< void( ContinuationStage const & ) > report;
	};


	/**
	 * THE EXACT CUT RULE AT THE PLASMA EDGE: EDGE-NEWTON-PLAN.md CE-1, the
	 * serial route of its section 5.1.
	 *
	 * On an element the edge cuts -- the zero set of s( psi_h|_K - psi_b ), the
	 * element's own potential, certified by meq::CutRule -- the source is
	 * integrated over the plasma's part exactly, the gate not applied at the
	 * rule's points, and the Jacobian carries the edge's domain derivative,
	 *
	 *     J^Gamma_ij = - s int_{Gamma_p cap K} [F] phi_i phi_j/( R |grad psi_h| ) ds,
	 *
	 * on the same interface element's surface rule. An element certified
	 * uncut keeps today's rule and gate, which agree with the certificate.
	 *
	 * **OFF BY DEFAULT IN THE LIBRARY**; the driver sets it beside a confined
	 * normalised source ([discretisation] CutRule). A solve on it runs the bordered
	 * loop (solveWithNormalisation()) and every plasma consumer that solve
	 * reaches reads it (GradShafranovSolver::cutRuleAt(), CE-2); the
	 * borders' columns and rows carry their edge parts (CE-3,
	 * SourceIntegrator::integrateCutBorder()).
	 */
	struct CutPlasmaEdge
	{
		/// The cut rule on cut elements.
		bool enabled = false;
		/// theta_Gamma of EDGE-NEWTON-PLAN.md section 3.1, the weight on the
		/// edge term, J^Gamma and every border's edge part. 1 is the
		/// derivative; 0 is the control that leaves it out.
		double edgeWeight = 1.0;
		/// A further weight on the borders' edge parts alone -- psi_bnd's
		/// column's c^Gamma, the current row's and its psi_bnd corner's
		/// (EDGE-NEWTON-PLAN.md section 1.5) -- leaving J^Gamma in the field
		/// block as edgeWeight has it. 1 is the derivative; 0 is the control
		/// that says what the borders' edge parts buy Newton.
		double borderEdgeWeight = 1.0;
		/// THE EDGE PARTS ON THE CUT RULE'S OWN DERIVATIVE (EDGE-NEWTON-PLAN.md
		/// section 1.4): J^Gamma, the Jacobian-vector product's edge term and
		/// every border's edge part differentiate the rule's own sum through
		/// its moving points and weights (SourceIntegrator::ruleMotion()), so
		/// that the Jacobian is the residual's exact derivative. false is the
		/// control: Reynolds' transport form on the surface rule, the exactly
		/// integrated plasma's derivative, which misses the rule's own
		/// quadrature error's derivative (MEASUREMENTS.md M-572). The X-point's
		/// patch takes the transport form either way.
		bool ownDerivative = true;
		/// THE RULE BUILT, AND ITS OWN DERIVATIVE SUMMED, ONCE AN ITERATE: each
		/// cut element's rule is a function of its level set's Bernstein
		/// coefficients alone, so the residual and every column at one
		/// iterate read one construction (SourceIntegrator::builtRule()); the field
		/// block's J^Gamma, both normalisation columns' edge parts and the
		/// Jacobian-vector product's edge term read the residual's rule
		/// motion on each cut element at one iterate, and a bordered solve
		/// shares it between them (SourceIntegrator::shareResidualMotion()),
		/// the same doubles as summing it for each. false is the control that
		/// sums it for each reader (GradShafranovSolver::ruleMotionReuses()
		/// reads zero).
		bool shareRuleMotion = true;
		/// A weight on XP-3's two columns, the residual's and the current
		/// row's dependence on x_X through the X-point element's dividing
		/// line (SourceIntegrator::xPointColumns()); 1 assembles them,
		/// exactly, at two backsolves a step. 0, the default, leaves them
		/// out: at j >= 1 they are 1e-16 of psi_bnd's column, and at j = 0
		/// 3e-4 of it, with the Newton order the same either way and the
		/// cold diverted machine's first step thrown past the X-point's
		/// relocation cap with them in (M-443).
		double xPointColumnWeight = 0.0;
		/// A weight on the located Hessian's coupling (xPointLocatedHessian):
		/// the patch's residual and the current row against H's three border
		/// unknowns, d r/d H and d I/d H. 1, the default, is the residual's
		/// derivative; 0 is the control that leaves the coupling out, which a
		/// check of the bordered residual's derivative must fail.
		double xPointHessianColumnWeight = 1.0;

		/*
		 * A BOX SUPPORT'S TWO LABELS (EDGE-NEWTON-PLAN.md section 1.9): the
		 * plasma lies between psi_bnd, the outer label, and psi_inner, the
		 * inner, and each is an edge with its own jump, its own J^Gamma and
		 * its own border's edge part. A one-sided support has the outer
		 * label alone.
		 */
		/// A weight on the outer label's edge term and its borders' edge
		/// parts, beside edgeWeight's: 1 is the derivative, 0 the control
		/// that leaves that label's edge out and keeps the other's.
		double outerLabelEdgeWeight = 1.0;
		/// The same on a box's inner label, psi_inner.
		double innerLabelEdgeWeight = 1.0;
		/// AN ELEMENT BOTH LABELS CUT is not integrated (the user's first
		/// assumption): true, the default, stops the solve at the first
		/// residual that meets one, naming the elements
		/// (meq::DoublyCutElementsError), for the adaptive loop to refine.
		/// false is the DIAGNOSTIC that measures a transient one: a trial
		/// state that meets one is rejected by the line search like any
		/// other step that broke the topology, and the solve is damped
		/// through it; a state the loop starts from still stops it.
		bool doublyCutStops = true;
		/// AN ELEMENT ONE LABEL CUTS INTO MORE THAN ONE ARC (its label crossing
		/// its boundary four times or more,
		/// GradShafranovSolver::multiArcElements()) at the iterate a solve
		/// stopped at without converging is refused: true, the default,
		/// throws meq::MultiArcElementsError naming the elements, for the
		/// adaptive loop to refine. One met on the way is counted
		/// (multiArcEvaluations(), multiArcSeen()) and damped through: a cold
		/// start's first iterate can carry them at every refinement, so
		/// stopping there never ends; one at a root the solve converged to is
		/// accepted (MEASUREMENTS.md M-550). false is the diagnostic that only
		/// counts.
		bool multiArcStops = true;
		/// THE THROAT'S ALIGNMENT (the user's second assumption): an element
		/// with points on both sides of |z| = z_edge farther than this from
		/// the plane, in units of the element's diameter, straddles it and
		/// the mesh is refused. Derived: max( 1e-12, 64 epsilon ), R5's
		/// floor, the precision a mesh's own vertices are written to.
		std::optional< double > throatAlignmentTolerance;

		/*
		 * THE RULE'S ORDERS, DEPTH AND TOLERANCE (EDGE-NEWTON-PLAN.md section
		 * 4.5): every one a parameter, and unset means derived, each from the
		 * source named. meq::cutRuleOptions() resolves them per element degree;
		 * the derivation from the accuracy target is CutRule.hpp's
		 * (MEASUREMENTS.md M-599).
		 */

		/// The accuracy target the rule's quadrature answers to, [accuracy]
		/// Target: R5's tolerance follows it (meq::cutInterfaceToleranceFor())
		/// and the interface order the tolerance. Unset is
		/// meq::defaultAccuracyTarget. A test that checks the rule or the
		/// element Jacobian at round-off sets it tight: at about 3e-11 and
		/// below the construction is M-429's, m = 2k + extraOrder and R5 at
		/// its floor.
		std::optional< double > accuracyTarget;
		/// m, the interface element's order. Derived from R5's tolerance and
		/// k (meq::cutInterfaceOrderFor()): 1 at k = 1, where the level set is
		/// linear and the interface exact, and above it the order that reaches
		/// the tolerance, between k and the uncut source rule's 2k +
		/// extraOrder -- which it is wherever the tolerance is the precision's
		/// floor, in single at every target (M-429, M-600). An order too low for
		/// its tolerance refines every cut element (M-428's m = k at 1e-12:
		/// 100 to 300 times the points), so a given order with no given
		/// tolerance loosens R5 to what that order reaches
		/// (meq::cutInterfaceToleranceReached()).
		std::optional< int > interfaceOrder;
		/**
		 * THE ORDER LADDER, ELEMENT BY ELEMENT: each cut element's rule is built
		 * at the lowest order from k up (1 at k = 1) whose interface element
		 * meets R5's tolerance on that element without refining, and at the
		 * derived order -- the guaranteed construction, refining where it must
		 * -- where none below does. The tolerance is the derived one on every
		 * rung, so each element's guarantee is unchanged; a gently curved edge
		 * takes a low order and few points, a strongly curved one climbs. The
		 * choice is a function of the element's Bernstein coefficients alone,
		 * so it is deterministic, threads with the element loops and is cached
		 * with the rule (SourceIntegrator::builtRule()). false is the fixed
		 * derived order on every element; a given InterfaceOrder fixes it too,
		 * and so does a derived tolerance at the precision's floor -- single
		 * precision, or a target below about 2.8e-11 in double -- where a rung
		 * would be certified to less than the target's share
		 * (cutLadderOptions()).
		 *
		 * UNSET IS OFF, ON THE HOST AND UNDER A DEVICE (cutLadderOrDefault()):
		 * the rung is chosen from the iterate, so the residual jumps where an
		 * element's choice changes, with its classification unchanged, and a
		 * Newton whose step crosses such a boundary has no root to converge to
		 * (TODO, "The order ladder makes the residual discontinuous"). An
		 * explicit true is honoured on either; the device route builds the
		 * ladder's first rung and hands every climb to the host (TODO, "The
		 * device order ladder").
		 */
		std::optional< bool > orderLadder;
		/// q, the degree the volume rules integrate. Derived: the uncut source
		/// rule's 2k + extraOrder (SourceIntegrator), so a cut element is
		/// integrated to the degree its neighbours are, and two more degrees
		/// a decade below meq::defaultAccuracyTarget
		/// (meq::cutVolumeDegreeFor()), to R5's tolerance through the order-m
		/// maps (meq::cutGaussPointsWithin()). Given, it is the degree
		/// integrated exactly through the maps (meq::cutGaussPoints()).
		std::optional< int > volumeDegree;
		/// R3's subdivision depth. Derived from the working precision: the
		/// deepest child whose area is still 16 epsilon of the element's, 24
		/// in double and 9 in single (M-424, the depth cap at a tangency).
		std::optional< int > maximumDepth;
		/// R5's tolerance on |psi_h - psi_b|/|grad psi_h| at the surface
		/// rule's points, in the element's reference length; infinity
		/// switches R5 off. Derived from the accuracy target,
		/// cutQuadratureShare Target/( 2 sqrt( 2 ) ), so that a cut element's
		/// integral is within the target's share of itself
		/// (meq::cutInterfaceToleranceFor()), and no lower than the working
		/// precision's floor, max( 1e-12, 64 epsilon ), the floor M-424
		/// reaches on every configuration and M-425 reads as d eps/du on one
		/// element.
		std::optional< double > interfaceTolerance;
		/// The X-point element's graded rule: how many times the
		/// sub-triangles holding x_X are split four ways before the rule is
		/// built on each (EDGE-NEWTON-PLAN.md section 1.6). Derived:
		/// k log2( 1/h ), h the X-point element's diameter over the mesh's,
		/// rounded up -- the levels at which a child's size reaches h^( k+1 ),
		/// the scale of the discrete saddle's offset |grad psi_h( x_X )|/|H|.
		/// Under R5's check on every child, as any cut element is.
		std::optional< int > xPointLevels;
		/// r, the degree of I_r psi_c, the conductor flux's interpolant on
		/// each element under the conductor split, whose sum with psi_p,h is
		/// the level set (EDGE-NEWTON-PLAN.md section 1.2). Derived: the
		/// element's own degree k, so the level set stays one degree-k
		/// polynomial. 1 <= r <= k: above k the level set is a second
		/// polynomial beside the degree-k test space, and the rule's tables
		/// and every cut consumer's point values and gradients would read it;
		/// refused until a measurement needs it.
		std::optional< int > conductorInterpolantDegree;

		/*
		 * SECTION 1.6's TREATMENT ON THE X-POINT ELEMENT'S VERTEX PATCH (M-452,
		 * M-453). Near the located X-point an
		 * element's own polynomial puts its own near-saddle somewhere within
		 * O( h ) of x_X, and its cut there is a corner sliver whose area goes as
		 * v^2/|grad psi_h|^2 in a vertex value, or crosses the dividing line and
		 * counts the private flux region as plasma. On the patch the cut and
		 * the private side's split are taken from the located X-point, the
		 * bordered unknown, instead.
		 */
		/// How many rings of elements about the X-point element take its
		/// treatment: 1, the decision, is every element sharing a vertex with
		/// it; 0 is the X-point element alone; each further ring is every
		/// element sharing a vertex with the ring inside it.
		int xPointPatchRings = 1;
		/// The cut on the patch from the located X-point: on each element of
		/// it, the X-point element included, the level set is the element's
		/// own polynomial less its first-order Taylor part at x_X, plus
		/// psi_bnd -- a polynomial of the element's own degree whose critical
		/// point is x_X and whose value there is psi_bnd, the X-point's two
		/// defining properties -- integrated in polar coordinates about x_X,
		/// where it crosses itself (SourceIntegrator::certifyPolar()). It
		/// moves with x_X and with the element's own dofs, not with psi_bnd;
		/// its columns against x_X are assembled with the borders' edge
		/// parts. Needs k >= 2. false is the control: each element of the
		/// patch cut on its own psi_h, graded on the X-point element, with
		/// the dividing line's split.
		bool xPointAnchor = true;
		/// The quadratic part of the patch's level set from the located
		/// X-point's Hessian (EDGE-NEWTON-PLAN.md section 1.6): with
		/// xPointAnchor, every element of the patch is cut on
		///
		///     Lambda = psi_bnd + 1/2 ( x - x_X )^T H ( x - x_X ) + ( psi_h less its
		///              Taylor part to second order at x_X ),
		///
		/// H = R_X sym( grad q_h( x_X ) ), q_h's Hessian of the flux at its zero,
		/// so that every element of the patch cuts on one saddle and no
		/// element's own Hessian, which near x_X may sit within a step of
		/// losing the saddle (M-458), decides its plasma. H's three
		/// components are border unknowns of the one bordered Newton, their
		/// rows H - R_X sym( grad q_h( x_X ) ) = 0 on the X-point element's
		/// flux dofs. false is the control: each element's own Hessian, the
		/// level set less its first-order Taylor part alone. Needs k >= 2,
		/// affine elements on the patch, no conductor split (grad grad q_c
		/// has no closed form) and no Device (its rows and columns are host
		/// loops), each refused by name.
		bool xPointLocatedHessian = true;
		/// The device's bound on one cut element's volume points
		/// (EDGE-NEWTON-PLAN.md section 5.3's K3): an element whose rule
		/// needs more is built on the host, counted and printed. Unset is
		/// derived, 36 d p^2 for the rule's depth cap d and p: a tangency
		/// followed to the cap (meq::cutDevicePointBound()).
		std::optional< int > devicePointBound;
	};

	/**
	 * WHAT A CUT ELEMENT'S EDGE PART DIFFERENTIATES ON THE CUT RULE'S OWN
	 * POINTS (EDGE-NEWTON-PLAN.md section 1.4): the integrand of
	 *
	 *     sum_inside w a( R, z, psi_h ) [ phi_i ]/R + sum_outside w b( R, z ) [ phi_i ]/R,
	 *
	 * whose points and weights move with the element's level set
	 * (SourceIntegrator::ruleMotion()). The residual's is a = -F inside and
	 * b = -F_out; a plasma integral's a = F_p and no b.
	 */
	struct CutIntegrand
	{
		/// a at an inside point ( R, z ), psi the level set's total there,
		/// and its exact derivatives into the last argument: in R and in z at
		/// fixed psi, and in psi.
		std::function< double( double, double, double, double * ) > inside;
		/// b at an outside point, and its derivatives in R and z into the
		/// last argument; empty is zero.
		std::function< double( double, double, double * ) > outside;
		/// Whether a and b are the residual's integrand, -F and -F_out, whose
		/// rule motion SourceIntegrator::shareResidualMotion() shares between
		/// its readers at one iterate.
		bool residual = false;
	};

	/**
	 * ELEMENTS THE CUT RULE REFUSES, named for refinement: the base of
	 * DoublyCutElementsError and MultiArcElementsError, so that the driver's
	 * adaptive loop refines either and solves the cycle again
	 * (EDGE-NEWTON-PLAN.md section 1.9).
	 */
	class RefusedCutElementsError : public std::runtime_error
	{
		public:
			RefusedCutElementsError( std::string const &message, std::vector< int > elementsIn )
				: std::runtime_error( message ), elementList( std::move( elementsIn ) )
			{
			}

			/// The mesh elements refused, ascending.
			std::vector< int > const &elements() const
			{
				return elementList;
			}

		private:
			std::vector< int > elementList;
	};

	/**
	 * ELEMENTS ONE LABEL CUTS INTO MORE THAN ONE ARC AT THE ITERATE A SOLVE
	 * STOPPED AT WITHOUT CONVERGING (EDGE-NEWTON-PLAN.md section 1.9,
	 * CutPlasmaEdge::multiArcStops). Such an element's own equations nearly
	 * fold, and the damped Newton crawls there; refined, the solve converges
	 * quadratically (MEASUREMENTS.md M-550). Named for the adaptive loop to
	 * refine.
	 */
	class MultiArcElementsError : public RefusedCutElementsError
	{
		public:
			using RefusedCutElementsError::RefusedCutElementsError;
	};

	/**
	 * ELEMENTS BOTH OF A BOX'S LABELS CUT, refused rather than integrated
	 * (EDGE-NEWTON-PLAN.md section 1.9, the user's first assumption): two
	 * level sets in one element are a multi-component domain Fries &
	 * Omerovic do not publish on triangles. Thrown by the bordered solve at
	 * the first residual that meets one (CutPlasmaEdge::doublyCutStops), with
	 * the mesh elements named, so that an adaptive loop refines them.
	 */
	class DoublyCutElementsError : public RefusedCutElementsError
	{
		public:
			using RefusedCutElementsError::RefusedCutElementsError;
	};

	/**
	 * EDGE-NEWTON-PLAN.md SECTION 1.6's SPLIT OF THE X-POINT ELEMENT. Near a
	 * tracked saddle { Psi > 0 } is two opposite sectors, the core and the
	 * private flux region, and the element holding x_X holds both; the plasma
	 * there is { Psi > 0 } on the core's side of the line through x_X along
	 * the Hessian's negative-curvature eigenvector. Set by the bordered loop
	 * at every evaluation it locates the X-point at, and read by the cut rule
	 * on that one element.
	 */
	struct XPointSplit
	{
		/// The element holding x_X; negative is no split.
		int element = -1;
		/// x_X in that element's reference coordinates.
		double x = 0.0;
		double y = 0.0;
		/// The dividing line's normal in the reference coordinates, towards the
		/// core: the plasma is where normal . ( xi - x_X ) > 0.
		double normalX = 0.0;
		double normalY = 0.0;
		/// The graded rule's levels towards x_X (CutPlasmaEdge::xPointLevels).
		int levels = 0;

		/// One element of the X-point element's patch: x_X and the dividing
		/// line's normal in ITS reference coordinates, the same physical
		/// point and line as the X-point element's, x_X outside the reference
		/// triangle but for the X-point element itself.
		struct PatchElement
		{
			int element = -1;
			double x = 0.0;
			double y = 0.0;
			double normalX = 0.0;
			double normalY = 0.0;
			/// The element map's Jacobian dx/dxi at x_X's reference point,
			/// row-major ( dR/dxi, dR/deta; dz/dxi, dz/deta ), and whether the
			/// map is affine, so that it is the Jacobian everywhere.
			double jacobian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
			bool affine = false;
		};
		/// The patch (CutPlasmaEdge::xPointPatchRings), the X-point element
		/// first. Empty is the X-point element alone, from the fields above.
		std::vector< PatchElement > patch;
		/// CutPlasmaEdge::xPointAnchor: the patch cut from the located
		/// X-point, not on each element's own psi_h.
		bool anchored = false;
		/// CutPlasmaEdge::xPointLocatedHessian: on an anchored patch the
		/// level set's quadratic part is @a hessian's, not each element's.
		bool locatedHessian = false;
		/// x_X, physical.
		double xR = 0.0;
		double xZ = 0.0;
		/// The located X-point's Hessian of the flux, physical
		/// ( H_RR, H_Rz, H_zz ): R_X sym( grad q_h( x_X ) ), psi's sign.
		double hessian[ 3 ] = { 0.0, 0.0, 0.0 };
	};

	/**
	 * THE X-POINT ELEMENT'S PATCH (CutPlasmaEdge::xPointPatchRings): the
	 * X-point element @a xElement, holding x_X = ( @a xR, @a xZ ) at
	 * ( @a xi, @a eta ) of its reference, first, then @a rings rings of
	 * elements through shared vertices (@a vertexElements, the mesh's
	 * vertex-to-element table; null only at zero rings), each with x_X and the
	 * dividing line's normal, the physical ( @a normalR, @a normalZ ) towards
	 * the core, in its own reference coordinates.
	 */
	std::vector< XPointSplit::PatchElement > xPointPatchOf( mfem::Mesh &mesh, mfem::Table const *vertexElements,
	                                                        int xElement, double xi, double eta, double xR, double xZ,
	                                                        double normalR, double normalZ, int rings );

	/**
	 * meq::CutRule's construction for an element of degree @a degree under
	 * @a settings, with @a extraOrder the uncut source rule's (the derived
	 * volume degree is 2 degree + extraOrder). Every unset parameter of
	 * @a settings derived as CutPlasmaEdge says, and the guards' R1
	 * tolerances from CutRuleOptions::defaults().
	 */
	CutRuleOptions< mfem::real_t > cutRuleOptions( CutPlasmaEdge const &settings, int degree, int extraOrder );

	/**
	 * THE ORDER LADDER'S RUNGS (CutPlasmaEdge::orderLadder): cutRuleOptions()
	 * at each interface order from k up to, not including, the derived one,
	 * each at the derived R5 tolerance and depth and with the Gauss points
	 * that integrate the same volume degree through its own order-m maps.
	 * Empty where the ladder is off, where InterfaceOrder is given, at
	 * k = 1, whose derived order is the first rung, and where the derived
	 * tolerance is the precision's floor and not the target's share
	 * (single precision; below a target of about 2.8e-11 in double).
	 */
	std::vector< CutRuleOptions< mfem::real_t > > cutLadderOptions( CutPlasmaEdge const &settings, int degree,
	                                                                 int extraOrder );

	/// CutPlasmaEdge::orderLadder, or its default where unset: off, on the
	/// host and under an mfem::Device alike.
	bool cutLadderOrDefault( CutPlasmaEdge const &settings );

	/**
	 * The polar rule's construction for an element of degree @a degree
	 * (SourceIntegrator::certifyPolar()): its level set P = Lambda/u^2 in
	 * Duffy's coordinates is degree 2 degree - 2, and the volume rules
	 * integrate 2 q + 1, q cutRuleOptions()'s volume degree, the Duffy map
	 * being bilinear and its Jacobian u, so that whatever the element's rule
	 * integrates exactly this one does on each piece. The interface order and
	 * every guard as cutRuleOptions() derives them.
	 */
	CutRuleOptions< mfem::real_t > polarCutRuleOptions( CutPlasmaEdge const &settings, int degree, int extraOrder );

	/// CutPlasmaEdge::throatAlignmentTolerance, or its derived default.
	double throatAlignmentTolerance( CutPlasmaEdge const &settings );

	/// The elements of @a mesh with points on both sides of |z| = @a axialEdge
	/// farther than @a tolerance times their diameter from it: what a box's
	/// mesh-aligned throat refuses (EDGE-NEWTON-PLAN.md section 1.9).
	std::vector< int > throatStraddlers( mfem::Mesh &mesh, double axialEdge, double tolerance );

	class SourceIntegrator : public mfem::NonlinearFormIntegrator
	{
		public:
			/// @param sourceIn  F and dF/dpsi. Borrowed; it must outlive the
			///                  integrator, which means outliving the solver.
			/// @param extraOrderIn  quadrature order added to 2k, to keep the
			///                  integration of an exponential in psi from being
			///                  what limits a measured rate.
			explicit SourceIntegrator( Source const &sourceIn, int extraOrderIn = 4 );

			/**
			 * THE PLASMA'S CONNECTED COMPONENT, as a per-element test.
			 *
			 * XP-1. meq::NormalisedSource::insidePlasma() is pointwise on the
			 * value and has no connectivity, so `{ Psi > 0 }` is a level set
			 * rather than a plasma. The fill that fixes it needs element
			 * adjacency, which is the mesh's, so it is computed by the solver
			 * and handed here: on an element the fill did not reach, the plasma
			 * term is off and NormalisedSource::fOutsidePlasma() is what
			 * remains -- the coil term, or zero.
			 *
			 * @param component borrowed and may be null. Null, or a component
			 *        that has not been filled, means no connectivity test and
			 *        this class is bit-unchanged.
			 *
			 * The element number comes from ElementTransformation::ElementNo,
			 * which mfem::Mesh::GetElementTransformation sets and
			 * MixedSystemHybridization's own element workspaces carry through
			 * unchanged -- checked rather than assumed, in
			 * tests/convergence/PlasmaConnectivity.cpp.
			 */
			void setPlasmaComponent( PlasmaComponent const *component );

			/// The source this integrator evaluates, replaced: what
			/// GradShafranovSolver::replaceSource() rebinds. Borrowed, as at
			/// construction.
			void rebind( Source const &sourceIn );

			/**
			 * `psi_c` for the conductor split, or null.
			 *
			 * **THE SOURCE MUST SEE THE TOTAL AND THE SOLVER ONLY HAS THE
			 * REMAINDER.** Under the split the solved field is `psi_p`, so the
			 * `psi` this integrator is handed at a quadrature point is the
			 * remainder — while `J_plasma` is a function of the **physical**
			 * flux. Without this, `f( R, z, psi_p )` is evaluated where
			 * `f( R, z, psi_p + psi_c )` is meant, which for any source with a
			 * `psi` dependence is a silent wrong answer: it converges, at the
			 * full rate, to a different equilibrium.
			 *
			 * **`dFdPsi` NEEDS THE SAME SHIFT, AND FOR A REASON THAT IS EASY
			 * TO TALK YOURSELF OUT OF.** No chain-rule FACTOR is owed —
			 * `d( psi_c + psi_p )/d( psi_p )` is exactly 1 — but `dFdPsi` is
			 * *evaluated at* a flux, and `dF/d(psi_p)` at `psi_p` is
			 * `dF/dpsi` at `psi_c + psi_p`. A Jacobian taken at the wrong point
			 * is what *A wrong Jacobian is invisible to a convergence table*
			 * describes: Newton still converges, to a solution of a different
			 * problem or merely more slowly.
			 *
			 * Null — the default — makes the shift exactly zero, so nothing
			 * that does not use the split changes by a bit.
			 *
			 * @param conductors borrowed, and must outlive the assembly.
			 */
			void setConductorField( ConductorField const *conductors );

			/// Build `psi_c` at every quadrature point this integrator will
			/// use, once per mesh. **Without this the split is not worth
			/// having**: the alternative is one `psi_c` evaluation per point
			/// per residual, which for a machine of rectangles is of order
			/// `1e4` Carlson evaluations each and buys back the element-count
			/// saving the whole plan exists for. Threaded; each element writes
			/// its own disjoint slice.
			void buildConductorCache( mfem::FiniteElementSpace const &space );

			/// `psi_c` at one quadrature point, from that cache. Exactly zero
			/// when the cache is empty.
			double conductorShiftAt( int element, int quadraturePoint ) const;

			/// Tabulate rule()'s points on every element of @a space, once per
			/// mesh: meq::QuadratureTable, which AssembleElementVector(),
			/// AssembleElementGrad() and GradShafranovSolver's normalisation
			/// column read in place of per-point Weight(), Transform() and
			/// CalcShape() calls, the same doubles. Threaded per element.
			void buildQuadratureTable( mfem::FiniteElementSpace const &space );

			/// buildQuadratureTable()'s table; empty, and never served from,
			/// until it is called.
			QuadratureTable const &quadratureTable() const;

			/// buildConductorCache()'s two arrays, so that
			/// meq::GradShafranovSolver can write them to a file and read them
			/// back. Empty when the split is not in use.
			std::vector< double > const &conductorCacheValues() const;
			std::vector< int > const &conductorCacheOffsets() const;

			/// Install a cache built elsewhere -- by a previous run, through
			/// `src/meq/ConductorStore.hpp` -- in place of building one.
			///
			/// **THE OFFSETS ARE CHECKED AGAINST THE RULE THIS SPACE WOULD
			/// USE**, element by element, and nothing is installed if any of
			/// them differs. That check is not redundant with the cache's
			/// signature: the quadrature order can be raised by
			/// setExtensionQuadratureOrder() or by a source's own extra order
			/// without the mesh, the degree or the conductors moving at all,
			/// and the result would be `psi_c` read at the wrong points of the
			/// right elements -- values that are individually plausible.
			///
			/// @return whether it was adopted.
			bool adoptConductorCache( mfem::FiniteElementSpace const &space,
			                          std::vector< double > const &values,
			                          std::vector< int > const &offsets );

			/**
			 * NEWTON OR PICARD IN THE FIELD BLOCK -- see meq::FieldLinearisation
			 * for what the choice means and for why the residual is not part of
			 * it.
			 *
			 * @param choice borrowed and may be null, which is
			 *        FieldLinearisation::Newton and leaves this class
			 *        bit-unchanged. A POINTER rather than a value so the solver
			 *        can flip it between iterations of one solve without
			 *        rebuilding a form -- exactly as setPlasmaComponent()'s mask
			 *        is flipped by a support refresh. Rebuilding is not an
			 *        option here: buildForms() replaces the MixedSystemForm outright,
			 *        and the bordered solve holds a MixedSystemNPCOperator onto its
			 *        hybridization.
			 *
			 * Only AssembleElementGrad reads it. AssembleElementVector is the
			 * residual and is the same function under both.
			 */
			void setFieldLinearisation( FieldLinearisation const *choice );

			/**
			 * A meq::LinearisationPolicy's weights, borrowed like the field
			 * linearisation and read by AssembleElementGrad alone: theta on the
			 * reaction and theta_Gamma on the cut rule's edge term. Null, or
			 * both one, is the exact derivative, bit for bit;
			 * FieldLinearisation::Picard still returns before either is read.
			 */
			void setLinearisationChoice( LinearisationChoice const *choice );

			/**
			 * THE CUT RULE AT THE PLASMA EDGE, borrowed like the linearisation
			 * so the solver can switch it between evaluations. Null, or
			 * `enabled` false, leaves this class bit-unchanged. It acts only
			 * where the source is a NormalisedSource with a one-sided support
			 * switched on; the solver refuses every other case before an
			 * element is assembled. @see meq::CutPlasmaEdge
			 */
			void setCutPlasmaEdge( CutPlasmaEdge const *settings );

			/// The lattice shapes and the cut rule for each element type of
			/// @a space, once per space, so that assembly reads them without
			/// building anything. An element type not built here is built
			/// per call, slowly and correctly. The rule is the one
			/// setCutPlasmaEdge()'s parameters give (meq::cutRuleOptions()),
			/// read here: rebuild after changing them.
			void buildCutTables( mfem::FiniteElementSpace const &space );

			/**
			 * THE CONDUCTOR FLUX's INTERPOLANT I_r psi_c (EDGE-NEWTON-PLAN.md
			 * section 1.2), built by buildCutTables() under the conductor
			 * split: on each element of @a space, the degree-r nodal
			 * interpolant of setConductorField()'s exact psi_c at r's
			 * Gauss-Lobatto nodes, r CutPlasmaEdge::conductorInterpolantDegree
			 * (derived k), written in the element's own degree-k basis. Once
			 * per mesh, since the conductor currents do not move in a forward
			 * solve; host setup, threaded per element.
			 *
			 * On a cut element the level set is psi_p,h + I_r psi_c, and every
			 * cut consumer reads the source at that sum: the cut rule's points
			 * move every iterate, and psi_c there would cost a cross-section
			 * quadrature per conductor per point. An uncut element keeps the
			 * per-point cache of the exact psi_c (buildConductorCache()).
			 * Empty, and the shift exactly zero, without the split.
			 *
			 * @throws std::invalid_argument for r outside [ 1, k ].
			 */
			void buildConductorInterpolant( mfem::FiniteElementSpace const &space );

			/// The element's level-set field: @a elfun, the remainder psi_p,h's
			/// coefficients on @a element, plus I_r psi_c's there under the
			/// split, written into @a scratch; @a elfun itself without it, or
			/// for a negative @a element. What every cut consumer evaluates
			/// point values and gradients of.
			mfem::Vector const &levelSetField( int element, mfem::Vector const &elfun,
			                                   mfem::Vector &scratch ) const;

			/// I_r psi_c's coefficients on @a element in its degree-k basis;
			/// empty without the split.
			std::vector< double > conductorInterpolant( int element ) const;

			/// What one element's certificate and rule are, at @a elfun: the
			/// rule in the element's reference coordinates. For the tests and
			/// the cost table.
			/// @a element, where given, is the mesh element: the X-point
			/// element is split (setXPointSplit()).
			/// With @a motion, the rule carries its own derivative
			/// (CutQuadrature::motionCount) wherever it is built by
			/// meq::CutRule on the element's own level set; not on the
			/// X-point's patch.
			CutClass cutElement( mfem::FiniteElement const &el,
			                     mfem::Vector const &elfun,
			                     CutQuadrature< mfem::real_t > &rule, int element = -1,
			                     bool motion = false ) const;

			/// cutElement()'s certificate alone, with no rule built: inside,
			/// outside or cut, from the same Bernstein form. Outside the cut
			/// rule's reach (cutRuleApplies() false) every element is Inside.
			/// @a doublyCut, where given, is set when both of a box's labels
			/// cut the element (EDGE-NEWTON-PLAN.md section 1.9): that element
			/// is not integrated on the cut rule, and both this and
			/// cutElement() call it Inside, the fixed rule's pointwise gate.
			CutClass classifyElement( mfem::FiniteElement const &el,
			                          mfem::Vector const &elfun, int element = -1,
			                          bool *doublyCut = nullptr ) const;

			/**
			 * HOW MANY TIMES THE LABEL THAT CUTS THE ELEMENT CROSSES ITS
			 * BOUNDARY, from the certificate's own Bernstein form
			 * (CutRule::boundaryCrossings(), exact): 2 for one arc, 4 or more
			 * for an element one label cuts into several arcs
			 * (EDGE-NEWTON-PLAN.md section 1.9). Beside a box, the larger of
			 * the two labels' counts, each read only where that label cuts the
			 * element and the other does not put it wholly outside. 0 off the
			 * cut rule, on an uncut element, and on the X-point's patch, whose
			 * dividing line's split is the saddle's own four crossings.
			 */
			int labelCrossings( mfem::FiniteElement const &el, mfem::Vector const &elfun, int element ) const;

			/// The X-point element's split, borrowed like the cut rule's
			/// settings; null, or a negative element, is none.
			void setXPointSplit( XPointSplit const *split );

			/**
			 * THE CUT ELEMENTS ANOTHER ROUTE INTEGRATES (EDGE-NEWTON-PLAN.md
			 * section 5.2): per element, non-zero where upstream's additive
			 * element-local term carries the element's source, so that this
			 * integrator leaves it out -- AssembleElementVector() and
			 * AssembleElementGrad() return zero there -- as the device
			 * integrand does. Borrowed, read through HostRead(); null, the
			 * default, is none and leaves this class bit-unchanged. Set only
			 * for the duration of one NPC residual or gradient, by
			 * meq::DeviceSourceHooks.
			 */
			void setExternalCutFlags( mfem::Array< int > const *flags );

			/**
			 * THE SOURCE HELD OUT OF THE RESIDUAL, while @a on:
			 * AssembleElementVector() returns zero on every element, cut or
			 * not, and the device integrand and the cut route's hooks read
			 * isHeldOut() and do the same (SolverSourceHooks::sourceHeld()).
			 * What GradShafranovSolver::applyRetainedJacobian() evaluates the
			 * residual's affine part with; the gradient is untouched.
			 */
			void holdOut( bool on );

			/// holdOut()'s state.
			bool isHeldOut() const;

			/**
			 * THE SOURCE CARRIED BY meq::PressureIntegrator, for good: this
			 * integrator then adds nothing to the residual or to the gradient,
			 * and is what the points, psi_c, the plasma's component and the
			 * linearisation are read from.
			 */
			void carryElsewhere();

			/// The rule this integrator reads @a el on.
			mfem::IntegrationRule const &pointRule( mfem::FiniteElement const &el, mfem::ElementTransformation &tr ) const;

			/// Whether the fill reached @a element; true when no fill is live.
			bool carriesPlasma( int element ) const;

			/// The patch's entry for mesh element @a element, or null: whether
			/// it takes the X-point's split rather than its own certificate.
			bool onXPointPatch( int element ) const;

			/// theta and theta_Gamma in force on the Jacobian: both zero under
			/// FieldLinearisation::Picard, where AssembleElementGrad() adds
			/// nothing; LinearisationChoice::reaction and edgeWeight() otherwise.
			void jacobianWeights( double &reaction, double &edge ) const;

			/// The cut rule buildCutTables() built at degree @a degree, or null.
			std::shared_ptr< CutRule< mfem::real_t > const > cutRuleOf( int degree ) const;
			/// The order ladder's first rung at degree @a degree
			/// (CutPlasmaEdge::orderLadder), or cutRuleOf() where it has none.
			std::shared_ptr< CutRule< mfem::real_t > const > firstRungOf( int degree ) const;

			/// buildConductorInterpolant()'s coefficients, element-contiguous
			/// in each element's dof order; empty without the split.
			std::vector< double > const &conductorInterpolantCoefficients() const;

			/// Whether the cut rule is in force for this integrator's source:
			/// switched on, a confined normalised source, a one-sided support.
			bool cutRuleApplies() const;

			/**
			 * THE CUT RULE'S EDGE CONTRIBUTION TO A JACOBIAN-VECTOR PRODUCT on
			 * one cut element: J^Gamma applied to @a direction, added into
			 * @a out (element dofs), weighted by @a weight. What
			 * GradShafranovSolver::sourceTerm()'s slope carries beside the
			 * interior term, so that the retained linearisation applies the
			 * Jacobian Newton factorises. @a rule is cutElement()'s.
			 */
			void addEdgeProduct( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                     mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                     mfem::Vector const &direction, double weight, mfem::Vector &out ) const;

			/**
			 * THE CUT RULE'S OWN MOTION ON ONE CUT ELEMENT (EDGE-NEWTON-PLAN.md
			 * section 1.4), where @a rule carries it (CutQuadrature::
			 * motionCount): into @a perCoefficient, ( dof + 1 ) x count, the
			 * derivative of
			 *
			 *     sum_inside w a phi_i/R + sum_outside w b phi_i/R
			 *
			 * through the rule's points and weights alone against each
			 * Bernstein coefficient c_k of the level set the rule was built on,
			 * row dof the same without phi_i: sum_q [ d w_q G( x_q ) + w_q
			 * grad G( x_q ) . d x_q ], G = |det J| a phi_i/R in the reference
			 * coordinates. The state's own motion at fixed points is the
			 * caller's interior term. a's derivatives, in R and z at fixed psi
			 * and in psi, are @a integrand's, exact
			 * (NormalisedSource::fInsidePlasmaSlopes()): the sum cancels down
			 * to an interface flux, so an error in them returns amplified. A
			 * curved element's |det J| is
			 * differentiated through the map's Hessian. BELOW DOUBLE the sum
			 * is taken on the same construction rebuilt in double, wherever
			 * it places the same points (CutTable::exact): the sum cancels
			 * down to an interface flux, and each point's rounding in the
			 * working precision returns amplified by the ratio.
			 */
			void ruleMotion( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                 mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                 CutIntegrand const &integrand, mfem::DenseMatrix &perCoefficient ) const;

			/**
			 * ruleMotion()'s ROW WITHOUT phi_i FOR @a width INTEGRANDS AT ONCE,
			 * inside points only: into @a totals, width x count, the
			 * derivative of sum_inside w a_j/R against each Bernstein
			 * coefficient, the map's geometry at each point taken once for
			 * all of them. @a inside( R, z, psi, a, gradients ) writes a_j and
			 * its exact partials in R and z at fixed psi and in psi at
			 * gradients[ 3 j .. 3 j + 2 ]. Summed in double, compensated, and
			 * below double on the construction in double, as ruleMotion().
			 * What a content source's moments read: forty-odd integrands at
			 * one reading a point.
			 */
			void ruleMotionTotals( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                       mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule, int width,
			                       std::function< void( double, double, double, double *, double * ) > const &inside,
			                       mfem::DenseMatrix &totals ) const;

			/**
			 * THE RESIDUAL'S RULE MOTION, SHARED BETWEEN ITS READERS AT ONE
			 * ITERATE. ruleMotion() of the residual's integrand
			 * (CutIntegrand::residual) on a cut element is a function of the
			 * level set's field there, the rule built on it and the source as
			 * it stands -- and the gradient's J^Gamma, both normalisation
			 * columns' edge parts and the Jacobian-vector product's edge term
			 * all read it at one iterate, so a bordered Newton step summed it
			 * three times over every cut element. While sharing, each element
			 * keeps the last one it summed and hands it back to a caller with
			 * the same field, to the bit, the same label that cuts it, and the
			 * source at the same normalisation(), boundaryNormalisation(),
			 * normalisation(), boundaryNormalisation() and currentScale();
			 * what else the source reads -- a bordered gauge's crossing table
			 * -- forgetResidualMotion() answers for, its installer calling it.
			 * The same doubles either way: a shared sum is the sum.
			 *
			 * @a elements is the mesh's count, so that each element's slot is
			 * its own and a threaded loop writes no other's.
			 *
			 * SO ARE THE SOURCE'S VALUES AT THE RULE'S INSIDE POINTS, on the
			 * same keys and the points themselves (insidePoints()): the
			 * gradient reads dF/dpsi there, the motion F and its slopes, and
			 * the two normalisation columns dF/dpsi_ax and dF/dpsi_bnd, all of
			 * them parts of one evaluation (NormalisedSource::
			 * evaluateInsidePlasma()).
			 */
			void shareResidualMotion( int elements );
			/// The two normalisation columns are being assembled, by a source
			/// that answers for them: the first reader of each iterate asks
			/// for their part too, until sharing begins again. Not
			/// thread-safe; call it between loops.
			void shareLabels();
			/// Every shared motion dropped, sharing still on: the source has
			/// changed in a way the keys above do not see.
			void forgetResidualMotion();
			/// Sharing off and every shared motion dropped.
			void stopSharingResidualMotion();
			/// How many ruleMotion() calls were answered from a shared sum
			/// since sharing began. Not thread-safe; read between loops.
			long residualMotionReuses() const;
			/// How many cut rules were handed back rather than built since
			/// sharing began (builtRule()). Not thread-safe; read between
			/// loops.
			long ruleReuses() const;

			/**
			 * THE CUT RULE'S CONSTRUCTION IN DOUBLE, in either build: the
			 * level set's Bernstein coefficients from @a field, the level
			 * set's own field at the element's dofs (levelSetField()), and
			 * the label @a rule's levelSet names at the source's present
			 * labels, the rule built from them with its motion into @a exact,
			 * as ruleMotion() takes it below double. False, and @a exact
			 * unspecified, where the construction does not cut the element or
			 * places a different number of points on either side than
			 * @a rule, cutElement()'s rule for the element.
			 */
			bool ruleInDouble( mfem::FiniteElement const &el, double const *field,
			                   CutQuadrature< mfem::real_t > const &rule, CutQuadrature< double > &exact ) const;

			/**
			 * THE LEVEL SET'S BERNSTEIN COEFFICIENTS AGAINST THE STATE, on an
			 * element whose @a rule cutElement() built on its own level set:
			 * @a alongDofs ( count x dof ) d c/d u_j, and @a alongLabel the
			 * derivative of every coefficient against the label that cuts it
			 * (rule.levelSet: psi_bnd, or a box's psi_inner), the Bernstein
			 * basis being a partition of unity. With c = s( psi_h - psi_bnd )
			 * at the outer label and s( psi_inner - psi_h ) at the inner, s
			 * edgeSign().
			 */
			void levelSetJacobian( mfem::FiniteElement const &el, CutQuadrature< mfem::real_t > const &rule,
			                       mfem::DenseMatrix &alongDofs, double &alongLabel ) const;

			/**
			 * ONE CUT ELEMENT'S SHARE OF A BORDER COLUMN OR ROW
			 * (EDGE-NEWTON-PLAN.md section 1.5): into @a local (the element's
			 * dofs, added to) and @a total (added to),
			 *
			 *     sum_inside w g( R, z, psi_h ) phi_i/R
			 *       + s theta_Gamma int_{Gamma_p cap K} e( R, z ) phi_i/( R |grad psi_h| ) ds,
			 *
			 * @a total the same without phi_i, g = @a inside at the inside
			 * rule's points, ungated, and the edge part only where @a edge is
			 * given -- the integrand's jump across the edge, its value at
			 * Psi = 0+ for a plasma integral. theta_Gamma is edgeWeight()'s.
			 * Each sum is compensated, as the residual's are. @a rule is
			 * cutElement()'s.
			 */
			/*
			 * ON THE X-POINT'S PATCH (CutPlasmaEdge::xPointAnchor) the edge
			 * does not move with psi_bnd, so the edge part of @a total, and
			 * of @a local where phi_i is a test function under a psi_bnd
			 * motion, is zero there. Where local( i ) is the derivative along
			 * the i-th dof, @a edgeAlongDofs gives the integrand's jump at a
			 * surface point's own flux, ( R, z, psi ), which is not psi_bnd
			 * on the patch, and the edge moves with phi_i less its
			 * first-order Taylor part at x_X. Null there is the test-function
			 * reading.
			 */
			/// What integrateCutBorder() integrates over the inside: the
			/// function it is handed, or the source's -dF/dpsi_ax or
			/// -dF/dpsi_bnd, read off the element's shared values
			/// (shareResidualMotion()) where there are any, the function then
			/// unread.
			enum class InsideReading { Given, MinusAxisSlope, MinusBoundarySlope };
			void integrateCutBorder( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                         mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                         std::function< double( double, double, double ) > const &inside,
			                         std::function< double( double, double ) > const *edge,
			                         mfem::Vector &local, double &total,
			                         std::function< double( double, double, double ) > const *edgeAlongDofs
			                         = nullptr,
			                         std::function< double( double, double ) > const *innerEdge = nullptr,
			                         CutIntegrand const *moved = nullptr, bool movedAlongDofs = false,
			                         InsideReading reading = InsideReading::Given ) const;
			/*
			 * ON THE CUT RULE'S OWN DERIVATIVE: where @a rule carries it
			 * (CutQuadrature::motionCount) and @a moved names the integrand
			 * whose integral the border differentiates, the edge part at each
			 * label @a edge or @a innerEdge is given for is the rule's motion
			 * of that integral (ruleMotion()), not the transport form's
			 * surface rule: with @a movedAlongDofs false, @a local the
			 * derivative tested by phi_i along the label and @a total the
			 * untested one; with it true, @a local the untested derivative
			 * along each dof and @a total minus the untested one along the
			 * label -- the same quantities the transport form gives for a
			 * jump -[g] and +[g] respectively.
			 */
			/*
			 * BESIDE A BOX (EDGE-NEWTON-PLAN.md section 1.9) an element is cut
			 * by one label or the other: @a edge is the integrand's jump at the
			 * outer label, read where psi_bnd cuts the element, and
			 * @a innerEdge its jump at the inner label, read where psi_inner
			 * does, with that label's sign (edgeSignOf()). Null is no edge
			 * part at that label: a column against psi_bnd moves no inner
			 * edge, and one against psi_inner no outer edge.
			 */

			/// theta_Gamma in force: CutPlasmaEdge::edgeWeight times the
			/// step's LinearisationChoice::edge, which J^Gamma and every border's
			/// edge part carry.
			double edgeWeight() const;

			/// s, the sign of the span the support's test multiplies by: the
			/// edge moves outward at s( dpsi_h - dpsi_b )/|grad psi_h|.
			double edgeSign() const;

			/// The edge's sign for the label that cuts @a rule's element: s
			/// at the outer label, psi_bnd, where the edge moves outward at
			/// s( dpsi_h - dpsi_bnd )/|grad psi_h|, and -s at a box's inner
			/// label, where it moves outward at -s( dpsi_h - dpsi_inner )/|grad psi_h|.
			double edgeSignOf( CutQuadrature< mfem::real_t > const &rule ) const;

			/// [F] at the label that cuts @a rule's element: edgeJump() or
			/// innerEdgeJump().
			double edgeJumpOf( CutQuadrature< mfem::real_t > const &rule, double radius, double z ) const;

			/// The per-label control weight of the label that cuts @a rule's
			/// element (CutPlasmaEdge::outerLabelEdgeWeight,
			/// CutPlasmaEdge::innerLabelEdgeWeight).
			double labelWeightOf( CutQuadrature< mfem::real_t > const &rule ) const;

			/// What a border's edge part on @a rule's element carries:
			/// edgeWeight(), CutPlasmaEdge::borderEdgeWeight and
			/// labelWeightOf().
			double borderEdgeWeightOf( CutQuadrature< mfem::real_t > const &rule ) const;

			/// Whether the source's support is a box (two labels and a throat).
			bool boxSupport() const;

			/// Each element's place against the box's throat, |z| <= z_edge,
			/// by membership (the throat's plane is mesh-aligned): +1 inside,
			/// -1 outside, from buildCutTables(); empty off a box.
			std::vector< signed char > const &throatMembership() const;

			/**
			 * THE X-POINT'S TWO COLUMNS ON ITS ELEMENT (EDGE-NEWTON-PLAN.md
			 * section 1.6): the dividing line moves with x_X, so the plasma
			 * on the X-point element loses the strip n . dx_X wide along the
			 * line's segment inside { Psi > 0 }, and by Reynolds
			 *
			 *     d r_i/d x_X = + e int_seg [F] phi_i/R ds,
			 *     d I/d x_X   = - e int_seg [F_p]/R ds,
			 *
			 * e the line's physical unit normal towards the core, [F] the
			 * residual's jump fInsidePlasma - fOutsidePlasma and [F_p] the
			 * plasma term's, scaledFInsidePlasma, each at the segment's own
			 * flux. Into @a columns ( dof x 2, R then z ) and @a current. The
			 * segment is the line's crossing of the reference triangle where
			 * the level set's restriction, a degree-k polynomial, is positive,
			 * its ends the polynomial's exact roots, integrated on Gauss-
			 * Legendre of the uncut source rule's degree; @a length is its
			 * physical length. Not weighted: the solver weights it, and
			 * leaves it out by default (CutPlasmaEdge::xPointColumnWeight).
			 * The line's rotation, a dependence on the element's flux dofs
			 * and on x_X through grad q_h at k >= 2, is not here.
			 */
			void xPointColumns( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                    mfem::Vector const &elfun, XPointSplit const &split, mfem::DenseMatrix &columns,
			                    double current[ 2 ], double &length ) const;

			/**
			 * THE X-POINT'S TWO COLUMNS FROM THE PATCH'S CUT
			 * (CutPlasmaEdge::xPointAnchor): on an element of the X-point's
			 * patch the level set is Lambda = psi_bnd + 1/2 dx^T H dx
			 * + ( psi_h - T_2 ), dx = x - x_X, H the located X-point's Hessian
			 * and T_2 the element polynomial's second-order Taylor part at x_X
			 * (CutPlasmaEdge::xPointLocatedHessian); off it, H is the element
			 * polynomial's own and Lambda = psi_h - psi_h( x_X )
			 * - grad psi_h( x_X ) . dx + psi_bnd. The edge moves with x_X at
			 * s dLambda/dx_X/|grad Lambda|, H held: dLambda/dx_X = -H dx less,
			 * under the located Hessian, the remainder's own gradient, the
			 * polynomial's cubic part about x_X (PatchAnchor::xMotion()), and
			 * by Reynolds
			 *
			 *     d r_i/d x_X = - s int [F] phi_i dLambda/dx_X/( R |grad Lambda| ) ds,
			 *     d I/d x_X   = + s int [F_p] dLambda/dx_X/( R |grad Lambda| ) ds,
			 *
			 * each jump at the surface point's own flux, on @a rule's surface
			 * rule (cutElement()'s). Into @a columns ( dof x 2, R then z ) and
			 * @a current, both set; zero off the anchored patch. Not weighted.
			 */
			void xPointAnchorColumns( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                          mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                          mfem::DenseMatrix &columns, double current[ 2 ] ) const;

			/**
			 * THE LOCATED HESSIAN'S THREE COLUMNS
			 * (CutPlasmaEdge::xPointLocatedHessian): on an element of the
			 * anchored patch Lambda carries 1/2 dx^T H dx, dx = x - x_X, so the
			 * edge moves with H at dLambda/dH = ( dR^2/2, dR dz, dz^2/2 ), and
			 * by Reynolds, as xPointAnchorColumns(),
			 *
			 *     d r_i/d H_m = - s int [F] phi_i dLambda/dH_m/( R |grad Lambda| ) ds,
			 *     d I/d H_m   = + s int [F_p] dLambda/dH_m/( R |grad Lambda| ) ds.
			 *
			 * Into @a columns ( dof x 3, H_RR, H_Rz, H_zz ) and @a current,
			 * both set; zero off the anchored patch or where its quadratic part
			 * is the element's own. Not weighted.
			 */
			void xPointHessianColumns( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                           mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                           mfem::DenseMatrix &columns, double current[ 3 ] ) const;

			/// The largest |[F]| h/|grad psi_h| over the surface points of one
			/// cut element of size @a size: StepRecord::edgeShare's term.
			double edgeShareOf( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                    mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                    double size ) const;

			/// MFEM's spelling, from NonlinearFormIntegrator.
			void AssembleElementVector( mfem::FiniteElement const &el, // NOLINT(readability-identifier-naming)
			                            mfem::ElementTransformation &tr,
			                            mfem::Vector const &elfun,
			                            mfem::Vector &elvect ) override;

			/// MFEM's spelling, from NonlinearFormIntegrator.
			void AssembleElementGrad( mfem::FiniteElement const &el, // NOLINT(readability-identifier-naming)
			                          mfem::ElementTransformation &tr,
			                          mfem::Vector const &elfun,
			                          mfem::DenseMatrix &elmat ) override;

			/**
			 * THE REACTION c = (1/R) dF/dpsi AT A POINT OF @a element, with
			 * @a psi the SOLVED field there -- the remainder under the
			 * conductor split, to which psi_c is added at the point, as the
			 * Jacobian adds it from its cache. Zero where the fill did not
			 * reach, as the Jacobian is. With @a dReaction, also dc/dpsi, the
			 * source's d2FdPsi2() over R, exact; a source that gives none is
			 * refused, by name.
			 * What setTauFollowsReaction()'s stabilisation reads at face
			 * points.
			 */
			double reaction( int element, double radius, double z, double psi,
			                 double *dReaction = nullptr ) const;

			/// reaction() at the TOTAL flux @a total = psi + psi_c, for a
			/// caller that holds psi_c at the point already.
			double reactionAtTotal( int element, double radius, double z, double total,
			                        double *dReaction = nullptr ) const;

			/// I_r psi_c at @a ip of @a element by @a el's own shapes: the
			/// conductor part of levelSetField() at a point, zero without the
			/// split. With the element's psi_p,h there it is the level set's
			/// total, which the cut rule classifies.
			double levelSetShiftAt( int element, mfem::FiniteElement const &el,
			                        mfem::IntegrationPoint const &ip ) const;

			/**
			 * THE CUT RULE'S CLASSIFICATION OF ONE POINT of @a element whose
			 * level-set total -- psi_p,h + I_r psi_c, levelSetShiftAt() -- is
			 * @a total: the certificate's own tests read pointwise. Off the
			 * fill, and beside a box off the throat by the element's
			 * membership, outside; then s( psi - psi_bnd ) > 0, and beside a
			 * box s( psi_inner - psi ) >= 0 too, s the span's sign, at the
			 * support's labels (boundaryNormalisation(), normalisation()). On an
			 * element the certificate calls Inside or Outside this is that
			 * class at every point, since it certifies the polynomial's sign;
			 * on a cut element it is the side of the cutting label the point
			 * lies on; on a doubly cut one, which no solve keeps, both
			 * labels' sides. The X-point's patch is not read
			 * (GradShafranovSolver refuses the pair it would need).
			 */
			bool cutAdmits( int element, double total ) const;

			/// cutAdmits()'s part that reads no field, the fill and the throat
			/// by membership: false where no total is admitted on @a element.
			bool cutMayAdmit( int element ) const;

			/// reaction() as the cut rule reads it: ( 1/R ) times
			/// NormalisedSource::dFdPsiInsidePlasma() at the level-set total
			/// @a total where cutAdmits(), zero elsewhere. dc/dpsi by the
			/// same central difference, of the ungated value. What
			/// setTauFollowsReaction()'s face term reads where the cut rule
			/// applies.
			double reactionAtCut( int element, double radius, double z, double total,
			                      double *dReaction = nullptr ) const;

		private:
			mfem::IntegrationRule const &rule( mfem::FiniteElement const &el,
			                                   mfem::ElementTransformation &tr ) const;

			/// Whether the fill reached @a element, and the constant true when
			/// no fill is live.
			bool elementCarriesPlasma( int element ) const;

			/// `F` at a point in @a element: the source's own `f()` where the
			/// fill reached, and what survives outside the plasma where it did
			/// not.
			double sourceValue( double radius, double z, double psi, int element ) const;

			Source const *source;

			/// The same object as `source` when it is a NormalisedSource, and
			/// null otherwise. Held so that a masked-out element can ask what
			/// survives there without a dynamic_cast per element.
			NormalisedSource const *normalised;

			/// setPlasmaComponent(). Borrowed; null means no connectivity test.
			PlasmaComponent const *plasmaComponent = nullptr;

			/// setConductorField()'s psi_c, borrowed. Null unless the split is
			/// in use, and null is what makes the shift exactly zero.
			ConductorField const *conductorFieldShift = nullptr;

			/// psi_c per quadrature point, flattened, with cacheOffset[ e ]
			/// the start of element e. Empty unless the split is in use.
			std::vector< double > conductorCache;
			std::vector< int > cacheOffset;

			/// buildQuadratureTable().
			QuadratureTable quadratureTableValue;

			/// buildConductorInterpolant()'s coefficients, flattened per
			/// element in its own dof order, interpolantOffset[ e ] the start
			/// of element e. Empty unless the split and the cut rule are.
			std::vector< double > interpolantCoefficients;
			std::vector< int > interpolantOffset;

			/// setFieldLinearisation(). Borrowed; null is
			/// FieldLinearisation::Newton.
			FieldLinearisation const *fieldLinearisation = nullptr;

			/// setLinearisationChoice(). Borrowed; null is Newton.
			LinearisationChoice const *linearisationChoice = nullptr;

			/// setCutPlasmaEdge(). Borrowed; null is off.
			CutPlasmaEdge const *cutEdge = nullptr;

			/// buildCutTables(): per element type, the shapes at the degree-k
			/// lattice ( count x dof, row-major ), and the rule for that degree.
			struct CutTable
			{
				mfem::FiniteElement const *element;
				int degree;
				std::vector< mfem::real_t > latticeShape;
				std::shared_ptr< CutRule< mfem::real_t > const > rule;
				/// The polar rule's (polarCutRuleOptions()), degree 2k - 2;
				/// null at k = 1, or where CutPlasmaEdge::xPointAnchor is off.
				std::shared_ptr< CutRule< mfem::real_t > const > polar;
				/// Below double, the same construction in double, for the
				/// rule's own derivative (ruleMotion()); null in double.
				std::shared_ptr< CutRule< double > const > exact;
				/// CutPlasmaEdge::orderLadder's rungs below `rule`, in
				/// increasing order, each at `rule`'s tolerance; empty where the
				/// ladder is off or `rule` is its first rung.
				std::vector< std::shared_ptr< CutRule< mfem::real_t > const > > ladder;
				/// Below double, each rung's construction in double; empty in
				/// double.
				std::vector< std::shared_ptr< CutRule< double > const > > ladderExact;
			};
			std::vector< CutTable > cutTables;

			/// shareResidualMotion()'s slots, one per element, written by
			/// that element's ruleMotion() alone.
			struct SharedMotion
			{
				bool valid = false;
				int levelSet = 0;
				std::vector< double > field;
				double source[ 5 ] = { 0.0, 0.0, 0.0, 0.0, 0.0 };
				mfem::DenseMatrix moved;
				long reuses = 0;
			};
			mutable std::vector< SharedMotion > sharedMotion;
			bool sharingMotion = false;
			bool sharingLabels = false;

			/// The source at a cut rule's inside points, and the basis there:
			/// @a parts of NormalisedSource::InsidePart are held.
			struct InsidePoints
			{
				bool valid = false;
				unsigned parts = 0;
				std::vector< double > field;
				double source[ 3 ] = { 0.0, 0.0, 0.0 };
				std::vector< mfem::real_t > at;     // x, y a point: what the rest is a function of
				std::vector< double > radius, z, psi, determinant;
				std::vector< mfem::real_t > shape;  // dof a point
				std::vector< NormalisedSource::InsideEvaluation > value;
			};
			mutable std::vector< InsidePoints > sharedPoints;

			/**
			 * @a rule's inside points on element @a tr with @a parts of the
			 * source there, @a elfun the level set's field
			 * (levelSetField()'s): the element's slot while sharing
			 * (shareResidualMotion()), refilled where the field, the points or
			 * the source's keys have moved; null where not, and the caller
			 * evaluates for itself.
			 */
			InsidePoints const *insidePoints( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
			                                  mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
			                                  unsigned parts ) const;

			/// The last rule each element built while sharing, and the
			/// Bernstein coefficients it was built on: builtRule()'s.
			struct SharedRule
			{
				bool valid = false;
				bool motion = false;
				std::vector< mfem::real_t > coefficients;
				CutQuadrature< mfem::real_t > rule;
				long reuses = 0;
			};
			mutable std::vector< SharedRule > sharedRules;

			/// @a table's rungs, CutPlasmaEdge::orderLadder's (cutLadderOptions()).
			void ladderOf( CutTable &table ) const;

			/**
			 * @a table's construction on @a coefficients -- the order ladder's
			 * lowest rung that needs no interface refinement, else the derived
			 * rule (CutPlasmaEdge::orderLadder) -- or, while sharing
			 * (shareResidualMotion()), the rule this element last built on the
			 * same coefficients to the bit: the construction is a function of
			 * them and of whether the motion is asked for, and nothing else, so
			 * the residual, the gradient, both normalisation columns and the
			 * gauge columns at one iterate read one construction. A rule built
			 * with its motion answers a call without, its motion dropped.
			 */
			CutClass builtRule( CutTable const &table, mfem::real_t const *coefficients, int element,
			                    CutQuadrature< mfem::real_t > &out, bool motion ) const;

			/// cutElement() and classifyElement(): the certificate, and the
			/// rule when @a rule is not null.
			/// buildCutTables()'s throat membership, per mesh element.
			std::vector< signed char > axialMembership;

			/// certify() beside a box: the element against both labels and
			/// the throat, the rule built on the one label that cuts it.
			CutClass certifyBox( mfem::FiniteElement const &el, mfem::Vector const &field,
			                     CutTable const &table, CutQuadrature< mfem::real_t > *rule, int element,
			                     bool *doublyCut, bool motion ) const;

			CutClass certify( mfem::FiniteElement const &el, mfem::Vector const &elfun,
			                  CutQuadrature< mfem::real_t > *rule, int element = -1,
			                  bool *doublyCut = nullptr, bool motion = false ) const;

			/// The table buildCutTables() built for @a el, or one built into
			/// @a local: correct, and slow.
			CutTable const &cutTableOf( mfem::FiniteElement const &el, CutTable &local ) const;

			/// certify() on an element of the X-point's patch: the core's side
			/// of the dividing line @a line, graded towards x_X, each
			/// sub-triangle cut as an element is; the private side whole to
			/// the outside rule. Always Cut, whatever the pieces read, so that
			/// no element of the patch falls through to the pointwise gate.
			CutClass certifySplit( mfem::FiniteElement const &el, mfem::Vector const &elfun,
			                       CutRule< mfem::real_t > const &cutRule, double sign, double boundary,
			                       XPointSplit::PatchElement const &line,
			                       CutQuadrature< mfem::real_t > &rule ) const;

			/**
			 * certify() on an element of an ANCHORED patch: the cut through
			 * the known saddle x_X, in polar coordinates about it
			 * (EDGE-NEWTON-PLAN.md section 1.6). @a elfun is Lambda's field
			 * (anchorPatch()); Lambda - psi_bnd vanishes to second order at
			 * x_X, so over each triangle fanned from x_X, in Duffy's
			 * coordinates x = x_X + u ( ( 1 - v )( A - x_X ) + v ( B - x_X ) ),
			 * it is u^2 P( u, v ), P a polynomial of degree 2k - 2 with no
			 * crossing; @a polarRule cuts each half of the ( u, v ) square on
			 * P, and the points come back with Duffy's Jacobian u. The fan's
			 * edges include the dividing line's, so each piece is on one side
			 * of it; the private side goes whole to the outside rule. With x_X
			 * outside the element the fan is signed, its pieces summing to the
			 * element. Always Cut. @a noise is anchorPatch()'s bound on each
			 * of @a elfun's round-off: a half of the ( u, v ) square along
			 * every ray of which Lambda - psi_bnd is within its own round-off
			 * at every sample has no P to read and takes zero, no level set
			 * there.
			 */
			CutClass certifyPolar( mfem::FiniteElement const &el, mfem::Vector const &elfun,
			                       mfem::Vector const &noise,
			                       CutRule< mfem::real_t > const &polarRule, double sign, double boundary,
			                       XPointSplit::PatchElement const &line,
			                       CutQuadrature< mfem::real_t > &rule ) const;

			/// setXPointSplit(). Borrowed; null is none.
			XPointSplit const *xPointSplit = nullptr;

			/// setExternalCutFlags(). Borrowed; null is none.
			mfem::Array< int > const *externalCut = nullptr;

			/// holdOut().
			bool heldOut = false;

			/// carryElsewhere().
			bool carriedElsewhere = false;

			/// Whether setExternalCutFlags() names @a element.
			bool externallyCut( int element ) const;

			/// The patch's entry for mesh element @a element, or null: the
			/// split's patch, or the X-point element alone where it is empty.
			XPointSplit::PatchElement const *patchEntry( int element ) const;

			/// The anchored cut on one element of the patch: x_X in its
			/// reference coordinates, the shapes and their reference gradients
			/// there, and the level-set field's reference Hessian there.
			struct PatchAnchor
			{
				double x = 0.0;
				double y = 0.0;
				mfem::Vector shape;
				mfem::DenseMatrix dshape;
				double hessian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
				/// XPointSplit::locatedHessian: Lambda's quadratic part is
				/// @a hessianQ's, and the subtracted Taylor part is second
				/// order, @a taylor's.
				bool located = false;
				/// Each shape's Taylor coefficients at xi_X to second order
				/// ( dof x 6 ), in the monomials 1, du, dv, du^2, du dv, dv^2
				/// of d = xi - xi_X.
				mfem::DenseMatrix taylor;
				/// The level-set field's cubic Taylor coefficients at xi_X,
				/// du^3, du^2 dv, du dv^2, dv^3: zero at k = 2.
				double cubic[ 4 ] = { 0.0, 0.0, 0.0, 0.0 };
				/// dx/dxi, its inverse dxi/dx, and the physical x_X and H.
				double jacobian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
				double inverse[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
				double hessianQ[ 3 ] = { 0.0, 0.0, 0.0 };

				/// Shape @a j's Taylor part at xi_X, the part Lambda subtracts,
				/// at the reference point ( @a u, @a v ): first order, or
				/// second where @a located.
				double subtracted( int j, double u, double v ) const;
				/// d Lambda/d x_X at the reference point ( @a u, @a v ),
				/// physical ( R, z ), H held: -H( xi ) ( xi - xi_X ), or where
				/// @a located -H_q dx - J^-T grad_d P_3( d ), P_3 the field's
				/// cubic Taylor part. @a inverseIn is dxi/dx.
				void xMotion( double u, double v, double const inverseIn[ 2 ][ 2 ], double out[ 2 ] ) const;
				/// d Lambda/d H at the reference point ( @a u, @a v ), where
				/// @a located: ( dR^2/2, dR dz, dz^2/2 ), dx = J ( xi - xi_X ).
				void hessianMotion( double u, double v, double out[ 3 ] ) const;
			};

			/**
			 * THE LEVEL SET THE PATCH IS CUT ON, where @a element is on an
			 * anchored patch: @a field, levelSetField()'s, less its
			 * first-order Taylor part at x_X, plus psi_bnd, written into
			 * @a geometry in the element's own (nodal) basis, an affine
			 * function being exact in it; with @a anchor, what the edge's
			 * derivatives read; with @a noise, a bound on each coefficient's
			 * round-off against @a field's exact Lambda, first order in the
			 * unit round-off. False, and nothing written, elsewhere.
			 */
			bool anchorPatch( mfem::FiniteElement const &el, int element, mfem::Vector const &field,
			                  mfem::Vector &geometry, PatchAnchor *anchor, mfem::Vector *noise = nullptr ) const;

			/**
			 * anchorPatch() under XPointSplit::locatedHessian: Lambda =
			 * psi_bnd + 1/2 dx^T H dx + the field less its Taylor part to second
			 * order at x_X, dx = J ( xi - xi_X ), written into @a geometry at the
			 * nodes. The Taylor parts come from the monomial Vandermonde about
			 * xi_X on the element's nodes, whose inverse's columns are the
			 * shapes' Taylor coefficients, so the remainder is the field's
			 * coefficients of degree three and up, exact at k = 2 where there
			 * are none. @a noise, as anchorPatch()'s, from the arithmetic.
			 */
			bool anchorLocated( mfem::FiniteElement const &el, XPointSplit::PatchElement const &entry,
			                    mfem::Vector const &field, mfem::Vector &geometry, PatchAnchor *anchor,
			                    mfem::Vector *noise ) const;

			/// The field the cut is read on: anchorPatch()'s on an anchored
			/// patch, levelSetField()'s @a field elsewhere.
			mfem::Vector const &geometryField( mfem::FiniteElement const &el, int element, mfem::Vector const &field,
			                                   mfem::Vector &scratch, PatchAnchor *anchor, bool &anchored,
			                                   mfem::Vector *noise = nullptr ) const;

			/// The cut source and its Jacobian on one element the certificate
			/// calls cut; the residual when @a elvect, the gradient when
			/// @a elmat.
			void assembleCutElement( mfem::FiniteElement const &el,
			                         mfem::ElementTransformation &tr,
			                         mfem::Vector const &elfun,
			                         CutQuadrature< mfem::real_t > const &rule,
			                         mfem::Vector *elvect,
			                         mfem::DenseMatrix *elmat ) const;

			int extraOrder;

			/// Per-point scratch, and a MEMBER only in a build that cannot
			/// thread. This used to read "not thread safe, in the manner of
			/// every MFEM integrator", which was true when it was written and
			/// is now false: MFEM converted its own -- HDGDiffusionIntegrator's
			/// dozen scratch members are guarded exactly like this
			/// (fem/mixed_system/bilininteg_hdg.hpp), and the installed library has
			/// MFEM_THREAD_SAFE = YES, so in MEQ's build they do not exist.
			///
			/// **AND THIS INTEGRATOR IS ON THE LOOP MFEM HAS JUST THREADED.**
			/// MixedSystemHybridization::MultNL() -- the residual and the Jacobian
			/// assembly, and so NPCResidual() and NPCGradient() -- now walks its
			/// elements in colour order under OpenMP when
			/// AssemblyMode::Threaded is asked for, and calls
			/// AssembleElementVector() and AssembleElementGrad() from inside it.
			/// Two elements of one colour share no face, but they shared THIS
			/// OBJECT: `shape` is resized and refilled per quadrature point, so
			/// a thread would compute `shape*elfun` against another element's
			/// basis. No crash, no error -- a wrong residual and a wrong
			/// Jacobian.
			///
			/// The Jacobian half is the worse one, and it is invisible to the
			/// obvious test: SourceIntegrator IS the whole semi-linear term, and
			/// CLAUDE_HDGGS.md's *A wrong Jacobian is invisible to a convergence
			/// table* records that a degraded dFdPsi leaves every error and
			/// every rate unchanged to six figures while costing Newton its
			/// order. A rate table cannot see this.
#ifndef MFEM_THREAD_SAFE
			mfem::Vector shape;
#endif
	};

	/**
	 * The hybridized HDG Grad-Shafranov solver, linear or semi-linear.
	 *
	 * Owns the three finite element spaces, the MixedSystemForm built on them and the
	 * solution block vector. The mesh is borrowed and must outlive the solver;
	 * so must the source and boundary-data coefficients handed to setSource()
	 * and setBoundaryData().
	 *
	 * Usage, linear:
	 *
	 *     meq::GradShafranovSolver solver( mesh, order );
	 *     solver.setSource( fCoefficient );          // F( R, z ), not F/R
	 *     solver.setBoundaryData( psiCoefficient );  // psi on Gamma
	 *     solver.solve();
	 *     solver.potential();  solver.flux();
	 *
	 * Usage, semi-linear -- the only difference is the argument to setSource():
	 *
	 *     solver.setSource( source );                // a meq::Source
	 *     solver.solve();
	 *     solver.newtonResiduals();                  // the convergence history
	 *
	 * Usage on a curved Gamma, either of the above plus:
	 *
	 *     solver.setExtension( path, gammaHMarker ); // psi = 0 carried from Gamma
	 *
	 * The forms are built on the first call to solve() or prepare(), not in the
	 * constructor, because the two paths need different forms -- a linear
	 * potential mass and a source on the right hand side, or a non-linear
	 * potential mass carrying the source -- and EnableHybridization() takes what
	 * it finds at the moment it runs. So setSource() must be called before
	 * anything that assembles, and changing which overload is used afterwards is
	 * refused rather than silently ignored.
	 *
	 * Every boundary attribute of the mesh is Dirichlet: the fixed-boundary
	 * problem is an interior Dirichlet problem by construction, so there is no
	 * knob for that and no Neumann path to get wrong. setExtension() chooses HOW
	 * the condition is imposed on an attribute, never whether.
	 */
	/// The rule meq::SourceIntegrator integrates the source on, for
	/// whatever integrates the same plasma elsewhere (the content rows of
	/// GradShafranovContent.cpp): 2 p + OrderW + @a extra.
	mfem::IntegrationRule const &sourceQuadratureRule( mfem::FiniteElement const &el,
	                                                   mfem::ElementTransformation &tr, int extra );

	class GradShafranovSolver;

	/**
	 * THE SOLVER'S ANSWERS TO ITS DEVICE OPERATOR at each evaluation
	 * (meq::DeviceSourceHooks): theta on the reaction as the source
	 * integrator reads it, and the exact cut rule's split on
	 * meq::DeviceCutRoute -- K1 to K4 at the operator's own potential, the
	 * host's share counted (EDGE-NEWTON-PLAN.md sections 5.2 and 5.3).
	 */
	class SolverSourceHooks : public DeviceSourceHooks
	{
		public:
			explicit SolverSourceHooks( GradShafranovSolver &solverIn )
				: solver( &solverIn )
			{
			}

			mfem::real_t reactionWeight() const override;
			bool cutTerms( bool gradient, mfem::Vector const &potential, mfem::Array<int> const *&elements,
			               int const *&flags, mfem::Vector const *&terms ) override;
			void finished() override;
			bool sourceHeld() const override;

		private:
			GradShafranovSolver *solver;
			mfem::Vector termData;
	};

	class GradShafranovSolver
	{
		friend class SolverSourceHooks;

		public:
			/// @param meshIn   the computational domain. Borrowed, and R > 0 is
			///                 required everywhere on it -- the operator carries a
			///                 1/R and the Solov'ev expansion carries a log R.
			/// @param orderIn  the polynomial degree k, used for all three spaces.
			///                 Hybridization removes the inf-sup condition that
			///                 would otherwise force them apart.
			/// @param tauIn    the HDG stabilisation, constant, in m^-2 -- or
			///                 tau0 in tau = tau0/max( R, R_f ), in m^-1, once
			///                 setTauScaling( TauScaling::Diffusion ) is called.
			///                 Constant tau = 1 is both papers' choice and a
			///                 measured balance rather than an optimum: smaller
			///                 buys q a few percent and costs psi, larger the
			///                 reverse. The
			///                 pre-port code used 5.0 with no recorded reason.
			GradShafranovSolver( mfem::Mesh &meshIn, int orderIn, double tauIn = 1.0 );

			GradShafranovSolver( GradShafranovSolver const & ) = delete;
			GradShafranovSolver &operator=( GradShafranovSolver const & ) = delete;

			/// What the constructor's tau MEANS. See setTauScaling().
			enum class TauScaling
			{
				Constant,  ///< tau( x ) = tau, in m^-2. The default.
				Diffusion  ///< tau( x ) = tau/max( R, R_f ), tau in m^-1
			};

			/**
			 * SCALE tau BY THE DIFFUSION COEFFICIENT, or not. Constant is the
			 * solver's default and every tokamak rate in the suite is measured
			 * with it; the driver gives a [source] SupportShape = "box" run
			 * Diffusion at meq::MirrorStabilisation's tau0 and R_f, and so do
			 * the mirror fixtures.
			 * Diffusion takes the constructor's tau as tau0 in
			 * tau( x ) = tau0/max( R, R_f ), R_f at
			 * DiffusionScaledStabilization::defaultFloorRadius --
			 * meq::DiffusionScaledStabilization, which carries the
			 * definition, why R is floored and why it is wanted. The
			 * two-argument form sets R_f.
			 *
			 * It changes the DISCRETISATION, and so the answer at fixed h: it is
			 * a modelling choice of the same kind as tau itself, not a
			 * performance key. Gamma_h keeps tau = 0 either way, because that is
			 * which faces carry the integrator and not what it returns.
			 *
			 * @throws std::logic_error once the forms are built -- set it before
			 *         the first solve, like the source.
			 * @throws std::invalid_argument for Diffusion on a mesh with any
			 *         vertex or node at R < 0, where nu is negative and the
			 *         operator is not the Grad-Shafranov one.
			 */
			void setTauScaling( TauScaling choice );

			/**
			 * Diffusion, with the floor radius R_f in
			 * tau = tau0/max( R, R_f ) given rather than defaulted.
			 *
			 * @throws std::invalid_argument for Constant, which never reads
			 *         R and would ignore the floor; and unless
			 *         @a floorRadius is finite and positive, as
			 *         DiffusionScaledStabilization's constructor says.
			 *         Otherwise as the one-argument form.
			 */
			void setTauScaling( TauScaling choice, double floorRadius );

			/// setTauScaling().
			TauScaling tauScaling() const;

			/// R_f, in m: the floor Diffusion applies, the default until the
			/// two-argument setTauScaling() sets it. Read nowhere under
			/// Constant.
			double tauFloorRadius() const;

			/// The right hand side F( R, z ) of a source that does not depend on
			/// psi -- NOT F/R. The 1/R belongs to the weak form and is applied
			/// here, which keeps meq::Source free of it too (see Source.hpp).
			/// The problem is then linear and solve() does one direct solve.
			void setSource( mfem::Coefficient &fIn );

			/// The source F( R, z, psi ) of a semi-linear problem, with its
			/// derivative. Borrowed. The problem is closed by Newton, and
			/// Source::dFdPsi is what the Jacobian is built from -- an error
			/// there does not move the converged answer, it only wrecks, or
			/// silently slows, the convergence to it.
			void setSource( Source const &fIn );

			/**
			 * A source specified in NORMALISED flux, with psi on the magnetic
			 * axis carried as an UNKNOWN of the non-linear system rather than as
			 * data.
			 *
			 * @param fIn            the source. Borrowed and MUTATED: the solver
			 *                       calls setNormalisation() on it before every
			 *                       residual evaluation, so it must outlive the
			 *                       solve and must not be shared with anything
			 *                       that reads it meanwhile.
			 * @param psiAxisGuessIn the starting value of psi_ax. It is a guess in
			 *                       the Newton sense -- see below, it matters.
			 *
			 * WHAT THIS CHANGES, which is structural rather than an extra term.
			 * The unknown becomes the pair ( lambda, psi_ax ): the trace, and one
			 * scalar. The system Newton closes is
			 *
			 *     R( lambda, psi_ax ) = 0        the hybridized trace residual
			 *     psi_ax - max psi_h  = 0        the normalisation, as an equation
			 *
			 * and the Jacobian is bordered,
			 *
			 *     [  A   c  ]        A = dR/dlambda,  c = dR/dpsi_ax
			 *     [  b^T d  ]        b = -d( max psi_h )/dlambda,  d = 1 - d( max psi_h )/dpsi_ax
			 *
			 * with c and b THE NON-LOCAL TERMS. They are non-local in the precise
			 * sense CEDRES++ (refs/CEDRES.pdf) means when it says a normalised
			 * profile "leads to non-local entries in the stiffness matrix": psi_ax
			 * is a functional of the whole solution, so a perturbation of the
			 * trace anywhere near the magnetic axis moves the source EVERYWHERE.
			 *
			 * WHY IT CANNOT BE A RANK-ONE UPDATE INSIDE THE ELEMENT BLOCKS, which
			 * is what a CG code would do. In an H^1 discretisation psi_ax is one
			 * entry of the global unknown and the Jacobian simply acquires a
			 * rank-one term. Hybridization eliminates flux and potential ELEMENT BY
			 * ELEMENT, and a term coupling every element to the one element holding
			 * the axis is exactly what that elimination cannot represent. The
			 * border is where it goes instead, and the bordered system is solved by
			 * block elimination -- two backsolves against one factorisation of A,
			 * so the extra unknown costs a backsolve and not a second matrix.
			 *
			 * WHY THE GUESS IS NOT OPTIONAL. With psi_ax held fixed the equation
			 * has a small solution -- the one Newton finds from zero, where the
			 * profile is never sampled beyond Psi ~ 1e-2 and is inert -- and a
			 * large one, which is the equilibrium. Only the large one can satisfy
			 * max psi_h = psi_ax. Adding the constraint removes the small branch
			 * from the SOLUTION SET but not from the iteration's reach, so the
			 * starting point still has to be on the right side of it:
			 * setInitialGuess() with a bump of about the right height, and a
			 * psiAxisGuessIn of about the right size. Dimensionally, for a
			 * pressure p = A Psi^nu on a box whose first Dirichlet eigenvalue is
			 * lambda_1, psi_ax is around sqrt( nu A / lambda_1 ).
			 *
			 * @throws std::logic_error if a source is already set or if the forms
			 *         are built. **No ordering is refused**, and the guard that
			 *         used to be here named an ordering MFEM has since deleted.
			 *         Both surviving orderings carry psi_ax, and they carry it
			 *         differently rather than one of them badly: under
			 *         NonlinearOrdering::NPC psi is an unknown, so the border row
			 *         is a UNIT VECTOR and the corner is exactly one, where under
			 *         CondenseThenLinearise psi is a function of the trace and
			 *         both have to be differenced. See solveWithNormalisation().
			 * @throws std::invalid_argument if psiAxisGuessIn is not finite or is
			 *         zero.
			 */
			void setSource( NormalisedSource &fIn, double psiAxisGuessIn );

			/**
			 * psi on the magnetic axis implied by @a trace: the potential
			 * recovered from it at the current normalisation, and the largest
			 * nodal value of that. This is exactly the functional the
			 * normalisation constraint is built on.
			 *
			 * It is public for the reason prepare() and reducedOperator() are:
			 * the border of the bordered Jacobian is d( this )/d lambda, and its
			 * being supported on the trace dofs of a single element is a claim
			 * about the hybridization that ought to be measured rather than
			 * argued. See theAxisSensitivityIsLocalToItsElement.
			 *
			 * @param element if not null, receives the element that attained it.
			 *
			 * Valid after prepare(). Leaves the solution blocks alone.
			 *
			 * @throws std::logic_error if psi_ax is not an unknown of this solver,
			 *         or if nothing has been prepared.
			 */
			double axisFlux( mfem::Vector const &trace, int *element = nullptr );

			/// How psi_ax is coupled to the field when it is an unknown.
			enum class Normalisation
			{
				/// The bordered Newton. psi_ax is a genuine unknown and the
				/// Jacobian carries the two non-local terms. The default, and the
				/// only one to run a calculation with.
				Coupled,
				/// The same iteration with the border DROPPED: c, b and d - 1 all
				/// taken to be zero. The step in psi_ax then reduces to
				/// psi_ax <- max psi_h and the trace step never sees the
				/// normalisation move -- which is psi_ax OUTSIDE the residual,
				/// done inside the same loop with everything else held fixed.
				///
				/// It exists so that what the non-local terms buy can be MEASURED
				/// rather than asserted, in the manner of
				/// ResidualEstimator's TraceComparison::Literal. Nothing else
				/// should use it: see theNonLocalTermsAreWhatMakeItConverge for
				/// what it does to the convergence.
				Decoupled
			};

			/// Choose it. Normalisation::Coupled is the default and is what every
			/// number in the suite was measured with. Ignored unless psi_ax is an
			/// unknown.
			void setNormalisationCoupling( Normalisation choice );

			/**
			 * FOLD THE `psi_ax` ROW INTO ITS OWN ELEMENT BEFORE THE BORDERED
			 * ELIMINATION -- ON BY DEFAULT, IN BOTH FORMATS.
			 *
			 * **THE ELIMINATION THIS REPLACES IS UNSTABLE WHEN THE FIELD BLOCK
			 * IS SINGULAR, AND ON A HOMOGENEOUS PROBLEM IT IS SINGULAR AT THE
			 * ROOT BY EULER'S THEOREM.** The bordered Newton solves `J y = R`
			 * and `J z = c` and takes `dx = -( y + dS z )`. When `F` is
			 * homogeneous of degree one in `psi` at fixed `psi_ax` -- linear
			 * profiles, `psi_bnd = 0` and no inhomogeneous data, which is the
			 * confined normalised eigenproblem -- `R( t psi ) = t R( psi )`, so
			 * `J psi = R` exactly: `y` IS THE ITERATE, and `J` annihilates the
			 * solution. Measured on PlasmaConnectivity's confined rectangle in
			 * double: `|y - x|` is 6e-13 to 3e-9 against `|x| = 22.5` at every
			 * step,
			 * and `|z| |R|` holds at 14 to 17 from `|R| = 1e-4` to `4e-14`
			 * while `|z|` reaches 4.4e+14.
			 *
			 * So the step is the difference of two iterate-sized vectors, and
			 * the residual after it is the solves' backward error on them, not
			 * on the step: **4.3 eps |y|, measured in both formats** -- 1.1e-05
			 * in single, against a Newton target of 1.19e-06, and 2e-14 in
			 * double, below every target there. It does not move with
			 * PARDISO's refinement (cap 0, 2 and the extended-precision -2 all
			 * read 5e-07 |y|), so it is not the trace solve. That is M-186's
			 * plateau on this class of problem: below the shelf a step lands
			 * under the target only when the computed `y`'s component along
			 * the null vector happens to cancel the iterate, and over
			 * `MKL_NUM_THREADS` and two MKLs `|y|` read anything from 0.02 to
			 * 800 at the same residual -- 10 steps, 16, or none in 60.
			 *
			 * THE FOLD. Add `kappa` times the border row `b . dx + d dS = -G`
			 * to one potential row `j` of the element the row's potential half
			 * lives on. The field block becomes `J' = J + kappa e_j b_p^T`,
			 * which is ELEMENT-LOCAL -- it is queued on
			 * `MixedSystemHybridization::AddNextGradientCorrection()`, which adds it
			 * to that element's potential block after assembly and before the
			 * local factorisation, on the element loop and the batched route
			 * alike, so the NPC elimination and the trace solve are untouched
			 * -- and the right-hand sides `R + kappa G e_j` and
			 * `c + kappa d e_j`. The row's FLUX half `b_q` (the envelope term,
			 * on the same element's flux dofs) has no integrator to carry it,
			 * so `eta = b_q . dx_q` becomes a second border unknown with column
			 * `kappa e_j` and the border is a 2 x 2. **It is exact algebra: the
			 * same Newton step, not an approximation to it.** `J'` is
			 * non-singular wherever the axis row sees the amplitude, which is
			 * what makes the bordered system non-singular in the first place,
			 * so every solve's answer is step-sized: `|y'|` falls with the
			 * step, to 5.5e-03 and 4.3e-07 at the last two steps from
			 * `psi_ax = 0.2` in double where `|y|` stays at 22.5, and `|z'|`
			 * stays at 1.06e+04 where `|z|` runs to 7.4e+11.
			 *
			 * `rho = b . J'^-1( kappa e_j )` says what the fold is doing: 0 where
			 * `J` is regular and the fold is inert, 1 where `J` is singular and
			 * the fold is the whole repair (1 - rho under 1e-06 at the last
			 * steps), and
			 * large where `J'` itself is near singular. By Sherman-Morrison
			 * `J'` is singular exactly when `1 + kappa b . J^-1 e_j = 0`, and
			 * that product is `rho/( 1 - rho )`, so KAPPA'S SIGN IS CHOSEN FROM
			 * THE PREVIOUS STEP'S rho TO KEEP IT POSITIVE. Measured unsigned:
			 * one step at `rho = -7.2`, `J'` amplifying eight times, and a step
			 * that landed at 8.7e-05 where it should have reached 1e-05.
			 * kappa's MAGNITUDE is `s` times the source's own reaction term at
			 * dof `j` over `|b_j|`, with `s = 1000`. The reaction term carries
			 * the field block's scale where `F` acts; `s` is the centre of a
			 * window whose two edges are derived here and checked step by step
			 * on PlasmaConnectivity's confined control, k = 2, n = 16,
			 * `|x| = 22.5`, in both formats (MEASUREMENTS.md M-311a).
			 *
			 * THE LOW EDGE: THE FOLD HAS TO BEAT THE SHELF. Unfolded, a step's
			 * residual is the solves' backward error on the iterate,
			 * `S0 = 4.2 eps |x|` (4.1 to 4.2 at n = 16, 32 and 64 in double; the
			 * 1.13e-05 shelf in single). Folded, `y'` keeps `( 1 - rho ) x` of
			 * the iterate, `1 - rho = 1/( 1 + kappa phi )`, and near the root
			 * `phi = b . J^-1 e_j` grows like `1/sigma` with
			 * `sigma = |R_true|/|x|` -- so `M = kappa phi |R|` is a CONSTANT of
			 * the approach (1.82e-04 and 1.85e-04 at |R| = 2.1e-04 and 3.2e-07,
			 * s = 1). A step from |R| lands at
			 *
			 *     S0/( 1 + M/|R| )   ->   ( S0/M ) |R|   once |R| << M,
			 *
			 * a linear contraction `c_A = S0/M = 4.2 eps/( kappa beta )`, with
			 * `beta = M/( kappa |x| )` the null vectors' overlap with `b` and
			 * `e_j`. Predicted against landed: single, s = 1, from 2.19e-05,
			 * 1.2e-06 and 1.20e-06; double, s = 1e-10 and 1e-11, 1.44e-14 and
			 * 2.0e-14 against 1.62e-14 and 2.0e-14. The terminal bound asks
			 * `c_A <= 1/30`, so `s >= 30 S0/M( s = 1 ) = 1.5e7 eps`: 1.9 in
			 * single and 3.4e-09 in double. In single at n = 16 over five
			 * starts and three draws, s = 1 lands above the bound on 9 of 15
			 * runs, s = 3 on 3 and s = 10 to 1e4 on none.
			 *
			 * THE HIGH EDGE: THE FOLDED ROW'S OWN BACKWARD ERROR. Row `j` of
			 * `J'` carries `kappa b_p`, and the local factorisation's error in
			 * that row is `eps kappa |b_p|` times the solved vectors there,
			 * whose regular part does not shrink as kappa grows. That is a
			 * second contraction `c_B` growing with kappa, 0.1 to 0.8 eps s
			 * measured in double at s = 1e10 to 1e12. Once the step's direction
			 * is a few per cent wrong the line search crawls in the
			 * ill-conditioned early steps: in single first at s = 3e4,
			 * `eps s = 0.004`, intermittently above that and on every draw
			 * from 3e6, with no convergence at 1e7; in double first at
			 * s = 3e14, `eps s = 0.07`, and no convergence at 1e15. So the
			 * high edge is `s = c/eps` with `c` between 0.004 and 0.07.
			 *
			 * SO THE WINDOW IS `[ 1.5e7 eps, c/eps ]`: its width goes as
			 * `1/eps^2` -- s from 2 to 3e4 in single, from 3e-09 to 1e13 or
			 * more in double -- and its geometric centre, 250 to 1000 as `c`
			 * is read, does not depend on eps at all, which is why one
			 * constant serves both formats.
			 *
			 * THE LOW EDGE RISES WITH RESOLUTION, WHICH IS WHY `s` IS AT THE
			 * TOP OF THAT RANGE. `beta` falls like `1/N`, and the reaction term
			 * against the rest of row `j` like `h`: M at s = 1 reads 1.85e-04,
			 * 1.9e-05 and 6.4e-07 at n = 16, 32 and 64, so single's low edge
			 * is s = 1.9, 35 and 2100. A thousand clears n = 32's thirtyfold and stays
			 * thirtyfold under n = 16's first crawl; at n = 64 in single it is
			 * under the low edge, and no fixed multiple of the reaction term
			 * covers every mesh, since the window narrows about tenfold per
			 * refinement. Choosing kappa from the measured `M` each step would.
			 *
			 * FALSIFIED: that the reaction term is where the folded row is the
			 * size of the row it is added to, and that the high edge is where
			 * it dominates. Row `j`'s divergence and face parts are 3.1e-02 and
			 * 2.7e-02 against a reaction term of 9.1e-03, so the two are equal
			 * near s = 5 -- and nothing happens there or for four decades
			 * above. On the current stop rule s = 100 from the ill-conditioned
			 * start reads 0.64 to 0.66 of the bound, not the 0.24 to 30 once
			 * read at that row.
			 *
			 * AND A THIRD TERM NO kappa REMOVES: the bordered column's regular
			 * part. `dx = -( y' + dS z' )` and `z'` tends to a regular vector,
			 * `|z'| = 1.05e+04` at n = 16 and 5.6e+04 at n = 32, so a step
			 * carries `4.2 eps |dS| |z'|` of backward error, a contraction
			 * `c_Z = 4.2 eps |dS/R| |z'|`: 0.075 predicted and measured in single
			 * at n = 32, the same at s = 300, 1000 and 1e4. It goes with the
			 * iterate's `dS` and not with kappa, and at n = 16 it is 6e-03.
			 *
			 * ONLY WHERE IT APPLIES: one border unknown (`psi_ax`), coupled,
			 * Newton in the field, no inverse targets, and a row with a
			 * potential half. `b_p` is the row on the potential dofs of the
			 * element holding its largest potential entry -- the whole
			 * potential half for the located axis on q_h, the nodal maximum
			 * and a prescribed point -- and everything else travels in `eta`,
			 * the split being exact algebra whatever it is. Under
			 * setContinuousAxis() the row's potential half spans the axis
			 * element's vertex neighbours, and PlasmaConnectivity's confined
			 * control then reads rho = -29 at its last folded step: the fold
			 * is not established there (MEASUREMENTS.md M-417). Anywhere else
			 * the elimination is the plain one. A `psi_bnd` or exterior border
			 * breaks the homogeneity, so the field block there is not singular
			 * at the root and has no shelf to remove.
			 *
			 * **UNDER A DEVICE IT FOLDS TOO**, on the device integrand's
			 * batched route as on the host's element loop: the queued
			 * correction is added where the local block already lives. It
			 * agrees with a fold added inside the integrator to round-off and
			 * not to the bit, since it is summed `( grad + D_lin ) + fold`.
			 * The folded right-hand sides are made on the host and the 2 x 2's
			 * dots are read there. In single on the card the confined control's
			 * folded solve meets its target in four steps where the unfolded
			 * one lands 7.5 times over its bound.
			 *
			 * **ON IN DOUBLE TOO, SO THAT THERE IS ONE ALGORITHM.** The shelf
			 * is there in double and is the same thing -- an unfolded double
			 * solve of the eigenproblem ends at a field residual of 2.09e-14
			 * and a folded one at 1.46e-16 -- but it sits under every tolerance
			 * in the tree, so what the fold buys there is the agreement of the
			 * two formats' algorithms and nothing a test could see. What it
			 * costs is the last bits, and that was measured: the whole double
			 * suite run folded and unfolded, every printed number compared.
			 * No Newton count moved and no answer moved beyond round-off -- a
			 * final residual's last digit (HighBetaConvergence 4.90e-12 to
			 * 4.89e-12, PrescribedAxisPoint 7.82e-14 to 7.76e-14), a
			 * round-off-level row or constraint (RotatingNormalised's 8.3e-17
			 * to 1.8e-16, SafetyFactorSolver's outer residual entries between
			 * 9e-15 and 5e-13 either way, its fixed-point check 2.07e-14 to
			 * 2.10e-14), and nothing in
			 * NewtonConvergence's rates, DeviceParity or `machine-f-diiid`
			 * (`psi_ax = 3.759850e-01`, constraint -6.466e-12, which has a
			 * `psi_bnd` border and does not fold). This switches it either
			 * way, in either build, which is how PlasmaConnectivity's
			 * theBorderedNewtonHasNoShelfOnTheConfinedEigenproblem measures it.
			 */
			void setBorderFolding( bool wanted );

			/// setBorderFolding().
			bool borderFolding() const;

			/**
			 * WHAT `psi_ax` IS CONSTRAINED TO BE.
			 *
			 * `psi_ax` is what the profiles are NORMALISED by, so what it is
			 * defined as decides which equilibrium is reported. The two answers
			 * differ by `O( h )` in position and `O( h^2 )` in value, both
			 * independent of `k`, so on a refined high-order mesh they SEPARATE
			 * rather than converge -- measured on the finest Solov'ev mesh, the
			 * gap is 202x `psi_h`'s own L2 error at `k = 2` and 4204x at `k = 3`.
			 */
			enum class AxisConstraint
			{
				/**
				 * `psi_ax = max_j psi_h( x_j )` over the potential NODES.
				 *
				 * Cheapest by a wide margin: under NPC `psi` is part of the
				 * unknown, so the largest nodal value is literally one entry of
				 * it and the border row is exactly `-e_j` -- one entry, nothing
				 * assembled and nothing differenced.
				 *
				 * **AND NOTHING IN IT SAYS THE LARGEST NODAL VALUE IS A MAGNETIC
				 * AXIS** (CLAUDE_FB.md, *`ψ_ax` was the weak point of the whole
				 * free-boundary path*): `G = psi_ax - max psi_h = 0` is
				 * satisfied at machine zero by a spurious nodal spike exactly
				 * as it is by an axis, and three separate configurations were
				 * found reporting one.
				 */
				NodalMaximum,

				/**
				 * `psi_ax = psi_h( x* )` at the located magnetic axis, `x*` being
				 * a zero of `q_h`. The DEFAULT since 2026-09-07, and the
				 * principled one: it is what `psi_ax` MEANS.
				 *
				 * **IT COSTS NOTHING IN THE JACOBIAN, WHICH IS NOT OBVIOUS AND IS
				 * THE ENVELOPE THEOREM.** `x*` moves with the solution, so the
				 * chain rule gives
				 *
				 *     dG/dlambda = -[ dpsi_h/dlambda |_x*
				 *                     + grad( psi_h )( x* ) . dx* / dlambda ]
				 *
				 * and `grad_bar( psi ) = R q`, so `grad( psi_h )( x* ) = 0` at a
				 * zero of `q_h` **identically**. The position term vanishes, no
				 * sensitivity of the root find is needed, and the row is the
				 * potential shape functions of `x*`'s element evaluated at `x*` --
				 * `( k+1 )( k+2 )/2` entries, exact, one element. `-e_j` is the
				 * special case where `x*` lands on a node.
				 *
				 * **WHAT IT DOES COST** is a seeded root find per Jacobian, warm
				 * started from the previous iterate's axis, and the possibility
				 * that WHICH O-point is followed changes between iterations. The
				 * warm start is what keeps both small: it follows one axis rather
				 * than re-competing a field of them every step.
				 *
				 * **AND IT WEAKENS ONE DIAGNOSTIC, DELIBERATELY AND WITH A
				 * REPLACEMENT.** `CriticalPointFinder::checkAxis()` compares the
				 * normalised flux at a located O-point against 1, which under this
				 * choice is very nearly true by construction. It is not vacuous --
				 * it still catches a run with NO O-point, and one where the
				 * largest-`Psi` O-point is not the one the constraint followed --
				 * but the guard that carries the weight is now
				 * checkAxisSource(), which asks whether the toroidal current
				 * density is bounded on the symmetry axis and is untouched by
				 * this.
				 *
				 * **NPC ONLY.** Under the condensation `psi` is a function of the
				 * trace through every element's source, so the row would have to
				 * be differenced against `3( k+1 )` trace dofs with a root find
				 * inside each difference. It is REFUSED there rather than
				 * silently downgraded.
				 */
				LocatedAxis,

				/**
				 * `psi_ax = psi_h( R, z )` at a point the CALLER names, by
				 * setAxisFluxPoint(), evaluated inside the element containing
				 * it. MR-2.
				 *
				 * **IT EXISTS FOR A CONFIGURATION WITH NO MAGNETIC AXIS.** A
				 * mirror's `psi` rises monotonically outward from `R = 0`, so
				 * there is no interior extremum for NodalMaximum to take nor a
				 * zero of `q_h` for LocatedAxis to find. The plasma is an
				 * annulus between two flux surfaces, and each is labelled by the
				 * flux at a prescribed point -- `psi_bnd` by
				 * setBoundaryFluxPoint(), and `psi_ax`, the inner label, by
				 * this. "Axis" is then the name of the normalisation's `Psi = 1`
				 * end rather than a claim about the topology.
				 *
				 * **THE ROW IS setBoundaryFluxPoint()'s, REUSED.** The point is
				 * located ONCE per solve and the row is that element's potential
				 * shape functions there -- `( k+1 )( k+2 )/2` entries, exact and
				 * undifferenced -- and the corner is exactly 1. Nothing moves
				 * with the solution, so there is no root find, no warm start, no
				 * envelope term and no AxisRow choice to make; `-e_j` is the
				 * special case where the point is a node.
				 *
				 * **AND THE ROW IS LIVE FROM ITERATION 0**, as psi_bnd's
				 * prescribed row always was. LocatedAxis's is EMPTY there --
				 * the cold reference finds no axis on a zero field, so its first
				 * step is the decoupled `psi_ax <- psi_h( x* )` -- and
				 * solveWithNormalisation() records that as a branch-selection
				 * accident it has declined to repair. A prescribed point has
				 * nothing to locate and so nothing for the accident to happen
				 * to.
				 *
				 * **WHAT IT DOES NOT DO IS CHECK THAT THE POINT IS AN AXIS.**
				 * axisWasLocated() is false under it, whatever the field holds,
				 * and axisR() and axisZ() report the prescribed point because
				 * that is where `psi_ax` was attained. On a tokamak a point that
				 * is not the O-point gives a DIFFERENT equilibrium, normalised
				 * by a flux below the axis's, and that is the caller's choice to
				 * make. CriticalPointFinder::checkAxis() finding no interior
				 * extremum is a WARNING on this path and must stay one.
				 *
				 * Choosing it without a point is REFUSED rather than defaulted:
				 * see setAxisConstraint().
				 */
				PrescribedPoint
			};

			/**
			 * HOW THE ELEMENT-LOCAL BLOCKS ARE FACTORED -- a fourth axis, and
			 * independent of the three above. The flux mass `A` and the
			 * potential block `D` are factored one element at a time and each
			 * factorisation is independent of every other, which is what static
			 * condensation IS; these modes differ only in how that loop is
			 * written, not in what it computes.
			 */
			enum class LocalFactorMode
			{
				/// One `LUFactors` per element, in element order. MFEM's
				/// default and MEQ's.
				Serial,
				/**
				 * The whole array in one `BatchedLinAlg::LUFactor()` call,
				 * which makes a device path a backend selection rather than new
				 * kernels.
				 *
				 * **THE ONE OF THE THREE BATCHED MODES WITH A MEASURED HOST
				 * WIN, AND IT IS ORDER DEPENDENT.** Upstream's in-situ figure
				 * is **10-12% faster at order 2 and 24% slower at order 6**;
				 * the local solve on its own is 0.69 to 1.04x, slower at large
				 * blocks, because it streams the blocked arrays where the
				 * per-element route keeps one element's vectors in cache. MEQ's
				 * machine cases run at `k = 2`.
				 *
				 * It needs every element's `A` and `D` block to be the same
				 * size. batchedLocalFactorTaken() answers whether it was used
				 * and batchedLocalSolveTaken() whether the local SOLVES were
				 * batched too, which additionally needs a stored Schur
				 * complement.
				 */
				Batched
			};

			/// Choose it. LocalFactorMode::Serial is the default, which is
			/// MFEM's, so a caller that says nothing gets what it always got.
			void setLocalFactorMode( LocalFactorMode choice );

			/// The value setLocalFactorMode() last set.
			LocalFactorMode localFactorMode() const;

			/**
			 * HOW THE ELEMENT BLOCKS REACH THE GLOBAL TRACE MATRIX -- a fifth
			 * axis, and the only one of the five that is **not bit exact**.
			 */
			enum class TraceAssemblyMode
			{
				/// `ScatterElementH()` per element into an unfinalized
				/// `SparseMatrix`, then `Finalize()`. MFEM's default, and MEQ's
				/// until it was measured; see Batched below for why it is not
				/// any more.
				Serial,
				/**
				 * The CSR built from the mesh connectivity ONCE and refilled by
				 * a kernel per linearisation, instead of a linked-list matrix
				 * rebuilt from scratch every time.
				 *
				 * **IT DOES NOT GIVE THE SAME MATRIX OBJECT, AND THAT IS A REAL
				 * DIFFERENCE RATHER THAN A CAVEAT.** The two agree on the
				 * pattern and on every value to the bit, but a row's columns
				 * come out in a different ORDER, so `SparseMatrix::Mult()`
				 * reassociates and the trace solve differs in its last bits.
				 * Serial's order cannot be reproduced: it is the reverse of
				 * insertion order, and `AddSubMatrix( skip_zeros )` declines to
				 * insert an element's exact zeros -- so which element first
				 * touches a column decides that column's position, and the
				 * order is a function of the VALUES.
				 *
				 * So this is the one mode here a bit-exactness assertion will
				 * not survive. What it buys is the sparse third of
				 * `ComputeH()`, which `Serial` leaves with no device path at
				 * all and which on a host rebuilds a linked-list matrix every
				 * linearisation.
				 *
				 * **AND IT IS THE DEFAULT FOR A FILE, WHICH IT WAS NOT WHEN THIS
				 * MODE WAS WRITTEN.** It was opt-in on the bit-exactness
				 * argument alone, before anything had been timed. Measured on
				 * the DIII-D free-boundary machine case at `OMP = MKL = 8`,
				 * eight cells of the
				 * ( AssemblyMode x LocalFactorMode x TraceAssemblyMode ) cross,
				 * interleaved by round: **7 to 9 per cent off the solve, in
				 * every round, on the only axis of the three that pays** --
				 * LocalFactorMode is neutral and AssemblyMode::Batched is a 15
				 * to 27 per cent LOSS. MEASUREMENTS.md M-99.
				 *
				 * **IT IS THE MEMBER DEFAULT TOO, AND THE SOLVE THAT ONCE
				 * STOOD IN THE WAY OF THAT WAS THE CONTROL RATHER THAN THE
				 * EQUILIBRIUM.** Turning this on for callers who construct a
				 * solver directly made `theDriverReachesTheExteriorCoupling`
				 * throw "the non-linear iteration did not converge", and the
				 * natural reading -- that the batched matrix is delicate on a
				 * bordered free-boundary solve -- is wrong. Swept over
				 * ( n = 24, 32, 40 ) x ( degree 2, 3 ) x ( serial, batched ),
				 * the COUPLED arm converges in 8 or 9 Newton steps in all
				 * twelve cells and agrees between the two trace modes to every
				 * printed digit. What fails is the case's CONTROL, the same
				 * problem with the coupling removed, which is a zero datum on
				 * an artificial boundary and so is not an equilibrium at all:
				 * its psi_ax changes SIGN with the mesh at degree 2. The
				 * fixture moved to a resolution where the control is well posed
				 * and both defaults are now `batched`. MEASUREMENTS.md M-99.
				 *
				 * It reaches NPC problems and not the reduced route.
				 * batchedTraceAssemblyTaken() answers whether it was used.
				 */
				Batched
			};

			/// Choose it. **Batched is the default here and in a file alike**
			/// -- see TraceAssemblyMode::Batched for what it is worth and for
			/// the control solve that briefly made the two defaults differ.
			void setTraceAssemblyMode( TraceAssemblyMode choice );

			/// The value setTraceAssemblyMode() last set.
			TraceAssemblyMode traceAssemblyMode() const;

			/**
			 * **ONE REFINEMENT PASS ON THE ELEMENT-LOCAL RECOVERY AND ON THE
			 * RECONSTRUCTION, ON BY DEFAULT IN BOTH PRECISIONS, AND NOT A KEY.**
			 * Upstream's `MixedSystemHybridization::SetLocalRefinement()`, applied
			 * in formSystem() before every `FormLinearSystem()`, which is when
			 * the recovery's copies of `A` and `D` are taken.
			 *
			 * MFEM's block-Schur `MultInv()` is not backward stable on the HDG
			 * local system (11-33 eps at the median element), so in single the
			 * recovered `psi_h` carried 200-440x the trace's noise, and
			 * `Reconstruct()` formed its local load in real_t, which set a
			 * floor of 5.5e-7 on `psi*` (MEASUREMENTS.md M-371, M-379 to
			 * M-381). The pass forms the local residual in double on the
			 * blocks as assembled and solves once more on the held factors;
			 * the reconstruction forms its load in double and refines against
			 * it. Both run on the per-element and the batched (device) routes.
			 *
			 * **WHAT IT DOES NOT REACH**: upstream refines the LINEAR recovery
			 * (`ComputeSolution()` on a problem with no non-linear integrator)
			 * and every reconstruction. The NPC route -- every Newton solve
			 * here, the bordered one, the retained linearisation and its
			 * back-solves -- is not refined; there the fields are Newton state,
			 * and Newton's last steps refine them. M-387 measures both.
			 *
			 * Off is upstream's route bit for bit. It is a setter for the
			 * instruments that compare the two (`RecoveryPrecision`,
			 * `ExtractionNoise`), and takes effect at the next solve, the
			 * reconstruction included.
			 */
			void setLocalRefinement( bool on );

			/// The value setLocalRefinement() last set; true by default.
			bool localRefinement() const;

			/**
			 * WHETHER EACH BATCHED PATH WAS ACTUALLY TAKEN, which is a much
			 * narrower question than whether it was asked for -- every one of
			 * them falls back silently, and MFEM's own documentation says to
			 * ASK rather than infer it from a timing, because the run-to-run
			 * scatter is wider than what the modes cost.
			 *
			 * Valid after prepare(); false before there is a hybridization to
			 * put the question to.
			 */
			/** @brief Whether the flux mass is factored ONCE and reused, which
			 * is MFEM's `LocalOpType::PotNL` regime named by what a caller can
			 * observe.
			 *
			 * **ASKED RATHER THAN ASSUMED, FOR THE SAME REASON THE BATCHED
			 * PREDICATES ARE.** It holds when nothing makes the flux row
			 * non-linear, and MEQ believes it does -- an L2 flux space, the
			 * non-linearity on the potential mass, and face constraints that
			 * take the LINEAR `c_bfi_p` route. But `lop_type` DEFAULTS to
			 * `FullNL` and is inferred at Finalize() from what was installed,
			 * so an integrator added on the wrong form silently costs the
			 * general path -- measured by upstream at 5-7% of a Newton step at
			 * order 2 and **20-26% at order 3** -- with no diagnostic and no
			 * change of answer.
			 *
			 * It is also the gate on the CONDENSATION CACHE, so a false here
			 * costs both at once. Valid after prepare(). */
			bool fluxMassIsPrefactored() const;

			/** @brief Whether the state-independent half of the condensation --
			 * `A^-1 B^T`, `B A^-1 B^T`, `A^-1 C^T` and the rest -- is kept
			 * across the Newton loop instead of rebuilt at every gradient.
			 *
			 * Upstream sizes it against MEQ's own M-80: `ComputeH()` is 68-73%
			 * of the gradient leg, the cache is 1.85x on it at order 2, and
			 * that is **about 11% of a whole solve** at MEQ's `k = 2`. It costs
			 * `na*nd + nf*nc*(na + 2*nd) + nf^2*nc^2` reals an element.
			 *
			 * Valid after prepare(). */
			bool condensationCacheTaken() const;

			/**
			 * Whether upstream's caller-integrand batched local residual and
			 * gradient apply to THIS problem, asked of the library rather than
			 * inferred.
			 *
			 * **ASK AFTER A SOLVE, NOT BEFORE.** Upstream's own doxygen says
			 * so for the gradient: `D` is allocated on first use, so asking
			 * early reports the question rather than the answer.
			 *
			 * **AND `sourceRuleIsExplicit()` IS WHY, WHEN THE ANSWER IS NO.**
			 * `CanBatchNonlinearResidual()` requires the integrator to carry an
			 * explicit `IntegrationRule`, because the kernel must quadrature
			 * exactly as `AssembleElementVector()` does or the two routes
			 * differ by an amount no test states. `meq::SourceIntegrator`
			 * chooses its rule PER ELEMENT from the element and its
			 * transformation -- `2k + tr.OrderW() + extra` -- so it leaves
			 * `GetIntRule()` null and is refused. That is a fact about MEQ and
			 * not about the library, which is why it is reported separately:
			 * a bare `no` would send a reader to upstream's predicate list.
			 */
			/// @{
			bool batchedNonlinearResidualTaken() const;
			bool batchedNonlinearGradientTaken() const;
			bool sourceRuleIsExplicit() const;

			/// Whether the NPC operator carrying MEQ's own device integrand was
			/// constructed. **A route that falls back silently is one nobody
			/// measures** -- upstream's stated reason for making their
			/// predicates public, and it applies to MEQ's half the same way.
			bool deviceIntegrandTaken() const;

			/// Whether that operator hands upstream's seam setTauFollowsReaction()'s
			/// face stabilisation (DeviceFaceTauInputs), so that the two
			/// predicates above are asked with the live face constraint
			/// admitted. False without the following tau.
			bool faceTauSeamInUse() const;

			/**
			 * Whether the bordered fill's row contractions ran on the device.
			 *
			 * **FALSE ON EVERY HOST BUILD, TRUE ON THE BORDERED PATH UNDER A
			 * DEVICE.** Every border row against `y` and every backsolved
			 * column in one launch, bit-identical to the host `rowDot()`; it
			 * is taken whenever the columns arrive device-valid, which
			 * `flush()` arranges for any border of more than one row. The
			 * one-row border contracts on the host. Reported rather than
			 * inferred for the reason every other route predicate here is:
			 * *a route that falls back silently is one nobody measures.*
			 * [M-238](../MEASUREMENTS.md).
			 */
			bool borderDotsRanOnDevice() const;

			/// @copydoc axisDeviceTaken
			long axisRoutesTakenOnDevice() const;
			/// @copydoc axisDeviceTaken
			long axisRoutesDeclinedOnDevice() const;

			/**
			 * How many of the ITERATE's other host readers took a device route
			 * and how many declined -- the plasma loops, the transmission and
			 * `psi_bnd` rows, the copies. meq::DevicePlasmaLoops.
			 *
			 * **ZERO AND ZERO ON EVERY SHIPPED CASE TODAY**, and that is the
			 * gate working rather than the routes missing: they are asked only
			 * when the vector they read is device-valid and host-invalid, which
			 * nothing yet arranges -- `MEQ_AXIS_DEVICE=force` is how they are
			 * exercised before something does. A decline is a route that was
			 * asked and refused, and reads as a host loop paying for it.
			 */
			long iterateRoutesTakenOnDevice() const;
			/// @copydoc iterateRoutesTakenOnDevice
			long iterateRoutesDeclinedOnDevice() const;
			/// @}

			bool batchedPotFaceAssemblyTaken() const;
			/// Whether the constraint block C came from upstream's batched
			/// kernel: its own predicate, asked of the hybridization.
			bool batchedConstraintAssemblyTaken() const;
			/// Whether both halves of the reconstruction take upstream's
			/// batched routes. False before postProcess(), since the call
			/// builds the enriched spaces the predicate is asked of.
			bool batchedReconstructionTaken() const;
			/// Whether upstream's batched face routes weigh the HDG face term
			/// on the DEVICE -- the stabilization's rule and the face
			/// geometry in a kernel -- rather than per point on the host:
			/// mfem::HDGFaceWeightsOnDevice(), asked of the interior face
			/// integrator. False before the forms are built.
			bool faceWeightsOnDevice() const;
			/// The mesh's coordinates as a field: the geometry every device
			/// route of MEQ's reads, and R. Non-const for the same reason
			/// meq::CoordinateField::field() is; it caches, it never writes
			/// the mesh.
			CoordinateField &coordinateField() const;
			/// Whether upstream's batched element mass weighs the flux mass on
			/// the device, R included: mfem::HDGElementMassOnDevice(). False
			/// before the forms are built.
			bool fluxMassWeightsOnDevice() const;
			bool batchedLocalFactorTaken() const;
			bool batchedLocalSolveTaken() const;

			/**
			 * Whether the NPC traversal's own loops ran as kernels.
			 *
			 * Upstream's `CanBatchNPCTraversal()`, which puts `NPCReduce()`
			 * and `NPCRecover()` -- both legs and both overloads -- entirely
			 * on the device: the column gather, `MultInvBatched()` over all K
			 * columns in one call, the face products and the scatter. **It is
			 * the half of DEVICE-PLAN item 2 MEQ never had**, and
			 * `CanBatchLocalSolve()` reading yes is true only of the SINGLE-column overloads while
			 * MEQ's bordered step takes the blocked ones.
			 *
			 * **Ask it after a solve.** It reads local block storage that does
			 * not exist at full size until the first `NPCGradient()`.
			 */
			bool batchedNpcTraversalTaken() const;
			bool batchedTraceAssemblyTaken() const;

			/// Choose it. AxisConstraint::LocatedAxis is the default.
			///
			/// AxisConstraint::NodalMaximum is kept as the CONTROL rather than as
			/// a fallback -- every number in this tree published before
			/// 2026-09-07 was measured with it, so a table that moves is a
			/// statement about the definition rather than about the solver, and
			/// there has to be a way to take both readings on one problem.
			///
			/// @throws std::logic_error for AxisConstraint::PrescribedPoint when
			///         setAxisFluxPoint() has not named a point. There is no
			///         point to default to -- the symmetry axis carries
			///         `psi = 0` and the domain's centre is nobody's plasma --
			///         and a default would decide which equilibrium is reported.
			void setAxisConstraint( AxisConstraint choice );

			/**
			 * PIN `psi_ax` AT A PRESCRIBED POINT -- AxisConstraint::
			 * PrescribedPoint, which this also SELECTS. MR-2.
			 *
			 * setBoundaryFluxPoint()'s twin for the other label: the constraint
			 * is `psi_ax = psi_h( R, z )` inside the element containing the
			 * point, the row is that element's potential shape functions there,
			 * and the corner is exactly 1. See the enumerator for why it exists
			 * and what it does not claim.
			 *
			 * **SELECTING THE MODE IS PART OF THE CALL**, on
			 * setLimiterSurface()'s precedent: a point for `psi_ax` has no
			 * meaning under either other mode, so naming one and leaving the
			 * constraint where it was would be a call that silently did nothing.
			 * setAxisConstraint() can switch away afterwards and back again --
			 * the point is kept -- which is what lets one solver take both
			 * readings of one problem.
			 *
			 * **THE POINT IS LOCATED HERE AS WELL AS PER SOLVE.** Here, so that
			 * a point outside the mesh costs milliseconds rather than a prepared
			 * solve; per solve, because an adaptive cycle refines the mesh under
			 * a solver that keeps its settings, and an element index taken now
			 * names a different element after a refinement without throwing.
			 *
			 * **NPC ONLY**, for setBoundaryFluxPoint()'s reason -- the row is a
			 * covector on the POTENTIAL -- and NPC is the only ordering, so
			 * there is nothing to refuse.
			 *
			 * Inert without a NormalisedSource: `psi_ax` is then not an unknown
			 * and there is no row for the point to build.
			 *
			 * @throws std::invalid_argument if the point is not finite, or `R`
			 *         is not strictly positive -- `psi` vanishes on the symmetry
			 *         axis, so a label there is zero by construction.
			 * @throws std::runtime_error if no element of the mesh contains the
			 *         point, exactly as setBoundaryFluxPoint()'s solve does. The
			 *         solver is left as it was.
			 */
			void setAxisFluxPoint( double radius, double z );

			/**
			 * WHERE A LABEL AT A PRESCRIBED POINT IS READ FROM. LabelReading::Potential,
			 * the default, is psi_h at the point: k+1, with a constant that moves
			 * with where the point falls in its element. LabelReading::PostProcessed
			 * is psi*, at k+2, by defect correction over passes: each pass's
			 * label rows carry the constant ( psi* - psi_h )( x ) of the last, and
			 * solve() stops when it no longer moves, so the bordered Newton within
			 * a pass is exactly the one it always was.
			 *
			 * WHY IT EXISTS. A label only reported is fine at k+1. A label the
			 * OPERATOR reads -- setAnisotropy()'s Argument::NormalisedFlux, and any
			 * profile written in Psi -- carries that error into the solution, and
			 * psi* at k+2 cannot beat its own operator. ANISOTROPY-PLAN.md AN-2b
			 * measured psi* at 2.92, 0.63 and 2.91 for a design 3.
			 *
			 * Applies to setAxisFluxPoint() under AxisConstraint::PrescribedPoint,
			 * to the axis under AxisConstraint::LocatedAxis and to
			 * setBoundaryFluxPoint(); solve() refuses it with none of them, and
			 * refuses the located axis beside setContinuousAxis(), whose label
			 * is psi~_h and not psi_h. At the located axis the point is each
			 * pass's own zero of q_h, and the correction is read in the element
			 * and at the reference coordinates the label is read from: a root
			 * of a discontinuous q_h may lie a little outside its element, and
			 * psi_h's jump across a face is O( h^(k+1) ), so the same
			 * correction read in the element containing the point is not psi*
			 * at the label's point. Each pass ends with postProcess(), so the
			 * answer comes back post-processed. Resets the corrections.
			 */
			enum class LabelReading
			{
				Potential,
				PostProcessed
			};
			void setLabelReading( LabelReading choice );
			LabelReading labelReading() const;

			/// The passes the last solve() made under LabelReading::PostProcessed:
			/// 2 or more, since the first carries no correction, unless the
			/// first pass's correction is already under the tolerance, as at
			/// k = 5 on the shipped machines (MEASUREMENTS.md M-623); zero
			/// under Potential.
			int labelReadingPasses() const;

			/// The defect corrections ( psi* - psi_h ) at the axis and boundary
			/// label points that the last pass solved with. Zero under
			/// LabelReading::Potential.
			double axisLabelCorrection() const;
			double boundaryLabelCorrection() const;

			/// The value setAxisConstraint() last set.
			AxisConstraint axisConstraint() const;

			/// HOW `psi_bnd` IS PINNED AT THE LIMITER CONTACT.
			enum class LimiterConstraint
			{
				/**
				 * `psi_bnd = psi_h( R, z )` at the point ASKED FOR, evaluated
				 * inside the element containing it. The DEFAULT.
				 *
				 * The row is that element's potential shape functions at the
				 * point -- `( k+1 )( k+2 )/2` entries, exact and undifferenced --
				 * and the corner is exactly 1. It needs no envelope argument at
				 * all, unlike AxisConstraint::LocatedAxis: a prescribed limiter
				 * contact does not move with the solution, so there is no
				 * position term to vanish.
				 */
				ExactPoint,

				/**
				 * `psi_bnd = psi_h` at the NEAREST POTENTIAL DOF to the point
				 * asked for. What MEQ did until 2026-09-07, kept as the CONTROL.
				 *
				 * **IT IS NOT AN `O( h^{k+1} )` APPROXIMATION OF ExactPoint, IT
				 * IS AN `O( h )` ONE**, and that is what makes it worth a choice
				 * rather than a footnote: the dof is up to half a dof spacing
				 * from the point, and `psi` there differs by
				 * `dist * |grad psi|` however high the degree. Measured on
				 * `examples/limited-tokamak.toml`, sweeping the requested
				 * limiter `R` at fixed everything else, the whole solve is
				 * **bit-identical** over `R` in `[ 1.3250, 1.3500 ]` -- a
				 * plateau **0.025 m** wide, 7% of the minor radius -- and jumps
				 * by 5% in `psi_ax` and 11% in `psi_bnd` at each end of it. The
				 * constraint is a staircase in the requested point.
				 *
				 * **AND IT IS WHY THAT FIXTURE APPEARED TO CONVERGE.** Its
				 * limiter sits within 1e-4 of a dof by luck, so uniform
				 * refinement reproduced `psi_bnd` to 5e-05 relative and `psi_ax`
				 * converged at order 2.9. Move the contact 0.6 m round the same
				 * limiter circle -- to where the 513^2 reference puts it -- and
				 * the same ladder scatters by **1.7%** instead of converging,
				 * because the nearest dof moves with the mesh.
				 */
				NearestDof,

				/**
				 * `psi_bnd = max psi_h` over the limiter POLYGON, with the
				 * contact FOUND rather than prescribed. Set by
				 * setLimiterSurface(), which supplies the polygon; the two
				 * enumerators above take a point from setBoundaryFluxPoint()
				 * instead and are the controls for this one.
				 *
				 * **THIS IS THE PHYSICAL CONSTRAINT AND THE OTHER TWO ARE
				 * APPROXIMATIONS OF IT.** A limiter is a material surface; the
				 * plasma edge is the flux surface that touches it, so `psi_bnd`
				 * is a maximum over a CURVE and the contact is an output of the
				 * solve. Prescribing the point instead means being told the
				 * answer, and CLAUDE_FB.md, *FB-6 is beaten*, measures what
				 * that costs when the teller is another code's grid: the 513^2
				 * `freegs4e` reference puts its contact 0.6 m round the same
				 * limiter circle from where its own 129^2 run puts it, because
				 * a contact read off a grid is a maximum over CELLS.
				 *
				 * **THE ROW IS AGAIN JUST THE SHAPE FUNCTIONS, AND IT IS THE
				 * ENVELOPE THEOREM A SECOND TIME.** `x*` now moves with the
				 * solution, so the chain rule gives
				 * `dpsi/dlambda = partial psi/partial lambda + grad psi . d( x* )/dlambda`
				 * -- and the second term vanishes for BOTH kinds of contact a
				 * polygon admits. On the interior of an edge `x*` is a maximum
				 * of the restriction, so the TANGENTIAL derivative is zero
				 * while `d( x* )/dlambda` is tangential. At a vertex `x*` does not
				 * move at all while it stays the argmax. So no sensitivity of
				 * the contact is needed, exactly as AxisConstraint::LocatedAxis
				 * needs none of the root find -- and unlike the axis, which
				 * relies on `grad psi = 0` outright, this one is a statement
				 * about the tangential component alone.
				 *
				 * **WHAT IS NOT SMOOTH IS THE ARGMAX CHANGING FACE**, where
				 * `psi_bnd( lambda )` has a kink of the face jump's own size,
				 * `O( h^{k+1} )`. That is the same character as the axis
				 * argmax hopping between elements and is not a new hazard.
				 */
				LocatedContact
			};

			/// Choose it. LimiterConstraint::ExactPoint is the default.
			void setLimiterConstraint( LimiterConstraint choice );

			/// The value setLimiterConstraint() last set.
			LimiterConstraint limiterConstraint() const;

			/// Where `psi_ax` was attained on the last solve, and whether it was
			/// a located axis or the fallback. Valid after solve().
			///
			/// `locatedAxis` is FALSE when AxisConstraint::NodalMaximum was asked
			/// for, and also when LocatedAxis was asked for and no O-point could
			/// be reached -- the annulus branch, where there is no closed surface
			/// to be an axis of. The two are distinguished by axisConstraint().
			///
			/// Under AxisConstraint::PrescribedPoint it is FALSE -- nothing was
			/// located -- and axisR() and axisZ() report the prescribed point,
			/// since that is where `psi_ax` was attained.
			bool axisWasLocated() const;
			double axisR() const;
			double axisZ() const;

			/**
			 * LOCATE THE AXIS ON THE CONTINUOUS PAIR -- off by default.
			 *
			 * Under AxisConstraint::LocatedAxis the axis is a root of q_h,
			 * which jumps across faces: where the axis sits near one each
			 * neighbouring element's root is an axis and the constraint can
			 * close on either (MEASUREMENTS.md M-414). With this set it is
			 * the root of q~_h + q_c and psi_ax = psi~_h + psi_c there, ( psi~_h,
			 * q~_h ) the moment interpolant of the solve's own fields
			 * (stateInterpolant()), which is one point: in solve(), its row
			 * (the pull-back through the interpolant's transpose, envelope
			 * half from the first located step), linearise(),
			 * meq::solvedAxis(), the driver's axis check and the q-driven
			 * tangent's ray origin. Not the default because, measured, it
			 * makes the bordered Newton fail on suites the q_h root closes:
			 * CLAUDE_HDGGS.md, *The located axis on the continuous pair*, and
			 * MEASUREMENTS.md M-416 to M-418. Reactive and diagnostic, not
			 * a performance key; set before solve().
			 */
			void setContinuousAxis( bool wanted );
			bool continuousAxis() const;

			/**
			 * THE FIELD THE LOCATED AXIS IS A ROOT OF: q~_h, the moment
			 * interpolant of the solved state's q_h, continuous across faces,
			 * copied element-wise into flux()'s space and in MEQ's sign, as
			 * flux() is. Its root, plus the conductors' q_c, is the point
			 * AxisConstraint::LocatedAxis constrains psi_ax at, so a
			 * CriticalPointFinder over this and potential() finds the solve's
			 * own axis under setContinuousAxis() (meq::solvedAxis(), the
			 * driver's checkAxis()).
			 * CLAUDE_HDGGS.md, *The located axis is a root of the continuous
			 * pair*. Computed from the current state on each call.
			 */
			std::unique_ptr<mfem::GridFunction> continuousAxisFlux() const;

			/// The moment interpolant of the solve's own fields, ( psi~_h,
			/// q~_h ) from the unknown, its quadratures done once per set of
			/// spaces (meq::StateInterpolant): what a caller differentiating
			/// the located axis applies to a tangent.
			StateInterpolant const &stateInterpolant() const;

			/**
			 * psi_ax's constraint at a root of the continuous pair, x* the
			 * point @a ip of @a element of @a continuous ( stateInterpolant()'s
			 * output ): @a value is psi~_h( x* ) + psi_c( x* ), and the row
			 * dG/du of G = psi_ax - that, pulled back onto the unknown, in two
			 * halves -- the value's, -dpsi~_h( x* )/du, on potential and trace
			 * entries, and the envelope's, grad psi . d( x* )/du, on flux entries,
			 * left empty unless @a envelope is set and grad( q~_h + q_c ) is
			 * invertible there. @a device gathers the point's values on the
			 * device.
			 */
			void continuousAxisRow( mfem::Vector const &continuous, int element,
			                        mfem::IntegrationPoint const &ip, double radius, double z,
			                        bool envelope, bool device, double &value,
			                        std::vector<int> &valueIndex, std::vector<double> &valueWeight,
			                        std::vector<int> &envelopeIndex,
			                        std::vector<double> &envelopeWeight ) const;

			/// How the bordered Newton obtains its column `dR/ds`.
			enum class BorderColumn
			{
				/// Assembled from the source's own `dF/ds`, when it has one.
				/// Falls back to Differenced otherwise, so this is always safe.
				Analytic,
				/// A central difference of two full residual evaluations. What
				/// MEQ always did, kept so the two can be measured against each
				/// other -- and the only route under the condensation, whose
				/// residual is the reduced trace one rather than this assembly.
				/// It covers the bordered midplane gauge's knots too, so a
				/// face term setTauFollowsReaction() adds to their columns has
				/// a control.
				Differenced
			};

			/**
			 * Choose it. The default is Analytic.
			 *
			 * IT IS NOT A PERFORMANCE KNOB, and the difference is largest
			 * exactly where it matters most. A differenced column costs two
			 * residual evaluations and so does the analytic one's fallback, so
			 * there is no speed in it. What there is:
			 *
			 *   - a differenced column FLOORS the iteration at the difference's
			 *     own accuracy, measured at about 3e-09 on a coupled half-disc
			 *     solve, where the residual then sits for as many iterations as
			 *     it is given;
			 *   - and with setPlasmaSupport() on it is worse than a floor,
			 *     because perturbing the normalisation MOVES THE PLASMA EDGE and
			 *     the two evaluations then have different supports.
			 *
			 * Differenced is kept because a control that can be switched off is
			 * how this project tells a repair from a coincidence.
			 */
			void setBorderColumn( BorderColumn choice );

			/**
			 * THE DIFFERENCED CONTROL'S STEPS, as multiples of their derived
			 * values: @a labelScale of the labels' (1e-5 of the value in
			 * double, 8e-3 in single) and @a knotScale of the gauge knots'
			 * (1e-6 and 1e-4 of the radius). One and one, the default, is the
			 * control as it ships. What measures the control's own difference
			 * error: its answer moved with its steps, as a ladder moves a
			 * difference (RotatingMirror's case 5b). Read only under
			 * BorderColumn::Differenced.
			 *
			 * @throws std::invalid_argument for a scale that is not positive
			 *         and finite.
			 */
			void setDifferencedColumnSteps( double labelScale, double knotScale );

			/// Which coupling solve() will use.
			Normalisation normalisationCoupling() const;

			/// True once setSource( NormalisedSource &, double ) has been called:
			/// psi_ax is an unknown and solve() runs the bordered Newton.
			bool normalisationIsUnknown() const;

			/// psi on the magnetic axis: the guess before solve(), the converged
			/// value after it. Zero unless normalisationIsUnknown().
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS THE PHYSICAL QUANTITY**, a
			/// value of `psi_c + psi_p` and not of the solved remainder
			/// `psi_p`: the critical-point search, the limiter and the X-point
			/// all read the total (CS-4), which is what lets a normalised
			/// source, whose whole job is to divide by these, run under the
			/// split. Exactly unchanged with no conductor field set.
			double psiAxis() const;

			/// The constraint residual psi_ax - max psi_h at the end of the last
			/// solve. It is the half of the augmented residual that says whether
			/// the normalisation is self consistent, and it is worth reporting
			/// separately from the trace residual because the two have different
			/// units. Zero unless normalisationIsUnknown().
			double normalisationResidual() const;

			/**
			 * WHETHER THE CONFINED SOURCE IS THE LEVEL SET OR THE CONNECTED
			 * PLASMA: stage XP-1; docs/free_boundary.rst, *The plasma support*.
			 *
			 * meq::NormalisedSource::setPlasmaSupport() switches F off wherever
			 * `Psi <= 0`, and that test is POINTWISE -- it has no connectivity
			 * in it, so what it selects is a level set and not a plasma. It is
			 * wrong in a known direction for a DIVERTED plasma,
			 * where the private flux region carries `Psi > 0` and gets a second
			 * current channel nobody asked for; MEASURED, it is wrong on
			 * ordinary LIMITER cases too, because a level of a field that is not
			 * monotone in radius cuts the domain into as many lobes as it likes.
			 * tests/convergence/FreeBoundaryCoupling.cpp's own half-disc, with
			 * no X-point anywhere, already converges to a `{ psi > psi_bnd }`
			 * with more than one component.
			 *
			 * Component is the default, because a connected plasma is what
			 * `ConfineToPlasma` MEANS. Pointwise is kept as the CONTROL, in the
			 * manner of Normalisation::Decoupled and ResidualEstimator's
			 * TraceComparison::Literal: a measurement of what the fill buys
			 * needs the configuration it replaces, and a measurement that cannot
			 * distinguish "the fix worked" from "there was nothing to fix" is
			 * not a measurement.
			 *
			 * **INERT UNLESS setPlasmaSupport() IS ON.** With the support off
			 * the domain IS the plasma and there is nothing to disconnect, so no
			 * mask is built and every existing solve is bit-unchanged.
			 *
			 * **AND OFF, WHATEVER IS CHOSEN HERE, UNDER
			 * meq::PlasmaSupportShape::Box** -- a mirror's support, bounded in
			 * `Psi` on both sides and in `|z|`, which is pointwise by
			 * construction and has no magnetic axis to seed a fill from.
			 * plasmaComponentWanted() is the branch.
			 */
			enum class PlasmaConnectivity
			{
				/// The pointwise test alone: `{ Psi > 0 }`, whatever its
				/// topology. The control, and what MEQ did before 2026-09-07.
				Pointwise,
				/// A face-neighbour flood fill over the elements carrying
				/// `Psi > 0`, seeded at the element holding psi_ax. The default.
				Component
			};

			/// Choose it. PlasmaConnectivity::Component is the default.
			void setPlasmaConnectivity( PlasmaConnectivity choice );

			/// Which one the next solve will use.
			PlasmaConnectivity plasmaConnectivity() const;

			/**
			 * Recompute the plasma's connected component from @a state.
			 *
			 * Called by solve() before every residual and every Jacobian
			 * assembly, so a caller normally never needs it; it is public
			 * because the MEASUREMENT of what the fill costs Newton has to drive
			 * it at a state of its own choosing, and because reporting on a
			 * converged answer means refreshing at that answer.
			 *
			 * @param state the full ( flux, potential, trace ) block vector on
			 *        this solver's offsets -- the NPC unknown -- or the
			 *        potential block alone, which is what the condensation path
			 *        has.
			 *
			 * Fills nothing unless a NormalisedSource is set, its plasma support
			 * is on and meq::PlasmaSupportShape::OneSided, and
			 * PlasmaConnectivity::Component is chosen. Where any of those fails
			 * a mask left by an earlier fill is cleared, so holds() is the
			 * constant true again apart from setPlasmaExclusion().
			 *
			 * @throws std::invalid_argument if @a state is neither of those two
			 *         sizes. A vector of the wrong length would otherwise be
			 *         read as a potential and produce a plausible mask.
			 *
			 * NOT THREAD SAFE, and it does not need to be: it runs on the master
			 * thread before the element loop rather than inside it, so the mask
			 * meq::SourceIntegrator reads under AssemblyMode::Threaded is
			 * finished being written before any thread sees it.
			 *
			 * **AND UNDER A DEVICE IT CARRIES THE NEW MASK TO THE DEVICE
			 * INTEGRAND**, whose element flags are an upload rather than a
			 * pointer. Without that the host integrand followed the moving
			 * support while the device one integrated the support as it was at
			 * the operator's last rebuild: `examples/diverted-tokamak.toml`
			 * under `--device cuda` parted from the host at the first Newton
			 * step and settled with its axis inside a coil (M-239).
			 */
			void refreshPlasmaComponent( mfem::Vector const &state );

			/**
			 * WHERE THE MAGNETIC AXIS IS, FOR THE NEXT PLASMA FILL, WHEN THE
			 * CALLER KNOWS AND THIS SOLVER DOES NOT YET.
			 *
			 * The fill is seeded at the element holding the axis the constraint
			 * last located (`plasmaSeedElement`), and a solver that has not
			 * solved has none, so its first refreshPlasmaComponent() chooses
			 * among the local maxima of Psi, the one nearest Psi = 1 -- where
			 * the normalisation puts the axis -- before the argmax a coil's
			 * O-point can win. That is a guess's own extremum, and a restart's
			 * file knows the answer's: examples/diverted-tokamak-xpoint.toml
			 * restarted from its own .nc with the argmax alone started at a
			 * field residual of 1.1e-02 and left the branch for
			 * psi_ax = -8.8e-02. MEASUREMENTS.md M-299.
			 *
			 * The seed is consumed as plasmaSeedElement is: the next evaluation
			 * of the axis constraint overwrites it, so it decides only the fill
			 * that comes before the first solve.
			 *
			 * @throws std::runtime_error, locatePotentialPoint()'s, if the point
			 *         is not in the mesh; the solver is then as it was.
			 */
			void setPlasmaAxisSeed( double radius, double z );

			/**
			 * HOW MANY TIMES THE LAST SOLVE TABULATED THE MIDPLANE GAUGE'S
			 * CROSSINGS OFF AN ITERATE: once, before the first residual, when
			 * the knots start on the starting iterate's own crossings -- see
			 * setMidplaneGaugeKnots() -- and zero when they start on
			 * setMidplaneCrossingInitial()'s table or the source reads no
			 * midplane.
			 *
			 * **THE PRECONDITION IS CHECKED THERE, AND AGAIN ON THE ANSWER.**
			 * `psi` must be monotone along `z = 0` across the support, so that
			 * each surface crosses the midplane once; a tokamak's does not, and
			 * neither does a mirror whose flux has folded.
			 * meq::tabulateMidplaneCrossing() throws, and solve() then throws
			 * with it rather than gauging on a multi-valued crossing.
			 */
			int midplaneGaugeRefreshes() const;

			/**
			 * THE TOTAL FIELD ALONG `z = 0` AT THE SOLUTION, as the midplane
			 * gauge reads it at every iterate: `dpsi/dR` as `R q_R` plus psi_c's
			 * own, and `psi` as the INTEGRAL of that slope from the midplane's
			 * first point, anchored on `psi_h` there -- not `psi_h` read
			 * pointwise, which is discontinuous between elements by more than
			 * the plasma's own flux on a coarse mesh (see midplaneFieldOf()).
			 * Valid after solve(), for as
			 * long as this solver and its solution are unchanged; it reads them
			 * by reference.
			 *
			 * PUBLIC SO THAT AN ANSWER'S CROSSINGS CAN BE TABULATED, with
			 * meq::tabulateMidplaneCrossing(), whatever gauge the answer was
			 * solved in -- which is what transferring a fixed-radius problem to
			 * the midplane gauge needs.
			 *
			 * @param rMin, rMax  set to the radii along `z = 0` the mesh spans.
			 */
			MidplaneField midplaneField( double &rMin, double &rMax );

			/**
			 * THE VACUUM ALONG `z = 0`: midplaneField()'s reading of a ZERO
			 * remainder, which is `psi_c` along the midplane and its radial
			 * derivative EXACTLY -- the `R q_R` integral of nothing, anchored
			 * on nothing -- with @a psiAxis and @a psiBoundary set to `psi_c`
			 * at the two label points, which is what the label rows read on
			 * that state. Independent of the mesh and of the starting guess.
			 *
			 * **THE VACUUM IS THE CONDUCTORS' OWN FIELD ONLY UNDER THE SPLIT**,
			 * and only with homogeneous data for the remainder -- every
			 * conductor subtracted, so the remainder's vacuum problem has the
			 * zero solution. That is the mirror's configuration, and what
			 * `[source] Gauge = "vacuum-midplane"` is refused without.
			 *
			 * @throws std::logic_error without setConductorField(), or unless
			 *         both labels are prescribed points --
			 *         AxisConstraint::PrescribedPoint and
			 *         setBoundaryFluxPoint() -- which is the box's pairing.
			 */
			MidplaneField vacuumMidplaneField( double &rMin, double &rMax,
			                                   double &psiAxis, double &psiBoundary );

			/**
			 * THE FIXED-CURVE GAUGE'S CURVE, FROM THE VACUUM, ONCE: hands a
			 * source that readsVacuumMidplane() the field vacuumMidplaneField()
			 * gives, so that it tabulates `R_g( Psi )` and checks the box's
			 * precondition on it. A no-op for any other source, and for one
			 * that already has its curve -- so it is never refreshed, not per
			 * iteration and not per adaptive cycle.
			 * docs/rotation.rst, The vacuum-midplane gauge;
			 * [M-281](MEASUREMENTS.md#m-281).
			 *
			 * solve() calls it before its first residual; it is public so that
			 * a driver can call it first and report a refused profile set as
			 * the configuration error it is, rather than as a failed solve.
			 *
			 * @throws std::invalid_argument if the source refuses the profiles
			 *         on the curve -- `F` not vanishing at a label.
			 * @throws std::logic_error as vacuumMidplaneField() does.
			 */
			void installVacuumGauge();

			/// Whether installVacuumGauge() gave the source its curve in this
			/// solver's lifetime; what a test asserts "once" with.
			int vacuumGaugeInstalls() const;

			/**
			 * THE MIDPLANE GAUGE'S CROSSINGS ARE BORDER UNKNOWNS, so that F is
			 * pointwise and Newton quadratic.
			 * docs/rotation.rst, The midplane gauge;
			 * [M-283](MEASUREMENTS.md#m-283).
			 *
			 * R_0 at @a knots uniform knots Psi_k over
			 * [ 0, 1 ] are unknowns of the bordered Newton beside psi_ax,
			 * psi_bnd and the exterior modes, and the source's table at every
			 * residual -- line-search trials included -- is the C^2
			 * meq::CardinalSpline through W_k = R_0k^2/2, W being what the
			 * exponent reads. So F is pointwise in ( R, z, psi ) and the knots,
			 * and the Jacobian is the whole one:
			 *
			 *   row k     psi( R_0k, 0 ) - psi_bnd - Psi_k ( psi_ax - psi_bnd ) = 0,
			 *             psi along z = 0 as midplaneField() reads it -- psi_h at
			 *             the midplane's first point plus R q_R integrated --
			 *             so its covector is the anchor's shape functions and
			 *             the integration weights on q, its corner is
			 *             dpsi/dR there against R_0k and -Psi_k, -( 1 - Psi_k )
			 *             against the labels;
			 *   column k  dR/dR_0k, the assembly of
			 *             ( dF/dW phi_k + dF/dW' phi_k' ) R_0k from
			 *             NormalisedSource::crossingDerivatives().
			 *
			 * K more backsolves a step against the one factorisation, which is
			 * what it costs, and the count is read only by a source that reads
			 * the midplane. 32 BY DEFAULT, MEASURED: 16 is the fewest whose
			 * interpolant sits under the discretisation error at level 2 of the
			 * mirror suite, and 32 is 170x under it there, at 1.6x the cost of
			 * a fixed-radius solve. A library setter and not a TOML key, since
			 * it moves the answer by the interpolant's error. solve() refuses a
			 * prescribed plasma current beside the knots -- whose row reads the
			 * crossings and has no corner against them here -- and a source
			 * whose crossingDerivatives() cannot answer. Under an mfem::Device
			 * the border's dot products take the host route, the crossing rows
			 * having no device twin.
			 *
			 * THE KNOTS START at setMidplaneCrossingInitial()'s table if one was
			 * given and otherwise at the starting iterate's own crossings -- on
			 * a cold start the vacuum's, on an adaptive cycle the warm start's;
			 * the precondition is checked there and again on the converged
			 * answer, which may not converge on crossings its own field could
			 * not give. MEASURED: a start nearer the answer, the same plasma
			 * solved first on the vacuum's crossing held, saves one step of
			 * three at most and costs more than it saves --
			 * [M-284](MEASUREMENTS.md#m-284).
			 *
			 * @throws std::invalid_argument for fewer than four knots.
			 */
			void setMidplaneGaugeKnots( int knots );

			/// setMidplaneGaugeKnots()'s count.
			int midplaneGaugeKnots() const;

			/// The knot count a solver starts with; see setMidplaneGaugeKnots().
			static constexpr int defaultMidplaneGaugeKnots = 32;
			/// The source rule's order above 2k a solver starts with; see
			/// setSourceQuadratureOrder().
			static constexpr int defaultSourceQuadratureExtraOrder = 4;

			/**
			 * THE RANGE OF Psi THE BORDERED GAUGE'S KNOTS SPAN, [ 0, 1 ] unless
			 * set: a smooth extension past the labels
			 * (SMOOTH-LABEL-EXTENSION-PLAN.md section 3) puts F where Psi is
			 * outside [ 0, 1 ], and the crossing's spline clamps outside its
			 * range, which would kink F at the label. The knots stay uniform on
			 * the range; the caller keeps their spacing by the count.
			 *
			 * @throws std::invalid_argument unless lower <= 0 < 1 <= upper.
			 */
			void setMidplaneGaugeRange( double lower, double upper );

			/// setMidplaneGaugeRange()'s ends.
			double midplaneGaugeLower() const
			{
				return midplaneGaugeLowerValue;
			}

			/// @see midplaneGaugeLower
			double midplaneGaugeUpper() const
			{
				return midplaneGaugeUpperValue;
			}

			/**
			 * WHERE THE BORDERED GAUGE'S KNOTS START: R_0( Psi ) sampled at the
			 * knots, in place of the starting iterate's crossings. What a start
			 * from another solve hands over -- a solve in a fixed-curve gauge
			 * close to the answer, or the frozen iteration's own table --
			 * beside setInitialState(). Read by every solve with knots until a
			 * null clears it.
			 */
			void setMidplaneCrossingInitial( std::shared_ptr<Profile const> crossing );

			/// R_0 at the bordered gauge's knots where the last solve left them;
			/// empty after a solve without them.
			std::vector<double> const &midplaneGaugeCrossings() const;

			/**
			 * THE KNOTS THEMSELVES TO START THE NEXT SOLVE FROM, R_0k as
			 * midplaneGaugeCrossings() returned them, taken verbatim -- not
			 * through an interpolant, which returns them to round-off and not
			 * to the bit. What a warm resolve hands over beside
			 * setInitialState(), so that an exact restart is exact in the
			 * knots too. Ahead of setMidplaneCrossingInitial(); read by every
			 * solve whose knot count it matches until an empty vector clears
			 * it.
			 */
			void setMidplaneGaugeCrossingsInitial( std::vector<double> crossings );

			/**
			 * THE WHOLE ITERATE TO START THE NEXT SOLVE FROM: ( q, psi, psihat )
			 * as state() returned it from a solve on this mesh, and the exterior
			 * coefficients as exteriorCoefficients() did. Overrides the initial
			 * guess's seeding at the next solve's preparation and is consumed by
			 * that solve; the labels are setSource()'s guess and
			 * setBoundaryFluxInitial(), as on every solve. So a solve in one
			 * gauge can be continued in another on a solver of its own -- one
			 * solver holds one source -- with nothing re-derived from psi_h.
			 *
			 * @throws std::invalid_argument for a coefficient count that is not
			 *         the exterior coupling's mode count (zero without one).
			 *         A state of the wrong size is refused at the solve, which
			 *         is where the mesh is known.
			 */
			void setInitialState( mfem::Vector const &state,
			                      std::vector<double> const &exteriorCoefficients );

			/**
			 * THE NEXT setInitialState() IS THIS PROBLEM'S OWN ANSWER: the
			 * inputs that produced the state are the ones this solve will use
			 * (meq::Run compares the .nc's `input_fingerprint`), or the solve
			 * continues a loop whose own test decides when its change has
			 * stopped mattering (LabelReading::PostProcessed). Consumed by
			 * the next solve, as the state is. A start under the round-off gate
			 * then takes no step and reproduces the state to the bit. Without
			 * it a whole-iterate start is taken to answer CHANGED inputs: where
			 * the gate lies above the request, as in single, one under the gate
			 * takes its first step and keeps it, so a change of any size
			 * registers (MEASUREMENTS.md M-480). In double the gate is the
			 * request, and a start under it has met the request and takes no
			 * step either way (M-484). A start above the gate is solved as any
			 * other, so a state that is not the answer is not taken for one.
			 */
			void setInitialStateExact();

			/**
			 * THE NEXT setInitialState() IS THE ANSWER, TAKEN AS IT IS: the
			 * bordered solve takes no Newton step and returns the state, its
			 * labels and its gauge's knots to the bit, whatever its residual.
			 * For a caller that holds a state this problem already solved at
			 * these inputs -- meq::Run's hold, which reinstates a session's
			 * earlier answer to linearise at it -- and nothing else: a state
			 * that is not an answer is returned as one. Consumed by the next
			 * solve, as the state is.
			 */
			void setInitialStateHeld();

			/// The whole iterate ( q, psi, psihat ) after solve(), for
			/// setInitialState() on another solver over the same mesh.
			mfem::Vector const &state() const;

			/**
			 * THE ASSEMBLED FIELD RESIDUAL R( @a state ) INTO @a out, AT THE
			 * SOURCE AS IT STANDS -- its tables, its labels, its scale -- and
			 * the support and conductor shift the last solve left: the
			 * residual the bordered Newton evaluates (mfem::MixedSystemNPCOperator
			 * on ( q, psi, psihat ), the border rows not included), and what
			 * a derivative of it is checked against. After a solve().
			 *
			 * @throws std::logic_error before a solve, or on the linear path,
			 *         which has no residual to evaluate.
			 */
			void evaluateResidual( mfem::Vector const &state, mfem::Vector &out );

			/**
			 * dR/dT, THE FIELD RESIDUAL'S DERIVATIVE IN THE SOURCE'S TABLE
			 * ENTRIES, APPLIED: MANTA-EQUILIBRIUM-PLAN.md section 4.2.
			 *
			 * @a tables are tables the source reads (Source::profileTables()),
			 * told apart by identity; their entries are laid end to end in
			 * that order, each as meq::SplineProfile::entries() numbers them,
			 * 2i a knot's value and 2i + 1 its slope -- tableEntryOffsets().
			 * Each of @a directions is a perturbation of all of them, and
			 * out[ d ] = ( dR/dT ) directions[ d ], a state-sized vector, all
			 * in one element loop: the blocked form a bordered solve takes its
			 * right-hand sides in.
			 *
			 * EXACT, AT FIXED @a state AND FIXED LABELS: the source's
			 * Source::tableDerivatives() through meq::SourceIntegrator's own
			 * rule, -w ( dF/dT )/R against the potential shape functions --
			 * assembleNormalisationColumn()'s shape, by addSourceColumns(),
			 * as assembleSourceDerivative() is. dR/dT has no
			 * flux or trace block: the tables reach R through F alone.
			 *
			 * The labels psi_ax, psi_bnd and the current scale are the
			 * source's as they stand -- the converged ones after a solve();
			 * a table's dependence through them is the bordered solve's own
			 * label columns, and not here.
			 *
			 * ON THE CUT RULE each cut element is read at its inside points by
			 * Source::tableDerivativesInsidePlasma(): at fixed psi a table
			 * moves no edge, so there is no edge term, and the coils' F
			 * outside reads no table. UNDER setTauFollowsReaction() tau reads
			 * dF/dpsi, which moves with the tables: the face term's share by
			 * addReactionFaceColumns() on the same integrand
			 * (addTableColumns()).
			 *
			 * @throws std::logic_error before a solve, for a source that
			 *         cannot answer (Source::tableDerivatives() false, or on
			 *         the cut rule tableDerivativesInsidePlasma()), and beside
			 *         an anisotropy, a law the solver holds apart from the
			 *         source and that may read the same species.
			 * @throws std::invalid_argument for a direction of the wrong size.
			 */
			void applyTableDerivative( mfem::Vector const &state,
			                           std::vector<SplineProfile const *> const &tables,
			                           std::vector<std::vector<double>> const &directions,
			                           std::vector<mfem::Vector> &out );

			/**
			 * ( dR/dT )^T @a weights: for a state-sized @a weights, one entry
			 * per table entry, laid out as applyTableDerivative()'s
			 * directions. The same integrand gathered rather than scattered,
			 * so <weights, ( dR/dT ) d> = <( dR/dT )^T weights, d> to
			 * round-off; reduced over elements in element order, so the bits
			 * do not depend on the thread count. On the cut rule or under a
			 * reaction-following tau it is taken by the forward's own columns,
			 * blocks of entries at a time, dotted with @a weights. Refuses
			 * what applyTableDerivative() refuses.
			 */
			void applyTableDerivativeTranspose( mfem::Vector const &state,
			                                    std::vector<SplineProfile const *> const &tables,
			                                    mfem::Vector const &weights,
			                                    std::vector<double> &out );

			/// Where each table's entries start in applyTableDerivative()'s
			/// layout, with the total last: tables.size() + 1 numbers.
			static std::vector<std::size_t> tableEntryOffsets(
				std::vector<SplineProfile const *> const &tables );

			/**
			 * dR/dp FOR ANY PARAMETER p THE SOURCE READS AT FIXED psi, given
			 * dF/dp at a point: -w ( dF/dp )/R against the potential shape
			 * functions by meq::SourceIntegrator's rule, into a state-sized
			 * @a out. applyTableDerivative() is this with p a table entry.
			 * @a dFdp is called from the element loop's threads, with the
			 * total flux, and must be reentrant. Beside a reaction-following
			 * tau it adds the face term's share, tau reading dF/dpsi
			 * (addReactionFaceColumns()), from @a slope or @a insideSlope.
			 * Refuses an anisotropy.
			 *
			 * @param inside       on the cut rule, dF/dp at a cut element's
			 *                     inside points with the support's gate not
			 *                     applied, as NormalisedSource::fInsidePlasma()
			 *                     is; F outside the plasma is taken not to read
			 *                     p. Without it the cut rule is refused
			 *                     (addSourceColumns()). A parameter moves no
			 *                     edge, so there is no edge part.
			 * @param slope        d( dF/dpsi )/dp at fixed ( R, z, psi ), the
			 *                     psi-derivative of @a dFdp: what the face term
			 *                     reads beside a reaction-following tau, which
			 *                     refuses without it.
			 * @param insideSlope  the same with the gate not applied, which the
			 *                     face term reads at an admitted face point on
			 *                     the cut rule, which refuses without it.
			 */
			void assembleSourceDerivative( mfem::Vector const &state,
			                               std::function<double( double, double, double )> const &dFdp,
			                               mfem::Vector &out,
			                               std::function<double( double, double, double )> const &inside = {},
			                               std::function<double( double, double, double )> const &slope = {},
			                               std::function<double( double, double, double )> const &insideSlope = {} );

			/**
			 * dR/du FOR gg' MOVED ALONG @a direction, gg' + u direction, of a
			 * NormalisedMHDSource: assembleSourceDerivative() with
			 * NormalisedMHDSource::ggPrimeDerivative(), `scale direction( Psi )/
			 * span` inside the plasma and zero outside. On the device under one,
			 * by the source's own kernel with p' zero and gg' the direction,
			 * where the source and @a direction have POD forms (a Hermite
			 * SplineProfile: ToroidalFieldSpline's cardinal directions are)
			 * and no reaction-following tau adds its face term; the host loop
			 * otherwise, through the same function. M-409.
			 * @throws std::logic_error for another source.
			 */
			void assembleGGPrimeDerivative( mfem::Vector const &state, Profile const &direction,
			                                mfem::Vector &out );

			/**
			 * ROUTE A's CONTENT SYSTEM (MANTA-EQUILIBRIUM-PLAN.md section 8.5,
			 * MC-7): the Galerkin rows of each ion's content and of the angular
			 * momentum (meq::ContentSystem), whose unknowns -- each ion's N_s
			 * and omega on the face-knot basis -- are BORDER UNKNOWNS of the one
			 * bordered Newton beside the labels and the gauge's knots, and whose
			 * rows are border rows of its merit. phi at every point is the
			 * source's quasineutrality root (meq::ContentSource). Before every
			 * residual evaluation the solver installs the unknowns in the source
			 * and evaluates the rows at the volume's moments.
			 *
			 * Read by every solve until a null clears it. Refused at the solve
			 * under a Device, beside an anisotropy, a prescribed plasma current,
			 * free coil currents or an X-point unknown, and for a source that is
			 * not a ContentSource.
			 */
			void setContentSystem( std::shared_ptr<ContentSystem const> system );
			ContentSystem const *contentSystem() const { return contentSystemValue.get(); }

			/// The unknowns to start a solve from, ContentSystem::size() of
			/// them; empty: the seed, the rows at e^A = 1 solved block by block.
			void setContentUnknowns( std::vector<double> unknowns );

			/**
			 * THE CONTENT STEP HELD ACROSS NEWTON STEPS (CONTENT-CHORD-PLAN.md):
			 * the bordered Newton takes the content border's C, B, the
			 * moments' derivatives and A's LU from an earlier iterate while
			 * the last step contracted the residual by @a theta or better,
			 * for at most @a uses steps, and prepares them afresh otherwise.
			 * J, J^-1 C, the Schur complement and the residual are exact at
			 * every step, so the answer is the stopping test's, and a tangent
			 * (contentStepAt()) never reads the held step. Off where @a theta
			 * is not positive or @a uses is below 2, the default. Setting it
			 * lets go of any held step.
			 */
			void setContentChord( double theta, int uses );
			double contentChordTheta() const { return contentChordThetaValue; }
			int contentChordUses() const { return contentChordUsesValue; }
			/// The step held now and its uses, opaque: what a snapshot keeps
			/// so that a resolve warm from it starts from the same held step
			/// (adoptContentChord()). Null where none is held.
			std::shared_ptr<void const> heldContentChordStep() const { return heldContentStep; }
			int heldContentChordUses() const { return heldContentStepUses; }
			/// @a step (heldContentChordStep()'s, of a solver on this mesh) and
			/// its @a uses for this solver's first step. Null lets go of any
			/// held step.
			void adoptContentChord( std::shared_ptr<void const> step, int uses );

			/**
			 * THE MOMENTS' ORDER, CHOSEN PER KNOT INTERVAL FROM THE ERROR IT
			 * DELIVERS (selectMomentOrders()). The order the run asks
			 * ([discretisation] ContentMomentOrder, else [accuracy] Target's,
			 * contentMomentOrderFor()) is the top, and contentMomentFloor the
			 * floor. A solve with no selection held runs at the top
			 * everywhere. At an answer (Run::selectContentMomentOrders(): a
			 * session's, which meq.manta asks after its first Solve) each of
			 * the band's knot intervals is measured -- its parts' moments at
			 * the floor and at the top against the top + 2, carried through the
			 * content rows' Jacobian to the profiles delivered, N_s and omega,
			 * value and gradient at each knot, relative to each block's largest
			 * -- and raised from the floor to the top, the greatest gain first,
			 * until that error, summed interval by interval in absolute value,
			 * is within contentMomentShare of the target, and every interval
			 * where no choice brings it within (meq::chooseMomentOrders()).
			 * Every later solve of
			 * the session on the mesh reads the selection
			 * (MomentRule::intervalOrders); a solve on another mesh, after an
			 * adapt, runs at the top until another is made.
			 */
			struct MomentOrderSelection
			{
				int floor = 0, top = 0, reference = 0;
				/// Per band interval, 0 the inner label's: the floor or the top.
				std::vector<int> orders;
				/// What it was chosen on: the band's knots and the mesh.
				std::vector<double> bandKnots;
				std::uint64_t meshDigest = 0;
				/// contentMomentShare x the target, and the estimate with
				/// nothing raised and with the selection.
				double budget = 0.0, estimateAtFloor = 0.0, estimateSelected = 0.0;
				/// Each interval's estimate on its own: at the floor, at the
				/// top, and at the floor on its whole and its cut parts alone.
				std::vector<double> atFloor, atTop, wholeAtFloor, cutAtFloor;
				double seconds = 0.0;
			};
			/// The selection this solver reads, or null where none is made.
			std::shared_ptr<MomentOrderSelection const> momentOrderSelection() const
			{
				return momentOrderSelectionValue;
			}
			/// @a selection (a snapshot's, momentOrderSelection()'s), held
			/// where it was made on this mesh (meshDigest()) and read while
			/// the band's knots are its own; null, or one made on another
			/// mesh, lets go.
			void adoptMomentOrderSelection( std::shared_ptr<void const> selection );
			/// Measures the intervals at @a state and makes the selection
			/// (MomentOrderSelection); a no-op where the floor is not below the
			/// top or there is no content source.
			void selectMomentOrders( mfem::Vector const &state );

			/// The unknowns where the last residual evaluation left them, the
			/// electrons' moments there (their content, an output), and each
			/// block's rows relative to its max |b| (a tie row to its tieScale()).
			struct ContentState
			{
				std::vector<double> unknowns;
				std::vector<double> electronMoments;
				std::vector<double> relativeMiss;
				/// Content refreshes the last solve made.
				int refreshes = 0;
				/// Newton steps that carried the content rows.
				int correctedSteps = 0;
				/// prepareContentStep()'s calls and their seconds, and the
				/// seconds of its parts: the columns C, their face terms
				/// under a following tau, the moments' rows, the moments'
				/// point sums, and the rows through the moments.
				int stepsPrepared = 0;
				/// Newton steps that took the held step (setContentChord()).
				int stepsHeld = 0;
				double stepSeconds = 0.0;
				std::array<double, 5> stepPartSeconds{};
				/// The same parts' process CPU seconds: CPU over wall is the
				/// part's busy cores.
				std::array<double, 5> stepPartCpuSeconds{};
				/// refreshContent()'s seconds, wall and CPU: the moments at
				/// every residual.
				double refreshSeconds = 0.0;
				double refreshCpuSeconds = 0.0;
				/// The bordered step's elimination of the content unknowns,
				/// wall and CPU: the Schur complement A - B J^-1 C and every
				/// back-solve taken to the bordered system's
				/// (factorBorderedStep(), correctBordered()).
				double eliminationSeconds = 0.0;
				double eliminationCpuSeconds = 0.0;
				/// The entries of B the elimination multiplied, summed over
				/// its contractions (B's support by rows by vectors), and
				/// what the same contractions on the full rows would have:
				/// the first over the second is the share of the state B
				/// lives on.
				long eliminationEntries = 0;
				long eliminationDenseEntries = 0;
				/// momentPoints()' builds, wall and CPU, without the motion
				/// (a refresh's, where MomentReuse did not serve it) and with
				/// it (prepareContentStep()'s rows): what locating the points
				/// costs against what the motion adds.
				int pointBuilds = 0;
				/// Refreshes whose moments read the held points
				/// (HeldMomentPoints) rather than a build without the motion.
				int pointServes = 0;
				double pointBuildSeconds = 0.0;
				double pointBuildCpuSeconds = 0.0;
				int motionBuilds = 0;
				double motionBuildSeconds = 0.0;
				double motionBuildCpuSeconds = 0.0;
				/// The coil field's gradient inside the builds with the
				/// motion: seconds summed over threads, comparable with
				/// motionBuildCpuSeconds rather than its wall, and calls.
				double conductorGradientThreadSeconds = 0.0;
				long conductorGradientCalls = 0;
				/// The points those builds laid, summed over the builds.
				long pointBuildPoints = 0;
				long motionBuildPoints = 0;
				/// Of those, the points laid above the base order (parts in a
				/// knot interval MomentRule::intervalOrders raises).
				long pointBuildRaisedPoints = 0;
				long motionBuildRaisedPoints = 0;
				/// The last build's base order and the highest order it laid
				/// on any interval (equal where nothing is raised).
				int momentOrder = 0;
				int momentRaisedOrder = 0;
			};
			ContentState const &contentState() const { return contentStateValue; }

			/**
			 * ONE SET OF MOMENT POINTS A STATE, while a MomentReuse lives
			 * (solveWithNormalisation() holds one): the moments' points and
			 * their sums -- psi_c, the profiles' reads, e^A -- are built once
			 * at a state and served again wherever the moments are asked at
			 * the same state, labels, gauge crossings, unknowns and
			 * conductors to the bit (the merit's refresh, the refresh before
			 * the gradient, prepareContentStep()). Any other state builds
			 * afresh. The last state's set is held, and let go when the last
			 * MomentReuse ends. Nested scopes share it.
			 */
			class MomentReuse
			{
				public:
					explicit MomentReuse( GradShafranovSolver const &solver );
					~MomentReuse();
					MomentReuse( MomentReuse const & ) = delete;
					MomentReuse &operator=( MomentReuse const & ) = delete;

				private:
					GradShafranovSolver const &owner;
			};
			/// momentPoints()' calls over the solver's life: what MomentReuse
			/// saves, counted.
			long momentPointBuilds() const { return momentPointBuildCount; }
			/**
			 * THE DONOR'S HELD MOMENT POINTS (HeldMomentPoints), shared: a
			 * resolve's solver starts where its donor ended, so its first
			 * residual reads the points the donor's last one laid. They are
			 * served only where their key is the state's to the bit, so an
			 * adopted set on another mesh, rule or state is laid again and
			 * never read. With them, psi_c at the donor's points
			 * (conductorPointCacheStats()), copied where the donor's mesh
			 * (meshDigest()) and conductors (the field and its digest) are
			 * this solver's: the first build with the motion at the served
			 * state reads it rather than the filaments.
			 */
			void adoptMomentPoints( GradShafranovSolver const &donor );
			/**
			 * PSI_C AT THE MOMENT POINTS, HELD FOR THE SESSION, EXACT: each
			 * element's last points' psi_c (the filaments' own,
			 * conductorPsi(), no interpolant), served again to a point at
			 * the same reference coordinates to the bit, while the conductor
			 * field and its digest (ConductorField::digest(): geometry and
			 * currents) hold. A point that moved is a miss and evaluated; an
			 * element's entries its last visit did not read are dropped.
			 * The counts are over the solver's life.
			 */
			struct ConductorPointCacheStats
			{
				long hits = 0;
				long misses = 0;
				long clears = 0;
			};
			ConductorPointCacheStats conductorPointCacheStats() const { return conductorPointStats; }

			/// The rows at @a state for @a unknowns, with their derivatives at
			/// fixed moments (ContentSystem::evaluate()), at the labels and
			/// gauge in force: what a test differences.
			ContentSystem::Evaluation contentRows( mfem::Vector const &state, std::vector<double> const &unknowns );

			/// The rows' state covectors applied, d( rows )/dx @a direction, at
			/// the unknowns in force.
			std::vector<double> applyContentRows( mfem::Vector const &state, mfem::Vector const &direction );

			/// dR/du @a du at fixed state, labels and gauge: the unknowns' columns
			/// C, a following tau's face share with them.
			void applyContentUnknowns( mfem::Vector const &state, std::vector<double> const &du, mfem::Vector &out );

			/// d( rows )/d( unknowns ), the moments' chain included, row-major.
			std::vector<double> contentRowJacobian( mfem::Vector const &state );

			/**
			 * THE PLASMA THE LABEL EXTENSION PUTS PAST THE LABELS, A MODELLING
			 * ARTEFACT AND NOT A CONSERVED QUANTITY (SMOOTH-LABEL-EXTENSION-
			 * PLAN.md SL-3): per species, in the source's order, the particles
			 * beyond the labels over those on the band, Psi in [ 0, 1 ], which
			 * the rows hold. Both from one rule, the moments' points over the
			 * whole support (momentPoints()), the labels cut by the cut rule,
			 * n_s the content source's at the unknowns in force. Zero for
			 * every species where the support ends at the labels.
			 * @throws std::logic_error without a content system.
			 */
			std::vector<double> contentBeyondLabels( mfem::Vector const &state ) const;

			/**
			 * A DIRECTION OF MaNTA's INPUTS ON THE CONTENT ROUTE (sections
			 * 8.5.5 and 8.5.9): each ion's content moments, the angular
			 * momentum's, and the tables the source reads by slot -- the
			 * temperatures -- at once. An empty part is zero.
			 */
			struct ContentDirection
			{
				/// One an ion, in ContentSystem::ions()' order, each the basis's
				/// size; empty, or an empty one, is zero.
				std::vector<std::vector<double>> contents;
				std::vector<double> angularMomentum;
				/// The tables moved, and their direction laid out by
				/// tableEntryOffsets( tables ).
				std::vector<SplineProfile const *> tables;
				std::vector<double> tableDirection;
			};

			/**
			 * dR ALONG @a direction AT FIXED STATE, LABELS AND GAUGE KNOTS:
			 * the tables' direct part, a following tau's face share with it,
			 * and the unknowns' chain C du, du = -A^-1 d( rows )/dp with the
			 * rows held. The right-hand side of MaNTA's tier-1 response.
			 * @throws std::logic_error without a content system.
			 */
			void applyContentDirection( mfem::Vector const &state, ContentDirection const &direction,
			                            mfem::Vector &out );

			/**
			 * THE UNKNOWNS' MOTION along a state direction @a dx with the labels
			 * and the gauge's knots moving by @a dAxis, @a dBoundary and
			 * @a dKnots (empty for none) and the inputs along @a direction:
			 * -A^-1 ( B dx + the borders' + the inputs' ), the rows held. At the
			 * held linearisation's step where it is at @a state.
			 */
			std::vector<double> contentEntriesDirection( mfem::Vector const &state, mfem::Vector const &dx,
			                                             double dAxis, double dBoundary,
			                                             std::vector<double> const &dKnots,
			                                             ContentDirection const &direction );

			/// Unknowns @a unknowns -- contentEntriesDirection()'s layout -- as
			/// each ion's N( Psi ) and omega( Psi ), linear in them.
			struct ContentProfiles
			{
				std::vector<std::shared_ptr<SplineProfile const>> prefactors;
				std::shared_ptr<SplineProfile const> rotation;
			};
			ContentProfiles contentUnknownProfiles( std::vector<double> const &unknowns ) const;

			/**
			 * THE ELECTRONS' CONTENT'S DIRECTION, an output (ContentSystem::
			 * Evaluation::electronMoments): its moments moved along the state's
			 * direction @a dx, the labels', the gauge knots' and the inputs' --
			 * contentEntriesDirection()'s arguments -- and the unknowns' own
			 * motion @a unknowns (contentEntriesDirection()'s answer). The
			 * moments move through W_e's moments, as the ion rows do, and
			 * through N_e = -( 1/Z_e ) Sum_i Z_i N_i. One a basis function, in
			 * the contents' layout.
			 */
			std::vector<double> contentElectronsDirection( mfem::Vector const &state, mfem::Vector const &dx,
			                                               double dAxis, double dBoundary,
			                                               std::vector<double> const &dKnots,
			                                               ContentDirection const &direction,
			                                               std::vector<double> const &unknowns );

			/// The unknowns installed and the rows evaluated at @a state, the
			/// labels and the crossing the source holds: what a residual at
			/// @a state reads. Nothing without a content system.
			void refreshContentAt( mfem::Vector const &state );

			/**
			 * WHETHER THE RETAINED LINEARISATION MAY TAKE ITS DEVICE ROUTE under
			 * a Device that allows one: the device integrand's operator, the
			 * source terms and assembleGGPrimeDerivative() as the plasma loops'
			 * kernels, and the essential rows zeroed on the card. On by default;
			 * off is the host route, kept for the tests that compare the two
			 * (M-409).
			 */
			void setLinearisedDeviceRoute( bool allowed );

			/// Source terms and essential rows the retained linearisation took
			/// on the device since construction.
			long linearisedDeviceTaken() const;

			/// The refinement passes the last solveLinearised() kept.
			int linearisedPassesTaken() const;

			/**
			 * THE DISCRETE TANGENT, delta x = -J^{-1} ( dR/dp ), AT @a state,
			 * WITHOUT A BORDER: J the NPC Jacobian of the field residual at
			 * @a state -- the Newton matrix the solve's next step would use --
			 * factorised by the solve's own trace solver, and @a dRdp a
			 * state-sized derivative of the residual in a parameter
			 * (assembleSourceDerivative(), applyTableDerivative()).
			 *
			 * The Dirichlet rows: the trace's essential dofs take the
			 * projection of @a boundaryDerivative -- d( datum )/dp -- the way
			 * setBoundaryData()'s datum is projected, or zero when it is null.
			 *
			 * linearise() at @a state and linearisedTangent() with no border,
			 * so it is refined as that is and leaves the linearisation held.
			 * It refuses a normalised source (psi_ax an unknown), an exterior
			 * coupling and the free currents, which take the bordered
			 * linearisedTangent().
			 */
			void solveTangent( mfem::Vector const &state, mfem::Vector const &dRdp,
			                   mfem::Coefficient *boundaryDerivative, mfem::Vector &out,
			                   int passes = linearisedRefinementPasses );

			/**
			 * d( dF/dpsi )/dp AT FIXED psi ALONG WHAT A TANGENT MOVES IN THE
			 * SOURCE BESIDE THE STATE -- its labels, its profile's parameters
			 * -- at ( R, z, psi ): the inside value where the cut rule
			 * applies. What a following tau's face term reads of the motion,
			 * exact from the source. tangentSourceMotion() makes one; empty is
			 * none.
			 */
			using SourceMotion = std::function<double( double, double, double )>;

			/**
			 * psi* OF @a state -- reconstructFields()'s potential alone, into
			 * @a into on the post-processed space. After a postProcess(),
			 * which builds that space; refuses what reconstructFields()
			 * refuses.
			 */
			void reconstructPotential( mfem::Vector const &state, mfem::GridFunction &into,
			                           SourceMotion const &motion = {} );

			/**
			 * THE RECONSTRUCTION'S TANGENT AT THE SOLVED STATE ALONG
			 * @a direction: psi* and q* of it, q* in MEQ's sign as
			 * postProcessedFlux() is -- what the q-driven Jacobian differences
			 * the extraction along (meq::SafetyFactorEquilibrium).
			 * @a psiStar and @a qStar must be on the post-processed spaces.
			 * After a postProcess().
			 *
			 * At a fixed tau the reconstruction is linear in the state, and
			 * this is MixedSystemForm::Reconstruct() of @a direction. Under a
			 * reaction-following tau it is MixedSystemForm::ReconstructTangent()
			 * with tau held at the solved psi_h and its derivative along the
			 * tangent as data: d tau/d psi along @a direction, and
			 * ( 1/R ) @a motion for what else the tangent moves
			 * (MEASUREMENTS.md M-575). @a motion means nothing at a fixed tau.
			 *
			 * Refuses an anisotropy that is a flux law: MFEM freezes it at the
			 * reconstructed state's own psi, and its tangent is not built.
			 */
			void reconstructFields( mfem::Vector const &direction, mfem::GridFunction &psiStar,
			                        mfem::GridFunction &qStar, SourceMotion const &motion = {} );

			/**
			 * reconstructFields()'s @a motion for a tangent that moves psi_ax
			 * by @a dAxis, psi_bnd by @a dBoundary and gg' along
			 * @a ggPrimeDirection (a NormalisedMHDSource's; null for none):
			 * the normalised source's own derivatives, inside values where the
			 * cut rule applies, as the border columns' face term reads them.
			 * Empty without a reaction-following tau, which is the only
			 * reader; beside one, @throws std::logic_error without a
			 * normalised source, or with a direction beside a source that is
			 * not a NormalisedMHDSource.
			 */
			SourceMotion tangentSourceMotion( double dAxis, double dBoundary,
			                                  std::shared_ptr<Profile const> ggPrimeDirection ) const;

			/// The same with the midplane gauge's knots moving too, R_0k by
			/// @a gaugeDirection[ k ] (empty for none): their face term's
			/// ( d( dF/dpsi )/dW phi_k + .../dW' phi_k' + .../dW'' phi_k'' ) R_0k,
			/// read as the label derivatives are. What MC-6's state direction
			/// moves the source by (meq::Run::mirrorDataDirection()).
			/// @throws std::invalid_argument for a gauge direction that is not
			///         one per knot of the last solve; std::logic_error for a
			///         source that gives no crossing derivatives.
			SourceMotion tangentSourceMotion( double dAxis, double dBoundary,
			                                  std::shared_ptr<Profile const> ggPrimeDirection,
			                                  std::vector<double> const &gaugeDirection ) const;

			/**
			 * reconstructFields()'s @a motion for the inputs moving along
			 * @a direction -- the tables -- and the content unknowns by
			 * @a contentEntries (contentEntriesDirection()'s; empty for none):
			 * d( dF/dpsi ) of each, as the parameter columns' face term reads
			 * them, inside values where the cut rule applies. Empty without a
			 * reaction-following tau. A caller adds it to
			 * tangentSourceMotion()'s for the labels and the gauge.
			 */
			SourceMotion inputSourceMotion( ContentDirection const &direction,
			                                std::vector<double> const &contentEntries ) const;

			/**
			 * psi* AND q* OF @a state AS postProcess() WOULD MAKE THEM WERE
			 * @a state THE SOLUTION: MixedSystemForm::Reconstruct() with every
			 * coefficient it freezes -- a reaction-following tau
			 * (setTauFollowsReaction()), a field anisotropy's B -- read at
			 * @a frozenAt, or at @a state itself when that is null. Null makes
			 * it the reconstruction as a function of the state, nonlinear in it
			 * where those coefficients move; the solved state makes it the
			 * frozen-coefficient map, linear in @a state, which is the
			 * reconstruction's derivative only where nothing frozen moves
			 * (MEASUREMENTS.md M-575). The source's labels as they stand. Of
			 * the solved state, either way, it is postProcess()'s pair.
			 *
			 * q* in MEQ's sign; @a psiStar and @a qStar on the post-processed
			 * spaces. After a postProcess(). Refuses @a frozenAt beside an
			 * anisotropy that is a flux law, which MFEM freezes at @a state's
			 * own psi whatever this reads.
			 */
			void reconstructState( mfem::Vector const &state, mfem::GridFunction &psiStar,
			                       mfem::GridFunction &qStar, mfem::Vector const *frozenAt = nullptr );

			/**
			 * J AT A RETAINED LINEARISATION, WITH THE BORDER. Assembles and
			 * factorises the Newton matrix
			 * of the bordered system at @a state and the source's labels as
			 * they stand -- the field Jacobian J (mfem::MixedSystemNPCOperator's
			 * gradient, the solve's own trace solver), and, where psi_ax is an
			 * unknown, its column c = dR/dpsi_ax, its row r = dC/dx of
			 * C = psi_ax - psi_h( x_ax ) and the corner dC/dpsi_ax = 1 -- and
			 * KEEPS them: every solveLinearised() after reuses the factorisation
			 * and J^{-1} c, so a direction costs one back-solve.
			 *
			 * THE ROW IS THE EXACT DERIVATIVE OF THE CONSTRAINT THE SOLVE
			 * CLOSES. Under AxisConstraint::LocatedAxis x_ax is a zero of q_h,
			 * re-located at @a state to round-off, and moves with the flux, so
			 * the row carries the position term the Newton's own row may drop
			 * (AxisRow::PositionDropped): -shape( x_ax ) on the axis element's
			 * potential dofs and grad psi_h^T ( grad q_h )^{-1} on its flux
			 * dofs. Under NodalMaximum it is -e_j, under PrescribedPoint the
			 * shape functions at the point.
			 *
			 * INVALIDATED BY ANYTHING THAT EVALUATES THE RESIDUAL OR TAKES A
			 * GRADIENT ON THIS SOLVER -- solve(), evaluateResidual(),
			 * solveTangent(), postProcess() -- since those overwrite the
			 * element-local blocks the factorisation lives in (CLAUDE.md, no
			 * residual evaluation between NPCGradient() and its solves). A
			 * caller that keeps solving keeps its linearisation on a solver
			 * of its own; solveLinearised() refuses a stale one rather than
			 * answering from it.
			 *
			 * psi_bnd, WHERE IT IS AN UNKNOWN, IS A SECOND BORDER: its column
			 * dR/dpsi_bnd by the same element loop, its row -shape( x_b ) on
			 * the potential dofs with x_b the point the solve pins it at (the
			 * nearest dof, the limiter point, the contact on the limiter
			 * curve -- whose movement is second order, the contact being a
			 * maximum along the curve), corner 1. THE X-POINT is two more,
			 * re-located at @a state as a zero of the total q: rows
			 * -shape( x_X ) on the flux dofs, zero columns, corner grad q, and
			 * -grad psi in psi_bnd's row. THE EXTERIOR MODES are the rest,
			 * rows exteriorTransmissionRows(), columns
			 * assembleExteriorColumns(), corner the DtN block. The bordered
			 * Newton's blocks throughout; linearisedLayout() says which ds is
			 * which.
			 *
			 * A REACTION-FOLLOWING tau IS CARRIED: the factorised gradient
			 * holds its face term, the label columns theirs
			 * (addReactionFaceColumns()), and the refinement's applied J
			 * differences residuals with every non-linear term held out --
			 * the source, and the face term above its floor -- and adds their
			 * derivatives (applyRetainedJacobian()).
			 *
			 * THE MIDPLANE GAUGE'S KNOTS ARE THE LAST K BORDERS (DM3,
			 * MANTA-EQUILIBRIUM-PLAN.md): R_0k where the last solve on this
			 * solver left them (midplaneGaugeCrossings()), the source's
			 * crossing installed through them; columns assembleGaugeColumns()
			 * with addReactionFaceGaugeColumns()'s face share under a following
			 * tau, rows midplaneCovector() at R_0k, corner dpsi/dR there and
			 * -Psi_k, -( 1 - Psi_k ) against psi_ax and psi_bnd -- the bordered
			 * Newton's block. K more back-solves than the labels alone.
			 *
			 * Refused, with the reason: a prescribed current, the free
			 * circuit currents, an inverse solve and an anisotropy; and the
			 * midplane gauge on a solver whose last solve left no knots.
			 */
			void linearise( mfem::Vector const &state );

			/// Whether a linearisation is held and still valid.
			bool isLinearised() const;

			/// The border unknowns the held linearisation carries.
			int linearisedBorders() const;

			/// Where each border sits in solveLinearised()'s @a ds: -1 for
			/// one not carried. The X-point's two are ( R_X, z_X ) from
			/// xPoint, located at the linearised state at ( xPointR, xPointZ );
			/// the exterior modes are consecutive from firstMode, and the
			/// midplane gauge's gaugeKnots knots, R_0k at Psi_k =
			/// k/( gaugeKnots - 1 ), from firstGauge.
			struct LinearisedBorders
			{
				int axis = -1;
				int boundary = -1;
				int xPoint = -1;
				int firstMode = -1;
				int firstGauge = -1;
				int gaugeKnots = 0;
				int count = 0;
				double xPointR = 0.0;
				double xPointZ = 0.0;
			};

			/// The held linearisation's layout; @throws std::logic_error when
			/// none is held.
			LinearisedBorders linearisedLayout() const;

			/**
			 * [ J C ; B D ] [ dx ; ds ] = [ b ; g ] at the held linearisation:
			 * @a b state-sized (its essential trace rows are ignored, and dx
			 * is zero there), @a g one entry per border (missing entries are
			 * zero). By the Schur complement on the retained J^{-1} C:
			 * dx = y - ( J^{-1} C ) ds, ( D - B J^{-1} C ) ds = g - B y,
			 * y = J^{-1} b.
			 *
			 * REFINED, as Newton's iterate is: up to @a passes corrections
			 * against r = b - J dx - c ds with J APPLIED, not through the
			 * factors, until the correction stops falling. One back-solve
			 * carries eps kappa( J ); one pass removes it (MEASUREMENTS.md
			 * M-378). @a passes = 0 is the bare solve.
			 * @throws std::logic_error when no valid linearisation is held.
			 */
			void solveLinearised( mfem::Vector const &b, std::vector<double> const &g,
			                      mfem::Vector &dx, std::vector<double> &ds,
			                      int passes = linearisedRefinementPasses );

			/// The cap on solveLinearised()'s refinement passes. Each is one
			/// residual evaluation and one back-solve; they stop earlier, when
			/// the correction stops falling. MEASUREMENTS.md M-378.
			static constexpr int linearisedRefinementPasses = 4;

			/**
			 * THE BORDERED TANGENT in a parameter p: [ dx ; ds ] =
			 * -[ J c ; r d ]^{-1} [ dR/dp ; dC/dp ], with dx carrying the
			 * Dirichlet datum's derivative @a boundaryDerivative on the
			 * essential trace dofs (or zero). A table or a source parameter
			 * reaches C = psi_ax - psi_h( x_ax ) not at all, so @a dCdp is
			 * empty or zero there. A non-null @a boundaryDerivative is
			 * lifted by the applied J, on the held factorisation. Refined as
			 * solveLinearised() is.
			 */
			void linearisedTangent( mfem::Vector const &dRdp, std::vector<double> const &dCdp,
			                        mfem::Coefficient *boundaryDerivative, mfem::Vector &dx,
			                        std::vector<double> &ds, int passes = linearisedRefinementPasses );

			/**
			 * [ J C ; B D ] [ @a dx ; @a ds ] AT THE HELD LINEARISATION, J
			 * APPLIED as solveLinearised()'s refinement applies it and not
			 * through the factors: @a out state-sized, its essential trace
			 * rows zero, and @a borders one per border. What a test checks a
			 * solve's residual with, in either build.
			 * @throws std::logic_error when no valid linearisation is held, or
			 *         for a @a ds that is not one per border.
			 */
			void applyLinearised( mfem::Vector const &dx, std::vector<double> const &ds, mfem::Vector &out,
			                      std::vector<double> &borders ) const;

			/**
			 * AN ESTIMATE OF 1/sigma_min OF THE HELD BORDERED MATRIX, from the
			 * factorisation it already has: @a steps of inverse iteration on
			 * the potential block and the border, the growth of the last step.
			 * Converges fast exactly where it matters -- near a fold, where one
			 * mode dominates -- and slowly far from one, so @a change, when
			 * given, receives the relative change of the estimate over the
			 * last step to say how far it had got. Strictly it is the inverse
			 * of the least eigenvalue's modulus, which is 1/sigma_min up to
			 * that eigenvector's conditioning -- the same thing on a fold. In
			 * the residual's own scaling, so read it as a ratio against a
			 * reference, not against an absolute bound. MEASUREMENTS.md
			 * M-376.
			 */
			double linearisedInverseNorm( int steps = 20, double *change = nullptr );

			/**
			 * HOW FAR THE SOLVED STATE READ PAST THE SOURCE'S TABLES: psi over
			 * meq::SourceIntegrator's quadrature points where F is evaluated
			 * -- the elements the plasma reaches and, under a support, the
			 * points inside it -- handed to Source::tableReach(). A table is
			 * continued linearly past its ends (meq::SplineProfile), so this is
			 * the only place a read out there shows; meq::Run warns above
			 * meq::tableReachWarning of a table's span. After a solve.
			 */
			TableReach sourceTableReach() const;

			/// What elementFold() finds: how many elements are past the fold
			/// criterion, the worst ratio, and the worst few with where they are.
			struct ElementFold
			{
				int elements = 0;
				int past = 0;
				double worst = 0.0;
				struct Element
				{
					int element;
					double radius, z, ratio;
				};
				std::vector<Element> worstElements;
			};

			/**
			 * THE ELEMENT FOLD CRITERION ON THE STATE (MEASUREMENTS.md M-347,
			 * M-560): per element, c_K/lambda_K, with c_K the largest reaction
			 * ( 1/R ) dF/dpsi over the element's source points and lambda_K =
			 * ( k + 1 ) int_dK tau ds/|K| with the tau the face integrators
			 * hold. An element whose reaction reaches lambda_K has folded:
			 * its local problem is singular there, and an answer with such an
			 * element may be a spurious equilibrium (M-560's GF1 L1 k = 3).
			 * setTauFollowsReaction() is the stabilisation that keeps every
			 * element below it.
			 *
			 * c_K by the plasma loops' kernel under a Device (PlasmaQuantity::
			 * ReactionPeak), the point route for a source with no POD form, and
			 * the host loop otherwise; lambda_K per mesh on the host where tau
			 * is state independent, as the mesh's geometry is. After a solve.
			 *
			 * @param keep how many of the worst elements to name.
			 */
			ElementFold elementFold( int keep = 3 ) const;

			/// One face point of followingTauReading(): one side of a face.
			struct FaceReading
			{
				int element = -1;
				/// The point in the side's element's reference coordinates,
				/// and in ( R, z ).
				double x = 0.0, y = 0.0, radius = 0.0, z = 0.0;
				/// The side's psi_h there, and the total the face term reads c
				/// at: psi_h + I_r psi_c where the cut rule applies, psi_h +
				/// psi_c otherwise.
				double psi = 0.0, total = 0.0;
				/// c = ( 1/R ) dF/dpsi as the face term reads it, and its
				/// derivative in the total, d tau/d psi's over the following
				/// branch's scale as EvalGrad() reads it.
				double reaction = 0.0, reactionSlope = 0.0;
				/// Whether c is read at the point at all: the cut rule's
				/// classification where it applies
				/// (SourceIntegrator::cutAdmits()), c != 0 otherwise.
				bool admitted = false;
				/// Whether tau is on its following branch there, not the floor.
				bool following = false;
			};

			/**
			 * setTauFollowsReaction()'s FACE TERM AS IT READS @a state, at
			 * every point of every face the face integrators visit, each side
			 * of an interior face by its own element. An instrument: what a
			 * test checks the reading's classification against, and the
			 * branch each point is on, whose switching within a difference's
			 * step is a kink. @a order, where not negative, is the face rule's
			 * order instead of the integrators' 2 max( k, k ): 2 ( k + 1 ) is
			 * the reconstruction's one-sided rule on its enriched spaces.
			 * Empty without a following tau. After prepare().
			 */
			std::vector<FaceReading> followingTauReading( mfem::Vector const &state, int order = -1 ) const;

			/// One element's local HDG block at the state: elementLocalSpectra().
			struct LocalSpectrum
			{
				int element = -1;
				double radius = 0.0, z = 0.0;
				/// S = Mp + B Mu^-1 B^T, the Schur complement on psi of the
				/// block the static condensation inverts: its least and
				/// largest eigenvalue and how many are negative.
				double schurLeast = 0.0, schurLargest = 0.0;
				int schurNegative = 0;
				/// The symmetric part of Mp alone, the face tau less the
				/// reaction: the c_K/lambda_K criterion's own operator.
				double potentialLeast = 0.0, potentialLargest = 0.0;
				int potentialNegative = 0;
				/// psi's constant mode through the reaction block, over its
				/// mass: the source gradient's sign check, minus c's mean.
				double reactionOnConstant = 0.0;
			};

			/**
			 * A DIAGNOSTIC, NOT A SOLVER PATH: each listed element's local
			 * block, linearised at the state and with psihat held, as
			 * MixedSystemForm assembles it under bsymmetrize, [ Mu, -B^T; -B, -Mp ]
			 * with Mu the flux mass (the solver's own integrator, weight R),
			 * B the divergence, and Mp the source integrator's gradient plus
			 * the face tau mass the HDG face integrators put on the element.
			 * Mu is positive definite, so the block is nonsingular exactly
			 * when S = Mp + B Mu^-1 B^T is, and its inertia is Mu's and -S's
			 * (Haynsworth). The Gamma_h extension's face term on Mu is not
			 * included. After a solve; host loops, real_t arithmetic.
			 */
			std::vector<LocalSpectrum> elementLocalSpectra( std::vector<int> const &elements ) const;

			/// Elements the fill reached: the plasma. Zero when no fill is live.
			int plasmaComponentElements() const;

			/// A saddle the plasma component stops at (M-812): where it is, and
			/// its normalised flux on the state the fill was made on.
			struct PlasmaSaddle
			{
				double r = 0.0;
				double z = 0.0;
				double psiN = 0.0;
			};
			/// The saddles the last full state's fill stopped at, the pinned
			/// X-point's own among them. One with Psi_N above zero bounds the
			/// plasma above psi_bnd, so the X-point the border closes on is
			/// then not the plasma's (MEASUREMENTS.md M-814). Empty where the
			/// X-point is not an unknown.
			std::vector<PlasmaSaddle> plasmaSaddles() const;

			/// Of those, the X-point's anchored patch, held by its geometry and
			/// not by the fill's nodal test (PlasmaComponent::fill() with a
			/// decided set): the whole patch where the fill's component
			/// touches it, zero where it does not or no patch is anchored.
			int plasmaDecidedElements() const;

			/// Elements carrying `Psi > 0` at any of their potential dofs, over
			/// every component. The difference from plasmaComponentElements() is
			/// what the connectivity test removed, and it is the number that
			/// says whether the fill did anything.
			int plasmaCandidateElements() const;

			/// Components among those candidates. ONE means the pointwise test
			/// was already right on this configuration, which is the control
			/// every measurement of the fill needs.
			int plasmaComponentCount() const;

			/// What plasmaSupportNodes() counts.
			struct PlasmaSupportNodes
			{
				/// Potential nodes the source's insidePlasma() admits.
				int inside = 0;
				/// Potential nodes visited, shared ones once per element.
				int total = 0;
			};

			/**
			 * **HOW MUCH OF THE MESH THE SOURCE'S OWN POINTWISE SUPPORT ADMITS
			 * AT THE CURRENT ITERATE**: every potential node of every element,
			 * asked of the normalised source's insidePlasma() at the TOTAL flux
			 * -- the coil split's state is the remainder -- with the
			 * normalisation the source currently carries, frozen edge
			 * included.
			 *
			 * **IT IS THE ONE COUNT THAT MEANS SOMETHING UNDER THE BOX.**
			 * plasmaComponentElements() is the fill's, and the fill is off under
			 * PlasmaSupportShape::Box, so it reads zero on every mirror whatever
			 * the labels do. And the span's sign is not a proxy for emptiness: a
			 * mirror's is negative by construction. So an empty support is
			 * COUNTED, which is what the bordered solve's failure report reads.
			 *
			 * Zero inside and zero total with no normalised source or before
			 * prepare(); `total` everywhere with setPlasmaSupport() off, since
			 * insidePlasma() then admits every point.
			 */
			PlasmaSupportNodes plasmaSupportNodes() const;

			/// True where the confined source is switched on, at element
			/// granularity. Always true when no fill is live, so the assembly
			/// tests it unconditionally.
			bool elementInPlasma( int element ) const;

			/// True where setPlasmaExclusion() keeps the source off @a element
			/// (its attribute is named there): a statement about the device,
			/// independent of any fill. False when nothing is excluded.
			bool elementExcluded( int element ) const;

			/// One quadrature point as elementMaterials() classified it: where
			/// it is, its `ip.weight * |J|`, the TOTAL flux it was judged at
			/// (`psi_h + psi_c`), and the material-table row it went to.
			struct ClassifiedPoint
			{
				int element = 0;
				double radius = 0.0;
				double z = 0.0;
				double weight = 0.0;
				double psi = 0.0;
				int material = 0;
			};

			/**
			 * **WHAT EACH ELEMENT IS MADE OF, BY THIS SOLVER'S OWN SUPPORT
			 * DECISION AT THIS SOLVER'S OWN POINTS.** ER-0: per element, the non-zero `( material, fraction )` pairs,
			 * the region they derive, and the fault count.
			 *
			 * **ONE IMPLEMENTATION, HERE, AND NOT RE-DERIVED BY A WRITER.** Two
			 * readers of "is this plasma" is how a written mask comes to
			 * disagree with the current that was integrated. So the predicate
			 * is meq::SourceIntegrator's: elementInPlasma() -- the fill and the
			 * exclusions -- and the normalised source's insidePlasma() at the
			 * TOTAL flux `psi_h + psi_c`, with whatever edge it currently
			 * carries, frozen or not. The points are the source rule's,
			 * `2k + OrderW + extra`, weighted by `ip.weight * |J|`, and `psi_c`
			 * is read from the integrator's own cache at them.
			 *
			 * **WITHOUT A SUPPORT THE PLASMA IS EVERYWHERE THE PLASMA TERM IS
			 * EVALUATED**: an unconfined or un-normalised source integrates its
			 * plasma term over all of `Omega_h` but the excluded elements, so
			 * that is where its plasma fraction is 1.
			 *
			 * **CONDUCTORS ARE GEOMETRIC**: MaterialTable::conductorContaining()
			 * at the same points, whatever the conductor model. A conductor
			 * wins a point over vacuum; a point that is plasma AND conductor
			 * is a FAULT, counted per element, and goes to the conductor.
			 *
			 * Computed on the host from the potential as it stands -- the
			 * converged answer after solve(), or whatever a caller wrote into
			 * potential() after prepare(). The element loop is threaded and
			 * each element writes only its own slot.
			 *
			 * @param table the materials; its coil rows' rectangles are what
			 *        conductor membership asks.
			 * @param points if given, receives every point in element order --
			 *        which is what lets a caller check that the points called
			 *        plasma here are the ones the plasma current was integrated
			 *        over.
			 * @throws std::logic_error before prepare().
			 */
			ElementMaterials elementMaterials(
				MaterialTable const &table,
				std::vector< ClassifiedPoint > *points = nullptr ) const;

			/**
			 * **elementMaterials()'s DECISION AT ONE POINT**, which that method
			 * makes at every quadrature point through this and nothing else:
			 * the material-table row a point of @a element at ( @a radius,
			 * @a z ) goes to, with the plasma judged at @a totalPsi.
			 *
			 * It is how a writer asks the classifier about a point that is not
			 * a quadrature point -- the `.nc`'s `node_material`, judged on the
			 * flux the grid carries (`psi* + psi_c`) -- without a second copy of
			 * the rule. ER-3.
			 *
			 * @param element  the element holding the point, whose fill and
			 *                 exclusions gate the plasma (elementInPlasma());
			 *                 for a point continued across the curved path's
			 *                 band, the element of its foot.
			 * @param totalPsi the PHYSICAL flux there: `psi + psi_c`.
			 * @param fault    if given, set when the point is plasma AND inside
			 *                 a conductor -- a fault, which goes to the
			 *                 conductor.
			 */
			int materialAt( MaterialTable const &table, int element,
			                double radius, double z, double totalPsi,
			                bool *fault = nullptr ) const;

			/**
			 * A REGION OF THE MESH THAT CAN NEVER BE PLASMA, BY ELEMENT
			 * ATTRIBUTE -- the far side of a vessel wall, a port, a pocket the
			 * mesh carries for the coils' sake.
			 *
			 * **WHY AN ATTRIBUTE AND NOT A POLYGON.** The support is re-decided
			 * on every sweep, so a geometric test would be a point-in-polygon
			 * per element per evaluation for an answer that cannot change: the
			 * wall does not move. The mesher already knows the geometry and can
			 * say so once, and this reads a lookup.
			 *
			 * **IT DOES NOT REPLACE THE FILL AND MUST NOT BE THOUGHT OF AS
			 * CONFINEMENT.** `psi_bnd` confines the plasma -- `F` is zero
			 * wherever `Psi <= 0` and that is the whole of it -- and
			 * PlasmaConnectivity separates the lobes of `{ Psi > 0 }` that a
			 * level set leaves connected. Both are about the SOLUTION. This is
			 * about the MACHINE, and it earns its place in exactly one place:
			 * where several O-points sit across a saddle and connectivity alone
			 * cannot say which of them is the plasma. Everywhere else it changes
			 * no answer and only bounds the fill's work.
			 *
			 * **IT IS HONOURED WITH OR WITHOUT A CONNECTIVITY FILL**, because it
			 * is not a connectivity statement: meq::PlasmaComponent::holds()
			 * tests it ahead of its own constant-true shortcut, so a source with
			 * no `ConfineToPlasma` still carries no current out here.
			 *
			 * Calling it with an empty list clears the exclusion. It may be
			 * called before or after prepare(); the mask is rebuilt from the
			 * mesh each time, and it survives the clear() that rebuilding the
			 * adjacency does.
			 *
			 * @param attributes  mesh ELEMENT attributes, as
			 *                    mfem::Mesh::GetAttribute() returns them.
			 * @throws std::invalid_argument if an attribute is not positive.
			 */
			void setPlasmaExclusion( mfem::Array< int > const &attributes );

			/// The attributes setPlasmaExclusion() last named, in the order
			/// given. Empty when it was not called.
			std::vector< int > const &plasmaExclusionAttributes() const;

			/// How many elements those attributes matched. Zero when none were
			/// named -- and zero when they were named and matched NOTHING, which
			/// is a configuration error the driver reports rather than a state
			/// this class refuses, since an attribute a mesh does not carry is
			/// a fact about the pair and not about either.
			int excludedElementCount() const;

			/// Which component an element is in, or -1 where it carries no
			/// plasma. For reporting on a fill rather than for the assembly.
			int plasmaComponentLabel( int element ) const;

			/// The seed's component number. For the same reason.
			int plasmaComponentSeedLabel() const;

			/**
			 * THE PRESSURE ANISOTROPY, ANISOTROPY-PLAN.md's AN-1: the operator
			 * becomes -div_bar( ( 1 - Delta )/R grad_bar psi ) = F/R, refs/AlphaGK.pdf
			 * eq (6.18). Delta is carried in the flux mass, ( R/( 1 - Delta ) q, v )
			 * in place of ( R q, v ), so **q BECOMES ( 1 - Delta )/R grad_bar psi**
			 * and flux() returns that; see its note.
			 *
			 * A meq::PositionAnisotropy keeps the flux mass a bilinear form, and both
			 * the linear and the Newton paths take it (AN-1). A Delta that reads
			 * psi (AN-2a) puts THE WHOLE flux mass on a non-linear flux law,
			 * mfem::MixedConductionNLFIntegrator with weight R/( 1 - Delta( psi ) ),
			 * whose Jacobian carries R Delta'/( 1 - Delta )^2 in the flux-potential
			 * block -- the whole of it, and not the linear R plus a correction,
			 * because MixedSystemForm::Reconstruct() refuses a law beside a flux mass
			 * with domain integrators. Under FieldLinearisation::Picard
			 * that block is zero, as the source's reaction term is.
			 *
			 * REFUSED, by buildForms(), at the first solve:
			 *  - 1 - Delta <= 0 at any vertex or flux-mass quadrature point, the
			 *    firehose limit. Refused rather than clipped. For a Delta that
			 *    reads psi it is checked on the SOLVED psi, by solve(), which
			 *    throws std::runtime_error naming the point;
			 *  - a Delta that reads psi beside a psi-independent source
			 *    (setSource( mfem::Coefficient & )), which takes the linear path;
			 *    pose it as a meq::Source with dFdPsi = 0. Argument::Flux beside
			 *    setSource( NormalisedSource &, double ), which is not measured;
			 *    Argument::NormalisedFlux WITHOUT it, having no labels to read;
			 *  - beside setExtension() or setExteriorCoupling(), unless Delta
			 *    VANISHES on the boundary of the mesh -- at every vertex and
			 *    face quadrature point. Both read q on Gamma_h as
			 *    grad_bar( psi )/R, which it is only where Delta = 0. A position
			 *    Delta is checked before assembly; a Delta that reads psi is
			 *    checked on the SOLVED psi, by solve(), as the firehose limit
			 *    is. Beside the extension a flux law takes a flux mass form
			 *    holding the extension's face integrator alone, which
			 *    MixedSystemForm::Reconstruct() treats as no form at all;
			 *  - under an mfem::Device, since the weight is a host coefficient
			 *    and the device path assembles R as a field;
			 *  - beside setPlasmaCurrent(), refused by solve(): the constraint
			 *    integrates F/R, which is the toroidal current only when Delta = 0
			 *    -- under it Delta* psi = ( grad psi . grad Delta - F )/( 1 - Delta ).
			 *
			 * BESIDE setConductorField() EVERY Delta, a position one included,
			 * goes on the flux law, and the law is AFFINE. The solved flux is
			 * the remainder's, u_p = -q_p in MixedSystemForm's sign, and the
			 * conductors' q_c is not divided by 1 - Delta, so the remainder's
			 * flux row carries a load:
			 *
			 *     R/( 1 - Delta ) u_p - ( Delta/( 1 - Delta ) ) grad_bar psi_c,
			 *
			 * with Delta read at the TOTAL psi_p + psi_c. A linear flux mass
			 * cannot carry the load into MixedSystemForm::Reconstruct(), which takes
			 * a law's value at zero flux and nothing on the linear mass's
			 * right-hand side. psi_c and its gradient are tabulated once per
			 * mesh at the law's own quadrature points; anywhere else they are
			 * evaluated.
			 *
			 * UNDER Argument::NormalisedFlux the bordered Newton's label columns
			 * are assembled: the source's dF/ds on the potential block, and the
			 * flux law's own d/ds on the flux block, dDelta/ds ( R u -
			 * grad_bar psi_c )/( 1 - Delta )^2 with dDelta/ds from
			 * Anisotropy::dDeltaDPsi() and Psi's dependence on the labels
			 * (assembleNormalisationColumn()), for a meq::FieldAnisotropy
			 * through its pressure's slope at fixed flux.
			 *
			 * A meq::FieldAnisotropy (AN-6a) IS ALWAYS A FLUX LAW. It hands
			 * mu0 Delta_p, and the law forms Delta = mu0 Delta_p/B^2 at the
			 * iterate's B = |q_total|/( 1 - Delta ), q_total = -( u_p - q_c )
			 * the TOTAL flux, by meq::fieldDelta(): so d Delta/d u is in the
			 * flux-flux block too, a rank-one addition to R/( 1 - Delta ),
			 * and the flux-potential block carries d Delta/d psi through
			 * mu0 Delta_p's dependence on its argument. Its checks are made on
			 * the solved answer alone: a point past fieldDelta()'s fold (no B
			 * carries the flux) is refused there, by solve(), as the firehose
			 * limit is; Gamma_h's condition is on mu0 Delta_p. postProcess()
			 * freezes Delta at the solved flux for the reconstruction, which
			 * otherwise linearises the law at zero flux, where there is no B.
			 * Beside setStabilisationFollowsAnisotropy() it is refused.
			 * The seed weights q by Delta at the guess's own B.
			 *
			 * @param anisotropyIn borrowed, and must outlive the solver.
			 * @throws std::logic_error after the forms are built, or if one is
			 *         already set.
			 */
			void setAnisotropy( Anisotropy const &anisotropyIn );

			/**
			 * THE HDG STABILISATION SCALED BY 1 - Delta, beside a position
			 * anisotropy: tau( x )( 1 - Delta( x ) ) on every face point, with tau
			 * whatever setTauScaling() chose. A constant Delta is EXACTLY the
			 * isotropic problem with tau/( 1 - Delta ) (MEASUREMENTS.md M-328), so
			 * this is what keeps the stabilisation in proportion to the diffusion
			 * it stabilises. Off by default: ANISOTROPY-PLAN.md AN-3a measures it.
			 * Host-only, as the anisotropy is. Refused at the first solve without
			 * a position anisotropy, and beside a meq::FieldAnisotropy, which
			 * reads B whatever its argument.
			 */
			void setStabilisationFollowsAnisotropy( bool follows );

			/**
			 * A STABILISATION THAT FOLLOWS THE REACTION (MEASUREMENTS.md M-348,
			 * M-349; TODO, "A stabilisation that follows the reaction"):
			 * tau( x, psi ) = max( tau_b( x ), theta |K|/( ( k + 1 )|dK| ) c+ )
			 * at every face point, with tau_b whatever setTauScaling() chose,
			 * c = (1/R) dF/dpsi at the iterate's own psi there, and |K|/|dK|
			 * the side's element. The element criterion c < ( k + 1 ) tau
			 * |dK|/|K| (CLAUDE_HDGGS.md, M-287, M-347) then holds with margin
			 * theta wherever the reaction would otherwise fold an element, and
			 * tau is tau_b exactly where it would not. theta is set by the
			 * fold: 6 < theta <= 8 on GF1's L0 k = 2 (M-349).
			 *
			 * The Jacobian is exact: EvalGrad() carries dtau/dpsi, and every
			 * border column F reads -- psi_ax, psi_bnd, the current scale, the
			 * midplane gauge's knots -- takes the face term directly
			 * (addReactionFaceColumns()). State dependent, so the face
			 * constraint goes on MFEM's live non-linear slot, which every
			 * batched and device face route declines: HOST ONLY, and under a
			 * Device the residual and gradient run on one core
			 * (DEVICE-PLAN.md section 8). Only on a non-linear source; refused
			 * beside setStabilisationFollowsAnisotropy().
			 *
			 * @param theta > 0, or 0 for off.
			 * @throws std::logic_error after the forms are built.
			 */
			void setTauFollowsReaction( double theta );

			/// setTauFollowsReaction()'s theta, 0 when off.
			double tauFollowsReaction() const;

			/**
			 * THE EXACT CUT RULE AT THE PLASMA EDGE (meq::CutPlasmaEdge,
			 * EDGE-NEWTON-PLAN.md CE-1 and CE-2), with @a edgeWeight its
			 * theta_Gamma. Callable before or after the forms are built, and
			 * between evaluations. The rule's parameters are left as they are;
			 * the overload below sets them. A solve with it on runs the bordered
			 * loop, its linearisation chosen per step by setLinearisationPolicy()'s
			 * policy, under Globalisation::None or BorderedPicardThenNewton.
			 *
			 * **UNDER A DEVICE THE CUT ELEMENTS ARE meq::DeviceCutRoute'S**
			 * (EDGE-NEWTON-PLAN.md section 5.3), and the rule is refused where
			 * that route cannot take it: a build without device kernels, a
			 * source with no POD form, a degree above 4, a depth cap above the
			 * device's stack; the consumers with no device quantity yet refuse
			 * when they are reached (the q-driven rows and integrals, the
			 * retained linearisation's source term, a policy's stiffness).
			 * Beside the conductor split the level set is psi_p,h + I_r psi_c,
			 * the conductor flux's interpolant (EDGE-NEWTON-PLAN.md section
			 * 1.2, SourceIntegrator::buildConductorInterpolant()). Refused
			 * at the next assembly for a source that does not admit it
			 * (NormalisedSource::admitsCutEdge()), a box whose |z| ends
			 * straddle an element, and setTauFollowsReaction() beside XP-3's
			 * X-point border (the X-point element's split) or under a
			 * Device. Beside a normalisation border the
			 * borders' columns and rows carry their edge parts (CE-3).
			 *
			 * @throws std::logic_error under a Device;
			 *         std::invalid_argument for a weight outside [ 0, 1 ].
			 */
			void setCutPlasmaEdge( bool enabled, double edgeWeight = 1.0 );

			/**
			 * THE CUT RULE WITH ITS PARAMETERS: @a settings entire, the rule's
			 * orders, depth and tolerance included, each unset one derived
			 * (meq::CutPlasmaEdge). With `enabled` false it only records them,
			 * which is how the driver hands the run file's
			 * `[discretisation.cut]` keys over; refused as the overload above
			 * when `enabled` is true.
			 *
			 * @throws std::invalid_argument for a weight outside [ 0, 1 ], an
			 *         interface order outside [ 1, 16 ], a negative volume
			 *         degree or depth, a tolerance that is not positive, a
			 *         conductor interpolant's degree below 1 or above a degree
			 *         of the built space, or a construction meq::CutRule
			 *         cannot build at a degree of the built space;
			 *         std::logic_error as above.
			 */
			void setCutPlasmaEdge( CutPlasmaEdge const &settings );

			/// setCutPlasmaEdge()'s settings.
			CutPlasmaEdge const &cutPlasmaEdge() const;

			/**
			 * THE ELEMENTS BOTH OF A BOX'S LABELS CUT AT @a state (a whole
			 * state(), its potential block read), at the labels the source
			 * holds: what the cut rule refuses to integrate
			 * (EDGE-NEWTON-PLAN.md section 1.9). Empty off a box, or with the
			 * cut rule off. The bordered solve asks at every residual it
			 * evaluates and stops, or under the diagnostic
			 * CutPlasmaEdge::doublyCutStops = false rejects the trial, where
			 * this is not empty. Under a Device K1 on every candidate
			 * (DeviceCutRoute::doublyCut()), only the indices crossing;
			 * otherwise a threaded host loop.
			 */
			std::vector< int > doublyCutElements( mfem::Vector const &state ) const;

			/**
			 * THE ELEMENTS ONE LABEL CUTS INTO MORE THAN ONE ARC AT @a state:
			 * those whose cutting label crosses their boundary four times or
			 * more (SourceIntegrator::labelCrossings(), the certificate's own
			 * Bernstein form, exact), ascending (EDGE-NEWTON-PLAN.md
			 * section 1.9). Empty with the cut rule off. Under a Device K1
			 * counts the crossings beside its classification
			 * (DeviceCutRoute::multiArc()), only the indices crossing;
			 * otherwise a threaded host loop.
			 */
			std::vector< int > multiArcElements( mfem::Vector const &state ) const;

			/// The last bordered solve's residual evaluations that met a doubly
			/// cut element, and every element met, ascending: the measurement of
			/// a transient one under CutPlasmaEdge::doublyCutStops = false.
			int doublyCutEvaluations() const;
			std::vector< int > const &doublyCutSeen() const;

			/// The last bordered solve's residual evaluations that met an element
			/// one label cuts into several arcs, and every element met, ascending.
			int multiArcEvaluations() const;
			std::vector< int > const &multiArcSeen() const;

			/// How many times the last bordered solve handed a cut element's
			/// rule motion from one reader to the next at one iterate
			/// (CutPlasmaEdge::shareRuleMotion): zero with it off.
			long ruleMotionReuses() const;
			/// How many times the last bordered solve handed a cut element's
			/// rule from one pass to the next at one iterate rather than
			/// building it again (CutPlasmaEdge::shareRuleMotion): zero with
			/// it off.
			long ruleReuses() const;

			/// The X-point element's split the cut rule reads
			/// (EDGE-NEWTON-PLAN.md section 1.6), as the bordered loop last
			/// set it: at the X-point of the last state it evaluated, and none
			/// (a negative element) without XP-3 and the cut rule.
			XPointSplit const &xPointSplit() const;

			/**
			 * THE RESIDUAL'S OWN RULE ON ONE ELEMENT, for a consumer that
			 * integrates over the plasma (EDGE-NEWTON-PLAN.md section 5.1): true,
			 * with @a rule the cut rule's inside, outside and surface points in
			 * reference coordinates, where the cut rule is in force and certifies
			 * @a element cut at the element potential @a elfun; false otherwise,
			 * where the consumer's fixed rule and the source's gate agree with
			 * the certificate. Reentrant; host only: under a Device the
			 * solve's consumers take meq::DeviceCutRoute instead. Valid once
			 * the forms are built.
			 */
			/// With @a motion, @a rule carries its own derivative
			/// (SourceIntegrator::cutElement()).
			bool cutRuleAt( int element, mfem::Vector const &elfun, CutQuadrature< mfem::real_t > &rule,
			                bool motion = false ) const;

			/**
			 * THE CUT RULE'S DEVICE ROUTE, AS COUNTED (EDGE-NEWTON-PLAN.md
			 * section 5.3): how many evaluations it served, and over its life
			 * how many cut elements K3 overflowed and how many the host
			 * classified (the X-point's patch) -- each of those built and
			 * integrated on the host. Zero without a Device.
			 */
			long cutDeviceEvaluations() const;
			long cutDeviceOverflows() const;
			/// The cut elements the order ladder's first rung would refine on
			/// the device route, built and climbed on the host
			/// (DeviceCutRoute::climbTotal()).
			long cutDeviceClimbs() const;
			long cutHostClassified() const;
			/// The most volume points one cut element's rule carried on the
			/// device (DeviceCutRoute::largestPoints()).
			int cutDeviceLargestPoints() const;
			/// The route itself, for CutRouteTests and the parity cases.
			DeviceCutRoute const &cutDeviceRoute() const;

			/**
			 * THE RESIDUAL ESTIMATOR'S CUT TERMS ON THE DEVICE
			 * (ADAPTIVE-SESSION-PLAN.md AS-5): the route located at the
			 * solved potential, then on every cut element whose rule K3
			 * built, L2's `sum w |det J| ( F/R + div q_h )^2` over the inside
			 * and outside rules and L1's `max |[F]|/( R |B| )` over the
			 * surface rule (meq::CutEstimatorInputs), of the potential in use
			 * @a psi (psi* or psi_h) and the flux @a flux, B carrying the
			 * conductors' field under the split. The served elements in
			 * @a elements, their terms beside them; every other element is
			 * the caller's host loop's (K3's overflow, the host-classified).
			 * False, nothing served, where the cut rule's device route is not
			 * in force or cannot take @a psi's degree.
			 */
			bool cutEstimatorTerms( mfem::GridFunction const &psi, mfem::GridFunction const &flux,
			                        std::vector< int > &elements, std::vector< double > &divergence,
			                        std::vector< double > &worst ) const;
			/// Every cut element's terms from the host's own element assembly,
			/// through the same hook (DeviceCutRoute::setHostTerms()): the
			/// instrument that separates upstream's hook from K3 and K4.
			void setCutHostTerms( bool all );

			/// The field a cut element's points read: @a elfun, the element's
			/// potential, plus the conductor flux's interpolant I_r psi_c there
			/// under the conductor split (SourceIntegrator::
			/// buildConductorInterpolant()), so that a consumer of cutRuleAt()'s
			/// rule evaluates the level set's own polynomial, the total flux,
			/// at its points. @a elfun itself without the split.
			mfem::Vector cutRuleField( int element, mfem::Vector const &elfun ) const;

			/// The anisotropy setAnisotropy() gave, or null.
			Anisotropy const *anisotropy() const;

			/// The meq::PressureSource setSource() was handed, itself or inside
			/// a wrapper, or null.
			PressureSource const *pressureSource() const;

			/**
			 * A STATE'S PLASMA, POINT BY POINT, a group an element: a lattice, its
			 * corners included, of every element the plasma may be in, psi_N
			 * between the labels given, which runs past them on an element a
			 * label crosses. B is | q |, or the B that carries it by @a law, the
			 * state's own, whatever this solver's source is. What a pressure's
			 * table is made to hold (meq::pressureSamples()). Host.
			 * @throws std::logic_error before a solve, and
			 *         std::invalid_argument for a state of another size.
			 */
			std::vector<std::vector<StatePoint>> plasmaPoints( mfem::Vector const &state, double psiInner,
			                                                    double psiBoundary,
			                                                    PressureSource const *law = nullptr ) const;

			/**
			 * THE ANISOTROPY AT A POINT OF THE ANSWER: ( R, z ) with @a psi the
			 * TOTAL flux there (psi_c added beside setConductorField()), read
			 * as the flux law reads it, at the labels the solve last set. Its
			 * Delta is anisotropyAtFlux()'s or anisotropyAtField()'s, which is
			 * what an output divides out of q, ( 1 - Delta )/R grad psi under
			 * setAnisotropy(), to report B. Nothing without an anisotropy.
			 * @param slopes  whether byPsi, byRadius and byZ are wanted.
			 * @throws std::logic_error for slopes the anisotropy does not give.
			 */
			AnisotropyPoint anisotropyPoint( double radius, double z, double psi, bool slopes = false ) const;

			/// The Dirichlet datum g_D for psi on Gamma. Non-homogeneous data is
			/// the normal case: the level set psi = 0 is the plasma boundary, but a
			/// benchmark on a rectangle cut out of an exact equilibrium is not.
			///
			/// **THIS IS THE DATUM FOR THE PHYSICAL `psi`, AND IT KEEPS THAT
			/// MEANING UNDER THE CONDUCTOR SPLIT.** A caller
			/// supplies `psi|_Γ` exactly as before; when setConductorField() is
			/// in use what is actually projected onto `Γ` is
			/// `psi|_Γ − psi_c|_Γ`, because the solved field is the remainder.
			/// **The shift is this class's and not the caller's**, so a
			/// configuration that gains a conductor field does not also have to
			/// change its boundary data — and one that subtracted `psi_c`
			/// itself would double-count it, which converges to a plausible
			/// wrong answer rather than failing.
			void setBoundaryData( mfem::Coefficient &boundaryIn );

			/**
			 * Start Newton from @a psiGuess rather than from the Dirichlet data
			 * alone. Borrowed; it must outlive the next solve().
			 *
			 * WHY THIS EXISTS. Every source of
			 * refs/HDG-GradShafranov-Adaptive.pdf sections 4.2 to 4.5 satisfies
			 * F( R, 0 ) = 0, so with homogeneous Dirichlet data psi == 0 SOLVES
			 * the discrete problem. Newton starts from the Dirichlet data, lands
			 * on that branch, and stops in zero iterations with an identically
			 * zero residual -- which looks exactly like success. GS-1's
			 * Algorithm 2 opens `psi^0 ; // Non-trivial initial guess` for this
			 * reason and no other.
			 *
			 * WHERE THE GUESS ACTUALLY GOES, which is not where it looks.
			 * Newton's unknown is the TRACE: solve() runs it on the condensed
			 * system and the volume unknowns are recovered afterwards. So a guess
			 * written as psi( R, z ) has to reach M_h, and it does through an
			 * L2( e ) projection onto each face -- see projectOntoTrace() in the
			 * .cpp, and note that GridFunction::ProjectCoefficient does NOT do
			 * this: it loops over volume elements and never touches a face dof.
			 *
			 * The potential block is seeded too. That is not for Newton, which
			 * never reads it, but for MFEM's ELEMENT-LOCAL non-linear solves,
			 * which iterate from whatever the block vector holds. Whether it
			 * helps them is an open question -- see CLAUDE.md on the pressure
			 * pedestal -- and it is free to try.
			 *
			 * ORDER MATTERS. The Dirichlet datum is applied AFTER the guess, so
			 * the boundary condition always wins on essential dofs. A guess that
			 * disagrees with g_D there is simply overwritten rather than fought
			 * over.
			 *
			 * Ignored on the linear path, where the solve is direct and a
			 * starting point means nothing.
			 *
			 * **WHAT THIS GUESS IS A GUESS *AT* DEPENDS ON WHETHER
			 * setConductorField() IS IN USE, AND THE FILE CANNOT TELL YOU
			 * WHICH.** The solver seeds the field it solves for. Without a
			 * conductor field that is `psi`; with one it is the remainder
			 * `psi_p`, and a guess at the physical flux would be wrong by
			 * `psi_c` — which on a machine case is not a small number.
			 *
			 * **THIS IS ALLOWED RATHER THAN REFUSED**, because a caller
			 * restarting one split run from another is doing exactly the right
			 * thing and the meanings line up: a `.gf` written under a split
			 * holds `psi_p` and is read back as `psi_p`. What is not checkable
			 * is the mismatch — a guess written without a split and read with
			 * one, or the reverse — because `mfem::GridFunction::Save()` has no
			 * slot to record which it was; the `.nc` restart, which carries the
			 * conductor table, is the format that fixes it (CLAUDE_FB.md, *The
			 * `.gf` cannot say it holds a remainder, so the `.nc` is the
			 * restart*).
			 *
			 * **SO THE OBLIGATION IS ON THE CALLER TO SAY SO.**
			 * guessIsRemainder() reports which meaning is in force, for a
			 * driver to warn on; this class does not print.
			 */
			void setInitialGuess( mfem::Coefficient &psiGuess );

			/// Is the initial guess a guess at the REMAINDER `psi_p` rather
			/// than at the physical flux `psi`? True exactly when
			/// setConductorField() is in use.
			///
			/// **It exists so that a driver can say so loudly**, which matters
			/// because a `.gf` cannot record which of the two it holds and the
			/// two differ by `psi_c`. `src/meq/Run.cpp` is where the warning
			/// belongs — the library prints nothing, by a convention this class
			/// keeps and which `newtonResiduals()` is the model for.
			bool guessIsRemainder() const;

			/// The same, from a potential computed elsewhere -- a previous solve
			/// on this or another mesh. Borrowed; it must outlive the next
			/// solve(). Evaluated through a GridFunctionCoefficient, so a guess
			/// on a DIFFERENT mesh needs the caller to have transferred it first.
			///
			/// AND THIS OVERLOAD SEEDS THE FLUX AS WELL, WHICH THE COEFFICIENT
			/// ONE STRUCTURALLY CANNOT. Under NonlinearOrdering::NPC `q` is an
			/// unknown, so a state carrying the right `psi` and `q = 0` is
			/// inconsistent in exactly the row that couples them: the flux row
			/// reads `( R q, v ) + ( psi, div v ) - < psihat, v.n >`, which at
			/// `q = 0` is the whole of `( grad psi, v )` and dominates the
			/// initial residual. A GridFunction can be differentiated and a bare
			/// Coefficient cannot, which is why the seed lives here.
			///
			/// It is a WEIGHTED projection, `( R q_h, v ) = ( grad psi_g, v )`
			/// element by element, and not `q = ( 1/R ) grad psi` interpolated at
			/// the nodes. Two reasons, and the second is the load-bearing one:
			/// the weighted form IS the flux row of the residual, so it makes the
			/// state consistent rather than merely close; and `1/R` is singular
			/// on the axis, which is where FB-A's domain reaches and where a
			/// nodal interpolation would divide a numerical zero by zero. The
			/// weight `R` removes the singularity instead of guarding it.
			void setInitialGuess( mfem::GridFunction const &psiGuess );

			/// Forget the guess; the next solve() starts from the Dirichlet data
			/// alone, which is the default.
			void clearInitialGuess();

			/// True once setInitialGuess() has been called and not cleared.
			bool hasInitialGuess() const;

			/**
			 * Carry a homogeneous Dirichlet datum from the curved Gamma to the
			 * polygonal Gamma_h, by extension from the subdomain.
			 *
			 * @param pathIn          the transferring paths. Borrowed; it must
			 *                        outlive the solver. Any mfem::TransferPath
			 *                        will do -- LevelSetPath is the family the a
			 *                        priori analysis is written for, and
			 *                        VertexConePath is the general one MEQ's
			 *                        benchmark uses, because a flux surface has no
			 *                        closest-point map in closed form.
			 * @param gammaHMarkerIn  the boundary attributes of Gamma_h, the part
			 *                        of the mesh boundary that SubMesh had to
			 *                        generate. Attributes NOT marked here are
			 *                        treated as fitted and keep the essential
			 *                        trace condition, so a domain with both kinds
			 *                        of boundary works.
			 * @param lineOrderIn     order of the quadrature along a path;
			 *                        negative takes twice the element order plus
			 *                        two, which is HDGExtensionIntegrator's own
			 *                        default.
			 *
			 * WHAT THIS CHANGES, which is more than it looks.
			 *
			 * On a marked face psihat is no longer an unknown with an essential
			 * value. It is phi_h, and phi_h depends on the flux, so the datum
			 * splits: g( a( x ) ) is data and the line integral is an operator.
			 * For MEQ g == 0 on Gamma -- the plasma boundary IS the level set
			 * psi = 0 -- so the data half vanishes identically and only the
			 * operator half is left, which is
			 * refs/HDG-GradShafranov-Adaptive.pdf eq (14). That is why this takes
			 * no datum: a non-homogeneous g would need
			 * < g o a, v.n > on the flux right hand side as well, which
			 * mfem::PathTraceCoefficient supplies and nothing here calls for yet.
			 *
			 * The operator half goes on the flux mass form as an
			 * HDGExtensionIntegrator, where it is local to the element owning the
			 * face and the hybridization never sees it -- which is why the weak
			 * route costs nothing structural and the essential-trace route would.
			 *
			 * Two things come OFF a marked attribute in exchange. The HDG
			 * stabilisation does, so tau is zero on Gamma_h: it is
			 * < tau( psi_h - psihat_h ), w >, and psihat_h there is not the datum
			 * any more. Leave it on and the method loses an order at k = 1 and two
			 * at k = 2 -- measured, see
			 * tests/convergence/ExtensionConvergence.cpp. And the flux constraint
			 * does, so B's boundary face integrator is registered on the fitted
			 * attributes only: there is no trace unknown on Gamma_h to constrain.
			 *
			 * The trace dofs of those faces stay in the essential list all the
			 * same, at zero, because SetEssentialBC is still given every attribute.
			 * Measured, that is inert -- the answer does not change in any digit
			 * without it, and the reduced matrix has no zero row either way -- but
			 * it is what keeps the one combination that does NOT work from arising:
			 * with the flux constraint registered on Gamma_h AND nothing pinning
			 * the dofs it constrains, psihat_h becomes a free unknown answering
			 * < qhat_h.n, mu > = 0, a natural condition, and the error reaches
			 * 5e13.
			 *
			 * So trace() is NOT psihat on Gamma_h. The datum actually imposed
			 * there is phi_h, and it is never stored.
			 *
			 * miniapps/hdg/extension.cpp in the MFEM tree is the worked driver
			 * this follows.
			 */
			void setExtension( mfem::TransferPath &pathIn,
			                   mfem::Array<int> const &gammaHMarkerIn,
			                   int lineOrderIn = -1 );

			/// True once setExtension() has been called.
			bool isExtended() const;

			/**
			 * The Dirichlet datum `phi_h` ACTUALLY IMPOSED on `Gamma_h`, as a
			 * Coefficient to be evaluated on a face of it.
			 *
			 * THE TRACE UNKNOWN IS NOT THIS. On `Gamma_h` the trace dofs are
			 * pinned to zero because nothing references them, and what the solve
			 * really imposes is `phi_h = g( a( x ) ) + L_e( q_h )` -- a value
			 * transferred along a path from the true boundary, which is never
			 * stored anywhere. Anything that wants to compare against the
			 * imposed condition, rather than against the zero standing in for
			 * it, has to rebuild it, and this is that. meq::ResidualEstimator's
			 * eta_5 is the caller that needs it.
			 *
			 * IT IS BUILT FROM THE RAW FLUX BLOCK AND NOT FROM flux(), WHICH IS
			 * THE ONE THING TO GET RIGHT HERE. `mfem::PathLiftCoefficient`
			 * evaluates the same `HDGExtensionIntegrator` the assembly used, so
			 * it wants the same convention that integrator was assembled
			 * against: `MixedSystemForm`'s block, which holds `-q`. `flux()` is a copy
			 * with the sign undone and would give a lifting of the wrong sign --
			 * a silent error, since the result stays smooth and merely converges
			 * to the wrong datum.
			 *
			 * @param g  the datum on the TRUE boundary as a function of position,
			 *           NOT its negation, and NOT the boundary-data Coefficient:
			 *           `mfem::PositionFunction` is evaluated at a bare point,
			 *           which a Coefficient cannot be. Defaults to zero, which is
			 *           MEQ's fixed-boundary problem and every case in the suite.
			 *
			 * @throws std::logic_error on the fitted path, where there is no path
			 *         family and no datum to transfer.
			 */
			std::unique_ptr<mfem::Coefficient> transferredDatum(
				mfem::PositionFunction g = mfem::PositionFunction() );

			/// Which non-linear solver drives the trace system.
			enum class Globalisation
			{
				/// mfem::NewtonSolver: full steps, no line search. Quadratic when
				/// it works, and it is what every rate in the suite was measured
				/// with.
				None,
				/// KINSolver( KIN_LINESEARCH ): Newton with SUNDIALS' line search
				/// backtracking. For the stiff GS-2 sources whose element-local
				/// solves an undamped step drives out of their basin.
				LineSearch,
				/// KINSolver( KIN_NONE ): the same machinery taking full steps, so
				/// that a difference between None and LineSearch can be attributed
				/// to the line search rather than to SUNDIALS.
				KinsolNoLineSearch,
				/// KINSolver( KIN_FP ) with Anderson acceleration: the papers'
				/// own method. F is evaluated at the previous iterate, so the
				/// potential block is LINEAR and every element-local elimination
				/// is a linear solve -- which is the whole point, see CLAUDE.md
				/// under "Why MEQ's Newton struggles". Depth from
				/// setAndersonDepth().
				AndersonPicard,
				/// The same fixed point without acceleration, for the comparison
				/// that says whether Anderson is doing the work. Measured
				/// undamped Picard stalls on the pedestal, so expect this to.
				PicardOnly,
				/// Anderson-accelerated Picard to walk the iterate into Newton's
				/// basin, then plain Newton from there for the quadratic endgame.
				///
				/// **This is the route for a COARSE MESH.** On GS-2 section 4.3 at
				/// k = 1, h = 0.05 Newton from the Dirichlet ramp fails at 60,
				/// while from the converged Picard state it finishes in FOUR
				/// iterations at observed order 2.01, agreeing with Picard's own
				/// answer to 4.7e-10. That agreement is what makes it a handoff
				/// rather than a change of problem, and
				/// picardThenNewtonRecoversQuadraticOrder asserts it.
				///
				/// **It is not the only route to those cases, and usually not the
				/// one to prefer.** Sections 4.2, 4.3 and 4.5 are under-resolved
				/// rather than stiff: raw Newton solves all three in 7 to 17
				/// iterations once resolved, and both refining h and raising k cure
				/// them independently. Reach for refinement when it is available.
				/// What this is for is the initial solve of an adaptive run, which
				/// must happen before there is an estimator to refine with.
				///
				/// It does not rescue section 4.4, the current hole, which fails at
				/// every order and mesh tried up to k = 3, n = 48. That one's
				/// problem is the trivial branch, not the iteration.
				///
				/// Picard's job here is NOT to solve the problem. Section 4.5
				/// converges at both orders from a Picard state that never met its
				/// own tolerance, so this is a globalisation, not a two-solver
				/// pipeline. Stage 1 failing to converge is therefore not an error
				/// and does not stop stage 2.
				///
				/// It is not a cheap option: stage 1 spent 122 to 290 iterations on
				/// the cases above, each a full linear solve. Reach for it when
				/// Globalisation::None fails, not before.
				///
				/// **Do not replace the tolerance with an iteration budget.** The
				/// handoff is not monotone in Picard effort -- on 4.5 at k = 1,
				/// budgets of 400 and 3 converge while 40 and 10 fail, and on 4.3
				/// at k = 1 a budget of 3 diverges to 1e4. A budget tuned on one
				/// mesh will betray you on the next; Picard's own tolerance is the
				/// trigger that worked wherever it was reached.
				PicardThenNewton,
				/// **THE SAME HANDOFF WITH THE BORDERS KEPT, and the only
				/// globalisation the bordered path has.**
				///
				/// Every other value on this list is refused once psi_ax is an
				/// unknown -- the KINSOL ones drive a residual of their own and
				/// the two Picard ones build no Jacobian to border. This one is
				/// built the other way round: the border, its elimination, its
				/// Armijo loop and its augmented norm are untouched, and the
				/// ONLY thing that moves is which linearisation the field block
				/// of the Jacobian carries. See meq::FieldLinearisation.
				///
				/// Phase 1 runs with FieldLinearisation::Picard to a loose
				/// target -- setBorderedPicardTolerance(), 1e-3 relative by
				/// default -- and phase 2 runs the ordinary bordered Newton from
				/// the state it reached. Both phases are iterations of ONE loop
				/// inside solveWithNormalisation(), which is what makes the
				/// handoff lossless: the flux, the potential, the trace and
				/// every border unknown carry across unchanged, where a handoff
				/// through two calls to solve() would re-prepare and seed the
				/// flux block at zero.
				///
				/// **IT IS PICARD IN THE FIELD AND NEWTON IN THE BORDERS,
				/// SIMULTANEOUSLY.** That is what distinguishes it from the two
				/// things it is easily confused with, both of which are already
				/// measured and dead: Normalisation::Decoupled is the OPPOSITE
				/// split -- Newton on the field, Picard on the border -- and
				/// it stalls at 8.239e-02 after 15 iterations where the coupled
				/// one reaches 4.447e-15 in 4; and a Picard on the frozen
				/// normalisation outside the border (the driver's removed
				/// PicardSweeps) hands an UNBORDERED solver a different
				/// problem, which fixed none of the six cold bordered
				/// failures and turned three of them into silent wrong answers.
				///
				/// **What it can and cannot be expected to fix.** The fixed
				/// point is unchanged, so it helps only by having a different
				/// basin. Against M-117's classification that is the one fatal
				/// step and the chronic case -- where A_lin is invertible and
				/// A_lin - K is what goes near-singular -- and NOT the X-point
				/// excursion, which no field-block preconditioner restrains.
				/// Three of six is the predicted maximum, not a partial success.
				///
				/// Reactive only, like every other value here: reach for it when
				/// Globalisation::None has been observed to fail.
				BorderedPicardThenNewton
			};

			/// True when the potential block is assembled non-linearly, which is
			/// every path with a meq::Source, the Picard ones included.
			bool usesNonlinearForms() const;

			/**
			 * Choose the non-linear solver. Globalisation::None is the default and
			 * is what every convergence rate in the suite was measured with.
			 *
			 * KINSOL IS NOT QUITE A DROP-IN, despite mfem::KINSolver deriving from
			 * mfem::NewtonSolver, and the difference is silent. NewtonSolver::Mult(
			 * b, x ) solves oper( x ) - b = 0; KINSolver::Mult ignores its first
			 * argument entirely -- it is unnamed in the signature -- and solves
			 * oper( x ) = 0. MEQ's trace right hand side is not zero, so the
			 * residual has to be shifted before KINSOL sees it. solve() wraps it;
			 * see ShiftedResidual in the .cpp.
			 *
			 * @throws std::logic_error if a KINSOL option is asked for and MFEM was
			 *         built without MFEM_USE_SUNDIALS, rather than silently falling
			 *         back to an undamped Newton and reporting rates for a solver
			 *         nobody asked for.
			 */
			void setGlobalisation( Globalisation choice );

			/// Which solver solve() will use.
			Globalisation globalisation() const;

			/**
			 * WHETHER THE AXIS CONSTRAINT ROW CARRIES ITS ENVELOPE POSITION
			 * TERM. **It does not by default, and that is a MEASUREMENT rather
			 * than an omission.**
			 *
			 * `C_Ax = s - psi_h( x* )` with `x*` a root of `q_h`, so its
			 * derivative has two terms and the row assembles one. Dropping the
			 * other is exact only if `grad psi_h( x* ) = 0`, which holds for the
			 * CONTINUOUS fields and not for the discrete ones: `R q_h -
			 * grad_bar psi_h` is the local lifting of the trace jump, so it is
			 * `O( h^k )`. MEASUREMENTS.md M-120 measures the dropped term at
			 * **0.03 to 0.16 per cent** of the row it sits beside.
			 *
			 * **AND ASSEMBLING IT IS MEASURED HARMFUL, WHICH IS M-121.** It is
			 * written and it is correct -- XP-3's endgame improves and its
			 * answer does not move -- and turning it on costs
			 * `FreeBoundaryCoupling`'s physical fixture one of its five limiter
			 * radii. The likely reason is M-120's OTHER finding: `C_Ax` is
			 * discontinuous in the flux, jumping when the axis crosses a face,
			 * so a Jacobian that describes the smooth part more exactly
			 * describes a function that is not differentiable. Sharpening a
			 * derivative of a jumping function is not obviously an improvement,
			 * and here it is measurably not one.
			 *
			 * THE BORDER FOLD DOES NOT MOVE THIS. It
			 * carries the row's flux half as its second unknown `eta`, but it
			 * folds only where `psi_ax` is the one border -- never on the
			 * free-boundary cases that lose -- and there it is exact algebra:
			 * the envelope row folded and unfolded take the same steps. Where
			 * that one border is all there is, the row wins (HighBetaConvergence's
			 * `nu = 4` rows 10, 9, 8 steps to 6, 7, 7 in double); with a
			 * `psi_bnd` beside it, it still loses a limiter radius.
			 *
			 * This is therefore a knob of exactly `BorderColumn`'s kind: it
			 * changes the Jacobian and cannot change the fixed point, so it
			 * changes the WORK and not the answer. It is not a TOML key, for the
			 * reason `Globalisation` is not.
			 */
			enum class AxisRow
			{
				/// The envelope position term dropped: the axis constraint then
				/// converges linearly, 0.09 to 0.13 a step where grad psi_h at
				/// the root is not small (M-410).
				PositionDropped,
				/// The full derivative -- `-shape( x* )` on the axis element's
				/// potential dofs and `-w_d phi_j( x* )` on its flux dofs, with
				/// `w = ( grad q_h )^-T grad psi_h`. Empty on the flux dofs at a
				/// degenerate axis, where `grad q_h` cannot be inverted and
				/// `d( x* )/du` is genuinely unbounded.
				WithEnvelope,
				/// The default: PositionDropped until the bordered Newton takes
				/// a full step that cuts the merit tenfold, WithEnvelope from
				/// then on. From the first step the envelope is exact and
				/// further from the answer is worse: it broke machine-c-mast,
				/// where the adaptive row converges in fewer steps (M-410).
				Adaptive
			};

			/// @see AxisRow. Reactive and diagnostic, not a performance key.
			void setAxisRow( AxisRow choice );

			/**
			 * FIND THE UP-DOWN SYMMETRIC SOLUTION, by projecting every iterate
			 * onto the symmetric subspace. Off by default.
			 *
			 * **THIS IS A STATEMENT ABOUT WHICH EQUILIBRIUM IS WANTED, NOT A
			 * PERFORMANCE KEY**, and it is exposed for the same reason
			 * `[boundary.xpoint]`'s seed is: a free boundary has more than one
			 * solution and something has to say which. What it replaces is
			 * WORSE than itself -- seeding one null of a double null asks the
			 * user to break a symmetry the machine does not break, and MEQ then
			 * picks whichever saddle its search wanders to.
			 *
			 * **MEASURED on freegsnke's MAST-U, whose applied field is up-down
			 * symmetric to 2.4e-10** -- every conductor pair carries identical
			 * current and the one antisymmetric pair, P6, is at 1.9e-4 A
			 * against a 1.6e6 A solenoid. Its two nulls sit at `+-1.09716964`
			 * at IDENTICAL flux. Asked to follow one of them from a seed, MEQ
			 * converges in 9 iterations to a null **1.574 m away on the other
			 * side** and a `psi_ax` 3.5x the reference: M-26's hazard reached by
			 * an arbitrary tiebreak on an exact symmetry.
			 *
			 * **AND IT IS ALSO THE VERTICAL INSTABILITY'S CURE**, which is why
			 * it is worth more than the convenience. DIII-D's forward Picard grows
			 * x10 every 20 passes in `Zaxis` and is converged by one antisymmetric current combination at
			 * under a milliamp -- the unstable mode IS the antisymmetric one,
			 * and projecting it out removes it rather than damping it.
			 * freegsnke reaches for the same tool and says so in its own
			 * source: it symmetrises its first three Picard updates by default,
			 * commented *"this combats the instability of picard iterations"*.
			 *
			 * **IT REFUSES RATHER THAN PROJECTING AN ASYMMETRY AWAY.** A mesh
			 * whose dofs do not mirror, or conductors whose currents do not,
			 * would have their asymmetry silently deleted -- which is a
			 * different machine solved without saying so. Both are checked and
			 * both throw.
			 *
			 * @throws std::logic_error at solve time if the mesh is not
			 *         mirror-symmetric about `z = 0`.
			 */
			void setUpDownSymmetry( bool wanted );

			/// setUpDownSymmetry().
			bool upDownSymmetry() const;

			/**
			 * REGULARISE THE DENSE BORDER SOLVE, Levenberg-style, so that a
			 * near-singular Schur complement gives a DAMPED step instead of an
			 * infinite one.
			 *
			 * Both default to zero, which is off and leaves the solve
			 * bit-identical: at zero the existing exact inverse is taken, not a
			 * regularised path with a zero parameter.
			 *
			 * **WHY, AND IT IS NOT SPECULATIVE.** `machine-c-mast-shaped`
			 * throws *"the bordered Jacobian is
			 * singular in ( psi_ax, psi_bnd, a )"* under
			 * Globalisation::BorderedPicardThenNewton -- with the field block
			 * replaced by something that cannot be singular, what was left
			 * singular was the BORDER. CLAUDE_FB.md, *The cold failures are three
			 * different things*, names the mechanism: `M_ij = D_ij - b_i.z_j` degenerating as
			 * the X-point and `psi_bnd` rows collapse onto each other.
			 *
			 * **THE FORM IS freegsnke'S, ADAPTED FOR UNITS.** freegsnke solves
			 * `( G^T G + reg ||R_0||^2 ) c = G^T( -R_0 )`, where the Gram matrix
			 * makes `||R_0||^2` dimensionally right. MEQ's `dense` is a Schur
			 * complement rather than a Gram matrix, so the same trick is applied
			 * to ITS normal equations:
			 *
			 *     ( M^T M + lambda^2 ( I + P ) ) x = M^T b
			 *
			 * with `lambda = l2 * ||M||_F * min( 1, merit/reference )`. The
			 * relative merit is what makes it VANISH at convergence, so it
			 * cannot cost the quadratic endgame; the Frobenius norm is what
			 * makes it scale free.
			 *
			 * @param l2 Tikhonov coefficient. A few times 1e-3 is a starting
			 *        point; zero is off.
			 * @param collinearity weight on `P`, the per-row penalty
			 *        `max_j ( 1/( 1 - |cos( M_i, M_j )| )^2 ) - 1`, which
			 *        punishes exactly the rows that have gone parallel. Zero
			 *        leaves `P` out, which is the plain Levenberg form.
			 *
			 * @throws std::invalid_argument if either is negative or not finite.
			 */
			void setBorderRegularisation( double l2, double collinearity );

			/// setBorderRegularisation()'s two coefficients.
			double borderL2Regularisation() const;
			double borderCollinearityRegularisation() const;

			/**
			 * RETRY A TRIAL THAT BROKE THE TOPOLOGY AT A SHORTER STEP, before
			 * handing it to the Armijo ladder. Default 0, which is off.
			 *
			 * MEQ's line search turns a thrown constraint and an overflowing
			 * merit into the same infinite trial norm, so both halve and both
			 * end in the same message -- and five of the six cold bordered failures
			 * would print exactly that message with nothing saying which they are.
			 * BorderStep::trialsThrew now says; this decides what to DO about
			 * it.
			 *
			 * freegsnke shrinks by 0.75 and retries, without limit, when a
			 * critical point disappears, and treats a merit increase entirely
			 * differently. 0.75 rather than a halving because the object is to
			 * find the largest step that keeps the topology, not to bracket a
			 * minimum -- halving overshoots it by up to a factor of two every
			 * time.
			 *
			 * @param attempts how many 0.75 reductions to try on a THROWING
			 *        trial before falling back to the halving ladder. A cap
			 *        rather than freegsnke's unbounded loop, because a state
			 *        whose topology cannot be kept at any step length is a real
			 *        outcome and should be reported rather than spun on.
			 *
			 * @throws std::invalid_argument if negative.
			 */
			void setTopologyRetry( int attempts );

			/// setTopologyRetry().
			int topologyRetry() const;

			/**
			 * GIVE UP ON A BORDERED NEWTON THAT HAS STOPPED MOVING, rather
			 * than running it to the iteration cap.
			 *
			 * A CRAWL is a step the line search shortened below 1/64 of the
			 * Newton step. After `steps` of them in a row the bordered Newton
			 * throws, saying so, and the driver's retry rung takes over at
			 * once; a bordered Picard phase hands off to Newton instead. Any
			 * step at 1/64 or longer resets the count.
			 *
			 * The step length and not the Armijo test, because DIII-D shaped's
			 * cold start alternates accepted and refused steps at a damping
			 * near 1e-3 for 188 steps in a row -- a count of Armijo failures
			 * never fires on it -- and not the residuals' collinearity, which
			 * the stall does not need.
			 *
			 * @param steps consecutive crawls before giving up; zero is off.
			 *
			 * @throws std::invalid_argument if negative.
			 */
			void setStallLimit( int steps );

			/// setStallLimit().
			int stallLimit() const;

			/// The bordered loop's safeguard against cycling decisions
			/// (meq::DecisionSafeguard, EDGE-NEWTON-PLAN.md section 2.5).
			/// @throws std::invalid_argument for a factor outside ( 0, 1 ), a
			///         window below 2 or a negative cap.
			void setDecisionSafeguard( DecisionSafeguard const &settings );
			DecisionSafeguard const &decisionSafeguard() const;
			/// The last bordered solve's decision flips (accepted iterates whose
			/// decisions' signature differs from the one before), holds and
			/// releases at convergence.
			int decisionFlips() const;
			int decisionHolds() const;
			int decisionReleases() const;

			/**
			 * THE LONGEST RUN OF CRAWLS IN THE LAST BORDERED solve(), whether
			 * or not setStallLimit() acted on it. Zero on every other path.
			 *
			 * A CONVERGED SOLVE THAT CRAWLED IS A DEFECT REPORT, NOT A SUCCESS
			 * TO BE QUIET ABOUT: a step that the line search must cut below
			 * 1/64 says the direction or the merit is wrong somewhere, and the
			 * iteration got out by luck. Measured over the suite, 8 of 539
			 * converging bordered solves crawl 9 to 69 steps first, all in
			 * FreeBoundaryCoupling and XPointBorder. The driver prints it and
			 * writes it to the `.nc` as `newton_longest_crawl`.
			 */
			int longestCrawl() const;

			/**
			 * THE LINEAR TAIL OF THE LAST BORDERED solve(): the full Newton
			 * steps at its end that converged no faster than linearly
			 * (meq::linearTail(), which defines it, on newtonResiduals() and
			 * borderSteps()' dampings and linearisations). Empty on every
			 * other path.
			 *
			 * longestCrawl()'s companion, for the stall it cannot see: a tail
			 * of whole steps at a constant contraction is never damped, so
			 * reads no crawl, and converges. It is a defect report all the
			 * same -- near a root an exact Newton on a differentiable residual
			 * is quadratic -- and nothing acts on it: a caller that would
			 * refuse such a solve reads it. The driver warns where the tail
			 * cost steps (LinearTail::costsSteps()), prints it and writes it
			 * to the `.nc` as `newton_linear_tail`.
			 */
			LinearTail const &linearTail() const;

			/// localiseBorderStep()'s figure for one element.
			struct LocalisedElement
			{
				/// c_K: the largest ( 1/R ) dF/dpsi over the element's points.
				double reaction = 0.0;
				/// lambda_K = ( k + 1 ) int_dK tau ds/|K|, the integral taken on
				/// the face integrators' own points.
				double lambda = 0.0;
				/// The element's centroid.
				double r = 0.0;
				double z = 0.0;
				/// The face points tau was read at: the face integrators' own,
				/// every side of every face of the element.
				int facePoints = 0;
				/// Of them, where a reaction-following tau's branch differs
				/// between the start state and the state; zero without one.
				int switched = 0;
			};

			/**
			 * ONE ELEMENT OF THE BORDERED STEP'S LOCALISATION
			 * (localiseBorderStep()), at @a state: c_K, lambda_K and the
			 * element's centroid, and with @a start the following tau's branch
			 * switches between it and @a state. tau is read where the face
			 * integrators read it -- the rule each side is integrated at is
			 * asked of the integrator -- since a switch between those points is
			 * no switch the residual sees. A diagnostic: a host loop over one
			 * element, after the forms are built.
			 *
			 * @throws std::logic_error before the forms are built,
			 *         std::out_of_range for no such element, and
			 *         std::invalid_argument for a state not this solver's.
			 */
			LocalisedElement localisedElement( int element, mfem::Vector const &state,
			                                   mfem::Vector const *start ) const;

			/// Which linearisation of the axis constraint the border carries.
			AxisRow axisRow() const;

			/**
			 * WHERE Globalisation::BorderedPicardThenNewton HANDS OFF, as a
			 * fraction of the merit at the cold iterate. Default 1e-3.
			 *
			 * A TOLERANCE AND NOT AN ITERATION BUDGET, for the reason
			 * Globalisation::PicardThenNewton records at length: the handoff is
			 * not monotone in Picard effort, so a budget tuned on one mesh
			 * betrays you on the next. The budget that does exist is
			 * setNewtonControl()'s iteration cap, shared by both phases, and it
			 * is a backstop rather than a control -- phase 1 running out of it
			 * is not an error and does not stop phase 2.
			 *
			 * The effective target is the looser of this and the solve's own, so
			 * a value below the run's tolerance makes phase 2 a formality rather
			 * than doing anything surprising.
			 *
			 * @throws std::invalid_argument if not in ( 0, 1 ].
			 */
			void setBorderedPicardTolerance( double relativeTolerance );

			/// setBorderedPicardTolerance().
			double borderedPicardTolerance() const;

			/**
			 * THE LINEARISATION OF EACH STEP OF THE BORDERED LOOP, CHOSEN BY
			 * @a policy (EDGE-NEWTON-PLAN.md section 3.1; meq::LinearisationPolicy
			 * says what it may read and what the loop guarantees). Borrowed; it
			 * must outlive every solve() that runs while it is set. Null -- the
			 * default -- is the policy setGlobalisation() names: NewtonPolicy
			 * under Globalisation::None, BorderedPicardThenNewtonPolicy at
			 * borderedPicardTolerance() under BorderedPicardThenNewton, which is
			 * exactly the loop either always ran.
			 *
			 * The loop is solveWithNormalisation()'s, which every bordered solve
			 * and every solve on the cut rule runs; an unbordered solve on the
			 * fixed rule runs MFEM's Newton and reads no policy.
			 *
			 * @throws std::logic_error at solve() if a policy is set beside a
			 *         globalisation other than None.
			 */
			void setLinearisationPolicy( LinearisationPolicy *policy );

			/// The linearisation the last step of the bordered loop took.
			LinearisationChoice const &linearisationChoice() const;

			/// How many of the last bordered solve's iterations ran under
			/// FieldLinearisation::Picard. Zero for every solve that was not
			/// Globalisation::BorderedPicardThenNewton, and the count a reader
			/// needs to tell which rung produced the answer.
			int borderedPicardIterations() const;

			/// Whether the last bordered solve's Picard phase reached
			/// borderedPicardTolerance() before handing off. False when it ran
			/// into the iteration cap instead, which is an expected outcome and
			/// not an error -- but is the thing to look at first when the Newton
			/// phase then fails too.
			bool borderedPicardConverged() const;

			/// Which solver eliminates the flux and potential on each element.
			/// This is a DIFFERENT iteration from the one setGlobalisation()
			/// chooses, and on a stiff source it is the one that fails: see
			/// CLAUDE_HDGGS.md, "The nonlinearity is inside the local solve".
			enum class LocalSolver
			{
				Newton,   ///< undamped, MFEM's LSsolveType::Newton
				Lbfgs,    ///< limited-memory BFGS, which line searches
				Lbb       ///< Barzilai-Borwein
			};

			/// Choose it. Newton is the default and is what every rate in the
			/// suite was measured with.
			///
			/// **THE WHOLE SETTING IS INERT UNDER NonlinearOrdering::NPC**, which
			/// is MEQ's default -- solver type, preconditioner, cap and tolerance
			/// alike. NPC has no element-local non-linear solve to configure: the
			/// local work is one linear solve against one factorisation, and
			/// `GetNumLocalNLIterations()` staying at zero is how you check that.
			/// It bites only under CondenseThenLinearise.
			///
			/// **There it is load bearing, and this file used to say the
			/// tolerances did not matter.** MFEM's doxygen is blunt about why:
			/// `GetGradient()` is the Schur complement of the Jacobian at the
			/// fields the local solve reached, so it is the derivative of
			/// `Mult()` only as far as those fields solve the local problem. A
			/// fixed budget of two corrections shipped for a while and put the
			/// gradient 3e-04 out on a stiff source **that still converged** --
			/// which is the shape of every Jacobian defect this project has met:
			/// no wrong answer, only a wrong path to it. MEQ asks for 100
			/// iterations at rtol 1e-12, so it is bounded by the tolerance rather
			/// than by the cap.
			void setLocalSolver( LocalSolver choice );

			/**
			 * Quadrature order ADDED TO 2k for the semi-linear source term, on
			 * the meq::Source path. The default is 4 and every rate in this
			 * suite was measured with it.
			 *
			 * IT IS AN INSTRUMENT KNOB AND NOT A MODELLING ONE. Raising it
			 * cannot change the continuous problem, so a rate that MOVES when it
			 * moves is a rate limited by the rule rather than by the
			 * discretisation -- which is how this project tells the two apart
			 * everywhere else, by refining the instrument at fixed geometry.
			 *
			 * The one place it is not decoration is a source that STOPS inside
			 * an element. Free boundary's chi_{Omega_p} does exactly that, and a
			 * Gauss rule cannot see a discontinuity between its points however
			 * many of them there are: PlasmaEdgeConvergence measures psi_h's
			 * rate pinned to THREE FIGURES across a sweep of 4 to 20, which is
			 * what says the loss is the rule's BLINDNESS and not its resolution.
			 * What the sweep does move is psi*, 2.87 to 3.57 against its own
			 * bound of 3.5 -- so raising this is the cheap half of what a cut
			 * quadrature would have bought, and MEQ builds no cut quadrature for
			 * that reason.
			 *
			 * THERE IS A CEILING ON TRIANGLES AND NOTHING WARNS YOU. MFEM's
			 * symmetric triangle rules are exact and positive-weighted up to
			 * order 25 and switch at 26 to a construction whose least weight is
			 * -3.6e+01, reaching -1.9e+07 by order 64; a solve at 2k + 30
			 * returns errors of order 1e+3. Keep 2k + extraOrder <= 25, which at
			 * k = 3 means extraOrder <= 19. It is documented rather than
			 * enforced because a quadrilateral mesh has different rules, and
			 * theLossIsTheRulesBlindnessAndNotItsResolution pins the boundary so
			 * a change upstream fails loudly.
			 *
			 * The rule taken is at meq::sourceRuleOrder() of 2k + OrderW +
			 * extraOrder: the least order at least that whose rule has no point
			 * on an element's boundary, since the integrand's f/R is undefined
			 * on the axis (order 16's triangle rule is the one replaced, by
			 * 17's; MEASUREMENTS.md M-680).
			 */
			void setSourceQuadratureOrder( int extraOrder );

			/// The value setSourceQuadratureOrder() last set.
			int sourceQuadratureOrder() const;

			/**
			 * **THE RULE ON EACH FACE OF `Gamma_h` FOR THE TRANSFERRED DATUM,
			 * WHICH IS THE ONE INTEGRAL IN THE EXTENSION THAT IS NOT EXACT.**
			 *
			 * The transferred datum is `phi_h = g( a( x ) ) + L_e( u_h )( x )`
			 * and it enters the flux equation as `< phi_h, v.n >_e`. That is two
			 * quadratures and they are not alike:
			 *
			 * * the INNER one, along the path `sigma( x )`, integrates a
			 *   polynomial of the flux degree on a straight-sided element, so
			 *   `setExtension()`'s own line order integrates it EXACTLY;
			 * * the OUTER one, over the face, does not — `a( x )`, the foot map,
			 *   is not polynomial in `x`, and `mfem::HDGExtensionIntegrator`'s
			 *   header says so in as many words. **BOTH HALVES DEFAULT TO `2k`,
			 *   AND THAT IS NOT A COINCIDENCE** --
			 *   `mfem::HDGExtensionIntegrator::GetFaceRule()` returns
			 *   `2*el1.GetOrder()` and its doxygen says the value is CHOSEN to be
			 *   `mfem::VectorBoundaryFluxLFIntegrator`'s, so two integrators left
			 *   alone agree. Both are keyed to the polynomial degree rather than
			 *   to how rough the foot map is, which is the real objection and
			 *   survives.
			 *
			 * **AND THE TWO RULES MUST MATCH, WHICH IS A STRONGER REQUIREMENT
			 * THAN EITHER OF THEM BEING GOOD ENOUGH.** For the exact solution the
			 * halves SUM to the potential, which is smooth whatever the paths;
			 * each half alone is smooth only where `a( x )` is, and `a` has a kink
			 * inside any face whose paths are split between a corner of `Omega`
			 * and an arc beside it. The two quadrature errors cancel only under
			 * ONE rule. Upstream measures a disc segment with a 120-degree corner,
			 * `K = I` and an exact datum at `n = 32`: mismatched rules give a flux
			 * error **8 times** the no-transfer error at order 1 and **845 times**
			 * at order 2, where a shared rule of ANY order gives 1.04 and 1.34.
			 *
			 * MEQ passes the same `extensionFaceOrder` to the extension and to
			 * both data-half linear forms, and falls back to the two defaults
			 * together, so it shares on either path. **This file recorded `2k+2`
			 * against `2k` and therefore described MEQ's own default path as the
			 * mismatched one** -- which, had it been true, is the configuration
			 * above. *A claim about somebody else's default is only as fresh as
			 * the last time it was read.*
			 *
			 * The latent coupling is p-adaptivity: one `mfem::IntegrationRule`
			 * shared by hand stops matching the moment element orders vary across
			 * `Gamma_h`, and `mfem::ExtensionDatumLFIntegrator` -- which reads the
			 * extension's rule face by face -- is what keeps the halves together
			 * then.
			 *
			 * **WHY IT MIGHT MATTER MORE THAN IT LOOKS.** A quadrature error here
			 * is a perturbation of the DIRICHLET DATUM, and the two variables do
			 * not tolerate it equally. `psi_h`'s own estimate absorbs a datum
			 * error of `O( h^(k+1) )`; `psi*`'s `k+2` rests on the element mean of
			 * `psi_h` superconverging, which is a duality result, and the datum
			 * term is exactly where the duality buys no extra power of `h`. So the
			 * same inexactness can be invisible in `psi_h` and cost `psi*` a whole
			 * order — which is the shape of what PE-0 measures.
			 *
			 * @param order the rule order on the face, or **negative for MFEM's
			 *        own default**, which is what every solve used before this
			 *        existed. The faces are SEGMENTs, so the rules are
			 *        Gauss-Legendre and a high order here carries none of the
			 *        Grundmann-Möller hazard `setSourceQuadratureOrder()` runs
			 *        into on triangles.
			 */
			void setExtensionQuadratureOrder( int order );

			/// The value setExtensionQuadratureOrder() last set; negative means
			/// MFEM's default.
			int extensionQuadratureOrder() const;

			/*
			 * NPC IS THE ONLY ORDERING AND THERE IS NO LONGER A CHOICE.
			 *
			 * MEQ solves Newton on the FULL ( q, psi, psihat ) system with the
			 * Jacobian solved by hybridized elimination -- Nguyen, Peraire &
			 * Cockburn, refs/HDG-NPC-2.pdf section 2.6, eqs (14)-(18), through
			 * mfem::MixedSystemNPCOperator and mfem::MixedSystemNPCSolver.
			 *
			 * `NonlinearOrdering` used to name a second route,
			 * `CondenseThenLinearise`: condense first, so eliminating flux and
			 * potential on an element is itself a non-linear solve, one per
			 * element per residual evaluation, and the outer unknown is the
			 * trace alone. It was kept as a backup and it is GONE -- nothing in
			 * MEQ reached it, and what kept it alive was three cases in
			 * SolverContract that existed to exercise it. The doxygen here
			 * claimed "PedestalConvergence measures the two against each other
			 * and needs this one for that", which was stale: that file never
			 * called setNonlinearOrdering() at all.
			 *
			 * WHAT WENT WITH IT. Every feature MEQ has added since the port
			 * refused the condensation outright -- psi_bnd as an unknown
			 * ( setBoundaryFluxPoint, setLimiterSurface ), the X-point's two
			 * rows, the plasma-current constraint, the exterior coupling,
			 * AxisConstraint::LocatedAxis and PlasmaConnectivity::Component were
			 * seven separate `throw`s saying NonlinearOrdering::NPC only. So the
			 * condensation could reach the bordered Newton carrying psi_ax and
			 * nothing else, a corner no test covered.
			 *
			 * **What NPC buys, and none of it is speed.** Every element-local
			 * operation is ONE linear solve against ONE factorisation, so
			 * `GetNumLocalNLIterations()` stays at zero -- which is the
			 * acceptance signal that this really is NPC and not a condensation
			 * wearing its name. The convergence test is on the full residual
			 * rather than on the trace alone, and a line search scales the
			 * fields and the trace together because they are one vector.
			 * Upstream's own caveat is worth repeating: **NPC is not
			 * automatically faster.** Its advantage is the UNIFORMITY of the
			 * local work, which is also what makes it the better batched or
			 * threaded workload, not fewer floating-point operations.
			 *
			 * **The unknown is the whole system, and MEQ pays almost nothing
			 * for that**, because `solution` was already a three-block
			 * { flux, potential, trace } vector on `blockOffsets` with every
			 * GridFunction MakeRef'd into it -- so the NPC unknown IS MEQ's
			 * solution vector, and `RecoverFEMSolution()` leaves the Newton path
			 * entirely rather than needing rework.
			 *
			 * **And it removes a trap rather than working around one.**
			 * `MixedSystemHybridization` freezes the element-local Newton's initial
			 * guess at `FormLinearSystem()` time, which cost the bordered Newton
			 * its correctness until `formSystem()` was factored out. NPC has no
			 * element-local non-linear solve, so there is no seed to go stale.
			 *
			 * **Two hard refusals**, both `MFEM_VERIFY` in `NPCCheck()`: an
			 * H(div) flux space, and `LocalOpType::FluxNL`. MEQ meets neither --
			 * its flux space is L2 and its non-linearity is on the potential
			 * mass.
			 *
			 * A THIRD VALUE ALSO USED TO BE HERE AND MFEM DELETED IT.
			 * `LineariseThenCondense` was an operator on the trace alone whose
			 * local blocks were eliminated against a retained linearisation, and
			 * it claimed to be the NPC method. It was not -- NPC's fields are
			 * Newton state, and a trace-only operator has nowhere to keep them.
			 * Upstream measured it slower than the plain condensation on stiff
			 * problems and failing four configurations that one solves, and
			 * removed it. See ../mfem-hdg-dev/doc/HDG-ORDERING-API.md.
			 */

			/// How the element loop that builds the reduced system runs.
			/// A THIRD axis, orthogonal to the two above: those decide what is
			/// computed, this decides who computes it. Purely a performance
			/// choice -- MFEM guarantees the two modes agree **bit for bit**,
			/// because the element-local arithmetic is per element and so
			/// reassociates nothing, and the scatter stays serial and in element
			/// order.
			enum class AssemblyMode
			{
				/// One thread. MFEM's default and **MEQ's**, unconditionally --
				/// see setAssemblyMode() for why an automatic gate was tried and
				/// removed.
				Serial,
				/// Thread EVERY element-local loop in MixedSystemHybridization, which is
				/// more than this option used to mean and is the reason to re-read it.
				///
				/// It once covered ComputeH() alone -- the factorisation of A, the
				/// Schur complement and its factorisation, and one local
				/// back-substitution per trace dof -- so it touched assembly and
				/// nothing else. MFEM has since threaded MultNL() as well: the
				/// residual and the Jacobian assembly, and therefore NPCResidual() and
				/// NPCGradient(), which is to say **every NPC step**. Plus ReduceRHS(),
				/// ComputeSolution() and the two RHS eliminations.
				///
				/// The two kinds of loop are threaded differently, and the difference
				/// is the scatter TARGET rather than the loop. ComputeH() scatters into
				/// an unfinalized mfem::SparseMatrix, which carries one current_row,
				/// one column-pointer scratch and one RowNode allocator for the whole
				/// matrix -- so two threads writing rows that are disjoint by
				/// construction still collide, and the failure is a hang rather than a
				/// wrong answer. That scatter stays serial and in element order, and it
				/// is 40-47% of NPCGradient(). MultNL() scatters into a Vector, where
				/// disjoint indices really are independent, so it is walked in element
				/// COLOUR order instead -- two elements of a colour share no face, so
				/// no trace dof takes two writes at once.
				///
				/// **Still bit for bit on both**, and on the colouring for a reason
				/// worth knowing: it changes the ORDER in which a face's two elements
				/// accumulate, and a + b == b + a exactly. MFEM notes this would NOT
				/// survive a trace space whose dofs are shared between faces -- an
				/// H1_Trace (EDG) one -- where a dof takes more than two contributions
				/// and associativity would start to matter. MEQ's is
				/// DG_Interface_FECollection, so it holds.
				///
				/// MFEM measures NPCResidual at 5.6-6.1x, NPCGradient at 2.6-3.3x and a
				/// whole NPC step at **1.9-2.1x** on eight threads. MEQ's own numbers,
				/// and what they mean for the default, are under setAssemblyMode().
				///
				/// **Requires MFEM_USE_OPENMP and MFEM_THREAD_SAFE, and MFEM ABORTS
				/// rather than falling back without either** -- deliberately, since a
				/// caller asking for this is asking a performance question and a silent
				/// serial loop is not an answer to it. MEQ therefore checks the build
				/// before passing it on.
				Threaded,
				/**
				 * `Batched`: the interior-face potential term assembled by one
				 * kernel that scatters straight into E, G, H and D, instead of
				 * one host call per face.
				 *
				 * **A DEVICE MODE, AND ON A HOST IT IS NOT FREE.** MFEM's own
				 * note: its `D` accumulation goes through `AtomicAdd`, which
				 * costs on a host where the per-face loop's plain `+=` does
				 * not, and it needs the storage to be device-resident to be
				 * worth anything. So it is a prerequisite for the offload work
				 * rather than a speedup of the CPU path.
				 *
				 * **AND IT FALLS BACK SILENTLY.** The kernel covers
				 * `HDGDiffusionIntegrator` with any of its coefficients, both
				 * `HDGConvection*Integrator`s and a `SumIntegrator` of them, on
				 * an interior face of a serial conforming mesh under NPC.
				 * MEASURED, MEQ qualifies on all of it: with the mode set,
				 * `CanBatchPotFaceAssembly()` reads true on the diverted
				 * machine case and the answer does not move. But a silent
				 * fallback is the normal case upstream, which is why
				 * batchedPotFaceAssemblyTaken() exists -- ASK, rather than
				 * inferring it from a timing, because the run-to-run scatter is
				 * wider than what the mode costs.
				 */
				Batched
			};

			/// Choose it. **Serial is the default and there is no automatic
			/// gate**, which was decided by measurement rather than caution.
			///
			/// Threaded is worth **1.15x to 1.33x** on a mesh assembled a few
			/// times, and it is **0.86x** -- a loss -- at one thread, where the
			/// chunk buffering pays for parallelism nobody asked for. A gate on
			/// `omp_get_max_threads() > 1` was therefore written, and then
			/// removed: `HighBetaConvergence`, which assembles a *small* system
			/// many times inside a bordered Newton, went from 21.5 s to 39 s
			/// under it. **1.8x slower, reproducibly.**
			///
			/// Mesh size does not separate the two cases -- HighBeta's meshes are
			/// 128 and 512 elements and 512 is where the isolated benchmark still
			/// showed a win. What separates them is how often assembly is called
			/// relative to everything else, which the solver cannot know. So the
			/// choice is the caller's: **take Threaded for a large mesh assembled
			/// a few times, leave it alone for a small one assembled hundreds of
			/// times.**
			///
			/// **A CALLER OBLIGATION COMES WITH IT, AND MFEM CANNOT CHECK IT.**
			/// Its own words: "Any integrator the caller installs -- a source term
			/// in the potential mass, a constraint integrator -- sits on this loop
			/// and must be thread-safe too. An integrator holding per-point scratch
			/// as a plain member will race, silently."
			///
			/// MEQ's side of that is discharged and asserted.
			/// meq::SourceIntegrator and meq::PoloidalFieldCoefficient guard their
			/// scratch on MFEM_THREAD_SAFE, exactly as MFEM's own HDG integrators
			/// now do; meq::ConstantStabilization holds one double and reads it,
			/// and meq::DiffusionScaledStabilization holds one and transforms
			/// into stack storage on the transformation it is handed;
			/// and every meq::Source and meq::Profile behind them is immutable
			/// during evaluation -- no interval memo in SplineProfile, no cached
			/// previous root in RotatingSource, which is why meq::maxSpecies is a
			/// compile-time cap.
			/// `threadedAssemblyReproducesSerialAssemblyOnANonlinearSource` is what
			/// says so, and it is the NONLINEAR case for a reason: the linear one
			/// takes meq's linear path, never installs meq::SourceIntegrator and so
			/// never reaches MultNL at all.
			///
			/// **The one hazard NOT closed is an exception leaving the loop.**
			/// meq::RotatingSource throws from f() and dFdPsi() when a species
			/// temperature goes non-positive or the quasineutrality root find fails
			/// -- reachable from a Newton iterate that overshoots. An exception
			/// escaping an OpenMP structured block is undefined behaviour, so on a
			/// rotating source that diagnostic is a clean throw under Serial and a
			/// terminate under Threaded. It is recorded rather than repaired
			/// because the loop is MFEM's: MFEM has the same exposure through its
			/// own MFEM_VERIFY under MFEM_USE_EXCEPTIONS, and inventing an error
			/// path the library does not support would replace a crash with a
			/// silent NaN. **Prefer Serial for a rotating source until the iterate
			/// is known good.**
			///
			/// Throws std::invalid_argument rather than letting MFEM abort the
			/// process when the library was built without OpenMP or without
			/// thread safety.
			void setAssemblyMode( AssemblyMode choice );

			/// The mode buildForms() will ask for.
			AssemblyMode assemblyMode() const;

			/// Whether this build can honour a given mode, so a caller can offer
			/// only what is there instead of catching to find out. The symmetric
			/// companion of traceSolverAvailable(), and it exists for the same
			/// reason: a driver reading a mode out of a configuration file wants to
			/// refuse it with a message about the build, not to relay an exception.
			///
			/// Serial is always available. Threaded needs MFEM_USE_OPENMP and
			/// MFEM_THREAD_SAFE, and this reports the BUILD rather than the thread
			/// count -- a build that can thread but is running at
			/// OMP_NUM_THREADS=1 answers true, because that is a run-time
			/// configuration and not a capability.
			static bool assemblyModeAvailable( AssemblyMode choice );

			/**
			 * THE RESIDUAL WITHOUT ITS ROUND-OFF: MFEM's MixedSystemHybridization
			 * residual and element-local recovery evaluated with error-free
			 * products (TwoProduct by FMA) and compensated sums (Dot2), in
			 * working precision (MEASUREMENTS.md M-481; MFEM's
			 * MixedSystemHybridization::SetCompensatedResidual()). Off by default.
			 *
			 * **IT REACHES MFEM's BATCHED RESIDUAL, AND THE ELEMENT LOOP WHERE
			 * MFEM COMPENSATES IT** (CanCompensateElementLoop()). MEQ's source
			 * takes the batched caller-integrand route through its device
			 * integrand (a CUDA Device and a POD source); every other residual
			 * is MFEM's element loop, which MFEM compensates where its
			 * predicate holds and aborts under the switch where it does not, so
			 * a solve the predicate declines throws std::logic_error at its
			 * first residual. With a live face constraint (TauFollowsReaction)
			 * the element loop compensates the flux row only (MFEM's reply).
			 * The switch alone does not close single's gap: the limited
			 * tokamak moves from 1.2e-4 of double's psi_ax to 1.1e-4 (M-545);
			 * B and C's assembly is the rest (setCompensatedAssembly()).
			 *
			 * Available only when MFEM's SetCompensatedResidual() is in the
			 * install (compensatedResidualAvailable()); asked for without it,
			 * setCompensatedResidual( true ) throws std::logic_error.
			 */
			static bool compensatedResidualAvailable();
			void setCompensatedResidual( bool on );
			bool compensatedResidual() const;

			/**
			 * B and C ASSEMBLED EXACTLY, ROUNDED ONCE: MFEM's
			 * MixedSystemHybridization::SetCompensatedAssembly(), the flux
			 * divergence ( psi, div v ) and the trace constraint
			 * < psihat, v.n > built from bases, exact monomial integrals and
			 * exact geometry in double-word real_t. In single, MFEM's own
			 * assembly breaks their discrete divergence identity by an
			 * element-common 0.5 to 2 eps, which the flux equation amplifies
			 * into a biased root (MEASUREMENTS.md M-547). Off by default.
			 * Where MFEM's CanCompensateAssembly() declines a problem, the
			 * solve throws std::logic_error naming why.
			 */
			static bool compensatedAssemblyAvailable();
			void setCompensatedAssembly( bool on );
			bool compensatedAssembly() const;

			/// Which direct solver factorises the hybridized trace system.
			///
			/// All three reach the same answer -- asserted, not assumed:
			/// `theTraceSolversAgree` pins them against each other to 1e-10 and
			/// they measure 1e-14 or better. So this is a **performance** choice
			/// and a licence choice, never a numerical one.
			enum class TraceSolver
			{
				/// SuiteSparse, `mfem::UMFPackSolver`, METIS ordering. **The
				/// default only where the build has no PARDISO**, because it is
				/// the one package present in every build -- and every rate in
				/// the suite was measured with it, which is why it stays the
				/// fallback rather than being dropped.
				UMFPack,
				/// oneMKL, `mfem::PardisoSolver`, `REAL_STRUCTURE_SYMMETRIC` --
				/// structurally symmetric on both paths, symmetric in value only
				/// on the fitted one. Needs `MFEM_USE_MKL_PARDISO`.
				///
				/// **THE DEFAULT WHEREVER MFEM_USE_MKL_PARDISO IS SET**, chosen
				/// by defaultTraceSolver(), which is build-conditional for the
				/// same reason defaultAssemblyMode() is. The licence argument
				/// that used to keep it out of that slot -- oneMKL's terms are
				/// not everybody's to accept -- is answered by the #ifdef rather
				/// than by the choice, since a build without the option never
				/// reaches oneMKL here.
				///
				/// **Faster than UMFPack even single-threaded** -- 1.50x on the
				/// factorisation and 1.41x on the backsolve at 37,248 trace dofs
				/// -- so the choice pays before any thread is spent.
				/// It scales a further 1.9x on MKL threads, and with
				/// AssemblyMode::Threaded those threads ARE spendable: MKL
				/// suppresses its own threading inside an active OpenMP
				/// region, so the element-local dense work is nested and
				/// free while the trace solve still takes them all. See
				/// CLAUDE_HDGGS.md, *Threading, measured*. UMFPack cannot:
				/// its BLAS calls sit outside any parallel region.
				Pardiso,
				/// NVIDIA cuDSS, `mfem::CuDSSSolver`, `NONSYMMETRIC` + `FULL`.
				/// Needs `MFEM_USE_CUDSS` **and an `mfem::Device` configured for
				/// CUDA before the solver is built** -- it reads its matrix and
				/// vectors through the device-aware accessors, which hand back
				/// host pointers otherwise.
				///
				/// **AND IT IS NOT WORTH TAKING ON ITS OWN, WHICH IS A STRONGER
				/// STATEMENT THAN THE TIMING ONE BELOW.** A device solver pays
				/// only if the data STAYS on the device, and the trace solve is
				/// about a fifth of a threaded step, so taking it ALONE means
				/// copying the system across the bus once per iteration to
				/// accelerate that fifth -- which MFEM's own
				/// `doc/HDG-DEVICE-OFFLOAD.md` calls "plausibly slower than
				/// staying on the host throughout". That is a statement about
				/// a process in which nothing else moved, and it is the
				/// process a caller reaches by naming this solver in a file
				/// and nothing else.
				///
				/// **THE REST OF THE SOLVE DOES REACH THE DEVICE, AND THE ROUTE
				/// IS THE BATCHED ONE RATHER THAN PARTIAL ASSEMBLY.** PA's
				/// economic case is sum factorisation on tensor-product
				/// elements and MEQ is triangles everywhere, so it would buy
				/// nothing here whether or not `fem/mixed_system/` had it. What
				/// carries the work is MFEM's batched element and face kernels,
				/// asked for through AssemblyMode, LocalFactorMode and
				/// TraceAssemblyMode, beside the five translation units in
				/// `src/meq` that a device compiler owns -- the source
				/// evaluators, the NPC operator that hands them to upstream's
				/// seam, the bordered row mirrors, the plasma-current
				/// quadrature and the point locator. Under `--device cuda` on
				/// the shipped machine case the device integrand, the batched
				/// residual and gradient, the batched local solve and the whole
				/// NPC traversal are all taken, and the solve leg is at parity
				/// with the host-threaded default. See MEASUREMENTS.md M-223.
				///
				/// So what is left for cuDSS is a genuine question rather than
				/// a foregone one, and `src/meq/Run.cpp` still refuses this choice
				/// from a config file ALONE: a file naming it would configure a
				/// device on the strength of a solver name, asking for none of
				/// the batched routes above. It runs deterministic, one
				/// column a solve, so a run repeats to the bit (M-546). With
				/// `--device` on the command line it is honoured. The library
				/// keeps it unconditionally, so that correctness on the device
				/// path can be checked at all.
				///
				/// **Correct, and not recommended on the strength of any timing
				/// taken here.** It agrees with UMFPack to 3.5e-14 from 9,408 to
				/// 148,224 trace dofs; its wall time on this machine varies by a
				/// factor of THIRTY between runs of the same binary on the same
				/// problem, so no ranking against the other two is possible
				/// locally. It is selectable so that correctness can be checked
				/// and so that somebody with a datacentre part can answer the
				/// performance question MEQ cannot.
				///
				/// Spelled the way NVIDIA spells it, which is why it breaks the
				/// UpperCamelCase rule for enum values: an external name keeps its
				/// author's capitalisation, as UMFPack and Pardiso do above. The
				/// rule this suppresses is house style, and house style does not
				/// get to rename other people's products.
				cuDSS // NOLINT(readability-identifier-naming)
			};

			/// Choose it. Throws std::invalid_argument when the library was built
			/// without the backing package, rather than silently falling back to
			/// a different solver -- a caller naming a solver has a reason.
			void setTraceSolver( TraceSolver choice );

			/// The trace solver solve() will use.
			TraceSolver traceSolver() const;

			/**
			 * LET THE TRACE SOLVER REPORT ON ITSELF, FOR A DIAGNOSTIC RUN.
			 *
			 * PARDISO prints its own statistics for every phase at message
			 * level 1 -- among them the number of PERTURBED PIVOTS in each
			 * factorisation and the ITERATIVE REFINEMENT steps each solve took.
			 * Those two decide what the backsolve leg costs: MFEM configures
			 * PARDISO with pivot perturbation on (`iparm[9] = 13`) and up to two
			 * refinement steps (`iparm[7] = 2`), and MKL refines only when a
			 * factorisation perturbed a pivot, each step a product with the
			 * matrix and another solve of every column. On TCV shaped that leg
			 * is 15 to 19 per cent of the run over about twenty columns a step.
			 * The counts themselves no longer need this report: StepProfile
			 * carries the refinement steps of every solve phase and the
			 * perturbed pivots of every factorisation, read from the solver.
			 *
			 * Off by default, since the report is several lines per phase.
			 * Read by the next trace solver built, so it is set before
			 * prepare() or solve(). PARDISO only: the other packages ignore it.
			 */
			void setTraceSolverStatistics( bool on );

			/// setTraceSolverStatistics().
			bool traceSolverStatistics() const;

			/**
			 * KEEP THE BORDERED PATH'S TRACE SOLVER ACROSS SOLVES, so its
			 * symbolic analysis is reused while the trace sparsity is unchanged
			 * (the package compares the pattern entry by entry and re-analyses
			 * when it differs). Off by default: every solve builds its own.
			 * Under PARDISO (structure-symmetric) it changes no bit
			 * (MEASUREMENTS.md M-SESSION-5); UMFPACK's symbolic step reads the
			 * values, so there it would tie an answer to the Jacobian the
			 * analysis was made at, and meq::Run keeps it only under PARDISO.
			 */
			void setTraceAnalysisRetained( bool retained );

			/**
			 * FORGET WHAT THE LAST SOLVE LEFT THAT THE NEXT ONE WOULD READ: the
			 * located axis (a seeded search and pickAxis()'s nearest-previous
			 * choice follow it), the plasma fill's seed element and component
			 * mask, and the X-point unknowns (back to setXPointBoundary()'s
			 * seed). What a fresh solver starts from; the seeds a caller sets
			 * -- setInitialState(), setAxisFluxInitial(), setPlasmaAxisSeed()
			 * and the rest -- are applied on top, as on a fresh solver.
			 */
			void resetSolveHistory();

			/**
			 * A NEW SOURCE OF THE SAME KIND ON A SOLVER WHOSE FORMS ARE BUILT,
			 * which setSource() refuses: the session's re-solve with new tables
			 * (meq::Run::resolve()), which keeps the mesh, the spaces, the
			 * assembled forms, psi_c and the trace solver's analysis. Rebinds
			 * the source integrator, sets psi_ax's starting value as setSource()
			 * does, and calls resetSolveHistory() -- a new source is a new
			 * problem. Before any solve it is setSource().
			 *
			 * @throws std::logic_error for a source of the other kind (normalised
			 *         for plain or plain for normalised), or a linear one.
			 */
			void replaceSource( NormalisedSource &fIn, double psiAxisGuessIn );
			void replaceSource( Source const &fIn );
			bool traceAnalysisRetained() const;

			/**
			 * PARDISO'S ITERATIVE REFINEMENT CAP, `iparm[7]`: 0 BY DEFAULT,
			 * WHERE MFEM's CONSTRUCTOR SETS 2.
			 *
			 * A positive value refines every solve up to that many steps,
			 * stopping early once the backward error is small; 0 refines only
			 * after a factorisation that perturbed a pivot; a negative value is
			 * the cap with extended-precision residuals. MKL's own reading.
			 * Each step is a product with the trace matrix and another solve of
			 * every column. At MFEM's 2, every solve of MEQ's trace systems
			 * takes both steps with no pivot perturbed (MEASUREMENTS.md M-300).
			 * At 0 the backsolve is 4.0 to 5.2 times faster, the wall 10 to 18%,
			 * and the answer moves by 1e-14 relative, on the ten D and F
			 * machine directories (M-301). So 0 is the default, and MKL still
			 * refines after a perturbed pivot, which is the case refinement is
			 * for; StepProfile's tracePerturbedPivots says when that happened.
			 *
			 * A DIAGNOSTIC AND NOT A KNOB, for the reason the two performance
			 * keys are drawn where they are: whether a different cap changes
			 * the answer is a measurement. StepProfile reports what each solve
			 * did. Read by the next trace solver built, so it is set before
			 * prepare() or solve(). PARDISO only: the other packages ignore it.
			 */
			void setTraceRefinementCap( int steps );

			/// setTraceRefinementCap().
			int traceRefinementCap() const;

			/**
			 * PARDISO'S CONDITIONAL NUMERICAL REPRODUCIBILITY, `iparm[33]`:
			 * 0, the default, for off, or a fixed N > 0.
			 *
			 * A threaded factorisation sums in an order that follows its
			 * threads, so with 0 the same matrix factorises to different bits
			 * run to run and thread count to thread count: in single the
			 * q-driven solve's answer moves by 1.2e-7 to 6.0e-7 at eight
			 * threads (MEASUREMENTS.md M-599). With N > 0 PARDISO sums in an
			 * order fixed by N, so a run is the same bits at every thread count,
			 * more than N included. THE BITS DEPEND ON N: it is a constant held
			 * fixed across every run to be compared, not the current run's
			 * thread count. **With it on, every PARDISO call runs at N
			 * threads**, whatever setTraceSolverThreads() and the run's count
			 * say: a blocked solve's bits follow the count its factorisation
			 * ran at, so held at N a blocked, threaded solve of several
			 * right-hand sides is the same bits at every run thread count and
			 * repeats run to run (MEASUREMENTS.md M-612, M-774). A column's
			 * bits depend on the block it is solved in, which one code path
			 * keeps fixed. A run at fewer threads than N oversubscribes its
			 * cores in PARDISO's calls. A test that compares runs across
			 * thread counts sets it. PARDISO only: the
			 * other packages ignore it, and MKL's BLAS elsewhere in the process
			 * is not covered. Read by the next trace solver built, before its
			 * analysis, which is the only place it takes effect.
			 *
			 * @throws std::invalid_argument for a negative N.
			 */
			void setTraceSolverReproducible( int threads );

			/// setTraceSolverReproducible().
			int traceSolverReproducible() const;

			/// setTraceSolverThreads()'s default: the run's OpenMP budget.
			static constexpr int traceThreadsFromOpenMP = -1;

			/**
			 * MKL'S THREADS FOR PARDISO'S OWN CALLS -- the trace factorisation
			 * and its solves -- set for
			 * the calling thread around each call alone, and the previous
			 * setting put back after (MKL_Set_Num_Threads_Local()). Every
			 * other MKL call in the process keeps the count it inherits.
			 *
			 * traceThreadsFromOpenMP, the default, is omp_get_max_threads() at
			 * the call, 1 inside an active parallel region; 0 is MKL's
			 * inherited count (MKL_NUM_THREADS); N > 0 is N. With MKL at 1
			 * elsewhere, as ctest and MaNTA's scripts set it, the default gives
			 * PARDISO the threads MKL_NUM_THREADS = OMP_NUM_THREADS would, and
			 * the same bits, while the serial element loop's dense LU, which
			 * is 40 times slower on threaded MKL (CLAUDE.md, Traps), stays at
			 * one (MEASUREMENTS.md M-618, M-620). The threads change the last
			 * bits of a threaded factorisation, run to run as well as count to
			 * count; setTraceSolverReproducible() makes them one answer, and
			 * its N replaces the count set here. PARDISO only; read by the
			 * next trace solver built.
			 *
			 * @throws std::invalid_argument below traceThreadsFromOpenMP.
			 */
			void setTraceSolverThreads( int threads );

			/// setTraceSolverThreads().
			int traceSolverThreads() const;

			/// Whether this build's MKL layer is a threaded one, so that
			/// setTraceSolverThreads() has a count to set (MEQ_MKL_THREADED).
			static bool traceSolverThreadsSettable();

			/// Whether this build can honour a given choice. Lets a caller offer
			/// only what is there instead of catching to find out.
			static bool traceSolverAvailable( TraceSolver choice );

			/// The columns of `P`: the trace projection of each exterior mode onto
			/// `Gamma_h`, for the free-boundary coupling of
			/// docs/free_boundary.rst, *The coupled system*.
			///
			/// **WHAT THIS IS FOR.** Free boundary replaces the fixed-boundary datum
			/// on `Gamma_h` with `psihat|_Gamma_h = P a`, where `a` is the vector of
			/// Gegenbauer coefficients of the exterior expansion. `P` is
			/// `n_trace x N` and column `n` is one projection of
			/// `mfem::PathTraceCoefficient( path, C_n )` -- the mode evaluated at the
			/// FOOT of the transfer path, which is where `Gamma` actually is. Each
			/// returned vector is full trace length and is zero off `Gamma_h`.
			///
			/// **AND THE COLUMN IS CONSTANT IN THE ITERATE**, which is an
			/// argument and not a measurement.
			/// `psihat` enters the flux row as `<psihat, v.n>`, the potential row as
			/// `<tau psihat, w>` and the trace row as `<tau psihat, mu>` -- linearly
			/// in all three -- while every non-linearity is `F( R, z, psi )`, which
			/// depends on `psi` and not on `psihat`. So `dF/da = ( dF/dpsihat ) P`
			/// cannot move, and `P` is built once per mesh rather than once per
			/// Newton step. This method takes no iterate for exactly that reason:
			/// **if it ever needs one, the claim has failed** and the caller should
			/// find out why rather than passing one in.
			///
			/// **THE MODES ARE INDEXED BY DEGREE FROM 2**, so column `i` carries
			/// degree `ExteriorDtN::firstMode() + i`. That is an off-by-TWO waiting
			/// to happen; see meq::ExteriorDtN.
			///
			/// Throws std::logic_error on the fitted path, where there is no
			/// `Gamma_h` and no transfer path to evaluate a mode at the foot of.
			std::vector<mfem::Vector>
			exteriorTraceColumns( ExteriorDtN const &exterior ) const;

			/// Impose a NON-ZERO datum on `Gamma_h`'s trace dofs, which is what
			/// `psihat|_Gamma_h = P a` means concretely.
			///
			/// **WITHOUT THIS THERE IS NO WAY TO PUT A DATUM ON `Gamma`, AND IT
			/// IS EASY TO ASSUME THERE IS.** `setBoundaryData()` is projected
			/// against `fittedMarker` alone -- see `prepare()` -- because until
			/// free boundary nothing referenced `Gamma_h`'s trace values, so
			/// they were pinned to zero. `HDGExtensionIntegrator` supplies only
			/// the SOLUTION-dependent half of the transferred datum, the path
			/// integral of the flux, which is the whole of it exactly when `g`
			/// is homogeneous. So a fixed-boundary solve on a curved `Gamma`
			/// could only ever impose `psi = 0` there, and every extension
			/// study in this tree happens to want that.
			///
			/// Hand it `sum_m a_m P_m`, built from exteriorTraceColumns(). The
			/// vector is trace length and is ADDED into the trace, which is safe
			/// because a column is zero off `Gamma_h` by construction -- so this
			/// cannot disturb a fitted datum sitting on the same boundary, and on
			/// the half-disc the axis is exactly such a boundary.
			///
			/// The imposed condition is then `g( a( x ) )` plus the flux lifting,
			/// which is Cockburn-Solano's form with `g` no longer zero.
			///
			/// Passing an empty vector clears it. Throws std::invalid_argument on
			/// a length that is neither.
			void setExteriorDatum( mfem::PositionFunction g );

			/**
			 * CONDUCTORS OUTSIDE `Γ`, entering through the coupling rather than
			 * through the mesh. FB-7; `docs/free_boundary.rst`, *Conductors*.
			 *
			 * A coil the mesh does not reach contributes **nothing** to
			 * `meq::SourceIntegrator`, which assembles `F` by quadrature over
			 * the elements — the run converges and describes a machine with that
			 * conductor switched off. This is the other route.
			 *
			 * **THE EXTERIOR PROBLEM IS LINEAR, WHICH IS THE WHOLE OF IT.**
			 * Write `ψ = ψ_coil + ψ̃`. The conductor is outside `Γ ⊇ ∂Ω`, so
			 * `Δ*ψ_coil = 0` INSIDE `Ω` and **the interior equation is
			 * untouched** — there is no coil term in the source at all. And `ψ̃`
			 * is `Δ*`-harmonic in the whole exterior and decays, its singular
			 * support having been subtracted, so the Gegenbauer expansion is
			 * valid for it. The conductor therefore enters **only through `Γ`**,
			 * additively and KNOWN, on both halves:
			 *
			 *     psi|_Gamma      =  Sum a_n C_n        +  psi_coil|_Gamma
			 *     q . nu|_Gamma   =  ( modal )          +  q_coil . nu|_Gamma
			 *
			 * No new unknowns and no change to the border's size.
			 *
			 * **BOTH HALVES LAND TOGETHER OR NOT AT ALL.** Adding the coil to the
			 * datum while leaving the transmission row alone is an inconsistent
			 * pair that converges to something — the same disguise the stale-load
			 * defect wore, where the border sat at 1e-17 while the answer was
			 * wrong. So this one call does both.
			 *
			 * **IT MUST BE OUTSIDE `Γ`, AND THAT IS NOW CHECKED — but only
			 * once both halves are in hand.** This paragraph used to end "AND
			 * THAT IS NOT CHECKED HERE", which was true of one call and not of
			 * the pair: the geometry is knowable the moment a DtN and a
			 * conductor set are both present, and
			 * meq::ExteriorCoilSet::clearance() is the half of it that needs no
			 * MFEM. So **both this and setExteriorCoupling() refuse** a
			 * conductor reaching inside `Γ`, whichever arrives second, and a
			 * call made before its partner is checked when the partner lands.
			 *
			 * A conductor inside `Ω` belongs in the SOURCE, via
			 * meq::CoilAugmentedSource, where its current is part of the interior
			 * equation; put it here and the interior equation silently loses it.
			 * One straddling `Γ` belongs in neither: `ψ_coil` is then not
			 * `Δ*`-harmonic where the expansion assumes it is, so the Gegenbauer
			 * series does not represent the field it is asked to, and the run
			 * converges to a machine nobody described.
			 *
			 * @param conductors borrowed, and must outlive the solve.
			 * @throws std::invalid_argument if a coupling is already set and any
			 *         conductor fails to clear its `Γ`.
			 */
			void setExteriorConductors( ExteriorCoilSet const &conductors );

			/// The conductors of setExteriorConductors(), or nullptr.
			ExteriorCoilSet const *exteriorConductors() const;

			/**
			 * `psi_c` for conductors INSIDE the domain: solve for the remainder
			 * `psi_p` of `psi = psi_c + psi_p` rather than for `psi` itself.
			 * CS-2.
			 *
			 * **THIS IS THE OPPOSITE CASE TO setExteriorConductors() AND THE
			 * ALGEBRA IS WHY.** That one needs its conductors OUTSIDE `Γ`,
			 * because there `psi_coil` is `Δ*`-harmonic in `Ω` and the conductor
			 * can enter through the boundary alone. Here it is inside, so
			 * `psi_c` is NOT harmonic — it carries the conductor's own delta —
			 * and that is exactly what makes the split work:
			 *
			 *     Δ* psi_p = Δ* psi − Δ* psi_c
			 *              = −mu0 R ( J_plasma + J_coil ) − ( −mu0 R J_coil )
			 *              = −mu0 R J_plasma
			 *
			 * **the conductor's delta cancels exactly**, and the remainder sees
			 * a bounded right-hand side supported on the plasma alone. So the
			 * conductor is in neither the mesh nor the source, and `psi_p` is
			 * smooth where `psi` is not.
			 *
			 * **WHAT THIS CHANGES FOR A CALLER, AND IT IS THE WHOLE COST.**
			 * setBoundaryData() keeps its meaning — it is the datum for the
			 * PHYSICAL `psi` — and what is imposed on `Γ` becomes
			 * `psi|_Γ − psi_c|_Γ`, computed here. But **the solved field stops
			 * being the physical field**: `potential()` and everything built on
			 * it return `psi_p`, and `psi` is `psi_c + psi_p`. Use
			 * conductorPsi() to add it back. That is the real cost of the
			 * split, and this tree has three defects of exactly that shape
			 * already (CLAUDE_FB.md, *Every consumer must read the total, and
			 * the views make forgetting hard*).
			 *
			 * **A NODE OR VERTEX ON A FILAMENT IS REFUSED HERE**
			 * (docs/conductors.rst, *Filaments, and a filament on a mesh
			 * point*): `psi_c` is genuinely infinite there, and catching
			 * it at setup naming the node is a better failure than
			 * meq::filamentPsi()'s throw from inside a solve. Proximity is fine
			 * and is deliberately NOT refused — see meq::ConductorField.
			 *
			 * @param conductors borrowed, and must outlive the solve.
			 * @throws std::invalid_argument if a mesh vertex or node coincides
			 *         with a filament, naming both; or if an exterior coupling
			 *         is set and a conductor does not lie strictly inside
			 *         `Γ` (CS-3).
			 */
			void setConductorField( ConductorField const &conductors );

			/// The conductors of setConductorField(), or nullptr.
			ConductorField const *conductorField() const;

			/// `psi_c` at a point, and **exactly zero** when no conductor field
			/// is set — so `psi_c + psi_p` is correct on every path and a caller
			/// need not branch on whether the split is in use.
			double conductorPsi( double radius, double z ) const;

			/// THE CONDUCTOR CACHES AS DATA, so a coupled run can write them
			/// once and read them back instead of rebuilding `psi_c` at every
			/// point of every element on every solve. `src/meq/ConductorStore.hpp`
			/// is the file format and says why this is a cache rather than a
			/// field. It is legitimate at all because the conductor currents do
			/// not move during a forward solve.
			///
			/// Empty, with a zero signature, when the split is not in use --
			/// there is then nothing to store and nothing that would read it.
			ConductorCache conductorCacheSnapshot() const;

			/// The signature this solver's caches WOULD carry, without
			/// building them. This is what a caller compares a file against
			/// before deciding to trust it, and computing it costs a walk over
			/// the mesh's vertices rather than a walk over its quadrature
			/// points.
			ConductorCacheSignature conductorCacheSignature() const;

			/// Install `cache` in place of rebuilding it.
			///
			/// **REFUSES ON ANY MISMATCH AND CHANGES NOTHING WHEN IT DOES**, so
			/// a caller may offer a file it is not sure of and fall through to
			/// the ordinary precompute. `reason` receives the sentence naming
			/// which field differed when the answer is false; it is left alone
			/// when the answer is true.
			///
			/// The quadrature half is additionally checked against the rule
			/// this mesh WOULD use, element by element, because the signature
			/// cannot see a quadrature order that changed without the mesh or
			/// the degree changing with it.
			///
			/// @return whether the cache was adopted.
			bool adoptConductorCache( ConductorCache const &cache,
			                          std::string &reason );

			/// Whether the last prepare() USED an adopted quadrature cache
			/// rather than rebuilding one.
			///
			/// This is a second question and not a restatement of
			/// adoptConductorCache()'s answer: the quadrature RULE is invisible
			/// to the signature, so a cache that passed every check there can
			/// still be declined at buildForms() when the rule turns out to
			/// differ -- which costs a rebuild and nothing else. A caller that
			/// cares whether it actually saved the work asks this, after
			/// solving.
			bool conductorCacheWasAdopted() const;

			/// Root the critical points on `q_c`'s INTERPOLANT rather than on
			/// `q_c`. Off by default; meq::CriticalPointFinder::
			/// setInterpolatedFlux() is where the trade is written down, and
			/// the short form is that it is safe from a warm start and is not
			/// safe from a cold one.
			void setInterpolatedConductorFlux( bool interpolate );
			bool interpolatedConductorFlux() const;

		private:
			/// The mesh's vertices, connectivity and attributes as one number.
			/// Positions are what decide where `psi_c` was evaluated, so this
			/// is the half of the signature the mesh owns.
			std::uint64_t meshDigest() const;

			/// Whether the held cache still belongs to THIS mesh, degree and
			/// conductor set. Re-asked at every prepare() rather than trusted
			/// from adoptConductorCache(), because an adaptive cycle refines
			/// the mesh under a solver that is not rebuilt -- and a dof count
			/// that happens to agree is not a mesh that agrees.
			bool pendingConductorCacheStillApplies() const;

			/// adoptConductorCache()'s cache, held until buildForms() and
			/// buildConductorNodalCache() can consume it. Empty when none was
			/// offered, which is what makes both of them unconditional.
			ConductorCache pendingConductorCache;

			/// Whether the last buildForms() took the pending quadrature cache
			/// instead of building one.
			bool conductorCacheAdopted = false;

			/// setInterpolatedConductorFlux().
			bool interpolateConductorFlux = false;

			/// `psi_c` at every potential dof, built once per mesh. Empty unless
			/// the split is in use.
			void buildConductorNodalCache();

			/// The rectangles an extremum search must not adopt an O-point of,
			/// from the SOURCE if it carries any and from the subtracted
			/// conductors otherwise. Filaments are deliberately excluded. See
			/// the definition for why the split silently turned this off.
			CoilSet const *filterConductors() const;

			/// `psi_c` at a SOURCE quadrature point, from
			/// meq::SourceIntegrator's own cache. Zero with no conductor
			/// field. See the definition for the five callers and for the
			/// failure it fixes.
			double conductorPsiAtQuadrature( int element, int point ) const;

			/// `psi_c` at one potential dof, from that cache. **Exactly zero
			/// when the cache is empty**, which is what lets every caller add
			/// it unconditionally. Exact rather than approximate because MEQ's
			/// spaces are `BasisType::GaussLobatto`, so a coefficient is the
			/// value at its node and this is the coefficient of the total.
			double conductorPsiAtDof( int dof ) const;

			std::vector< double > conductorNodalPsi;

			/// The SourceIntegrator buildForms() installed, borrowed so that
			/// the five plasma-current assemblies can reach its
			/// per-quadrature-point psi_c cache. NOT owned -- the potential
			/// mass form owns it -- and re-pointed by every buildForms(),
			/// which is also what replaces the form. See
			/// conductorPsiAtQuadrature().
			SourceIntegrator *sourceIntegrator = nullptr;

		public:

			/// The conductors' own `q . nu` at a point of `Gamma`, and zero when
			/// there are none. Public because the transmission machinery and its
			/// tests both need it, and because the AXIS RULE it carries is worth
			/// being able to check directly -- see the implementation.
			double conductorNormalFlux( double radius, double z,
			                            double nuR, double nuZ ) const;

			/// The same for setConductorField()'s SUBTRACTED conductors, with
			/// the same axis rule, and zero without a split. CS-3.
			///
			/// **THE TWO ENTER THE TRANSMISSION CONDITION WITH OPPOSITE SIGNS
			/// AND THAT IS NOT AN ASYMMETRY TO TIDY AWAY.** An exterior
			/// conductor's field is part of what the EXTERIOR carries, so its
			/// moment is subtracted from the interior side; a subtracted one is
			/// part of what the INTERIOR carries and the solved flux is missing
			/// it, so its moment is added. Same integral, different side of the
			/// equation.
			double conductorFieldNormalFlux( double radius, double z,
			                                 double nuR, double nuZ ) const;

			/// Each transmission row's two conductor terms,
			/// `int_Gamma ( q_coil . nu ) C_m dGamma`, swept exactly as
			/// exteriorTransmissionRows() sweeps -- @a outside for the
			/// conductors beyond `Gamma` and @a inside for the subtracted ones
			/// within it. Either is all zeros when its route carries no
			/// conductors.
			///
			/// **ONE SWEEP FOR BOTH, AND THE RULE IS WHY.** A moment taken on a
			/// different quadrature from the rows it is combined with leaves an
			/// `O( h )` mismatch against them, so the two must share the sweep
			/// as well as the rule; taking them separately is two chances for
			/// that to drift.
			void conductorMomentsOnGamma( ExteriorDtN const &exterior,
			                              std::vector<double> &outside,
			                              std::vector<double> &inside ) const;

			/// The rows of `T`: the transmission condition of
			/// docs/free_boundary.rst, *The coupled system*, tested against each
			/// exterior mode. The Neumann half of the coupling, and the other
			/// half of exteriorTraceColumns().
			///
			/// **WHAT THIS IS FOR.** `P` says what the exterior expansion imposes
			/// on `Gamma_h`; on its own that leaves `a` undetermined, since
			/// nothing yet says the two fields agree in their normal derivative.
			/// Row `m` is that statement:
			///
			///     T_m( q, a ) = INT_Gamma E_h( q_h ).nu C_m dGamma
			///                 + a_m * exterior.blockEntry( m )
			///
			/// and the returned vector is the first term's derivative with respect
			/// to the flux unknowns -- which, the term being LINEAR in `q_h`, is
			/// also the term itself contracted with the iterate. Each vector is
			/// full SOLUTION length, not trace length, and is non-zero only on the
			/// flux dofs of the elements owning a `Gamma_h` face.
			///
			/// **THE INTEGRAL CARRIES NO 1/R AND THAT IS NOT AN OMISSION.** The
			/// exterior block is diagonal in the weight `dGamma/R`, which is what
			/// makes the semicircle's DtN diagonal at all, so the interior term
			/// has to be tested in that same weight or the two do not meet. It
			/// is: the transmission condition equates `(1/R) dpsi/dnu` across
			/// `Gamma`, and MEQ's `q` IS `(1/R) grad_bar( psi )` -- so testing
			/// `q.nu` against `C_m` in the PLAIN measure `dGamma` already
			/// carries the `1/R` the exterior side carries in its weight.
			/// Writing `dGamma/R` here would divide by the radius twice. The
			/// flux is the asset again, for the fourth time in this tree.
			///
			/// **AND THE RADIUS THAT WOULD BE WRONG IS THE FOOT'S, NOT THE NODE'S**
			/// -- see meq::GridSampler, where reading a band quantity at the foot
			/// rather than at the point cost a factor of 1.7e5. Here the question
			/// does not arise, because no radius is read.
			///
			/// **CONSTANT IN THE ITERATE, LIKE `P`, AND FOR A DIFFERENT REASON.**
			/// `P` is constant because `psihat` enters every row linearly; this row
			/// is constant because the extension `E_h` is a linear operator on the
			/// flux and `nu`, `C_m` and the measure are geometry. So it is built
			/// once per mesh, and this method takes no iterate. If it ever needs
			/// one, the same claim has failed.
			///
			/// **THE SIGN IS CHOSEN HERE RATHER THAN INHERITED.** The assembled
			/// flux block holds `-q` (see the file comment), so the extension of it
			/// is negated on the way out. Compare transferredDatum(), which must
			/// hand mfem::PathLiftCoefficient the RAW block precisely because that
			/// class re-runs the integrator the assembly used; nothing is re-run
			/// here, so the convention is written out.
			///
			/// **THE MODES ARE INDEXED BY DEGREE FROM 2**, as in
			/// exteriorTraceColumns(), and the same off-by-TWO is waiting.
			///
			/// Throws std::logic_error on the fitted path, for the same reason
			/// exteriorTraceColumns() does.
			///
			/// **EVERY MODE IS BUILT IN ONE SWEEP AND SO THEY SHARE ONE
			/// SUPPORT.** The mode loop is innermost, inside the quadrature
			/// callback, so all `N` rows are written on exactly the same flux
			/// vdofs -- those of the elements owning a `Gamma_h` boundary face.
			/// @a support, when given, receives that index set, sorted ascending
			/// and free of duplicates, which is what meq::CompressedRows takes.
			/// It is checked rather than asserted: every non-zero of every
			/// returned row is verified to lie in it before returning, so a
			/// support list that has fallen out of step with the scatter is a
			/// throw and not a quietly shortened dot product.
			std::vector<mfem::Vector>
			exteriorTransmissionRows( ExteriorDtN const &exterior,
			                          std::vector<int> *support = nullptr ) const;

			/// Make `psi_bnd` an unknown too, pinned by `psi` at a prescribed
			/// point — FB-3.
			///
			/// **THE PLASMA EDGE IS WHERE THE PROFILES STOP, AND IN A FREE
			/// BOUNDARY IT IS NOT KNOWN IN ADVANCE.** The profiles are functions
			/// of `Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd )`, and `psi_bnd`
			/// is the flux at the limiter contact or the X-point — a functional
			/// of the solution, exactly as `psi_ax` is. So it gets a border row
			/// of its own and the bordered Newton becomes 2x2.
			///
			/// `( R, z )` is the limiter contact, and the constraint is `psi_bnd
			/// = psi_h` THERE -- inside the element containing the point, with
			/// the row that element's potential shape functions. See
			/// LimiterConstraint for the dof-snapping alternative this replaced
			/// on 2026-09-07 and for what it cost: an `O( h )` staircase in the
			/// requested point, 0.025 m wide on the shipped machine case.
			///
			/// **NPC ONLY**, and refused otherwise. Under the condensation `psi`
			/// is a function of the trace through every element's source, so both
			/// the row and the corner would have to be differenced — which is
			/// possible and is not built, because under NPC this border is
			/// exact.
			///
			/// Call with no point set — the default — and `psi_bnd` stays zero
			/// and the solve is the 1x1 it always was, arithmetically unchanged.
			void setBoundaryFluxPoint( double radius, double z );

			/**
			 * THE LIMITER AS A CURVE, RESTRICTED TO THE POLYGON THE MESH IS
			 * FITTED TO -- `psi_bnd = max psi_h` over it, contact FOUND.
			 *
			 * @param attribute  the ELEMENT attribute of the region the limiter
			 *                   encloses. The limiter is that region's boundary:
			 *                   every interior face with this attribute on one
			 *                   side and something else on the other.
			 *
			 * **THE POLYGON IS NOT AN APPROXIMATION MEQ CHOOSES, IT IS THE
			 * MESH.** `tools/mesh/halfdisc.py --limiter` fragments the limiter
			 * circle into the geometry, so its edges ARE mesh faces and its
			 * vertices ARE mesh vertices -- measured, they sit on the true
			 * circle to **3.3e-16**, and the polygon's length falls short of the
			 * circle's only by the chords ( 2.189108 against 2.199115 at
			 * `--size 0.12` ). So there is no separate limiter geometry to keep
			 * consistent with the mesh, no cut elements, and no question of
			 * which element a contact belongs to: the contact is on a face, and
			 * `O( h^2 )` of inscription is the whole geometric error.
			 *
			 * **AN ELEMENT ATTRIBUTE AND NOT A BOUNDARY ONE, AND THAT IS LOAD
			 * BEARING.** `halfdisc.py`'s own docstring records why: MFEM's gmsh
			 * reader turns 1-D elements into BOUNDARY elements whether or not
			 * they are topologically on the boundary, and EnableHybridization
			 * registers a flux constraint on every marked boundary attribute --
			 * so a limiter tagged as a 1-D group would impose a boundary
			 * condition through the middle of the plasma. Asking for the
			 * interface between two ELEMENT attributes cannot do that.
			 *
			 * **`psi_h` IS TWO-VALUED ON THOSE FACES AND THE PLASMA SIDE WINS.**
			 * The field is `L2`, so the face carries one value from each
			 * neighbour, differing by `O( h^{k+1} )`. The value taken is the one
			 * from the element carrying `attribute` -- the region the limiter
			 * encloses, which is where the plasma is -- because that is the
			 * element whose quadrature points the profiles are evaluated at, so
			 * the edge the constraint defines is the edge the source sees.
			 *
			 * **NPC ONLY**, and refused otherwise, for setBoundaryFluxPoint()'s
			 * reason: the row is a covector on the POTENTIAL.
			 *
			 * @throws std::logic_error if a contact point was already prescribed
			 *         by setBoundaryFluxPoint(). The two are alternatives and
			 *         naming both is a configuration that cannot be honoured
			 *         rather than one with a sensible precedence.
			 * @throws std::invalid_argument if the attribute is not positive.
			 */
			void setLimiterSurface( int attribute );

			/// Where the last solve put the limiter contact, and whether the
			/// polygon was searched at all. Valid after solve(); false, and
			/// zeroes, unless setLimiterSurface() was called.
			bool limiterContactWasLocated() const;
			double limiterContactR() const;
			double limiterContactZ() const;

			/**
			 * XP-3: `psi_bnd` AT AN X-POINT THAT IS ITSELF TWO UNKNOWNS OF THE
			 * SAME NEWTON. docs/free_boundary.rst, *The plasma boundary flux, and
			 * the other borders*.
			 *
			 * @param R,z  where the X-point is BELIEVED to be. It is an initial
			 *             value for an unknown, not a prescription, and a
			 *             re-solve continues from wherever the last one left it
			 *             -- as the profile scale does.
			 *
			 * setBoundaryFluxPoint() pins `psi_bnd` at a PRESCRIBED point, which
			 * is right for a limiter -- the contact is a piece of hardware -- and
			 * wrong for a divertor, whose X-point is a functional of the solution
			 * and moves as Newton moves. XP-2 answers that with an OUTER fixed
			 * point: solve pinned, locate the saddle, re-pin, re-solve. This is
			 * the same statement made INSIDE the Newton, so the three constraints
			 *
			 *     q_r( R_X, z_X )           = 0
			 *     q_z( R_X, z_X )           = 0
			 *     psi_bnd - psi_h( R_X, z_X ) = 0
			 *
			 * close together on one factorisation per step.
			 *
			 * **THE TWO NEW UNKNOWNS COST NO BACKSOLVE, WHICH IS NOT OBVIOUS AND
			 * IS THE WHOLE ECONOMY OF THE STAGE.** The bordered elimination pays
			 * one backsolve per border COLUMN, `c_j = dR/dp_j`, and the field
			 * residual does not contain `( R_X, z_X )` at all: they reach it only
			 * through `psi_bnd`, which has a column of its own already. So both
			 * columns are exactly zero, `z_j = J^-1 0 = 0`, and the system grows
			 * from `( N + 2 )` to `( N + 4 )` in the DENSE corner alone. An
			 * X-point costs two rows of a 4x4 and nothing else.
			 *
			 * **AND THE CORNER BLOCK IS EXACT, WHERE IT WAS EXPECTED NOT TO
			 * BE.** The expectation read the block `d( q_r, q_z )/d( R_X, z_X )`
			 * as `grad q` -- the potential's Hessian -- with no solved variable
			 * for it, differentiating an L2 field of degree `k` leaving
			 * `k - 1`. That is true of `grad q` as an approximation of the
			 * CONTINUOUS Hessian and it is not what Newton needs: the derivative
			 * wanted is that of the DISCRETE residual, and `q_h` is a polynomial
			 * on its element, so `dq_h/dx` there is exact arithmetic. The same
			 * goes for `d psi_h/d( R_X, z_X )` in the `psi_bnd` row. Nothing on
			 * this path is differenced.
			 *
			 * **WHAT IS NOT SMOOTH IS THE ELEMENT CHANGING.** `q_h` is
			 * discontinuous across a face, so the residual the border rows
			 * evaluate jumps by `O( h^{k+1} )` when the iterate carries the point
			 * over a mesh line. The element is therefore FROZEN within a Jacobian
			 * and re-decided at each accepted step, which is the discipline the
			 * axis row and the limiter contact already keep -- and a point a hair
			 * outside its own element is evaluated IN it rather than refused, so
			 * that a step across a face is a jump in the residual and not a
			 * failure to have one.
			 *
			 * **NPC ONLY**, and refused otherwise: the two new rows are covectors
			 * on the FLUX, and only under NonlinearOrdering::NPC is the flux an
			 * unknown of the system.
			 *
			 * **IT DOES NOT DECIDE WHICH critical point BOUNDS THE PLASMA.** That
			 * is a discrete choice, it is not differentiable, and it
			 * stays where XP-2 put it: outside the Newton. This follows ONE
			 * saddle, from the value given here, exactly as the axis constraint
			 * follows one O-point.
			 *
			 * @throws std::logic_error if a limiter was already named by
			 *         setBoundaryFluxPoint() or setLimiterSurface(). They are
			 *         alternatives: all three pin the same unknown.
			 * @throws std::invalid_argument if the point is not finite, or `R` is
			 *         not strictly positive -- the symmetry axis is not an
			 *         X-point and the flux mass degenerates there.
			 */
			void setXPointBoundary( double radius, double z );

			/**
			 * HOW HEAVILY XP-3's TWO ROWS COUNT IN THE LINE SEARCH'S MERIT, as
			 * a multiplier on the `R h` that converts `q` into a flux. One is
			 * the natural scale and the default; this exists because the
			 * natural scale is not always the useful one.
			 *
			 * **THE MERIT IS NOT THE EQUATION AND THIS CHANGES ONLY THE MERIT.**
			 * The border still solves `q_r = q_z = 0`, and a converged answer is
			 * a converged answer at any weight. What moves is which trial step
			 * the Armijo backtracking is willing to accept, so this buys
			 * ITERATIONS and must not buy a different equilibrium -- which is
			 * the property to assert when using it.
			 *
			 * **WHY IT IS WORTH A KNOB, MEASURED.** On the `freegs4e` benchmark's
			 * MAST case the first support sweep takes 43 Newton iterations, 26 of
			 * them a plateau where the line search halves eight or nine times per
			 * step and accepts 1/128 to 1/256 of the direction while the residual
			 * falls 0.7% an iteration. The decomposition says why: the axis row
			 * contributes about 0.75 of the merit and the X-point rows about
			 * 0.07, so a step that would fix the X-point is never worth taking
			 * and it crawls a millimetre at a time -- 9 cm away from a seed that
			 * was 1 cm from the answer, and back. At weight 20 that case takes
			 * 35 iterations instead of 56 and returns `psi_ax` to every digit.
			 *
			 * **AND THERE IS NO GOOD UNIVERSAL VALUE, WHICH IS WHY THIS IS A
			 * KNOB AND NOT A BETTER DEFAULT.** The sensitivity INVERTS between
			 * cases. On `examples/diverted-tokamak.toml` the bootstrap sweep
			 * costs 13 iterations at 0.25, **14 at the default**, and **82 at
			 * 4.0** -- so the natural scale is already right there and raising
			 * the weight is six times worse, while on MAST raising it is the
			 * only thing that helps. Anything above about 30 fails MAST
			 * outright, *"no damping gave a finite residual -- psi_ax through
			 * zero"*, which is the other rows being starved in the merit.
			 * **Measure the case; do not carry a value between them.**
			 * MEASUREMENTS.md M-113. Two weights were built to explain it and
			 * did not: a weight on the whole border,
			 * which SATURATES upward because `gamma` is then an overall factor
			 * and Armijo is scale invariant, and a weight on the `psi_ax` row,
			 * whose default turns out to be a local optimum with both
			 * directions worse and both ends failing.
			 *
			 * @throws std::invalid_argument if not finite and positive.
			 */
			void setXPointMeritWeight( double weight );

			/// What the Armijo backtracking compares.
			enum class LineSearchMerit
			{
				/// `augmentedNorm` -- the field residual and every border
				/// constraint, weighted. What MEQ has always used.
				Augmented,
				/// `|| R ||`, the FIELD BLOCK ALONE.
				///
				/// **THE FIELD BLOCK IS THE ONLY PART THE STEP LINEARISES, AND
				/// THAT IS THE ARGUMENT FOR IT.** The augmented merit adds
				/// constraints evaluated after `peakAt()`,
				/// `refreshLimiterContact()` and `refreshXPoint()` have
				/// RE-LOCATED the axis, the contact and the saddle inside every
				/// trial -- root finds the bordered system never linearises,
				/// treating the located points as fixed. Measured on the
				/// `freegs4e` benchmark's MAST case: the field block's deviation
				/// from `( 1 - a )|| R_0 ||` falls by 3.3 to 4.0 per halving,
				/// which is the `O( a^2 )` an exact Newton direction owes, while
				/// the augmented merit's own remainder does not. So the step
				/// descends `|| R ||` and the line search was being asked about
				/// something else.
				Field
			};

			/// Which merit the line search compares. `Augmented` by default,
			/// which is what every measurement before MEASUREMENTS.md M-115 was
			/// taken with.
			void setLineSearchMerit( LineSearchMerit choice );

			/// The choice setLineSearchMerit() last made.
			LineSearchMerit lineSearchMerit() const;

			/// The weight setXPointMeritWeight() last set. One by default.
			double xPointMeritWeight() const;

			/**
			 * @brief Reject any line-search trial that carries XP-3's X-point
			 *        further than @a length metres from the seed
			 *        setXPointBoundary() was given. Zero, the default, is off.
			 *
			 * The rejection is refreshXPoint()'s out-of-the-mesh rejection moved
			 * inward: the trial throws inside the Armijo loop and is halved, so a
			 * step that would relocate the null is shortened until it does not.
			 * BS-5, MEASUREMENTS.md M-247 and M-248.
			 *
			 * **A BRANCH CONTROL, NOT A STEP RULE, AND MEASURED TO BE ONE**
			 * (MEASUREMENTS.md M-247). On the frozen support, applied from the
			 * first solve it lost MAST's and MAST-U's cold solves and reported
			 * one machine converged with its axis 1.39 m off; applied only after
			 * a solve had FAILED, at 0.03 to 0.10 of `[boundary.exterior]
			 * Radius`, it closed the two X-point excursions among the cold
			 * failures and moved nothing. On the live support with the cut
			 * rule its length chooses which equilibrium the cold solve reaches
			 * (M-702). So it is a library setter and never a TOML key; the
			 * driver sets it on its retry rung and on the cut rule's cold
			 * branch stage.
			 *
			 * ANCHORED AT THE SEED and not at each step's start: a cap on one
			 * step lets a run of short steps walk past it, and measured worse on
			 * every case.
			 *
			 * @throws std::invalid_argument for a negative or non-finite length.
			 */
			void setXPointRelocationCap( double length );

			/// The cap setXPointRelocationCap() last set, metres; zero is off.
			double xPointRelocationCap() const;

			/// Line-search trials the cap has rejected over this solver's
			/// life -- the count that says it did anything.
			long xPointCapRejections() const;


			/// Whether setXPointBoundary() made the X-point an unknown.
			bool xPointIsAnUnknown() const;

			/// Whether psi_bnd is an unknown of the solve -- pinned at a
			/// limiter point or contact, or at the X-point -- rather than the
			/// boundary datum's.
			bool boundaryFluxIsAnUnknown() const { return boundaryFluxIsUnknown; }

			/// Where the last solve left the X-point, and whether it was still
			/// inside the mesh at the end. Valid after solve(); false, and the
			/// values setXPointBoundary() was given, otherwise.
			bool xPointWasLocated() const;
			double xPointR() const;
			double xPointZ() const;

			/**
			 * PRESCRIBE THE PLASMA CURRENT AND SOLVE FOR THE PROFILE SCALE,
			 * which is how every production free-boundary code poses this.
			 *
			 * The profiles then give the SHAPE of the current and this gives its
			 * SIZE. meq::NormalisedSource::setCurrentScale explains why the
			 * alternative -- fixing the amplitude -- is a non-linear eigenvalue
			 * problem whose eigenvalue depends on a plasma region that is itself
			 * unknown, and why scaling the amplitude cannot fix it.
			 *
			 * @param muZeroCurrent  `mu0 * I_p`, NOT `I_p`.
			 *
			 * **THE ARGUMENT IS `mu0 I_p` DELIBERATELY, AND IT IS THE QUANTITY
			 * EVERYTHING HERE ALREADY SPEAKS IN.** Ampere's law through this
			 * solver reads `oint q.nu dGamma = -mu0 I_p`, outwardFlux() returns
			 * the left side, and the constraint below is assembled as
			 * `int F/R dOmega`, which IS `mu0 I_p`. Taking a current in amperes
			 * would mean knowing `mu0` here, and a `mu0` that disagreed with the
			 * source's own would scale two terms of one equation differently and
			 * converge, at full order, to a machine nobody described -- the trap
			 * CLAUDE.md records for why a coil block carries no `Mu0` key.
			 *
			 * **NPC ONLY**, and refused otherwise, for setBoundaryFluxPoint()'s
			 * reason: the row is a covector on the POTENTIAL, which is an
			 * unknown only under NPC.
			 *
			 * @throws std::invalid_argument if not finite or zero.
			 */
			void setPlasmaCurrent( double muZeroCurrent );

			/// The prescribed `mu0 I_p` (setPlasmaCurrent()), zero where none is.
			double plasmaCurrentTarget() const
			{
				return currentIsUnknown ? targetMuZeroCurrent : 0.0;
			}

			/// The converged scale. One unless setPlasmaCurrent() was called.
			double plasmaCurrentScale() const;

			/**
			 * WHERE THE PROFILE SCALE STARTS, FOR THE NEXT SOLVE ONLY.
			 *
			 * The scale is a border unknown and starts every solve at
			 * plasmaCurrentScale() -- one on a fresh solver, the last answer on
			 * a re-solve -- and solve() then TELLS THE SOURCE, so a scale a
			 * caller put on the shared meq::NormalisedSource before solve() is
			 * overwritten before the first residual reads it. This is how a
			 * fresh solver starts somewhere else, and the driver does it on
			 * every fresh bordered solver that is handed a field solved at
			 * some scale: a restart from a `.nc`, whose whole iterate is the
			 * answer's only together with the scale that answer was solved at,
			 * and each adaptive cycle after the first (MEASUREMENTS.md M-312).
			 *
			 * **MEASURED, AND IT IS THE WHOLE OF A SINGLE-PRECISION RESTART'S
			 * DRIFT.** `examples/limited-tokamak.toml` restarted from its own
			 * `.nc` with the file's scale set on the source alone starts at
			 * scale 1 against the answer's 1.000906: a first field residual of
			 * 2.6e-05 where the run that wrote the file ended at 1.4e-07, two
			 * Newton steps, and a psi_ax 3.1e-05 to 5.6e-05 relative from the
			 * run's own (MKL 2026.2 and 2026.1). Started here, the first
			 * field residual is the run's last to every printed digit, the
			 * restart takes no step in either precision, and psi_ax is the
			 * run's own.
			 * OutputConversion's theRestartCarriesTheWholeState.
			 *
			 * CONSUMED by the solve that reads it, as setBoundaryFluxInitial()
			 * is: a second solve on the same solver continues from the
			 * previous answer's scale, as an ordinary re-solve does.
			 *
			 * @throws std::invalid_argument if @a scale is not finite or zero:
			 *         the scale multiplies the whole plasma source, and zero is
			 *         the trivial branch.
			 */
			void setPlasmaCurrentScaleInitial( double scale );

			/**
			 * A PRESCRIBED CURRENT THE PLASMA TERM CANNOT TELL FROM ZERO IS
			 * REFUSED, and this is the floor it is told against: the solve
			 * refuses, at its starting iterate, a target with
			 *
			 *     | mu0 I_p | <= delta int | F_plasma |/R
			 *
			 * (plasmaCurrentMagnitude()). F is linear in the scale, so the
			 * scale's column is dI/dlambda = I/lambda, and at a root whose
			 * current is zero it vanishes: the scale is then decided at second
			 * order or not at all, and the bordered Newton wanders or crawls
			 * rather than failing (MovingPlasmaEdge, whose plasma term
			 * -Delta*( c phi^m ) carries no net current, prescribed the
			 * current its exact solution delivers: M-441). The start's
			 * current row identically zero -- an empty support -- is refused
			 * by name too, where no setBorderRegularisation() is set to damp
			 * it.
			 *
			 * DERIVED, unset: N epsilon, N the number of quadrature points the
			 * current is summed over and epsilon the working precision's --
			 * the sum's own round-off bound, below which the target is the
			 * integral's noise.
			 *
			 * @throws std::invalid_argument unless 0 <= @a delta < 1.
			 */
			void setPlasmaCurrentDeterminacy( double delta );

			/// `int F_plasma/R` over the domain at the converged state, which is
			/// `mu0 I_p`. Zero unless setPlasmaCurrent() was called.
			double plasmaCurrent() const;

			/**
			 * `int F_plasma/R` over the domain at the CURRENT STATE, `mu0 I_p`,
			 * whether or not the current is a border unknown -- the same
			 * quadrature the current row is assembled from, so on a solve with
			 * setPlasmaCurrent() it is plasmaCurrent() to round-off.
			 *
			 * **IT IS WHAT THE q-DRIVEN LOOP'S CURRENT PIN READS.** There the
			 * current selects one member of the family of equilibria sharing
			 * `p( Psi_N )` and `q( Psi_N )`, and it does so as a row of the
			 * OUTER system with the profile scale left at one: a border here
			 * would rescale `p` and `g g'` together, and the loop would then
			 * fit a `g^2` the equilibrium does not have
			 * (MEASUREMENTS.md M-356).
			 *
			 * Over `Omega_h`: on a curved boundary the band's sliver of current
			 * is not counted, as it is not by the current row.
			 */
			double deliveredPlasmaCurrent() const;

			/**
			 * `int f( R, z, psi_h ) dR dz` over `Omega_h` at the current state:
			 * the potential `psi_h` at each quadrature point, two orders above
			 * the field's as the source rule takes. Serial and on the host.
			 *
			 * **WHAT THE q-DRIVEN LOOP'S TOROIDAL-FLUX PIN READS**: the
			 * delivered `Phi = int_plasma g( psi )/R dA` of the equilibrium the
			 * loop solved, with `f` zero outside the plasma (MEASUREMENTS.md
			 * M-362). Over `Omega_h`, as
			 * deliveredPlasmaCurrent() is: a curved boundary's band is not
			 * counted.
			 */
			/**
			 * WHETHER THE POINT ROUTES MAY RUN ON THE DEVICE under a Device that
			 * allows one: addSourceColumns() (and so assembleSourceDerivative()),
			 * integrateOverDomain(), deliveredPlasmaCurrent() and
			 * sourceTableReach() take the potential at every quadrature point
			 * from a kernel, evaluate their integrand on the host there, and
			 * scatter on the device; the host loop's geometry and shapes are
			 * what they skip (M-386). On by default; off is the host loop,
			 * kept for the tests that compare the two.
			 */
			void setDevicePointRoutes( bool allowed );

			/**
			 * WHETHER setTauFollowsReaction()'S FACE STABILISATION MAY TAKE
			 * UPSTREAM'S DEVICE SEAM under a Device whose device integrand is
			 * in use: the residual and the gradient then evaluate it on the
			 * device through meq::DeviceFaceTauInputs, batched with the live
			 * face constraint admitted. On by default; off is MFEM's element
			 * loop on the stabilisation's host Eval() and EvalGrad(), kept for
			 * the test that compares the two (FollowingTauSeam).
			 */
			void setFaceTauSeam( bool allowed );

			/**
			 * `int_Omega_h f( Psi )/R dA`, @a f a PsiIntegrand, by
			 * integrateOverDomain()'s rule and domain: every element, `psi_h`
			 * alone, `R > 0`. One partial per element summed in element order
			 * in double; on the device under one (the per-element partials
			 * accumulated in double there too), where the map is affine. The
			 * delivered toroidal flux with `f = g` (Run, M-362).
			 */
			double integratePsiIntegrand( PsiIntegrand const &f ) const;

			/**
			 * assembleSourceDerivative() with `dF/dp = f( Psi )`, @a f a
			 * PsiIntegrand: `-int f phi_i/R` over the plasma's elements by the
			 * source rule, psi_c included. On the device under one, by the
			 * plasma loops' kernel, where the source has a POD form; the host
			 * loop otherwise. What the q-driven pin rows contract.
			 */
			void assemblePsiIntegrandColumn( mfem::Vector const &state, PsiIntegrand const &f,
			                                 mfem::Vector &out );

			/**
			 * THE EDGE'S PART OF THE DERIVATIVE OF int_{Omega_p} f( Psi )/R, on
			 * the cut rule (EDGE-NEWTON-PLAN.md section 1.5): into @a out, the
			 * state-sized covector + s int f( 0+ ) phi_j/( R |grad psi_h| ) on
			 * the cut elements' potential dofs, and into @a againstBoundary its
			 * psi_bnd corner, the sum's negative. The interior part is the
			 * slope integrand's column, assemblePsiIntegrandColumn(). Zero
			 * where the cut rule is not in force. Host only: refused under a
			 * Device on the cut rule until its device quantity lands.
			 */
			void assemblePsiIntegrandEdge( mfem::Vector const &state, PsiIntegrand const &f,
			                               mfem::Vector &out, double &againstBoundary ) const;

			/// How many times a point route ran on the device.
			long devicePointRoutesTaken() const;

			double integrateOverDomain(
				std::function<double( double radius, double z, double psi )> const &integrand ) const;

			/**
			 * THE PIECES OF d( deliveredPlasmaCurrent() ) AT @a state: the
			 * current row, `( w W ) scaledDFdPsi/R phi_j` over the potential
			 * dofs, and its corner against `psi_ax`, `sum ( w W/R ) dF/dpsi_ax`
			 * (and, into @a againstBoundary when given, against `psi_bnd`)
			 * -- the bordered current solve's own, assembleCurrentRow() and
			 * assembleCurrentNormalisationCorner(), on their device routes
			 * where the state is resident. A tangent's change of the delivered
			 * current is the row against its potential block, the corner times
			 * its `psi_ax`, and `-sum` of assembleSourceDerivative()'s vector
			 * of the parameter over the potential block (the shape functions
			 * sum to one). What the q-driven loop's current pin is linearised
			 * with (meq::SafetyFactorEquilibrium).
			 */
			void plasmaCurrentLinearisation( mfem::Vector const &state, mfem::Vector &row,
			                                 double &againstAxis, double *againstBoundary = nullptr ) const;

			/**
			 * `d( mu0 I_p )/d lambda` ALONG THE SOLUTION MANIFOLD -- how much
			 * current the profile scale actually BUYS, with the field, the
			 * normalisation, the X-point and the exterior all re-solving.
			 * NaN unless setPlasmaCurrent() made the scale an unknown.
			 *
			 * **THIS IS NOT THE PARTIAL DERIVATIVE, AND THE PARTIAL ONE IS
			 * USELESS.** `F` is linear in `lambda`, so at a frozen field
			 * `d( int F/R )/d lambda` is just `( int F/R )/lambda` -- never
			 * small, never informative, and already assembled as the corner
			 * entry. What decides whether the current row is well posed is the
			 * TOTAL derivative, and that is the Schur complement the bordered
			 * solve forms anyway: with `S` the reduced border matrix, the
			 * sensitivity of border residual `i` to unknown `i` holding every
			 * OTHER border residual at zero is `1/( S^-1 )_ii`. One extra solve
			 * against a factorisation that already exists, on a matrix of order
			 * at most `4 + modes`.
			 *
			 * **WHY IT IS WORTH REPORTING AT ALL.** A free-boundary equilibrium
			 * at fixed coil currents has an EQUILIBRIUM CURRENT LIMIT: raising
			 * the amplitude raises the current density and shrinks the plasma,
			 * and past a point the second wins, so `I_p( lambda )` turns over.
			 * A prescribed current at or near that turning point is a double
			 * root -- two equilibria nearly on top of each other, this
			 * derivative through zero between them, and which one is reported
			 * decided by where `psi_ax` started. MEASURED on the `freegs4e`
			 * benchmark's machine A, where the target sits 0.065% below the
			 * maximum and the two roots differ by 2.5e-02 in `psi_ax` on
			 * the freegs4e benchmark's machine A. Nothing else MEQ prints says so,
			 * and both roots converge quadratically and report the current they
			 * were asked for.
			 *
			 * Divide by the SOURCE's `mu0` for amperes; better still, form the
			 * dimensionless `( lambda/mu0 I_p ) d( mu0 I_p )/d lambda`, which is
			 * about 1 on a healthy case and passes through 0 at the fold.
			 */
			double plasmaCurrentSensitivity() const;

			/// meq::FreeCircuit, which lives with the coils so the MFEM-free
			/// configuration layer can build one.
			using FreeCircuit = ::meq::FreeCircuit;

			/**
			 * @brief MAKE SOME COIL CURRENTS UNKNOWNS OF THE BORDERED NEWTON.
			 *        INVERSE-AND-RECONSTRUCTION-PLAN.md section 4, stage IV-3.
			 *
			 * Each circuit's current becomes one more border unknown, and its
			 * COLUMN `dR/dI` is constant: the coil term of the source is
			 * `mu0 R I/area` on the coil's rectangle and does not depend on
			 * `psi`, the support or the iterate (plan section 3.3). So the
			 * column is measured once per solve, by a difference that is exact
			 * because the residual is affine in `I`, and each free current
			 * costs one backsolve per Newton step and nothing else. No existing
			 * border row depends on a coil current, so every corner entry
			 * against one is exactly zero.
			 *
			 * **THE CURRENTS MOVE IN @a coils ITSELF**, which must be the set
			 * the source carries -- `source.conductors()` is compared by
			 * address. The solved currents are therefore what every reader of
			 * the set sees afterwards, and there is no second copy of them that
			 * could disagree with the field. The seed is what the set holds
			 * when this is called, and every member of a circuit must already
			 * carry `multiplier * I` for one `I`.
			 *
			 * **TARGETS ARE WHAT DETERMINE THEM**: addIsofluxTarget(),
			 * addXPointTarget() and addCriticalPointTarget(). A free
			 * current with no target is refused at solve(), and so is a target
			 * with no free current, since neither poses a problem. The dense
			 * corner then stops being square and is solved as the regularised
			 * least squares of meq::solveRegularisedLeastSquares(), which is the
			 * whole of the new numerical content: a Newton step when the targets
			 * are reachable, a Gauss-Newton step when they are not.
			 *
			 * @param regularisation  `gamma` per circuit, in units of flux per
			 *        ampere, applied to the STEP in each current (plan section
			 *        4.4). Empty means zero for every circuit, which is the
			 *        minimum-norm Newton step. Large damps the currents toward
			 *        the forward problem.
			 *
			 * **WHAT IS REFUSED, AT solve()**: anything but the bordered,
			 * normalised path; a set the source does not carry; conductors
			 * entering through an analytic field -- setConductorField() or
			 * setExteriorConductors() -- because then a current enters terms
			 * this column does not measure; and a configured mfem::Device,
			 * whose integrand uploads a SNAPSHOT of the coil currents
			 * (MEASUREMENTS.md M-239's lesson: an upload of host state goes
			 * stale when the host state moves).
			 *
			 * @throws std::invalid_argument here for a null set, an empty or
			 *         malformed circuit, an index out of range, a coil in two
			 *         circuits, a zero or non-finite multiplier, members whose
			 *         currents are not one circuit current, or a negative or
			 *         non-finite gamma.
			 */
			void setFreeCurrents( std::shared_ptr< CoilSet > coils,
			                      std::vector< FreeCircuit > circuits,
			                      std::vector< double > regularisation = {} );

			/**
			 * @brief Ask that `psi( R1, Z1 ) = psi( R2, Z2 )`. Plan section 5,
			 *        the first row.
			 *
			 * The points are PRESCRIBED, so the row is the difference of two
			 * potential shape-function covectors and needs no envelope argument
			 * -- it is the psi_ax row without the root find. Both points are
			 * located once per solve and must lie in the mesh.
			 *
			 * @throws std::invalid_argument for a non-finite coordinate, or two
			 *         coincident points, which is a row of zeros.
			 */
			void addIsofluxTarget( double r1, double z1, double r2, double z2 );

			/**
			 * @brief Ask that the X-point THIS SOLVE IS TRACKING sit at
			 *        ( @a radius, @a z ). Plan section 5, the fourth row, and
			 *        IV-4. Two rows.
			 *
			 * **IT PINS XP-3's TWO UNKNOWNS AND SO NEEDS THEM**:
			 * setXPointBoundary() is refused at solve() without it. That is
			 * the topology guarantee section 5 builds this row first for --
			 * the saddle moved is the one the solve was following from its
			 * seed, never a critical point that happens to be nearer.
			 *
			 * **THE CONSTRAINT IS THE DISPLACEMENT `x_X - x_target`, LINEAR IN
			 * XP-3's UNKNOWNS, SO ITS ROW IS ITS EXACT DERIVATIVE.** It is
			 * weighted into the merit by `xScale sqrt| det grad q_h |`, frozen
			 * at the first iterate with a field: the `q` a saddle displaced by
			 * that much would leave at the target, so the row speaks XP-3's
			 * units. Frozen and not the iterate's, because `H ( x_X -
			 * x_target )` with a moving `H` has a derivative this row does not
			 * assemble wherever the target is not met -- which made a best fit
			 * creep UPHILL, measured (MEASUREMENTS.md M-252).
			 * targetResiduals() reports it in metres.
			 */
			void addXPointTarget( double radius, double z );

			/**
			 * @brief Ask that `q_h( radius, z ) = 0`: SOME critical point at
			 *        that place. Plan section 5, the third row. Two rows.
			 *
			 * freegs4e's form. Fixed point, so the rows are the flux shape
			 * functions of the containing element there, exact, with nothing
			 * to locate per iterate. **IT IS SATISFIED BY ANY CRITICAL
			 * POINT** -- an O-point too -- which is the degeneracy
			 * addXPointTarget() exists to avoid; on a solve that also tracks
			 * an X-point the two agree only if the tracked saddle is the one
			 * that arrives. Weighted by `R h` at the point, the same
			 * conversion of `q` into a change of `psi` across one element that
			 * `xScale` makes for XP-3's rows.
			 */
			void addCriticalPointTarget( double radius, double z );

			/// Undo setFreeCurrents() and every target: the next solve is the
			/// forward problem, at whatever currents the set holds.
			void clearInverse();

			/// Whether setFreeCurrents() has made any current an unknown.
			bool inverseIsPosed() const;

			/// The circuit currents the last solve reached -- or the seeds,
			/// before one -- in the order setFreeCurrents() was given them.
			std::vector< double > freeCircuitCurrents() const;

			/**
			 * Every target ROW at the last solve's answer, in the order the
			 * targets were added and two rows for each point target:
			 * `psi( P1 ) - psi( P2 )` for an isoflux pair, `( q_r, q_z )` at the
			 * point for a critical-point target, and `x_X - x_target` in METRES
			 * for an X-point target.
			 */
			std::vector< double > targetResiduals() const;

			/**
			 * THE NUMERICAL RANK OF THE LAST STEP'S CORNER, and its nullity
			 * against the corner's column count -- every border unknown and
			 * every free current. Plan section 4.5: Lackner's warning made
			 * quantitative. A nullity above zero is the number of directions in
			 * the currents the targets did not determine and the
			 * regularisation (or the minimum norm) chose instead.
			 */
			int inverseRank() const;
			int inverseNullity() const;

			/// The singular values of that corner, largest first, AFTER the
			/// row weighting and the current columns' scaling. Their spread is
			/// the honest companion of the rank: a corner of full rank whose
			/// smallest value is eleven orders below its largest determines the
			/// currents only in exact arithmetic, and that ratio is what
			/// multiplies a target's error into a current's.
			std::vector< double > inverseSingularValues() const;

			/**
			 * WHETHER THE LAST SOLVE MET ITS TARGETS, OR CONVERGED TO THE BEST
			 * FIT TO THEM. Plan section 4.5.
			 *
			 * A solve whose targets the machine cannot reach does not fail: it
			 * stops where the linear model can remove no more of the misfit
			 * than the tolerance's worth, with every other constraint met, and
			 * reports false here. That is a legitimate answer to "what is the
			 * best this machine can do" and **must be read as such and never as
			 * the shape that was asked for** -- targetResiduals() says by how
			 * much it is not. True whenever the whole merit, targets included,
			 * reached the tolerance.
			 */
			bool inverseTargetsMet() const;

			/**
			 * COUPLE THE EXTERIOR TO THE SOLVE, so that the Gegenbauer
			 * coefficients on `Gamma` become unknowns of the same Newton rather
			 * than being recovered afterwards by superposition.
			 *
			 * FB-5. FB-1b already solves for them, and does it by running one
			 * full solve per mode and adding the answers -- which is exact and
			 * is available only because that problem is LINEAR. A plasma source
			 * is not, and superposition stops meaning anything the moment
			 * `F` depends on `psi`. This is the same system solved as one
			 * bordered Newton instead:
			 *
			 *     T_m( x, a ) = ( transmission integral of x )_m
			 *                   + blockEntry( m ) a_m = 0
			 *
			 * with the `psi_ax` and `psi_bnd` rows beside it, N + 2 borders
			 * against ONE factorisation.
			 *
			 * WHAT IT COSTS IS N + 2 EXTRA BACKSOLVES AND NO EXTRA
			 * FACTORISATION, which is the whole reason the border is the right
			 * structure: `MixedSystemNPCSolver::Mult()` is reduce, backsolve, recover,
			 * and `SetReuseSymbolic()` keeps the symbolic analysis across the
			 * Newton run.
			 *
			 * AND EVERY EXTERIOR COLUMN IS CONSTANT, which is worth more than it
			 * looks. `a` reaches the residual only through the transferred
			 * datum, which `setExteriorDatum()` deposits as a LOAD TERM on the
			 * flux equation -- linear in `a`, and independent of the iterate.
			 * So the N columns are assembled once per mesh, not once per Newton
			 * step, and what the border costs per step is the backsolves alone.
			 *
			 * @param exterior  the DtN. Borrowed; it must outlive the solve.
			 *
			 * Requires setExtension(): there is no `Gamma_h` to transfer from
			 * without it, and the fitted path imposes its datum through
			 * essential trace dofs where this needs a load term.
			 */
			void setExteriorCoupling( ExteriorDtN const &exterior );

			/// The converged Gegenbauer coefficients, in degree order from
			/// n = 2. Empty unless setExteriorCoupling() was called.
			std::vector<double> const &exteriorCoefficients() const;

			/**
			 * THE TRANSMISSION RESIDUAL PER ELEMENT: a BOUNDARY error indicator,
			 * and the one thing `meq::ResidualEstimator` structurally cannot see.
			 *
			 * FB-5 measured the gap rather than predicting it. Driving the
			 * coupled solve through the adaptive loop, `eta` fell 2.5109e-01 ->
			 * 3.2079e-02 over four cycles while the exterior coefficients sat at
			 * **1.3194e-03 at every cycle, to five digits**, and `Gamma_h` kept
			 * its 34 faces while the element count doubled. Under UNIFORM
			 * refinement the same quantity converges at 3.32, so it is not a
			 * mode-truncation floor -- the loop simply never refines there,
			 * because those 34 elements are 11% of the mesh and carry 0.00% of
			 * `eta^2`.
			 *
			 * AND `eta` IS RIGHT, WHICH IS WHY THIS IS A SEPARATE QUANTITY RATHER
			 * THAN A FIX TO IT. `eta` estimates the INTERIOR discretisation
			 * error, and `eta_5` on `Gamma_h` compares `psi*` against the datum
			 * actually imposed -- so it correctly reports the boundary as well
			 * resolved FOR THE INTERIOR PROBLEM. The coefficients are a BOUNDARY
			 * FUNCTIONAL: a transmission integral over `Gamma` reached by
			 * extension from `Gamma_h`. Nothing in `eta` measures it. Both are
			 * true at once.
			 *
			 * WHAT IS COMPUTED. The transmission condition is that the interior
			 * and exterior normal derivatives agree on `Gamma`, and
			 * setExteriorCoupling() imposes its PROJECTION onto the retained
			 * modes: `int_Gamma ( q_h.nu ) C_m dGamma + blockEntry( m ) a_m = 0`
			 * for each `m`. So at convergence the mismatch
			 *
			 *     d( x ) = q_h.nu( x ) - ( 1/R ) sum_n a_n symbol( n ) C_n( mu )
			 *
			 * is orthogonal to `C_2 .. C_{N+1}` and is NOT zero: what survives is
			 * the modes past the truncation and the discretisation error, which
			 * is exactly the quantity that froze. This returns
			 * `h_e int |d|^2 dGamma` per element -- the scaling `eta_3` uses for
			 * the flux jump, so that the numbers are commensurate with the other
			 * terms and Doerfler marking over their sum means something.
			 *
			 * @param exterior  the same DtN the solve was coupled to.
			 * @param out       sized to the element count; zero on every element
			 *                  not touching `Gamma_h`.
			 *
			 * @throws std::logic_error if there is no coupling, no `Gamma_h`, or
			 *         the solve has not run.
			 */
			void exteriorTransmissionResidual( ExteriorDtN const &exterior,
			                                   mfem::Vector &out ) const;

			/**
			 * WHERE `psi_bnd` STARTS, AND IT IS A LEVER ON WHICH EQUILIBRIUM IS
			 * REACHED RATHER THAN A TOLERANCE.
			 *
			 * `psi_bnd` is an unknown of the bordered Newton and starts every
			 * solve at `psiBoundary()` -- zero on a fresh solver, and the
			 * previous answer on a second solve, which is the warm start an
			 * adaptive cycle wants. This overrides that for the NEXT solve
			 * only: the solve that reads it consumes it, so a later solve on
			 * the same solver starts from the one before.
			 *
			 * **IT IS NOT A TOLERANCE AND IT IS NOT A DEFAULT WAITING TO BE
			 * FILLED IN.** Both halves are measured (CLAUDE_FB.md, *The diverted
			 * machine's support*). On a LIMITED machine, starting `psi_bnd`
			 * near its answer puts the plasma edge on the limiter from step 0,
			 * where the support sits exactly on the boundary of flipping: the
			 * solve descends to 2.16e-02 of the initial residual by step 17 and
			 * then drifts upward monotonically for 183 more, hitting the cap,
			 * where from zero the same case converges in 11. On a DIVERTED one
			 * the two starts reach **two different equilibria**, each
			 * satisfying its own border row to 5e-12 and with their magnetic
			 * axes 6.9e-02 m apart.
			 *
			 * **SO IT IS DELIBERATELY NOT REACHABLE FROM A TOML FILE**, for the
			 * reason `CLAUDE.md` refuses `Globalisation` and `NonlinearOrdering`
			 * as keys: a key that silently changes which equilibrium is reported
			 * is not a performance key. It is a library setter so that the
			 * selection can be MEASURED -- FB-R -- and so that a caller who has
			 * decided which branch it wants can ask for it in code, where the
			 * decision is visible.
			 *
			 * @param psiBoundary the value to seed with. Any finite double;
			 *        there is no check that it is between the axis and the wall,
			 *        because the point of the setter is to reach branches.
			 *
			 * @throws std::invalid_argument if @a psiBoundary is not finite.
			 */
			void setBoundaryFluxInitial( double psiBoundary );

			/**
			 * Start the bordered Newton's `psi_ax` at @a psiAxis, overriding
			 * the guess setSource() was given.
			 *
			 * **A MIRROR'S INNER LABEL HAS NO GUESS TO GIVE.** It is the flux at
			 * the limiting electrode, read at a prescribed point
			 * (setAxisFluxPoint()), and the one start that is not a choice is
			 * the starting state's own flux there -- which is only known once
			 * prepare() has put the guess into potential(), after setSource().
			 * The driver reads it there and calls this, as it calls
			 * setBoundaryFluxInitial() for the outer label, so both label rows
			 * read zero at the first step. `[source] PsiAxis` is refused beside
			 * the box for the same reason.
			 *
			 * Nothing between setSource() and solve() reads `psi_ax`, prepare()
			 * included, so a value set here is the one the first residual sees.
			 *
			 * @throws std::logic_error if no normalised source is set.
			 * @throws std::invalid_argument if @a psiAxis is not finite or is
			 *         zero, setSource()'s own condition on its guess.
			 */
			void setAxisFluxInitial( double psiAxis );

			/**
			 * WHERE THE NEXT SOLVE STARTS ITS TWO LOCATED POINTS: the X-point
			 * unknown at ( @a xPointR, @a xPointZ ) where setXPointBoundary()
			 * made it one, and the located axis's warm search at ( @a axisR,
			 * @a axisZ ) when @a axisLocated -- what axisR(), axisZ(),
			 * axisWasLocated(), xPointR() and xPointZ() read after a solve.
			 *
			 * **A REFUSED SOLVE LEAVES BOTH WHERE IT GAVE UP**, and the next
			 * solve continues from them, which is right for a re-solve of one
			 * problem and wrong for a caller restarting from an earlier
			 * admitted state with setInitialState(): its field is the admitted
			 * one and its X-point and axis would be the refused trial's. The
			 * q-driven loop re-evaluates its accepted point that way after every
			 * refused trial (meq::SafetyFactorEquilibrium::evaluate()); on
			 * QDrivenFreeEdge's diverted box in single the refused trial's
			 * X-point started the re-evaluation 0.1 away in its own row and it
			 * did not converge (MEASUREMENTS.md M-420). The setXPointBoundary()
			 * seed the relocation cap measures against is not touched.
			 */
			void setLocatedPointsInitial( double xPointR, double xPointZ, double axisR, double axisZ,
			                              bool axisLocated );

			/// The converged `psi_bnd`. Zero unless setBoundaryFluxPoint() was
			/// called. Valid after solve().
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS THE PHYSICAL QUANTITY**, a
			/// value of `psi_c + psi_p` and not of the solved remainder
			/// `psi_p`: the critical-point search, the limiter and the X-point
			/// all read the total (CS-4), which is what lets a normalised
			/// source, whose whole job is to divide by these, run under the
			/// split. Exactly unchanged with no conductor field set.
			double psiBoundary() const;

			/**
			 * IS THE TOROIDAL CURRENT DENSITY BOUNDED ON THE SYMMETRY AXIS?
			 *
			 * `meq::SourceIntegrator` assembles the load `-( F/R, w )`, and
			 * **`F/R` IS `mu_0 j_phi`**:
			 *
			 *     j_phi  =  R p'( Psi )  +  g g'( Psi ) / ( mu_0 R )
			 *
			 * so a finite current density on the axis REQUIRES `F( 0, z ) = 0`.
			 * `F = mu_0 R^2 p' + g g'` leaves only `g g'` there: `p'` is
			 * protected by its own `R^2` and `g g'` is not.
			 *
			 * **AND THE DISCRETE HALF IS WHY THIS NEEDS A CHECK RATHER THAN A
			 * COMMENT.** The CONTINUOUS problem is well posed whatever `F` does:
			 * the energy `int ( 1/R )|grad_bar psi|^2` forces its members to
			 * vanish faster than `R` at the axis -- the physical `psi ~ R^2` --
			 * and against such test functions `int ( F/R ) w` converges. The
			 * DISCRETE space is `L2` polynomials, free to be nonzero at `R = 0`,
			 * and against those the load functional is **unbounded**. The
			 * quadrature is the only thing making it finite, so the answer
			 * depends on the RULE and not on the mesh -- measured, sweeping
			 * setSourceQuadratureOrder() at fixed `h` moves `psi_h` on the axis
			 * while `h`-refinement does not fix it, and `psi_h` develops an
			 * `O( 1 )` layer along the WHOLE axis at a value that can exceed the
			 * true peak.
			 *
			 * **WHICH `Psi` THE AXIS SITS AT IS THE WHOLE OF IT, AND IT IS FB-3
			 * THAT OPENS THE TRAP.** `psi( 0, z ) = 0` exactly -- `psi` is the
			 * poloidal flux through a circle of radius `R`, which vanishes with
			 * the area -- so `Psi_axis = -psi_bnd/span`. On a FIXED boundary
			 * `psi_bnd = 0`, the axis sits at `Psi = 0`, and every profile in
			 * this tree vanishes there; that is why nothing met this before.
			 * setBoundaryFluxPoint() makes `psi_bnd` an unknown, it comes out
			 * POSITIVE, and the axis is then at NEGATIVE `Psi` -- in the VACUUM,
			 * where the physics is `g = const` so `g g' = 0`, and where an
			 * unconfined profile EXTRAPOLATES and returns a current instead.
			 *
			 * **THE REPAIR IS `NormalisedSource::setPlasmaSupport()`**, which
			 * sets `F = 0` wherever `Psi <= 0` -- the statement that the vacuum
			 * carries no current. For a domain reaching `R = 0` with `psi_bnd`
			 * free it is a PRECONDITION rather than an option, in the same sense
			 * as `j >= 1` at the plasma edge.
			 *
			 * A mesh that does not reach the axis is unaffected and reports
			 * `reachesAxis == false`: there is no `1/R` to be unbounded.
			 */
			struct AxisSourceCheck
			{
				/// Whether any potential node sits at `R = 0`. FALSE is not a
				/// failure -- it is the ordinary case for a fitted rectangle,
				/// and every other field is then meaningless.
				bool reachesAxis = false;

				/// The largest `| F |` over the nodes AT `R = 0`, evaluated at
				/// `psi = 0` -- which `psi( 0, z )` is EXACTLY, for any
				/// axisymmetric field with bounded `B`. See the implementation
				/// for why the iterate's own `psi_h` is the wrong thing to ask:
				/// it measures the layer rather than its cause, and cannot
				/// separate a healthy run from a failing one.
				double worstOnAxis = 0.0;
				double worstR = 0.0;
				double worstZ = 0.0;

				/// The element that owns the node worstR, worstZ, and whether
				/// the plasma component fill KEPT it. -1 when no axis node was
				/// found or when no fill ran.
				///
				/// **axisInsidePlasma BELOW IS A LEVEL-SET TEST AND THE SOLVE
				/// MAY NOT BE.** Psi on the axis positive makes the axis part of
				/// `{ Psi > 0 }`, which is what insidePlasma() asks -- but under
				/// PlasmaConnectivity::Component the current is placed on the
				/// connected COMPONENT containing the magnetic axis, and a lobe
				/// of that level set which the fill did not reach carries no
				/// current whatever Psi reads on it. So these two fields are
				/// what separates "the plasma reaches R = 0" from "a level set
				/// does", and only the first is the wrong topology.
				int worstElement = -1;
				bool axisInPlasmaComponent = false;

				/**
				 * THE SAME TWO QUESTIONS ASKED OF THE SUPPORT MEQ ACTUALLY
				 * ASSEMBLES, WHICH IS WHAT A REFUSAL HAS TO BE ABOUT.
				 *
				 * Everything above is a LEVEL-SET reading: `worstOnAxis` calls
				 * `f()` pointwise, and `f()` knows nothing about elements. The
				 * assembled load is `F` masked by
				 * GradShafranovSolver::elementInPlasma(), so where the fill or
				 * an exclusion has switched an axis element off there is no
				 * pole, whatever `Psi` reads there.
				 *
				 * **AND THE TWO GENUINELY DISAGREE ON A SHIPPED CASE.** MAST
				 * under filament conductors converges with `psi_bnd` negative,
				 * so the level set contains `R = 0` and `axisInsidePlasma` is
				 * true -- while the reference equilibrium's own near-axis lobe
				 * is a SEPARATE component, joined to the core only through a
				 * saddle, and MEQ's fill correctly declines to reach it. The
				 * driver refused that run for a year on the level-set reading
				 * while printing *"plasma component kept it: NO"* on the line
				 * above. MEASUREMENTS.md M-103, and `CLAUDE_FB.md`.
				 */
				bool supportReachesAxis = false;
				double worstOnAxisInSupport = 0.0;
				double relativeInSupport = 0.0;
				bool boundedInSupport = true;

				/// The largest `| F |` anywhere, as the scale the one above is
				/// judged against. A bare tolerance on `F` would be a statement
				/// about the units the source is written in.
				double sourceScale = 0.0;

				/// worstOnAxis/sourceScale, and whether it is within tolerance.
				double relative = 0.0;
				bool bounded = true;

				/**
				 * `Psi` ON THE SYMMETRY AXIS, AND WHETHER THE PLASMA CONTAINS IT.
				 *
				 * `psi( 0, z ) = 0` exactly, so
				 * `Psi_axis = -psi_bnd/( psi_ax - psi_bnd )`, and
				 * `insidePlasma()`'s own test makes the axis part of the plasma
				 * when that is POSITIVE -- which needs `psi_bnd` and the span to
				 * carry opposite signs, i.e. a NEGATIVE `psi_bnd` on an ordinary
				 * positive span. Under PlasmaSupportShape::Box it must also be
				 * at most 1, at an axis node with `|z| <= z_edge`: the verdict
				 * is NormalisedSource::supportAdmits(), the gate's own rule,
				 * so a mirror's axis -- `Psi > 1`, since the inner label is the
				 * smaller flux -- reads outside.
				 *
				 * **FOR A TOKAMAK THAT IS NOT A LARGE ERROR, IT IS THE WRONG
				 * TOPOLOGY.** A tokamak plasma is a torus about `R_0 > 0` and its
				 * symmetry axis is in the vacuum, so a support containing `R = 0`
				 * describes current threading the machine's own centre line, and
				 * no refinement makes it into the equilibrium that was asked for.
				 * It is a separate and worse statement than `bounded` above: that
				 * one says the load carries a `1/R` the quadrature is papering
				 * over, this one says the answer is not an equilibrium of the
				 * intended kind at all.
				 *
				 * **BUT IT IS NOT WRONG FOR EVERY DEVICE, AND THAT IS WHY THE
				 * ESCAPE CLAUSE IS PHYSICS RATHER THAN A HEDGE.** A **levitated
				 * dipole** has plasma right up to the axis, and so does a
				 * **magnetic mirror** -- and NEITHER HAS A TOROIDAL FIELD, so
				 * `g` vanishes identically in both. That is not a coincidence:
				 * it is the same fact twice. `B_phi = g/R` has to be finite on
				 * the axis, so a device whose plasma reaches `R = 0` cannot carry
				 * a toroidal field there, and `g == 0` is what makes the
				 * configuration admissible in the first place.
				 *
				 * **SO THE TEST IS `g g' == 0` AND NOT "IS THIS A TOKAMAK".**
				 * `F( 0, z, . )` is `g g'` and nothing else -- `p'` is killed by
				 * its own `R^2` -- so a source with `g g' == 0` identically puts
				 * no current on the axis whatever `Psi` reads there, and
				 * `j_phi = R p'` vanishes with `R` regardless. A dipole or a
				 * mirror passes; a tokamak whose `psi_bnd` has gone negative does
				 * not. `../geq`, the rotating-mirror wrapper this tree already
				 * compares against, sets `g g' == 0` unconditionally for exactly
				 * this reason.
				 *
				 * `sourceVanishesOnAxis` is taken over a SPREAD of `psi` rather
				 * than at one value: asking only at `psi = 0` cannot tell
				 * `g g' == 0` from `g g'( Psi_axis ) == 0` by luck, and under a
				 * moving support it would read zero for any profile at all.
				 */
				double normalisedFluxOnAxis = 0.0;
				bool axisInsidePlasma = false;
				bool sourceVanishesOnAxis = false;
			};

			/**
			 * Evaluate the above at the current iterate. Valid after solve(),
			 * and cheap: one pass over the potential dofs.
			 *
			 * @param tolerance how large `| F |` on the axis may be relative to
			 *        `| F |`'s own scale. Default 1e-6, which is not tuned: a
			 *        source that vanishes on the axis does so to ROUND-OFF -- the
			 *        clean case measures 1e-15 relative -- and one that does not
			 *        measures 1.5e-01. There is nothing in between to calibrate
			 *        against, so the default sits six orders below the failure
			 *        and nine above the floor.
			 */
			AxisSourceCheck checkAxisSource( double tolerance = 1.0e-6 ) const;

			/**
			 * **THE CURRENT DENSITY A MIRROR'S AXIAL CUTOFF CUTS THROUGH**, so
			 * that the approximation meq::PlasmaSupportShape::Box makes is
			 * visible on every answer rather than assumed small.
			 * MR-1.
			 *
			 * The box's `|z| <= z_edge` is PRESCRIBED, at or near the throat,
			 * because beyond it the flux tube flares into the expander and the
			 * density is within this model zero. That is a modelling choice and
			 * the answer can contradict it: where the plasma still carries
			 * current at `|z| = z_edge` the cutoff is a jump in `F`, and the
			 * profiles' own continuation does not soften it. This is the number
			 * that says how large the jump is.
			 *
			 * `F/R` is `mu_0 j_phi`, so every field below is a current density
			 * in those units, and the ratio is units-free.
			 */
			struct AxialCutoffCheck
			{
				/// Whether there is a box to ask about: a NormalisedSource with
				/// its support on and PlasmaSupportShape::Box. FALSE on every
				/// tokamak run, and every other field is then zero.
				bool applies = false;

				/// The source's `z_edge`.
				double axialEdge = 0.0;

				/// The largest `|F|/R` over the potential NODES with `R > 0`,
				/// in elements the support is assembled on -- the plasma's own
				/// peak current density, which is the scale the cutoff value is
				/// judged against. The nodes for checkAxisSource()'s reason:
				/// on the Gauss-Lobatto basis a node value IS the field there.
				double peak = 0.0;
				double peakR = 0.0;
				double peakZ = 0.0;

				/// The largest `|F|/R` ON `|z| = z_edge`, from the inside. The
				/// box is closed there, so `F` evaluated at the edge is the
				/// interior limit of the jump.
				double atCutoff = 0.0;
				double cutoffR = 0.0;
				double cutoffZ = 0.0;

				/// How many of the samples along `z = +z_edge` and
				/// `z = -z_edge` lay in the mesh. ZERO means the cutoff is
				/// outside the domain, so the support's axial bound is the
				/// domain's and there is nothing for this to measure -- which is
				/// not the same statement as a cutoff carrying no current, and
				/// is kept separate for that reason.
				int cutoffSamples = 0;

				/// atCutoff/peak. Zero where there is no current at all.
				double relative = 0.0;
			};

			/**
			 * Evaluate the above at the current iterate -- after solve(), the
			 * converged answer. A report and not a verdict: what ratio a
			 * caller should refuse is a modelling question for the
			 * configuration, and no measurement here calibrates one yet.
			 *
			 * The PLASMA term alone, NormalisedSource::scaledF(): a coil-
			 * augmented source's `f()` is the sum, and a conductor at the
			 * throat is not plasma current being cut. The TOTAL flux, as every
			 * other consumer of `psi` reads it under the coil split.
			 *
			 * @param samples points along each of the two cutoff lines, spread
			 *        uniformly across the mesh's radial extent and located by
			 *        meq::GridSampler, which inverts the element loop rather
			 *        than searching. A sample in an element setPlasmaExclusion()
			 *        names is still counted, which can only over-report.
			 * @throws std::invalid_argument if @a samples is below two.
			 * @throws std::logic_error if prepare() has not run.
			 */
			AxialCutoffCheck checkAxialCutoff( int samples = 513 ) const;

			/**
			 * **THE THROAT'S SOURCE AGAINST THE FIELD'S OWN SCALE**
			 * (EDGE-NEWTON-PLAN.md section 1.9, the user's third assumption):
			 * the box's edges end on the throat's plane with no corner term,
			 * and the source's truncation there is not differentiated, which
			 * holds where Ampere's law at the throat is curl B ~ 0,
			 * |j_phi| << B/( mu0 a ). Reported on every box run and warned
			 * above a threshold that is a parameter.
			 */
			struct ThroatSourceCheck
			{
				/// A box support whose ends lie in the mesh as faces: the plane
				/// |z| = z_edge, or under NormalisedSource::
				/// setAxialBoundByElement() the faces between the elements the
				/// plasma mask holds and those it excludes.
				bool applies = false;
				/// The source's z_edge.
				double axialEdge = 0.0;
				/// The mesh faces on |z| = z_edge, and the points read on them.
				int faces = 0;
				int points = 0;
				/// The largest mu0 a |j_phi|/B over those points, read on the
				/// box's side of each face: a = |B|/|grad B|, B the poloidal
				/// field |grad psi|/R (the whole field where g = 0, as on a
				/// mirror), mu0 j_phi = F/R the plasma term alone (scaledF()).
				/// Infinite where |grad B| is zero under a current.
				double ratio = 0.0;
				/// Where, and the three numbers there.
				double radius = 0.0;
				double z = 0.0;
				double field = 0.0;
				double lengthScale = 0.0;
				double current = 0.0;
				/// The angle, degrees, between B and the end faces' normal: the
				/// largest and the mean over the points read.
				double maxAngle = 0.0;
				double meanAngle = 0.0;
				/// The same over the points the plasma crosses, 0 < Psi <= 1:
				/// where the field's crossing of the end matters.
				double maxAnglePlasma = 0.0;
				double meanAnglePlasma = 0.0;
				int plasmaPoints = 0;
				/// The largest mu0 |j_phi| = |F_p|/R on the end faces, and where.
				double maxCurrent = 0.0;
				double maxCurrentR = 0.0;
				double maxCurrentZ = 0.0;
				/// The largest |Delta| at the points read, under an anisotropy:
				/// the ratio is the isotropic operator's, and reads B as |q|,
				/// which it is only where Delta vanishes.
				double largestAnisotropy = 0.0;
				/// Per face: its midpoint and the largest angle on it, degrees.
				struct FaceAngle
				{
					double radius = 0.0;
					double z = 0.0;
					double angle = 0.0;
				};
				std::vector< FaceAngle > faceAngles;
				/// The threshold it was judged against, and whether it is over.
				double warningRatio = 0.0;
				bool warned = false;
				/// The default threshold, a tenth: the user's chosen modelling
				/// tolerance, not a numerical one and not derived, to be
				/// tightened once real mirror runs show what a throat carries
				/// (TODO, FIRST). `[source] ThroatWarningRatio` sets it.
				static constexpr double defaultWarningRatio = 0.1;
			};

			/**
			 * Evaluate the above at the current iterate, after solve(), on
			 * the throat's faces at a Gauss rule of degree 2k + 2 each.
			 * @param warningRatio the threshold, positive.
			 * @throws std::invalid_argument for a threshold that is not positive.
			 */
			ThroatSourceCheck checkThroatSource(
				double warningRatio = ThroatSourceCheck::defaultWarningRatio ) const;

			/// The same on fields of this solver's spaces that the caller
			/// holds, @a potential psi_h (the remainder under the conductor
			/// split) and @a flux q_h: what a test pins against a closed form.
			ThroatSourceCheck checkThroatSource( mfem::GridFunction const &potential, mfem::GridFunction const &flux,
			                                     double warningRatio ) const;

			/**
			 * **THE FRACTION OF THE SOURCE THE ANSWER WOULD PUT OUTSIDE `Gamma`**
			 * -- MR-0's diagnostic, the mirror's analogue of
			 * checkAxisSource(): one-sided, a positive detection is the finding.
			 *
			 * The exterior DtN is exact only where the exterior is current-free.
			 * Whether it is is a property of the answer and not of the
			 * configuration -- a source is a function of the flux, and the flux
			 * beyond `Gamma` is the expansion's -- so this evaluates the PLASMA
			 * source, NormalisedSource::scaledF(), on the exterior flux
			 * `sum a_n ( rho/rhoGamma )^( 1 - n ) C_n + psi_coil` and reports
			 *
			 *     fraction = outside/( inside + outside ),
			 *
			 * `inside` and `outside` each `int | F |/R dR dz`, which is `mu_0`
			 * times the toroidal current's magnitude. `inside` is over `D_h` on
			 * the source's own quadrature and the total flux, as
			 * assemblePlasmaCurrent() takes it; `outside` is
			 * meq::exteriorSupportIntegral(), the exterior support CONNECTED TO
			 * `Gamma`, whose header says why a mirror's far return branch is not
			 * counted. The band between `Gamma_h` and `Gamma` is in neither: it
			 * carries no assembled source, and it is the transfer's to answer
			 * for.
			 *
			 * MEASUREMENTS.md M-169 is what it is the MEQ side of: geq's current
			 * outside a semicircle at `rho_Gamma = 1.2` was 7.53e-04 to 7.09e-02
			 * of the whole, and exactly zero once `Gamma` cleared the machine.
			 */
			struct ExteriorSourceCheck
			{
				/// A box support with an exterior coupling: a mirror solved free
				/// boundary. FALSE otherwise, and every other field is then zero.
				bool applies = false;

				/// `int | F |/R` over `D_h`, and over the exterior component.
				double inside = 0.0;
				double outside = 0.0;
				/// outside/( inside + outside ); zero where both are, and 1 when
				/// `outside` is not finite.
				double fraction = 0.0;

				/// The exterior fill's cells, those on `Gamma`, and how far out
				/// the component reached; meq::ExteriorSupportIntegral.
				int exteriorCells = 0;
				int touchingCells = 0;
				double reach = 0.0;
				bool bounded = true;
				bool finite = true;

				/**
				 * **THE FRACTION ABOVE WHICH A RUN WARNS: 1e-4**, derived from
				 * M-169 and not tuned. There, the field on `Gamma` of the current
				 * outside it -- the error no mode count removes -- was 0.20 to
				 * 0.30 of the outside fraction at all three Mach numbers
				 * ( 2.09e-02 of 7.09e-02, 2.77e-03 of 1.41e-02, 1.70e-04 of
				 * 7.53e-04 ). MR-0 chose `N = 32`, whose truncation at the
				 * closest admissible `Gamma` and the worst Mach number M-169
				 * tabulates is 2.65e-05 relative on `Gamma`. So above 1e-4 the
				 * current outside `Gamma` costs at least what the mode count was
				 * chosen to leave, and below it the modes and not the current
				 * set the error there. MR-0's acceptance, below 1e-3 on a shipped
				 * mirror, is the looser statement.
				 */
				static constexpr double warningFraction = 1.0e-4;
			};

			/**
			 * Evaluate the above at the current iterate -- after solve(), the
			 * converged answer.
			 *
			 * A source that throws at an exterior point -- meq::RotatingSource
			 * can, past its tables -- counts as a point inside the support with
			 * no finite value, so the report is `finite = false` and a fraction
			 * of 1 rather than an exception out of a report.
			 *
			 * @param angularCells meq::exteriorSupportIntegral()'s resolution.
			 * @throws std::logic_error if prepare() has not run.
			 */
			ExteriorSourceCheck checkExteriorSource( int angularCells = 512 ) const;

			/// The outward flux of `q` through the true boundary `Gamma`:
			/// `oint_Gamma q.nu dGamma`.
			///
			/// **THIS IS AMPERE'S LAW AND IT IS THE SHARPEST WHOLE-ASSEMBLY
			/// CHECK MEQ HAS.** Since `q = ( 1/R ) grad_bar( psi )`, the
			/// integrand is `( 1/R ) dpsi/dn`, and integrating the equation over
			/// the enclosed region gives
			///
			///     oint_Gamma ( 1/R ) dpsi/dn dl = -mu0 * I_enclosed
			///
			/// exactly, with no discretisation anywhere in the statement. So it
			/// ties the assembled operator, the source, the boundary condition
			/// and the transfer to ONE number that is known in advance --
			/// `meq::CoilSet::totalCurrent()` for a prescribed current, and
			/// `tests/unit/CoilsTests.cpp` already pins the identity itself on
			/// the exact field to 3.3e-11, so a discrepancy here is the SOLVE.
			///
			/// Swept over `Gamma` with `mfem::ExtensionBoundaryQuadrature`, the
			/// same routine and the same signed weight the transmission rows
			/// use, with the mode dropped. So it inherits their caveats: the
			/// weight is signed on purpose, and the rule must resolve the foot
			/// map -- see setTransmissionQuadratureOrder().
			///
			/// Valid after solve(). Throws std::logic_error on the fitted path,
			/// where there is no band and `Gamma` is `Gamma_h`.
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS THE REMAINDER'S OUTWARD
			/// FLUX.** The identity it is usually checked against,
			/// `oint ( 1/R ) dpsi/dn dl = −mu0 I_enclosed`, then holds for the
			/// PLASMA current alone: the conductors are not in the mesh, so
			/// their current is not enclosed by anything the solve integrates
			/// over. meq::ConductorField::totalCurrent() is the other half.
			/// Exactly unchanged with no conductor field set.
			double outwardFlux() const;

			/// The quadrature rule order used along each `Gamma_h` face by
			/// exteriorTransmissionRows(). Defaults to a rule generous enough that
			/// it is not what limits the row; raise it to check that.
			void setTransmissionQuadratureOrder( int order );

			/// **THIS IS THE HYPOTHESIS RADIAL TRANSFER PATHS REST ON, AND IT IS
			/// MEASURED RATHER THAN ASSUMED.** Free boundary puts `Gamma` on a
			/// semicircle centred on the axis, so the natural path family is rays
			/// from that centre -- `mfem::ClosestPointPath::Sphere`, whose foot map
			/// is exact, monotone and needs no search. What it needs in return is
			/// that every ray from the centre meets `Gamma_h` exactly once. If
			/// `Gamma_h` is star-shaped about the centre it does; if it is not, a ray
			/// meets it twice, two faces claim the same piece of `Gamma`, and the
			/// transfer is double valued there.
			///
			/// The condition is local and linear on a polygon: every boundary face
			/// must satisfy `( x - c ) . n > 0` for the outward normal `n`, which is
			/// visibility of that face from the centre. This returns the minimum of
			/// `( x - c ) . n / |x - c|` over the faces of `Gamma_h` -- a cosine, so
			/// it is dimensionless and comparable between meshes, exactly as
			/// `meq::AngleParametrisation`'s `min |u x t|` is for the contour tracer.
			///
			/// **AND IT MUST BE RE-CHECKED AFTER EVERY REFINEMENT.** A domain that
			/// starts star-shaped need not stay so: `meq::AdaptiveDomain` re-cuts
			/// `D_h` from the background mesh each cycle, and the elements it admits
			/// change. This is cheap -- one dot product per boundary face -- so the
			/// adaptive loop can afford to assert it every cycle, and should.
			///
			/// Returns the margin over `Gamma_h` alone on the extension path. On the
			/// fitted path there is no `Gamma_h`, so it measures the whole boundary
			/// and answers the same question about it.
			double starShapedMargin( double centreR, double centreZ ) const;

			/// Damping for the Picard paths, in ( 0, 1 ]. Which knob it reaches
			/// depends on the path: KINSetDampingAA for AndersonPicard,
			/// KINSetDamping for PicardOnly. Setting both compounds them and is
			/// worse than either, so solveByPicard() sets exactly one.
			///
			/// **The default of 1.0 -- undamped -- is right for Anderson and wrong
			/// for plain Picard**, and that asymmetry is measured rather than
			/// chosen. On the section 4.2 pedestal at k = 1, h = 0.05, 500
			/// iterations allowed:
			///
			///     depth   w = 1.0        w = 0.5
			///       0     fails          converges, 248
			///       1     converges, 162 converges, 358
			///       2+    fails          fails
			///
			/// So PicardOnly needs w around 0.5 and will stall undamped; Anderson
			/// is best left alone. See setAndersonDepth() for the other surprise.
			void setPicardDamping( double damping );

			/// Anderson subspace depth for Globalisation::AndersonPicard.
			///
			/// **The default is 1, and HDG-GS-1's m = 2 does not work here.** That
			/// paper takes m = 2 on Toth & Kelley's evidence that there is no gain
			/// beyond m = 3, and this file originally defaulted to 2 for the same
			/// reason. Measured on the pedestal above, depth 1 converges in 162
			/// iterations and every depth from 2 to 10 fails at 500, damped or
			/// not. Whether that is this fixed point's conditioning or something
			/// about KINSOL's implementation is not established, and until it is,
			/// do not raise this expecting the papers' behaviour.
			///
			/// The depth used is at most one under setNewtonControl()'s cap, as
			/// KINSOL would clamp it, and **depth zero -- set, or clamped from a
			/// cap of one -- is PicardOnly at the same damping, to the bit.**
			///
			/// Ignored by every other Globalisation.
			void setAndersonDepth( int depth );

			/// Newton's stopping rule and iteration cap. Ignored on the linear
			/// path. The defaults are tight on purpose: a Newton iteration that
			/// stops early looks exactly like one that converges slowly, and this
			/// solver is measured on the shape of its residual history.
			///
			/// **THE TWO TOLERANCES ARE A REQUEST AND ARE NOT FLOORED BY THE
			/// CALLER.** The target is max( absolute, relative x the cold
			/// reference ), and the Newton paths ALSO stop at the residual's
			/// round-off floor -- see newtonStoppedAtRoundOff() -- so a request
			/// below what this build's `real_t` can reach stops at that floor
			/// instead of failing. Wrapping these in meq::newtonTolerance() puts
			/// a fixed `10 eps` stop back, which is a quadratic step short of the
			/// floor on most problems (M-306). The KINSOL globalisations and the
			/// Picard fixed point floor the request themselves.
			void setNewtonControl( double relativeToleranceIn,
			                       double absoluteToleranceIn,
			                       int maxIterationsIn );

			/// True once setSource( Source const & ) has been called.
			bool isNonlinear() const;

			/// Assemble the forms and reduce to the trace system, without solving
			/// it. solve() calls this first; it is public so that the Jacobian can
			/// be checked against a finite difference of the residual it claims to
			/// differentiate, which is the one check that separates a wrong
			/// Jacobian from a wrong discretisation.
			///
			/// Afterwards reducedOperator() is the residual operator R, where the
			/// Newton residual is R.Mult( lambda ) - reducedRhs(), and
			/// R.GetGradient( lambda ) is the Jacobian the solve uses.
			void prepare();

			/// Assemble and solve. Both a source and boundary data must have been
			/// set. On the semi-linear path this runs Newton and fills
			/// newtonResiduals().
			void solve();

			/**
			 * A COLD DIVERTED SOLVE ON THE CUT RULE CHOOSES ITS BRANCH FIRST
			 * (EDGE-NEWTON-PLAN.md sections 1.6 and 9; TODO, SECOND). The
			 * diverted machine has three discrete equilibria at j >= 1 within
			 * 3 cm of one another, and which one a cold solve reaches is the
			 * off-root residual's question (M-449). Under the X-point's patch
			 * cut from the located X-point the cold path from psi_bnd = 0 ends
			 * at the relocation cap, because off the root the patch puts a
			 * saddle at psi_bnd at an x_X that is not the iterate's (M-455);
			 * the X-point element alone on its own psi_h reaches freegs4e's
			 * branch, and every root stands under the patch warm from it
			 * (M-806). So, with the cut rule, XP-3 and a patch configured
			 * (CutPlasmaEdge::xPointPatchRings > 0 or xPointAnchor), this runs
			 * two bordered Newtons, each one loop with no freeze:
			 *
			 *   the branch   the X-point element alone, cut on its own psi_h
			 *                (xPointPatchRings = 0, xPointAnchor and
			 *                xPointLocatedHessian off), from the state set;
			 *   the answer   the configured patch, warm from the branch's
			 *                state, X-point, psi_bnd and scale.
			 *
			 * The answer is the configured discretisation's; the branch stage
			 * chooses only where it starts. Anything else is solve(). A finer
			 * mesh is reached from a coarser one's answer, warm, and not by
			 * this (the driver's level ladder): the branch is chosen once, on
			 * the coarsest mesh. A stage that throws leaves the configured
			 * settings in force and rethrows, naming the stage.
			 */
			void solveChoosingBranch();

			/**
			 * THE COLD SOLVE BY CONTINUATION IN THE PLASMA CURRENT
			 * (meq::CurrentContinuation; EDGE-NEWTON-PLAN.md section 9). With a
			 * prescribed current (setPlasmaCurrent()) and @a schedule enabled,
			 * solves at `lambda I_p` for an adaptive sequence of `lambda` ending
			 * at one, each stage one bordered Newton warm from the last
			 * admitted stage's state, labels, scale (predicted in proportion to
			 * the current) and located points. Otherwise it is solve().
			 *
			 * The answer is the last stage's, at the requested current; the
			 * stages are continuationStages(). Throws, naming the stage and its
			 * fraction, when the schedule's floor is reached; the requested
			 * current is restored either way.
			 */
			void solveContinuingInCurrent( CurrentContinuation const &schedule );

			/// The stages the last solveContinuingInCurrent() ran, refused
			/// ones included, in order.
			std::vector< ContinuationStage > const &continuationStages() const;

			/// Whether the last solveChoosingBranch() ran its branch stage, and
			/// that stage's Newton steps and longest crawl.
			bool branchStageRan() const;
			int branchStageSteps() const;
			int branchStageCrawl() const;

			/// **PHASE D OF `DEVICE-PLAN.md` SECTION 3.3: THE ANSWER RETURNS,
			/// ONCE.** Brings `solution` and its three aliases to the host
			/// through counted funnels, so that everything after it -- the
			/// post-processing, the estimator, every writer -- starts from a
			/// host-valid state.
			///
			/// **THE SYNCS AT THE END OF solve() ARE NOT THIS, AND THE
			/// DIFFERENCE IS THE WHOLE POINT.** `SyncToBlocks()` and
			/// `SyncMemory()` make the validity FLAGS honest; they move nothing
			/// and they promise nothing about where the data is. Without this
			/// the answer comes over piecemeal, pulled by whichever host read
			/// happens first, through MFEM's own accessors -- which no funnel of
			/// MEQ's can see. *A phase that nothing counts is a phase nobody can
			/// say is working.*
			///
			/// solve() calls it, so an ordinary caller never needs to. It is
			/// public and idempotent so that a test can assert the property --
			/// a second call transfers nothing -- and so that a caller driving
			/// solve() from an outer loop can state where its own phase D is.
			void downloadSolution();

			/// psi_h in W_h. Valid after solve().
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS THE REMAINDER `psi_p`, NOT
			/// THE PHYSICAL FLUX.** When setConductorField() is in
			/// use the physical quantity is `psi_c + psi_p`; add conductorPsi()
			/// back, or read a total this class already forms. With no
			/// conductor field set — every existing path — nothing changes and
			/// conductorPsi() is exactly zero.
			mfem::GridFunction &potential();
			mfem::GridFunction const &potential() const;

			/**
			 * `psi_h + I_h( psi_c )` ON THE POTENTIAL SPACE: the PHYSICAL flux
			 * as a grid function, for a consumer that needs one rather than a
			 * point evaluation.
			 *
			 * **AND IT IS AN INTERPOLATION WHERE psi() IS EXACT, WHICH IS THE
			 * WHOLE OF THE FINDING.** `psi_c` has no representation in
			 * `V_h` -- for a filament it is logarithmic at the conductor -- so
			 * anything that writes the total as a FIELD is lossy by
			 * construction, and that is why the exact restart is a NetCDF file
			 * carrying the remainder and the conductor set, and the `.gf` a
			 * viewing artefact (docs/conductors.rst, *What the split is exact
			 * for, and what it cannot be*).
			 * This is that artefact's maker, named so that nobody mistakes it
			 * for the restart.
			 *
			 * The interpolation is exact AT THE NODES -- MEQ's potential space
			 * is `BasisType::GaussLobatto`, so a coefficient is the value at
			 * its node -- and it comes out of the per-dof cache
			 * buildConductorNodalCache() fills, so it costs no conductor
			 * evaluation at all.
			 *
			 * With no conductor field this is `potential()` copied, which is
			 * the exact field and not an interpolation of anything.
			 *
			 * @param into resized to the potential space and overwritten.
			 * @throws std::logic_error if prepare() has not run.
			 */
			void totalPotential( mfem::GridFunction &into ) const;

			/// q_h = ( 1/R ) grad_bar( psi ) in V_h, in MEQ's sign convention.
			/// Valid after solve(); see the sign note at the top of this file.
			///
			/// **UNDER setAnisotropy() THIS IS ( 1 - Delta )/R grad_bar( psi )**,
			/// the flux the anisotropic operator conserves, and not the poloidal
			/// field. Its zeros are grad psi's, since 1 - Delta > 0. Beside the
			/// split too, the remainder's q_p and q_c = ( 1/R ) grad_bar( psi_c )
			/// add to that, the load in setAnisotropy()'s law being what makes
			/// them.
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS A QUANTITY OF THE REMAINDER
			/// `psi_p` AND NOT OF THE PHYSICAL FLUX.** `q_c` is
			/// meq::ConductorField::flux() and adds to this one, `Δ*` being
			/// linear. With no
			/// conductor field set — every existing path — nothing changes,
			/// because conductorPsi() is then exactly zero.
			mfem::GridFunction &flux();
			mfem::GridFunction const &flux() const;

			/// psihat_h in M_h, the hybrid unknown. Valid after solve().
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS A QUANTITY OF THE REMAINDER
			/// `psi_p` AND NOT OF THE PHYSICAL FLUX.** The trace carries
			/// `psi_p` on the faces, which is why setBoundaryData()'s datum is
			/// shifted by `psi_c` before it is projected. With no
			/// conductor field set — every existing path — nothing changes,
			/// because conductorPsi() is then exactly zero.
			mfem::GridFunction &trace();
			mfem::GridFunction const &trace() const;

			/**
			 * Build the post-processed potential psi*_h in P_(k+1), and the
			 * enriched flux and total flux that come with it.
			 *
			 * This is the local post-processing of Stenberg that
			 * refs/HDG-GradShafranov-Adaptive.pdf section 2.7 uses, and MEQ does
			 * not implement it: MixedSystemForm does. Reconstruct() takes the
			 * hybridized solution, projects the normally continuous total flux
			 * onto RT_k through the constraint equation, and then solves one
			 * small mixed problem per element on spaces one order higher, with
			 * the element average of psi*_h pinned to that of psi_h. That last
			 * part is eq (19b), and the average is imposed by
			 * ReconstructFluxAndPot() replacing one potential equation with it --
			 * which it does only when the potential mass form carries no domain
			 * integrator to use as a source instead. It does not on the linear
			 * path, so the plain Stenberg constraint is what is applied.
			 *
			 * WHAT THIS IS FOR. psi_h converges at k+1 and so does q, so an extra
			 * order in psi buys a magnetic-confinement calculation nothing --
			 * which is why stage 3 was dropped as MEQ code, and why neither GS
			 * paper implemented it for accuracy. It is needed for the residual
			 * estimator of eq (20), whose eta_1, eta_2, eta_4 and eta_5 are all
			 * built on psi*_h rather than psi_h. That is FOUR of the five, and
			 * eta_4 is the one people miss: it is [[ psi*_h ]], not [[ psi_h ]].
			 * eta_2 differentiates the potential, and on psi_h that costs an
			 * order; measured in tests/convergence/EstimatorConvergence.cpp,
			 * which reports both.
			 *
			 * MEASURED, on the fitted Solov'ev benchmark: psi*_h converges at k+2
			 * for k = 1, 2, 3 -- 3.03, 4.03, 5.00 across the sequence -- so the
			 * library route delivers the superconvergence the paper wants and no
			 * hand-written local solve is needed. See EstimatorConvergence.cpp.
			 *
			 * IT USED TO BE REFUSED ON THE SEMI-LINEAR PATH, and the history is
			 * kept because the failure was silent and could return the same way.
			 * ReconstructFluxAndPot() read the LINEAR potential mass form and never
			 * looked at the non-linear one, so on MEQ's Newton path -- where the
			 * whole potential block including the HDG stabilisation lives on the
			 * non-linear form, of necessity, see buildForms() -- the local problem
			 * it built had no potential mass and no potential constraint. It did
			 * not abort. It returned numbers: psi* of 9.9e14, 8.4e15 and 3.9e14 on
			 * three successive meshes against 3.8e-6, 2.4e-7 and 1.5e-8 for the
			 * same problem solved linearly, with psi_h agreeing to six figures
			 * either way.
			 *
			 * MFEM fixed it, and MEASURING IT IS WHAT RETIRED THE REFUSAL -- not
			 * reading the fix, because a silent 1e15 is precisely what a code read
			 * cannot detect. Example 5 through Newton, L2( psi* ) over four dyadic
			 * meshes: rates 3.05 at k = 1, 4.05 at k = 2, 5.03 at k = 3, and 47x,
			 * 113x, 125x smaller than psi_h on the finest. k+2 on the non-linear
			 * path, in other words, exactly as on the linear one.
			 * NewtonConvergence.cpp's thePostProcessedPotentialSurvivesNewton
			 * asserts it, and eq (20) needs it: FOUR of the estimator's five terms
			 * are built on psi*, so while the refusal stood the adaptive loop was
			 * linear-only.
			 *
			 * IT DOES SURVIVE THE EXTENSION PATH, which was not expected.
			 * ReconstructFluxAndPot() lifts only the DOMAIN integrators of the flux
			 * mass form onto the enriched space, so the boundary-face
			 * HDGExtensionIntegrator that carries the transferred datum is dropped
			 * -- and yet psi* still converges at k+2 on the stage-5 benchmark: 2.62
			 * and 3.00 at k = 1, 3.46 and 3.90 at k = 2. The local problem is driven
			 * by the reconstructed total flux and the element average of psi_h, both
			 * of which already know about the extension, and that is apparently
			 * enough. Measured rather than assumed, in both directions: an earlier
			 * version of this comment asserted the opposite.
			 *
			 * What does NOT survive the extension path is eta_5, and for an
			 * unrelated reason -- psihat_h on Gamma_h is pinned rather than being
			 * the phi_h actually imposed. See
			 * meq::ResidualEstimator::setTransferredBoundary().
			 */
			void postProcess();

			/// True once postProcess() has been called since the last solve().
			bool isPostProcessed() const;

			/// psi*_h in P_(k+1). Valid after postProcess().
			///
			/// **UNDER THE CONDUCTOR SPLIT THIS IS A QUANTITY OF THE REMAINDER
			/// `psi_p` AND NOT OF THE PHYSICAL FLUX.** `psi*` is a
			/// post-processing OF `psi_p`, so it is the remainder at `k+2` and
			/// not the physical flux at `k+2`. With no
			/// conductor field set — every existing path — nothing changes,
			/// because conductorPsi() is then exactly zero.
			mfem::GridFunction &postProcessedPotential();
			mfem::GridFunction const &postProcessedPotential() const;

			/// q*_h in [P_(k+1)]^2, in MEQ's sign convention -- the negation
			/// flux() applies is applied here too. Valid after postProcess().
			mfem::GridFunction &postProcessedFlux();
			mfem::GridFunction const &postProcessedFlux() const;

			/// psi~ in H1 of degree k+2 and q~ in [H1]^2 of degree k+1: the
			/// CONTINUOUS pair the flux-surface extraction roots and weights
			/// by, interpolated by moments from psi*, psihat and q*
			/// (ContinuousField.hpp, CLAUDE_INVERSION.md IN-0,
			/// M-365). Built on first use after postProcess() and kept
			/// until the next solve or post-processing; the build threads
			/// and is the serial one bit for bit.
			/// @throws std::logic_error before postProcess().
			mfem::GridFunction const &continuousPotential() const;
			mfem::GridFunction const &continuousFlux() const;

			/// The moment interpolant that builds them, its quadratures done
			/// once per set of spaces (ContinuousInterpolant): what a caller
			/// building psi~ and q~ of other fields on the same spaces --
			/// a tangent's, say -- applies rather than paying the quadratures
			/// again. Built on first use after postProcess(); rebuilt when the
			/// spaces change. @throws std::logic_error before postProcess().
			ContinuousInterpolant const &continuousInterpolant() const;

			/// The normally continuous total flux qhat_h in RT_k, in MixedSystemForm's
			/// sign convention because that is the one the constraint equation it
			/// is projected through is written in. Valid after postProcess().
			mfem::GridFunction &totalFlux();
			mfem::GridFunction const &totalFlux() const;

			mfem::FiniteElementSpace &fluxSpace();
			mfem::FiniteElementSpace &potentialSpace();
			mfem::FiniteElementSpace &traceSpace();

			/// The reduced trace system, valid after prepare(). On the linear path
			/// the operator is the assembled matrix; on the semi-linear path it is
			/// the non-linear MixedSystemHybridization operator itself, whose Mult() is
			/// the residual and whose GetGradient() differentiates that residual
			/// rather than the continuous equation. CEDRES++ rejected the
			/// continuous derivative deliberately -- see CLAUDE.md -- and this is
			/// how MEQ gets the discrete one for free.
			mfem::Operator &reducedOperator();

			/// The reduced right hand side and the reduced unknown, valid after
			/// prepare(). The unknown aliases the trace block of the solution and
			/// arrives carrying the Dirichlet data on the essential trace dofs.
			mfem::Vector &reducedRhs();
			mfem::Vector &reducedSolution();

			/// The trace dofs the Dirichlet condition is imposed on. On the
			/// semi-linear path the residual is masked to zero on these and the
			/// Jacobian carries a unit row, so a finite-difference check of the
			/// Jacobian must perturb only their complement.
			mfem::Array<int> const &essentialTraceDofs() const;

			/// The l2 norm of the non-linear residual at the start of every Newton
			/// iteration, plus the final one. Empty on the linear path. This is
			/// the thing to look at when a semi-linear run misbehaves: a history
			/// that grinds down linearly means the Jacobian disagrees with the
			/// residual, which no amount of mesh refinement will fix.
			///
			/// **When psi_ax is an unknown this is the AUGMENTED residual**,
			/// || ( R, gamma G ) ||, where G = psi_ax - max psi_h and gamma is
			/// || dR/dpsi_ax || frozen at the first iterate -- the factor that
			/// puts a perturbation of psi_ax into the units R is measured in. It
			/// is frozen rather than recomputed so that the history compares like
			/// with like; normalisationResidual() reports G on its own.
			std::vector<double> const &newtonResiduals() const;

			/**
			 * ONE BORDERED NEWTON STEP, DECOMPOSED INTO WHAT THE LINE SEARCH
			 * ACTUALLY WEIGHS.
			 *
			 * newtonResiduals() reports || ( R, gamma G ) || as a single number,
			 * and a single number cannot say WHICH of six kinds of constraint
			 * moved it. That matters because `gamma` is one scalar --
			 * || dR/dpsi_ax || at the first iterate -- and it is applied to
			 * psi_bnd, to the plasma current (which is mu_0 I_p and not a flux
			 * perturbation at all), to every exterior transmission residual, and,
			 * after the further factor xScale = R h, to XP-3's two rows. If the
			 * merit is dominated by a term whose scale was borrowed from another
			 * unknown, the Armijo test rejects steps that improve the field and
			 * the iteration crawls at a damping of 1/8 or 1/512 -- which is a
			 * property of the RULER and not of the direction.
			 *
			 * So each entry carries the weighted contributions separately, the
			 * damping that was finally taken, and whether Armijo accepted it or
			 * the fallback to `bestDamping` did. `directionFinite` is the other
			 * half: the bordered SOLUTION is checked for finiteness but the field
			 * direction `y` and the sensitivity column `z` are not, so a
			 * non-finite direction reaches the line search and fails all twelve
			 * halvings for a reason that has nothing to do with step length.
			 *
			 * Populated on the bordered path only, and empty everywhere else.
			 */
			struct BorderStep
			{
				/// || R ||, the field residual alone and unweighted.
				double fieldNorm = 0.0;
				/// gamma * G, the psi_ax constraint as the merit sees it.
				double axis = 0.0;
				/// gamma * ( psi_bnd - the bounding value ).
				double boundary = 0.0;
				/// gamma * ( assembled mu_0 I_p - the target ).
				double current = 0.0;
				/// gamma * || T_m ||, the exterior transmission rows together.
				double exterior = 0.0;
				/// gamma * xScale * || q( x_X ) ||, XP-3's two rows together.
				double xPoint = 0.0;
				/// IV-3's targets, `gamma` times their weighted norm: the share of
				/// the merit an inverse solve's targets carry. Zero without one.
				double targets = 0.0;
				/// gamma * || G_k ||, the bordered midplane gauge's crossing rows
				/// together -- setMidplaneGaugeKnots(). Zero without them.
				double gauge = 0.0;
				/// The damping finally applied, 1.0 for a full Newton step.
				double damping = 0.0;
				/// setDirectionCheck()'s reading at this step: for each damping
				/// t asked for, ( t, || ( R( t ) - R_0 )/t + R_0 ||/|| R_0 || ),
				/// R( t ) the field residual at the state moved by t of the
				/// whole bordered step and every border re-read there. Falls as
				/// t where the bordered Jacobian is the residual's derivative
				/// along the step; a term missing from it holds it up as t
				/// falls. Empty unless asked.
				std::vector< std::pair< double, double > > directionMiss;
				/// Which linearisation the field block of this step's Jacobian
				/// carried. Picard only under
				/// Globalisation::BorderedPicardThenNewton, and it is the one
				/// thing that distinguishes the two phases -- everything else
				/// in this record means the same in both.
				FieldLinearisation linearisation = FieldLinearisation::Newton;
				/// The meq::LinearisationPolicy's choice for this step, of
				/// which `linearisation` is the Picard-or-not reading.
				LinearisationChoice choice;
				/*
				 * THE TWO WAYS A TRIAL FAILS, COUNTED SEPARATELY -- freegsnke
				 * handles them as different events and MEQ used to collapse
				 * both into an infinite trial norm, which is why five of
				 * the six cold bordered failures would print one message
				 * and nothing would say which of them they are.
				 *
				 *   threw   a constraint could not be evaluated at all: a
				 *           normalisation the source refuses, an X-point out of
				 *           the mesh, no O-point. The step broke the TOPOLOGY.
				 *   finite  the constraints evaluated and the merit was worse,
				 *           or overflowed. The step is merely bad.
				 *
				 * A step that breaks the topology wants a shorter step; a step
				 * that is merely bad may want a different direction. Telling
				 * them apart is the whole point of counting them.
				 */
				int trialsThrew = 0;
				/// How many rungs of this step's ladder were setTopologyRetry()'s
				/// 0.75 reductions rather than halvings. Zero with the option
				/// off, and zero with it on when nothing threw.
				int topologyRetries = 0;
				/// What the last throwing trial said, empty when none threw.
				/// The exception's own text, because "psi_ax through zero" and
				/// "the X-point left the mesh" want different repairs.
				std::string lastTrialThrow;

				/*
				 * cos( angle ) BETWEEN THIS ITERATE'S FIELD RESIDUAL AND THE
				 * PREVIOUS ONE. freegsnke escapes to a fresh direction above
				 * 0.9, on the reasoning that consecutive parallel residuals mean
				 * the iteration is stuck in one direction rather than
				 * converging.
				 *
				 * RECORDED AND NOT ACTED ON. B and B-shaped plateau
				 * at about half their initial residual and wandering, which is
				 * what stagnation looks like -- and whether it IS stagnation is
				 * exactly what this number settles. Measure before remedying;
				 * this campaign has three repairs that were right by derivation
				 * and wrong in practice.
				 *
				 * Zero on the first iterate, where there is no previous.
				 */
				double residualCollinearity = 0.0;

				/*
				 * WHETHER THIS STEP'S ELIMINATION WAS FOLDED, AND ITS rho --
				 * see setBorderFolding(). `rho` is `b . J'^-1( kappa e_j )`:
				 * near 0 where the field block was regular and the fold inert,
				 * near 1 where it was singular and the fold carried the step,
				 * and large where the folded block was itself near singular.
				 * Zero and false on a step that was not folded.
				 */
				bool folded = false;
				double foldRho = 0.0;

				/*
				 * THE PLASMA FILL AT THIS ITERATE: how many connected pieces
				 * `{ Psi > 0 }` had, and how many elements the fill kept. Read
				 * off the mask this step's Jacobian was assembled on, which is
				 * the iterate's own -- and on the converged iterate, which
				 * takes no step, off the last evaluation's -- so a support that
				 * split and re-joined on the way to the root is visible in the
				 * history rather than only in its step count.
				 * `supportRingElements` is how many of the kept elements are the
				 * straddling band the watershed gave the plasma's component
				 * (PlasmaComponentMask::ringNodes()), so a fill that kept only
				 * the interior on some iterate is visible too.
				 * All zero where no fill is live -- PlasmaConnectivity::
				 * Pointwise, or a source with setPlasmaSupport() off.
				 */
				int supportComponents = 0;
				int supportElements = 0;
				int supportRingElements = 0;

				/// Whether the Picard phase handed off to Newton AT this step.
				/// True on exactly one step of a two-phase solve, and reading
				/// which one is how a reader tells the tolerance handoff from
				/// the budget one and from the line-search rescue.
				bool handedOff = false;
				/// How many halvings were tried before one was taken. 1 means
				/// the full step was accepted.
				int trials = 0;
				/// Whether the Armijo test accepted, as against falling back to
				/// the least-bad damping, which is how a non-improving step is
				/// taken and how the residual can RISE from step to step.
				bool armijo = false;
				/// || y || and || z ||, the field direction and the psi_ax
				/// sensitivity column. Non-finite here means the line search was
				/// handed a direction it could never damp into usefulness.
				double directionNorm = 0.0;
				bool directionFinite = true;
				/// Where the located X-point sat at this iterate. It moves with
				/// the solution by construction; a JUMP between iterations is a
				/// discontinuity in the merit and is what a line search cannot
				/// survive.
				double xR = 0.0;
				double xZ = 0.0;

				/**
				 * THE MERIT AT EVERY TRIAL DAMPING, FULL STEP FIRST.
				 *
				 * `damping` and `trials` say a step was halved nine times; they
				 * cannot say WHY, and the two reasons want opposite repairs. If
				 * the full step's merit is barely worse than the iterate's, the
				 * Newton direction is good and the MERIT is mis-scaled, which a
				 * reweighting fixes. If it is orders worse, the DIRECTION is
				 * bad, the merit is reporting honestly, and no reweighting will
				 * help -- the defect is then the Jacobian or the support moving
				 * under the step.
				 *
				 * Infinite entries are trials that threw, which is an ordinary
				 * outcome: a damping that drives `psi_ax` through zero refuses
				 * the normalisation rather than returning a number.
				 */
				std::vector<double> trialNorms;
				/**
				 * WHERE THE X-POINT WAS LOCATED AT EACH TRIAL, and the
				 * constraint values there.
				 *
				 * `refreshXPoint()` runs inside every trial, so the residual the
				 * line search is comparing depends on a ROOT FIND along the ray.
				 * A Newton direction is a descent direction for a weighted
				 * merit whatever the weights -- the directional derivative is
				 * -|| W F ||^2 for any positive diagonal W -- so a full step
				 * that buys no first-order decrease cannot be a scaling
				 * problem. It has to be an inexact Jacobian or a residual that
				 * is not smooth along the ray, and a located saddle JUMPING
				 * between trials is the second.
				 */
				std::vector<double> trialXR;
				std::vector<double> trialXZ;

				/**
				 * `|| R ||` ALONE AT EACH TRIAL -- the FIELD block, without the
				 * border's constraint terms.
				 *
				 * THIS IS THE ONE THAT CAN SETTLE IT, and `trialNorms` cannot.
				 * `augmentedNorm` adds constraints evaluated after RE-LOCATING
				 * the axis, the limiter contact and the X-point at every trial,
				 * and those relocations are discrete operations the bordered
				 * system never linearises. So a second-order remainder in the
				 * augmented merit is not evidence about the Jacobian. The field
				 * block is genuinely smooth and genuinely linearised, so for an
				 * exact Newton direction its deviation from `( 1 - a )|| R_0 ||`
				 * must be `O( a^2 )` -- a ratio tending to 4 as the damping
				 * halves. Anything tending lower is a first-order error in the
				 * direction itself.
				 */
				std::vector<double> trialFieldNorms;

				/**
				 * `psi_bnd - psi_h( x_X )` AT EACH TRIAL, and the element the
				 * point was found in.
				 *
				 * **`psi_h` IS AN L2 FIELD AND THIS IS A POINT EVALUATION OF
				 * IT.** The coordinates move smoothly along the ray -- measured,
				 * they halve exactly with the damping -- but the value read at
				 * them need not, because a broken space JUMPS across element
				 * faces. So this is the constraint that can be discontinuous in
				 * a way nothing linearises, and the element index beside it says
				 * when a face was crossed.
				 */
				std::vector<double> trialBoundaryConstraint;
				std::vector<int> trialXElement;
				/// The merit the trials are judged against: this iterate's own.
				double norm = 0.0;

				/**
				 * THE REDUCED BORDER MATRIX'S ROWS, AND WHAT SCALE THEY IMPLY.
				 *
				 * `dense` in the bordered solve IS the Schur complement `S` of
				 * the border -- the sensitivity of each constraint to each
				 * border unknown with the field eliminated -- and it is formed
				 * and factored every iteration anyway. Its rows carry the UNITS
				 * of the constraints they belong to, which is exactly what the
				 * merit has to reconcile and what `gamma` and `xScale` are
				 * guessing at.
				 *
				 * So a merit that weighted row `i` by `1/|| S_i ||` would make a
				 * unit of residual in every row mean a comparable error in the
				 * unknowns. The weights MEQ actually applies are `gamma` on the
				 * axis, boundary, current and exterior rows and `gamma xScale`
				 * on the X-point's two -- so the ratio
				 * `|| S_axis || / || S_xpoint ||` is what `xScale` OUGHT to be,
				 * and dividing it by the natural `R h` gives the weight this
				 * would predict. MEASUREMENTS.md M-115 is that prediction
				 * against the weight actually measured.
				 *
				 * Ordered as the border is: axis first, then whichever of
				 * boundary, current and the X-point's two the solve carries,
				 * then the exterior modes.
				 */
				std::vector<double> schurRowNorms;
				/// `|| S ||_1 || S^-1 ||_1`, the border's own conditioning.
				double schurCondition = 0.0;
			};

			/// The per-iteration decomposition of the bordered step. Empty on
			/// every path where psi_ax is not an unknown.
			std::vector<BorderStep> const &borderSteps() const;

			/// The branch stage's own newtonResiduals() and borderSteps() (solveChoosingBranch()): the
			/// cold history, the one long enough to read an order off.
			std::vector< double > const &branchStageResiduals() const;
			std::vector< BorderStep > const &branchStageBorderSteps() const;

			/**
			 * A TEST INSTRUMENT: at every bordered step, before the line
			 * search, the field residual at each damping in @a dampings of the
			 * whole step, every border moved and re-read as a trial does,
			 * against Newton's model ( 1 - t ) R_0, recorded in
			 * BorderStep::directionMiss. It costs a residual per damping and
			 * changes no step. Empty, the default, is off.
			 */
			void setDirectionCheck( std::vector< double > dampings );

			/// Iterations spent in stage 1 of Globalisation::PicardThenNewton.
			/// Zero on every other path. newtonIterations() and newtonResiduals()
			/// report stage 2, which is what an order assertion wants.
			int picardIterations() const;

			/// UMFPACK symbolic analyses performed during the last Newton solve,
			/// and numeric factorisations. The point of the pair is the RATIO:
			/// symbolic reuse is on, so a converged Newton run analyses the
			/// sparsity ONCE while refactorising once per iteration. Both are zero
			/// without SuiteSparse and on the linear and Picard paths.
			long symbolicFactorisations() const;
			long numericFactorisations() const;

			/// The number of Newton iterations the last solve took. Zero on the
			/// linear path. One fewer than newtonResiduals().size(), since that
			/// counts the residual at the initial guess too.
			int newtonIterations() const;

			/**
			 * WHETHER THE LAST NEWTON SOLVE ENDED AT THE RESIDUAL'S ROUND-OFF
			 * FLOOR RATHER THAN AT ITS REQUEST, AND WHAT THE REQUEST WAS.
			 *
			 * **A FIXED FLOOR IS A GATE, NOT A STOP.** Below the request floored
			 * at ten eps -- meq::newtonTolerance() of each tolerance, so
			 * max( 10 eps, 10 eps x reference ) in single -- an iterate is
			 * converged when EITHER
			 *
			 *   - the residual is within 4 f, f being what one ulp of every
			 *     unknown moves it by: || F( u (1 + eps xi) ) - F( u ) ||, xi a
			 *     fixed +-1 pattern, u the field and, on the bordered path, the
			 *     labels psi_ax and psi_bnd and the current scale; or
			 *   - the last step failed to halve it, which a Newton step above
			 *     the floor does not do; or the budget is spent.
			 *
			 * f is taken only under the gate and after a step, one or two
			 * residual evaluations a solve. A solve that STARTS under the gate
			 * takes no step, so a restart at its own answer reproduces it
			 * exactly (M-305) -- except a bordered solve from a whole iterate
			 * (setInitialState()), which tries its first step and keeps it only
			 * if it halves the merit, so a front end's warm resolve whose input
			 * moved under the gate takes the step it calls for (M-480). A Newton
			 * phase handed such an iterate by a bordered Picard phase has not
			 * started there, and takes its steps.
			 *
			 * **WHY BOTH.** The floors the gate stood in for as a stop are not
			 * one number: over the single suite they run from 0.07 to 4.2 eps
			 * absolute (the 5th to the 95th percentile), and the 10 eps stop
			 * sat over them by 17 at the median and 6 to 79 between the
			 * quartiles -- a quadratic step short, which put XPointBorder's two
			 * bordered routes 1.1e-04 apart. The floor is 0.4 to 2.4 f on a
			 * smooth source, so f stops a solve there with no step spent
			 * showing it; but f is orders OVER the floor where the source is
			 * discontinuous at the plasma edge, an ulp moving a quadrature
			 * point across it, and alone it stopped a double free-boundary
			 * solve at 2.3e-06. Under the gate that inflation can only fall
			 * back on the gate. And the floor is 3 to 12 f on the rotating
			 * mirror, whose centrifugal source rounds in ways no ulp of the
			 * unknowns reproduces; there the stalled step stops it, one step
			 * late. The stalled step alone takes an affine solve three steps
			 * where one reaches the floor. M-306.
			 *
			 * In double the gate IS the request on every path, since every
			 * request in the tree is above ten eps, so none of this fires and
			 * the double path is unchanged bit for bit.
			 *
			 * newtonTarget() is the request, max( absolute, relative x
			 * reference ); both read zero on the linear path, and the KINSOL
			 * and Picard paths have no such stop.
			 */
			double newtonTarget() const;
			bool newtonStoppedAtRoundOff() const;

			/*
			 * WHERE A NEWTON STEP'S TIME GOES, SPLIT INTO LEGS THAT DO NOT
			 * OVERLAP -- the profile `HDG-NEWTON-STEP-PROFILE-FROM-HDGDEV.md`
			 * asks for, at its level 1.
			 *
			 * The split is by CALL SITE and not by guesswork, which is what makes
			 * the legs disjoint and the remainder meaningful:
			 *
			 *   residual   mfem::MixedSystemNPCOperator::Mult, through a timing wrapper
			 *              placed INNERMOST in the operator chain -- inside
			 *              ComponentRefreshed and ShiftedResidual, so neither the
			 *              flood fill nor the shift is charged to it.
			 *   gradient   mfem::MixedSystemNPCOperator::GetGradient, which MFEM
			 *              documents as "assemble and factor the Jacobian at x",
			 *              so ComputeH() is inside this leg and not beside it.
			 *   trace      the direct solver MEQ owns and hands to
			 *              mfem::MixedSystemNPCSolver, wrapped the same way: its
			 *              SetOperator() is the numeric factorisation and its
			 *              Mult() the backsolve, wherever MFEM calls them from.
			 *              Split, because they scale differently in the trace dof
			 *              count and only one of them is repeated by a border.
			 *   component  refreshPlasmaComponent(), the XP-1 flood fill. Its own
			 *              leg because it is a functional of the iterate evaluated
			 *              once per residual AND once per gradient, so leaving it
			 *              inside the residual would attribute a graph traversal
			 *              to the integrators.
			 *
			 * `totalSeconds` is the whole of solve(), so
			 * `totalSeconds - (the four legs)` is the "everything else" leg --
			 * source refresh, the critical-point search, the boundary datum, and
			 * MFEM's own vector arithmetic in NewtonSolver. It is a REMAINDER by
			 * construction rather than a measurement, and reporting it that way is
			 * the honest form: anything the legs miss lands there rather than
			 * silently inflating one of them.
			 *
			 * ALWAYS ON, because the cost is one steady_clock read per call
			 * against a leg measured in milliseconds, and a profile that needs a
			 * special build is a profile nobody takes. Zeroed at the top of every
			 * solve(), so the counts belong to the last solve alone.
			 */
			struct StepProfile
			{
				double residualSeconds = 0.0;
				double gradientSeconds = 0.0;
				double traceFactorSeconds = 0.0;
				double traceSolveSeconds = 0.0;
				double componentSeconds = 0.0;
				double totalSeconds = 0.0;

				/*
				 * THE FOUR LEGS OF THE BORDERED PATH, ADDED BECAUSE `otherSeconds()`
				 * WAS 70% OF A THREADED STEP AND NAMED NOTHING.
				 *
				 * The five legs above are the ones a FIXED-boundary Newton step has,
				 * and on the free-boundary bordered path they are the minority: the
				 * residual and the gradient thread, and what is left over does not
				 * thread at all -- measured, 0.512 s serial against 0.522 s on eight
				 * threads, dead flat. A leg split whose remainder grows with the
				 * thread count is measuring the wrong thing, so the remainder is
				 * broken up here rather than explained away.
				 *
				 * `constraint` is locating what the borders CONSTRAIN -- the magnetic
				 * axis as a zero of q_h, the peak of psi_h, and the limiter contact.
				 * `borderAssembly` is building the rows and columns themselves, which
				 * for FB-7 means sweeping Gamma once per exterior mode.
				 * `borderSolve` is the dense elimination: rowDot() against every
				 * column and the ( N + 4 ) inverse.
				 * `prepare` is reprepare(), a full FormLinearSystem() re-assembly,
				 * which the exterior datum forces because it reaches the system
				 * through the right-hand side.
				 */
				double constraintSeconds = 0.0;
				/*
				 * SUB-SLICES OF `constraintSeconds`, on the pattern
				 * `computeHSeconds` already sets: each is ALSO counted in the
				 * leg above, so adding them to the other legs double-counts.
				 * They exist because the leg came out at 22% of a threaded step
				 * and "locating the constraints" is five different jobs with
				 * five different fixes.
				 */
				double axisSeconds = 0.0;
				/// The COLD half of axisSeconds: CriticalPointFinder::sweep(),
				/// which roots every element of the mesh. The warm half is
				/// tryFindAxisFrom(), bounded by a ring count.
				double axisSweepSeconds = 0.0;
				double xPointSeconds = 0.0;
				double limiterSeconds = 0.0;
				double currentSeconds = 0.0;
				double transmissionSeconds = 0.0;
				double borderAssemblySeconds = 0.0;
				double borderSolveSeconds = 0.0;
				double prepareSeconds = 0.0;
				/*
				 * THE TRAVERSAL AROUND THE TRACE SOLVE, WHICH IS THE LARGEST
				 * SERIAL ITEM IN A BORDERED STEP AND HAD NO NAME.
				 *
				 * `J^-1` applied to a border column is three things:
				 * `MixedSystemHybridization::NPCReduce()` down to the trace, the trace
				 * solve itself, and `NPCRecover()` back to the element-local
				 * increments. Only the middle one was timed -- `TimedSolver`
				 * decorates the TRACE solver -- so the two element loops landed
				 * in `otherSeconds()`, which is why that remainder was 45% of a
				 * threaded step and named nothing.
				 *
				 * This leg is the wall time of `MixedSystemNPCSolver::ArrayMult()`
				 * MINUS the trace solve inside it, so it is disjoint from
				 * `traceSolveSeconds` and adds with the other legs rather than
				 * containing one. That is the two loops AND `ArrayMult()`'s own
				 * per-column staging around them; `npcReduceSeconds`,
				 * `npcRecoverSeconds` and `npcStagingSeconds` are upstream's
				 * timers on the three, so they close the leg.
				 *
				 * Its cost is `O( elements x columns )`, so a bordered step with
				 * N exterior modes pays it N + 4 times over where a
				 * fixed-boundary step pays it once (MEASUREMENTS.md M-126). The
				 * two loops thread, the reduce 5.0x and the recover 4.5 to 4.6x
				 * at eight on TCV; the staging does not, about 7 ms a call
				 * (M-304).
				 *
				 * ZERO OFF THE BORDERED PATH, where nothing queues a column and
				 * `J^-1` is applied by MFEM's own NewtonSolver through a solver
				 * MEQ does not decorate. The traversal is paid there too; it is
				 * `otherSeconds()` there, as it was here, and the fixed-boundary
				 * remainder is small enough that naming it has not been worth a
				 * second decorator. Read a zero as "not on this path", not as
				 * "free".
				 */
				double npcTraversalSeconds = 0.0;

				/*
				 * CPU SECONDS BESIDE EVERY LEG'S WALL SECONDS, AND
				 * `cpu/wall` IS THE MEAN NUMBER OF CORES THE LEG USED.
				 *
				 * Wall time says how long a leg took and cannot say whether it
				 * used the machine. A leg that threads reads near the thread
				 * count here and one that does not reads near 1 -- from ONE
				 * run, where otherwise the question needs a pair of runs at
				 * different thread counts and Amdahl's arithmetic to answer.
				 *
				 * **IT COUNTS BARRIER SPIN, WHICH IS THE READING TO BE CAREFUL
				 * WITH.** A thread waiting at an OpenMP barrier burns CPU
				 * before it sleeps, so a leg whose threads mostly wait reads
				 * HIGH rather than low. Measured, that is two fifths of the
				 * whole process on a free-boundary run, and
				 * `OMP_WAIT_POLICY=passive` is what separates the two
				 * readings: it takes the CPU from about 308% to about 188%
				 * for roughly 1.5% of the wall clock. Take a profile under
				 * it -- without it a SERIAL leg reads HIGH rather than low,
				 * because the other threads spin through it, and the same leg
				 * that reads 1.01 cores under `passive` reads 5.76 under the
				 * default. See MEASUREMENTS.md M-126.
				 */
				double residualCpuSeconds = 0.0;
				double gradientCpuSeconds = 0.0;
				double traceFactorCpuSeconds = 0.0;
				double traceSolveCpuSeconds = 0.0;
				double componentCpuSeconds = 0.0;
				double totalCpuSeconds = 0.0;
				double constraintCpuSeconds = 0.0;
				double axisCpuSeconds = 0.0;
				double axisSweepCpuSeconds = 0.0;
				double xPointCpuSeconds = 0.0;
				double limiterCpuSeconds = 0.0;
				double currentCpuSeconds = 0.0;
				double transmissionCpuSeconds = 0.0;
				double borderAssemblyCpuSeconds = 0.0;
				double borderSolveCpuSeconds = 0.0;
				double prepareCpuSeconds = 0.0;
				double npcTraversalCpuSeconds = 0.0;

				long residualCalls = 0;
				long gradientCalls = 0;
				long traceFactorCalls = 0;
				long traceSolveCalls = 0;
				long componentCalls = 0;
				long constraintCalls = 0;
				long axisCalls = 0;
				long axisSweepCalls = 0;
				long xPointCalls = 0;
				long limiterCalls = 0;
				long currentCalls = 0;
				long transmissionCalls = 0;
				long borderAssemblyCalls = 0;
				/// How many border assemblies are open, so that one called from
				/// another -- the reaction face columns from the normalisation,
				/// current and table columns -- is timed and counted once, by
				/// the outermost (BorderLegTimer in the .cpp). Zero between
				/// assemblies; never summed.
				int borderAssemblyDepth = 0;
				long borderSolveCalls = 0;
				long prepareCalls = 0;
				/// Blocked applications of `J^-1`, so one per Newton step on the
				/// bordered path rather than one per column. See
				/// npcTraversalSeconds.
				long npcTraversalCalls = 0;

				/*
				 * LEVEL 2, AND IT IS A SUB-SPLIT OF `gradientSeconds` RATHER THAN A
				 * SIXTH LEG. `MixedSystemHybridization::ComputeH()` runs INSIDE
				 * GetGradient(), so this is already counted in the gradient leg and
				 * adding it to the others double-counts. It answers the one question
				 * the four-leg split cannot: how much of the gradient leg is the
				 * element-local condensation -- which is what upstream's candidate
				 * (a), caching the state-independent half, would act on.
				 *
				 * The accumulator upstream exposes is a STATIC over a function-local,
				 * so it is process-wide and counts every MixedSystemHybridization alive.
				 * MEQ is serial and solves one at a time, so that is exact here; what
				 * it does NOT survive is re-entry, since solveByPicardThenNewton()
				 * calls solve() again and the inner call resets the accumulator. The
				 * other legs use += and accumulate across re-entry; this one does not,
				 * and on that path it reports the inner solve alone.
				 */
				double computeHSeconds = 0.0;
				long computeHCalls = 0;

				/*
				 * THE TWO HALVES OF `npcTraversalSeconds`, FROM UPSTREAM'S OWN
				 * ACCUMULATORS: `MixedSystemHybridization::GetNPCReduceTime()` and
				 * `GetNPCRecoverTime()`. Slices, not legs, and process-wide
				 * statics with computeHSeconds' re-entry limitation. They are
				 * threaded differently -- NPCReduce() scatters into the trace and
				 * runs one pass per element colour, NPCRecover() writes only its
				 * own element and runs as one static loop -- so a flat leg can
				 * now say which half is flat. `elementColours` is the colouring
				 * the threaded loops used, 0 where none ran.
				 *
				 * `npcStagingSeconds` is the rest of the leg, from
				 * `MixedSystemNPCSolver::GetStagingTime()`: moving each column into
				 * and out of the local layout, and the sign flip. It is the part
				 * that does not thread: about 7 ms a call on TCV with upstream's
				 * views, where the copies they replaced cost 32 (MEASUREMENTS.md
				 * M-301, M-304).
				 */
				double npcReduceSeconds = 0.0;
				double npcRecoverSeconds = 0.0;
				double npcStagingSeconds = 0.0;
				int elementColours = 0;

				/*
				 * WHAT PARDISO DID, READ FROM THE SOLVER RATHER THAN FROM ITS
				 * PRINTED REPORT. One solve phase per Mult() or blocked
				 * ArrayMult(), whatever its column count, and `iparm[6]` is the
				 * steps that phase took; `iparm[13]` is the pivots each numerical
				 * factorisation perturbed, summed. `traceFactorNonzeros` and
				 * `traceFactorMflops` are `iparm[17]` and `iparm[18]`, the
				 * nonzeros in the factors and the factorisation's MFLOP count as
				 * the analysis reports them, the largest over the analyses this
				 * profile saw. Zero under any other trace solver, and on the
				 * Picard and linear paths, whose solvers the profile does not
				 * wrap. See setTraceRefinementCap().
				 */
				long traceSolvePhases = 0;
				long traceRefinementSteps = 0;
				int traceRefinementMost = 0;
				long tracePerturbedPivots = 0;
				long traceFactorNonzeros = 0;
				long traceFactorMflops = 0;

				/// The threads MKL ran the last trace factorisation at, as MKL
				/// reported them inside setTraceSolverThreads()'s scope; 0
				/// under any other trace solver and on the unwrapped paths.
				int traceThreads = 0;

				/// The remainder leg, which is never negative in practice but is
				/// clamped so that a caller printing shares cannot get a negative
				/// one out of clock noise on a solve that did almost nothing.
				double otherSeconds() const
				{
					double const legs = residualSeconds + gradientSeconds
					                  + traceFactorSeconds + traceSolveSeconds
					                  + componentSeconds + constraintSeconds
					                  + borderAssemblySeconds + borderSolveSeconds
					                  + prepareSeconds + npcTraversalSeconds;
					return ( totalSeconds > legs ) ? totalSeconds - legs : 0.0;
				}

				/// The same remainder on the CPU clock. Not clamped against
				/// `otherSeconds()`'s own zero: the two are independent sums and
				/// a leg can be a smaller share of one than of the other, which
				/// is the entire point of reading them together.
				double otherCpuSeconds() const
				{
					double const legs = residualCpuSeconds + gradientCpuSeconds
					                  + traceFactorCpuSeconds + traceSolveCpuSeconds
					                  + componentCpuSeconds + constraintCpuSeconds
					                  + borderAssemblyCpuSeconds + borderSolveCpuSeconds
					                  + prepareCpuSeconds + npcTraversalCpuSeconds;
					return ( totalCpuSeconds > legs ) ? totalCpuSeconds - legs : 0.0;
				}

				/**
				 * ADD ANOTHER solve()'s LEGS INTO THIS ONE.
				 *
				 * What turns a per-solve profile into a per-RUN one, which is
				 * what a moving-support sweep or an adaptive loop needs: those
				 * call solve() several times and the per-solve profile reports
				 * the last of them.
				 *
				 * `computeHSeconds` IS SUMMED LIKE THE REST, and it is the one
				 * field where that needs an argument. Upstream's accumulator is
				 * a static that solve() resets on entry, so each solve's figure
				 * is already its own and the sum is a run's. On the re-entrant
				 * Picard-then-Newton path the inner solve resets it under the
				 * outer one, so the sum is SHORT there rather than wrong --
				 * the same limitation the field itself documents.
				 */
				void add( StepProfile const &other )
				{
					residualSeconds += other.residualSeconds;
					gradientSeconds += other.gradientSeconds;
					traceFactorSeconds += other.traceFactorSeconds;
					traceSolveSeconds += other.traceSolveSeconds;
					componentSeconds += other.componentSeconds;
					totalSeconds += other.totalSeconds;
					constraintSeconds += other.constraintSeconds;
					axisSeconds += other.axisSeconds;
					axisSweepSeconds += other.axisSweepSeconds;
					xPointSeconds += other.xPointSeconds;
					limiterSeconds += other.limiterSeconds;
					currentSeconds += other.currentSeconds;
					transmissionSeconds += other.transmissionSeconds;
					borderAssemblySeconds += other.borderAssemblySeconds;
					borderSolveSeconds += other.borderSolveSeconds;
					prepareSeconds += other.prepareSeconds;
					npcTraversalSeconds += other.npcTraversalSeconds;
					computeHSeconds += other.computeHSeconds;

					residualCpuSeconds += other.residualCpuSeconds;
					gradientCpuSeconds += other.gradientCpuSeconds;
					traceFactorCpuSeconds += other.traceFactorCpuSeconds;
					traceSolveCpuSeconds += other.traceSolveCpuSeconds;
					componentCpuSeconds += other.componentCpuSeconds;
					totalCpuSeconds += other.totalCpuSeconds;
					constraintCpuSeconds += other.constraintCpuSeconds;
					axisCpuSeconds += other.axisCpuSeconds;
					axisSweepCpuSeconds += other.axisSweepCpuSeconds;
					xPointCpuSeconds += other.xPointCpuSeconds;
					limiterCpuSeconds += other.limiterCpuSeconds;
					currentCpuSeconds += other.currentCpuSeconds;
					transmissionCpuSeconds += other.transmissionCpuSeconds;
					borderAssemblyCpuSeconds += other.borderAssemblyCpuSeconds;
					borderSolveCpuSeconds += other.borderSolveCpuSeconds;
					prepareCpuSeconds += other.prepareCpuSeconds;
					npcTraversalCpuSeconds += other.npcTraversalCpuSeconds;

					residualCalls += other.residualCalls;
					gradientCalls += other.gradientCalls;
					traceFactorCalls += other.traceFactorCalls;
					traceSolveCalls += other.traceSolveCalls;
					componentCalls += other.componentCalls;
					constraintCalls += other.constraintCalls;
					axisCalls += other.axisCalls;
					axisSweepCalls += other.axisSweepCalls;
					xPointCalls += other.xPointCalls;
					limiterCalls += other.limiterCalls;
					currentCalls += other.currentCalls;
					transmissionCalls += other.transmissionCalls;
					borderAssemblyCalls += other.borderAssemblyCalls;
					borderSolveCalls += other.borderSolveCalls;
					prepareCalls += other.prepareCalls;
					npcTraversalCalls += other.npcTraversalCalls;
					computeHCalls += other.computeHCalls;
					npcReduceSeconds += other.npcReduceSeconds;
					npcRecoverSeconds += other.npcRecoverSeconds;
					npcStagingSeconds += other.npcStagingSeconds;
					elementColours = std::max( elementColours, other.elementColours );
					traceSolvePhases += other.traceSolvePhases;
					traceRefinementSteps += other.traceRefinementSteps;
					traceRefinementMost = std::max( traceRefinementMost,
					                                other.traceRefinementMost );
					tracePerturbedPivots += other.tracePerturbedPivots;
					traceFactorNonzeros = std::max( traceFactorNonzeros, other.traceFactorNonzeros );
					traceFactorMflops = std::max( traceFactorMflops, other.traceFactorMflops );
					if ( other.traceThreads > 0 )
						traceThreads = other.traceThreads;
					++solves;
				}

				/// How many solve() calls this profile covers. One for a
				/// per-solve profile, the sweep or cycle count for a run's.
				long solves = 0;
			};

			/**
			 * Every solve() this object has run, added together. See
			 * StepProfile::add().
			 *
			 * THE ONE TO PRINT FOR A RUN, and the difference from
			 * stepProfile() is not cosmetic: a moving-support sweep calls
			 * solve() once per sweep and an adaptive loop once per cycle, so
			 * the per-solve profile is the LAST of them and cannot be compared
			 * against a wall clock that covers all of them. It is never reset,
			 * the solver being built per run.
			 */
			StepProfile const &runStepProfile() const;

			/// The leg split of the last solve(). See StepProfile.
			StepProfile const &stepProfile() const;

			/// MAKING THE FORMS, BY PIECE (buildForms(), inside makeSolver()):
			/// wall and process CPU seconds, so each piece's busy cores, summed
			/// over every build -- the following tau's face cache, the
			/// conductors' quadrature cache, the cut rule's tables, MFEM's
			/// EnableHybridization(), and buildForms() whole.
			struct BuildProfile
			{
				double faceCacheSeconds = 0.0, faceCacheCpuSeconds = 0.0;
				double conductorCacheSeconds = 0.0, conductorCacheCpuSeconds = 0.0;
				double cutTablesSeconds = 0.0, cutTablesCpuSeconds = 0.0;
				double hybridizationSeconds = 0.0, hybridizationCpuSeconds = 0.0;
				/// The whole of buildForms(), the four above included.
				double formsSeconds = 0.0, formsCpuSeconds = 0.0;
				long faceCaches = 0, conductorCaches = 0, cutTableBuilds = 0, hybridizations = 0, forms = 0;
			};
			BuildProfile const &buildProfile() const { return buildProfileValue; }

			/// The HDG face quadrature table the face integrators read
			/// (meq::FaceQuadratureTable), or null before the forms are built
			/// or where the potential block is not on the non-linear form.
			FaceQuadratureTable const *faceQuadratureTable() const { return faceQuadratureTableValue.get(); }

			/// Element-local NON-LINEAR iterations, summed over elements and over
			/// every residual and gradient evaluation since the forms were built.
			///
			/// **THIS IS THE ACCEPTANCE SIGNAL FOR NonlinearOrdering::NPC, and it
			/// is the only way to tell the two orderings apart from outside.**
			/// NPC linearises the full ( q, psi, psihat ) system and hybridizes
			/// the linear system that results, so every element-local operation
			/// is ONE linear solve against one factorisation and this reads
			/// EXACTLY ZERO. CondenseThenLinearise eliminates first, which makes
			/// each element's elimination its own non-linear solve, one per
			/// element per residual evaluation, and this reads in the thousands.
			///
			/// A non-zero count under NPC would mean the solve was not NPC --
			/// which is precisely the failure MFEM's deleted
			/// NLOrdering::LineariseThenCondense was, a condensation wearing the
			/// name. Zero on the linear path, where there is nothing to iterate.
			///
			/// @throws std::logic_error if the forms have not been built.
			long localNonlinearIterations() const;

			/// L2 errors against a closed form, on a quadrature rule generous
			/// enough that it does not itself limit the measured rate.
			double potentialError( mfem::Coefficient &exact ) const;
			double fluxError( mfem::VectorCoefficient &exact ) const;

			/// The L2 NORM of a closed form, in the same measure, on the same
			/// space and under the same quadrature rule the two errors above are
			/// reported in.
			///
			/// **IT EXISTS SO THAT AN ABSOLUTE CEILING CAN BE FLOORED AT WHAT
			/// THE FORMAT CAN REACH.** An L2 error ceiling is a number with a
			/// scale in it -- `5.8e-07` means one thing on a Solov'ev psi of
			/// order 1 and another on an FRC whose psi is three orders smaller
			/// -- so `std::max( historical, C*eps )` with a constant `C` is
			/// wrong per problem in both directions. What is the same across
			/// problems is `error/norm`, and this is the denominator.
			///
			/// Implemented as the error of the ZERO function against @a exact,
			/// which is `|| exact ||` by definition and costs nothing beyond
			/// reusing the quadrature the caller is already asserting in. That
			/// matters more than it looks: a norm taken in a different measure
			/// or on a different rule is a scale the ceiling was never set in.
			double exactPotentialNorm( mfem::Coefficient &exact ) const;
			double exactFluxNorm( mfem::VectorCoefficient &exact ) const;

			/// The same for psi*_h, on a rule scaled to its own higher degree.
			/// Valid after postProcess().
			double postProcessedPotentialError( mfem::Coefficient &exact ) const;

			/// The number of globally coupled unknowns, that is the size of the
			/// system actually solved. For an HDG method that is the trace space,
			/// not the sum of the three.
			int numTraceDofs() const;

			int order() const;
			/// The constructor's tau: tau itself under TauScaling::Constant,
			/// tau0 under TauScaling::Diffusion, whose floor radius is
			/// tauFloorRadius().
			double tau() const;

		private:
			void buildForms();

			mfem::Mesh &mesh;
			int orderValue;

			std::unique_ptr<mfem::FiniteElementCollection> fluxColl;
			std::unique_ptr<mfem::FiniteElementCollection> potentialColl;
			std::unique_ptr<mfem::FiniteElementCollection> traceColl;

			std::unique_ptr<mfem::FiniteElementSpace> fluxFes;
			std::unique_ptr<mfem::FiniteElementSpace> potentialFes;
			std::unique_ptr<mfem::FiniteElementSpace> traceFes;

			std::unique_ptr<mfem::MixedSystemForm> darcy;

			ConstantStabilization stabilization;
			/// The same number read as tau0, with the floor radius; buildForms()
			/// installs whichever tauScalingChoice names.
			DiffusionScaledStabilization scaledStabilization;
			TauScaling tauScalingChoice;

			/// R as a function of the point, for the integrators that evaluate
			/// it on face transformations: the extension and, as dead weight,
			/// the HDG face integrators (see buildForms()).
			mfem::FunctionCoefficient radiusCoefficient;

			/// The mesh's coordinates as a field, for the device routes'
			/// geometry and for R. Never gives the mesh nodes; see the class.
			std::unique_ptr<CoordinateField> coordinates;

			/// R, the weight of the flux mass form, as component 1 of
			/// `coordinates`: exactly R on an affine mesh, and the form
			/// upstream's batched element mass evaluates on the device. The
			/// diffusion coefficient of the operator is 1/R, and MixedSystemForm's
			/// flux mass form wants its inverse -- verified by experiment, see
			/// the .cpp. Rebuilt with the forms.
			std::unique_ptr<mfem::GridFunctionCoefficient> fluxMassRadius;

			/// setAnisotropy()'s Delta, borrowed, or null; and the same object
			/// as a meq::FieldAnisotropy when it is one, or null.
			Anisotropy const *anisotropyValue = nullptr;
			FieldAnisotropy const *fieldAnisotropyValue = nullptr;

			/// 1/( 1 - Delta ), and R times it, the anisotropic flux mass weight.
			/// Null without an anisotropy. Rebuilt with the forms.
			std::unique_ptr<mfem::FunctionCoefficient> anisotropicWeight;
			std::unique_ptr<mfem::ProductCoefficient> anisotropicFluxMass;

			/// Delta at ( R, z ) and the solver's flux @a psi, handed what
			/// Anisotropy::argument() names -- nothing, psi, or Psi from the
			/// normalised source's current labels -- and, when @a dDeltaDPsi is
			/// not null, d Delta/d psi by the chain rule, 1/( psi_ax - psi_bnd )
			/// applied here. The ONE place that mapping is made, so the flux law,
			/// its Jacobian, the seed and the refusal cannot disagree on it.
			///
			/// **UNDER A meq::FieldAnisotropy THIS IS Delta's NUMERATOR**,
			/// FieldAnisotropy::pressure() and its derivative, which the caller
			/// turns into Delta through meq::fieldDelta() and the flux.
			double anisotropyAt( double radius, double z, double psi,
			                     double *dDeltaDPsi ) const;

			/// Whether Delta reads anything of the solution -- psi, or B -- so
			/// that it is checked on the solved answer rather than before it.
			bool anisotropyReadsTheSolution() const;

			/// The remainder flux u_p, MixedSystemForm's -q, at @a point of @a element,
			/// from @a flux, the flux block's host values, and the flux space's
			/// own shape: reentrant, and reaching no memory manager.
			void solvedFluxAt( mfem::real_t const *flux, int element,
			                   mfem::IntegrationPoint const &point,
			                   double &fluxR, double &fluxZ ) const;

			/// The refusal of 1 - Delta <= 0, at every vertex and every point of an
			/// order-2k + 2 rule. Delta is read at @a psi there, or at psi = 0
			/// when @a psi is null, which is buildForms()'s call for a Delta that
			/// does not read it; solve() makes the other, on the solved psi.
			/// UNDER A meq::FieldAnisotropy it is the refusal of a point with no
			/// root, past meq::fieldDelta()'s fold, at the rule's points alone,
			/// the flux read from the solved one; never before the solve.
			void checkAnisotropyIsElliptic( mfem::GridFunction const *psi ) const;

			/// checkAnisotropyIsElliptic()'s branch for a meq::FieldAnisotropy:
			/// a root of meq::fieldDelta() at every point of the order-2k + 2
			/// rule, mu0 Delta_p read at @a psi and |q| from the solved flux.
			void checkFieldAnisotropyHasARoot( mfem::GridFunction const *psi ) const;

			/// The condition for an anisotropy beside setExtension() or
			/// setExteriorCoupling(): Delta exactly zero at every vertex and every
			/// point of an order-2k + 2 rule on every boundary element of the
			/// mesh. Delta is read at @a psi, or at psi = 0 when it is null:
			/// buildForms()'s call for a position Delta, which throws
			/// std::invalid_argument; solve() makes the other, on the solved psi,
			/// and throws std::runtime_error. Either names the point.
			void checkAnisotropyVanishesOnTheBoundary( mfem::GridFunction const *psi ) const;

			/// setStabilisationFollowsAnisotropy(), and the wrapper it installs.
			bool stabilisationFollowsAnisotropy = false;
			std::unique_ptr<mfem::HDGStabilization> anisotropicStabilization;

			/// setTauFollowsReaction(): theta, and the wrapper it installs.
			double reactionTheta = 0.0;
			std::unique_ptr<mfem::HDGStabilization> reactionStabilization;

			/// psi_c at the device seam's face points, in its ( pair, point )
			/// order, for the mesh named by the two keys: deviceIntegrandInputs()
			/// fills it once per mesh. Empty without a conductor split.
			/// elementFold()'s lambda_K, for the mesh the two keys name; a
			/// state-dependent tau is recomputed at every call.
			mutable std::vector<double> foldLambda;
			mutable long foldLambdaSequence = -1;
			std::optional<int> contentMomentOrderChoice;
			std::optional<int> contentMomentInterfaceChoice;
			bool contentMomentQuadtreeChoice = false;
			mutable int foldLambdaElements = -1;
			mutable std::vector<double> faceTauShift;
			mutable long faceTauShiftSequence = -1;
			mutable int faceTauShiftElements = -1;
			mutable int faceTauPointsPerPair = 0;
			/// setFaceTauSeam().
			bool faceTauSeamAllowed = true;

			/// Freeze that wrapper at @a psi, or thaw it with null; a no-op
			/// without one. postProcess()'s, around Reconstruct().
			void freezeReactionStabilisation( mfem::GridFunction const *psi );

			/**
			 * THE BORDERED STEP, LOCALISED BY ELEMENT: a diagnostic, printed
			 * only under the environment variable MEQ_BORDER_LOCALISE, as the
			 * stage checksums print only under MEQ_STAGE_CHECKSUM.
			 *
			 * At the step's start @a r is the field residual R0 and
			 * @a r0 null; at each trial of the line search @a r is R( a ) at
			 * damping @a damping and @a r0 is R0, and what is localised is
			 * Newton's miss R( a ) - ( 1 - a ) R0, which falls as a^2 where the
			 * Jacobian is the residual's derivative. Each element is the flux
			 * and potential rows of its own dofs; the trace rows are printed
			 * as one figure. The largest elements are named with their
			 * centroid, their share of the whole, and the element criterion
			 * c_K/lambda_K at @a state: c_K the largest (1/R) dF/dpsi over the
			 * element, lambda_K = ( k + 1 ) int_dK tau ds/|K| with the tau
			 * the face integrators hold (MEASUREMENTS.md M-347; the element
			 * folds where the ratio reaches one).
			 */
			void localiseBorderStep( char const *what, int iteration, double damping,
			                         mfem::Vector const &state, mfem::Vector const &r,
			                         mfem::Vector const *r0 ) const;

			/// R0 for localiseBorderStep(), and the state it was taken at,
			/// kept from the step's start.
			mutable mfem::Vector localiseResidual;
			mutable mfem::Vector localiseState;

			/// The flux law of a Delta that reads psi, or of any Delta beside
			/// setConductorField(): R/( 1 - Delta ), its psi-derivative, and the
			/// conductors' load. Owned here because the integrator holds it by
			/// reference. Null otherwise.
			class AnisotropicFluxLaw;
			std::unique_ptr<mfem::MixedFluxFunction> anisotropicFlux;
			class FluxLawShapes;
			class FluxLawIntegrator;
			std::shared_ptr<FluxLawShapes const> fluxLawShapes;

			/// Set by postProcess() around the reconstruction alone: a
			/// meq::FieldAnisotropy's law then reads |q| from the SOLVED flux,
			/// solvedFluxHost, the flux block's host values taken before any
			/// thread, and not from the flux it is handed, which MFEM's lift
			/// sets to zero. Read-only inside the threaded loops.
			bool fluxLawReadsTheSolvedFlux = false;
			mfem::real_t const *solvedFluxHost = nullptr;

			/// AN EQUILIBRIUM POSED BY ONE PRESSURE FUNCTION: the
			/// meq::PressureSource setSource() was handed, itself or inside a
			/// wrapper, and the source holding it, or null; and what
			/// buildForms() makes for them, the law the reconstruction freezes
			/// and the integrator of both rows, which the form owns.
			PressureSource const *pressureSourceValue = nullptr;
			NormalisedSource const *pressureWhole = nullptr;
			std::shared_ptr<PressureLaw> pressureLaw;
			PressureIntegrator *pressureIntegrator = nullptr;

			/// Find the pressure source in @a source, which may hold none.
			void adoptPressureSource( Source const *source );

			/// What is not built beside a meq::PressureSource, refused by name.
			void checkPressureSourceIsServed() const;

			/// The same, for one public method.
			void refusePressureSource( char const *caller, char const *why ) const;

			/// @a take on every element, from any thread, with its number, its
			/// transformation and its q and psi dofs of @a state.
			void onElements( mfem::Vector const &state,
			                 std::function<void( int, mfem::ElementTransformation &, mfem::Vector const &,
			                                     mfem::Vector const & )> const &take ) const;
			/// onElements() where the forms are the pressure source's.
			/// @throws std::logic_error where they are not built.
			void onPressureElements( mfem::Vector const &state,
			                         std::function<void( int, mfem::ElementTransformation &, mfem::Vector const &,
			                                             mfem::Vector const & )> const &take ) const;

			/// Every element's readings of the law at @a state, handed to
			/// @a take from any thread with the element's number: an element's
			/// result written by its own index is the same at every thread
			/// count.
			void visitPressure( mfem::Vector const &state,
			                    std::function<void( int, std::vector<PressureReading> const & )> const &take ) const;

			/// What stands against the solved state as an answer, its first
			/// point named, or empty: a point with no B, one P's table does not
			/// hold, and, @a againstTheBoundary, beside setExtension() or
			/// setExteriorCoupling(), a Delta on the mesh's boundary.
			std::string pressureFault( bool againstTheBoundary ) const;

			/// assembleNormalisationColumn() under a pressure source: both rows'.
			void assemblePressureLabelColumn( mfem::Vector const &state, bool axis, mfem::Vector &out ) const;

			/// The plasma's F at the solved flux at @a point of @a element, whose
			/// total psi is @a psi: scaledF() where the source is a function of
			/// ( R, z, psi ), and read at |q| where it is a pressure's.
			double plasmaSourceAt( int element, mfem::IntegrationPoint const &point, double radius, double z, double psi ) const;

			/// Whether the flux mass is the law rather than a bilinear form.
			bool anisotropyIsAFluxLaw() const;

			/// assembleNormalisationColumn()'s flux-law share under a Delta in
			/// Psi: d/ds of the law's flux row, added to @a out on the flux
			/// block. See AnisotropicFluxLaw's label law.
			void addAnisotropicLabelColumn( mfem::Vector const &state, bool axis,
			                                mfem::Vector &out ) const;

			/// psi_c and grad_bar( psi_c ) at every point of the law's own
			/// element rule, three values a point, built once per mesh by
			/// buildForms() beside setConductorField(); and each element's rule,
			/// so conductorAtLawPoint() can tell a tabulated point from any
			/// other. Empty otherwise.
			std::vector<double> anisotropicConductorValues;
			std::vector<int> anisotropicConductorOffsets;
			std::vector<mfem::IntegrationRule const *> anisotropicConductorRules;
			void buildAnisotropicConductorTable();

			/// psi_c and grad_bar( psi_c ) at the point @a transformation is set
			/// to: from the table where it is one of the law's own points,
			/// evaluated otherwise. Reentrant.
			void conductorAtLawPoint( mfem::ElementTransformation &transformation,
			                          double radius, double z, double &psi,
			                          double &gradR, double &gradZ ) const;

			/// solve()'s checks of the solved psi -- the TOTAL under a split --
			/// against the firehose limit, and against Gamma_h beside the
			/// extension or the DtN.
			void checkSolvedAnisotropy( bool againstTheBoundary ) const;

			/// solve() is this, then the check of the solved psi against the
			/// firehose limit under a Delta that reads psi.
			void solveBody();

			/// The integrators the two predicates above are asked of; owned by
			/// `darcy`'s forms, null before they are built.
			mfem::BilinearFormIntegrator const *fluxMassIntegrator = nullptr;
			mfem::HDGDiffusionIntegrator const *interiorFaceIntegrator = nullptr;

			/// The HDG face quadrature of every face side, built by
			/// buildForms() for the mesh and spaces it builds on and read by
			/// the two face integrators it installs (meq::FaceQuadratureTable).
			std::shared_ptr< FaceQuadratureTable > faceQuadratureTableValue;

			/// -1/R, the factor the linear source is multiplied by to form the
			/// potential right hand side. Both halves of that are load bearing;
			/// see the .cpp.
			mfem::FunctionCoefficient negativeInverseRadius;

			mfem::Coefficient *linearSource;
			Source const *nonlinearSource;

			/// The same object as nonlinearSource when psi_ax is an unknown, and
			/// null otherwise. Held non-const because the solver writes the
			/// normalisation into it once per residual evaluation.
			NormalisedSource *normalisedSource;
			double psiAxisValue;
			double normalisationResidualValue;
			Normalisation normalisationChoice;
			BorderColumn borderColumnChoice;
			/// setDifferencedColumnSteps().
			double differencedLabelScale = 1.0;
			double differencedKnotScale = 1.0;
			mfem::Coefficient *boundaryData;
			std::unique_ptr<mfem::Coefficient> potentialRhsCoeff;

			/// The Newton starting point, or null. Borrowed when it came in as a
			/// Coefficient; owned when setInitialGuess( GridFunction ) had to
			/// wrap one. Only one of the two is ever live.
			mfem::Coefficient *initialGuess;
			std::unique_ptr<mfem::Coefficient> ownedInitialGuess;

			/// The same guess as a FIELD, when it arrived as one, so that its
			/// gradient is available to seed the flux block. Null for the
			/// Coefficient overload, which has nothing to differentiate.
			mfem::GridFunction const *initialGuessField = nullptr;

			/*
			 * THE SEED PROJECTION, KEPT SO THAT prepare() DOES IT ONCE.
			 *
			 * prepare() is called twice with the same guess on the ordinary
			 * driver path -- once by the caller to read potential(), once by
			 * solve() -- and the projection is the same both times. For a
			 * guess built from conductors it is the most expensive thing in
			 * the run; see prepare() for the measurement and for the contract
			 * this tightens.
			 */
			mfem::Coefficient const *guessSeedFrom = nullptr;
			mfem::Vector guessSeedPotential;
			mfem::Vector guessSeedTrace;
			/// The flux block's seed, cached beside the other two: on a field
			/// guess it is the costliest of the three (M-325).
			mfem::Vector guessSeedFlux;
			/// Forget the cached seed. Called by both setInitialGuess()
			/// overloads, which is what keeps the cache honest.
			void dropGuessSeed();

			/// Solve `( R q_h, v ) = ( grad psi_g, v )` on each element and put
			/// `-q_h` -- MixedSystemForm's convention -- into the flux block.
			void seedFluxFromGuess( mfem::GridFunction const &psiGuess );

			/// Interpolate a coefficient onto the trace space, face by face.
			/// GridFunction::ProjectCoefficient cannot: it loops volume elements.
			/// See the .cpp.
			/// How nearly `Gamma_h` fails to be star-shaped about a centre, as a
			/// cosine in [ -1, 1 ]. Positive means it IS star-shaped; the value is
			/// the margin.
			///
			/// Project a PATH coefficient onto Gamma_h's trace dofs.
			///
			/// Separate from projectOntoTrace() because a path coefficient
			/// must be evaluated on the FACE transformation rather than the
			/// element one, and MFEM aborts rather than coping. See the
			/// definition.
			/// The potential dof nearest a point. LimiterConstraint::NearestDof
			/// only -- the CONTROL; see that enumerator for what snapping costs.
			int nearestPotentialDof( double radius, double z ) const;

			/// The element containing a point, and that element's potential
			/// shape functions AT the point -- what
			/// LimiterConstraint::ExactPoint pins `psi_bnd` with, and
			/// AxisConstraint::PrescribedPoint pins `psi_ax` with.
			///
			/// `psi_h` is discontinuous, so a point landing exactly on a face is
			/// two-valued; the first element reporting the point inside wins,
			/// which is deterministic and differs from the other by the face
			/// jump, `O( h^{k+1} )`.
			///
			/// @throws std::runtime_error if no element contains the point,
			///         which for a prescribed point means it is outside `Omega`.
			void locatePotentialPoint( double radius, double z, int &element,
			                           mfem::Vector &shape,
			                           mfem::Array<int> &dofs ) const;

			/// The element containing a point and the point's reference
			/// coordinates in it: locatePotentialPoint()'s search, with its
			/// tolerance and its refusal, for a caller that wants another field
			/// at the same point.
			void locateReferencePoint( double radius, double z, int &element,
			                           mfem::IntegrationPoint &reference ) const;

			/// ( psi* - psi_h ) at a point, after postProcess().
			double postProcessedMinusPotentialAt( double radius, double z ) const;

			/// ( psi* - psi_h ) in one element at reference coordinates, after
			/// postProcess(): both polynomials of that element, continued past
			/// it where the coordinates lie outside.
			double postProcessedMinusPotentialIn( int element,
			                                      mfem::IntegrationPoint const &reference ) const;

			/// solve() under LabelReading::PostProcessed, and the single solve
			/// every pass of it is.
			void solveReadingPostProcessedLabels();
			void solveChecked();

			/// setLabelReading(), and the defect corrections its passes carry.
			LabelReading labelReadingChoice = LabelReading::Potential;
			double axisLabelCorrectionValue = 0.0;
			double boundaryLabelCorrectionValue = 0.0;
			int labelReadingPassCount = 0;
			/// Relative to the label span: the correction's change between passes
			/// at which they are settled.
			static constexpr double labelReadingTolerance = 1.0e-12;

			void projectPathTraceOntoGammaH( mfem::Coefficient &coeff,
			                                 mfem::Vector &target ) const;

			/// @a mayThread only for a coefficient safe to evaluate from
			/// several threads at once; see prepare().
			void projectOntoTrace( mfem::Coefficient &coeff,
			                       mfem::GridFunction &target,
			                       bool mayThread = false ) const;

			/// GridFunction::ProjectCoefficient's default arm onto the
			/// potential space, with @a mayThread as projectOntoTrace() has it.
			void projectOntoPotential( mfem::Coefficient &coeff,
			                           mfem::GridFunction &target,
			                           bool mayThread ) const;

			/// The transferring paths, or null on the fitted path. Borrowed.
			mfem::TransferPath *transferPath;
			int extensionLineOrder;

			/// `g` on Gamma, or empty. Wrapped in a PathTraceCoefficient and
			/// added to the FLUX right hand side in prepare(), which is where a
			/// non-homogeneous datum belongs; see the long note there. IN
			/// DOUBLE, whatever real_t is: prepare() subtracts psi_c from it
			/// and rounds the remainder once (installExteriorDatum()).
			std::function<double( mfem::Vector const & )> exteriorDatumFunction;

			/// setExteriorDatum() for a datum that is already double:
			/// setExteriorCoupling()'s modal sum, which is psi on Gamma, of
			/// psi_c's size, so that rounded to real_t before psi_c is
			/// subtracted it carries real_t's rounding of the whole flux into
			/// the remainder's load (MEASUREMENTS.md M-583).
			void installExteriorDatum( std::function<double( mfem::Vector const & )> g );

			/// ( @a radius, @a z ) moved along the ray from the exterior
			/// coupling's centre onto its Gamma, in double; unchanged with no
			/// coupling. A transfer path's endpoint is on Gamma only to
			/// real_t's rounding, and the conductors' flux, unlike the modes,
			/// varies across Gamma at psi_c's own rate, so the remainder's
			/// datum reads it on Gamma (MEASUREMENTS.md M-586).
			void ontoGamma( double &radius, double &z ) const;
			std::unique_ptr<mfem::PathTraceCoefficient> exteriorDatumCoefficient;
			/// The flux equation's load, which carries the transferred exterior
			/// datum. A POINTER, and not a value, because prepare() is re-entrant
			/// on the coupled path: setExteriorCoupling() moves `a` and asks for
			/// the right hand side again, and mfem::LinearForm owns its
			/// integrators with no way to drop them. Re-adding one per prepare()
			/// while destroying the coefficient it references is a dangling read
			/// on the second Assemble() -- measured, as a segfault inside
			/// VectorBoundaryFluxLFIntegrator with nothing in the trace naming
			/// this file. Rebuilt whole instead.
			std::unique_ptr<mfem::LinearForm> fluxRhs;

			/// Face rule order for exteriorTransmissionRows(). SEPARATE from
			/// extensionLineOrder, which is a rule ALONG a path and has to match
			/// what buildForms() gave HDGExtensionIntegrator; this one is a rule
			/// ACROSS the face and is nobody else's business.
			int transmissionQuadratureOrder;

			/// FB-3's limiter contact, and whether one was given.
			bool boundaryFluxIsUnknown = false;
			bool currentIsUnknown = false;
			double targetMuZeroCurrent = 0.0;
			/// prepare(), with the option of NOT seeding the iterate from
			/// [initialguess]. The bordered loop re-prepares whenever the
			/// exterior coefficients move -- once per Gegenbauer mode to build
			/// its response columns and once per line-search trial -- and
			/// assigns the iterate from a saved state immediately afterwards,
			/// so the seeding is computed and discarded. Measured on the DIII-D
			/// machine case at Modes = 10: 49 preparations in twelve Newton
			/// steps, with the projection and the flux seeding together about
			/// 7% of the profile.
			void prepare( bool seedFromGuess );

			double xPointMeritWeightValue = 1.0;
			LineSearchMerit lineSearchMeritChoice = LineSearchMerit::Augmented;
			double currentScaleValue = 1.0;
			double plasmaCurrentValue = 0.0;
			double currentSensitivityValue =
				std::numeric_limits<double>::quiet_NaN();
			double boundaryFluxR = 0.0;
			double boundaryFluxZ = 0.0;
			double psiBoundaryValue = 0.0;

			/// setBoundaryFluxInitial(), and whether it was called. Separate
			/// from psiBoundaryValue so that the default -- seed from the last
			/// solve's answer -- survives, and so that seeding with exactly the
			/// previous answer is distinguishable from not seeding at all.
			double boundaryFluxInitialValue = 0.0;
			bool boundaryFluxInitialGiven = false;

			/// setPlasmaCurrentScaleInitial(), and whether the next solve has
			/// still to consume it.
			double currentScaleInitialValue = 1.0;
			bool currentScaleInitialGiven = false;

			/**
			 * The element holding the LOCATED magnetic axis on the iterate
			 * refreshPlasmaComponent() is about to read, or -1.
			 *
			 * **IT EXISTS BECAUSE TWO PARTS OF THIS CLASS BOTH KNOW WHERE THE
			 * AXIS IS AND HAD NO WAY TO AGREE.** PlasmaConnectivity::Component
			 * is documented as a fill "seeded at the element holding psi_ax" --
			 * the plasma is the component CONTAINING THE AXIS -- and the axis
			 * constraint locates that element every residual, with conductors
			 * excluded. The fill could not see it, so it competed its own argmax
			 * of Psi instead, which agrees only while psi_ax IS the field's
			 * maximum. A conductor breaks exactly that.
			 *
			 * Written by solve()'s axis constraint when it locates an axis and
			 * left at -1 when it falls back to the nodal maximum, so the fill
			 * can tell "here is the axis" from "there was none to be had" and
			 * use its own ladder for the second.
			 */
			int plasmaSeedElement = -1;

			/// setExtensionQuadratureOrder(). Negative is MFEM's own default.
			int extensionFaceOrder = -1;

			/// The runs below, built if they are not.
			void buildMidplaneRuns();

			/// Whether ( R, 0 ) is inside @a element, and where, by an
			/// unprojected inverse map.
			bool midplaneReference( int element, double radius,
			                        mfem::IntegrationPoint &reference ) const;

			/// Delta at ( R, 0 ) as the midplane's flux reads it, and its
			/// derivatives in the total psi there and in the total moment
			/// m = R q + grad psi_c, whose two are zero but for a
			/// meq::FieldAnisotropy: past fieldDelta()'s fold Delta is held,
			/// as the flux law holds it.
			struct MidplaneDelta
			{
				double delta = 0.0;
				double dPsi = 0.0;
				double dMomentR = 0.0;
				double dMomentZ = 0.0;
			};
			MidplaneDelta midplaneDelta( double radius, double psi, double momentR, double momentZ ) const;

			/**
			 * UNDER AN ANISOTROPY, how many equal pieces each midplane panel's
			 * Gauss-Legendre rule is taken on, so that the integral of
			 * ( r q_R + Delta dpsi_c/dR )/( 1 - Delta ) at @a state stands at
			 * round-off on any panel. That integrand is not a polynomial, so one
			 * rule's error grows with the panel's length, which is the mesh's;
			 * the pieces double until two counts agree to 8 eps of the panel's
			 * integral of the magnitude (at most 256). midplaneFieldOf() and
			 * the linearised midplaneCovector() take the same pieces, each
			 * panel's whole ones short of the radius and one rule on the part of
			 * the radius's own, so the row is still that field's derivative.
			 * One per run, all 1 without an anisotropy, where the integrand is
			 * the rule's polynomial.
			 *
			 * @param integrals  if given, every piece's integral, run by run;
			 *        empty without an anisotropy.
			 */
			std::vector<int> midplanePanelPieces( mfem::Vector const &state,
			                                      std::vector<std::vector<double>> *integrals = nullptr ) const;

			/// The rule's points on equal pieces of one run: the radii, both
			/// spaces' shape functions there, psi_c and grad psi_c. No state is
			/// in it.
			struct MidplanePoints
			{
				std::vector<double> radius;
				std::vector<double> fluxShape;      ///< point by point
				std::vector<double> potentialShape; ///< point by point
				std::vector<double> conductor;      ///< psi_c, dpsi_c/dR, dpsi_c/dz
				std::vector<int> fluxDofs;          ///< the R component's, then z's
				std::vector<int> potentialDofs;
			};
			/// The points of @a count pieces of width @a width from @a from,
			/// all in run @a run.
			void fillMidplanePoints( std::size_t run, double from, double width, int count,
			                         MidplanePoints &out ) const;
			/**
			 * EACH RUN'S POINTS ON 1, 2, 4, ... WHOLE PIECES, kept for the solve:
			 * the mesh and the conductors do not move within one, and psi_c is
			 * the dear part. midplanePanelPieces() alone fills them, a run a
			 * thread; a reader that finds a slot empty fills its own copy.
			 * Dropped with the runs, and by midplaneField().
			 */
			mutable std::vector<std::vector<MidplanePoints>> midplanePointTable;
			/// psi_c, dpsi_c/dR and dpsi_c/dz along one run as Chebyshev series
			/// in R: psi_c has no pole nearer than a conductor, so sixteen terms
			/// reach round-off on a run short beside that distance. A run where
			/// they do not has no series, and is read from the conductors.
			struct MidplaneConductorLine
			{
				static constexpr std::size_t terms = 16;
				bool given = false;
				double centre = 0.0, inverseHalf = 0.0;
				std::array<std::array<double, 3>, terms> series{};
			};
			/// Made by midplaneFieldOf() where the conductors or the runs have
			/// moved; shared with the fields it hands out.
			mutable std::shared_ptr<std::vector<MidplaneConductorLine> const> midplaneConductorLines;
			mutable std::uint64_t midplaneConductorLinesDigest = 0;
			void buildMidplaneConductorLines() const;
			/// The conductors' digest it was filled for: refilled where they moved.
			mutable std::uint64_t midplanePointConductors = 0;
			/// The slot of run @a run on @a count pieces, null where unfilled.
			MidplanePoints const *midplanePointsAt( std::size_t run, int count ) const;

			/**
			 * THE LINEARISED ROW'S SHARE OF EVERY WHOLE PANEL AT ONE STATE: what
			 * midplaneCovector() sums for each panel inside its radius, taken
			 * once however many radii are read (the bordered gauge's knots). A
			 * panel's entries are d/d q_R, d/d q_z and d/d psi_h, in
			 * MidplanePoints' order of dofs.
			 */
			struct MidplanePanelRow
			{
				std::vector<double> weights;
				double dAxis = 0.0;
				double dBoundary = 0.0;
			};
			struct MidplaneRows
			{
				std::vector<int> pieces;
				std::vector<MidplanePanelRow> panels;
			};
			/// Adds the first @a pieces pieces of @a points, each of width @a width.
			void addMidplaneRow( MidplanePoints const &points, int pieces, double width, mfem::Vector const &state,
			                     MidplanePanelRow &row ) const;
			/// Threaded over the panels. Under an anisotropy alone.
			MidplaneRows midplaneRowsOf( mfem::Vector const &state ) const;

			/// Which of run @a run's @a count equal pieces holds @a radius, and
			/// where that piece starts, at or below it.
			int midplanePieceAt( std::size_t run, int count, double radius, double &start ) const;

			/// midplaneGaugeRefreshes().
			int midplaneRefreshCount = 0;
			/// vacuumGaugeInstalls().
			int vacuumInstallCount = 0;
			/// The zero remainder vacuumMidplaneField() reads, kept because the
			/// field it hands out reads its state by reference.
			mfem::Vector midplaneVacuumState;

			/**
			 * THE ELEMENTS ALONG `z = 0`, as runs of a fine sampling by
			 * meq::PointLocator: `midplaneRunStart[ i ]` is where z = 0 enters
			 * `midplaneRunElement[ i ]`, bisected onto the face, so that each run
			 * is a panel the flux along the midplane is integrated over. Built at a solve's first
			 * reading of the midplane and kept for the solve, since the mesh does not move
			 * within one; it is what makes a point on the midplane an
			 * `O( log n )` lookup rather than the whole-mesh scan
			 * locateFieldPoint() falls back to.
			 */
			std::vector<double> midplaneRunStart;
			std::vector<int> midplaneRunElement;
			double midplaneRMin = 0.0;
			double midplaneRMax = 0.0;
			/// The last sampled radius found in the mesh: the field ends there.
			double midplaneRunEnd = 0.0;

			/// setMidplaneGaugeKnots(), setMidplaneCrossingInitial() and
			/// midplaneGaugeCrossings().
			int midplaneGaugeKnotCount = defaultMidplaneGaugeKnots;
			double midplaneGaugeLowerValue = 0.0;
			double midplaneGaugeUpperValue = 1.0;
			std::shared_ptr<Profile const> midplaneCrossingStart;
			std::vector<double> midplaneCrossingKnotsStart;
			std::vector<double> midplaneGaugeCrossingValues;

			/// setInitialState(), consumed by the next solve.
			mfem::Vector initialStateValue;
			std::vector<double> initialStateCoefficients;
			bool initialStateGiven = false;
			/// setInitialStateExact(), consumed with the state.
			bool initialStateExact = false;
			/// setInitialStateHeld(), consumed with the state.
			bool initialStateHeld = false;

			/// setLimiterConstraint().
			LimiterConstraint limiterConstraintChoice = LimiterConstraint::ExactPoint;

			/// setLimiterSurface(), and where the last solve put the contact.
			bool limiterSurfaceIsSet = false;
			int limiterAttributeValue = 0;
			bool limiterContactLocatedValue = false;
			double limiterContactRValue = 0.0;
			double limiterContactZValue = 0.0;

			/// The polygon, collected once per prepare() from the element
			/// attributes. Empty unless setLimiterSurface() was called.
			///
			/// meq::LimiterPolygonFace is a free type rather than a nested one
			/// because meq::limiterPolygonMaximum() is a free function, and it is
			/// free because the driver needs the same constraint on a field of
			/// its own before any solver has been built. See that function.
			std::vector<LimiterPolygonFace> limiterFaces;

			/// Walk the element attributes and fill limiterFaces, by
			/// meq::collectLimiterPolygon(), which is where the refusals are.
			void collectLimiterFaces();

			/// `max psi_h` over the polygon at `state`, and the border row that
			/// goes with it -- the containing element, its potential shape
			/// functions at the contact, and its dofs. Also reports where the
			/// contact is, which the driver prints and the `.nc` carries.
			///
			/// Re-run at EVERY residual and every Jacobian, unlike
			/// LimiterConstraint::ExactPoint's one-off location, because the
			/// contact moves with the solution.
			double locateLimiterContact( mfem::Vector const &state, int &element,
			                             mfem::Vector &shape,
			                             mfem::Array<int> &dofs, double &radius,
			                             double &z ) const;

			/// setXPointBoundary(): XP-3's two extra unknowns. The values are the
			/// ITERATE and not a prescription -- set to the guess by the setter
			/// and left wherever solve() finishes, so a re-solve continues.
			bool xPointIsUnknown = false;
			bool xPointLocatedValue = false;
			double xPointRValue = 0.0;
			double xPointZValue = 0.0;
			/// The point setXPointBoundary() was given; see
			/// setXPointRelocationCap().
			double xPointSeedRValue = 0.0;
			double xPointSeedZValue = 0.0;
			double xPointCapValue = 0.0;
			long xPointCapRejectionCount = 0;

			/// setFreeCurrents() and addIsofluxTarget(): IV-3's unknowns and
			/// rows. The circuit currents are the ITERATE, seeded by the setter
			/// and left wherever solve() finishes, exactly as the X-point is.
			std::shared_ptr< CoilSet > freeCoilSet;
			std::vector< FreeCircuit > freeCircuitList;
			std::vector< double > freeCircuitCurrentValues;
			std::vector< double > freeCircuitRegularisation;
			/// One target as added. A point target uses ( r1, z1 ) alone.
			enum class TargetKind
			{
				Isoflux,
				XPoint,
				CriticalPoint
			};
			struct InverseTarget
			{
				TargetKind kind = TargetKind::Isoflux;
				double r1 = 0.0;
				double z1 = 0.0;
				double r2 = 0.0;
				double z2 = 0.0;
			};
			std::vector< InverseTarget > inverseTargetList;
			std::vector< double > targetResidualValues;
			int inverseRankValue = 0;
			int inverseNullityValue = 0;
			std::vector< double > inverseSingularValueList;
			bool inverseTargetsMetValue = false;

			/// Write freeCircuitCurrentValues into freeCoilSet, member by member.
			void applyFreeCircuitCurrents();

			/**
			 * The element containing ( @a R, @a z ) and the reference
			 * coordinates there, trying @a hint first and scanning otherwise.
			 *
			 * **IT ADMITS A SMALL OVERSHOOT AND locatePotentialPoint() DOES
			 * NOT**, which is the whole reason it is a second function. A
			 * prescribed limiter contact is a point of the domain and
			 * "no element contains it" is a configuration error; XP-3's X-point
			 * is an UNKNOWN, so an iterate carrying it a rounding error outside
			 * the element that held it last is an ordinary event, and refusing
			 * there would turn a face crossing into a failed solve. The
			 * polynomial of the element it is leaving is evaluated slightly
			 * outside that element instead, which is what CriticalPoint's own
			 * `overshoot` already allows for a root of a discontinuous `q_h`.
			 *
			 * **AND THE INVERSE MAP IS THE UNPROJECTED ONE.** MFEM's default
			 * solver type is NewtonElementProject, which CLAMPS the iterate into
			 * the reference element -- so an outside point comes back as a point
			 * ON the boundary and its overshoot reads zero, which is exactly the
			 * clamped-inverse-map failure CLAUDE.md records costing this tree a
			 * whole solve path.
			 *
			 * @return false when no element is within the overshoot tolerance,
			 *         which is the X-point having left the mesh. The caller is a
			 *         line search and treats it as a rejected step.
			 */
			bool locateFieldPoint( double radius, double z, int hint, int &element,
			                       mfem::IntegrationPoint &reference ) const;

			/// setAxisConstraint(), and where the last solve put the axis.
			AxisConstraint axisConstraintChoice = AxisConstraint::LocatedAxis;
			bool axisLocatedValue = false;
			double axisRValue = 0.0;
			double axisZValue = 0.0;
			/// The element whose polynomials the located axis's label was read
			/// from, and the root's reference coordinates in it -- which may lie
			/// a little outside it, a zero of a discontinuous q_h being a root
			/// of that element's extension. -1 unless the last solve located
			/// the axis on the solve's own fields.
			int axisLabelElementValue = -1;
			mfem::IntegrationPoint axisLabelReferenceValue;

			/// setAxisFluxPoint(): AxisConstraint::PrescribedPoint's point, and
			/// whether one was named. Separate from the choice so that switching
			/// the constraint away and back keeps the point.
			bool axisFluxPointIsSet = false;
			double axisFluxR = 0.0;
			double axisFluxZ = 0.0;

			Globalisation globalisationChoice;

			/// setAxisRow(). See AxisRow for why the default drops the term.
			AxisRow axisRowChoice = AxisRow::Adaptive;

			/// setUpDownSymmetry(). Off by default, so every existing solve is
			/// bit-unchanged.
			bool upDownSymmetryWanted = false;

			/// The mirror partner of each dof about z = 0, per block, and the
			/// SIGN the mirror carries: +1 where the component is even in z and
			/// -1 where it is odd. Built once per mesh by
			/// buildMirrorMaps(), empty until then.
			///
			/// psi and psihat are EVEN. q is grad_bar( psi )/R, so q_r is even
			/// and q_z is ODD -- getting that sign wrong would project onto the
			/// ANTIsymmetric subspace, which is a different and empty problem.
			std::vector<int> fluxMirror, potentialMirror, traceMirror;
			std::vector<double> fluxMirrorSign;

			/// Fills the three maps. @throws std::logic_error naming the first
			/// dof with no partner.
			void buildMirrorMaps();

			/// x <- ( x + mirror( x ) )/2, in place, over the whole unknown.
			void projectUpDown( mfem::Vector &unknown ) const;

			/// setBorderRegularisation(). Both zero is off and bit-identical.
			double borderL2Value = 0.0;
			double borderCollinearityValue = 0.0;

			/// setTopologyRetry(). Zero is off.
			int topologyRetryValue = 0;

			/// setStallLimit(). Zero is off.
			int stallStepsValue = 0;
			/// longestCrawl().
			int longestCrawlValue = 0;
			/// linearTail().
			LinearTail linearTailValue;

			/// assemblePlasmaCurrent()'s host loop, the signed sum or, where
			/// @a absolute, the sum of each point's magnitude.
			double plasmaCurrentOnHost( mfem::Vector const &state, bool absolute ) const;

			/// setPlasmaCurrentDeterminacy(); unset is derived.
			std::optional< double > currentDeterminacyValue;
			/// setTraceSolverStatistics().
			bool traceSolverStatisticsValue = false;
			bool traceAnalysisRetainedValue = false;
			std::unique_ptr<mfem::Solver> retainedTraceSolver;
			/// setTraceRefinementCap().
			int traceRefinementCapValue = 0;
			int traceSolverReproducibleValue = 0;
			/// setTraceSolverThreads().
			int traceSolverThreadsValue = traceThreadsFromOpenMP;

			/// setBorderFolding(). On in both formats: one algorithm.
			bool borderFoldingWanted = true;

			/**
			 * WHICH LINEARISATION THE FIELD BLOCK IS ASSEMBLED WITH RIGHT NOW.
			 *
			 * A member rather than a parameter because meq::SourceIntegrator
			 * borrows a POINTER to it: the bordered solve flips it between its
			 * two phases, and the integrator sees the change without any form
			 * being rebuilt. Its address is therefore taken in buildForms() and
			 * must outlive every form this solver owns, which a member does.
			 *
			 * It is not a setting. Nothing outside solveWithNormalisation()
			 * writes it, and that function restores it however it exits -- a
			 * solver left reporting Newton rates from a Picard Jacobian is
			 * exactly the silent failure meq::FieldLinearisation's own
			 * documentation is about.
			 */
			FieldLinearisation fieldLinearisationChoice = FieldLinearisation::Newton;

			/// setCutPlasmaEdge(); borrowed by the source integrator.
			CutPlasmaEdge cutPlasmaEdgeChoice;
			/// doublyCutEvaluations() and doublyCutSeen().
			int doublyCutEvaluationCount = 0;
			std::vector< int > doublyCutSeenValue;
			/// multiArcEvaluations() and multiArcSeen().
			int multiArcEvaluationCount = 0;
			long ruleMotionReuseCount = 0;
			long ruleReuseCount = 0;
			/// The solve's sharing ended: its count read, the slots dropped.
			void finishRuleMotionSharing();
			std::vector< int > multiArcSeenValue;

			/// setLinearisationPolicy(); borrowed, null for setGlobalisation()'s.
			LinearisationPolicy *linearisationPolicyValue = nullptr;

			/// The step's linearisation, borrowed by the source integrator.
			LinearisationChoice linearisationChoiceValue;

			/// The source integrator's refusals of the cut rule, at assembly:
			/// what setCutPlasmaEdge() could not know when it was called.
			void checkCutPlasmaEdge() const;

			/**
			 * THE CUT RULE'S CERTIFICATE OF EVERY ELEMENT AT @a state, into
			 * @a certificates (inside, outside, cut, as CutClass), and the
			 * number that differ from what @a certificates held -- the decision
			 * flips a meq::LinearisationPolicy reads. Under a Device, K1 on
			 * meq::DeviceCutRoute, the certificates kept there and only the
			 * count brought back (@a certificates then only sized).
			 */
			int cutCertificates( mfem::Vector const &state, std::vector< signed char > &certificates ) const;

			/*
			 * THE EXACT CUT RULE'S DEVICE ROUTE (EDGE-NEWTON-PLAN.md section
			 * 5.3): prepared lazily for the built space, and located at each
			 * state a term is wanted at. Mutable for the plasma loops' reason:
			 * a cache of constants of the mesh and of the last state's rules,
			 * which the const border assemblies fill.
			 */
			mutable DeviceCutRoute cutRoute;
			/// The conductors' field for cutEstimatorTerms(), uploaded per call.
			mutable DeviceConductorField cutConductors;
			mutable SolverSourceHooks sourceHooks{ *this };
			mutable mfem::Vector cutRows;
			mutable mfem::Vector cutTotals;
			mutable long cutRouteEvaluations = 0;

			/// Whether the cut rule is in force under a Device with its route
			/// prepared for the built space.
			bool cutRouteReady() const;

			/// Throws, naming @a where, where the cut rule is in force under a
			/// Device: a consumer with no device route on the cut rule.
			void refuseCutOnDevice( char const *where ) const;

			/// The labels K1 certifies against at the current normalisation:
			/// psi_bnd, and beside a box psi_inner, with the throat's
			/// membership where its ends are planes (@a membership, else
			/// null) and the X-point's patch, host-classified (@a patch).
			/// False without a NormalisedSource.
			bool cutLabels( CutLabels &labels, mfem::Array< int > const *&membership,
			                std::vector< int > &patch ) const;
			/// SourceIntegrator::throatMembership() on the device, per mesh.
			mutable mfem::Array< int > cutThroat;

			/// K1 to K3 at the potential @a potential from @a start, against
			/// cutLabels().
			bool locateCut( mfem::Vector const &potential, int start ) const;

			/// K4's physics: the POD source and coils at the current labels,
			/// and the weights: a border's ( @a border ) theta_Gamma times
			/// CutPlasmaEdge::borderEdgeWeight, or the Jacobian's theta and
			/// theta_Gamma; @a scale the current column's divisor.
			CutSourcePhysics cutPhysics( bool border, double scale ) const;

			/// One cut element's share of border quantity @a quantity on the
			/// host -- integrateCutBorder() as the host loop calls it --
			/// into @a out (nd rows, then the total).
			void hostCutBorder( CutQuantity quantity, int element, mfem::Vector const &elfun, double scale,
			                    mfem::Vector &out ) const;

			/**
			 * A BORDER'S CUT ELEMENTS ON THE DEVICE, at the state cutRoute was
			 * last located at (locateCut()): their rows scattered into
			 * @a column, or their totals into @a perElement. The plasma loops
			 * left them out (DevicePlasmaLoops::exclude()).
			 */
			bool addCutBorder( CutQuantity quantity, mfem::Vector const &state, double scale, mfem::Vector *column,
			                   mfem::Vector *perElement ) const;

			/// The X-point element's split, set by the bordered loop at each
			/// X-point it locates; borrowed by the source integrator.
			XPointSplit xPointSplitValue;

			/// The safeguard and what the last bordered solve counted.
			DecisionSafeguard decisionSafeguardValue;
			bool decisionsHeldValue = false;
			int decisionFlipsValue = 0;
			int decisionHoldsValue = 0;
			int decisionReleasesValue = 0;

			/// solveContinuingInCurrent()'s stages, as they last ran.
			std::vector< ContinuationStage > continuationStagesValue;

			/// solveChoosingBranch()'s branch stage, as it last ran.
			bool branchStageRanValue = false;
			int branchStageStepsValue = 0;
			int branchStageCrawlValue = 0;
			std::vector< double > branchStageResidualsValue;
			std::vector< BorderStep > branchStageBorderStepsValue;

			/// CutPlasmaEdge::xPointLevels, or its derived default, on
			/// @a element.
			int xPointSplitLevels( int element ) const;

			/// A border assembler's reading of @a element at @a state, @a dofs
			/// its potential dofs: cutRuleAt() on the element's own potential,
			/// which it leaves in @a elfun, the rule carrying its own
			/// derivative for the borders' edge parts. False where the cut
			/// rule is not in force or certifies the element uncut. Reentrant.
			bool borderCutElement( mfem::Vector const &state, int element, mfem::Array< int > const &dofs,
			                       mfem::Vector &elfun, CutQuadrature< mfem::real_t > &rule ) const;

			/// StepRecord's stiffness at @a state: max |dF/dpsi| h_K^2 over the
			/// plasma, and max |[F]| h_K/|grad psi_h| over the cut elements'
			/// surface points.
			void stiffnessShares( mfem::Vector const &state, double &reaction, double &edge ) const;

			/**
			 * THE CONFINED SOURCE WHOSE PLASMA THE DELIVERED QUANTITIES READ:
			 * the bordered solve's normalised source, or, on the cut rule, the
			 * confined source the residual integrates with its labels fixed.
			 * Null otherwise, where those quantities have always read nothing.
			 */
			NormalisedSource const *plasmaSource() const;

			/// Whether this solve integrates the plasma edge on the cut rule,
			/// and so runs EDGE-NEWTON-PLAN.md section 3's loop
			/// (solveWithNormalisation()) whatever its borders.
			bool cutPlasmaEdgeSolve() const;

			/// setBorderedPicardTolerance().
			double borderedPicardToleranceValue = 1.0e-3;

			/// borderedPicardIterations(), borderedPicardConverged().
			int borderedPicardIterationCount = 0;
			bool borderedPicardConvergedValue = false;
			LocalSolver localSolverChoice;

			/// setExteriorConductors(), borrowed. Null unless FB-7 is in use.
			ExteriorCoilSet const *exteriorConductorSet = nullptr;

			/// setConductorField()'s conductors, borrowed. Null unless CS-2's
			/// split is in use, and null is what makes conductorPsi() zero.
			ConductorField const *conductorFieldSet = nullptr;

			/// The exterior coupling of setExteriorCoupling(), borrowed, and the
			/// coefficients it solves for. The datum function reads the vector,
			/// so the transferred boundary condition follows the iterate.
			ExteriorDtN const *exteriorCoupling;
			std::vector<double> exteriorCoefficientValues;
			/// Whether this solve() was handed setInitialState()'s iterate: its
			/// preparations after the first must apply it too. See solve().
			bool stateGivenThisSolve = false;
			/// setInitialStateExact() for this solve.
			bool stateExactThisSolve = false;
			/// setInitialStateHeld() for this solve.
			bool stateHeldThisSolve = false;

			/// Extra quadrature order for meq::SourceIntegrator; see
			/// setSourceQuadratureOrder().
			int sourceQuadratureExtra;
			/// The leg timings of the last solve; see stepProfile().
			/// MUTABLE because the legs are measured inside const members --
			/// assemblePlasmaCurrent() and the row assemblers are const and are
			/// called from the LINE SEARCH, which is where the unnamed time was.
			/// Timing at the call sites instead missed exactly those calls.
			mutable StepProfile profile;
			/// Every solve() added together; see runStepProfile().
			mutable StepProfile runProfile;
			BuildProfile buildProfileValue;
			/// solve() re-entry depth, so the run accumulator counts an
			/// outermost solve once. solveByPicardThenNewton() is the caller
			/// that makes it more than one.
			mutable int solveDepth = 0;

			AssemblyMode assemblyModeChoice;
			TraceSolver traceSolverChoice;
			int andersonDepth;
			double picardDamping;

			/// The Picard paths' whole solve: a KINSOL fixed point on the
			/// potential, optionally Anderson accelerated, each step a correction
			/// on Newton's NPC residual with the reaction left out of the
			/// Jacobian. See the .cpp for why a correction and not a solve.
			void solveByPicard();

			/// Globalisation::PicardThenNewton: stage 1 then stage 2, re-entering
			/// solve() for each so that neither stage duplicates its body.
			void solveByPicardThenNewton();

			/// The bordered Newton of setSource( NormalisedSource &, double ):
			/// the trace and psi_ax solved together. See the .cpp.
			void solveWithNormalisation();

		public:
			/**
			 * THE FIVE BORDER ASSEMBLERS ARE PUBLIC, AND FOR THE REASON
			 * conductorNormalFlux() AND exteriorTransmissionRows() ARE.
			 *
			 * They are element loops over the plasma, and they are threaded --
			 * so the property that has to be checked is that each of them
			 * returns the same numbers at one thread and at eight, entry for
			 * entry, at `0.000e+00`. That is a statement about the assembler and
			 * not about any equilibrium it happens to be used in, and a
			 * whole-solve pin can only see it by accident: a race that does not
			 * fire on this mesh at this thread count leaves the solve looking
			 * perfect. tests/convergence/BorderAssembly.cpp calls them directly
			 * for exactly that reason.
			 *
			 * Nothing else about them changes: they are const, they take the
			 * state and write an output, and they are the bordered Jacobian's
			 * own pieces rather than a diagnostic.
			 */

			/**
			 * The bordered Newton's COLUMN, `dR/ds`, assembled rather than
			 * differenced.
			 *
			 * `s` -- either normalisation -- reaches the residual through the
			 * source, so `dR/ds` is the assembly of `dF/ds` by exactly the loop
			 * meq::SourceIntegrator runs on `F`: same quadrature rule, same
			 * `-w F/R` sign, into the potential block. Under a Delta in Psi
			 * (setAnisotropy()) it reaches the flux rows too, through the flux
			 * law, and addAnisotropicLabelColumn() adds that share there by the
			 * law's own integrator. The trace rows carry neither and are left
			 * at zero.
			 *
			 * @param axis  true for `dR/d(psi_ax)`, false for `dR/d(psi_bnd)`.
			 *
			 * @return false when it cannot be done -- no normalised source, not
			 *         NonlinearOrdering::NPC, or a source that does not supply
			 *         meq::NormalisedSource::normalisationDerivatives() -- and
			 *         then the caller differences as it always did. Under the
			 *         condensation the residual is the REDUCED trace one, which
			 *         is not this assembly at all.
			 */
			bool assembleNormalisationColumn( mfem::Vector const &state,
			                                  bool axis,
			                                  mfem::Vector &out ) const;

			/**
			 * psi( R, 0 ) AS A COVECTOR ON THE WHOLE STATE, midplaneFieldOf()'s
			 * own sum written out: the anchor's potential shape functions, then
			 * every panel's Gauss-Legendre weights times r against the flux
			 * block's R component -- MixedSystemForm's -q undone -- up to @a radius.
			 * psi_c( R, 0 ) is not in it; the field adds it exactly. The
			 * bordered gauge's rows. Indices are into the state, and an index
			 * appears once.
			 *
			 * @return false where ( R, 0 ) is not on the midplane's runs, which
			 *         a solve that reads the midplane builds.
			 */
			bool midplaneCovector( double radius, std::vector<int> &dofs,
			                       std::vector<double> &weights ) const;

			/**
			 * THE SAME ROW LINEARISED AT @a state, AS THE BORDERED GAUGE READS
			 * IT UNDER setAnisotropy(). midplaneFieldOf() then divides 1 - Delta
			 * out of q, integrating ( r q_R + Delta dpsi_c/dR )/( 1 - Delta ),
			 * and Delta reads psi_h + psi_c at each rule point and, under
			 * Argument::NormalisedFlux, both labels through Psi: so the row is
			 * no longer linear in the state, and its exact derivative carries,
			 * at every rule point,
			 *
			 *     d/d q_R    = r/( 1 - Delta ),
			 *     d/d psi_h  = ( r q_R + dpsi_c/dR )/( 1 - Delta )^2 dDelta/dpsi,
			 *
			 * and the labels' sums the same slope times dDelta/dpsi_ax =
			 * -dDelta/dpsi Psi and dDelta/dpsi_bnd = dDelta/dpsi ( Psi - 1 ),
			 * all in closed form from Anisotropy::dDeltaDPsi(), at the labels
			 * the source holds. Indices appear once.
			 *
			 * A meq::FieldAnisotropy's Delta reads the total moment
			 * m = r q + grad psi_c as well, both components, |q| = |m|/r: the
			 * row gains ( r q_R + dpsi_c/dR )/( 1 - Delta )^2 dDelta/dm . dm at
			 * each point, so it reads the flux's z component too.
			 *
			 * Without an anisotropy it is midplaneCovector( radius, dofs,
			 * weights ), bit for bit, and both label derivatives are zero.
			 *
			 * Reentrant.
			 *
			 * @param dAxis, dBoundary  d psi( R, 0 )/d psi_ax and d psi_bnd.
			 * @param known  midplaneRowsOf( state ), from a caller taking
			 *        several rows of one state; found here if null.
			 */
			bool midplaneCovector( double radius, mfem::Vector const &state, std::vector<int> &dofs,
			                       std::vector<double> &weights, double &dAxis, double &dBoundary,
			                       MidplaneRows const *known = nullptr ) const;

			/// The field along `z = 0` of @a state, which it reads by reference:
			/// what the knots start from and midplaneField() hands out, and
			/// what the bordered gauge's rows are read off. Like
			/// midplaneCovector(), on the runs a solve that reads the midplane
			/// builds. Under an anisotropy the field divides 1 - Delta out of
			/// q, so that it is the flux's (see the definition); the vacuum's
			/// zero remainder is read with @a divideOutAnisotropy false.
			MidplaneField midplaneFieldOf( mfem::Vector const &state,
			                               bool divideOutAnisotropy = true ) const;

			/**
			 * THE BORDERED GAUGE'S COLUMNS, dR/dR_0k for every knot, into the
			 * potential block as assembleNormalisationColumn() puts dR/ds:
			 * -w ( dF/dR_0k )/R against the shape functions, by
			 * SourceIntegrator's rule, at the normalisation and table in force.
			 *
			 * @return false if the source's crossingDerivatives() refuses.
			 */
			bool assembleGaugeColumns( mfem::Vector const &state,
			                           CardinalSpline const &basis,
			                           std::vector<double> const &crossings,
			                           std::vector<mfem::Vector> &out ) const;

			/**
			 * THE DOMAIN TERM's share of the columns of quantities p_j that F
			 * reads at fixed psi, added to @a out: -w ( dF/dp_j )/R against
			 * the potential shape functions, by meq::SourceIntegrator's rule
			 * and conductor shift, on the elements the plasma reaches. The
			 * scatter is into each element's own potential dofs, disjoint
			 * across elements, so threaded it is bit-identical to serial.
			 *
			 * @param derivative  dF/dp_j at fixed ( R, z, psi ), psi the total
			 *                    flux, into its last argument's @a count
			 *                    entries. CALLED FROM THE THREADS of the
			 *                    element loop, so it must be reentrant. False
			 *                    refuses.
			 * @param along       when given, each point's dF/dp_j is multiplied
			 *                    by this state's psi there: a directional
			 *                    derivative, dF/dpsi along a field.
			 *
			 * @return false if @a derivative refused.
			 */
			/**
			 * HOW A CONSUMER OF addSourceColumns() READS AN ELEMENT THE CUT
			 * RULE CERTIFIES CUT (EDGE-NEWTON-PLAN.md section 5.1: every
			 * consumer that integrates over the plasma reads the residual's
			 * rule, or it integrates a different plasma). @a inside at the
			 * inside rule's points, ungated, as the derivative's signature;
			 * @a outside at the outside rule's, with no psi, as
			 * NormalisedSource::fOutsidePlasma(); and with @a edge the edge
			 * term J^Gamma applied to the direction (count 1, a direction
			 * given), which the slope of the source carries.
			 */
			struct CutReading
			{
				std::function<bool( double, double, double, double * )> inside;
				std::function<bool( double, double, double * )> outside;
				bool edge = false;
			};

			/// @param cut  how an element the cut rule certifies cut is read.
			///             Null where the cut rule is in force is refused: a
			///             consumer that reads the fixed rule there integrates a
			///             different plasma from the residual.
			bool addSourceColumns( mfem::Vector const &state, std::size_t count,
			                       std::function<bool( double, double, double, double * )> const &derivative,
			                       std::vector<mfem::Vector *> const &out,
			                       mfem::Vector const *along = nullptr,
			                       CutReading const *cut = nullptr ) const;

			/// What applyTableDerivative() and its transpose refuse, in one
			/// place.
			void requireTableDerivative( char const *caller ) const;

			/// dR/dT's columns along @a directions added to @a columns: the
			/// domain term, the cut rule's inside reading, and a following
			/// tau's face term (applyTableDerivative()'s body, which the
			/// transpose takes by columns where either applies).
			/// @return false where the source refused.
			bool addTableColumns( mfem::Vector const &state, std::vector<SplineProfile const *> const &tables,
			                      std::vector<std::size_t> const &offsets,
			                      std::vector<std::vector<double>> const &directions,
			                      std::vector<mfem::Vector *> const &columns ) const;

			/// linearise()'s held state; defined in the .cpp. Shared so the
			/// incomplete type can sit in the header.
			struct RetainedLinearisation;
			std::shared_ptr<RetainedLinearisation> retained;

			// ---- MC-7's content rows, route A (GradShafranovContent.cpp) ----

			/// One point of the content moments' rule: its element, place,
			/// flux, area element's weight ( w |J| ) and reference
			/// coordinates, gated by the support where it is read.
			struct PlasmaPoint
			{
				int element = -1;
				double radius = 0.0;
				double z = 0.0;
				double psi = 0.0;
				double weight = 0.0;
				double xi = 0.0;
				double eta = 0.0;
				/// The polynomial in Psi it reads (ContentSystem::Piece).
				ContentSystem::Piece piece;
				/// The band's knot interval its part is counted in
				/// (MomentRule::intervalOrders), and whether the part was cut
				/// on a knot's level set: what selectMomentOrders() sums by.
				int interval = 0;
				bool cutPart = false;
			};

			/// One moment's integrand at a point, per unit of the point's
			/// weight, and its partials at fixed psi and at fixed R.
			struct MomentTerm
			{
				std::size_t moment = 0;
				double value = 0.0;
				double dRadius = 0.0;
				double dPsi = 0.0;
			};

			/**
			 * THE CUT PARTS' MOTION, momentPoints()' optional output: a cut
			 * part's points and weights move with Psi_h's polynomial on the
			 * part and with the knot's flux, and the moments' exact Jacobian
			 * carries that motion (meq::CutQuadrature's motion records).
			 * @a integrand appends, after clearing, the moments with a share at
			 * ( R, z, psi ) on the point's piece (PlasmaPoint::piece), gated; their derivatives in the state are added
			 * into @a rows (one a moment, the state's size) at potentialStart +
			 * the element's dofs, and in the labels into @a axis and
			 * @a boundary (moments long, summed in element order).
			 */
			struct MomentMotion
			{
				std::function<void( double, double, double, ContentSystem::Piece, std::vector<MomentTerm> & )> integrand;
				std::vector<mfem::real_t *> rows;
				int potentialStart = 0;
				std::vector<double> axis;
				std::vector<double> boundary;
			};

			/// The content moments' points at @a state, in element order:
			/// every plasma element, the labels' cut elements included, cut
			/// until each part holds at most one of the fit's knots, a part
			/// with none on the moments' base rule and a part with one on
			/// meq::CutRule's on that knot's level set; with @a motion, the
			/// cut parts' motion too, and the parts' own where they follow
			/// the state and the labels (a strip's corners, and every part
			/// cut from a strip). A part wholly off the band is dropped,
			/// or with @a wholeSupport off the support's range, so that the
			/// points also tile the plasma the label extension puts past the
			/// labels. Host only, threaded over elements.
			/// The moments' rule's two choices: the base rule's order on a
			/// part (zero takes the derived one) and how many of the fit's
			/// knots a part may hold before it is split.
			struct MomentRule
			{
				int order = 0;
				/**
				 * THE ORDER ON EACH OF THE BAND'S KNOT INTERVALS, at least:
				 * entry j for [ knot j, knot j + 1 ] in psi_N, 0 the inner
				 * label's. A part takes the entry of the interval holding its
				 * least psi_N (its greatest Psi), so the intervals partition
				 * the parts; the base order where the entry is lower, or the
				 * vector shorter. Empty: the base order everywhere. Set by
				 * selectMomentOrders(), never by hand.
				 */
				std::vector<int> intervalOrders;
				int knotsPerPart = 1;
				bool cut = true;
				int cutDepth = 0;
				/**
				 * THE ELEMENT-AND-CROSSING FORM: a part holding up to
				 * knotsPerPart knots is read as one piece of the fit,
				 * extended over the whole part on the base rule, plus, for
				 * each knot it holds, the jump there, extended, on the cut
				 * rule's one side of that knot's level set: f = P_s + sum_i
				 * H( +-( Psi - y_i ) ) ( +-D_i ). Work is one base rule a part
				 * and one cut side a crossing.
				 */
				bool jumps = false;
				/// The cut parts' interface order (0: the chord) and R5
				/// tolerance (0: none), in every form.
				int interfaceOrder = 0;
				double interfaceTolerance = 0.0;
				/**
				 * BISECTION ACROSS THE LEVEL LINES: a part holding more knots
				 * than knotsPerPart is halved through the midpoint of its edge
				 * with the greatest change in Psi, not split four ways, so
				 * that the parts follow the knots across the element and not
				 * along it: about one part a knot, not the knots squared.
				 */
				bool bisect = false;
				/**
				 * STRIPS BETWEEN THE KNOTS: a part holding more knots than
				 * knotsPerPart is cut, by lines of its corners' linear
				 * interpolant of Psi placed midway between consecutive knots,
				 * into strips that each hold one knot where Psi is nearly
				 * linear on it: one unit an ( element, knot ). The strips'
				 * edges lie between the knots, where the integrand is smooth,
				 * and each strip's knot is placed by the cut rule, as a cut
				 * leaf's is; a strip still holding two goes on as the rule
				 * says (bisect or split), or is cut in strips again, by its
				 * own corners' interpolant, while its depth is below strips.
				 * Zero: no strips; 1: the element alone.
				 */
				int strips = 0;
			};

			/// The rule [accuracy] Target @a target asks: strips between the
			/// knots (bisect, strips 1), contentMomentOrderFor() and
			/// contentMomentInterfaceOrderFor() (MEASUREMENTS.md M-664).
			static MomentRule derivedMomentRule( double target );
			/// [discretisation] ContentMomentOrder, ContentMomentInterfaceOrder
			/// and ContentMomentForm: the derived rule's base order and
			/// interface order replaced where given (empty: derived from the
			/// target), and the quadtree in place of the strips.
			void setContentMomentRule( std::optional<int> order, std::optional<int> interfaceOrder, bool quadtree )
			{
				contentMomentOrderChoice = order;
				contentMomentInterfaceChoice = interfaceOrder;
				contentMomentQuadtreeChoice = quadtree;
			}

			void momentPoints( mfem::Vector const &state, std::vector<PlasmaPoint> &out,
			                   MomentMotion *motion = nullptr, MomentRule const *rule = nullptr,
			                   bool wholeSupport = false ) const;
			/// The rule momentPoints() lays where none is given: the derived
			/// rule with [discretisation]'s choices in place.
			MomentRule shippedMomentRule() const;

			/// The content source the system is for, or null without one.
			/// @throws std::logic_error for a system beside another source.
			ContentSource *contentSource() const;

			/// What content rows refuse, in one place.
			void requireContentRows( char const *caller ) const;

			/// The volume's moments at @a state (ContentSystem's layout); with
			/// @a unit at e^A = 1, read without the source.
			std::vector<double> assembleContentMoments( mfem::Vector const &state, bool unit ) const;
			/// The same on @a points, momentPoints()' at the state.
			std::vector<double> contentMomentsOn( std::vector<PlasmaPoint> const &points, bool unit ) const;
			/// The unknowns as the source's profiles.
			void installContentUnknowns( std::vector<double> const &unknowns );
			/// The seed: the rows at e^A = 1, block by block.
			void seedContent( mfem::Vector const &state );
			/// The unknowns installed and the rows evaluated at @a state;
			/// nothing while contentHold.
			void refreshContent( mfem::Vector const &state );

			/// A Newton step's content pieces (section 8.5.4): the bordered
			///   [ J  C ] [ y ]   [ r   ]
			///   [ B  A ] [ n ] = [ r_N ]
			/// by the Schur complement A - B J^-1 C, and for the held
			/// linearisation the unknowns eliminated, J + C V^T, V^T = -A^-1 B,
			/// by Woodbury.
			struct ContentStep
			{
				std::size_t size = 0;
				/// Each block's first unknown: the ions', then omega's.
				std::vector<std::size_t> offset;
				std::vector<mfem::Vector> columns;   ///< C
				std::vector<mfem::Vector> rows;      ///< B
				/// B on its support: the entries where any row is not zero,
				/// ascending, and the rows there, row major. Every
				/// contraction of B with a vector of the state's length is
				/// taken here (rowTable()), bit for bit the dense one's.
				std::vector<int> rowSupport;
				std::vector<double> rowValues;
				std::vector<mfem::Vector> solved;    ///< J^-1 C
				std::vector<double> againstAxis;
				std::vector<double> againstBoundary;
				std::vector<std::vector<double>> againstKnot;
				/// A, size x size, and its LU.
				std::vector<double> fullMatrix, aLu;
				std::vector<std::size_t> aPivot;
				/// d( rows )/d( moments ), size x moments: what a table moves
				/// the rows by.
				std::vector<double> rowsOfMoments;
				/// The electrons' moments' chain, as rows, the borders and A
				/// are the rows': d E/dx (one vector a basis function), its
				/// borders, d E/du ( blockSize x size, the moments' motion in u
				/// included) and d E/d( moments ) ( blockSize x moments ).
				std::vector<mfem::Vector> electronRows;
				std::vector<double> electronAxis, electronBoundary;
				std::vector<std::vector<double>> electronKnot;
				std::vector<double> electronOfUnknowns, electronOfMoments;
				/// Woodbury's S = I + V^T Y.
				std::vector<double> lu;
				std::vector<std::size_t> pivot;
				/// The Schur complement's LU.
				std::vector<double> small;
				std::vector<std::size_t> smallPivot;
				/// Where the step was made: the state, the labels, the gauge's
				/// crossings and the unknowns (contentStepAt()'s key).
				mfem::Vector at;
				double axis = 0.0, boundary = 0.0;
				std::vector<double> crossings, unknowns;
			};
			void prepareContentStep( mfem::Vector const &state, CardinalSpline const *gaugeBasis,
			                         std::vector<double> const &gaugeR, ContentStep &step );
			std::vector<double> contentVt( ContentStep const &step, mfem::Vector const &z ) const;
			/// The content step at @a state, the rows refreshed there: the held
			/// linearisation's where it is at @a state, else assembled.
			std::shared_ptr<ContentStep const> contentStepAt( mfem::Vector const &state );
			/// d( rows )/dp along @a direction at fixed state and unknowns.
			std::vector<double> contentInputRows( mfem::Vector const &state, ContentStep const &step,
			                                      ContentDirection const &direction );
			/// The moments' motion along the tables of @a direction at fixed
			/// state and unknowns, moments() long; empty where no table moves.
			std::vector<double> contentTableMoments( mfem::Vector const &state, ContentDirection const &direction );
			/// du along @a direction at fixed state: -A^-1 d( rows )/dp.
			std::vector<double> contentParameterChain( mfem::Vector const &state, ContentStep const &step,
			                                           ContentDirection const &direction );
			/// The unknowns' columns' face term under a following tau.
			std::function<bool( double, double, double, double * )> contentFaceColumns(
				std::vector<std::size_t> const &offset ) const;
			std::vector<double> contentChain( ContentStep const &step, std::vector<double> const &dRows ) const;
			void factorContentStep( ContentStep &step ) const;
			/// z <- ( J + C V^T )^-1 J z, plus Y S^-1 @a chain where given.
			void correctWithContent( ContentStep const &step, mfem::Vector &z,
			                         std::vector<double> const *chain = nullptr ) const;
			/// A dense row-major LU with partial pivoting, and its solve.
			static void luFactorDense( std::vector<double> &a, std::size_t n, std::vector<std::size_t> &pivot );
			static std::vector<double> luSolveDense( std::vector<double> const &lu,
			                                         std::vector<std::size_t> const &pivot,
			                                         std::vector<double> const &b );
			/// The Schur complement's LU, from the solved columns.
			void factorBorderedStep( ContentStep &step );
			/// The bordered solve of a back-solve z0 = J^-1 c with the rows'
			/// right-hand side @a g: z <- y, @a n the unknowns' part.
			void correctBordered( ContentStep const &step, mfem::Vector &z, std::vector<double> const &g,
			                      std::vector<double> &n ) const;
			/// The same for every back-solve of a step at once: @a z[ m ]
			/// with @a g[ m ] (null: no right-hand side), @a n[ m ] its
			/// unknowns' part. Each z[ m ] is the bits correctBordered()
			/// gives it; the rows and the solved columns are read once for
			/// all of them rather than once each.
			void correctBordered( ContentStep const &step, std::vector<mfem::Vector *> const &z,
			                      std::vector<std::vector<double> const *> const &g,
			                      std::vector<std::vector<double> *> const &n ) const;

			/// The rows at the last refresh, less b, and relative to each
			/// block's max |b|: the merit's share once scaled by
			/// contentMeritWeight.
			std::vector<double> contentRowResidual;
			std::vector<double> contentConstraintValue;
			/// The cold merit's scale on the relative rows: set once the cold
			/// reference is, zero before.
			double contentMeritWeight = 0.0;

			std::shared_ptr<ContentSystem const> contentSystemValue;
			/// Held while a differenced border column evaluates residuals: the
			/// column is then dR/dp at fixed unknowns, and their chain is added after.
			bool contentHold = false;
			/// contentHold for a scope.
			struct ContentHoldGuard
			{
				explicit ContentHoldGuard( bool &flag ) : held( flag ), saved( flag ) { held = true; }
				~ContentHoldGuard() { held = saved; }
				ContentHoldGuard( ContentHoldGuard const & ) = delete;
				ContentHoldGuard &operator=( ContentHoldGuard const & ) = delete;
				bool &held;
				bool saved;
			};
			/// Mutable for momentPoints()' clocks alone (ContentState's
			/// pointBuilds and motionBuilds), which a const read takes.
			mutable ContentState contentStateValue;
			/// The unknowns in force, ContentSystem::size().
			std::vector<double> contentEntries;
			/// The last step contentStepAt() made, which it serves again at the
			/// same point.
			std::shared_ptr<ContentStep const> lastContentStep;
			/// setContentChord()'s rule, and the step it holds with its uses
			/// so far (CONTENT-CHORD-PLAN.md).
			double contentChordThetaValue = 0.0;
			int contentChordUsesValue = 0;
			std::shared_ptr<ContentStep const> heldContentStep;
			int heldContentStepUses = 0;

			/// MomentReuse's: the open scopes, and the last state's points and
			/// moments with the key they were built at.
			struct MomentCache
			{
				bool valid = false;
				bool unit = false;
				mfem::Vector at;
				double axis = 0.0, boundary = 0.0;
				std::vector<double> crossings, unknowns;
				ConductorField const *conductors = nullptr;
				std::uint64_t conductorDigest = 0;
				std::vector<double> moments;
			};
			mutable int momentReuseDepth = 0;
			mutable MomentCache momentCache;
			mutable long momentPointBuildCount = 0;
			/// Whether @a state and the rest of the key are the cache's.
			bool momentCacheHolds( mfem::Vector const &state, bool unit ) const;
			/// The key at @a state, stored with @a moments.
			void momentCacheStore( mfem::Vector const &state, bool unit, std::vector<double> const &moments ) const;

			/**
			 * THE LAST SHIPPED-RULE POINTS, HELD ACROSS SOLVES: the points
			 * momentPoints() laid without the motion on the shipped rule, and,
			 * as values, everything they read -- the potential block, the
			 * labels, the conductors (presence, digest and the cut rule's
			 * interpolant), the fit's and the band's knots, the rule, the
			 * plasma elements, the space's size, degree and collection and the
			 * mesh (meshDigest()) -- to the bit. Unlike MomentCache it reads
			 * neither the unknowns nor the source, so it outlives a
			 * MomentReuse, and a resolve's solver adopts its donor's
			 * (adoptMomentPoints()): a solve that starts where the last one
			 * ended, as MaNTA's next step does, lays nothing at its first
			 * residual.
			 */
			struct HeldMomentPoints
			{
				mfem::Vector potential;
				double axis = 0.0, boundary = 0.0;
				bool conductors = false;
				std::uint64_t conductorDigest = 0;
				std::vector<double> interpolant;
				std::vector<double> fitKnots, bandKnots;
				MomentRule rule;
				int spaceSize = 0, degree = 0;
				std::string collection;
				std::vector<char> inPlasma;
				std::uint64_t meshDigest = 0;
				std::vector<PlasmaPoint> points;
			};
			mutable std::shared_ptr<HeldMomentPoints const> heldMomentPoints;
			std::shared_ptr<MomentOrderSelection const> momentOrderSelectionValue;
			/// The floor and the top of the moments' order (MomentOrderSelection),
			/// and whether the selection this solver holds is for the band's
			/// knots now (its mesh is checked where it is adopted).
			std::pair<int, int> momentOrderRange() const;
			bool momentOrderSelectionHolds() const;
			/// The shipped rule's points at @a state, without the motion: the
			/// held set where its key is @a state's, laid and held otherwise.
			std::vector<PlasmaPoint> const &shippedMomentPoints( mfem::Vector const &state ) const;

			/// psi_c at the points, element by element: ( xi, eta, psi_c ),
			/// sorted by ( xi, eta ) after each visit.
			struct ConductorPointEntry
			{
				double xi, eta, psi;
			};
			mutable std::vector<std::vector<ConductorPointEntry>> conductorPointCache;
			mutable ConductorField const *conductorPointField = nullptr;
			mutable std::uint64_t conductorPointDigest = 0;
			mutable ConductorPointCacheStats conductorPointStats;

			/// Bumped by everything that overwrites the hybridization's local
			/// blocks; a linearisation records it and is stale once it moves.
			std::uint64_t hybridizationGeneration = 0;

			/// J^{-1} b on the held factorisation, essential rows zero.
			void retainedBackSolve( mfem::Vector const &b, mfem::Vector &y ) const;

			/// The bordered Schur solve on the held factorisation, once, with
			/// no refinement: solveLinearised()'s pass.
			void solveLinearisedOnce( mfem::Vector const &b, std::vector<double> const &g,
			                          mfem::Vector &dx, std::vector<double> &ds ) const;

			/// J @a t at the held state, APPLIED -- the residual's affine part
			/// differenced and the source's dF/dpsi along @a t, and beside a
			/// reaction-following tau its face term's derivative
			/// (addReactionFaceExcess()) -- and not through the factors: what
			/// refinement corrects against.
			void applyRetainedJacobian( mfem::Vector const &t, mfem::Vector &out ) const;

			/// Newton's operator as a step builds it: the device integrand's
			/// where makeDeviceNPCOperator() takes the source, MFEM's
			/// otherwise. @a flags must outlive it.
			std::unique_ptr<mfem::MixedSystemNPCOperator> newtonOperator( std::vector<int> &flags );

			/// @a out = the source term S( @a state ) (SourceValue) or
			/// S'( @a state ) @a along (SourceSlope), state-sized: the plasma
			/// loops' kernel where the retained route allows, addSourceColumns()
			/// otherwise.
			void sourceTerm( PlasmaQuantity quantity, mfem::Vector const &state,
			                 mfem::Vector const *along, mfem::Vector &out ) const;

			/// The held essential trace rows of @a v set to zero, where @a v is.
			void zeroEssentialRows( mfem::Vector &v ) const;

			bool linearisedDeviceAllowed = true;
			mutable long linearisedDeviceCount = 0;
			int linearisedPassesValue = 0;

			/**
			 * UNDER setTauFollowsReaction(), THE FACE TERM's share of the
			 * columns of border unknowns p_j that F reads, added to @a out:
			 * tau reads dF/dpsi, which moves with every such p_j.
			 * HDGDiffusionIntegrator's face sum with d tau/d p_j in tau's
			 * place, on the faces the potential form integrates.
			 *
			 * @param derivative  d( dF/dpsi )/dp_j at fixed ( R, z, psi ), psi
			 *                    the total flux, into its last argument's
			 *                    @a count entries: the psi-derivative of the
			 *                    integrand the domain column reads, exact from
			 *                    the source (Source::tableDerivativesOfDFdPsi()
			 *                    and its kin). False refuses.
			 *
			 * @return false if @a derivative refused.
			 */
			bool addReactionFaceColumns( mfem::Vector const &state, std::size_t count,
			                             std::function<bool( double, double, double, double * )> const &derivative,
			                             std::vector<mfem::Vector *> const &out ) const;

			/**
			 * UNDER setTauFollowsReaction(), THE FACE TERM LESS ITS FLOOR,
			 * N( x ) = sum |J_f| w ( tau - tau_b )( u - uhat ) against the
			 * side's phi_i and the face's mu_i, added to @a out -- or, with
			 * @a along = t, N'( x ) t, d tau/d psi from EvalGrad(). tau_b is
			 * state independent, so the residual less the source and N is
			 * affine: applyRetainedJacobian()'s premise. HDGDiffusionIntegrator::
			 * AssembleHDGFaceVector()'s rule and weight; essential rows are
			 * the caller's.
			 */
			void addReactionFaceExcess( mfem::Vector const &state, mfem::Vector const *along,
			                            mfem::Vector &out ) const;

			/// addReactionFaceColumns() for the gauge's knots.
			bool addReactionFaceGaugeColumns( mfem::Vector const &state,
			                                  CardinalSpline const &basis,
			                                  std::vector<double> const &crossings,
			                                  std::vector<mfem::Vector> &out ) const;

			/// `int F_plasma/R` over the domain at @a state, i.e. `mu0 I_p`.
			double assemblePlasmaCurrent( mfem::Vector const &state ) const;

			/// `int |F_plasma|/R` at @a state on the same rule: the plasma term's
			/// absolute current, the scale against which a delivered current
			/// is told from zero (setPlasmaCurrentDeterminacy()). Host only.
			double plasmaCurrentMagnitude( mfem::Vector const &state ) const;

			/// The current constraint's COLUMN, `dR/d(scale)`. `F` is linear in
			/// the scale, so this is the residual's own source term divided by
			/// it -- assembled by the same loop, with the same sign.
			void assembleCurrentColumn( mfem::Vector const &state,
			                            mfem::Vector &out ) const;

			/// Its ROW, `d( int F/R )/dx`: the plasma's own `dF/dpsi` integrated
			/// against the potential shape functions. A covector on the
			/// potential block and zero everywhere else.
			///
			/// @a support, when given, receives the potential dofs the loop
			/// wrote -- sorted ascending and free of duplicates, which is what
			/// meq::CompressedRows takes. As in exteriorTransmissionRows() it is
			/// CHECKED against the assembled row before returning, so a support
			/// that has fallen out of step with the scatter throws rather than
			/// silently shortening a dot product.
			void assembleCurrentRow( mfem::Vector const &state,
			                         mfem::Vector &out,
			                         std::vector<int> *support = nullptr ) const;

			/// AND ITS OFF-DIAGONAL CORNER ENTRIES, which are not zero and whose
			/// absence costs the quadratic rate rather than the answer.
			/// `int F/R` depends on `psi_ax` and `psi_bnd` EXPLICITLY, through
			/// the normalisation the profiles are evaluated at, so the current
			/// row of the corner block has entries against both of them.
			void assembleCurrentNormalisationCorner( mfem::Vector const &state,
			                                         double &againstAxis,
			                                         double &againstBoundary ) const;

		private:
			/// psi_h recovered from @a trace at normalisation @a psiAxisIn, and
			/// its largest nodal value -- which is the discrete psi_ax. Writes
			/// recoveryScratch and leaves the source's normalisation at
			/// @a psiAxisIn.
			///
			/// @param element  if not null, receives the element that attained it.
			/// @param dof      if not null, receives the potential dof that did.
			double recoverPeak( mfem::Vector const &trace, double psiAxisIn,
			                    double psiBoundaryIn,
			                    int *element = nullptr, int *dof = nullptr );

			/// The trace dofs of the faces of @a element: the only trace dofs the
			/// recovered potential on that element can depend on, and therefore
			/// the support of d( max psi_h )/dlambda. Measured rather than
			/// assumed -- see theAxisSensitivityIsLocalToItsElement.
			void traceDofsOfElement( int element, mfem::Array<int> &dofs ) const;

			/// Scratch for a trial recovery, so that a finite difference does not
			/// disturb the solution blocks the caller is going to read.
			mfem::BlockVector recoveryScratch;

			/// setPlasmaConnectivity(). Component by default: a connected
			/// plasma is what a confined source MEANS, and the pointwise test is
			/// kept as the control. Inert unless the source is confined.
			PlasmaConnectivity connectivityChoice = PlasmaConnectivity::Component;

			/// The fill. Unfilled -- so holds() is the constant true -- unless a
			/// confined one-sided source and PlasmaConnectivity::Component ask
			/// for it; plasmaComponentWanted() is that test.
			PlasmaComponent plasmaComponentMask;
			std::vector< int > plasmaExclusionAttributeList;

			/// Rebuild plasmaComponentMask's exclusion from
			/// plasmaExclusionAttributeList and the mesh. Idempotent, and a
			/// no-op when nothing was excluded.
			void refreshPlasmaExclusion();

			/// The element adjacency, built once per mesh and reused: it is
			/// geometry, and refreshPlasmaComponent() runs once per residual.
			bool plasmaAdjacencyBuilt = false;

			/// Whether the confined source needs a fill at all.
			bool plasmaComponentWanted() const;

			/// The element adjacency of the solve mesh, as CSR, into
			/// plasmaComponentMask. Idempotent.
			void buildPlasmaAdjacency();

			/// Re-form the reduced system from whatever the solution blocks hold,
			/// which is how the element-local non-linear solves are given a fresh
			/// starting point: MixedSystemHybridization captures one at
			/// FormLinearSystem() time and keeps it. See solveWithNormalisation().
			void formSystem();

			double newtonRelativeTolerance;
			double newtonAbsoluteTolerance;
			int newtonMaxIterations;
			int newtonIterationCount;
			/// newtonTarget(), newtonStoppedAtRoundOff().
			double newtonTargetValue = 0.0;
			bool newtonStoppedAtRoundOffValue = false;
			/// Stage 1's count under Globalisation::PicardThenNewton, zero elsewhere.
			int picardIterationCount = 0;
			long symbolicFactorisationCount = 0;
			long numericFactorisationCount = 0;
			std::vector<double> newtonResidualHistory;
			std::vector<BorderStep> borderStepHistory;
			/// setDirectionCheck().
			std::vector< double > directionCheckDampings;
			/// The Picard iterate that seeds stage 2. It must be a COPY: the
			/// GridFunction overload of setInitialGuess() keeps a coefficient that
			/// only references its argument, and stage 2 overwrites potentialGf.
			std::unique_ptr<mfem::GridFunction> picardSeed;

			/// Every boundary attribute, marked. See the class comment. This is
			/// what the essential trace condition is imposed on, on both paths:
			/// on Gamma_h it pins dofs nothing references, on a fitted attribute
			/// it imposes g_D.
			mfem::Array<int> dirichletMarker;

			/// The attributes of Gamma_h, and its complement in dirichletMarker.
			/// Empty and equal to dirichletMarker respectively until
			/// setExtension() is called.
			mfem::Array<int> gammaHMarker;
			mfem::Array<int> fittedMarker;

			/// Empty, and a member rather than a local so that it outlives the
			/// MixedSystemHybridization that was handed a reference to it. A discontinuous
			/// flux space has no essential flux dofs -- the Dirichlet condition on
			/// psi is carried entirely by the trace.
			mfem::Array<int> essentialFluxTdofs;

			/// Four entries: flux, potential, trace, end. MixedSystemForm::GetOffsets()
			/// gives only the first three -- it does not know about the trace space
			/// until hybridization is enabled, and never grows to include it. The
			/// miniapp spells this MixedSystemOperator::ConstructOffsets(), which lives
			/// in miniapps/hdg/mixed_system_op.hpp and is not part of libmfem.
			mfem::Array<int> blockOffsets;

			mfem::BlockVector solution;
			mfem::BlockVector rhs;

			/// Two-block views -- flux and potential only -- over the first two
			/// blocks of solution and rhs. MixedSystemForm's own offsets stop at the
			/// potential, and BlockVector::operator= checks the block count, so
			/// handing it the three-block vector aborts inside ReduceRHS() on the
			/// semi-linear path ("Number of Blocks don't match"). The linear path
			/// survived it only because the corresponding checks there are
			/// MFEM_ASSERTs, which are dead in this build -- gated on
			/// MFEM_DEBUG, which the installed MFEM sets to NO, and NOT on
			/// NDEBUG, so building MEQ itself in Debug does not revive them.
			/// miniapps/hdg's
			/// MixedSystemOperator::ImplicitSolve() takes the same view for the same
			/// reason.
			mfem::BlockVector darcySolution;
			mfem::BlockVector darcyRhs;

			/// Aliases into solution. darcyFlux holds -q, see the file comment.
			mfem::GridFunction darcyFlux;
			mfem::GridFunction potentialGf;
			mfem::GridFunction traceGf;

			/// A copy of darcyFlux with the sign corrected, filled by solve().
			mfem::GridFunction fluxGf;

			/// The post-processed quantities, filled by postProcess(). Each owns
			/// the collection and space MixedSystemForm::Reconstruct() builds for it on
			/// first use -- RT_k for the total flux, and the primary collections
			/// cloned at k+1 for the rest -- which is why they are default
			/// constructed here and not given a space.
			mfem::GridFunction totalFluxGf;
			mfem::GridFunction enrichedFluxGf;
			mfem::GridFunction postProcessedGf;
			mfem::GridFunction enrichedTraceGf;

			/// psi~ and q~, built from the four above and the trace by
			/// continuousPotential() on first use; reset wherever
			/// postProcessed is. Mutable because building them is a cache
			/// of a function of the const solved state.
			mutable std::unique_ptr<mfem::GridFunction> continuousPotentialGf;
			mutable std::unique_ptr<mfem::GridFunction> continuousFluxGf;
			/// Shared rather than unique only so that this header need not see
			/// the class; it is the solver's alone.
			mutable std::shared_ptr<ContinuousInterpolant const> continuousInterpolantValue;
			/// stateInterpolant()'s, likewise.
			mutable std::shared_ptr<StateInterpolant const> stateInterpolantValue;
			/// setContinuousAxis().
			bool continuousAxisChoice = false;
			void buildContinuousFields() const;

			/// The reduced trace system. traceX and traceB alias the trace blocks
			/// of solution and rhs; that aliasing is what makes FormLinearSystem()
			/// carry the essential trace values into the reduced problem, so it is
			/// not cosmetic. See the .cpp.
			mfem::OperatorHandle reduced;
			mfem::Vector traceX;
			mfem::Vector traceB;

			bool built;
			/// The exterior response columns `dr/da_m`, assembled exactly from
			/// the one boundary-face load `a` reaches the residual through.
			/// False when there is no exterior coupling or no transfer path.
			/// See the implementation for why a closed form exists.
			bool assembleExteriorColumns( std::vector<mfem::Vector> &columns );
			/// The transferred exterior datum's load term, as prepare() puts it
			/// on the flux equation: one rule, one marker, one coefficient,
			/// shared by prepare() and assembleExteriorDatumLoad().
			void addExteriorDatumIntegrator( mfem::LinearForm &form );
			/// The flux load at the current exterior coefficients, assembled on
			/// the host into @a out -- what prepare() writes into the flux block
			/// of the right-hand side, without the rest of a preparation. The
			/// bordered Newton re-bases its affine load on it once per accepted
			/// step (M-317).
			void assembleExteriorDatumLoad( mfem::Vector &out );

			LocalFactorMode localFactorChoice = LocalFactorMode::Serial;
			TraceAssemblyMode traceAssemblyChoice = TraceAssemblyMode::Batched;
			bool localRefinementValue = true;
			/// setCompensatedResidual().
			bool compensatedResidualValue = false;
			/// setCompensatedAssembly().
			bool compensatedAssemblyValue = false;

			bool deviceIntegrandInUse = false;

			/**
			 * **PHASE B'S PAYLOAD, AND IT IS A MEMBER SO THAT PHASE B IS A
			 * PROLOGUE.** DEVICE-PLAN.md section 3.3.
			 *
			 * It was a local of `solveWithNormalisation()`, which is once per
			 * `solve()` and therefore once per support sweep -- so the per-mesh
			 * constants were re-uploaded three times on the shipped machine
			 * case even after they stopped being re-uploaded per operator
			 * rebuild. **A buffer whose lifetime is a solve cannot be uploaded
			 * once per mesh, however carefully it is refreshed.**
			 *
			 * **AND A MEMBER IS SAFE ACROSS A MESH CHANGE BY CONSTRUCTION
			 * RATHER THAN BY DISCIPLINE**, which is why it needs no
			 * invalidation hook and no `reprepare()` call: `refresh()` decides
			 * what to upload by COMPARING against host shadows, and an adaptive
			 * cycle changes the element count, so `flags`, `offsetsOfShift` and
			 * the conductor shift all differ in size and re-upload while the
			 * source's knots and coils correctly do not. A flag somebody has to
			 * remember to clear is the thing this avoids.
			 */
			DeviceConstants npcConstants;

			/*
			 * assembleExteriorColumns()'s OUTPUT, KEPT FOR THE LIFE OF THE MESH.
			 *
			 * The columns depend on the coupling's basis, Gamma_h's faces and the
			 * face rule, and on nothing a solve changes, so a local per solve
			 * re-assembled them and re-uploaded them on every support sweep:
			 * 31 uploads and 27.1 MB of the 83.4 MB `machine-f-diiid` moved up
			 * under `--device cuda`. The key is what they are a function of;
			 * ExteriorDtN is immutable, and the extension cannot change once the
			 * forms are built. Only the Analytic route fills it -- the
			 * Differenced control is measured afresh, as a control should be.
			 */
			std::vector<mfem::Vector> exteriorColumnCache;
			ExteriorDtN const *exteriorColumnCacheCoupling = nullptr;
			long exteriorColumnCacheSequence = -1;
			int exteriorColumnCacheFaceOrder = 0;

			/*
			 * THE AXIS AND X-POINT DEVICE ROUTES' CONSTANTS OF THE MESH: the
			 * two spaces' bases, the affine maps and the bin grid. Built at the
			 * first device evaluation and kept, because they depend on the mesh
			 * and nothing else -- as locals of solveWithNormalisation() they
			 * were rebuilt on every support sweep and the maps re-uploaded,
			 * 465 KB a sweep on `machine-f-diiid`. Never refilled in place:
			 * a mesh changed under the solver is refused, and the host
			 * route takes it.
			 */
			struct AxisDeviceBasis
			{
				DeviceTriangleBasis flux;
				DeviceTriangleBasis potential;
				mfem::Array<AffineTriangle> maps;
				std::unique_ptr<PointLocator> bins;
				/// 0 not built, 1 built, -1 refused; for `sequence` alone.
				int state = 0;
				long sequence = -1;
			};
			AxisDeviceBasis axisDeviceBasis;

			/// DEVICE-PLAN.md section 3.3 item 4; see borderDotsRanOnDevice().
			/// Mutable because the bordered step that sets it is const-correct
			/// about everything else it touches and this is a report, not
			/// state the solve reads back.
			mutable bool borderDotsOnDevice = false;
			/**
			 * How many axis or X-point evaluations took the device route and
			 * how many declined, over the last solve.
			 *
			 * **A COUNT RATHER THAN A FLAG, BECAUSE THE INTERESTING STATE IS
			 * PARTIAL.** `borderDotsRanOnDevice()` is a flag and that is right
			 * for it: the bordered dots are all on the device or none are.
			 * These two routes are asked once per constraint evaluation and
			 * each answer is its own, so a run can take the device fifteen
			 * times and decline once -- which is exactly what
			 * `fixed-f-diiid` did, and the one decline cost a 22 second host
			 * sweep where the fifteen cost 15 ms each. *A flag would have
			 * reported `yes` on a leg whose cost was entirely the `no`.*
			 */
			mutable long axisDeviceTaken = 0;
			/// @copydoc axisDeviceTaken
			mutable long axisDeviceDeclined = 0;

			/**
			 * Whether a host reader of @a state should take its device route.
			 *
			 * `DeviceIsValid() && !HostIsValid()` -- the axis route's gate, and
			 * for its reason: `H- D+` is the only state in which a device route
			 * saves a transfer rather than renaming one.
			 * `MEQ_AXIS_DEVICE=force` overrides it, so the routes can be measured
			 * before anything keeps the iterate resident. ONE predicate for every
			 * reader, because a reader gated differently from its neighbours is
			 * the one host leg that pulls the state down for all of them.
			 */
			bool iterateIsResident( mfem::Vector const &state ) const;

			/**
			 * The same predicate WITHOUT the force switch, for vectors that are
			 * not the iterate -- the backsolved directions a border row is also
			 * applied to. The switch stands in for *the iterate is resident*;
			 * read as *every vector is*, it uploads each host-only direction to
			 * dot six entries of it, which measured 37.5 MB on
			 * `machine-f-diiid` and is not anything residency would do.
			 */
			bool vectorIsResident( mfem::Vector const &v ) const;

			/**
			 * The plasma source as POD with phase B confirmed, or false and the
			 * host loop.
			 *
			 * **IT BORROWS `npcConstants` RATHER THAN UPLOADING A SECOND COPY**
			 * of the knots, the element flags and the conductor shift -- one
			 * upload -- and so it refuses whenever those could disagree with
			 * what the host loop reads: no device integrand, a source that is not
			 * the one the operator was built from, or a plasma mask or conductor
			 * cache that has moved since. Refusing is the host loop; refreshing
			 * would change the NPC operator's own integrand under it.
			 */
			bool plasmaLoopsAvailable( SourceView &view ) const;

			/// refreshPlasmaComponent()'s mask update alone.
			void refreshPlasmaComponentMask( mfem::Vector const &state );

			/// The X-point's fill's saddles (refreshPlasmaComponentMask(),
			/// M-812): each a point, the unit normal pointing away from the
			/// axis, the element it was located in and its distance from the
			/// axis.
			struct SaddleLine
			{
				double r = 0.0;
				double z = 0.0;
				double nr = 0.0;
				double nz = 0.0;
				double psiN = 0.0;
			};
			struct SaddleCandidate
			{
				SaddleLine line;
				int element = -1;
				double distance = 0.0;
			};
			/// Every saddle of psi_h with Psi_N above -1/2, on a full state
			/// where the X-point is an unknown; false, the candidates kept,
			/// on a state holding the potential alone.
			bool locateSaddles( mfem::Vector const &state, int seed, double psiBnd, double span );
			/// Set the fill's barrier (PlasmaComponent::setBarrier()) at every
			/// element wholly beyond one of saddleLines, but the seed and the
			/// decided patch.
			void blockBeyondSaddles( int seed, std::vector< int > const &decided );
			std::vector< SaddleCandidate > saddleCandidates;
			/// The lines the last full state's fill drew, which a state
			/// holding the potential alone reuses.
			std::vector< SaddleLine > saddleLines;

			/**
			 * What the device integrand needs besides the live source, built
			 * from the CURRENT mask into @a flags, which must outlive the
			 * result. One construction for the operator's build and for every
			 * refresh after a support move, so the two cannot disagree about
			 * what a flag means.
			 */
			DeviceIntegrandInputs deviceIntegrandInputs( std::vector<int> &flags ) const;

			/// Re-upload the device integrand's element flags if the mask has
			/// moved; comparison inside DeviceConstants makes an unmoved mask
			/// free. See refreshPlasmaComponent().
			void refreshDeviceIntegrandFlags();

			/// The five plasma element loops' device half. Mutable because phase
			/// B is built lazily from const assemblies; it is a cache of
			/// constants of the mesh, not state a solve reads back.
			mutable DevicePlasmaLoops plasmaLoops;
			/// The same tables at integrateOverDomain()'s rule, 2 p + 4.
			mutable DevicePlasmaLoops domainLoops;
			bool devicePointRoutesAllowed = true;
			mutable long devicePointRoutesCount = 0;
			/// The plasma rule's points on the device, if the route is open:
			/// prepare()d tables and a Device; never under a moving tau.
			bool pointRouteOpen() const;
			/// @a f's POD form at the solver's current normalisation.
			bool integrandView( PsiIntegrand const &f, PsiIntegrandView &view,
			                    std::vector<KnotView> &knots ) const;
			/// The per-element partial sums the device route hands back. Members
			/// so a constraint evaluation does not allocate device memory; safe to
			/// refresh in place because the KERNEL fills them, through Write(),
			/// and the host only ever reads them -- M-211's hazard is a host fill.
			mutable mfem::Vector plasmaLoopFirst;
			/// @copydoc plasmaLoopFirst
			mutable mfem::Vector plasmaLoopSecond;
			/// @copydoc iterateRoutesTakenOnDevice
			mutable long iterateDeviceTaken = 0;
			/// @copydoc iterateRoutesTakenOnDevice
			mutable long iterateDeviceDeclined = 0;
			bool prepared;
			bool postProcessed;
	};

}

#endif // MEQ_GRADSHAFRANOV_HPP
