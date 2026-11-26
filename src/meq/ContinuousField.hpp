#ifndef MEQ_CONTINUOUS_FIELD_HPP
#define MEQ_CONTINUOUS_FIELD_HPP

/*
 * THE CONTINUOUS PAIR THE FLUX-SURFACE EXTRACTION ROOTS AND WEIGHTS BY --
 * CLAUDE_INVERSION.md, IN-0; MEASUREMENTS.md M-364 to M-367.
 *
 * psi* and q* are element-wise polynomials, broken across every face, so a
 * flux-surface node whose ray root slides across a face lands on the
 * neighbour's polynomial and the geometry JUMPS -- by the DG jump, which is
 * inside the discretisation's accuracy but which a caller differencing the
 * geometry at a relative step of 1e-8 divides by that step (M-364). The
 * fix is a pair of fields that are continuous, built from the solved state
 * with no side chosen anywhere:
 *
 *   psi~ in H1 of degree k+2, the MOMENT interpolant: vertex values the mean
 *   of psi* over the elements meeting there; on each interior edge the P_k
 *   moments of psihat, the HDG solve's single-valued face unknown; on each
 *   boundary edge psi*'s own trace; in each cell psi*'s moments against
 *   P_(k-1) (triangles) or Q_k (quadrilaterals). Degree k+2 because that is
 *   the degree whose edge -- two vertex values and k+1 more -- can carry ALL
 *   of psihat's k+1 moments: psi~'s trace then projects onto psihat on every
 *   interior edge. On a boundary edge there is one side, so nothing to choose,
 *   and on Gamma_h the trace unknown is a pinned zero rather than psihat
 *   (GradShafranovSolver::setExtension()).
 *
 *   q~ in [H1]^2 of q*'s degree k+1, the same interpolant: vertex means of
 *   q*, edge moments of the two sides' mean trace, cell moments of q*. The
 *   weight 1/( R | q | ) needs a continuous flux as much as the root needs a
 *   continuous potential, and grad psi~ is not one: its normal component jumps.
 *
 * The interpolant is unisolvent, reproduces polynomials of its degree, and is
 * linear in ( psi*, psihat, q* ) -- so in the HDG state, Reconstruct() being
 * linear, which is what the extraction's derivative needs. Measured
 * (M-365): a central difference at 1e-8 straddling a crossing is off by
 * the noise rather than by up to 700 times the derivative, and the geometry
 * moves by less than its own discretisation error.
 *
 * EVERY DOF IS WRITTEN BY ONE ENTITY -- a vertex, an edge or a cell -- in that
 * order, each reading only what the order before it wrote; the vertex means
 * are summed serially in element order. So the threaded build is the serial
 * one bit for bit, which FluxSurfaceConvergence asserts.
 *
 * AND THE MAP IS KEPT. Every coefficient of it belongs to the spaces and the
 * mesh, so ContinuousInterpolant does the quadratures and the moment solves
 * once and applies the result as matrices, on the device under one: the
 * solver keeps one, and buildContinuousFields() builds one per call
 * (MEASUREMENTS.md M-385).
 */

#include <array>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "mfem.hpp"

namespace meq
{
	/// A field's value in an element at a reference point.
	using CellValue = std::function<double( int, mfem::IntegrationPoint const & )>;

	/// A field's value on a face at the face's own reference point; the face
	/// transformation has had SetAllIntPoints() called at it, so both sides'
	/// element points are set.
	using FaceValue = std::function<double( int, mfem::FaceElementTransformations &,
	                                        mfem::IntegrationPoint const & )>;

	/**
	 * Fill @a out, a scalar H1 GridFunction of uniform degree p on a mesh of
	 * triangles or quadrilaterals, with the moment interpolant: vertex values
	 * the mean of @a cell at that vertex over the elements meeting there; edge
	 * dofs from @a face's moments against P_(p-2); cell dofs from @a cell's
	 * moments against P_(p-3) (triangles) or Q_(p-2) (quadrilaterals). Both
	 * callables are called from several threads at once and must be reentrant.
	 * @throws std::invalid_argument on any other element geometry.
	 */
	void momentInterpolant( mfem::GridFunction &out, CellValue const &cell, FaceValue const &face );

	/// The pair, and what keeps their spaces alive: the spaces are shared
	/// with the interpolant that made them, so that applying it again builds
	/// no space (`spaces` is declared first and so outlives the fields).
	struct ContinuousFields
	{
		std::shared_ptr<void const> spaces;
		std::unique_ptr<mfem::GridFunction> potential;
		std::unique_ptr<mfem::GridFunction> flux;
	};

	/**
	 * psi~ and q~ from psi* ( @a potential, an L2 field of degree k+1 ), q*
	 * ( @a flux, L2 of vdim 2 ) and psihat ( @a trace, the face space ), on
	 * their mesh; each GridFunction owns its space. The inputs must have VALUE
	 * map type, which is what lets them be evaluated from several threads.
	 * One ContinuousInterpolant, built and applied once: a caller applying the
	 * map again on the same spaces keeps the interpolant instead.
	 * @throws std::invalid_argument otherwise.
	 */
	ContinuousFields buildContinuousFields( mfem::GridFunction const &potential,
	                                        mfem::GridFunction const &flux,
	                                        mfem::GridFunction const &trace );
	/**
	 * A LINEAR MAP APPLIED BY BLOCKS, which is what the moment interpolant is
	 * once its quadratures are done: each block writes its own outputs as a
	 * small dense matrix times a gathered column -- inputs first, then output
	 * entries an earlier application wrote -- and no two blocks write the same
	 * entry. Index `i` of an input reads `first[ i ]` below the caller's split
	 * and `second[ i - split ]` above it. `matrix` is row-major per block.
	 */
	struct LinearBlocks
	{
		int count = 0;
		mfem::Array<int> outOffset, inOffset, knownOffset, matrixOffset;
		mfem::Array<int> outIndex, inIndex, knownIndex;
		mfem::Vector matrix;
	};

	/// The host route: every block, in order, threaded where the host may
	/// thread (no two blocks write one entry, so the order is immaterial and
	/// the result the serial one to the bit).
	void applyLinearBlocks( LinearBlocks const &blocks, mfem::Vector const &first,
	                        mfem::Vector const *second, int split, mfem::Vector &out, int outShift );

	/// The same loop as a kernel (ContinuousFieldDevice.cpp), false where it
	/// cannot run: no Device, or a build whose device files are host stubs.
	/// It reads its inputs and writes @a out on the device, and leaves both
	/// there.
	bool applyLinearBlocksOnDevice( LinearBlocks const &blocks, mfem::Vector const &first,
	                                mfem::Vector const *second, int split, mfem::Vector &out,
	                                int outShift );

	/**
	 * THE MOMENT INTERPOLANT FOR ONE SET OF SPACES, ITS QUADRATURES DONE ONCE.
	 *
	 * psi~ and q~ are linear in ( psi*, psihat, q* ), and every coefficient of
	 * that map is a property of the spaces and the mesh: so the constructor
	 * does each entity's quadrature once, solves its moment system once, and
	 * keeps the result as three stages of LinearBlocks -- vertex means, edge
	 * moments, cell moments -- for psi~ and for each component of q~. apply()
	 * is then three gathered matrix products per field, on the device under
	 * one (applyLinearBlocksOnDevice()) and on the host otherwise, the same
	 * loop either way, so `--device debug` reproduces the host to the bit.
	 * MEASUREMENTS.md M-385.
	 *
	 * The vertex value is the mean of psi*'s corner values over the elements
	 * meeting there, folded into one row per vertex whose terms run in element
	 * order; the edge and cell systems are buildContinuousFields()'s, solved in
	 * double. The spaces must be the ones buildContinuousFields() accepts.
	 *
	 * q~ TWO-VALUED ACROSS A SET OF FACES, WHEN ASKED: @a sides gives each
	 * element a side, +1 or -1, and every interior face between elements of
	 * opposite sides is SPLIT -- q~'s space is built on a copy of the mesh
	 * whose vertices on those faces are doubled for the -1 side's elements,
	 * so each side's edge moments are its own q*'s trace and each side's
	 * vertex value the mean over that side's elements alone. q~ is
	 * continuous everywhere on either side; psi~ is not split. A box
	 * mirror's ends (GradShafranovSolver::throatSides()): the band's B at a
	 * throat is then the support side's, and a smooth maximum there rather
	 * than the two sides' mean (the user, 2026-11-26). The copy keeps every
	 * element's number and its vertices' order, so q~ is evaluated at an
	 * element and a reference point of the solve's own mesh. Empty @a sides,
	 * or no face between opposite sides, is the unsplit interpolant, bit for
	 * bit.
	 */
	class ContinuousInterpolant
	{
		public:
			/// Where apply() ran. Automatic takes the device under any Device
			/// that allows one, and the host otherwise.
			enum class Route
			{
				Automatic,
				Host,
				Device
			};

			/// @throws std::invalid_argument as buildContinuousFields() does,
			///         for @a sides not one per element, and for a split
			///         asked of a nonconforming mesh.
			ContinuousInterpolant( mfem::FiniteElementSpace const &potential,
			                       mfem::FiniteElementSpace const &flux,
			                       mfem::FiniteElementSpace const &trace,
			                       std::vector<signed char> const &sides = {} );

			/// psi~ and q~ of fields on the spaces this was built for, on output
			/// spaces this interpolant shares with every result. Under a Device
			/// the result is handed back to the host for its raw readers (the
			/// tracer).
			ContinuousFields apply( mfem::GridFunction const &potential,
			                        mfem::GridFunction const &flux,
			                        mfem::GridFunction const &trace,
			                        Route route = Route::Automatic ) const;

			/// Whether this was built for exactly these spaces, unchanged since,
			/// and split by exactly @a sides.
			bool builtFor( mfem::FiniteElementSpace const &potential,
			               mfem::FiniteElementSpace const &flux,
			               mfem::FiniteElementSpace const &trace,
			               std::vector<signed char> const &sides = {} ) const;

			/// How many faces q~ is two-valued across.
			int splitFaces() const { return splitFaceCount; }

			/// Whether the last apply() ran its stages on the device.
			bool lastRanOnDevice() const { return ranOnDevice; }

		private:
			mfem::FiniteElementSpace const *potentialSpace;
			mfem::FiniteElementSpace const *fluxSpace;
			mfem::FiniteElementSpace const *traceSpace;
			long potentialSequence, fluxSequence, traceSequence, meshSequence;
			int potentialOrder, fluxOrder;
			int potentialSize, fluxSize, traceSize, elementCount;
			/// [ stage ] for psi~; [ component ][ stage ] for q~.
			LinearBlocks potentialBlocks[ 3 ];
			LinearBlocks fluxBlocks[ 2 ][ 3 ];
			mutable bool ranOnDevice = false;
			std::vector<signed char> sideData;
			int splitFaceCount = 0;
			/// The output collections and spaces, shared with every result.
			struct OutputSpaces;
			std::shared_ptr<OutputSpaces> output;
	};

	/**
	 * THE SAME INTERPOLANT OF THE SOLVE'S OWN FIELDS, READ STRAIGHT OFF ITS
	 * UNKNOWN: WHAT THE LOCATED MAGNETIC AXIS IS A ROOT OF (CLAUDE_HDGGS.md,
	 * *The located axis on the continuous pair*).
	 *
	 * psi~_h in H1 of degree k+1 from psi_h (L2 of degree k): vertex means of
	 * psi_h, the P_(k-1) moments of psihat on the interior edges and of psi_h's
	 * own trace on the boundary ones, psi_h's cell moments. q~_h in [H1]^2 of
	 * degree k from q_h, which is MINUS the unknown's flux block (DarcyForm
	 * holds -q): vertex means, the two sides' mean trace on the edges, cell
	 * moments. The stages are ContinuousInterpolant's, with every input index
	 * an index of the unknown ( flux | potential | trace ) and the flux's sign
	 * folded into its columns, so apply() reads an iterate where it lies --
	 * on the device under one.
	 *
	 * The map is linear in the unknown, so a functional of the pair at a
	 * point is a functional of the unknown: pullBack() is the transpose,
	 * walked over that functional's support only. That is how the located
	 * axis's border row is made.
	 */
	class StateInterpolant
	{
		public:
			/// The solve's three spaces: the flux (L2 of degree k, vdim 2),
			/// the potential (L2 of degree k) and the trace, laid out in the
			/// unknown in that order. @throws std::invalid_argument as
			/// buildContinuousFields() does.
			StateInterpolant( mfem::FiniteElementSpace const &flux,
			                  mfem::FiniteElementSpace const &potential,
			                  mfem::FiniteElementSpace const &trace );

			/// Whether this was built for exactly these spaces, unchanged since.
			bool builtFor( mfem::FiniteElementSpace const &flux,
			               mfem::FiniteElementSpace const &potential,
			               mfem::FiniteElementSpace const &trace ) const;

			/// The length of apply()'s output: psi~_h's dofs, then q~_h's,
			/// component by component (byNODES).
			int size() const;
			/// Where q~_h starts in it.
			int fluxOffset() const;
			mfem::FiniteElementSpace const &potentialSpace() const;
			/// vdim 2, ordered byNODES.
			mfem::FiniteElementSpace const &fluxSpace() const;

			/// psi~_h and q~_h of @a state (the unknown) into @a out, resized to
			/// size(). On the device when @a device is set and a kernel can run,
			/// the same loop either way. @return whether it ran there.
			bool apply( mfem::Vector const &state, mfem::Vector &out, bool device ) const;

			/**
			 * THE AXIS SEARCH'S FIELD. @a search, resized to the unknown's flux
			 * and potential blocks, gets -q~_h copied element-wise into the
			 * solve's flux space -- exact, the two spanning one polynomial
			 * space per element, and in the unknown's sign so the search reads
			 * it as it reads an iterate -- and the state's own potential block,
			 * which the search uses to seed and score and nothing else.
			 * @return whether it ran on the device.
			 */
			bool searchCopy( mfem::Vector const &continuous, mfem::Vector const &state,
			                 mfem::Vector &search, bool device ) const;

			/// The pair at a point of an element, in physical derivatives:
			/// psi~, dpsi~/dR, dpsi~/dz, q~_R, q~_z, dq~_R/dR, dq~_R/dz,
			/// dq~_z/dR, dq~_z/dz. One gather, on the device when @a device is
			/// set and @a continuous is there.
			void pointValues( mfem::Vector const &continuous, int element,
			                  mfem::IntegrationPoint const &ip, double out[ 9 ],
			                  bool device ) const;

			/// The functional `a psi~( x ) + b . q~( x )` on apply()'s output,
			/// x the point @a ip of @a element: ( entry, weight ) pairs.
			void pointFunctional( int element, mfem::IntegrationPoint const &ip, double a,
			                      double const b[ 2 ],
			                      std::vector<std::pair<int, double>> &out ) const;

			/// A functional on apply()'s output pulled back onto the unknown:
			/// the transpose of apply(), stage by stage in reverse, over the
			/// functional's support only. Sorted by index; host arithmetic in
			/// double.
			void pullBack( std::vector<std::pair<int, double>> const &functional,
			               std::vector<int> &index, std::vector<double> &weight ) const;

		private:
			mfem::FiniteElementSpace const *fluxIn;
			mfem::FiniteElementSpace const *potentialIn;
			mfem::FiniteElementSpace const *traceIn;
			long fluxSequence, potentialSequence, traceSequence, meshSequence;
			int fluxSize, potentialSize, traceSize, elementCount;
			/// [ stage ] for psi~; [ component ][ stage ] for q~; the copy
			/// into the flux space by [ component ].
			LinearBlocks potentialBlocks[ 3 ];
			LinearBlocks fluxBlocks[ 2 ][ 3 ];
			LinearBlocks copyBlocks[ 2 ];
			/// The potential block's copy into the search vector: unit weights,
			/// one block per element.
			LinearBlocks potentialCopyBlocks;
			/// Per output entry: which block row wrote it, as
			/// ( field, stage, block, row ), field 0 for psi~ and 1 + c for q~_c.
			std::vector<std::array<int, 4>> writer;
			struct Spaces;
			std::shared_ptr<Spaces> output;
			LinearBlocks const &stage( int field, int s ) const;
			int shift( int field ) const;
	};

}

#endif // MEQ_CONTINUOUS_FIELD_HPP
