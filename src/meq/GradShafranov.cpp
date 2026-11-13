#include <map>
#include "GradShafranov.hpp"

// For AxisConstraint::LocatedAxis, which constrains psi_ax at a zero of q_h
// rather than at the largest nodal value of psi_h. CriticalPoints.hpp
// includes this header, so the dependency goes one way and only through
// the .cpp.
#include "CriticalPoints.hpp"
#include "Crossings.hpp"
#include "AxisSearch.hpp"
#include "DeviceBasis.hpp"
#include "DeviceNPC.hpp"
#include "PointLocator.hpp"
#include "RegularisedLeastSquares.hpp"
#include "DeviceRows.hpp"
#include "StageChecksumMfem.hpp"
#include "RulePoint.hpp"

// FB-7: conductors outside Gamma. The header forward-declares CoilSet so that it
// does not pull in a file it needs only by reference; the definition is needed
// here, where the field is actually evaluated.
#include "Coils.hpp"
#include "ConductorField.hpp"
#include "ContinuousField.hpp"
#include "FieldViews.hpp"
// samplerInsideTolerance() -- locatePotentialPoint() asks the same question
// meq::GridSampler does, so it uses the same expression. M-165, M-221.
#include "Sampler.hpp"
// The bordered midplane gauge: the crossings' root find for its start and the
// table through its knots.
#include "RotatingSource.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <ctime>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <memory>
#include <iomanip>
#include <sstream>
#include <exception>
#include <functional>
#include <stdexcept>

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
#include <omp.h>
#endif

// MEQ_OMP(), and the three hazards it does not excuse. One place, so the
// condition is stated once and CriticalPoints.cpp is gated on the same pair.
#include "Threading.hpp"

// MEQ NEEDS A DIRECT TRACE SOLVER ON THE HOST: UMFPack (SuiteSparse) or oneMKL
// PARDISO. CMakeLists.txt refuses to configure without one, and this is the
// same rule for a build that bypasses it. cuDSS alone is not enough: it needs
// an mfem::Device, and a host run would have no solver. There is no iterative
// fallback -- an iterative trace solve was measured unviable (M-179).
#if !defined( MFEM_USE_SUITESPARSE ) && !defined( MFEM_USE_MKL_PARDISO )
#error "MEQ needs MFEM built with SuiteSparse (UMFPack) or oneMKL PARDISO"
#endif

namespace meq
{
namespace
{
	/*
	 * THE BORDER FOLD'S kappa, IN UNITS OF THE SOURCE'S REACTION TERM AT THE
	 * FOLDED DOF OVER |b_j|. GradShafranovSolver::setBorderFolding() derives
	 * the window it must sit in -- a low edge that rises with eps and a high
	 * edge that falls with it, so the centre is the same in both formats --
	 * and this is that centre on PlasmaConnectivity's confined control at
	 * n = 16 to 32, with thirtyfold margins to n = 16's high edge and n = 32's
	 * low edge in single. MEASUREMENTS.md M-311a.
	 */
	constexpr double borderFoldScale = 1.0e3;

	/*
	 * THE STEP EVERY CENTRAL DIFFERENCE IN THE NORMALISATION USES.
	 *
	 * SHARED RATHER THAN DUPLICATED, because two differences of the same
	 * quantity taken on two different steps do not compare -- and there are now
	 * two callers, the psi_ax column's fallback in solveWithNormalisation() and
	 * assembleCurrentNormalisationCorner()'s. It was a lambda local to the
	 * first; a second copy of `1.0e-5*max( |value|, 1e-10 )` written out beside
	 * the second is exactly the shape this file records going wrong elsewhere.
	 *
	 * 1e-5 RELATIVE, AND CENTRAL. Under the condensation the residual carries
	 * the element-local solves' stopping tolerance as noise, so a forward
	 * difference would leave an O( h ) truncation on top of it and the border
	 * would be what limits Newton's order. Under NPC there are no local solves
	 * and so no such noise, and the central difference is kept anyway: it is
	 * the same quantity measured the same way, which is what lets the two paths
	 * be compared.
	 *
	 * The floor keeps the step finite at psi_bnd = 0, which is where a limited
	 * equilibrium's boundary sits by construction.
	 */
	/**
	 * The central-difference step mfem::ExtensionBoundaryQuadrature() takes for
	 * `da/dxi` when its path has no level-set gradient, scaled to real_t.
	 *
	 * **A DOUBLE-TUNED STEP MAKES THE EXTENSION QUADRATURE YIELD NO POINTS AT
	 * ALL IN SINGLE PRECISION, AND SAY NOTHING.** That routine rejects a
	 * quadrature point whose measure falls below
	 *
	 *     floor = 100 * ( eps / fd_step ) * ||xbar||
	 *
	 * which follows `eps` -- so a bare `1e-6` step, right for double, gives
	 * `eps/fd_step` = **0.119 in single**, a floor of `11.9 ||xbar||`, larger
	 * than any measure a real face can have, and EVERY point is skipped.
	 *
	 * **MEASURED: 21 points per face in double and 0 in single.** The callback
	 * then never fires, meq::GradShafranovSolver::exteriorTransmissionRows()
	 * returns rows that are identically zero, the exterior DtN coupling drops
	 * out of the bordered Jacobian while staying in the residual, and the
	 * bordered Newton converges -- to a different equilibrium. `psi_ax` came
	 * back 4.148e-01 against the double build's 3.759851e-01. Nothing reported
	 * a failure: `reached` stays true, because nothing was ever reached.
	 *
	 * So meq::extensionFdStep() is MFEM's `ExtensionFDStep()`, `cbrt( eps )`:
	 * 6.1e-6 in double and 4.9e-3 in single. A path given its level set's
	 * gradient, which is every path the driver builds (meq::LevelSet), ignores
	 * it and differences nothing.
	 *
	 * **IT LIVES IN THE HEADER AND NOT HERE, AND THAT IS NOT TIDINESS.** A
	 * caller outside this translation unit must be able to share it --
	 * `theTransmissionRowIsTheBoundaryIntegralItClaims` builds a reference for
	 * the row this file assembles, and with a step of its own the two diverge
	 * by the difference's own error: 1.27e-06 on a row that had not moved.
	 * M-189. One expression that two readers share is the repair, and
	 * meq::limiterPolygonMaximum() is the precedent: M-165 is the same failure,
	 * a second reading of one quantity under the same words.
	 */

	double normalisationDifferenceStep( double value )
	{
		/*
		 * THE RELATIVE STEP FOLLOWS real_t's EPSILON, AND IT HAS TO.
		 *
		 * A central difference's total error is truncation O( h^2 ) plus
		 * round-off O( eps/h ), minimised at h ~ eps^(1/3). That is **6.1e-6
		 * in double**, so the 1e-5 this function has always returned is the
		 * right order there and is kept EXACTLY -- the double path is the
		 * verified one and nothing here may move it. It is **4.9e-3 in
		 * single**, so the same 1e-5 is about five hundred times too small:
		 * the differenced derivative is then round-off divided by the step,
		 * about 1% wrong, and a border column that is 1% wrong is a Jacobian
		 * Newton converges with, to somewhere else.
		 *
		 * MEASURED, and it is why this is not a precaution. Under
		 * MFEM_PRECISION = single with the step left at 1e-5,
		 * machine-f-diiid reached psi_ax = 4.148286e-01 against the double
		 * build's 3.759851e-01 -- 10% out, and refused by checkAxis() as not
		 * the flux at a magnetic axis -- while limited-tokamak needed 378
		 * Picard-then-Newton iterations to reach 1.712266e+00 against
		 * 9.484400e-02. Both are the WRONG EQUILIBRIUM reached at full
		 * convergence, which is what *A wrong Jacobian is invisible to a
		 * convergence table* describes.
		 *
		 * THE THIRD CONSTANT OF ITS KIND IN ONE DAY, after PointLocator's
		 * insideTolerance and MFEM's own MFEM_VERIFY( err < 1e-10 ). **A
		 * constant tuned for double is wrong in single and says so nowhere.**
		 */
#ifdef MFEM_USE_SINGLE
		constexpr double relative = 8.0e-3;   // ~1.65 eps^(1/3) for float
#else
		constexpr double relative = 1.0e-5;   // the verified double value
#endif
		return relative*std::max( std::abs( value ), 1.0e-10 );
	}

	/// The step BorderColumn::Differenced takes in a gauge knot's radius, for
	/// normalisationDifferenceStep()'s reason: the residual it differences is
	/// real_t's, so a step tuned for double is round-off over the step in
	/// single. 1e-6 is the verified double value and is kept EXACTLY.
	///
	/// IN SINGLE IT IS MEASURED, NOT normalisationDifferenceStep()'s 8e-3. On
	/// RotatingMirrorBorder's three species at 2e20, theta = 10, the assembled
	/// columns take 4 steps (merits 1.87e-2 2.15e-3 3.42e-5 8.5e-8). The
	/// differenced control at 1e-6 takes 5 (2.22e-3 at step 2: round-off over
	/// the step); at 8e-3 it takes 5 too (2.43e-3: truncation, since the knot
	/// interpolant curves); from 1e-5 to 1e-3 it takes 4 and reads 2.16e-3 to
	/// 2.17e-3 and 3.37e-5 to 3.46e-5. 1e-4 is the middle of that band.
	double knotDifferenceStep( double radius )
	{
#ifdef MFEM_USE_SINGLE
		constexpr double relative = 1.0e-4;   // the middle of the measured band
#else
		constexpr double relative = 1.0e-6;   // the verified double value
#endif
		return relative*std::max( std::abs( radius ), 1.0e-2 );
	}

	/*
	 * THE ASSEMBLY MODE A FRESH SOLVER STARTS IN, AND IT CHANGED ON 2026-09-04
	 * FROM Serial TO Threaded. THE MEASUREMENT THAT SETTLED IT BEFORE WAS TAKEN
	 * AGAINST A DIFFERENT OPTION.
	 *
	 * What this used to say, and it was right at the time: a gate on
	 * omp_get_max_threads() was written and REMOVED because
	 * `HighBetaConvergence` went 21.5 s to 39 s under it -- 1.8x SLOWER,
	 * reproducibly -- since MFEM forks a team and buffers element blocks PER
	 * CALL, so a caller that assembles hundreds of times inside a bordered
	 * Newton pays that every time while one that assembles once amortises it.
	 * Mesh size did not separate the two cases -- HighBeta's meshes are 128 and
	 * 512 elements and 512 is where the isolated benchmark still showed a win --
	 * so the solver could not know which caller it had, and the honest default
	 * was MFEM's own.
	 *
	 * THAT ARGUMENT WAS ABOUT ComputeH() AND ONLY ComputeH(), because in August
	 * that was the only loop AssemblyMode touched. MFEM has since threaded
	 * MultNL() as well -- the residual and the Jacobian assembly, and so
	 * NPCResidual() and NPCGradient(), which is every NPC step. A bordered
	 * Newton is dominated by residual evaluations rather than by assembly, so
	 * the case that most OPPOSED the flag is now the case that most favours it.
	 *
	 * RE-MEASURED, SAME TEST, SAME MACHINE, MKL_NUM_THREADS=1:
	 *
	 *     HighBetaConvergence    Serial 3.22, 3.19 s     Threaded 1.34, 1.33 s
	 *
	 * 2.4x FASTER where it was 1.8x slower. That inversion is the whole
	 * justification, and it makes this a change of measurement rather than a
	 * change of mind.
	 *
	 * On a whole nonlinear solve the flag is worth 2.8x-3.0x at eight threads:
	 * example5 at k = 2, n = 24 goes 0.369 s to 0.131 s, and at k = 3, n = 16
	 * 0.280 s to 0.093 s.
	 *
	 * AND AT ONE THREAD IT IS A WASH, WHICH IS WHAT MAKES IT SAFE AS A DEFAULT.
	 * The old note recorded 0.86x at one thread, the chunk buffering costing
	 * more than the serial loop it imitates. Measured now: 0.3664 s threaded
	 * against 0.3686 s serial, a ratio of 1.01. A build with OpenMP that happens
	 * to run at OMP_NUM_THREADS=1 loses nothing.
	 *
	 * THE LARGER REASON IS NOT A SPEEDUP AT ALL. Threaded assembly is what makes
	 * MKL_NUM_THREADS > 1 survivable. MKL suppresses its own threading inside an
	 * ACTIVE OpenMP region, so the element-local dense work is nested and pays
	 * nothing for MKL threads; the same work in a SERIAL element loop pays for
	 * them on every call. Measured on a whole nonlinear solve, k = 3, n = 16,
	 * OMP_NUM_THREADS=8:
	 *
	 *                       MKL=1         MKL=8
	 *      Serial          0.2797 s     107.19 s     <- 383x
	 *      Threaded        0.0927 s       0.0834 s   <- immune
	 *
	 * 1285x between the two modes at MKL=8. That is the answer to CLAUDE.md's
	 * *What to do* item 0 -- "get ComputeH()'s element-local dense LU off
	 * threaded MKL" -- reached without writing any of the code that item
	 * proposes, and it is what makes PARDISO's MKL threads spendable: the trace
	 * solve runs on the master thread OUTSIDE any parallel region and takes all
	 * of them.
	 *
	 * WHAT IS GIVEN UP, AND IT IS REAL. The two modes agree BIT FOR BIT only at
	 * MKL_NUM_THREADS=1. Above that they differ at round-off -- measured 1.3e-15
	 * in psi and 1.3e-13 in the flux -- because the serial path hands MKL eight
	 * threads and the threaded path hands it one, and a blocked BLAS-3 sums in a
	 * different order from an unblocked loop. That is arithmetic reassociation
	 * inside MKL, not a race in MFEM or in MEQ, and the suite pins exactness at
	 * MKL_NUM_THREADS=1 which every registered test sets.
	 */
	GradShafranovSolver::AssemblyMode defaultAssemblyMode()
	{
		/*
		 * BUILD-CONDITIONAL, AND IT HAS TO BE. buildForms() hands this straight
		 * to DarcyHybridization::SetAssemblyMode(), and the comment there says
		 * setAssemblyMode() has already refused Threaded if the build cannot
		 * honour it -- a guarantee that holds for the SETTER only. The
		 * constructor assigns this value directly, so a Threaded default on a
		 * build without OpenMP or without thread safety would reach MFEM
		 * unchecked and ABORT THE PROCESS rather than throw.
		 *
		 * So the capability question is asked here too. It is the same question
		 * assemblyModeAvailable() answers, asked at the one place that bypasses
		 * the setter.
		 */
		/*
		 * AND BATCHED ON A DEVICE, BECAUSE THAT IS THE ONLY PLACE IT PAYS.
		 *
		 * AssemblyMode::Batched puts the interior-face potential term through
		 * one kernel instead of a host call per face. MFEM's own note is that
		 * it needs the storage to be device-resident to be worth anything and
		 * that its `D` accumulation goes through AtomicAdd, which COSTS on a
		 * host where the per-face loop's plain `+=` does not. So it is the
		 * right default exactly when a device is configured and the wrong one
		 * otherwise, and this asks rather than guessing.
		 *
		 * `Device::Allows( Backend::DEVICE_MASK )` is the question "is a device
		 * backend live", which is what mfem::Device( "cuda" ) turns on and what
		 * mfem::Device( "cpu" ) and no Device at all both leave off.
		 *
		 * IT IS ASKED AT CONSTRUCTION, and that is the honest semantics rather
		 * than a limitation: mfem::Device is process-wide state that has to be
		 * configured before the first Vector is allocated -- src/meq/Run.cpp's
		 * `--device` says why -- so a solver built after it sees it, and one
		 * built before it could not have used it anyway.
		 */
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return GradShafranovSolver::AssemblyMode::Batched;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		return GradShafranovSolver::AssemblyMode::Threaded;
#else
		return GradShafranovSolver::AssemblyMode::Serial;
#endif
	}

	/*
	 * The default trace solver, and it is BUILD-CONDITIONAL for the same reason
	 * defaultAssemblyMode() is: the constructor assigns this value directly,
	 * bypassing setTraceSolver(), which is the only thing that refuses a choice
	 * the build cannot honour. A bare `Pardiso` here would reach makeTraceSolver()
	 * on a build without oneMKL and throw std::logic_error out of a solve.
	 *
	 * PARDISO WHERE THE BUILD HAS IT, AND THE CASE IS TWO INDEPENDENT WINS.
	 * It is faster than UMFPack single-threaded -- 1.50x on the factorisation
	 * and 1.41x on the backsolve at 37,248 trace dofs -- so the choice pays
	 * before any thread is spent. And it is the only one of the two whose
	 * threads are spendable at all: under AssemblyMode::Threaded, which is now
	 * the default, MKL suppresses its own threading inside an active OpenMP
	 * region, so the element-local dense work is nested and free while the trace
	 * solve runs on the master thread outside every region and takes them all.
	 * UMFPack's BLAS sits outside any parallel region and pays full MKL
	 * threading per frontal matrix, which is why the two respond to
	 * MKL_NUM_THREADS in OPPOSITE directions. See CLAUDE_HDGGS.md,
	 * *Threading, measured*, and MEASUREMENTS.md M-78.
	 *
	 * UMFPack stays the fallback rather than the default because it is the one
	 * package present in every build -- the licence argument that used to keep
	 * PARDISO out of this slot is answered by the #ifdef rather than by the
	 * choice, since a build without MFEM_USE_MKL_PARDISO never sees oneMKL here.
	 */
	GradShafranovSolver::TraceSolver defaultTraceSolver()
	{
#ifdef MFEM_USE_MKL_PARDISO
		return GradShafranovSolver::TraceSolver::Pardiso;
#else
		return GradShafranovSolver::TraceSolver::UMFPack;
#endif
	}



	/*
	 * Build the chosen direct solver, configured as MEQ wants it.
	 *
	 * One place rather than four, which is the point: the four call sites --
	 * Picard, Newton, the bordered Newton and the linear path -- had four copies
	 * of the same UMFPack configuration, and the ONLY difference between them
	 * that ever mattered was whether the symbolic analysis is retained.
	 *
	 * `reuseSymbolic` is that difference and it is not cosmetic. Every path that
	 * re-solves with the same sparsity wants it: NewtonSolver::Mult calls
	 * SetOperator on this object once per iteration, and Picard runs 122 to 290
	 * full factorisations. The linear path does not, because it factorises once
	 * and destroys the object, so retaining the analysis would buy nothing and
	 * cost a copy of the pattern. All three packages compare the PATTERN rather
	 * than the object, so a matrix rebuilt into a fresh object with the same
	 * structure still hits the reuse.
	 */
	std::unique_ptr<mfem::Solver>
	makeTraceSolver( GradShafranovSolver::TraceSolver choice, bool reuseSymbolic,
	                 bool statistics, int refinementCap )
	{
		// Read by PARDISO alone, so a build without it has nothing to read them.
		(void)statistics;
		(void)refinementCap;
		switch ( choice )
		{
			case GradShafranovSolver::TraceSolver::UMFPack:
			{
#ifdef MFEM_USE_SUITESPARSE
				auto solver = std::make_unique<mfem::UMFPackSolver>();
				solver->Control[ UMFPACK_ORDERING ] = UMFPACK_ORDERING_METIS;
				if ( reuseSymbolic )
					solver->SetReuseSymbolic();
				return solver;
#else
				break;
#endif
			}
			case GradShafranovSolver::TraceSolver::Pardiso:
			{
#ifdef MFEM_USE_MKL_PARDISO
				auto solver = std::make_unique<mfem::PardisoSolver>();
				// STRUCTURE symmetric, not symmetric. The trace matrix is
				// symmetric to 2e-16 on a fitted mesh and asymmetric at 5.4e-1 on
				// the extension path, where HDGExtensionIntegrator deposits an
				// outer product into the flux block; the SPARSITY is symmetric on
				// both. So this is the type that is right for MEQ's headline
				// configuration as well as for the easy one.
				solver->SetMatrixType( mfem::PardisoSolver::REAL_STRUCTURE_SYMMETRIC );
				// setTraceSolverStatistics(): MKL's own report of every phase,
				// perturbed pivots and refinement steps among it, or silence.
				solver->SetPrintLevel( statistics ? 1 : 0 );
				// setTraceRefinementCap(): 0 unless a caller asked, where MFEM's
				// constructor sets 2.
				solver->SetMaxRefinementSteps( refinementCap );
				if ( reuseSymbolic )
					solver->SetReuseSymbolic();
				return solver;
#else
				break;
#endif
			}
			case GradShafranovSolver::TraceSolver::cuDSS:
			{
#ifdef MFEM_USE_CUDSS
				auto solver = std::make_unique<mfem::CuDSSSolver>();
				// NONSYMMETRIC + FULL for the reason above, and because cuDSS's
				// symmetric modes would be wrong on the extension path rather than
				// merely slower.
				solver->SetMatrixSymType( mfem::CuDSSSolver::NONSYMMETRIC );
				solver->SetMatrixViewType( mfem::CuDSSSolver::FULL );
				// cuDSS spells the same idea differently and requires it BEFORE
				// the first SetOperator -- it verifies against its own null handle.
				if ( reuseSymbolic )
					solver->SetReorderingReuse( true );
				return solver;
#else
				break;
#endif
			}
		}

		// Unreachable through setTraceSolver(), which refuses an unavailable
		// choice. Reachable only if that check and this switch disagree, which is
		// worth saying out loud rather than returning null into a dereference.
		throw std::logic_error(
			"MEQ: the requested trace solver is not available in this build, and "
			"setTraceSolver() should already have refused it" );
	}

	/// The factorisation counters, where the package keeps any. UMFPack and
	/// PARDISO both do and cuDSS does not, so a cuDSS solve reports zero rather
	/// than a wrong number.
	void readFactorisationCounts( mfem::Solver const &solver,
	                              long &symbolic, long &numeric )
	{
#ifdef MFEM_USE_SUITESPARSE
		if ( auto const *umf = dynamic_cast<mfem::UMFPackSolver const *>( &solver ) )
		{
			symbolic = umf->GetNumSymbolicFactorizations();
			numeric = umf->GetNumNumericFactorizations();
			return;
		}
#endif
#ifdef MFEM_USE_MKL_PARDISO
		if ( auto const *par = dynamic_cast<mfem::PardisoSolver const *>( &solver ) )
		{
			symbolic = par->GetNumSymbolicFactorizations();
			numeric = par->GetNumNumericFactorizations();
			return;
		}
#endif
		symbolic = 0;
		numeric = 0;
	}
}


	int firstNonzeroOutside( mfem::Vector const &v,
	                         std::vector<int> const &support )
	{
		// The vector may have been written by a device-aware operation; the loop
		// below reads it raw. See rowDot()'s comment for the whole argument.
		countedHostRead( v, __LINE__ );

		// A merge rather than a search per entry: `support` is ascending, so one
		// cursor into it walks alongside `i` and the check costs one pass.
		std::size_t next = 0;
		for ( int i = 0; i < v.Size(); ++i )
		{
			while ( next < support.size() && support[ next ] < i )
				++next;
			if ( next < support.size() && support[ next ] == i )
				continue;
			if ( v( i ) != 0.0 )
				return i;
		}
		return -1;
	}

	void CompressedRows::clear()
	{
		supportIndices.clear();
		rowValues.clear();
		rows = 0;
	}

	void CompressedRows::compress( std::vector<mfem::Vector> const &rowsIn,
	                               std::vector<int> const &support )
	{
		supportIndices = support;
		rows = static_cast<int>( rowsIn.size() );
		rowValues.assign(
			static_cast<std::size_t>( rows )*supportIndices.size(), 0.0 );

		for ( int rowIndex = 0; rowIndex < rows; ++rowIndex )
		{
			mfem::Vector const &row = rowsIn[ static_cast<std::size_t>( rowIndex ) ];
			countedHostRead( row, __LINE__ );
			std::size_t const base =
				static_cast<std::size_t>( rowIndex )*supportIndices.size();
			for ( std::size_t k = 0; k < supportIndices.size(); ++k )
				rowValues[ base + k ] = row( supportIndices[ k ] );
		}
	}

	void CompressedRows::compress( mfem::Vector const &row,
	                               std::vector<int> const &support )
	{
		supportIndices = support;
		rows = 1;
		rowValues.assign( supportIndices.size(), 0.0 );

		/*
		 * A ROW THAT LIVES ONLY ON THE DEVICE IS GATHERED THERE.
		 *
		 * The plasma-current row is the case: under a resident iterate
		 * assembleCurrentRow() leaves it device-valid, full length, and this
		 * reads a support's worth of it -- a few thousand entries against the
		 * row's whole vector. The values are the same doubles either way, so
		 * the compressed row, and every dot against it, is bit-unchanged.
		 */
		mfem::Memory<mfem::real_t> const &memory = row.GetMemory();
		if ( memory.DeviceIsValid() && !memory.HostIsValid()
		     && !supportIndices.empty() )
		{
			mfem::Array<int> indices( static_cast<int>( supportIndices.size() ) );
			indices.UseDevice( true );
			{
				int *const host = indices.HostWrite();
				for ( std::size_t k = 0; k < supportIndices.size(); ++k )
					host[ k ] = supportIndices[ k ];
			}
			mfem::Vector gathered;
			if ( gatherOnDevice( row, indices, gathered ) )
			{
				countedHostRead( gathered, __LINE__ );
				for ( std::size_t k = 0; k < supportIndices.size(); ++k )
					rowValues[ k ] = gathered( static_cast<int>( k ) );
				return;
			}
		}

		countedHostRead( row, __LINE__ );
		for ( std::size_t k = 0; k < supportIndices.size(); ++k )
			rowValues[ k ] = row( supportIndices[ k ] );
	}

	int CompressedRows::rowCount() const
	{
		return rows;
	}

	std::vector<int> const &CompressedRows::support() const
	{
		return supportIndices;
	}

	void CompressedRows::gather( mfem::Vector const &v,
	                             std::vector<double> &out ) const
	{
		countedHostRead( v, __LINE__ );
		out.resize( supportIndices.size() );
		for ( std::size_t k = 0; k < supportIndices.size(); ++k )
			out[ k ] = v( supportIndices[ k ] );
	}

	std::vector<double> const &CompressedRows::values() const
	{
		return rowValues;
	}

	double CompressedRows::dot( int row,
	                            std::vector<double> const &gathered ) const
	{
		std::size_t const m = supportIndices.size();
		if ( gathered.size() != m )
			throw std::logic_error(
				"meq::CompressedRows::dot: the gathered vector is not the "
				"support's length -- it was gathered against a different row "
				"set" );
		if ( row < 0 || row >= rows )
			throw std::logic_error(
				"meq::CompressedRows::dot: no such row" );

		// ASCENDING, which is what makes this bit-identical to the dense loop:
		// the surviving terms arrive in the same order and the dropped ones
		// contributed exactly 0.0. See the class comment.
		double total = 0.0;
		std::size_t const base = static_cast<std::size_t>( row )*m;
		for ( std::size_t k = 0; k < m; ++k )
			total += rowValues[ base + k ]*gathered[ k ];
		return total;
	}

	double CompressedRows::dot( int row, mfem::Vector const &v,
	                            std::vector<double> &scratch ) const
	{
		gather( v, scratch );
		return dot( row, scratch );
	}

	ConstantStabilization::ConstantStabilization( double tauIn )
		: tauValue( tauIn )
	{
	}

	bool ConstantStabilization::IsConstant() const
	{
		return true;
	}

	mfem::real_t ConstantStabilization::Eval( mfem::real_t, mfem::real_t, mfem::real_t,
	                                          mfem::real_t,
	                                          mfem::ElementTransformation & ) const
	{
		mfem::HDGStabilizationRule rule;
		GetRule( rule );
		// A constant rule reads no coordinate.
		return rule.Eval( nullptr );
	}

	bool ConstantStabilization::GetRule( mfem::HDGStabilizationRule &rule ) const
	{
		rule.c0 = static_cast<mfem::real_t>( tauValue );
		rule.coord = -1;
		rule.floor = 0.0;
		return true;
	}

	double ConstantStabilization::tau() const
	{
		return tauValue;
	}

	DiffusionScaledStabilization::DiffusionScaledStabilization( double tau0In,
	                                                            double floorRadiusIn )
		: tau0Value( tau0In ),
		  floorRadiusValue( floorRadiusIn )
	{
		if ( !( std::isfinite( floorRadiusIn ) && floorRadiusIn > 0.0 ) )
			throw std::invalid_argument( "meq::DiffusionScaledStabilization: the floor radius R_f in tau = tau0/max( R, R_f ) is "
			                             + std::to_string( floorRadiusIn ) + ", and it must be a finite length > 0; "
			                             "R_f = 0 is the unbounded tau0/R, which costs q half an order on a mesh reaching "
			                             "the axis (MEASUREMENTS.md M-290)" );
	}

	bool DiffusionScaledStabilization::IsConstant() const
	{
		return true;
	}

	double DiffusionScaledStabilization::at( double radius ) const
	{
		mfem::HDGStabilizationRule rule;
		GetRule( rule );
		mfem::real_t const point = static_cast<mfem::real_t>( radius );
		return static_cast<double>( rule.Eval( &point ) );
	}

	bool DiffusionScaledStabilization::GetRule( mfem::HDGStabilizationRule &rule ) const
	{
		rule.c0 = static_cast<mfem::real_t>( tau0Value );
		rule.coord = 0;
		rule.floor = static_cast<mfem::real_t>( floorRadiusValue );
		return true;
	}

	mfem::real_t DiffusionScaledStabilization::Eval( mfem::real_t, mfem::real_t, mfem::real_t,
	                                                 mfem::real_t,
	                                                 mfem::ElementTransformation &tr ) const
	{
		// Stack storage: this is on the element-local hot path -- the
		// nonlinear residual calls it per face point per evaluation -- and a
		// default Vector would allocate there.
		mfem::real_t xData[ 3 ];
		mfem::Vector x( xData, tr.GetSpaceDim() );
		tr.Transform( tr.GetIntPoint(), x );
		mfem::HDGStabilizationRule rule;
		GetRule( rule );
		return rule.Eval( xData );
	}

	double DiffusionScaledStabilization::tau0() const
	{
		return tau0Value;
	}

	double DiffusionScaledStabilization::floorRadius() const
	{
		return floorRadiusValue;
	}

	SourceIntegrator::SourceIntegrator( Source const &sourceIn, int extraOrderIn )
		: source( &sourceIn ),
		  normalised( dynamic_cast< NormalisedSource const * >( &sourceIn ) ),
		  extraOrder( extraOrderIn )
	{
	}

	void SourceIntegrator::setFieldLinearisation( FieldLinearisation const *choice )
	{
		fieldLinearisation = choice;
	}

	void SourceIntegrator::setLinearisationChoice( LinearisationChoice const *choice )
	{
		linearisationChoice = choice;
	}

	void SourceIntegrator::setPlasmaComponent( PlasmaComponent const *component )
	{
		plasmaComponent = component;
	}

	void SourceIntegrator::setCutPlasmaEdge( CutPlasmaEdge const *settings )
	{
		cutEdge = settings;
	}

	bool SourceIntegrator::cutRuleApplies() const
	{
		return cutEdge != nullptr && cutEdge->enabled && normalised != nullptr
		       && normalised->plasmaSupport()
		       && normalised->plasmaSupportShape() == PlasmaSupportShape::OneSided;
	}

	namespace
	{
		/// The shapes of @a el at the degree-k Bernstein lattice of @a rule,
		/// count x dof, row-major.
		std::vector< mfem::real_t > latticeShapesOf( mfem::FiniteElement const &el,
		                                             CutRule< mfem::real_t > const &rule )
		{
			int const dof = el.GetDof();
			int const count = rule.coefficientCount();
			std::vector< mfem::real_t > table( static_cast< std::size_t >( count*dof ) );
			mfem::Vector shape( dof );
			mfem::IntegrationPoint ip;
			for ( int q = 0; q < count; ++q )
			{
				mfem::real_t x = 0;
				mfem::real_t y = 0;
				rule.latticePoint( q, x, y );
				ip.Set2( x, y );
				el.CalcShape( ip, shape );
				for ( int i = 0; i < dof; ++i )
					table[ static_cast< std::size_t >( q*dof + i ) ] = shape( i );
			}
			return table;
		}
	}

	namespace
	{
		/// meq::CutRule built once at each degree of @a space under
		/// @a settings, so that a construction it cannot take is refused
		/// before any assembly; std::invalid_argument naming the degree. A
		/// degree the rule is not for at all (outside 1 to 12) is
		/// checkCutPlasmaEdge()'s to refuse, when the rule is switched on.
		void probeCutRule( mfem::FiniteElementSpace const &space, CutPlasmaEdge const &settings, int extraOrder )
		{
			std::vector< int > degrees;
			for ( int e = 0; e < space.GetNE(); ++e )
			{
				int const degree = space.GetFE( e )->GetOrder();
				if ( degree < 1 || degree > 12
				     || std::find( degrees.begin(), degrees.end(), degree ) != degrees.end() )
					continue;
				degrees.push_back( degree );
				try
				{
					CutRule< mfem::real_t > const probe( degree, cutRuleOptions( settings, degree, extraOrder ) );
				}
				catch ( std::invalid_argument const &refusal )
				{
					throw std::invalid_argument( std::string( "meq::GradShafranovSolver::setCutPlasmaEdge: at degree " )
					                             + std::to_string( degree ) + ", " + refusal.what() );
				}
			}
		}
	}

	CutRuleOptions< mfem::real_t > cutRuleOptions( CutPlasmaEdge const &settings, int degree, int extraOrder )
	{
		/*
		 * EVERY ORDER, DEPTH AND TOLERANCE FROM settings, OR DERIVED, AND NO
		 * LITERAL HERE (EDGE-NEWTON-PLAN.md section 4.5). CutRuleOptions::
		 * defaults() supplies what is derived from the working precision --
		 * the depth, R5's tolerance and R1's guards -- and both orders from
		 * the uncut rule's degree, 2k + extraOrder (SourceIntegrator::rule()
		 * less the transformation's own order, which an affine element does
		 * not have): the volume rules integrate to it, and the interface is
		 * resolved to it, so the two move together with extraOrder.
		 */
		int const uncutDegree = 2*degree + extraOrder;
		CutRuleOptions< mfem::real_t > options = CutRuleOptions< mfem::real_t >::defaults();
		options.interfaceOrder = settings.interfaceOrder.value_or( uncutDegree );
		options.gaussPoints = cutGaussPoints( settings.volumeDegree.value_or( uncutDegree ), options.interfaceOrder );
		if ( settings.maximumDepth )
			options.maximumDepth = *settings.maximumDepth;
		if ( settings.interfaceTolerance )
			options.interfaceTolerance = static_cast< mfem::real_t >( *settings.interfaceTolerance );
		return options;
	}

	void SourceIntegrator::buildCutTables( mfem::FiniteElementSpace const &space )
	{
		/*
		 * ONCE PER SPACE, SO THAT ASSEMBLY BUILDS NOTHING. An L2 collection
		 * hands every element of one geometry and order the same
		 * FiniteElement, so this is one table per degree on a triangle mesh,
		 * and the lookup during assembly is a comparison or two. Assembly is
		 * threaded, so these are read-only from there on.
		 */
		cutTables.clear();
		CutPlasmaEdge const settings = cutEdge ? *cutEdge : CutPlasmaEdge{};
		std::vector< std::shared_ptr< CutRule< mfem::real_t > const > > rules;
		for ( int e = 0; e < space.GetNE(); ++e )
		{
			mfem::FiniteElement const *el = space.GetFE( e );
			bool known = false;
			for ( CutTable const &table : cutTables )
				known = known || table.element == el;
			if ( known )
				continue;
			int const degree = el->GetOrder();
			std::shared_ptr< CutRule< mfem::real_t > const > rule;
			for ( auto const &candidate : rules )
				if ( candidate->degree() == degree )
					rule = candidate;
			if ( !rule )
			{
				rule = std::make_shared< CutRule< mfem::real_t > const >(
					degree, cutRuleOptions( settings, degree, extraOrder ) );
				rules.push_back( rule );
			}
			cutTables.push_back( { el, degree, latticeShapesOf( *el, *rule ), rule } );
		}
	}

	CutClass SourceIntegrator::cutElement( mfem::FiniteElement const &el,
	                                       mfem::Vector const &elfun,
	                                       CutQuadrature< mfem::real_t > &rule, int element ) const
	{
		return certify( el, elfun, &rule, element );
	}

	CutClass SourceIntegrator::classifyElement( mfem::FiniteElement const &el,
	                                            mfem::Vector const &elfun, int element ) const
	{
		if ( !cutRuleApplies() )
			return CutClass::Inside;
		return certify( el, elfun, nullptr, element );
	}

	void SourceIntegrator::setXPointSplit( XPointSplit const *split )
	{
		xPointSplit = split;
	}

	CutClass SourceIntegrator::certify( mfem::FiniteElement const &el,
	                                    mfem::Vector const &elfun,
	                                    CutQuadrature< mfem::real_t > *rule, int element ) const
	{
		/*
		 * THE LEVEL SET IS THE ELEMENT'S OWN psi_h, s( psi_h|_K - psi_b ), in
		 * Bernstein form: its values at the degree-k lattice, by the element's
		 * own shapes, through the lattice's inverse Bernstein Vandermonde.
		 * EDGE-NEWTON-PLAN.md section 1.2 says why this field and no other.
		 * The edge is the support test's own, supportBoundary(), with
		 * s the sign of the span the test multiplies by.
		 */
		CutTable const *table = nullptr;
		for ( CutTable const &candidate : cutTables )
			if ( candidate.element == &el )
				table = &candidate;
		CutTable local;
		if ( table == nullptr )
		{
			// Not built for this space: correct, and slow.
			local.element = &el;
			local.degree = el.GetOrder();
			local.rule = std::make_shared< CutRule< mfem::real_t > const >(
				local.degree, cutRuleOptions( cutEdge ? *cutEdge : CutPlasmaEdge{}, local.degree, extraOrder ) );
			local.latticeShape = latticeShapesOf( el, *local.rule );
			table = &local;
		}

		double const boundary = normalised->supportBoundary();
		double const sign = normalised->supportAxis() - boundary > 0.0 ? 1.0 : -1.0;
		if ( xPointSplit != nullptr && element >= 0 && element == xPointSplit->element )
		{
			thread_local CutQuadrature< mfem::real_t > split;
			CutQuadrature< mfem::real_t > &out = rule ? *rule : split;
			return certifySplit( el, elfun, *table->rule, sign, boundary, out );
		}
		int const dof = el.GetDof();
		int const count = table->rule->coefficientCount();
		std::array< mfem::real_t, 128 > values{};
		std::array< mfem::real_t, 128 > coefficients{};
		mfem::real_t const *const u = elfun.GetData();
		for ( int q = 0; q < count; ++q )
		{
			mfem::real_t psi = 0;
			for ( int i = 0; i < dof; ++i )
				psi += table->latticeShape[ static_cast< std::size_t >( q*dof + i ) ]*u[ i ];
			values[ static_cast< std::size_t >( q ) ] = static_cast< mfem::real_t >( sign*( psi - boundary ) );
		}
		table->rule->bernsteinFromLattice( values.data(), coefficients.data() );
		// The certificate first: on the elements it calls uncut, which is
		// almost all of them, no rule is built. build() reads the same
		// certificate, so the two cannot disagree (CutRuleTests).
		CutClass const certified = table->rule->classify( coefficients.data() );
		if ( rule == nullptr )
			return certified;
		if ( certified != CutClass::Cut )
		{
			rule->inside.clear();
			rule->outside.clear();
			rule->surface.clear();
			rule->classification = certified;
			return certified;
		}
		return table->rule->build( coefficients.data(), *rule );
	}

	CutClass SourceIntegrator::certifySplit( mfem::FiniteElement const &el, mfem::Vector const &elfun,
	                                         CutRule< mfem::real_t > const &cutRule, double sign, double boundary,
	                                         CutQuadrature< mfem::real_t > &rule ) const
	{
		/*
		 * EDGE-NEWTON-PLAN.md SECTION 1.6 ON THE X-POINT ELEMENT. The reference
		 * triangle is clipped by the dividing line, the half-plane
		 * normal . ( xi - x_X ) > 0 being the core's; each side is fanned into
		 * triangles, and the triangles holding x_X are split four ways
		 * XPointSplit::levels times -- the graded rule, since the edge term's
		 * 1/|grad psi_h| peaks within |grad psi_h( x_X )|/|H| of the saddle,
		 * which no fixed interface element resolves. On the core's side every
		 * leaf is cut as an element is, its level set the element's own
		 * polynomial restricted to it, and its rule mapped back; the private
		 * side goes whole to the outside rule, F_out, as a region outside the
		 * plasma does. A surface weight is in the leaf's reference arc length,
		 * so it is mapped by |A t|, t the unit tangent there.
		 */
		using Vertex = std::array< double, 2 >;
		using Triangle = std::array< Vertex, 3 >;
		XPointSplit const &split = *xPointSplit;
		auto side = [ & ]( Vertex const &p )
		{
			return split.normalX*( p[ 0 ] - split.x ) + split.normalY*( p[ 1 ] - split.y );
		};
		// Sutherland-Hodgman against one half-plane, then a fan.
		auto clipped = [ & ]( double orientation )
		{
			std::array< Vertex, 3 > const corners{ Vertex{ 0.0, 0.0 }, Vertex{ 1.0, 0.0 }, Vertex{ 0.0, 1.0 } };
			std::vector< Vertex > polygon;
			for ( int i = 0; i < 3; ++i )
			{
				Vertex const &a = corners[ static_cast< std::size_t >( i ) ];
				Vertex const &b = corners[ static_cast< std::size_t >( ( i + 1 )%3 ) ];
				double const da = orientation*side( a );
				double const db = orientation*side( b );
				if ( da >= 0.0 )
					polygon.push_back( a );
				if ( ( da > 0.0 && db < 0.0 ) || ( da < 0.0 && db > 0.0 ) )
				{
					double const t = da/( da - db );
					polygon.push_back( Vertex{ a[ 0 ] + t*( b[ 0 ] - a[ 0 ] ), a[ 1 ] + t*( b[ 1 ] - a[ 1 ] ) } );
				}
			}
			std::vector< Triangle > fan;
			for ( std::size_t i = 1; i + 1 < polygon.size(); ++i )
				fan.push_back( Triangle{ polygon[ 0 ], polygon[ i ], polygon[ i + 1 ] } );
			return fan;
		};
		auto area = []( Triangle const &t )
		{
			return ( t[ 1 ][ 0 ] - t[ 0 ][ 0 ]  )*( t[ 2 ][ 1 ] - t[ 0 ][ 1 ] )
			       - ( t[ 2 ][ 0 ] - t[ 0 ][ 0 ] )*( t[ 1 ][ 1 ] - t[ 0 ][ 1 ] );
		};
		auto holdsSaddle = [ & ]( Triangle const &t )
		{
			// Barycentric coordinates of x_X, with a margin of round-off: x_X is
			// on the dividing line, so on an edge of the clipped pieces.
			double const whole = area( t );
			double const margin = -1.0e3*std::numeric_limits< double >::epsilon()*std::abs( whole );
			for ( int i = 0; i < 3; ++i )
			{
				Triangle sub = t;
				sub[ static_cast< std::size_t >( i ) ] = Vertex{ split.x, split.y };
				if ( area( sub )*whole < margin*std::abs( whole ) )
					return false;
			}
			return true;
		};
		auto graded = [ & ]( std::vector< Triangle > pieces )
		{
			for ( int level = 0; level < split.levels; ++level )
			{
				std::vector< Triangle > next;
				for ( Triangle const &t : pieces )
				{
					if ( !holdsSaddle( t ) )
					{
						next.push_back( t );
						continue;
					}
					auto mid = []( Vertex const &a, Vertex const &b )
					{
						return Vertex{ 0.5*( a[ 0 ] + b[ 0 ] ), 0.5*( a[ 1 ] + b[ 1 ] ) };
					};
					Vertex const m01 = mid( t[ 0 ], t[ 1 ] ), m12 = mid( t[ 1 ], t[ 2 ] ), m20 = mid( t[ 2 ], t[ 0 ] );
					next.push_back( Triangle{ t[ 0 ], m01, m20 } );
					next.push_back( Triangle{ m01, t[ 1 ], m12 } );
					next.push_back( Triangle{ m20, m12, t[ 2 ] } );
					next.push_back( Triangle{ m01, m12, m20 } );
				}
				pieces.swap( next );
			}
			return pieces;
		};

		rule.inside.clear();
		rule.outside.clear();
		rule.surface.clear();
		int const dof = el.GetDof();
		int const count = cutRule.coefficientCount();
		mfem::Vector shape( dof );
		mfem::DenseMatrix dshape( dof, 2 );
		mfem::IntegrationPoint ip;
		std::array< mfem::real_t, 128 > values{};
		std::array< mfem::real_t, 128 > coefficients{};
		mfem::IntegrationRule const &whole = mfem::IntRules.Get( mfem::Geometry::TRIANGLE, 2*el.GetOrder() + extraOrder );
		auto wholeTo = [ & ]( Triangle const &t, std::vector< CutVolumePoint< mfem::real_t > > &into )
		{
			double const jacobian = std::abs( area( t ) );
			for ( int q = 0; q < whole.GetNPoints(); ++q )
			{
				mfem::IntegrationPoint const &g = whole.IntPoint( q );
				into.push_back( { static_cast< mfem::real_t >( t[ 0 ][ 0 ] + g.x*( t[ 1 ][ 0 ] - t[ 0 ][ 0 ] )
				                                              + g.y*( t[ 2 ][ 0 ] - t[ 0 ][ 0 ] ) ),
				                  static_cast< mfem::real_t >( t[ 0 ][ 1 ] + g.x*( t[ 1 ][ 1 ] - t[ 0 ][ 1 ] )
				                                              + g.y*( t[ 2 ][ 1 ] - t[ 0 ][ 1 ] ) ),
				                  static_cast< mfem::real_t >( g.weight*jacobian ) } );
			}
		};
		for ( Triangle const &t : graded( clipped( 1.0 ) ) )
		{
			double const a00 = t[ 1 ][ 0 ] - t[ 0 ][ 0 ], a01 = t[ 2 ][ 0 ] - t[ 0 ][ 0 ];
			double const a10 = t[ 1 ][ 1 ] - t[ 0 ][ 1 ], a11 = t[ 2 ][ 1 ] - t[ 0 ][ 1 ];
			double const jacobian = std::abs( a00*a11 - a01*a10 );
			auto toElement = [ & ]( double u, double v )
			{
				return Vertex{ t[ 0 ][ 0 ] + a00*u + a01*v, t[ 0 ][ 1 ] + a10*u + a11*v };
			};
			for ( int q = 0; q < count; ++q )
			{
				mfem::real_t u = 0;
				mfem::real_t v = 0;
				cutRule.latticePoint( q, u, v );
				Vertex const at = toElement( u, v );
				ip.Set2( at[ 0 ], at[ 1 ] );
				el.CalcShape( ip, shape );
				values[ static_cast< std::size_t >( q ) ] = static_cast< mfem::real_t >( sign*( ( shape*elfun ) - boundary ) );
			}
			cutRule.bernsteinFromLattice( values.data(), coefficients.data() );
			CutQuadrature< mfem::real_t > leaf;
			CutClass const c = cutRule.classify( coefficients.data() );
			if ( c == CutClass::Inside )
			{
				wholeTo( t, rule.inside );
				continue;
			}
			if ( c == CutClass::Outside )
			{
				wholeTo( t, rule.outside );
				continue;
			}
			cutRule.build( coefficients.data(), leaf );
			for ( auto const *from : { &leaf.inside, &leaf.outside } )
				for ( auto const &p : *from )
				{
					Vertex const at = toElement( p.x, p.y );
					( from == &leaf.inside ? rule.inside : rule.outside )
						.push_back( { static_cast< mfem::real_t >( at[ 0 ] ), static_cast< mfem::real_t >( at[ 1 ] ),
						              static_cast< mfem::real_t >( p.weight*jacobian ) } );
				}
			for ( auto const &p : leaf.surface )
			{
				Vertex const at = toElement( p.x, p.y );
				ip.Set2( at[ 0 ], at[ 1 ] );
				el.CalcDShape( ip, dshape );
				double gx = 0.0;
				double gy = 0.0;
				for ( int i = 0; i < dof; ++i )
				{
					gx += dshape( i, 0 )*elfun( i );
					gy += dshape( i, 1 )*elfun( i );
				}
				// The level set's gradient in the leaf's coordinates, A^T g, and
				// the unit tangent there, mapped.
				double const lu = a00*gx + a10*gy;
				double const lv = a01*gx + a11*gy;
				double const norm = std::hypot( lu, lv );
				double const tu = -lv/norm;
				double const tv = lu/norm;
				double const stretch = std::hypot( a00*tu + a01*tv, a10*tu + a11*tv );
				auto mapped = p;
				mapped.x = static_cast< mfem::real_t >( at[ 0 ] );
				mapped.y = static_cast< mfem::real_t >( at[ 1 ] );
				mapped.weight = static_cast< mfem::real_t >( p.weight*stretch );
				// The normal by A^-T, its sense kept.
				double const nx = a11*p.normalX - a10*p.normalY;
				double const ny = -a01*p.normalX + a00*p.normalY;
				double const nn = std::hypot( nx, ny )*( a00*a11 - a01*a10 > 0.0 ? 1.0 : -1.0 );
				mapped.normalX = static_cast< mfem::real_t >( nx/nn );
				mapped.normalY = static_cast< mfem::real_t >( ny/nn );
				rule.surface.push_back( mapped );
			}
		}
		for ( Triangle const &t : clipped( -1.0 ) )
			wholeTo( t, rule.outside );

		CutClass const classification = rule.inside.empty() ? CutClass::Outside
		                                 : ( rule.outside.empty() && rule.surface.empty() ? CutClass::Inside
		                                                                                 : CutClass::Cut );
		rule.classification = classification;
		return classification;
	}

	namespace
	{
		/*
		 * A CUT ELEMENT'S SUMS, COMPENSATED. A cut element carries thousands of
		 * points -- 1152, 3200 and 7200 at the derived construction at
		 * k = 1, 2, 3 -- and a plain running sum in real_t gathers round-off as
		 * their number: in single that is what CE-1's element check read,
		 * growing with the Gauss count (M-429). Neumaier's compensated
		 * summation keeps a second real_t per entry and reads as a double
		 * accumulator does, to the printed digit; it is kept rather than a
		 * double accumulator because CE-6's kernels sum the same way on a
		 * consumer GPU, whose FP64 runs at 1/32 rate, and rather than pairwise
		 * summation, which measured the same cost within 2x the error and
		 * wants log N partial sums per entry.
		 */
		class CompensatedSum
		{
			public:
				explicit CompensatedSum( int sizeIn )
					: size( sizeIn ), sum( static_cast< std::size_t >( sizeIn ), 0 ),
					  compensation( static_cast< std::size_t >( sizeIn ), 0 )
				{
				}

				/// One point's contribution, @a term[ i ] for i < size.
				void add( mfem::real_t const *term )
				{
					for ( int i = 0; i < size; ++i )
					{
						std::size_t const k = static_cast< std::size_t >( i );
						mfem::real_t const t = sum[ k ] + term[ i ];
						compensation[ k ] += std::abs( sum[ k ] ) >= std::abs( term[ i ] )
						                     ? ( sum[ k ] - t ) + term[ i ]
						                     : ( term[ i ] - t ) + sum[ k ];
						sum[ k ] = t;
					}
				}

				/// The sum, added into @a out.
				void addInto( mfem::real_t *out ) const
				{
					for ( int i = 0; i < size; ++i )
						out[ i ] += sum[ static_cast< std::size_t >( i ) ] + compensation[ static_cast< std::size_t >( i ) ];
				}

			private:
				int size;
				std::vector< mfem::real_t > sum;
				std::vector< mfem::real_t > compensation;
		};
	}

	void SourceIntegrator::assembleCutElement( mfem::FiniteElement const &el,
	                                           mfem::ElementTransformation &tr,
	                                           mfem::Vector const &elfun,
	                                           CutQuadrature< mfem::real_t > const &rule,
	                                           mfem::Vector *elvect,
	                                           mfem::DenseMatrix *elmat ) const
	{
		/*
		 * EDGE-NEWTON-PLAN.md SECTION 1.3 AND 1.4 ON ONE CUT ELEMENT.
		 *
		 * The residual: -w F phi/R over the inside rule, F the source's inside
		 * value with NO GATE -- a point within round-off of the edge would
		 * otherwise flip, a jump of w F( 0 ) -- and -w F_out phi/R over the
		 * outside rule.
		 *
		 * The Jacobian: the interior term on the inside rule, and the edge's
		 * domain derivative on the surface rule,
		 *
		 *     J^Gamma_ij = - s int [F] phi_i phi_j/( R |grad_x psi_h| ) ds_x
		 *                = - s int [F] phi_i phi_j |det J|/( R |grad_xi psi_h| ) ds_xi,
		 *
		 * the coarea form, so that the reference gradient is all it needs.
		 * [F] is zero exactly at j >= 1 and the term adds nothing there.
		 */
		int const dof = el.GetDof();
		mfem::Vector shape( dof );
		mfem::IntegrationPoint ip;
		mfem::Vector point;
		// theta of a meq::LinearisationPolicy on the interior term; one unless
		// a policy blends, so the exact derivative is unchanged to the bit.
		double const reactionWeight = linearisationChoice ? linearisationChoice->reaction : 1.0;
		CompensatedSum vectorSum( dof );
		CompensatedSum matrixSum( dof*dof );
		std::vector< mfem::real_t > term( static_cast< std::size_t >( dof*dof ) );
		auto addVector = [ & ]( double a )
		{
			mfem::real_t const scale = static_cast< mfem::real_t >( a );
			for ( int i = 0; i < dof; ++i )
				term[ static_cast< std::size_t >( i ) ] = scale*shape( i );
			vectorSum.add( term.data() );
		};
		// a v v^T column-major, as mfem::AddMult_a_VVt writes it.
		auto addMatrix = [ & ]( double a )
		{
			mfem::real_t const scale = static_cast< mfem::real_t >( a );
			for ( int j = 0; j < dof; ++j )
				for ( int i = 0; i < dof; ++i )
					term[ static_cast< std::size_t >( i + j*dof ) ] = scale*shape( i )*shape( j );
			matrixSum.add( term.data() );
		};

		for ( auto const &p : rule.inside )
		{
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			el.CalcShape( ip, shape );
			tr.Transform( ip, point );
			double const radius = point( 0 );
			double const z = point( 1 );
			double const psi = shape*elfun;
			double const weight = p.weight*tr.Weight();
			if ( elvect )
				addVector( -weight*normalised->fInsidePlasma( radius, z, psi )/radius );
			if ( elmat )
				addMatrix( -reactionWeight*weight*normalised->dFdPsiInsidePlasma( radius, z, psi )/radius );
		}

		if ( elvect )
			for ( auto const &p : rule.outside )
			{
				ip.Set2( p.x, p.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, point );
				double const outside = normalised->fOutsidePlasma( point( 0 ), point( 1 ) );
				if ( outside == 0.0 )
					continue;
				el.CalcShape( ip, shape );
				addVector( -p.weight*tr.Weight()*outside/point( 0 ) );
			}

		double const edgeWeight = cutEdge->edgeWeight*( linearisationChoice ? linearisationChoice->edge : 1.0 );
		if ( elmat && edgeWeight != 0.0 )
		{
			double const sign = normalised->supportAxis() - normalised->supportBoundary() > 0.0 ? 1.0 : -1.0;
			mfem::DenseMatrix dshape( dof, 2 );
			for ( auto const &p : rule.surface )
			{
				ip.Set2( p.x, p.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, point );
				double const radius = point( 0 );
				double const jump = normalised->edgeJump( radius, point( 1 ) );
				if ( jump == 0.0 )
					continue;
				el.CalcShape( ip, shape );
				el.CalcDShape( ip, dshape );
				double gx = 0.0;
				double gy = 0.0;
				for ( int i = 0; i < dof; ++i )
				{
					gx += dshape( i, 0 )*elfun( i );
					gy += dshape( i, 1 )*elfun( i );
				}
				double const gradient = std::sqrt( gx*gx + gy*gy );
				addMatrix( -sign*edgeWeight*jump*std::abs( tr.Weight() )*p.weight/( radius*gradient ) );
			}
		}

		if ( elvect )
			vectorSum.addInto( elvect->GetData() );
		if ( elmat )
			matrixSum.addInto( elmat->GetData() );
	}

	void SourceIntegrator::addEdgeProduct( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
	                                       mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
	                                       mfem::Vector const &direction, double weight, mfem::Vector &out ) const
	{
		/*
		 * J^Gamma direction, on assembleCutElement()'s surface rule and with
		 * its weights, so that the product is the matrix Newton factorises
		 * applied to a vector: -s theta_Gamma int [F] phi_i v/( R |grad psi_h| ).
		 */
		double const edgeWeight = weight*cutEdge->edgeWeight;
		if ( edgeWeight == 0.0 )
			return;
		int const dof = el.GetDof();
		double const sign = normalised->supportAxis() - normalised->supportBoundary() > 0.0 ? 1.0 : -1.0;
		mfem::Vector shape( dof );
		mfem::DenseMatrix dshape( dof, 2 );
		mfem::IntegrationPoint ip;
		mfem::Vector point;
		for ( auto const &p : rule.surface )
		{
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			tr.Transform( ip, point );
			double const radius = point( 0 );
			double const jump = normalised->edgeJump( radius, point( 1 ) );
			if ( jump == 0.0 )
				continue;
			el.CalcShape( ip, shape );
			el.CalcDShape( ip, dshape );
			double gx = 0.0;
			double gy = 0.0;
			for ( int i = 0; i < dof; ++i )
			{
				gx += dshape( i, 0 )*elfun( i );
				gy += dshape( i, 1 )*elfun( i );
			}
			double const factor = -sign*edgeWeight*jump*std::abs( tr.Weight() )*p.weight
			                      /( radius*std::sqrt( gx*gx + gy*gy ) )*( shape*direction );
			out.Add( factor, shape );
		}
	}

	double SourceIntegrator::edgeWeight() const
	{
		return cutEdge->edgeWeight*( linearisationChoice ? linearisationChoice->edge : 1.0 );
	}

	double SourceIntegrator::edgeSign() const
	{
		return normalised->supportAxis() - normalised->supportBoundary() > 0.0 ? 1.0 : -1.0;
	}

	void SourceIntegrator::integrateCutBorder( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
	                                           mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
	                                           std::function< double( double, double, double ) > const &inside,
	                                           std::function< double( double, double ) > const *edge,
	                                           mfem::Vector &local, double &total ) const
	{
		/*
		 * A BORDER INTEGRATES OVER THE PLASMA, SO IT GAINS AN EDGE PART AS THE
		 * RESIDUAL DOES (EDGE-NEWTON-PLAN.md section 1.5): the edge moves
		 * outward at V_n = s( dpsi_h - dpsi_b )/|grad psi_h|, so by Reynolds'
		 * transport theorem d int_{Omega_p} g/R = int ( dg )/R + int_Gamma
		 * [g] V_n/R ds. The surface rule's coarea form, as J^Gamma's in
		 * assembleCutElement(): ds_x/|grad_x psi_h| = |det J| ds_xi/|grad_xi psi_h|.
		 */
		int const dof = el.GetDof();
		mfem::Vector shape( dof );
		mfem::IntegrationPoint ip;
		mfem::Vector point;
		CompensatedSum vectorSum( dof + 1 );
		std::vector< mfem::real_t > term( static_cast< std::size_t >( dof + 1 ) );
		auto add = [ & ]( double a )
		{
			for ( int i = 0; i < dof; ++i )
				term[ static_cast< std::size_t >( i ) ] = static_cast< mfem::real_t >( a*shape( i ) );
			term[ static_cast< std::size_t >( dof ) ] = static_cast< mfem::real_t >( a );
			vectorSum.add( term.data() );
		};
		for ( auto const &p : rule.inside )
		{
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			el.CalcShape( ip, shape );
			tr.Transform( ip, point );
			double const value = inside( point( 0 ), point( 1 ), shape*elfun );
			if ( value != 0.0 )
				add( p.weight*tr.Weight()*value/point( 0 ) );
		}
		double const weight = edge ? edgeSign()*edgeWeight()*cutEdge->borderEdgeWeight : 0.0;
		if ( weight != 0.0 )
		{
			mfem::DenseMatrix dshape( dof, 2 );
			for ( auto const &p : rule.surface )
			{
				ip.Set2( p.x, p.y );
				tr.SetIntPoint( &ip );
				tr.Transform( ip, point );
				double const radius = point( 0 );
				double const jump = ( *edge )( radius, point( 1 ) );
				if ( jump == 0.0 )
					continue;
				el.CalcShape( ip, shape );
				el.CalcDShape( ip, dshape );
				double gx = 0.0;
				double gy = 0.0;
				for ( int i = 0; i < dof; ++i )
				{
					gx += dshape( i, 0 )*elfun( i );
					gy += dshape( i, 1 )*elfun( i );
				}
				add( weight*jump*std::abs( tr.Weight() )*p.weight/( radius*std::sqrt( gx*gx + gy*gy ) ) );
			}
		}
		std::vector< mfem::real_t > sums( static_cast< std::size_t >( dof + 1 ), mfem::real_t( 0 ) );
		vectorSum.addInto( sums.data() );
		for ( int i = 0; i < dof; ++i )
			local( i ) += sums[ static_cast< std::size_t >( i ) ];
		total += static_cast< double >( sums[ static_cast< std::size_t >( dof ) ] );
	}

	double SourceIntegrator::edgeShareOf( mfem::FiniteElement const &el, mfem::ElementTransformation &tr,
	                                      mfem::Vector const &elfun, CutQuadrature< mfem::real_t > const &rule,
	                                      double size ) const
	{
		int const dof = el.GetDof();
		mfem::DenseMatrix dshape( dof, 2 );
		mfem::DenseMatrix physical( dof, 2 );
		mfem::IntegrationPoint ip;
		mfem::Vector point;
		double largest = 0.0;
		for ( auto const &p : rule.surface )
		{
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			tr.Transform( ip, point );
			el.CalcPhysDShape( tr, physical );
			double gx = 0.0;
			double gy = 0.0;
			for ( int i = 0; i < dof; ++i )
			{
				gx += physical( i, 0 )*elfun( i );
				gy += physical( i, 1 )*elfun( i );
			}
			double const gradient = std::sqrt( gx*gx + gy*gy );
			if ( gradient > 0.0 )
				largest = std::max( largest, std::abs( normalised->edgeJump( point( 0 ), point( 1 ) ) )*size/gradient );
		}
		return largest;
	}

	bool SourceIntegrator::elementCarriesPlasma( int element ) const
	{
		// The constant true when no fill is live, which is every solve that did
		// not ask for a connectivity test -- so the branch is one predictable
		// comparison and nothing existing moves.
		return plasmaComponent == nullptr || plasmaComponent->holds( element );
	}

	void SourceIntegrator::setConductorField( ConductorField const *conductors )
	{
		conductorFieldShift = conductors;
		conductorCache.clear();
		cacheOffset.clear();
	}

	void SourceIntegrator::buildConductorCache(
		mfem::FiniteElementSpace const &space )
	{
		/*
		 * psi_c AT EVERY QUADRATURE POINT, ONCE PER MESH, AND WITHOUT IT THE
		 * SPLIT IS NOT WORTH HAVING.
		 *
		 * sourceValue() and the Jacobian both need psi_c at every quadrature
		 * point of every element, on every residual and every gradient. For a
		 * machine with 23 RECTANGLES that is 23 cross-section quadratures per
		 * point -- of order 1e4 Carlson evaluations -- against 23 for the same
		 * machine as filaments. Uncached, the rectangle case alone buys back
		 * the element-count saving the whole split exists for, many times over.
		 *
		 * The cache is legitimate rather than a trick: the conductor currents
		 * do not move during a forward solve, only the profile scale does, so
		 * psi_c at a FIXED point is a precompute. The rule below is the same
		 * `rule()` both loops use, so the points are identical by construction
		 * rather than by agreement.
		 *
		 * THREADED, AND IT IS THE EASY KIND. Each element writes its own
		 * disjoint slice and reads nothing another writes, so there is no
		 * reduction and no contention -- the same shape as the five plasma
		 * loops that build the border (CLAUDE_HDGGS.md, *MEQ's own threaded
		 * loops*). The one hazard is MFEM's:
		 * Mesh::GetElementTransformation( int ) hands out SHARED SCRATCH, so
		 * this uses the caller-supplied overload into a per-thread object,
		 * which is the rule CLAUDE.md records and which cost this project six
		 * call sites once already.
		 */
		conductorCache.clear();
		cacheOffset.clear();
		if ( !conductorFieldShift )
			return;

		mfem::Mesh &mesh = *space.GetMesh();
		int const elements = mesh.GetNE();
		cacheOffset.assign( static_cast< std::size_t >( elements ) + 1, 0 );

		// Sizes first, serially: the offsets are a prefix sum and the rule
		// lookup is a cheap table read.
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation shapeOnly;
			mesh.GetElementTransformation( e, &shapeOnly );
			cacheOffset[ static_cast< std::size_t >( e ) + 1 ]
				= cacheOffset[ static_cast< std::size_t >( e ) ]
				  + rule( el, shapeOnly ).GetNPoints();
		}

		conductorCache.assign(
			static_cast< std::size_t >(
				cacheOffset[ static_cast< std::size_t >( elements ) ] ), 0.0 );

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &el = *space.GetFE( e );

			// PER THREAD, not the mesh's own. See the note above.
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );

			mfem::IntegrationRule const &ir = rule( el, transformation );
			std::size_t const base
				= static_cast< std::size_t >(
					cacheOffset[ static_cast< std::size_t >( e ) ] );

			mfem::Vector point;
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				transformation.SetIntPoint( &ip );
				transformation.Transform( ip, point );
				conductorCache[ base + static_cast< std::size_t >( i ) ]
					= conductorFieldShift->psi( point( 0 ), point( 1 ) );
			}
		}
	}

	std::vector< double > const &SourceIntegrator::conductorCacheValues() const
	{
		return conductorCache;
	}

	std::vector< int > const &SourceIntegrator::conductorCacheOffsets() const
	{
		return cacheOffset;
	}

	bool SourceIntegrator::adoptConductorCache(
		mfem::FiniteElementSpace const &space,
		std::vector< double > const &values,
		std::vector< int > const &offsets )
	{
		/*
		 * THE OFFSETS ARE THE CHECK, AND THEY ARE A STRONGER ONE THAN THE
		 * SIGNATURE CAN BE.
		 *
		 * A cache's signature covers the mesh, the degree and the conductors,
		 * which is everything that decides WHERE psi_c was evaluated -- except
		 * the quadrature rule, which `rule()` derives from the element, the
		 * transformation and this integrator's own extra order. Raise that
		 * order and the points move while every field of the signature stays
		 * put, so the values would be read at the wrong points of the right
		 * elements: individually plausible numbers, and a solve that converges.
		 *
		 * Recomputing the offsets costs one table lookup per element, which is
		 * nothing against the thing being avoided, so this is checked rather
		 * than assumed.
		 */
		if ( !conductorFieldShift )
			return false;

		mfem::Mesh &mesh = *space.GetMesh();
		int const elements = mesh.GetNE();

		if ( offsets.size() != static_cast< std::size_t >( elements ) + 1 )
			return false;

		int running = 0;
		for ( int e = 0; e < elements; ++e )
		{
			if ( offsets[ static_cast< std::size_t >( e ) ] != running )
				return false;

			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation shapeOnly;
			mesh.GetElementTransformation( e, &shapeOnly );
			running += rule( el, shapeOnly ).GetNPoints();
		}

		if ( offsets.back() != running
		     || values.size() != static_cast< std::size_t >( running ) )
			return false;

		conductorCache = values;
		cacheOffset = offsets;
		return true;
	}

	double SourceIntegrator::conductorShiftAt( int element,
	                                           int quadraturePoint ) const
	{
		// Exactly zero with no conductor field, which is what keeps every
		// existing path bit-identical and unconditional.
		if ( conductorCache.empty() )
			return 0.0;

		return conductorCache[
			static_cast< std::size_t >(
				cacheOffset[ static_cast< std::size_t >( element ) ] )
			+ static_cast< std::size_t >( quadraturePoint ) ];
	}

	double SourceIntegrator::reaction( int element, double radius, double z, double psi,
	                                   double *dReaction ) const
	{
		if ( dReaction )
			*dReaction = 0.0;
		if ( !elementCarriesPlasma( element ) || !( radius > 0.0 ) )
			return 0.0;
		return reactionAtTotal( element, radius, z,
		                        psi + ( conductorFieldShift ? conductorFieldShift->psi( radius, z ) : 0.0 ),
		                        dReaction );
	}

	double SourceIntegrator::reactionAtTotal( int element, double radius, double z, double total,
	                                          double *dReaction ) const
	{
		if ( dReaction )
			*dReaction = 0.0;
		if ( !elementCarriesPlasma( element ) || !( radius > 0.0 ) )
			return 0.0;
		double const c = source->dFdPsi( radius, z, total )/radius;
		if ( dReaction )
		{
			double const step = 1.0e-6*( std::abs( total ) + 1.0e-3 );
			*dReaction = ( source->dFdPsi( radius, z, total + step )
			               - source->dFdPsi( radius, z, total - step ) )/( 2.0*step*radius );
		}
		return c;
	}

	double SourceIntegrator::sourceValue( double radius, double z, double psi,
	                                      int element ) const
	{
		/*
		 * THE SOURCE SEES THE TOTAL, NOT THE REMAINDER, and the caller has
		 * already added psi_c -- from the per-quadrature-point cache, because
		 * evaluating it here would be once per point per residual. See
		 * buildConductorCache(). `psi` is the physical flux on every path, and
		 * is the solved field unchanged when no conductor field is set.
		 */
		if ( elementCarriesPlasma( element ) )
			return source->f( radius, z, psi );

		// Off the plasma's component. `normalised` is null exactly when the
		// source is not a NormalisedSource, in which case it cannot have been
		// confined and no mask can have been set -- so this is unreachable
		// there, and zero would be the same answer anyway.
		return normalised ? normalised->fOutsidePlasma( radius, z ) : 0.0;
	}

	mfem::IntegrationRule const &SourceIntegrator::rule( mfem::FiniteElement const &el,
	                                                     mfem::ElementTransformation &tr ) const
	{
		// 2k for the product of the shape function with a field of the same
		// degree, plus the transformation's own weight, plus room for the fact
		// that F is not a polynomial in psi at all: Example 5's source carries
		// exp( -psi ). The residual and the Jacobian use this same rule, so
		// whatever it costs in accuracy it costs consistently and Newton still
		// converges quadratically to the answer the rule defines.
		/*
		 * AN EXPLICIT RULE WINS, AND IT IS SET ONLY WHERE IT IS THE SAME RULE.
		 *
		 * Upstream's caller-integrand batched residual REFUSES an integrator
		 * whose GetIntRule() is null -- *"an integrator that leaves
		 * Integrator::GetIntRule() null is choosing its rule per element from
		 * the element itself. Refused rather than guessed."* -- and that
		 * refusal is right: the kernel has to quadrature exactly as this
		 * function does or the two routes differ by an amount no test states.
		 *
		 * So the solver sets one, and only when the order below is the same on
		 * every element -- which is every straight-sided mesh, where OrderW()
		 * is 0. Where it is not uniform nothing is set and this expression
		 * still decides, so a curved mesh keeps the rule it always had and the
		 * batched route declines rather than integrating on a rule nobody
		 * asked for. **Where it IS set it is bit-identical by construction**,
		 * being the same IntRules.Get() this line would have returned.
		 */
		if ( mfem::IntegrationRule const *const given = GetIntRule() )
			return *given;

		int const quadratureOrder = 2*el.GetOrder() + tr.OrderW() + extraOrder;
		return mfem::IntRules.Get( el.GetGeomType(), quadratureOrder );
	}

	void SourceIntegrator::AssembleElementVector( mfem::FiniteElement const &el,
	                                              mfem::ElementTransformation &tr,
	                                              mfem::Vector const &elfun,
	                                              mfem::Vector &elvect )
	{
		int const dof = el.GetDof();
#ifdef MFEM_THREAD_SAFE
		// Local, because this runs on DarcyHybridization::MultNL()'s threaded
		// element loop. See the declaration in the header.
		mfem::Vector shape( dof );
#else
		shape.SetSize( dof );
#endif
		elvect.SetSize( dof );
		elvect = 0.0;

		/*
		 * THE CUT RULE, on an element of the plasma's component the
		 * certificate calls cut. Off -- the default -- this is one branch on a
		 * null pointer and nothing below moves. An element certified uncut
		 * falls through to today's rule and gate, which agree with it.
		 */
		if ( cutRuleApplies() && elementCarriesPlasma( tr.ElementNo ) )
		{
			thread_local CutQuadrature< mfem::real_t > cut;
			if ( cutElement( el, elfun, cut, tr.ElementNo ) == CutClass::Cut )
			{
				assembleCutElement( el, tr, elfun, cut, &elvect, nullptr );
				return;
			}
		}

		mfem::IntegrationRule const &ir = rule( el, tr );
		mfem::Vector point;

		for ( int i = 0; i < ir.GetNPoints(); ++i )
		{
			mfem::IntegrationPoint const &ip = ir.IntPoint( i );
			tr.SetIntPoint( &ip );
			el.CalcShape( ip, shape );
			tr.Transform( ip, point );

			double const radius = point( 0 );
			double const z = point( 1 );
			double const psi = shape*elfun;
			double const weight = ip.weight*tr.Weight();

			// XP-1's connectivity test, and it is an ELEMENT-level one: the
			// fill is over the element adjacency graph, so what it decides is
			// whether this element belongs to the plasma at all. Inside a
			// reached element the pointwise Psi > 0 test still runs, in the
			// source, and nothing here duplicates it.
			//
			// AND WHAT SURVIVES OUTSIDE IS NOT A ZERO. A wrapped source's f() is
			// the SUM of the plasma term and the coils, and a coil sits in the
			// vacuum region by construction -- so this asks the source, which
			// answers zero for an ordinary one and the coil term for a
			// coil-augmented one.
			elvect.Add( -weight*sourceValue( radius, z,
			                                 psi + conductorShiftAt( tr.ElementNo, i ),
			                                 tr.ElementNo )/radius, shape );
		}
	}

	void SourceIntegrator::AssembleElementGrad( mfem::FiniteElement const &el,
	                                            mfem::ElementTransformation &tr,
	                                            mfem::Vector const &elfun,
	                                            mfem::DenseMatrix &elmat )
	{
		int const dof = el.GetDof();
#ifdef MFEM_THREAD_SAFE
		mfem::Vector shape( dof );
#else
		shape.SetSize( dof );
#endif
		elmat.SetSize( dof );
		elmat = 0.0;

		/*
		 * PICARD IN THE FIELD: the reaction term is what distinguishes the two
		 * linearisations and it is the whole of this integrator's gradient, so
		 * omitting it leaves the caller with A_lin -- the flux mass, the
		 * divergence and the tau stabilisation, which live on other integrators
		 * and are untouched.
		 *
		 * BEFORE the quadrature loop rather than inside it: there is nothing to
		 * integrate, and returning here is also what makes the Picard field
		 * block independent of the plasma component, which is the structural
		 * half of meq::FieldLinearisation's argument.
		 *
		 * The residual is NOT frozen with it. See meq::FieldLinearisation.
		 */
		if ( fieldLinearisation
		     && *fieldLinearisation == FieldLinearisation::Picard )
			return;

		// The cut rule, as AssembleElementVector() takes it: the same
		// certificate from the same elfun, so the two cannot disagree.
		if ( cutRuleApplies() && elementCarriesPlasma( tr.ElementNo ) )
		{
			thread_local CutQuadrature< mfem::real_t > cut;
			if ( cutElement( el, elfun, cut, tr.ElementNo ) == CutClass::Cut )
			{
				assembleCutElement( el, tr, elfun, cut, nullptr, &elmat );
				return;
			}
		}

		mfem::IntegrationRule const &ir = rule( el, tr );
		mfem::Vector point;
		// theta of a meq::LinearisationPolicy; one unless a policy blends.
		double const reactionWeight = linearisationChoice ? linearisationChoice->reaction : 1.0;

		for ( int i = 0; i < ir.GetNPoints(); ++i )
		{
			mfem::IntegrationPoint const &ip = ir.IntPoint( i );
			tr.SetIntPoint( &ip );
			el.CalcShape( ip, shape );
			tr.Transform( ip, point );

			double const radius = point( 0 );
			double const z = point( 1 );
			double const psi = shape*elfun;
			double const weight = ip.weight*tr.Weight();

			// Whatever survives outside the plasma's component does not depend
			// on psi -- a coil current is amperes -- so the Jacobian is exactly
			// zero out there and the element contributes nothing.
			if ( !elementCarriesPlasma( tr.ElementNo ) )
				continue;

			// THE ARGUMENT IS SHIFTED EVEN THOUGH THE CHAIN-RULE FACTOR IS 1.
			// d( psi_c + psi_p )/d( psi_p ) = 1, so no factor is owed -- but
			// dFdPsi is EVALUATED AT a flux, and the flux it must be evaluated
			// at is the physical one. dF/d(psi_p) at psi_p is dF/dpsi at
			// psi_c + psi_p, and a Jacobian taken at the wrong point is the
			// defect CLAUDE.md's "A wrong Jacobian is invisible to a
			// convergence table" is about: Newton still converges, to a
			// solution of a different problem, or merely slower.
			double const totalPsi = psi + conductorShiftAt( tr.ElementNo, i );

			mfem::AddMult_a_VVt( -reactionWeight*weight*source->dFdPsi( radius, z, totalPsi )/radius,
			                     shape, elmat );
		}
	}

	namespace
	{
		/**
		 * `state` with every entry moved by one `eps` of itself, up or down by
		 * a fixed pattern: deterministic, so a run is reproducible bit for bit,
		 * and with no structure an HDG block could line up with (Knuth's
		 * multiplicative hash, one bit of it).
		 */
		void perturbByOneUlp( mfem::Vector const &state, mfem::Vector &perturbed )
		{
			perturbed.SetSize( state.Size() );
			mfem::real_t const e = std::numeric_limits<mfem::real_t>::epsilon();
			mfem::real_t const *const from = state.HostRead();
			mfem::real_t *const to = perturbed.HostWrite();
			for ( int i = 0; i < state.Size(); ++i )
			{
				unsigned const hash = static_cast<unsigned>( i )*2654435761u;
				mfem::real_t const sign = ( ( hash >> 16 ) & 1u ) != 0u ? 1 : -1;
				to[ i ] = from[ i ] + sign*e*from[ i ];
			}
		}

		/**
		 * WHEN A NEWTON SOLVE THAT HAS NOT MET ITS REQUEST HAS STILL CONVERGED:
		 * GradShafranovSolver::newtonStoppedAtRoundOff()'s rule, and the one
		 * place both Newton paths read it from, so the two cannot drift apart.
		 *
		 * @param gate      the request floored at ten eps, meq::newtonTolerance()
		 *                  of each half -- the fixed floor, used as a GATE and
		 *                  not as the stop
		 * @param previous  the residual one step back, negative at the first
		 *                  iterate
		 * @param ulp       what one ulp of every unknown moves the residual by
		 *                  at this iterate, or zero where it was not taken
		 * @param lastStep  the iteration budget is spent
		 */
		bool convergedAtRoundOff( double norm, double previous, double gate,
		                          double ulp, bool lastStep )
		{
			if ( !( norm <= gate ) )
				return false;
			// A solve that STARTS under the gate takes no step: a restart at
			// its own answer is the case, and it must reproduce that answer
			// exactly rather than move it by a step of noise (M-305).
			if ( previous < 0.0 )
				return true;
			// Within four ulps' worth of residual: at the floor, no step needed
			// to show it. Under the gate only, so where the ulp is inflated --
			// a discontinuous source, an ulp moving a quadrature point across
			// the plasma edge -- this is never looser than the gate.
			if ( norm <= 4.0*ulp )
				return true;
			// A step that does not halve the residual is a step at the floor:
			// Newton has nothing left to take.
			return norm > 0.5*previous || lastStep;
		}

		/// Copies the l2 norm of the non-linear residual out of NewtonSolver at
		/// every iteration. MFEM's own print level would put the same numbers on
		/// stdout, but stage 4's acceptance criterion is an assertion on the
		/// *order* of the convergence, so the history has to be a value rather
		/// than a log line.
		/**
		 * The Jacobian solve's INPUT and OUTPUT, checksummed around it.
		 *
		 * **A MONITOR CANNOT SEE THE INCREMENT.** `mfem::NewtonSolver` reports
		 * the residual and the iterate and keeps `c = J^-1 r` to itself, so a
		 * run whose iterates alternate between a correct step and a step of
		 * almost nothing -- MEASUREMENTS.md M-203 -- cannot be diagnosed from
		 * the monitor alone. This sits where `c` is produced.
		 *
		 * **IT IS A DECORATOR, SO IT FORWARDS `ArrayMult` TOO.** `CLAUDE.md`'s
		 * *Traps* records the cost of the alternative: `Operator::ArrayMult`
		 * has a working base implementation that loops `Mult()`, so a
		 * decorator that overrides only `Mult` silently un-blocks whatever it
		 * wraps and nothing errors. This one is only installed under the
		 * checksum environment variable, but a diagnostic that changes the
		 * thing it measures is worthless.
		 */
		class ProbedSolver : public mfem::Solver
		{
			public:
				explicit ProbedSolver( mfem::Solver &innerIn )
					: mfem::Solver( innerIn.Height(), innerIn.Width() ),
					  inner( innerIn )
				{
				}

				void SetOperator( mfem::Operator const &op ) override // NOLINT(readability-identifier-naming)
				{
					inner.SetOperator( op );
					height = inner.Height();
					width = inner.Width();
				}

				void Mult( mfem::Vector const &b, // NOLINT(readability-identifier-naming)
				           mfem::Vector &x ) const override
				{
					stageChecksum( "jacobianSolve.rhs", b );
					inner.Mult( b, x );
					stageChecksum( "jacobianSolve.increment", x );
				}

				void ArrayMult( // NOLINT(readability-identifier-naming)
					mfem::Array<mfem::Vector const *> const &b,
					mfem::Array<mfem::Vector *> &x ) const override
				{
					inner.ArrayMult( b, x );
				}

			private:
				mfem::Solver &inner;
		};

		class ResidualRecorder : public mfem::IterativeSolverMonitor
		{
			public:
				explicit ResidualRecorder( std::vector<double> &historyIn )
					: history( historyIn )
				{
				}

				/// MFEM's spelling, from IterativeSolverController. Called on the
				/// first iteration, which is the natural place to start a fresh
				/// history and keeps a second solve from appending to the first.
				void Reset() override // NOLINT(readability-identifier-naming)
				{
					mfem::IterativeSolverMonitor::Reset();
					history.clear();
					stoppedAtRoundOff = false;
				}

				/// MFEM's spelling, from IterativeSolverController.
				///
				/// The final callback is skipped deliberately. NewtonSolver reports
				/// every iterate from inside the loop and then reports final_norm
				/// once more after it, which on every exit path is the norm it has
				/// just reported. Keeping the copy would put a ratio of exactly one
				/// on the end of the history and an observed order of zero with it,
				/// which is a convergence failure that did not happen.
				void MonitorResidual( int it, mfem::real_t norm, // NOLINT(readability-identifier-naming)
				                      mfem::Vector const &r, bool isFinal ) override
				{
					if ( !isFinal )
						history.push_back( norm );
					if ( roundOffGate > 0.0 && !isFinal && it > 0
					     && static_cast<double>( norm ) <= roundOffGate )
						lastResidual = r;
					stage( "newton.residual", it, r );
				}

				/// MFEM's spelling, from IterativeSolverController. Carried only
				/// for the stage walk -- the history above is norms and this is
				/// the ITERATE, which is what a walk has to diff when two runs
				/// agree on every norm and disagree on the work.
				/// MEASUREMENTS.md M-203.
				void MonitorSolution( int it, mfem::real_t norm, // NOLINT(readability-identifier-naming)
				                      mfem::Vector const &x, bool isFinal ) override
				{
					stage( "newton.iterate", it, x );
					// THE LAST ITERATE WHOSE RESIDUAL WAS FINITE. NewtonSolver
					// refuses a non-finite norm by MFEM_VERIFY at the top of
					// its loop, BEFORE the monitor sees it, leaving that
					// iterate in the unknown; the plain Newton path puts this
					// one back and says what happened (lastFiniteIterate()).
					if ( !isFinal && std::isfinite( static_cast<double>( norm ) ) )
					{
						lastFinite = x;
						lastFiniteStep = it;
					}
					// AFTER MonitorResidual(), which NewtonSolver calls first with
					// the same iterate, so the history already ends at `norm`.
					if ( roundOffGate > 0.0 && !isFinal && !converged )
					{
						double const value = static_cast<double>( norm );
						// The relative half of the gate is on || r_0 || when no
						// cold reference was taken, as NewtonSolver's own is.
						if ( it == 0 && gateOnFirst )
							roundOffGate = std::max( roundOffGate,
							                         gateRelative*value );
						double const previous =
							history.size() >= 2 ? history[ history.size() - 2 ] : -1.0;
						// The ulp's worth of residual, only where it can decide:
						// under the gate and after a step. lastResidual is F( x )
						// at this iterate, less a right hand side that is zero on
						// this path; the perturbed evaluation is on the operator
						// INSIDE the component refresh, so on the support F( x )
						// was taken on.
						double ulp = 0.0;
						if ( value <= roundOffGate && previous >= 0.0
						     && ulpOperator != nullptr )
						{
							perturbByOneUlp( x, perturbed );
							mfem::Vector shifted( lastResidual.Size() );
							ulpOperator->Mult( perturbed, shifted );
							shifted -= lastResidual;
							ulp = shifted.Norml2();
						}
						if ( convergedAtRoundOff( value, previous, roundOffGate, ulp,
						                          it >= maxIterations ) )
						{
							converged = true;
							stoppedAtRoundOff = true;
						}
					}
				}

				/// THE ROUND-OFF STOP, for the plain Newton path.
				/// @param gate          the floored absolute target
				/// @param relative      the floored relative tolerance, applied
				///                      to || r_0 || when @a onFirst
				void setRoundOffStop( double gate, double relative, bool onFirst,
				                      int maxIterationsIn, mfem::Operator const &op )
				{
					ulpOperator = &op;
					roundOffGate = gate;
					gateRelative = relative;
					gateOnFirst = onFirst;
					maxIterations = maxIterationsIn;
				}

				bool stoppedAtRoundOff = false;

				/// The last iterate the monitor saw with a finite residual, and
				/// its step; empty, and -1, before the first.
				mfem::Vector const &lastFiniteIterate() const
				{
					return lastFinite;
				}

				int lastFiniteIteration() const
				{
					return lastFiniteStep;
				}

			private:

				/// One probe, labelled with its iteration so two transcripts
				/// line up even where they have different lengths -- which on
				/// the case this was written for is the whole symptom.
				static void stage( char const *what, int it,
				                   mfem::Vector const &v )
				{
					if ( !stageChecksumWanted() ) { return; }
					char label[ 64 ];
					std::snprintf( label, sizeof( label ), "%s[%d]", what, it );
					stageChecksum( label, v );
				}

			private:
				std::vector<double> &history;
				double roundOffGate = 0.0;
				mfem::Operator const *ulpOperator = nullptr;
				mfem::Vector lastResidual;
				mfem::Vector perturbed;
				double gateRelative = 0.0;
				bool gateOnFirst = false;
				int maxIterations = 0;
				mfem::Vector lastFinite;
				int lastFiniteStep = -1;
		};
	}

	GradShafranovSolver::GradShafranovSolver( mfem::Mesh &meshIn, int orderIn, double tauIn )
		: mesh( meshIn ),
		  orderValue( orderIn ),
		  stabilization( tauIn ),
		  scaledStabilization( tauIn ),
		  tauScalingChoice( TauScaling::Constant ),
		  radiusCoefficient( []( mfem::Vector const &x ) { return x( 0 ); } ),
		  negativeInverseRadius( []( mfem::Vector const &x ) { return -1.0/x( 0 ); } ),
		  linearSource( nullptr ),
		  nonlinearSource( nullptr ),
		  normalisedSource( nullptr ),
		  psiAxisValue( 0.0 ),
		  normalisationResidualValue( 0.0 ),
		  normalisationChoice( Normalisation::Coupled ),
		  borderColumnChoice( BorderColumn::Analytic ),
		  boundaryData( nullptr ),
		  initialGuess( nullptr ),
		  // In DECLARATION order, which is the order these are actually
		  // constructed in whatever this list says. -Wreorder had transferPath
		  // and extensionLineOrder written after picardDamping and initialised
		  // before it, which costs nothing while every entry is a scalar or a
		  // null pointer and is a trap the moment one of them reads another.
		  transferPath( nullptr ),
		  extensionLineOrder( -1 ),
		  /*
		   * 40, NOT 12, AND THE DIFFERENCE WAS MEASURED RATHER THAN CHOSEN.
		   *
		   * This is a rule ACROSS a face of Gamma_h, integrating a foot map
		   * xi -> a( x( xi ) ) whose smoothness is the path family's business
		   * and not MEQ's. mfem::VertexConePath's cone drives the two
		   * interpolated vertex directions apart and roughens that map, and at
		   * order 12 a quadrature of it is short by O( h^2 ):
		   * FreeBoundaryCoupling's tiling sweep reads 1.01e-04 at order 12 and
		   * 6.68e-08 at 40 on the same geometry, against a coverage floor near
		   * 1e-10.
		   *
		   * A caller cannot know whether the path handed in cones -- HasCone()
		   * is on the concrete class, not on mfem::TransferPath -- so the
		   * default has to be adequate for one that does. 40 is; 12 is not.
		   * Raise it with setTransmissionQuadratureOrder() and check the answer
		   * stops moving, which is the only way to know it is enough.
		   *
		   * Still a setup cost paid once per mesh rather than once per Newton
		   * step, so the order is cheap.
		   */
		  transmissionQuadratureOrder( 40 ),
		  globalisationChoice( Globalisation::None ),
		  localSolverChoice( LocalSolver::Newton ),
		  exteriorCoupling( nullptr ),
		  sourceQuadratureExtra( 4 ),
		  assemblyModeChoice( defaultAssemblyMode() ),
		  traceSolverChoice( defaultTraceSolver() ),
		  andersonDepth( 1 ),
		  picardDamping( 1.0 ),
		  // REQUESTS, NOT FLOORED: below what this build's real_t can reach the
		  // Newton paths stop at the residual's round-off floor instead
		  // (newtonStoppedAtRoundOff(), M-306).
		  newtonRelativeTolerance( 1.0e-12 ),
		  newtonAbsoluteTolerance( 1.0e-14 ),
		  newtonMaxIterations( 30 ),
		  newtonIterationCount( 0 ),
		  built( false ),
		  prepared( false ),
		  postProcessed( false )
	{
		if ( orderValue < 0 )
			throw std::invalid_argument( "meq::GradShafranovSolver: the polynomial order must not be negative" );
		if ( mesh.Dimension() != 2 )
			throw std::invalid_argument( "meq::GradShafranovSolver: the mesh must be two dimensional ( R, z )" );

		int const dim = mesh.Dimension();

		/*
		 * The closed (Gauss-Lobatto) basis, as miniapps/hdg/convdiff.cpp puts it,
		 * "as it is customary for HDG to match trace DOFs". All three spaces carry
		 * the same degree; hybridization is what makes that legal.
		 *
		 * IT IS A CONVENTION AND NOT A REQUIREMENT, and that was an inherited
		 * quotation until it was measured. A nodal basis does not change the
		 * SPACE -- Gauss-Lobatto and Gauss-Legendre both span P_k( K ), and only
		 * the shape functions differ -- so the discretisation cannot see the
		 * choice. Measured, with both volume spaces switched to GaussLegendre and
		 * nothing else touched: SolovievConvergence gives 1.996/3.001/3.998 in psi
		 * at k = 1, 2, 3, ExtensionConvergence's curved benchmark gives L2
		 * 2.742813e-05 down both paths agreeing to 6.6e-15, and the k = 3 Newton
		 * history reads 1.121994e+01, 4.085930e-02, 5.744224e-04, 1.411244e-07 --
		 * the same digits this file records for Lobatto, differing only in the
		 * last place. Nothing in the hybridization needs the volume dofs to sit on
		 * the faces: every coupling is a face INTEGRAL, computed by quadrature
		 * against both bases, and integrals do not care where dofs live.
		 *
		 * So it is kept for alignment with the miniapp MEQ was ported from, which
		 * is worth something when debugging against MFEM, and for nothing else.
		 * WHAT IT COSTS is that a dof is a point value ON the element boundary,
		 * where an L2 field is discontinuous -- so reading this space by nodal
		 * interpolation at another mesh's dof points is ambiguous, and measured,
		 * 9% to 28% wrong. meq::FieldTransfer therefore projects rather than
		 * interpolates, which is basis-agnostic and is the right thing for
		 * non-nested meshes anyway. Switching the basis would remove that
		 * ambiguity and buy nothing else, which is why it was not switched.
		 */
		fluxColl = std::make_unique<mfem::L2_FECollection>( orderValue, dim,
		                                                    mfem::BasisType::GaussLobatto );
		potentialColl = std::make_unique<mfem::L2_FECollection>( orderValue, dim,
		                                                         mfem::BasisType::GaussLobatto );
		traceColl = std::make_unique<mfem::DG_Interface_FECollection>( orderValue, dim );

		fluxFes = std::make_unique<mfem::FiniteElementSpace>( &mesh, fluxColl.get(), dim );
		potentialFes = std::make_unique<mfem::FiniteElementSpace>( &mesh, potentialColl.get() );
		traceFes = std::make_unique<mfem::FiniteElementSpace>( &mesh, traceColl.get() );
		coordinates = std::make_unique<CoordinateField>( mesh );

		dirichletMarker.SetSize( mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0 );
		dirichletMarker = 1;

		gammaHMarker.SetSize( dirichletMarker.Size() );
		gammaHMarker = 0;
		fittedMarker.SetSize( dirichletMarker.Size() );
		fittedMarker = 1;

		blockOffsets.SetSize( 4 );
		blockOffsets[ 0 ] = 0;
		blockOffsets[ 1 ] = fluxFes->GetVSize();
		blockOffsets[ 2 ] = potentialFes->GetVSize();
		blockOffsets[ 3 ] = traceFes->GetVSize();
		blockOffsets.PartialSum();

		solution.Update( blockOffsets );
		rhs.Update( blockOffsets );
		solution = 0.0;
		rhs = 0.0;

		darcyFlux.MakeRef( fluxFes.get(), solution.GetBlock( 0 ), 0 );
		potentialGf.MakeRef( potentialFes.get(), solution.GetBlock( 1 ), 0 );
		traceGf.MakeRef( traceFes.get(), solution.GetBlock( 2 ), 0 );

		fluxGf.SetSpace( fluxFes.get() );
		fluxGf = 0.0;
	}

	void GradShafranovSolver::setAnisotropy( Anisotropy const &anisotropyIn )
	{
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setAnisotropy: the forms are already built; the anisotropy has to be set before the first solve" );
		if ( anisotropyValue != nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::setAnisotropy: an anisotropy is already set; one solver holds one" );
		anisotropyValue = &anisotropyIn;
		fieldAnisotropyValue = dynamic_cast<FieldAnisotropy const *>( &anisotropyIn );
	}

	Anisotropy const *GradShafranovSolver::anisotropy() const
	{
		return anisotropyValue;
	}

	void GradShafranovSolver::setStabilisationFollowsAnisotropy( bool follows )
	{
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setStabilisationFollowsAnisotropy: the forms are already built" );
		stabilisationFollowsAnisotropy = follows;
	}

	/*
	 * THE ANISOTROPIC FLUX LAW, ANISOTROPY-PLAN.md AN-2a and AN-3b: the flux
	 * row's
	 *
	 *     R/( 1 - Delta ) u - ( Delta/( 1 - Delta ) ) grad_bar psi_c
	 *
	 * in DarcyForm's u = -q, the load present only beside setConductorField().
	 * Delta is read at the total psi + psi_c, through anisotropyAt(), the one
	 * place psi is mapped to Delta's argument. The psi-Jacobian is
	 *
	 *     Delta'/( 1 - Delta )^2 ( R u - grad_bar psi_c ),
	 *
	 * zero under FieldLinearisation::Picard, as the source's reaction term is.
	 *
	 * WITHOUT A CONDUCTOR FIELD THIS IS mfem::FunctionDiffusionFlux's
	 * arithmetic to the bit, f = R/( 1 - Delta ) and df = R Delta'/( 1 -
	 * Delta )^2, so AN-2's measurements stand on it unchanged. R is the
	 * point's own, not the coordinate field: the law is host-only and a Device
	 * is refused, so there is no second arm to agree with.
	 *
	 * UNDER A meq::FieldAnisotropy, AN-6a, Delta reads the flux too. The
	 * total flux is u - grad_bar( psi_c )/R in u's sign, so R times it is
	 * m = R u - grad_bar psi_c, the vector both Jacobians share, and
	 * |q|^2 = |m|^2/R^2; meq::fieldDelta() turns mu0 Delta_p and |q|^2 into
	 * Delta. The flux-flux Jacobian gains the rank-one, symmetric
	 *
	 *     m_i/( 1 - Delta )^2  dDelta/d|q|^2  2 m_j/R,
	 *
	 * and the psi-slope above is dDelta/d( mu0 Delta_p ) times mu0 Delta_p's
	 * own. Past fieldDelta()'s fold Delta is held and both slopes are zero.
	 * While postProcess() reconstructs, |q| is the SOLVED flux's at the point,
	 * not the flux handed in -- MFEM lifts the law by its value and Jacobian
	 * at zero flux -- and the u-slope is dropped, so the local problem carries
	 * the solved R/( 1 - Delta_h ) and the solved load.
	 *
	 * Reentrant: it writes only its arguments, and what it reads of the
	 * solver is const once the forms are built.
	 */
	class GradShafranovSolver::AnisotropicFluxLaw : public mfem::MixedFluxFunction
	{
		public:
			explicit AnisotropicFluxLaw( GradShafranovSolver const &solverIn )
				: mfem::MixedFluxFunction( 1, 2 ), solver( solverIn )
			{
			}

			mfem::real_t ComputeDualFlux( mfem::Vector const &state, mfem::DenseMatrix const &flux, // NOLINT(readability-identifier-naming)
			                              mfem::ElementTransformation &transformation,
			                              mfem::DenseMatrix &dualFlux ) const override
			{
				Point const point = evaluate( state, flux, transformation, false );
				dualFlux.Set( point.weight, flux );
				if ( point.loaded )
					for ( int d = 0; d < 2; ++d )
						dualFlux( 0, d ) += point.load[ d ];
				return point.weight;
			}

			mfem::real_t ComputeFlux( mfem::Vector const &, mfem::ElementTransformation &, // NOLINT(readability-identifier-naming)
			                          mfem::DenseMatrix &flux ) const override
			{
				flux = 0.0;
				return 0.0;
			}

			void ComputeDualFluxJacobian( mfem::Vector const &state, mfem::DenseMatrix const &flux, // NOLINT(readability-identifier-naming)
			                              mfem::ElementTransformation &transformation,
			                              mfem::DenseMatrix &jacobianState,
			                              mfem::DenseMatrix &jacobianFlux ) const override
			{
				Point const point = evaluate( state, flux, transformation, true );
				jacobianFlux.Diag( point.weight, 2 );
				jacobianState.SetSize( 2, 1 );
				for ( int d = 0; d < 2; ++d )
				{
					jacobianState( d, 0 ) = point.weightSlope*flux( 0, d );
					if ( point.loaded )
						jacobianState( d, 0 ) += point.loadSlope[ d ];
				}
				if ( point.readsFlux )
					for ( int i = 0; i < 2; ++i )
						for ( int j = 0; j < 2; ++j )
							jacobianFlux( i, j ) += point.shared[ i ]*point.fluxSlope[ j ];
			}

		private:
			struct Point
			{
				double weight = 0.0;
				double weightSlope = 0.0;
				bool loaded = false;
				double load[ 2 ] = { 0.0, 0.0 };
				double loadSlope[ 2 ] = { 0.0, 0.0 };
				/// A meq::FieldAnisotropy's: m/( 1 - Delta )^2 and
				/// d Delta/d u, whose product is the flux-flux addition.
				bool readsFlux = false;
				double shared[ 2 ] = { 0.0, 0.0 };
				double fluxSlope[ 2 ] = { 0.0, 0.0 };
			};

			Point evaluate( mfem::Vector const &state, mfem::DenseMatrix const &flux,
			                mfem::ElementTransformation &transformation,
			                bool withSlopes ) const
			{
				mfem::real_t coordinates[ 3 ];
				mfem::Vector x( coordinates, 3 );
				transformation.Transform( transformation.GetIntPoint(), x );
				double const radius = x( 0 );
				double const z = x( 1 );

				bool const split = solver.conductorFieldSet != nullptr;
				double conductorPsi = 0.0;
				double gradient[ 2 ] = { 0.0, 0.0 };
				if ( split )
					solver.conductorAtLawPoint( transformation, radius, z, conductorPsi,
					                            gradient[ 0 ], gradient[ 1 ] );

				bool const slopes = withSlopes
				                    && solver.fieldLinearisationChoice != FieldLinearisation::Picard;
				double slope = 0.0;
				double delta = solver.anisotropyAt( radius, z, state( 0 ) + conductorPsi,
				                                    slopes ? &slope : nullptr );

				// AN-6a: what anisotropyAt() returned is mu0 Delta_p, and Delta
				// is formed from it and the total flux.
				bool const field = solver.fieldAnisotropyValue != nullptr;
				double moment[ 2 ] = { 0.0, 0.0 };
				double fluxSlope = 0.0;
				if ( field )
				{
					double u[ 2 ] = { flux( 0, 0 ), flux( 0, 1 ) };
					bool const frozen = solver.fluxLawReadsTheSolvedFlux;
					if ( frozen )
						solver.solvedFluxAt( solver.solvedFluxHost, transformation.ElementNo,
						                     transformation.GetIntPoint(), u[ 0 ], u[ 1 ] );
					for ( int d = 0; d < 2; ++d )
						moment[ d ] = radius*u[ d ] - gradient[ d ];
					double const fluxSquared
						= ( moment[ 0 ]*moment[ 0 ] + moment[ 1 ]*moment[ 1 ] )/( radius*radius );
					FieldDelta const formed = fieldDelta( delta, fluxSquared );
					delta = formed.delta;
					slope *= formed.dDeltaDPressure;
					if ( slopes && !frozen )
						fluxSlope = formed.dDeltaDFluxSquared;
				}
				double const tension = 1.0 - delta;

				Point point;
				point.weight = radius/tension;
				if ( slopes )
					point.weightSlope = radius*slope/( tension*tension );
				if ( split && delta != 0.0 )
				{
					point.loaded = true;
					for ( int d = 0; d < 2; ++d )
					{
						point.load[ d ] = -( delta/tension )*gradient[ d ];
						if ( slopes )
							point.loadSlope[ d ] = -( slope/( tension*tension ) )*gradient[ d ];
					}
				}
				if ( fluxSlope != 0.0 )
				{
					point.readsFlux = true;
					for ( int d = 0; d < 2; ++d )
					{
						point.shared[ d ] = moment[ d ]/( tension*tension );
						point.fluxSlope[ d ] = fluxSlope*2.0*moment[ d ]/radius;
					}
				}
				return point;
			}

			GradShafranovSolver const &solver;
	};

	bool GradShafranovSolver::anisotropyIsAFluxLaw() const
	{
		return anisotropyValue != nullptr
		       && ( anisotropyValue->argument() != Anisotropy::Argument::Position
		            || fieldAnisotropyValue != nullptr
		            || conductorFieldSet != nullptr );
	}

	bool GradShafranovSolver::anisotropyReadsTheSolution() const
	{
		return anisotropyValue != nullptr
		       && ( anisotropyValue->argument() != Anisotropy::Argument::Position
		            || fieldAnisotropyValue != nullptr );
	}

	void GradShafranovSolver::solvedFluxAt( mfem::real_t const *flux, int element,
	                                        mfem::IntegrationPoint const &point,
	                                        double &fluxR, double &fluxZ ) const
	{
		// GuessFieldValue's reading, for its reason: a raw host pointer taken
		// before any thread, and the element's own shape. The flux space is a
		// vector L2 space of VALUE type, so the shape needs no transformation.
		mfem::FiniteElement const &fe = *fluxFes->GetFE( element );
		int const dof = fe.GetDof();
		mfem::Array<int> vdofs;
		fluxFes->GetElementVDofs( element, vdofs );
		mfem::Vector shape( dof );
		fe.CalcShape( point, shape );
		double sum[ 2 ] = { 0.0, 0.0 };
		for ( int c = 0; c < 2; ++c )
			for ( int i = 0; i < dof; ++i )
			{
				int const index = vdofs[ c*dof + i ];
				double const value = index >= 0 ? flux[ index ] : -flux[ -1 - index ];
				sum[ c ] += shape( i )*value;
			}
		fluxR = sum[ 0 ];
		fluxZ = sum[ 1 ];
	}

	void GradShafranovSolver::buildAnisotropicConductorTable()
	{
		// psi_c AT THE LAW'S OWN POINTS, ONCE PER MESH, for the reason
		// SourceIntegrator::buildConductorCache() gives: a rectangle's psi_c is
		// a cross-section quadrature, and the law is evaluated at every point
		// on every residual and Jacobian. The rule is
		// MixedConductionNLFIntegrator::GetElementIntRule()'s, 2k + OrderW on
		// the flux element; a point of any other rule misses the table and is
		// evaluated, so a disagreement costs time and not the answer.
		// Threaded, each element writing its own slice through a per-thread
		// transformation.
		mfem::Mesh &mesh = *fluxFes->GetMesh();
		int const elements = mesh.GetNE();
		anisotropicConductorOffsets.assign( static_cast<std::size_t>( elements ) + 1, 0 );
		anisotropicConductorRules.assign( static_cast<std::size_t>( elements ), nullptr );
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &element = *fluxFes->GetFE( e );
			mfem::IsoparametricTransformation shapeOnly;
			mesh.GetElementTransformation( e, &shapeOnly );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get(
				element.GetGeomType(), 2*element.GetOrder() + shapeOnly.OrderW() );
			anisotropicConductorRules[ static_cast<std::size_t>( e ) ] = &rule;
			anisotropicConductorOffsets[ static_cast<std::size_t>( e ) + 1 ]
				= anisotropicConductorOffsets[ static_cast<std::size_t>( e ) ]
				  + 3*rule.GetNPoints();
		}
		anisotropicConductorValues.assign(
			static_cast<std::size_t>( anisotropicConductorOffsets.back() ), 0.0 );

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elements; ++e )
		{
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );
			mfem::IntegrationRule const &rule = *anisotropicConductorRules[ static_cast<std::size_t>( e ) ];
			std::size_t const base = static_cast<std::size_t>(
				anisotropicConductorOffsets[ static_cast<std::size_t>( e ) ] );
			mfem::Vector point;
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( i );
				transformation.SetIntPoint( &ip );
				transformation.Transform( ip, point );
				double *const values = &anisotropicConductorValues[ base + 3*static_cast<std::size_t>( i ) ];
				values[ 0 ] = conductorFieldSet->psi( point( 0 ), point( 1 ) );
				conductorFieldSet->gradPsi( point( 0 ), point( 1 ), values[ 1 ], values[ 2 ] );
			}
		}
	}

	void GradShafranovSolver::conductorAtLawPoint( mfem::ElementTransformation &transformation,
	                                               double radius, double z, double &psi,
	                                               double &gradR, double &gradZ ) const
	{
		int const element = transformation.ElementNo;
		if ( element >= 0 && static_cast<std::size_t>( element ) < anisotropicConductorRules.size() )
		{
			mfem::IntegrationRule const &rule = *anisotropicConductorRules[ static_cast<std::size_t>( element ) ];
			// By address in bytes; see meq::indexInRule() for the crash a
			// pointer subtraction here was.
			int const i = indexInRule( rule, transformation.GetIntPoint() );
			if ( i >= 0 )
			{
				double const *const values = &anisotropicConductorValues[
					static_cast<std::size_t>( anisotropicConductorOffsets[ static_cast<std::size_t>( element ) ] )
					+ 3*static_cast<std::size_t>( i ) ];
				psi = values[ 0 ];
				gradR = values[ 1 ];
				gradZ = values[ 2 ];
				return;
			}
		}
		psi = conductorFieldSet->psi( radius, z );
		conductorFieldSet->gradPsi( radius, z, gradR, gradZ );
	}

	void GradShafranovSolver::checkSolvedAnisotropy( bool againstTheBoundary ) const
	{
		mfem::GridFunction total;
		mfem::GridFunction const *psi = &potential();
		if ( conductorFieldSet != nullptr )
		{
			totalPotential( total );
			psi = &total;
		}
		checkAnisotropyIsElliptic( psi );
		if ( againstTheBoundary )
			checkAnisotropyVanishesOnTheBoundary( psi );
	}

	void GradShafranovSolver::checkAnisotropyVanishesOnTheBoundary( mfem::GridFunction const *psi ) const
	{
		// SERIAL, as checkAnisotropyIsElliptic() is and for its reason, through
		// caller-allocated transformations: Mesh's own are shared scratch. psi is
		// read from the boundary element's one neighbour, at the face point's
		// image in it.
		mfem::Mesh &mesh = *fluxFes->GetMesh();
		mfem::FaceElementTransformations face;
		mfem::IsoparametricTransformation first;
		mfem::IsoparametricTransformation second;
		mfem::Vector x;
		int const order = 2*fluxFes->GetMaxElementOrder() + 2;
		for ( int b = 0; b < mesh.GetNBE(); ++b )
		{
			mesh.GetBdrFaceTransformations( b, face, first, second );
			mfem::Geometry::Type const geometry = mesh.GetBdrElementGeometry( b );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get( geometry, order );
			mfem::IntegrationRule const &vertices = *mfem::Geometries.GetVertices( geometry );
			for ( mfem::IntegrationRule const *points : { &rule, &vertices } )
			{
				for ( int i = 0; i < points->GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = points->IntPoint( i );
					face.SetAllIntPoints( &ip );
					face.Transform( ip, x );
					double const psiValue = psi != nullptr
					                        ? psi->GetValue( face.Elem1No, face.GetElement1IntPoint() )
					                        : 0.0;
					double const delta = anisotropyAt( x( 0 ), x( 1 ), psiValue, nullptr );
					if ( delta != 0.0 )
					{
						std::ostringstream message;
						message << "meq::GradShafranovSolver: "
						        << ( fieldAnisotropyValue != nullptr ? "mu0 Delta_p = " : "Delta = " )
						        << delta << " at ( "
						        << x( 0 ) << ", " << x( 1 ) << " ), on boundary element " << b
						        << ( psi != nullptr ? ", on the solved psi" : "" )
						        << ". Beside setExtension() or setExteriorCoupling() Delta must"
						        << " vanish on the boundary of the mesh, Gamma_h: both read q"
						        << " there as grad psi/R, which it is only where Delta = 0.";
						if ( psi != nullptr )
							throw std::runtime_error( message.str() );
						throw std::invalid_argument( message.str() );
					}
				}
			}
		}
	}

	namespace
	{
		/// tau( x )( 1 - Delta( x ) ): setStabilisationFollowsAnisotropy().
		/// State independent, and with no rule to hand a batched route, so the
		/// faces take the host loop -- which a Device's refusal already
		/// guarantees.
		class AnisotropicStabilization : public mfem::HDGStabilization
		{
			public:
				AnisotropicStabilization( mfem::HDGStabilization const &baseIn,
				                          meq::Anisotropy const &deltaIn )
					: base( baseIn ), delta( deltaIn )
				{
				}

				bool IsConstant() const override // NOLINT(readability-identifier-naming)
				{
					return true;
				}

				mfem::real_t Eval( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
				                   mfem::real_t uhat,
				                   mfem::ElementTransformation &tr ) const override
				{
					mfem::real_t coordinates[ 3 ];
					mfem::Vector x( coordinates, tr.GetSpaceDim() );
					tr.Transform( tr.GetIntPoint(), x );
					return base.Eval( sDiff, un, u, uhat, tr )
					       *( 1.0 - delta.delta( x( 0 ), x( 1 ), 0.0 ) );
				}

			private:
				mfem::HDGStabilization const &base;
				meq::Anisotropy const &delta;
		};

		/// max( tau_b( x ), theta ( |K|/|dK| )/( k + 1 ) c+( x, psi ) ):
		/// setTauFollowsReaction(). STATE DEPENDENT through c, so MFEM's
		/// nonlinear face routes carry it with EvalGrad's d tau/d psi.
		class ReactionFollowingStabilization : public mfem::HDGStabilization
		{
			public:
				ReactionFollowingStabilization( mfem::HDGStabilization const &baseIn, double thetaIn,
				                                int degreeIn, std::vector<double> sizeIn )
					: base( baseIn ), theta( thetaIn ), degree( degreeIn ), size( std::move( sizeIn ) )
				{
				}

				void setSource( SourceIntegrator const *sourceIn )
				{
					source = sourceIn;
				}

				/*
				 * psi_c AT EVERY FACE POINT THE FACE INTEGRATORS VISIT, once per
				 * mesh, as SourceIntegrator::buildConductorCache() holds it at
				 * the element points: uncached, the filament sum at face points
				 * was a quarter of a GF1 run (M-348). Keyed by element and the
				 * point's reference coordinates, which MFEM's face loop computes
				 * by the same FaceElementTransformations call this does.
				 */
				void buildFaceCache( mfem::FiniteElementSpace const &potential,
				                     mfem::FiniteElementSpace const &trace,
				                     mfem::Array<int> const &boundaryMarker,
				                     ConductorField const *conductors )
				{
					faceShift.assign( static_cast<std::size_t>( potential.GetNE() ), {} );
					shiftField = conductors;
					if ( !conductors )
						return;
					mfem::Mesh &mesh = *potential.GetMesh();
					mfem::FaceElementTransformations faceTr;
					mfem::IsoparametricTransformation elem1, elem2;
					mfem::Vector point;
					auto side = [ & ]( int face, bool second )
					{
						mfem::ElementTransformation &tr = second ? *faceTr.Elem2 : *faceTr.Elem1;
						int const element = second ? faceTr.Elem2No : faceTr.Elem1No;
						mfem::IntegrationRule const &ir = mfem::IntRules.Get( faceTr.GetGeometryType(),
							2*std::max( potential.GetFE( element )->GetOrder(),
							            trace.GetFaceElement( face )->GetOrder() ) );
						for ( int p = 0; p < ir.GetNPoints(); ++p )
						{
							faceTr.SetAllIntPoints( &ir.IntPoint( p ) );
							mfem::IntegrationPoint const &eip = second ? faceTr.GetElement2IntPoint()
							                                           : faceTr.GetElement1IntPoint();
							tr.Transform( eip, point );
							faceShift[ static_cast<std::size_t>( element ) ].push_back(
								{ eip.x, eip.y, conductors->psi( point( 0 ), point( 1 ) ) } );
						}
					};
					for ( int f = 0; f < mesh.GetNumFaces(); ++f )
					{
						if ( !mesh.FaceIsInterior( f ) )
							continue;
						mesh.GetFaceElementTransformations( f, faceTr, elem1, elem2 );
						side( f, false );
						side( f, true );
					}
					for ( int be = 0; be < mesh.GetNBE(); ++be )
					{
						if ( !boundaryMarker[ mesh.GetBdrAttribute( be ) - 1 ] )
							continue;
						mesh.GetBdrFaceTransformations( be, faceTr, elem1, elem2 );
						side( mesh.GetBdrElementFaceIndex( be ), false );
					}
				}

				/// psi_c at @a tr's point: the cache's, or the sum where the
				/// point is not a cached one (none on the face routes).
				double shiftAt( mfem::ElementTransformation &tr ) const
				{
					if ( !shiftField )
						return 0.0;
					mfem::IntegrationPoint const &ip = tr.GetIntPoint();
					if ( static_cast<std::size_t>( tr.ElementNo ) < faceShift.size() )
						for ( FacePoint const &at : faceShift[ static_cast<std::size_t>( tr.ElementNo ) ] )
							if ( std::abs( at.x - ip.x ) < 1.0e-13 && std::abs( at.y - ip.y ) < 1.0e-13 )
								return at.psi;
					mfem::real_t coordinates[ 3 ];
					mfem::Vector x( coordinates, tr.GetSpaceDim() );
					tr.Transform( ip, x );
					return shiftField->psi( x( 0 ), x( 1 ) );
				}

				/// FROZEN AT THE SOLVED psi_h for the reconstruction, which
				/// refuses a state-dependent stabilisation: tau is then read off
				/// @a psi on the side's own element at the face point -- the
				/// value the solve's u was there -- so it is the converged tau
				/// exactly, as a function of position. Null thaws it.
				void freeze( mfem::GridFunction const *psi )
				{
					frozen = psi;
				}

				bool IsConstant() const override // NOLINT(readability-identifier-naming)
				{
					return frozen != nullptr;
				}

				mfem::real_t Eval( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
				                   mfem::real_t uhat,
				                   mfem::ElementTransformation &tr ) const override
				{
					return value( sDiff, un, u, uhat, tr, nullptr );
				}

				void EvalGrad( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, // NOLINT(readability-identifier-naming)
				               mfem::real_t uhat, mfem::ElementTransformation &tr,
				               mfem::real_t &d1s, mfem::real_t &d2s ) const override
				{
					double dTau = 0.0;
					value( sDiff, un, u, uhat, tr, &dTau );
					d1s = dTau;
					d2s = 0.0;
				}

				/// theta |K|/( ( k + 1 )|dK| ) where the following branch is in
				/// force at @a tr's point with potential @a u, and 0 where the
				/// floor is: d tau/d p = followScale() dc/dp for any parameter p
				/// of the source. The gauge columns' face term.
				double followScale( mfem::ElementTransformation &tr, double u, double uhat ) const
				{
					if ( !source )
						return 0.0;
					double const floor = base.Eval( 0.0, 0.0, u, uhat, tr );
					mfem::real_t coordinates[ 3 ];
					mfem::Vector x( coordinates, tr.GetSpaceDim() );
					tr.Transform( tr.GetIntPoint(), x );
					double const c = source->reactionAtTotal( tr.ElementNo, x( 0 ), x( 1 ), u + shiftAt( tr ), nullptr );
					double const scale = theta*size[ static_cast<std::size_t>( tr.ElementNo ) ]/( degree + 1 );
					return scale*c > floor ? scale : 0.0;
				}

			private:
				double value( mfem::real_t sDiff, mfem::real_t un, mfem::real_t u, mfem::real_t uhat,
				              mfem::ElementTransformation &tr, double *dTau ) const
				{
					double const floor = base.Eval( sDiff, un, u, uhat, tr );
					if ( dTau )
						*dTau = 0.0;
					if ( !source )
						return floor;
					mfem::real_t coordinates[ 3 ];
					mfem::Vector x( coordinates, tr.GetSpaceDim() );
					tr.Transform( tr.GetIntPoint(), x );
					double dc = 0.0;
					double const psi = frozen ? frozen->GetValue( tr, tr.GetIntPoint() ) : u;
					// The derivative costs two more dF/dpsi calls: only for EvalGrad().
					bool const wantSlope = dTau && !frozen;
					double const c = source->reactionAtTotal( tr.ElementNo, x( 0 ), x( 1 ), psi + shiftAt( tr ),
					                                          wantSlope ? &dc : nullptr );
					double const scale = theta*size[ static_cast<std::size_t>( tr.ElementNo ) ]/( degree + 1 );
					double const follow = scale*c;
					if ( !( follow > floor ) )
						return floor;
					if ( wantSlope )
						*dTau = scale*dc;
					return follow;
				}

				mfem::HDGStabilization const &base;
				double theta;
				int degree;
				std::vector<double> size;
				SourceIntegrator const *source = nullptr;
				mfem::GridFunction const *frozen = nullptr;
				struct FacePoint
				{
					double x, y, psi;
				};
				std::vector<std::vector<FacePoint>> faceShift;
				ConductorField const *shiftField = nullptr;
		};
	}

	void GradShafranovSolver::freezeReactionStabilisation( mfem::GridFunction const *psi )
	{
		if ( reactionStabilization )
			static_cast<ReactionFollowingStabilization &>( *reactionStabilization ).freeze( psi );
	}

	void GradShafranovSolver::setTauFollowsReaction( double theta )
	{
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setTauFollowsReaction: the forms are already built" );
		if ( !( theta >= 0.0 ) || !std::isfinite( theta ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setTauFollowsReaction: theta must be finite and >= 0" );
		reactionTheta = theta;
	}

	double GradShafranovSolver::tauFollowsReaction() const
	{
		return reactionTheta;
	}

	void GradShafranovSolver::setCutPlasmaEdge( bool enabled, double edgeWeight )
	{
		if ( !( edgeWeight >= 0.0 && edgeWeight <= 1.0 ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the edge weight is theta_Gamma, in [ 0, 1 ]" );
		if ( enabled )
		{
			checkCutPlasmaEdge();
			if ( built && sourceIntegrator )
				sourceIntegrator->buildCutTables( *potentialFes );
		}
		cutPlasmaEdgeChoice.enabled = enabled;
		cutPlasmaEdgeChoice.edgeWeight = edgeWeight;
	}

	void GradShafranovSolver::setCutPlasmaEdge( CutPlasmaEdge const &settings )
	{
		if ( !( settings.edgeWeight >= 0.0 && settings.edgeWeight <= 1.0 ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the edge weight is theta_Gamma, in [ 0, 1 ]" );
		if ( !( settings.borderEdgeWeight >= 0.0 && settings.borderEdgeWeight <= 1.0 ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the borders' edge weight is in [ 0, 1 ]" );
		if ( settings.interfaceOrder && !( *settings.interfaceOrder >= 1 && *settings.interfaceOrder <= 16 ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the interface order m must be in "
			                             "[ 1, 16 ], meq::CutRule's range" );
		if ( settings.volumeDegree && *settings.volumeDegree < 0 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the volume degree must not be negative" );
		if ( settings.maximumDepth && *settings.maximumDepth < 0 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: the depth must not be negative" );
		if ( settings.interfaceTolerance && !( *settings.interfaceTolerance > 0.0 ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setCutPlasmaEdge: R5's tolerance must be positive "
			                             "(infinity switches R5 off)" );
		// The construction at every degree of the built space, so a setting the
		// rule cannot take is refused here and not at the next assembly. With
		// the rule off and nothing set -- every driver run that does not name
		// [discretisation.cut] -- there is nothing to refuse: a derived
		// construction the rule cannot build at this degree is refused when
		// the rule is switched on.
		bool const anySet = settings.interfaceOrder || settings.volumeDegree || settings.maximumDepth
		                    || settings.interfaceTolerance;
		if ( potentialFes && ( settings.enabled || anySet ) )
			probeCutRule( *potentialFes, settings, sourceQuadratureExtra );
		CutPlasmaEdge const previous = cutPlasmaEdgeChoice;
		cutPlasmaEdgeChoice = settings;
		if ( settings.enabled )
		{
			try
			{
				checkCutPlasmaEdge();
			}
			catch ( ... )
			{
				cutPlasmaEdgeChoice = previous;
				throw;
			}
			if ( built && sourceIntegrator )
				sourceIntegrator->buildCutTables( *potentialFes );
		}
	}

	CutPlasmaEdge const &GradShafranovSolver::cutPlasmaEdge() const
	{
		return cutPlasmaEdgeChoice;
	}

	XPointSplit const &GradShafranovSolver::xPointSplit() const
	{
		return xPointSplitValue;
	}

	bool GradShafranovSolver::cutRuleAt( int element, mfem::Vector const &elfun,
	                                     CutQuadrature< mfem::real_t > &rule ) const
	{
		if ( sourceIntegrator == nullptr || !sourceIntegrator->cutRuleApplies() || potentialFes == nullptr )
			return false;
		return sourceIntegrator->cutElement( *potentialFes->GetFE( element ), elfun, rule, element ) == CutClass::Cut;
	}

	int GradShafranovSolver::xPointSplitLevels( int element ) const
	{
		/*
		 * k log2( 1/h ), h the element's diameter over the mesh's, rounded up:
		 * the level at which the graded rule's smallest child is h^( k+1 ) of
		 * the element, the scale |grad psi_h( x_X )|/|H| of the discrete
		 * saddle's offset (EDGE-NEWTON-PLAN.md section 1.6, M-422). Or the
		 * parameter, where it is set.
		 */
		if ( cutPlasmaEdgeChoice.xPointLevels )
			return *cutPlasmaEdgeChoice.xPointLevels;
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Vector low, high;
		mesh.GetBoundingBox( low, high );
		double const span = std::hypot( high( 0 ) - low( 0 ), high( 1 ) - low( 1 ) );
		mfem::Array< int > vertices;
		mesh.GetElementVertices( element, vertices );
		double size = 0.0;
		for ( int i = 0; i < vertices.Size(); ++i )
			for ( int j = 0; j < i; ++j )
			{
				mfem::real_t const *a = mesh.GetVertex( vertices[ i ] );
				mfem::real_t const *b = mesh.GetVertex( vertices[ j ] );
				size = std::max( size, std::hypot( static_cast< double >( a[ 0 ] - b[ 0 ] ),
				                                   static_cast< double >( a[ 1 ] - b[ 1 ] ) ) );
			}
		int const k = potentialFes->GetFE( element )->GetOrder();
		return std::max( 0, static_cast< int >( std::ceil( k*std::log2( span/size ) ) ) );
	}

	bool GradShafranovSolver::borderCutElement( mfem::Vector const &state, int element, mfem::Array< int > const &dofs,
	                                            mfem::Vector &elfun, CutQuadrature< mfem::real_t > &rule ) const
	{
		if ( sourceIntegrator == nullptr || !sourceIntegrator->cutRuleApplies() )
			return false;
		int const potentialStart = blockOffsets[ 1 ];
		elfun.SetSize( dofs.Size() );
		for ( int j = 0; j < dofs.Size(); ++j )
			elfun( j ) = state( potentialStart + dofs[ j ] );
		return cutRuleAt( element, elfun, rule );
	}

	NormalisedSource const *GradShafranovSolver::plasmaSource() const
	{
		if ( normalisedSource != nullptr )
			return normalisedSource;
		if ( cutPlasmaEdgeSolve() )
			return dynamic_cast< NormalisedSource const * >( nonlinearSource );
		return nullptr;
	}

	bool GradShafranovSolver::cutPlasmaEdgeSolve() const
	{
		return cutPlasmaEdgeChoice.enabled && nonlinearSource != nullptr;
	}

	LinearisationChoice NewtonPolicy::choose( StepRecord const &record )
	{
		(void)record;
		return LinearisationChoice{};
	}

	BorderedPicardThenNewtonPolicy::BorderedPicardThenNewtonPolicy( double toleranceIn )
		: tolerance( toleranceIn )
	{
		if ( !( toleranceIn > 0.0 && toleranceIn <= 1.0 ) )
			throw std::invalid_argument( "meq::BorderedPicardThenNewtonPolicy: the handoff tolerance is a fraction "
			                             "of the cold merit, in ( 0, 1 ]" );
	}

	LinearisationChoice BorderedPicardThenNewtonPolicy::initial() const
	{
		return LinearisationChoice{ 0.0, 0.0, 0.0 };
	}

	LinearisationChoice BorderedPicardThenNewtonPolicy::choose( StepRecord const &record )
	{
		/*
		 * A_lin UNTIL THE HANDOFF, NEWTON AFTER IT, AND THE HANDOFF IS ONE-WAY.
		 * At the head it is the merit reaching the looser of the run's target
		 * and the tolerance of the cold merit; at the loop's stopping site and
		 * its three failure sites it is that site reached under A_lin, since
		 * Picard's job is not to solve the problem but to hand Newton a state.
		 */
		if ( picard )
		{
			bool const reached = record.merit <= stoppingTarget( record.target, record.reference );
			bool const handOff = record.site == StepRecord::Site::Head ? reached : true;
			if ( handOff )
			{
				picard = false;
				atTolerance = record.site == StepRecord::Site::Head || record.site == StepRecord::Site::Stopping;
			}
		}
		return picard ? initial() : LinearisationChoice{};
	}

	double BorderedPicardThenNewtonPolicy::stoppingTarget( double target, double reference ) const
	{
		// The looser of the two, so a handoff tolerance below the run's own
		// makes the Newton phase a formality rather than doing anything
		// surprising.
		return picard ? std::max( target, tolerance*reference ) : target;
	}

	int BorderedPicardThenNewtonPolicy::budgetPhases() const
	{
		// THE BUDGET IS PER PHASE: setNewtonControl()'s cap applies to each,
		// so asking for this never leaves the Newton phase with less room
		// than it would have had alone.
		return 2;
	}

	bool BorderedPicardThenNewtonPolicy::handedOffAtTolerance() const
	{
		return !picard && atTolerance;
	}

	void GradShafranovSolver::setLinearisationPolicy( LinearisationPolicy *policy )
	{
		linearisationPolicyValue = policy;
	}

	LinearisationChoice const &GradShafranovSolver::linearisationChoice() const
	{
		return linearisationChoiceValue;
	}

	int GradShafranovSolver::cutCertificates( mfem::Vector const &state, std::vector< signed char > &certificates ) const
	{
		// TODO(CE-6): K1, the classification kernel; the cut path is refused
		// under a Device until it lands, so this host loop is never one.
		countedHostRead( state, __LINE__ );
		int const elements = potentialFes->GetNE();
		int const potentialStart = blockOffsets[ 1 ];
		bool const fresh = static_cast< int >( certificates.size() ) != elements;
		certificates.resize( static_cast< std::size_t >( elements ), -1 );
		int changed = 0;
		mfem::Array< int > dofs;
		mfem::Vector elfun;
		for ( int e = 0; e < elements; ++e )
		{
			potentialFes->GetElementVDofs( e, dofs );
			elfun.SetSize( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = state( potentialStart + dofs[ i ] );
			signed char const certificate = static_cast< signed char >(
				sourceIntegrator->classifyElement( *potentialFes->GetFE( e ), elfun, e ) );
			std::size_t const at = static_cast< std::size_t >( e );
			if ( !fresh && certificates[ at ] != certificate )
				++changed;
			certificates[ at ] = certificate;
		}
		return changed;
	}

	void GradShafranovSolver::checkCutPlasmaEdge() const
	{
		/*
		 * UNDER A DEVICE THE CUT ELEMENTS WOULD BE A HOST LOOP, and under a
		 * Device nothing should run on one host core. Refused rather than
		 * run slowly and silently.
		 *
		 * TODO(CE-6): the device route -- EDGE-NEWTON-PLAN.md section 5.3's
		 * K1 (classification), K2 (the cut list), K3 (rule construction) and
		 * K4 (the cut source), and section 5.2's additive element-local hook
		 * upstream -- lands with CE-6, and this refusal goes with it. CE-5
		 * and CE-6 merge together for that reason.
		 */
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			throw std::logic_error(
				"meq::GradShafranovSolver::setCutPlasmaEdge: refused under a Device. The "
				"cut elements are a host loop until the device route lands "
				"(EDGE-NEWTON-PLAN.md, CE-6), and a host loop under a Device is a loop "
				"that should be a kernel" );
		if ( conductorFieldSet )
			throw std::logic_error(
				"meq::GradShafranovSolver::setCutPlasmaEdge: refused beside the conductor "
				"split. Its level set is psi_p,h + I_r psi_c, and the interpolant is not "
				"built (EDGE-NEWTON-PLAN.md section 1.2)" );
		/*
		 * THE BORDERS: psi_ax's and psi_bnd's columns and the prescribed
		 * current's column, row and corner read the cut rule with their edge
		 * parts (EDGE-NEWTON-PLAN.md section 1.5), and so does every consumer
		 * of addSourceColumns() that has a cut reading; one that has none
		 * refuses there. What is refused here is what reads the edge some
		 * other way.
		 */
		if ( reactionStabilization || tauFollowsReaction() > 0.0 )
			throw std::logic_error(
				"meq::GradShafranovSolver::setCutPlasmaEdge: refused beside "
				"setTauFollowsReaction(), whose face term reads dF/dpsi at face points with "
				"no reading of a cut element" );
		if ( nonlinearSource )
		{
			auto const *source = dynamic_cast< NormalisedSource const * >( nonlinearSource );
			if ( source == nullptr || !source->admitsCutEdge() )
				throw std::logic_error(
					"meq::GradShafranovSolver::setCutPlasmaEdge: this source does not admit "
					"the cut rule (NormalisedSource::admitsCutEdge())" );
			if ( source->plasmaSupportShape() != PlasmaSupportShape::OneSided )
				throw std::logic_error(
					"meq::GradShafranovSolver::setCutPlasmaEdge: refused beside a box "
					"support. Two level sets in one element are outside Fries & "
					"Omerovic's setting (EDGE-NEWTON-PLAN.md section 8)" );
		}
		if ( potentialFes )
			for ( int e = 0; e < potentialFes->GetNE(); ++e )
			{
				mfem::FiniteElement const *el = potentialFes->GetFE( e );
				if ( el->GetGeomType() != mfem::Geometry::TRIANGLE || el->GetOrder() < 1
				     || el->GetOrder() > 12 )
					throw std::logic_error(
						"meq::GradShafranovSolver::setCutPlasmaEdge: the cut rule is "
						"for triangles of degree 1 to 12" );
			}
		if ( potentialFes )
			probeCutRule( *potentialFes, cutPlasmaEdgeChoice, sourceQuadratureExtra );
	}

	double GradShafranovSolver::anisotropyAt( double radius, double z, double psi,
	                                          double *dDeltaDPsi ) const
	{
		double argument = 0.0;
		double scale = 0.0;
		switch ( anisotropyValue->argument() )
		{
			case Anisotropy::Argument::Position:
				break;
			case Anisotropy::Argument::Flux:
				argument = psi;
				scale = 1.0;
				break;
			case Anisotropy::Argument::NormalisedFlux:
			{
				// The labels as the bordered Newton last set them, which is
				// also what makes a differenced label column see the flux law.
				double const axis = normalisedSource->normalisation();
				double const boundary = normalisedSource->boundaryNormalisation();
				scale = 1.0/( axis - boundary );
				argument = ( psi - boundary )*scale;
				break;
			}
		}
		if ( fieldAnisotropyValue != nullptr )
		{
			if ( dDeltaDPsi != nullptr )
				*dDeltaDPsi = scale == 0.0
				              ? 0.0 : scale*fieldAnisotropyValue->dPressureDPsi( radius, z, argument );
			return fieldAnisotropyValue->pressure( radius, z, argument );
		}
		if ( dDeltaDPsi != nullptr )
			*dDeltaDPsi = scale == 0.0 ? 0.0
			                           : scale*anisotropyValue->dDeltaDPsi( radius, z, argument );
		return anisotropyValue->delta( radius, z, argument );
	}

	void GradShafranovSolver::checkAnisotropyIsElliptic( mfem::GridFunction const *psi ) const
	{
		// SERIAL, AND BEFORE ANY ASSEMBLY, because it throws: an exception
		// cannot leave the threaded element loops the weight is evaluated in.
		// The rule is order 2k + 2, above the flux mass's own 2k on an affine
		// triangle, and the vertices are added so that a Delta peaking on an
		// element's corner is seen.
		//
		// A meq::FieldAnisotropy reads the solved flux as well, at the rule's
		// points alone: a vertex may sit on R = 0, where |q| = |m|/R is not
		// formed. Its root never reaches 1 at a positive |q|, so what is
		// refused is a point with no root.
		if ( fieldAnisotropyValue != nullptr )
		{
			checkFieldAnisotropyHasARoot( psi );
			return;
		}
		mfem::Mesh &mesh = *fluxFes->GetMesh();
		mfem::IsoparametricTransformation transformation;
		mfem::Vector x;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mesh.GetElementTransformation( e, &transformation );
			mfem::Geometry::Type const geometry = mesh.GetElementBaseGeometry( e );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get(
				geometry, 2*fluxFes->GetOrder( e ) + 2 );
			mfem::IntegrationRule const &vertices = *mfem::Geometries.GetVertices( geometry );
			for ( mfem::IntegrationRule const *points : { &rule, &vertices } )
			{
				for ( int i = 0; i < points->GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = points->IntPoint( i );
					transformation.Transform( ip, x );
					double const psiValue = psi != nullptr ? psi->GetValue( e, ip ) : 0.0;
					double const delta = anisotropyAt( x( 0 ), x( 1 ), psiValue, nullptr );
					if ( !( 1.0 - delta > 0.0 ) )
					{
						std::ostringstream message;
						message << "meq::GradShafranovSolver: 1 - Delta = " << 1.0 - delta
						        << " at ( " << x( 0 ) << ", " << x( 1 ) << " ), in element " << e
						        << ( psi != nullptr ? ", on the solve's last psi" : "" )
						        << ". Delta >= 1 is the firehose limit, where the operator"
						        << " -div( ( 1 - Delta )/R grad psi ) stops being elliptic;"
						        << " MEQ refuses it rather than clipping Delta.";
						if ( psi != nullptr )
							throw std::runtime_error( message.str() );
						throw std::invalid_argument( message.str() );
					}
				}
			}
		}
	}

	void GradShafranovSolver::checkFieldAnisotropyHasARoot( mfem::GridFunction const *psi ) const
	{
		if ( psi == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver: a Delta that reads B is checked on the solved answer alone" );
		mfem::Mesh &mesh = *fluxFes->GetMesh();
		mfem::real_t const *const flux = darcyFlux.HostRead();
		mfem::IsoparametricTransformation transformation;
		mfem::Vector x;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mesh.GetElementTransformation( e, &transformation );
			mfem::Geometry::Type const geometry = mesh.GetElementBaseGeometry( e );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get(
				geometry, 2*fluxFes->GetOrder( e ) + 2 );
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( i );
				transformation.Transform( ip, x );
				double const radius = x( 0 );
				double const z = x( 1 );
				double const pressure = anisotropyAt( radius, z, psi->GetValue( e, ip ), nullptr );
				double u[ 2 ] = { 0.0, 0.0 };
				solvedFluxAt( flux, e, ip, u[ 0 ], u[ 1 ] );
				double gradient[ 2 ] = { 0.0, 0.0 };
				if ( conductorFieldSet != nullptr )
					conductorFieldSet->gradPsi( radius, z, gradient[ 0 ], gradient[ 1 ] );
				double fluxSquared = 0.0;
				for ( int d = 0; d < 2; ++d )
				{
					double const moment = radius*u[ d ] - gradient[ d ];
					fluxSquared += moment*moment;
				}
				fluxSquared /= radius*radius;
				if ( fieldDelta( pressure, fluxSquared ).exists )
					continue;
				std::ostringstream message;
				message << "meq::GradShafranovSolver: mu0 Delta_p = " << pressure
				        << " T^2 against |q|^2 = " << fluxSquared << " T^2 at ( " << radius
				        << ", " << z << " ), in element " << e << ", on the solve's last answer."
				        << " Delta = mu0 Delta_p/B^2 at B = |q|/( 1 - Delta ) has no root there: "
				        << ( pressure < 0.0
				             ? "|q|^2 < -4 mu0 Delta_p, past the fold where Delta = -1 and no B"
				               " carries so little flux"
				             : "the flux vanishes, and Delta reaches the firehose limit" )
				        << ". MEQ refuses it rather than clipping Delta.";
				throw std::runtime_error( message.str() );
			}
		}
	}

	void GradShafranovSolver::setSource( mfem::Coefficient &fIn )
	{
		// A NEW SOURCE IS A NEW PROBLEM, so the carried axis goes. See the
		// seeding of previousAxisR in solveWithNormalisation(): a seeded search
		// FOLLOWS the extremum it starts from, which is continuation between
		// sweeps of one equilibrium and a wrong answer between two different
		// ones. Clearing costs one sweep on the next solve and nothing after.
		axisLocatedValue = false;
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: the forms are already built; the source has to be set before the first solve" );
		if ( nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: a psi-dependent source is already set; one solver holds one source" );
		if ( linearSource )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: a source is already set; one solver holds one source" );

		linearSource = &fIn;

		// The potential right hand side is -( F/R, w ), and both signs in that are
		// real. The 1/R is the equation's: the right hand side is F/R, not F. The
		// minus is DarcyForm's: constructed with its default bsymmetrize = true it
		// assembles the second block row as -B q - Mp psi = bp, so the datum handed
		// to it is the negative of the source of div q. Measured: with +F/R the L2
		// error against the exact solution is flat at 7.3e-2 through four
		// refinements, with -F/R it converges at k+1.
		potentialRhsCoeff = std::make_unique<mfem::ProductCoefficient>( negativeInverseRadius,
		                                                                *linearSource );
	}

	void GradShafranovSolver::setSource( Source const &fIn )
	{
		// A NEW SOURCE IS A NEW PROBLEM, so the carried axis goes. See the
		// seeding of previousAxisR in solveWithNormalisation(): a seeded search
		// FOLLOWS the extremum it starts from, which is continuation between
		// sweeps of one equilibrium and a wrong answer between two different
		// ones. Clearing costs one sweep on the next solve and nothing after.
		axisLocatedValue = false;
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: the forms are already built; the source has to be set before the first solve" );
		if ( linearSource )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: a psi-independent source is already set; one solver holds one source" );
		// AND A SECOND SOURCE OF THE SAME KIND, which until SolverContract.cpp went
		// looking was the one way round "one solver holds one source": the checks
		// were symmetric ACROSS the two overloads and silent WITHIN each, so
		// setSource( a ); setSource( b ) replaced a with b without a word and the
		// solve answered a different question than the caller had asked.
		if ( nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::setSource: a source is already set; one solver holds one source" );

		// Nothing else to do here. Unlike the linear case there is no coefficient
		// to build: the source does not reach a right hand side at all, it becomes
		// a SourceIntegrator on the non-linear potential mass form, where Newton
		// can differentiate it. See buildForms().
		nonlinearSource = &fIn;
	}

	void GradShafranovSolver::setSource( NormalisedSource &fIn, double psiAxisGuessIn )
	{
		// A NEW SOURCE IS A NEW PROBLEM, so the carried axis goes. See the
		// seeding of previousAxisR in solveWithNormalisation(): a seeded search
		// FOLLOWS the extremum it starts from, which is continuation between
		// sweeps of one equilibrium and a wrong answer between two different
		// ones. Clearing costs one sweep on the next solve and nothing after.
		axisLocatedValue = false;
		if ( !std::isfinite( psiAxisGuessIn ) || psiAxisGuessIn == 0.0 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setSource: the psi_ax guess must be finite and non-zero" );
		/*
		 * NO ORDERING IS REFUSED HERE, AND THAT HAS BEEN SETTLED TWICE.
		 *
		 * A guard once refused MFEM's NLOrdering::LineariseThenCondense, on the
		 * reasoning that the reduced operator was a linearised residual between
		 * GetGradient() calls, so psi_ax -- which enters only through the source
		 * -- would be invisible to a finite difference of it and the border would
		 * come back zero. That was read out of a header summary rather than out
		 * of the code under it, and the code read the source afresh on every
		 * residual evaluation. Measured, both orderings reached the same psi_ax
		 * to every digit printed. The guard went, and then the mode did: upstream
		 * deleted it as a condensation in disguise.
		 *
		 * WHAT REPLACED IT MAKES THE QUESTION MOOT. Under NonlinearOrdering::NPC
		 * psi is an unknown of the system rather than a function of the trace, so
		 * two of the three bordered quantities stop being differences at all --
		 * the border row is exactly -e_j and the corner is exactly 1. Only
		 * c = dR/ds is differenced, in a SCALAR, and s reaches every element's
		 * source under either ordering. There is nothing left for a linearisation
		 * history to hide.
		 *
		 * The moral is the one this tree keeps relearning, and it is why the
		 * guard is recorded rather than merely deleted: it was written from a
		 * header comment rather than from the code under it.
		 */

		// The ordinary checks first, and through the ordinary overload, so that
		// "one solver holds one source" is enforced in exactly one place.
		setSource( static_cast<Source const &>( fIn ) );

		normalisedSource = &fIn;
		psiAxisValue = psiAxisGuessIn;
		normalisationResidualValue = 0.0;
	}

	double GradShafranovSolver::axisFlux( mfem::Vector const &trace, int *element )
	{
		if ( !normalisedSource )
			throw std::logic_error( "meq::GradShafranovSolver::axisFlux: psi_ax is not an unknown of this solver" );
		if ( !prepared )
			throw std::logic_error( "meq::GradShafranovSolver::axisFlux: prepare() has not been called" );
		return recoverPeak( trace, psiAxisValue, psiBoundaryValue, element );
	}

	void GradShafranovSolver::setBorderColumn( BorderColumn choice )
	{
		borderColumnChoice = choice;
	}

	void GradShafranovSolver::setNormalisationCoupling( Normalisation choice )
	{
		normalisationChoice = choice;
	}

	GradShafranovSolver::Normalisation GradShafranovSolver::normalisationCoupling() const
	{
		return normalisationChoice;
	}

	bool GradShafranovSolver::normalisationIsUnknown() const
	{
		return normalisedSource != nullptr;
	}

	double GradShafranovSolver::psiAxis() const
	{
		return psiAxisValue;
	}

	double GradShafranovSolver::normalisationResidual() const
	{
		return normalisationResidualValue;
	}

	/*
	 * The Picard map as an Operator, so KINSOL can iterate it.
	 *
	 * KINSOL reads Mult() differently by strategy: for KIN_NONE and
	 * KIN_LINESEARCH it is the residual F( u ) and the target is F = 0; for
	 * KIN_FP it is the fixed point map G( u ) and the target is u = G( u ). This
	 * is the latter -- one frozen-source assembly and one linear solve per call.
	 */
	class PicardMap : public mfem::Operator
	{
		public:
			using Step = std::function<void( mfem::Vector const &, mfem::Vector & )>;

			PicardMap( int size, Step stepIn )
				: mfem::Operator( size ), step( std::move( stepIn ) )
			{
			}

			/// MFEM's spelling, from mfem::Operator.
			void Mult( mfem::Vector const &x, // NOLINT(readability-identifier-naming)
			           mfem::Vector &y ) const override
			{
				step( x, y );
			}

		private:
			Step step;
	};

	/*
	 * R( x ) - b as an Operator, because KINSOL will not take a right hand side.
	 *
	 * mfem::KINSolver derives from mfem::NewtonSolver, which reads as though the
	 * two were interchangeable, and CLAUDE.md said so. They are not, and the
	 * difference is silent: NewtonSolver::Mult( b, x ) forms R = oper( x ) - b,
	 * while KINSolver::Mult declares its first argument WITHOUT A NAME and solves
	 * oper( x ) = 0. Hand KINSOL a problem with a non-zero right hand side and it
	 * converges -- to the solution of a different problem.
	 *
	 * This reproduces NewtonSolver's residual exactly, which is what keeps the
	 * comparison between the two honest: whatever b holds on the essential trace
	 * rows, both paths subtract the same thing.
	 *
	 * GetGradient forwards untouched. The shift is constant, so it contributes
	 * nothing to the Jacobian.
	 */
	class ShiftedResidual : public mfem::Operator
	{
		public:
			ShiftedResidual( mfem::Operator &operatorIn, mfem::Vector const &rhsIn )
				: mfem::Operator( operatorIn.Height(), operatorIn.Width() ),
				  residual( operatorIn ), shift( rhsIn )
			{
			}

			/// MFEM's spelling, from mfem::Operator.
			void Mult( mfem::Vector const &x, // NOLINT(readability-identifier-naming)
			           mfem::Vector &y ) const override
			{
				residual.Mult( x, y );
				y -= shift;
			}

			/// MFEM's spelling, from mfem::Operator.
			mfem::Operator &GetGradient( // NOLINT(readability-identifier-naming)
				mfem::Vector const &x ) const override
			{
				return residual.GetGradient( x );
			}

		private:
			mfem::Operator &residual;
			mfem::Vector const &shift;
	};

	/*
	 * THE PLASMA'S CONNECTED COMPONENT, REFRESHED BEFORE EVERY RESIDUAL AND
	 * EVERY JACOBIAN -- XP-1.
	 *
	 * The support is a functional of the iterate, so the fill has to be redone
	 * as the iterate moves, and the only things that see the iterate are Mult()
	 * and GetGradient(). Wrapping the operator is what puts the refresh there
	 * without either solve path having to know about it.
	 *
	 * **AND REFRESHING INSIDE THE LOOP IS ALLOWED BECAUSE IT WAS MEASURED, NOT
	 * BECAUSE IT IS CONVENIENT.** FB-4 records that a source with p'( 0 ) != 0
	 * makes the assembled residual genuinely discontinuous and Newton then
	 * converges from nowhere -- not from the exact solution, not under
	 * PicardThenNewton. A CONNECTIVITY change looks like a jump of the same
	 * species and a worse one: a lobe leaving the component takes its whole
	 * integral with it, O( 1 ), however smoothly the profile vanishes at the
	 * edge.
	 *
	 * The watershed does not exercise it. What changes hands as the level slides
	 * is a STRADDLING element, where Psi is near zero and the profile with it,
	 * so int |F| over the confined support falls by 3.94 and then 3.96 as the
	 * sampling is quartered -- against 3.99 and 4.00 for the pointwise support,
	 * i.e. as continuous as the test it replaces. A fixed-ring rule DID jump on
	 * the same experiment, 1.68 then 1.20, which is what says the property
	 * belongs to the rule. tests/convergence/PlasmaConnectivity.cpp is that
	 * measurement, taken the way PlasmaEdgeConvergence takes the j = 0 one.
	 */
	/*
	 * THE LEG TIMERS -- HDG-NEWTON-STEP-PROFILE-FROM-HDGDEV.md's level 1.
	 *
	 * Two wrappers, and WHERE THEY GO IN THE CHAIN IS THE WHOLE DESIGN. The
	 * operator one is placed INNERMOST, around the bare mfem::DarcyNPCOperator
	 * and inside both ComponentRefreshed and ShiftedResidual, so that the flood
	 * fill and the right-hand-side shift are charged to their own leg and to the
	 * remainder respectively rather than to the integrators. The solver one
	 * wraps the direct solver MEQ owns BEFORE mfem::DarcyNPCSolver receives it,
	 * so it catches the factorisation and the backsolve wherever MFEM calls them
	 * from -- which is the point, since MEQ does not have to know whether
	 * DarcyNPCSolver::SetOperator or ::Mult reaches the package.
	 *
	 * Neither wrapper allocates, and neither copies a vector. That matters
	 * because the request names allocation-attributed-to-arithmetic as one of
	 * the three things that would spoil the measurement: a wrapper that made a
	 * temporary per call would put its own malloc inside the leg it is timing.
	 */
	double profileNow()
	{
		using namespace std::chrono;
		return duration<double>( steady_clock::now().time_since_epoch() ).count();
	}

	/**
	 * THE PROCESS'S CPU SECONDS, READ BESIDE EVERY LEG'S WALL SECONDS.
	 *
	 * Wall time says how long a leg took and cannot say whether it used the
	 * machine. `cpu/wall` is the mean number of cores busy in it, so a leg
	 * that threads reads near the thread count and one that does not reads
	 * near 1 -- in ONE run, where otherwise it takes a pair of runs at
	 * different thread counts and the arithmetic of Amdahl to say the same
	 * thing. That difference is the whole reason this exists: the question
	 * "is this threaded" is asked of a leg far more often than anyone is
	 * willing to take two runs to answer it.
	 *
	 * IT COUNTS SPIN. A thread waiting at an OpenMP barrier burns CPU before
	 * it sleeps, so a leg whose threads mostly wait reads HIGH rather than
	 * low, and `OMP_WAIT_POLICY=passive` is what separates the two readings.
	 * See MEASUREMENTS.md M-126, where that gap is two fifths of the process.
	 *
	 * `CLOCK_PROCESS_CPUTIME_ID` is process-wide, so a leg's figure includes
	 * anything else the process is doing -- which for MEQ, being serial
	 * outside its own OpenMP regions, is nothing.
	 */
	double profileCpuNow()
	{
		timespec now = {};
		if ( clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now ) != 0 )
			return 0.0;
		return static_cast<double>( now.tv_sec )
		       + 1.0e-9*static_cast<double>( now.tv_nsec );
	}

	/**
	 * A LEG TIMER THAT SURVIVES AN EARLY RETURN, WHICH IS WHY IT IS A CLASS.
	 *
	 * The legs it serves -- peakAt(), refreshLimiterContact() -- have several
	 * return paths each, and a pair of profileNow() calls around a body is one
	 * `return` away from charging nothing and reporting a call. Scope-bound, it
	 * cannot be got wrong that way.
	 *
	 * The clock is read twice per construction, which at the call counts on the
	 * bordered path is nanoseconds against legs measured in tenths of a second.
	 * Do not put one inside rowDot(): it runs ( N + 4 ) squared times per step
	 * and the block around the dense elimination measures the same thing for
	 * one pair of reads.
	 */
	class LegTimer
	{
		public:
			LegTimer( double &secondsIn, double &cpuSecondsIn, long &calls )
				: seconds( secondsIn ), cpuSeconds( cpuSecondsIn ),
				  started( profileNow() ), startedCpu( profileCpuNow() )
			{
				++calls;
			}

			~LegTimer()
			{
				seconds += profileNow() - started;
				cpuSeconds += profileCpuNow() - startedCpu;
			}

			LegTimer( LegTimer const & ) = delete;
			LegTimer &operator=( LegTimer const & ) = delete;

		private:
			double &seconds;
			double &cpuSeconds;
			double started;
			double startedCpu;
	};

	class TimedOperator : public mfem::Operator
	{
		public:
			TimedOperator( mfem::Operator &operatorIn,
			               GradShafranovSolver::StepProfile &profileIn )
				: mfem::Operator( operatorIn.Height(), operatorIn.Width() ),
				  inner( operatorIn ), profile( profileIn )
			{
			}

			/// MFEM's spelling, from mfem::Operator.
			void Mult( mfem::Vector const &x, // NOLINT(readability-identifier-naming)
			           mfem::Vector &y ) const override
			{
				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				inner.Mult( x, y );
				profile.residualSeconds += profileNow() - t0;
				profile.residualCpuSeconds += profileCpuNow() - c0;
				++profile.residualCalls;
			}

			/// MFEM's spelling, from mfem::Operator.
			mfem::Operator &GetGradient( // NOLINT(readability-identifier-naming)
				mfem::Vector const &x ) const override
			{
				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				mfem::Operator &grad = inner.GetGradient( x );
				profile.gradientSeconds += profileNow() - t0;
				profile.gradientCpuSeconds += profileCpuNow() - c0;
				++profile.gradientCalls;
				return grad;
			}

		private:
			mfem::Operator &inner;
			GradShafranovSolver::StepProfile &profile;
	};

	class TimedSolver : public mfem::Solver
	{
		public:
			TimedSolver( mfem::Solver &solverIn,
			             GradShafranovSolver::StepProfile &profileIn )
				: mfem::Solver( solverIn.Height(), solverIn.Width() ),
				  inner( solverIn ), profile( profileIn )
			{
#ifdef MFEM_USE_MKL_PARDISO
				pardiso = dynamic_cast<mfem::PardisoSolver const *>( &inner );
#endif
			}

			/// MFEM's spelling, from mfem::Solver.
			void SetOperator( // NOLINT(readability-identifier-naming)
				mfem::Operator const &op ) override
			{
				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				inner.SetOperator( op );
				profile.traceFactorSeconds += profileNow() - t0;
				profile.traceFactorCpuSeconds += profileCpuNow() - c0;
				++profile.traceFactorCalls;
#ifdef MFEM_USE_MKL_PARDISO
				if ( pardiso )
					profile.tracePerturbedPivots += pardiso->GetNumPerturbedPivots();
#endif
				// The wrapper's own shape follows the wrapped solver's, which only
				// becomes known here: a direct solver sizes itself on its matrix.
				height = inner.Height();
				width = inner.Width();
			}

			/// MFEM's spelling, from mfem::Solver.
			void Mult( mfem::Vector const &b, // NOLINT(readability-identifier-naming)
			           mfem::Vector &x ) const override
			{
				// FORWARDED, because a wrapper that swallows it would change the
				// answer rather than only the timing. The direct solvers ignore
				// the flag today, and a decorator has no business deciding that
				// for whatever it wraps.
				inner.iterative_mode = iterative_mode;

				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				inner.Mult( b, x );
				profile.traceSolveSeconds += profileNow() - t0;
				profile.traceSolveCpuSeconds += profileCpuNow() - c0;
				++profile.traceSolveCalls;
				countRefinement();
			}

			/**
			 * MFEM's spelling, from mfem::Operator.
			 *
			 * FORWARDED RATHER THAN INHERITED, AND THAT IS THE WHOLE POINT OF THE
			 * OVERRIDE. mfem::Operator::ArrayMult()'s base implementation LOOPS
			 * Mult(), so a decorator that does not override it silently un-blocks
			 * whatever it wraps -- and PardisoSolver, CuDSSSolver, MUMPSSolver,
			 * SuperLUSolver and STRUMPACKSolver all override ArrayMult to walk
			 * their factors ONCE for every column. Inheriting the base sends them
			 * K separate walks instead, with identical answers and identical call
			 * counts, which is exactly why the loss would be invisible.
			 *
			 * The counter still rises by one per COLUMN, so `traceSolveCalls`
			 * keeps meaning backsolves and the bordered step still reads as N + 2
			 * of them against one factorisation. The seconds are the blocked
			 * call's, which is the quantity being measured.
			 */
			void ArrayMult( // NOLINT(readability-identifier-naming)
				mfem::Array<mfem::Vector const *> const &b,
				mfem::Array<mfem::Vector *> &x ) const override
			{
				// As Mult() above, and for the same reason.
				inner.iterative_mode = iterative_mode;

				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				inner.ArrayMult( b, x );
				profile.traceSolveSeconds += profileNow() - t0;
				profile.traceSolveCpuSeconds += profileCpuNow() - c0;
				profile.traceSolveCalls += b.Size();
				countRefinement();
			}

		private:
			/// One solve phase, however many columns it carried: `iparm[6]` is
			/// the steps that phase took. StepProfile::traceSolvePhases.
			void countRefinement() const
			{
#ifdef MFEM_USE_MKL_PARDISO
				if ( !pardiso )
					return;
				int const steps = pardiso->GetNumRefinementSteps();
				++profile.traceSolvePhases;
				profile.traceRefinementSteps += steps;
				profile.traceRefinementMost = std::max( profile.traceRefinementMost,
				                                        steps );
#endif
			}

			mfem::Solver &inner;
			GradShafranovSolver::StepProfile &profile;
#ifdef MFEM_USE_MKL_PARDISO
			/// `inner` when it is PARDISO, whose counters the profile reads.
			mfem::PardisoSolver const *pardiso = nullptr;
#endif
	};

	class ComponentRefreshed : public mfem::Operator
	{
		public:
			using Refresh = std::function<void( mfem::Vector const & )>;

			ComponentRefreshed( mfem::Operator &operatorIn, Refresh refreshIn )
				: mfem::Operator( operatorIn.Height(), operatorIn.Width() ),
				  residual( operatorIn ), refresh( std::move( refreshIn ) )
			{
			}

			/// MFEM's spelling, from mfem::Operator.
			void Mult( mfem::Vector const &x, // NOLINT(readability-identifier-naming)
			           mfem::Vector &y ) const override
			{
				refresh( x );
				residual.Mult( x, y );
			}

			/// MFEM's spelling, from mfem::Operator.
			mfem::Operator &GetGradient( // NOLINT(readability-identifier-naming)
				mfem::Vector const &x ) const override
			{
				// AT THE SAME STATE AS THE RESIDUAL, which is the whole reason
				// this is a wrapper rather than a call in one place: a Jacobian
				// assembled against a DIFFERENT support from the residual it is
				// meant to differentiate is exactly the failure CLAUDE.md
				// records as invisible to a convergence table.
				refresh( x );
				return residual.GetGradient( x );
			}

		private:
			mfem::Operator &residual;
			Refresh refresh;
	};


	void GradShafranovSolver::setBoundaryData( mfem::Coefficient &boundaryIn )
	{
		boundaryData = &boundaryIn;
	}

	void GradShafranovSolver::dropGuessSeed()
	{
		guessSeedFrom = nullptr;
		guessSeedPotential.SetSize( 0 );
		guessSeedTrace.SetSize( 0 );
		guessSeedFlux.SetSize( 0 );
	}

	void GradShafranovSolver::setInitialGuess( mfem::Coefficient &psiGuess )
	{
		dropGuessSeed();
		ownedInitialGuess.reset();
		initialGuess = &psiGuess;
		initialGuessField = nullptr;
		prepared = false;
	}

	void GradShafranovSolver::setInitialGuess( mfem::GridFunction const &psiGuess )
	{
		dropGuessSeed();
		// GridFunctionCoefficient takes a non-const pointer but only reads, which
		// is why the public interface can promise const.
		ownedInitialGuess = std::make_unique<mfem::GridFunctionCoefficient>(
			const_cast<mfem::GridFunction *>( &psiGuess ) );
		initialGuess = ownedInitialGuess.get();
		initialGuessField = &psiGuess;
		prepared = false;
	}

	namespace
	{
		/*
		 * A GUESS FIELD, READ AS GridFunction READS ITSELF, FROM SEVERAL THREADS.
		 *
		 * GridFunctionCoefficient and GradientGridFunctionCoefficient cannot be
		 * shared by threads, for two reasons in MFEM rather than in the field.
		 * GridFunction::GetValue( ElementTransformation &, ... ) takes the
		 * two-argument GetElementDofs(), which writes the SPACE's mutable
		 * DoFTrans (Threading.hpp's second hazard); and its dot product is
		 * Vector::operator*, which under a Device reduces through a static
		 * workspace. These are the ELEMENT arms of GetValue() and GetGradient()
		 * line for line, with a local DofTransformation, an explicit sum, and
		 * the values read through a host pointer the caller took once, before
		 * any thread, so that nothing here reaches MFEM's memory manager.
		 *
		 * Only for a field on the solver's own mesh: MFEM's coefficients map a
		 * point through RefinedToCoarse() when the element counts differ, and
		 * these do not.
		 */
		class GuessFieldValue : public mfem::Coefficient
		{
			public:
				GuessFieldValue( mfem::FiniteElementSpace const &spaceIn,
				                 mfem::real_t const *valuesIn )
					: space( spaceIn ), values( valuesIn )
				{
				}

				mfem::real_t Eval( mfem::ElementTransformation &transformation,
				                   mfem::IntegrationPoint const &point ) override
				{
					MFEM_VERIFY( transformation.ElementType
					             == mfem::ElementTransformation::ELEMENT,
					             "GuessFieldValue reads volume elements only" );
					int const element = transformation.ElementNo;
					mfem::Array<int> dofs;
					mfem::DofTransformation unused;
					space.GetElementDofs( element, dofs, unused );
					mfem::FiniteElement const &fe = *space.GetFE( element );
					mfem::Vector shape( dofs.Size() );
					if ( fe.GetMapType() == mfem::FiniteElement::VALUE )
						fe.CalcShape( point, shape );
					else
					{
						transformation.SetIntPoint( &point );
						fe.CalcPhysShape( transformation, shape );
					}
					mfem::real_t sum = 0.0;
					for ( int i = 0; i < dofs.Size(); ++i )
						sum += shape( i )*valueAt( dofs[ i ] );
					return sum;
				}

			private:
				// GetSubVector()'s reading of a signed dof index.
				mfem::real_t valueAt( int dof ) const
				{
					return dof >= 0 ? values[ dof ] : -values[ -1 - dof ];
				}

				mfem::FiniteElementSpace const &space;
				mfem::real_t const *values;
		};

		class GuessFieldGradient : public mfem::VectorCoefficient
		{
			public:
				GuessFieldGradient( mfem::FiniteElementSpace const &spaceIn,
				                    mfem::real_t const *valuesIn )
					: mfem::VectorCoefficient( spaceIn.GetMesh()->SpaceDimension() ),
					  space( spaceIn ), values( valuesIn )
				{
				}

				void Eval( mfem::Vector &gradient,
				           mfem::ElementTransformation &transformation,
				           mfem::IntegrationPoint const & ) override
				{
					MFEM_VERIFY( transformation.ElementType
					             == mfem::ElementTransformation::ELEMENT,
					             "GuessFieldGradient reads volume elements only" );
					int const element = transformation.ElementNo;
					mfem::FiniteElement const &fe = *space.GetFE( element );
					int const dim = fe.GetDim(), dof = fe.GetDof();
					mfem::DenseMatrix dshape( dof, dim );
					mfem::Vector local, reference( dim );
					gradient.SetSize( space.GetMesh()->SpaceDimension() );

					// GetElementDofValues().
					mfem::Array<int> vdofs;
					mfem::DofTransformation doftrans;
					space.GetElementVDofs( element, vdofs, doftrans );
					local.SetSize( vdofs.Size() );
					for ( int i = 0; i < vdofs.Size(); ++i )
						local( i ) = vdofs[ i ] >= 0 ? values[ vdofs[ i ] ]
						                             : -values[ -1 - vdofs[ i ] ];
					doftrans.InvTransformPrimal( local );

					fe.CalcDShape( transformation.GetIntPoint(), dshape );
					dshape.MultTranspose( local, reference );
					transformation.InverseJacobian().MultTranspose( reference, gradient );
				}

			private:
				mfem::FiniteElementSpace const &space;
				mfem::real_t const *values;
		};

		/*
		 * THE FLUX MASS'S WEIGHT, FOR THE SEED: R, or R/( 1 - Delta ) under an
		 * anisotropy, so the seeded q is the q the solve carries. A Delta that
		 * reads psi is read at the guess's psi, through @a psiIn -- a
		 * GuessFieldValue where the loop threads, for the reason above -- and
		 * one that reads B at the guess's gradient, through @a gradientIn,
		 * when that is not null. With no anisotropy this is
		 * FunctionCoefficient( x(0) ) exactly.
		 */
		class AnisotropicSeedWeight : public mfem::Coefficient
		{
			public:
				/// @param deltaIn Delta( R, z, psi, grad_bar psi ), from the
				///        solver's anisotropyAt(), or empty for none.
				AnisotropicSeedWeight(
					std::function<double( double, double, double, double, double )> deltaIn,
					bool readsFluxIn, mfem::Coefficient &psiIn, mfem::VectorCoefficient *gradientIn )
					: delta( std::move( deltaIn ) ), readsFlux( readsFluxIn ), psi( psiIn ),
					  gradient( gradientIn )
				{
				}

				mfem::real_t Eval( mfem::ElementTransformation &transformation,
				                   mfem::IntegrationPoint const &point ) override
				{
					mfem::real_t coordinates[ 3 ];
					mfem::Vector x( coordinates, 3 );
					transformation.Transform( point, x );
					if ( !delta )
						return x( 0 );
					double const psiValue = readsFlux ? psi.Eval( transformation, point ) : 0.0;
					mfem::real_t slope[ 2 ] = { 0.0, 0.0 };
					if ( gradient != nullptr )
					{
						mfem::Vector g( slope, 2 );
						transformation.SetIntPoint( &point );
						gradient->Eval( g, transformation, point );
					}
					return x( 0 )/( 1.0 - delta( x( 0 ), x( 1 ), psiValue, slope[ 0 ], slope[ 1 ] ) );
				}

			private:
				std::function<double( double, double, double, double, double )> delta;
				bool readsFlux;
				mfem::Coefficient &psi;
				mfem::VectorCoefficient *gradient;
		};

		// Vector::SetSubVector()'s writing of a signed dof index, through a
		// raw pointer, which reaches no memory manager.
		void writeAt( mfem::real_t *target, mfem::Array<int> const &dofs,
		              mfem::Vector const &local )
		{
			for ( int i = 0; i < dofs.Size(); ++i )
			{
				if ( dofs[ i ] >= 0 )
					target[ dofs[ i ] ] = local( i );
				else
					target[ -1 - dofs[ i ] ] = -local( i );
			}
		}
	}

	/*
	 * THE FLUX BLOCK OF THE GUESS, WHICH USED TO BE LEFT AT ZERO.
	 *
	 * Under NonlinearOrdering::NPC the unknown is ( q, psi, psihat ), so a guess
	 * that supplies psi and leaves q at zero is not a good starting point with
	 * one row to tidy up -- it is a state whose flux row carries the WHOLE of
	 * ( grad psi_g, v ). CLAUDE.md records the consequence and its own cure:
	 * ||r_0|| goes UP with a good guess, because the guessed state is
	 * inconsistent in exactly the row that couples psi to q.
	 *
	 * That was tolerable while the only cost was an iteration. It is not
	 * tolerable on a free-boundary problem, where the guess is part of the
	 * PROBLEM STATEMENT rather than an optimisation -- the equilibrium is not
	 * unique and the guess is what says which one is wanted. Measured on the
	 * freegs4e limited tokamak, started from that code's own converged answer:
	 * the flux row alone is 5.70e-01 of a 5.70e-01 initial residual, the first
	 * Newton step is correspondingly enormous, and the iterate leaves the branch
	 * it was placed on and converges to a different equilibrium.
	 *
	 * THE PROJECTION IS WEIGHTED AND THAT IS THE WHOLE DESIGN. Writing
	 * `q = ( 1/R ) grad psi_g` and interpolating it at the flux space's nodes is
	 * the obvious thing and is wrong twice over: the closed Gauss-Lobatto basis
	 * puts nodes ON element boundaries, so on FB-A's domain some of them sit at
	 * `R = 0` exactly, where `1/R` is a division of one numerical zero by
	 * another; and nodal interpolation is not what the residual asks for anyway.
	 * The flux row of ( 8a ) is
	 *
	 *     ( R q, v ) + ( psi, div v ) - < psihat, v.n >  =  0
	 *
	 * whose continuous form after integrating by parts is ( R q, v ) =
	 * ( grad psi, v ). Solving THAT for q_h therefore does not merely put q near
	 * the right value, it makes the state satisfy the row -- and the weight R is
	 * exactly the factor that removes the axis singularity rather than guarding
	 * it. V_h is discontinuous, so the solve is element-local: one small dense
	 * factorisation per element, which is the same work assembling the flux mass
	 * matrix costs once.
	 *
	 * The sign is DarcyForm's: the block holds -q, for the reason recorded
	 * against flux(), so the projection is negated on the way in.
	 */
	void GradShafranovSolver::seedFluxFromGuess( mfem::GridFunction const &psiGuess )
	{
		mfem::Mesh &mesh = *fluxFes->GetMesh();
		int const elements = mesh.GetNE();
		mfem::FiniteElementSpace const &guessSpace = *psiGuess.FESpace();

		/*
		 * THREADED, ON EVERY ARM, AND UNDER A Device WHERE THAT IS SAFE.
		 *
		 * One small solve per element with nothing shared but read-only state,
		 * so the answer is the serial loop's whatever the thread count. It was
		 * one core everywhere, and on the DIII-D machine it was most of the
		 * re-assembly leg on every arm, the A100's included (M-325). Like the
		 * warm start it is host work on every arm, and threads under a Device
		 * by meq::setupLoopMayThread(): the guess is read and the flux written
		 * through host pointers taken here, before any thread, so the loop
		 * reaches no registered object except the mesh's nodes, if it has them.
		 * A guess on another mesh takes MFEM's coefficient, on one thread.
		 */
		bool const sameMesh = guessSpace.GetMesh()->GetNE() == elements;
		mfem::GridFunction const *nodes = mesh.GetNodes();
		bool const hostThreads = sameMesh && meq::setupLoopMayThread(
			{ nodes != nullptr ? nodes->GetData() : nullptr } );
		mfem::real_t const *guess = psiGuess.HostRead();
		mfem::real_t *flux = darcyFlux.HostReadWrite();

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( hostThreads )
#endif
		{
			GuessFieldGradient fieldGradient( guessSpace, guess );
			mfem::GradientGridFunctionCoefficient mfemGradient(
				const_cast<mfem::GridFunction *>( &psiGuess ) );
			// The flux mass's own weight, so the seed is the q the solve carries:
			// R, or R/( 1 - Delta ) under an anisotropy.
			GuessFieldValue fieldValue( guessSpace, guess );
			mfem::GridFunctionCoefficient mfemValue( &psiGuess );
			std::function<double( double, double, double, double, double )> delta;
			// Delta at the TOTAL flux: the guess is the remainder under a split.
			// The conductors' load is not in the seed, which is a starting
			// state and not the solve. A Delta that reads B takes the guess's
			// total |grad psi|/R as |q|: an O( Delta ) approximation, in a
			// starting state.
			if ( anisotropyValue != nullptr )
				delta = [ this ]( double radius, double z, double psi, double gradR, double gradZ )
				{
					double const value
						= anisotropyAt( radius, z, psi + conductorPsi( radius, z ), nullptr );
					if ( fieldAnisotropyValue == nullptr )
						return value;
					double conductorR = 0.0;
					double conductorZ = 0.0;
					if ( conductorFieldSet != nullptr )
						conductorFieldSet->gradPsi( radius, z, conductorR, conductorZ );
					gradR += conductorR;
					gradZ += conductorZ;
					return fieldDelta( value, ( gradR*gradR + gradZ*gradZ )/( radius*radius ) ).delta;
				};
			AnisotropicSeedWeight radius(
				std::move( delta ),
				anisotropyValue != nullptr
					&& anisotropyValue->argument() != Anisotropy::Argument::Position,
				sameMesh ? static_cast<mfem::Coefficient &>( fieldValue )
				         : static_cast<mfem::Coefficient &>( mfemValue ),
				fieldAnisotropyValue == nullptr
					? nullptr
					: sameMesh ? static_cast<mfem::VectorCoefficient *>( &fieldGradient )
					           : static_cast<mfem::VectorCoefficient *>( &mfemGradient ) );

			mfem::VectorMassIntegrator mass( radius );
			mfem::VectorDomainLFIntegrator load(
				sameMesh ? static_cast<mfem::VectorCoefficient &>( fieldGradient )
				         : static_cast<mfem::VectorCoefficient &>( mfemGradient ) );

			mfem::Array<int> vdofs;
			mfem::DofTransformation doftrans;
			mfem::DenseMatrix elementMass;
			mfem::Vector elementLoad, elementFlux;

			// A LOCAL transformation, not mesh.GetElementTransformation( int ).
			// That one hands out shared scratch and resets what the previous
			// call returned; this file records the trap in six other places.
			mfem::IsoparametricTransformation transformation;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( int e = 0; e < elements; ++e )
			{
				mfem::FiniteElement const &element = *fluxFes->GetFE( e );
				mesh.GetElementTransformation( e, &transformation );

				mass.AssembleElementMatrix( element, transformation, elementMass );
				load.AssembleRHSElementVect( element, transformation, elementLoad );

				mfem::DenseMatrixInverse inverse( elementMass );
				elementFlux.SetSize( elementLoad.Size() );
				inverse.Mult( elementLoad, elementFlux );
				elementFlux.Neg();

				// SetSubVector() never applied the transformation either.
				fluxFes->GetElementVDofs( e, vdofs, doftrans );
				writeAt( flux, vdofs, elementFlux );
			}
		}
	}

	void GradShafranovSolver::setGlobalisation( Globalisation choice )
	{
#ifndef MFEM_USE_SUNDIALS
		// BorderedPicardThenNewton is exempt and is the only value that is.
		// Every other non-default on this list is a KINSOL strategy or reaches
		// one through solveByPicardThenNewton(); that one is MEQ's own loop in
		// solveWithNormalisation(), assembling MEQ's own Jacobian, and it calls
		// nothing in SUNDIALS.
		if ( choice != Globalisation::None
		     && choice != Globalisation::BorderedPicardThenNewton )
			throw std::logic_error(
				"meq::GradShafranovSolver::setGlobalisation: MFEM was built without "
				"MFEM_USE_SUNDIALS, so no KINSOL strategy is available" );
#endif
		globalisationChoice = choice;
		// built, not just prepared, as setNonlinearOrdering and setLocalSolver
		// beside it do. Every globalisation assembles the same forms -- the
		// Picard ones iterate on Newton's own NPC residual, see solveByPicard()
		// -- so a change of path costs one fresh assembly and guarantees that
		// PicardThenNewton, which switches twice in one solve(), carries no
		// state from one stage's forms into the other's.
		built = false;
		prepared = false;
	}

	void GradShafranovSolver::setPicardDamping( double damping )
	{
		if ( !( damping > 0.0 ) || damping > 1.0 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setPicardDamping: the damping must be in ( 0, 1 ]" );
		picardDamping = damping;
	}

	void GradShafranovSolver::setAndersonDepth( int depth )
	{
		if ( depth < 0 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setAndersonDepth: the depth cannot be negative" );
		andersonDepth = depth;
	}

	/*
	 * Anderson-accelerated Picard, which is the GS papers' own method.
	 *
	 * KINSOL's KIN_FP reads the operator as the fixed point map G( u ) and drives
	 * u = G( u ); KINSetMAA turns on Anderson with the given subspace depth.
	 * MFEM's KINSolver::Mult forwards to oper->Mult() and lets KINSOL interpret
	 * it, so the same wrapper serves both readings -- which is convenient and is
	 * also the trap recorded in setGlobalisation().
	 *
	 * The unknown KINSOL sees is psi_h in W_h, not the trace. That is a
	 * different iteration from every other path in this file, and it is why
	 * this is a separate function rather than another case in solve()'s switch.
	 *
	 * **THE MAP IS THE CLASSICAL ONE AND IT IS EVALUATED AS A CORRECTION.**
	 * G( u ) = A_lin^-1 b( u ) is the linear problem with F frozen at u. What
	 * is computed is
	 *
	 *     x = ( q, u, psihat )        q and psihat from the last call
	 *     G( u ) = the u block of  x - A_lin^-1 R( x )
	 *
	 * where R is the NPC residual Newton drives to zero and A_lin its Jacobian
	 * with the reaction left out, which is FieldLinearisation::Picard. R is
	 * affine in ( q, u, psihat ) once F is frozen at u, and A_lin is exactly its
	 * derivative there, so one correction lands on A_lin^-1 b( u ) WHATEVER q AND
	 * psihat WERE. In exact arithmetic this is the same map, step for step, as
	 * putting F( u ) on the right hand side and solving the condensed system for
	 * the whole field.
	 *
	 * **IN FLOATING POINT IT IS NOT, AND THE DIFFERENCE IS WHERE THE FIXED POINT
	 * IS.** Solving for the whole field puts the whole field through the
	 * element-local eliminations and the trace solve every step, so the map
	 * carries their forward error at full size, and a fixed point sits wherever
	 * that error lets it. Measured on GS-2 section 4.2 at k = 1, one application
	 * of the condensed map AT NEWTON'S CONVERGED ANSWER moved psi by 3.06e-05 at
	 * n = 32 and 4.37e-05 at n = 48 in single, against a psi of 0.3 -- about a
	 * thousand eps -- and by 1.04e-13 at n = 48 in double, which is the same
	 * thousand eps of that format: a property of the route, not of the
	 * precision. PARDISO's iterative refinement, extended-precision residuals
	 * included, moved neither figure, and rebuilding the whole trace through
	 * the solve each step while correcting the potential still reaches
	 * Newton's answer, so it is not the trace solve: it is the element-local
	 * elimination that recovers the potential from the trace. In single
	 * that left Anderson-Picard's answer 6.7e-05 (median over the sample cloud)
	 * from Newton's on the n = 32 mesh, where Newton reproduces double to 4e-08,
	 * and stalled the iteration at a scaled update of 1e-05 however long it ran.
	 *
	 * As a correction, the eliminations and the solve touch only the STEP, which
	 * vanishes at the fixed point. What is left is the rounding of R, which is a
	 * product and is Newton's own floor, because the fixed point is now
	 * R( x ) = 0 -- the equation Newton solves, evaluated the same way. Measured
	 * at the same point on n = 48, the corrected map moves psi by 1.49e-07 at
	 * most and 3.8e-08 on an average element in single -- five ulps and one --
	 * and by 8.3e-16 in double, against the condensed map's 4.37e-05 and
	 * 1.04e-13. Anderson-Picard then reaches Newton's maximum of psi to 9.9e-08
	 * relative in single on both resolved meshes, where the condensed map
	 * leaves it 1.6e-05 to 3.1e-05 off; and the iteration counts in double are
	 * the condensed map's to within the drift of a different rounding, 48 to
	 * 240 against 48 to 210.
	 *
	 * Two further consequences, both structural. The Picard paths evaluate F
	 * through SourceIntegrator, the integrator Newton uses, so the quadrature
	 * and the conductor shift are the same code rather than a second coefficient
	 * kept in step with it by hand. And A_lin carries no psi, so every
	 * element-local operation is still one linear solve: the property the
	 * Picard route exists for.
	 */
	void GradShafranovSolver::solveByPicard()
	{
#ifndef MFEM_USE_SUNDIALS
		throw std::logic_error(
			"meq::GradShafranovSolver::solve: a Picard globalisation was asked for "
			"but MFEM was built without MFEM_USE_SUNDIALS" );
#else
		// One assembly to size everything and to give the fixed point its start:
		// the Dirichlet data, and the guess or the state when one was given --
		// which is what Newton starts from too.
		prepared = false;
		prepare();

		// The reaction leaves the Jacobian for this solve and comes back however
		// it exits, so a throw cannot leave a later Newton solve on A_lin.
		struct RestoreLinearisation
		{
			GradShafranovSolver *solver;
			~RestoreLinearisation()
			{
				solver->fieldLinearisationChoice = FieldLinearisation::Newton;
			}
		} const restoreLinearisation { this };
		fieldLinearisationChoice = FieldLinearisation::Picard;

		// Newton's own operator and elimination: see solve(). `darcyRhs` is held
		// by reference and is a member, so it outlives both.
		mfem::DarcyNPCOperator npc( *darcy->GetHybridization(), blockOffsets, darcyRhs );
		// Held across iterations so its symbolic analysis is reused: the trace
		// system's sparsity does not change between them.
		std::unique_ptr<mfem::Solver> const traceOwned =
			makeTraceSolver( traceSolverChoice, true, traceSolverStatisticsValue,
			                 traceRefinementCapValue );
		mfem::Solver &trace = *traceOwned;
		mfem::DarcyNPCSolver correction( trace );

		mfem::Vector residual( npc.Height() );
		mfem::Vector step( npc.Height() );

		// The map. `solution` is the state x, whose potential block potentialGf
		// aliases; q and psihat are whatever the previous call left there.
		auto picardStep = [ & ]( mfem::Vector const &in, mfem::Vector &out )
		{
			potentialGf = in;
			potentialGf.SyncAliasMemory( solution );

			npc.Mult( solution, residual );
			// A_lin depends on nothing that moves, but the elimination factors
			// the local blocks in place, so it is taken afresh each step exactly
			// as Newton's NewtonSolver takes it.
			correction.SetOperator( npc.GetGradient( solution ) );
			step = 0.0;
			correction.Mult( residual, step );
			solution -= step;

			solution.SyncToBlocks();
			potentialGf.SyncMemory( solution.GetBlock( 1 ) );
			out = potentialGf;
		};

		/*
		 * KINSOL'S ITERATE IS A HOST VECTOR GOING IN AND IS READ FROM THE HOST
		 * COMING OUT -- DEVICE-PLAN.md section 1.2's site 1, walked.
		 *
		 * mfem::KINSolver::Mult() solves through an ALIAS of this vector and,
		 * on the way out, makes the ALIAS's host copy current -- "Make sure
		 * host is up to date" -- without touching this vector's own flags. So
		 * the host copy is the one copy it vouches for, on every backend, and
		 * the flags are whatever they were before the solve. `iterate =
		 * potentialGf` made them device-only, since an assignment runs on the
		 * device when either side is device-capable, and the settle step then
		 * read a device copy KINSOL had written past: under `--device debug` a
		 * protected page and a named fault, probed at H0 D1 after the solve.
		 * Filled by HostWrite() it is honestly host-valid before and after, and
		 * the HostRead() below moves nothing. With no Device both are the
		 * copies they replace.
		 */
		mfem::Vector iterate( potentialGf.Size() );
		{
			mfem::real_t const *const from = potentialGf.HostRead();
			std::copy( from, from + potentialGf.Size(), iterate.HostWrite() );
		}

		PicardMap map( iterate.Size(), picardStep );

		mfem::KINSolver fixedPoint( KIN_FP, false );
		// One damping, not two. KINSetDampingAA damps the Anderson combination and
		// KINSetDamping the underlying fixed point; setting both compounds them
		// and is worse than either -- measured, Anderson with both fails at 500
		// iterations where plain damped Picard converges in 194.
		//
		// THE DEPTH KINSOL WILL USE, decided here rather than left to it.
		// KINInitAA clamps the depth to one under the iteration cap, so a cap of
		// one leaves depth zero -- and SUNDIALS 7.9.0's KINInitOrth then skips
		// allocating its QR workspace (0 > 0 is false) and dereferences it
		// anyway, a segfault at kinsol_orth.c:88 rather than a non-convergence.
		// And at depth zero KINSOL takes the plain fixed-point branch, which
		// damps by KINSetDamping and not KINSetDampingAA, so the damping set
		// through EnableAndersonAcc would be silently dropped. Both are the
		// same case, and it is plain damped Picard: PicardOnly to the bit.
		int const depth = std::min( andersonDepth, newtonMaxIterations - 1 );
		if ( globalisationChoice == Globalisation::AndersonPicard && depth > 0 )
			fixedPoint.EnableAndersonAcc( depth, KIN_ORTH_MGS, 0, picardDamping );
		else
			fixedPoint.SetDamping( picardDamping );
		fixedPoint.SetOperator( map );
		// THE FIXED POINT'S TARGET, which is Newton's floor because the map is
		// a correction: a linearly convergent iteration approaches its floor
		// from above, so the floor has to sit clear of the target, and evaluated
		// this way it does. picardTolerance() carries the measurement. In double
		// it is the caller's own value, unchanged.
		fixedPoint.SetRelTol( picardTolerance( newtonRelativeTolerance ) );
		fixedPoint.SetAbsTol( picardTolerance( newtonAbsoluteTolerance ) );
		fixedPoint.SetMaxIter( newtonMaxIterations );
		fixedPoint.SetPrintLevel( -1 );
		fixedPoint.iterative_mode = true;

		mfem::Vector unused( iterate.Size() );
		unused = 0.0;
		fixedPoint.Mult( unused, iterate );
		newtonIterationCount = fixedPoint.GetNumIterations();

		// AND THE MESSAGE CARRIES THE NUMBERS, because "did not converge" on its
		// own sends the reader to a debugger for two figures KINSOL already
		// has. A fixed-point iteration stopping AT its target and a diverging
		// one look identical without them.
		if ( !fixedPoint.GetConverged() )
		{
			std::ostringstream what;
			what << "meq::GradShafranovSolver::solve: the Picard iteration did "
			        "not converge -- " << fixedPoint.GetNumIterations()
			     << " iterations of " << newtonMaxIterations
			     << ", final scaled residual norm " << fixedPoint.GetFinalNorm()
			     << " against a target of "
			     << picardTolerance( newtonRelativeTolerance )
			     << " relative / "
			     << picardTolerance( newtonAbsoluteTolerance ) << " absolute";
			throw std::runtime_error( what.str() );
		}

		// One last step at the converged iterate, so that the flux, the trace and
		// the potential all come from the SAME state. Without it the flux would
		// be one iteration stale, which no rate would notice and every field plot
		// would.
		// From the host, for the reason given where `iterate` is made: its
		// flags may claim a device copy the solve wrote past.
		mfem::Vector converged( iterate.Size() );
		{
			mfem::real_t const *const from = iterate.HostRead();
			std::copy( from, from + iterate.Size(), converged.HostWrite() );
		}
		mfem::Vector settled( iterate.Size() );
		picardStep( converged, settled );

		// As solve() ends a Newton solve: the aliases' validity flags made
		// honest, the answer downloaded once, and the flux's sign undone.
		solution.SyncToBlocks();
		darcyFlux.SyncMemory( solution.GetBlock( 0 ) );
		potentialGf.SyncMemory( solution.GetBlock( 1 ) );
		traceGf.SyncMemory( solution.GetBlock( 2 ) );
		downloadSolution();
		{
			mfem::real_t const *const from = darcyFlux.HostRead();
			mfem::real_t *const to = fluxGf.HostWrite();
			for ( int i = 0; i < darcyFlux.Size(); ++i )
				to[ i ] = -from[ i ];
		}
		postProcessed = false;
		continuousPotentialGf.reset();
		continuousFluxGf.reset();
#endif
	}

	/*
	 * Threading the element-local assembly.
	 *
	 * MFEM aborts the process if asked for AssemblyMode::Threaded in a build
	 * without MFEM_USE_OPENMP or without MFEM_THREAD_SAFE, and it is right to --
	 * a caller asking for threads is asking a performance question, and quietly
	 * running the serial loop would report a speedup nobody got. But aborting is
	 * not a library's decision to impose on MEQ's callers, so the build is
	 * checked here and the refusal comes back as an exception like every other
	 * value fault in this class.
	 */
	void GradShafranovSolver::setAssemblyMode( AssemblyMode choice )
	{
		/*
		 * THREADED ALONE, WHICH IS WHAT MFEM ITSELF REQUIRES.
		 *
		 * The first version of this grouped Batched in with it, conservatively,
		 * on the grounds that whether a face kernel needs MFEM_THREAD_SAFE was
		 * not obvious. Read rather than assumed --
		 * DarcyHybridization::SetAssemblyMode aborts for Threaded and for
		 * nothing else -- it is a kernel and not an OpenMP loop, and it needs
		 * neither flag. The conservative grouping was not free: Batched is the
		 * DEFAULT on a device, and a device build without OpenMP would then
		 * have been refused its own default.
		 */
		if ( choice == AssemblyMode::Threaded )
		{
#if !defined( MFEM_USE_OPENMP ) || !defined( MFEM_THREAD_SAFE )
			throw std::invalid_argument(
				"AssemblyMode::Threaded needs an MFEM built with both "
				"MFEM_USE_OPENMP and MFEM_THREAD_SAFE; this one has at least one "
				"of them off, and MFEM would abort the process rather than fall "
				"back to the serial loop" );
#endif
		}

		assemblyModeChoice = choice;
		built = false;
		prepared = false;
	}

	bool GradShafranovSolver::assemblyModeAvailable( AssemblyMode choice )
	{
		// Serial always, and Batched always: MFEM's own setter aborts for
		// Threaded alone, so those two are honourable on every build.
		if ( choice == AssemblyMode::Serial || choice == AssemblyMode::Batched )
			return true;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		return true;
#else
		return false;
#endif
	}

	GradShafranovSolver::AssemblyMode
	GradShafranovSolver::assemblyMode() const
	{
		return assemblyModeChoice;
	}

	/*
	 * The trace solver, and which of them this build actually has.
	 *
	 * Kept as a compile-time question rather than a runtime one because that is
	 * what it is: MFEM either wraps the package or it does not, and there is no
	 * state in which asking would give a different answer later.
	 */
	bool GradShafranovSolver::traceSolverAvailable( TraceSolver choice )
	{
		switch ( choice )
		{
			case TraceSolver::UMFPack:
#ifdef MFEM_USE_SUITESPARSE
				return true;
#else
				return false;
#endif
			case TraceSolver::Pardiso:
#ifdef MFEM_USE_MKL_PARDISO
				return true;
#else
				return false;
#endif
			case TraceSolver::cuDSS:
#ifdef MFEM_USE_CUDSS
				return true;
#else
				return false;
#endif
		}
		return false;
	}

	void GradShafranovSolver::setTraceSolver( TraceSolver choice )
	{
		if ( !traceSolverAvailable( choice ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setTraceSolver: this MFEM was built "
				"without the package that solver needs -- UMFPack wants "
				"MFEM_USE_SUITESPARSE, Pardiso wants MFEM_USE_MKL_PARDISO, cuDSS "
				"wants MFEM_USE_CUDSS. Refused rather than silently substituted, "
				"because a caller naming a solver has a reason for naming it; "
				"traceSolverAvailable() answers the question without throwing" );

		traceSolverChoice = choice;
		// NOT a rebuild. The trace solver is chosen when the reduced system is
		// solved, not when the forms are assembled, so `built` and `prepared`
		// both stay valid -- unlike every other setter in this block.
	}

	GradShafranovSolver::TraceSolver
	GradShafranovSolver::traceSolver() const
	{
		return traceSolverChoice;
	}

	void GradShafranovSolver::setTauScaling( TauScaling choice )
	{
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setTauScaling: the forms are already built; tau's scaling is part of the discretisation and has to be set before the first solve" );
		if ( choice == TauScaling::Diffusion )
		{
			// The vertices bound every face point from below on a straight
			// element, and a curved mesh's nodes do to within its curvature;
			// R < 0 anywhere is a mesh the operator is wrong on, not one to
			// scale.
			double smallest = std::numeric_limits<double>::infinity();
			for ( int v = 0; v < mesh.GetNV(); ++v )
				smallest = std::min( smallest, static_cast<double>( mesh.GetVertex( v )[ 0 ] ) );
			if ( mfem::GridFunction const *nodes = mesh.GetNodes() )
			{
				mfem::FiniteElementSpace const *nodeSpace = nodes->FESpace();
				for ( int i = 0; i < nodeSpace->GetNDofs(); ++i )
					smallest = std::min( smallest, static_cast<double>(
						( *nodes )( nodeSpace->DofToVDof( i, 0 ) ) ) );
			}
			if ( smallest < 0.0 )
				throw std::invalid_argument( "meq::GradShafranovSolver::setTauScaling: the mesh reaches R = "
				                             + std::to_string( smallest ) + " < 0, where the diffusion coefficient 1/R "
				                             "is negative; a diffusion-scaled tau is meaningless there" );
		}
		tauScalingChoice = choice;
	}

	void GradShafranovSolver::setTauScaling( TauScaling choice, double floorRadius )
	{
		if ( choice != TauScaling::Diffusion )
			throw std::invalid_argument( "meq::GradShafranovSolver::setTauScaling: a floor radius means nothing under "
			                             "TauScaling::Constant, which never reads R; it is the R_f of "
			                             "tau = tau0/max( R, R_f ) under Diffusion" );
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setTauScaling: the forms are already built; tau's scaling is part of the discretisation and has to be set before the first solve" );
		// The constructor refuses the floor before the mesh is looked at, and
		// the one-argument form refuses the mesh; neither touches this solver
		// until both have passed.
		DiffusionScaledStabilization const floored( scaledStabilization.tau0(), floorRadius );
		setTauScaling( choice );
		scaledStabilization = floored;
	}

	GradShafranovSolver::TauScaling GradShafranovSolver::tauScaling() const
	{
		return tauScalingChoice;
	}

	double GradShafranovSolver::tauFloorRadius() const
	{
		return scaledStabilization.floorRadius();
	}

	void GradShafranovSolver::setLocalSolver( LocalSolver choice )
	{
		localSolverChoice = choice;
		built = false;
		prepared = false;
	}

	void GradShafranovSolver::setExtensionQuadratureOrder( int order )
	{
		extensionFaceOrder = order;
		built = false;
		prepared = false;
	}

	int GradShafranovSolver::extensionQuadratureOrder() const
	{
		return extensionFaceOrder;
	}

	void GradShafranovSolver::setSourceQuadratureOrder( int extraOrder )
	{
		if ( extraOrder < 0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setSourceQuadratureOrder: the extra "
				"order is added to 2k and cannot be negative" );
		sourceQuadratureExtra = extraOrder;
		built = false;
		prepared = false;
	}

	int GradShafranovSolver::sourceQuadratureOrder() const
	{
		return sourceQuadratureExtra;
	}

	GradShafranovSolver::Globalisation GradShafranovSolver::globalisation() const
	{
		return globalisationChoice;
	}

	void GradShafranovSolver::setBorderedPicardTolerance( double relativeTolerance )
	{
		if ( !( relativeTolerance > 0.0 ) || relativeTolerance > 1.0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setBorderedPicardTolerance: the handoff "
				"target is a fraction of the merit at the cold iterate and must lie "
				"in ( 0, 1 ]" );
		borderedPicardToleranceValue = relativeTolerance;
	}

	void GradShafranovSolver::setBorderRegularisation( double l2,
	                                                   double collinearity )
	{
		if ( !std::isfinite( l2 ) || l2 < 0.0
		     || !std::isfinite( collinearity ) || collinearity < 0.0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setBorderRegularisation: both "
				"coefficients must be finite and non-negative; zero is off" );
		borderL2Value = l2;
		borderCollinearityValue = collinearity;
	}

	double GradShafranovSolver::borderL2Regularisation() const
	{
		return borderL2Value;
	}

	double GradShafranovSolver::borderCollinearityRegularisation() const
	{
		return borderCollinearityValue;
	}

	void GradShafranovSolver::setTopologyRetry( int attempts )
	{
		if ( attempts < 0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setTopologyRetry: the number of "
				"reductions cannot be negative; zero is off" );
		topologyRetryValue = attempts;
	}

	int GradShafranovSolver::topologyRetry() const
	{
		return topologyRetryValue;
	}

	void GradShafranovSolver::setStallLimit( int steps )
	{
		if ( steps < 0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setStallLimit: the number of "
				"steps cannot be negative; zero is off" );
		stallStepsValue = steps;
	}

	int GradShafranovSolver::stallLimit() const
	{
		return stallStepsValue;
	}

	int GradShafranovSolver::longestCrawl() const
	{
		return longestCrawlValue;
	}

	void GradShafranovSolver::setTraceSolverStatistics( bool on )
	{
		traceSolverStatisticsValue = on;
	}

	bool GradShafranovSolver::traceSolverStatistics() const
	{
		return traceSolverStatisticsValue;
	}

	void GradShafranovSolver::setTraceRefinementCap( int steps )
	{
		traceRefinementCapValue = steps;
	}

	int GradShafranovSolver::traceRefinementCap() const
	{
		return traceRefinementCapValue;
	}

	void GradShafranovSolver::setBorderFolding( bool wanted )
	{
		borderFoldingWanted = wanted;
	}

	bool GradShafranovSolver::borderFolding() const
	{
		return borderFoldingWanted;
	}

	void GradShafranovSolver::setUpDownSymmetry( bool wanted )
	{
		upDownSymmetryWanted = wanted;
		// The maps belong to a mesh and a set of spaces, so they are dropped
		// rather than kept: turning this on after a solve must not reuse a map
		// built for a mesh that has since been refined.
		fluxMirror.clear();
		potentialMirror.clear();
		traceMirror.clear();
		fluxMirrorSign.clear();
	}

	bool GradShafranovSolver::upDownSymmetry() const
	{
		return upDownSymmetryWanted;
	}

	void GradShafranovSolver::buildMirrorMaps()
	{
		/*
		 * THE MIRROR PARTNER OF EVERY DOF, PAIRED ELEMENT BY ELEMENT.
		 *
		 * A dof's coordinates are not something mfem::FiniteElementSpace hands
		 * out, but a NODAL element knows where its own nodes are:
		 * FiniteElement::GetNodes() is the reference-space list, in dof order,
		 * and the element transformation carries it to physical space. MEQ's
		 * spaces are nodal throughout, so this is exact rather than a fit.
		 *
		 * **AND A COORDINATE IS NOT ENOUGH TO IDENTIFY A DOF, WHICH IS THE
		 * TRAP AND IS WHY THIS PAIRS ENTITIES FIRST.** Both volume spaces are
		 * L2 and their basis is closed Gauss-Lobatto, so a dof sits ON the
		 * element boundary and every element meeting a vertex has its OWN dof
		 * there -- six distinct dofs at one point, carrying six different
		 * values of a discontinuous field. A table keyed on position holds one
		 * of them and hands every query whichever was written last, so the
		 * map would average a dof against a value from the wrong element. The
		 * ELEMENT is therefore matched first, by its centroid, and the dofs
		 * are then paired inside the matched pair, where the nodes really are
		 * distinct.
		 *
		 * **AND ProjectCoefficient( x -> x(0) ) IS NOT THE ROUTE TO THE
		 * COORDINATES EITHER, THOUGH IT READS LIKE ONE.** It carries
		 * MFEM_VERIFY( VectorDim() == 1, "Cannot project scalar Coefficient
		 * onto vector GridFunction" ), so the FLUX space -- the one space here
		 * with vdim 2 and the only one whose map needs a sign -- throws out of
		 * it. The trace space is worse than that: it is a
		 * DG_Interface_FECollection whose dofs live on FACES, so an
		 * element-wise projection does not reach them at all and the same
		 * sweep has to go through GetFaceElement() and GetFaceVDofs(), which
		 * is how Estimator.hpp already reads that space.
		 *
		 * THE TOLERANCE IS RELATIVE TO THE MESH AND NOT ABSOLUTE. A mesh
		 * generated symmetric mirrors to round-off, but gmsh writes
		 * coordinates in decimal and a node at -1.0972 need not be the exact
		 * negation of one at +1.0972.
		 */
		mfem::real_t extent = 0.0;
		for ( int v = 0; v < mesh.GetNV(); ++v )
			extent = std::max( extent, std::abs( mesh.GetVertex( v )[ 0 ] )
			                           + std::abs( mesh.GetVertex( v )[ 1 ] ) );
		//
		// AND IT FOLLOWS real_t's EPSILON RATHER THAN A LITERAL. A centroid is
		// an average of coordinates the element transformation computes in
		// real_t, so a mesh that mirrors EXACTLY still hands back centroids
		// differing by a few eps of the extent -- 1.19e-07 of it in single
		// precision, a hundred times the 1e-9 a double build can demand, and
		// the refusal above then fires on a mesh that IS symmetric. 64 eps of
		// the extent is 7.6e-06 in single and 1.4e-14 in double, so the
		// historical value stands there and the double path is unmoved; and it
		// is three orders below h/2 on the coarsest mesh in the tree, so it
		// cannot pair two distinct entities in either format. M-220.
		double const tolerance =
			std::max( 1.0e-9,
			          64.0*static_cast< double >(
				          std::numeric_limits< mfem::real_t >::epsilon() ) )
			*std::max( extent, mfem::real_t( 1.0 ) );

		auto cell = [ & ]( double value )
		{
			return static_cast< long long >( std::llround( value/tolerance ) );
		};

		/*
		 * The nodes of one entity -- an element or a face -- in physical
		 * space, in dof order, together with the dofs they belong to.
		 */
		struct Entity
		{
			std::vector<double> nodeR;
			std::vector<double> nodeZ;
			std::vector<int> dof;
			double centreR = 0.0;
			double centreZ = 0.0;
		};

		auto entitiesOf = [ & ]( mfem::FiniteElementSpace &space, bool onFaces )
		{
			std::vector<Entity> found;

			// A function-local transformation, never the mesh's shared one --
			// see CLAUDE.md under Traps, where six call sites in this tree
			// took the shared overload and one of them was threaded.
			mfem::IsoparametricTransformation local;
			mfem::Array<int> dofs;
			mfem::Vector point( 2 );

			int const count = onFaces ? mesh.GetNumFaces() : space.GetNE();
			for ( int i = 0; i < count; ++i )
			{
				mfem::FiniteElement const *element =
					onFaces ? space.GetFaceElement( i ) : space.GetFE( i );
				if ( element == nullptr || element->GetDof() == 0 )
					continue;

				if ( onFaces )
				{
					mesh.GetFaceTransformation( i, &local );
					space.GetFaceVDofs( i, dofs );
				}
				else
				{
					mesh.GetElementTransformation( i, &local );
					space.GetElementDofs( i, dofs );
				}
				if ( dofs.Size() == 0 )
					continue;

				mfem::IntegrationRule const &nodes = element->GetNodes();
				Entity entity;
				for ( int j = 0; j < dofs.Size() && j < nodes.GetNPoints();
				      ++j )
				{
					local.Transform( nodes.IntPoint( j ), point );
					entity.nodeR.push_back( point( 0 ) );
					entity.nodeZ.push_back( point( 1 ) );
					entity.dof.push_back(
						dofs[ j ] >= 0 ? dofs[ j ] : -1 - dofs[ j ] );
					entity.centreR += point( 0 );
					entity.centreZ += point( 1 );
				}
				double const n =
					static_cast< double >( entity.nodeR.size() );
				entity.centreR /= n;
				entity.centreZ /= n;
				found.push_back( std::move( entity ) );
			}
			return found;
		};

		auto mapOf = [ & ]( mfem::FiniteElementSpace &space, bool onFaces,
		                    std::vector<int> &into, int size,
		                    char const *what )
		{
			std::vector<Entity> const entities = entitiesOf( space, onFaces );

			std::map< std::pair< long long, long long >, std::size_t > table;
			for ( std::size_t e = 0; e < entities.size(); ++e )
				table[ { cell( entities[ e ].centreR ),
				         cell( entities[ e ].centreZ ) } ] = e;

			auto refuse = [ & ]( double radius, double z, char const *which )
			{
				throw std::logic_error(
					std::string( "meq::GradShafranovSolver::setUpDownSymmetry: the " )
					+ what + " space's " + which + " at ( "
					+ std::to_string( radius ) + ", " + std::to_string( z )
					+ " ) with no mirror partner about z = 0, so this mesh is not "
					  "up-down symmetric. Projecting onto the symmetric subspace "
					  "would delete an asymmetry the mesh describes rather than "
					  "finding the symmetric solution." );
			};

			into.assign( static_cast< std::size_t >( size ), -1 );
			for ( Entity const &entity : entities )
			{
				// The mirror ENTITY, by centroid. Reflection maps an element
				// onto an element of the same shape and size, so its centroid
				// is the reflection of this one's.
				std::size_t partner = entities.size();
				for ( long long dr = -1; dr <= 1; ++dr )
					for ( long long dz = -1; dz <= 1; ++dz )
					{
						auto at = table.find(
							{ cell( entity.centreR ) + dr,
							  cell( -entity.centreZ ) + dz } );
						if ( at != table.end()
						     && std::abs( entities[ at->second ].centreR
						                  - entity.centreR ) <= tolerance
						     && std::abs( entities[ at->second ].centreZ
						                  + entity.centreZ ) <= tolerance )
							partner = at->second;
					}
				if ( partner == entities.size() )
					refuse( entity.centreR, entity.centreZ,
					        onFaces ? "face" : "element" );

				// And the dofs INSIDE it, node against reflected node. Small
				// and quadratic on purpose: an element has a handful of dofs,
				// and a hash here would reintroduce exactly the ambiguity the
				// entity match was built to remove.
				Entity const &other = entities[ partner ];
				for ( std::size_t j = 0; j < entity.dof.size(); ++j )
				{
					int mirrored = -1;
					for ( std::size_t k = 0;
					      k < other.dof.size() && mirrored < 0; ++k )
						if ( std::abs( other.nodeR[ k ] - entity.nodeR[ j ] )
						     <= tolerance
						     && std::abs( other.nodeZ[ k ] + entity.nodeZ[ j ] )
						        <= tolerance )
							mirrored = other.dof[ k ];
					if ( mirrored < 0 )
						refuse( entity.nodeR[ j ], entity.nodeZ[ j ], "node" );
					into[ static_cast< std::size_t >( entity.dof[ j ] ) ] =
						mirrored;
				}
			}

			// A dof no entity claimed carries nothing, so it is its own
			// partner and the average over it is a no-op.
			for ( std::size_t i = 0; i < into.size(); ++i )
				if ( into[ i ] < 0 )
					into[ i ] = static_cast< int >( i );

			/*
			 * AND THE MAP IS AN INVOLUTION, WHICH IS THE CHECK WITH TEETH.
			 *
			 * Every failure this routine can have short of throwing -- two
			 * entities matching one partner, a node paired across the wrong
			 * element, a tolerance wide enough to catch a neighbour -- leaves
			 * a map that is not its own inverse. Reflecting twice is the
			 * identity, so anything else is a map that is not a reflection,
			 * and averaging against it would silently mix dofs that are not
			 * partners.
			 */
			for ( std::size_t i = 0; i < into.size(); ++i )
				if ( into[ static_cast< std::size_t >( into[ i ] ) ]
				     != static_cast< int >( i ) )
					throw std::logic_error(
						std::string( "meq::GradShafranovSolver::setUpDownSymmetry: the " )
						+ what + " space's mirror map is not an involution at dof "
						+ std::to_string( i ) + ", which reflects to "
						+ std::to_string( into[ i ] ) + " and back to "
						+ std::to_string( into[ static_cast< std::size_t >( into[ i ] ) ] )
						+ ". A reflection is its own inverse, so this is not one." );
		};

		mapOf( *potentialFes, false, potentialMirror,
		       potentialFes->GetVSize(), "potential" );
		mapOf( *traceFes, true, traceMirror, traceFes->GetVSize(), "trace" );

		/*
		 * THE FLUX IS vdim 2 AND IS THE ONE MAP THAT IS NOT THE NODE MAP.
		 *
		 * Two vdofs share every node, so the node map is built once on the
		 * SCALAR dofs and expanded through DofToVDof(), which is the one call
		 * that knows this space's ordering.
		 *
		 * AND THE COMPONENT CARRIES A SIGN, which is the one thing here that
		 * cannot be got from geometry. q = grad_bar( psi )/R with psi EVEN in
		 * z, so q_r = ( 1/R ) dpsi/dr is even and q_z = ( 1/R ) dpsi/dz is
		 * ODD. Projecting with the wrong sign projects onto the ANTIsymmetric
		 * subspace, where the only symmetric equilibrium is psi = 0 -- a
		 * trivial branch reached silently, which is this tree's most-recorded
		 * failure shape.
		 */
		std::vector<int> fluxNodes;
		mapOf( *fluxFes, false, fluxNodes, fluxFes->GetNDofs(), "flux" );

		int const scalar = fluxFes->GetNDofs();
		int const total = fluxFes->GetVSize();
		fluxMirror.assign( static_cast< std::size_t >( total ), -1 );
		fluxMirrorSign.assign( static_cast< std::size_t >( total ), 1.0 );
		for ( int d = 0; d < scalar; ++d )
			for ( int component = 0; component < 2; ++component )
			{
				int const from = fluxFes->DofToVDof( d, component );
				int const to = fluxFes->DofToVDof(
					fluxNodes[ static_cast< std::size_t >( d ) ], component );
				fluxMirror[ static_cast< std::size_t >( from ) ] = to;
				fluxMirrorSign[ static_cast< std::size_t >( from ) ] =
					( component == 1 ) ? -1.0 : 1.0;
			}
	}

	void GradShafranovSolver::projectUpDown( mfem::Vector &unknown ) const
	{
		if ( potentialMirror.empty() )
			return;

		// BOTH DIRECTIONS HERE, WHICH IS THE ONE PLACE IN THIS SWEEP THAT NEEDS
		// MORE THAN A HostRead(). `unknown` is read raw through `copy` AND
		// written raw below, so the host copy must be both current and the
		// valid one afterwards -- HostRead() alone would leave the device copy
		// marked valid and the writes would be overwritten by the next sync.
		// DEVICE-PLAN.md section 1.2.
		countedHostReadWrite( unknown, __LINE__ );

		mfem::Vector copy( unknown );
		auto average = [ & ]( int base, std::vector<int> const &map,
		                      std::vector<double> const *sign )
		{
			for ( std::size_t i = 0; i < map.size(); ++i )
			{
				double const other =
					copy( base + map[ i ] )
					*( sign ? ( *sign )[ i ] : 1.0 );
				unknown( base + static_cast< int >( i ) ) =
					0.5*( copy( base + static_cast< int >( i ) ) + other );
			}
		};
		average( blockOffsets[ 0 ], fluxMirror, &fluxMirrorSign );
		average( blockOffsets[ 1 ], potentialMirror, nullptr );
		average( blockOffsets[ 2 ], traceMirror, nullptr );
	}

	void GradShafranovSolver::setAxisRow( AxisRow choice )
	{
		axisRowChoice = choice;
	}

	GradShafranovSolver::AxisRow GradShafranovSolver::axisRow() const
	{
		return axisRowChoice;
	}

	double GradShafranovSolver::borderedPicardTolerance() const
	{
		return borderedPicardToleranceValue;
	}

	int GradShafranovSolver::borderedPicardIterations() const
	{
		return borderedPicardIterationCount;
	}

	bool GradShafranovSolver::borderedPicardConverged() const
	{
		return borderedPicardConvergedValue;
	}

	void GradShafranovSolver::clearInitialGuess()
	{
		ownedInitialGuess.reset();
		initialGuess = nullptr;
		initialGuessField = nullptr;
		prepared = false;
	}

	bool GradShafranovSolver::hasInitialGuess() const
	{
		return initialGuess != nullptr;
	}

	void GradShafranovSolver::setExtension( mfem::TransferPath &pathIn,
	                                        mfem::Array<int> const &gammaHMarkerIn,
	                                        int lineOrderIn )
	{
		if ( built )
			throw std::logic_error( "meq::GradShafranovSolver::setExtension: the forms are already built; the extension has to be set before the first solve" );
		if ( gammaHMarkerIn.Size() != dirichletMarker.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::setExtension: the Gamma_h marker must be sized by the largest boundary attribute of the mesh" );

		transferPath = &pathIn;
		extensionLineOrder = lineOrderIn;

		gammaHMarkerIn.Copy( gammaHMarker );
		for ( int i = 0; i < fittedMarker.Size(); ++i )
			fittedMarker[ i ] = gammaHMarker[ i ] ? 0 : 1;

		bool any = false;
		for ( int i = 0; i < gammaHMarker.Size(); ++i )
			any = any || gammaHMarker[ i ];
		if ( !any )
			throw std::invalid_argument( "meq::GradShafranovSolver::setExtension: the Gamma_h marker selects no boundary attribute" );
	}

	bool GradShafranovSolver::isExtended() const
	{
		return transferPath != nullptr;
	}

	std::unique_ptr<mfem::Coefficient>
		GradShafranovSolver::transferredDatum( mfem::PositionFunction g )
	{
		if ( !transferPath )
			throw std::logic_error(
				"GradShafranovSolver::transferredDatum: there is no transferred "
				"datum on the fitted path -- setExtension() was never called, so "
				"the trace unknown on the boundary IS the condition imposed" );

		// The fixed-boundary problem puts psi = 0 on Gamma, and the extension
		// benchmark shifts its solution so that its datum is homogeneous too, so
		// this default is every case in the suite. It is still a parameter,
		// because g is a property of the problem and not of the technique.
		if ( !g )
			g = []( mfem::Vector const & ) { return 0.0; };

		// darcyFlux, NOT flux(): the same convention HDGExtensionIntegrator was
		// assembled against. radiusCoefficient and extensionLineOrder
		// likewise have to be the ones buildForms() gave the integrator -- a
		// different rule along the path is a different lifting, which the MFEM
		// header says in as many words.
		return std::make_unique<mfem::TransferredDatumCoefficient>(
			*transferPath, std::move( g ), darcyFlux, radiusCoefficient, extensionLineOrder );
	}

	double GradShafranovSolver::starShapedMargin( double centreR,
	                                              double centreZ ) const
	{
		mfem::Mesh &mesh = *traceFes->GetMesh();
		bool const extended = ( transferPath != nullptr );

		double margin = 1.0;
		bool sawAny = false;

		mfem::Vector x( 2 );
		mfem::Vector normal( 2 );

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			if ( extended )
			{
				int const attribute = mesh.GetBdrAttribute( be );
				if ( attribute < 1 || attribute > gammaHMarker.Size()
				     || !gammaHMarker[ attribute - 1 ] )
					continue;
			}

			mfem::FaceElementTransformations *ftr =
				mesh.GetBdrFaceTransformations( be );
			if ( !ftr )
				continue;

			/*
			 * Both ENDS of the face, and that is enough on a straight one: the
			 * quantity ( x - c ).n is affine in x along the face because n is
			 * constant there, so its minimum is at an endpoint. A curved face
			 * would need the interior too, and MEQ's Gamma_h is straight --
			 * it is the union of background element faces.
			 */
			for ( double xi : { 0.0, 1.0 } )
			{
				mfem::IntegrationPoint ip;
				ip.Set1w( xi, 1.0 );
				ftr->SetAllIntPoints( &ip );
				ftr->Transform( ip, x );

				mfem::CalcOrtho( ftr->Jacobian(), normal );
				double const length = normal.Norml2();
				if ( !( length > 0.0 ) )
					continue;
				normal /= length;

				double const dr = x( 0 ) - centreR;
				double const dz = x( 1 ) - centreZ;
				double const distance = std::hypot( dr, dz );
				if ( !( distance > 0.0 ) )
					continue;

				/*
				 * CalcOrtho's sign follows the face's own parametrisation and
				 * says nothing about which side the domain is on, so it is
				 * oriented here the same way ExtensionBoundaryQuadrature
				 * orients its own: outward means agreeing with the direction
				 * away from the interior. For a boundary face, Elem1 is the
				 * interior element, so pointing away from its centre is the
				 * test -- and using the CENTRE rather than the candidate star
				 * centre is deliberate, since the latter is what is under test.
				 */
				mfem::Vector elementCentre( 2 );
				mesh.GetElementCenter( ftr->Elem1No, elementCentre );
				double const outward = normal( 0 )*( x( 0 ) - elementCentre( 0 ) )
				                     + normal( 1 )*( x( 1 ) - elementCentre( 1 ) );
				double const sign = ( outward < 0.0 ) ? -1.0 : 1.0;

				double const cosine =
					sign*( normal( 0 )*dr + normal( 1 )*dz )/distance;

				margin = std::min( margin, cosine );
				sawAny = true;
			}
		}

		if ( !sawAny )
			throw std::logic_error(
				"meq::GradShafranovSolver::starShapedMargin: no boundary faces "
				"were examined; on the extension path that means the Gamma_h "
				"marker selects nothing" );

		return margin;
	}

	/*
	 * PROJECTING A PATH COEFFICIENT ONTO Gamma_h'S TRACE DOFS, AND WHY
	 * GridFunction::ProjectBdrCoefficient CANNOT DO IT.
	 *
	 * The obvious route to each column of P is one call to
	 * ProjectBdrCoefficient against mfem::PathTraceCoefficient. IT IS NOT, and
	 * the attempt aborts rather than misbehaving quietly:
	 *
	 *     PathTraceCoefficient must be evaluated on a face: the path family may
	 *     need the outward normal of Gamma_h
	 *
	 * ProjectBdrCoefficient evaluates through the ELEMENT transformation, and a
	 * path coefficient needs the FACE one -- mfem::TransferredDatumCoefficient's
	 * own header says the same thing about itself, and this is the same
	 * requirement arriving one class over. So the projection is written out
	 * here.
	 *
	 * IT IS projectOntoTrace() WITH TWO CHANGES, and both are the point. The
	 * coefficient is evaluated on `*ftr` rather than on `*ftr->Elem1`, which is
	 * what supplies the face and its normal; and the loop is over BOUNDARY
	 * ELEMENTS carrying a Gamma_h attribute rather than over every face, since
	 * a mode has nothing to say anywhere else. Everything else -- nodal
	 * interpolation at the face element's own nodes, DG_Interface being nodal
	 * with VALUE map type so the nodes are where the dofs live -- is that
	 * function's reasoning and is not repeated.
	 *
	 * Serial, and it uses Mesh's shared face transformation deliberately: this
	 * runs once per mode at setup, never inside an element loop, so the
	 * reentrancy hazard CLAUDE.md records for GetBdrFaceTransformations does not
	 * arise. If it is ever threaded, the caller-allocated overload is the fix.
	 */
	void GradShafranovSolver::projectPathTraceOntoGammaH(
		mfem::Coefficient &coeff, mfem::Vector &target ) const
	{
		mfem::Mesh &mesh = *traceFes->GetMesh();
		mfem::Array<int> vdofs;
		mfem::Vector values;

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			int const attribute = mesh.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarker.Size()
			     || !gammaHMarker[ attribute - 1 ] )
				continue;

			mfem::FaceElementTransformations *ftr =
				mesh.GetBdrFaceTransformations( be );
			if ( !ftr )
				continue;

			int const face = mesh.GetBdrElementFaceIndex( be );
			mfem::FiniteElement const *faceFe = traceFes->GetFaceElement( face );
			if ( !faceFe )
				continue;

			traceFes->GetFaceVDofs( face, vdofs );
			int const dof = faceFe->GetDof();
			values.SetSize( dof );

			mfem::IntegrationRule const &nodes = faceFe->GetNodes();
			for ( int i = 0; i < dof; ++i )
			{
				ftr->SetAllIntPoints( &nodes.IntPoint( i ) );
				// ON THE FACE, not on Elem1. That is the whole difference.
				values( i ) = coeff.Eval( *ftr, nodes.IntPoint( i ) );
			}

			target.SetSubVector( vdofs, values );
		}
	}

	/*
	 * THE COLUMNS OF P, AND WHY EACH ONE IS A PROJECTION AT THE FOOT OF A PATH
	 * RATHER THAN A PROJECTION ON Gamma_h.
	 *
	 * The exterior expansion lives on Gamma, the TRUE boundary. Gamma_h is the
	 * inscribed polygon the mesh actually has, and the whole of stage 5 is the
	 * machinery for carrying a datum between them: for a point x on Gamma_h,
	 * a( x ) is its foot on Gamma, and mfem::PathTraceCoefficient( path, g )
	 * evaluates g there. So column n is the projection onto Gamma_h's trace dofs
	 * of C_n evaluated ON Gamma -- not of C_n evaluated on Gamma_h, which would
	 * be a different function by O( dist( Gamma_h, Gamma ) ) and would throw the
	 * whole transfer technique's accuracy away at the one place it is needed.
	 *
	 * This is the same call the fixed-boundary datum already makes, with g = 0
	 * replaced by a mode. That is the point of coupling at a distance
	 * (docs/free_boundary.rst): the coupling is stage 5 with the datum unknown
	 * instead of zero, so the machinery is already here.
	 *
	 * ONE PROJECTION PER MODE, AND THE MARKER IS gammaHMarker. Note the contrast
	 * with prepare(), which projects the fixed-boundary datum against
	 * fittedMarker precisely because Gamma_h's dofs are pinned to zero there.
	 * Free boundary un-pins exactly those, and leaves the fitted ones alone.
	 */
	std::vector<mfem::Vector>
		GradShafranovSolver::exteriorTraceColumns( ExteriorDtN const &exterior ) const
	{
		if ( !transferPath )
			throw std::logic_error(
				"meq::GradShafranovSolver::exteriorTraceColumns: there is no "
				"Gamma_h on the fitted path -- setExtension() was never called, "
				"so the trace unknown on the boundary IS the condition imposed "
				"and there is nothing for an exterior expansion to drive" );

		std::vector<mfem::Vector> columns;
		columns.reserve( static_cast<std::size_t>( exterior.modeCount() ) );

		for ( int i = 0; i < exterior.modeCount(); ++i )
		{
			int const n = ExteriorDtN::firstMode() + i;

			/*
			 * The mode as a PositionFunction. Captured by value except for the
			 * ExteriorDtN, which the caller owns and which must outlive the
			 * projection -- it does, since the projection happens inside this
			 * loop and nothing escapes.
			 *
			 * basis() takes ( R, z ) and depends on the DIRECTION alone, so it
			 * is well defined at any point of the plane and in particular at a
			 * foot on Gamma, which is where PathTraceCoefficient evaluates it.
			 */
			mfem::PositionFunction mode =
				[ &exterior, n ]( mfem::Vector const &x )
			{
				return exterior.basis( n, x( 0 ), x( 1 ) );
			};

			mfem::PathTraceCoefficient traceOfMode( *transferPath, mode );

			mfem::Vector column( traceFes->GetVSize() );
			column = 0.0;
			projectPathTraceOntoGammaH( traceOfMode, column );
			columns.push_back( std::move( column ) );
		}

		return columns;
	}

	void GradShafranovSolver::setExteriorDatum( mfem::PositionFunction g )
	{
		if ( !transferPath )
			throw std::logic_error(
				"meq::GradShafranovSolver::setExteriorDatum: there is no Gamma_h "
				"on the fitted path -- setBoundaryData() is the datum there, and "
				"it reaches the boundary through essential trace dofs rather than "
				"through a load term" );

		exteriorDatumFunction = std::move( g );

		// prepare() is where it reaches the right hand side, and solve()
		// re-prepares, so a datum set after a solve would otherwise be ignored
		// until something else invalidated the state.
		prepared = false;
	}

	namespace
	{
		/*
		 * FB-7's ONE PRECONDITION, CHECKED WHEREVER BOTH HALVES ARE KNOWN.
		 *
		 * The exterior expansion assumes psi_coil is Delta*-harmonic inside
		 * Gamma, which is true exactly when every conductor lies outside it. A
		 * conductor that does not is not a small error: the Gegenbauer series
		 * then does not represent the field it is being asked to represent, and
		 * every border still converges -- the same disguise the stale-load
		 * defect wore.
		 *
		 * It is checked from BOTH setters rather than from one, because the two
		 * calls may come in either order and a check in the first would be
		 * vacuous whenever the second had not happened yet.
		 */
		/*
		 * The filament-on-a-mesh-point refusal, walked over the mesh.
		 *
		 * VERTICES AND NODES ARE DIFFERENT SETS AND BOTH ARE CHECKED. A curved
		 * or high-order mesh carries nodes the vertex array does not, and it is
		 * the NODES that the Dirichlet datum and the output grid are evaluated
		 * at -- so checking vertices alone would pass a mesh whose datum
		 * evaluation is an infinity. A straight-sided mesh has GetNodes() null
		 * and the second loop simply does not run.
		 */
		void requireNoConductorOnAMeshPoint( mfem::Mesh &mesh,
		                                     ConductorField const &conductors,
		                                     char const *where )
		{
			auto refuse = [ where, &conductors ]( char const *what, int index,
			                                      double radius, double z, int hit )
			{
				CurrentFilament const &f =
					conductors.filament( static_cast< std::size_t >( hit ) );
				std::ostringstream message;
				message.setf( std::ios::scientific );
				message.precision( 9 );
				message << where << ": mesh " << what << " " << index
				        << " at ( " << radius << ", " << z << " ) lies ON filament "
				        << hit << ", which is at ( " << f.radius() << ", "
				        << f.height() << " ) carrying " << f.current()
				        << " A. psi_c is genuinely infinite there -- this is a "
				           "line current and the flux diverges logarithmically "
				           "at it -- so no tolerance makes the split valid on "
				           "this pair. Move the filament off the mesh point or "
				           "the mesh point off the filament. NEARNESS is fine "
				           "and is not what this refuses: meq::filamentPsi() is "
				           "measured correct to 1e-13 from the conductor, and a "
				           "large psi_c at one evaluation point is not an error, "
				           "since nothing approximates psi_c by a polynomial";
				throw std::invalid_argument( message.str() );
			};

			double const coincidence = meshCoincidenceTolerance(
				conductors.coincidenceTolerance() );

			for ( int v = 0; v < mesh.GetNV(); ++v )
			{
				auto const *x = mesh.GetVertex( v );
				int const hit =
					conductors.indexAt( x[ 0 ], x[ 1 ], coincidence );
				if ( hit >= 0 )
					refuse( "vertex", v, x[ 0 ], x[ 1 ], hit );
			}

			mfem::GridFunction const *nodes = mesh.GetNodes();
			if ( !nodes )
				return;

			mfem::FiniteElementSpace const *nodeSpace = nodes->FESpace();
			for ( int i = 0; i < nodeSpace->GetNDofs(); ++i )
			{
				double const radius = ( *nodes )( nodeSpace->DofToVDof( i, 0 ) );
				double const z = ( *nodes )( nodeSpace->DofToVDof( i, 1 ) );
				int const hit = conductors.indexAt( radius, z, coincidence );
				if ( hit >= 0 )
					refuse( "node", i, radius, z, hit );
			}
		}

		/*
		 * THE DATUM THE SPLIT ACTUALLY IMPOSES. setBoundaryData() keeps its
		 * meaning -- it is the datum for the PHYSICAL psi -- and what goes onto
		 * Gamma is psi|_Gamma - psi_c|_Gamma, because the solved field is the
		 * remainder. Getting this wrong in the harmless-looking direction, by
		 * imposing the physical datum unshifted, does not fail: it solves a
		 * consistent problem whose answer is wrong by the harmonic extension of
		 * psi_c|_Gamma, which is exactly the shape of defect this tree's
		 * stale-load entry records.
		 */
		class RemainderDatumCoefficient : public mfem::Coefficient
		{
			public:
				RemainderDatumCoefficient( mfem::Coefficient &physicalIn,
				                           ConductorField const &conductorsIn )
					: physical( physicalIn ), conductors( conductorsIn )
				{
				}

				mfem::real_t Eval( mfem::ElementTransformation &transformation,
				             mfem::IntegrationPoint const &point ) override
				{
					mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
					mfem::Vector position( coordinates, 3 );
					transformation.Transform( point, position );
					return physical.Eval( transformation, point )
					       - conductors.psi( position( 0 ), position( 1 ) );
				}

			private:
				mfem::Coefficient &physical;
				ConductorField const &conductors;
		};

		void requireConductorsOutsideGamma( ExteriorCoilSet const &conductors,
		                                    ExteriorDtN const &exterior,
		                                    char const *where )
		{
			double const clear = conductors.clearance( exterior.zCentre(),
			                                           exterior.rhoGamma() );
			if ( clear > 0.0 )
				return;

			std::ostringstream message;
			message.setf( std::ios::scientific );
			message.precision( 6 );
			message << where << ": a conductor reaches inside Gamma. The "
			           "nearest one clears the semicircle of radius "
			        << exterior.rhoGamma() << " about z = " << exterior.zCentre()
			        << " by " << clear << " metres, and FB-7 needs that "
			           "strictly positive: psi_coil is Delta*-harmonic in Omega "
			           "only when the conductor is outside Gamma, which is what "
			           "lets the conductor enter through the boundary alone and "
			           "leave the interior equation untouched. A conductor "
			           "INSIDE the domain belongs in the SOURCE instead, through "
			           "meq::CoilAugmentedSource, where its current is part of "
			           "the interior equation -- and one straddling Gamma "
			           "belongs in neither. Without this the run would converge, "
			           "every border at machine zero, to a machine nobody "
			           "described";
			throw std::invalid_argument( message.str() );
		}

		/*
		 * AND THE MIRROR IMAGE, FOR THE CONDUCTORS THAT ARE SUBTRACTED RATHER
		 * THAN COUPLED. CS-3.
		 *
		 * The two preconditions are OPPOSITE and each is the other's failure.
		 * setExteriorConductors() takes a conductor BEYOND Gamma, so that
		 * psi_coil is Delta*-harmonic in Omega and the conductor enters through
		 * the boundary alone. setConductorField() takes one WITHIN Gamma, and
		 * the reason is dual: the exterior is represented by a Gegenbauer
		 * series in rho^( 1 - n ), which stands for every source inside Gamma
		 * and converges outside it only while that is true. A subtracted
		 * conductor beyond Gamma puts a singularity in the region that series
		 * describes -- and nothing would say so. The transmission constraint
		 * would still close, every border would still reach machine zero, and
		 * the answer would be a machine nobody described.
		 *
		 * SO A CONDUCTOR BELONGS TO EXACTLY ONE OF THE TWO ROUTES AND ONE
		 * STRADDLING Gamma BELONGS TO NEITHER, which is what
		 * ExteriorCoilSet::clearance() already says from its own side.
		 */
		void requireConductorsInsideGamma( ConductorField const &conductors,
		                                   ExteriorDtN const &exterior,
		                                   char const *where )
		{
			double const inside = conductors.containment( exterior.zCentre(),
			                                              exterior.rhoGamma() );
			if ( inside > 0.0 )
				return;

			std::ostringstream message;
			message.setf( std::ios::scientific );
			message.precision( 6 );
			message << where << ": a SUBTRACTED conductor reaches outside Gamma. "
			           "The farthest one is contained by the semicircle of radius "
			        << exterior.rhoGamma() << " about z = " << exterior.zCentre()
			        << " by " << inside << " metres, and CS-3 needs that strictly "
			           "positive: the exterior is a Gegenbauer series in "
			           "rho^( 1 - n ), which represents the sources INSIDE Gamma "
			           "and converges outside it only while every one of them is. "
			           "A conductor beyond Gamma puts a singularity in the region "
			           "that series describes. Such a conductor belongs to "
			           "setExteriorConductors() instead, where it enters through "
			           "the boundary alone -- and one straddling Gamma belongs to "
			           "neither. Without this the run would converge, every border "
			           "at machine zero, to a machine nobody described";
			throw std::invalid_argument( message.str() );
		}
	}

	void GradShafranovSolver::setExteriorCoupling( ExteriorDtN const &exterior )
	{
		if ( !transferPath )
			throw std::logic_error(
				"meq::GradShafranovSolver::setExteriorCoupling: there is no "
				"Gamma_h to transfer the exterior datum from -- setExtension() "
				"comes first, and the fitted path cannot carry this coupling at "
				"all because its datum reaches the boundary through essential "
				"trace dofs rather than through a load term" );

		// BEFORE anything is stored, so a refused call leaves the solver as it
		// found it. Conductors given first are checked here; conductors given
		// second are checked in setExteriorConductors().
		if ( exteriorConductorSet )
			requireConductorsOutsideGamma(
				*exteriorConductorSet, exterior,
				"meq::GradShafranovSolver::setExteriorCoupling" );

		// AND THE SAME FOR THE SUBTRACTED ONES, IN THE OTHER DIRECTION. The two
		// calls may come in either order, so each end checks whichever half is
		// already in hand -- which is the only way a geometric precondition
		// about a PAIR can be enforced by two independent setters.
		if ( conductorFieldSet )
			requireConductorsInsideGamma(
				*conductorFieldSet, exterior,
				"meq::GradShafranovSolver::setExteriorCoupling" );

		exteriorCoupling = &exterior;
		exteriorCoefficientValues.assign(
			static_cast<std::size_t>( exterior.modeCount() ), 0.0 );

		// THE DATUM READS THE COEFFICIENT VECTOR RATHER THAN A COPY OF IT, so
		// that a Newton step which moves `a` moves the transferred boundary
		// condition with it. The vector is a member and outlives every solve;
		// capturing it by reference is what makes the coupling live rather than
		// a snapshot taken at setup.
		ExteriorDtN const *dtn = &exterior;
		std::vector<double> const *coefficients = &exteriorCoefficientValues;
		// AND `this`, FOR FB-7's CONDUCTORS, read live for the same reason the
		// coefficients are: setExteriorConductors() may be called after this,
		// and a snapshot taken here would silently drop them.
		GradShafranovSolver const *self = this;
		setExteriorDatum( [ dtn, coefficients, self ]( mfem::Vector const &x )
		{
			double total = 0.0;
			int const first = ExteriorDtN::firstMode();
			for ( std::size_t i = 0; i < coefficients->size(); ++i )
				total += ( *coefficients )[ i ]
				         *dtn->basis( first + static_cast<int>( i ), x( 0 ), x( 1 ) );
			// psi_coil on Gamma: the DIRICHLET half of FB-7. Its Neumann twin is
			// conductorMomentsOnGamma()'s `outside` half, and the two must land together.
			if ( self->exteriorConductorSet )
				total += self->exteriorConductorSet->psi( x( 0 ), x( 1 ) );
			return total;
		} );
	}

	void GradShafranovSolver::setExteriorConductors(
		ExteriorCoilSet const &conductors )
	{
		if ( exteriorCoupling )
			requireConductorsOutsideGamma(
				conductors, *exteriorCoupling,
				"meq::GradShafranovSolver::setExteriorConductors" );

		exteriorConductorSet = &conductors;
		// The datum installed by setExteriorCoupling() reads this member through
		// `this`, so a coupling already in place picks the conductors up without
		// being re-installed and the two calls may come in either order.
	}

	ExteriorCoilSet const *GradShafranovSolver::exteriorConductors() const
	{
		return exteriorConductorSet;
	}

	void GradShafranovSolver::setConductorField( ConductorField const &conductors )
	{
		/*
		 * A NormalisedSource IS NOW ALLOWED, AND THE FOUR THINGS THAT HAD TO BE
		 * TRUE FIRST ARE TRUE. It divides by psi_ax and psi_bnd, which are
		 * functionals of the PHYSICAL flux, so every consumer of psi had to
		 * read psi_c + psi_p rather than the solved remainder -- CS-4:
		 *
		 *   psi_ax        peakAt() maximises over the total, through the
		 *                 per-dof cache;
		 *   psi_bnd       the limiter's contact SEARCH and its VALUE both take
		 *                 psi_c, and the X-point goes through
		 *                 meq::CriticalPointFinder, migrated whole -- seeds,
		 *                 residual, Jacobian and stopping scale;
		 *   the support   refreshPlasmaComponent()'s fill screens on the total,
		 *                 and insidePlasma() is handed the total by
		 *                 SourceIntegrator, which shifts before it calls;
		 *   F, dF/dpsi    evaluated at psi_c + psi_p from the per-quadrature
		 *                 point cache.
		 *
		 * WHAT IS NOT YET MEASURED IS A PHYSICAL MACHINE, which is the point of
		 * lifting this: until now nothing with a plasma AND conductors could
		 * run under the split at all, so there was nothing to put on a clock.
		 */
		/*
		 * AN EXTERIOR COUPLING IS ALLOWED, AND CS-3 IS THE TWO PLACES THAT MADE
		 * IT SO. Both halves of the DtN are written against the PHYSICAL psi on
		 * Gamma, and under the split what the solver carries there is psi_p:
		 *
		 *   the DIRICHLET half   prepare() transfers g( x ) - psi_c( x ) inward
		 *                        rather than g( x ), the same shift the fitted
		 *                        path takes through RemainderDatumCoefficient;
		 *   the NEUMANN half     the transmission constraint adds the interior
		 *                        conductors' own moment on Gamma, because
		 *                        row . state is now int ( q_p . nu ) C_m and the
		 *                        condition is about q_p + q_c.
		 *
		 * THE TWO MUST MOVE TOGETHER OR THE DATUM IS DOUBLE COUNTED, which is
		 * why neither may change without the other (docs/conductors.rst, *The
		 * boundary datum and the exterior coupling*).
		 *
		 * WHAT IS REFUSED INSTEAD IS THE GEOMETRY. A subtracted conductor must
		 * lie strictly INSIDE Gamma -- see requireConductorsInsideGamma above,
		 * which is the mirror image of the precondition
		 * setExteriorConductors() carries.
		 */
		if ( exteriorCoupling )
			requireConductorsInsideGamma(
				conductors, *exteriorCoupling,
				"meq::GradShafranovSolver::setConductorField" );

		/*
		 * A NODE OR VERTEX ON A FILAMENT IS A GEOMETRY ERROR AND IT IS CAUGHT
		 * HERE RATHER THAN AT THE FIRST EVALUATION. meq::filamentPsi() refuses
		 * a point on the loop already, so nothing silently returns an infinity
		 * -- but that throw arrives from inside a solve and names a field
		 * point, while this one names the NODE and the FILAMENT, at setup,
		 * before a mesh has been assembled. CLAUDE_DECLINED.md, *A clearance
		 * rule, a perturbed node or a finite part for a filament on a mesh
		 * point*, records why this is a COINCIDENCE test and not a clearance
		 * test.
		 *
		 * Vertices AND nodes, because they are different sets: a curved or
		 * high-order mesh carries nodes the vertex array does not, and the
		 * datum and the output grid are evaluated at nodes.
		 */
		requireNoConductorOnAMeshPoint(
			mesh, conductors,
			"meq::GradShafranovSolver::setConductorField" );

		conductorFieldSet = &conductors;
	}

	ConductorField const *GradShafranovSolver::conductorField() const
	{
		return conductorFieldSet;
	}

	bool GradShafranovSolver::guessIsRemainder() const
	{
		// The solver seeds the field it SOLVES for, so the guess means whatever
		// that is: psi without a conductor field, psi_p with one. Nothing here
		// checks which a caller supplied -- a .gf cannot record it -- so this
		// exists for a driver to warn with. See setInitialGuess().
		return conductorFieldSet != nullptr;
	}

	double GradShafranovSolver::conductorPsi( double radius, double z ) const
	{
		// Exactly zero with no conductor field, so that psi_c + psi_p is
		// correct on every path and no caller has to branch on whether the
		// split is in use. That is the property CS-4 will lean on when it
		// reaches every consumer of psi.
		if ( !conductorFieldSet )
			return 0.0;
		return conductorFieldSet->psi( radius, z );
	}

	double GradShafranovSolver::conductorNormalFlux( double radius, double z,
	                                                 double nuR,
	                                                 double nuZ ) const
	{
		if ( !exteriorConductorSet )
			return 0.0;

		/*
		 * q . nu FOR THE CONDUCTORS, AND THE AXIS NEEDS A RULE.
		 *
		 * q = ( 1/R ) grad_bar( psi ), and grad_bar( psi ) is EXACTLY ( 0, 0 ) at
		 * R = 0 for any conductor off the axis -- both brackets of the elliptic
		 * form carry k^2 = 4 a R/d^2, which vanishes there. So q is 0/0 and
		 * CoilSet::flux() returns NaN, correctly: the flux has no value on the
		 * axis and inventing one silently is what this avoids.
		 *
		 * BUT q . nu DOES HAVE A LIMIT THERE, AND IT IS ZERO. Gamma is a
		 * semicircle centred on the axis, so at its two endpoints ( 0, +/-rho )
		 * the outward normal is AXIAL -- the outward radial direction at R = 0
		 * IS +/-z. So q . nu is q_z = ( 1/R ) d_z psi, and psi ~ c( z ) R^2 near
		 * the axis for any regular field, giving d_z psi ~ c'( z ) R^2 and
		 * q . nu ~ c'( z ) R -> 0.
		 *
		 * So the rule is the LIMIT and not a convention, and it is available
		 * only because the normal is axial: a boundary meeting the axis
		 * obliquely would have a radial component of nu multiplying a q_r that
		 * tends to B_z, which is finite and non-zero. Gamma cannot do that,
		 * being a circle about the axis, and the assertion in
		 * aConductorOutsideGammaReachesTheCoupledSolve pins it.
		 */
		if ( !( radius > 0.0 ) )
			return 0.0;

		double gradR = 0.0;
		double gradZ = 0.0;
		exteriorConductorSet->gradPsi( radius, z, gradR, gradZ );
		return ( gradR*nuR + gradZ*nuZ )/radius;
	}

	double GradShafranovSolver::conductorFieldNormalFlux( double radius, double z,
	                                                      double nuR,
	                                                      double nuZ ) const
	{
		if ( !conductorFieldSet )
			return 0.0;

		// THE SAME AXIS RULE ITS EXTERIOR TWIN DERIVES ABOVE, and it holds for
		// the same reason and not by analogy: the rule is about Gamma's
		// geometry, not about which side the conductor is on. Gamma is a
		// semicircle centred on the axis, so at its two endpoints the outward
		// normal is AXIAL and q . nu is q_z = ( 1/R ) d_z psi, which tends to
		// zero. meq::ConductorField::gradPsi() is exactly ( 0, 0 ) there for a
		// conductor off the axis, so this is 0/0 and the limit is the answer.
		//
		// NOT meq::ConductorField::poloidalField(), which takes the OTHER
		// component's limit: that one exists because B_Z on the axis is finite
		// and non-zero, and it is not what a contour normal to the axis sees.
		if ( !( radius > 0.0 ) )
			return 0.0;

		double gradR = 0.0;
		double gradZ = 0.0;
		conductorFieldSet->gradPsi( radius, z, gradR, gradZ );
		return ( gradR*nuR + gradZ*nuZ )/radius;
	}

	std::vector<double> const &GradShafranovSolver::exteriorCoefficients() const
	{
		return exteriorCoefficientValues;
	}

	double GradShafranovSolver::outwardFlux() const
	{
		mfem::Mesh &mesh = *traceFes->GetMesh();
		mfem::Array<int> vdofs;
		double total = 0.0;

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			int const attribute = mesh.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarker.Size() )
				continue;
			bool const transferred = transferPath
			                         && gammaHMarker[ attribute - 1 ];

			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			mesh.GetBdrFaceTransformations( be, faceScratch, faceElem1, faceElem2 );
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				continue;

			int const element = faceScratch.Elem1No;
			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			if ( !fluxFe )
				continue;

			fluxFes->GetElementVDofs( element, vdofs );
			int const dof = fluxFe->GetDof();
			int const dim = mesh.Dimension();

			thread_local mfem::IsoparametricTransformation elementScratch;
			mesh.GetElementTransformation( element, &elementScratch );
			mfem::ElementExtension extender;
			extender.SetElement( elementScratch );

			mfem::IntegrationRule const &faceRule =
				mfem::IntRules.Get( faceScratch.GetGeometryType(),
				                    transmissionQuadratureOrder );

			mfem::Vector shape( dof );
			bool reached = true;

			// q.nu from the element's flux dofs at a reference point. The minus
			// undoes DarcyForm's convention, exactly as the transmission rows
			// do: the block holds -q and the identity is written for q.
			auto normalFlux = [ & ]( mfem::IntegrationPoint const &eip,
			                         mfem::Vector const &nu )
			{
				fluxFe->CalcShape( eip, shape );
				double normalComponent = 0.0;
				for ( int d = 0; d < dim; ++d )
				{
					double component = 0.0;
					for ( int j = 0; j < dof; ++j )
						component += shape( j )*solution( vdofs[ dof*d + j ] );
					normalComponent += component*nu( d );
				}
				return -normalComponent;
			};

			if ( transferred )
			{
				mfem::ExtensionBoundaryQuadrature( faceScratch, *transferPath,
					faceRule,
					[ & ]( mfem::ExtensionBoundaryPoint const &pt )
				{
					if ( !reached )
						return;

					mfem::IntegrationPoint eip;
					if ( !extender.TransformBack( pt.y, eip ) )
					{
						reached = false;
						return;
					}
					// pt.weight is SIGNED and is used as it stands.
					total += pt.weight*normalFlux( eip, pt.nu );
				}, extensionFdStep() );
			}
			else
			{
				/*
				 * A FITTED FACE, AND ON THE HALF-DISC THOSE ARE THE AXIS.
				 *
				 * LEAVING THEM OUT IS WHAT MADE THIS 93% WRONG AND FLAT.
				 * Gamma is a SEMICIRCLE, so the boundary enclosing the current
				 * is the arc PLUS the axis segment, and the divergence theorem
				 * wants all of it. The axis does not contribute zero: psi ~
				 * c( z ) R^2 there, so q_r = 2c is finite and generally
				 * non-zero even though psi itself vanishes.
				 *
				 * The symptom was diagnostic once seen -- an error that does
				 * not move under either h or k is not a discretisation error,
				 * and this one sat at 93% across three meshes and three
				 * degrees. It was a missing PIECE OF THE CONTOUR.
				 *
				 * No extension here: a fitted face is on Gamma already.
				 */
				mfem::Vector nu( dim );
				for ( int i = 0; i < faceRule.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = faceRule.IntPoint( i );
					faceScratch.SetAllIntPoints( &ip );
					mfem::CalcOrtho( faceScratch.Jacobian(), nu );
					double const measure = nu.Norml2();
					if ( !( measure > 0.0 ) )
						continue;
					nu /= measure;

					// CalcOrtho follows the face's parametrisation, so orient
					// it away from the interior element, as
					// ExtensionBoundaryQuadrature orients its own.
					mfem::Vector centre( dim ), here( dim );
					mesh.GetElementCenter( faceScratch.Elem1No, centre );
					faceScratch.Transform( ip, here );
					double outward = 0.0;
					for ( int d = 0; d < dim; ++d )
						outward += nu( d )*( here( d ) - centre( d ) );
					if ( outward < 0.0 )
						nu.Neg();

					total += ip.weight*measure
					         *normalFlux( faceScratch.GetElement1IntPoint(), nu );
				}
			}

			if ( !reached )
				throw std::runtime_error(
					"meq::GradShafranovSolver::outwardFlux: the extension of an "
					"element of Gamma_h did not reach its foot on Gamma" );
		}

		return total;
	}

	void GradShafranovSolver::setBoundaryFluxPoint( double radius, double z )
	{
		if ( !std::isfinite( radius ) || !std::isfinite( z ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setBoundaryFluxPoint: the limiter "
				"contact must be finite" );
		// setXPointBoundary()'s refusal, read from the other side. Re-pinning a
		// prescribed contact is ordinary -- XP-2's outer loop does exactly that
		// -- so what is refused here is the KIND changing, not the point.
		if ( xPointIsUnknown )
			throw std::logic_error(
				"meq::GradShafranovSolver::setBoundaryFluxPoint: psi_bnd is "
				"already an X-point's, by setXPointBoundary(). The two are "
				"alternatives on one unknown: prescribing a contact as well "
				"would say the answer twice, and on a diverted plasma the "
				"limiter is outside the separatrix, so they are two different "
				"equilibria rather than two ways of finding one" );

		boundaryFluxIsUnknown = true;
		boundaryFluxR = radius;
		boundaryFluxZ = z;
		prepared = false;
	}

	double GradShafranovSolver::psiBoundary() const
	{
		return psiBoundaryValue;
	}

	void GradShafranovSolver::setBoundaryFluxInitial( double psiBoundary )
	{
		if ( !std::isfinite( psiBoundary ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setBoundaryFluxInitial: psi_bnd must "
				"start at a finite value -- it is an unknown of the bordered "
				"Newton and the first residual is evaluated at it" );
		boundaryFluxInitialValue = psiBoundary;
		boundaryFluxInitialGiven = true;
	}

	void GradShafranovSolver::setAxisFluxInitial( double psiAxis )
	{
		if ( !normalisedSource )
			throw std::logic_error(
				"meq::GradShafranovSolver::setAxisFluxInitial: psi_ax is an unknown "
				"only of a normalised source; setSource( NormalisedSource &, double ) "
				"first" );
		if ( !std::isfinite( psiAxis ) || psiAxis == 0.0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setAxisFluxInitial: psi_ax must start "
				"finite and non-zero, as setSource()'s guess must" );
		psiAxisValue = psiAxis;
	}

	void GradShafranovSolver::setLocatedPointsInitial( double xPointR, double xPointZ, double axisR,
	                                                   double axisZ, bool axisLocated )
	{
		if ( xPointIsUnknown && std::isfinite( xPointR ) && std::isfinite( xPointZ ) && xPointR > 0.0 )
		{
			xPointRValue = xPointR;
			xPointZValue = xPointZ;
		}
		axisLocatedValue = axisLocated && std::isfinite( axisR ) && std::isfinite( axisZ );
		axisRValue = axisLocatedValue ? axisR : 0.0;
		axisZValue = axisLocatedValue ? axisZ : 0.0;
	}

	void GradShafranovSolver::setLimiterSurface( int attribute )
	{
		if ( attribute <= 0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setLimiterSurface: the limiter region's "
				"element attribute must be positive -- MFEM numbers attributes from "
				"1, and tools/mesh/halfdisc.py writes the limiter interior as 20" );
		// THE TWO ARE ALTERNATIVES AND NAMING BOTH IS REFUSED. A prescribed
		// contact and a found one are different constraints on the same unknown,
		// and both converge -- to different equilibria, by the O( h ) the point
		// version costs. Picking one silently would make which answer you get
		// depend on call order, which is exactly the class of quiet wrong answer
		// this solver refuses elsewhere.
		if ( xPointIsUnknown )
			throw std::logic_error(
				"meq::GradShafranovSolver::setLimiterSurface: psi_bnd is already "
				"an X-point's, by setXPointBoundary(). The curve and the X-point "
				"are alternatives on one unknown, and on a diverted plasma the "
				"limiter is OUTSIDE the separatrix -- so this is a choice between "
				"two equilibria rather than between two ways of finding one." );

		if ( boundaryFluxIsUnknown && limiterConstraintChoice
		                              != LimiterConstraint::LocatedContact )
			throw std::logic_error(
				"meq::GradShafranovSolver::setLimiterSurface: a limiter CONTACT was "
				"already prescribed by setBoundaryFluxPoint(). The point and the "
				"curve are alternatives: the curve FINDS the contact, so prescribing "
				"one as well says the answer twice. Call one or the other." );

		// COLLECT IT NOW, SO A WRONG ATTRIBUTE COSTS MILLISECONDS RATHER THAN A
		// SOLVE. The spaces are built in the constructor, so the mesh is here to
		// be asked -- and the failure this catches is the one that does not
		// announce itself later: an empty polygon converges, to a psi_bnd pinned
		// by nothing. The flags are rolled back on refusal so that a caller who
		// catches is left with the solver it had.
		bool const hadSurface = limiterSurfaceIsSet;
		int const hadAttribute = limiterAttributeValue;
		LimiterConstraint const hadChoice = limiterConstraintChoice;
		bool const hadUnknown = boundaryFluxIsUnknown;

		boundaryFluxIsUnknown = true;
		limiterSurfaceIsSet = true;
		limiterAttributeValue = attribute;
		limiterConstraintChoice = LimiterConstraint::LocatedContact;
		try
		{
			collectLimiterFaces();
		}
		catch ( ... )
		{
			limiterSurfaceIsSet = hadSurface;
			limiterAttributeValue = hadAttribute;
			limiterConstraintChoice = hadChoice;
			boundaryFluxIsUnknown = hadUnknown;
			limiterFaces.clear();
			throw;
		}

		prepared = false;
	}

	bool GradShafranovSolver::limiterContactWasLocated() const
	{
		return limiterContactLocatedValue;
	}

	double GradShafranovSolver::limiterContactR() const
	{
		return limiterContactRValue;
	}

	double GradShafranovSolver::limiterContactZ() const
	{
		return limiterContactZValue;
	}

	void GradShafranovSolver::setXPointBoundary( double radius, double z )
	{
		if ( !std::isfinite( radius ) || !std::isfinite( z ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setXPointBoundary: the X-point must "
				"be finite" );
		if ( !( radius > 0.0 ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setXPointBoundary: the X-point must "
				"lie at a strictly positive radius. The symmetry axis is not an "
				"X-point: psi vanishes identically on R = 0, so q_h there is "
				"small everywhere and a sweep reports a ladder of near-saddles "
				"that no divertor put there" );
		// ALL THREE PIN THE SAME UNKNOWN, so naming two of them is saying the
		// answer twice -- the same refusal setLimiterSurface() makes against
		// setBoundaryFluxPoint(), and for the same reason: a precedence rule
		// here would decide which equilibrium is reported by call order.
		if ( boundaryFluxIsUnknown )
			throw std::logic_error(
				"meq::GradShafranovSolver::setXPointBoundary: psi_bnd is already "
				"pinned, by setBoundaryFluxPoint() or setLimiterSurface(). A "
				"limiter contact and an X-point are alternatives: both constrain "
				"psi_bnd, and a diverted plasma's limiter is OUTSIDE its "
				"separatrix, so which one is used is the difference between two "
				"equilibria rather than between two ways of finding one" );

		// The row the X-point border builds IS ExactPoint's -- the containing
		// element's shape functions at a point -- so the other two choices have
		// nothing to mean here. Refused rather than overridden, for the reason
		// setLimiterConstraint() gives from the other side.
		if ( limiterConstraintChoice != LimiterConstraint::ExactPoint )
			throw std::logic_error(
				"meq::GradShafranovSolver::setXPointBoundary: a LimiterConstraint "
				"other than ExactPoint was asked for, and there is no limiter on "
				"this path for it to apply to" );

		boundaryFluxIsUnknown = true;
		xPointIsUnknown = true;
		xPointRValue = radius;
		xPointZValue = z;
		// AND KEPT APART FROM THE UNKNOWN, which every solve overwrites with
		// where it ended: setXPointRelocationCap() measures against the point
		// the caller GAVE, not against wherever the iteration has wandered to.
		xPointSeedRValue = radius;
		xPointSeedZValue = z;
		xPointLocatedValue = false;
		// So that anything reading the pinned point -- the diagnostics, and the
		// ExactPoint setup this path then skips -- sees the same place.
		boundaryFluxR = radius;
		boundaryFluxZ = z;
		prepared = false;
	}

	bool GradShafranovSolver::xPointIsAnUnknown() const
	{
		return xPointIsUnknown;
	}

	bool GradShafranovSolver::xPointWasLocated() const
	{
		return xPointLocatedValue;
	}

	double GradShafranovSolver::xPointR() const
	{
		return xPointRValue;
	}

	double GradShafranovSolver::xPointZ() const
	{
		return xPointZValue;
	}

	/*
	 * HOW FAR OUTSIDE THE REFERENCE ELEMENT, measured the way
	 * Geometry::CheckPoint measures inside: the worst violated face. Zero for a
	 * point in the element. The same expression CriticalPointFinder uses for
	 * CriticalPoint::overshoot, and it is written twice rather than shared
	 * because the two files are otherwise independent of each other.
	 */
	namespace
	{
		double referenceOvershoot( mfem::Geometry::Type geom,
		                           mfem::IntegrationPoint const &ip )
		{
			mfem::real_t overshoot = 0.0;
			if ( geom == mfem::Geometry::TRIANGLE )
				overshoot = std::max( std::max( -ip.x, -ip.y ),
				                      mfem::real_t( ip.x + ip.y - 1.0 ) );
			else
				overshoot = std::max( std::max( -ip.x, mfem::real_t( ip.x - 1.0 ) ),
				                      std::max( -ip.y, mfem::real_t( ip.y - 1.0 ) ) );
			return std::max( overshoot, mfem::real_t( 0.0 ) );
		}
	}

	bool GradShafranovSolver::locateFieldPoint(
		double radius, double z, int hint, int &element,
		mfem::IntegrationPoint &reference ) const
	{
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Vector point( 2 );
		point( 0 ) = radius;
		point( 1 ) = z;

		// A FIFTH OF AN ELEMENT, WHICH IS THE SAME BAND CriticalPointFinder's
		// DEFAULT CONTAINMENT ALLOWS. It is a tolerance on the ANSWER rather
		// than on the arithmetic: a point this far outside is a point whose own
		// element has changed, and taking the polynomial of the element it left
		// is a better statement of the residual than refusing to have one.
		double const allowed = 0.2;

		auto tryElement = [ & ]( int e, mfem::IntegrationPoint &ip ) -> int
		{
			// The two-argument overload into a thread-local, because the
			// one-argument one hands out the mesh's own shared scratch. See
			// CLAUDE.md under Traps, which records six call sites that took it.
			thread_local mfem::IsoparametricTransformation scratch;
			mesh.GetElementTransformation( e, &scratch );

			mfem::InverseElementTransformation inverse( &scratch );
			// UNPROJECTED. See locateFieldPoint's declaration: the default
			// clamps, and a clamped point reports an overshoot of zero however
			// far outside it really is.
			inverse.SetSolverType( mfem::InverseElementTransformation::Newton );
			return inverse.Transform( point, ip );
		};

		int bestElement = -1;
		double bestOvershoot = std::numeric_limits<double>::infinity();
		mfem::IntegrationPoint bestReference;

		auto consider = [ & ]( int e ) -> bool
		{
			mfem::IntegrationPoint ip;
			int const code = tryElement( e, ip );
			if ( code == mfem::InverseElementTransformation::Unknown )
				return false;

			if ( code == mfem::InverseElementTransformation::Inside )
			{
				bestElement = e;
				bestOvershoot = 0.0;
				bestReference = ip;
				return true;
			}

			double const overshoot =
				referenceOvershoot( mesh.GetElementBaseGeometry( e ), ip );
			if ( overshoot < bestOvershoot )
			{
				bestElement = e;
				bestOvershoot = overshoot;
				bestReference = ip;
			}
			return false;
		};

		// THE HINT FIRST, WHICH IS WHAT MAKES THIS O( 1 ) IN THE ORDINARY CASE.
		// A Newton step moves the X-point by a fraction of an element, so the
		// element that held it last holds it again on nearly every call, and the
		// scan below is the exception rather than the rule.
		if ( hint >= 0 && hint < mesh.GetNE() && consider( hint ) )
		{
			element = bestElement;
			reference = bestReference;
			return true;
		}

		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( e == hint )
				continue;
			if ( consider( e ) )
			{
				element = bestElement;
				reference = bestReference;
				return true;
			}
		}

		if ( bestElement >= 0 && bestOvershoot <= allowed )
		{
			element = bestElement;
			reference = bestReference;
			return true;
		}

		return false;
	}

	std::vector<LimiterPolygonFace> collectLimiterPolygon( mfem::Mesh &mesh,
	                                                       int attribute )
	{
		std::vector<LimiterPolygonFace> polygon;

		int enclosed = 0;
		for ( int e = 0; e < mesh.GetNE(); ++e )
			if ( mesh.GetAttribute( e ) == attribute )
				++enclosed;

		if ( enclosed == 0 )
		{
			std::ostringstream message;
			message << "meq::collectLimiterPolygon, for "
			           "GradShafranovSolver::setLimiterSurface: no element of "
			           "the mesh carries attribute " << attribute
			        << ", so the limiter polygon is empty. The attribute is the "
			           "region the limiter ENCLOSES, not the limiter itself: "
			           "tools/mesh/halfdisc.py --limiter writes that region as 20 "
			           "and a mesh built without --limiter has no such region at "
			           "all.";
			throw std::runtime_error( message.str() );
		}

		for ( int f = 0; f < mesh.GetNumFaces(); ++f )
		{
			int first = -1, second = -1;
			mesh.GetFaceElements( f, &first, &second );
			if ( first < 0 || second < 0 )
				continue;

			bool const a = mesh.GetAttribute( first ) == attribute;
			bool const b = mesh.GetAttribute( second ) == attribute;
			if ( a == b )
				continue;

			LimiterPolygonFace entry;
			entry.face = f;
			entry.element = a ? first : second;
			entry.second = !a;
			polygon.push_back( entry );
		}

		if ( polygon.empty() )
		{
			std::ostringstream message;
			message << "meq::collectLimiterPolygon, for "
			           "GradShafranovSolver::setLimiterSurface: attribute "
			        << attribute << " covers all " << enclosed
			        << " elements it touches without bounding any interior face, so "
			           "there is no limiter polygon. An empty polygon has a maximum "
			           "of minus infinity and a border row of zeroes, which does not "
			           "diverge -- it converges, to a psi_bnd pinned by nothing.";
			throw std::runtime_error( message.str() );
		}

		return polygon;
	}

	double limiterPolygonMaximum( mfem::FiniteElementSpace const &space,
	                              std::vector<LimiterPolygonFace> const &polygon,
	                              mfem::Vector const &values, int offset,
	                              ConductorField const *conductors,
	                              int &element, mfem::Vector &shape,
	                              mfem::Array<int> &dofs, double &radius, double &z )
	{
		mfem::Mesh &mesh = *space.GetMesh();

		// valueAt() below indexes `values` raw, once per quadrature point of
		// the golden-section search over every limiter face. One funnel here
		// rather than one per read. DEVICE-PLAN.md section 1.2.
		countedHostRead( values, __LINE__ );

		element = -1;
		double best = -std::numeric_limits<double>::infinity();

		mfem::Vector faceShape, physical( 2 );
		mfem::Array<int> faceDofs;

		for ( LimiterPolygonFace const &entry : polygon )
		{
			mfem::FiniteElement const *fe = space.GetFE( entry.element );
			if ( !fe )
				continue;

			// The caller-allocated variants, per CLAUDE.md: the Mesh's own
			// FaceElementTransformations is shared scratch and a second call
			// resets pointers taken from the first.
			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			mesh.GetFaceElementTransformations( entry.face, faceScratch,
			                                    faceElem1, faceElem2 );
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				continue;

			space.GetElementDofs( entry.element, faceDofs );
			faceShape.SetSize( fe->GetDof() );

			// psi_h at parameter t along the face, read INSIDE the element on
			// the side the limiter encloses.
			auto valueAt = [ & ]( double t )
			{
				mfem::IntegrationPoint faceIp;
				faceIp.Set1w( t, 1.0 );
				faceScratch.SetAllIntPoints( &faceIp );

				mfem::IntegrationPoint const &inside =
					entry.second ? faceScratch.GetElement2IntPoint()
					             : faceScratch.GetElement1IntPoint();
				fe->CalcShape( inside, faceShape );

				double total = 0.0;
				for ( int i = 0; i < faceDofs.Size(); ++i )
					total += faceShape( i )*values( offset + faceDofs[ i ] );

				/*
				 * THE CONTACT IS A MAXIMUM OF THE PHYSICAL FLUX. Under the
				 * conductor split the state holds psi_p, and a limiter is a piece of metal near the conductors -- exactly
				 * where psi_c is largest and least uniform along a face.
				 * Searching the remainder would put the contact in the wrong
				 * place and then report psi_bnd from it, and psi_bnd is a
				 * border unknown: the whole equilibrium moves with it.
				 *
				 * Evaluated rather than cached, and that is the right trade
				 * here: ONE point per sample on a handful of faces, where the
				 * source integrator's was every quadrature point of every
				 * element. Exactly zero with no conductor field.
				 */
				if ( conductors )
				{
					mfem::ElementTransformation &inner
						= entry.second ? *faceScratch.Elem2
						               : *faceScratch.Elem1;
					mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
					mfem::Vector position( coordinates, 3 );
					inner.Transform( inside, position );
					total += conductors->psi( position( 0 ), position( 1 ) );
				}

				return total;
			};

			// Bracket. 8k+1 samples: enough that a degree-k restriction cannot
			// hide a maximum between two of them at any k this solver runs.
			int const samples = 8*fe->GetOrder() + 1;
			int bestSample = 0;
			double bestValue = -std::numeric_limits<double>::infinity();
			for ( int i = 0; i < samples; ++i )
			{
				double const value = valueAt( static_cast<double>( i )
				                              /( samples - 1 ) );
				if ( value > bestValue )
				{
					bestValue = value;
					bestSample = i;
				}
			}

			// Close on it. The bracket is the sample either side, clamped, so an
			// endpoint maximum -- which is what a polygon VERTEX is -- stays an
			// endpoint rather than being pushed off the face.
			double lower = static_cast<double>( std::max( bestSample - 1, 0 ) )
			               /( samples - 1 );
			double upper = static_cast<double>( std::min( bestSample + 1,
			                                              samples - 1 ) )
			               /( samples - 1 );

			double const golden = 0.6180339887498949;
			double c = upper - golden*( upper - lower );
			double d = lower + golden*( upper - lower );
			double fc = valueAt( c ), fd = valueAt( d );
			for ( int i = 0; i < 60 && upper - lower > 1.0e-15; ++i )
			{
				if ( fc > fd )
				{
					upper = d;
					d = c;
					fd = fc;
					c = upper - golden*( upper - lower );
					fc = valueAt( c );
				}
				else
				{
					lower = c;
					c = d;
					fc = fd;
					d = lower + golden*( upper - lower );
					fd = valueAt( d );
				}
			}

			// The scan's own best is kept beside the polished one: golden section
			// on a bracket whose maximum is at an endpoint converges TO that
			// endpoint but never evaluates past it, so on a vertex contact the
			// sample is the answer and the refinement is a no-op.
			double const middle = 0.5*( lower + upper );
			double faceBest = valueAt( middle );
			double faceAt = middle;
			if ( bestValue > faceBest )
			{
				faceBest = bestValue;
				faceAt = static_cast<double>( bestSample )/( samples - 1 );
			}

			if ( faceBest > best )
			{
				best = faceBest;
				element = entry.element;

				// Re-evaluate AT the winner so that the shape functions handed to
				// the border row are the ones at the contact rather than whatever
				// the search happened to leave in the scratch.
				(void)valueAt( faceAt );
				shape = faceShape;
				dofs = faceDofs;

				mfem::IntegrationPoint faceIp;
				faceIp.Set1w( faceAt, 1.0 );
				faceScratch.Transform( faceIp, physical );
				radius = physical( 0 );
				z = physical( 1 );
			}
		}

		return best;
	}

	double limiterPolygonMaximum( mfem::GridFunction const &field, int attribute,
	                              ConductorField const *conductors )
	{
		mfem::FiniteElementSpace const &space = *field.FESpace();

		int element = -1;
		mfem::Vector shape;
		mfem::Array<int> dofs;
		double radius = 0.0, z = 0.0;

		return limiterPolygonMaximum(
			space, collectLimiterPolygon( *space.GetMesh(), attribute ), field,
			0, conductors, element, shape, dofs, radius, z );
	}

	void GradShafranovSolver::collectLimiterFaces()
	{
		limiterFaces.clear();
		if ( !limiterSurfaceIsSet )
			return;

		limiterFaces = collectLimiterPolygon( *potentialFes->GetMesh(),
		                                      limiterAttributeValue );
	}

	double GradShafranovSolver::locateLimiterContact( mfem::Vector const &state,
	                                                  int &element,
	                                                  mfem::Vector &shape,
	                                                  mfem::Array<int> &dofs,
	                                                  double &radius, double &z ) const
	{
		LegTimer const timer( profile.constraintSeconds, profile.constraintCpuSeconds, profile.constraintCalls );
		LegTimer const slice( profile.limiterSeconds, profile.limiterCpuSeconds, profile.limiterCalls );

		return limiterPolygonMaximum( *potentialFes, limiterFaces, state,
		                              blockOffsets[ 1 ], conductorFieldSet,
		                              element, shape, dofs, radius, z );
	}

	void GradShafranovSolver::setLimiterConstraint( LimiterConstraint choice )
	{
		// THERE IS NO LIMITER TO CONSTRAIN ON THE XP-3 PATH. psi_bnd is the flux
		// at a saddle there, and this enum picks between three ways of choosing a
		// point on a limiter -- so honouring it would quietly replace the
		// constraint the caller asked setXPointBoundary() for.
		if ( xPointIsUnknown && choice != LimiterConstraint::ExactPoint )
			throw std::logic_error(
				"meq::GradShafranovSolver::setLimiterConstraint: psi_bnd is an "
				"X-point's, by setXPointBoundary(), so there is no limiter for "
				"this to choose a point on. LimiterConstraint::ExactPoint is what "
				"the X-point border builds -- the containing element's shape "
				"functions at a point -- and the other two are about a limiter" );

		limiterConstraintChoice = choice;
	}

	GradShafranovSolver::LimiterConstraint
	GradShafranovSolver::limiterConstraint() const
	{
		return limiterConstraintChoice;
	}

	void GradShafranovSolver::setAxisConstraint( AxisConstraint choice )
	{
		// REFUSED RATHER THAN DEFAULTED. Every candidate default is a choice of
		// equilibrium: the symmetry axis carries psi = 0, the domain's centre is
		// nobody's plasma, and the last located axis is a different constraint's
		// answer. setAxisFluxPoint() names the point and selects this itself, so
		// reaching here without one means the caller skipped it.
		if ( choice == AxisConstraint::PrescribedPoint && !axisFluxPointIsSet )
			throw std::logic_error(
				"meq::GradShafranovSolver::setAxisConstraint: "
				"AxisConstraint::PrescribedPoint needs a point, and none was "
				"named. Call setAxisFluxPoint( R, z ), which selects this "
				"constraint as well -- there is no default point, because "
				"every candidate would decide which equilibrium is reported" );

		axisConstraintChoice = choice;
	}

	void GradShafranovSolver::setAxisFluxPoint( double radius, double z )
	{
		if ( !std::isfinite( radius ) || !std::isfinite( z ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setAxisFluxPoint: the point must be "
				"finite" );
		// setXPointBoundary()'s refusal, for a different reason. psi vanishes on
		// the symmetry axis, so a label taken there is zero whatever the field
		// does -- and with psi_bnd also zero on a fixed-boundary problem that is
		// a span of zero, which the normalisation cannot divide by.
		if ( !( radius > 0.0 ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setAxisFluxPoint: the point must lie "
				"at a strictly positive radius. psi vanishes on R = 0, so a flux "
				"label there is zero by construction rather than a property of "
				"the plasma" );

		// LOCATED NOW SO THAT A POINT OUTSIDE THE MESH COSTS MILLISECONDS. The
		// spaces exist from the constructor, as setLimiterSurface() relies on.
		// locatePotentialPoint() throws std::runtime_error before anything here
		// has been written, so a caller who catches keeps the solver it had. It
		// is located AGAIN in every solve, for the re-meshing reason the header
		// gives; the element found here is not kept.
		int element = -1;
		mfem::Vector shape;
		mfem::Array<int> dofs;
		locatePotentialPoint( radius, z, element, shape, dofs );

		axisFluxPointIsSet = true;
		axisFluxR = radius;
		axisFluxZ = z;
		axisConstraintChoice = AxisConstraint::PrescribedPoint;
	}

	GradShafranovSolver::AxisConstraint
	GradShafranovSolver::axisConstraint() const
	{
		return axisConstraintChoice;
	}

	bool GradShafranovSolver::axisWasLocated() const
	{
		return axisLocatedValue;
	}

	double GradShafranovSolver::axisR() const
	{
		return axisRValue;
	}

	double GradShafranovSolver::axisZ() const
	{
		return axisZValue;
	}

	GradShafranovSolver::AxisSourceCheck
	GradShafranovSolver::checkAxisSource( double tolerance ) const
	{
		AxisSourceCheck result;
		if ( !nonlinearSource || !potentialFes )
			return result;

		/*
		 * THE NODES, NOT THE QUADRATURE POINTS, AND THAT IS THE POINT.
		 *
		 * A Gauss rule never samples R = 0 exactly, so asking it would report
		 * a large finite number rather than the unbounded one -- which is the
		 * very substitution that hides this defect in the assembly. The closed
		 * Gauss-Lobatto basis this solver builds its volume spaces on puts
		 * nodes ON the element boundary, so a mesh reaching the axis HAS nodes
		 * at R = 0 exactly, and F there is the limit the load is divided by R
		 * against.
		 *
		 * A basis whose node count does not match its dof count -- which no
		 * space MEQ builds has -- would fall out of the inner loop early and
		 * report reachesAxis == false, which is the safe direction for a
		 * diagnostic: it declines to answer rather than answering wrongly.
		 */
		bool axisNodeAdmitted = false;
		mfem::Array< int > dofs;
		auto visit = [ & ]( int e )
		{
			potentialFes->GetElementDofs( e, dofs );
			mfem::FiniteElement const *element = potentialFes->GetFE( e );
			mfem::IntegrationRule const &nodes = element->GetNodes();

			// A LOCAL transformation. GetElementTransformation( int ) hands out
			// shared scratch and resets pointers obtained from previous calls;
			// six sites in this tree had to be repaired for exactly that.
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );

			for ( int i = 0; i < dofs.Size() && i < nodes.GetNPoints(); ++i )
			{
				mfem::Vector point;
				transformation.Transform( nodes.IntPoint( i ), point );

				int const dof = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				double const iterate = potentialGf( dof );

				// The SCALE is the source as it was actually assembled, at the
				// iterate's own psi, because that is what the axis value has to
				// be judged large or small against.
				double const scale = std::abs(
					nonlinearSource->f( point( 0 ), point( 1 ), iterate ) );
				if ( scale > result.sourceScale )
					result.sourceScale = scale;

				// EXACTLY zero, with no tolerance. The axis is a mesh boundary
				// placed there deliberately -- FB-A requires the domain to reach
				// R = 0 exactly and tools/mesh/halfdisc.py asserts it without a
				// tolerance for the same reason -- so a node either is on it or
				// is not.
				if ( point( 0 ) != 0.0 )
					continue;

				result.reachesAxis = true;

				// Is THIS axis node inside the support, by the gate's own rule
				// at the solver's labels -- psi = 0 for the reason given below.
				// Per node because the box's |z| bound is a statement about
				// where on the axis.
				if ( normalisedSource != nullptr )
				{
					if ( normalisedSource->supportAdmits( point( 1 ), 0.0,
					                                      psiAxisValue,
					                                      psiBoundaryValue ) )
						axisNodeAdmitted = true;
				}
				else if ( ( 0.0 - psiBoundaryValue )*( psiAxisValue - psiBoundaryValue )
				          > 0.0 )
					axisNodeAdmitted = true;

				/*
				 * AND ON THE AXIS, psi = 0 RATHER THAN THE ITERATE. THE FIRST
				 * VERSION USED THE ITERATE AND REFUSED A HEALTHY RUN.
				 *
				 * psi( 0, z ) = 0 EXACTLY for any axisymmetric field with
				 * bounded B -- psi is the poloidal flux through a circle of
				 * radius R, which vanishes with the area -- so that is the value
				 * the physical condition F( 0, z ) = 0 is a condition ON, and it
				 * is what makes this a statement about the PROBLEM rather than
				 * about how far a particular solve has drifted.
				 *
				 * Asking the iterate instead measures the LAYER rather than its
				 * cause, and it cannot separate the two cases: psi_h on the axis
				 * is never exactly zero, so a healthy run reads a small non-zero
				 * F there -- measured, 6.2e-05 of scale on
				 * examples/free-boundary-halfdisc.toml, which a tolerance tight
				 * enough to catch the real thing refuses. At psi = 0 the healthy
				 * case is the table's own value at Psi = -psi_bnd/span, which is
				 * zero to round-off, and the failing case is 4.6e-02 against a
				 * scale of 3e-01. There is nothing in between.
				 */
				double const onAxis = std::abs(
					nonlinearSource->f( point( 0 ), point( 1 ), 0.0 ) );
				if ( onAxis > result.worstOnAxis )
				{
					result.worstOnAxis = onAxis;
					result.worstR = point( 0 );
					result.worstZ = point( 1 );
					result.worstElement = e;
				}

				// AND THE SAME READING RESTRICTED TO WHAT IS ACTUALLY
				// ASSEMBLED. f() is pointwise and knows nothing about elements;
				// the load is F masked by elementInPlasma(), so an axis element
				// the fill declined or an exclusion removed carries no pole
				// however large F would have been on it.
				if ( elementInPlasma( e ) )
				{
					result.supportReachesAxis = true;
					if ( onAxis > result.worstOnAxisInSupport )
						result.worstOnAxisInSupport = onAxis;
				}
			}
		};

		/*
		 * UNDER A DEVICE THE SCAN RUNS THERE, and the host visits only the
		 * elements it found on the axis. The scale is the largest `| F |` over
		 * every node, which the device takes exactly, a maximum being a
		 * selection; what follows it -- the support test, the on-axis value,
		 * the element's connectivity -- is about the few elements touching
		 * R = 0, so the host keeps it. Every node of the mesh visited on the
		 * host is one core under a Device.
		 */
		bool scanned = false;
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			mfem::Array<AffineTriangle> maps;
			mfem::Array<int> onAxis;
			mfem::real_t scale = 0.0;
			if ( affineTrianglesOf( mesh, maps, coordinates.get() )
			     && axisSourceScanOnDevice( *nonlinearSource, *potentialFes,
			                                potentialGf, maps, scale, onAxis ) )
			{
				// Back on the host for visit()'s raw reads: a device read
				// leaves the host page protected under the debug backend.
				potentialGf.HostRead();
				result.sourceScale = scale;
				for ( int e = 0; e < mesh.GetNE(); ++e )
					if ( onAxis[ e ] != 0 )
						visit( e );
				scanned = true;
			}
		}
		if ( !scanned )
			for ( int e = 0; e < mesh.GetNE(); ++e )
				visit( e );

		if ( !result.reachesAxis )
			return result;

		// A source that is identically zero everywhere is bounded on the axis
		// by any reading, and dividing by its scale would be 0/0.
		result.relative = result.sourceScale > 0.0
			? result.worstOnAxis/result.sourceScale : 0.0;
		result.bounded = result.relative <= tolerance;
		result.relativeInSupport = result.sourceScale > 0.0
			? result.worstOnAxisInSupport/result.sourceScale : 0.0;
		result.boundedInSupport = result.relativeInSupport <= tolerance;

		/*
		 * AND IS THE SYMMETRY AXIS INSIDE THE PLASMA? A SEPARATE AND WORSE
		 * QUESTION THAN WHETHER THE LOAD IS BOUNDED.
		 *
		 * psi( 0, z ) = 0 exactly, so Psi there is -psi_bnd/span. A tokamak's
		 * axis is in the vacuum by construction, so a positive reading under
		 * the one-sided support is the wrong TOPOLOGY rather than a large
		 * error.
		 *
		 * **THE ANSWER IS THE GATE'S OWN RULE**, NormalisedSource::
		 * supportAdmits() at the solver's labels, and not `Psi > 0` alone. A
		 * mirror's box also needs `Psi <= 1`, and its axis reads `Psi > 1` --
		 * the inner label is the smaller flux and psi falls further towards
		 * R = 0 -- so the one-sided reading reports the axis inside a plasma
		 * the box excludes, which the driver refuses on at `g g' != 0`. Asked
		 * whether or not setPlasmaSupport() is on, because this is a question
		 * about the level set and the tokamak's has always been asked so.
		 */
		double const span = psiAxisValue - psiBoundaryValue;
		if ( span != 0.0 )
			result.normalisedFluxOnAxis = ( 0.0 - psiBoundaryValue )/span;
		result.axisInsidePlasma = axisNodeAdmitted;

		/*
		 * AND DID THE FILL ACTUALLY KEEP THAT ELEMENT? The test above is on the
		 * LEVEL SET, which is what insidePlasma() asks pointwise; under
		 * PlasmaConnectivity::Component the assembled current lives on the
		 * connected component containing the axis instead, so a lobe of
		 * { Psi > 0 } the fill never reached carries none. Reported rather than
		 * folded into axisInsidePlasma, because the two are different questions
		 * and a caller refusing a run should be able to see both.
		 */
		if ( result.worstElement >= 0 && plasmaComponentWanted()
		     && plasmaComponentMask.seedLabel() >= 0 )
			result.axisInPlasmaComponent =
				plasmaComponentMask.label( result.worstElement )
				== plasmaComponentMask.seedLabel();
		else
			result.axisInPlasmaComponent = result.axisInsidePlasma;

		/*
		 * DOES F VANISH ON THE AXIS FOR EVERY psi, NOT MERELY FOR THIS ONE?
		 *
		 * F( 0, z, . ) is g g' and nothing else, so this asks whether g g' is
		 * identically zero -- the one configuration in which an axis inside the
		 * plasma still carries no current, since j_phi = R p' vanishes with R
		 * whatever p' does.
		 *
		 * OVER A SPREAD OF Psi, AND BOTH SIDES OF THE EDGE. Asking at psi = 0
		 * alone cannot tell `g g' == 0` from `g g'( Psi_axis ) == 0 by luck`;
		 * and asking only at Psi <= 0 would read zero for ANY profile once
		 * setPlasmaSupport() is on, since F is switched off out there by
		 * construction. Sampling across the plasma is what makes this a
		 * statement about g.
		 *
		 * EXACTLY zero, with no tolerance, because that is what is being
		 * claimed: a profile that merely happens to be small on the axis still
		 * puts a 1/R in the load, and `bounded` above is where a small one is
		 * judged.
		 */
		double const sample[] = { -0.5, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5 };
		result.sourceVanishesOnAxis = true;
		for ( double psiN : sample )
		{
			double const psi = psiBoundaryValue + psiN*span;
			if ( nonlinearSource->f( 0.0, result.worstZ, psi ) != 0.0 )
			{
				result.sourceVanishesOnAxis = false;
				break;
			}
		}
		return result;
	}

	GradShafranovSolver::AxialCutoffCheck
	GradShafranovSolver::checkAxialCutoff( int samples ) const
	{
		if ( samples < 2 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::checkAxialCutoff: a cutoff line needs "
				"at least two samples" );

		AxialCutoffCheck result;
		if ( normalisedSource == nullptr || !normalisedSource->plasmaSupport()
		     || normalisedSource->plasmaSupportShape() != PlasmaSupportShape::Box )
			return result;

		result.applies = true;
		result.axialEdge = normalisedSource->plasmaSupportAxialEdge();

		// THE TOTAL FLUX. Under the coil split the state is the remainder, and
		// the support is a level set of the physical flux -- the reason
		// refreshPlasmaComponentMask() adds psi_c, met here again. Throws if
		// prepare() has not run, which is the right refusal: there is no
		// answer to report on.
		mfem::GridFunction total;
		totalPotential( total );

		/*
		 * THE PEAK, OVER THE NODES. On the Gauss-Lobatto basis a node value is
		 * the field at that point, so this is the source as the answer has it
		 * without an interpolation in between -- checkAxisSource()'s argument.
		 * `R = 0` is skipped rather than divided by: a mirror's support does
		 * not reach the axis, and where a source does, checkAxisSource() is the
		 * question that owns it.
		 */
		mfem::Array< int > dofs;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;

			potentialFes->GetElementDofs( e, dofs );
			mfem::IntegrationRule const &nodes = potentialFes->GetFE( e )->GetNodes();

			// A LOCAL transformation: GetElementTransformation( int ) is shared
			// scratch.
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );

			for ( int i = 0; i < dofs.Size() && i < nodes.GetNPoints(); ++i )
			{
				mfem::Vector point;
				transformation.Transform( nodes.IntPoint( i ), point );
				double const radius = point( 0 );
				if ( !( radius > 0.0 ) )
					continue;

				int const dof = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				double const density = std::abs(
					normalisedSource->scaledF( radius, point( 1 ), total( dof ) ) )
					/radius;
				if ( density > result.peak )
				{
					result.peak = density;
					result.peakR = radius;
					result.peakZ = point( 1 );
				}
			}
		}

		/*
		 * THE CUTOFF, ON THE TWO LINES z = -z_edge AND z = +z_edge.
		 *
		 * A two-row meq::GridSampler is exactly those two lines: its rows sit
		 * at zMin and zMax, and its location is an inverted element loop
		 * rather than a search. Nodes do not lie on the cutoff, so the field
		 * is interpolated there -- which is what the cutoff IS, a line through
		 * elements.
		 *
		 * `z` is handed to the source as `+-z_edge` itself rather than read
		 * back from the sampler's row coordinate, so the evaluation is at the
		 * box's closed edge -- the interior limit of the jump -- and not one
		 * rounding either side of it.
		 */
		mfem::Vector lower, upper;
		mesh.GetBoundingBox( lower, upper );
		if ( !( upper( 0 ) > lower( 0 ) ) )
			return result;

		GridSampler const sampler( mesh, lower( 0 ), upper( 0 ), samples,
		                           -result.axialEdge, result.axialEdge, 2 );
		std::vector< double > values;
		sampler.sample( total, values,
		                std::numeric_limits< double >::quiet_NaN() );

		for ( int j = 0; j < 2; ++j )
		{
			double const z = j == 0 ? -result.axialEdge : result.axialEdge;
			for ( int i = 0; i < sampler.nodesR(); ++i )
			{
				if ( !sampler.located( i, j ) )
					continue;
				++result.cutoffSamples;

				double const radius = sampler.rAt( i );
				if ( !( radius > 0.0 ) )
					continue;

				double const psi = values[ static_cast< std::size_t >( j )
				                           *static_cast< std::size_t >( sampler.nodesR() )
				                           + static_cast< std::size_t >( i ) ];
				double const density =
					std::abs( normalisedSource->scaledF( radius, z, psi ) )/radius;
				if ( density > result.atCutoff )
				{
					result.atCutoff = density;
					result.cutoffR = radius;
					result.cutoffZ = z;
				}
			}
		}

		result.relative = result.peak > 0.0 ? result.atCutoff/result.peak : 0.0;
		return result;
	}

	/*
	 * THE POTENTIAL DOF NEAREST A POINT.
	 *
	 * psi_bnd is pinned to ONE nodal value, exactly as psi_ax is pinned to the
	 * largest one, because that is what makes the constraint differentiable in a
	 * form the border can use: the row is then a unit vector and nothing about it
	 * is measured. Choosing the nearest dof rather than interpolating is the same
	 * trade CLAUDE.md records for psi_ax -- it differs from psi at the point by
	 * O( h^{k+1} ) and both converge to it.
	 *
	 * Walked once at setup over every element's nodes, which is why it is not
	 * worth an octree.
	 */
	int GradShafranovSolver::nearestPotentialDof( double radius, double z ) const
	{
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Array<int> dofs;
		mfem::Vector point( 2 );

		double best = std::numeric_limits<double>::infinity();
		int bestDof = -1;

		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::FiniteElement const *fe = potentialFes->GetFE( e );
			if ( !fe )
				continue;
			potentialFes->GetElementDofs( e, dofs );

			thread_local mfem::IsoparametricTransformation scratch;
			mesh.GetElementTransformation( e, &scratch );

			mfem::IntegrationRule const &nodes = fe->GetNodes();
			for ( int i = 0; i < fe->GetDof(); ++i )
			{
				scratch.Transform( nodes.IntPoint( i ), point );
				double const d = std::hypot( point( 0 ) - radius, point( 1 ) - z );
				if ( d < best )
				{
					best = d;
					bestDof = dofs[ i ];
				}
			}
		}

		if ( bestDof < 0 )
			throw std::runtime_error(
				"meq::GradShafranovSolver::nearestPotentialDof: the mesh has no "
				"potential dofs" );
		return bestDof;
	}

	/*
	 * THE ELEMENT CONTAINING A POINT, AND ITS SHAPE FUNCTIONS THERE.
	 *
	 * TransformBack IS SAFE HERE AND IS NOT SAFE FOR THE AXIS, WHICH IS WORTH
	 * SAYING BECAUSE THIS TREE RECORDS IT FAILING. AxisConstraint::LocatedAxis
	 * must NOT re-invert the map, because a zero of a DISCONTINUOUS q_h can lie
	 * a little outside its own element and the inverse does not converge there
	 * -- measured, a residual of 5.1e-02 on an element of 5e-02. A limiter
	 * contact is a genuine point of the domain that somebody asked for, and so is
	 * AxisConstraint::PrescribedPoint's -- the same row for the other label -- so
	 * each is inside an element by construction and the inversion is the right
	 * question.
	 * The elements here are straight-sided triangles, where the inverse map is
	 * affine and `Inside` is exact rather than probable.
	 */
	void GradShafranovSolver::locatePotentialPoint( double radius, double z,
	                                                int &element,
	                                                mfem::Vector &shape,
	                                                mfem::Array<int> &dofs ) const
	{
		mfem::IntegrationPoint reference;
		locateReferencePoint( radius, z, element, reference );
		mfem::FiniteElement const *fe = potentialFes->GetFE( element );
		shape.SetSize( fe->GetDof() );
		fe->CalcShape( reference, shape );
		potentialFes->GetElementDofs( element, dofs );
	}

	void GradShafranovSolver::locateReferencePoint( double radius, double z,
	                                                int &element,
	                                                mfem::IntegrationPoint &reference ) const
	{
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Vector point( 2 );
		point( 0 ) = radius;
		point( 1 ) = z;

		/*
		 * **AND THE SEARCH KEEPS ITS BEST NEAR MISS, WHICH IS BOTH THE FIX AND
		 * THE DIAGNOSTIC.**
		 *
		 * The inverse answers `Inside`, `Outside` or `Unknown`, and the
		 * third is the Newton failing to reach its own `phys_rtol` -- which is
		 * `4e-15` in double and `1e-6` in single, MFEM scaling that constant
		 * with the format as `eltrans.hpp`'s constructor shows. A point a few
		 * `eps` outside an element, or one the inverse stops short of, is
		 * therefore `Unknown` in a narrow format where it is `Inside` in a wide
		 * one, and the loop above walked past every element and threw.
		 *
		 * Measured: `examples/diverted-tokamak.toml` prescribes its limiter at
		 * the reference X-point, `( 1.093144118182931, -0.6039650838688502 )`,
		 * a point of the mesh that the double build locates in `prepare()` and
		 * the single build refused before taking a single Newton step.
		 *
		 * So the reference coordinates are examined directly rather than the
		 * verdict alone: the violation is how far outside the reference
		 * triangle the inverse landed, the smallest one over the mesh is kept,
		 * and it is accepted when it is within the SAME tolerance
		 * `meq::GridSampler` uses -- `mfem::InverseElementTransformation`'s own
		 * `ip_tol`, through `meq::samplerInsideTolerance()`, which is the one
		 * expression this tree has for that question. M-165, M-221.
		 *
		 * **AND WHEN IT STILL FAILS THE MESSAGE CARRIES THE NUMBER**, because
		 * "no element contains it" and "every element missed it by 3e-07" send
		 * a reader to two different places.
		 */
		double const tolerance = samplerInsideTolerance();
		element = -1;
		int best = -1;
		double bestViolation = std::numeric_limits<double>::max();
		mfem::IntegrationPoint bestReference;

		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			thread_local mfem::IsoparametricTransformation scratch;
			mesh.GetElementTransformation( e, &scratch );

			// UNPROJECTED, because the violation below is read off the
			// reference coordinates. TransformBack()'s default solver,
			// NewtonElementProject, clamps the iterate into the element, so a
			// point outside the mesh comes back ON an element's boundary with a
			// violation of zero and is accepted -- the clamped-inverse failure
			// locateFieldPoint's declaration records. SolverContract's
			// outside-the-mesh refusals for setAxisFluxPoint() are the test.
			mfem::InverseElementTransformation inverse( &scratch );
			inverse.SetSolverType( mfem::InverseElementTransformation::Newton );
			inverse.SetPhysicalRelTol( inverseTransformTolerance() );

			mfem::IntegrationPoint reference;
			int const verdict = inverse.Transform( point, reference );
			if ( verdict == mfem::InverseElementTransformation::Inside )
			{
				best = e;
				bestViolation = 0.0;
				bestReference = reference;
				break;
			}

			// How far outside the reference triangle the inverse landed. Zero
			// on a face, positive outside, and the smallest over the mesh is
			// the element that owns a point sitting on a mesh line.
			double const xi = reference.x;
			double const eta = reference.y;
			double const violation = std::max( { -xi, -eta, xi + eta - 1.0, 0.0 } );
			if ( violation < bestViolation )
			{
				bestViolation = violation;
				best = e;
				bestReference = reference;
			}
		}

		if ( best >= 0 && bestViolation <= tolerance && potentialFes->GetFE( best ) )
		{
			reference = bestReference;
			element = best;
			return;
		}

		std::ostringstream message;
		message << "meq::GradShafranovSolver::locatePotentialPoint: no element "
		           "of the mesh contains ( " << radius << ", " << z << " ). A "
		           "prescribed point -- a limiter contact, or psi_ax's under "
		           "AxisConstraint::PrescribedPoint -- has to be a point of Omega: "
		           "check it against the mesh's own extent rather than against "
		           "the machine's.";
		if ( best >= 0 )
			message << " The closest element is " << best
			        << ", whose inverse puts the point " << bestViolation
			        << " outside the reference triangle against a tolerance of "
			        << tolerance << " -- so this is the point being genuinely "
			        "outside the mesh rather than an inversion stopping short.";
		throw std::runtime_error( message.str() );
	}

	void GradShafranovSolver::setTransmissionQuadratureOrder( int order )
	{
		if ( order < 0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setTransmissionQuadratureOrder: the "
				"rule order must not be negative" );

		transmissionQuadratureOrder = order;
	}

	/*
	 * THE ROWS OF T: THE TRANSMISSION CONDITION, TESTED AGAINST EACH MODE.
	 *
	 * This is the Neumann half of the coupling and the one piece of it that is
	 * genuinely new code. Its MFEM half is not: the sweep of
	 * Gamma is mfem::ExtensionBoundaryQuadrature(), which was written for this and
	 * merged upstream. What is here is the contraction.
	 *
	 * WHAT THE QUADRATURE HANDS BACK, AND THE TWO THINGS IN IT THAT ARE EASY TO
	 * GET WRONG.
	 *
	 *   pt.y       the point ON GAMMA -- the foot a( x ), not the face point x.
	 *   pt.nu      the OUTWARD unit normal of Gamma, oriented by the PATHS rather
	 *              than by the face. Those differ wherever Gamma and Gamma_h are
	 *              not parallel, which is everywhere that matters.
	 *   pt.weight  SIGNED, and the sign is the point. A staircase Gamma_h has
	 *              faces whose foot map reverses along Gamma; summing the weights
	 *              integrates over Gamma, while summing their absolute values
	 *              integrates the length the map traverses, which is larger and is
	 *              a different quantity. Writing std::abs here would silently
	 *              reintroduce exactly the defect the signed weight exists to fix.
	 *
	 * A degenerate face -- one whose image on Gamma is a single point -- is skipped
	 * by the routine rather than refused, so visit() is simply not called there.
	 * That is correct: it covers none of Gamma and its neighbours cover Gamma
	 * between them.
	 *
	 * THE MEASURE IS PLAIN dGamma AND THE 1/R IS ALREADY IN q. The exterior block
	 * is diagonal in the weight dGamma/R -- docs/free_boundary.rst, *The
	 * exterior on a semicircle*, and it is what makes the whole method cheap --
	 * so the interior term must be tested in the same weight. It is, without
	 * dividing by anything: the condition matches ( 1/R ) dpsi/dnu across
	 * Gamma, and MEQ's q IS ( 1/R ) grad_bar( psi ), so q.nu tested in the
	 * plain measure already carries the radius the exterior side carries in its
	 * weight. Dividing by pt.y( 0 ) here would do it twice. The header says
	 * this at more length; it is repeated because the wrong version converges.
	 *
	 * AND IT IS LINEAR IN q, WHICH IS WHY A ROW EXISTS AT ALL. E_h is a linear
	 * operator on the flux dofs and nu, C_m and the measure are geometry, so the
	 * integral is a fixed covector applied to the flux block. It is built by
	 * pushing each flux basis function through the extension in turn, which is
	 * what the inner loop over element dofs is.
	 */

	void GradShafranovSolver::exteriorTransmissionResidual(
		ExteriorDtN const &exterior, mfem::Vector &out ) const
	{
		if ( !transferPath )
			throw std::logic_error(
				"meq::GradShafranovSolver::exteriorTransmissionResidual: there is "
				"no Gamma_h on the fitted path, and so no transmission condition "
				"whose residual could be measured" );
		if ( exteriorCoefficientValues.empty() )
			throw std::logic_error(
				"meq::GradShafranovSolver::exteriorTransmissionResidual: no "
				"exterior coefficients -- setExteriorCoupling() was not called, "
				"or solve() has not run since it was" );
		if ( static_cast<int>( exteriorCoefficientValues.size() )
		     != exterior.modeCount() )
			throw std::logic_error(
				"meq::GradShafranovSolver::exteriorTransmissionResidual: the DtN "
				"given has a different mode count from the one the solve was "
				"coupled to" );

		mfem::Mesh &mesh = *traceFes->GetMesh();
		out.SetSize( mesh.GetNE() );
		out = 0.0;

		int const modes = exterior.modeCount();
		int const dim = mesh.Dimension();
		mfem::Array<int> vdofs;

		// THE RAW BLOCK HOLDS -q, AND flux() UNDOES THAT. Reading the solution
		// vector directly here would give the mismatch with its sign reversed --
		// which squares to the same number and would hide the error rather than
		// reveal it, so the corrected field is what is read.
		mfem::GridFunction const &q = flux();

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			int const attribute = mesh.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarker.Size()
			     || !gammaHMarker[ attribute - 1 ] )
				continue;

			// The caller-allocated variants throughout, per CLAUDE.md: both
			// GetBdrFaceTransformations( int ) and GetElementTransformation( int )
			// hand out the Mesh's own shared scratch.
			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			mesh.GetBdrFaceTransformations( be, faceScratch, faceElem1, faceElem2 );
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				continue;

			int const element = faceScratch.Elem1No;
			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			if ( !fluxFe )
				continue;

			fluxFes->GetElementVDofs( element, vdofs );
			int const dof = fluxFe->GetDof();

			// A SECOND element transformation, and it must not be the mesh's:
			// TransformBack runs a Newton solve that moves the transformation's
			// own integration point while the sweep is reading faceScratch.Elem1.
			thread_local mfem::IsoparametricTransformation elementScratch;
			mesh.GetElementTransformation( element, &elementScratch );
			mfem::ElementExtension extender;
			extender.SetElement( elementScratch );

			mfem::IntegrationRule const &faceRule =
				mfem::IntRules.Get( faceScratch.GetGeometryType(),
				                    transmissionQuadratureOrder );

			mfem::Vector shape( dof );
			double accumulated = 0.0;
			bool reached = true;

			mfem::ExtensionBoundaryQuadrature( faceScratch, *transferPath, faceRule,
				[ & ]( mfem::ExtensionBoundaryPoint const &pt )
			{
				if ( !reached )
					return;

				mfem::IntegrationPoint eip;
				if ( !extender.TransformBack( pt.y, eip ) )
				{
					reached = false;
					return;
				}

				fluxFe->CalcShape( eip, shape );

				// q.nu at the foot on Gamma, from the element's own polynomial
				// read outside it. Same vdof ordering as the row assembly:
				// byNODES, so component d of basis j is vdof dof*d + j.
				double interiorNormal = 0.0;
				for ( int d = 0; d < dim; ++d )
				{
					double component = 0.0;
					for ( int j = 0; j < dof; ++j )
						component += q( vdofs[ dof*d + j ] )*shape( j );
					interiorNormal += component*pt.nu( d );
				}

				// AND CS-3's CONDUCTORS ARE PART OF THE INTERIOR FIELD, so
				// eta_6 must see them for the same reason the line below adds
				// FB-7's to the exterior: without it a perfectly matched
				// boundary is reported as mismatched by exactly the subtracted
				// conductors' own flux, and the adaptive loop MARKS ON IT --
				// refining Gamma_h to chase an error that is not there.
				interiorNormal +=
					conductorFieldNormalFlux( pt.y( 0 ), pt.y( 1 ),
					                          pt.nu( 0 ), pt.nu( 1 ) );

				// The exterior's own normal derivative from the converged
				// coefficients, divided by R because MEQ's q IS ( 1/R ) grad psi
				// while symbol() is d psi/d rho. Getting that factor wrong is the
				// same mistake the transmission row's missing 1/R would have been,
				// from the other side.
				double const radius = pt.y( 0 );
				double exteriorNormal = 0.0;
				for ( int m = 0; m < modes; ++m )
				{
					int const n = ExteriorDtN::firstMode() + m;
					exteriorNormal +=
						exteriorCoefficientValues[ static_cast<std::size_t>( m ) ]
						*exterior.symbol( n )
						*exterior.basis( n, pt.y( 0 ), pt.y( 1 ) );
				}
				if ( radius > 0.0 )
					exteriorNormal /= radius;

				// AND FB-7's CONDUCTORS ARE PART OF THE EXTERIOR FIELD, so eta_6
				// must see them or it would report a perfectly matched boundary
				// as mismatched by exactly the conductor's own flux -- and
				// mark on it.
				exteriorNormal += conductorNormalFlux( pt.y( 0 ), pt.y( 1 ),
				                                       pt.nu( 0 ), pt.nu( 1 ) );

				// pt.weight is SIGNED, and a squared quantity integrated against
				// a signed weight is not a norm. std::abs is what makes this one:
				// the sign records a folded sweep, which is a property of the
				// path family rather than of the error being measured.
				double const d = interiorNormal - exteriorNormal;
				accumulated += std::abs( pt.weight )*d*d;
			}, extensionFdStep() );

			if ( !reached )
				throw std::runtime_error(
					"meq::GradShafranovSolver::exteriorTransmissionResidual: the "
					"extension of an element of Gamma_h did not reach its foot on "
					"Gamma -- assumption P.1 giving way" );

			// h_e, the scaling eta_3 uses for a flux jump, so that this term is
			// commensurate with the others under one Doerfler threshold.
			out( element ) += mesh.GetElementSize( element )*accumulated;
		}
	}

	void GradShafranovSolver::conductorMomentsOnGamma(
		ExteriorDtN const &exterior, std::vector< double > &outside,
		std::vector< double > &inside ) const
	{
		outside.assign( static_cast< std::size_t >( exterior.modeCount() ), 0.0 );
		inside.assign( static_cast< std::size_t >( exterior.modeCount() ), 0.0 );
		if ( !transferPath )
			return;
		if ( !exteriorConductorSet && !conductorFieldSet )
			return;

		/*
		 * THE NEUMANN HALF OF FB-7: int_Gamma ( q_coil . nu ) C_m dGamma.
		 *
		 * Swept with the SAME quadrature as exteriorTransmissionRows(), which is
		 * what makes the two comparable term by term -- a moment taken on a
		 * different rule would leave an O( h ) mismatch against the row it is
		 * subtracted from, and this file already records what an under-resolved
		 * sweep of Gamma costs.
		 *
		 * NO 1/R IN THE MEASURE, for the reason the rows carry: the exterior
		 * block is diagonal in the weight dGamma/R, and MEQ's q IS
		 * ( 1/R ) grad_bar( psi ), so q . nu tested in the plain measure already
		 * carries the radius. Writing dGamma/R would divide by it twice.
		 *
		 * AND pt.weight IS SIGNED AND USED AS IT STANDS, exactly as the rows use
		 * it: the sign records a folded sweep, and this term is contracted
		 * against the same rows rather than squared.
		 */
		mfem::Mesh &mesh = *traceFes->GetMesh();
		int const modes = exterior.modeCount();

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			int const attribute = mesh.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarker.Size()
			     || !gammaHMarker[ attribute - 1 ] )
				continue;

			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			mesh.GetBdrFaceTransformations( be, faceScratch, faceElem1, faceElem2 );
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				continue;

			mfem::IntegrationRule const &faceRule =
				mfem::IntRules.Get( faceScratch.GetGeometryType(),
				                    transmissionQuadratureOrder );

			mfem::ExtensionBoundaryQuadrature( faceScratch, *transferPath, faceRule,
				[ & ]( mfem::ExtensionBoundaryPoint const &pt )
			{
				double const beyond =
					conductorNormalFlux( pt.y( 0 ), pt.y( 1 ),
					                     pt.nu( 0 ), pt.nu( 1 ) );
				// CS-3's HALF, and it is the SAME INTEGRAL over the SAME points
				// with a different field in it -- which is what makes one sweep
				// the right shape rather than a saving.
				double const within =
					conductorFieldNormalFlux( pt.y( 0 ), pt.y( 1 ),
					                          pt.nu( 0 ), pt.nu( 1 ) );
				if ( beyond == 0.0 && within == 0.0 )
					return;

				for ( int m = 0; m < modes; ++m )
				{
					int const n = ExteriorDtN::firstMode() + m;
					double const weighted =
						pt.weight*exterior.basis( n, pt.y( 0 ), pt.y( 1 ) );
					outside[ static_cast< std::size_t >( m ) ] += weighted*beyond;
					inside[ static_cast< std::size_t >( m ) ] += weighted*within;
				}
			}, extensionFdStep() );
		}
	}

	std::vector<mfem::Vector>
		GradShafranovSolver::exteriorTransmissionRows( ExteriorDtN const &exterior,
		                                              std::vector<int> *support ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		/*
		 * THE TRANSMISSION SLICE, AND IT IS A SLICE OF THE LINE ABOVE RATHER
		 * THAN A LEG OF ITS OWN.
		 *
		 * `border assembly` is every column of the bordered Jacobian; this is
		 * the part of it that sweeps Gamma for the exterior modes, which is
		 * what threading the sweep has to be sized against: about 1% of a
		 * DIII-D run at 1.00 cores, which is why it is not threaded.
		 * Without it the sweep can only be sized against its parent, which is
		 * an upper bound and not the thing.
		 *
		 * meq::Estimator ALSO reaches the transmission condition, through
		 * exteriorTransmissionResidual() on the adaptive path, and that call is
		 * deliberately NOT in this slice: it has a different parent, and a
		 * sub-slice that is a subset of its leg on one path and not on another
		 * cannot be read as a share of anything.
		 */
		LegTimer const slice( profile.transmissionSeconds, profile.transmissionCpuSeconds, profile.transmissionCalls );
		if ( !transferPath )
			throw std::logic_error(
				"meq::GradShafranovSolver::exteriorTransmissionRows: there is no "
				"Gamma_h on the fitted path -- there is no band between Gamma_h "
				"and Gamma for the extension to cross, and so no transmission "
				"condition to impose" );

		int const modes = exterior.modeCount();
		int const fluxSize = fluxFes->GetVSize();

		std::vector<mfem::Vector> rows;
		rows.reserve( static_cast<std::size_t>( modes ) );
		for ( int i = 0; i < modes; ++i )
		{
			rows.emplace_back( solution.Size() );
			rows.back() = 0.0;
		}

		mfem::Mesh &mesh = *traceFes->GetMesh();
		mfem::Array<int> vdofs;

		/*
		 * THE SUPPORT, RECORDED BY THE SCATTER THAT WRITES IT.
		 *
		 * Every mode is built in THIS sweep over THESE faces -- the mode loop is
		 * innermost, inside the quadrature callback -- so all N rows are written
		 * on one index set and one list serves them all. It is collected here
		 * rather than recovered afterwards by scanning for non-zeros, because a
		 * scan cannot tell a support list that is wrong from one that is right:
		 * it would agree with whatever the rows happen to hold. The check at the
		 * end of this function is what compares the two.
		 */
		std::vector<int> written;

		for ( int be = 0; be < mesh.GetNBE(); ++be )
		{
			int const attribute = mesh.GetBdrAttribute( be );
			if ( attribute < 1 || attribute > gammaHMarker.Size()
			     || !gammaHMarker[ attribute - 1 ] )
				continue;

			/*
			 * The caller-allocated variants throughout, per CLAUDE.md: both
			 * GetBdrFaceTransformations( int ) and GetElementTransformation( int )
			 * hand out the Mesh's own shared scratch, and this loop is exactly the
			 * shape that would be threaded one day. The face transformation has to
			 * outlive the sweep, since ExtensionBoundaryQuadrature reads it at
			 * every quadrature point.
			 */
			thread_local mfem::FaceElementTransformations faceScratch;
			thread_local mfem::IsoparametricTransformation faceElem1;
			thread_local mfem::IsoparametricTransformation faceElem2;
			mesh.GetBdrFaceTransformations( be, faceScratch, faceElem1, faceElem2 );
			if ( faceScratch.GetGeometryType() == mfem::Geometry::INVALID )
				continue;

			int const element = faceScratch.Elem1No;
			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			if ( !fluxFe )
				continue;

			fluxFes->GetElementVDofs( element, vdofs );
			int const dof = fluxFe->GetDof();
			int const dim = mesh.Dimension();

			// Exactly the indices the scatter below can reach, taken from the
			// same `vdofs` in the same ordering. Recorded once per face rather
			// than once per quadrature point; duplicates across faces are
			// removed after the sweep.
			for ( int d = 0; d < dim; ++d )
				for ( int j = 0; j < dof; ++j )
					written.push_back( vdofs[ dof*d + j ] );

			/*
			 * A SECOND element transformation, and it must not be the mesh's:
			 * ElementExtension::TransformBack runs a Newton solve that moves the
			 * transformation's own integration point, and faceScratch.Elem1 is
			 * being used by the sweep at the same time. Two separate objects is
			 * the whole fix.
			 */
			thread_local mfem::IsoparametricTransformation elementScratch;
			mesh.GetElementTransformation( element, &elementScratch );
			mfem::ElementExtension extender;
			extender.SetElement( elementScratch );

			mfem::IntegrationRule const &faceRule =
				mfem::IntRules.Get( faceScratch.GetGeometryType(),
				                    transmissionQuadratureOrder );

			/*
			 * A SCALAR shape vector, not a DenseMatrix, because the flux space is
			 * an L2_FECollection with vdim 2 rather than a vector FE: GetFE()
			 * returns the scalar element and CalcVShape() would refuse it. The
			 * ordering is byNODES, so component d of basis function j is vdof
			 * dof*d + j -- and getting THAT wrong swaps the radial and vertical
			 * components of the normal trace, which is a rotation of the field
			 * and converges to a plausible wrong answer.
			 */
			mfem::Vector shape( dof );
			bool reached = true;

			mfem::ExtensionBoundaryQuadrature( faceScratch, *transferPath, faceRule,
				[ & ]( mfem::ExtensionBoundaryPoint const &pt )
			{
				if ( !reached )
					return;

				// E_h evaluated at the foot: the element's own polynomial, read
				// outside it. mfem::ElementExtension is what does not clamp the
				// reference point back into the element -- an ordinary
				// TransformBack does, and a clamped point turns the extension
				// into a constant without saying so.
				mfem::IntegrationPoint eip;
				if ( !extender.TransformBack( pt.y, eip ) )
				{
					reached = false;
					return;
				}

				fluxFe->CalcShape( eip, shape );

				for ( int m = 0; m < modes; ++m )
				{
					int const n = ExteriorDtN::firstMode() + m;
					double const mode =
						exterior.basis( n, pt.y( 0 ), pt.y( 1 ) );

					// pt.weight is SIGNED and is used as it stands. The minus
					// undoes DarcyForm's convention: the flux block holds -q, so
					// the row that multiplies it must carry the sign that turns
					// it back into q. See the file comment.
					double const factor = -pt.weight*mode;
					mfem::Vector &row = rows[ static_cast<std::size_t>( m ) ];

					for ( int d = 0; d < dim; ++d )
					{
						double const weighted = factor*pt.nu( d );
						for ( int j = 0; j < dof; ++j )
							row( vdofs[ dof*d + j ] ) += weighted*shape( j );
					}
				}
			}, extensionFdStep() );

			if ( !reached )
				throw std::runtime_error(
					"meq::GradShafranovSolver::exteriorTransmissionRows: the "
					"extension of an element of Gamma_h did not reach its foot on "
					"Gamma -- the inverse element map failed to converge. That is "
					"assumption P.1 giving way: dist( Gamma_h, Gamma ) has grown "
					"large against the local mesh size. meq::AdaptiveDomain is "
					"what keeps it bounded through refinement" );
		}

		std::sort( written.begin(), written.end() );
		written.erase( std::unique( written.begin(), written.end() ),
		               written.end() );

		// Sanity: a row must live on the flux block alone. Anything outside it is
		// an indexing error, and a silent one -- the bordered solve would simply
		// couple the exterior to a potential or trace dof and converge to
		// something.
		for ( auto const &row : rows )
			for ( int i = fluxSize; i < row.Size(); ++i )
				if ( row( i ) != 0.0 )
					throw std::logic_error(
						"meq::GradShafranovSolver::exteriorTransmissionRows: a "
						"transmission row has an entry outside the flux block" );

		/*
		 * AND THE STRONGER FORM OF THE SAME CHECK, WHICH IS WHAT LETS THE ROWS
		 * BE COMPRESSED AT ALL.
		 *
		 * The block check above says the rows are clean outside the flux space.
		 * meq::CompressedRows needs more than that: it needs the RECORDED
		 * support to cover every non-zero, because it sums the terms on the
		 * support and nothing else. A support that has fallen out of step with
		 * the scatter -- a changed vdof ordering, a face reached by a route that
		 * does not record it -- drops real terms from every dot product, and a
		 * border row wrong in magnitude does not diverge: the bordered Newton
		 * converges to a different equilibrium. So it is checked, once per
		 * sweep, against the rows it claims to describe.
		 */
		for ( std::size_t m = 0; m < rows.size(); ++m )
		{
			int const stray = firstNonzeroOutside( rows[ m ], written );
			if ( stray >= 0 )
				throw std::logic_error(
					"meq::GradShafranovSolver::exteriorTransmissionRows: a "
					"transmission row is non-zero at an index its recorded "
					"support does not list -- the support and the scatter have "
					"fallen out of step, and a compressed contraction against "
					"this row would silently drop terms" );
		}

		if ( support )
			*support = written;

		return rows;
	}

	void GradShafranovSolver::setNewtonControl( double relativeToleranceIn,
	                                            double absoluteToleranceIn,
	                                            int maxIterationsIn )
	{
		newtonRelativeTolerance = relativeToleranceIn;
		newtonAbsoluteTolerance = absoluteToleranceIn;
		newtonMaxIterations = maxIterationsIn;
	}

	bool GradShafranovSolver::isNonlinear() const
	{
		return nonlinearSource != nullptr;
	}

	bool GradShafranovSolver::usesNonlinearForms() const
	{
		// Every globalisation, the Picard ones included: they iterate the
		// classical map as a correction on the same NPC residual Newton drives,
		// which is what puts their fixed point where Newton's root is. See
		// solveByPicard().
		return nonlinearSource != nullptr;
	}

	void GradShafranovSolver::buildForms()
	{
		if ( built )
			return;
		if ( !linearSource && !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver: no source has been set" );

		darcy = std::make_unique<mfem::DarcyForm>( fluxFes.get(), potentialFes.get() );
		fluxMassRadius = std::make_unique<mfem::GridFunctionCoefficient>(
			&coordinates->field(), 1 );

		// ( R q, v ). DarcyForm's flux mass form holds the INVERSE of the diffusion
		// coefficient -- convdiff puts 1/k there -- and the coefficient here is
		// 1/R, so this is R. Measured rather than assumed: putting 1/R here instead
		// still converges, to a different function, with the L2 error against the
		// exact Solov'ev solution flat at 1.9e-2 through four refinements.
		//
		// A Delta THAT READS psi puts no DOMAIN integrator on the flux mass
		// form: DarcyForm::Reconstruct() refuses a flux law beside one. The form
		// is asked for only where something goes on it -- the linear mass off
		// that branch, the extension's face integrator on either -- so a flux
		// law away from the extension builds exactly what it always did.
		bool const fluxLaw = anisotropyIsAFluxLaw();
		bool const readsPsi = anisotropyValue != nullptr
		                      && anisotropyValue->argument() != Anisotropy::Argument::Position;
		bool const readsTheSolution = anisotropyReadsTheSolution();
		mfem::BilinearForm *fluxMass = fluxLaw && transferPath == nullptr
		                               ? nullptr : darcy->GetFluxMassForm();
		//
		// R AS A FIELD AND NOT AS A FUNCTION OF THE POINT, on every arm, so a
		// host run and a device run assemble the same thing: upstream's
		// batched element mass evaluates a GridFunctionCoefficient on the
		// device and a FunctionCoefficient per point on the host.
		//
		// UNDER AN ANISOTROPY THE WEIGHT IS R/( 1 - Delta ), the inverse of the
		// anisotropic diffusion coefficient ( 1 - Delta )/R, and q becomes
		// ( 1 - Delta )/R grad psi. setAnisotropy() lists what it is refused
		// beside, and why.
		mfem::Coefficient *fluxMassWeight = fluxMassRadius.get();
		if ( anisotropyValue != nullptr )
		{
			char const *const refusal = "meq::GradShafranovSolver: an anisotropy (setAnisotropy) ";
			// Beside either, Delta must vanish on the boundary: both read q on
			// Gamma_h as grad psi/R, which it is only there. A position Delta is
			// checked here; one that reads psi on the solved psi, by solve().
			if ( ( transferPath != nullptr || exteriorCoupling != nullptr ) && !readsTheSolution )
				checkAnisotropyVanishesOnTheBoundary( nullptr );
			if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
				throw std::logic_error( std::string( refusal ) + "under an mfem::Device is not built: its weight is a host coefficient, and the device assembles R as a field" );

			if ( !readsTheSolution )
				checkAnisotropyIsElliptic( nullptr );

			Anisotropy const *const delta = anisotropyValue;
			if ( !fluxLaw )
			{
				anisotropicWeight = std::make_unique<mfem::FunctionCoefficient>(
					[ delta ]( mfem::Vector const &x )
					{
						return 1.0/( 1.0 - delta->delta( x( 0 ), x( 1 ), 0.0 ) );
					} );
				anisotropicFluxMass = std::make_unique<mfem::ProductCoefficient>(
					*fluxMassRadius, *anisotropicWeight );
				fluxMassWeight = anisotropicFluxMass.get();
			}
			else
			{
				// AN-2a and AN-3b. Each refusal is a path this law has not been
				// measured on, or one that cannot carry it; setAnisotropy() says
				// which.
				if ( linearSource != nullptr )
					throw std::logic_error( std::string( refusal ) + "on a flux law -- one that reads psi or B, or any beside setConductorField() -- beside setSource( mfem::Coefficient & ) is not built: that source takes the linear path, and the flux law is non-linear. Pose the source as a meq::Source with dFdPsi = 0" );
				bool const normalised
					= anisotropyValue->argument() == Anisotropy::Argument::NormalisedFlux;
				if ( readsPsi && !normalised && normalisedSource != nullptr )
					throw std::logic_error( std::string( refusal ) + "that reads the physical psi beside setSource( NormalisedSource &, double ) is not built: it is not measured. A Delta in the labels is Argument::NormalisedFlux (ANISOTROPY-PLAN.md AN-2b)" );
				if ( normalised && normalisedSource == nullptr )
					throw std::logic_error( std::string( refusal ) + "that reads Psi needs setSource( NormalisedSource &, double ): without it there are no labels to normalise by" );
				if ( conductorFieldSet != nullptr )
					buildAnisotropicConductorTable();
				anisotropicFlux = std::make_unique<AnisotropicFluxLaw>( *this );
				darcy->GetBlockNonlinearForm()->AddDomainIntegrator(
					new mfem::MixedConductionNLFIntegrator( *anisotropicFlux ) );
			}
		}
		if ( !fluxLaw )
		{
			auto *fluxMassTerm = new mfem::VectorMassIntegrator( *fluxMassWeight );
			fluxMass->AddDomainIntegrator( fluxMassTerm );
			fluxMassIntegrator = fluxMassTerm;
		}

		if ( transferPath )
		{
			// < L_e( q_h ), v.n > on Gamma_h: the solution-dependent half of the
			// transferred datum, which is the whole of it for a homogeneous g.
			// Two arguments here were measured rather than argued.
			//
			// The coefficient is radius, the same R the flux mass form carries.
			// HDGExtensionIntegrator documents C as "the same coefficient the
			// flux mass form carries", and CLAUDE.md's mapping table says the
			// same thing from MEQ's side, but it was checked: with 1/R here the
			// error is flat under refinement, exactly as it is when the flux mass
			// form itself is given 1/R.
			//
			// The sign is +1, HDGExtensionIntegrator's own default, and it is the
			// default for the same reason it is right here: DarcyForm's flux block
			// holds -q, which is precisely the u = -K grad p of the Darcy problem
			// the extension was written for, so MEQ's convention and the
			// integrator's coincide. Measured: with -1 the rates collapse. See
			// tests/convergence/ExtensionConvergence.cpp for the numbers.
			auto *extension = new mfem::HDGExtensionIntegrator(
				*transferPath, radiusCoefficient, +1.0, extensionLineOrder );
			// THE OUTER RULE, which is the inexact one. See
			// setExtensionQuadratureOrder(); negative leaves MFEM's own default,
			// which is 2k -- the SAME value VectorBoundaryFluxLFIntegrator uses
			// for the data half, and deliberately so -- hence the two halves
			// share a rule on that path as well, and every solve written before
			// this existed is bit-unchanged.
			if ( extensionFaceOrder >= 0 )
				extension->SetIntRule( &mfem::IntRules.Get(
					mfem::Geometry::SEGMENT, extensionFaceOrder ) );
			fluxMass->AddBdrFaceIntegrator( extension, gammaHMarker );
		}

		// < tau( psi_h - psihat_h ), w > on every face of every element, interior
		// and boundary alike. The coefficient handed to HDGDiffusionIntegrator is
		// dead weight once SetStabilization() is called -- the hook replaces the
		// built-in expression entirely, and neither MEQ stabilisation reads the
		// s_diff it is folded into. (R is the INVERSE of the diffusion
		// coefficient, so it is not even the coefficient the integrator
		// documents.) tau is constant or tau0/max( R, R_f ) as setTauScaling()
		// chose; both are state independent, and both describe themselves
		// through GetRule(), so upstream's batched face routes evaluate tau in
		// a kernel and never read the coefficient at all.
		mfem::HDGStabilization const &stab =
			tauScalingChoice == TauScaling::Diffusion
				? static_cast<mfem::HDGStabilization const &>( scaledStabilization )
				: static_cast<mfem::HDGStabilization const &>( stabilization );
		auto *interior = new mfem::HDGDiffusionIntegrator( radiusCoefficient, stabilization.tau() );
		auto *boundary = new mfem::HDGDiffusionIntegrator( radiusCoefficient, stabilization.tau() );
		mfem::HDGStabilization const *chosen = &stab;
		if ( stabilisationFollowsAnisotropy )
		{
			if ( anisotropyValue == nullptr
			     || anisotropyValue->argument() != Anisotropy::Argument::Position
			     || fieldAnisotropyValue != nullptr )
				throw std::logic_error( "meq::GradShafranovSolver: setStabilisationFollowsAnisotropy() needs a position anisotropy (setAnisotropy with a meq::PositionAnisotropy)" );
			anisotropicStabilization = std::make_unique<AnisotropicStabilization>( stab, *anisotropyValue );
			chosen = anisotropicStabilization.get();
		}
		ReactionFollowingStabilization *following = nullptr;
		// A linear source has no reaction, so the margin would do nothing:
		// refused rather than accepted and ignored.
		if ( reactionTheta > 0.0 && !usesNonlinearForms() )
			throw std::logic_error( "meq::GradShafranovSolver: setTauFollowsReaction() needs a "
				"non-linear source; a linear one has no reaction for tau to follow" );
		if ( reactionTheta > 0.0 )
		{
			if ( stabilisationFollowsAnisotropy )
				throw std::logic_error( "meq::GradShafranovSolver: setTauFollowsReaction() beside setStabilisationFollowsAnisotropy() is not built" );
			// |K|/|dK| per element, from its vertices: the shoelace area over
			// the vertex loop's perimeter.
			mfem::Mesh &mesh = *potentialFes->GetMesh();
			std::vector<double> size( static_cast<std::size_t>( mesh.GetNE() ) );
			mfem::Array<int> vertices;
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				mesh.GetElementVertices( e, vertices );
				double area = 0.0, perimeter = 0.0;
				for ( int a = 0; a < vertices.Size(); ++a )
				{
					mfem::real_t const *p = mesh.GetVertex( vertices[ a ] );
					mfem::real_t const *q = mesh.GetVertex( vertices[ ( a + 1 )%vertices.Size() ] );
					area += p[ 0 ]*q[ 1 ] - q[ 0 ]*p[ 1 ];
					perimeter += std::hypot( q[ 0 ] - p[ 0 ], q[ 1 ] - p[ 1 ] );
				}
				size[ static_cast<std::size_t>( e ) ] = 0.5*std::abs( area )/perimeter;
			}
			auto made = std::make_unique<ReactionFollowingStabilization>(
				*chosen, reactionTheta, potentialFes->GetMaxElementOrder(), std::move( size ) );
			following = made.get();
			reactionStabilization = std::move( made );
			chosen = following;
		}
		interior->SetStabilization( *chosen );
		boundary->SetStabilization( *chosen );
		interiorFaceIntegrator = interior;

		if ( usesNonlinearForms() )
		{
			// THE WHOLE POTENTIAL BLOCK GOES ON THE NON-LINEAR FORM, not just the
			// source. This is not tidiness, it is what DarcyHybridization requires,
			// and it is the one structural decision in this file that is not
			// obvious from the weak form.
			//
			// The two forms cannot be mixed. Leaving the HDG face stabilisation on
			// the linear potential mass form while the source sits on the
			// non-linear one is refused outright -- MFEM aborts in
			// SetPotMassNonlinearIntegrator() with "Non-linear mass cannot work
			// with a linear constraint", because M_p's face integrators become the
			// hybridization's linear potential constraint. Measured, not reasoned.
			//
			// A domain integrator left on M_p would be worse, because it would not
			// abort: LocalNLOperator::AddMultDE() reads
			//
			//     if ( m_nlfi_p ) { ... }  else if ( !D_empty ) { ... linear D ... }
			//
			// and ConstructGrad() has the same shape, so with a non-linear
			// potential mass present the assembled linear D is simply not visited.
			// miniapps/hdg/convdiff.cpp puts every potential term -- domain terms,
			// face stabilisation, convection -- on whichever of the two forms is in
			// use, and so does this.
			mfem::NonlinearForm *potentialMass = darcy->GetPotentialMassNonlinearForm();
			auto *sourceTerm =
				new SourceIntegrator( *nonlinearSource, sourceQuadratureExtra );

			// XP-1's element-level plasma test. The mask is a member of this
			// solver and the integrator borrows it, so a refresh inside the
			// Newton loop is seen without re-building any form -- which matters,
			// because the support moves with the iterate and re-preparing per
			// residual is exactly what the exterior-datum load already costs.
			// Handed unconditionally: an unfilled component is the constant
			// true, so a solve that never asks for one is bit-unchanged.
			sourceTerm->setPlasmaComponent( &plasmaComponentMask );
			// CS-2: the source and its Jacobian must
			// see psi_c + psi_p rather than the solved remainder. Null unless
			// the split is in use, and null shifts by exactly zero.
			sourceTerm->setConductorField( conductorFieldSet );
			/*
			 * THE EXPLICIT INTEGRATION RULE, WHERE ONE RULE SERVES THE MESH.
			 *
			 * This is what upstream's CanBatchNonlinearResidual() requires and
			 * the ONLY condition of its list that MEQ was failing -- measured
			 * on machine-f-diiid, limiter-halfdisc and fixed-f-diiid, all three
			 * reporting "explicit source rule NO" and the predicate NO with it.
			 *
			 * COMPUTED PER ELEMENT AND COMPARED, NOT ASSUMED. The order is
			 * `2k + tr.OrderW() + extra`; OrderW() is 0 on a straight-sided
			 * mesh and need not be on a curved one, and a mixed mesh has more
			 * than one geometry. Either disagreement leaves the rule unset, and
			 * SourceIntegrator::rule() then decides per element exactly as
			 * before -- so this can only ever ADD the batched route, never
			 * change a quadrature. Where it is set it is the same
			 * IntRules.Get() that rule() would have returned, so the answer is
			 * bit-identical by construction rather than by measurement.
			 */
			if ( potentialFes != nullptr && potentialFes->GetNE() > 0 )
			{
				mfem::Mesh &ruleMesh = *potentialFes->GetMesh();
				mfem::FiniteElement const *firstEl = potentialFes->GetFE( 0 );
				mfem::Geometry::Type const geometry = firstEl->GetGeomType();
				int uniformOrder = -1;
				bool uniform = true;

				for ( int e = 0; e < potentialFes->GetNE() && uniform; ++e )
				{
					mfem::FiniteElement const *el = potentialFes->GetFE( e );
					if ( el == nullptr || el->GetGeomType() != geometry )
					{
						uniform = false;
						break;
					}
					mfem::IsoparametricTransformation ruleTransformation;
					ruleMesh.GetElementTransformation( e, &ruleTransformation );
					int const order = 2*el->GetOrder()
					                  + ruleTransformation.OrderW()
					                  + sourceQuadratureExtra;
					if ( e == 0 )
						uniformOrder = order;
					else if ( order != uniformOrder )
						uniform = false;
				}

				if ( uniform )
					sourceTerm->SetIntRule(
						&mfem::IntRules.Get( geometry, uniformOrder ) );
			}

			// Borrowed for conductorPsiAtQuadrature(), which is the five
			// plasma-current assemblies reading the same cache rather than
			// building a second one on the same points.
			sourceIntegrator = sourceTerm;
			if ( following )
			{
				following->setSource( sourceTerm );
				following->buildFaceCache( *potentialFes, *traceFes, fittedMarker, conductorFieldSet );
			}
			// AND THE CACHE HERE RATHER THAN IN prepare(), because this is
			// where the integrator exists -- it is a local, owned by the form
			// it is handed to. Empty and free unless the split is in use.
			//
			// AND A CACHE LOADED FROM A FILE IS CONSUMED HERE, which is the
			// only place it can be: adoptConductorCache() is called BEFORE the
			// first solve -- that is the whole point of it -- and the
			// integrator does not exist until this line. A cache whose offsets
			// disagree with the rule this space would use is declined by
			// SourceIntegrator::adoptConductorCache() and the ordinary build
			// runs, so a stale file costs a rebuild rather than an answer.
			if ( potentialFes )
			{
				bool adopted = false;
				if ( !pendingConductorCache.quadraturePsi.empty()
				     && pendingConductorCacheStillApplies() )
					adopted = sourceTerm->adoptConductorCache(
						*potentialFes, pendingConductorCache.quadraturePsi,
						pendingConductorCache.quadratureOffset );

				if ( !adopted )
					sourceTerm->buildConductorCache( *potentialFes );

				conductorCacheAdopted = adopted;
			}

			// THE SAME BORROWING, AND FOR THE SAME REASON. The bordered solve
			// flips this between its Picard phase and its Newton phase without
			// rebuilding anything -- which it could not do if the choice were a
			// value on the integrator, because reaching the integrator means
			// rebuilding the form that owns it and buildForms() replaces the
			// DarcyForm the live DarcyNPCOperator is built on.
			sourceTerm->setFieldLinearisation( &fieldLinearisationChoice );
			sourceTerm->setLinearisationChoice( &linearisationChoiceValue );
			// And the cut rule at the plasma edge, borrowed for the same
			// reason: setCutPlasmaEdge() may switch it between evaluations.
			sourceTerm->setCutPlasmaEdge( &cutPlasmaEdgeChoice );
			sourceTerm->setXPointSplit( &xPointSplitValue );
			if ( cutPlasmaEdgeChoice.enabled )
			{
				checkCutPlasmaEdge();
				sourceTerm->buildCutTables( *potentialFes );
			}
			potentialMass->AddDomainIntegrator( sourceTerm );
			potentialMass->AddInteriorFaceIntegrator( interior );
			potentialMass->AddBdrFaceIntegrator( boundary, fittedMarker );
		}
		else
		{
			mfem::BilinearForm *potentialMass = darcy->GetPotentialMassForm();
			potentialMass->AddInteriorFaceIntegrator( interior );
			potentialMass->AddBdrFaceIntegrator( boundary, fittedMarker );
		}

		// ( div_bar q, w ) and, by transposition, ( psi, div_bar v ).
		//
		// The two face integrators need a word, because under hybridization their
		// numerical values are never used. DarcyForm::Assemble() builds B from
		// ComputeElementMatrix(), which sums domain integrators only; the flux-trace
		// coupling < psihat, v.n > comes instead from the transpose of the
		// constraint operator below. What the boundary face integrator does do is
		// carry a marker: EnableHybridization() reads B's boundary-face markers and
		// registers a boundary flux constraint on exactly those attributes. Drop it
		// and the Dirichlet boundary faces get no constraint at all -- measured, the
		// L2 error then sits at 1.5e-1 and does not move under refinement. Changing
		// its coefficient from -2 to anything else, or removing the interior one,
		// changes the answer in not one digit. The values are convdiff's, kept so
		// that the form is still right if hybridization is ever switched off.
		mfem::MixedBilinearForm *fluxDiv = darcy->GetFluxDivForm();
		fluxDiv->AddDomainIntegrator( new mfem::VectorDivergenceIntegrator() );
		fluxDiv->AddInteriorFaceIntegrator(
			new mfem::TransposeIntegrator( new mfem::DGNormalTraceIntegrator( -1.0 ) ) );
		fluxDiv->AddBdrFaceIntegrator(
			new mfem::TransposeIntegrator( new mfem::DGNormalTraceIntegrator( -2.0 ) ),
			fittedMarker );

		// < qhat_h.n, mu > = 0. This must come after every AddIntegrator above:
		// EnableHybridization() reaches into the potential mass and flux divergence
		// forms as it runs and takes what is there at that moment.
		/*
		 * AND UNDER THE SOLVER'S OWN MODE WHEN THAT IS BATCHED. The constraint
		 * block C is assembled inside EnableHybridization(), before the object
		 * exists for SetAssemblyMode() below to reach, under the
		 * hybridization's process-wide DEFAULT mode -- face by face on the host
		 * unless that default is Batched, which takes upstream's
		 * HDGNormalTraceJumpBatched(). So a batched solver sets the default for
		 * this one call and puts the old one back: it is process-wide, and the
		 * next solver in the process may not be batched.
		 */
		{
			using HybridMode = mfem::DarcyHybridization::AssemblyMode;
			HybridMode const previous = mfem::DarcyHybridization::GetDefaultAssemblyMode();
			if ( assemblyModeChoice == AssemblyMode::Batched )
				mfem::DarcyHybridization::SetDefaultAssemblyMode( HybridMode::Batched );
			// A STATE-DEPENDENT tau MUST STAY ON THE NON-LINEAR SLOT. Frozen,
			// EnableHybridization() folds every HDGDiffusionIntegrator into the
			// linear constraint because it is a BilinearFormIntegrator, and
			// AssembleHDGFaceMatrix() then refuses the state it cannot see.
			if ( reactionStabilization )
				darcy->SetFaceConstraintMode( mfem::DarcyForm::FaceConstraintMode::Live );
			try
			{
				darcy->EnableHybridization( traceFes.get(), new mfem::NormalTraceJumpIntegrator(),
				                            essentialFluxTdofs );
			}
			catch ( ... )
			{
				mfem::DarcyHybridization::SetDefaultAssemblyMode( previous );
				throw;
			}
			mfem::DarcyHybridization::SetDefaultAssemblyMode( previous );
		}
		darcy->GetHybridization()->SetEssentialBC( dirichletMarker );

		/*
		 * THE PROMISE THAT KEEPS THREADED ASSEMBLY LEGAL, AND IT IS A PROMISE
		 * RATHER THAN A SETTING.
		 *
		 * MFEM refuses AssemblyMode::Threaded -- aborts out of MultNL(), naming
		 * SetAssemblyMode() -- on any problem whose threaded element loop would
		 * evaluate an integrator, because it can see WHICH objects it will call
		 * and nothing about whether they are reentrant. Its own convention is
		 * `#ifndef MFEM_THREAD_SAFE` around the scratch, which is a BUILD
		 * switch rather than a property of the class, and 67 of the 99
		 * scratch-carrying integrators do not use it at all.
		 * SetIntegratorsThreadSafe() is where a caller who HAS read their
		 * integrators says so. Off by default, so a caller who has not read
		 * this gets the abort.
		 *
		 * MEQ MAY MAKE IT, AND THE AUDIT IS THE WHOLE JUSTIFICATION. Two sets
		 * are covered, because DarcyForm::CanThreadAssembly() gates the
		 * assembly element loops on this same flag and those loops exist to
		 * evaluate the LINEAR domain integrators:
		 *
		 *   meq::SourceIntegrator        MEQ's own, on the potential mass
		 *                                non-linear form. Its per-point scratch
		 *                                is under `#ifndef MFEM_THREAD_SAFE`
		 *                                and the installed MFEM sets it, so in
		 *                                this build the members do not exist
		 *   VectorMassIntegrator         flux mass, domain
		 *   VectorDivergenceIntegrator   flux divergence, domain
		 *
		 * The two stock ones are guarded upstream as of the commit that put
		 * eight classes behind `#ifndef MFEM_THREAD_SAFE`; before it,
		 * VectorMassIntegrator also rewrote `vdim` on every call, so two
		 * threads raced on it even after it was set.
		 *
		 * AND THE THIRD IS COVERED TOO, WHICH THIS COMMENT DENIED.
		 * mfem::HDGExtensionIntegrator -- the curved and free-boundary path,
		 * which is to say every problem MEQ exists to solve -- is guarded:
		 * `shape, shape_ext, nor, x, xbar, m, y, CTm`, `Cmat`, `L` and `ext`
		 * are inside `#ifndef MFEM_THREAD_SAFE` at extension_hdg.hpp:24, by
		 * upstream's 26fccc9f3d, which `git merge-base --is-ancestor` confirms
		 * is contained in the meq-integration MEQ links.
		 *
		 * AND THE PROMISE NOW COVERS THE RECONSTRUCTION, WHICH IS THREADED.
		 * DarcyForm::ReconstructFluxAndPot() runs its element loop under
		 * OpenMP and reaches, per element and per face:
		 *
		 *   M_u, B domain integrators    the two stock classes above
		 *   Mp_nl                        meq::SourceIntegrator, above
		 *   c_bfi_p                      HDGDiffusionIntegrator, guarded in
		 *                                fem/darcy/bilininteg_hdg.hpp
		 *   c_bfi                        NormalTraceJumpIntegrator -- the
		 *                                object EnableHybridization() takes
		 *                                above -- guarded in fem/bilininteg.hpp
		 *
		 * M_p and c_nlfi_p are null on the Newton path, and the extension
		 * integrator is not reached, the reconstruction taking only the flux
		 * mass's DOMAIN integrators. That last is a property of one line of
		 * darcyform.cpp, so re-read it when that loop changes.
		 * CLAUDE_MFEM.md records the promise's scope, and psi* is
		 * byte-identical at OMP_NUM_THREADS 1 and 8.
		 *
		 * AND THE PROMISE NOW COVERS THE EXTENSION'S BOUNDARY FACES, WHICH ARE
		 * THREADED, UNDER A DEVICE TOO. Upstream's c7cc6983d5 threads
		 * AssembleFluxMassBdrMatricesBatched()'s face loop on this flag (with
		 * plain HOST memory, per-thread transformations), and its doxygen now
		 * says the flag covers the flux mass form's boundary face integrators
		 * and, for an extension integrator, its path and the level set the
		 * path calls. So the extension integrator IS reached by a threaded loop
		 * now, and three things have to be reentrant:
		 *
		 *   HDGExtensionIntegrator       the only boundary face integrator on
		 *                                the flux mass form (see where it is
		 *                                added above); guarded, as said
		 *   mfem::VertexConePath         built with phi_thread_safe = true in
		 *                                src/meq/Run.cpp, its per-call state
		 *                                upstream's to keep per thread
		 *   meq::LevelSet value and      circleLevelSet() and shapeLevelSet()
		 *   gradient                     (LevelSet.hpp): lambdas over captured
		 *                                values or a const BoundaryShape, whose
		 *                                levelSet() and levelSetGradient() are
		 *                                const and touch no mutable or static
		 *                                state. The gradient writes only the
		 *                                Vector the path hands it
		 *
		 * A new level set, or a BoundaryShape that caches, has to keep that.
		 *
		 * AND BESIDE AN ANISOTROPY THAT READS psi, THE FLUX LAW. The element
		 * loops and the reconstruction reach:
		 *
		 *   MixedConductionNLFIntegrator the law's integrator, on the block
		 *                                non-linear form; its scratch is under
		 *                                `#ifndef MFEM_THREAD_SAFE`
		 *   the frozen law, its offset   FrozenDualFluxCoefficient and
		 *                                FrozenDualFluxOffsetCoefficient, built
		 *                                by Reconstruct(); reentrant upstream,
		 *                                and theirs to keep so
		 *   anisotropicFlux's two        MEQ's, and the one part of this the
		 *   callbacks                    promise is about: anisotropyAt() reads
		 *                                the labels and calls meq::Anisotropy,
		 *                                whose methods must be reentrant (its
		 *                                doxygen), and writes nothing
		 *
		 * Threaded reproduces Serial bit for bit beside the law, psi* included
		 * (MEASUREMENTS.md M-333).
		 *
		 * WHAT THIS COMMENT USED TO SAY, AND WHY THE SHAPE OF THE ERROR IS
		 * WORTH MORE THAN THE FACT. It described that class as carrying plain
		 * unguarded members and argued the promise held anyway because nothing
		 * threaded reaches a boundary-face loop -- a conclusion that was true,
		 * resting on a premise that had stopped being true. The state it
		 * describes is the window between the commit that put eight classes
		 * behind that switch and the one that added this class to them. MEQ
		 * reported the gap upstream and upstream closed it; the comment was
		 * never re-read against the tree afterwards, so it went on justifying
		 * a safe conclusion with a stale reason. **A claim about somebody
		 * else's code is only as fresh as the last time it was checked**, and
		 * this file's own standing rule -- read the header, do not remember it
		 * -- is what would have caught it.
		 */
		darcy->GetHybridization()->SetIntegratorsThreadSafe();

		// Who runs the element loop. OUTSIDE the branch below, deliberately:
		// ComputeH() factors A, forms and factors the Schur complement and does
		// one local back-substitution per trace dof on BOTH paths, so the linear
		// solve has exactly as much element-local work to thread as the Newton
		// one. setAssemblyMode() has already refused Threaded if the build cannot
		// honour it, so this cannot reach MFEM's abort.
		switch ( assemblyModeChoice )
		{
			case AssemblyMode::Threaded:
				darcy->GetHybridization()->SetAssemblyMode(
					mfem::DarcyHybridization::AssemblyMode::Threaded );
				break;
			case AssemblyMode::Batched:
				darcy->GetHybridization()->SetAssemblyMode(
					mfem::DarcyHybridization::AssemblyMode::Batched );
				break;
			case AssemblyMode::Serial:
				darcy->GetHybridization()->SetAssemblyMode(
					mfem::DarcyHybridization::AssemblyMode::Serial );
				break;
		}

		// THE OTHER TWO BATCHED AXES, AND THEY ARE SEPARATE KEYS FOR A REASON.
		// They have different preconditions, different measured host costs and
		// -- for the trace one -- different bit-exactness, so bundling them
		// into one switch would make a regression unattributable. Each falls
		// back silently in MFEM; batchedLocalFactorTaken() and its siblings are
		// how a caller finds out.
		darcy->GetHybridization()->SetLocalFactorMode(
			localFactorChoice == LocalFactorMode::Batched
				? mfem::DarcyHybridization::LocalFactorMode::Batched
				: mfem::DarcyHybridization::LocalFactorMode::Serial );
		darcy->GetHybridization()->SetTraceAssemblyMode(
			traceAssemblyChoice == TraceAssemblyMode::Batched
				? mfem::DarcyHybridization::TraceAssemblyMode::Batched
				: mfem::DarcyHybridization::TraceAssemblyMode::Serial );

		if ( usesNonlinearForms() )
		{
			// Hybridization eliminates the flux and the potential element by
			// element, and when the potential block is non-linear that elimination
			// is itself a small non-linear solve, one per element per residual
			// evaluation. Two things about it are load bearing.
			//
			// Its tolerance is part of the global residual. Solve the local
			// problems loosely and the outer Newton is differentiating a function
			// it is not quite evaluating, which does not raise an error -- it
			// shows up as an outer residual history that stalls short of round-off
			// and an observed order below two. 1e-12 relative is tight enough that
			// the outer iteration reaches 4e-14 in four steps; the elements are
			// small and the extra inner steps cost nothing measurable.
			//
			// And the inner solver is Newton as well, with a dense LU rather than
			// the default GMRES on the local Jacobian, so that neither the inner
			// rate nor an inner linear tolerance can be what a stalled outer
			// history is blamed on.
			mfem::DarcyHybridization::LSsolveType localType =
				mfem::DarcyHybridization::LSsolveType::Newton;
			switch ( localSolverChoice )
			{
				case LocalSolver::Newton:
					localType = mfem::DarcyHybridization::LSsolveType::Newton;
					break;
				case LocalSolver::Lbfgs:
					localType = mfem::DarcyHybridization::LSsolveType::LBFGS;
					break;
				case LocalSolver::Lbb:
					localType = mfem::DarcyHybridization::LSsolveType::LBB;
					break;
			}
			darcy->GetHybridization()->SetLocalNLSolver(
				localType, 100, 1.0e-12, 1.0e-16, -1 );
			darcy->GetHybridization()->SetLocalNLPreconditioner(
				mfem::DarcyHybridization::LPrecType::LU );

			// AND NEITHER OF THE TWO ABOVE MEANS ANYTHING UNDER
			// NonlinearOrdering::NPC, which is MEQ's default. They are set
			// regardless, because they are properties of the hybridization rather
			// than of the solve, and because CondenseThenLinearise is one
			// setNonlinearOrdering() call away and must find them configured.
			//
			// There is nothing to select here: NPC is NOT A MODE OF THIS OBJECT.
			// MFEM used to offer SetNonlinearOrdering() with a third value that
			// claimed to be NPC and was a condensation in disguise; it is deleted,
			// and NPC is a separate mfem::DarcyNPCOperator over the full
			// ( q, psi, psihat ) vector, built in solve(). So the ordering choice
			// changes which OPERATOR the outer iteration drives, not how this one
			// is configured.
		}

		darcy->Assemble();
		built = true;
	}

	/*
	 * Interpolate a coefficient onto the hybrid trace space.
	 *
	 * There is no library call for this. GridFunction::ProjectCoefficient loops
	 * over fes->GetNE() -- VOLUME elements -- so on a trace space it never
	 * reaches a face dof; and ProjectBdrCoefficient reaches boundary faces only,
	 * which is where almost none of the dofs are. Checked in
	 * mfem/linalg/../fem/gridfunc.cpp; this is the one place in this file where
	 * the obvious call is the wrong one.
	 *
	 * The pattern is the one Estimator.cpp uses to read a trace value back:
	 * GetFaceElement gives the face's own element, GetFaceVDofs its dofs, and
	 * the two agree on orientation because every face carries its own dofs. The
	 * coefficient is evaluated through the VOLUME transformation of the owning
	 * element rather than the face's own, so that a GridFunctionCoefficient --
	 * which needs an element to look a value up in -- works as well as a
	 * FunctionCoefficient does.
	 *
	 * This is nodal interpolation, not an L2 projection. For a starting point
	 * the difference is immaterial, and DG_Interface_FECollection is nodal with
	 * VALUE map type, so the nodes are where the dofs live.
	 */
	void GradShafranovSolver::projectOntoTrace( mfem::Coefficient &coeff,
	                                            mfem::GridFunction &target,
	                                            bool mayThread ) const
	{
		mfem::Mesh &mesh = *traceFes->GetMesh();
		int const faces = mesh.GetNumFaces();
		mfem::real_t *out = target.HostReadWrite();

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( mayThread )
#endif
		{
			// The caller-allocated overload: the other hands out the mesh's
			// own scratch, as GetElementTransformation( int ) does.
			mfem::FaceElementTransformations ftr;
			mfem::IsoparametricTransformation first, second;
			mfem::Array<int> vdofs;
			mfem::Vector values;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( int f = 0; f < faces; ++f )
			{
				mfem::FiniteElement const *faceFe = traceFes->GetFaceElement( f );
				if ( !faceFe )
					continue;
				mesh.GetFaceElementTransformations( f, ftr, first, second );

				traceFes->GetFaceVDofs( f, vdofs );
				int const dof = faceFe->GetDof();
				values.SetSize( dof );

				mfem::IntegrationRule const &nodes = faceFe->GetNodes();
				for ( int i = 0; i < dof; ++i )
				{
					ftr.SetAllIntPoints( &nodes.IntPoint( i ) );
					values( i ) = coeff.Eval( *ftr.Elem1, ftr.GetElement1IntPoint() );
				}

				writeAt( out, vdofs, values );
			}
		}
	}

	void GradShafranovSolver::projectOntoPotential( mfem::Coefficient &coeff,
	                                                mfem::GridFunction &target,
	                                                bool mayThread ) const
	{
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const elements = mesh.GetNE();
		mfem::real_t *out = target.HostReadWrite();

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
		#pragma omp parallel if ( mayThread )
#endif
		{
			mfem::IsoparametricTransformation transformation;
			mfem::Array<int> vdofs;
			mfem::DofTransformation doftrans;
			mfem::Vector values;

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
			#pragma omp for schedule( static )
#endif
			for ( int e = 0; e < elements; ++e )
			{
				potentialFes->GetElementVDofs( e, vdofs, doftrans );
				values.SetSize( vdofs.Size() );
				mesh.GetElementTransformation( e, &transformation );
				potentialFes->GetFE( e )->Project( coeff, transformation, values );
				doftrans.TransformPrimal( values );
				writeAt( out, vdofs, values );
			}
		}
	}

	void GradShafranovSolver::prepare()
	{
		prepare( true );
	}

	void GradShafranovSolver::prepare( bool seedFromGuess )
	{
		// PHASE B OF DEVICE-PLAN.md section 3.3 -- *configure the device
		// problem*. Everything uploaded here is a per-mesh or per-source
		// constant that phase C reads and never writes, so a transfer counted
		// in this phase is the plan working rather than a leak.
		PhaseScope const residency( Phase::Upload );

		if ( !linearSource && !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::prepare: no source has been set" );
		// On the extension path a Gamma_h attribute carries no datum of its own --
		// what is imposed there is phi_h -- so boundary data is needed only if some
		// attribute is still fitted.
		bool anyFitted = false;
		for ( int i = 0; i < fittedMarker.Size(); ++i )
			anyFitted = anyFitted || fittedMarker[ i ];
		if ( !boundaryData && anyFitted )
			throw std::logic_error( "meq::GradShafranovSolver::prepare: no boundary data has been set" );

		buildForms();

		// psi_c at every potential dof, once per mesh rather than once per
		// evaluation. Empty and free unless the split is in use.
		buildConductorNodalCache();


		solution = 0.0;
		rhs = 0.0;

		// The starting point, before the Dirichlet datum and after the zeroing,
		// so that g_D wins on the essential dofs and the guess supplies the rest.
		// See setInitialGuess() for why this is needed at all: with a source that
		// vanishes at psi = 0, starting from the Dirichlet data alone lands Newton
		// on psi == 0 and it stops there, converged.
		//
		// The trace is the half that matters, being Newton's actual unknown. The
		// potential block is seeded as well, for MFEM's element-local non-linear
		// solves, which start from whatever the block vector holds -- see the
		// header. The flux block is seeded only from a FIELD guess, by
		// differentiating it (seedFluxFromGuess()); a bare Coefficient leaves
		// it at zero, having nothing to differentiate.
		/*
		 * AND NOT WHEN THE CALLER IS ABOUT TO OVERWRITE THE ITERATE.
		 *
		 * The bordered loop calls prepare() again whenever the exterior
		 * coefficients move -- once per Gegenbauer mode to build its response
		 * columns, and once per line-search trial -- and every one of those
		 * call sites assigns the iterate on the NEXT line, from a saved state.
		 * So the projection and the flux seeding below are computed and thrown
		 * away.
		 *
		 * MEASURED ON THE DIII-D MACHINE CASE, `Modes = 10`: 49 preparations in
		 * a run of twelve Newton steps, of which 36 are the column build and
		 * the rest line-search trials. seedFluxFromGuess() alone is 4.5% of the
		 * profile and projectOntoTrace() another 2.9%, all of it discarded.
		 *
		 * The flag is internal and prepare() itself is unchanged: a caller that
		 * wants an iterate seeded from the guess still gets one.
		 */
		if ( initialGuess && nonlinearSource && seedFromGuess )
		{
			/*
			 * THE SEED IS CACHED, BECAUSE prepare() IS CALLED TWICE WITH THE
			 * SAME GUESS AND THE PROJECTION CAN COST MORE THAN THE SOLVE.
			 *
			 * The driver prepares once to read potential() into the state its
			 * support sweep needs, and solve() prepares again a moment later;
			 * both seed, and the projection is identical both times. With a
			 * guess built from [[coils]] that projection evaluates every
			 * conductor at every nodal point of BOTH spaces -- measured on
			 * MAST-U at 10.5 s a time against a 31 s run, and at 133 s a time
			 * before guessCoilQuadratureOrder existed. Nothing about it
			 * depends on anything between the two calls.
			 *
			 * BIT-EXACT AND NOT AN APPROXIMATION: the cached vectors are the
			 * projection's own output, copied back.
			 *
			 * WHAT IT ASSUMES, and it is a real tightening of the contract: a
			 * caller that mutates a guess IN PLACE must call setInitialGuess()
			 * again. Both overloads drop the cache, so handing the same
			 * GridFunction back is enough -- which is what the support sweep
			 * and the Picard ladder already do, every one of them. Mutating
			 * the object behind a live Coefficient and calling prepare() is
			 * what no longer re-reads it.
			 */
			bool const cached = guessSeedFrom == initialGuess
			                    && guessSeedPotential.Size() == potentialGf.Size()
			                    && guessSeedTrace.Size() == traceGf.Size()
			                    && ( !initialGuessField
			                         || guessSeedFlux.Size() == darcyFlux.Size() );
			if ( cached )
			{
				traceGf = guessSeedTrace;
				potentialGf = guessSeedPotential;
				if ( initialGuessField )
					darcyFlux = guessSeedFlux;
			}
			else
			{
				/*
				 * A FIELD GUESS IS PROJECTED ON EVERY THREAD, AS ITS FLUX IS
				 * SEEDED (see seedFluxFromGuess() for when, under a Device).
				 * GuessFieldValue is MEQ's reading of the field and safe to
				 * share; a bare Coefficient is the caller's, and MEQ cannot vouch
				 * for evaluating it from several threads at once, so that one
				 * stays on one.
				 */
				mfem::Mesh &mesh = *potentialFes->GetMesh();
				bool const fieldOnThisMesh = initialGuessField
					&& initialGuessField->FESpace()->GetMesh()->GetNE() == mesh.GetNE();
				if ( fieldOnThisMesh )
				{
					mfem::GridFunction const *nodes = mesh.GetNodes();
					bool const hostThreads = meq::setupLoopMayThread(
						{ nodes != nullptr ? nodes->GetData() : nullptr } );
					GuessFieldValue field( *initialGuessField->FESpace(),
					                       initialGuessField->HostRead() );
					projectOntoTrace( field, traceGf, hostThreads );
					projectOntoPotential( field, potentialGf, hostThreads );
				}
				else
				{
					projectOntoTrace( *initialGuess, traceGf );
					projectOntoPotential( *initialGuess, potentialGf, false );
				}

				// AND THE FLUX, when the guess arrived as a field rather than as
				// a bare Coefficient -- see seedFluxFromGuess() for why the flux
				// row makes this a consistency question rather than a
				// convenience.
				if ( initialGuessField )
				{
					seedFluxFromGuess( *initialGuessField );
					guessSeedFlux = darcyFlux;
				}
				guessSeedTrace = traceGf;
				guessSeedPotential = potentialGf;
				guessSeedFrom = initialGuess;
			}
		}

		/*
		 * setInitialState()'s WHOLE ITERATE, OVER THE GUESS: q, psi and psihat as
		 * another solve left them, so a continuation re-derives nothing from
		 * psi_h. The essential trace values are re-imposed below as on every
		 * preparation, and they are the values that solve had.
		 */
		if ( initialStateGiven && seedFromGuess )
		{
			if ( initialStateValue.Size() != solution.Size() )
				throw std::invalid_argument( "meq::GradShafranovSolver::prepare: setInitialState() gave "
					+ std::to_string( initialStateValue.Size() ) + " entries for a state of "
					+ std::to_string( solution.Size() ) + "; it belongs to another mesh or order" );
			/*
			 * ON THE HOST, AND THE ALIASES' FLAGS MADE HONEST. The guess seeding
			 * above wrote darcyFlux, potentialGf and traceGf -- MakeRef'd into
			 * `solution` -- on the host, so their flags say host-valid; a
			 * device-aware copy into `solution` then left the state on the
			 * device while the trace datum below, written through traceGf's
			 * stale host flags, put the guess back: under --device debug every
			 * setInitialState() started from the guess (M-402). As solve()
			 * ends: the base written, then SyncToBlocks() and each alias synced.
			 */
			mfem::real_t const *const from = initialStateValue.HostRead();
			std::copy( from, from + initialStateValue.Size(), solution.HostWrite() );
			solution.SyncToBlocks();
			darcyFlux.SyncMemory( solution.GetBlock( 0 ) );
			potentialGf.SyncMemory( solution.GetBlock( 1 ) );
			traceGf.SyncMemory( solution.GetBlock( 2 ) );
		}

		// The Dirichlet datum lives on the trace, and only on the trace: the flux
		// right hand side stays zero because the essential trace condition, not a
		// boundary linear form, is what imposes psi = g_D here. On the non-linear
		// path this is doubly load bearing -- the reduced operator masks its
		// residual to zero on the essential trace dofs and puts a unit row in the
		// Jacobian there, so the value Newton starts from on those dofs is the
		// value it finishes with. That path through DarcyHybridization was broken
		// until recently (EliminateTraceTrueDofsInRHS returned early for non-linear
		// problems and the condition was ignored outright) and no MFEM regression
		// covers the combination; if a converged answer ever looks wrong near
		// Gamma, look there before looking here.
		// fittedMarker, not dirichletMarker: the trace dofs of Gamma_h are pinned
		// to zero rather than to a datum, since nothing references them. See
		// setExtension().
		if ( boundaryData && anyFitted )
		{
			// CS-2: what is imposed is psi|_Gamma - psi_c|_Gamma, since the
			// solved field is the remainder. With no conductor field set this
			// is the same call it always was.
			if ( conductorFieldSet )
			{
				RemainderDatumCoefficient remainder( *boundaryData,
				                                     *conductorFieldSet );
				traceGf.ProjectBdrCoefficient( remainder, fittedMarker );
			}
			else
				traceGf.ProjectBdrCoefficient( *boundaryData, fittedMarker );
		}

		/*
		 * THE DATUM ON Gamma_h, AND IT IS A LOAD TERM RATHER THAN AN ESSENTIAL
		 * VALUE. THE FIRST ATTEMPT SET THE TRACE AND DID NOTHING AT ALL.
		 *
		 * Setting Gamma_h's trace dofs and letting FormLinearSystem eliminate
		 * them is how the FITTED datum is imposed, four lines above, and it is
		 * inert on Gamma_h. The reason is on the flux divergence form: its
		 * boundary face integrator carries `fittedMarker`, and
		 * EnableHybridization registers a boundary flux constraint on exactly
		 * the attributes it finds marked there. Gamma_h is NOT among them, so
		 * its trace dofs are essential in name while nothing couples to them --
		 * eliminating them at any value whatever changes not one digit, which is
		 * what was measured before this was understood.
		 *
		 * MFEM'S OWN miniapps/hdg/extension.cpp IS THE WORKED EXAMPLE and it does
		 * it the other way, which is the way the weak form asks for:
		 *
		 *     fform->AddBdrFaceIntegrator(
		 *        new VectorBoundaryFluxLFIntegrator( datum ), bdr_gamma_h );
		 *
		 * with `datum` a PathTraceCoefficient. That is < psihat, v.n > of (8a) as
		 * a LOAD on the flux equation, and it is where a non-homogeneous g
		 * belongs. HDGExtensionIntegrator supplies the other half, the path
		 * integral of the flux, which is the whole of it only when g vanishes.
		 *
		 * THE SIGN IS THE MINIAPP'S, AND IT NEGATES: pNatural = -pExact, "the
		 * datum as the flux equation takes it". MEQ's flux block holds -q for the
		 * same reason the Darcy problem's does, so the two conventions coincide
		 * and the negation carries over. It is asserted by a rate rather than by
		 * this paragraph -- see FreeBoundaryCoupling's half-disc case, where the
		 * opposite sign converges to a different function.
		 */
		if ( exteriorDatumFunction && transferPath )
		{
			mfem::PositionFunction g = exteriorDatumFunction;
			/*
			 * CS-3's DIRICHLET HALF: WHAT IS TRANSFERRED IS g - psi_c, BECAUSE
			 * THE FIELD THIS LOAD DRIVES IS THE REMAINDER.
			 *
			 * The datum function reports the PHYSICAL flux on Gamma -- the modal
			 * sum, plus FB-7's exterior conductors, plus whatever a caller
			 * installed through setExteriorDatum(). Under the split the solved
			 * field is psi_p = psi - psi_c, so the boundary condition it must
			 * satisfy is psi_p = g - psi_c and the load has to carry the
			 * difference. Exactly the shift the FITTED path takes a few lines
			 * above through meq::RemainderDatumCoefficient; the two paths impose
			 * their datum by different mechanisms -- essential trace dofs there,
			 * a boundary load here -- and the shift is the same statement.
			 *
			 * HERE RATHER THAN INSIDE setExteriorCoupling()'s LAMBDA, so that a
			 * datum a caller installs DIRECTLY is shifted too. One site, and it
			 * is the site the weak form reads.
			 *
			 * conductorPsi() is EXACTLY ZERO with no conductor field, so a run
			 * without the split builds the coefficient it always built and
			 * answers bit for bit; ConductorSubtraction.cpp's control asserts
			 * that rather than assuming it.
			 *
			 * `this` LIVE, for the reason the coefficient vector is captured
			 * live in setExteriorCoupling(): prepare() runs once per mesh and
			 * setConductorField() may have come after it.
			 */
			GradShafranovSolver const *self = this;
			exteriorDatumCoefficient =
				std::make_unique<mfem::PathTraceCoefficient>(
					*transferPath,
					[ g, self ]( mfem::Vector const &x )
					{
						return -( g( x )
						          - self->conductorPsi( x( 0 ), x( 1 ) ) );
					} );

			// Whole, every time. See the declaration.
			fluxRhs = std::make_unique<mfem::LinearForm>();
			fluxRhs->Update( fluxFes.get(), rhs.GetBlock( 0 ), 0 );
			// HOST ARITHMETIC, AND KEPT OFF THE DEVICE FOR assembleExteriorColumns()'s
			// REASON: a LinearForm is device-capable, so Assemble()'s opening
			// zero ran on the card and its first AddElementVector() downloaded
			// the block it was about to overwrite -- four of the six
			// preparations on `machine-f-diiid`, 465 KB each. The alias is
			// written on the host, and SyncAliasMemory() below tells the base.
			fluxRhs->UseDevice( false );
			addExteriorDatumIntegrator( *fluxRhs );
			fluxRhs->Assemble();
			fluxRhs->SyncAliasMemory( rhs );
		}

		// Only setSource( Coefficient & ) has a right hand side source. A
		// meq::Source is on the non-linear potential mass on every path, the
		// Picard ones included -- see solveByPicard().
		mfem::Coefficient *rhsSource = linearSource;

		if ( rhsSource )
		{
			// Order 2k+4, not DomainLFIntegrator's default 2k. F/R is not a
			// polynomial -- for Solov'ev it is a rational function, and for a
			// tabulated profile it is a spline in psi -- so the default rule
			// integrates it to its own accuracy rather than to the solution's.
			// The number matters for a second reason: SourceIntegrator uses
			// 2k+4 as well, so on the affine meshes stage 4 uses, the same F
			// handed to either overload of setSource() is integrated by the
			// same rule and the two paths agree to round-off. They do not
			// otherwise -- measured, the Solov'ev problem solved both ways
			// differs by 4.3e-7 relative with the default rule here and by
			// 3.2e-14 with this one, and
			// NewtonConvergence.cpp's theNewtonPathReproducesTheLinearPathOnSoloviev
			// is what watches it. On the Solov'ev convergence table this moved
			// no rate and no more than the fourth significant figure of any
			// error.
			mfem::LinearForm potentialRhs;
			potentialRhs.Update( potentialFes.get(), rhs.GetBlock( 1 ), 0 );
			potentialRhs.AddDomainIntegrator(
				new mfem::DomainLFIntegrator( *potentialRhsCoeff, 2, 4 ) );
			potentialRhs.Assemble();
		}

		formSystem();
	}

	void GradShafranovSolver::formSystem()
	{
		/*
		 * THE OTHER HALF OF M-79'S ALIAS PROBLEM, AND IT RUNS THE OPPOSITE WAY.
		 *
		 * solve() ends by pushing `solution`'s state DOWN into the three grid
		 * functions, because the solve wrote the blocks through aliases of
		 * `solution` and those aliases never heard about it. Here the traffic is
		 * UP: prepare() seeds the iterate by writing THROUGH darcyFlux,
		 * potentialGf and traceGf, and under an mfem::Device a write through an
		 * alias marks that ALIAS device-valid, mprotects the base's host range,
		 * and -- by MFEM's own account in Memory::SyncAlias -- leaves the base's
		 * validity flags exactly as they were.
		 *
		 * The two views built below inherit `solution`'s flags at the moment
		 * they are made, so they inherit the lie: DarcyHybridization then reads
		 * x.GetBlock(0) and x.GetBlock(1) on the host, out of a buffer whose
		 * live copy is on the device. Under "debug" that is a named fault in
		 * EliminateVDofsInRHS; under CUDA nothing is protected, the stale host
		 * copy is used, the border columns are differenced against a state that
		 * is not the iterate, and the run reports `the bordered Jacobian is
		 * singular in ( psi_ax, psi_bnd, a )`. Same fault, two faces.
		 *
		 * SyncAliasMemory() is the repair rather than a copy: it brings each
		 * alias into agreement with the base while KEEPING THE ALIAS'S DATA,
		 * so the fresh seed is carried down into `solution`'s host buffer and
		 * the page is unprotected on the way. With no Device configured
		 * `solution` is not registered at all and Memory::SyncAlias returns on
		 * its first line, so this is inert on the host path -- as the calls at
		 * the end of solve() are.
		 */
		darcyFlux.SyncAliasMemory( solution );
		potentialGf.SyncAliasMemory( solution );
		traceGf.SyncAliasMemory( solution );

		// traceX and traceB alias the trace blocks of the solution and right hand
		// side. That aliasing is not cosmetic: FormLinearSystem() only calls
		// EliminateTraceTrueDofsInRHS() -- the step that moves the essential trace
		// values into the reduced problem -- when X arrives already sized to the
		// reduced system and copy_interior is set.
		traceX.MakeRef( solution, blockOffsets[ 2 ], traceFes->GetVSize() );
		traceB.MakeRef( rhs, blockOffsets[ 2 ], traceFes->GetVSize() );

		// DarcyForm knows about two blocks, not three; see the header.
		darcySolution.Update( solution, darcy->GetOffsets() );
		darcyRhs.Update( rhs, darcy->GetOffsets() );

		// THE LOCAL REFINEMENT, BEFORE EVERY FormLinearSystem(): that is where
		// ComputeH() copies A and D for the recovery's double residual, and
		// set after it the recovery aborts. Reconstruct() reads the same flag
		// when it runs, so postProcess() follows this solve's setting.
		// setLocalRefinement() has the measurement and what it does not reach.
		darcy->GetHybridization()->SetLocalRefinement( localRefinementValue );

		darcy->FormLinearSystem( essentialFluxTdofs, darcySolution, darcyRhs, reduced,
		                         traceX, traceB, true );

		prepared = true;
	}

	void GradShafranovSolver::solveByPicardThenNewton()
	{
#ifndef MFEM_USE_SUNDIALS
		throw std::logic_error(
			"meq::GradShafranovSolver::solve: Globalisation::PicardThenNewton needs "
			"the Picard stage, and MFEM was built without MFEM_USE_SUNDIALS" );
#else
		// Restored however this exits, so a throw out of either stage does not
		// leave the solver reporting a globalisation it is no longer set up for.
		// built goes with it, for the reason setGlobalisation() records.
		struct Restore
		{
			GradShafranovSolver *solver;
			Globalisation choice;
			~Restore()
			{
				solver->globalisationChoice = choice;
				solver->built = false;
			}
		} restore { this, globalisationChoice };

		// ---- stage 1: Anderson-accelerated Picard, to reach Newton's basin ----
		//
		// Not to solve the problem. GS-2 section 4.5 converges at both orders from
		// a Picard state that never met its own tolerance, so stage 1 stopping
		// short is an expected outcome and not an error. What it leaves behind is
		// the last iterate it evaluated, which is what stage 2 wants.
		setGlobalisation( Globalisation::AndersonPicard );
		try
		{
			solve();
		}
		catch ( std::runtime_error const & )
		{
			// Ran out of iterations. Deliberately swallowed; see above.
		}
		// Held in a local and published only once stage 2 is done, because stage
		// 2 re-enters solve(), which zeroes the member on the way in.
		int const stageOneIterations = newtonIterationCount;

		// A COPY, because setInitialGuess() only references what it is given and
		// stage 2 writes through potentialGf.
		picardSeed = std::make_unique<mfem::GridFunction>( potentialGf );

		// ---- stage 2: plain Newton from there ----
		setGlobalisation( Globalisation::None );
		setInitialGuess( *picardSeed );
		solve();

		picardIterationCount = stageOneIterations;
#endif
	}

	double GradShafranovSolver::recoverPeak( mfem::Vector const &trace, double psiAxisIn,
	                                         double psiBoundaryIn,
	                                         int *element, int *dof )
	{
		// BOTH, and psi_bnd used not to be here either. It is inert today --
		// setBoundaryFluxPoint() is NPC-only and this is the condensation's peak,
		// so psi_bnd is zero whenever this runs -- but it is the same latent trap
		// that cost the Jacobian its sign one screen up, and a signature that
		// cannot express psi_bnd is how that trap gets set again.
		normalisedSource->setNormalisation( psiAxisIn, psiBoundaryIn );

		// Into scratch, not into the solution blocks: this is called from inside
		// finite differences, and leaving the caller's psi_h perturbed would be a
		// silent corruption of exactly the field the answer is read from.
		//
		// What the element-local Newtons inside ComputeSolution() start from is
		// NOT this vector -- DarcyHybridization keeps a copy taken at
		// FormLinearSystem() time and every local solve begins there. That is why
		// solveWithNormalisation() re-forms the system once per Newton step; see
		// the comment on the seed there, which is the single thing that made
		// these differences mean anything.
		darcy->RecoverFEMSolution( trace, darcyRhs, recoveryScratch );

		/*
		 * psi_ax IS THE LARGEST NODAL VALUE, not the largest value of the
		 * polynomial, and that is a definition rather than an approximation.
		 *
		 * The two differ by O( h^(k+1) ) and both converge to max psi, so either
		 * would do for the physics. The nodal one is chosen because it is what
		 * makes the constraint DIFFERENTIABLE in a form the border can use: it is
		 * one entry of the recovered potential, so d psi_ax/d lambda is supported
		 * on the trace dofs of a single element. The maximum over an element's
		 * interior would move that support to wherever the interior maximum is,
		 * and the derivative would acquire the argmax's own sensitivity.
		 *
		 * Which element attained it is returned rather than searched for again,
		 * because the border needs it and a second search over a different
		 * recovery could find a different element.
		 */
		mfem::Vector const &potential = recoveryScratch.GetBlock( 1 );
		// A BLOCK OF A BlockVector IS AN ALIAS, so it carries its own validity
		// flags and a device write to the base leaves them stale. The element
		// loop below indexes it raw. DEVICE-PLAN.md section 1.2, and M-130 for
		// the alias family this belongs to.
		countedHostRead( potential, __LINE__ );

		double best = -std::numeric_limits<double>::infinity();
		int bestElement = -1;
		int bestDof = -1;

		mfem::Array<int> dofs;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			potentialFes->GetElementDofs( e, dofs );
			for ( int i = 0; i < dofs.Size(); ++i )
			{
				int const index = dofs[ i ];
				if ( potential( index ) > best )
				{
					best = potential( index );
					bestElement = e;
					bestDof = index;
				}
			}
		}

		if ( element )
			*element = bestElement;
		if ( dof )
			*dof = bestDof;
		return best;
	}

	void GradShafranovSolver::traceDofsOfElement( int element, mfem::Array<int> &dofs ) const
	{
		dofs.SetSize( 0 );
		if ( element < 0 )
			return;

		mfem::Array<int> faces, orientations, faceDofs;
		// Two dimensional throughout -- the constructor refuses anything else --
		// so an element's faces are its edges.
		mesh.GetElementEdges( element, faces, orientations );

		for ( int i = 0; i < faces.Size(); ++i )
		{
			traceFes->GetFaceVDofs( faces[ i ], faceDofs );
			for ( int j = 0; j < faceDofs.Size(); ++j )
			{
				// A negative index is MFEM's sign-carrying encoding; the trace
				// space here is scalar, so only the index is wanted.
				int const d = faceDofs[ j ] >= 0 ? faceDofs[ j ] : -1 - faceDofs[ j ];
				dofs.Append( d );
			}
		}

		dofs.Sort();
		dofs.Unique();
	}

	/*
	 * THE BORDERED NEWTON: the trace and psi_ax solved together.
	 *
	 * The system is
	 *
	 *     R( lambda, s ) = 0        the hybridized trace residual, with the
	 *                               source normalised by s
	 *     G( lambda, s ) = s - max psi_h( lambda, s ) = 0
	 *
	 * and the step comes from
	 *
	 *     [  A   c  ] [ dlambda ]     [ R ]
	 *     [  b^T d  ] [   ds    ]  = -[ G ]
	 *
	 * solved by block elimination: A y = R, A z = c, then
	 *
	 *     ds      = ( b.y - G ) / ( d - b.z )
	 *     dlambda = -y - z ds.
	 *
	 * ONE FACTORISATION AND TWO BACKSOLVES. That is the whole cost of the extra
	 * unknown on the linear-algebra side, and it is why the border is not
	 * assembled into an ( n + 1 ) matrix: a dense row and a dense column would
	 * cost fill in the factorisation for no gain.
	 *
	 * WHERE c AND b COME FROM, and why they are differenced rather than
	 * assembled. Both are derivatives of the CONDENSED residual. Assembling them
	 * would need the sensitivity of the element-local eliminations -- for c the
	 * derivative of each local solve with respect to a parameter of its own
	 * source, for b the derivative of the recovered potential with respect to the
	 * trace -- and DarcyHybridization exposes neither. So they are obtained by
	 * differencing the assembled residual, which is the same principle CEDRES++
	 * states for the local term (refs/CEDRES.pdf): differentiate the DISCRETE
	 * residual, never the continuous equation, because the continuous formula
	 * "seems to blow up if psi reaches a critical point" -- which is precisely
	 * the point psi_ax is defined at.
	 *
	 * c IS DENSE AND b IS NOT, and the asymmetry is structural rather than a
	 * saving. s enters every element's source, so dR/ds has an entry on every
	 * trace dof: one central difference in a scalar, two residual evaluations,
	 * done. max psi_h is one nodal value of one element, and under hybridization
	 * that element's recovered potential depends only on the trace dofs of its
	 * own faces -- so b has 3( k + 1 ) entries at most and the rest are exactly
	 * zero. That claim is asserted rather than assumed, in
	 * HighBetaConvergence.cpp's theAxisSensitivityIsLocalToItsElement.
	 *
	 * THE ORDER OF OPERATIONS IS LOAD BEARING. Every finite difference here runs
	 * ComputeSolution() through recoverPeak(), which refreshes the factored local
	 * Jacobians DarcyHybridization keeps; GetGradient() must therefore be the
	 * LAST thing called before the linear solve, or the matrix handed to UMFPACK
	 * belongs to a trace that has since been perturbed and put back.
	 *
	 * THE PRINTED RESIDUAL IS ||( R, gamma G )||, with gamma frozen at ||c|| from
	 * the first iterate. G is a flux and R is a trace residual, so the two cannot
	 * simply be concatenated; ||c|| is the factor that converts a perturbation of
	 * psi_ax into the units R is measured in, which is exactly the conversion
	 * wanted. Freezing it keeps the history a comparison of like with like -- a
	 * gamma recomputed each step would put the Jacobian's own variation into the
	 * convergence history and manufacture orders out of it.
	 */
	void GradShafranovSolver::setPlasmaCurrent( double muZeroCurrent )
	{
		if ( !std::isfinite( muZeroCurrent ) || muZeroCurrent == 0.0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setPlasmaCurrent: mu0 * I_p must be "
				"finite and non-zero -- a zero target is the trivial branch "
				"asked for by name" );
		currentIsUnknown = true;
		targetMuZeroCurrent = muZeroCurrent;
		prepared = false;
	}

	double GradShafranovSolver::plasmaCurrentScale() const
	{
		return currentScaleValue;
	}

	void GradShafranovSolver::setPlasmaCurrentScaleInitial( double scale )
	{
		if ( !std::isfinite( scale ) || scale == 0.0 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setPlasmaCurrentScaleInitial: the "
				"profile scale must start finite and non-zero -- it multiplies "
				"the whole plasma source, and zero is the trivial branch" );
		currentScaleInitialValue = scale;
		currentScaleInitialGiven = true;
	}

	double GradShafranovSolver::plasmaCurrent() const
	{
		return plasmaCurrentValue;
	}

	double GradShafranovSolver::deliveredPlasmaCurrent() const
	{
		/*
		 * THE PLASMA LOOPS' KERNEL WHEREVER IT CAN RUN, NOT ONLY ON A RESIDENT
		 * ITERATE. Inside a Newton step assemblePlasmaCurrent() keeps the gate
		 * on residency, which decides where the iterate is read; after the
		 * solve the state is valid on both sides, the gate never opens, and
		 * the host loop ran on one core. The kernel reproduces that loop and
		 * the per-element partials are summed here in element order, as there
		 * (M-386).
		 */
		if ( devicePointRoutesAllowed && mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
		     && !reactionStabilization )
		{
			SourceView view{};
			mfem::Vector perElement;
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.integrate( PlasmaQuantity::Current, view, npcConstants, solution,
			                               blockOffsets[ 1 ], perElement, nullptr ) )
			{
				++devicePointRoutesCount;
				countedHostRead( perElement, __LINE__ );
				static_cast<void>( solution.HostRead() );
				double total = 0.0;
				for ( int e = 0; e < perElement.Size(); ++e )
					total += perElement( e );
				return total;
			}
		}
		return assemblePlasmaCurrent( solution );
	}

	void GradShafranovSolver::setDevicePointRoutes( bool allowed )
	{
		devicePointRoutesAllowed = allowed;
	}

	long GradShafranovSolver::devicePointRoutesTaken() const
	{
		return devicePointRoutesCount;
	}

	bool GradShafranovSolver::integrandView( PsiIntegrand const &f, PsiIntegrandView &view,
	                                         std::vector<KnotView> &knots ) const
	{
		view = PsiIntegrandView{};
		view.kind = static_cast<int>( f.kind );
		view.psiAxis = static_cast<mfem::real_t>( psiAxis() );
		view.psiBoundary = static_cast<mfem::real_t>( psiBoundary() );
		if ( !f.polynomial.empty() )
		{
			if ( f.polynomial.size() > 12 )
				return false;
			view.polynomialCount = static_cast<int>( f.polynomial.size() );
			for ( std::size_t j = 0; j < f.polynomial.size(); ++j )
				view.polynomial[ j ] = static_cast<mfem::real_t>( f.polynomial[ j ] );
		}
		else if ( f.square == nullptr || !makeProfileView( *f.square, view.square, knots ) )
			return false;
		if ( f.kind == PsiIntegrandKind::RatioOverRoot
		     && ( f.numerator == nullptr || !makeProfileView( *f.numerator, view.numerator, knots ) ) )
			return false;
		if ( knots.empty() )
			knots.push_back( KnotView{} );
		return true;
	}

	double GradShafranovSolver::integratePsiIntegrand( PsiIntegrand const &f ) const
	{
		PsiIntegrandView view{};
		std::vector<KnotView> knots;
		if ( !integrandView( f, view, knots ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::integratePsiIntegrand: the integrand "
			                             "has no POD form (more than twelve coefficients, or a profile "
			                             "makeProfileView() refuses)" );
		mfem::FiniteElementSpace const &space = *potentialGf.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		int const elements = mesh.GetNE();

		// THE DEVICE FORM: the integrand evaluated in the kernel, each element
		// accumulated in double, on tables at this rule where the map is
		// affine. M-386.
		if ( devicePointRoutesAllowed && elements > 0 && mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			mfem::IsoparametricTransformation first;
			mesh.GetElementTransformation( 0, &first );
			mfem::Array<KnotView> table( static_cast<int>( knots.size() ) );
			for ( std::size_t k = 0; k < knots.size(); ++k )
				table[ static_cast<int>( k ) ] = knots[ k ];
			mfem::Vector perElement;
			if ( first.OrderW() == 0
			     && domainLoops.prepare( const_cast<mfem::FiniteElementSpace &>( space ), 4, coordinates.get() )
			     && domainLoops.integrateIntegrand( view, table, potentialGf, 0, perElement ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( potentialGf.HostRead() );
				countedHostRead( perElement, __LINE__ );
				double total = 0.0;
				for ( int e = 0; e < perElement.Size(); ++e )
					total += perElement( e );
				return total;
			}
		}

		// The host loop, the kernel's arithmetic: psi from zero in local-dof
		// order, the partial in double, the elements in order.
		countedHostRead( potentialGf, __LINE__ );
		double total = 0.0;
		mfem::IsoparametricTransformation map;
		mfem::Array<int> dofs;
		mfem::Vector shape, point( 2 );
		mfem::real_t const *const values = potentialGf.HostRead();
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &element = *space.GetFE( e );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get( element.GetGeomType(), 2*element.GetOrder() + 4 );
			mesh.GetElementTransformation( e, &map );
			space.GetElementDofs( e, dofs );
			shape.SetSize( element.GetDof() );
			double partial = 0.0;
			/*
			 * ON THE RESIDUAL'S RULE where it certifies the element cut, the
			 * integrand at its inside points: the plasma the residual
			 * integrates (EDGE-NEWTON-PLAN.md section 5.1). The integrand's
			 * own Psi > 0 holds there but within round-off of the edge.
			 * TODO(CE-6): K3; the cut path is host-only until then.
			 */
			{
				mfem::Vector elfun( dofs.Size() );
				for ( int j = 0; j < dofs.Size(); ++j )
					elfun( j ) = values[ dofs[ j ] ];
				CutQuadrature< mfem::real_t > cut;
				if ( cutRuleAt( e, elfun, cut ) )
				{
					mfem::IntegrationPoint at;
					for ( auto const &p : cut.inside )
					{
						at.Set2( p.x, p.y );
						map.SetIntPoint( &at );
						element.CalcShape( at, shape );
						map.Transform( at, point );
						mfem::real_t const r = point( 0 );
						if ( !( r > mfem::real_t( 0 ) ) )
							continue;
						partial += static_cast<double>( p.weight*map.Weight() )
						           *static_cast<double>( psiIntegrand( view, knots.data(), shape*elfun )/r );
					}
					total += partial;
					continue;
				}
			}
			for ( int q = 0; q < rule.GetNPoints(); ++q )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( q );
				map.SetIntPoint( &ip );
				element.CalcShape( ip, shape );
				map.Transform( ip, point );
				mfem::real_t psi = mfem::real_t( 0 );
				for ( int j = 0; j < dofs.Size(); ++j )
					psi += shape( j )*values[ dofs[ j ] ];
				mfem::real_t const r = point( 0 );
				if ( !( r > mfem::real_t( 0 ) ) )
					continue;
				mfem::real_t const w = ip.weight*map.Weight();
				partial += static_cast<double>( w )*static_cast<double>( psiIntegrand( view, knots.data(), psi )/r );
			}
			total += partial;
		}
		return total;
	}

	void GradShafranovSolver::assemblePsiIntegrandColumn( mfem::Vector const &state, PsiIntegrand const &f,
	                                                      mfem::Vector &out )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::assemblePsiIntegrandColumn: there is no "
			                        "solve to differentiate at yet" );
		PsiIntegrandView view{};
		std::vector<KnotView> knots;
		if ( !integrandView( f, view, knots ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::assemblePsiIntegrandColumn: the "
			                             "integrand has no POD form" );
		// THE DEVICE FORM: the plasma loops' kernel with the integrand. M-386.
		if ( devicePointRoutesAllowed && mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
		     && !reactionStabilization )
		{
			SourceView source{};
			mfem::Array<KnotView> table( static_cast<int>( knots.size() ) );
			for ( std::size_t k = 0; k < knots.size(); ++k )
				table[ static_cast<int>( k ) ] = knots[ k ];
			if ( plasmaLoopsAvailable( source )
			     && plasmaLoops.scatterIntegrand( view, table, npcConstants, state, blockOffsets[ 1 ], out ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( state.HostRead() );
				static_cast<void>( out.HostRead() );
				return;
			}
		}
		// The host loop, on the same arithmetic, into a column zeroed on the
		// host whatever its UseDevice() says.
		out.SetSize( state.Size() );
		{
			mfem::real_t *const host = out.HostWrite();
			std::fill( host, host + out.Size(), mfem::real_t( 0 ) );
		}
		std::vector<mfem::Vector *> columns{ &out };
		/*
		 * ON THE CUT RULE, the integrand at the inside points, ungated, and
		 * nothing outside the plasma; no edge part, since a column moves no
		 * edge. A row that is this integral's derivative in the state carries
		 * one, assemblePsiIntegrandEdge()'s (EDGE-NEWTON-PLAN.md section 1.5).
		 */
		CutReading reading;
		reading.inside = [ &view, &knots ]( double, double, double psi, double *g )
		{
			g[ 0 ] = static_cast<double>( psiIntegrand( view, knots.data(), static_cast<mfem::real_t>( psi ), false ) );
			return true;
		};
		addSourceColumns( state, 1,
			[ &view, &knots ]( double, double, double psi, double *g )
			{
				g[ 0 ] = static_cast<double>( psiIntegrand( view, knots.data(), static_cast<mfem::real_t>( psi ) ) );
				return true;
			}, columns, nullptr, &reading );
	}

	void GradShafranovSolver::assemblePsiIntegrandEdge( mfem::Vector const &state, PsiIntegrand const &f,
	                                                    mfem::Vector &out, double &againstBoundary ) const
	{
		/*
		 * THE EDGE'S PART OF int_{Omega_p} f( Psi )/R's DERIVATIVE: the edge
		 * moves outward at V_n = s( dpsi_h - dpsi_b )/|grad psi_h|, so the
		 * integral gains int_Gamma f( 0+ ) V_n/R ds, a covector
		 * + s int f( 0+ ) phi_j/( R |grad psi_h| ) on the cut elements'
		 * potential dofs and its sum's negative against psi_b
		 * (EDGE-NEWTON-PLAN.md section 1.5). Zero where the cut rule is not in
		 * force, where the support's edge is a quadrature's and has no
		 * derivative. TODO(CE-6): host only.
		 */
		out.SetSize( state.Size() );
		{
			mfem::real_t *const host = out.HostWrite();
			std::fill( host, host + out.Size(), mfem::real_t( 0 ) );
		}
		againstBoundary = 0.0;
		if ( sourceIntegrator == nullptr || !sourceIntegrator->cutRuleApplies() )
			return;
		PsiIntegrandView view{};
		std::vector<KnotView> knots;
		if ( !integrandView( f, view, knots ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::assemblePsiIntegrandEdge: the "
			                             "integrand has no POD form" );
		countedHostRead( state, __LINE__ );
		mfem::real_t const edgeValue = psiIntegrand( view, knots.data(), view.psiBoundary, false );
		std::function< double( double, double ) > const edge = [ edgeValue ]( double, double )
		{
			return static_cast< double >( edgeValue );
		};
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;
			mfem::Array< int > dofs;
			potentialFes->GetElementDofs( e, dofs );
			mfem::Vector elfun;
			CutQuadrature< mfem::real_t > cut;
			if ( !borderCutElement( state, e, dofs, elfun, cut ) )
				continue;
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector local( dofs.Size() );
			local = 0.0;
			double total = 0.0;
			sourceIntegrator->integrateCutBorder( *potentialFes->GetFE( e ), tr, elfun, cut,
				[]( double, double, double ) { return 0.0; }, &edge, local, total );
			for ( int j = 0; j < dofs.Size(); ++j )
				out( potentialStart + dofs[ j ] ) += local( j );
			againstBoundary -= total;
		}
	}

	bool GradShafranovSolver::pointRouteOpen() const
	{
		return devicePointRoutesAllowed && potentialFes
		       && mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
		       && !reactionStabilization
		       && plasmaLoops.prepare( *potentialFes, sourceQuadratureExtra, coordinates.get() );
	}

	double GradShafranovSolver::integrateOverDomain(
		std::function<double( double radius, double z, double psi )> const &integrand ) const
	{
		mfem::FiniteElementSpace const &space = *potentialGf.FESpace();
		mfem::Mesh &mesh = *space.GetMesh();
		countedHostRead( potentialGf, __LINE__ );

		/*
		 * ONE PARTIAL PER ELEMENT, SUMMED IN ELEMENT ORDER IN DOUBLE, on both
		 * routes, so that they differ only where their points do.
		 *
		 * THE DEVICE ROUTE TAKES THE POINTS FROM A KERNEL: the potential at
		 * every point of this rule, 2 p + 4, beside the tables' radius and
		 * weight, which is the geometry and the shapes the host loop spends
		 * its time on; the integrand, a std::function, is evaluated here. The
		 * tables are DevicePlasmaLoops' at two orders above the field's,
		 * which is this rule where the map is affine (OrderW() zero), and the
		 * route is refused elsewhere (M-386).
		 */
		int const elements = mesh.GetNE();
		if ( devicePointRoutesAllowed && elements > 0
		     && mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			mfem::IsoparametricTransformation first;
			mesh.GetElementTransformation( 0, &first );
			mfem::Vector psiAt;
			mfem::Vector const *radiusAt = nullptr;
			mfem::Vector const *zAt = nullptr;
			mfem::Vector const *weightAt = nullptr;
			int perElement = 0;
			if ( first.OrderW() == 0
			     && domainLoops.prepare( const_cast<mfem::FiniteElementSpace &>( space ), 4, coordinates.get() )
			     && domainLoops.pointValues( potentialGf, 0, psiAt, radiusAt, zAt, weightAt, perElement ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( potentialGf.HostRead() );
				countedHostRead( psiAt, __LINE__ );
				mfem::real_t const *const psiHost = psiAt.HostRead();
				mfem::real_t const *const radiusHost = radiusAt->HostRead();
				mfem::real_t const *const zHost = zAt->HostRead();
				mfem::real_t const *const weightHost = weightAt->HostRead();
				double total = 0.0;
				for ( int e = 0; e < elements; ++e )
				{
					double partial = 0.0;
					for ( int q = 0; q < perElement; ++q )
					{
						std::size_t const at = static_cast<std::size_t>( e )*static_cast<std::size_t>( perElement )
						                       + static_cast<std::size_t>( q );
						partial += static_cast<double>( weightHost[ at ] )
						           *integrand( radiusHost[ at ], zHost[ at ], psiHost[ at ] );
					}
					total += partial;
				}
				return total;
			}
		}

		double total = 0.0;
		mfem::IsoparametricTransformation map;
		mfem::DofTransformation doftrans;
		mfem::Array<int> dofs;
		mfem::Vector shape, values;
		mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
		for ( int e = 0; e < elements; ++e )
		{
			mfem::FiniteElement const &element = *space.GetFE( e );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get(
				element.GetGeomType(), 2*element.GetOrder() + 4 );
			mesh.GetElementTransformation( e, &map );
			space.GetElementDofs( e, dofs, doftrans );
			potentialGf.GetSubVector( dofs, values );
			shape.SetSize( element.GetDof() );
			double partial = 0.0;
			for ( int q = 0; q < rule.GetNPoints(); ++q )
			{
				mfem::IntegrationPoint const &point = rule.IntPoint( q );
				map.SetIntPoint( &point );
				element.CalcShape( point, shape );
				mfem::Vector here( coordinates, mesh.SpaceDimension() );
				map.Transform( point, here );
				partial += static_cast<double>( point.weight*map.Weight() )
				           *integrand( here( 0 ), here( 1 ), shape*values );
			}
			total += partial;
		}
		return total;
	}

	double GradShafranovSolver::plasmaCurrentSensitivity() const
	{
		return currentSensitivityValue;
	}

	void GradShafranovSolver::setXPointMeritWeight( double weight )
	{
		if ( !( weight > 0.0 ) || !std::isfinite( weight ) )
			throw std::invalid_argument( "meq::GradShafranovSolver::setXPointMeritWeight: the weight must be finite and positive" );
		xPointMeritWeightValue = weight;
	}

	double GradShafranovSolver::xPointMeritWeight() const
	{
		return xPointMeritWeightValue;
	}

	void GradShafranovSolver::setXPointRelocationCap( double length )
	{
		if ( !( length >= 0.0 ) || !std::isfinite( length ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::setXPointRelocationCap: the cap is a "
				"distance in metres and must be finite and non-negative, got "
				+ std::to_string( length ) + "; zero turns it off" );
		xPointCapValue = length;
	}

	double GradShafranovSolver::xPointRelocationCap() const
	{
		return xPointCapValue;
	}

	long GradShafranovSolver::xPointCapRejections() const
	{
		return xPointCapRejectionCount;
	}

	void GradShafranovSolver::setFreeCurrents( std::shared_ptr< CoilSet > coils,
	                                           std::vector< FreeCircuit > circuits,
	                                           std::vector< double > regularisation )
	{
		char const *const where = "meq::GradShafranovSolver::setFreeCurrents: ";
		auto refuse = [ & ]( std::string const &why )
		{
			throw std::invalid_argument( std::string( where ) + why );
		};

		if ( !coils )
			refuse( "the coil set is null; it must be the set the source carries" );
		if ( circuits.empty() )
			refuse( "no circuit was given; clearInverse() is how to pose the "
			        "forward problem" );
		if ( !regularisation.empty() && regularisation.size() != circuits.size() )
			refuse( "there are " + std::to_string( regularisation.size() )
			        + " regularisation weights for "
			        + std::to_string( circuits.size() )
			        + " circuits; give one per circuit or none" );
		for ( double gamma : regularisation )
			if ( !( gamma >= 0.0 ) || !std::isfinite( gamma ) )
				refuse( "every regularisation weight must be finite and "
				        "non-negative, got " + std::to_string( gamma ) );

		std::vector< int > owner( coils->size(), -1 );
		std::vector< double > seeds;
		for ( std::size_t k = 0; k < circuits.size(); ++k )
		{
			FreeCircuit const &circuit = circuits[ k ];
			std::string const label = circuit.name.empty()
			                          ? "circuit " + std::to_string( k )
			                          : "circuit " + circuit.name;
			if ( circuit.coils.empty() )
				refuse( label + " has no member coils" );
			if ( circuit.multipliers.size() != circuit.coils.size() )
				refuse( label + " has " + std::to_string( circuit.coils.size() )
				        + " coils and " + std::to_string( circuit.multipliers.size() )
				        + " multipliers" );
			for ( std::size_t m = 0; m < circuit.coils.size(); ++m )
			{
				std::size_t const index = circuit.coils[ m ];
				double const multiplier = circuit.multipliers[ m ];
				if ( index >= coils->size() )
					refuse( label + " names coil " + std::to_string( index )
					        + " of a set of " + std::to_string( coils->size() ) );
				if ( owner[ index ] >= 0 )
					refuse( label + " names coil " + std::to_string( index )
					        + ", which another circuit already carries; one coil "
					          "is on one supply" );
				owner[ index ] = static_cast< int >( k );
				if ( !( multiplier != 0.0 ) || !std::isfinite( multiplier ) )
					refuse( label + " gives coil " + std::to_string( index )
					        + " a multiplier of " + std::to_string( multiplier )
					        + "; it must be finite and non-zero" );
			}

			// THE SEED, AND EVERY MEMBER MUST AGREE ON IT. A circuit is one
			// current, so a set whose members do not carry one I between them
			// is not the circuit the caller described -- and adopting the first
			// member's would silently move the others at the first step.
			double const seed = coils->coil( circuit.coils[ 0 ] ).current()
			                    /circuit.multipliers[ 0 ];
			for ( std::size_t m = 1; m < circuit.coils.size(); ++m )
			{
				double const carried = coils->coil( circuit.coils[ m ] ).current();
				double const wanted = circuit.multipliers[ m ]*seed;
				if ( std::abs( carried - wanted )
				     > 1.0e-12*std::max( std::abs( carried ), std::abs( wanted ) ) )
					refuse( label + "'s coil " + std::to_string( circuit.coils[ m ] )
					        + " carries " + std::to_string( carried )
					        + " A where its multiplier and the first member "
					          "give " + std::to_string( wanted ) + " A" );
			}
			seeds.push_back( seed );
		}

		freeCoilSet = std::move( coils );
		freeCircuitList = std::move( circuits );
		freeCircuitCurrentValues = std::move( seeds );
		freeCircuitRegularisation = regularisation.empty()
			? std::vector< double >( freeCircuitList.size(), 0.0 )
			: std::move( regularisation );
		inverseRankValue = 0;
		inverseNullityValue = 0;
		inverseSingularValueList.clear();
	}

	void GradShafranovSolver::addIsofluxTarget( double r1, double z1,
	                                            double r2, double z2 )
	{
		if ( !std::isfinite( r1 ) || !std::isfinite( z1 )
		     || !std::isfinite( r2 ) || !std::isfinite( z2 ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::addIsofluxTarget: every coordinate "
				"must be finite" );
		if ( r1 == r2 && z1 == z2 )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::addIsofluxTarget: the two points "
				"coincide, so the row is identically zero and constrains "
				"nothing" );
		inverseTargetList.push_back(
			InverseTarget{ TargetKind::Isoflux, r1, z1, r2, z2 } );
		targetResidualValues.clear();
	}

	void GradShafranovSolver::addXPointTarget( double radius, double z )
	{
		if ( !std::isfinite( radius ) || !std::isfinite( z ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::addXPointTarget: the point must be "
				"finite" );
		inverseTargetList.push_back(
			InverseTarget{ TargetKind::XPoint, radius, z, 0.0, 0.0 } );
		targetResidualValues.clear();
	}

	void GradShafranovSolver::addCriticalPointTarget( double radius, double z )
	{
		if ( !std::isfinite( radius ) || !std::isfinite( z ) )
			throw std::invalid_argument(
				"meq::GradShafranovSolver::addCriticalPointTarget: the point "
				"must be finite" );
		inverseTargetList.push_back(
			InverseTarget{ TargetKind::CriticalPoint, radius, z, 0.0, 0.0 } );
		targetResidualValues.clear();
	}

	void GradShafranovSolver::clearInverse()
	{
		freeCoilSet.reset();
		freeCircuitList.clear();
		freeCircuitCurrentValues.clear();
		freeCircuitRegularisation.clear();
		inverseTargetList.clear();
		targetResidualValues.clear();
		inverseRankValue = 0;
		inverseNullityValue = 0;
		inverseSingularValueList.clear();
	}

	bool GradShafranovSolver::inverseIsPosed() const
	{
		return !freeCircuitList.empty();
	}

	std::vector< double > GradShafranovSolver::freeCircuitCurrents() const
	{
		return freeCircuitCurrentValues;
	}

	std::vector< double > GradShafranovSolver::targetResiduals() const
	{
		return targetResidualValues;
	}

	int GradShafranovSolver::inverseRank() const
	{
		return inverseRankValue;
	}

	int GradShafranovSolver::inverseNullity() const
	{
		return inverseNullityValue;
	}

	std::vector< double > GradShafranovSolver::inverseSingularValues() const
	{
		return inverseSingularValueList;
	}

	bool GradShafranovSolver::inverseTargetsMet() const
	{
		return inverseTargetsMetValue;
	}

	void GradShafranovSolver::applyFreeCircuitCurrents()
	{
		setCircuitCurrents( *freeCoilSet, freeCircuitList,
		                    freeCircuitCurrentValues );
	}

	void GradShafranovSolver::setLineSearchMerit( LineSearchMerit choice )
	{
		lineSearchMeritChoice = choice;
	}

	GradShafranovSolver::LineSearchMerit
	GradShafranovSolver::lineSearchMerit() const
	{
		return lineSearchMeritChoice;
	}


	/*
	 * XP-1: THE PLASMA IS A CONNECTED SET AND `{ Psi > 0 }` IS NOT.
	 *
	 * The pointwise support test lives in meq::NormalisedSource, which is
	 * MFEM-free and knows nothing of a mesh. The connectivity is element
	 * adjacency, which is the mesh's alone. So the split is: the source keeps
	 * the value test, the solver owns the fill, and meq::SourceIntegrator
	 * applies the fill's answer element by element -- reading
	 * NormalisedSource::fOutsidePlasma() where the fill did not reach, because a
	 * coil is not confined to the plasma and zeroing the sum there would switch
	 * off every conductor in the machine.
	 */

	void GradShafranovSolver::setPlasmaConnectivity( PlasmaConnectivity choice )
	{
		connectivityChoice = choice;
		if ( choice == PlasmaConnectivity::Pointwise )
			plasmaComponentMask.clear();
	}

	GradShafranovSolver::PlasmaConnectivity
	GradShafranovSolver::plasmaConnectivity() const
	{
		return connectivityChoice;
	}

	bool GradShafranovSolver::plasmaComponentWanted() const
	{
		// A fill is meaningless without a moving support: with the pointwise
		// test off, F is evaluated everywhere and every element carries plasma
		// by definition.
		if ( connectivityChoice != PlasmaConnectivity::Component
		     || normalisedSource == nullptr
		     || !normalisedSource->plasmaSupport() )
			return false;

		/*
		 * **AND NOT ON A MIRROR'S BOX, AS A STATED BRANCH RATHER THAN A FLAG
		 * THAT HAPPENS TO BE FALSE.**
		 *
		 * The fill exists because `{ Psi > 0 }` is a level set and not a
		 * plasma: it seeds at the magnetic axis and keeps the connected
		 * component around it. A mirror has no axis to seed from, and its
		 * flux-labelled annulus is connected THROUGH THE TUBE to the ends of
		 * the machine, so a fill would neither start nor stop where it should.
		 * PlasmaSupportShape::Box removes the question instead of answering
		 * it: bounded in Psi on both sides and in `|z|`, the support is
		 * pointwise and needs no seed and no component.
		 *
		 * Written as a switch with no default so that a third shape has to
		 * say which way it goes. MirrorSupport's
		 * theElementFillIsOffOnAMirrorsBox asserts both arms -- the box builds
		 * no mask and the one-sided control on the same field does -- because CLAUDE_FB.md records this fill being silently off
		 * as a real defect once already.
		 */
		switch ( normalisedSource->plasmaSupportShape() )
		{
			case PlasmaSupportShape::OneSided:
				return true;
			case PlasmaSupportShape::Box:
				return false;
		}
		throw std::logic_error( "meq::GradShafranovSolver::plasmaComponentWanted: unknown plasma support shape" );
	}

	void GradShafranovSolver::buildPlasmaAdjacency()
	{
		// THE ELEMENT COUNT IS THE GUARD, not a flag alone. An adaptive cycle
		// refines the mesh this solver holds BY REFERENCE, and a cached
		// adjacency would then describe a graph that no longer exists -- every
		// index in it still valid, every one of them wrong. That is the shape of
		// silent-wrong-answer this file catalogues, so it is checked rather than
		// left to a caller remembering to rebuild.
		if ( plasmaAdjacencyBuilt
		     && plasmaComponentMask.nodeCount() == mesh.GetNE() )
			return;
		plasmaComponentMask.clear();

		// FACE neighbours, which is the whole content of the prediction
		// that holds: two lobes meeting at a VERTEX are not adjacent here, so
		// the fill cannot leak diagonally across a saddle the way a uniform-grid
		// fill does and freegs4e's core_mask has to block against.
		// mfem::Mesh::ElementToElementTable is exactly that graph.
		mfem::Table const &neighbours = mesh.ElementToElementTable();
		int const elements = mesh.GetNE();

		std::vector< int > offsets;
		std::vector< int > list;
		offsets.reserve( static_cast< std::size_t >( elements ) + 1 );
		offsets.push_back( 0 );

		for ( int e = 0; e < elements; ++e )
		{
			int const *row = neighbours.GetRow( e );
			int const size = neighbours.RowSize( e );
			for ( int i = 0; i < size; ++i )
				// A boundary face has no neighbour and MFEM writes a negative
				// entry rather than omitting it.
				if ( row[ i ] >= 0 )
					list.push_back( row[ i ] );
			offsets.push_back( static_cast< int >( list.size() ) );
		}

		plasmaComponentMask.setAdjacency( std::move( offsets ), std::move( list ) );

		// AND THE EXCLUSION IS REBUILT WITH IT, for the reason the adjacency is:
		// an adaptive cycle refines the mesh this solver holds BY REFERENCE, so
		// a cached per-element mask describes a mesh that no longer exists --
		// every index still in range and every one of them wrong.
		refreshPlasmaExclusion();
		plasmaAdjacencyBuilt = true;
	}

	void GradShafranovSolver::setPlasmaSupportFrozen( bool frozen )
	{
		plasmaSupportFrozenValue = frozen;
	}

	bool GradShafranovSolver::plasmaSupportFrozen() const
	{
		return plasmaSupportFrozenValue;
	}

	int GradShafranovSolver::midplaneGaugeRefreshes() const
	{
		return midplaneRefreshCount;
	}

	bool GradShafranovSolver::midplaneReference( int element, double radius,
	                                             mfem::IntegrationPoint &reference ) const
	{
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		thread_local mfem::IsoparametricTransformation scratch;
		mesh.GetElementTransformation( element, &scratch );
		mfem::InverseElementTransformation inverse( &scratch );
		// UNPROJECTED, for locateFieldPoint()'s reason: the default clamps, and
		// a clamped point reads as inside wherever it is.
		inverse.SetSolverType( mfem::InverseElementTransformation::Newton );
		mfem::Vector point( 2 );
		point( 0 ) = radius;
		point( 1 ) = 0.0;
		return inverse.Transform( point, reference ) == mfem::InverseElementTransformation::Inside;
	}

	void GradShafranovSolver::buildMidplaneRuns()
	{
		if ( !midplaneRunStart.empty() )
			return;

		/*
		 * THE ELEMENTS ALONG z = 0, ONCE PER SOLVE: a fine sampling located in
		 * one batch by meq::PointLocator's bin grid, compressed into runs, and
		 * each run's start then bisected onto the face where the midplane
		 * enters it. The runs are the PANELS the flux is integrated over, so
		 * each must lie in one element: a panel straddling a face would
		 * integrate one element's polynomial across another's.
		 */
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Vector lower, upper;
		mesh.GetBoundingBox( lower, upper );
		midplaneRMin = std::max( 0.0, static_cast<double>( lower( 0 ) ) );
		midplaneRMax = upper( 0 );

		int const count = 16384;
		mfem::Vector positions( 2*count );
		for ( int i = 0; i < count; ++i )
		{
			positions( i ) = midplaneRMin + ( midplaneRMax - midplaneRMin )*i/( count - 1.0 );
			positions( count + i ) = 0.0;
		}
		PointLocator locator( mesh );
		locator.locate( positions );
		double previous = -1.0;
		for ( int i = 0; i < count; ++i )
		{
			if ( locator.codes()[ i ] == 2 )
				continue;
			int const element = locator.elements()[ i ];
			if ( midplaneRunElement.empty() || midplaneRunElement.back() != element )
			{
				double start = positions( i );
				if ( !midplaneRunElement.empty() && previous >= 0.0 )
				{
					// The face lies between the last sample of the run before
					// and this one: bisect on membership of the element before.
					double lo = previous, hi = start;
					mfem::IntegrationPoint reference;
					for ( int k = 0; k < 60 && hi - lo > 4.0*std::numeric_limits<double>::epsilon()*hi; ++k )
					{
						double const mid = 0.5*( lo + hi );
						( midplaneReference( midplaneRunElement.back(), mid, reference ) ? lo : hi ) = mid;
					}
					start = hi;
				}
				midplaneRunStart.push_back( start );
				midplaneRunElement.push_back( element );
			}
			previous = positions( i );
		}
		if ( midplaneRunStart.empty() )
			throw std::runtime_error( "meq::GradShafranovSolver: the midplane gauge reads z = 0, and no point of z = 0 lies in the mesh" );
		midplaneRunEnd = previous;
	}

	MidplaneField GradShafranovSolver::midplaneFieldOf( mfem::Vector const &state ) const
	{
		// Public, so a caller can arrive before any run exists.
		if ( midplaneRunStart.empty() )
			throw std::logic_error( "meq::GradShafranovSolver::midplaneFieldOf: the runs along z = 0 are not built; a solve that reads the midplane, or midplaneField(), builds them" );
		/*
		 * THE FLUX ALONG z = 0 IS INTEGRATED FROM THE SOLVED q, NOT READ OFF
		 * psi_h, AND THAT IS MEASURED RATHER THAN A PREFERENCE.
		 *
		 * dpsi/dR = R q_R, q = grad_bar( psi )/R, and DarcyForm's flux block
		 * holds -q -- the sign refreshXPoint() undoes the same way. psi_h is
		 * discontinuous between elements, and on the mirror's level-0 mesh at
		 * k = 3 it jumps by 1.3e-03 Wb/rad across a face -- the plasma's own
		 * flux is 8.7e-04 -- with a slope within an element 30% off R q_R. A
		 * crossing table read off psi_h then has knot values its own slopes
		 * disagree with by 100%, and a midplane-gauged source evaluated on it
		 * moves by that much every time the table is refreshed. So psi along
		 * the midplane is
		 *
		 *     psi( R ) = psi_h( R_start ) + int_{R_start}^{R} r q_R( r ) dr + psi_c( R ),
		 *
		 * continuous, with dpsi/dR EXACTLY the slope handed back, element by
		 * element by Gauss-Legendre over the panels buildMidplaneRuns() bisected
		 * onto the faces. It differs from psi_h by psi_h's own error, which
		 * falls at the method's rate. psi_c is exact, as the label rows read it.
		 *
		 * The panel sums are taken once here, per state, and the field reads
		 * them; the scratch is the field's own, so it can be copied and called
		 * without touching the solver's state.
		 */
		std::shared_ptr<mfem::Vector> fluxShape = std::make_shared<mfem::Vector>();
		std::shared_ptr<mfem::Array<int>> fluxDofs = std::make_shared<mfem::Array<int>>();
		auto qR = [ this, &state, fluxShape, fluxDofs ]( int element, double radius ) -> double
		{
			mfem::IntegrationPoint reference;
			midplaneReference( element, radius, reference );
			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			fluxShape->SetSize( fluxFe->GetDof() );
			fluxFe->CalcShape( reference, *fluxShape );
			fluxFes->GetElementDofs( element, *fluxDofs );
			fluxFes->DofsToVDofs( 0, *fluxDofs );
			double value = 0.0;
			for ( int i = 0; i < fluxDofs->Size(); ++i )
				value -= ( *fluxShape )( i )*state( ( *fluxDofs )[ i ] );
			return value;
		};

		mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::SEGMENT,
			2*( order() + 1 ) + 3 );
		auto integral = [ qR, &rule ]( int element, double from, double to )
		{
			double sum = 0.0;
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				double const r = from + ( to - from )*rule.IntPoint( i ).x;
				sum += rule.IntPoint( i ).weight*r*qR( element, r );
			}
			return sum*( to - from );
		};

		// The anchor: psi_h at the first panel's start, inside its element.
		double anchor = 0.0;
		{
			int const element = midplaneRunElement.front();
			mfem::IntegrationPoint reference;
			midplaneReference( element, midplaneRunStart.front(), reference );
			mfem::FiniteElement const *potentialFe = potentialFes->GetFE( element );
			mfem::Vector shape( potentialFe->GetDof() );
			potentialFe->CalcShape( reference, shape );
			mfem::Array<int> dofs;
			potentialFes->GetElementDofs( element, dofs );
			for ( int i = 0; i < dofs.Size(); ++i )
				anchor += shape( i )*state( blockOffsets[ 1 ] + dofs[ i ] );
		}
		std::vector<double> cumulative( midplaneRunStart.size() );
		cumulative[ 0 ] = anchor;
		for ( std::size_t i = 0; i + 1 < midplaneRunStart.size(); ++i )
			cumulative[ i + 1 ] = cumulative[ i ] + integral( midplaneRunElement[ i ],
				midplaneRunStart[ i ], midplaneRunStart[ i + 1 ] );

		return [ this, qR, integral, cumulative ]( double radius, double &psi, double &dPsiDR ) -> bool
		{
			if ( !( radius >= midplaneRunStart.front() && radius <= midplaneRunEnd ) )
				return false;
			std::size_t const run = static_cast<std::size_t>(
				std::upper_bound( midplaneRunStart.begin(), midplaneRunStart.end(), radius )
				- midplaneRunStart.begin() - 1 );
			int const element = midplaneRunElement[ run ];
			psi = cumulative[ run ] + integral( element, midplaneRunStart[ run ], radius )
			      + conductorPsi( radius, 0.0 );
			dPsiDR = radius*qR( element, radius );
			if ( conductorFieldSet && radius > 0.0 )
			{
				double gradR = 0.0, gradZ = 0.0;
				conductorFieldSet->gradPsi( radius, 0.0, gradR, gradZ );
				dPsiDR += gradR;
			}
			return true;
		};
	}

	MidplaneField GradShafranovSolver::vacuumMidplaneField( double &rMin, double &rMax,
	                                                        double &psiAxis,
	                                                        double &psiBoundary )
	{
		if ( !conductorFieldSet )
			throw std::logic_error( "meq::GradShafranovSolver::vacuumMidplaneField: the vacuum is "
				"read as the subtracted conductors' own field psi_c, and no conductor field is set. "
				"With the coils meshed the vacuum is a solve of its own, and a curve taken from "
				"anything else -- the starting guess, a previous answer -- would make what the "
				"profiles mean depend on it; setConductorField() first" );
		if ( !axisFluxPointIsSet || axisConstraintChoice != AxisConstraint::PrescribedPoint )
			throw std::logic_error( "meq::GradShafranovSolver::vacuumMidplaneField: the vacuum's "
				"labels are psi_c at the two label points, and psi_ax is not pinned at a prescribed "
				"one; setAxisFluxPoint() and AxisConstraint::PrescribedPoint, the box's pairing" );
		if ( !boundaryFluxIsUnknown || xPointIsUnknown
		     || limiterConstraintChoice != LimiterConstraint::ExactPoint )
			throw std::logic_error( "meq::GradShafranovSolver::vacuumMidplaneField: the vacuum's "
				"labels are psi_c at the two label points, and psi_bnd is not pinned at a prescribed "
				"one; setBoundaryFluxPoint(), the box's pairing" );

		/*
		 * A ZERO REMAINDER THROUGH midplaneFieldOf(), so the vacuum is read by
		 * the same integration the midplane gauge reads every iterate by: the
		 * anchor and every panel are zero and what is left is psi_c and its
		 * gradient, exactly. The labels are what the label rows read on the
		 * same state, the remainder's polynomial at each point -- zero -- plus
		 * psi_c there.
		 */
		buildMidplaneRuns();
		midplaneVacuumState.SetSize( blockOffsets.Last() );
		midplaneVacuumState = 0.0;
		rMin = midplaneRMin;
		rMax = midplaneRMax;
		psiAxis = conductorPsi( axisFluxR, axisFluxZ );
		psiBoundary = conductorPsi( boundaryFluxR, boundaryFluxZ );
		return midplaneFieldOf( midplaneVacuumState );
	}

	void GradShafranovSolver::installVacuumGauge()
	{
		if ( !normalisedSource || !normalisedSource->readsVacuumMidplane() )
			return;

		double rMin = 0.0, rMax = 0.0, psiAxis = 0.0, psiBoundary = 0.0;
		MidplaneField const vacuum = vacuumMidplaneField( rMin, rMax, psiAxis, psiBoundary );
		normalisedSource->setVacuumMidplaneField( vacuum, rMin, rMax, psiAxis, psiBoundary );
		++vacuumInstallCount;
	}

	int GradShafranovSolver::vacuumGaugeInstalls() const
	{
		return vacuumInstallCount;
	}

	MidplaneField GradShafranovSolver::midplaneField( double &rMin, double &rMax )
	{
		buildMidplaneRuns();
		countedHostRead( solution, __LINE__ );
		rMin = midplaneRMin;
		rMax = midplaneRMax;
		return midplaneFieldOf( solution );
	}

	void GradShafranovSolver::setMidplaneGaugeKnots( int knots )
	{
		if ( knots < 4 )
			throw std::invalid_argument( "meq::GradShafranovSolver::setMidplaneGaugeKnots: at least four knots, which the not-a-knot interpolant needs" );
		midplaneGaugeKnotCount = knots;
	}

	int GradShafranovSolver::midplaneGaugeKnots() const
	{
		return midplaneGaugeKnotCount;
	}

	void GradShafranovSolver::setMidplaneCrossingInitial( std::shared_ptr<Profile const> crossing )
	{
		midplaneCrossingStart = std::move( crossing );
	}

	std::vector<double> const &GradShafranovSolver::midplaneGaugeCrossings() const
	{
		return midplaneGaugeCrossingValues;
	}

	void GradShafranovSolver::setInitialState( mfem::Vector const &state,
	                                           std::vector<double> const &exteriorCoefficients )
	{
		std::size_t const modes = exteriorCoupling
		                          ? static_cast<std::size_t>( exteriorCoupling->modeCount() ) : 0;
		if ( exteriorCoefficients.size() != modes )
			throw std::invalid_argument( "meq::GradShafranovSolver::setInitialState: "
				+ std::to_string( exteriorCoefficients.size() ) + " exterior coefficients for "
				+ std::to_string( modes ) + " modes; set the exterior coupling first" );
		state.HostRead();
		initialStateValue.SetSize( state.Size() );
		initialStateValue = state;
		initialStateCoefficients = exteriorCoefficients;
		initialStateGiven = true;
		prepared = false;
	}

	mfem::Vector const &GradShafranovSolver::state() const
	{
		solution.HostRead();
		return solution;
	}

	void GradShafranovSolver::buildConductorNodalCache()
	{
		/*
		 * psi_c AT EVERY POTENTIAL DOF, ONCE PER MESH.
		 *
		 * The conductor currents do not move during a forward solve, so psi_c
		 * at a fixed point is a precompute whose cost amortises over every
		 * iteration of every support sweep. What forced it now rather than later is that
		 * peakAt() scans the potential block BY RAW INDEX, so a shift computed
		 * per ( element, local dof ) cannot reach it; a table indexed by dof
		 * serves that caller and the element fill alike.
		 *
		 * THE POTENTIAL SPACE IS L2, SO EVERY DOF BELONGS TO EXACTLY ONE
		 * ELEMENT and this walk visits each once. On an H1 space a shared dof
		 * would be written several times with the same value, which is
		 * harmless but would want saying.
		 *
		 * The cache is EMPTY when no conductor field is set, and
		 * conductorPsiAtDof() then returns exactly zero -- so nothing that does
		 * not use the split pays for this or moves by a bit.
		 */
		conductorNodalPsi.clear();
		if ( !conductorFieldSet || !potentialFes )
			return;

		// A LOADED CACHE SHORT-CIRCUITS THE WALK. prepare() calls this on every
		// solve, so without this the file would be read, adopted, and then
		// overwritten by the recompute it exists to avoid -- which would be
		// invisible, the values being equal.
		if ( pendingConductorCache.nodalPsi.size()
		     == static_cast< std::size_t >( potentialFes->GetNDofs() )
		     && pendingConductorCacheStillApplies() )
		{
			conductorNodalPsi = pendingConductorCache.nodalPsi;
			return;
		}

		conductorNodalPsi.assign(
			static_cast< std::size_t >( potentialFes->GetNDofs() ), 0.0 );

		mfem::Array< int > dofs;
		thread_local mfem::IsoparametricTransformation transformation;

		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			potentialFes->GetElementDofs( e, dofs );
			mfem::FiniteElement const *elementFe = potentialFes->GetFE( e );
			mfem::IntegrationRule const &nodes = elementFe->GetNodes();

			mesh.GetElementTransformation( e, &transformation );

			for ( int i = 0; i < dofs.Size(); ++i )
			{
				mfem::IntegrationPoint const &ip = nodes.IntPoint( i );
				transformation.SetIntPoint( &ip );

				mfem::real_t coordinates[ 3 ] = { 0.0, 0.0, 0.0 };
				mfem::Vector position( coordinates, 3 );
				transformation.Transform( ip, position );

				int const dof = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				conductorNodalPsi[ static_cast< std::size_t >( dof ) ]
					= conductorFieldSet->psi( position( 0 ), position( 1 ) );
			}
		}
	}

	double GradShafranovSolver::conductorPsiAtDof( int dof ) const
	{
		// Exactly zero with no conductor field, which is what makes every
		// caller unconditional. A coefficient IS the value at its node here --
		// meq's spaces are BasisType::GaussLobatto -- so adding this to a dof
		// coefficient gives the coefficient of the total.
		if ( conductorNodalPsi.empty() )
			return 0.0;

		int const index = dof >= 0 ? dof : -1 - dof;
		return conductorNodalPsi[ static_cast< std::size_t >( index ) ];
	}

	std::uint64_t GradShafranovSolver::meshDigest() const
	{
		/*
		 * WHERE psi_c WAS EVALUATED, AS ONE NUMBER.
		 *
		 * The quadrature points and the dof positions are both images of
		 * reference points under the element transformation, so what decides
		 * them is the geometry: the vertices, which element owns which of
		 * them, and -- on a curved mesh -- the nodal field that supersedes the
		 * vertices entirely.
		 *
		 * THE NODES ARE NOT OPTIONAL AND THIS IS THE ONE EASY THING TO MISS.
		 * A mesh whose Nodes have been deformed keeps its ORIGINAL vertices,
		 * which CLAUDE.md records under `GridSampler`'s affine fast path: MFEM
		 * lets a caller move the geometry through the nodes and leaves the
		 * vertex array behind. Digesting the vertices alone would therefore
		 * give one number for two different geometries, which is the exact
		 * shape of a cache that is silently wrong.
		 *
		 * The attributes go in because they decide which elements a source is
		 * restricted to, and the boundary attributes because they decide which
		 * faces carry which datum. Neither moves a quadrature point, but both
		 * are free and a cache is refused rather than adapted.
		 */
		std::uint64_t digest = digestSeed();

		digest = digestAppend( digest,
		                       static_cast< std::int64_t >( mesh.GetNV() ) );
		digest = digestAppend( digest,
		                       static_cast< std::int64_t >( mesh.GetNE() ) );
		digest = digestAppend( digest,
		                       static_cast< std::int64_t >( mesh.GetNBE() ) );
		digest = digestAppend(
			digest, static_cast< std::int64_t >( mesh.SpaceDimension() ) );

		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			auto const *vertex = mesh.GetVertex( v );
			for ( int d = 0; d < mesh.SpaceDimension(); ++d )
				digest = digestAppend( digest, vertex[ d ] );
		}

		mfem::Array< int > vertices;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mesh.GetElementVertices( e, vertices );
			digest = digestAppend(
				digest, static_cast< std::int64_t >( mesh.GetAttribute( e ) ) );
			for ( int i = 0; i < vertices.Size(); ++i )
				digest = digestAppend(
					digest, static_cast< std::int64_t >( vertices[ i ] ) );
		}

		for ( int b = 0; b < mesh.GetNBE(); ++b )
			digest = digestAppend(
				digest,
				static_cast< std::int64_t >( mesh.GetBdrAttribute( b ) ) );

		if ( mfem::GridFunction const *nodes = mesh.GetNodes() )
		{
			digest = digestAppend(
				digest, static_cast< std::int64_t >( nodes->Size() ) );
			for ( int i = 0; i < nodes->Size(); ++i )
				digest = digestAppend( digest, ( *nodes )( i ) );
		}

		return digest;
	}

	ConductorCacheSignature GradShafranovSolver::conductorCacheSignature() const
	{
		ConductorCacheSignature signature;
		signature.meshDigest = meshDigest();
		signature.conductorDigest
			= conductorFieldSet ? conductorFieldSet->digest() : 0;
		signature.polynomialDegree = orderValue;
		signature.elements = mesh.GetNE();
		signature.potentialDofs
			= potentialFes ? potentialFes->GetNDofs() : 0;
		return signature;
	}

	ConductorCache GradShafranovSolver::conductorCacheSnapshot() const
	{
		// Nothing to store without the split, and an empty cache is what the
		// writer refuses to write -- so a run with no conductors produces no
		// file rather than an empty one that a later run would have to
		// interpret.
		ConductorCache cache;
		if ( !conductorFieldSet )
			return cache;

		cache.signature = conductorCacheSignature();
		cache.nodalPsi = conductorNodalPsi;

		// The critical-point table, whether it was loaded or built this run --
		// it lives on pendingConductorCache either way, which is what lets a
		// run that ADOPTED a cache still write an equivalent one out.
		cache.criticalPotentialPsi = pendingConductorCache.criticalPotentialPsi;
		cache.criticalPotentialOffset
			= pendingConductorCache.criticalPotentialOffset;
		cache.criticalFluxQ = pendingConductorCache.criticalFluxQ;
		cache.criticalFluxUsable = pendingConductorCache.criticalFluxUsable;
		cache.criticalFluxOffset = pendingConductorCache.criticalFluxOffset;
		cache.criticalFluxScale = pendingConductorCache.criticalFluxScale;

		if ( sourceIntegrator )
		{
			cache.quadraturePsi = sourceIntegrator->conductorCacheValues();
			cache.quadratureOffset = sourceIntegrator->conductorCacheOffsets();
		}

		return cache;
	}

	bool GradShafranovSolver::adoptConductorCache( ConductorCache const &cache,
	                                              std::string &reason )
	{
		/*
		 * EVERY CHECK BEFORE ANY WRITE, which is what lets a caller offer a
		 * file it is not sure of. A half-adopted cache -- the nodal values of
		 * one machine beside the quadrature values of another -- is the worst
		 * outcome available here and is the one this ordering forbids.
		 */
		if ( !conductorFieldSet )
		{
			reason = "this solve has no conductor field, so there is no psi_c "
			         "to install. setConductorField() first, or drop the cache.";
			return false;
		}

		if ( !potentialFes )
		{
			reason = "the potential space does not exist yet";
			return false;
		}

		ConductorCacheSignature const mine = conductorCacheSignature();
		std::string const difference = mine.difference( cache.signature );
		if ( !difference.empty() )
		{
			reason = difference;
			return false;
		}

		if ( !cache.consistent() )
		{
			reason = "the cache's arrays do not agree with its own attributes";
			return false;
		}

		if ( !cache.nodalPsi.empty()
		     && cache.nodalPsi.size()
		        != static_cast< std::size_t >( potentialFes->GetNDofs() ) )
		{
			reason = "the cache carries "
			         + std::to_string( cache.nodalPsi.size() )
			         + " nodal values against this space's "
			         + std::to_string( potentialFes->GetNDofs() ) + " dofs";
			return false;
		}

		/*
		 * THE CACHE IS HELD, NOT INSTALLED, AND THAT IS FORCED BY THE ORDERING.
		 *
		 * A caller adopts BEFORE the first solve -- adopting afterwards would
		 * have paid for the rebuild already -- and meq::SourceIntegrator does
		 * not exist until buildForms(), which prepare() runs. So the quadrature
		 * half is stashed and consumed there, and the nodal half by
		 * buildConductorNodalCache(), which prepare() also runs.
		 *
		 * The deferred half can still decline: the quadrature RULE is not
		 * visible from any field of the signature, so buildForms() checks the
		 * offsets against the rule this space would use and falls back to the
		 * ordinary build when they differ. conductorCacheWasAdopted() is how a
		 * caller finds out which happened, and it is a question about the last
		 * prepare() rather than about this call.
		 */
		pendingConductorCache = cache;
		conductorNodalPsi = cache.nodalPsi;

		if ( sourceIntegrator && !cache.quadraturePsi.empty() )
			conductorCacheAdopted = sourceIntegrator->adoptConductorCache(
				*potentialFes, cache.quadraturePsi, cache.quadratureOffset );

		return true;
	}

	bool GradShafranovSolver::conductorCacheWasAdopted() const
	{
		return conductorCacheAdopted;
	}

	void GradShafranovSolver::setInterpolatedConductorFlux( bool interpolate )
	{
		interpolateConductorFlux = interpolate;
	}

	bool GradShafranovSolver::interpolatedConductorFlux() const
	{
		return interpolateConductorFlux;
	}

	bool GradShafranovSolver::pendingConductorCacheStillApplies() const
	{
		if ( pendingConductorCache.empty() )
			return false;

		// The full signature, not the dof count. An adaptive run refines the
		// mesh between cycles WITHOUT rebuilding the solver, so the cheap test
		// would let a cache belonging to the coarse mesh through whenever the
		// refined one happened to land on the same number of dofs -- psi_c at
		// the right count of the wrong points, which is the one failure this
		// whole file is built to make impossible. A digest is a walk over the
		// vertices; the thing it guards is a walk over the quadrature points
		// with an elliptic integral at each.
		return conductorCacheSignature() == pendingConductorCache.signature;
	}

	void GradShafranovSolver::setPlasmaAxisSeed( double radius, double z )
	{
		int element = -1;
		mfem::Vector shape;
		mfem::Array<int> dofs;
		locatePotentialPoint( radius, z, element, shape, dofs );
		plasmaSeedElement = element;
	}

	void GradShafranovSolver::refreshPlasmaComponent( mfem::Vector const &state )
	{
		refreshPlasmaComponentMask( state );
		if ( deviceIntegrandInUse )
			refreshDeviceIntegrandFlags();
	}

	DeviceIntegrandInputs GradShafranovSolver::deviceIntegrandInputs(
		std::vector<int> &flags ) const
	{
		DeviceIntegrandInputs inputs;
		inputs.source = nonlinearSource;

		int const elementTotal = potentialFes ? potentialFes->GetNE() : 0;
		flags.assign( static_cast<std::size_t>( elementTotal ), 1 );
		for ( int e = 0; e < elementTotal; ++e )
			flags[ static_cast<std::size_t>( e ) ] =
				plasmaComponentMask.holds( e ) ? 1 : 0;
		inputs.elementInPlasma = flags.empty() ? nullptr : flags.data();
		inputs.elementCount = elementTotal;

		if ( sourceIntegrator != nullptr
		     && !sourceIntegrator->conductorCacheValues().empty() )
		{
			inputs.conductorValues =
				sourceIntegrator->conductorCacheValues().data();
			inputs.conductorOffsets =
				sourceIntegrator->conductorCacheOffsets().data();
			inputs.conductorValueCount = static_cast<int>(
				sourceIntegrator->conductorCacheValues().size() );
		}
		return inputs;
	}

	void GradShafranovSolver::refreshDeviceIntegrandFlags()
	{
		if ( nonlinearSource == nullptr )
			return;

		/*
		 * THE SAME KNOTS AND COILS THE OPERATOR WAS BUILT WITH, so the
		 * comparison inside refresh() finds them unchanged and only the flags
		 * move -- makeDeviceNPCOperator() builds them by exactly these two
		 * calls. A source with no POD form has no device integrand, and
		 * deviceIntegrandInUse is false before this is reached.
		 */
		SourceView view{};
		std::vector<KnotView> knots;
		std::vector<CoilView> coils;
		mfem::real_t permeability = 0;
		if ( !makePlasmaSourceView( *nonlinearSource, view, knots )
		     || !makeCoilViews( *nonlinearSource, coils, permeability ) )
			return;

		std::vector<int> flags;
		npcConstants.refresh( deviceIntegrandInputs( flags ), knots, coils );
	}

	void GradShafranovSolver::refreshPlasmaComponentMask( mfem::Vector const &state )
	{
		/*
		 * NOT WANTED IS NOT THE SAME AS NOT THERE. A mask filled while the fill
		 * was wanted stays active until something clears it, and holds() then
		 * goes on restricting F to that component -- so a source boxed for a
		 * mirror, or unconfined, after a one-sided fill would be assembled on
		 * a support nobody asked for, with plasmaComponentElements() still
		 * reporting it. setPlasmaConnectivity( Pointwise ) already clears for
		 * this reason; this is the same rule for the two switches that live on
		 * the source. clear() keeps the exclusion, which is about the machine.
		 */
		if ( !plasmaComponentWanted() )
		{
			if ( plasmaComponentMask.active() )
				plasmaComponentMask.clear();
			return;
		}

		buildPlasmaAdjacency();

		// The potential block, wherever it came from. The NPC unknown carries it
		// as its second block; the condensation's unknown is the trace alone, so
		// a caller there hands the recovered potential directly.
		int const potentialSize = potentialFes->GetVSize();
		int potentialStart = 0;
		if ( state.Size() == blockOffsets[ 3 ] )
			potentialStart = blockOffsets[ 1 ];
		else if ( state.Size() != potentialSize )
			throw std::invalid_argument( "meq::GradShafranovSolver::refreshPlasmaComponent: the state must be the full ( flux, potential, trace ) vector or the potential block alone" );

		/*
		 * AND THE HOST HAS TO OWN IT, for refreshXPoint()'s reason: the fill
		 * reads the potential through mfem::Vector::operator(), which is a RAW
		 * accessor that neither syncs nor invalidates, and the state it is
		 * handed is what a device-side solve last wrote. Measured on the DIII-D
		 * machine case under mfem::Device( "debug" ): once refreshXPoint() was
		 * synced the fault moved here, which is what says that fix was real and
		 * this one is the next link rather than the same one.
		 *
		 * READ and not read-write: the fill is a pure function of the state and
		 * writes only its own membership array.
		 */
		countedHostRead( state, __LINE__ );

		// THE SUPPORT EDGE AND NOT THE LIVE NORMALISATION, which are the same
		// thing until freezePlasmaEdge() is on and must not diverge after it:
		// insidePlasma() is the pointwise test this fill is the connectivity
		// half of, so a fill taken at one edge under a pointwise test taken at
		// another would disagree element by element, in the band where it
		// matters most. See meq::NormalisedSource::supportAxis.
		double const psiBnd = normalisedSource->supportBoundary();
		double const span = normalisedSource->supportAxis() - psiBnd;

		int const elements = mesh.GetNE();

		/*
		 * TWO RULES, AND MEASURING WHY IS WHAT SETTLED XP-1.
		 *
		 *   carriesPlasma  any potential dof with Psi > 0: every element with
		 *                  ANY plasma in it, which is what the pointwise test
		 *                  would switch the source on in.
		 *   interior       every dof with Psi > 0: unambiguously inside.
		 *
		 * The fill TRAVERSES the interior and the mask then takes one ring of
		 * straddling band around it. The prediction was that a face-neighbour
		 * fill would need no X-point blocking; measured on an exact diverted
		 * fixture the ONE-rule fill leaks the whole private flux region -- 2275
		 * elements of 16688 and 10.4% of int |F| -- because the straddling band
		 * around a saddle is several elements wide and every element of it is a
		 * candidate, so the band is what bridges the two lobes. Over the
		 * interior alone they are two components with nothing blocked, which is
		 * what the prediction wanted and by a different mechanism.
		 *
		 * The straddling band is then shared out between the interior
		 * components by a watershed, and that is what keeps FB-4's order.
		 * Filling on the interior alone would switch the source off in an O( h )
		 * band INSIDE the plasma, and psi* keeps k+2 only while the support is
		 * right -- an element-aligned edge would put an O( h^(1+j) )
		 * perturbation under a result that took a whole stage, FB-4, to
		 * establish. Measured on the diverted fixture, the interior alone drops
		 * 179 / 360 / 720 elements over two fourfold refinements, which is the
		 * 1/h of a one-element band and not something that goes away.
		 *
		 * A WATERSHED RATHER THAN A FIXED NUMBER OF RINGS, and that was measured
		 * too. Rings work on the diverted fixture -- depth 2 is the only value
		 * that keeps every plasma element and reaches none below the saddle at
		 * three resolutions -- and fail on an ordinary confined RECTANGLE, where
		 * the band along psi = 0 is three elements thick at a corner: 4 of 512
		 * dropped, psi_ax moved by 1.5e-04, seven Newton steps lost. The
		 * watershed has no number to choose and neither failure, and it cannot
		 * undo the separation because it never re-assigns an interior element --
		 * the band divides where the two waves meet, which near a saddle is the
		 * pinch.
		 *
		 * THE NODAL VALUES rather than the quadrature points, deliberately: the
		 * volume spaces are on the closed Gauss-Lobatto basis, so a dof IS a
		 * point value; it is O( dofs ) against O( quadrature points ), and this
		 * runs once per residual evaluation.
		 */
		std::vector< char > carriesPlasma( static_cast< std::size_t >( elements ), 0 );
		std::vector< char > interior( static_cast< std::size_t >( elements ), 1 );

		/*
		 * AND AN EXCLUDED ELEMENT IS NEITHER, WHATEVER Psi READS ON IT.
		 * setPlasmaExclusion() is a statement about the DEVICE, so it is applied
		 * before the flux is looked at rather than after: an excluded element is
		 * not a candidate, cannot be traversed, cannot be a seed, and does not
		 * appear in the candidate count the driver reports. Making it a
		 * non-candidate rather than filtering the result afterwards is what
		 * stops it BRIDGING two lobes that are otherwise separate -- the
		 * straddling band is shared out by a watershed over the candidates, and
		 * a candidate outside the vessel could carry the wave across.
		 */
		auto excludedElement = [ & ]( int element )
		{
			return plasmaComponentMask.isExcluded( element );
		};

		/*
		 * THE SEED IS THE LARGEST NORMALISED FLUX OFF THE SYMMETRY AXIS, and
		 * both halves of that are measured rather than chosen.
		 *
		 * NORMALISED, not the largest psi: the span is negative wherever F is
		 * single-signed negative, and a fill seeded at the wrong extreme would
		 * start from the boundary rather than from the core. CriticalPoints.hpp
		 * records the same sign trap for findAxis(), which is where it was
		 * first paid for.
		 *
		 * **AND OFF THE AXIS, BECAUSE THE GLOBAL ARGMAX IS NOT THE MAGNETIC
		 * AXIS ON A HALF-DISC AND MEASURING IT IS WHAT FOUND THAT.** On
		 * FreeBoundaryCoupling's own converged limiter case, psi_h reaches
		 * 1.0916e-01 in an element TOUCHING R = 0, in the corner where Gamma
		 * meets the axis, against 4.4472e-02 as the largest value anywhere else
		 * -- a factor of 2.5. That corner is where two different data meet
		 * (psi = 0 on the fitted axis, the transferred exterior trace on
		 * Gamma_h) at the one place the lifting weight C = R vanishes, and FB-A
		 * measured the flux mass ( R q, v ) giving those elements a weight of
		 * order h and an O( 1/h ) conditioning penalty. Seeded there, the fill
		 * names an 84-element pocket in that corner as the plasma.
		 *
		 * The magnetic axis of an axisymmetric equilibrium is never on R = 0 --
		 * psi vanishes there for any field with finite B -- so excluding those
		 * elements from the SEARCH costs nothing physical. They can still be
		 * REACHED by the fill; what is refused is starting from one.
		 *
		 * A domain that does not touch R = 0 loses nothing: no element is
		 * excluded and this is the plain argmax.
		 */
		auto touchesAxis = [ & ]( int element )
		{
			mfem::Array< int > vertices;
			mesh.GetElementVertices( element, vertices );
			for ( int i = 0; i < vertices.Size(); ++i )
				if ( std::abs( mesh.GetVertex( vertices[ i ] )[ 0 ] ) <= 0.0 )
					return true;
			return false;
		};

		/*
		 * **AND NOT INSIDE A CONDUCTOR, FOR THE REASON THE AXIS SEARCH IS NOT:
		 * A COIL'S O-POINT WINS THIS ARGMAX TOO.**
		 *
		 * meq::Source::conductors() records why at length. The short version is
		 * that any coil carrying current of the plasma's own sign contributes a
		 * local extremum of psi, and on a machine whose coils are meshed inside
		 * Omega -- which is every machine MEQ can pose -- one of them can carry
		 * the largest normalised flux in the field. This competition is the same
		 * "largest Psi wins" rule GradShafranovSolver's axis constraint uses, so
		 * it loses to a conductor in the same way.
		 *
		 * MEASURED ON examples/diverted-tokamak.toml, WHERE IT DECIDES THE
		 * ANSWER. From a Green's-function guess the first fill seeds at
		 * ( 1.3766, 0.0206 ) -- the reference equilibrium's magnetic axis --
		 * with Psi = 9.77e-01 over 2274 candidate elements. By the third
		 * evaluation the seed is inside P1L at ( 1.0321, -1.1141 ), and it then
		 * alternates between P1L and P2L at ( 1.7500, -0.6084 ) for the rest of
		 * the solve, with Psi at the seed reaching 21, then 68, then 86, and the
		 * span passing through zero and changing sign. The run ends with a
		 * 260-element "plasma" at ( 0.8161, -0.5465 ) and a span six times the
		 * physical one.
		 *
		 * A Psi of 86 AT THE SEED is the tell, and it is worth reading rather
		 * than passing over: Psi is 1 at the axis by construction, so a seed
		 * carrying 86 says the point the normalisation is anchored to is not the
		 * dominant extremum of the field.
		 *
		 * THREE TIERS AND NOT TWO, and the middle one is what keeps this from
		 * changing answers on iterates that are not yet equilibria. Off the axis
		 * AND off the conductors first; off the axis alone second, which is
		 * exactly the rule that was here before; anywhere last. An iterate whose
		 * only positive-Psi elements are inside coils gets the seed it got
		 * before rather than no fill at all -- the same reasoning as the
		 * two-pass fallback in locateAxisPoint(), and for the same reason.
		 */
		// THE SOURCE'S RECTANGLES, OR THE SUBTRACTED ONES. See
		// filterConductors(): under the split the source carries no coils at
		// all, and the conductors are no less present for that.
		CoilSet const *const conductors = filterConductors();

		auto insideConductor = [ & ]( int element )
		{
			if ( conductors == nullptr )
				return false;

			mfem::Array< int > vertices;
			mesh.GetElementVertices( element, vertices );
			double radius = 0.0;
			double z = 0.0;
			for ( int i = 0; i < vertices.Size(); ++i )
			{
				radius += mesh.GetVertex( vertices[ i ] )[ 0 ];
				z += mesh.GetVertex( vertices[ i ] )[ 1 ];
			}
			radius /= vertices.Size();
			z /= vertices.Size();
			return conductors->indexContaining( radius, z ) >= 0;
		};

		double bestPsiN = -std::numeric_limits< double >::infinity();
		double bestOffAxis = -std::numeric_limits< double >::infinity();
		double bestAnywhere = -std::numeric_limits< double >::infinity();
		int seed = -1;
		int seedOffAxis = -1;
		int seedAnywhere = -1;

		// Each element's largest Psi, and whether it may seed the fill: what
		// the local-maximum tier below reads. An excluded element keeps -inf,
		// so it never outranks a neighbour.
		std::vector< double > elementPeak( static_cast< std::size_t >( elements ),
		                                   -std::numeric_limits< double >::infinity() );
		std::vector< char > mayBeSeed( static_cast< std::size_t >( elements ), 0 );

		mfem::Array< int > dofs;
		for ( int e = 0; e < elements; ++e )
		{
			// Before the flux is read at all: see excludedElement above.
			if ( excludedElement( e ) )
			{
				interior[ static_cast< std::size_t >( e ) ] = 0;
				continue;
			}

			potentialFes->GetElementDofs( e, dofs );
			bool const onAxis = touchesAxis( e );
			bool const inCoil = insideConductor( e );
			mayBeSeed[ static_cast< std::size_t >( e ) ] = !onAxis && !inCoil;

			for ( int i = 0; i < dofs.Size(); ++i )
			{
				/*
				 * THE TOTAL, NOT THE REMAINDER. Under the conductor split the
				 * state holds psi_p and the plasma's edge is a level set of the
				 * PHYSICAL flux, so a fill run on the remainder labels the
				 * wrong elements -- and the labels decide where F is switched
				 * off, which is a change of SUPPORT rather than a small error.
				 * A conductor near the plasma makes psi_c comparable to psi_p,
				 * so this is not a correction at the margin.
				 *
				 * The shift is exact rather than approximate: meq's potential
				 * space is BasisType::GaussLobatto, so a coefficient IS the
				 * value at its node. Exactly zero with no conductor field, so
				 * every existing fill is bit-identical -- which is what lets
				 * XP-1's measured element counts stand unchanged.
				 */
				double const psi = state( potentialStart + dofs[ i ] )
				                   + conductorPsiAtDof( dofs[ i ] );
				double const psiN = ( psi - psiBnd )/span;

				if ( psiN > 0.0 )
					carriesPlasma[ static_cast< std::size_t >( e ) ] = 1;
				else
					interior[ static_cast< std::size_t >( e ) ] = 0;
				elementPeak[ static_cast< std::size_t >( e ) ] =
					std::max( elementPeak[ static_cast< std::size_t >( e ) ], psiN );

				if ( psiN > bestAnywhere )
				{
					bestAnywhere = psiN;
					seedAnywhere = e;
				}
				if ( !onAxis && psiN > bestOffAxis )
				{
					bestOffAxis = psiN;
					seedOffAxis = e;
				}
				if ( !onAxis && !inCoil && psiN > bestPsiN )
				{
					bestPsiN = psiN;
					seed = e;
				}
			}
		}

		/*
		 * **THE LOCATED AXIS FIRST, WHICH IS WHAT THIS FILL IS DOCUMENTED TO
		 * START FROM AND IS NOT WHAT IT DID.** The argmax of Psi above is a
		 * proxy for the axis element and agrees with it only while psi_ax is the
		 * field's maximum. The axis constraint locates the real one every
		 * residual, with conductors excluded.
		 *
		 * **AND A NEAR TIE IS WHAT MAKES THE PROXY FAIL, NOT A LANDSLIDE.** The
		 * conductor exclusion above stops the seed landing INSIDE a coil; it
		 * cannot stop the coil's own peak being carried by the element next to
		 * it, and one element is all the argmax needs. Measured on
		 * examples/diverted-tokamak.toml with psi_bnd started on the physical
		 * branch: the solve holds a correct equilibrium for about thirty
		 * evaluations -- psi_bnd stable at 3.2379e-02 to 3.2410e-02 against the
		 * reference 3.240413e-02, 797 elements, the axis at ( 1.3576, 0.0562 )
		 * against ( 1.351273, 0.062226 ) -- while the SEED alternates on every
		 * other evaluation between that axis element at Psi = 9.9847e-01 and the
		 * element beside P1L at Psi = 9.9878e-01. Three parts in ten thousand,
		 * and it decides the support: each flip moves it by two elements, so the
		 * residual is discontinuous in the unknowns and Newton has no derivative
		 * to iterate with.
		 *
		 * A tie at 3e-04 cannot be broken by making the argmax cleverer. The
		 * axis is not a competition -- it is a located point.
		 */
		bool fromAxis = false;
		if ( plasmaSeedElement >= 0 && plasmaSeedElement < elements
		     && carriesPlasma[ static_cast< std::size_t >( plasmaSeedElement ) ] != 0 )
		{
			seed = plasmaSeedElement;
			fromAxis = true;
		}

		/*
		 * **WITH NO AXIS, THE LOCAL MAXIMUM THE NORMALISATION IS ANCHORED TO --
		 * NOT THE LARGEST PSI, WHICH A COIL'S O-POINT WINS.**
		 *
		 * The argmax below excludes the conductors and still loses to them: a
		 * coil's peak is carried by the element next to it, or -- from a
		 * guess made on a coarser mesh -- lies outside the coil's rectangle
		 * altogether, a genuine local maximum of the field the fill reads. So
		 * excluding conductors cannot separate a coil's extremum from the
		 * plasma's; the VALUE can. Psi is 1 at the axis by construction --
		 * the normalisation is anchored there -- so the seed is the local
		 * maximum nearest Psi = 1: an element that may seed and that no
		 * element sharing a vertex with it exceeds, conductors and the axis
		 * included in that comparison though not as candidates. Vertex and
		 * not face neighbours, because a flank element may touch a coil at a
		 * corner alone. "A Psi of 86 at the seed is the tell", above, is the
		 * same observation read the other way.
		 *
		 * MEASURED ON machine-c-mast-shaped's inverse cold start, where it
		 * decides the branch. No solver has located an axis before the first
		 * sweep. The guess has three local maxima -- the plasma's at
		 * ( 0.9222, -0.0167 ) with Psi = 1.0007 and one beside each of P2U and
		 * P2L at ( 0.4998, +-1.8208 ), Psi = 1.3409, 1.1 cm outside the coils'
		 * rectangles -- and the argmax took P2U's, the tie broken by element
		 * index. The first sweep's support was then 737 elements around that
		 * coil and none below the midplane, on a mirror-symmetric mesh and
		 * state, and the iteration went to P2 reversed and psi_ax 0.28 against
		 * the reference's 0.090. MEASUREMENTS.md M-313.
		 *
		 * Nothing changes where an axis is located; where no element
		 * qualifies the argmax stands, as before.
		 */
		if ( !fromAxis )
		{
			std::unique_ptr< mfem::Table > const vertexElements(
				mesh.GetVertexToElementTable() );
			double bestDistance = std::numeric_limits< double >::infinity();
			int peakSeed = -1;
			mfem::Array< int > vertices;
			for ( int e = 0; e < elements; ++e )
			{
				double const peak = elementPeak[ static_cast< std::size_t >( e ) ];
				if ( !mayBeSeed[ static_cast< std::size_t >( e ) ] || !( peak > 0.0 )
				     || !( std::abs( peak - 1.0 ) < bestDistance ) )
					continue;
				mesh.GetElementVertices( e, vertices );
				bool exceeded = false;
				for ( int v = 0; v < vertices.Size() && !exceeded; ++v )
				{
					int const *around = vertexElements->GetRow( vertices[ v ] );
					for ( int i = 0; i < vertexElements->RowSize( vertices[ v ] ); ++i )
						if ( elementPeak[ static_cast< std::size_t >( around[ i ] ) ] > peak )
						{
							exceeded = true;
							break;
						}
				}
				if ( !exceeded )
				{
					bestDistance = std::abs( peak - 1.0 );
					peakSeed = e;
				}
			}
			if ( peakSeed >= 0 )
			{
				seed = peakSeed;
				bestPsiN = elementPeak[ static_cast< std::size_t >( peakSeed ) ];
			}
		}

		// A plasma whose only positive-Psi elements are inside conductors gets
		// the seed the rule above this one would have given it: better to follow
		// a coil for one iterate than to hold no fill at all, and the
		// equilibrium the iteration is converging to gets the exclusion back as
		// soon as it has an extremum of its own.
		if ( !fromAxis && ( seed < 0 || bestPsiN <= 0.0 ) )
		{
			seed = seedOffAxis;
			bestPsiN = bestOffAxis;
		}

		// A plasma that reaches the axis everywhere -- a mirror, or a domain
		// entirely against R = 0 -- leaves nothing off it, and there the global
		// argmax is the only answer available.
		if ( !fromAxis && ( seed < 0 || bestPsiN <= 0.0 ) )
			seed = seedAnywhere;

		if ( seed < 0 )
			return;


		// A plasma thinner than one element everywhere has no interior at all,
		// and a fill over an empty set holds nothing -- which would switch the
		// source off entirely and report a vacuum. That is a real configuration
		// on a coarse first adaptive cycle, so it falls back to the one-rule
		// fill rather than answering nothing: the connectivity is then as good
		// as an inclusive rule allows, which is what MEQ had before XP-1.
		if ( interior[ static_cast< std::size_t >( seed ) ] == 0 )
		{
			plasmaComponentMask.fill( carriesPlasma, seed );
			return;
		}

		plasmaComponentMask.fill( interior, carriesPlasma, seed );
	}

	int GradShafranovSolver::plasmaComponentElements() const
	{
		return plasmaComponentMask.componentNodes();
	}

	int GradShafranovSolver::plasmaCandidateElements() const
	{
		return plasmaComponentMask.candidateNodes();
	}

	int GradShafranovSolver::plasmaComponentCount() const
	{
		return plasmaComponentMask.componentCount();
	}

	GradShafranovSolver::PlasmaSupportNodes
	GradShafranovSolver::plasmaSupportNodes() const
	{
		PlasmaSupportNodes result;
		if ( normalisedSource == nullptr || !potentialFes )
			return result;

		mfem::GridFunction total;
		totalPotential( total );

		mfem::Array< int > dofs;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			potentialFes->GetElementDofs( e, dofs );
			mfem::IntegrationRule const &nodes = potentialFes->GetFE( e )->GetNodes();

			// A LOCAL transformation: GetElementTransformation( int ) is shared
			// scratch.
			mfem::IsoparametricTransformation transformation;
			mesh.GetElementTransformation( e, &transformation );

			for ( int i = 0; i < dofs.Size() && i < nodes.GetNPoints(); ++i )
			{
				mfem::Vector point;
				transformation.Transform( nodes.IntPoint( i ), point );
				int const dof = dofs[ i ] >= 0 ? dofs[ i ] : -1 - dofs[ i ];
				++result.total;
				if ( normalisedSource->insidePlasma( point( 0 ), point( 1 ),
				                                     total( dof ) ) )
					++result.inside;
			}
		}
		return result;
	}

	bool GradShafranovSolver::elementInPlasma( int element ) const
	{
		return plasmaComponentMask.holds( element );
	}

	void GradShafranovSolver::setPlasmaExclusion( mfem::Array< int > const &attributes )
	{
		for ( int i = 0; i < attributes.Size(); ++i )
			if ( attributes[ i ] <= 0 )
				throw std::invalid_argument( "meq::GradShafranovSolver::setPlasmaExclusion: a mesh element attribute is a positive integer" );

		plasmaExclusionAttributeList.assign( attributes.begin(), attributes.end() );
		refreshPlasmaExclusion();
	}

	std::vector< int > const &GradShafranovSolver::plasmaExclusionAttributes() const
	{
		return plasmaExclusionAttributeList;
	}

	int GradShafranovSolver::excludedElementCount() const
	{
		return plasmaComponentMask.excludedNodes();
	}

	void GradShafranovSolver::refreshPlasmaExclusion()
	{
		if ( plasmaExclusionAttributeList.empty() )
		{
			plasmaComponentMask.setExcluded( {} );
			return;
		}

		/*
		 * ONCE PER MESH AND NOT ONCE PER SWEEP, which is the entire argument for
		 * an attribute over a polygon: the support moves with the iterate and is
		 * re-decided on every residual evaluation, and this answer cannot move
		 * because a vessel does not.
		 */
		int const elements = mesh.GetNE();
		std::vector< char > excluded( static_cast< std::size_t >( elements ), 0 );
		for ( int e = 0; e < elements; ++e )
		{
			int const attribute = mesh.GetAttribute( e );
			for ( int const wanted : plasmaExclusionAttributeList )
				if ( attribute == wanted )
				{
					excluded[ static_cast< std::size_t >( e ) ] = 1;
					break;
				}
		}
		plasmaComponentMask.setExcluded( std::move( excluded ) );
	}

	int GradShafranovSolver::plasmaComponentLabel( int element ) const
	{
		return plasmaComponentMask.label( element );
	}

	int GradShafranovSolver::plasmaComponentSeedLabel() const
	{
		return plasmaComponentMask.seedLabel();
	}

	/*
	 * THE THREE LOOPS BELOW ARE ONE LOOP WITH THREE INTEGRANDS, and they are
	 * written out rather than shared because what differs is not only the
	 * integrand but where the answer goes: two are covectors on the potential
	 * block and one is a scalar.
	 *
	 * ALL THREE USE meq::SourceIntegrator'S OWN QUADRATURE RULE, and they have
	 * to: these are derivatives of the ASSEMBLED residual, not of the continuous
	 * one, so a different rule would differentiate a different function.
	 */
	namespace
	{
		/// The rule SourceIntegrator uses, so that every derivative of the
		/// assembled source term is taken on the same points it was assembled on.
		mfem::IntegrationRule const &sourceRule( mfem::FiniteElement const &el,
		                                         mfem::ElementTransformation &tr,
		                                         int extra )
		{
			return mfem::IntRules.Get( el.GetGeomType(),
			                           2*el.GetOrder() + tr.OrderW() + extra );
		}

		/**
		 * Zero @a v ON THE HOST, whatever its UseDevice() says.
		 *
		 * The three scatters below write their output raw from an element
		 * loop, after zeroing it. `v = 0.0` is device-aware, so once a device
		 * route has handed the same vector back with UseDevice() true, the
		 * zero lands on the DEVICE and the raw writes after it go into a host
		 * page MFEM no longer believes in -- M-211's refreshed buffer, met at
		 * the switch between two routes rather than within one. For a vector
		 * that never left the host this is `v = 0.0` exactly.
		 */
		void zeroOnHost( mfem::Vector &v )
		{
			mfem::real_t *const host = v.HostWrite();
			std::fill( host, host + v.Size(), mfem::real_t( 0 ) );
		}
	}

	CoilSet const *GradShafranovSolver::filterConductors() const
	{
		/*
		 * THE RECTANGLES TO KEEP AN EXTREMUM SEARCH OUT OF, WHICHEVER ROUTE
		 * CARRIES THEM -- AND THE SPLIT TURNED THIS FILTER OFF.
		 *
		 * Two searches refuse a candidate that sits inside a conductor: the
		 * axis constraint's, and the plasma fill's seed. meq::Source::conductors()
		 * records why at length, and the short form is that **any coil carrying
		 * current of the plasma's own sign has an O-point of its own and
		 * competes on exactly the score these searches maximise** -- measured
		 * on examples/diverted-tokamak.toml, where a run that loses the filter
		 * ends with its axis inside P1L and a span six times the physical one.
		 *
		 * Both sites read the SOURCE's coil set, which is right on the meshed
		 * route and silently empty on the subtracted one: src/meq/Run.cpp releases
		 * its meq::CoilSet when the split is taken, because leaving it wrapped
		 * around the source beside psi_c would double count. So the conductors
		 * were no less present -- psi_c carries them, and CS-4 makes every
		 * consumer read the total -- and the two filters that exist to keep
		 * their O-points out of an argmax were **off**.
		 *
		 * FILAMENTS ARE DELIBERATELY NOT CONSIDERED, and it is the same
		 * contract meq::ConductorField::coincides() states from its side: a
		 * filament has no interior, so "inside a conductor" is a set of measure
		 * zero and there is nothing for a mesh point to be inside of. Its
		 * logarithmic peak IS an extremum the searches can find, and excluding
		 * it would need a clearance rule rather than a containment test --
		 * which nothing measured supports, and which that header refuses
		 * explicitly.
		 *
		 * Null when there are no rectangles either way, which is every
		 * conductor-free problem and every filament one.
		 */
		if ( nonlinearSource != nullptr
		     && nonlinearSource->conductors() != nullptr )
			return nonlinearSource->conductors();
		if ( conductorFieldSet != nullptr
		     && conductorFieldSet->coilCount() > 0 )
			return &conductorFieldSet->coils();
		return nullptr;
	}

	void GradShafranovSolver::totalPotential( mfem::GridFunction &into ) const
	{
		if ( !potentialFes )
			throw std::logic_error(
				"meq::GradShafranovSolver::totalPotential: prepare() has not "
				"been called, so there is no space to build the field on" );

		into.SetSpace( potentialFes.get() );
		mfem::GridFunction const &solved = potential();
		countedHostRead( solved, __LINE__ );
		into.HostWrite();

		for ( int i = 0; i < solved.Size(); ++i )
			into( i ) = solved( i ) + conductorPsiAtDof( i );
	}

	double GradShafranovSolver::conductorPsiAtQuadrature( int element,
	                                                      int point ) const
	{
		/*
		 * psi_c AT A SOURCE QUADRATURE POINT, AND THE FIVE CALLERS ARE WHY
		 * THIS IS A FUNCTION AND NOT A LINE.
		 *
		 * CS-4 is "every consumer of psi reads the total", and its staging
		 * entry lists the critical-point finder, the element fill, peakAt, the source and its Jacobian, the limiter and
		 * the .nc grid. **FIVE MORE WERE NOT ON THAT LIST**, and they are all
		 * in this file: the plasma-current integral and its four derivative
		 * assemblies rebuild `psi` from the state at a quadrature point and
		 * hand it to meq::NormalisedSource. Under the split the state holds
		 * psi_p, so what they evaluate the profiles at is the REMAINDER.
		 *
		 * **IT PRESENTS AS A SINGULAR BORDER AND NOT AS A WRONG CURRENT**,
		 * which is why no existing case caught it. With ConfineToPlasma the
		 * profiles return zero wherever the normalised flux is negative, and
		 * the remainder is negative nearly everywhere a conductor is
		 * subtracted -- so `int F/R` comes out EXACTLY zero, the plasma-current
		 * row of the dense corner is identically zero, and the run dies in
		 * DenseMatrixInverse reporting *"the bordered Jacobian is singular in
		 * ( psi_ax, psi_bnd, a )"*. That message names the block, so the search
		 * starts at the exterior coupling, which is correct.
		 *
		 * THE SAME CACHE meq::SourceIntegrator ALREADY BUILDS, reached through
		 * the integrator rather than duplicated. sourceRule() is documented as
		 * "the rule SourceIntegrator uses, so that every derivative of the
		 * assembled source term is taken on the same points it was assembled
		 * on" -- so the points are identical BY CONSTRUCTION and a second cache
		 * would be a second thing to keep in step. Exactly zero when no
		 * conductor field is set, so every existing path is bit-identical.
		 */
		if ( !conductorFieldSet || !sourceIntegrator )
			return 0.0;
		return sourceIntegrator->conductorShiftAt( element, point );
	}

	TableReach GradShafranovSolver::sourceTableReach() const
	{
		TableReach out;
		if ( !prepared || !nonlinearSource )
			return out;

		// THE DEVICE FORM, where the source has one: the extremes per element
		// in the kernel, the test insidePlasmaValue(), and the extremes of
		// those here, which no order can change. M-386.
		if ( devicePointRoutesAllowed && mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
		     && !reactionStabilization )
		{
			SourceView view{};
			mfem::Vector lows, highs;
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.integrate( PlasmaQuantity::TableReach, view, npcConstants, solution,
			                               blockOffsets[ 1 ], lows, &highs ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( solution.HostRead() );
				countedHostRead( lows, __LINE__ );
				countedHostRead( highs, __LINE__ );
				double low = std::numeric_limits<double>::infinity();
				double high = -std::numeric_limits<double>::infinity();
				for ( int e = 0; e < lows.Size(); ++e )
				{
					low = std::min( low, static_cast<double>( lows( e ) ) );
					high = std::max( high, static_cast<double>( highs( e ) ) );
				}
				if ( low <= high )
					nonlinearSource->tableReach( low, high, out );
				return out;
			}
		}

		// THE POINT ROUTE, for a source with no POD form: the points from the
		// kernel, the test and the extremes here (M-386; TODO, *What is left
		// on the point route*).
		if ( pointRouteOpen() )
		{
			mfem::Vector psiAt;
			mfem::Vector const *radiusAt = nullptr;
			mfem::Vector const *zAt = nullptr;
			mfem::Vector const *weightAt = nullptr;
			int perElement = 0;
			if ( plasmaLoops.pointValues( solution, blockOffsets[ 1 ], psiAt, radiusAt, zAt, weightAt,
			                              perElement ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( solution.HostRead() );
				countedHostRead( psiAt, __LINE__ );
				mfem::real_t const *const psiHost = psiAt.HostRead();
				mfem::real_t const *const radiusHost = radiusAt->HostRead();
				mfem::real_t const *const zHost = zAt->HostRead();
				double low = std::numeric_limits<double>::infinity();
				double high = -std::numeric_limits<double>::infinity();
				for ( int e = 0; e < potentialFes->GetNE(); ++e )
				{
					if ( !elementInPlasma( e ) )
						continue;
					for ( int i = 0; i < perElement; ++i )
					{
						int const at = e*perElement + i;
						double psi = psiHost[ at ];
						psi += conductorPsiAtQuadrature( e, i );
						if ( normalisedSource && !normalisedSource->insidePlasma( radiusHost[ at ], zHost[ at ], psi ) )
							continue;
						low = std::min( low, psi );
						high = std::max( high, psi );
					}
				}
				if ( low <= high )
					nonlinearSource->tableReach( low, high, out );
				return out;
			}
		}
		countedHostRead( solution, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		double low = std::numeric_limits<double>::infinity();
		double high = -std::numeric_limits<double>::infinity();
		mfem::IsoparametricTransformation tr;
		mfem::Array<int> dofs;
		mfem::Vector shape, point;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;
			mfem::FiniteElement const &el = *potentialFes->GetFE( e );
			mesh.GetElementTransformation( e, &tr );
			potentialFes->GetElementDofs( e, dofs );
			shape.SetSize( el.GetDof() );
			mfem::IntegrationRule const &ir = sourceRule( el, tr, sourceQuadratureExtra );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				tr.SetIntPoint( &ip );
				el.CalcShape( ip, shape );
				double psi = 0.0;
				for ( int j = 0; j < el.GetDof(); ++j )
					psi += shape( j )*solution( potentialStart + dofs[ j ] );
				psi += conductorPsiAtQuadrature( e, i );
				if ( normalisedSource )
				{
					tr.Transform( ip, point );
					if ( !normalisedSource->insidePlasma( point( 0 ), point( 1 ), psi ) )
						continue;
				}
				low = std::min( low, psi );
				high = std::max( high, psi );
			}
		}
		if ( low <= high )
			nonlinearSource->tableReach( low, high, out );
		return out;
	}

	double GradShafranovSolver::assemblePlasmaCurrent( mfem::Vector const &state ) const
	{
		LegTimer const timer( profile.constraintSeconds, profile.constraintCpuSeconds, profile.constraintCalls );
		LegTimer const slice( profile.currentSeconds, profile.currentCpuSeconds, profile.currentCalls );
		/*
		 * THE PLASMA SOURCE: the bordered solve's, or on the cut rule the
		 * confined source itself, whose current is a delivered quantity there
		 * as well (EDGE-NEWTON-PLAN.md section 5.1).
		 */
		NormalisedSource const *const plasma = plasmaSource();
		if ( plasma == nullptr )
			return 0.0;

		/*
		 * THE DEVICE ROUTE, WHEN THE STATE IS WHERE IT WOULD BE READ FROM.
		 *
		 * One of the ten host readers of the iterate ResidentIterate.hpp names,
		 * and the one DEVICE-PLAN.md section 3.3 item 3 called done as a kernel
		 * that nothing called. The per-element partials come back -- one double
		 * an element against the state's whole vector -- and are summed HERE,
		 * in element order, for this function's own reason below: the answer
		 * may not depend on how the work was split.
		 */
		if ( normalisedSource != nullptr && iterateIsResident( state ) )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.integrate( PlasmaQuantity::Current, view,
			                               npcConstants, state,
			                               blockOffsets[ 1 ], plasmaLoopFirst,
			                               nullptr ) )
			{
				++iterateDeviceTaken;
				countedHostRead( plasmaLoopFirst, __LINE__ );
				double total = 0.0;
				for ( int e = 0; e < plasmaLoopFirst.Size(); ++e )
					total += plasmaLoopFirst( e );
				return total;
			}
			++iterateDeviceDeclined;
		}

		// The element loop below indexes `state` raw, and it runs inside an
		// OpenMP region -- so the funnel has to be here, ahead of it, rather
		// than at the read. DEVICE-PLAN.md section 1.2.
		countedHostRead( state, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();

		/*
		 * ONE PARTIAL SUM PER ELEMENT, SUMMED SERIALLY AFTERWARDS. NOT A
		 * reduction( + : ).
		 *
		 * A reduction leaves the association to the runtime: the partial sums
		 * arrive in whatever order the threads finish in, so the last bit of
		 * `int F/R` would depend on OMP_NUM_THREADS -- and with it psi_ax, the
		 * Newton iteration count and every published digit that rests on them.
		 * An array indexed by ELEMENT and summed in ELEMENT ORDER gives the
		 * same bits at every thread count, which is the property that matters,
		 * and costs one double per element ( 39 KB on the shipped machine case ).
		 *
		 * **AND IT IS A RE-ASSOCIATION OF THE SUM.** Per-element partials are
		 * not bit-identical to the serial loop: the
		 * loop this replaces carried ONE running total across every quadrature
		 * point of every element, so its association crosses element
		 * boundaries, and `( a + b ) + ( c + d )` is not `( ( a + b ) + c ) + d`
		 * in floating point. A flat left fold cannot be reproduced from
		 * per-element partials by any grouping, which is why no cheaper
		 * arrangement is offered here. What IS reproduced exactly is the answer
		 * at one thread against the answer at eight, which is the acceptance.
		 * The three loops that write a VECTOR are bit-identical in both senses,
		 * because the potential space is L2 and no two elements share a dof, so
		 * each dof's accumulation order is untouched.
		 */
		std::vector<double> perElement(
			static_cast<std::size_t>( elementTotal ), 0.0 );
		std::exception_ptr failure;

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			/*
			 * THE SOURCE MAY THROW, AND AN EXCEPTION LEAVING AN OPENMP
			 * STRUCTURED BLOCK IS UNDEFINED BEHAVIOUR.
			 *
			 * meq::RotatingSource throws from f() when a species temperature
			 * goes non-positive or the quasineutrality root find fails, and
			 * scaledF() defaults to f(). Caught here into a stored
			 * std::exception_ptr and rethrown after the region, which is the
			 * local remedy: gating on the source TYPE instead would be a list
			 * that has to be kept correct as source types are added.
			 */
			try
			{
				// XP-1. Every quantity assembled in this loop is about the PLASMA
				// term -- scaledF, scaledDFdPsi, the normalisation derivatives --
				// and all of them are zero on an element the fill did not reach, so
				// the element is skipped whole. Only meq::SourceIntegrator needs the
				// fOutsidePlasma() branch, because only f() carries the coils.
				if ( !elementInPlasma( e ) )
					continue;

				/*
				 * EVERY PIECE OF SCRATCH IS DECLARED INSIDE THE BODY, AND THAT
				 * IS THE WHOLE HAZARD OF THREADING THIS LOOP.
				 *
				 * `dofs`, `shape` and `point` sat above the loop. Shared across
				 * threads they are exactly the meq::SourceIntegrator defect:
				 * Vector::SetSize is a REALLOCATION, so the failure mode is
				 * memory corruption rather than a stale read, and CalcShape
				 * writing into a buffer another thread is reading is a wrong
				 * number with no symptom.
				 *
				 * `doftrans` is the fourth, and it is the one nothing had
				 * named. The two-argument GetElementDofs( elem, dofs ) writes
				 * into FiniteElementSpace::DoFTrans, a MUTABLE MEMBER of the
				 * space -- the same species as Mesh::GetElementTransformation's
				 * shared IsoparametricTransformation. MFEM's own header says
				 * the caller-provided overload is the way to avoid it. For an
				 * L2 space the only write is a null, so the race is benign
				 * today; it is benign by accident of the space and not by
				 * contract.
				 */
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				mfem::IntegrationRule const &ir =
					sourceRule( el, scratch, sourceQuadratureExtra );
				double elementSum = 0.0;

				/*
				 * ON THE RESIDUAL'S RULE where it certifies the element cut: the
				 * plasma term at the inside points, ungated -- the inside value
				 * less what survives outside, which is a coil term or nothing.
				 * TODO(CE-6): K3 and K4; the cut path is host-only until then.
				 */
				mfem::Vector elfun( dof );
				for ( int j = 0; j < dof; ++j )
					elfun( j ) = state( potentialStart + dofs[ j ] );
				CutQuadrature< mfem::real_t > cut;
				if ( cutRuleAt( e, elfun, cut ) )
				{
					mfem::IntegrationPoint at;
					for ( auto const &p : cut.inside )
					{
						at.Set2( p.x, p.y );
						scratch.SetIntPoint( &at );
						el.CalcShape( at, shape );
						scratch.Transform( at, point );
						double const psi = shape*elfun;
						elementSum += p.weight*scratch.Weight()
						               *( plasma->fInsidePlasma( point( 0 ), point( 1 ), psi )
						                  - plasma->fOutsidePlasma( point( 0 ), point( 1 ) ) )/point( 0 );
					}
					perElement[ static_cast<std::size_t>( e ) ] = elementSum;
					continue;
				}

				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					scratch.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					scratch.Transform( ip, point );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					// scaledF, not f: with coils present f() is the SUM and the
					// prescribed current is the plasma's alone.
					elementSum +=
						ip.weight*scratch.Weight()
						*plasma->scaledF( point( 0 ), point( 1 ), psi )
						/point( 0 );
				}
				perElement[ static_cast<std::size_t>( e ) ] = elementSum;
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );

		// IN ELEMENT ORDER. See the array's own comment: this is what makes the
		// answer independent of the thread count, bit for bit.
		double total = 0.0;
		for ( int e = 0; e < elementTotal; ++e )
			total += perElement[ static_cast<std::size_t>( e ) ];
		return total;
	}

	void GradShafranovSolver::plasmaCurrentLinearisation( mfem::Vector const &state, mfem::Vector &row,
	                                                      double &againstAxis, double *againstBoundary ) const
	{
		if ( !normalisedSource )
			throw std::logic_error( "meq::GradShafranovSolver::plasmaCurrentLinearisation: the "
			                        "delivered current is a normalised source's" );
		/*
		 * ON THE DEVICE UNDER ONE. The two assemblers take their device routes
		 * for a RESIDENT iterate -- device-valid, host-invalid -- and a solved
		 * state() handed back is valid on both, so on its own it would run
		 * them on the host. A device-aware copy is resident (M-402).
		 */
		mfem::Vector const *at = &state;
		mfem::Vector resident;
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) && !iterateIsResident( state ) )
		{
			resident.SetSize( state.Size() );
			resident.UseDevice( true );
			resident = state;
			at = &resident;
		}
		assembleCurrentRow( *at, row );
		double boundary = 0.0;
		assembleCurrentNormalisationCorner( *at, againstAxis, boundary );
		if ( againstBoundary )
			*againstBoundary = boundary;
	}

	GradShafranovSolver::ExteriorSourceCheck
	GradShafranovSolver::checkExteriorSource( int angularCells ) const
	{
		if ( !potentialFes )
			throw std::logic_error(
				"meq::GradShafranovSolver::checkExteriorSource: prepare() has not "
				"been called, so there is no answer to report on" );

		ExteriorSourceCheck result;
		if ( normalisedSource == nullptr || !normalisedSource->plasmaSupport()
		     || normalisedSource->plasmaSupportShape() != PlasmaSupportShape::Box
		     || exteriorCoupling == nullptr )
			return result;
		result.applies = true;

		/*
		 * INSIDE: assemblePlasmaCurrent()'s loop with | F | for F -- the same
		 * rule, the same total flux, psi_c exact at the point. Serial and in
		 * element order: a report run once, on the answer.
		 */
		mfem::GridFunction const &solved = potential();
		countedHostRead( solved, __LINE__ );
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		mfem::Array<int> dofs;
		mfem::DofTransformation doftrans;
		mfem::Vector shape;
		mfem::Vector point;
		mfem::IsoparametricTransformation transformation;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;
			mfem::FiniteElement const &el = *potentialFes->GetFE( e );
			mesh.GetElementTransformation( e, &transformation );
			potentialFes->GetElementDofs( e, dofs, doftrans );
			shape.SetSize( el.GetDof() );
			mfem::IntegrationRule const &ir =
				sourceRule( el, transformation, sourceQuadratureExtra );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				transformation.SetIntPoint( &ip );
				el.CalcShape( ip, shape );
				transformation.Transform( ip, point );
				double psi = 0.0;
				for ( int j = 0; j < el.GetDof(); ++j )
					psi += shape( j )*solved( dofs[ j ] );
				psi += conductorPsiAtQuadrature( e, i );
				result.inside += ip.weight*transformation.Weight()
				                 *std::abs( normalisedSource->scaledF(
				                     point( 0 ), point( 1 ), psi ) )
				                 /point( 0 );
			}
		}

		/*
		 * OUTSIDE: the physical flux beyond Gamma is the expansion plus FB-7's
		 * exterior conductors -- exactly the datum setExteriorCoupling()
		 * transfers, continued off Gamma. A subtracted conductor is inside
		 * Gamma, so its field outside is already in the coefficients.
		 */
		ExteriorDtN const &dtn = *exteriorCoupling;
		std::vector<double> const &coefficients = exteriorCoefficientValues;
		ExteriorCoilSet const *outer = exteriorConductorSet;
		NormalisedSource const &plasma = *normalisedSource;
		ExteriorSupportIntegral const exterior = exteriorSupportIntegral( dtn,
			[ & ]( double radius, double z )
			{
				double value = dtn.exterior( radius, z, coefficients );
				if ( outer )
					value += outer->psi( radius, z );
				return value;
			},
			[ & ]( double radius, double z, double psi )
			{
				try
				{
					return plasma.scaledF( radius, z, psi );
				}
				catch ( std::exception const & )
				{
					return std::numeric_limits<double>::quiet_NaN();
				}
			},
			angularCells );

		result.outside = exterior.integral;
		result.exteriorCells = exterior.cells;
		result.touchingCells = exterior.touching;
		result.reach = exterior.reach;
		result.bounded = exterior.bounded;
		result.finite = exterior.finite;
		if ( !exterior.finite )
			result.fraction = 1.0;
		else if ( result.inside + result.outside > 0.0 )
			result.fraction = result.outside/( result.inside + result.outside );
		return result;
	}

	ElementMaterials GradShafranovSolver::elementMaterials(
		MaterialTable const &table, std::vector< ClassifiedPoint > *points ) const
	{
		if ( !potentialFes )
			throw std::logic_error(
				"meq::GradShafranovSolver::elementMaterials: prepare() has not "
				"been called, so there is no potential to classify against" );

		/*
		 * THE SAME POINTS, THE SAME FLUX AND THE SAME TEST AS THE ASSEMBLY.
		 *
		 * assemblePlasmaCurrent() is the template, deliberately: sourceRule()
		 * at sourceQuadratureExtra, `psi_h` from the potential's own dofs plus
		 * conductorPsiAtQuadrature() from meq::SourceIntegrator's cache, and
		 * elementInPlasma() before anything pointwise. Where the integrator
		 * evaluates `F` through the source, this asks the source's
		 * insidePlasma() of the same arguments -- which is the test `f()`
		 * itself applies -- so the set called plasma here is the set the
		 * plasma current was integrated over, and ElementRegions.cpp checks
		 * exactly that by summing `F/R` over it.
		 */
		mfem::GridFunction const &solved = potential();
		countedHostRead( solved, __LINE__ );
		mfem::real_t const *const values = solved.HostRead();

		int const elementTotal = mesh.GetNE();

		/*
		 * UNDER A DEVICE THE POINTS COME FROM THE DEVICE. The cost of the host
		 * loop below is the geometry and the potential at every point --
		 * Transform, Weight and CalcShape, 87% of it on fixed-f-diiid, on one
		 * core, since a Device switches the loop's threading off -- and
		 * DevicePlasmaLoops already holds the radius, z and weight of every
		 * point of exactly this rule, sourceRule() at sourceQuadratureExtra,
		 * in this order. So one kernel adds psi, and the host classifies.
		 * The conductor split keeps the host loop: psi_c at a point is the
		 * source integrator's table, which the kernel does not add.
		 */
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) && !conductorFieldSet
		     && plasmaLoops.prepare( *potentialFes, sourceQuadratureExtra, coordinates.get() ) )
		{
			mfem::Vector psiAt;
			mfem::Vector const *radiusAt = nullptr;
			mfem::Vector const *zAt = nullptr;
			mfem::Vector const *weightAt = nullptr;
			int perElement = 0;
			if ( plasmaLoops.pointValues( solved, 0, psiAt, radiusAt, zAt, weightAt,
			                              perElement ) )
			{
				// Back on the host for the raw readers after this one: a device
				// read leaves the host page protected under the debug backend.
				solved.HostRead();
				countedHostRead( psiAt, __LINE__ );
				mfem::real_t const *const psiHost = psiAt.HostRead();
				mfem::real_t const *const radiusHost = radiusAt->HostRead();
				mfem::real_t const *const zHost = zAt->HostRead();
				mfem::real_t const *const weightHost = weightAt->HostRead();

				if ( points != nullptr )
					points->assign( static_cast< std::size_t >( elementTotal )
					                * static_cast< std::size_t >( perElement ),
					                ClassifiedPoint() );

				ElementMaterials record;
				record.materialArea.assign( static_cast< std::size_t >( table.size() ), 0.0 );
				for ( int e = 0; e < elementTotal; ++e )
				{
					std::vector< ElementMaterials::Weight > own;
					own.reserve( static_cast< std::size_t >( perElement ) );
					bool faulted = false;
					for ( int i = 0; i < perElement; ++i )
					{
						std::size_t const at = static_cast< std::size_t >( e )
						                       * static_cast< std::size_t >( perElement )
						                       + static_cast< std::size_t >( i );
						double const radius = radiusHost[ at ];
						double const z = zHost[ at ];
						double const weight = weightHost[ at ];
						double const psi = psiHost[ at ];

						bool fault = false;
						int const material = materialAt( table, e, radius, z, psi, &fault );
						faulted = faulted || fault;
						own.push_back( ElementMaterials::Weight{ material, weight } );

						if ( points != nullptr )
						{
							ClassifiedPoint &out = ( *points )[ at ];
							out.element = e;
							out.radius = radius;
							out.z = z;
							out.weight = weight;
							out.psi = psi;
							out.material = material;
						}
					}
					record.addElement( table, std::move( own ), faulted,
					                   plasmaComponentMask.isExcluded( e ),
					                   mesh.GetAttribute( e ) );
				}
				return record;
			}
		}

		// Sizes first, serially, as buildConductorCache() does: the point
		// offsets are a prefix sum and the rule lookup is a table read.
		/*
		 * AN ELEMENT THE CUT RULE CERTIFIES CUT IS CLASSIFIED ON ITS RULE: the
		 * plasma's fraction is then the inside rule's share of the element,
		 * the plasma the residual integrates (EDGE-NEWTON-PLAN.md section 5.1),
		 * and its points are the cut rule's. Decided first, serially, since
		 * the points' offsets follow from it.
		 * TODO(CE-6): K1 and K3; the cut path is host-only until then.
		 */
		std::vector< CutQuadrature< mfem::real_t > > cutRules;
		if ( sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies() )
		{
			cutRules.resize( static_cast< std::size_t >( elementTotal ) );
			mfem::Array< int > dofs;
			for ( int e = 0; e < elementTotal; ++e )
			{
				potentialFes->GetElementVDofs( e, dofs );
				mfem::Vector elfun( dofs.Size() );
				for ( int j = 0; j < dofs.Size(); ++j )
					elfun( j ) = values[ dofs[ j ] ];
				if ( !cutRuleAt( e, elfun, cutRules[ static_cast< std::size_t >( e ) ] ) )
					cutRules[ static_cast< std::size_t >( e ) ] = CutQuadrature< mfem::real_t >{};
			}
		}
		auto cutOf = [ & ]( int e ) -> CutQuadrature< mfem::real_t > const *
		{
			if ( cutRules.empty() )
				return nullptr;
			CutQuadrature< mfem::real_t > const &rule = cutRules[ static_cast< std::size_t >( e ) ];
			return rule.inside.empty() && rule.outside.empty() ? nullptr : &rule;
		};

		std::vector< int > pointOffset( static_cast< std::size_t >( elementTotal ) + 1, 0 );
		for ( int e = 0; e < elementTotal; ++e )
		{
			mfem::IsoparametricTransformation shapeOnly;
			mesh.GetElementTransformation( e, &shapeOnly );
			CutQuadrature< mfem::real_t > const *cut = cutOf( e );
			pointOffset[ static_cast< std::size_t >( e ) + 1 ]
				= pointOffset[ static_cast< std::size_t >( e ) ]
				  + ( cut ? static_cast< int >( cut->inside.size() + cut->outside.size() )
				          : sourceRule( *potentialFes->GetFE( e ), shapeOnly,
				                        sourceQuadratureExtra ).GetNPoints() );
		}
		if ( points != nullptr )
			points->assign( static_cast< std::size_t >(
				pointOffset[ static_cast< std::size_t >( elementTotal ) ] ),
				ClassifiedPoint() );

		std::vector< std::vector< ElementMaterials::Weight > > weights(
			static_cast< std::size_t >( elementTotal ) );
		std::vector< char > faulted( static_cast< std::size_t >( elementTotal ), 0 );

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			// Every piece of scratch inside the body, for the reasons
			// assemblePlasmaCurrent() gives, and the transformation per thread.
			mfem::Array< int > dofs;
			mfem::DofTransformation doftrans;
			mfem::Vector shape;
			mfem::Vector point;

			mfem::FiniteElement const &el = *potentialFes->GetFE( e );
			thread_local mfem::IsoparametricTransformation scratch;
			mesh.GetElementTransformation( e, &scratch );
			potentialFes->GetElementDofs( e, dofs, doftrans );
			int const dof = el.GetDof();
			shape.SetSize( dof );

			mfem::IntegrationRule const &ir =
				sourceRule( el, scratch, sourceQuadratureExtra );
			std::vector< ElementMaterials::Weight > &own =
				weights[ static_cast< std::size_t >( e ) ];
			own.reserve( static_cast< std::size_t >( ir.GetNPoints() ) );
			std::size_t const base = static_cast< std::size_t >(
				pointOffset[ static_cast< std::size_t >( e ) ] );

			if ( CutQuadrature< mfem::real_t > const *cut = cutOf( e ) )
			{
				// The cut rule's points: inside the plasma by construction,
				// outside it likewise, each classified by the table at its own
				// flux as every other point is.
				std::size_t at = base;
				mfem::IntegrationPoint ip;
				for ( auto const *side : { &cut->inside, &cut->outside } )
					for ( auto const &p : *side )
					{
						ip.Set2( p.x, p.y );
						scratch.SetIntPoint( &ip );
						el.CalcShape( ip, shape );
						scratch.Transform( ip, point );
						double psi = 0.0;
						for ( int j = 0; j < dof; ++j )
							psi += shape( j )*values[ dofs[ j ] ];
						double const weight = p.weight*scratch.Weight();
						bool fault = false;
						int const material = materialAt( table, e, point( 0 ), point( 1 ), psi, &fault );
						if ( fault )
							faulted[ static_cast< std::size_t >( e ) ] = 1;
						own.push_back( ElementMaterials::Weight{ material, weight } );
						if ( points != nullptr )
						{
							ClassifiedPoint &out = ( *points )[ at ];
							out.element = e;
							out.radius = point( 0 );
							out.z = point( 1 );
							out.weight = weight;
							out.psi = psi;
							out.material = material;
						}
						++at;
					}
				continue;
			}

			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( i );
				scratch.SetIntPoint( &ip );
				el.CalcShape( ip, shape );
				scratch.Transform( ip, point );

				double const radius = point( 0 );
				double const z = point( 1 );
				double const weight = ip.weight*scratch.Weight();

				double psi = 0.0;
				for ( int j = 0; j < dof; ++j )
					psi += shape( j )*values[ dofs[ j ] ];
				// THE TOTAL, as the integrator's sourceValue() is handed it.
				psi += conductorPsiAtQuadrature( e, i );

				bool fault = false;
				int const material = materialAt( table, e, radius, z, psi, &fault );
				if ( fault )
					faulted[ static_cast< std::size_t >( e ) ] = 1;

				own.push_back( ElementMaterials::Weight{ material, weight } );

				if ( points != nullptr )
				{
					ClassifiedPoint &out = ( *points )[ base + static_cast< std::size_t >( i ) ];
					out.element = e;
					out.radius = radius;
					out.z = z;
					out.weight = weight;
					out.psi = psi;
					out.material = material;
				}
			}
		}

		// IN ELEMENT ORDER, serially, so the record and its sums are the same
		// bits at every thread count.
		ElementMaterials record;
		record.materialArea.assign( static_cast< std::size_t >( table.size() ), 0.0 );
		for ( int e = 0; e < elementTotal; ++e )
			record.addElement( table, std::move( weights[ static_cast< std::size_t >( e ) ] ),
			                   faulted[ static_cast< std::size_t >( e ) ] != 0,
			                   plasmaComponentMask.isExcluded( e ),
			                   mesh.GetAttribute( e ) );
		return record;
	}

	int GradShafranovSolver::materialAt( MaterialTable const &table, int element,
	                                     double radius, double z, double totalPsi,
	                                     bool *fault ) const
	{
		// The fill and the exclusions, at element granularity, exactly as
		// SourceIntegrator::elementCarriesPlasma() reads the same mask; then
		// the support at the total flux, which is the test `f()` applies.
		NormalisedSource const *const confined = plasmaSource();
		bool const plasma = elementInPlasma( element )
		                    && ( confined == nullptr
		                         || confined->insidePlasma( radius, z, totalPsi ) );
		int const conductor = table.conductorContaining( radius, z );

		if ( fault != nullptr )
			*fault = plasma && conductor >= 0;
		// Copper wins over vacuum, and plasma in copper is a fault that
		// is counted and still goes to the copper.
		if ( conductor >= 0 )
			return conductor;
		return plasma ? MaterialTable::plasma : MaterialTable::vacuum;
	}

	void GradShafranovSolver::assembleCurrentColumn( mfem::Vector const &state,
	                                                 mfem::Vector &out ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		out.SetSize( state.Size() );
		zeroOnHost( out );
		if ( !normalisedSource )
			return;

		double const scale = normalisedSource->currentScale();
		if ( scale == 0.0 )
			return;

		// The device route, left device-valid: this column is a right-hand
		// side of the trace solve and goes nowhere near the host on its way
		// there. See assemblePlasmaCurrent().
		if ( iterateIsResident( state ) && !reactionStabilization )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.scatter( PlasmaQuantity::CurrentColumn, view,
			                             npcConstants, state, blockOffsets[ 1 ],
			                             static_cast<mfem::real_t>( scale ), out ) )
			{
				++iterateDeviceTaken;
				return;
			}
			++iterateDeviceDeclined;
		}

		// The loop below indexes the iterate raw. One funnel here rather than
		// one per read, and it is unconditional: ordering is not a guard.
		// DEVICE-PLAN.md section 1.2.
		countedHostRead( state, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		std::exception_ptr failure;

		/*
		 * THE SCATTER IS DISJOINT BY CONSTRUCTION, WHICH IS A STRONGER POSITION
		 * THAN MFEM'S OWN THREADED ELEMENT LOOP IS IN.
		 *
		 * The potential space is an L2_FECollection, so no two elements share a
		 * potential dof: `out( potentialStart + dofs[ j ] )` is written by
		 * exactly one element. No colouring, no atomics, and -- the part that
		 * matters for the acceptance -- each dof's accumulation order is
		 * UNCHANGED, so this loop is bit-identical both to itself at any other
		 * thread count and to the serial loop it replaces. Compare the scalar
		 * accumulators in assemblePlasmaCurrent(), where that second property
		 * is not available.
		 */
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			// The source may throw; see assemblePlasmaCurrent() for why the
			// exception is caught here rather than allowed to leave the region.
			try
			{
				// XP-1. Every quantity assembled in this loop is about the PLASMA
				// term -- scaledF, scaledDFdPsi, the normalisation derivatives --
				// and all of them are zero on an element the fill did not reach, so
				// the element is skipped whole. Only meq::SourceIntegrator needs the
				// fOutsidePlasma() branch, because only f() carries the coils.
				if ( !elementInPlasma( e ) )
					continue;

				// INSIDE THE BODY, all four. See assemblePlasmaCurrent().
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				/*
				 * ON THE RESIDUAL'S RULE where it certifies the element cut:
				 * -w ( F/scale )/R at the inside points, ungated. The scale moves
				 * no edge, so there is no edge part (EDGE-NEWTON-PLAN.md
				 * section 1.5). TODO(CE-6): K4.
				 */
				{
					mfem::Vector elfun;
					CutQuadrature< mfem::real_t > cut;
					if ( borderCutElement( state, e, dofs, elfun, cut ) )
					{
						mfem::Vector local( dof );
						local = 0.0;
						double total = 0.0;
						sourceIntegrator->integrateCutBorder( el, scratch, elfun, cut,
							[ this, scale ]( double radius, double z, double psi )
							{
								return -normalisedSource->scaledFInsidePlasma( radius, z, psi )/scale;
							}, nullptr, local, total );
						for ( int j = 0; j < dof; ++j )
							out( potentialStart + dofs[ j ] ) += local( j );
						continue;
					}
				}

				mfem::IntegrationRule const &ir =
					sourceRule( el, scratch, sourceQuadratureExtra );
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					scratch.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					scratch.Transform( ip, point );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					// F carries the scale linearly, so dF/d(scale) is F/scale --
					// and the residual's source term is -w F/R, so this is that
					// term divided by the scale. Exact, and one loop.
					double const derivative =
						normalisedSource->scaledF( point( 0 ), point( 1 ), psi )/scale;
					double const factor =
						-ip.weight*scratch.Weight()*derivative/point( 0 );
					for ( int j = 0; j < dof; ++j )
						out( potentialStart + dofs[ j ] ) += factor*shape( j );
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );

		// F is linear in the scale, so tau's c is too, on every face.
		if ( reactionStabilization
		     && !addReactionFaceColumns( state, 1,
				[ & ]( double radius, double z, double psi, double *g )
				{
					g[ 0 ] = normalisedSource->scaledF( radius, z, psi )/scale;
					return true;
				}, { &out } ) )
			throw std::logic_error( "meq::GradShafranovSolver::assembleCurrentColumn: the face term refused" );
	}

	void GradShafranovSolver::assembleCurrentNormalisationCorner(
		mfem::Vector const &state, double &againstAxis,
		double &againstBoundary ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		againstAxis = 0.0;
		againstBoundary = 0.0;

		if ( !normalisedSource )
			return;

		/*
		 * THE CAPABILITY TEST IS HOISTED OUT OF THE QUADRATURE LOOP, AND WHAT
		 * REPLACES IT IS A DIFFERENCE RATHER THAN A ZERO.
		 *
		 * Asking inside the loop was wrong twice over. It made the answer depend
		 * on WHERE a source first refused -- a refusal is a property of the type
		 * and arrives at the first point, but a partial sum over the elements
		 * already walked would have been returned if it ever arrived later --
		 * and, worse, it left both entries at their initialised 0.0 with no
		 * warning and no fallback. Its sibling assembleNormalisationColumn()
		 * falls back to a central difference in the same situation: one degraded
		 * and the other DELETED, which is the asymmetry this removes.
		 *
		 * AND A DELETED CORNER HAS A MEASURED COST rather than a theoretical
		 * one. CLAUDE_FB.md records the current-bordered solve without these two
		 * entries converging LINEARLY, at a clean geometric contraction of about
		 * 0.8 a step; supplying them took iteration 60's residual from 7.06e-08
		 * to 1.69e-10. So the silent branch turned a quadratic Newton into a
		 * linear one and said nothing, which is the failure this project calls
		 * a green suite compatible with a broken solver.
		 *
		 * The probe is one quadrature point of one element in the plasma. A
		 * refusal is a property of the source's TYPE, so one answer settles it
		 * for the whole mesh -- and asking a source that refuses costs nothing,
		 * since the base implementation sets neither output.
		 */
		bool analytic = false;
		{
			double probeAxis = 0.0;
			double probeBoundary = 0.0;
			analytic = normalisedSource->normalisationDerivatives(
				1.0, 0.0, normalisedSource->normalisation(), probeAxis,
				probeBoundary );
		}

		if ( !analytic )
		{
			/*
			 * THE SAME CENTRAL DIFFERENCE THE COLUMN FALLS BACK TO, on the same
			 * step, and of the integral rather than of its integrand:
			 * assemblePlasmaCurrent() IS the integral these are the derivatives
			 * of, so differencing it needs nothing this class does not already
			 * have.
			 *
			 * THE NORMALISATION IS RESTORED BEFORE RETURNING. Everything else in
			 * this solve reads the source's normalisation where it finds it, so
			 * leaving it perturbed by h would be a silent corruption of the next
			 * assembly -- the same trap recoverPeak() documents for the
			 * potential.
			 */
			double const axis = normalisedSource->normalisation();
			double const boundary = normalisedSource->boundaryNormalisation();

			double const hAxis = normalisationDifferenceStep( axis );
			normalisedSource->setNormalisation( axis + hAxis, boundary );
			double const axisUp = assemblePlasmaCurrent( state );
			normalisedSource->setNormalisation( axis - hAxis, boundary );
			double const axisDown = assemblePlasmaCurrent( state );

			double const hBoundary =
				normalisationDifferenceStep( boundary != 0.0 ? boundary : axis );
			normalisedSource->setNormalisation( axis, boundary + hBoundary );
			double const boundaryUp = assemblePlasmaCurrent( state );
			normalisedSource->setNormalisation( axis, boundary - hBoundary );
			double const boundaryDown = assemblePlasmaCurrent( state );

			normalisedSource->setNormalisation( axis, boundary );

			againstAxis = ( axisUp - axisDown )/( 2.0*hAxis );
			againstBoundary = ( boundaryUp - boundaryDown )/( 2.0*hBoundary );
			return;
		}

		// The device route: both partial sums per element in one launch, summed
		// here in element order exactly as below. See assemblePlasmaCurrent().
		if ( iterateIsResident( state ) )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.integrate( PlasmaQuantity::NormalisationCorner,
			                               view, npcConstants, state,
			                               blockOffsets[ 1 ], plasmaLoopFirst,
			                               &plasmaLoopSecond ) )
			{
				++iterateDeviceTaken;
				countedHostRead( plasmaLoopFirst, __LINE__ );
				countedHostRead( plasmaLoopSecond, __LINE__ );
				for ( int e = 0; e < plasmaLoopFirst.Size(); ++e )
				{
					againstAxis += plasmaLoopFirst( e );
					againstBoundary += plasmaLoopSecond( e );
				}
				return;
			}
			++iterateDeviceDeclined;
		}

		// The loop below indexes the iterate raw. One funnel here rather than
		// one per read, and it is unconditional: ordering is not a guard. It
		// sits after the differenced branch, which reaches the state only
		// through assemblePlasmaCurrent() and that funnels -- or routes --
		// for itself. DEVICE-PLAN.md section 1.2.
		countedHostRead( state, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();

		// Two partial sums per element, summed in element order afterwards; see
		// assemblePlasmaCurrent() for why this is not a reduction( + : ) and for
		// what it does and does not reproduce exactly.
		std::vector<double> perElementAxis(
			static_cast<std::size_t>( elementTotal ), 0.0 );
		std::vector<double> perElementBoundary(
			static_cast<std::size_t>( elementTotal ), 0.0 );
		std::exception_ptr failure;

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			// The throw below is this function's own and is caught by the same
			// machinery the source's is; see assemblePlasmaCurrent(). It is
			// rethrown after the region, so the message a caller sees and the
			// fact that it aborts the assembly are both unchanged -- only the
			// point at which the stack unwinds moves.
			try
			{
				// XP-1. Every quantity assembled in this loop is about the PLASMA
				// term -- scaledF, scaledDFdPsi, the normalisation derivatives --
				// and all of them are zero on an element the fill did not reach, so
				// the element is skipped whole. Only meq::SourceIntegrator needs the
				// fOutsidePlasma() branch, because only f() carries the coils.
				if ( !elementInPlasma( e ) )
					continue;

				// INSIDE THE BODY, all four. See assemblePlasmaCurrent().
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				/*
				 * ON THE RESIDUAL'S RULE where it certifies the element cut: the
				 * normalisation derivatives at the inside points, ungated, and
				 * against psi_bnd the edge's part, - s int [F_p]/( R |grad psi_h| ),
				 * the delivered current growing as the edge moves out
				 * (EDGE-NEWTON-PLAN.md section 1.5). TODO(CE-6): K4.
				 */
				{
					mfem::Vector elfun;
					CutQuadrature< mfem::real_t > cut;
					if ( borderCutElement( state, e, dofs, elfun, cut ) )
					{
						mfem::Vector local( dof );
						local = 0.0;
						double axisTotal = 0.0;
						double boundaryTotal = 0.0;
						std::function< double( double, double ) > const jump = [ this ]( double radius, double z )
						{
							return -normalisedSource->edgeJump( radius, z );
						};
						for ( bool const againstTheAxis : { true, false } )
							sourceIntegrator->integrateCutBorder( el, scratch, elfun, cut,
								[ this, againstTheAxis ]( double radius, double z, double psi )
								{
									double dFdAxis = 0.0;
									double dFdBoundary = 0.0;
									normalisedSource->normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis,
									                                                        dFdBoundary );
									return againstTheAxis ? dFdAxis : dFdBoundary;
								}, againstTheAxis ? nullptr : &jump, local,
								againstTheAxis ? axisTotal : boundaryTotal );
						perElementAxis[ static_cast<std::size_t>( e ) ] = axisTotal;
						perElementBoundary[ static_cast<std::size_t>( e ) ] = boundaryTotal;
						continue;
					}
				}

				mfem::IntegrationRule const &ir =
					sourceRule( el, scratch, sourceQuadratureExtra );
				double axisSum = 0.0;
				double boundarySum = 0.0;
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					scratch.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					scratch.Transform( ip, point );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					double dAxis = 0.0;
					double dBoundary = 0.0;
					// THE PROBE ABOVE SETTLED THIS, so a refusal here means the
					// source's answer depends on its arguments -- which the
					// interface does not permit, and which would otherwise leave a
					// partial sum looking like an assembled corner.
					if ( !normalisedSource->normalisationDerivatives(
						     point( 0 ), point( 1 ), psi, dAxis, dBoundary ) )
						throw std::logic_error(
							"meq::GradShafranovSolver::assembleCurrentNormalisationCorner: "
							"the source supplied normalisationDerivatives() at the probe and "
							"refused at a quadrature point -- the capability must not depend "
							"on the point" );

					double const w = ip.weight*scratch.Weight()/point( 0 );
					axisSum += w*dAxis;
					boundarySum += w*dBoundary;
				}
				perElementAxis[ static_cast<std::size_t>( e ) ] = axisSum;
				perElementBoundary[ static_cast<std::size_t>( e ) ] = boundarySum;
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );

		for ( int e = 0; e < elementTotal; ++e )
		{
			againstAxis += perElementAxis[ static_cast<std::size_t>( e ) ];
			againstBoundary += perElementBoundary[ static_cast<std::size_t>( e ) ];
		}
	}

	void GradShafranovSolver::assembleCurrentRow( mfem::Vector const &state,
	                                              mfem::Vector &out,
	                                              std::vector<int> *support ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		out.SetSize( state.Size() );
		zeroOnHost( out );

		if ( support )
			support->clear();
		if ( !normalisedSource )
			return;

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();

		/*
		 * THE SUPPORT, AND WHY IT IS A SECOND PASS RATHER THAN A PUSH INSIDE
		 * THE QUADRATURE LOOP.
		 *
		 * The loop below is threaded, and a shared list pushed to from every
		 * thread is the one thing this file's own hazard note forbids. The set
		 * wanted is `the potential dofs of the elements the plasma fill
		 * reached`, which is pure indexing -- no quadrature, no source -- so it
		 * is cheaper to walk it again serially than to synchronise it. The
		 * potential space is L2, so no two elements share a dof and the sort is
		 * a formality; it is done anyway because meq::CompressedRows requires
		 * ascending order for its exactness and that requirement should not
		 * rest on a property of the space.
		 *
		 * A lambda because both routes need it: it reads no state, so the
		 * device route builds it on the host exactly as the host route does.
		 */
		auto collectSupport = [ & ]()
		{
			mfem::Array<int> supportDofs;
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				if ( !elementInPlasma( e ) )
					continue;
				potentialFes->GetElementDofs( e, supportDofs );
				for ( int j = 0; j < supportDofs.Size(); ++j )
					support->push_back( potentialStart + supportDofs[ j ] );
			}
			std::sort( support->begin(), support->end() );
			support->erase( std::unique( support->begin(), support->end() ),
			                support->end() );
		};

		/*
		 * THE DEVICE ROUTE, AND THE ONE CHECK IT DOES NOT MAKE.
		 *
		 * firstNonzeroOutside() below reads the whole row on the host, which is
		 * the transfer this route exists to avoid. It guards the support and
		 * the scatter falling out of step, and on this route they cannot: the
		 * kernel scatters into exactly the elements whose flag is set, and
		 * plasmaLoopsAvailable() refuses unless those flags ARE the
		 * elementInPlasma() the support is collected from.
		 */
		if ( iterateIsResident( state ) )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.scatter( PlasmaQuantity::CurrentRow, view,
			                             npcConstants, state, potentialStart,
			                             1.0, out ) )
			{
				++iterateDeviceTaken;
				if ( support )
					collectSupport();
				return;
			}
			++iterateDeviceDeclined;
		}

		// The loop below indexes the iterate raw. One funnel here rather than
		// one per read, and it is unconditional: ordering is not a guard.
		// DEVICE-PLAN.md section 1.2.
		countedHostRead( state, __LINE__ );
		std::exception_ptr failure;

		// Disjoint L2 scatter, so bit-identical both across thread counts and
		// against the serial loop; see assembleCurrentColumn().
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				// XP-1. Every quantity assembled in this loop is about the PLASMA
				// term -- scaledF, scaledDFdPsi, the normalisation derivatives --
				// and all of them are zero on an element the fill did not reach, so
				// the element is skipped whole. Only meq::SourceIntegrator needs the
				// fOutsidePlasma() branch, because only f() carries the coils.
				if ( !elementInPlasma( e ) )
					continue;

				// INSIDE THE BODY, all four. See assemblePlasmaCurrent().
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				/*
				 * ON THE RESIDUAL'S RULE where it certifies the element cut: the
				 * plasma term's dF/dpsi at the inside points, ungated, and the
				 * edge's part, + s int [F_p] phi_j/( R |grad psi_h| ): the current
				 * grows as psi_h rises at the edge and moves it out
				 * (EDGE-NEWTON-PLAN.md section 1.5). Without it Newton on a
				 * prescribed current goes linear, as without the corner.
				 * TODO(CE-6): K4.
				 */
				{
					mfem::Vector elfun;
					CutQuadrature< mfem::real_t > cut;
					if ( borderCutElement( state, e, dofs, elfun, cut ) )
					{
						mfem::Vector local( dof );
						local = 0.0;
						double total = 0.0;
						std::function< double( double, double ) > const jump = [ this ]( double radius, double z )
						{
							return normalisedSource->edgeJump( radius, z );
						};
						sourceIntegrator->integrateCutBorder( el, scratch, elfun, cut,
							[ this ]( double radius, double z, double psi )
							{
								return normalisedSource->scaledDFdPsiInsidePlasma( radius, z, psi );
							}, &jump, local, total );
						for ( int j = 0; j < dof; ++j )
							out( potentialStart + dofs[ j ] ) += local( j );
						continue;
					}
				}

				mfem::IntegrationRule const &ir =
					sourceRule( el, scratch, sourceQuadratureExtra );
				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					scratch.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					scratch.Transform( ip, point );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					// d/dx of int F/R: the plasma's own dF/dpsi against the shape
					// functions. NOT negated -- this is the constraint's gradient,
					// not a residual contribution.
					double const factor =
						ip.weight*scratch.Weight()
						*normalisedSource->scaledDFdPsi( point( 0 ), point( 1 ), psi )
						/point( 0 );
					for ( int j = 0; j < dof; ++j )
						out( potentialStart + dofs[ j ] ) += factor*shape( j );
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );

		if ( support )
		{
			collectSupport();

			// As in exteriorTransmissionRows(): the list is checked against the
			// row it claims to describe, not trusted. A compressed contraction
			// against a row with a non-zero outside its support drops terms, and
			// a border row wrong in magnitude converges to a different answer
			// rather than failing.
			if ( firstNonzeroOutside( out, *support ) >= 0 )
				throw std::logic_error(
					"meq::GradShafranovSolver::assembleCurrentRow: the current "
					"row is non-zero at an index its recorded support does not "
					"list -- the support and the scatter have fallen out of "
					"step" );
		}
	}

	/*
	 * THE EXTERIOR COLUMNS, EXACTLY, AND WHY THERE IS A CLOSED FORM AT ALL.
	 *
	 * `a` reaches the residual through ONE route and it is a pure LOAD.
	 * prepare() wraps the datum as a PathTraceCoefficient of `-g` and assembles
	 * it into the FLUX BLOCK of the right hand side through a single
	 * VectorBoundaryFluxLFIntegrator over `gammaHMarker` -- see the block in
	 * prepare() that builds `fluxRhs`. `mfem::HDGExtensionIntegrator`, on the
	 * flux MASS form, is the solution-dependent half of the transferred datum
	 * and never sees `g` at all. Nothing else in the assembly reads `a`.
	 *
	 * So with `g( x ) = sum_m a_m phi_m( x ) + psi_coil( x )`,
	 *
	 *     b_flux( a ) = b_flux( 0 ) + sum_m a_m L[ -phi_m ]
	 *
	 * with `L` that one boundary-face assembly, and the residual is affine in
	 * the load with a state-independent operator -- DarcyNPCOperator holds the
	 * load by reference and NPCGradient substitutes ZeroLoad, so the JACOBIAN
	 * does not read it. The column is therefore a single Gamma_h face assembly
	 * per mode, constant for the life of the mesh.
	 *
	 * **IT IS AFFINE BY CONSTRUCTION AND NOT BY LUCK.** The exterior is the
	 * vacuum: source free, and the operator there is linear. That is the same
	 * fact that makes the Gegenbauer modes decay independently and the DtN map
	 * diagonal, so a problem on which this were non-linear is one on which
	 * meq::ExteriorDtN does not apply. A current outside Gamma would break it
	 * and is refused -- requireConductorsOutsideGamma().
	 *
	 * WHAT IT REPLACES: `Modes + 2` full preparations and residual evaluations
	 * per solve, differencing a map that was linear all along. The probe is
	 * kept as BorderColumn::Differenced, because it is the reference this is
	 * measured against and it is how this tree tells a repair from a
	 * coincidence -- theExteriorColumnsAreExact asserts the two agree.
	 *
	 * THE RULE, THE MARKER AND THE SIGN ARE prepare()'s OWN, and that is not
	 * tidiness: the column is the derivative of the ASSEMBLED residual, so a
	 * different quadrature rule makes it the derivative of a different
	 * function. Changing either place alone is a silent wrong Jacobian, which
	 * costs the ORDER and no error norm sees it.
	 */
	void GradShafranovSolver::setLocalFactorMode( LocalFactorMode choice )
	{
		localFactorChoice = choice;
		prepared = false;
	}

	GradShafranovSolver::LocalFactorMode
	GradShafranovSolver::localFactorMode() const
	{
		return localFactorChoice;
	}

	void GradShafranovSolver::setTraceAssemblyMode( TraceAssemblyMode choice )
	{
		traceAssemblyChoice = choice;
		prepared = false;
	}

	GradShafranovSolver::TraceAssemblyMode
	GradShafranovSolver::traceAssemblyMode() const
	{
		return traceAssemblyChoice;
	}

	void GradShafranovSolver::setLocalRefinement( bool on )
	{
		localRefinementValue = on;
		prepared = false;
	}

	bool GradShafranovSolver::localRefinement() const
	{
		return localRefinementValue;
	}

	/*
	 * WHETHER EACH BATCHED PATH WAS TAKEN, AND EVERY ONE OF THEM CAN SAY NO.
	 *
	 * These are not "did the caller ask" -- that is what the setters above
	 * report. They are MFEM's own predicates, and every one of the three modes
	 * falls back silently when its preconditions are not met: a nonlinear face
	 * constraint, blocks of differing size, a connectivity that does not suit,
	 * a problem that is not under NPC. MFEM's documentation on
	 * CanBatchPotFaceAssembly() says to ask rather than to infer from a timing,
	 * because the run-to-run scatter is wider than what the mode costs -- and
	 * the mode was unreachable for every caller in its own tree until somebody
	 * looked, with no timing revealing it.
	 *
	 * False before prepare(), when there is no hybridization to ask.
	 */
	bool GradShafranovSolver::batchedPotFaceAssemblyTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchPotFaceAssembly();
	}

	bool GradShafranovSolver::batchedConstraintAssemblyTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchConstraintAssembly();
	}

	CoordinateField &GradShafranovSolver::coordinateField() const
	{
		return *coordinates;
	}

	bool GradShafranovSolver::faceWeightsOnDevice() const
	{
		return darcy && interiorFaceIntegrator != nullptr
			&& mfem::HDGFaceWeightsOnDevice( *interiorFaceIntegrator, *potentialFes );
	}

	bool GradShafranovSolver::fluxMassWeightsOnDevice() const
	{
		return darcy && fluxMassIntegrator != nullptr
			&& mfem::HDGElementMassOnDevice( *fluxMassIntegrator, *fluxFes );
	}

	bool GradShafranovSolver::batchedReconstructionTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		if ( h == nullptr || !isPostProcessed() || totalFluxGf.FESpace() == nullptr )
			return false;
		return h->CanBatchReconstructTotalFlux( *totalFluxGf.FESpace() )
		       && darcy->CanBatchReconstruction( totalFluxGf, enrichedFluxGf,
		                                         postProcessedGf, enrichedTraceGf );
	}

	bool GradShafranovSolver::fluxMassIsPrefactored() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->FluxMassIsPrefactored();
	}

	bool GradShafranovSolver::condensationCacheTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanCacheCondensation();
	}

	bool GradShafranovSolver::batchedNonlinearResidualTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchNonlinearResidual();
	}

	bool GradShafranovSolver::batchedNonlinearGradientTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchNonlinearGradient();
	}

	bool GradShafranovSolver::deviceIntegrandTaken() const
	{
		return deviceIntegrandInUse;
	}

	bool GradShafranovSolver::borderDotsRanOnDevice() const
	{
		return borderDotsOnDevice;
	}

	long GradShafranovSolver::axisRoutesTakenOnDevice() const
	{
		return axisDeviceTaken;
	}

	long GradShafranovSolver::axisRoutesDeclinedOnDevice() const
	{
		return axisDeviceDeclined;
	}

	long GradShafranovSolver::iterateRoutesTakenOnDevice() const
	{
		return iterateDeviceTaken;
	}

	long GradShafranovSolver::iterateRoutesDeclinedOnDevice() const
	{
		return iterateDeviceDeclined;
	}

	bool GradShafranovSolver::iterateIsResident( mfem::Vector const &state ) const
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		if ( axisDeviceRouteForced() )
			return true;
		return vectorIsResident( state );
	}

	bool GradShafranovSolver::vectorIsResident( mfem::Vector const &v ) const
	{
		if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return false;
		mfem::Memory<mfem::real_t> const &memory = v.GetMemory();
		return memory.DeviceIsValid() && !memory.HostIsValid();
	}

	bool GradShafranovSolver::plasmaLoopsAvailable( SourceView &view ) const
	{
		if ( normalisedSource == nullptr || !potentialFes )
			return false;
		// npcConstants is populated by the device NPC operator and by nothing
		// else, so without one there is nothing to borrow.
		if ( !deviceIntegrandInUse )
			return false;
		if ( static_cast<Source const *>( normalisedSource ) != nonlinearSource )
			return false;

		std::vector<KnotView> knots;
		if ( !makePlasmaSourceView( *normalisedSource, view, knots ) )
			return false;

		// THE KNOTS THE OPERATOR UPLOADED MUST BE THESE, or `view` indexes a
		// different table. Equal by construction today -- one source, one
		// makePlasmaSourceView() -- and compared because that is a property of
		// two call sites rather than of either.
		if ( npcConstants.knotShadow.size() != knots.size()
		     || ( !knots.empty()
		          && std::memcmp( npcConstants.knotShadow.data(), knots.data(),
		                          knots.size()*sizeof( KnotView ) ) != 0 ) )
			return false;

		// AND THE PLASMA MASK, which the host loops read LIVE through
		// elementInPlasma() and the operator froze at its last rebuild. Under a
		// support frozen within a solve the two are one array; under a moving
		// one they can part, and then this is the host loop.
		int const elementTotal = potentialFes->GetNE();
		if ( npcConstants.elementCount != elementTotal
		     || static_cast<int>( npcConstants.flagShadow.size() ) != elementTotal )
			return false;
		for ( int e = 0; e < elementTotal; ++e )
			if ( npcConstants.flagShadow[ static_cast<std::size_t>( e ) ]
			     != ( plasmaComponentMask.holds( e ) ? 1 : 0 ) )
				return false;

		// AND THE CONDUCTOR SHIFT: conductorPsiAtQuadrature() adds the cache
		// only with a conductor field set, so a cache the operator carries and
		// the host would not add is a different psi.
		std::size_t const hostShift =
			( conductorFieldSet && sourceIntegrator )
			? sourceIntegrator->conductorCacheValues().size() : 0;
		std::size_t const deviceShift = npcConstants.shiftCount > 0
			? static_cast<std::size_t>( npcConstants.shiftCount ) : 0;
		if ( hostShift != deviceShift )
			return false;

		return plasmaLoops.prepare( *potentialFes, sourceQuadratureExtra, coordinates.get() );
	}

	bool GradShafranovSolver::sourceRuleIsExplicit() const
	{
		return sourceIntegrator != nullptr
		       && sourceIntegrator->GetIntRule() != nullptr;
	}

	bool GradShafranovSolver::batchedLocalFactorTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchLocalFactor();
	}

	bool GradShafranovSolver::batchedLocalSolveTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchLocalSolve();
	}

	bool GradShafranovSolver::batchedNpcTraversalTaken() const
	{
		/*
		 * UPSTREAM'S ASK, AND IT MUST BE ASKED AFTER A SOLVE.
		 *
		 * *"Ask the predicate after the first `NPCGradient()`, which is where
		 * our tests ask it. It reads the local block storage, which does not
		 * exist at full size before then."* So this reports what the LAST
		 * solve did, like every other route predicate here, and reads false on
		 * a solver that has not run.
		 */
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchNPCTraversal();
	}

	bool GradShafranovSolver::batchedTraceAssemblyTaken() const
	{
		mfem::DarcyHybridization const *h =
			darcy ? darcy->GetHybridization() : nullptr;
		return h != nullptr && h->CanBatchTraceAssembly();
	}

	void GradShafranovSolver::addExteriorDatumIntegrator( mfem::LinearForm &form )
	{
		// g( a( x ) ) is no more polynomial in x than L_e is, so the data half
		// takes the same rule as the solution half -- which is a REQUIREMENT and
		// not a nicety: the two halves' quadrature errors cancel only under one
		// rule, and mismatched ones cost upstream's corner fixture 845x the
		// no-transfer flux error at order 2. Both defaults are 2k, so leaving
		// both alone shares too.
		form.AddBdrFaceIntegrator(
			new mfem::VectorBoundaryFluxLFIntegrator(
				*exteriorDatumCoefficient, 1.0,
				( extensionFaceOrder >= 0 )
					? &mfem::IntRules.Get( mfem::Geometry::SEGMENT,
					                       extensionFaceOrder )
					: nullptr ),
			gammaHMarker );
	}

	void GradShafranovSolver::assembleExteriorDatumLoad( mfem::Vector &out )
	{
		if ( !exteriorDatumCoefficient )
			throw std::logic_error( "meq::GradShafranovSolver::assembleExteriorDatumLoad: "
			                        "no exterior datum has been prepared" );
		// A HOST VECTOR THAT NEVER SEES THE DEVICE, so the form's zeroing and
		// its element scatter are one host buffer -- the trap prepare() and
		// assembleExteriorColumns() each meet with an alias of a device-capable
		// one. The caller copies it to wherever it is read.
		out.SetSize( fluxFes->GetVSize() );
		out.UseDevice( false );
		zeroOnHost( out );
		mfem::LinearForm form;
		form.Update( fluxFes.get(), out, 0 );
		form.UseDevice( false );
		addExteriorDatumIntegrator( form );
		form.Assemble();
		form.SyncAliasMemory( out );
	}

	bool GradShafranovSolver::assembleExteriorColumns(
		std::vector<mfem::Vector> &columns )
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		columns.clear();
		if ( !exteriorCoupling || !transferPath )
			return false;

		int const modes = exteriorCoupling->modeCount();
		int const first = ExteriorDtN::firstMode();
		int const n = blockOffsets[ 3 ];

		mfem::Vector load( fluxFes->GetVSize() );
		for ( int mode = 0; mode < modes; ++mode )
		{
			// THE SAME NEGATION prepare() APPLIES, so that this is the
			// derivative of what is actually assembled rather than of its
			// mirror image. See the sign note on the `fluxRhs` block there.
			ExteriorDtN const *dtn = exteriorCoupling;
			int const which = first + mode;
			mfem::PathTraceCoefficient basis(
				*transferPath,
				[ dtn, which ]( mfem::Vector const &x )
				{
					return -dtn->basis( which, x( 0 ), x( 1 ) );
				} );

			/*
			 * THIS WHOLE ASSEMBLY IS HOST ARITHMETIC AND MUST NOT ACQUIRE A
			 * DEVICE COPY -- IT WAS 80% OF EVERY BYTE MEQ MOVED.
			 *
			 * mfem::LinearForm::Assemble() opens with `Vector::operator=(0.0)`
			 * and its own comment says what that costs: *"The above operation
			 * is executed on device because of UseDevice(). The first use of
			 * AddElementVector() below will move it back to host"*. So the
			 * form is zeroed on the card and dragged straight back, per mode
			 * per sweep, for a buffer nothing on the device ever reads --
			 * measured at 27 transfers and 12.0 MB of the run's 14.9,
			 * MEASUREMENTS.md M-198.
			 *
			 * **BOTH FLAGS ARE NEEDED AND THAT IS WHY THE OBVIOUS FIX FAILED
			 * BEFORE.** M-187 records trying `load.UseDevice( false )` alone;
			 * it did not repair that defect, because `form` is a separate
			 * mfem::Vector with its own flag and Assemble()'s zeroing consults
			 * the FORM's, not the base's. The alias is where the device copy
			 * was, so the alias is where the flag has to go too.
			 *
			 * Nothing here is arithmetic: the answer is the same host
			 * assembly, and with no Device configured both calls are inert.
			 */
			load.UseDevice( false );
			load = 0.0;
			mfem::LinearForm form;
			form.Update( fluxFes.get(), load, 0 );
			form.UseDevice( false );
			form.AddBdrFaceIntegrator(
				new mfem::VectorBoundaryFluxLFIntegrator(
					basis, 1.0,
					( extensionFaceOrder >= 0 )
						? &mfem::IntRules.Get( mfem::Geometry::SEGMENT,
						                       extensionFaceOrder )
						: nullptr ),
				gammaHMarker );
			form.Assemble();

			/*
			 * THE FORM IS AN ALIAS OF `load` AND ASSEMBLE() WROTE THE ALIAS, SO
			 * `load`'s OWN FLAGS STILL DESCRIBE THE ZEROING ABOVE.
			 *
			 * `load` is declared once, outside this loop, and `load = 0.0` is
			 * device-aware -- Write() then a forall -- so from the second mode
			 * onwards it leaves the BASE device-valid and the host copy
			 * invalid. LinearForm::Update() then makes `form` a view onto that
			 * same buffer with its own Memory, and Assemble() fills it ON THE
			 * HOST. `load.HostRead()` below reads the base's flags, finds
			 * device-valid, and copies the device's ZEROS over the rows
			 * Assemble() just wrote.
			 *
			 * MODE 0 SURVIVES AND THE OTHERS DO NOT, WHICH IS WHAT MADE IT LOOK
			 * LIKE PHYSICS: a freshly constructed Vector has UseDevice() false,
			 * so the first `load = 0.0` runs on the host and the first column
			 * is correct. Everything after it read exactly zero under
			 * --device cuda and --device debug alike, so nine of the ten
			 * exterior columns were missing from the bordered Jacobian --
			 * which costs Newton its quadratic rate and no accuracy at all,
			 * because the exterior coupling is still exact in the RESIDUAL.
			 * MEASUREMENTS.md M-187.
			 *
			 * THE ASSEMBLED ROWS ARE ON THE ALIAS'S DEVICE COPY AND `load`'s HOST
			 * BUFFER NEVER RECEIVES THEM, so SyncAliasMemory() is the repair
			 * and it is MFEM's own: it brings the base up to date by moving
			 * the ALIAS's data, which is the fresh side here, and it is the
			 * same call formSystem() makes for the solution's three aliases.
			 *
			 * `load.UseDevice( false )` was tried first, on the theory that a
			 * once-per-mesh host assembly should simply stay off the device.
			 * It does NOT repair this -- measured, still 31 iterations -- which
			 * is what established that the data is on the alias's device copy
			 * rather than merely mismarked on the base.
			 *
			 * The HostRead() that follows is then a no-op on a host-valid
			 * buffer, and both calls are inert with no Device configured.
			 */
			form.SyncAliasMemory( load );
			countedHostRead( load, __LINE__ );

			// THE RESIDUAL CARRIES THE LOAD NEGATED: R = G( x ) - b, so
			// dr/da_m = -db/da_m and the flux block is the only one `a`
			// reaches. The potential and trace blocks are exactly zero, which
			// theExteriorColumnsAreExact asserts rather than assumes.
			columns.emplace_back( n );
			columns.back() = 0.0;
			countedHostReadWrite( columns.back(), __LINE__ );
			for ( int i = 0; i < load.Size(); ++i )
				columns.back()( i ) = -load( i );
		}
		return true;
	}

	bool GradShafranovSolver::midplaneCovector( double radius, std::vector<int> &dofs,
	                                            std::vector<double> &weights ) const
	{
		dofs.clear();
		weights.clear();
		if ( midplaneRunStart.empty()
		     || !( radius >= midplaneRunStart.front() && radius <= midplaneRunEnd ) )
			return false;

		/*
		 * midplaneFieldOf()'s SUM, TERM BY TERM: psi_h at the first run's start
		 * through its element's potential shape functions, then each panel
		 * from its start to the next one's -- or to @a radius on the last --
		 * by the same Gauss-Legendre rule, r q_R( r ) with q_R the flux block's
		 * R component negated. The rows are therefore the derivative of that
		 * field's psi with respect to the state, exactly: it is linear in it.
		 */
		mfem::IntegrationPoint reference;
		{
			int const element = midplaneRunElement.front();
			midplaneReference( element, midplaneRunStart.front(), reference );
			mfem::FiniteElement const *fe = potentialFes->GetFE( element );
			mfem::Vector shape( fe->GetDof() );
			fe->CalcShape( reference, shape );
			mfem::Array<int> elementDofs;
			potentialFes->GetElementDofs( element, elementDofs );
			for ( int i = 0; i < elementDofs.Size(); ++i )
			{
				dofs.push_back( blockOffsets[ 1 ] + elementDofs[ i ] );
				weights.push_back( shape( i ) );
			}
		}

		mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::SEGMENT,
			2*( order() + 1 ) + 3 );
		std::size_t const last = static_cast<std::size_t>(
			std::upper_bound( midplaneRunStart.begin(), midplaneRunStart.end(), radius )
			- midplaneRunStart.begin() - 1 );
		mfem::Vector shape;
		mfem::Array<int> fluxDofs;
		for ( std::size_t run = 0; run <= last; ++run )
		{
			int const element = midplaneRunElement[ run ];
			double const from = midplaneRunStart[ run ];
			double const to = run == last ? radius : midplaneRunStart[ run + 1 ];
			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			shape.SetSize( fluxFe->GetDof() );
			fluxFes->GetElementDofs( element, fluxDofs );
			fluxFes->DofsToVDofs( 0, fluxDofs );
			std::vector<double> local( static_cast<std::size_t>( fluxDofs.Size() ), 0.0 );
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				double const r = from + ( to - from )*rule.IntPoint( i ).x;
				midplaneReference( element, r, reference );
				fluxFe->CalcShape( reference, shape );
				double const w = rule.IntPoint( i ).weight*( to - from )*r;
				for ( int j = 0; j < fluxDofs.Size(); ++j )
					local[ static_cast<std::size_t>( j ) ] -= w*shape( j );
			}
			for ( int j = 0; j < fluxDofs.Size(); ++j )
			{
				dofs.push_back( fluxDofs[ j ] );
				weights.push_back( local[ static_cast<std::size_t>( j ) ] );
			}
		}
		return true;
	}

	bool GradShafranovSolver::assembleGaugeColumns( mfem::Vector const &state,
	                                                CardinalSpline const &basis,
	                                                std::vector<double> const &crossings,
	                                                std::vector<mfem::Vector> &out ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds,
		                      profile.borderAssemblyCalls );
		std::size_t const knots = basis.size();
		out.resize( knots );
		for ( mfem::Vector &column : out )
		{
			column.SetSize( state.Size() );
			zeroOnHost( column );
		}
		countedHostRead( state, __LINE__ );

		double const axis = normalisedSource->normalisation();
		double const boundary = normalisedSource->boundaryNormalisation();
		double const span = axis - boundary;
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		std::exception_ptr failure;
		int refused = 0;

		/*
		 * dF/dR_0k = ( dF/dW phi_k( Psi ) + dF/dW' phi_k'( Psi ) ) R_0k, since
		 * W = sum_j R_0j^2 phi_j/2 -- the chain rule through the interpolant,
		 * and the only place the representation enters. Every phi_k reaches
		 * every Psi, so a quadrature point adds to every column; the scatter is
		 * into each element's own potential dofs, disjoint across elements, so
		 * threaded it is bit-identical to serial as assembleNormalisationColumn()
		 * is.
		 */
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				if ( !elementInPlasma( e ) )
					continue;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				mfem::ElementTransformation &tr = scratch;

				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;
				std::vector<double> phi( knots ), phiPrime( knots );

				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				// SourceIntegrator's rule, for assembleNormalisationColumn()'s
				// reason: the column of the ASSEMBLED residual.
				int const quadratureOrder = 2*el.GetOrder() + tr.OrderW()
				                            + sourceQuadratureExtra;
				mfem::IntegrationRule const &ir =
					mfem::IntRules.Get( el.GetGeomType(), quadratureOrder );

				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					tr.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					tr.Transform( ip, point );

					double const radius = point( 0 );
					double const z = point( 1 );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					double dFdW = 0.0, dFdWPrime = 0.0;
					if ( !normalisedSource->crossingDerivatives( radius, z, psi, dFdW, dFdWPrime ) )
					{
						MEQ_OMP( atomic write )
						refused = 1;
						break;
					}
					if ( dFdW == 0.0 && dFdWPrime == 0.0 )
						continue;

					basis.basis( ( psi - boundary )/span, phi.data(), phiPrime.data(), nullptr );
					double const weight = ip.weight*tr.Weight();
					for ( std::size_t k = 0; k < knots; ++k )
					{
						double const derivative = ( dFdW*phi[ k ] + dFdWPrime*phiPrime[ k ] )*crossings[ k ];
						if ( derivative == 0.0 )
							continue;
						// SourceIntegrator's -w F/R, differentiated.
						double const factor = -weight*derivative/radius;
						mfem::Vector &column = out[ k ];
						for ( int j = 0; j < dof; ++j )
							column( potentialStart + dofs[ j ] ) += factor*shape( j );
					}
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );
		return refused == 0;
	}

	bool GradShafranovSolver::addReactionFaceGaugeColumns( mfem::Vector const &state,
	                                                       CardinalSpline const &basis,
	                                                       std::vector<double> const &crossings,
	                                                       std::vector<mfem::Vector> &out ) const
	{
		// assembleGaugeColumns()'s own integrand: dF/dR_0k =
		// ( dF/dW phi_k + dF/dW' phi_k' ) R_0k.
		double const boundary = normalisedSource->boundaryNormalisation();
		double const span = normalisedSource->normalisation() - boundary;
		std::size_t const knots = basis.size();
		std::vector<double> phi( knots ), phiPrime( knots );
		std::vector<mfem::Vector *> columns;
		for ( mfem::Vector &column : out )
			columns.push_back( &column );
		return addReactionFaceColumns( state, knots,
			[ & ]( double radius, double z, double psi, double *g )
			{
				double dFdW = 0.0, dFdWPrime = 0.0;
				if ( !normalisedSource->crossingDerivatives( radius, z, psi, dFdW, dFdWPrime ) )
					return false;
				basis.basis( ( psi - boundary )/span, phi.data(), phiPrime.data(), nullptr );
				for ( std::size_t k = 0; k < knots; ++k )
					g[ k ] = ( dFdW*phi[ k ] + dFdWPrime*phiPrime[ k ] )*crossings[ k ];
				return true;
			}, columns );
	}

	bool GradShafranovSolver::addReactionFaceColumns(
		mfem::Vector const &state, std::size_t count,
		std::function<bool( double, double, double, double * )> const &derivative,
		std::vector<mfem::Vector *> const &out ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds,
		                      profile.borderAssemblyCalls );
		auto const &following = static_cast<ReactionFollowingStabilization const &>( *reactionStabilization );
		countedHostRead( state, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const traceStart = blockOffsets[ 2 ];

		/*
		 * THE FACE TERM OF dR/dp_j, HDGDiffusionIntegrator::
		 * AssembleHDGFaceVector()'s own sum with tau replaced by d tau/d p_j:
		 * per side of a face, w = |J_f| w_ip d tau, and the side's element rows
		 * take w ( u - uhat ) phi_i, the face's trace rows w ( u - uhat ) mu_i.
		 * Linear in tau, so this IS the derivative. d tau/d p_j =
		 * followScale() d c/d p_j, and c = ( 1/R ) dF/dpsi, so by the symmetry
		 * of the mixed derivative
		 *
		 *     d c/d p_j = ( 1/R ) d/dpsi[ dF/dp_j ],
		 *
		 * the domain column's own integrand differentiated in psi -- by a
		 * central difference at the point, which costs two calls of it rather
		 * than two residuals per column. Checked against the differenced
		 * columns to 1e-9 relative (MEASUREMENTS.md M-348). Serial: the trace
		 * rows are shared between a face's two sides.
		 */
		std::vector<double> gPlus( count ), gMinus( count );
		mfem::FaceElementTransformations faceTr;
		mfem::IsoparametricTransformation elem1, elem2;
		mfem::Array<int> elementDofs, traceDofs;
		mfem::Vector elementShape, traceShape, normal( mesh.SpaceDimension() ), point;
		bool refused = false;

		auto side = [ & ]( int face, bool second )
		{
			mfem::ElementTransformation &tr = second ? *faceTr.Elem2 : *faceTr.Elem1;
			int const element = second ? faceTr.Elem2No : faceTr.Elem1No;
			mfem::FiniteElement const &el = *potentialFes->GetFE( element );
			mfem::FiniteElement const &traceEl = *traceFes->GetFaceElement( face );
			potentialFes->GetElementDofs( element, elementDofs );
			traceFes->GetFaceDofs( face, traceDofs );
			elementShape.SetSize( el.GetDof() );
			traceShape.SetSize( traceEl.GetDof() );
			// AssembleHDGFaceVector()'s default rule; the integrators carry none.
			mfem::IntegrationRule const &ir = mfem::IntRules.Get(
				faceTr.GetGeometryType(), 2*std::max( el.GetOrder(), traceEl.GetOrder() ) );
			for ( int p = 0; p < ir.GetNPoints(); ++p )
			{
				mfem::IntegrationPoint const &ip = ir.IntPoint( p );
				faceTr.SetAllIntPoints( &ip );
				mfem::IntegrationPoint const &eip = second ? faceTr.GetElement2IntPoint()
				                                           : faceTr.GetElement1IntPoint();
				el.CalcShape( eip, elementShape );
				traceEl.CalcShape( ip, traceShape );
				double u = 0.0, uhat = 0.0;
				for ( int j = 0; j < elementDofs.Size(); ++j )
					u += elementShape( j )*state( potentialStart + elementDofs[ j ] );
				for ( int j = 0; j < traceDofs.Size(); ++j )
					uhat += traceShape( j )*state( traceStart + traceDofs[ j ] );
				double const scale = following.followScale( tr, u, uhat );
				if ( scale == 0.0 || u == uhat )
					continue;
				tr.Transform( eip, point );
				double const radius = point( 0 ), z = point( 1 );
				double const total = u + following.shiftAt( tr );
				double const h = 1.0e-6*( std::abs( total ) + 1.0e-3 );
				if ( !derivative( radius, z, total + h, gPlus.data() )
				     || !derivative( radius, z, total - h, gMinus.data() ) )
				{
					refused = true;
					return;
				}
				mfem::CalcOrtho( faceTr.Jacobian(), normal );
				double const weight = ip.weight*normal.Norml2()*scale*( u - uhat )/( radius*2.0*h );
				for ( std::size_t k = 0; k < count; ++k )
				{
					double const factor = weight*( gPlus[ k ] - gMinus[ k ] );
					if ( factor == 0.0 )
						continue;
					mfem::Vector &column = *out[ k ];
					for ( int j = 0; j < elementDofs.Size(); ++j )
						column( potentialStart + elementDofs[ j ] ) += factor*elementShape( j );
					for ( int j = 0; j < traceDofs.Size(); ++j )
						column( traceStart + traceDofs[ j ] ) += factor*traceShape( j );
				}
			}
		};

		for ( int f = 0; f < mesh.GetNumFaces() && !refused; ++f )
		{
			if ( !mesh.FaceIsInterior( f ) )
				continue;
			mesh.GetFaceElementTransformations( f, faceTr, elem1, elem2 );
			side( f, false );
			side( f, true );
		}
		// The boundary integrator's faces: fittedMarker, as buildForms() adds it.
		for ( int be = 0; be < mesh.GetNBE() && !refused; ++be )
		{
			if ( !fittedMarker[ mesh.GetBdrAttribute( be ) - 1 ] )
				continue;
			mesh.GetBdrFaceTransformations( be, faceTr, elem1, elem2 );
			side( mesh.GetBdrElementFaceIndex( be ), false );
		}
		return !refused;
	}

	void GradShafranovSolver::stiffnessShares( mfem::Vector const &state, double &reaction, double &edge ) const
	{
		/*
		 * THE REACTION AGAINST THE DIFFUSION ON EACH ELEMENT'S OWN SCALE: the
		 * field block's diffusion is O( 1/R ) an element and the reaction's
		 * mass O( |dF/dpsi| h^2/R ), so their ratio is |dF/dpsi| h_K^2; and the
		 * edge term's interface mass against the same, |[F]| h_K/|grad psi_h|.
		 * One pass over the source rule's points, the device route taking
		 * them from the plasma loops' kernel as addSourceColumns() does.
		 */
		reaction = 0.0;
		edge = 0.0;
		if ( nonlinearSource == nullptr || potentialFes == nullptr )
			return;
		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const elements = mesh.GetNE();
		int const potentialStart = blockOffsets[ 1 ];
		Source const &f = *nonlinearSource;

		if ( pointRouteOpen() )
		{
			mfem::Vector psiAt;
			mfem::Vector const *radiusAt = nullptr;
			mfem::Vector const *zAt = nullptr;
			mfem::Vector const *weightAt = nullptr;
			int perElement = 0;
			if ( plasmaLoops.pointValues( state, potentialStart, psiAt, radiusAt, zAt, weightAt, perElement ) )
			{
				countedHostRead( psiAt, __LINE__ );
				mfem::real_t const *const psiHost = psiAt.HostRead();
				mfem::real_t const *const radiusHost = radiusAt->HostRead();
				mfem::real_t const *const zHost = zAt->HostRead();
				for ( int e = 0; e < elements; ++e )
				{
					if ( !elementInPlasma( e ) )
						continue;
					double const size = mesh.GetElementSize( e );
					for ( int i = 0; i < perElement; ++i )
					{
						int const at = e*perElement + i;
						double const psi = psiHost[ at ] + conductorPsiAtQuadrature( e, i );
						reaction = std::max( reaction, std::abs( f.dFdPsi( radiusHost[ at ], zHost[ at ], psi ) )*size*size );
					}
				}
				return;
			}
		}

		countedHostRead( state, __LINE__ );
		bool const cut = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		auto const *normalised = dynamic_cast< NormalisedSource const * >( nonlinearSource );
		mfem::Array< int > dofs;
		mfem::Vector elfun, shape, point;
		mfem::IntegrationPoint ip;
		for ( int e = 0; e < elements; ++e )
		{
			if ( !elementInPlasma( e ) )
				continue;
			mfem::FiniteElement const &el = *potentialFes->GetFE( e );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			potentialFes->GetElementVDofs( e, dofs );
			elfun.SetSize( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = state( potentialStart + dofs[ i ] );
			shape.SetSize( el.GetDof() );
			double const size = mesh.GetElementSize( e );
			if ( cut )
			{
				// TODO(CE-6): K3's rules; the cut path is host-only until then.
				CutQuadrature< mfem::real_t > rule;
				if ( sourceIntegrator->cutElement( el, elfun, rule, e ) == CutClass::Cut )
				{
					for ( auto const &p : rule.inside )
					{
						ip.Set2( p.x, p.y );
						tr.SetIntPoint( &ip );
						el.CalcShape( ip, shape );
						tr.Transform( ip, point );
						reaction = std::max( reaction, std::abs( normalised->dFdPsiInsidePlasma(
							point( 0 ), point( 1 ), shape*elfun ) )*size*size );
					}
					edge = std::max( edge, sourceIntegrator->edgeShareOf( el, tr, elfun, rule, size ) );
					continue;
				}
			}
			mfem::IntegrationRule const &ir = sourceRule( el, tr, sourceQuadratureExtra );
			for ( int i = 0; i < ir.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &q = ir.IntPoint( i );
				tr.SetIntPoint( &q );
				el.CalcShape( q, shape );
				tr.Transform( q, point );
				double const psi = shape*elfun + conductorPsiAtQuadrature( e, i );
				reaction = std::max( reaction, std::abs( f.dFdPsi( point( 0 ), point( 1 ), psi ) )*size*size );
			}
		}
	}

	bool GradShafranovSolver::addSourceColumns(
		mfem::Vector const &state, std::size_t count,
		std::function<bool( double, double, double, double * )> const &derivative,
		std::vector<mfem::Vector *> const &out, mfem::Vector const *along,
		CutReading const *cut ) const
	{
		bool const cutRule = sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies();
		if ( cutRule && cut == nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::addSourceColumns: the cut rule is in force and this "
			                        "consumer has no reading of a cut element; it would integrate the fixed rule's "
			                        "plasma beside the residual's (EDGE-NEWTON-PLAN.md section 5.1)" );
		if ( cutRule && cut->edge && ( count != 1 || along == nullptr ) )
			throw std::logic_error( "meq::GradShafranovSolver::addSourceColumns: the edge term is a "
			                        "Jacobian-vector product, one column along a direction" );
		/*
		 * THE DEVICE ROUTE: the potential, and the direction, at every point
		 * of the source rule from a kernel; the derivative -- a std::function
		 * -- evaluated here at those points, with psi_c added as the host
		 * loop adds it; and the scatter of each point's factor back on the
		 * device, in the host loop's order. What it skips is the host loop's
		 * Transform, Weight and CalcShape at every point. The columns are
		 * handed back to the host after it, for their raw readers (M-386).
		 */
		if ( pointRouteOpen() )
		{
			int const start = blockOffsets[ 1 ];
			mfem::Vector psiAt, alongAt;
			mfem::Vector const *radiusAt = nullptr;
			mfem::Vector const *zAt = nullptr;
			mfem::Vector const *weightAt = nullptr;
			int perElement = 0;
			if ( plasmaLoops.pointValues( state, start, psiAt, radiusAt, zAt, weightAt, perElement )
			     && ( along == nullptr
			          || plasmaLoops.pointValues( *along, start, alongAt, radiusAt, zAt, weightAt, perElement ) ) )
			{
				++devicePointRoutesCount;
				static_cast<void>( state.HostRead() );
				if ( along )
					static_cast<void>( along->HostRead() );
				countedHostRead( psiAt, __LINE__ );
				mfem::real_t const *const psiHost = psiAt.HostRead();
				mfem::real_t const *const alongHost = along ? alongAt.HostRead() : nullptr;
				mfem::real_t const *const radiusHost = radiusAt->HostRead();
				mfem::real_t const *const zHost = zAt->HostRead();
				mfem::real_t const *const weightHost = weightAt->HostRead();
				int const elements = potentialFes->GetNE();
				int const points = elements*perElement;
				std::vector<mfem::Vector> factors( count );
				std::vector<mfem::real_t *> factorHost( count );
				for ( std::size_t k = 0; k < count; ++k )
				{
					factors[ k ].SetSize( points );
					factorHost[ k ] = factors[ k ].HostWrite();
				}
				std::vector<double> g( count );
				for ( int e = 0; e < elements; ++e )
				{
					bool const inPlasma = elementInPlasma( e );
					for ( int i = 0; i < perElement; ++i )
					{
						int const at = e*perElement + i;
						for ( std::size_t k = 0; k < count; ++k )
							factorHost[ k ][ at ] = mfem::real_t( 0 );
						if ( !inPlasma )
							continue;
						double const radius = radiusHost[ at ];
						double psi = psiHost[ at ];
						psi += conductorPsiAtQuadrature( e, i );
						double const alongPsi = alongHost ? static_cast<double>( alongHost[ at ] ) : 1.0;
						if ( !derivative( radius, zHost[ at ], psi, g.data() ) )
							return false;
						double const weight = weightHost[ at ];
						for ( std::size_t k = 0; k < count; ++k )
							if ( g[ k ] != 0.0 )
								factorHost[ k ][ at ] = static_cast<mfem::real_t>( -weight*g[ k ]*alongPsi/radius );
					}
				}
				bool scattered = true;
				for ( std::size_t k = 0; k < count && scattered; ++k )
					scattered = plasmaLoops.scatterPointFactors( factors[ k ], start, *out[ k ] );
				for ( mfem::Vector *column : out )
					static_cast<void>( column->HostRead() );
				if ( scattered )
					return true;
				throw std::logic_error( "meq::GradShafranovSolver::addSourceColumns: the device scatter "
				                        "refused after the points were taken; the tables changed between "
				                        "two calls" );
			}
		}

		countedHostRead( state, __LINE__ );
		// The host loop: the direction is indexed raw below, as the state is,
		// and the columns are accumulated into raw (M-383).
		if ( along )
			countedHostRead( *along, __LINE__ );
		for ( mfem::Vector *column : out )
			countedHostReadWrite( *column, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		std::exception_ptr failure;
		int refused = 0;

		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				// XP-1: dF/dp_j is zero wherever F is, and the fill switches F
				// off on a whole element.
				if ( !elementInPlasma( e ) )
					continue;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				mfem::ElementTransformation &tr = scratch;

				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;
				std::vector<double> g( count );

				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				// SourceIntegrator's rule, for assembleNormalisationColumn()'s
				// reason: the column of the ASSEMBLED residual.
				mfem::IntegrationRule const &ir = sourceRule( el, tr, sourceQuadratureExtra );

				/*
				 * AN ELEMENT THE CUT RULE CERTIFIES CUT IS READ ON ITS RULE, from
				 * the same element potential as the residual's, with each sum
				 * compensated as SourceIntegrator's are. The certified-uncut
				 * elements fall through to the fixed rule and the gate, which
				 * agree with the certificate.
				 * TODO(CE-6): K3 and K4; the cut path is host-only until then.
				 */
				if ( cutRule )
				{
					mfem::Vector elfun( dof );
					for ( int j = 0; j < dof; ++j )
						elfun( j ) = state( potentialStart + dofs[ j ] );
					CutQuadrature< mfem::real_t > rule;
					if ( sourceIntegrator->cutElement( el, elfun, rule, e ) == CutClass::Cut )
					{
						mfem::Vector alongDofs( dof );
						alongDofs = 1.0;
						if ( along )
							for ( int j = 0; j < dof; ++j )
								alongDofs( j ) = ( *along )( potentialStart + dofs[ j ] );
						std::vector< CompensatedSum > sums( count, CompensatedSum( dof ) );
						std::vector< mfem::real_t > term( static_cast< std::size_t >( dof ) );
						mfem::IntegrationPoint at;
						auto add = [ & ]( std::size_t k, double factor )
						{
							for ( int j = 0; j < dof; ++j )
								term[ static_cast< std::size_t >( j ) ] = static_cast< mfem::real_t >( factor*shape( j ) );
							sums[ k ].add( term.data() );
						};
						for ( auto const &p : rule.inside )
						{
							at.Set2( p.x, p.y );
							tr.SetIntPoint( &at );
							el.CalcShape( at, shape );
							tr.Transform( at, point );
							double const psi = shape*elfun;
							double const alongPsi = shape*alongDofs;
							if ( !cut->inside( point( 0 ), point( 1 ), psi, g.data() ) )
							{
								MEQ_OMP( atomic write )
								refused = 1;
								break;
							}
							for ( std::size_t k = 0; k < count; ++k )
								if ( g[ k ] != 0.0 )
									add( k, -p.weight*tr.Weight()*g[ k ]*alongPsi/point( 0 ) );
						}
						if ( cut->outside )
							for ( auto const &p : rule.outside )
							{
								at.Set2( p.x, p.y );
								tr.SetIntPoint( &at );
								el.CalcShape( at, shape );
								tr.Transform( at, point );
								if ( !cut->outside( point( 0 ), point( 1 ), g.data() ) )
								{
									MEQ_OMP( atomic write )
									refused = 1;
									break;
								}
								double const alongPsi = shape*alongDofs;
								for ( std::size_t k = 0; k < count; ++k )
									if ( g[ k ] != 0.0 )
										add( k, -p.weight*tr.Weight()*g[ k ]*alongPsi/point( 0 ) );
							}
						for ( std::size_t k = 0; k < count; ++k )
						{
							mfem::Vector local( dof );
							local = 0.0;
							sums[ k ].addInto( local.GetData() );
							if ( cut->edge )
								sourceIntegrator->addEdgeProduct( el, tr, elfun, rule, alongDofs, 1.0, local );
							mfem::Vector &column = *out[ k ];
							for ( int j = 0; j < dof; ++j )
								column( potentialStart + dofs[ j ] ) += local( j );
						}
						continue;
					}
				}

				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					tr.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					tr.Transform( ip, point );

					double const radius = point( 0 );
					double const z = point( 1 );

					double psi = 0.0, alongPsi = 1.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );
					if ( along )
					{
						alongPsi = 0.0;
						for ( int j = 0; j < dof; ++j )
							alongPsi += shape( j )*( *along )( potentialStart + dofs[ j ] );
					}

					if ( !derivative( radius, z, psi, g.data() ) )
					{
						MEQ_OMP( atomic write )
						refused = 1;
						break;
					}

					double const weight = ip.weight*tr.Weight();
					for ( std::size_t k = 0; k < count; ++k )
					{
						if ( g[ k ] == 0.0 )
							continue;
						// SourceIntegrator's -w F/R, differentiated.
						double const factor = -weight*g[ k ]*alongPsi/radius;
						mfem::Vector &column = *out[ k ];
						for ( int j = 0; j < dof; ++j )
							column( potentialStart + dofs[ j ] ) += factor*shape( j );
					}
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );
		return refused == 0;
	}

	void GradShafranovSolver::evaluateResidual( mfem::Vector const &state, mfem::Vector &out )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::evaluateResidual: there is no "
			                        "non-linear solve to evaluate the residual of" );
		/*
		 * Newton's own operator over the full state, as solveByPicard()
		 * builds it: the hybridization and the right-hand side are members,
		 * so it outlives nothing it holds. Host: a derivative is a host product.
		 */
		++hybridizationGeneration;
		std::vector<int> flags;
		std::unique_ptr<mfem::DarcyNPCOperator> const npc = newtonOperator( flags );
		out.SetSize( npc->Height() );
		npc->Mult( state, out );
	}

	std::unique_ptr<mfem::DarcyNPCOperator> GradShafranovSolver::newtonOperator( std::vector<int> &flags )
	{
		/*
		 * buildNpc()'s choice, made the same way: the device integrand's
		 * operator wherever makeDeviceNPCOperator() takes the source -- under a
		 * Device, a POD source -- so that a residual here is the one a Newton
		 * step evaluates, on the card, and its constants are the plasma loops'
		 * too (plasmaLoopsAvailable()). M-409.
		 */
		mfem::DarcyHybridization &hyb = *darcy->GetHybridization();
		deviceIntegrandInUse = false;
		if ( linearisedDeviceAllowed && !reactionStabilization )
		{
			DeviceIntegrandInputs const inputs = deviceIntegrandInputs( flags );
			if ( auto device = makeDeviceNPCOperator( hyb, blockOffsets, darcyRhs, inputs, npcConstants ) )
			{
				deviceIntegrandInUse = true;
				return device;
			}
		}
		return std::make_unique<mfem::DarcyNPCOperator>( hyb, blockOffsets, darcyRhs );
	}

	void GradShafranovSolver::sourceTerm( PlasmaQuantity quantity, mfem::Vector const &state,
	                                      mfem::Vector const *along, mfem::Vector &out ) const
	{
		if ( linearisedDeviceAllowed && mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && plasmaLoops.scatter( quantity, view, npcConstants, state, blockOffsets[ 1 ],
			                             mfem::real_t( 1 ), out, along ) )
			{
				++linearisedDeviceCount;
				return;
			}
		}
		out.SetSize( state.Size() );
		zeroOnHost( out );
		std::vector<mfem::Vector *> columns{ &out };
		Source const &f = *nonlinearSource;
		bool const slope = quantity == PlasmaQuantity::SourceSlope;
		/*
		 * ON THE CUT RULE, THE RESIDUAL'S OWN SOURCE AND ITS OWN JACOBIAN: the
		 * value inside and outside, ungated, and the slope's interior term with
		 * the edge term J^Gamma beside it. Without the edge term the retained
		 * linearisation's refinement converges to the fixed rule's Jacobian,
		 * 5.5e-02 out at j = 1 (M-430). The exact derivative, whatever a policy
		 * chose for the last step: this is the Jacobian, not a step's V_k.
		 */
		CutReading reading;
		if ( auto const *normalised = dynamic_cast< NormalisedSource const * >( nonlinearSource );
		     normalised != nullptr && normalised->admitsCutEdge() )
		{
			reading.inside = [ normalised, slope ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = slope ? normalised->dFdPsiInsidePlasma( radius, z, psi )
				               : normalised->fInsidePlasma( radius, z, psi );
				return true;
			};
			if ( !slope )
				reading.outside = [ normalised ]( double radius, double z, double *g )
				{
					g[ 0 ] = normalised->fOutsidePlasma( radius, z );
					return true;
				};
			reading.edge = slope;
		}
		addSourceColumns( state, 1,
			[ &f, slope ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = slope ? f.dFdPsi( radius, z, psi ) : f.f( radius, z, psi );
				return true;
			}, columns, along, reading.inside ? &reading : nullptr );
	}

	void GradShafranovSolver::assembleGGPrimeDerivative( mfem::Vector const &state, Profile const &direction,
	                                                     mfem::Vector &out )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::assembleGGPrimeDerivative: there is no "
			                        "solve to differentiate at yet" );
		auto const *mhd = dynamic_cast<NormalisedMHDSource const *>( normalisedSource );
		if ( mhd == nullptr || static_cast<Source const *>( normalisedSource ) != nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::assembleGGPrimeDerivative: gg' is a "
			                        "NormalisedMHDSource's, and this solver's source is not one" );
		if ( reactionStabilization || anisotropyValue != nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::assembleGGPrimeDerivative: refused "
			                        "beside a reaction-following tau or an anisotropy" );

		/*
		 * THE DEVICE ROUTE IS THE SOURCE'S OWN KERNEL ON A SUBSTITUTED VIEW:
		 * p' zero and gg' the direction, so sourceF() is
		 * scale ( mu0 R^2 0 + direction( Psi ) )/span inside the plasma, which
		 * is ggPrimeDerivative() to the rounding of the zero term.
		 */
		if ( linearisedDeviceAllowed && mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			SourceView view{};
			std::vector<KnotView> knots;
			ProfileView along{};
			if ( plasmaLoopsAvailable( view ) && makeProfileView( direction, along, knots ) )
			{
				view.pPrime = ProfileView{};
				view.pPrime.kind = static_cast<int>( ProfileKind::Constant );
				view.pPrime.scale = mfem::real_t( 1 );
				view.pPrime.constantValue = mfem::real_t( 0 );
				view.ggPrime = along;
				if ( knots.empty() )
					knots.push_back( KnotView{} );
				mfem::Array<KnotView> table( static_cast<int>( knots.size() ) );
				for ( std::size_t k = 0; k < knots.size(); ++k )
					table[ static_cast<int>( k ) ] = knots[ k ];
				if ( plasmaLoops.scatter( PlasmaQuantity::SourceValue, view, npcConstants, state,
				                          blockOffsets[ 1 ], mfem::real_t( 1 ), out, nullptr, &table ) )
				{
					++linearisedDeviceCount;
					static_cast<void>( out.HostRead() );
					return;
				}
			}
		}
		assembleSourceDerivative( state,
			[ mhd, &direction ]( double radius, double z, double psi )
			{
				return mhd->ggPrimeDerivative( radius, z, psi, direction );
			}, out,
			[ mhd, &direction ]( double radius, double z, double psi )
			{
				return mhd->ggPrimeDerivativeInsidePlasma( radius, z, psi, direction );
			} );
	}

	void GradShafranovSolver::setLinearisedDeviceRoute( bool allowed )
	{
		linearisedDeviceAllowed = allowed;
	}

	long GradShafranovSolver::linearisedDeviceTaken() const
	{
		return linearisedDeviceCount;
	}

	int GradShafranovSolver::linearisedPassesTaken() const
	{
		return linearisedPassesValue;
	}

	void GradShafranovSolver::assembleSourceDerivative(
		mfem::Vector const &state, std::function<double( double, double, double )> const &dFdp,
		mfem::Vector &out, std::function<double( double, double, double )> const &inside )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::assembleSourceDerivative: there is no "
			                        "solve to differentiate at yet" );
		if ( reactionStabilization || anisotropyValue != nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::assembleSourceDerivative: refused "
			                        "beside a reaction-following tau, whose face term reads "
			                        "dF/dpsi, or an anisotropy, a law held apart from the source" );
		out.SetSize( state.Size() );
		zeroOnHost( out );
		std::vector<mfem::Vector *> columns{ &out };
		CutReading reading;
		if ( inside )
			reading.inside = [ &inside ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = inside( radius, z, psi );
				return true;
			};
		addSourceColumns( state, 1,
			[ & ]( double radius, double z, double psi, double *g )
			{
				g[ 0 ] = dFdp( radius, z, psi );
				return true;
			}, columns, nullptr, inside ? &reading : nullptr );
	}

	void GradShafranovSolver::solveTangent( mfem::Vector const &state, mfem::Vector const &dRdp,
	                                        mfem::Coefficient *boundaryDerivative, mfem::Vector &out,
	                                        int passes )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::solveTangent: there is no solve to "
			                        "linearise at yet" );
		if ( normalisedSource || exteriorCoupling || reactionStabilization || inverseIsPosed() )
			throw std::logic_error( "meq::GradShafranovSolver::solveTangent: the unbordered tangent "
			                        "only -- a normalised source, an exterior coupling, an inverse "
			                        "solve or a reaction-following tau takes the bordered "
			                        "linearisation, linearise()" );
		if ( dRdp.Size() != state.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::solveTangent: dR/dp is not state-sized" );

		/*
		 * THE RETAINED PATH WITHOUT A BORDER: Newton's own operator at the
		 * state, factorised, the datum lifted by the applied Jacobian, and the
		 * tangent refined against it (solveLinearised()). The linearisation
		 * is left held.
		 */
		linearise( state );
		std::vector<double> ds;
		linearisedTangent( dRdp, {}, boundaryDerivative, out, ds, passes );
	}

	void GradShafranovSolver::reconstructPotential( mfem::Vector const &state, mfem::GridFunction &into )
	{
		if ( !postProcessed )
			throw std::logic_error( "meq::GradShafranovSolver::reconstructPotential: postProcess() "
			                        "has not run, so the post-processed space is not built" );
		if ( reactionStabilization || fieldAnisotropyValue != nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::reconstructPotential: refused beside a "
			                        "reaction-following tau or a field anisotropy, whose "
			                        "reconstruction reads the solution's own field" );
		mfem::Vector copy( state );
		mfem::BlockVector sol;
		sol.Update( copy, darcy->GetOffsets() );
		mfem::Vector trace( copy, blockOffsets[ 2 ], blockOffsets[ 3 ] - blockOffsets[ 2 ] );
		mfem::GridFunction totalFlux( totalFluxGf ), enrichedFlux( enrichedFluxGf ),
			enrichedTrace( enrichedTraceGf );
		into = postProcessedGf;
		darcy->Reconstruct( sol, trace, totalFlux, enrichedFlux, into, enrichedTrace );
	}

	void GradShafranovSolver::reconstructFields( mfem::Vector const &state, mfem::GridFunction &psiStar,
	                                             mfem::GridFunction &qStar )
	{
		if ( !postProcessed )
			throw std::logic_error( "meq::GradShafranovSolver::reconstructFields: postProcess() has not run" );
		if ( reactionStabilization || fieldAnisotropyValue != nullptr )
			throw std::logic_error( "meq::GradShafranovSolver::reconstructFields: refused beside a "
			                        "reaction-following tau or a field anisotropy" );
		mfem::Vector copy( state );
		mfem::BlockVector sol;
		sol.Update( copy, darcy->GetOffsets() );
		mfem::Vector trace( copy, blockOffsets[ 2 ], blockOffsets[ 3 ] - blockOffsets[ 2 ] );
		mfem::GridFunction totalFlux( totalFluxGf ), enrichedTrace( enrichedTraceGf );
		psiStar = postProcessedGf;
		qStar = enrichedFluxGf;
		darcy->Reconstruct( sol, trace, totalFlux, qStar, psiStar, enrichedTrace );
		qStar.Neg();
	}

	struct GradShafranovSolver::RetainedLinearisation
	{
		std::unique_ptr<mfem::DarcyNPCOperator> npc;
		std::unique_ptr<mfem::Solver> trace;
		std::unique_ptr<mfem::DarcyNPCSolver> linear;
		mfem::Vector state;
		std::uint64_t generation = 0;
		int borders = 0;
		LinearisedBorders layout;
		/// Each border's column dR/ds_j and its back-solve J^{-1} c_j; an
		/// EMPTY vector is a column that is exactly zero (the X-point's, which
		/// reaches the field residual only through psi_bnd).
		std::vector<mfem::Vector> columns;
		std::vector<mfem::Vector> columnsSolved;
		/// R( x ) - S( x ) at the state: the residual less its source term,
		/// the affine part J's apply differences against.
		mfem::Vector linearAtState;
		/// Each border's row dC_i/dx, on its support.
		std::vector<std::vector<int>> rowIndex;
		std::vector<std::vector<double>> rowWeight;
		/// The corner D = dC/ds, row-major, and the LU factors of the Schur
		/// complement M = D - B J^{-1} C with its row pivots.
		std::vector<double> corner;
		std::vector<double> schur;
		std::vector<int> pivot;
		/// The device integrand's element flags, which the operator reads;
		/// whether the operator is the device integrand's, the route the rest
		/// of the retained path follows; the essential trace rows, absolute.
		std::vector<int> flags;
		bool device = false;
		mfem::Array<int> essential;

		double rowDot( std::size_t i, mfem::Vector const &v ) const
		{
			double total = 0.0;
			for ( std::size_t k = 0; k < rowIndex[ i ].size(); ++k )
				total += rowWeight[ i ][ k ]*v( rowIndex[ i ][ k ] );
			return total;
		}

		/// M ds = f by the held factors, in place.
		void schurSolve( std::vector<double> &f ) const
		{
			std::size_t const n = static_cast<std::size_t>( borders );
			for ( std::size_t i = 0; i < n; ++i )
				std::swap( f[ i ], f[ static_cast<std::size_t>( pivot[ i ] ) ] );
			for ( std::size_t i = 0; i < n; ++i )
				for ( std::size_t k = 0; k < i; ++k )
					f[ i ] -= schur[ i*n + k ]*f[ k ];
			for ( std::size_t i = n; i-- > 0; )
			{
				for ( std::size_t k = i + 1; k < n; ++k )
					f[ i ] -= schur[ i*n + k ]*f[ k ];
				f[ i ] /= schur[ i*n + i ];
			}
		}
	};

	bool GradShafranovSolver::isLinearised() const
	{
		return retained && retained->generation == hybridizationGeneration;
	}

	int GradShafranovSolver::linearisedBorders() const
	{
		return isLinearised() ? retained->borders : 0;
	}

	GradShafranovSolver::LinearisedBorders GradShafranovSolver::linearisedLayout() const
	{
		if ( !isLinearised() )
			throw std::logic_error( "meq::GradShafranovSolver::linearisedLayout: no valid "
			                        "linearisation is held" );
		return retained->layout;
	}

	void GradShafranovSolver::retainedBackSolve( mfem::Vector const &b, mfem::Vector &y ) const
	{
		mfem::Vector rhs( b );
		zeroEssentialRows( rhs );
		y.SetSize( b.Size() );
		y = 0.0;
		retained->linear->Mult( rhs, y );
	}

	void GradShafranovSolver::zeroEssentialRows( mfem::Vector &v ) const
	{
		// On the device where the retained route is: a copy is born valid
		// where its source was, and the rows are a few entries of it (M-409).
		if ( retained->device && fillEntriesOnDevice( v, retained->essential, mfem::real_t( 0 ) ) )
		{
			++linearisedDeviceCount;
			return;
		}
		// The host route: the vector and the index array asked for there, the
		// latter because an MFEM operation may have read it on the device
		// (M-383).
		countedHostReadWrite( v, __LINE__ );
		countedHostRead( retained->essential, __LINE__ );
		for ( int i = 0; i < retained->essential.Size(); ++i )
			v( retained->essential[ i ] ) = 0.0;
	}

	void GradShafranovSolver::linearise( mfem::Vector const &state )
	{
		if ( !prepared || !darcy || !nonlinearSource )
			throw std::logic_error( "meq::GradShafranovSolver::linearise: there is no solve to "
			                        "linearise at yet" );
		if ( reactionStabilization || inverseIsPosed() || anisotropyValue != nullptr
		     || currentIsUnknown || !freeCircuitList.empty()
		     || ( normalisedSource && normalisedSource->readsMidplane() ) )
			throw std::logic_error( "meq::GradShafranovSolver::linearise: the retained linearisation "
			                        "carries psi_ax, psi_bnd, the X-point and the exterior modes; a "
			                        "prescribed current, the free circuit currents, an inverse solve, "
			                        "the bordered gauge, a reaction-following tau and an anisotropy are "
			                        "refused" );
		if ( ( boundaryFluxIsUnknown || xPointIsUnknown ) && !normalisedSource )
			throw std::logic_error( "meq::GradShafranovSolver::linearise: psi_bnd is an unknown only "
			                        "beside a normalised source" );
		if ( exteriorCoupling && !transferPath )
			throw std::logic_error( "meq::GradShafranovSolver::linearise: the exterior coupling has no "
			                        "transfer path, so its columns have no closed form" );
		if ( state.Size() != blockOffsets.Last() )
			throw std::invalid_argument( "meq::GradShafranovSolver::linearise: the state is not this "
			                             "solver's" );

		++hybridizationGeneration;
		auto held = std::make_shared<RetainedLinearisation>();
		held->state = state;

		/*
		 * Newton's own operator, the residual first and the gradient where the
		 * residual was, as every step takes them; then nothing may touch the
		 * hybridization until the solves below are done -- and nothing after
		 * them either, which is what the generation enforces.
		 */
		held->npc = newtonOperator( held->flags );
		held->device = deviceIntegrandInUse && mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
		{
			mfem::Array<int> const &essential = essentialTraceDofs();
			countedHostRead( essential, __LINE__ );
			held->essential.SetSize( essential.Size() );
			for ( int i = 0; i < essential.Size(); ++i )
				held->essential[ i ] = blockOffsets[ 2 ] + essential[ i ];
		}
		mfem::Vector residual( held->npc->Height() );
		held->npc->Mult( state, residual );
		held->trace = makeTraceSolver( traceSolverChoice, false, traceSolverStatisticsValue,
		                               traceRefinementCapValue );
		held->linear = std::make_unique<mfem::DarcyNPCSolver>( *held->trace );
		held->linear->SetOperator( held->npc->GetGradient( state ) );
		held->generation = hybridizationGeneration;
		retained = held;

		/*
		 * THE AFFINE PART AT THE STATE, R( x ) - S( x ), S the source term as
		 * SourceIntegrator assembles it on the plasma's elements: what J's
		 * apply differences against (applyRetainedJacobian()).
		 */
		held->linearAtState = residual;
		{
			mfem::Vector source;
			sourceTerm( PlasmaQuantity::SourceValue, state, nullptr, source );
			held->linearAtState -= source;
		}

		/*
		 * THE BORDER, in the bordered Newton's order: psi_ax, psi_bnd, the
		 * X-point's ( R_X, z_X ), the exterior modes. Each border j has a
		 * column c_j = dR/ds_j, a row b_i = dC_i/dx and a corner
		 * D_ij = dC_i/ds_j, and the system the solves below close is
		 *
		 *     [ J  C ] [ dx ]   [ b ]
		 *     [ B  D ] [ ds ] = [ g ],
		 *
		 * by the Schur complement M = D - B J^{-1} C, factorised once here.
		 */
		LinearisedBorders &layout = held->layout;
		int count = 0;
		if ( normalisedSource )
			layout.axis = count++;
		if ( boundaryFluxIsUnknown )
			layout.boundary = count++;
		if ( xPointIsUnknown )
		{
			layout.xPoint = count;
			count += 2;
		}
		int const nModes = exteriorCoupling ? exteriorCoupling->modeCount() : 0;
		if ( nModes > 0 )
		{
			layout.firstMode = count;
			count += nModes;
		}
		layout.count = count;
		held->borders = count;
		if ( count == 0 )
			return;
		std::size_t const nb = static_cast<std::size_t>( count );
		held->columns.assign( nb, mfem::Vector() );
		held->columnsSolved.assign( nb, mfem::Vector() );
		held->rowIndex.assign( nb, std::vector<int>() );
		held->rowWeight.assign( nb, std::vector<double>() );
		held->corner.assign( nb*nb, 0.0 );
		auto cornerAt = [ &held, nb ]( int i, int j ) -> double &
		{
			return held->corner[ static_cast<std::size_t>( i )*nb + static_cast<std::size_t>( j ) ];
		};

		int const potentialStart = blockOffsets[ 1 ];
		// INTERIM HOST FUNNEL, until DEVICE-PLAN.md section 9: both
		// fields below are views of the state's host pointer. M-383.
		countedHostRead( state, __LINE__ );
		mfem::GridFunction potentialField( potentialFes.get(), const_cast<mfem::real_t *>( state.GetData() ) + potentialStart );
		mfem::GridFunction fluxField( fluxFes.get(), const_cast<mfem::real_t *>( state.GetData() ) );

		if ( layout.axis >= 0 )
		{
			/*
			 * psi_ax's COLUMN, dR/ds, analytic -- the same element loop the
			 * bordered Newton assembles it with (assembleNormalisationColumn()),
			 * which reads no residual and so leaves the factorisation alone.
			 */
			std::size_t const at = static_cast<std::size_t>( layout.axis );
			if ( !assembleNormalisationColumn( state, true, held->columns[ at ] ) )
				throw std::logic_error( "meq::GradShafranovSolver::linearise: the source cannot give "
				                        "dF/dpsi_ax analytically (normalisationDerivatives())" );
			cornerAt( layout.axis, layout.axis ) = 1.0;

			/*
			 * AND ITS ROW, dC/dx of C = psi_ax - psi_h( x_ax ), exactly.
			 */
			std::vector<int> &rowIndex = held->rowIndex[ at ];
			std::vector<double> &rowWeight = held->rowWeight[ at ];
			if ( axisConstraintChoice == AxisConstraint::NodalMaximum )
			{
				double const span = normalisedSource->normalisation() - normalisedSource->boundaryNormalisation();
				int best = 0;
				for ( int j = 1; j < potentialField.Size(); ++j )
					if ( span >= 0.0 ? potentialField( j ) > potentialField( best )
					                 : potentialField( j ) < potentialField( best ) )
						best = j;
				rowIndex.push_back( potentialStart + best );
				rowWeight.push_back( -1.0 );
			}
			else if ( axisConstraintChoice == AxisConstraint::LocatedAxis && continuousAxisChoice )
			{
				/*
				 * THE SOLVE'S OWN ROW AT THIS STATE: x_ax a root of q~_h + q_c,
				 * the continuous pair's (continuousAxisRow()), RE-LOCATED here by
				 * Newton from the solve's last axis -- that one belongs to its
				 * last iterate, not to the state handed here. The pair is
				 * continuous, so the Newton may cross faces: each step re-finds
				 * the element. The envelope half always, as the converged solve
				 * carries it.
				 */
				StateInterpolant const &pair = stateInterpolant();
				bool const pairOnDevice = mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
				mfem::Vector continuous;
				pair.apply( state, continuous, pairOnDevice );
				double radius = axisRValue;
				double z = axisZValue;
				int element = -1;
				mfem::IntegrationPoint reference;
				if ( !locateFieldPoint( radius, z, -1, element, reference ) )
					throw std::runtime_error( "meq::GradShafranovSolver::linearise: the axis point is not "
					                          "in the mesh" );
				for ( int iteration = 0; iteration < 30; ++iteration )
				{
					double at[ 9 ];
					pair.pointValues( continuous, element, reference, at, pairOnDevice );
					double q[ 2 ] = { at[ 3 ], at[ 4 ] };
					double g[ 2 ][ 2 ] = { { at[ 5 ], at[ 6 ] }, { at[ 7 ], at[ 8 ] } };
					if ( conductorFieldSet != nullptr )
					{
						double qR = 0.0, qZ = 0.0;
						conductorFieldSet->flux( radius, z, qR, qZ );
						q[ 0 ] += qR;
						q[ 1 ] += qZ;
						double const step = 1.0e-6*std::max( 1.0, std::abs( radius ) );
						double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
						conductorFieldSet->flux( radius + step, z, aR, aZ );
						conductorFieldSet->flux( radius - step, z, bR, bZ );
						g[ 0 ][ 0 ] += ( aR - bR )/( 2.0*step );
						g[ 1 ][ 0 ] += ( aZ - bZ )/( 2.0*step );
						conductorFieldSet->flux( radius, z + step, aR, aZ );
						conductorFieldSet->flux( radius, z - step, bR, bZ );
						g[ 0 ][ 1 ] += ( aR - bR )/( 2.0*step );
						g[ 1 ][ 1 ] += ( aZ - bZ )/( 2.0*step );
					}
					double const det = g[ 0 ][ 0 ]*g[ 1 ][ 1 ] - g[ 0 ][ 1 ]*g[ 1 ][ 0 ];
					if ( det == 0.0 || !std::isfinite( det ) )
						break;
					double const dr = ( g[ 1 ][ 1 ]*q[ 0 ] - g[ 0 ][ 1 ]*q[ 1 ] )/det;
					double const dz = ( -g[ 1 ][ 0 ]*q[ 0 ] + g[ 0 ][ 0 ]*q[ 1 ] )/det;
					radius -= dr;
					z -= dz;
					if ( !locateFieldPoint( radius, z, element, element, reference ) )
						throw std::runtime_error( "meq::GradShafranovSolver::linearise: the magnetic "
						                          "axis left the mesh while it was re-located" );
					if ( std::hypot( dr, dz ) < 1.0e-14*( 1.0 + std::hypot( radius, z ) ) )
						break;
				}
				double value = 0.0;
				std::vector<int> envelopeIndex;
				std::vector<double> envelopeWeight;
				continuousAxisRow( continuous, element, reference, radius, z, true, pairOnDevice, value,
				                   rowIndex, rowWeight, envelopeIndex, envelopeWeight );
				rowIndex.insert( rowIndex.end(), envelopeIndex.begin(), envelopeIndex.end() );
				rowWeight.insert( rowWeight.end(), envelopeWeight.begin(), envelopeWeight.end() );
			}
			else
			{
				bool const located = axisConstraintChoice == AxisConstraint::LocatedAxis;
				double radius = located ? axisRValue : axisFluxR;
				double z = located ? axisZValue : axisFluxZ;
				int element = -1;
				mfem::IntegrationPoint reference;
				if ( !locateFieldPoint( radius, z, -1, element, reference ) )
					throw std::runtime_error( "meq::GradShafranovSolver::linearise: the axis point is not "
					                          "in the mesh" );
				mfem::IsoparametricTransformation tr;
				mfem::DenseMatrix gradient( 2, 2 );
				mfem::Vector value( 2 ), point( 2 );
				if ( located )
				{
					/*
					 * x_ax RE-LOCATED AT THIS STATE, a zero of q_h by Newton on the
					 * element's polynomial -- the solve's last location belongs to
					 * its last iterate, not to the state handed here.
					 */
					for ( int iteration = 0; iteration < 30; ++iteration )
					{
						mesh.GetElementTransformation( element, &tr );
						tr.SetIntPoint( &reference );
						fluxField.GetVectorValue( tr, reference, value );
						fluxField.GetVectorGradient( tr, gradient );
						double const det = gradient( 0, 0 )*gradient( 1, 1 ) - gradient( 0, 1 )*gradient( 1, 0 );
						if ( det == 0.0 )
							break;
						double const dr = ( gradient( 1, 1 )*value( 0 ) - gradient( 0, 1 )*value( 1 ) )/det;
						double const dz = ( -gradient( 1, 0 )*value( 0 ) + gradient( 0, 0 )*value( 1 ) )/det;
						radius -= dr;
						z -= dz;
						if ( !locateFieldPoint( radius, z, element, element, reference ) )
							throw std::runtime_error( "meq::GradShafranovSolver::linearise: the magnetic "
							                          "axis left the mesh while it was re-located" );
						if ( std::hypot( dr, dz ) < 1.0e-14*( 1.0 + std::hypot( radius, z ) ) )
							break;
					}
				}
				mesh.GetElementTransformation( element, &tr );
				tr.SetIntPoint( &reference );

				mfem::FiniteElement const &el = *potentialFes->GetFE( element );
				mfem::Vector shape( el.GetDof() );
				el.CalcShape( reference, shape );
				mfem::Array<int> dofs;
				potentialFes->GetElementDofs( element, dofs );
				for ( int j = 0; j < dofs.Size(); ++j )
				{
					rowIndex.push_back( potentialStart + dofs[ j ] );
					rowWeight.push_back( -shape( j ) );
				}

				if ( located )
				{
					/*
					 * THE POSITION TERM: x_ax solves G( x_ax ) = 0, G the flux
					 * block's field, so d x_ax/du = -( grad G )^{-1} dG/du, and
					 * -grad psi_h . d x_ax/du is a^T dG/du with
					 * a = ( grad G )^{-T} grad psi_h. dG_c/du on the flux dof
					 * ( c, j ) is the scalar shape n_j at x_ax.
					 */
					fluxField.GetVectorGradient( tr, gradient );
					mfem::Vector psiGradient( 2 );
					potentialField.GetGradient( tr, psiGradient );
					double const det = gradient( 0, 0 )*gradient( 1, 1 ) - gradient( 0, 1 )*gradient( 1, 0 );
					if ( det != 0.0 )
					{
						// a = G^{-T} g: solve G^T a = g.
						double const a0 = ( gradient( 1, 1 )*psiGradient( 0 ) - gradient( 1, 0 )*psiGradient( 1 ) )/det;
						double const a1 = ( -gradient( 0, 1 )*psiGradient( 0 ) + gradient( 0, 0 )*psiGradient( 1 ) )/det;
						mfem::FiniteElement const &fluxEl = *fluxFes->GetFE( element );
						mfem::Vector fluxShape( fluxEl.GetDof() );
						fluxEl.CalcShape( reference, fluxShape );
						mfem::Array<int> vdofs;
						fluxFes->GetElementVDofs( element, vdofs );
						int const n = fluxEl.GetDof();
						for ( int j = 0; j < n; ++j )
						{
							rowIndex.push_back( vdofs[ j ] );
							rowWeight.push_back( a0*fluxShape( j ) );
							rowIndex.push_back( vdofs[ n + j ] );
							rowWeight.push_back( a1*fluxShape( j ) );
						}
					}
				}
			}
		}

		if ( layout.boundary >= 0 )
		{
			/*
			 * psi_bnd's COLUMN, dR/dpsi_bnd, by the same element loop as
			 * psi_ax's, and its row, dC/dx of C = psi_bnd - psi_h( x_b ) with
			 * x_b whatever the solve pins psi_bnd at: the nearest dof, the
			 * limiter point, the located contact on the limiter curve, or the
			 * X-point. The corner is exactly 1.
			 *
			 * THE CONTACT'S POSITION CARRIES NO TERM, and that is exact to
			 * first order: x_b maximises psi_h along the limiter curve, so
			 * psi_h's derivative along the curve vanishes there and moving the
			 * contact moves C at second order (the envelope theorem). The
			 * bordered Newton's row is the same shape functions, frozen.
			 */
			std::size_t const at = static_cast<std::size_t>( layout.boundary );
			if ( !assembleNormalisationColumn( state, false, held->columns[ at ] ) )
				throw std::logic_error( "meq::GradShafranovSolver::linearise: the source cannot give "
				                        "dF/dpsi_bnd analytically (normalisationDerivatives())" );
			cornerAt( layout.boundary, layout.boundary ) = 1.0;
			std::vector<int> &rowIndex = held->rowIndex[ at ];
			std::vector<double> &rowWeight = held->rowWeight[ at ];
			int element = -1;
			mfem::Vector shape;
			mfem::Array<int> dofs;
			if ( xPointIsUnknown )
			{
				/*
				 * THE X-POINT, RE-LOCATED AT THIS STATE as the axis is: a zero
				 * of the total q, q_h plus the conductors', by Newton on the
				 * element's polynomial from where the solve left ( R_X, z_X ).
				 * Its rows are q( x_X ) = 0 on the flux dofs, its columns zero,
				 * its corner grad q there and psi_bnd's row's -grad psi
				 * (the bordered Newton's XP-3 block, refreshXPoint()).
				 */
				double radius = xPointRValue, z = xPointZValue;
				mfem::IntegrationPoint reference;
				mfem::IsoparametricTransformation tr;
				double flux[ 2 ] = { 0.0, 0.0 };
				double jacobian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
				double potentialGradient[ 2 ] = { 0.0, 0.0 };
				auto evaluate = [ & ]()
				{
					if ( !locateFieldPoint( radius, z, element, element, reference ) )
						throw std::runtime_error( "meq::GradShafranovSolver::linearise: the X-point "
						                          "is not in the mesh" );
					mesh.GetElementTransformation( element, &tr );
					tr.SetIntPoint( &reference );
					mfem::Vector value( 2 ), psiGradient( 2 );
					mfem::DenseMatrix gradient( 2, 2 );
					// The flux block holds -q.
					fluxField.GetVectorValue( tr, reference, value );
					fluxField.GetVectorGradient( tr, gradient );
					potentialField.GetGradient( tr, psiGradient );
					for ( int i = 0; i < 2; ++i )
					{
						flux[ i ] = -value( i );
						potentialGradient[ i ] = psiGradient( i );
						for ( int j = 0; j < 2; ++j )
							jacobian[ i ][ j ] = -gradient( i, j );
					}
					if ( conductorFieldSet && radius > 0.0 )
					{
						double qR = 0.0, qZ = 0.0, gradR = 0.0, gradZ = 0.0;
						conductorFieldSet->flux( radius, z, qR, qZ );
						flux[ 0 ] += qR;
						flux[ 1 ] += qZ;
						conductorFieldSet->gradPsi( radius, z, gradR, gradZ );
						potentialGradient[ 0 ] += gradR;
						potentialGradient[ 1 ] += gradZ;
#ifdef MFEM_USE_SINGLE
						constexpr double relativeStep = 5.0e-3;
#else
						constexpr double relativeStep = 1.0e-6;
#endif
						double const step = relativeStep*std::max( 1.0, std::abs( radius ) );
						if ( radius - step > 0.0 )
						{
							double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
							conductorFieldSet->flux( radius + step, z, aR, aZ );
							conductorFieldSet->flux( radius - step, z, bR, bZ );
							jacobian[ 0 ][ 0 ] += ( aR - bR )/( 2.0*step );
							jacobian[ 1 ][ 0 ] += ( aZ - bZ )/( 2.0*step );
							conductorFieldSet->flux( radius, z + step, aR, aZ );
							conductorFieldSet->flux( radius, z - step, bR, bZ );
							jacobian[ 0 ][ 1 ] += ( aR - bR )/( 2.0*step );
							jacobian[ 1 ][ 1 ] += ( aZ - bZ )/( 2.0*step );
						}
					}
				};
				for ( int iteration = 0; iteration < 30; ++iteration )
				{
					evaluate();
					double const det = jacobian[ 0 ][ 0 ]*jacobian[ 1 ][ 1 ] - jacobian[ 0 ][ 1 ]*jacobian[ 1 ][ 0 ];
					if ( det == 0.0 )
						break;
					double const dr = ( jacobian[ 1 ][ 1 ]*flux[ 0 ] - jacobian[ 0 ][ 1 ]*flux[ 1 ] )/det;
					double const dz = ( -jacobian[ 1 ][ 0 ]*flux[ 0 ] + jacobian[ 0 ][ 0 ]*flux[ 1 ] )/det;
					radius -= dr;
					z -= dz;
					if ( std::hypot( dr, dz ) < 1.0e-14*( 1.0 + std::hypot( radius, z ) ) )
						break;
				}
				evaluate();
				layout.xPointR = radius;
				layout.xPointZ = z;

				mfem::FiniteElement const &potentialFe = *potentialFes->GetFE( element );
				shape.SetSize( potentialFe.GetDof() );
				potentialFe.CalcShape( reference, shape );
				potentialFes->GetElementDofs( element, dofs );

				mfem::FiniteElement const &fluxFe = *fluxFes->GetFE( element );
				mfem::Vector fluxShape( fluxFe.GetDof() );
				fluxFe.CalcShape( reference, fluxShape );
				mfem::Array<int> vdofs;
				fluxFes->GetElementVDofs( element, vdofs );
				int const n = fluxFe.GetDof();
				for ( int c = 0; c < 2; ++c )
				{
					std::size_t const row = static_cast<std::size_t>( layout.xPoint + c );
					for ( int j = 0; j < n; ++j )
					{
						held->rowIndex[ row ].push_back( vdofs[ c*n + j ] );
						held->rowWeight[ row ].push_back( -fluxShape( j ) );
					}
					for ( int d = 0; d < 2; ++d )
						cornerAt( layout.xPoint + c, layout.xPoint + d ) = jacobian[ c ][ d ];
					cornerAt( layout.boundary, layout.xPoint + c ) = -potentialGradient[ c ];
				}
			}
			else if ( limiterConstraintChoice == LimiterConstraint::NearestDof )
			{
				rowIndex.push_back( potentialStart + nearestPotentialDof( boundaryFluxR, boundaryFluxZ ) );
				rowWeight.push_back( -1.0 );
			}
			else if ( limiterConstraintChoice == LimiterConstraint::ExactPoint )
				locatePotentialPoint( boundaryFluxR, boundaryFluxZ, element, shape, dofs );
			else
			{
				if ( limiterFaces.empty() )
					collectLimiterFaces();
				double radius = 0.0, z = 0.0;
				locateLimiterContact( state, element, shape, dofs, radius, z );
				if ( element < 0 )
					throw std::runtime_error( "meq::GradShafranovSolver::linearise: no contact on the "
					                          "limiter curve at this state" );
			}
			for ( int j = 0; j < dofs.Size() && j < shape.Size(); ++j )
			{
				rowIndex.push_back( potentialStart + dofs[ j ] );
				rowWeight.push_back( -shape( j ) );
			}
		}

		if ( nModes > 0 )
		{
			/*
			 * THE EXTERIOR MODES: T_m = row_m . x + blockEntry( m ) a_m + data,
			 * affine in both, so the rows (exteriorTransmissionRows()), the
			 * columns (assembleExteriorColumns(), the bordered Newton's cache
			 * when it holds this mesh's) and the diagonal corner are the
			 * bordered Newton's, exactly.
			 */
			long const sequence = fluxFes->GetMesh()->GetSequence();
			bool const cached = exteriorColumnCacheCoupling == exteriorCoupling
			                    && exteriorColumnCacheSequence == sequence
			                    && exteriorColumnCacheFaceOrder == extensionFaceOrder
			                    && exteriorColumnCache.size() == static_cast<std::size_t>( nModes )
			                    && exteriorColumnCache.front().Size() == state.Size();
			std::vector<mfem::Vector> assembled;
			if ( !cached && !assembleExteriorColumns( assembled ) )
				throw std::logic_error( "meq::GradShafranovSolver::linearise: the exterior columns "
				                        "have no closed form here" );
			std::vector<mfem::Vector> const &exteriorColumns = cached ? exteriorColumnCache : assembled;
			std::vector<int> support;
			std::vector<mfem::Vector> const rows = exteriorTransmissionRows( *exteriorCoupling, &support );
			for ( int mode = 0; mode < nModes; ++mode )
			{
				int const i = layout.firstMode + mode;
				std::size_t const at = static_cast<std::size_t>( i );
				mfem::Vector const &column = exteriorColumns[ static_cast<std::size_t>( mode ) ];
				// MFEM's device-aware copy: the column is used as the others are.
				held->columns[ at ] = column;
				mfem::Vector const &row = rows[ static_cast<std::size_t>( mode ) ];
				// HOST FUNNEL: the row is read raw on its support.
				countedHostRead( row, __LINE__ );
				for ( int k : support )
				{
					held->rowIndex[ at ].push_back( k );
					held->rowWeight[ at ].push_back( row( k ) );
				}
				cornerAt( i, i ) = exteriorCoupling->blockEntry( ExteriorDtN::firstMode() + mode );
			}
		}

		/*
		 * THE BACK-SOLVES AND THE SCHUR COMPLEMENT, M = D - B J^{-1} C,
		 * factorised by partial pivoting. With psi_ax alone this is the
		 * scalar d - r J^{-1} c the one-border linearisation divided by.
		 */
		for ( std::size_t j = 0; j < nb; ++j )
			if ( held->columns[ j ].Size() > 0 )
				retainedBackSolve( held->columns[ j ], held->columnsSolved[ j ] );
		// INTERIM HOST FUNNEL, until DEVICE-PLAN.md section 9: the
		// back-solves' answers are read raw. M-383.
		for ( mfem::Vector const &solved : held->columnsSolved )
			if ( solved.Size() > 0 )
				countedHostRead( solved, __LINE__ );
		held->schur = held->corner;
		for ( std::size_t i = 0; i < nb; ++i )
			for ( std::size_t j = 0; j < nb; ++j )
				if ( held->columnsSolved[ j ].Size() > 0 )
					held->schur[ i*nb + j ] -= held->rowDot( i, held->columnsSolved[ j ] );
		held->pivot.assign( nb, 0 );
		for ( std::size_t k = 0; k < nb; ++k )
		{
			std::size_t best = k;
			for ( std::size_t i = k + 1; i < nb; ++i )
				if ( std::abs( held->schur[ i*nb + k ] ) > std::abs( held->schur[ best*nb + k ] ) )
					best = i;
			held->pivot[ k ] = static_cast<int>( best );
			if ( best != k )
				for ( std::size_t j = 0; j < nb; ++j )
					std::swap( held->schur[ k*nb + j ], held->schur[ best*nb + j ] );
			double const diagonal = held->schur[ k*nb + k ];
			if ( diagonal == 0.0 )
				throw std::runtime_error( "meq::GradShafranovSolver::linearise: the border's Schur "
				                          "complement is singular" );
			for ( std::size_t i = k + 1; i < nb; ++i )
			{
				double const factor = held->schur[ i*nb + k ]/diagonal;
				held->schur[ i*nb + k ] = factor;
				for ( std::size_t j = k + 1; j < nb; ++j )
					held->schur[ i*nb + j ] -= factor*held->schur[ k*nb + j ];
			}
		}
	}

	void GradShafranovSolver::applyRetainedJacobian( mfem::Vector const &t, mfem::Vector &out ) const
	{
		/*
		 * J t, APPLIED AND NOT THROUGH THE FACTORS: the residual is
		 * R( x ) = A( x ) + S( psi ), A affine -- the HDG blocks, the faces,
		 * the data -- and S the source term. So
		 *
		 *     J t = [ ( R - S )( x + s t ) - ( R - S )( x ) ]/s + S'( psi ) t
		 *
		 * EXACTLY, for any s: the bracket is A's linear part and S' is
		 * SourceIntegrator's own dF/dpsi, which the factorised gradient
		 * holds. s puts s t at the state's own size, so the difference is no
		 * worse conditioned than the residual Newton evaluates.
		 */
		out.SetSize( t.Size() );
		zeroOnHost( out );
		double const size = t.Normlinf();
		if ( size == 0.0 )
			return;
		double const stateSize = retained->state.Normlinf();
		double const s = ( stateSize > 0.0 ? stateSize : 1.0 )/size;
		mfem::Vector moved( retained->state );
		moved.Add( s, t );
		mfem::Vector difference( t.Size() );
		retained->npc->Mult( moved, difference );
		{
			mfem::Vector source;
			sourceTerm( PlasmaQuantity::SourceValue, moved, nullptr, source );
			difference -= source;
		}
		difference -= retained->linearAtState;
		sourceTerm( PlasmaQuantity::SourceSlope, retained->state, &t, out );
		out.Add( 1.0/s, difference );
	}

	void GradShafranovSolver::solveLinearisedOnce( mfem::Vector const &b, std::vector<double> const &g,
	                                               mfem::Vector &dx, std::vector<double> &ds ) const
	{
		if ( !isLinearised() )
			throw std::logic_error( "meq::GradShafranovSolver::solveLinearised: no valid "
			                        "linearisation is held -- linearise() first, and nothing that "
			                        "evaluates a residual on this solver in between" );
		if ( b.Size() != retained->state.Size() )
			throw std::invalid_argument( "meq::GradShafranovSolver::solveLinearised: b is not state-sized" );
		retainedBackSolve( b, dx );
		std::size_t const nb = static_cast<std::size_t>( retained->borders );
		ds.assign( nb, 0.0 );
		if ( nb == 0 )
			return;
		// INTERIM HOST FUNNEL, until DEVICE-PLAN.md
		// section 9: the back-solve's answer is read raw. M-383.
		countedHostRead( dx, __LINE__ );
		// f_i = g_i - b_i . y, M ds = f, dx = y - sum_j ds_j J^{-1} c_j.
		for ( std::size_t i = 0; i < nb; ++i )
			ds[ i ] = ( i < g.size() ? g[ i ] : 0.0 ) - retained->rowDot( i, dx );
		retained->schurSolve( ds );
		for ( std::size_t j = 0; j < nb; ++j )
			if ( retained->columnsSolved[ j ].Size() > 0 )
				dx.Add( -ds[ j ], retained->columnsSolved[ j ] );
	}

	void GradShafranovSolver::solveLinearised( mfem::Vector const &b, std::vector<double> const &g,
	                                           mfem::Vector &dx, std::vector<double> &ds, int passes )
	{
		solveLinearisedOnce( b, g, dx, ds );
		/*
		 * ITERATIVE REFINEMENT IN WORKING PRECISION, against a residual that
		 * does not go through the factors: r = b - J dx - c ds, J APPLIED as
		 * the Newton residual is evaluated (applyRetainedJacobian()), and the
		 * correction solved on the same factorisation. One back-solve carries
		 * eps kappa( J ); Newton keeps that out of the solution by
		 * correcting against its residual, and this does the same for the
		 * tangent. Until the correction stops falling, at most @a passes.
		 */
		/*
		 * AND A STOP AT THE FORMAT'S OWN ROUND-OFF OF THE ANSWER: a correction
		 * at ten epsilon of the answer is the residual's rounding coming back
		 * through the factors, formed in real_t as it is, and another pass only
		 * repeats it. In double that is 2e-15 and the stagnation test below
		 * usually ends the loop first; in single it ends it after the first
		 * correction, which is all the passes buy there.
		 */
		double const floorFactor = 10.0*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
		double previous = std::numeric_limits<double>::infinity();
		mfem::Vector applied, r, correction;
		std::vector<double> rg, cds;
		linearisedPassesValue = 0;
		for ( int pass = 0; pass < passes; ++pass )
		{
			applyRetainedJacobian( dx, applied );
			r = b;
			r -= applied;
			zeroEssentialRows( r );
			rg.assign( ds.size(), 0.0 );
			std::size_t const nb = ds.size();
			for ( std::size_t j = 0; j < nb; ++j )
				if ( retained->columns[ j ].Size() > 0 )
					r.Add( -ds[ j ], retained->columns[ j ] );
			for ( std::size_t i = 0; i < nb; ++i )
			{
				// INTERIM HOST FUNNEL, until DEVICE-PLAN.md section 9: M-383.
				countedHostRead( dx, __LINE__ );
				rg[ i ] = ( i < g.size() ? g[ i ] : 0.0 ) - retained->rowDot( i, dx );
				for ( std::size_t j = 0; j < nb; ++j )
					rg[ i ] -= retained->corner[ i*nb + j ]*ds[ j ];
			}
			solveLinearisedOnce( r, rg, correction, cds );
			double size = correction.Normlinf();
			for ( double x : cds )
				size = std::max( size, std::abs( x ) );
			if ( !( size < previous ) )
				break;
			dx += correction;
			for ( std::size_t i = 0; i < ds.size(); ++i )
				ds[ i ] += cds[ i ];
			++linearisedPassesValue;
			previous = size;
			if ( size == 0.0 )
				break;
			double scale = dx.Normlinf();
			for ( double x : ds )
				scale = std::max( scale, std::abs( x ) );
			if ( size <= floorFactor*scale )
				break;
		}
	}

	void GradShafranovSolver::linearisedTangent( mfem::Vector const &dRdp, std::vector<double> const &dCdp,
	                                             mfem::Coefficient *boundaryDerivative, mfem::Vector &dx,
	                                             std::vector<double> &ds, int passes )
	{
		if ( !isLinearised() )
			throw std::logic_error( "meq::GradShafranovSolver::linearisedTangent: no valid "
			                        "linearisation is held" );
		mfem::Vector b( dRdp );
		b.Neg();
		std::vector<double> g( static_cast<std::size_t>( retained->borders ), 0.0 );
		for ( std::size_t i = 0; i < std::min( g.size(), dCdp.size() ); ++i )
			g[ i ] = -dCdp[ i ];

		mfem::Vector lifted( b.Size() );
		lifted = 0.0;
		if ( boundaryDerivative )
		{
			/*
			 * THE DATUM LIFTED: Newton's step is zero on the essential trace
			 * dofs, so dx = v_b + y with v_b the datum's derivative there and
			 * J y = b - J v_b. J v_b is applied (applyRetainedJacobian()), so
			 * the factorisation is kept. The axis row lives on element dofs,
			 * so g is unchanged.
			 */
			mfem::Array<int> const &essential = essentialTraceDofs();
			int const traceStart = blockOffsets[ 2 ];
			mfem::GridFunction datum( traceFes.get() );
			// INTERIM HOST FUNNEL, until DEVICE-PLAN.md section 9: a
			// GridFunction is born UseDevice( true ), so `datum = 0.0` would zero
			// the device copy and the projection and the raw reads below would
			// meet a page MFEM believes stale. Zeroed on the host instead, and
			// the index array asked for there. M-383.
			zeroOnHost( datum );
			datum.ProjectBdrCoefficient( *boundaryDerivative, fittedMarker );
			countedHostRead( datum, __LINE__ );
			countedHostRead( essential, __LINE__ );
			for ( int i = 0; i < essential.Size(); ++i )
				lifted( traceStart + essential[ i ] ) = datum( essential[ i ] );
			mfem::Vector applied;
			applyRetainedJacobian( lifted, applied );
			b -= applied;
		}
		solveLinearised( b, g, dx, ds, passes );
		dx += lifted;
	}

	double GradShafranovSolver::linearisedInverseNorm( int steps, double *change )
	{
		if ( !isLinearised() )
			throw std::logic_error( "meq::GradShafranovSolver::linearisedInverseNorm: no valid "
			                        "linearisation is held" );
		int const potentialStart = blockOffsets[ 1 ];
		int const potentialSize = blockOffsets[ 2 ] - potentialStart;
		mfem::Vector v( retained->state.Size() ), dx;
		std::vector<double> g( static_cast<std::size_t>( retained->borders ), 0.0 ), ds;
		v = 0.0;
		for ( int i = 0; i < potentialSize; ++i )
			v( potentialStart + i ) = std::sin( 0.37*i + 0.1 );
		if ( !g.empty() )
			g[ 0 ] = 0.5;
		double estimate = 0.0, previous = 0.0;
		for ( int step = 0; step < steps; ++step )
		{
			double before = 0.0;
			for ( int i = 0; i < potentialSize; ++i )
				before += v( potentialStart + i )*v( potentialStart + i );
			for ( double x : g )
				before += x*x;
			before = std::sqrt( before );
			solveLinearised( v, g, dx, ds );
			double after = 0.0;
			// INTERIM HOST FUNNEL, until DEVICE-PLAN.md section 9: M-383.
			countedHostRead( dx, __LINE__ );
			v = 0.0;
			for ( int i = 0; i < potentialSize; ++i )
			{
				v( potentialStart + i ) = dx( potentialStart + i );
				after += dx( potentialStart + i )*dx( potentialStart + i );
			}
			for ( std::size_t i = 0; i < ds.size(); ++i )
			{
				g[ i ] = ds[ i ];
				after += ds[ i ]*ds[ i ];
			}
			after = std::sqrt( after );
			previous = estimate;
			estimate = after/before;
			// Normalised every step: the iterate grows by the estimate each
			// time, and twenty steps of 1e6 overflow single.
			if ( after > 0.0 )
			{
				v *= 1.0/after;
				for ( double &x : g )
					x /= after;
			}
		}
		if ( change )
			*change = previous > 0.0 ? std::abs( estimate - previous )/estimate : 1.0;
		return estimate;
	}

	bool GradShafranovSolver::assembleNormalisationColumn( mfem::Vector const &state,
	                                                       bool axis,
	                                                       mfem::Vector &out ) const
	{
		LegTimer const timer( profile.borderAssemblySeconds, profile.borderAssemblyCpuSeconds, profile.borderAssemblyCalls );
		// Under the condensation the residual is the REDUCED trace residual and
		// this element assembly is not it. NPC's residual is unreduced, which is
		// what makes the column assemblable at all.
		if ( !normalisedSource )
			return false;

		// A FLUX LAW IN THE LABELS IS PART OF THE COLUMN, and the source's
		// analytic derivatives know nothing of it: they are dF/ds, and the
		// flux row moves with s too. The difference perturbs the labels the
		// law reads (anisotropyAt()), so it carries that term with no more code.
		if ( anisotropyValue != nullptr
		     && anisotropyValue->argument() == Anisotropy::Argument::NormalisedFlux )
			return false;

		// Ask the source once whether it can answer at all. A source that has
		// not implemented the derivatives is differenced as before.
		{
			double probeAxis = 0.0;
			double probeBoundary = 0.0;
			if ( !normalisedSource->normalisationDerivatives( 1.0, 0.0, 0.0,
			                                                  probeAxis,
			                                                  probeBoundary ) )
				return false;
		}

		out.SetSize( state.Size() );

		// The device route, for the source the probe above just accepted --
		// and a POD form exists only for meq::NormalisedMHDSource, whose
		// derivatives never refuse, so the host's per-point refusal has no
		// device counterpart to miss. Left device-valid; see
		// assembleCurrentColumn(). DevicePlasmaLoops::scatter() zeroes its
		// own output on the device, so the host zeroes only on the host route.
		if ( iterateIsResident( state ) && !reactionStabilization )
		{
			SourceView view{};
			if ( plasmaLoopsAvailable( view )
			     && view.kind == static_cast<int>( SourceKind::NormalisedMHD )
			     && plasmaLoops.scatter( axis ? PlasmaQuantity::AxisColumn
			                                  : PlasmaQuantity::BoundaryColumn,
			                             view, npcConstants, state,
			                             blockOffsets[ 1 ], 1.0, out ) )
			{
				++iterateDeviceTaken;
				return true;
			}
			++iterateDeviceDeclined;
		}
		zeroOnHost( out );

		// The loop below indexes the iterate raw, and psi_ax is an unknown of
		// every bordered solve, so this runs per step on the default path.
		// DEVICE-PLAN.md section 1.2.
		countedHostRead( state, __LINE__ );

		mfem::Mesh &mesh = *potentialFes->GetMesh();
		int const potentialStart = blockOffsets[ 1 ];
		int const elementTotal = mesh.GetNE();
		std::exception_ptr failure;

		/*
		 * THE REFUSAL BECOMES A FLAG, BECAUSE A `return` MAY NOT LEAVE AN
		 * OPENMP STRUCTURED BLOCK.
		 *
		 * Serially this returned false the moment a quadrature point was
		 * refused, leaving `out` half written. Threaded it records the refusal
		 * and the other elements finish, so `out` ends up MORE written -- and
		 * that is not a behaviour change, because the contract is that `out` is
		 * meaningless on false and every caller overwrites it with the
		 * differenced column. What a caller can observe -- the bool -- is the
		 * same.
		 *
		 * `int` and an atomic write rather than a bool set from every thread:
		 * the value written is the same from all of them, but a plain
		 * concurrent write is still a data race, and this is the cheapest
		 * conforming way to say `at least one of you refused`.
		 */
		int refused = 0;

		// Disjoint L2 scatter, so bit-identical both across thread counts and
		// against the serial loop; see assembleCurrentColumn().
		MEQ_OMP_ELEMENT_LOOP
		for ( int e = 0; e < elementTotal; ++e )
		{
			try
			{
				// XP-1, as in the three loops above: dF/ds is zero wherever F is,
				// and the fill switches F off on a whole element.
				if ( !elementInPlasma( e ) )
					continue;

				mfem::FiniteElement const &el = *potentialFes->GetFE( e );

				// The two-argument overload into a local, because the one-argument
				// one hands out the mesh's own shared scratch -- CLAUDE.md records
				// that trap under Traps and it has cost this tree six call sites.
				thread_local mfem::IsoparametricTransformation scratch;
				mesh.GetElementTransformation( e, &scratch );
				mfem::ElementTransformation &tr = scratch;

				// INSIDE THE BODY, all four. See assemblePlasmaCurrent().
				mfem::Array<int> dofs;
				mfem::DofTransformation doftrans;
				mfem::Vector shape;
				mfem::Vector point;

				potentialFes->GetElementDofs( e, dofs, doftrans );
				int const dof = el.GetDof();
				shape.SetSize( dof );

				/*
				 * ON THE RESIDUAL'S RULE where it certifies the element cut:
				 * -w ( dF/ds )/R at the inside points, ungated, and for psi_bnd
				 * the edge's part, c^Gamma_i = + s int [F] phi_i/( R |grad psi_h| ),
				 * the edge moving outward as psi_bnd falls; psi_ax moves no edge
				 * (EDGE-NEWTON-PLAN.md sections 1.4 and 1.5).
				 * TODO(CE-6): K4; the cut path is host-only until then.
				 */
				{
					mfem::Vector elfun;
					CutQuadrature< mfem::real_t > cut;
					if ( borderCutElement( state, e, dofs, elfun, cut ) )
					{
						mfem::Vector local( dof );
						local = 0.0;
						double total = 0.0;
						std::function< double( double, double ) > const jump = [ this ]( double radius, double z )
						{
							return normalisedSource->edgeJump( radius, z );
						};
						sourceIntegrator->integrateCutBorder( el, tr, elfun, cut,
							[ this, axis ]( double radius, double z, double psi )
							{
								double dFdAxis = 0.0;
								double dFdBoundary = 0.0;
								normalisedSource->normalisationDerivativesInsidePlasma( radius, z, psi, dFdAxis,
								                                                        dFdBoundary );
								return -( axis ? dFdAxis : dFdBoundary );
							}, axis ? nullptr : &jump, local, total );
						for ( int j = 0; j < dof; ++j )
							out( potentialStart + dofs[ j ] ) += local( j );
						continue;
					}
				}

				// THE SAME RULE meq::SourceIntegrator USES, and it has to be: the
				// column is the derivative of the assembled residual, not of the
				// continuous one, so a different rule would be the derivative of a
				// different function. See SourceIntegrator::rule().
				int const quadratureOrder = 2*el.GetOrder() + tr.OrderW()
				                            + sourceQuadratureExtra;
				mfem::IntegrationRule const &ir =
					mfem::IntRules.Get( el.GetGeomType(), quadratureOrder );

				for ( int i = 0; i < ir.GetNPoints(); ++i )
				{
					mfem::IntegrationPoint const &ip = ir.IntPoint( i );
					tr.SetIntPoint( &ip );
					el.CalcShape( ip, shape );
					tr.Transform( ip, point );

					double const radius = point( 0 );
					double const z = point( 1 );

					double psi = 0.0;
					for ( int j = 0; j < dof; ++j )
						psi += shape( j )*state( potentialStart + dofs[ j ] );
					psi += conductorPsiAtQuadrature( e, i );

					double dFdAxis = 0.0;
					double dFdBoundary = 0.0;
					if ( !normalisedSource->normalisationDerivatives( radius, z, psi,
					                                                  dFdAxis,
					                                                  dFdBoundary ) )
					{
						MEQ_OMP( atomic write )
						refused = 1;
						break;
					}

					double const derivative = axis ? dFdAxis : dFdBoundary;
					double const weight = ip.weight*tr.Weight();

					// EXACTLY SourceIntegrator's sign. It adds -w F/R against the
					// shape functions, so the derivative of that is -w (dF/ds)/R
					// against the same ones. Getting this wrong is the failure this
					// file warns about repeatedly, which is why
					// theAnalyticColumnAgreesWithTheDifferencedOne exists.
					double const factor = -weight*derivative/radius;
					for ( int j = 0; j < dof; ++j )
						out( potentialStart + dofs[ j ] ) += factor*shape( j );
				}
			}
			catch ( ... )
			{
				MEQ_OMP( critical( meqPlasmaElementLoop ) )
				{
					if ( !failure )
						failure = std::current_exception();
				}
			}
		}

		if ( failure )
			std::rethrow_exception( failure );
		if ( refused != 0 )
			return false;

		// A TAU THAT FOLLOWS THE REACTION MOVES WITH THE LABELS TOO, through
		// dF/dpsi on every face: the face term's share, from the same integrand.
		if ( reactionStabilization )
			return addReactionFaceColumns( state, 1,
				[ & ]( double radius, double z, double psi, double *g )
				{
					double dFdAxis = 0.0, dFdBoundary = 0.0;
					if ( !normalisedSource->normalisationDerivatives( radius, z, psi, dFdAxis, dFdBoundary ) )
						return false;
					g[ 0 ] = axis ? dFdAxis : dFdBoundary;
					return true;
				}, { &out } );
		return true;
	}

	void GradShafranovSolver::solveWithNormalisation()
	{
		/*
		 * TWO OF THE SEVEN ARE REACHABLE HERE, AND THE OTHER FIVE CANNOT BE.
		 *
		 * The KINSOL values drive a residual of their own, which is not this
		 * bordered one; AndersonPicard and PicardOnly put the potential block on
		 * the LINEAR form and so build no Jacobian for a border to be
		 * eliminated against; and PicardThenNewton is those two in sequence.
		 *
		 * BorderedPicardThenNewton is none of that. It keeps the non-linear
		 * form, this elimination, this Armijo loop and this merit, and changes
		 * only which linearisation the field block carries -- so it is not an
		 * exception to the rule above but a different thing entirely. See
		 * meq::FieldLinearisation.
		 */
		if ( globalisationChoice != Globalisation::None
		     && globalisationChoice != Globalisation::BorderedPicardThenNewton )
			throw std::logic_error( "meq::GradShafranovSolver::solve: psi_ax as an unknown is implemented for Globalisation::None and Globalisation::BorderedPicardThenNewton only -- the KINSOL paths drive a residual of their own and the unbordered Picard ones do not build a Jacobian at all" );

		/*
		 * FB-5. THIS FUNCTION NOW CARRIES THREE KINDS OF BORDER AND NOT ONE,
		 * and the arithmetic below is the general bordered elimination rather
		 * than the scalar it used to be:
		 *
		 *   psi_ax    one row, when a NormalisedSource is set
		 *   psi_bnd   one more, when setBoundaryFluxPoint() named a point
		 *   a_n       N more, when setExteriorCoupling() coupled the exterior
		 *
		 * They are not alike, and the differences are the whole content of the
		 * code: psi_ax's row needs an argmax and its column is DIFFERENCED;
		 * psi_bnd's dof is fixed at setup and its column is differenced too;
		 * the exterior rows are the transmission integrals, their corner block
		 * is DIAGONAL, and their columns are CONSTANT in the iterate because
		 * `a` reaches the residual only through a load term.
		 *
		 * With no normalised source the psi_ax and psi_bnd rows are absent and
		 * this is a pure exterior-coupled Newton, which is what FB-1's vacuum
		 * problem wants.
		 */
		bool const hasNormalisation = normalisedSource != nullptr;
		int const nModes = exteriorCoupling ? exteriorCoupling->modeCount() : 0;

		/*
		 * IV-3 AND IV-4: FREE COIL CURRENTS AND THE TARGETS THAT DETERMINE
		 * THEM. INVERSE-AND-RECONSTRUCTION-PLAN.md sections 4 and 5.
		 *
		 * A current is one more border unknown with a CONSTANT column and a zero
		 * corner against every row; a target row has no column of its own. An
		 * isoflux pair is one row; a point target -- an X-point or a critical
		 * point -- is two. Nothing else about the elimination changes, and the
		 * corner becomes ( nBorderTotal + nTargets ) x ( nBorderTotal + nFree ),
		 * nTargets counting ROWS.
		 *
		 * The refusals are here and not in the setters because each is about
		 * the PAIRING of the inverse with something set separately, and only
		 * solve() sees the whole configuration.
		 */
		int const nFree = static_cast< int >( freeCircuitList.size() );
		int nTargets = 0;
		for ( InverseTarget const &target : inverseTargetList )
			nTargets += target.kind == TargetKind::Isoflux ? 1 : 2;
		bool const inverseSolve = nFree > 0 || nTargets > 0;
		if ( inverseSolve )
		{
			char const *const where = "meq::GradShafranovSolver::solve: ";
			if ( nFree == 0 )
				throw std::logic_error( std::string( where )
					+ "a target needs a free coil current to move; with "
					  "none, the targets are rows nothing can satisfy but the "
					  "equilibrium's own constraints. setFreeCurrents() first" );
			if ( nTargets == 0 )
				throw std::logic_error( std::string( where )
					+ "free coil currents need targets to determine them; with "
					  "none, every current is a null direction of the step. "
					  "addIsofluxTarget() first" );
			for ( InverseTarget const &target : inverseTargetList )
				if ( target.kind == TargetKind::XPoint && !xPointIsUnknown )
					throw std::logic_error( std::string( where )
						+ "addXPointTarget() pins the X-point THIS SOLVE TRACKS, "
						  "and there is none without setXPointBoundary(). "
						  "addCriticalPointTarget() asks for a critical point at a "
						  "place without tracking one" );
			if ( !normalisedSource
			     || normalisedSource->conductors() != freeCoilSet.get() )
				throw std::logic_error( std::string( where )
					+ "the coil set handed to setFreeCurrents() is not the one the "
					  "source carries, so moving its currents would move nothing "
					  "the residual reads" );
			if ( conductorFieldSet || exteriorConductorSet )
				throw std::logic_error( std::string( where )
					+ "free coil currents are implemented for MESHED conductors "
					  "only. Under setConductorField() or setExteriorConductors() "
					  "a current also enters an analytic field -- the datum, the "
					  "transmission moments, psi_c itself -- which the constant "
					  "column does not measure" );
			if ( borderL2Value > 0.0 || borderCollinearityValue > 0.0 )
				throw std::logic_error( std::string( where )
					+ "setBorderRegularisation() damps a SQUARE corner and an "
					  "inverse solve's is rectangular; its regularisation is the "
					  "per-circuit gamma setFreeCurrents() takes" );
			if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
				throw std::logic_error( std::string( where )
					+ "free coil currents are refused under a configured "
					  "mfem::Device: the device integrand uploads the coil current "
					  "densities once per operator build, and a current that "
					  "moves between residuals would leave it integrating a stale "
					  "machine -- MEASUREMENTS.md M-239's class of defect" );
		}

		if ( nModes > 0 && !usesNonlinearForms() )
			throw std::logic_error(
				"meq::GradShafranovSolver::solve: the exterior coupling needs a "
				"meq::Source rather than a coefficient, because NPC needs a "
				"non-linear form to build its operator on. A source whose f() "
				"ignores psi and whose dFdPsi() is zero is the vacuum case and "
				"costs one Newton step" );

		/*
		 * THE UNKNOWN, AND WHY ITS LENGTH DECIDES EVERYTHING ELSE HERE.
		 *
		 * Under NonlinearOrdering::NPC it is the whole ( q, psi, psihat ) vector
		 * -- `solution` itself -- and psi is therefore an INDEPENDENT unknown.
		 * Under CondenseThenLinearise it is the trace alone and psi is a function
		 * of it, recovered by an element-local non-linear solve.
		 *
		 * That one difference collapses two of the three differenced quantities
		 * in this bordered system:
		 *
		 *   b = -d( max psi_h )/d( unknown )   NPC: EXACTLY -e_j, a unit vector,
		 *                                      because max psi_h is literally one
		 *                                      entry of the unknown. Condensation:
		 *                                      3( k + 1 ) central differences over
		 *                                      the trace dofs of one element.
		 *
		 *   d = dG/ds                          NPC: EXACTLY 1, because
		 *                                      G = s - max psi( x ) and s does not
		 *                                      appear in psi. Condensation: 1
		 *                                      minus a central difference, because
		 *                                      s enters every element's source and
		 *                                      so moves the recovered psi.
		 *
		 * Only c = dR/ds is still differenced, and it has to be on both paths: s
		 * enters every element's source, so dR/ds is dense and there is no
		 * assembled route to it. Two residual evaluations, one central difference
		 * in a SCALAR.
		 *
		 * AND THE WHOLE FROZEN-SEED APPARATUS GOES AWAY UNDER NPC. The re-forming
		 * of the system after every accepted step -- the single thing that made
		 * these differences derivatives rather than noise under the condensation,
		 * see the note on it below -- exists because DarcyHybridization freezes
		 * the element-local Newton's initial guess at FormLinearSystem() time.
		 * NPC has no element-local non-linear solve at all, so there is no seed,
		 * nothing to go stale, and nothing to re-form.
		 */
		mfem::Vector &unknown = solution;
		int const n = unknown.Size();

		recoveryScratch.Update( darcy->GetOffsets() );

		newtonResidualHistory.clear();
		borderStepHistory.clear();
		newtonIterationCount = 0;
		symbolicFactorisationCount = 0;
		numericFactorisationCount = 0;

		/*
		 * THE DEVICE OPERATOR WHERE IT APPLIES, THE STOCK ONE OTHERWISE.
		 *
		 * meq::makeDeviceNPCOperator() returns null unless a Device is
		 * configured AND the source has a POD form, so this is one branch at
		 * CONSTRUCTION rather than a test per residual -- and a null is the
		 * ordinary answer on every host run. Upstream's
		 * CanBatchNonlinearResidual() then declines or not per call inside it,
		 * which is a SECOND independent fallback: neither is a property of the
		 * build, and the element loop is what happens when either says no.
		 *
		 * The flag vector is declared here so it outlives the operator that
		 * borrows it. Under XP-2's frozen support it is filled once per solve.
		 * **Under a MOVING support it is not enough, and this comment said it
		 * was**: the operator is rebuilt only by reprepare(), while
		 * refreshPlasmaComponent() moves the mask at every residual -- so the
		 * device integrand integrated a stale support and
		 * `examples/diverted-tokamak.toml` reached a different equilibrium
		 * under `--device cuda`, at `HEAD` as well. refreshPlasmaComponent()
		 * now carries every move to the uploaded flags. M-239.
		 */
		std::vector<int> npcPlasmaFlags;

		/*
		 * PHASE B'S DEVICE BUFFERS ARE A MEMBER AND NOT A LOCAL HERE, WHICH IS
		 * THE SECOND HALF OF THE SAME FIX.
		 *
		 * As a local they outlived every rebuild of the operator -- 16 of them
		 * on the shipped machine case -- and died with this function, which
		 * runs once per support sweep, so the per-mesh constants were still
		 * uploaded three times. `npcConstants` is declared on the solver for
		 * that reason; see its declaration for why comparing against host
		 * shadows makes a member safe across an adaptive mesh change without an
		 * invalidation hook.
		 */

		auto buildNpc = [ & ]() -> std::unique_ptr<mfem::DarcyNPCOperator>
		{
			/*
			 * THIS IS PHASE B, AND IT RUNS INSIDE PHASE C -- WHICH IS A FACT
			 * ABOUT MEQ AND NOT A MISLABELLING.
			 *
			 * DEVICE-PLAN.md section 3.3 draws phase B as a prologue: configure
			 * the device problem, once, then run. MEQ's device operator is
			 * rebuilt whenever the hybridization is re-finalised, so the
			 * constants it uploads are re-uploaded once per support sweep and
			 * again after every re-assembly below. Saying so with a scope is
			 * what lets the instrument COUNT it rather than averaging it into
			 * the phase-C total it is not part of.
			 */
			PhaseScope const residency( Phase::Upload );

			mfem::DarcyHybridization &hyb = *darcy->GetHybridization();

			DeviceIntegrandInputs const inputs =
				deviceIntegrandInputs( npcPlasmaFlags );

			if ( auto device = makeDeviceNPCOperator( hyb, blockOffsets,
			                                          darcyRhs, inputs,
			                                          npcConstants ) )
			{
				deviceIntegrandInUse = true;
				return device;
			}

			deviceIntegrandInUse = false;
			return std::make_unique<mfem::DarcyNPCOperator>(
				hyb, blockOffsets, darcyRhs );
		};

		std::unique_ptr<mfem::DarcyNPCOperator> npc = buildNpc();

		/*
		 * RE-ASSEMBLE THE RIGHT HAND SIDE AND REBUILD THE NPC OPERATOR.
		 *
		 * The transferred exterior datum reaches the system as a LOAD on the
		 * flux equation, and a load is assembled in prepare(). So a Newton step
		 * that moves `a` and does not come back here evaluates its next residual
		 * against the datum of the PREVIOUS step -- measured, and it does not
		 * diverge: the transmission constraints sit at 1e-17 while || R || falls
		 * by a factor of 2/3 per iteration, which is `a` and `x` chasing each
		 * other rather than a Newton converging. On an AFFINE problem.
		 *
		 * prepare() re-runs FormLinearSystem(), which re-finalises the
		 * hybridization, and mfem::DarcyNPCOperator caches what it found there
		 * when it was built -- so the operator is rebuilt with it. Without that
		 * the second residual evaluation reads through a stale handle and the
		 * process dies inside this function with nothing in the trace to say so.
		 *
		 * prepare() also zeroes the iterate, so every caller puts it back.
		 *
		 * The Differenced control is its only caller inside the Newton loop:
		 * on the Analytic route the load is affine in `a` and
		 * moveExteriorLoad() forms it without a preparation.
		 */
		auto reprepare = [ & ]()
		{
			LegTimer const timer( profile.prepareSeconds, profile.prepareCpuSeconds, profile.prepareCalls );
			// WITHOUT THE GUESS. Every caller below assigns the iterate from a
			// saved state on the next line, so seeding it here is computed and
			// discarded -- see prepare( bool ).
			prepare( false );
			npc = buildNpc();
		};

		mfem::Vector residual( n ), column( n ), y( n ), z( n ), scratch( n );
		/*
		 * THE FOLDED ELIMINATION'S OWN VECTORS -- see setBorderFolding(). Its
		 * two right-hand sides and the column of its second border unknown,
		 * and that column's solve. Allocated once with the rest, and touched
		 * only on a step that folds.
		 *
		 * `foldSign` is kappa's sign, carried from step to step: the fold's
		 * one hazard is `1 + kappa b . J^-1 e_j = 0`, and that product is the
		 * last step's `rho/( 1 - rho )`, so the sign that kept it positive
		 * then is the one most likely to keep it positive now.
		 */
		mfem::Vector foldY( n ), foldZ( n ), foldE( n ), foldSolved( n );
		// On the device when there is one: the fold changes ONE entry of each,
		// and a whole vector brought to the host to change it is 17.7 MB a step
		// on fixed-f-diiid at 102,840 triangles.
		foldY.UseDevice( true );
		foldZ.UseDevice( true );
		foldE.UseDevice( true );
		foldSolved.UseDevice( true );

		/*
		 * A FEW ENTRIES OF A VECTOR, WHEREVER IT LIVES. Gathered on the device
		 * when only the device copy is valid, so the entries come over and the
		 * vector does not; read in place otherwise, where a host read is free.
		 * A gather is a copy, so either way the entries are bit for bit the
		 * same and so is any sum the caller forms from them.
		 */
		auto entriesAt = [ & ]( mfem::Vector const &v, mfem::Array<int> const &at,
		                        mfem::Vector &out, int line )
		{
			out.SetSize( at.Size() );
			mfem::Memory<mfem::real_t> const &memory = v.GetMemory();
			if ( memory.DeviceIsValid() && !memory.HostIsValid() )
			{
				mfem::Vector gathered;
				if ( gatherOnDevice( v, at, gathered ) )
				{
					// The kernel read the INDICES on the device, and the callers
					// go on indexing them raw on the host: an Array read there
					// is left protected on the host under the debug backend
					// until something asks for it back.
					at.HostRead();
					countedHostRead( gathered, line );
					for ( int i = 0; i < at.Size(); ++i )
						out( i ) = gathered( i );
					return;
				}
			}
			// THE HOST ROUTE ASKS FOR THE INDICES TOO. A dof array handed to
			// one of MFEM's device-aware vector operations comes back
			// device-valid (see rowDot()'s `borderDofs`), so `at[ i ]` is as
			// raw as `v( i )` and the debug backend faults on it here. The
			// branch above asks after its gather; this is the branch taken
			// when the gather refuses -- every time on a build whose device
			// files are host stubs.
			countedHostRead( v, line );
			countedHostRead( at, line );
			for ( int i = 0; i < at.Size(); ++i )
				out( i ) = v( at[ i ] );
		};
		// `kappa e_j b_p^T` over the folded element's potential dofs, in its
		// own dof order: what AddNextGradientCorrection() is handed.
		mfem::DenseMatrix foldCorrection;
		int foldElement = -1;
		double foldSign = 1.0;
		mfem::Vector columnL( n ), zL( n ), currentRow( n );

		/*
		 * THE SOLVED COLUMNS LIVE ON THE DEVICE UNDER ONE, AND THE CALLS THAT
		 * PUT THEM THERE ARE IN flush() RATHER THAN HERE.
		 *
		 * `mfem::Vector v( n )` has `UseDevice()` false and is host-valid, and
		 * these five -- `y`, `z`, `zL`, `zB` and each `exteriorZ` -- are the
		 * outputs of the blocked trace solve. Handed to
		 * `DarcyNPCSolver::ArrayMult()` like that, they are written on the
		 * device by `NPCRecover` and then DOWNLOADED inside it, because its
		 * `SyncFromBlocks()` makes each block match a base that says host:
		 * fourteen columns a Newton step, 140 MB over `machine-f-diiid`.
		 * Read `H+ D-` at the flush they look *never on the device*; they are
		 * the download's result.
		 *
		 * **SETTING `UseDevice( true )` HERE IS NOT ENOUGH, AND THAT WAS
		 * MEASURED TWICE.** [M-229](../MEASUREMENTS.md) did it while the
		 * iterate still had ten host readers, and the crossing MOVED -- the
		 * trial step `unknown.Add( -damping, y )` made the iterate device-valid
		 * and the next host reader dragged it back. With the readers ported
		 * the gates open, and still every column came down inside
		 * `ArrayMult()`, plus a second download for being device-capable and
		 * host-valid at once. What works is flush() making each output
		 * DEVICE-valid immediately before the solve, and the dense fill reading
		 * them there in one launch -- M-238.
		 *
		 * **RESIDENCY IS A PROPERTY OF A CYCLE AND NOT OF A LEG.** Every leg of
		 * a Newton step must be device-side together or the one host leg pulls
		 * the state down and converts every other leg's kernel into an upload.
		 */
		/// The same row, on its support alone -- the potential dofs of the
		/// elements the plasma fill reached. Rebuilt every Newton step, because
		/// the support moves with the plasma. See meq::CompressedRows.
		CompressedRows currentRows;
		/// The same row on the device; see transmissionRowsDevice. Both sets
		/// have to move together or neither wins: a gather left on the host
		/// for ONE of them still brings the whole solution block over, and the
		/// other's launches then cost a second traversal for nothing.
		DeviceRows currentRowsDevice;
		std::vector<int> currentRowSupport;
		double currentIntegral = 0.0;
		double constraintL = 0.0;
		double currentAgainstAxis = 0.0;
		double currentAgainstBoundary = 0.0;

		double sB = 0.0;
		int boundaryDof = -1;
		int limiterElement = -1;
		mfem::Vector limiterShape;
		mfem::Array<int> limiterDofs;
		// Cleared per solve, not per setter: a solver whose constraint was
		// switched after a located run would otherwise still report the
		// previous run's contact, which is a stale answer wearing a live flag.
		limiterContactLocatedValue = false;
		limiterContactRValue = 0.0;
		limiterContactZValue = 0.0;

		if ( boundaryFluxIsUnknown )
		{
			// THE DEFAULT IS THE LAST SOLVE'S ANSWER, which is zero on a fresh
			// solver and a warm start on a second call -- what an adaptive
			// cycle wants. setBoundaryFluxInitial() overrides it for the next
			// solve only, as setPlasmaCurrentScaleInitial() does the scale:
			// a support loop's later sweeps continue from the sweep before,
			// not from the seed. The header says at length why it is a library
			// setter and not a TOML key: it selects between discrete
			// equilibria rather than changing how well one is reached.
			sB = boundaryFluxInitialGiven ? boundaryFluxInitialValue
			                              : psiBoundaryValue;
			boundaryFluxInitialGiven = false;

			if ( limiterConstraintChoice == LimiterConstraint::NearestDof )
				// INTO THE FULL VECTOR, not into the potential space. peakAt()
				// scans [ blockOffsets[1], blockOffsets[2] ) and reports an index
				// into the unknown, so the second border has to be shifted the
				// same way or it reads the FLUX block instead. Measured before it
				// was: psi_bnd came back 7.6e-02 from the field at the limiter and
				// FLAT under refinement, which is the signature -- an
				// O( h^{k+1} ) nodal difference would have fallen by eight.
				boundaryDof = blockOffsets[ 1 ]
				              + nearestPotentialDof( boundaryFluxR, boundaryFluxZ );

			// AND THE POINT ITSELF, WHICH IS THE DEFAULT. The element and its
			// shape functions are fixed for the whole solve -- a prescribed
			// limiter contact does not move -- so this is located ONCE, where
			// the axis has to be re-found at every residual.
			//
			// XP-3 SHARES THESE THREE VARIABLES AND FILLS THEM ITSELF, at every
			// iterate, from a point that is an unknown rather than a
			// prescription. So the one-off location is skipped there and
			// limiterValue() below is left exactly as it was -- the row for
			// psi_bnd is the containing element's shape functions either way,
			// and what differs is only where the element is found.
			if ( limiterConstraintChoice == LimiterConstraint::ExactPoint
			     && !xPointIsUnknown )
				locatePotentialPoint( boundaryFluxR, boundaryFluxZ,
				                      limiterElement, limiterShape, limiterDofs );

			// THE POLYGON, AND IT IS COLLECTED PER SOLVE RATHER THAN PER
			// SETTER. An adaptive cycle refines the mesh under a solver that
			// keeps its settings, so face indices taken at setLimiterSurface()
			// time would be stale by the second cycle -- and stale indices do
			// not throw, they name other faces.
			if ( limiterConstraintChoice == LimiterConstraint::LocatedContact )
				collectLimiterFaces();
		}
		(void)limiterElement;

		/*
		 * AxisConstraint::PrescribedPoint: psi_ax's ROW, LOCATED ONCE, EXACTLY
		 * AS psi_bnd's PRESCRIBED ROW IS ABOVE.
		 *
		 * The element and its shape functions are fixed for the whole solve, so
		 * peakAt() contracts against them and builds nothing. Located here and
		 * not at the setter for the reason locatePotentialPoint()'s callers
		 * share: a mesh refined under this solver keeps the point and changes
		 * every element index.
		 *
		 * ONLY WITH A NORMALISED SOURCE, because without one psi_ax is not an
		 * unknown and there is no row for this to be. And the missing point is
		 * refused here as well as at the setter: setAxisConstraint() cannot be
		 * reached without one, so this is the guard against a future path that
		 * writes the choice directly, and a throw costs nothing where it cannot
		 * fire.
		 */
		bool const axisIsPrescribed =
			hasNormalisation
			&& axisConstraintChoice == AxisConstraint::PrescribedPoint;
		int axisPointElement = -1;
		mfem::Vector axisPointShape;
		mfem::Array<int> axisPointDofs;
		if ( axisIsPrescribed )
		{
			if ( !axisFluxPointIsSet )
				throw std::logic_error(
					"meq::GradShafranovSolver::solve: "
					"AxisConstraint::PrescribedPoint is selected with no point "
					"to pin psi_ax at. setAxisFluxPoint() names one" );
			locatePotentialPoint( axisFluxR, axisFluxZ, axisPointElement,
			                      axisPointShape, axisPointDofs );
		}

		/*
		 * psi_h AT THE LIMITER CONTACT, AND THE BORDER ROW THAT GOES WITH IT.
		 *
		 * Under LimiterConstraint::NearestDof both collapse to one entry --
		 * `-e_j` and `unknown( boundaryDof )` -- which is what MEQ did until
		 * 2026-09-07 and is kept as the control. Under ExactPoint they are the
		 * containing element's shape functions at the point, which is the same
		 * shape as AxisConstraint::LocatedAxis's row and is exact for a simpler
		 * reason: the point is prescribed, so no envelope argument is needed.
		 *
		 * The corner is 1 either way: `G = psi_bnd - psi_h( x )` and `x` does
		 * not depend on psi_bnd.
		 */
		/*
		 * RE-FIND THE CONTACT, WHICH ONLY LocatedContact NEEDS.
		 *
		 * It moves with the solution, so this runs at every iterate -- and it
		 * must run BEFORE limiterValue() is applied to that iterate and then stay
		 * FROZEN while limiterValue() is applied to the backsolved directions.
		 * That is not an optimisation: the border row is dG/dx AT the current
		 * iterate, so relocating inside the elimination would contract each
		 * direction against a different row and the step would solve no system at
		 * all. Same discipline as the axis row, which peakAt() freezes for the
		 * same reason.
		 */
		auto refreshLimiterContact = [ & ]( mfem::Vector const &state )
		{
			// NO TIMER HERE. locateLimiterContact() carries one, and two
			// LegTimers on the same accumulator around the same work add twice.
			if ( limiterConstraintChoice != LimiterConstraint::LocatedContact )
				return;
			double radius = 0.0, z = 0.0;
			locateLimiterContact( state, limiterElement, limiterShape,
			                      limiterDofs, radius, z );
			limiterContactRValue = radius;
			limiterContactZValue = z;
			limiterContactLocatedValue = limiterElement >= 0;
		};

		/*
		 * XP-3's TWO UNKNOWNS, DECLARED HERE RATHER THAN WITH THE REST OF ITS
		 * STATE BELOW, because limiterValue() is the psi_bnd row and on the
		 * X-point path the contact IS ( xR, xZ ).
		 */
		double xR = xPointIsUnknown ? xPointRValue : 0.0;
		double xZ = xPointIsUnknown ? xPointZValue : 0.0;

		/*
		 * THE psi_bnd BORDER'S ROW, AS A LINEAR FUNCTIONAL, AND psi_c IS NOT
		 * IN IT.
		 *
		 * This is applied to two completely different things and the
		 * difference is the whole of the trap: to the ITERATE, where it must
		 * report the physical flux at the contact, and to the BACKSOLVED
		 * DIRECTIONS in rowDot(), where it is `d psi( contact )/d( unknown )`
		 * and must not.
		 *
		 * **psi_c IS A CONSTANT, SO IT BELONGS IN THE FIRST AND IS POISON IN
		 * THE SECOND.** A directional derivative shifted by a constant is not a
		 * derivative of anything, and the entry it lands in is the psi_bnd row
		 * of the dense Schur complement -- so the row's residual and the row's
		 * Jacobian describe different functions and Newton can drive every
		 * other border while that one stands still.
		 *
		 * MEASURED, because that is exactly what it looked like: on
		 * F_diiid_conventional as a filament machine with `--profile`, the
		 * weighted border terms over twelve steps take `g*ext` to 1.3e-17,
		 * `g*xpt` to 8.6e-08 and `g*axis` to 1.3e-03 while **`g*bnd` GROWS from
		 * -2.4e-02 to +5.7e-02 and sticks there**, with the line search
		 * reporting Armijo satisfied throughout. A border that does not move
		 * while its neighbours converge is a row whose two halves disagree.
		 *
		 * So this lambda is the functional alone and limiterTotal() below is
		 * the physical value. Splitting them is the fix; a flag on one lambda
		 * would put the decision at the call site, where it is exactly the
		 * thing a reader gets wrong.
		 */
		/*
		 * THE ROW'S DEVICE HALF, AND IT IS A HANDFUL OF ENTRIES.
		 *
		 * With the axis and the
		 * X-point evaluated where the iterate is, the same 12.5 MB reappeared
		 * HERE, to read six doubles. The row is the containing element's shape
		 * functions at the contact -- or one unit entry under NearestDof -- so
		 * the device route is one thread summing them in the host's order and
		 * one double coming back.
		 *
		 * The index and weight lists move with the contact, which is every
		 * iterate on the X-point path, so they are compared against what was
		 * last uploaded rather than re-sent per call: the same row is applied
		 * to the iterate and then to every backsolved direction of the step.
		 */
		mfem::Array<int> limiterRowIndices;
		mfem::Vector limiterRowWeights;
		mfem::Vector limiterRowDot;
		std::vector<int> limiterRowIndexShadow;
		std::vector<mfem::real_t> limiterRowWeightShadow;
		auto limiterValueOnDevice = [ & ]( mfem::Vector const &v,
		                                   mfem::real_t &out ) -> bool
		{
			std::vector<int> indices;
			std::vector<mfem::real_t> weights;
			if ( limiterConstraintChoice == LimiterConstraint::NearestDof )
			{
				// 0 + 1*v is v exactly, so the host's bare read is reproduced.
				indices.push_back( boundaryDof );
				weights.push_back( 1.0 );
			}
			else
				for ( int i = 0; i < limiterDofs.Size() && i < limiterShape.Size(); ++i )
				{
					indices.push_back( blockOffsets[ 1 ] + limiterDofs[ i ] );
					weights.push_back( limiterShape( i ) );
				}
			if ( indices.empty() || indices.front() < 0 )
				return false;

			if ( indices != limiterRowIndexShadow
			     || weights != limiterRowWeightShadow )
			{
				// HostWrite() before the fill: M-211, a buffer refreshed in place.
				limiterRowIndices.SetSize( static_cast<int>( indices.size() ) );
				limiterRowIndices.UseDevice( true );
				limiterRowWeights.SetSize( static_cast<int>( weights.size() ) );
				limiterRowWeights.UseDevice( true );
				int *const hostIndices = limiterRowIndices.HostWrite();
				mfem::real_t *const hostWeights = limiterRowWeights.HostWrite();
				for ( std::size_t k = 0; k < indices.size(); ++k )
				{
					hostIndices[ k ] = indices[ k ];
					hostWeights[ k ] = weights[ k ];
				}
				limiterRowIndexShadow = indices;
				limiterRowWeightShadow = weights;
			}

			if ( !orderedDotOnDevice( v, limiterRowIndices, limiterRowWeights,
			                          limiterRowDot ) )
				return false;
			countedHostRead( limiterRowDot, __LINE__ );
			out = limiterRowDot( 0 );
			return true;
		};

		// @a isState: whether @a v is the iterate, which the force switch may
		// treat as resident, or a backsolved direction, which is gated on its
		// own flags alone. See vectorIsResident().
		auto limiterValue = [ & ]( mfem::Vector const &v,
		                           bool isState ) -> mfem::real_t
		{
			if ( isState ? iterateIsResident( v ) : vectorIsResident( v ) )
			{
				mfem::real_t onDevice = 0.0;
				if ( limiterValueOnDevice( v, onDevice ) )
				{
					++iterateDeviceTaken;
					return onDevice;
				}
				++iterateDeviceDeclined;
			}

			// Both arms index `v` raw, and this is the psi_bnd row -- it runs
			// per step under any limiter. DEVICE-PLAN.md section 1.2.
			countedHostRead( v, __LINE__ );

			if ( limiterConstraintChoice == LimiterConstraint::NearestDof )
				return v( boundaryDof );

			mfem::real_t total = 0.0;
			for ( int i = 0; i < limiterDofs.Size() && i < limiterShape.Size(); ++i )
				total += limiterShape( i )
				         *v( blockOffsets[ 1 ] + limiterDofs[ i ] );
			return total;
		};

		/*
		 * AND THE PHYSICAL FLUX AT THE CONTACT, WHICH IS WHAT psi_bnd IS
		 * CONSTRAINED TO EQUAL. Only ever applied to a STATE.
		 *
		 * Under the conductor split the state holds psi_p, and a limiter is a
		 * piece of metal near the conductors -- exactly where psi_c is largest
		 * -- while an X-point of a machine sits in the middle of them. FOUR
		 * routes reach the contact and each knows where it is differently: the
		 * nearest-dof one indexes the potential block and takes the per-dof
		 * cache; XP-3's is the X-point itself, which the limiter search never
		 * locates -- `limiterContactLocatedValue` is refreshLimiterContact()'s
		 * and that search returns early anywhere but LocatedContact; the
		 * PRESCRIBED point has its ( R, z ) as given data, unmoving for the
		 * whole solve; and the located one has it in hand at this iterate.
		 *
		 * **THE PRESCRIBED-POINT ROUTE WAS THE ONE LEFT OUT, AND IT IS THE
		 * DEFAULT.** This enumerated three and there are four:
		 * LimiterConstraint::ExactPoint is what `[boundary.limiter] R` and `Z`
		 * select, it sets `limiterContactLocatedValue` nowhere, and on a
		 * LIMITED machine `xPointIsUnknown` is false -- so every branch fell
		 * through and psi_bnd was constrained to the REMAINDER at the contact.
		 * Measured on the freegs4e limited machine, psi_c at the contact is
		 * -7.90e-02 at the 129^2 reference's ( 1.3375, 0 ) against a span of
		 * +6.70e-02, and -3.37e-02 at the 513^2 one's ( 0.825, -0.3 ) against
		 * +6.69e-02: **1.18 and 0.50 times the span**, so the constraint does
		 * not perturb the answer, it chooses a different equilibrium. The run
		 * CONVERGES -- 27 Newton iterations, every border at machine zero, the
		 * plasma current met to seven figures -- onto a branch with
		 * psi_bnd > psi_ax, a negative profile scale and no O-point anywhere.
		 *
		 * IT COULD ONLY BE REACHED BY A CASE THAT IS FREE BOUNDARY, LIMITED
		 * AND SUBTRACTING AT ONCE, and until examples/limited-tokamak-filament
		 * .toml there was none: the diverted machines take the X-point branch
		 * and every other limited case is meshed, where conductorPsi is zero.
		 * Same shape as MEASUREMENTS.md M-148 and M-160, which is the fourth
		 * and third time a consumer of the split read psi_p where it wanted
		 * psi.
		 *
		 * Exactly zero without the split, on all four, so every existing path
		 * is bit-identical.
		 */
		auto limiterTotal = [ & ]( mfem::Vector const &state )
		{
			double total = limiterValue( state, true );

			if ( limiterConstraintChoice == LimiterConstraint::NearestDof )
				total += conductorPsiAtDof( boundaryDof - blockOffsets[ 1 ] );
			// XP-3 FIRST, because setXPointBoundary() REQUIRES ExactPoint --
			// it throws on anything else -- so the diverted path satisfies the
			// next test as well and would take the wrong point from it.
			// `boundaryFluxR` and `boundaryFluxZ` are not filled there: that
			// path skips the one-off location and fills the same three
			// variables from the X-point at every iterate.
			else if ( xPointIsUnknown )
			{
				if ( xR > 0.0 )
					total += conductorPsi( xR, xZ );
			}
			else if ( limiterConstraintChoice == LimiterConstraint::ExactPoint )
				total += conductorPsi( boundaryFluxR, boundaryFluxZ )
				         + boundaryLabelCorrectionValue;
			else if ( limiterContactLocatedValue )
				total += conductorPsi( limiterContactRValue,
				                       limiterContactZValue );
			return total;
		};
		/*
		 * XP-3: THE X-POINT'S OWN TWO UNKNOWNS, AND EVERYTHING ONE ITERATE
		 * NEEDS OF IT.
		 *
		 * `xR` and `xZ` are Newton state, sitting beside `s`, `sB` and `sL`;
		 * everything else here is DERIVED at the current iterate by
		 * refreshXPoint() and frozen while the elimination runs, exactly as the
		 * axis element and the limiter contact are. The rows are:
		 *
		 *   q_r( x ) = 0            b = -( flux shape, R component )
		 *   q_z( x ) = 0            b = -( flux shape, z component )
		 *   psi_bnd - psi_h( x ) = 0   b = -( potential shape ), which is the
		 *                              row limiterValue() already builds
		 *
		 * so the third of the three needs nothing new at all: refreshXPoint()
		 * fills `limiterElement`, `limiterShape` and `limiterDofs`, and the
		 * psi_bnd border above is unchanged.
		 */
		int xElement = -1;
		// Where x_X sits in xElement, for the cut rule's split of it.
		mfem::IntegrationPoint xReference;
		// q there, and dq/dx there: the constraint and its corner block.
		double xFlux[ 2 ] = { 0.0, 0.0 };
		double xFluxJacobian[ 2 ][ 2 ] = { { 0.0, 0.0 }, { 0.0, 0.0 } };
		// d psi_h/dx there, which is the psi_bnd row's corner against the two
		// new unknowns. NOT R q: q_h and psi_h are separate solved fields and
		// the identity between them is weak, so the row wants the potential's
		// own derivative and gets it from the same element.
		double xPotentialGradient[ 2 ] = { 0.0, 0.0 };
		// The two components' vdofs in the flux block, which IS the head of the
		// unknown, so no offset is needed as it is for the potential.
		mfem::Array<int> xFluxDofsR, xFluxDofsZ;
		mfem::Vector xFluxShape;
		// gamma converts a perturbation of a border unknown into the units the
		// field residual is measured in, and q is not in psi's units -- so the
		// two new constraints are scaled by a length before they may be added to
		// the augmented norm. grad psi = R q, so R times the element's own size
		// turns q into a change of psi ACROSS AN ELEMENT, which is the natural
		// comparison. It scales the NORM only; the equation solved is q = 0.
		double xScale = 1.0;
		bool xScaleFrozen = false;
		// SIZED ONLY WHERE THEY ARE READ, which is why they are default
		// constructed and given a space rather than constructed on one: these
		// are three FULL-LENGTH vectors -- 0.9 MB on the machine case -- and
		// every solve in this tree but the diverted one would otherwise pay for
		// them to hold zeroes. Only the X-point's own element is ever written or
		// read, but GridFunction::GetVectorGradient() indexes the global vector.
		mfem::GridFunction xFluxField;
		mfem::GridFunction xPotentialField;
		// Both border columns, once: see columnZ() below for why they are
		// exactly zero rather than backsolved.
		mfem::Vector xZeroColumn;
		if ( xPointIsUnknown )
		{
			xFluxField.SetSpace( fluxFes.get() );
			xPotentialField.SetSpace( potentialFes.get() );
			xZeroColumn.SetSize( n );

			/*
			 * THESE TWO ARE HOST SCRATCH AND MUST NOT ACQUIRE A DEVICE COPY,
			 * WHICH IS THE SAME TRADE assembleExteriorColumns()'s `load` MAKES.
			 *
			 * `= 0.0` is device-aware -- Write() then a forall -- so without
			 * this each field is zeroed on the card once per support sweep and
			 * the HostReadWrite() below drags it straight back. Measured at 3
			 * transfers each and 2.0 MB of the run's 2.89 after M-200.
			 *
			 * **NOTHING ON THE DEVICE EVER READS THEM.** Every use is a host
			 * GridFunction method -- GetVectorValue(), GetVectorGradient(),
			 * GetGradient() -- or the raw element-dof writes below, and they
			 * are local to this block: they are not columns, not a state and
			 * not handed to any kernel. The read-modify-write is what the
			 * comment above records and is unaffected; what goes is the round
			 * trip that made the "read" half necessary in the first place.
			 *
			 * xZeroColumn is deliberately NOT included. It is returned by
			 * columnZ() for an X-point row, so it IS a border column and a
			 * resident bordered fill would want it on the device; it also
			 * causes zero transfers today, so there is nothing to buy.
			 */
			xFluxField.UseDevice( false );
			xPotentialField.UseDevice( false );

			xFluxField = 0.0;
			xPotentialField = 0.0;
			xZeroColumn = 0.0;
		}

		/*
		 * THE DEVICE ROUTE'S STANDING STATE, SHARED BY THE TWO CONSTRAINTS
		 * THAT EVALUATE A FIELD AT A POINT.
		 *
		 * DEVICE-PLAN.md section 3.3's phase B is *one upload*, and every one
		 * of these is a constant of the DISCRETISATION rather than of the
		 * iterate: a change of basis per space and the affine map of every
		 * element. There is exactly one of each per solve however many callers
		 * want them -- the axis search and the X-point border both do -- and a
		 * second copy would be one upload counted twice and
		 * attributable to neither.
		 *
		 * DECLARED HERE, ABOVE refreshXPoint(), BECAUSE A LAMBDA CAPTURES ONLY
		 * WHAT IS ALREADY IN SCOPE. locateAxisPoint()'s route is six hundred
		 * lines further down and would otherwise own a constant its first
		 * consumer cannot see.
		 *
		 * **THEY ARE BUILT, NEVER REFRESHED.** The hazard is a
		 * buffer filled in place after a SetSize() at an unchanged size, which
		 * reallocates nothing and leaves the fill writing into a page the
		 * device copy is still believed to own. None of these is ever filled
		 * twice: the only event that invalidates them is a new mesh, and that
		 * is a new solver. The four that depend on the mesh alone are the
		 * solver's, so a support sweep reuses them; see axisDeviceBasis.
		 */
		DeviceTriangleBasis &axisFluxBasis = axisDeviceBasis.flux;
		DeviceTriangleBasis &axisPotentialBasis = axisDeviceBasis.potential;
		mfem::Array<AffineTriangle> &axisAffineMaps = axisDeviceBasis.maps;
		mfem::Vector axisNewtonTarget;
		mfem::Array<AxisCandidate> axisRawCandidates;
		std::vector<CriticalPoint> deviceCandidates;
		/**
		 * The bin grid, so the search can be over a NEIGHBOURHOOD of the
		 * previous axis rather than over the mesh.
		 *
		 * `meq::PointLocator` builds one in its constructor and it is a
		 * constant of the mesh -- about one element per bin -- so this is
		 * phase B like everything beside it. It is borrowed rather than
		 * rebuilt: a second grid would be two uploads of one table and a
		 * second thing to keep in step with the mesh.
		 */
		std::unique_ptr<PointLocator> &axisBins = axisDeviceBasis.bins;
		mfem::Array<int> axisSelection;
		std::vector<int> axisSelectionHost;

		/**
		 * How many elements the neighbourhood aims at.
		 *
		 * **TWO REQUIREMENTS PULL OPPOSITE WAYS AND THIS IS WHERE THEY
		 * MEET.** Correctness wants only enough to contain the axis: it moves
		 * about a millimetre between evaluations and a bin is about five on
		 * the largest case in the tree, so two or three rings -- a few dozen
		 * elements -- would do. Cost wants enough that the four launches are
		 * not pure latency: at a few dozen elements the kernels finish before
		 * the launches do. A thousand is past the launch floor and still
		 * **a hundredth of the 102,840** a full sweep roots, and it leaves
		 * the margin that matters -- the host's ring search pays forty times
		 * over when its seed is stale, and this is what buys the margin
		 * instead of paying that.
		 *
		 * It is a target and not a bound: rings are added whole, so the
		 * neighbourhood overshoots rather than splitting one.
		 */
		int const axisNeighbourhoodTarget = 1024;
		/// 0 not yet asked, 1 available, -1 refused. Asked once per solve.
		int axisDeviceState = 0;
		/// Times a route was available and then declined mid-solve, which is a
		/// different thing from being unavailable and is reported separately.

		/*
		 * WHETHER THE DEVICE CAN EVALUATE THIS PROBLEM'S FIELDS AT ALL.
		 *
		 * Asked once and remembered, because every refusal is a property of
		 * the discretisation rather than of an iterate. The refusals that
		 * belong to ONE constraint -- the conductor split, the envelope row --
		 * stay with that constraint; what is here is what both need.
		 */
		/*
		 * AND WHETHER TAKING IT WOULD SAVE A CROSSING OR CREATE ONE.
		 *
		 * **THIS GATE IS THE WHOLE FINDING OF THE SESSION THAT BUILT THESE
		 * ROUTES, AND IT IS A PREDICATE ABOUT THE DATA RATHER THAN A KEY ABOUT
		 * THE BUILD** -- the only form that can be right both before and after
		 * residency arrives, which is the same shape `columnIsResident()` has
		 * for meq::DeviceRows and for the same reason.
		 *
		 * `H- D+` is the only state in which the device route is the cheaper
		 * one. If the host already holds a live copy, the host route moves
		 * nothing and the device route moves nothing either, so there is
		 * nothing to buy; if the host holds the ONLY live copy, the device
		 * route pays an UPLOAD to avoid a download that would not have
		 * happened.
		 *
		 * **AND WITHOUT IT THESE ROUTES MAKE THE MEASUREMENT WORSE, WHICH WAS
		 * MEASURED RATHER THAN FEARED**. Forced
		 * open on `machine-f-diiid` under `--device cuda`, the axis
		 * constraint's own 12.5 MB duly disappears -- and the **same 12.5 MB
		 * reappears at `refreshXPoint()`**, which had been reading a copy the
		 * axis funnel paid for. Port that one too and it reappears a third
		 * time at `limiterValue()`. The run goes from 3 transfers and 0.888 MB
		 * to 69 and 15.9 MB, with `psi_ax` identical at every step.
		 *
		 * *The iterate was crossing the bus ONCE A STEP and every host leg
		 * after the first rode on it for nothing.* So a leg ported in
		 * isolation does not remove a transfer, it RENAMES one -- and the
		 * count falls only when the LAST host reader of the iterate goes.
		 * That is [M-229](../MEASUREMENTS.md)'s *residency is a property of a
		 * cycle and not of a leg*, demonstrated from the other direction and
		 * three times over. **A per-site table attributes a transfer to
		 * whoever asks first, which is not the same as attributing it to
		 * whoever needs it.**
		 */
		// The gate is GradShafranovSolver::iterateIsResident(), the member, so
		// that every host reader of the iterate -- these two and the ten
		// ResidentIterate.hpp names -- asks one predicate. MEQ_AXIS_DEVICE=force
		// overrides it there, so the kernels can be put on a clock at all; it
		// changes which route runs, not what either computes.

		auto ensureDeviceBasis = [ & ]() -> bool
		{
			if ( axisDeviceState != 0 )
				return axisDeviceState > 0;

			// Refused until proved otherwise, so every `return false` below is
			// also a decision not to ask again this solve.
			axisDeviceState = -1;

			if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
				return false;
			if ( !fluxFes || !potentialFes )
				return false;

			/*
			 * AND THE BUILD IS ATTRIBUTED TO PHASE B RATHER THAN TO THE PHASE
			 * IT HAPPENS IN.
			 *
			 * This runs inside solve(), so without the scope its uploads land
			 * in phase C -- *the one to drive to zero* -- and a reader would
			 * be asked to tell a constant of the discretisation from an
			 * iterate crossing the bus every step. They are opposite findings
			 * and a single total is an average over the two. Phase B running
			 * inside phase C is a fact about MEQ rather than a defect, and the
			 * scope is what makes it counted instead of averaged.
			 */
			PhaseScope const residency( Phase::Upload );
			// A previous solve on this mesh built them, or refused to. Built
			// for another sequence is a mesh changed under the solver, which
			// is refused rather than refilled in place: the host route
			// takes it.
			if ( axisDeviceBasis.state != 0
			     && axisDeviceBasis.sequence != mesh.GetSequence() )
				return false;
			if ( axisDeviceBasis.state == 0 )
			{
				axisDeviceBasis.state = -1;
				axisDeviceBasis.sequence = mesh.GetSequence();
				if ( !axisFluxBasis.build( *fluxFes )
				     || !axisPotentialBasis.build( *potentialFes ) )
					return false;
				if ( !affineTrianglesOf( mesh, axisAffineMaps, coordinates.get() ) )
					return false;

				// The bin grid, borrowed from meq::PointLocator so there is
				// one of them. Its own refusal -- any element that is not a
				// straight triangle -- is the same one affineTrianglesOf() just
				// made, so reaching here means it holds.
				axisBins = std::make_unique<PointLocator>( mesh );
				if ( !axisBins->grid().affine )
					return false;
				axisDeviceBasis.state = 1;
			}
			if ( axisDeviceBasis.state < 0 )
				return false;

			axisDeviceState = 1;
			return true;
		};

		/*
		 * THE ELEMENTS NEAR A POINT, AS A BLOCK OF BINS.
		 *
		 * Rings of bins out from the one containing @a radius, @a z, until
		 * the collection reaches its target. An element's bounding box can
		 * cover several bins, so the list is sorted and uniqued -- and the
		 * SORT is not tidiness: the compaction preserves the order it is
		 * given and `mergeCandidates()` keeps the first of two equals, so a
		 * list in bin order rather than element order is a different
		 * tie-break from the host's.
		 */
		auto axisNeighbourhood = [ & ]( double radius, double z, int target,
		                                std::vector<int> &out ) -> bool
		{
			if ( !axisBins )
				return false;
			PointLocator::BinGrid const grid = axisBins->grid();
			if ( grid.start == nullptr || grid.binsR < 1 || grid.binsZ < 1 )
				return false;

			int centreI = static_cast<int>( ( radius - grid.rMin )/grid.dR );
			int centreJ = static_cast<int>( ( z - grid.zMin )/grid.dZ );
			centreI = centreI < 0 ? 0
			        : ( centreI > grid.binsR - 1 ? grid.binsR - 1 : centreI );
			centreJ = centreJ < 0 ? 0
			        : ( centreJ > grid.binsZ - 1 ? grid.binsZ - 1 : centreJ );

			int const widest = grid.binsR > grid.binsZ ? grid.binsR
			                                           : grid.binsZ;
			out.clear();
			for ( int ring = 0; ring <= widest; ++ring )
			{
				int const i0 = centreI - ring < 0 ? 0 : centreI - ring;
				int const i1 = centreI + ring > grid.binsR - 1
					? grid.binsR - 1 : centreI + ring;
				int const j0 = centreJ - ring < 0 ? 0 : centreJ - ring;
				int const j1 = centreJ + ring > grid.binsZ - 1
					? grid.binsZ - 1 : centreJ + ring;

				for ( int j = j0; j <= j1; ++j )
					for ( int i = i0; i <= i1; ++i )
					{
						// Only the ring's own shell; the interior was added
						// by an earlier pass.
						if ( ring > 0 && i != i0 && i != i1
						     && j != j0 && j != j1 )
							continue;
						int const bin = j*grid.binsR + i;
						for ( int k = grid.start[ bin ];
						      k < grid.start[ bin + 1 ]; ++k )
							out.push_back( grid.element[ k ] );
					}

				if ( static_cast<int>( out.size() ) >= target )
					break;
				if ( i0 == 0 && j0 == 0 && i1 == grid.binsR - 1
				     && j1 == grid.binsZ - 1 )
					break;
			}

			std::sort( out.begin(), out.end() );
			out.erase( std::unique( out.begin(), out.end() ), out.end() );
			return !out.empty();
		};

		/*
		 * THE X-POINT'S THREE QUANTITIES, READ WHERE THE ITERATE ALREADY IS.
		 *
		 * **THIS IS ONE LINE OF ONE TABLE AND IT IS THE LARGEST LINE LEFT.**
		 * With the axis constraint no longer downloading the iterate, the
		 * funnel in refreshXPoint() moves **15 transfers and 12.5 MB** of a
		 * `--device cuda` run of examples/machine-f-diiid.toml -- one 830 KB
		 * download per call, twelve Newton steps and three support sweeps --
		 * to come away with EIGHT DOUBLES. Every other site in the run put
		 * together is smaller.
		 *
		 * **IT IS AN EVALUATION AND NOT A SEARCH, WHICH IS WHY IT IS THE EASY
		 * HALF OF DEVICE-PLAN.md SECTION 3.4.** locateFieldPoint() has already
		 * inverted the element map and it reads no solution vector at all, so
		 * `element` and `reference` are in hand before `state` is touched. One
		 * element, one point, one thread. meq::axisCandidatesOnDevice() is the
		 * hard sibling and it is what the basis was built for.
		 *
		 * **A CONDUCTOR SPLIT IS NOT A REFUSAL HERE, WHERE IT IS ONE FOR THE
		 * AXIS.** The q_c terms are closed forms evaluated at host doubles and
		 * ADDED to these three quantities afterwards; they read no state. The
		 * axis route refuses the split because the split field is what it
		 * ROOTS and what its stopping scale is measured against. Two
		 * constraints, one mechanism, different answers -- said rather than
		 * left to be inferred from one route's gate.
		 *
		 * THE ELEMENT'S affine FLAG IS CHECKED ON THE DEVICE AND NOT HERE.
		 * affineTrianglesOf() returning true already says every element is
		 * affine, and `axisAffineMaps[ element ]` would be a raw
		 * mfem::Array::operator[] on a device-valid array -- M-187's shape --
		 * dragging the whole map table over to save eight doubles.
		 */
		auto xPointFieldFromDevice =
			[ & ]( mfem::Vector const &state, int element,
			       mfem::IntegrationPoint const &reference ) -> bool
		{
			if ( !iterateIsResident( state ) || !ensureDeviceBasis() )
			{
				++axisDeviceDeclined;
				return false;
			}

			XPointFieldInputs inputs{};
			inputs.flux = axisFluxBasis.view();
			inputs.potential = axisPotentialBasis.view();
			inputs.maps = axisAffineMaps.Read();
			inputs.state = countedDeviceRead( state, __LINE__ );
			inputs.element = element;
			inputs.xi = static_cast<mfem::real_t>( reference.x );
			inputs.eta = static_cast<mfem::real_t>( reference.y );
			inputs.fluxScalarDofs = fluxFes->GetNDofs();
			inputs.potentialOffset = blockOffsets[ 1 ];

			XPointFieldValues got{};
			if ( !xPointFieldOnDevice( inputs, got ) )
			{
				++axisDeviceDeclined;
				return false;
			}

			xFlux[ 0 ] = got.flux[ 0 ];
			xFlux[ 1 ] = got.flux[ 1 ];
			for ( int i = 0; i < 2; ++i )
				for ( int j = 0; j < 2; ++j )
					xFluxJacobian[ i ][ j ] = got.fluxJacobian[ 2*i + j ];
			xPotentialGradient[ 0 ] = got.potentialGradient[ 0 ];
			xPotentialGradient[ 1 ] = got.potentialGradient[ 1 ];
			++axisDeviceTaken;
			return true;
		};

		/*
		 * THE X-POINT'S ELEMENT AND EVERYTHING READ ON IT, AT @a state.
		 *
		 * It runs at every iterate and then stays FROZEN through the
		 * elimination, for refreshLimiterContact()'s reason: the border rows are
		 * dG/dx AT the iterate, and re-locating inside the elimination would
		 * contract each backsolved direction against a different row.
		 *
		 * **IT THROWS RATHER THAN RETURNING, AND THE LINE SEARCH IS WHAT CATCHES
		 * IT.** An X-point that has left the mesh is a step that left the
		 * problem, which is the same event as a psi_ax through zero and is
		 * handled in the same place -- the trial loop's catch, which rejects the
		 * damping and halves it. Outside the loop it is a genuine failure: the
		 * INITIAL point was not in the mesh, and no damping fixes that.
		 */
		auto refreshXPoint = [ & ]( mfem::Vector const &state )
		{
			LegTimer const timer( profile.constraintSeconds,
			                      profile.constraintCpuSeconds,
			                      profile.constraintCalls );
			LegTimer const slice( profile.xPointSeconds, profile.xPointCpuSeconds, profile.xPointCalls );
			if ( !xPointIsUnknown )
				return;

			int element = -1;
			mfem::IntegrationPoint reference;
			if ( !locateFieldPoint( xR, xZ, xElement, element, reference ) )
			{
				std::ostringstream message;
				message << "meq::GradShafranovSolver::solve: the X-point unknown "
				           "reached ( " << xR << ", " << xZ << " ), which is "
				           "outside the mesh. XP-3 follows ONE saddle from the "
				           "point setXPointBoundary() was given; a step that "
				           "leaves the domain means the iteration is not "
				           "following it any more.";
				throw std::runtime_error( message.str() );
			}

			xElement = element;
			xReference = reference;

			mfem::Mesh &mesh = *potentialFes->GetMesh();
			thread_local mfem::IsoparametricTransformation scratch;
			mesh.GetElementTransformation( element, &scratch );
			scratch.SetIntPoint( &reference );

			// THE psi_bnd ROW, INTO THE LIMITER'S OWN VARIABLES. Same row, same
			// contraction, a different way of choosing the point.
			mfem::FiniteElement const *potentialFe = potentialFes->GetFE( element );
			limiterShape.SetSize( potentialFe->GetDof() );
			potentialFe->CalcShape( reference, limiterShape );
			potentialFes->GetElementDofs( element, limiterDofs );
			limiterElement = element;

			mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
			xFluxShape.SetSize( fluxFe->GetDof() );
			fluxFe->CalcShape( reference, xFluxShape );
			// PER COMPONENT THROUGH DofsToVDofs RATHER THAN BY SLICING
			// GetElementVDofs, which would bake this space's byNODES ordering
			// into arithmetic that has no reason to know it.
			fluxFes->GetElementDofs( element, xFluxDofsR );
			xFluxDofsZ = xFluxDofsR;
			fluxFes->DofsToVDofs( 0, xFluxDofsR );
			fluxFes->DofsToVDofs( 1, xFluxDofsZ );

			/*
			 * q AND ITS GRADIENT, THROUGH GridFunction RATHER THAN BY HAND.
			 *
			 * Only this element's dofs are read, so only they are written --
			 * the fields are two full-length vectors and copying them per
			 * iterate would be the most expensive thing on this path by a wide
			 * margin.
			 *
			 * AND THE SIGN: DarcyForm's flux block holds -q, which is the trap
			 * CriticalPoints.hpp records as the one to watch. It is undone here,
			 * so `xFlux` and `xFluxJacobian` are q's, and the border rows carry
			 * the negation back explicitly where they are built.
			 */
			/*
			 * THE HOST HAS TO OWN ALL THREE VECTORS BEFORE A SINGLE operator()
			 * TOUCHES THEM, AND UNDER A DEVICE IT DOES NOT.
			 *
			 * mfem::Vector::operator() is a RAW accessor: it neither syncs nor
			 * invalidates. `state` is the iterate a device-side trace solve has
			 * just written, so its host copy is stale and -- under
			 * mfem::Device( "debug" ), which mprotects the host page -- reading
			 * it is a named fault rather than a wrong number. Measured on the
			 * DIII-D machine case: SIGSEGV in this lambda on the first support
			 * sweep, with AssemblyMode serial, threaded and batched alike, so
			 * it is the access and not the assembly.
			 *
			 * READ for the iterate and READ-WRITE for the two fields, which is
			 * the distinction that matters: only this element's dofs are
			 * written here and the rest of each field has to survive, so
			 * HostWrite() -- whose contents are undefined -- would quietly lose
			 * every other element's.
			 *
			 * AND IT IS DONE IN THE CONSUMER RATHER THAN AT THE PRODUCER, for
			 * the reason rowDot() below gives: this lambda is a funnel that
			 * every path into the X-point border goes through -- the Jacobian,
			 * each line-search trial, and the fallback step -- so a sync here
			 * cannot be outgrown by a new caller, where a list of producers can.
			 */
			/*
			 * AND THE OTHER WAY THROUGH A FUNNEL IS NOT TO BRING THE DATA OVER
			 * AT ALL. A REFUSAL IS ALWAYS THE HOST PATH BELOW, VERBATIM.
			 *
			 * meq::makeSourceView()'s contract, taken for its reason: there is
			 * no approximate mode worth having in a border row. The two arms
			 * share no state -- the device arm never writes xFluxField or
			 * xPotentialField and the host arm never reads anything the device
			 * arm wrote -- so a route that is available on one call and
			 * declines on the next is safe rather than merely untested.
			 *
			 * THE TWO ARE NOT BIT-IDENTICAL AND THIS IS WHERE THAT IS PAID.
			 * meq::DeviceBasis evaluates the same polynomial through a change
			 * of basis, so it agrees with CalcShape() to round-off and not to
			 * the bit. What that costs the ANSWER is bounded rather than hoped
			 * for: x_X is a SIMPLE root of q_h -- the Jacobian is
			 * non-degenerate at a saddle by construction, and it is the very
			 * matrix this lambda fills -- so a perturbation at eps moves the
			 * located point at eps/| J | rather than at sqrt( eps ), and
			 * psi_bnd = psi_h( x_X ) follows at eps. What establishes it is
			 * not this comment: it is tests/convergence/DeviceParity.cpp,
			 * where the X-point is compared to six decimals and psi_bnd to
			 * seven figures.
			 */
			if ( !xPointFieldFromDevice( state, element, reference ) )
			{
				countedHostRead( state, __LINE__ );
				countedHostReadWrite( xFluxField, __LINE__ );
				countedHostReadWrite( xPotentialField, __LINE__ );

				for ( int i = 0; i < xFluxDofsR.Size(); ++i )
					xFluxField( xFluxDofsR[ i ] ) = -state( xFluxDofsR[ i ] );
				for ( int i = 0; i < xFluxDofsZ.Size(); ++i )
					xFluxField( xFluxDofsZ[ i ] ) = -state( xFluxDofsZ[ i ] );
				for ( int i = 0; i < limiterDofs.Size(); ++i )
					xPotentialField( limiterDofs[ i ] ) =
						state( blockOffsets[ 1 ] + limiterDofs[ i ] );

				mfem::Vector value( 2 );
				xFluxField.GetVectorValue( element, reference, value );
				xFlux[ 0 ] = value( 0 );
				xFlux[ 1 ] = value( 1 );

				mfem::DenseMatrix gradient( 2, 2 );
				xFluxField.GetVectorGradient( scratch, gradient );
				for ( int i = 0; i < 2; ++i )
					for ( int j = 0; j < 2; ++j )
						xFluxJacobian[ i ][ j ] = gradient( i, j );

				mfem::Vector potentialGradient( 2 );
				xPotentialField.GetGradient( scratch, potentialGradient );
				xPotentialGradient[ 0 ] = potentialGradient( 0 );
				xPotentialGradient[ 1 ] = potentialGradient( 1 );
			}

			/*
			 * AND THE X-POINT IS A NULL OF THE TOTAL FIELD, NOT OF THE
			 * REMAINDER. CS-4, and this border was MISSING from its list.
			 *
			 * The three quantities above are psi_p's and q_p's. Under the
			 * split XP-3's rows then read `q_p( x_X ) = 0` and
			 * `psi_bnd = psi_p( x_X )`, which is a null of the wrong field:
			 * the physical X-point is where `q_p + q_c` vanishes and there is
			 * no reason for `q_p` alone to vanish anywhere near it.
			 *
			 * **AND IT DOES NOT PRESENT AS A WRONG ANSWER, WHICH IS WHY IT
			 * SURVIVED CS-3 AND CS-4 BOTH.** M-143's acceptance is a
			 * conductor inside Gamma with NO PLASMA, where there is no X-point
			 * to find, and M-144's is a FIXED-boundary box, which has no
			 * X-point border at all. The first case with both -- a real
			 * machine, free boundary, conductors subtracted -- reports
			 * *"the bordered Jacobian is singular in ( psi_ax, psi_bnd, a )"*
			 * ON A RUN STARTED AT THE CONVERGED MESHED ANSWER, which is what
			 * says a border rather than a hard problem.
			 *
			 * THE RESIDUAL IS EXACT AND THE JACOBIAN IS DIFFERENCED, and the
			 * asymmetry is meq::ConductorField's rather than a shortcut: it
			 * offers psi, grad psi and q in closed form and no second
			 * derivative, so `grad q_c` has nothing exact to come from. A
			 * differenced Jacobian costs Newton its last digit of the rate
			 * and cannot move the answer, which is the trade this solver
			 * already takes for the psi_bnd column.
			 *
			 * NOT REACHED WITHOUT A SPLIT -- conductorFieldSet is null and
			 * every existing path is bit-identical.
			 */
			if ( conductorFieldSet && xR > 0.0 )
			{
				double qR = 0.0;
				double qZ = 0.0;
				conductorFieldSet->flux( xR, xZ, qR, qZ );
				xFlux[ 0 ] += qR;
				xFlux[ 1 ] += qZ;

				double gradR = 0.0;
				double gradZ = 0.0;
				conductorFieldSet->gradPsi( xR, xZ, gradR, gradZ );
				xPotentialGradient[ 0 ] += gradR;
				xPotentialGradient[ 1 ] += gradZ;

				// THE STEP IS RELATIVE TO THE X-POINT'S OWN RADIUS, which is
				// the only length this expression has: psi_c varies on the
				// scale of the conductors' distance, and the X-point of a
				// machine is metres from them. A central difference at 1e-6
				// of that leaves about ten digits in the derivative, where
				// the row it fills is one Newton needs to a few.
				// SCALED TO real_t's EPSILON, for the reason
				// normalisationDifferenceStep() gives at length: "about ten digits
				// in the derivative" is a statement about DOUBLE, and single has
				// about seven in total, so 1e-6 there leaves none.
#ifdef MFEM_USE_SINGLE
				constexpr double relativeStep = 5.0e-3;
#else
				constexpr double relativeStep = 1.0e-6;
#endif
				double const step = relativeStep*std::max( 1.0, std::abs( xR ) );
				if ( xR - step > 0.0 )
				{
					double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
					conductorFieldSet->flux( xR + step, xZ, aR, aZ );
					conductorFieldSet->flux( xR - step, xZ, bR, bZ );
					xFluxJacobian[ 0 ][ 0 ] += ( aR - bR )/( 2.0*step );
					xFluxJacobian[ 1 ][ 0 ] += ( aZ - bZ )/( 2.0*step );

					conductorFieldSet->flux( xR, xZ + step, aR, aZ );
					conductorFieldSet->flux( xR, xZ - step, bR, bZ );
					xFluxJacobian[ 0 ][ 1 ] += ( aR - bR )/( 2.0*step );
					xFluxJacobian[ 1 ][ 1 ] += ( aZ - bZ )/( 2.0*step );
				}
			}

			// FROZEN AT THE FIRST REFRESH, for the reason `gamma` is frozen at
			// the first iterate: it is a unit conversion inside the norm the
			// line search compares against, so recomputing it per trial would
			// compare two states through two different yardsticks -- and past
			// that, would put its own variation into the printed convergence
			// history and manufacture an order. It moves by the ratio of two
			// neighbouring elements' sizes at worst, so nothing is lost.
			if ( !xScaleFrozen )
			{
				xScale = xPointMeritWeightValue
				         *std::abs( xR )*mesh.GetElementSize( element );
				if ( !( xScale > 0.0 ) || !std::isfinite( xScale ) )
					xScale = 1.0;
				xScaleFrozen = true;
			}
		};

		// psi_ax is border 0 always; psi_bnd, XP-3's two X-point coordinates and
		// the current scale take the next slots when they are unknowns, and the
		// exterior modes follow them all.
		/*
		 * WHICH ROW, AND WHETHER IT IS A NaN OR A DEGENERACY -- because
		 * "singular in ( psi_ax, psi_bnd, a )" names the block and not the
		 * fault, and the two have completely different causes.
		 *
		 * A NON-FINITE ENTRY is a bug upstream of the solve: something
		 * evaluated a field where it has no value. Under
		 * `[conductors] Model` that is nearly always a conductor field asked
		 * for `q_c` on the axis, where meq::ConductorField::flux() is NaN by
		 * contract.
		 *
		 * A FINITE BUT DEGENERATE matrix is the thing setBorderRegularisation()
		 * exists for, and the row norms say which constraint collapsed --
		 * CLAUDE_FB.md's classification of an exit 2 predicts the X-point rows
		 * and the psi_bnd row falling onto each other, and this is what would
		 * show it.
		 *
		 * Built only on the failing path, so it costs a converging run
		 * nothing.
		 */
		auto borderDiagnosis = [ & ]( mfem::DenseMatrix const &dense,
		                              mfem::Vector const &right,
		                              int n ) -> std::string
		{
			std::ostringstream out;
			out << "     the " << n << " x " << n << " dense corner, row by row"
			       " ( 0 is psi_ax, then psi_bnd, the X-point pair, the plasma"
			       " current, then the exterior modes, whichever of those this"
			       " run has ):\n";
			bool anyNonFinite = false;
			for ( int i = 0; i < n; ++i )
			{
				double squared = 0.0;
				bool rowNonFinite = !std::isfinite( right( i ) );
				for ( int j = 0; j < n; ++j )
				{
					double const entry = dense( i, j );
					if ( !std::isfinite( entry ) )
						rowNonFinite = true;
					else
						squared += entry*entry;
				}
				anyNonFinite = anyNonFinite || rowNonFinite;
				out << "       row " << i << "  |row| "
				    << std::scientific << std::setprecision( 3 )
				    << std::sqrt( squared ) << "  rhs " << right( i );
				if ( rowNonFinite )
					out << "   <== NOT FINITE";
				out << "\n";
			}
			out << ( anyNonFinite
			         ? "     A NON-FINITE ENTRY IS NOT A DEGENERACY and no"
			           " regularisation will help: some field was evaluated"
			           " where it has no value.\n"
			         : "     Every entry is finite, so this is a genuine"
			           " degeneracy -- setBorderRegularisation() is the"
			           " lever.\n" );

			/*
			 * **AND A ROW THAT IS EXACTLY ZERO IS NOT A DEGENERACY EITHER, IT
			 * IS A CONSTRAINT THAT HAS NOTHING TO DIFFERENTIATE.** The plasma
			 * current's border row is a central difference of
			 * assemblePlasmaCurrent(), so it comes out identically zero when
			 * the integral does not move -- and the commonest reason for that
			 * is an EMPTY support, which is what an inverted or collapsed
			 * ( supportAxis, supportBoundary ) pair produces. M-165 measured
			 * exactly that, a span of -1.63e-05 where the true one is
			 * +4.76e-02, and the run CONVERGED to a wall-hugging annulus
			 * rather than failing. Regularisation cannot help a zero row and
			 * the message must not send a reader to that lever.
			 */
			/*
			 * THE SIGN OF THE SPAN SAYS NOTHING ABOUT EMPTINESS, so the
			 * support is COUNTED rather than inferred from it. A negative span
			 * is a mirror's normal state -- the inner label is the smaller flux
			 * -- and on a tokamak it makes the one-sided support the region
			 * OUTSIDE the last surface, M-165's wall-hugging annulus, which is
			 * the wrong plasma and not an empty one. What is degenerate from
			 * the labels alone is a ZERO span, where Psi is undefined; an
			 * EMPTY support is a property of the iterate, and
			 * plasmaSupportNodes() asks it of the source's own insidePlasma().
			 */
			if ( normalisedSource )
			{
				double const supportSpan = normalisedSource->supportAxis()
				                           - normalisedSource->supportBoundary();
				out << "     the support edge is ( axis "
				    << normalisedSource->supportAxis() << ", boundary "
				    << normalisedSource->supportBoundary() << " ), span "
				    << supportSpan;
				if ( !( supportSpan != 0.0 ) || !std::isfinite( supportSpan ) )
					out << "   <== ZERO OR NOT FINITE: Psi is undefined, so"
					       " every integral over the support is meaningless."
					       " This is not a degeneracy and"
					       " setBorderRegularisation() will not help it";
				else if ( supportSpan < 0.0 )
					out << "   ( negative: the axis label is the smaller flux,"
					       " a mirror's sense; on a tokamak the one-sided"
					       " support is then the region outside the boundary"
					       " surface )";
				out << "\n";

				if ( normalisedSource->plasmaSupport()
				     && supportSpan != 0.0 && std::isfinite( supportSpan ) )
				{
					PlasmaSupportNodes const counted = plasmaSupportNodes();
					out << "     the support holds " << counted.inside << " of "
					    << counted.total << " potential nodes at this iterate";
					if ( counted.inside == 0 )
						out << "   <== EMPTY: every integral over it is zero."
						       " This is not a degeneracy and"
						       " setBorderRegularisation() will not help it";
					out << "\n";
				}
			}
			return out.str();
		};

		int const boundaryIndex = 1;
		int const xPointIndex = xPointIsUnknown ? 2 : -1;
		int const currentIndex = ( boundaryFluxIsUnknown ? 2 : 1 )
		                         + ( xPointIsUnknown ? 2 : 0 );
		int const nBorders = 1 + ( boundaryFluxIsUnknown ? 1 : 0 )
		                     + ( xPointIsUnknown ? 2 : 0 )
		                     + ( currentIsUnknown ? 1 : 0 );
		(void)boundaryIndex;

		/// Whether border `i` is one of XP-3's two, and which component.
		auto isXPointRow = [ & ]( int i )
		{
			return xPointIsUnknown && i >= xPointIndex && i < xPointIndex + 2;
		};

		// The scale starts where it was left, so a re-solve continues rather
		// than restarting, and the source is told before any residual is taken
		// -- or where setPlasmaCurrentScaleInitial() put it, once. NOT from the
		// source: telling it here is what makes this the one place the scale
		// is decided, and a fresh solver reading a scale somebody else left
		// on a shared source would start the retry rung from a failed
		// attempt's last trial.
		double sL = currentIsUnknown ? ( currentScaleInitialGiven ? currentScaleInitialValue
		                                                          : currentScaleValue )
		                             : 1.0;
		currentScaleInitialGiven = false;
		if ( normalisedSource && currentIsUnknown )
			normalisedSource->setCurrentScale( sL );

		auto fieldResidual = [ & ]( mfem::Vector const &state, double normalisation,
		                            mfem::Vector &out )
		{
			if ( normalisedSource )
				normalisedSource->setNormalisation( normalisation, sB );
			{
				// XP-1, and AFTER the normalisation is set: the fill's candidate
				// test is on Psi, so a mask built before setNormalisation()
				// would be the previous iterate's plasma. The gradient below
				// refreshes at the same state for the same reason
				// ComponentRefreshed does it in one place -- a Jacobian taken
				// against a different support is not the residual's derivative.
				//
				// THE TWO LEGS ARE SPLIT HERE, which is why the bordered path
				// times inside this lambda rather than wrapping an operator as
				// the plain Newton path does: this loop is hand rolled and there
				// is no mfem::Operator chain to decorate. Timing it here also
				// catches the residual evaluations the BORDER costs -- the
				// finite-difference column in psi_ax and the limiter column --
				// which is exactly the thing a per-step share of the bordered
				// path is being asked about.
				// setPlasmaSupportFrozen() suppresses solve()'s own refreshes
				// and leaves the public one alone, so the caller's outer loop
				// still moves the support between solves. The leg is not
				// charged when nothing ran, which is what makes a frozen run's
				// profile honest rather than a zero with calls against it.
				if ( !plasmaSupportFrozenValue )
				{
					double const tc = profileNow();
					double const cc = profileCpuNow();
					refreshPlasmaComponent( state );
					profile.componentSeconds += profileNow() - tc;
					profile.componentCpuSeconds += profileCpuNow() - cc;
					++profile.componentCalls;
				}

				double const tr = profileNow();
				double const cr = profileCpuNow();
				if ( stageChecksumWanted() )
					stageChecksum( "border.residualIn", state );
				npc->Mult( state, out );
				if ( stageChecksumWanted() )
					stageChecksum( "border.residual", out );
				profile.residualSeconds += profileNow() - tr;
				profile.residualCpuSeconds += profileCpuNow() - cr;
				++profile.residualCalls;
			}
		};

		/*
		 * max psi_h, AND WHERE IT IS ATTAINED.
		 *
		 * This is a READ rather than a recovery: the potential block of the
		 * unknown holds every nodal value, so the peak is one scan and the index
		 * it is attained at is the whole of the border row.
		 *
		 * The normalisation is set even though the read does not need it, so that
		 * a psi_ax the source refuses still throws from here, which is what the
		 * line search below is catching.
		 */
		/*
		 * AxisConstraint::LocatedAxis's SCRATCH AND ITS WARM START.
		 *
		 * The constraint point is a zero of q_h, so it has to be FOUND once per
		 * Jacobian. Seeded from the previous accepted iterate's axis it is a
		 * handful of Newton steps in one element; from cold it is a sweep. The
		 * warm start is what keeps the cost small AND keeps the iteration
		 * following ONE axis rather than re-running a competition between every
		 * O-point in the field at every step -- which is the stability objection
		 * to this constraint, and the answer to it.
		 *
		 * Hoisted out of the loop because both are O( dofs ) allocations and the
		 * loop runs them per Jacobian.
		 */
		/*
		 * NPC ONLY, AND REFUSED RATHER THAN DOWNGRADED. Under the condensation
		 * psi is a function of the trace through every element's source, so the
		 * row would have to be DIFFERENCED against 3( k + 1 ) trace dofs with a
		 * root find inside each difference -- and the trap this file already
		 * records for a differenced border applies twice over there, since a
		 * local solve that ran out of iterations makes the difference meaningless.
		 * Silently falling back to the nodal maximum would change which
		 * equilibrium is reported without saying so, which is the one thing this
		 * solver refuses to do.
		 */
		mfem::GridFunction axisFlux( fluxFes.get() );
		mfem::GridFunction axisPotential( potentialFes.get() );
		/*
		 * THE CONTINUOUS PAIR THE AXIS IS A ROOT OF, AND THE SEARCH'S COPY OF
		 * IT. `axisContinuous` is ( psi~_h, q~_h ) of the iterate
		 * (meq::StateInterpolant); `axisSearch` is the unknown's flux and
		 * potential blocks with -q~_h copied element-wise into the first, so
		 * both search routes read it exactly as they read an iterate.
		 * CLAUDE_HDGGS.md, *The located axis on the continuous pair*.
		 */
		mfem::Vector axisContinuous;
		mfem::Vector axisSearch;
		/*
		 * SEEDED FROM THE LAST SOLVE'S AXIS, NOT FROM NOTHING.
		 *
		 * These were locals initialised to "no axis yet", so the FIRST axis
		 * location of every solve took CriticalPointFinder::sweep(), which
		 * roots every element of the mesh. The warm route -- tryFindAxisFrom(),
		 * bounded by a ring count rather than by the mesh -- was reached only
		 * from the second evaluation onwards, and then thrown away at the
		 * closing brace.
		 *
		 * THAT COST A FULL SWEEP PER SOLVE AND THERE IS MORE THAN ONE SOLVE.
		 * `[solver] PlasmaSupportSweeps` re-decides the plasma support between
		 * solves and calls solve() again on the SAME solver, so the diverted
		 * machine pays it three times over a run for an axis that moves by
		 * about a millimetre between sweeps. Measured on the DIII-D case:
		 * 100 ms for a sweep against 2.5 ms for a seeded search, a factor of
		 * 40, and 20.9% of a threaded Newton step went on two sweeps.
		 *
		 * `axisLocatedValue` and its two coordinates are already members and
		 * already mean "where the last solve put the axis" -- they are what
		 * axisR() and axisZ() report. Reading them here is the whole fix.
		 *
		 * IT IS A SEED AND NOT AN ANSWER, which is what makes it safe: a stale
		 * one costs a failed ring search and falls through to the sweep below,
		 * and the conductor filter is applied to the point ADOPTED rather than
		 * to the way it was reached. setSource() clears it, because a new
		 * source is a new problem and a seeded search FOLLOWS the extremum it
		 * starts from -- the continuation that is wanted between sweeps of one
		 * equilibrium is exactly wrong between two different ones.
		 */
		double previousAxisR = axisLocatedValue ? axisRValue : 0.0;
		double previousAxisZ = axisLocatedValue ? axisZValue : 0.0;
		bool havePreviousAxis = axisLocatedValue;

		/*
		 * THE X-POINT ELEMENT'S SPLIT FOR THE CUT RULE (EDGE-NEWTON-PLAN.md
		 * section 1.6), at the X-point refreshXPoint() just located: the line
		 * through x_X along the negative-curvature eigenvector of s psi's
		 * Hessian, read from grad q_h( x_X ) = H/R, its normal pointing at the
		 * located axis. In the reference coordinates, the normal is J^T e_1.
		 * Nothing without the cut rule and XP-3. TODO(CE-6): host only.
		 */
		xPointSplitValue = XPointSplit{};
		auto refreshXPointSplit = [ & ]()
		{
			if ( !xPointIsUnknown || sourceIntegrator == nullptr || !sourceIntegrator->cutRuleApplies()
			     || xElement < 0 )
			{
				xPointSplitValue.element = -1;
				return;
			}
			double const sign = normalisedSource->supportAxis() - normalisedSource->supportBoundary() > 0.0 ? 1.0 : -1.0;
			double const h00 = sign*xR*xFluxJacobian[ 0 ][ 0 ];
			double const h11 = sign*xR*xFluxJacobian[ 1 ][ 1 ];
			double const h01 = sign*0.5*xR*( xFluxJacobian[ 0 ][ 1 ] + xFluxJacobian[ 1 ][ 0 ] );
			// The larger eigenvalue's eigenvector: the positive curvature, along
			// which the two sectors of { Psi > 0 } lie.
			double const mean = 0.5*( h00 + h11 );
			double const radius = std::hypot( 0.5*( h00 - h11 ), h01 );
			double const lambda = mean + radius;
			double e0 = h01;
			double e1 = lambda - h00;
			if ( std::hypot( e0, e1 ) < 1.0e-300 )
			{
				e0 = lambda - h11;
				e1 = h01;
			}
			if ( std::hypot( e0, e1 ) < 1.0e-300 )
			{
				e0 = 1.0;
				e1 = 0.0;
			}
			double const towardsAxisR = previousAxisR - xR;
			double const towardsAxisZ = previousAxisZ - xZ;
			if ( havePreviousAxis && e0*towardsAxisR + e1*towardsAxisZ < 0.0 )
			{
				e0 = -e0;
				e1 = -e1;
			}
			mfem::Mesh &mesh = *potentialFes->GetMesh();
			mfem::IsoparametricTransformation map;
			mesh.GetElementTransformation( xElement, &map );
			map.SetIntPoint( &xReference );
			mfem::DenseMatrix const &jacobian = map.Jacobian();
			xPointSplitValue.element = xElement;
			xPointSplitValue.x = xReference.x;
			xPointSplitValue.y = xReference.y;
			xPointSplitValue.normalX = jacobian( 0, 0 )*e0 + jacobian( 1, 0 )*e1;
			xPointSplitValue.normalY = jacobian( 0, 1 )*e0 + jacobian( 1, 1 )*e1;
			xPointSplitValue.levels = xPointSplitLevels( xElement );
		};

		// Where the constraint was last evaluated, for the border row: the
		// element and the shape functions there. Filled by peakAt().
		int constraintElement = -1;
		bool constraintLocated = false;
		/*
		 * THE ROW'S VALUE HALF, -dpsi~_h( x* )/du pulled back onto the unknown
		 * (StateInterpolant::pullBack()): the axis element's and its vertex
		 * neighbours' potential dofs and the trace dofs of its edges. Indices
		 * are into the UNKNOWN, already shifted.
		 */
		mfem::Array<int> constraintValueDofs;
		mfem::Vector constraintValueRow;

		/*
		 * THE ENVELOPE TERM'S HALF OF THE SAME ROW, on the axis element's FLUX
		 * dofs. Indices are into the UNKNOWN and the values are the row's, both
		 * filled by locateAxisPoint() beside constraintShape so that the two
		 * halves cannot be assembled from different iterates. Empty whenever
		 * grad q_h is too near singular to invert, which is the degenerate axis
		 * and is the one state this correction has nothing to say about.
		 */
		mfem::Array<int> constraintFluxDofs;
		mfem::Vector constraintFluxRow;
		// AxisRow::Adaptive's switch: set once this solve takes a full step.
		/*
		 * ON THE CONTINUOUS PAIR THE ENVELOPE HALF IS ENGAGED FROM THE FIRST
		 * LOCATED STEP, whatever AxisRow says: grad psi~_h at a root of q~_h is
		 * not small -- the half reads 7% of the row on InnerSolveStall's box,
		 * against 0.03 to 0.16% for psi_h at a root of q_h -- and a row without
		 * it is that far from its constraint's derivative (M-417).
		 */
		bool envelopeEngaged = axisRowChoice == AxisRow::WithEnvelope || continuousAxisChoice;

		/*
		 * THE CONSTRAINT POINT: psi_h THERE, AND WHAT THE BORDER ROW NEEDS.
		 *
		 * Under AxisConstraint::NodalMaximum this is the largest nodal value and
		 * `dof` is the whole of the row. Under LocatedAxis it is psi_h at the
		 * magnetic axis and the row is the shape functions of the axis element,
		 * which are computed here rather than recovered later -- the reference
		 * coordinates are the root finder's own and re-deriving them by
		 * TransformBack would be inviting the clamped-inverse-map failure this
		 * tree records.
		 *
		 * A FALLBACK RATHER THAN A THROW WHEN NO O-POINT IS REACHED. That is the
		 * wall-hugging annulus branch, where psi rises monotonically to the
		 * boundary and there IS no closed surface to be an axis of. Refusing to
		 * iterate would make the solver unable to reach a state it may have to
		 * pass through; falling back to the nodal maximum keeps the constraint
		 * well defined and axisWasLocated() records that it happened.
		 */
		/*
		 * THE SCORE SELECTION, ONE IMPLEMENTATION FOR BOTH ROUTES.
		 *
		 * The host route reaches this with meq::CriticalPointFinder::sweep()'s
		 * candidates and the device route with meq::axisCandidatesOnDevice()'s;
		 * what is chosen from them must not depend on which. A second copy of a
		 * selection rule kept in step by hand is the defect
		 * meq::limiterPolygonMaximum() and meq::extensionFdStep() both turned
		 * out to be -- and this rule in particular decides WHICH EQUILIBRIUM is
		 * reported, which is the class of divergence CLAUDE.md's *two readings
		 * of one constraint under the same words* records costing a whole
		 * wall-hugging annulus.
		 *
		 * TWO PASSES, AND THE SECOND ONE IS NOT A SOFTENING OF THE FIRST -- IT
		 * IS WHAT KEEPS THE FILTER FROM CHANGING ANSWERS ON ITERATES THAT ARE
		 * NOT YET EQUILIBRIA.
		 *
		 * Pass 0 drops the conductors. Pass 1 runs only if that left NOTHING of
		 * the wanted sense anywhere on the mesh, and repeats the competition
		 * over the whole field.
		 *
		 * The case that forces it is an inverted span. `wanted` follows the
		 * ITERATE's span, so while psi_ax sits below psi_bnd the search is for
		 * a MINIMUM -- and on a machine whose coils carry current opposite to
		 * the plasma's, the only minima in the field are the conductors' own
		 * O-points. Filtering them then leaves the competition empty, this
		 * returns false, and the solve loses the located-axis constraint
		 * mid-iteration.
		 *
		 * MEASURED ON examples/limited-tokamak.toml, WHERE THAT COSTS THE
		 * ANSWER: the second pass fires on 3 of the 7 cold sweeps a run makes,
		 * and with it the run is 12 Newton steps to psi_ax = 9.484400e-02,
		 * digit for digit what the same solve gives with no filter at all and
		 * 1.3e-04 from freegs4e. Without it the same case takes 27 steps to
		 * 9.778179e-02 -- 3.1% out, a hundred times the gap DriverAcceptance
		 * pins.
		 *
		 * So the rule is: a conductor's O-point is not a magnetic axis and is
		 * not chosen while anything else is available; on an iterate that
		 * offers nothing else, following it is better than following nothing,
		 * and the equilibrium the iteration is converging to gets the filter as
		 * soon as it has an extremum of its own.
		 */
		auto pickByScore = [ & ]( std::vector< CriticalPoint > const &all,
		                          CriticalPointType wanted, double span,
		                          CoilSet const *conductorSet,
		                          CriticalPoint &best ) -> bool
		{
			bool found = false;
			/*
			 * ON THE CONTINUOUS PAIR A ROOT OUTSIDE ITS OWN ELEMENT IS A ROOT OF
			 * THAT ELEMENT'S EXTENSION, NOT OF q~_h: the field's own root has a
			 * clean candidate in the element holding it. So clean candidates
			 * are taken first, which keeps a sweep from scoring an extension's
			 * twin above the root -- measured on rotating-normalised, whose
			 * axis is 6e-7 off the face z = 0, it cost a restart at its own
			 * answer two Newton steps. On q_h the overshoot allowance is the
			 * DG jump's and the rule is unchanged.
			 */
			for ( int pass = 0; !found && pass < ( continuousAxisChoice ? 4 : 2 ); ++pass )
			{
				bool const dropConductors =
					( continuousAxisChoice ? pass < 2 : pass == 0 ) && conductorSet != nullptr;
				bool const cleanOnly = continuousAxisChoice && pass % 2 == 0;
				double bestScore = 0.0;
				for ( std::size_t i = 0; i < all.size(); ++i )
				{
					if ( all[ i ].type != wanted )
						continue;
					if ( cleanOnly && !( all[ i ].overshoot <= 0.0 ) )
						continue;

					if ( dropConductors
					     && conductorSet->indexContaining( all[ i ].radius,
					                                       all[ i ].z ) >= 0 )
						continue;

					double const score = span >= 0.0 ? all[ i ].psi
					                                 : -all[ i ].psi;
					if ( !found || score > bestScore )
					{
						found = true;
						bestScore = score;
						best = all[ i ];
					}
				}
			}
			return found;
		};

		/*
		 * WHETHER THE ROOT FINDING CAN RUN WHERE THE DATA IS -- AND IF SO,
		 * RUNNING IT.
		 *
		 * Every refusal below is a case meq::CriticalPointFinder handles and
		 * this route does not, and each one falls back to it rather than
		 * approximating. That is meq::makeSourceView()'s contract and it is
		 * taken for its reason: there is no approximate mode worth having in a
		 * constraint functional.
		 */
		auto axisDeviceRoute = [ & ]( mfem::Vector const &state,
		                              bool wholeMesh ) -> bool
		{
			if ( axisDeviceState < 0 || !iterateIsResident( state ) )
			{
				++axisDeviceDeclined;
				return false;
			}

			if ( axisDeviceState == 0 )
			{
				if ( !mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
					return false;

				/*
				 * THE CONDUCTOR SPLIT, WHICH IS A REFUSAL AND NOT A GAP.
				 * Under [conductors] Model the rooted field is q_p + q_c and
				 * the stopping scale is the TOTAL's, both out of a per-node
				 * table. Portable, and not ported: no shipped example that
				 * reaches this constraint uses the split, so porting it would
				 * be writing a kernel nothing runs -- and the tree already
				 * carries several of those.
				 */
				if ( conductorFieldSet != nullptr )
					return false;

				// ONE BUILD FOR BOTH CONSTRAINTS. The build-once argument and the
				// PhaseScope live in ensureDeviceBasis(); what stays here are
				// the refusals that are the AXIS route's alone.
				if ( !ensureDeviceBasis() )
					return false;
			}

			/*
			 * THE FOUR NEWTON CONSTANTS COME OUT OF A FINDER RATHER THAN BEING
			 * RESTATED HERE. meq::rootInTriangle() is a port of
			 * rootInElement() and has to stop at the same residual, difference
			 * at the same step, give up after the same number of iterations
			 * and accept at the same distance outside the element. A second
			 * copy of a constant kept in step by hand is the defect
			 * meq::limiterPolygonMaximum() and meq::extensionFdStep() both
			 * are; asking the class that owns them costs two references.
			 */
			CriticalPointFinder const defaults( axisFlux, axisPotential );

			if ( !axisFluxScaleOnDevice(
				     state, fluxFes->GetNDofs(),
				     static_cast<mfem::real_t>( defaults.newtonTolerance() ),
				     axisNewtonTarget ) )
			{
				++axisDeviceDeclined;
				return false;
			}

			/*
			 * THE NEIGHBOURHOOD, OR THE MESH.
			 *
			 * A warm call roots a block of bins around the previous axis; a
			 * cold one, or a warm one that found nothing there, roots
			 * everything. That is the ring search's own structure -- widen,
			 * then give up -- with the widening done in one step because the
			 * device can afford it, and it is why this route no longer has a
			 * case where it is thirty-six times the host's.
			 */
			axisSelectionHost.clear();
			if ( !wholeMesh && havePreviousAxis )
				axisNeighbourhood( previousAxisR, previousAxisZ,
				                   axisNeighbourhoodTarget,
				                   axisSelectionHost );
			if ( axisSelectionHost.empty() )
			{
				axisSelectionHost.resize(
					static_cast<std::size_t>( mesh.GetNE() ) );
				for ( int e = 0; e < mesh.GetNE(); ++e )
					axisSelectionHost[ static_cast<std::size_t>( e ) ] = e;
			}

			// HostWrite() before the fill and a Read() after it, which is
			// M-211 in one line: this buffer is refreshed in place
			// every call, so a fill after a SetSize() at an unchanged size
			// would write into a page the device copy still owns.
			axisSelection.SetSize(
				static_cast<int>( axisSelectionHost.size() ) );
			axisSelection.UseDevice( true );
			{
				int *const host = axisSelection.HostWrite();
				for ( std::size_t i = 0; i < axisSelectionHost.size(); ++i )
					host[ i ] = axisSelectionHost[ i ];
			}

			mfem::IntegrationPoint const centre =
				mfem::Geometries.GetCenter( mfem::Geometry::TRIANGLE );

			AxisSearchInputs inputs{};
			inputs.flux = axisFluxBasis.view();
			inputs.potential = axisPotentialBasis.view();
			inputs.maps = axisAffineMaps.Read();
			inputs.state = countedDeviceRead( state, __LINE__ );
			inputs.target = axisNewtonTarget.Read();
			inputs.centreXi = static_cast<mfem::real_t>( centre.x );
			inputs.centreEta = static_cast<mfem::real_t>( centre.y );
			inputs.selected = countedDeviceRead( axisSelection, __LINE__ );
			inputs.selectedCount = axisSelection.Size();
			inputs.elements = mesh.GetNE();
			inputs.fluxScalarDofs = fluxFes->GetNDofs();
			inputs.potentialOffset = blockOffsets[ 1 ];
			inputs.jacobianStep =
				static_cast<mfem::real_t>( defaults.newtonJacobianStep() );
			inputs.containment =
				static_cast<mfem::real_t>( defaults.rootContainment() );
			inputs.maxIterations = defaults.newtonMaxIterations();

			int count = 0;
			if ( !axisCandidatesOnDevice( inputs, axisRawCandidates, count ) )
			{
				// Either no device route at all, or more candidates than the
				// compaction holds. A TRUNCATED competition is one missing an
				// entrant, which is exactly how a coil's O-point would win
				// one -- so it is refused rather than used.
				++axisDeviceDeclined;
				return false;
			}

			/*
			 * AND THE MERGE, WHICH IS THE HOST'S AND IS REPRODUCED RATHER
			 * THAN ARGUED AWAY.
			 *
			 * **THE FIRST VERSION OF THIS SKIPPED IT, ON THE ARGUMENT THAT
			 * BOTH SELECTION RULES ARE INVARIANT UNDER DUPLICATES. THAT
			 * ARGUMENT IS TRUE AND IT IS ABOUT THE WRONG THING.** `sweep()`
			 * does not merely drop exact duplicates: it merges any two
			 * candidates of the same type within half an element of each
			 * other, keeping **the one least outside its own element**. Those
			 * are not copies -- they are one critical point rooted from two
			 * neighbouring elements' polynomials, landing in two slightly
			 * different places with two slightly different `psi`. Measured on
			 * a cosine fixture at `k = 1, 2, 3`: the host returns 5 candidates
			 * where the device returns 20 to 28, and the extras sit **7.2e-03,
			 * 4.3e-03 and 7.5e-04** away. So an unmerged list hands the score
			 * rule a competitor the host had already eliminated, and the
			 * disagreement is the INTERPOLATION error -- `O( h^(k+1) )`, not
			 * round-off. *Two representations of one critical point are not
			 * duplicates, and the rule that picks between them is the half
			 * that was left out.*
			 *
			 * `tests/unit/AxisSearchTests.cpp` is what said so, by comparing
			 * the LISTS rather than the answer. `DeviceParity` would not have:
			 * `machine-f-diiid` reports the same `psi_ax` to every printed
			 * digit either way, because there the right candidate happens to
			 * win both competitions. *A test on the final answer passes a port
			 * that found a different set and picked the same one.*
			 *
			 * Reproduced on the HOST, on the downloaded list, because it is
			 * serial by construction -- `sweep()`'s own comment records that
			 * merging inside its OpenMP region would make the answer
			 * thread-order dependent at the 1e-3 level -- and because every
			 * number it needs is geometry.
			 */
			deviceCandidates.clear();
			deviceCandidates.reserve( static_cast<std::size_t>( count ) );
			for ( int i = 0; i < count; ++i )
			{
				AxisCandidate const &from = axisRawCandidates[ i ];
				CriticalPoint point;
				point.radius = from.radius;
				point.z = from.z;
				point.psi = from.psi;
				point.type = static_cast<CriticalPointType>( from.type );
				point.index = criticalPointIndex( point.type );
				point.element = from.element;
				point.fluxResidual = from.fluxResidual;
				point.determinant = from.determinant;
				point.trace = from.trace;
				point.overshoot = from.overshoot;
				point.referenceX = from.referenceX;
				point.referenceY = from.referenceY;
				deviceCandidates.push_back( point );
			}

			// AND THE MERGE IS THE HOST'S OWN, CALLED AND NOT COPIED.
			// The candidates arrive in ELEMENT order -- which the compaction
			// kernel is one thread for precisely so that this sees the order
			// sweep()'s serial pass sees, since the merge keeps the first of
			// two equals. See CriticalPointFinder::mergeCandidates() for why
			// skipping it changes answers rather than only lengthening a list.
			deviceCandidates = defaults.mergeCandidates( deviceCandidates );
			++axisDeviceTaken;
			return true;
		};

		/*
		 * AND WHICH OF THEM IS THE AXIS, ON THE DEVICE ROUTE'S LIST.
		 *
		 * **THE WARM RULE IS A CONTINUATION AND THAT IS WHY IT IS FIRST.**
		 * tryFindCriticalPointFrom() follows the extremum nearest the previous
		 * axis rather than re-running the competition at every step, which is
		 * what answers the stability objection to this constraint. The
		 * conductor filter is applied to the point ADOPTED rather than to the
		 * way it was reached, because the cold fallback can hand the warm
		 * search a coil's O-point on a transient iterate and a seeded search
		 * asked to continue from one finds it again.
		 *
		 * **IT IS NOT THE HOST'S ALGORITHM AND THE DIFFERENCE IS STATED RATHER
		 * THAN BURIED.** The host walks rings out from the seed element and
		 * stops at the FIRST ring holding a clean root; this takes the nearest
		 * clean root GLOBALLY, because the device has rooted every element
		 * anyway and a ring limit on a card buys nothing -- a host sweep
		 * costs 40x a seeded search and that economy inverts when
		 * 4,848 Newtons and 19 Newtons are one launch. The two agree whenever
		 * the nearest clean root lies in that first productive ring, which is
		 * the case the ring walk exists for, and can differ where two O-points
		 * sit at comparable distances in different rings. What establishes
		 * that they agree on the problems MEQ solves is not this comment: it
		 * is tests/convergence/DeviceParity.cpp, where a different axis is a
		 * different psi_ax and a different Newton count.
		 */
		auto pickAxis = [ & ]( std::vector< CriticalPoint > const &all,
		                       CriticalPointType wanted, double span,
		                       CoilSet const *conductorSet,
		                       CriticalPoint &best ) -> bool
		{
			if ( havePreviousAxis )
			{
				bool found = false;
				double nearest = 0.0;
				for ( std::size_t i = 0; i < all.size(); ++i )
				{
					if ( all[ i ].type != wanted )
						continue;
					// Strictly inside its own element, which is what the ring
					// walk calls a clean root and what it stops on.
					if ( !( all[ i ].overshoot <= 0.0 ) )
						continue;
					if ( conductorSet != nullptr
					     && conductorSet->indexContaining( all[ i ].radius,
					                                       all[ i ].z ) >= 0 )
						continue;

					double const dr = all[ i ].radius - previousAxisR;
					double const dz = all[ i ].z - previousAxisZ;
					double const distance = dr*dr + dz*dz;
					if ( !found || distance < nearest )
					{
						found = true;
						nearest = distance;
						best = all[ i ];
					}
				}
				if ( found )
					return true;
			}

			return pickByScore( all, wanted, span, conductorSet, best );
		};

		auto locateAxisPoint = [ & ]( mfem::Vector const &state,
		                              double normalisation, double &value,
		                              int *element, int *dof ) -> bool
		{
			constraintElement = -1;
			constraintValueDofs.SetSize( 0 );
			constraintValueRow.SetSize( 0 );
			constraintFluxDofs.SetSize( 0 );
			constraintFluxRow.SetSize( 0 );

			/*
			 * THE SENSE AND THE CONDUCTOR FILTER, HOISTED ABOVE THE FUNNEL.
			 *
			 * Neither reads the iterate -- `span` is two scalars and
			 * `filterConductors()` is the source's geometry -- and the device
			 * route below needs both BEFORE deciding whether it can avoid
			 * bringing the iterate over. Moving them up changes no arithmetic
			 * and is what lets the funnel sit inside a branch.
			 *
			 * THE SENSE FOLLOWS THE SPAN, exactly as checkAxis() does: the
			 * plasma is where ( psi - psi_bnd ) carries the span's sign, so a
			 * positive span puts the axis at a maximum. Guessing it instead
			 * would meet AxisSense::Either's refusal on every real problem.
			 *
			 * THE ITERATE'S span, NOT psiAxisValue's. The member is only
			 * written at the END of the solve, so inside the loop it still
			 * holds the value setSource() was given -- which is the initial
			 * GUESS, and on a problem whose span changes sign against it this
			 * would pick the wrong extremum for the whole iteration.
			 */
			double const span = normalisation - sB;
			CriticalPointType const wanted = span >= 0.0
				? CriticalPointType::Maximum : CriticalPointType::Minimum;
			AxisSense const sense = span >= 0.0 ? AxisSense::Maximum
			                                    : AxisSense::Minimum;

			// The conductors, if this source carries any. Both routes below
			// consult them, and the WARM one has to: a cold pass that has no
			// admissible candidate at all falls back to the whole field, so a
			// conductor's O-point CAN be adopted on a transient iterate -- and
			// without this the seeded search would then follow it for the rest
			// of the solve, which is exactly the failure the filter exists to
			// prevent. Measured on the diverted machine: with the cold filter
			// alone the run ends with psi_ax at ( 1.0053, -1.1016 ), inside
			// P1L, having been handed it once.
			CoilSet const *const conductors = filterConductors();

			CriticalPoint best;
			bool found = false;

			/*
			 * THE CONTINUOUS PAIR, WHERE THE ITERATE IS, under
			 * setContinuousAxis(). q_h is discontinuous across faces, so near a
			 * face each neighbouring element's polynomial has its own root and
			 * the constraint can close on either -- two equilibria for one
			 * problem (MEASUREMENTS.md M-414). q~_h is continuous, so its root
			 * is one point. Both search routes below then read `axisSearch`,
			 * whose flux block is -q~_h copied into the solve's own flux space,
			 * and the potential block they seed and score with is the iterate's.
			 */
			bool const pairOnDevice = continuousAxisChoice && iterateIsResident( state );
			if ( continuousAxisChoice )
			{
				StateInterpolant const &pair = stateInterpolant();
				pair.apply( state, axisContinuous, pairOnDevice );
				pair.searchCopy( axisContinuous, state, axisSearch, pairOnDevice );
			}
			mfem::Vector const &searchState = continuousAxisChoice ? axisSearch : state;

			/*
			 * THE DEVICE ROUTE, AND IT IS FIRST BECAUSE WHAT IT AVOIDS IS THE
			 * NEXT STATEMENT.
			 *
			 * [M-229](../MEASUREMENTS.md) measured a resident bordered step at
			 * 20 transfers and 15.1 MB against 3 and 0.888, and put **15 of
			 * those transfers and 12.5 of those megabytes on the funnel
			 * below** -- one site, more than every other site in the run put
			 * together. `meq::axisCandidatesOnDevice()` roots every element
			 * where the data already is and brings back the accepted
			 * candidates, so the iterate stays where the kernels left it.
			 *
			 * **ONLY THE ROOT FINDING MOVES.** The selection below is the same
			 * code on either route, reading the same list: the conductor
			 * filter, its two passes, the score and the continuation are the
			 * half carrying the physics and they do not belong in a kernel.
			 */
			bool deviceTaken = false;
			if ( axisDeviceRoute( searchState, !havePreviousAxis ) )
			{
				deviceTaken = true;
				found = pickAxis( deviceCandidates, wanted, span,
				                  conductors, best );

				/*
				 * AND IF THE NEIGHBOURHOOD HELD NOTHING, WIDEN TO THE MESH
				 * ONCE -- WHICH IS WHAT THE RING SEARCH DOES AND IS THE ONLY
				 * THING THAT MAKES A BOUNDED SEARCH SAFE.
				 *
				 * A neighbourhood that silently missed the axis would hand
				 * `pickAxis()` a competition the winner was not entered in,
				 * and the selection cannot tell that from there being no
				 * axis. So a warm attempt that finds nothing is retried over
				 * everything before the route gives up, and only then does
				 * the nodal fallback happen.
				 */
				if ( !found && havePreviousAxis
				     && axisDeviceRoute( searchState, true ) )
					found = pickAxis( deviceCandidates, wanted, span,
					                  conductors, best );
			}

			if ( !deviceTaken )
			{

				// THE FUNNEL, AND IT IS NOT DECORATION HERE. The two loops below
				// index the iterate raw, and this is the DEFAULT axis constraint --
				// it runs every Newton step of every bordered solve. Ordering has
				// protected it so far, because refreshXPoint() or
				// refreshPlasmaComponent() happens to sync the same buffer first on
				// the configurations that have been run; a limited machine with a
				// frozen plasma support calls neither. See rowDot()'s comment for
				// the whole argument, and DEVICE-PLAN.md section 1.2 for the sweep.
				countedHostRead( searchState, __LINE__ );

				// q, NOT the raw block. DarcyForm holds -q, and in even dimension
				// index( -v ) = index( v ), so a finder handed the raw block puts
				// every Maximum where a Minimum is and the classification below
				// silently picks the wrong extremum. CriticalPoints.hpp records this
				// as the failure to watch for. The search copy is in the
				// unknown's sign, as an iterate is.
				for ( int i = 0; i < blockOffsets[ 1 ]; ++i )
					axisFlux( i ) = -searchState( i );
				for ( int i = blockOffsets[ 1 ]; i < blockOffsets[ 2 ]; ++i )
					axisPotential( i - blockOffsets[ 1 ] ) = searchState( i );

				CriticalPointFinder finder( axisFlux, axisPotential );
				// The axis is a zero of the PHYSICAL flux and a value of the
				// physical potential; under the split this solver holds only the
				// remainder. Null unless the split is in use, and null shifts by
				// exactly zero. CS-4.
				finder.setConductorField( conductorFieldSet );
				finder.setInterpolatedFlux( interpolateConductorFlux );

				/*
				 * AND ITS q_c TABLE, WHICH IS THE EXPENSIVE ONE AND IS NOT psi_c.
				 *
				 * This finder is constructed per solve, and its table is `q_c` at
				 * every flux node -- a cross-section quadrature of elliptic
				 * integrals per node for a rectangle. Measured, caching `psi_c`
				 * alone left this at 61% of a warm run's profile. So the table is
				 * held on the SOLVER, built once and then handed to every finder
				 * after it, and `src/meq/ConductorStore.hpp` carries it between
				 * runs.
				 */
				if ( conductorFieldSet )
				{
					// THE SAME re-mesh GUARD THE OTHER TWO CACHES CARRY. An
					// adaptive cycle refines without rebuilding this solver, and a
					// q_c table indexed by element on the coarse mesh would be
					// read against the refined one. Signature first, every time.
					if ( pendingConductorCache.hasCriticalPointTable()
					     && pendingConductorCacheStillApplies() )
						finder.adoptNodalConductors(
							criticalTableFromCache( pendingConductorCache ) );
					else
					{
						criticalTableIntoCache( finder.nodalConductorTable(),
						                        pendingConductorCache );
						// Stamped with THIS mesh, so the guard above can pass on
						// the next solve of the same problem and must fail on a
						// refined one.
						pendingConductorCache.signature = conductorCacheSignature();
					}
				}
				/*
				 * WARM: A SEEDED SEARCH FROM THE LAST AXIS, WHICH IS WHAT MAKES THIS
				 * AFFORDABLE AND WHAT MAKES IT FOLLOW ONE AXIS.
				 *
				 * tryFindAxisFrom() roots the seed's element and widens by rings,
				 * stopping at the first ring with a clean root: measured, ONE element
				 * when the seed is still on the answer and 19 of 2048 when it is a
				 * whole element away. A sweep roots every element, so the seeded
				 * cost is bounded by a ring count rather than by the mesh and the
				 * ratio IMPROVES with refinement -- which is the property a Newton
				 * loop needs.
				 *
				 * And it is what answers the stability objection to this constraint:
				 * following the extremum nearest the previous one is a continuation
				 * in the axis rather than a fresh competition between every O-point
				 * in the field at every step.
				 */
				if ( havePreviousAxis )
				{
					found = finder.tryFindAxisFrom( previousAxisR, previousAxisZ,
					                                sense, best );
					if ( found && conductors != nullptr
					     && conductors->indexContaining( best.radius, best.z ) >= 0 )
						found = false;
				}

				/*
				 * COLD, or after the warm start lost it: the extremum carrying the
				 * largest normalised flux, which is checkAxis()'s own rule and the
				 * best available guess at which of several is the core -- MINUS any
				 * candidate inside a conductor.
				 *
				 * **A COIL'S O-POINT IS AN EXTREMUM OF psi AND COMPETES ON EXACTLY
				 * THIS SCORE.** Any conductor carrying current of the plasma's own
				 * sign has one, and on a machine whose coils are meshed inside Omega
				 * -- which is every machine MEQ can pose, no semicircle centred on
				 * the axis both enclosing a plasma and excluding the coils near it
				 * -- it is a legitimate zero of q_h sitting in the same field.
				 * Measured on the diverted machine of
				 * examples/diverted-tokamak.toml, whose P1L carries +1.37e+05 A
				 * against an I_p of 2.0e+05 A: this loop returned ( 1.0103,
				 * -1.1018 ), inside that conductor, carrying psi = 1.21e-01
				 * where the reference equilibrium's axis carries 8.3e-02. It
				 * WINS the score, and every check downstream then passes --
				 * psi_ax is constrained at the located axis, so the normalised
				 * flux there reads 1 whatever the axis is.
				 *
				 * A plasma has no magnetic axis inside a conductor, so the
				 * candidates are dropped. meq::Source::conductors() is how the
				 * geometry gets here and returns null for a source that carries
				 * none, in which case this is the loop it always was.
				 *
				 * THE WARM PATH GETS THE SAME FILTER AND NOT FOR THE SAME REASON.
				 * It follows the axis it already had, so on its own it would never
				 * DISCOVER a conductor -- but the fallback below can hand it one on
				 * a transient iterate, and a seeded search asked to continue from a
				 * conductor's O-point finds that O-point. So the filter is on the
				 * point ADOPTED rather than on the way it was reached.
				 */
				if ( !found )
				{
					LegTimer const cold( profile.axisSweepSeconds,
					                     profile.axisSweepCpuSeconds,
					                     profile.axisSweepCalls );
					std::vector< CriticalPoint > const all = finder.sweep();
					found = pickByScore( all, wanted, span, conductors, best );
				}
			}

			if ( !found || best.element < 0 )
				return false;

			if ( continuousAxisChoice )
			{
				/*
				 * psi~_h AND ITS ROW AT THE ROOT, ON THE ROOT FINDER'S OWN ELEMENT
				 * AND REFERENCE COORDINATES. Re-deriving them by TransformBack would
				 * meet the clamped-inverse-map failure CLAUDE.md records: a root may
				 * lie a little outside its element (CriticalPoint::overshoot), and
				 * the element's polynomials are evaluated there, the search's own.
				 *
				 * G = s - psi~_h( x* ) - psi_c( x* ), x* a root of q~_h + q_c, so
				 *
				 *   dG/du = -[ dpsi~_h( x* )/du + grad psi . d( x* )/du ],
				 *   d( x* )/du = -( grad( q~_h + q_c ) )^-1 dq~_h( x* )/du,
				 *
				 * both halves functionals of the pair's dofs at x*, pulled back onto
				 * the unknown through the interpolant's transpose
				 * (continuousAxisRow()). The value half spans the axis element's
				 * neighbourhood: its own potential dofs, its vertex neighbours'
				 * through the vertex means, and its edges' trace dofs. The envelope
				 * half lies on flux dofs; AxisRow decides when it joins the row.
				 * psi~_h at x* is gathered where the pair is, so the device route
				 * reads no iterate on the host.
				 */
				mfem::IntegrationPoint const reference = best.referencePoint();
				{
					std::vector<int> valueIndex, envelopeIndex;
					std::vector<double> valueWeight, envelopeWeight;
					continuousAxisRow( axisContinuous, best.element, reference, best.radius, best.z,
					                   axisRowChoice != AxisRow::PositionDropped, pairOnDevice, value,
					                   valueIndex, valueWeight, envelopeIndex, envelopeWeight );
					int const nv = static_cast<int>( valueIndex.size() );
					constraintValueDofs.SetSize( nv );
					constraintValueRow.SetSize( nv );
					for ( int i = 0; i < nv; ++i )
					{
						constraintValueDofs[ i ] = valueIndex[ static_cast<std::size_t>( i ) ];
						constraintValueRow( i ) = valueWeight[ static_cast<std::size_t>( i ) ];
					}
					int const ne = static_cast<int>( envelopeIndex.size() );
					constraintFluxDofs.SetSize( ne );
					constraintFluxRow.SetSize( ne );
					for ( int i = 0; i < ne; ++i )
					{
						constraintFluxDofs[ i ] = envelopeIndex[ static_cast<std::size_t>( i ) ];
						constraintFluxRow( i ) = envelopeWeight[ static_cast<std::size_t>( i ) ];
					}
				}

				constraintElement = best.element;
				previousAxisR = best.radius;
				previousAxisZ = best.z;
				havePreviousAxis = true;
			}
			else
			{
				/*
				 * THE SHAPE FUNCTIONS AT THE AXIS, ON ITS ELEMENT, AT THE ROOT
				 * FINDER'S OWN REFERENCE COORDINATES.
				 *
				 * THE FIRST VERSION RE-INVERTED THE MAP WITH TransformBack AND IT
				 * WAS BOTH WRONG AND UNNECESSARY. Newton on q_h = 0 works in
				 * reference space, so the coordinates already exist exactly and
				 * asking for them back is free; re-deriving them met the failure
				 * CLAUDE.md records for a clamped inverse map. Measured on a shipped
				 * example: TransformBack came back with a residual of 5.1e-02 on an
				 * element of size 5e-02 -- the whole element -- because a zero of a
				 * DISCONTINUOUS q_h can legitimately lie a little outside its own
				 * element, which is CriticalPoint::overshoot, and the inverse map
				 * does not converge there. It sent every solve down the
				 * nodal-maximum fallback while the driver's own sweep found the
				 * O-point perfectly well two lines later.
				 */
				mfem::IntegrationPoint const reference = best.referencePoint();

				mfem::FiniteElement const *fe = potentialFes->GetFE( best.element );
				mfem::Vector constraintShape( fe->GetDof() );
				fe->CalcShape( reference, constraintShape );

				mfem::Array< int > dofs;
				potentialFes->GetElementDofs( best.element, dofs );

				if ( deviceTaken )
				{
					/*
					 * THE SAME CONTRACTION, ALREADY DONE WHERE THE DATA IS.
					 *
					 * `CriticalPoint::psi` is `totalPotential()` at the root,
					 * which with no conductor split -- the only configuration the
					 * device route takes -- is exactly the sum below, against the
					 * same shape functions at the same reference point. Repeating
					 * it here would be a raw read of the iterate's potential
					 * block, and a raw read of the iterate is the whole of what
					 * this route exists to avoid: doing it would leave the
					 * transfer exactly where [M-229](../MEASUREMENTS.md) found it
					 * while making the run slower.
					 *
					 * It agrees with the host sum to round-off and not to the bit,
					 * the two evaluating one polynomial through two bases. See
					 * meq::DeviceBasis on why that is the available contract and
					 * on the envelope argument that bounds what it costs.
					 */
					value = best.psi;
				}
				else
				{
					value = 0.0;
					for ( int i = 0; i < dofs.Size() && i < constraintShape.Size(); ++i )
						value += constraintShape( i )
						         *state( blockOffsets[ 1 ] + dofs[ i ] );
				}

				/*
				 * AND psi_c AT THE AXIS, BECAUSE psi_ax IS THE PHYSICAL FLUX
				 * THERE. CS-4, and this is the psi_bnd row's exact mirror.
				 *
				 * The sum above contracts the shape functions against the STATE,
				 * which under the split holds psi_p -- so it is the remainder at
				 * the axis, and the nodal-maximum fallback a few lines below adds
				 * conductorPsiAtDof() for precisely this reason while this branch
				 * did not.
				 *
				 * **AND IT IS THE VALUE ONLY, NEVER THE ROW.** `constraintShape`
				 * is dG/d( unknown ) and psi_c does not depend on the unknown, so
				 * adding it there would be the trap limiterValue() and
				 * limiterTotal() are split to avoid: a Jacobian row shifted by a
				 * constant, describing a different function from its own residual.
				 *
				 * MEASURED on F_diiid_conventional as a filament machine, which is
				 * how it was found: the axis is LOCATED correctly at every
				 * evaluation -- ( 1.8175, +0.0166 ), against the reference's
				 * ( 1.7684, -0.0002 ) -- while psi_ax converges to 7.42e-01
				 * against the located point's own total of 4.38e-01. The gap is
				 * 3.04e-01 and `coil_psi` at the reference axis is -2.93e-01,
				 * which is what named it: psi_ax was converging to the REMAINDER
				 * at a correctly located axis.
				 *
				 * Exactly zero with no conductor field, so every existing path is
				 * bit-identical.
				 */
				value += conductorPsi( best.radius, best.z );

				// The value half of the row: -shape( x* ) on the axis element's
				// potential dofs, shifted into the unknown.
				{
					int const m = std::min( dofs.Size(), constraintShape.Size() );
					constraintValueDofs.SetSize( m );
					constraintValueRow.SetSize( m );
					for ( int i = 0; i < m; ++i )
					{
						constraintValueDofs[ i ] = blockOffsets[ 1 ] + dofs[ i ];
						constraintValueRow( i ) = -constraintShape( i );
					}
				}
				constraintElement = best.element;
				previousAxisR = best.radius;
				previousAxisZ = best.z;
				havePreviousAxis = true;

				/*
				 * AND THE ENVELOPE TERM, WHICH THE ROW USED TO DROP AS ZERO.
				 *
				 * G = s - psi_h( x* ) with x* a root of q_h, so
				 *
				 *   dG/du = -[ dpsi_h/du |_x*  +  grad psi_h( x* ) . d( x* )/du ]
				 *
				 * and the second term is zero only if grad psi_h( x* ) is.
				 * MEASUREMENTS.md M-120 measures that it is not: at the located axis
				 * | q_h | is at round-off, being the root, while | grad psi_h | reads
				 * 8e-04 to 1e-02. The two are different fields whose identity is only
				 * WEAK -- R q_h - grad_bar psi_h is the local lifting of the trace
				 * jump -- which is exactly what cornerEntry()'s XP-3 arm says about
				 * the same relation, and why q_h converges a full order better than
				 * grad psi_h. That gap IS the mixed method.
				 *
				 * THE SIGN TRAP IS DarcyForm'S -q AND IT BITES TWICE. The unknown's
				 * flux block holds -q, so with q_d = -sum_j u_(j,d) phi_j,
				 *
				 *   dq_d/du_(j,d')  = -phi_j delta_(dd')
				 *   d( x* )/du_(j,d') = -( grad q )^-1 dq/du = +( grad q )^-1 e_d' phi_j
				 *
				 * and the row entry is -grad psi_h . that, so with
				 * w := ( grad q )^-T grad psi_h it is
				 *
				 *   b_(j,d') = -w_d' phi_j( x* ).
				 *
				 * Read the gradients off `state` and NOT off potentialGf or the flux
				 * grid function: this runs inside residual evaluations, where the
				 * grid functions are not the iterate being measured. axisFlux above
				 * already negates for the same reason.
				 *
				 * MEASURED AT 0.03 TO 0.16 PER CENT of the row it sits beside, which
				 * is a thousand times what a Jacobian entry has to be to be
				 * negligible. tests/convergence/BorderJacobian.cpp is the acceptance
				 * and GradShafranovSolver::axisRowCarriesEnvelopeTerm is what it
				 * reads to tell a row that carries this from one that does not.
				 */
				if ( axisRowChoice != AxisRow::PositionDropped )
				{
					constraintFluxDofs.SetSize( 0 );
					constraintFluxRow.SetSize( 0 );

					mfem::Mesh &axisMesh = *potentialFes->GetMesh();
					int const dim = axisMesh.Dimension();

					// The caller-allocated overload: the shared one resets what the
					// previous call returned, which this file records at six sites.
					thread_local mfem::IsoparametricTransformation envelopeScratch;
					axisMesh.GetElementTransformation( best.element,
					                                   &envelopeScratch );
					envelopeScratch.SetIntPoint( &reference );

					mfem::DenseMatrix potentialGrad( fe->GetDof(), dim );
					fe->CalcPhysDShape( envelopeScratch, potentialGrad );

					mfem::FiniteElement const *fluxFe =
						fluxFes->GetFE( best.element );
					mfem::Array<int> fluxScalarDofs;
					fluxFes->GetElementDofs( best.element, fluxScalarDofs );

					mfem::DenseMatrix fluxGrad( fluxFe->GetDof(), dim );
					fluxFe->CalcPhysDShape( envelopeScratch, fluxGrad );

					/*
					 * grad psi_h AND grad q_h AT THE ROOT AS ONE GATHER: a single
					 * meq::LinearBlocks block of six rows over the axis element's
					 * potential and flux dofs, applied where the iterate is -- on
					 * the device when it is resident there, so the envelope row
					 * reads no iterate on the host (M-410). grad q, NOT
					 * grad( -q ): the minus is DarcyForm's and sits in the
					 * weights. DofToVDof rather than GetElementVDofs, so the layout
					 * is asked for rather than assumed: a space's ordering is its
					 * own and byNODES against byVDIM would silently transpose the
					 * components.
					 */
					int const potentialCount = std::min( dofs.Size(), fe->GetDof() );
					int const fluxCount = fluxScalarDofs.Size();
					int const columns = potentialCount + dim*fluxCount;
					LinearBlocks gradients;
					gradients.count = 1;
					gradients.outOffset.SetSize( 2 );
					gradients.outOffset[ 0 ] = 0;
					gradients.outOffset[ 1 ] = 6;
					gradients.inOffset.SetSize( 2 );
					gradients.inOffset[ 0 ] = 0;
					gradients.inOffset[ 1 ] = columns;
					gradients.knownOffset.SetSize( 2 );
					gradients.knownOffset = 0;
					gradients.matrixOffset.SetSize( 2 );
					gradients.matrixOffset[ 0 ] = 0;
					gradients.matrixOffset[ 1 ] = 6*columns;
					gradients.outIndex.SetSize( 6 );
					for ( int r = 0; r < 6; ++r )
						gradients.outIndex[ r ] = r;
					gradients.inIndex.SetSize( columns );
					gradients.matrix.SetSize( 6*columns );
					gradients.matrix = 0.0;
					for ( int c = 0; c < potentialCount; ++c )
					{
						gradients.inIndex[ c ] = blockOffsets[ 1 ] + dofs[ c ];
						gradients.matrix( 0*columns + c ) = static_cast<mfem::real_t>( potentialGrad( c, 0 ) );
						gradients.matrix( 1*columns + c ) = static_cast<mfem::real_t>( potentialGrad( c, 1 ) );
					}
					for ( int d = 0; d < dim; ++d )
						for ( int jj = 0; jj < fluxCount; ++jj )
						{
							int const c = potentialCount + d*fluxCount + jj;
							gradients.inIndex[ c ] = blockOffsets[ 0 ]
							                         + fluxFes->DofToVDof( fluxScalarDofs[ jj ], d );
							// Rows 2 + 2d and 3 + 2d: d q_d/dR and d q_d/dz.
							gradients.matrix( ( 2 + 2*d )*columns + c ) =
								static_cast<mfem::real_t>( -fluxGrad( jj, 0 ) );
							gradients.matrix( ( 3 + 2*d )*columns + c ) =
								static_cast<mfem::real_t>( -fluxGrad( jj, 1 ) );
						}
					mfem::Vector gathered( 6 );
					gathered.UseDevice( true );
					bool const onDevice = iterateIsResident( state )
					                      && applyLinearBlocksOnDevice( gradients, state, nullptr, state.Size(),
					                                                    gathered, 0 );
					if ( !onDevice )
						applyLinearBlocks( gradients, state, nullptr, state.Size(), gathered, 0 );
					mfem::real_t const *g = gathered.HostRead();
					mfem::Vector gradPsi( dim );
					gradPsi( 0 ) = g[ 0 ];
					gradPsi( 1 ) = g[ 1 ];
					mfem::DenseMatrix gradQ( dim, dim );
					gradQ( 0, 0 ) = g[ 2 ];
					gradQ( 0, 1 ) = g[ 3 ];
					gradQ( 1, 0 ) = g[ 4 ];
					gradQ( 1, 1 ) = g[ 5 ];

					/*
					 * AND THE CONDUCTORS' HALF OF BOTH GRADIENTS. The located axis
					 * is a zero of the TOTAL q, q_h + q_c, and psi_ax is the total
					 * flux there, so d( x* )/du is ( grad( q_h + q_c ) )^-1 and the
					 * envelope term's gradient is grad( psi_h + psi_c ). Neither
					 * conductor term depends on the unknown -- they enter w, not
					 * the row's shape. grad q_c centrally differenced, as the
					 * q-driven tangent's axis root takes it. Without them the row
					 * describes a different point from the one located: on
					 * machine-f-diiid-filament the support sweeps took 13, 7 and 5
					 * steps against 7, 3 and 2 (M-410).
					 */
					if ( conductorFieldSet != nullptr )
					{
						double const radius = best.radius, z = best.z;
						double dR = 0.0, dZ = 0.0;
						conductorFieldSet->gradPsi( radius, z, dR, dZ );
						gradPsi( 0 ) += dR;
						gradPsi( 1 ) += dZ;
						double const step = 1.0e-6*std::max( 1.0, std::abs( radius ) );
						double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
						conductorFieldSet->flux( radius + step, z, aR, aZ );
						conductorFieldSet->flux( radius - step, z, bR, bZ );
						gradQ( 0, 0 ) += ( aR - bR )/( 2.0*step );
						gradQ( 1, 0 ) += ( aZ - bZ )/( 2.0*step );
						conductorFieldSet->flux( radius, z + step, aR, aZ );
						conductorFieldSet->flux( radius, z - step, bR, bZ );
						gradQ( 0, 1 ) += ( aR - bR )/( 2.0*step );
						gradQ( 1, 1 ) += ( aZ - bZ )/( 2.0*step );
					}

					/*
					 * THE DEGENERATE AXIS IS SKIPPED RATHER THAN APPROXIMATED. A
					 * near-singular grad q is a fold of the critical point itself,
					 * where d( x* )/du is genuinely unbounded and no finite row
					 * describes it; dropping the correction there leaves exactly
					 * the row this code had before, which converges. The threshold
					 * is relative to the matrix's own size, so it is scale free.
					 */
					double const determinant = gradQ( 0, 0 )*gradQ( 1, 1 )
					                           - gradQ( 0, 1 )*gradQ( 1, 0 );
					double const size = gradQ.FNorm();
					bool const invertible =
						std::isfinite( determinant ) && std::isfinite( size )
						&& std::abs( determinant ) > 1.0e-12*size*size;

					if ( invertible )
					{
						// w solves grad q^T w = grad psi.
						mfem::Vector w( dim );
						w( 0 ) = ( gradQ( 1, 1 )*gradPsi( 0 )
						           - gradQ( 1, 0 )*gradPsi( 1 ) )/determinant;
						w( 1 ) = ( -gradQ( 0, 1 )*gradPsi( 0 )
						           + gradQ( 0, 0 )*gradPsi( 1 ) )/determinant;

						mfem::Vector fluxShape( fluxFe->GetDof() );
						fluxFe->CalcShape( reference, fluxShape );

						if ( std::isfinite( w( 0 ) ) && std::isfinite( w( 1 ) ) )
						{
							int const count = fluxScalarDofs.Size()*dim;
							constraintFluxDofs.SetSize( count );
							constraintFluxRow.SetSize( count );
							int at = 0;
							for ( int d = 0; d < dim; ++d )
								for ( int j = 0; j < fluxScalarDofs.Size(); ++j )
								{
									constraintFluxDofs[ at ] =
										blockOffsets[ 0 ]
										+ fluxFes->DofToVDof( fluxScalarDofs[ j ],
										                      d );
									constraintFluxRow( at ) = -w( d )*fluxShape( j );
									++at;
								}
						}
					}
				}
			}

			// AND THE FILL GETS THE SAME ELEMENT. See plasmaSeedElement: this is
			// the one place that knows where the axis is on this iterate, and
			// the fill's own contract is to start there.
			plasmaSeedElement = best.element;

			if ( element )
				*element = best.element;
			if ( dof )
				*dof = -1;
			return true;
		};

		auto peakAt = [ & ]( mfem::Vector const &state, double normalisation,
		                     int *element, int *dof )
		{
			LegTimer const timer( profile.constraintSeconds,
			                      profile.constraintCpuSeconds,
			                      profile.constraintCalls );
			LegTimer const slice( profile.axisSeconds, profile.axisCpuSeconds, profile.axisCalls );
			if ( normalisedSource )
				normalisedSource->setNormalisation( normalisation, sB );

			// OPTION 3. The located axis where it is asked for and reachable;
			// the nodal maximum below otherwise, with constraintLocated saying
			// which happened so that the row is built to match and the run can
			// report it.
			constraintLocated = false;
			// Cleared per evaluation, so the fill can tell "the axis is here"
			// from "there was no axis on this iterate" and fall back to its own
			// ladder for the second rather than reusing a stale element.
			plasmaSeedElement = -1;

			/*
			 * AxisConstraint::PrescribedPoint: psi_h AT THE POINT, ON THE ROW
			 * LOCATED ONCE ABOVE. No search, nothing to fall back from, and
			 * `constraintLocated` stays FALSE -- it means a zero of q_h was
			 * found, and none was looked for. The row is built from
			 * `axisPointShape` directly, not from the variables this sets for
			 * the located path, so the cold reference clearing that flag cannot
			 * empty it.
			 *
			 * psi_c is added for locateAxisPoint()'s reason, value only and
			 * never the row: psi_ax is the PHYSICAL flux at the point, and under
			 * the split the state holds the remainder. It is limiterTotal()'s
			 * ExactPoint arm, for the other label.
			 *
			 * AND THE FILL IS SEEDED HERE, which is the decision a prescribed
			 * point forces and LocatedAxis never had to take. The fill is
			 * documented as the component containing the axis, and under this
			 * constraint the point IS what the normalisation calls the axis --
			 * on a tokamak pinned at its O-point it is the element LocatedAxis
			 * would hand over. refreshPlasmaComponent() takes the seed only if
			 * that element carries plasma and otherwise falls back to its own
			 * ladder, so a point ON the Psi = 1 surface -- a mirror's inner
			 * label -- costs the ladder and not a wrong fill. MR-1
			 * turns the fill off for mirrors as a stated branch; this is
			 * not that.
			 */
			if ( axisIsPrescribed )
			{
				// The row indexes `state` raw, and under a Device the iterate
				// lives there: without the read this is the host's stale copy.
				countedHostRead( state, __LINE__ );
				double value = 0.0;
				for ( int i = 0; i < axisPointDofs.Size()
				                 && i < axisPointShape.Size(); ++i )
					value += axisPointShape( i )
					         *state( blockOffsets[ 1 ] + axisPointDofs[ i ] );
				value += conductorPsi( axisFluxR, axisFluxZ );
				// setLabelReading()'s defect correction, psi* - psi_h at the
				// point from the previous pass: a constant, so on the value and
				// never on the row. Exactly zero under LabelReading::Potential.
				value += axisLabelCorrectionValue;

				plasmaSeedElement = axisPointElement;
				if ( element )
					*element = axisPointElement;
				if ( dof )
					*dof = -1;
				return value;
			}

			if ( axisConstraintChoice == AxisConstraint::LocatedAxis )
			{
				double located = 0.0;
				if ( locateAxisPoint( state, normalisation, located,
				                      element, dof ) )
				{
					constraintLocated = true;
					return located;
				}
			}

			/*
			 * ON THE DEVICE WHERE THE ITERATE IS, AND WITHOUT A CONDUCTOR
			 * TABLE, which is the term the device does not hold.
			 *
			 * Every `Type = "ramp"` solve reaches this on its first evaluation:
			 * the guess leaves `q_h` identically zero, so no candidate the
			 * search returns is an axis, and the walk below then brought the
			 * whole iterate over to find one maximum -- 17.7 MB on
			 * `fixed-f-diiid`, and the copy after it a second time because
			 * the first had left the iterate host-valid. The reduction keeps
			 * the walk's first-of-equals and its NaN skip, and `+ 0.0` is the
			 * walk's own `+ conductorPsiAtDof()` with no table: it maps a `-0`
			 * peak to `+0` exactly as the walk's sum does.
			 */
			if ( conductorNodalPsi.empty() && iterateIsResident( state ) )
			{
				mfem::real_t deviceBest = 0.0;
				int deviceIndex = -1;
				if ( nodalPeakOnDevice( state, blockOffsets[ 1 ],
				                        blockOffsets[ 2 ], deviceBest,
				                        deviceIndex ) )
				{
					++iterateDeviceTaken;
					if ( element )
						*element = -1;
					if ( dof )
						*dof = deviceIndex;
					return deviceIndex < 0
					       ? -std::numeric_limits<double>::infinity()
					       : static_cast<double>( deviceBest ) + 0.0;
				}
				++iterateDeviceDeclined;
			}

			// The nodal fallback indexes the iterate raw. locateAxisPoint()
			// syncs it too, but only when it RUNS -- this arm is reached
			// precisely when it did not. DEVICE-PLAN.md section 1.2.
			countedHostRead( state, __LINE__ );

			double best = -std::numeric_limits<double>::infinity();
			int bestIndex = -1;
			for ( int i = blockOffsets[ 1 ]; i < blockOffsets[ 2 ]; ++i )
			{
				// THE PEAK OF THE PHYSICAL FLUX. psi_ax's constraint is
				// psi_ax - max psi, and under the split the state holds psi_p
				// -- so the maximum has to be taken over psi_p + psi_c or the
				// border row closes on the wrong number. Exactly zero with no
				// conductor field, so every existing path is bit-identical.
				double const value = state( i )
				                     + conductorPsiAtDof( i - blockOffsets[ 1 ] );
				if ( value > best )
				{
					best = value;
					bestIndex = i;
				}
			}

			// There is no element to report: the index is into the FULL vector
			// and is all the border needs.
			if ( element )
				*element = -1;
			if ( dof )
				*dof = bestIndex;
			return best;
		};

		// A central difference is worth the second evaluation here. The residual
		// carries the element-local solves' own stopping tolerance as noise, so a
		// forward difference would leave an O( h ) truncation error on top of it
		// and the border would be the thing that limits Newton's order. Under NPC
		// there are no element-local solves and so no such noise, and the central
		// difference is kept anyway: it is the same quantity, measured the same
		// way, which is what lets the two paths be compared.
		auto normalisationStep = []( double value )
		{
			return normalisationDifferenceStep( value );
		};

		auto sourceColumn = [ & ]( mfem::Vector const &state, double normalisation,
		                           mfem::Vector &out )
		{
			if ( normalisationChoice == Normalisation::Decoupled || !normalisedSource )
			{
				out = 0.0;
				return;
			}
			// THE ASSEMBLED COLUMN WHERE IT IS AVAILABLE. s reaches the
			// residual only through the source, so dR/ds is the assembly of
			// dF/ds -- exact, and in particular EXACTLY ZERO outside a moving
			// plasma support, which is the half a difference cannot reproduce
			// because perturbing s moves the edge between the two evaluations.
			if ( borderColumnChoice == BorderColumn::Analytic )
			{
				if ( normalisedSource )
					normalisedSource->setNormalisation( normalisation, sB );
				if ( assembleNormalisationColumn( state, true, out ) )
				{
					if ( stageChecksumWanted() )
						stageChecksum( "border.axisColumn", out );
					return;
				}
			}

			double const h = normalisationStep( normalisation );
			fieldResidual( state, normalisation + h, out );
			fieldResidual( state, normalisation - h, scratch );
			out -= scratch;
			out /= 2.0*h;
		};

		// Sized by the TRACE on both paths, because that is what it indexes;
		// under NPC the trace block starts at blockOffsets[ 2 ] of the unknown.
		mfem::Array<int> const &essentialTrace =
			darcy->GetHybridization()->GetEssentialTrueDofs();
		std::vector<bool> essential( traceX.Size(), false );
		// AND IT IS DEVICE STATE. FormLinearSystem() has just eliminated on this
		// list, so under an mfem::Device its live copy is the device's, and
		// Array<int>::operator[] is as raw an accessor as Vector's -- it neither
		// syncs nor invalidates. Same obligation as rowDot()'s borderDofs and
		// the X-point lambda's `state` below.
		countedHostRead( essentialTrace, __LINE__ );
		for ( int i = 0; i < essentialTrace.Size(); ++i )
			essential[ essentialTrace[ i ] ] = true;

		/*
		 * THE ITERATE GOES UP HERE, ONCE, AHEAD OF ITS FIRST READER.
		 *
		 * Every route that reads the iterate on the device is gated on it being
		 * `H- D+` -- a predicate about the DATA -- and until now the first
		 * Newton update was what made it so: `unknown.Add( -damping, y )` with
		 * device-valid columns. So every evaluation BEFORE that update ran on the
		 * host, and the first is the expensive one: no previous axis to seed a
		 * ring walk from, so a full-mesh sweep, serial because a Device turns
		 * the host's threading off (M-188). On `ff3` it was 21.9 s of a 22.1 s
		 * axis leg, the other fifteen evaluations 0.19 s on the device. M-238.
		 *
		 * `ReadWrite()` rather than `Read()` because a read leaves the host copy
		 * valid too and opens no gate. Phase B: the initial guess is
		 * configuration, uploaded once per solve, exactly as the exterior
		 * columns are below. Nothing here changes a value -- the two copies are
		 * equal when the host one is invalidated -- so the host path is
		 * untouched and every reader that is not ported still funnels.
		 */
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
		{
			PhaseScope const residency( Phase::Upload );
			countedDeviceReadWrite( unknown, __LINE__ );
		}

		double s = psiAxisValue;
		int argElement = -1;
		int argDof = -1;
		double peak = hasNormalisation ? peakAt( unknown, s, &argElement, &argDof )
		                               : 0.0;
		double constraint = hasNormalisation ? s - peak : 0.0;
		refreshLimiterContact( unknown );
		// BEFORE limiterValue(), because on the XP-3 path this is what fills the
		// shape functions limiterValue() contracts against.
		refreshXPoint( unknown );
		refreshXPointSplit();
		double constraintB = boundaryFluxIsUnknown
		                     ? sB - limiterTotal( unknown ) : 0.0;

		/*
		 * THE MIDPLANE GAUGE'S KNOTS, BEFORE THE FIRST RESIDUAL READS THEM.
		 * The runs along z = 0 are re-taken per
		 * solve, since an adaptive cycle refines the mesh this solver holds by
		 * reference.
		 */
		midplaneRunStart.clear();
		midplaneRunElement.clear();
		midplaneRefreshCount = 0;
		// THE FIXED CURVE, FROM THE VACUUM, IF THE SOURCE HAS NONE: once in
		// the source's life, and never refreshed below. A no-op otherwise.
		installVacuumGauge();
		bool const midplaneGauge = normalisedSource && normalisedSource->readsMidplane();

		/*
		 * THE CROSSINGS ARE BORDER UNKNOWNS -- setMidplaneGaugeKnots(),
		 * [M-283](MEASUREMENTS.md#m-283). R_0 at K knots in Psi, the
		 * source's table the interpolant through them at every residual, and
		 * one row per knot:
		 *
		 *     G_k = psi( R_0k, 0 ) - psi_bnd - Psi_k ( psi_ax - psi_bnd ),
		 *
		 * psi along z = 0 as midplaneFieldOf() reads it. In psi's units, like
		 * the label rows, so gamma weighs them as it weighs those. Placed after
		 * the exterior modes in the border, so every index below nBorders +
		 * nModes means what it meant.
		 */
		int const nGauge = midplaneGauge ? midplaneGaugeKnotCount : 0;
		bool const gaugeBordered = nGauge > 0;
		std::shared_ptr<CardinalSpline const> gaugeBasis;
		std::vector<double> gaugeR;
		std::vector<double> gaugeConstraint( static_cast<std::size_t>( nGauge ), 0.0 );
		// Per step: the columns dR/dR_0k and their backsolves, each row's
		// covector on the state, and its corner dpsi/dR at R_0k.
		std::vector<mfem::Vector> gaugeColumns;
		std::vector<mfem::Vector> gaugeZ( static_cast<std::size_t>( nGauge ) );
		std::vector<std::vector<int>> gaugeRowDofs( static_cast<std::size_t>( nGauge ) );
		std::vector<std::vector<double>> gaugeRowWeights( static_cast<std::size_t>( nGauge ) );
		std::vector<double> gaugeSlope( static_cast<std::size_t>( nGauge ), 0.0 );
		midplaneGaugeCrossingValues.clear();
		// psi( R, 0 ) in Psi at the normalisation in force, as
		// NormalisedRotatingSource::setMidplaneField() tabulates it.
		auto normalisedMidplane = [ & ]( mfem::Vector const &state ) -> MidplaneField
		{
			MidplaneField const physical = midplaneFieldOf( state );
			double const base = sB;
			double const span = s - sB;
			return [ physical, base, span ]( double radius, double &x, double &dXdR )
			{
				double psi = 0.0, slope = 0.0;
				if ( !physical( radius, psi, slope ) )
					return false;
				x = ( psi - base )/span;
				dXdR = slope/span;
				return true;
			};
		};
		auto installGauge = [ & ]()
		{
			normalisedSource->setMidplaneCrossing( crossingThroughKnots( gaugeBasis, gaugeR ) );
		};
		// Every G_k on @a state, at the labels and knots in force. Throws where
		// a knot has left the midplane, which a trial then counts as a step
		// that broke the topology.
		auto gaugeAll = [ & ]( mfem::Vector const &state, std::vector<double> &out )
		{
			MidplaneField const field = midplaneFieldOf( state );
			for ( int k = 0; k < nGauge; ++k )
			{
				std::size_t const at = static_cast<std::size_t>( k );
				double psi = 0.0, slope = 0.0;
				if ( !field( gaugeR[ at ], psi, slope ) )
					throw std::runtime_error( "meq::GradShafranovSolver::solve: the midplane gauge's knot "
						+ std::to_string( k ) + " has its crossing at R = " + std::to_string( gaugeR[ at ] )
						+ ", off the midplane" );
				out[ at ] = psi - sB - gaugeBasis->knot( at )*( s - sB );
			}
		};

		if ( gaugeBordered )
		{
			normalisedSource->setNormalisation( s, sB );
			if ( currentIsUnknown )
				throw std::logic_error( "meq::GradShafranovSolver::solve: the midplane gauge with a "
					"prescribed plasma current is not implemented -- int F/R reads the crossings, and "
					"its corner against the knots is not assembled" );
			double probeW = 0.0, probeWPrime = 0.0;
			if ( !normalisedSource->crossingDerivatives( 1.0, 0.0, 0.0, probeW, probeWPrime ) )
				throw std::logic_error( "meq::GradShafranovSolver::solve: the midplane gauge's knots "
					"need the source's crossingDerivatives() for their columns, and this source does not "
					"supply them" );
			buildMidplaneRuns();
			gaugeBasis = std::make_shared<CardinalSpline const>( 0.0, 1.0,
				static_cast<std::size_t>( nGauge ) );
			gaugeR.resize( static_cast<std::size_t>( nGauge ) );
			if ( midplaneCrossingStart )
			{
				for ( std::size_t k = 0; k < gaugeR.size(); ++k )
					gaugeR[ k ] = ( *midplaneCrossingStart )( gaugeBasis->knot( k ) );
			}
			else
			{
				// The starting iterate's crossings -- which checks the
				// precondition on it.
				countedHostRead( unknown, __LINE__ );
				std::shared_ptr<SplineProfile const> const start = tabulateMidplaneCrossing(
					normalisedMidplane( unknown ), midplaneRMin, midplaneRMax, 0.0, 1.0,
					static_cast<unsigned int>( nGauge - 1 ) );
				for ( std::size_t k = 0; k < gaugeR.size(); ++k )
					gaugeR[ k ] = start->knots()[ k ].value;
				++midplaneRefreshCount;
			}
			installGauge();
			gaugeAll( unknown, gaugeConstraint );
		}
		fieldResidual( unknown, s, residual );

		/*
		 * THE EXTERIOR BORDERS, ASSEMBLED ONCE.
		 *
		 * The rows are the transmission integrals, which depend on the geometry
		 * and the mode alone -- exteriorTransmissionRows() sweeps Gamma with
		 * mfem::ExtensionBoundaryQuadrature and contracts the extended flux
		 * against each mode. They are a covector on the FLUX BLOCK of the
		 * unknown. DarcyForm's flux block holds -q and the rows are built for
		 * flux(), which undoes that sign, so contracting the row against the
		 * unknown directly is the right thing and no negation belongs here.
		 *
		 * THE COLUMNS ARE CONSTANT AND THAT IS WHY THEY ARE OUT HERE. `a`
		 * reaches the residual only through the transferred datum, which
		 * arrives as a LOAD TERM on the flux equation and is linear in `a`; the
		 * operator never sees it. So one difference per mode is EXACT and it is
		 * taken once per mesh rather than once per Newton step, which is what
		 * makes the border cost N backsolves and nothing else.
		 *
		 * THEY ARE MEASURED RATHER THAN ASSEMBLED BY HAND, and the reason is
		 * the elimination. prepare() runs FormLinearSystem(), which moves the
		 * essential trace values into the right hand side, so the load vector as
		 * VectorBoundaryFluxLFIntegrator deposits it is NOT the vector the
		 * residual is measured against. Differencing the residual asks the
		 * question the residual answers. It costs one prepare() per mode, at
		 * setup; prepare() zeroes the iterate, so it is saved and put back.
		 */
		/*
		 * THE ROWS ARE HELD COMPRESSED, WHICH IS A REPRESENTATION AND NOT AN
		 * APPROXIMATION.
		 *
		 * A transmission row is written only on the flux vdofs of the elements
		 * owning a Gamma_h boundary face -- 82 boundary elements on the shipped
		 * machine case, 12 vdofs each at k = 2, so at most 984 entries in about
		 * 109,200. The dense elimination contracts every row against every
		 * column ( N + 4 ) squared times per Newton step, so keeping the zeros
		 * meant streaming 290 MB per call to multiply-add a quarter of a per
		 * cent of it. Dropping terms that are EXACTLY zero leaves every partial
		 * sum bit-unchanged; see meq::CompressedRows.
		 */
		CompressedRows transmissionRows;
		/*
		 * THE SAME ROWS ON THE DEVICE -- DEVICE-PLAN.md section 3.3, item 4.
		 *
		 * `CompressedRows::gather()` opens with `v.HostRead()`, so reading a
		 * few hundred entries of a support brings the ENTIRE solution block to
		 * the host: 698 KB on the shipped machine case, and O( elements ).
		 * `meq::DeviceRows::dotAll()` does every row against one column in one
		 * launch and leaves the answer device-side, so the crossing is
		 * `rowCount()` doubles instead.
		 *
		 * **IT BUYS NOTHING MEASURABLE TODAY AND THAT IS EXPECTED**
		 * -- [M-198](../MEASUREMENTS.md) puts these sites at ZERO transfers,
		 * because by the time the border runs something earlier has already
		 * brought the state over and the funnel is free. This is a ROUTE for a
		 * resident step, the same shape as `AssemblyMode::Batched`: a cost is
		 * a property of a target, not of a route. It refuses with no Device
		 * configured, so the host path is what every host build runs and is
		 * bit-identical either way by DeviceRows' own contract.
		 */
		DeviceRows transmissionRowsDevice;
		// The Analytic route's columns are the solver's and outlive the solve;
		// the Differenced control's are this solve's own. See
		// exteriorColumnCache.
		std::vector<mfem::Vector> differencedExteriorColumns, exteriorZ;
		std::vector<mfem::Vector> &exteriorColumns =
			borderColumnChoice == BorderColumn::Analytic
			? exteriorColumnCache : differencedExteriorColumns;
		/*
		 * M-317: THE LOAD IS AFFINE IN `a`,
		 * SO A TRIAL FORMS IT RATHER THAN ASSEMBLING IT.
		 *
		 * `a` reaches the residual through the flux block of the load and
		 * nowhere else, and the Analytic columns are minus that block's
		 * derivative, so the load at any `a` is
		 *
		 *     b( a ) = b( a0 ) - sum_m ( a_m - a0_m ) c_m
		 *
		 * with b( a0 ) the load the last preparation assembled. Each line-search
		 * trial and fallback step re-ran prepare() and rebuilt the operator to
		 * move ten numbers -- and under a Device the re-made views of the load
		 * were host-only, so each re-assembly uploaded it whole: 46 uploads and
		 * 15.8 MB on `machine-f-diiid`. The combination runs where the
		 * columns live, and the residual reads the load by reference through
		 * the same views. It also makes a trial's residual an exact function
		 * of `a`, which two re-assemblies at one `a` are not.
		 *
		 * The Differenced control keeps reprepare(): it is the reference the
		 * exact columns are measured against.
		 */
		bool loadIsAffine = false;
		mfem::Vector loadAtBase;
		std::vector<double> loadBaseCoefficients;
		std::vector<mfem::Vector> columnLoads;
		// `a` has just moved: carry it to the load, by the combination where
		// it is exact and by a preparation where it is not.
		auto moveExteriorLoad = [ & ]()
		{
			if ( !loadIsAffine )
			{
				reprepare();
				return;
			}
			mfem::Vector &load = darcyRhs.GetBlock( 0 );
			load = loadAtBase;
			for ( std::size_t mode = 0; mode < columnLoads.size(); ++mode )
				load.Add( -( exteriorCoefficientValues[ mode ]
				             - loadBaseCoefficients[ mode ] ),
				          columnLoads[ mode ] );
		};
		/*
		 * AND RE-BASED ONCE PER ACCEPTED STEP, BECAUSE A FAR BASE COSTS DIGITS.
		 *
		 * The combination's rounding is eps * sum_m |a_m - a0_m| |c_m|, and an
		 * assembly's is eps * |b( a )|. On a cold start `a` travels far from
		 * the solve's first load, so forming every later load from that one
		 * spread the answers of three routes to one mirror equilibrium from
		 * 1e-15 to 7e-15 in double and from 2e-07 to 4e-06 in single, 0.4 % of
		 * psi* (M-317). Assembled afresh at each accepted `a`, a trial forms
		 * only its own step, which vanishes as Newton converges. One host
		 * assembly and one upload a step, against one a TRIAL before. The
		 * caller re-evaluates the residual against the new base, so the next
		 * step's merit and its trials read one load.
		 */
		auto rebaseExteriorLoad = [ & ]() -> bool
		{
			if ( !loadIsAffine )
				return false;
			mfem::Vector fresh;
			assembleExteriorDatumLoad( fresh );
			loadAtBase = fresh;
			loadBaseCoefficients = exteriorCoefficientValues;
			moveExteriorLoad();
			return true;
		};
		if ( nModes > 0 )
		{
			std::vector<int> transmissionSupport;
			std::vector<mfem::Vector> const rows =
				exteriorTransmissionRows( *exteriorCoupling,
				                          &transmissionSupport );

			// NO NEGATION, AND THE FIRST VERSION HAD ONE. The rows are built
			// to be contracted against flux(), which is the SIGN-CORRECTED
			// field; the unknown carries DarcyForm's raw block, which is -q.
			// So contracting the row against the unknown directly is already
			// what FB-1b writes as rows[ m ] . ( -flux() ), and negating
			// again gives a border that is right in magnitude and wrong in
			// sign -- which does not diverge, it just fails to converge.
			transmissionRows.compress( rows, transmissionSupport );
			// Uploaded here rather than lazily at the fill: this is the one
			// place the rows change, and a mirror refreshed anywhere else is a
			// mirror that can be stale without anything saying so.
			if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
			     && transmissionRows.rowCount() > 0 )
				transmissionRowsDevice.upload( transmissionRows.support(),
				                               transmissionRows.values(),
				                               transmissionRows.rowCount() );

			for ( int mode = 0; mode < nModes; ++mode )
				exteriorZ.emplace_back( n );

			/*
			 * `mfem::Vector`'s COPY CONSTRUCTOR IS A RAW `memcpy` OF THE HOST
			 * POINTER, so copying a vector whose live copy is on the device
			 * reads a page the memory manager has protected. Funnel first.
			 * Found by `mfem::Device( "debug" )` on `examples/q-driven.toml`,
			 * which faults in `Vector::Vector( Vector const & )` three frames
			 * under here -- see MEASUREMENTS.md M-205. The read is counted
			 * because every other funnel in this file is.
			 */
			//
			// AND SKIPPED WHEN THE ITERATE IS RESIDENT, because then the funnel
			// IS the transfer: the copy constructor copies whichever copy is
			// live, so a device-valid iterate gives a device-valid copy, and the
			// only reader of this one is `unknown = savedIterate`, which is
			// device-aware. ResidentIterate.hpp.
			if ( !iterateIsResident( unknown ) )
				countedHostRead( unknown, __LINE__ );
			mfem::Vector const savedIterate( unknown );
			std::vector<double> const savedCoefficients = exteriorCoefficientValues;

			/*
			 * ASSEMBLED EXACTLY, OR DIFFERENCED AS THE CONTROL.
			 *
			 * `a` reaches the residual as one boundary-face LOAD and nothing
			 * else, so `dr/da_m` has a closed form and
			 * assembleExteriorColumns() writes it -- see there for why, and for
			 * why it is constant for the life of the mesh.
			 *
			 * The probe below is BorderColumn::Differenced's route and is kept
			 * for the reason the same choice keeps it for `psi_ax`: it is the
			 * reference the exact column is measured against, and a control
			 * that can be switched off is how this project tells a repair from
			 * a coincidence. theExteriorColumnsAreExact asserts the two agree;
			 * measured on the DIII-D machine case, 7e-17 to 3e-16 relative,
			 * with the potential and trace blocks exactly zero.
			 */
			bool assembled = false;
			bool cached = false;
			if ( borderColumnChoice == BorderColumn::Analytic )
			{
				long const sequence = fluxFes->GetMesh()->GetSequence();
				cached = exteriorColumnCacheCoupling == exteriorCoupling
				         && exteriorColumnCacheSequence == sequence
				         && exteriorColumnCacheFaceOrder == extensionFaceOrder
				         && exteriorColumns.size() == static_cast<std::size_t>( nModes )
				         && exteriorColumns.front().Size() == n;
				assembled = cached || assembleExteriorColumns( exteriorColumns );
				// A failed assembly leaves the probe's columns in the cache
				// below, so the key is cleared rather than left to match them.
				exteriorColumnCacheCoupling = assembled ? exteriorCoupling : nullptr;
				exteriorColumnCacheSequence = sequence;
				exteriorColumnCacheFaceOrder = extensionFaceOrder;
			}

			if ( !assembled )
			{
				// The baseline, a = 0, and one unit response per mode. Costs
				// `Modes + 2` full preparations and residual evaluations.
				auto residualAt = [ & ]( mfem::Vector &out )
				{
					reprepare();
					unknown = savedIterate;
					fieldResidual( unknown, s, out );
				};

				std::fill( exteriorCoefficientValues.begin(),
				           exteriorCoefficientValues.end(), 0.0 );
				mfem::Vector baseline( n );
				residualAt( baseline );

				for ( int mode = 0; mode < nModes; ++mode )
				{
					std::fill( exteriorCoefficientValues.begin(),
					           exteriorCoefficientValues.end(), 0.0 );
					exteriorCoefficientValues[ static_cast<std::size_t>( mode ) ] = 1.0;
					mfem::Vector response( n );
					residualAt( response );
					response -= baseline;
					exteriorColumns.push_back( response );
				}

				// ONLY THE PROBE DISTURBED THE STATE, so only the probe has to
				// put it back. The exact route touches neither the coefficients
				// nor the assembly.
				exteriorCoefficientValues = savedCoefficients;
				reprepare();
				unknown = savedIterate;
			}

			/*
			 * THE EXTERIOR COLUMNS GO TO THE DEVICE ONCE, HERE, AND STAY.
			 *
			 * They are constant for the solve and are right-hand sides of every
			 * Newton step's ArrayMult(), which copies each into a scratch
			 * BlockVector through an alias of the column. An alias takes its
			 * base's flags when it is made, so a column that is only host-valid
			 * is copied on the host and the gather kernel then uploads the
			 * copy: ten columns a Newton step on `machine-f-diiid`, every step.
			 * Uploaded once and left valid on both sides, the copy runs on the
			 * device from the device copy. Attributed to phase B: a constant of
			 * the solve is configuration, not the iterate crossing. M-238.
			 *
			 * A cached set went up when it was assembled and nothing has
			 * written it since.
			 */
			if ( !cached && mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			{
				PhaseScope const residency( Phase::Upload );
				for ( mfem::Vector &c : exteriorColumns )
				{
					c.UseDevice( true );
					countedDeviceRead( c, __LINE__ );
				}
			}

			// The base of the affine load: what the last preparation
			// assembled, at the coefficients it read. The columns' flux
			// blocks are views, so the combination reads them where they are.
			if ( assembled )
			{
				int const fluxSize = blockOffsets[ 1 ];
				mfem::Vector const &load = darcyRhs.GetBlock( 0 );
				loadAtBase.UseDevice( true );
				loadAtBase = load;
				loadBaseCoefficients = exteriorCoefficientValues;
				columnLoads.resize( static_cast<std::size_t>( nModes ) );
				for ( int mode = 0; mode < nModes; ++mode )
					columnLoads[ static_cast<std::size_t>( mode ) ].MakeRef(
						exteriorColumns[ static_cast<std::size_t>( mode ) ], 0, fluxSize );
				loadIsAffine = true;
			}

			fieldResidual( unknown, s, residual );
		}

		/*
		 * FB-7's CONDUCTOR TERM, once per solve, because it is geometry and
		 * prescribed currents and moves with neither the iterate nor `a`.
		 */
		std::vector< double > conductorMoments;
		std::vector< double > subtractedMoments;
		if ( exteriorCoupling )
			conductorMomentsOnGamma( *exteriorCoupling, conductorMoments,
			                         subtractedMoments );

		/*
		 * IV-3's COLUMNS, ONCE PER SOLVE, BY A DIFFERENCE THAT IS EXACT.
		 *
		 * A coil current enters the residual through meq::SourceIntegrator and
		 * nowhere else -- `mu0 R I/area` on the coil's rectangle, independent of
		 * psi, of the support and of every border unknown -- so the residual is
		 * AFFINE in each circuit current and one forward difference is its
		 * derivative to round-off, at any step. The step is the seed's own size
		 * so the difference is not a small number minus a small number.
		 *
		 * MEASURED RATHER THAN ASSEMBLED, for the reason the exterior columns'
		 * probe gives: the difference asks the question the residual answers,
		 * through the same quadrature, the same point-sampled coil edges and the
		 * same elimination, so no second expression of the coil term exists to
		 * disagree with the first. Costs one residual per circuit per solve.
		 *
		 * The support does not move here: the iterate is the same in both
		 * evaluations, and a frozen support does not refresh at all.
		 */
		std::vector< mfem::Vector > coilColumns, coilZ;
		std::vector< double > coilScale;
		if ( nFree > 0 )
		{
			mfem::Vector baseline( n );
			fieldResidual( unknown, s, baseline );
			for ( int k = 0; k < nFree; ++k )
			{
				std::size_t const at = static_cast< std::size_t >( k );
				double const seed = freeCircuitCurrentValues[ at ];
				double const h = std::max( 1.0, std::abs( seed ) );
				coilScale.push_back( h );

				freeCircuitCurrentValues[ at ] = seed + h;
				applyFreeCircuitCurrents();
				mfem::Vector response( n );
				fieldResidual( unknown, s, response );
				freeCircuitCurrentValues[ at ] = seed;
				applyFreeCircuitCurrents();

				response -= baseline;
				response /= h;
				coilColumns.push_back( response );
				coilZ.emplace_back( n );
			}
			fieldResidual( unknown, s, residual );
		}

		/*
		 * THE TARGET ROWS, LOCATED ONCE. Every target point is prescribed and
		 * does not move, so each row is the containing element's shape
		 * functions at the point for the whole solve -- the ExactPoint
		 * limiter's arrangement -- held as indices into the UNKNOWN.
		 *
		 *   Isoflux        psi_h( P1 ) - psi_h( P2 ). Potential shape
		 *                  functions, two elements, weight 1: a flux like
		 *                  every other border row.
		 *   CriticalPoint  q_r( P ), q_z( P ). Flux shape functions on one
		 *                  element, NEGATED because DarcyForm's flux block
		 *                  holds -q -- XP-3's rows' own sign. Weight R h at P,
		 *                  which is xScale's conversion of q into a change of
		 *                  psi across one element.
		 *   XPoint         ( x_X - x_target )_c: NO field part, and a corner of
		 *                  1 on XP-3's column c. LINEAR IN THE BORDER UNKNOWNS,
		 *                  so the assembled row is its exact derivative
		 *                  everywhere. Weighted by xTargetWeight -- xScale times
		 *                  sqrt| det H |, H = grad q_h at the X-point, FROZEN at
		 *                  the first iterate that has a field: the q a displaced
		 *                  saddle would leave at the target, so the row speaks
		 *                  XP-3's units, held constant.
		 *
		 *                  **NOT `H ( x_X - x_target )` WITH H THE ITERATE'S, AND
		 *                  THAT WAS BUILT FIRST.** Its assembled derivative drops
		 *                  dH/dx ( x_X - x_target ), which is zero only where the
		 *                  target is met. Where it cannot be -- a best fit -- the
		 *                  Gauss-Newton direction is then not a descent direction
		 *                  for the merit: MEASURED, the merit ROSE by 1e-08 of
		 *                  itself every step for 400 steps, the line search taking
		 *                  its least bad trial each time. M-252.
		 */
		struct TargetRow
		{
			TargetKind kind = TargetKind::Isoflux;
			int component = 0;
			double radius = 0.0;
			double z = 0.0;
			double weight = 1.0;
			mfem::Vector shape1, shape2;
			mfem::Array< int > dofs1, dofs2;
		};
		std::vector< TargetRow > targetRows;
		for ( InverseTarget const &target : inverseTargetList )
		{
			if ( target.kind == TargetKind::Isoflux )
			{
				TargetRow row;
				int element = -1;
				locatePotentialPoint( target.r1, target.z1, element,
				                      row.shape1, row.dofs1 );
				locatePotentialPoint( target.r2, target.z2, element,
				                      row.shape2, row.dofs2 );
				for ( int i = 0; i < row.dofs1.Size(); ++i )
					row.dofs1[ i ] += blockOffsets[ 1 ];
				for ( int i = 0; i < row.dofs2.Size(); ++i )
					row.dofs2[ i ] += blockOffsets[ 1 ];
				targetRows.push_back( row );
				continue;
			}

			TargetRow row;
			row.kind = target.kind;
			row.radius = target.r1;
			row.z = target.z1;
			if ( target.kind == TargetKind::CriticalPoint )
			{
				int element = -1;
				mfem::IntegrationPoint reference;
				if ( !locateFieldPoint( target.r1, target.z1, -1, element,
				                        reference ) )
					throw std::runtime_error(
						"meq::GradShafranovSolver::solve: the critical-point "
						"target ( " + std::to_string( target.r1 ) + ", "
						+ std::to_string( target.z1 ) + " ) is outside the "
						"mesh" );
				mfem::FiniteElement const *fluxFe = fluxFes->GetFE( element );
				row.shape1.SetSize( fluxFe->GetDof() );
				fluxFe->CalcShape( reference, row.shape1 );
				row.weight = std::abs( target.r1 )
				             *potentialFes->GetMesh()->GetElementSize( element );
				if ( !( row.weight > 0.0 ) || !std::isfinite( row.weight ) )
					row.weight = 1.0;
				mfem::Array< int > dofs;
				fluxFes->GetElementDofs( element, dofs );
				for ( int c = 0; c < 2; ++c )
				{
					row.component = c;
					row.dofs1 = dofs;
					fluxFes->DofsToVDofs( c, row.dofs1 );
					targetRows.push_back( row );
				}
				continue;
			}
			for ( int c = 0; c < 2; ++c )
			{
				row.component = c;
				targetRows.push_back( row );
			}
		}

		/// Target row `m`'s field covector contracted against `v`: its value on
		/// a state, and its border row on a direction. Zero for an X-point
		/// target, which reads the border unknowns and not the field.
		auto targetDot = [ & ]( int m, mfem::Vector const &v ) -> double
		{
			TargetRow const &t = targetRows[ static_cast< std::size_t >( m ) ];
			if ( t.kind == TargetKind::XPoint )
				return 0.0;
			countedHostRead( v, __LINE__ );
			double total = 0.0;
			for ( int i = 0; i < t.dofs1.Size() && i < t.shape1.Size(); ++i )
				total += t.shape1( i )*v( t.dofs1[ i ] );
			for ( int i = 0; i < t.dofs2.Size() && i < t.shape2.Size(); ++i )
				total -= t.shape2( i )*v( t.dofs2[ i ] );
			return t.kind == TargetKind::CriticalPoint ? -total : total;
		};

		/// The corner of target row `m` against border unknown `j`: one on
		/// XP-3's matching column for an X-point target, zero otherwise.
		auto targetCorner = [ & ]( int m, int j ) -> double
		{
			TargetRow const &t = targetRows[ static_cast< std::size_t >( m ) ];
			if ( t.kind != TargetKind::XPoint || !isXPointRow( j ) )
				return 0.0;
			return j - xPointIndex == t.component ? 1.0 : 0.0;
		};

		/// An X-point target's weight; see TargetRow. Zero until frozen.
		double xTargetWeight = 0.0;

		/// The weight that puts target row `m` in psi's units; see above.
		auto targetWeight = [ & ]( int m ) -> double
		{
			TargetRow const &t = targetRows[ static_cast< std::size_t >( m ) ];
			return t.kind == TargetKind::XPoint ? xTargetWeight : t.weight;
		};

		/// Every target row's constraint on a state. `fieldsLive` false is the
		/// cold state, where q_h and H vanish identically and an X-point row
		/// with them -- the reason XP-3's rows are absent from the cold
		/// reference too.
		std::vector< double > targetValues( static_cast< std::size_t >( nTargets ),
		                                    0.0 );
		auto targetsAll = [ & ]( mfem::Vector const &state,
		                         std::vector< double > &out,
		                         bool fieldsLive = true )
		{
			out.assign( static_cast< std::size_t >( nTargets ), 0.0 );
			for ( int m = 0; m < nTargets; ++m )
			{
				TargetRow const &t = targetRows[ static_cast< std::size_t >( m ) ];
				double value = 0.0;
				if ( t.kind != TargetKind::XPoint )
					value = targetDot( m, state );
				else if ( fieldsLive )
				{
					if ( xTargetWeight == 0.0 )
					{
						double const determinant =
							xFluxJacobian[ 0 ][ 0 ]*xFluxJacobian[ 1 ][ 1 ]
							- xFluxJacobian[ 0 ][ 1 ]*xFluxJacobian[ 1 ][ 0 ];
						double const weight = xScale*std::sqrt( std::abs( determinant ) );
						if ( weight > 0.0 && std::isfinite( weight ) )
							xTargetWeight = weight;
					}
					value = t.component == 0 ? xR - t.radius : xZ - t.z;
				}
				out[ static_cast< std::size_t >( m ) ] = value;
			}
		};

		/// What targetResiduals() reports: each row's constraint, unweighted,
		/// an X-point row's being its displacement in metres.
		auto targetReport = [ & ]() -> std::vector< double >
		{
			std::vector< double > out = targetValues;
			for ( int m = 0; m < nTargets; ++m )
			{
				TargetRow const &t = targetRows[ static_cast< std::size_t >( m ) ];
				if ( t.kind == TargetKind::XPoint )
					out[ static_cast< std::size_t >( m ) ] =
						t.component == 0 ? xR - t.radius : xZ - t.z;
			}
			return out;
		};

		/// Scratch for the gathers below; see meq::CompressedRows. Hoisted out of
		/// the lambdas so a per-call std::vector allocation does not land in the
		/// constraint leg.
		std::vector<double> transmissionGather;

		/// T_m = ( transmission integral of x )_m + blockEntry( m ) a_m
		///       - int_Gamma ( q_coil . nu ) C_m dGamma.
		/// T_m given `row_m . state`, which is everything after the dot.
		auto transmissionFromDot = [ & ]( int mode, double total )
		{
			/*
			 * THE MINUS IS DERIVED AND THEN TESTED, in that order, because this
			 * file records the transmission row's sign going wrong once already
			 * and that a wrong sign there does not diverge -- it fails to
			 * converge, which is the same disguise as a stale load.
			 *
			 * row . state IS int_Gamma ( q_h . nu ) C_m dGamma: the row carries
			 * -pt.weight to undo DarcyForm's -q, so the two negations cancel.
			 * The condition is that the interior flux match the EXTERIOR one,
			 * which with a conductor outside is q_coil . nu plus the modal part,
			 * so the conductor's moment is SUBTRACTED.
			 *
			 * And the test that settles it is a = 0: with a conductor outside
			 * and no plasma the exterior field is ENTIRELY the conductor's, so
			 * every coefficient is exactly zero. A wrong sign gives `a` of about
			 * the right magnitude and a plausible psi; zero is not a number a
			 * wrong sign produces.
			 */
			if ( !conductorMoments.empty() )
				total -= conductorMoments[ static_cast<std::size_t>( mode ) ];
			/*
			 * AND CS-3's TERM IS ADDED WHERE FB-7's IS SUBTRACTED, WHICH IS A
			 * DERIVATION RATHER THAN A SYMMETRY.
			 *
			 * The condition is that the PHYSICAL interior normal flux match the
			 * exterior one. `row . state` is int_Gamma ( q_h . nu ) C_m over the
			 * SOLVED flux, and under the split the solved flux is q_p while the
			 * physical one is q_p + q_c -- so the interior side is short by the
			 * subtracted conductors' own moment and it is put back with a PLUS.
			 * FB-7's conductor is on the other side of the equation: its field
			 * is part of the EXTERIOR, appears on both sides, and is removed
			 * from the interior one with a MINUS.
			 *
			 * Same integral, opposite sign, and the reason is which side of
			 * Gamma the conductor is on -- which is exactly what
			 * requireConductorsInsideGamma() and requireConductorsOutsideGamma()
			 * between them guarantee is unambiguous.
			 *
			 * Empty without a conductor field, so a run without the split
			 * evaluates the expression it always did.
			 */
			if ( !subtractedMoments.empty() )
				total += subtractedMoments[ static_cast<std::size_t>( mode ) ];
			return total
			       + exteriorCoupling->blockEntry( ExteriorDtN::firstMode() + mode )
			         *exteriorCoefficientValues[ static_cast<std::size_t>( mode ) ];
		};

		auto transmissionConstraint = [ & ]( mfem::Vector const &state, int mode )
		{
			LegTimer const timer( profile.constraintSeconds,
			                      profile.constraintCpuSeconds,
			                      profile.constraintCalls );
			// The row is stored on its support alone, and the gather restricts
			// the state to the same indices in the same ascending order -- so
			// the sum below has the same terms in the same sequence as the walk
			// over all n it replaces, and the answer is bit-identical.
			return transmissionFromDot(
				mode, transmissionRows.dot( mode, state, transmissionGather ) );
		};

		/*
		 * EVERY MODE AT ONCE, WHICH IS HOW THE DEVICE ROUTE WANTS IT.
		 *
		 * The gather above opens with `v.HostRead()`, so one mode's constraint
		 * brings the whole state over -- 160 of the run's host reads of the
		 * iterate were this line (counted by watching the iterate's
		 * buffer). meq::DeviceRows does every row against
		 * the state in one launch, bit-identical to CompressedRows::dot() by its
		 * own contract, and `nModes` doubles come back.
		 */
		mfem::Vector transmissionDotsState;
		auto transmissionAll = [ & ]( mfem::Vector const &state,
		                              std::vector<double> &out )
		{
			out.assign( static_cast<std::size_t>( nModes ), 0.0 );
			if ( nModes > 0 && iterateIsResident( state ) )
			{
				LegTimer const timer( profile.constraintSeconds,
				                      profile.constraintCpuSeconds,
				                      profile.constraintCalls );
				if ( transmissionRowsDevice.valid()
				     && transmissionRowsDevice.rowCount() == nModes
				     && transmissionRowsDevice.dotAll( state, transmissionDotsState ) )
				{
					++iterateDeviceTaken;
					countedHostRead( transmissionDotsState, __LINE__ );
					for ( int mode = 0; mode < nModes; ++mode )
						out[ static_cast<std::size_t>( mode ) ] = transmissionFromDot(
							mode, transmissionDotsState( mode ) );
					return;
				}
				++iterateDeviceDeclined;
			}
			for ( int mode = 0; mode < nModes; ++mode )
				out[ static_cast<std::size_t>( mode ) ] =
					transmissionConstraint( state, mode );
		};

		std::vector<double> transmission( static_cast<std::size_t>( nModes ), 0.0 );
		transmissionAll( unknown, transmission );

		/*
		 * AND THE CURRENT ROW ON THE STARTING ITERATE, which every other border
		 * row already has by this line. Left at zero until the first step
		 * assembles it, iteration 0's merit has no current term -- the
		 * omission the line search's own note records for its trials -- and a
		 * start that meets every other row converges at once WHATEVER CURRENT
		 * IT CARRIES. MEASURED through the exact restart, without these lines:
		 * limited-tokamak's .nc restarted with PlasmaCurrent 3.0e5 -> 3.3e5
		 * "converged in 0 Newton iterations" to the 3.0e5 equilibrium and
		 * reported I_p = 0; with them, 6 steps to 3.300000e+05 in single and 7
		 * in double. A cold start's trajectory is unchanged by them on
		 * limited-tokamak -- its first step takes the same damping -- and only
		 * the printed r_0 moves, 2.4116e-01 to 2.4347e-01.
		 *
		 * HERE, after the last fieldResidual() at ( unknown, s ) and before
		 * the column and the cold reference move the support off the iterate,
		 * so the mask it integrates over is the one `residual` was taken on.
		 */
		if ( currentIsUnknown )
		{
			currentIntegral = assemblePlasmaCurrent( unknown );
			constraintL = currentIntegral - targetMuZeroCurrent;
		}

		// c at the starting iterate, computed whatever the coupling: it is both
		// the first step's column and the scale gamma. gamma converts a
		// perturbation of psi_ax into the units the trace residual is measured
		// in, and || c || is exactly that conversion. Normalisation::Decoupled
		// does not use the column but is given the same gamma, or the two
		// convergence histories would not be comparable -- which is the whole
		// point of having a control.
		mfem::Vector columnB( n );
		mfem::Vector zB( n );

		mfem::Vector initialColumn( n );
		{
			double const h = normalisationStep( s );
			fieldResidual( unknown, s + h, initialColumn );
			fieldResidual( unknown, s - h, scratch );
			initialColumn -= scratch;
			initialColumn /= 2.0*h;
		}

		// AND gamma CANNOT MOVE ONE BORDER ROW AGAINST ANOTHER, which is worth
		// knowing before reaching for it: it multiplies the axis, boundary,
		// current, exterior and X-point terms of augmentedNorm() identically, so
		// it CANCELS in any ratio between two of them and the only balance it
		// changes is border against FIELD. A weight on it was built, measured
		// and removed -- raising it saturates, since Armijo's test is scale
		// invariant once the border dominates.
		double gamma = initialColumn.Norml2();
		if ( !( gamma > 0.0 ) || !std::isfinite( gamma ) )
			gamma = 1.0;

		/*
		 * THE AUGMENTED NORM, over every constraint there is.
		 *
		 * gamma converts a perturbation of a BORDER unknown into the units the
		 * field residual is measured in, and it is frozen at the first iterate
		 * so that the printed history compares like with like -- a gamma
		 * recomputed each step would put the Jacobian's own variation into the
		 * convergence order and manufacture one. The exterior constraints get
		 * the same scale: T_m is a flux integral like the rest of the border and
		 * there is no second natural scale to give it.
		 */
		/*
		 * AND XP-3's TWO GET A LENGTH BEFORE THEY GET gamma. `cXr` and `cXz` are
		 * components of q, which is not in psi's units, so adding them to a sum
		 * of flux perturbations unscaled would compare two different quantities
		 * -- and the answer would depend on the machine's size in metres.
		 * grad psi = R q, so `xScale = R h` converts q into the change of psi
		 * across the X-point's own element, which is the thing the other border
		 * constraints already measure. It scales the NORM alone: the equation
		 * the border solves is q = 0, undisturbed.
		 */
		auto augmentedNorm = [ & ]( double fieldNorm, double cAx, double cBnd,
		                            double cCurrent,
		                            std::vector<double> const &cModes,
		                            double cXr = 0.0, double cXz = 0.0 )
		{
			// THE AXIS ROW IS 0.75 OF THIS SUM ON MAST WHERE THE X-POINT ROWS
			// ARE 0.07, AND THAT IS NOT THE DEFECT. A weight on `cAx` alone was
			// built and measured: its default is a LOCAL OPTIMUM, 0.03 costs 210
			// iterations against 56 and 0.01 and 3.0 do not converge at all.
			double total = fieldNorm*fieldNorm
			             + gamma*gamma*( cAx*cAx + cBnd*cBnd + cCurrent*cCurrent );
			for ( double v : cModes )
				total += gamma*gamma*v*v;
			total += gamma*gamma*xScale*xScale*( cXr*cXr + cXz*cXz );
			// IV-3's targets, which are flux differences like the axis and
			// boundary rows and take their weight for the same reason. READ
			// FROM targetValues, which every caller refreshes on the state it
			// is measuring -- the cold one included, where they are zero.
			for ( int m = 0; m < static_cast< int >( targetValues.size() ); ++m )
			{
				double const v = targetWeight( m )
				                 *targetValues[ static_cast< std::size_t >( m ) ];
				total += gamma*gamma*v*v;
			}
			// The bordered gauge's rows, flux like the labels'. READ FROM
			// gaugeConstraint, as the targets are, which every caller refreshes
			// on the state it measures; empty without them.
			for ( double v : gaugeConstraint )
				total += gamma*gamma*v*v;
			return std::sqrt( total );
		};

		if ( normalisationChoice == Normalisation::Coupled )
			column = initialColumn;
		else
			column = 0.0;

		/*
		 * The convergence target is taken from the COLD iterate, for the reason
		 * the plain Newton path takes it from there: MFEM's rule scales the target
		 * by the residual at the iterate it was handed, so a good guess shrinks
		 * the target with it and past a point drives it under the round-off floor.
		 * On this path a guess is not an optimisation but part of the problem
		 * statement -- see setSource( NormalisedSource &, double ) -- so the
		 * effect would be systematic rather than occasional.
		 *
		 * COLD means the Dirichlet datum and nothing else, which under NPC is the
		 * flux and potential blocks zeroed as well as the free trace dofs.
		 */
		double reference = 0.0;
		{
			/*
			 * THE COLD STATE: the iterate with everything but its essential
			 * trace values zeroed. Two routes to the same doubles.
			 *
			 * Under a resident iterate the copy-then-mask below would bring the
			 * whole state over to zero most of it -- three
			 * transfers, one per solve. The device route starts from zero
			 * where the iterate is and copies the essential entries across,
			 * which leaves the same vector without either copy touching the
			 * host. The list is a property of the essential boundary, not of
			 * the iterate, so it is built here on the host from `essential`.
			 */
			int const traceBase = blockOffsets[ 2 ];
			auto coldFrom = [ & ]() -> mfem::Vector
			{
				if ( iterateIsResident( unknown ) )
				{
					mfem::Array<int> keep;
					keep.UseDevice( true );
					for ( int i = traceBase; i < n; ++i )
						if ( essential[ i - traceBase ] )
							keep.Append( i );
					mfem::Vector device( n );
					device.UseDevice( true );
					device = 0.0;
					if ( copyEntriesOnDevice( unknown, keep, device ) )
					{
						++iterateDeviceTaken;
						return device;
					}
					++iterateDeviceDeclined;
				}

				// A COPY CONSTRUCTION IS A RAW HOST READ -- see the note at the
				// other `mfem::Vector`-from-`unknown` in this function.
				countedHostRead( unknown, __LINE__ );
				mfem::Vector host( unknown );
				/*
				 * AND THE COPY NEEDS ITS OWN FUNNEL, WHICH IS M-205 ONE LEVEL OUT
				 * AND WAS DORMANT UNTIL THE AXIS CONSTRAINT STOPPED DOWNLOADING THE
				 * ITERATE.
				 *
				 * The line above funnels the SOURCE, which is what M-205's sweep
				 * installed and which makes the COPY CONSTRUCTOR's read safe. It
				 * does nothing whatever for the DESTINATION:
				 * `mfem::Vector::Vector( Vector const & )` propagates `UseDevice()`
				 * from its source and copies device-to-device when the source has a
				 * live device copy, so `coldState` is born **device-valid with its
				 * host page protected** -- and the three raw loops below write it.
				 *
				 * ***FUNNELLING THE SOURCE OF A COPY DOES NOT FUNNEL THE COPY.***
				 * The raw-read sweep asked *is this read funnelled* of every copy
				 * construction it found and gave the right answer to the wrong
				 * question at this one -- the same shape as M-187's twelve sites,
				 * where a sync on the base could not see data still on the alias.
				 *
				 * **IT WAS UNREACHABLE UNTIL A FUNNEL WAS REMOVED**, which is the
				 * part worth keeping. `locateAxisPoint()`'s `countedHostRead( state )`
				 * ran before this on every path, so `unknown` was host-valid here and
				 * the copy took the host route. That is M-130's *ordering has
				 * protected it so far* for the third time, and the first time it was
				 * DELETING a funnel rather than adding a configuration that exposed
				 * the next one. `mfem::Device( "debug" )` named it on the first run.
				 *
				 * ReadWrite and not Write: the loops overwrite the Darcy block and
				 * the non-essential trace, and every other entry must keep the value
				 * it was copied with. HostWrite()'s contents are undefined.
				 */
				countedHostReadWrite( host, __LINE__ );
				for ( int i = 0; i < traceBase; ++i )
					host( i ) = 0.0;
				for ( int i = traceBase; i < n; ++i )
					if ( !essential[ i - traceBase ] )
						host( i ) = 0.0;
				return host;
			};
			mfem::Vector coldState = coldFrom();

			mfem::Vector coldResidual( n );
			fieldResidual( coldState, s, coldResidual );

			/*
			 * THE COLD PEAK IS ZERO BY CONSTRUCTION AND peakAt() WOULD SPEND A
			 * FULL-MESH AXIS SWEEP DISCOVERING IT.
			 *
			 * Under NPC `traceBase` is `blockOffsets[ 2 ]`, so the loop three
			 * lines up has just zeroed the flux block AND the potential block
			 * outright -- `q_h` and `psi_h` are identically zero on this state.
			 * locateAxisPoint() then searches a field with no extremum anywhere
			 * and fails, and peakAt() falls through to its nodal maximum over
			 * the potential block, which is a scan of zeros returning zero.
			 * Measured on examples/machine-f-diiid.toml, that fruitless sweep is
			 * the single largest item in the constraint leg.
			 *
			 * WARM STARTING IT IS NOT THE FIX AND CANNOT BE. The seeded search
			 * needs an extremum to follow and this field has none, so
			 * tryFindAxisFrom() fails and falls through to the same cold sweep;
			 * and on a fresh solve there is no previous axis to seed it with in
			 * the first place, `havePreviousAxis` being false until some
			 * evaluation on a real iterate succeeds.
			 *
			 * The side effects are reproduced rather than skipped, because one
			 * of them is load bearing: `constraintLocated` FALSE is what gives
			 * iteration 0 the empty axis row, and the decoupled first step that
			 * follows from it is the branch-selection behaviour the note below
			 * says must not change silently.
			 */
			double coldPeak = 0.0;
			if ( hasNormalisation )
			{
				LegTimer const timer( profile.constraintSeconds,
				                      profile.constraintCpuSeconds,
				                      profile.constraintCalls );
				LegTimer const slice( profile.axisSeconds,
				                      profile.axisCpuSeconds,
				                      profile.axisCalls );
				if ( normalisedSource )
					normalisedSource->setNormalisation( s, sB );
				constraintLocated = false;
				plasmaSeedElement = -1;
			}
			std::vector<double> coldModes( static_cast<std::size_t>( nModes ), 0.0 );
			transmissionAll( coldState, coldModes );
			// ZERO, since coldState zeroes the potential block, and computed
			// rather than assumed so the merit's one reading of the targets
			// is never stale.
			targetsAll( coldState, targetValues, false );
			// XP-3's two constraints are EXACTLY ZERO here and are not computed:
			// coldState zeroes the flux and potential blocks outright, so q_h
			// vanishes identically and q_h( x ) = 0 wherever x is. They are
			// therefore absent from the reference by arithmetic rather than by
			// omission, and the target this sets is the field's and psi's.
			//
			// THE BORDERED GAUGE'S ROWS ARE ABSENT BY OMISSION, deliberately:
			// the cold state has no midplane flux but psi_c's, and a crossing
			// row read there measures the coils rather than the problem. So
			// the target is the field's and the labels', as it is for a gauge
			// with no knots on the same plasma.
			std::vector<double> const gaugeHeld = gaugeConstraint;
			std::fill( gaugeConstraint.begin(), gaugeConstraint.end(), 0.0 );
			reference = augmentedNorm( coldResidual.Norml2(),
			                           hasNormalisation ? s - coldPeak : 0.0,
			                           boundaryFluxIsUnknown
			                             ? sB - limiterTotal( coldState ) : 0.0,
			                           currentIsUnknown
			                             ? assemblePlasmaCurrent( coldState )
			                               - targetMuZeroCurrent : 0.0,
			                           coldModes );
			gaugeConstraint = gaugeHeld;
		}

		/*
		 * AND THE ITERATE IS *NOT* RE-ESTABLISHED AFTER IT, WHICH IS A MEASURED
		 * DECISION AND NOT AN OVERSIGHT.
		 *
		 * peakAt() writes `constraintLocated`, `constraintElement`,
		 * `constraintShape` and `argDof`, and the block above called it on
		 * `coldState` -- where the flux and potential blocks are zero, so no
		 * axis is found and the flag comes back FALSE. Iteration 0 therefore
		 * builds psi_ax's border row from a state that is not the iterate, and
		 * gets the EMPTY row the argDof note further down describes:
		 * `located 0, rowSize 0` at iteration 0 of every solve on this path and
		 * `located 1, rowSize 6` at every iteration after it, measured on
		 * examples/diverted-tokamak.toml. The first Newton step of every
		 * bordered solve is taken with the axis border DECOUPLED --
		 * step[ 0 ] = -constraint/corner, which is psi_ax <- max psi_h, a
		 * Picard-like update -- and every step after it with the real Jacobian.
		 *
		 * **REPAIRING IT IS THREE LINES, IT DOES WHAT IT SHOULD, AND IT CHANGES
		 * WHICH EQUILIBRIUM THE DIVERTED MACHINE REPORTS.** Adding
		 * `peak = peakAt( unknown, s, &argElement, &argDof )` here makes the flag
		 * describe the iterate, and measured on that machine:
		 *
		 *   XP-3's bordered solve  14 Newton steps -> 10, SAME answer to every
		 *                          digit, and the alternating observed orders
		 *                          6.75, 0.28, 4.39, 1.66 become 1.88, 1.37,
		 *                          1.33, 1.51
		 *   XP-2's limiter-pinned  7 steps -> 3, and a DIFFERENT equilibrium:
		 *   solve                  psi_ax 8.052272e-02 where the same fixture
		 *                          reaches 8.266004e-02 unrepaired, with the
		 *                          X-point 1.26e-02 m away and 1.1e-02 m from
		 *                          freegs4e's instead of 4.4e-04
		 *
		 * So the decoupled first step is CONSERVATIVE, and on this machine it is
		 * what keeps the iteration in the physical branch's basin while a full
		 * Newton step leaves it. That makes this a branch-selection question
		 * rather than a Jacobian one -- CLAUDE.md's standing rule is that
		 * nothing may silently change which equilibrium is reported -- and it is
		 * left alone until somebody owns it, with a globalisation rather than
		 * with a first-step accident. What it costs meanwhile is that no clean
		 * Newton ORDER can be read off a history whose first step used a
		 * different Jacobian from the rest.
		 */

		double const target = std::max( newtonAbsoluteTolerance,
		                                newtonRelativeTolerance*reference );
		newtonTargetValue = target;

		// The sparsity of the trace system does not change between Newton steps
		// and this object outlives the loop, so the analysis is done once.
		std::unique_ptr<mfem::Solver> const linearOwned =
			makeTraceSolver( traceSolverChoice, true, traceSolverStatisticsValue,
			                 traceRefinementCapValue );
		mfem::Solver &linear = *linearOwned;

		// Under NPC the border is solved against the FULL Jacobian, and A^-1 is
		// the hybridized elimination -- reduce to the trace, solve there with
		// `linear`, recover the local increments. So the two backsolves the
		// border costs are still two TRACE solves against one factorisation, and
		// the extra unknown still costs one factorisation and two backsolves.
		// The trace leg, wrapped for the reason the plain Newton path wraps it:
		// one decorator covers the factorisation and every backsolve, and the
		// border's N+2 backsolves against ONE factorisation then fall out of the
		// call counts rather than having to be argued for.
		TimedSolver timedLinear( linear, profile );
		mfem::DarcyNPCSolver npcLinear( timedLinear );

		/*
		 * THE PHASE LADDER, AND WHY IT IS ONE LOOP RATHER THAN TWO CALLS.
		 *
		 * Globalisation::BorderedPicardThenNewton runs this loop twice over:
		 * phase 0 with FieldLinearisation::Picard to a loose target, phase 1
		 * with the ordinary Newton linearisation to the run's own. Every other
		 * globalisation -- which on this path means Globalisation::None, the
		 * rest being refused at the top of this function -- is phase 1 alone
		 * and is bit-unchanged by everything below.
		 *
		 * **INSIDE ONE LOOP, BECAUSE THE HANDOFF HAS TO BE LOSSLESS.**
		 * solveByPicardThenNewton() gets to hand its stages over through two
		 * calls to solve(), and pays for it: prepare() re-projects the guess and
		 * under NPC that seeds the potential and the trace while leaving the
		 * FLUX block at zero. Here the whole ( q, psi, psihat ) vector, the
		 * differenced columns, gamma, the merit's reference and every border
		 * unknown simply stay where they are, because nothing returns. It also
		 * keeps the one thing a second call could not reproduce: gamma is frozen
		 * at the FIRST iterate, so both phases are measured on one merit and the
		 * printed history is comparable end to end.
		 *
		 * **THE BUDGET IS PER PHASE.** setNewtonControl()'s cap applies to each,
		 * so asking for this globalisation never leaves the Newton phase with
		 * less room than it would have had alone. That is a backstop and not a
		 * control -- the trigger is the tolerance, for the reason
		 * Globalisation::PicardThenNewton records: the handoff is not monotone
		 * in Picard effort, and a budget tuned on one mesh betrays you on the
		 * next.
		 */
		/*
		 * THE LINEARISATION OF EACH STEP, CHOSEN BY A meq::LinearisationPolicy
		 * (EDGE-NEWTON-PLAN.md section 3.1). setLinearisationPolicy()'s, or
		 * the one setGlobalisation() names: NewtonPolicy, every step the exact
		 * derivative, or BorderedPicardThenNewtonPolicy, A_lin until its
		 * handoff and Newton after, which is the phase ladder this loop has
		 * always run, to the bit.
		 */
		NewtonPolicy newtonDefault;
		std::optional< BorderedPicardThenNewtonPolicy > picardDefault;
		LinearisationPolicy *policy = linearisationPolicyValue;
		if ( policy != nullptr && globalisationChoice != Globalisation::None )
			throw std::logic_error( "meq::GradShafranovSolver::solve: a meq::LinearisationPolicy is the "
			                        "globalisation; set it beside Globalisation::None" );
		if ( policy == nullptr )
		{
			if ( globalisationChoice == Globalisation::BorderedPicardThenNewton )
			{
				picardDefault.emplace( borderedPicardToleranceValue );
				policy = &*picardDefault;
			}
			else
				policy = &newtonDefault;
		}
		int const phaseCount = policy->budgetPhases();
		int phaseIteration = 0;

		// RESTORED HOWEVER THIS EXITS, throw included. A solver left assembling
		// a Picard Jacobian would go on reporting Newton iteration counts and
		// Newton rates from it, which is precisely the silent failure
		// meq::FieldLinearisation warns about.
		struct RestoreLinearisation
		{
			GradShafranovSolver *solver;
			~RestoreLinearisation()
			{
				solver->fieldLinearisationChoice = FieldLinearisation::Newton;
				solver->linearisationChoiceValue = LinearisationChoice{};
			}
		} const restoreLinearisation { this };

		// A choice the loop cannot honour is refused, naming it.
		auto install = [ & ]( LinearisationChoice const &choice )
		{
			if ( !( choice.reaction >= 0.0 && choice.reaction <= 1.0 && choice.edge >= 0.0
			        && choice.edge <= 1.0 && choice.slack >= 0.0 && std::isfinite( choice.slack ) ) )
				throw std::invalid_argument( "meq::GradShafranovSolver::solve: the linearisation policy chose "
				                             "reaction " + std::to_string( choice.reaction ) + ", edge "
				                             + std::to_string( choice.edge ) + ", slack "
				                             + std::to_string( choice.slack ) + "; theta and theta_Gamma are "
				                             "in [ 0, 1 ] and the slack is finite and not negative" );
			linearisationChoiceValue = choice;
			fieldLinearisationChoice = choice.isPicard() ? FieldLinearisation::Picard
			                                             : FieldLinearisation::Newton;
		};
		install( policy->initial() );
		borderedPicardIterationCount = 0;
		borderedPicardConvergedValue = false;

		// The merit the loop stops at under the linearisation in force: the
		// run's own, or the looser one a policy hands over at.
		double phaseTarget = policy->stoppingTarget( target, reference );

		/*
		 * WHAT A POLICY READS, kept as the loop runs: the merit and the field
		 * block's residual per accepted iterate, the damping each step took,
		 * the last step's actual against predicted reduction, and the cut
		 * rule's certificate per element, whose changes are the decision
		 * flips.
		 */
		std::vector< double > fieldHistory;
		std::vector< double > dampingHistory;
		double actualReduction = std::numeric_limits< double >::quiet_NaN();
		double predictedReduction = std::numeric_limits< double >::quiet_NaN();
		std::vector< signed char > certificates;
		int decisionFlips = 0;
		if ( sourceIntegrator != nullptr && sourceIntegrator->cutRuleApplies() )
			cutCertificates( unknown, certificates );

		/*
		 * ASK THE POLICY, AT @a site, AND INSTALL WHAT IT CHOOSES. True when
		 * the linearisation changed, which at every site but the head is the
		 * loop continuing where it would have ended; the step budget restarts
		 * with the new linearisation, and the stopping target is the new
		 * one's. A change out of the bordered Picard's A_lin at the head or
		 * at the stopping site is a handoff at its tolerance
		 * (borderedPicardConverged()).
		 */
		auto ask = [ & ]( StepRecord::Site site, double merit ) -> bool
		{
			StepRecord record;
			record.site = site;
			record.iteration = newtonIterationCount;
			record.sameChoiceSteps = phaseIteration;
			record.budget = newtonMaxIterations;
			record.merit = merit;
			record.reference = reference;
			record.target = target;
			record.meritHistory = &newtonResidualHistory;
			record.fieldHistory = &fieldHistory;
			record.dampingHistory = &dampingHistory;
			record.previous = linearisationChoiceValue;
			record.actualReduction = actualReduction;
			record.predictedReduction = predictedReduction;
			record.decisionFlips = decisionFlips;
			if ( policy->wantsStiffness() )
				stiffnessShares( unknown, record.reactionShare, record.edgeShare );
			LinearisationChoice const previous = linearisationChoiceValue;
			LinearisationChoice const choice = policy->choose( record );
			if ( choice == previous )
				return false;
			install( choice );
			phaseTarget = policy->stoppingTarget( target, reference );
			phaseIteration = 0;
			if ( previous.isPicard() && !choice.isPicard() )
				borderedPicardConvergedValue = site == StepRecord::Site::Head || site == StepRecord::Site::Stopping;
			return true;
		};

		// BorderStep::residualCollinearity's other half: the previous iterate's
		// field residual, carried so the two can be compared. A copy rather than
		// a reference because `residual` is overwritten in place every trial.
		mfem::Vector previousResidual;
		bool havePreviousResidual = false;

		// THE STALL TEST's state: how many steps in a row have been crawls --
		// see setStallLimit() -- and whether it ended the iteration.
		int crawlSteps = 0;
		int longestCrawl = 0;
		bool stalled = false;

		// THE MIRROR MAPS, ONCE PER MESH AND ONLY WHEN ASKED FOR. They refuse a
		// mesh that is not symmetric rather than projecting its asymmetry away.
		if ( upDownSymmetryWanted && potentialMirror.empty() )
			buildMirrorMaps();
		// AND THE GUESS TOO. An iterate that starts antisymmetric would have to
		// be projected back on the first accepted step anyway, and the axis and
		// null searches run BEFORE that on the initial state.
		if ( upDownSymmetryWanted )
			projectUpDown( unknown );

		// Back on the iterate, after the cold reference read them at zero.
		targetsAll( unknown, targetValues );
		// And the bordered gauge's, on the iterate as it now stands.
		if ( gaugeBordered )
			gaugeAll( unknown, gaugeConstraint );

		/// `gamma^2 sum ( w_m T_m )^2`: the targets' share of the merit, squared.
		auto targetMeritSquared = [ & ]()
		{
			double total = 0.0;
			for ( int m = 0; m < nTargets; ++m )
			{
				double const v = gamma*targetWeight( m )
				                 *targetValues[ static_cast<std::size_t>( m ) ];
				total += v*v;
			}
			return total;
		};

		/*
		 * AN INVERSE SOLVE'S LINE SEARCH JUDGES AN EXACT-PENALTY MERIT.
		 *
		 *     phi = F^2/2 + mu C,
		 *
		 * F the targets' share of augmentedNorm() and C the rest of it -- the
		 * field and every border constraint, NOT squared. The step restores
		 * the linearised constraints, so C falls at the rate C, and moves the
		 * targets at a rate g the corner's own linearisation predicts; phi
		 * descends along it whenever mu > g/C, and mu is raised to twice that
		 * and never lowered.
		 *
		 * **THE AUGMENTED NORM CANNOT BE THE MERIT HERE AND THAT IS MEASURED.**
		 * It sums the squared constraints and the squared targets with equal
		 * weight, and a step that restores the equilibrium's equations at the
		 * targets' expense need not reduce that sum: on DIII-D with one free
		 * current against 23 unreachable rows, every full step was refused and
		 * the damping sat at 2^-11 with the field residual at 6e-04 and the
		 * plasma-current row at 3.6e-03 for 60 steps. M-252. Where the targets
		 * are reachable F goes to zero with C and the two merits agree.
		 *
		 * The augmented norm still decides CONVERGENCE and drives the printed
		 * history, exactly as LineSearchMerit::Field leaves it.
		 */
		double penaltyWeight = 0.0;

		/*
		 * THE ROUND-OFF STOP, newtonStoppedAtRoundOff()'s. Newton's phase
		 * only: a Picard phase hands off at a target of its own and is not
		 * converging to anything.
		 */
		double const roundOffGate =
			std::max( newtonTolerance( newtonAbsoluteTolerance ),
			          newtonTolerance( newtonRelativeTolerance )*reference );
		bool stoppedAtRoundOff = false;
		auto roundOffMet = [ & ]( double current ) -> bool
		{
			if ( !linearisationChoiceValue.isNewton() )
				return false;
			// THE PREVIOUS STEP IS THE PREVIOUS STEP OF EITHER PHASE. A Newton
			// phase handed an iterate under the gate by a Picard phase has NOT
			// started there: exempting it as a fresh start would accept the
			// Picard iterate with no Newton step at all, which is what left
			// XPointBorder's bordered Picard route 1.1e-04 from the bordered
			// Newton's -- every warm sweep was one Picard step (M-306).
			std::size_t const length = newtonResidualHistory.size();
			double const previous = length >= 2 ? newtonResidualHistory[ length - 2 ] : -1.0;
			/*
			 * THE ULP'S WORTH OF RESIDUAL ON EVERY UNKNOWN: the field block by
			 * one ulp of each entry, and the labels psi_ax and psi_bnd and the
			 * current scale by one ulp of themselves, since they move the
			 * source the field residual is evaluated with. BOTH evaluations
			 * here, with npc->Mult() and no component refresh, rather than the
			 * perturbed one against `residual`: on iteration 0 the cold
			 * reference has left the support at the COLD state's, and the two
			 * would differ by a support and not by an ulp. The labels are put
			 * back as fieldResidual() left them.
			 */
			double ulp = 0.0;
			if ( current <= roundOffGate && previous >= 0.0 )
			{
				mfem::Vector perturbed;
				perturbByOneUlp( unknown, perturbed );
				mfem::Vector base( residual.Size() );
				mfem::Vector shifted( residual.Size() );
				double const e = static_cast<double>(
					std::numeric_limits<mfem::real_t>::epsilon() );
				npc->Mult( unknown, base );
				if ( normalisedSource )
				{
					normalisedSource->setNormalisation( s*( 1.0 + e ), sB*( 1.0 - e ) );
					if ( currentIsUnknown )
						normalisedSource->setCurrentScale( sL*( 1.0 + e ) );
				}
				npc->Mult( perturbed, shifted );
				if ( normalisedSource )
				{
					normalisedSource->setNormalisation( s, sB );
					if ( currentIsUnknown )
						normalisedSource->setCurrentScale( sL );
				}
				shifted -= base;
				ulp = shifted.Norml2();
			}
			return convergedAtRoundOff( current, previous, roundOffGate, ulp,
			                            phaseIteration >= newtonMaxIterations );
		};

		bool converged = false;
		for ( int iteration = 0; iteration <= newtonMaxIterations*phaseCount;
		      ++iteration, ++phaseIteration )
		{
			if ( linearisationChoiceValue.isPicard() )
				borderedPicardIterationCount = phaseIteration;

			double const fieldReference = residual.Norml2();
			double const norm = augmentedNorm( fieldReference, constraint,
			                                   constraintB, constraintL,
			                                   transmission, xFlux[ 0 ],
			                                   xFlux[ 1 ] );
			newtonResidualHistory.push_back( norm );
			fieldHistory.push_back( fieldReference );
			newtonIterationCount = iteration;

			/*
			 * THE SAME NUMBER, DECOMPOSED. `norm` above is the whole merit and
			 * says nothing about which constraint carries it; these are the
			 * terms of augmentedNorm() with their weights already applied, so
			 * what is printed is what the Armijo test compares. The damping and
			 * the direction are filled in at the bottom of this iteration, once
			 * the line search has run.
			 */
			{
				double modes = 0.0;
				for ( double v : transmission )
					modes += v*v;

				BorderStep record;
				record.fieldNorm = residual.Norml2();
				record.axis = gamma*constraint;
				record.boundary = gamma*constraintB;
				record.current = gamma*constraintL;
				record.exterior = gamma*std::sqrt( modes );
				record.xPoint = gamma*xScale*std::sqrt( xFlux[ 0 ]*xFlux[ 0 ]
				                                        + xFlux[ 1 ]*xFlux[ 1 ] );
				{
					double squared = 0.0;
					for ( int m = 0; m < nTargets; ++m )
					{
						double const v = targetWeight( m )
						                 *targetValues[ static_cast<std::size_t>( m ) ];
						squared += v*v;
					}
					record.targets = gamma*std::sqrt( squared );
				}
				{
					double squared = 0.0;
					for ( double v : gaugeConstraint )
						squared += v*v;
					record.gauge = gamma*std::sqrt( squared );
				}
				record.xR = xR;
				record.xZ = xZ;
				record.norm = norm;
				if ( plasmaComponentMask.active() )
				{
					record.supportComponents = plasmaComponentMask.componentCount();
					record.supportElements = plasmaComponentMask.componentNodes();
					record.supportRingElements = plasmaComponentMask.ringNodes();
				}

				/*
				 * cos( angle ) AGAINST THE PREVIOUS ITERATE'S FIELD RESIDUAL.
				 * One dot product, always on, and acted on by nothing -- see
				 * BorderStep::residualCollinearity for why measuring comes
				 * first here.
				 */
				if ( previousResidual.Size() == residual.Size()
				     && havePreviousResidual )
				{
					double const a = previousResidual.Norml2();
					double const b = residual.Norml2();
					if ( a > 0.0 && b > 0.0 )
						record.residualCollinearity =
							( previousResidual*residual )/( a*b );
				}
				previousResidual = residual;
				havePreviousResidual = true;
				borderStepHistory.push_back( record );
			}

			/*
			 * THE POLICY CHOOSES THIS STEP'S LINEARISATION, AT THE HEAD AND IN
			 * PLACE: the state has not moved, so a change here re-enters
			 * nothing and pushes no duplicate row. Asked before the stopping
			 * test, so that the bordered Picard reaching its own tolerance hands
			 * off and the test that follows is the run's: a Picard phase that
			 * happened to reach the run's own tolerance as well is a converged
			 * answer and not a handoff.
			 */
			/*
			 * THE STOPPING TEST READS THE ROUND-OFF STOP TWICE, before the
			 * policy is asked and after, as the phase ladder always has: the
			 * stop is Newton's alone (roundOffMet() is false under any other
			 * linearisation), and read once in single it changed the step a
			 * run stops at: RotatingMirror's differenced-column vacuum gauge
			 * stopped one step earlier than with the two reads.
			 */
			bool const stopping = norm <= phaseTarget || roundOffMet( norm );
			if ( ask( StepRecord::Site::Head, norm ) )
				borderStepHistory.back().handedOff = true;
			if ( stopping )
			{
				bool const requested = norm <= phaseTarget;
				if ( requested || roundOffMet( norm ) )
				{
					stoppedAtRoundOff = !requested;
					// The knots satisfy their rows, but a fold BETWEEN them would
					// give a surface two crossings: the precondition, asked of the
					// answer as the knots' start asks it of the starting iterate.
					if ( gaugeBordered )
					{
						try
						{
							countedHostRead( unknown, __LINE__ );
							tabulateMidplaneCrossing( normalisedMidplane( unknown ), midplaneRMin,
								midplaneRMax, 0.0, 1.0, static_cast<unsigned int>( nGauge - 1 ) );
						}
						catch ( std::runtime_error const &folded )
						{
							throw std::runtime_error( std::string( "meq::GradShafranovSolver::solve: "
								"the bordered midplane gauge converged on a field whose midplane "
								"fails the gauge's precondition: " ) + folded.what() );
						}
					}
					inverseTargetsMetValue = true;
					converged = true;
					break;
				}
			}
			if ( !std::isfinite( norm ) )
				break;
			if ( phaseIteration == newtonMaxIterations )
			{
				// THE BUDGET, AND IT IS A BACKSTOP. A Picard phase that runs out
				// is an expected outcome -- it is a globalisation, not a solver
				// -- so it hands off rather than failing, exactly as stage 1 of
				// Globalisation::PicardThenNewton does.
				if ( !ask( StepRecord::Site::BudgetSpent, norm ) )
					break;
				borderStepHistory.back().handedOff = true;
			}

			// AFTER THE TWO HANDOFF SITES ABOVE AND NOT WITH THE REST OF THE
			// RECORD, because this row describes the step that is about to be
			// COMPUTED while everything else in it describes the iterate the
			// step starts from. A handoff at either site above means this row's
			// step is a Newton one even though the merit above it was reached
			// under Picard. The third handoff site -- the line search finding no
			// finite trial -- is the other way round and leaves this alone: that
			// step really was computed under Picard, and it `continue`s into a
			// fresh row for the Newton retry.
			borderStepHistory.back().linearisation = fieldLinearisationChoice;
			borderStepHistory.back().choice = linearisationChoiceValue;

			bool const coupled = hasNormalisation
			                     && normalisationChoice == Normalisation::Coupled;

			// d = 1 - d( max psi_h )/d psi_ax, the corner of the border.
			//
			// EXACTLY 1 UNDER NPC and not differenced: psi is an unknown of the
			// system, so moving s moves the RESIDUAL and not psi, and G = s - psi_j
			// differentiates to 1 in s. Under the condensation psi is a function of
			// s through every element's source, so the derivative is real and has
			// to be measured.
			double const corner = 1.0;

			// b = -d( max psi_h )/d( unknown ). Essential dofs are left at zero:
			// the step does not move them, so what they would contribute is
			// multiplied by an increment that is identically zero.
			mfem::Array<int> borderDofs;
			mfem::Vector border;

			if ( axisIsPrescribed )
			{
				/*
				 * AxisConstraint::PrescribedPoint's ROW, WHICH IS psi_bnd's
				 * PRESCRIBED ROW FOR THE OTHER LABEL.
				 *
				 * G = s - psi_h( x_p ) with x_p fixed, so dG/d( unknown ) is
				 * minus the shape functions of x_p's element at x_p, on that
				 * element's potential dofs -- exact, undifferenced, and with no
				 * position term at all, because nothing about x_p depends on the
				 * unknown. That is the whole difference from the branch below,
				 * which needs the envelope theorem (and, measured, a correction
				 * to it) to say the same thing about a point that moves.
				 *
				 * FIRST, AND READ FROM THE ONCE-LOCATED ROW RATHER THAN FROM
				 * `constraintLocated`, because the cold reference above clears
				 * that flag for iteration 0. Gating this row on it would copy
				 * LocatedAxis's decoupled first step onto a constraint that has
				 * nothing to locate -- the accident the note beside the cold
				 * reference describes, inherited by a path it never applied to.
				 */
				int const m = std::min( axisPointDofs.Size(),
				                        axisPointShape.Size() );
				borderDofs.SetSize( m );
				border.SetSize( m );
				for ( int i = 0; i < m; ++i )
				{
					// SHIFTED INTO THE FULL VECTOR, as both rows below are.
					borderDofs[ i ] = blockOffsets[ 1 ] + axisPointDofs[ i ];
					border( i ) = coupled ? -axisPointShape( i ) : 0.0;
				}
			}
			else if ( constraintLocated )
			{
				/*
				 * OPTION 3's ROW, EXACT AND UNDIFFERENCED.
				 *
				 * G = s - psi~_h( x* ) - psi_c( x* ) with x* a zero of
				 * q~_h + q_c, the continuous pair of the iterate, so
				 *
				 *   dG/du = -[ dpsi~_h/du |_x* + grad psi( x* ) . d( x* )/du ].
				 *
				 * The pair is linear in the unknown, so each half is a
				 * functional of it, and locateAxisPoint() pulled both back
				 * through the interpolant's transpose. The position term does
				 * NOT vanish by the envelope theorem: grad psi~_h( x* ) is the
				 * interpolant's O( h^k ) gradient at a root of a different
				 * field, q~_h, the two being related only weakly through the
				 * mixed method's lifting of the trace jump -- cornerEntry()'s
				 * XP-3 arm says the same of q_h and psi_h. Under the default
				 * AxisRow::Adaptive it joins the row once a full step has cut
				 * the merit tenfold; without it the constraint converges
				 * linearly, 0.09 to 0.13 a step on a sharp gg' near the axis,
				 * and from the first step it broke machine-c-mast, where it is
				 * exact but the iterate is far (M-410).
				 */
				int const m = constraintValueDofs.Size();

				/*
				 * TWO HALVES, AND THE SECOND IS THE ENVELOPE TERM. The first is
				 * -dpsi~_h/du at a FIXED point, on the potential and trace dofs
				 * the interpolant reads there; the second is grad psi . d( x* )/du
				 * and lands on FLUX dofs, because x* is a root of q~_h and so
				 * moves with the flux and not with the potential.
				 * locateAxisPoint() built both at the same iterate, which is what
				 * keeps them consistent -- a row assembled from two states is the
				 * defect this file guards against elsewhere.
				 *
				 * The flux half is EMPTY at a degenerate axis, where grad q~_h
				 * cannot be inverted; the row is then the value half alone.
				 */
				int const extra = envelopeEngaged ? constraintFluxDofs.Size() : 0;
				borderDofs.SetSize( m + extra );
				border.SetSize( m + extra );
				for ( int i = 0; i < m; ++i )
				{
					// ALREADY SHIFTED INTO THE UNKNOWN by the pull-back.
					borderDofs[ i ] = constraintValueDofs[ i ];
					border( i ) = coupled ? constraintValueRow( i ) : 0.0;
				}
				for ( int i = 0; i < extra; ++i )
				{
					borderDofs[ m + i ] = constraintFluxDofs[ i ];
					// GATED ON `coupled` EXACTLY AS THE OTHER HALF IS. The flag
					// is about psi_ax being an unknown at all; with it false the
					// whole row is zero and this half must be too, or the
					// decoupled route would acquire a row it is defined not to
					// have.
					border( m + i ) = coupled ? constraintFluxRow( i ) : 0.0;
				}
			}
			else
			{
				/*
				 * ONE ENTRY, EXACT, NOT DIFFERENCED. max psi_h is the argDof'th
				 * entry of the unknown, so d( max psi_h )/d( unknown ) is the unit
				 * vector e_argDof and b is its negation. Nothing is measured, so
				 * nothing here carries a truncation error, and the 3( k + 1 )
				 * recoveries the condensation spends on this are not spent.
				 *
				 * AND argDof CAN BE -1 HERE, WHICH IS AN OUT-OF-BOUNDS READ AND
				 * WAS ONE. peakAt() sets it in its dof scan and does NOT set it
				 * on the located-axis option, which returns as soon as
				 * locateAxisPoint() succeeds. `constraintLocated` is cleared per
				 * EVALUATION, so it can read false at this point -- the residual
				 * evaluation above runs several -- while argDof still carries
				 * the -1 from a call that located. The two are out of step by
				 * construction, and this branch is the one that pays.
				 *
				 * **WHICH EVALUATION PUT THEM OUT OF STEP IS NOW KNOWN, AND IT
				 * IS THE COLD REFERENCE.** The block beside `target` above
				 * evaluates the constraint at `coldState`, where the flux and
				 * potential blocks are zero and no axis exists, so the flag
				 * comes back false for ITERATION 0 of every solve on this path
				 * and true for every iteration after it. The long comment there
				 * carries what repairing it was measured to do, which is not
				 * what it looks like from here: it costs steps AND it moves the
				 * diverted machine onto a different branch.
				 *
				 * MEASURED on examples/limited-tokamak.toml, iteration 0, under
				 * mfem::Device( "debug" ): coupled true, constraintLocated
				 * false, argDof -1, border( 0 ) = -1 -- so rowDot() read
				 * v( -1 ), eight bytes BELOW the vector, and multiplied it into
				 * the border row rather than multiplying it away.
				 *
				 * It converges anyway, and that is luck with a reason: the eight
				 * bytes below a new double[] are the allocator's size header,
				 * which reinterpreted as a double is a denormal of order 1e-318.
				 * The row was therefore already zero to every digit that matters,
				 * which is why an EMPTY row is the conservative repair -- rowDot()
				 * returns exactly 0.0 for an empty row, and no converged number
				 * moves. Under a Device the same read is a guarded page and a
				 * hard fault, which is how it was found at all.
				 *
				 * WHAT IS NOT SETTLED IS WHETHER THIS BRANCH SHOULD FIRE ON THE
				 * LOCATED PATH AT ALL, and it is now measured rather than only
				 * suspected. The row it wants is the one the `constraintLocated`
				 * branch above builds; a zero row decouples the border, leaving
				 * step[ 0 ] = -constraint/corner, which is what every solve on
				 * this path does at iteration 0. Making the flag and argDof
				 * describe the same evaluation changes the Jacobian, and on the
				 * diverted machine it changes which EQUILIBRIUM is reported --
				 * see the comment beside `target` above for the numbers. It is
				 * a branch-selection decision rather than a bug fix.
				 */
				if ( argDof < 0 )
				{
					borderDofs.SetSize( 0 );
					border.SetSize( 0 );
				}
				else
				{
					borderDofs.SetSize( 1 );
					borderDofs[ 0 ] = argDof;
					border.SetSize( 1 );
					border( 0 ) = coupled ? -1.0 : 0.0;
				}
			}

			// LAST, and after the source is put back to s: every difference above
			// ran a residual evaluation of its own, and the gradient is what leaves
			// the factored local blocks the backsolves below are entitled to. That
			// ordering is load bearing under the condensation, where the
			// differences run local solves that overwrite exactly those blocks; it
			// is kept under NPC because it is the right thing to write either way.
			// BOTH NORMALISATIONS, AND THE SECOND ONE WAS MISSING UNTIL
			// 2026-09-06. The one-argument overload forwards to
			// setNormalisation( psi_ax, 0 ), so this silently ZEROED psi_bnd for
			// the rest of the iteration -- and the NPC Jacobian immediately
			// below, and every plasma-current assembly further down, were built
			// against Psi = psi/psi_ax on a support of { psi > 0 } instead of
			// the iterate's own. Measured before the repair: the Newton
			// direction failed to solve its own linearised system by 109%, and
			// the current constraint came out with the OPPOSITE SIGN, so the
			// right-hand side drove the profile scale the wrong way and no
			// damping was a descent direction. Inert wherever psi_bnd = 0, which
			// is every fixed-boundary case in this tree -- which is why it
			// survived FB-3.
			if ( normalisedSource )
				normalisedSource->setNormalisation( s, sB );

			/*
			 * EVERY BACKSOLVE OF THIS STEP GOES THROUGH ONE ArrayMult, BECAUSE
			 * THEY ALL SHARE ONE JACOBIAN.
			 *
			 * The bordered step needs J^-1 applied to the residual and to each
			 * border column -- psi_ax's, psi_bnd's, the prescribed current's and
			 * the N exterior modes' -- and every one of them is against the SAME
			 * factorisation, the one GetGradient() has just left behind. XP-3's
			 * two columns are the exception and cost nothing at all; see
			 * columnZ() below for why they are exactly zero.
			 *
			 * mfem::DarcyNPCSolver::ArrayMult() is the entry point for precisely
			 * that case, and MEQ is what it was built for. One pass over the mesh
			 * in NPCReduce(), one call to the trace solver's own ArrayMult(), one
			 * pass back in NPCRecover(). What is saved is the TRAVERSAL --
			 * GetElementFaces(), GetFaceElements(), GetCtFaceMatrix(),
			 * GetFaceVDofs() and the gathers run once instead of once per column
			 * -- plus, since PardisoSolver overrides ArrayMult and is the default
			 * trace solver wherever MFEM_USE_MKL_PARDISO is set, one walk of the
			 * factors instead of K. The arithmetic on any one column is unchanged.
			 *
			 * SO THIS IS A TRAVERSAL SAVING AND NOT A DIFFERENT METHOD, and the
			 * agreement it owes is to ROUND-OFF and not bitwise: with LAPACK the
			 * dense products become GEMM where the single-vector route had GEMV.
			 * Do not write a bitwise assertion here; a build without LAPACK would
			 * pass it and this one would not.
			 *
			 * THE QUEUE IS WHAT LETS THE COLUMNS STAY WHERE THEY ARE ASSEMBLED.
			 * columnL and columnB are built two hundred lines below, after the
			 * lambdas the dense elimination needs, and hoisting their assembly up
			 * here to group the solves would carry assemblePlasmaCurrent() across
			 * refreshPlasmaComponent() -- a change of SUPPORT, not a reordering of
			 * arithmetic. Queueing the solve instead defers J^-1 alone and leaves
			 * every assembly at the line it was written on.
			 *
			 * Single-vector under the condensation, which has no blocked route of
			 * its own: `queue` then solves and syncs immediately, which is what
			 * that path did before there was a queue.
			 */
			mfem::Array<mfem::Vector const *> borderRhs;
			mfem::Array<mfem::Vector *> borderOut;

			/*
			 * WHETHER THE FLUSH BELOW LEAVES ITS OUTPUTS WHERE IT FOUND THEM --
			 * DEVICE-PLAN.md ITEM 4, AND THE LAST LINK OF ITEM 6.
			 *
			 * The funnel in `flush()` is the one place the solved columns come
			 * to the host, and it exists because everything after it was host
			 * arithmetic. Once `dotAll()` takes the contractions that is no
			 * longer true, and funnelling then costs 12.5 MB a run on this case,
			 * paid to put data on the host that the next thing to read it will
			 * push straight back.
			 *
			 * **THE ROUTE HAS TO BE DECIDED BEFORE THE FLUSH, WHICH IS WHY THIS
			 * IS A FLAG AND NOT A PREDICATE.** Item 4's gate asks
			 * `DeviceIsValid()` of the columns, and the funnel is what makes
			 * that false -- so asking after the flush can only ever answer no,
			 * which is a cycle and not a measurement. What CAN be asked
			 * beforehand is whether the device route will be ELIGIBLE: a
			 * Device, and the mirrors for whichever compressed rows exist,
			 * none of which depend on where any data is.
			 *
			 * Set false here so every flush before the last -- the one the
			 * differenced `psi_bnd` column forces, which has a residual
			 * evaluation after it -- keeps today's behaviour exactly.
			 */
			bool keepColumnsResident = false;
			auto queue = [ & ]( mfem::Vector const &rhs, mfem::Vector &out )
			{
				borderRhs.Append( &rhs );
				borderOut.Append( &out );
			};

			/*
			 * THE FLUSH, AND THE SOLVE OUTPUTS COME BACK TO THE HOST AT IT.
			 *
			 * One ArrayMult applies the one factored Jacobian to every column
			 * queued since the last flush. Empty under the condensation, where
			 * `queue` has already solved each column as it arrived, so this is
			 * inert there.
			 *
			 * Everything the dense elimination does afterwards is host
			 * arithmetic: rowDot()'s dot products, the bordered matrix,
			 * DenseMatrixInverse, the backtracking. All of it reads these vectors
			 * through operator(), which is RAW -- it neither syncs nor
			 * invalidates -- while a trace solve under an mfem::Device can leave
			 * its output device-resident.
			 *
			 * SYNCING AT THE PRODUCER AND NOT AT EACH READER IS THE POINT. The
			 * readers are many, they are spread over two hundred lines, and they
			 * are easy to add to; the producer is this one call and it is where
			 * the device boundary actually is. Syncing per reader is how a defect
			 * like this gets half fixed -- each fix moves
			 * mfem::Device( "debug" )'s fault forward to the next unsynced read
			 * and looks like progress. Blocking the solves is what turned four
			 * producers into one, which is the incidental half of what ArrayMult
			 * bought here.
			 *
			 * Inert with no Device configured, which is every build that has not
			 * asked for one on the command line.
			 */
			auto flush = [ & ]()
			{
				if ( borderRhs.Size() == 0 )
					return;
				/*
				 * TIMED AS THE TRAVERSAL ALONE, BY SUBTRACTING THE TRACE SOLVE
				 * THAT HAPPENS INSIDE IT.
				 *
				 * `TimedSolver` wraps the TRACE solver, so the seconds it adds
				 * during this call are exactly the middle of NPCReduce -> solve
				 * -> NPCRecover. Taking the difference leaves the two element
				 * loops, which is the quantity worth a leg: they are
				 * `O( elements x columns )`, they carry no `omp parallel`, and
				 * until they had a name they were the bulk of a remainder that
				 * GREW with the thread count. See StepProfile.
				 */
				double const t0 = profileNow();
				double const c0 = profileCpuNow();
				double const traceBefore = profile.traceSolveSeconds;
				double const traceCpuBefore = profile.traceSolveCpuSeconds;
				/*
				 * THE OUTPUTS ARE MADE DEVICE-VALID BEFORE THE SOLVE WRITES THEM,
				 * OR THE SOLVE DOWNLOADS THEM.
				 *
				 * `DarcyNPCSolver::ArrayMult()` writes each column's three blocks
				 * on the device -- NPCRecover is a kernel -- through a
				 * BlockVector over `Y[ j ]`, then calls `SyncFromBlocks()`, which
				 * makes every BLOCK match its BASE. A base that is host-valid,
				 * which a freshly declared `mfem::Vector v( n )` is, therefore
				 * copies every block down: fourteen columns a Newton step on
				 * `machine-f-diiid`, 140 MB over its run, invisible to MEQ's own
				 * counter because it happens inside the library.
				 * `Write()` costs nothing -- it allocates the device copy if
				 * needed and marks it the live one -- and the blocks then have
				 * nothing to catch up to.
				 */
				if ( keepColumnsResident )
					for ( int i = 0; i < borderOut.Size(); ++i )
					{
						borderOut[ i ]->UseDevice( true );
						borderOut[ i ]->Write();
					}
				if ( stageChecksumWanted() )
				{
					stageChecksum( "border.state", unknown );
					for ( int i = 0; i < borderRhs.Size(); ++i )
						stageChecksum( "border.rhs", *borderRhs[ i ] );
				}
				npcLinear.ArrayMult( borderRhs, borderOut );
				if ( darcy && darcy->GetHybridization() )
					profile.elementColours = std::max( profile.elementColours,
						darcy->GetHybridization()->GetNumElementColours() );
				profile.npcTraversalSeconds += profileNow() - t0
					- ( profile.traceSolveSeconds - traceBefore );
				profile.npcTraversalCpuSeconds += profileCpuNow() - c0
					- ( profile.traceSolveCpuSeconds - traceCpuBefore );
				++profile.npcTraversalCalls;
				/*
				 * THE COLUMNS LEAVE THE SOLVE WHERE IT WROTE THEM. With the
				 * outputs device-valid going in, `ArrayMult()`'s
				 * `SyncFromBlocks()` has nothing to download, and the dense fill
				 * below contracts them on the device. Without a Device, or with
				 * keepColumnsResident false, they are host vectors exactly as
				 * before and the funnel below moves nothing. M-238.
				 */
				if ( stageChecksumWanted() )
					for ( int i = 0; i < borderOut.Size(); ++i )
						stageChecksum( "border.column", *borderOut[ i ] );
				/*
				 * AND THE FUNNEL IS SKIPPED WHERE THE CONSUMER IS A KERNEL.
				 * See `keepColumnsResident` for why the route is decided
				 * before this call rather than asked of the data after it.
				 * **A FALLBACK IS STILL SAFE**: if `dotAll()` declines after
				 * all, the host route's `CompressedRows::gather()` opens with
				 * `v.HostRead()`, so it funnels for itself -- it pays the
				 * crossing this skipped, which is the right cost for a path
				 * nobody wanted.
				 */
				if ( !keepColumnsResident )
					for ( int i = 0; i < borderOut.Size(); ++i )
						countedHostRead( *borderOut[ i ], __LINE__ );
				/*
				 * AND THE RIGHT-HAND SIDES GO BACK TO WHOEVER WRITES THEM ON
				 * THE HOST. `ArrayMult()` reads each column through a
				 * BlockVector over it, on the device, and an alias's device
				 * read protects its host range under the debug backend without
				 * telling the base, whose flags still say host-valid. The next
				 * writer of `residual` is the host element loop inside
				 * `DarcyNPCOperator::Mult()` whenever the device integrand is
				 * not in use -- always, on a build whose device files are host
				 * stubs -- and it copies into the protected page. Asked only of
				 * a column whose host copy is valid, so this moves no data on
				 * any backend; it is the hand-back this file makes after every
				 * device read.
				 */
				for ( int i = 0; i < borderRhs.Size(); ++i )
					if ( borderRhs[ i ]->GetMemory().HostIsValid() )
						borderRhs[ i ]->HostRead();
				borderRhs.SetSize( 0 );
				borderOut.SetSize( 0 );
			};

			/*
			 * THE FOLD, IF THIS STEP TAKES ONE -- setBorderFolding() has the
			 * argument. Decided AFTER the support refresh below and BEFORE the
			 * gradient is assembled, because kappa's magnitude is the source's
			 * reaction term at the folded dof, and that is zero on an element
			 * the fill has not reached: read against the previous evaluation's
			 * mask it is the wrong number, and on the first step of a filled
			 * solve -- whose previous mask is the cold reference's, taken at
			 * zero flux -- it is zero, which skips the fold on one route and
			 * not the other. Measured, with the decision taken before the
			 * refresh: PlasmaConnectivity's confined control, started at
			 * psi_ax = 0.2, folded its first step under one connectivity
			 * choice and not under the other, and
			 * two runs that are otherwise bit-identical reached one equilibrium
			 * in 5 steps and in 6.
			 */
			bool foldActive = false;
			int foldIndex = -1;
			auto prepareFold = [ & ]()
			{
				if ( !borderFoldingWanted || nBorders + nModes + nGauge != 1
				     || !coupled || inverseSolve || sourceIntegrator == nullptr
				     || linearisationChoiceValue.reaction != 1.0 || linearisationChoiceValue.edge != 1.0
				     || borderDofs.Size() == 0 )
					return;

				/*
				 * b_p IS THE ROW ON ONE ELEMENT'S POTENTIAL DOFS, which is what
				 * makes `kappa e_j b_p^T` element-local: the element holding
				 * the row's largest potential entry. The potential space is
				 * discontinuous, so a dof has exactly one element. Everything
				 * else -- the flux half, the trace dofs and the neighbours'
				 * potential dofs the located axis's vertex means reach -- is
				 * b_q and travels as eta: the algebra is exact for any split.
				 */
				int element = -1;
				double largest = 0.0;
				for ( int i = 0; i < borderDofs.Size(); ++i )
				{
					int const at = borderDofs[ i ];
					if ( at < blockOffsets[ 1 ] || at >= blockOffsets[ 2 ]
					     || !( std::abs( border( i ) ) > largest ) )
						continue;
					largest = std::abs( border( i ) );
					element = potentialFes->GetElementForDof( at - blockOffsets[ 1 ] );
				}
				if ( element < 0 )
					return;

				mfem::Array< int > dofs;
				potentialFes->GetElementDofs( element, dofs );
				mfem::Vector row( dofs.Size() );
				row = 0.0;
				for ( int i = 0; i < borderDofs.Size(); ++i )
				{
					int const at = borderDofs[ i ];
					if ( at < blockOffsets[ 1 ] || at >= blockOffsets[ 2 ]
					     || potentialFes->GetElementForDof( at - blockOffsets[ 1 ] ) != element )
						continue;
					row( potentialFes->GetLocalDofForDof( at - blockOffsets[ 1 ] ) )
						+= border( i );
				}

				// j: the largest entry of the row, so the fold is applied where
				// the constraint is most sensitive to the field.
				int j = -1;
				for ( int i = 0; i < row.Size(); ++i )
					if ( row( i ) != 0.0
					     && ( j < 0 || std::abs( row( i ) ) > std::abs( row( j ) ) ) )
						j = i;
				if ( j < 0 )
					return;

				// kappa's magnitude: a thousand times this element's own reaction
				// term at j, from the integrator whose block the fold is added to -- the
				// centre of the window setBorderFolding() derives. Zero -- an
				// element the fill dropped, or a source with no psi dependence
				// there -- means there is no scale to fold at, and the step is
				// the plain one.
				mfem::IsoparametricTransformation transformation;
				mesh.GetElementTransformation( element, &transformation );
				mfem::Array<int> elementAt( dofs.Size() );
				for ( int i = 0; i < dofs.Size(); ++i )
					elementAt[ i ] = blockOffsets[ 1 ] + dofs[ i ];
				mfem::Vector elfun;
				entriesAt( unknown, elementAt, elfun, __LINE__ );
				mfem::DenseMatrix reaction;
				sourceIntegrator->AssembleElementGrad( *potentialFes->GetFE( element ),
				                                       transformation, elfun, reaction );
				double const scale = std::abs( reaction( j, j ) );
				if ( !( scale > 0.0 ) || !std::isfinite( scale ) )
					return;

				double const kappa = foldSign*borderFoldScale*scale/std::abs( row( j ) );
				foldElement = element;
				foldCorrection.SetSize( dofs.Size() );
				foldCorrection = 0.0;
				for ( int i = 0; i < dofs.Size(); ++i )
					foldCorrection( j, i ) = kappa*row( i );

				// Built on the host, where the 2 x 2's dots read them too;
				// under a Device the copies may land device-valid first.
				foldIndex = blockOffsets[ 1 ] + dofs[ j ];
				// The copies run where their sources are, and the one entry is
				// changed there too; the host route is for a run with no Device.
				foldY = residual;
				if ( !setEntryOnDevice( foldY, foldIndex, kappa*constraint, true ) )
				{
					countedHostReadWrite( foldY, __LINE__ );
					foldY( foldIndex ) += kappa*constraint;
				}
				foldZ = column;
				if ( !setEntryOnDevice( foldZ, foldIndex, kappa*corner, true ) )
				{
					countedHostReadWrite( foldZ, __LINE__ );
					foldZ( foldIndex ) += kappa*corner;
				}
				foldE = 0.0;
				if ( !setEntryOnDevice( foldE, foldIndex, kappa, false ) )
				{
					countedHostReadWrite( foldE, __LINE__ );
					foldE( foldIndex ) = kappa;
				}
				foldActive = true;
			};

			{
				// The same support the residual was evaluated at. See
				// fieldResidual above -- including when that is the FROZEN one,
				// which is the whole point: a Jacobian assembled on a different
				// support from its residual is the defect this guards, one
				// level up from the moving support itself.
				if ( !plasmaSupportFrozenValue )
					refreshPlasmaComponent( unknown );
				// The support this step is assembled on, read here rather than
				// where the record was opened: that one is the mask of the last
				// evaluation, which on the first step is the cold reference's.
				if ( plasmaComponentMask.active() )
				{
					borderStepHistory.back().supportComponents =
						plasmaComponentMask.componentCount();
					borderStepHistory.back().supportElements =
						plasmaComponentMask.componentNodes();
					borderStepHistory.back().supportRingElements =
						plasmaComponentMask.ringNodes();
				}
				prepareFold();
				// The queue is consumed by the next NPCGradient() alone. It is
				// emptied first so that one left behind by a gradient that
				// threw never reaches this one.
				mfem::DarcyHybridization &hybridization = *darcy->GetHybridization();
				hybridization.ClearNextGradientCorrections();
				if ( foldActive )
					hybridization.AddNextGradientCorrection( foldElement, foldCorrection );
				double const tg = profileNow();
				double const cg = profileCpuNow();
				mfem::Operator &jacobian = npc->GetGradient( unknown );
				profile.gradientSeconds += profileNow() - tg;
				profile.gradientCpuSeconds += profileCpuNow() - cg;
				++profile.gradientCalls;
				npcLinear.SetOperator( jacobian );
				if ( foldActive )
				{
					queue( foldY, y );
					queue( foldZ, z );
					queue( foldE, foldSolved );
				}
				else
				{
					queue( residual, y );
					queue( column, z );
				}
			}

			for ( int mode = 0; mode < nModes; ++mode )
				queue( exteriorColumns[ static_cast<std::size_t>( mode ) ],
				       exteriorZ[ static_cast<std::size_t>( mode ) ] );

			// IV-3's: constant columns, so they queue with the exterior ones
			// and cost a backsolve each in the same blocked pass.
			for ( int k = 0; k < nFree; ++k )
				queue( coilColumns[ static_cast<std::size_t>( k ) ],
				       coilZ[ static_cast<std::size_t>( k ) ] );

			/*
			 * THE BORDERED GAUGE'S K, at the table and normalisation in force --
			 * both set above, and the support the residual was taken on. The
			 * columns are element loops into vectors, so they queue with the
			 * rest; the rows are the covector of psi( R_0k, 0 ) on the state and
			 * the field's own dpsi/dR there, the derivative of the same sum.
			 */
			if ( gaugeBordered )
			{
				if ( !assembleGaugeColumns( unknown, *gaugeBasis, gaugeR, gaugeColumns ) )
					throw std::logic_error( "meq::GradShafranovSolver::solve: the source's "
						"crossingDerivatives() refused inside the plasma" );
				// UNDER A tau THAT FOLLOWS THE REACTION the face term moves with
				// the crossings too, through dF/dpsi: its share is assembled
				// beside the domain term's.
				if ( reactionStabilization
				     && !addReactionFaceGaugeColumns( unknown, *gaugeBasis, gaugeR, gaugeColumns ) )
					throw std::logic_error( "meq::GradShafranovSolver::solve: the source's "
						"crossingDerivatives() refused on a face" );
				// BorderColumn::Differenced, the control: each knot's column
				// from two residuals, after a flush, as the normalisation
				// column's is and for its reason. The analytic columns above
				// still ran, so a source that cannot answer is refused alike.
				if ( borderColumnChoice == BorderColumn::Differenced )
				{
					flush();
					mfem::Vector minus( unknown.Size() );
					for ( int k = 0; k < nGauge; ++k )
					{
						std::size_t const at = static_cast<std::size_t>( k );
						double const saved = gaugeR[ at ];
						double const h = knotDifferenceStep( saved );
						gaugeR[ at ] = saved + h;
						installGauge();
						fieldResidual( unknown, s, gaugeColumns[ at ] );
						gaugeR[ at ] = saved - h;
						installGauge();
						fieldResidual( unknown, s, minus );
						gaugeR[ at ] = saved;
						installGauge();
						gaugeColumns[ at ] -= minus;
						gaugeColumns[ at ] /= 2.0*h;
					}
				}
				MidplaneField const field = midplaneFieldOf( unknown );
				for ( int k = 0; k < nGauge; ++k )
				{
					std::size_t const at = static_cast<std::size_t>( k );
					double psi = 0.0;
					if ( !midplaneCovector( gaugeR[ at ], gaugeRowDofs[ at ], gaugeRowWeights[ at ] )
					     || !field( gaugeR[ at ], psi, gaugeSlope[ at ] ) )
						throw std::runtime_error( "meq::GradShafranovSolver::solve: the midplane "
							"gauge's knot " + std::to_string( k ) + " is off the midplane" );
					gaugeZ[ at ].SetSize( n );
					queue( gaugeColumns[ at ], gaugeZ[ at ] );
				}
			}

			/*
			 * THE BORDERED ELIMINATION, IN ITS GENERAL FORM.
			 *
			 * The system Newton solves is
			 *
			 *     [ J   C ] [ dx ]     [ -R ]
			 *     [ B   D ] [ dp ]  =  [ -G ]
			 *
			 * with p the border unknowns -- psi_ax, psi_bnd and the N exterior
			 * coefficients -- C their columns, B their rows and D the corner.
			 * Eliminating dx = -( y + sum_j dp_j z_j ) with y = J^-1 R and
			 * z_j = J^-1 c_j leaves a dense system of the border's own size:
			 *
			 *     M dp = f,    M_ij = D_ij - b_i . z_j,   f_i = b_i . y - G_i
			 *
			 * ONE FACTORISATION AND ONE BACKSOLVE PER BORDER, which is the whole
			 * argument for putting the coupling here rather than solving N + 1
			 * separate problems and adding them: superposition is exact only
			 * while the problem is linear, and a plasma source is not.
			 *
			 * THE SCALAR CASE IS KEPT SEPARATE AND THAT IS DELIBERATE. With one
			 * border the dense route would compute the same quotient by a
			 * different sequence of roundings, and HighBetaConvergence asserts
			 * psi_ax to every digit it printed before this generalisation
			 * existed. A refactor that moves the last bit of a published number
			 * is a refactor that has to be argued about; keeping the division is
			 * cheaper than the argument.
			 */
			// The bordered gauge's K last, at gaugeBase onward.
			int const gaugeBase = nBorders + nModes;
			int const nBorderTotal = gaugeBase + nGauge;
			auto isGaugeRow = [ & ]( int i )
			{
				return i >= gaugeBase && i < nBorderTotal;
			};
			std::vector<double> step( static_cast<std::size_t>( nBorderTotal ), 0.0 );
			// IV-3: the step in each free circuit current, in amperes.
			std::vector<double> currentStep( static_cast<std::size_t>( nFree ), 0.0 );
			// Whether this iterate is a least-squares stationary point whose
			// targets cannot be met; see the inverse corner below.
			bool bestFitReached = false;
			// The exact-penalty merit's value here and its slope along the
			// step; see penaltyWeight.
			double penaltyMerit = 0.0;
			double penaltySlope = 0.0;

			/*
			 * THE ELEVEN ROWS THAT WALKED THE WHOLE VECTOR ARE COMPRESSED, AND
			 * THEIR GATHERS ARE HOISTED OUT OF THE ELIMINATION'S INNER LOOP.
			 *
			 * Of the fifteen border rows on the shipped machine case four are
			 * already short -- psi_ax over one element's trace dofs, psi_bnd
			 * through limiterValue(), XP-3's two over one element's flux dofs --
			 * and eleven walked all 109,200 entries: the current row and the ten
			 * exterior modes. Both are held on their support alone, and a
			 * BorderGather is a column already restricted to those two supports,
			 * so the elimination gathers each column ONCE rather than once per
			 * row. Passing none is legal and means "gather it yourself".
			 */
			struct BorderGather
			{
				std::vector<double> transmission;
				std::vector<double> current;
			};
			std::vector<double> rowGatherScratch;

			/*
			 * b_i . v, for each border row.
			 *
			 * **THIS DISPATCH HAS A DEVICE TWIN AND THE TWO MUST MOVE
			 * TOGETHER.** The dense fill's device route builds a meq::RowView
			 * per row by the same branches in the same order -- psi_ax,
			 * psi_bnd, XP-3's two, the current, the modes -- with this
			 * function's signs folded into its weights. A row added here and
			 * not there is a border the device fill contracts against the
			 * wrong weights, and DeviceParity's forced arm is what says so.
			 */
			auto rowDot = [ & ]( int i, mfem::Vector const &v,
			                     BorderGather const *pre = nullptr )
			{
				/*
				 * AND THE FUNNEL SYNCS TOO, WHICH IS BELT AND BRACES AND IS
				 * HERE BECAUSE THE PRODUCER LIST ABOVE WAS NOT COMPLETE.
				 *
				 * Syncing at the producer is the right instinct and it is not
				 * sufficient on its own: the vectors reaching this lambda come
				 * from six `Mult` call sites and four accessors, and a sync
				 * placed at each is a list that has to be kept correct as the
				 * border grows. This lambda is the ONE place all of them are
				 * read on the host, so a sync here cannot be outgrown by a new
				 * border row.
				 *
				 * Measured, and the reason the comment is this long: with the
				 * producer syncs alone, mfem::Device( "debug" ) still faulted
				 * on the first line of this function's body. Every HostRead()
				 * is a no-op when the buffer is already host-valid and when no
				 * Device is configured, so the duplication costs a branch and
				 * buys the property that this cannot silently rot.
				 *
				 * AND THE DOF ARRAY IS DEVICE STATE TOO, WHICH IS THE HALF
				 * THAT IS EASY TO MISS. `borderDofs` is an mfem::Array<int>
				 * and reads like indexing metadata rather than like data --
				 * but MFEM's device-aware vector operations take dof arrays by
				 * `Array::Read( use_dev )`, so an array handed to one of them
				 * comes back device-valid, and Array::operator[] is as raw as
				 * Vector::operator(). With `v` and `border` both synced this
				 * line still faulted, and `borderDofs[ j ]` was what was left.
				 */
				countedHostRead( v, __LINE__ );
				countedHostRead( border, __LINE__ );
				countedHostRead( borderDofs, __LINE__ );

				// The bordered gauge's: psi( R_0k, 0 )'s covector, exact since
				// that psi is linear in the state.
				if ( isGaugeRow( i ) )
				{
					std::size_t const at = static_cast<std::size_t>( i - gaugeBase );
					std::vector<int> const &dofs = gaugeRowDofs[ at ];
					std::vector<double> const &weights = gaugeRowWeights[ at ];
					double total = 0.0;
					for ( std::size_t j = 0; j < dofs.size(); ++j )
						total += weights[ j ]*v( dofs[ j ] );
					return total;
				}

				if ( i == 0 )
				{
					double total = 0.0;
					for ( int j = 0; j < borderDofs.Size(); ++j )
						total += border( j )*v( borderDofs[ j ] );
					return total;
				}
				if ( boundaryFluxIsUnknown && i == boundaryIndex )
					return coupled ? -limiterValue( v, false ) : 0.0;
				if ( isXPointRow( i ) )
				{
					/*
					 * XP-3's ROW, AND IT IS EXACT AND UNDIFFERENCED FOR THE
					 * SAME REASON -e_j IS: q is an unknown of the system under
					 * NPC, so d q_h( x )/d( unknown ) is this element's shape
					 * functions on its own flux dofs and nothing else.
					 *
					 * AND IT IS NOT GATED ON `coupled`. That flag is about
					 * psi_ax being an unknown or held fixed; q_h( x ) = 0 is a
					 * statement about the field, true either way.
					 *
					 * The minus undoes DarcyForm's -q, as refreshXPoint() does
					 * for the value -- so the two are consistent, which is the
					 * thing a sign error here would break silently: a border
					 * that is right in magnitude and wrong in sign does not
					 * diverge, it fails to converge.
					 */
					mfem::Array<int> const &dofs =
						( i == xPointIndex ) ? xFluxDofsR : xFluxDofsZ;
					countedHostRead( dofs, __LINE__ );
					countedHostRead( xFluxShape, __LINE__ );
					double total = 0.0;
					for ( int j = 0; j < dofs.Size() && j < xFluxShape.Size(); ++j )
						total -= xFluxShape( j )*v( dofs[ j ] );
					return total;
				}
				if ( currentIsUnknown && i == currentIndex )
				{
					// The row lives on the potential dofs of the elements the
					// plasma fill reached and is exactly zero everywhere else,
					// so the sum below has the same terms in the same ascending
					// order as the walk over all n it replaces.
					if ( pre )
						return currentRows.dot( 0, pre->current );
					return currentRows.dot( 0, v, rowGatherScratch );
				}

				int const mode = i - nBorders;
				if ( pre )
					return transmissionRows.dot( mode, pre->transmission );
				return transmissionRows.dot( mode, v, rowGatherScratch );
			};

			// The corner block, row by row.
			auto cornerEntry = [ & ]( int i, int j )
			{
				/*
				 * THE BORDERED GAUGE'S CORNER. Row k reads its own knot -- through
				 * psi( R_0k, 0 ), whose slope is dpsi/dR there -- and the two
				 * labels through Psi_k's flux, and nothing else; and no other row
				 * reads a knot, since the current row, the one that would, is
				 * refused beside this gauge.
				 */
				if ( isGaugeRow( i ) )
				{
					std::size_t const at = static_cast<std::size_t>( i - gaugeBase );
					double const knot = gaugeBasis->knot( at );
					if ( j == i )
						return gaugeSlope[ at ];
					if ( j == 0 )
						return -knot;
					if ( boundaryFluxIsUnknown && j == boundaryIndex )
						return -( 1.0 - knot );
					return 0.0;
				}
				if ( isGaugeRow( j ) )
					return 0.0;
				if ( i < nBorders || j < nBorders )
				{
					// THE CURRENT ROW IS NOT DIAGONAL. int F/R depends on
					// psi_ax and psi_bnd explicitly, through the normalisation
					// the profiles are evaluated at, so it has entries against
					// both. Leaving them out does not move the answer -- it
					// costs the quadratic rate, and it was measured doing
					// exactly that: a clean geometric contraction of about 0.8
					// per step where Newton should be quadratic.
					if ( currentIsUnknown && i == currentIndex && i != j )
					{
						if ( j == 0 )
							return currentAgainstAxis;
						if ( boundaryFluxIsUnknown && j == boundaryIndex )
							return currentAgainstBoundary;
						// int F/R has no entry against ( R_X, z_X ): the
						// X-point reaches the source only through psi_bnd,
						// which is the column above.
						return 0.0;
					}

					/*
					 * XP-3's CORNER, AND IT IS THE ONE BLOCK THIS SYSTEM HAS
					 * THAT IS NOT DIAGONAL, A SENSITIVITY OR A UNIT.
					 *
					 *   d q_i( x )/d x_j      = grad q, this element's own
					 *   d psi_h( x )/d x_j    = grad psi_h, the same
					 *
					 * The obvious expectation is that the first of these is
					 * inexact -- "there is no solved variable for
					 * grad q" -- and that is a statement about approximating
					 * the CONTINUOUS Hessian. What Newton needs is the
					 * derivative of the DISCRETE residual, and q_h is a
					 * polynomial on this element, so its gradient here is exact
					 * arithmetic. See setXPointBoundary().
					 *
					 * The psi_bnd row's two entries are NOT R q. psi_h and q_h
					 * are separate solved fields whose identity is only weak, so
					 * the row wants the potential's own derivative and gets it.
					 * They vanish AT a converged X-point either way, which is
					 * exactly why writing them costs nothing and leaving them
					 * out would be invisible until the rate was measured.
					 */
					if ( isXPointRow( i ) )
						return isXPointRow( j )
						       ? xFluxJacobian[ i - xPointIndex ][ j - xPointIndex ]
						       : 0.0;
					if ( boundaryFluxIsUnknown && i == boundaryIndex
					     && isXPointRow( j ) )
						return -xPotentialGradient[ j - xPointIndex ];

					if ( i != j )
						return 0.0;
					if ( i == 0 )
						return corner;
					// d( int F/R )/d( scale ) = ( int F/R )/scale, F being
					// linear in it. Not 1, which is psi_bnd's corner.
					if ( currentIsUnknown && i == currentIndex )
						return sL != 0.0 ? currentIntegral/sL : 0.0;
					return 1.0;
				}
				return i == j
				       ? exteriorCoupling->blockEntry(
				             ExteriorDtN::firstMode() + i - nBorders )
				       : 0.0;
			};

			// The constraint residual, row by row.
			auto constraintAt = [ & ]( int i )
			{
				if ( isGaugeRow( i ) )
					return gaugeConstraint[ static_cast<std::size_t>( i - gaugeBase ) ];
				if ( i == 0 ) return constraint;
				if ( boundaryFluxIsUnknown && i == boundaryIndex ) return constraintB;
				// UNSCALED, where the augmented norm scales it. The equation is
				// q = 0 and a scale here would be a row scaling of the dense
				// system, which changes the step rather than only the yardstick.
				if ( isXPointRow( i ) ) return xFlux[ i - xPointIndex ];
				if ( currentIsUnknown && i == currentIndex ) return constraintL;
				return transmission[ static_cast<std::size_t>( i - nBorders ) ];
			};

			// z_j, the backsolved column.
			auto columnZ = [ & ]( int j ) -> mfem::Vector const &
			{
				if ( isGaugeRow( j ) )
					return gaugeZ[ static_cast<std::size_t>( j - gaugeBase ) ];
				if ( j == 0 ) return z;
				if ( boundaryFluxIsUnknown && j == boundaryIndex ) return zB;
				/*
				 * XP-3 COSTS NO BACKSOLVE AT ALL, AND THIS ZERO IS WHERE THAT
				 * SHOWS. c_j = dR/dp_j, and the field residual does not contain
				 * ( R_X, z_X ): they reach it only through psi_bnd, whose column
				 * is zB above. So z_j = J^-1 0 = 0 exactly, not approximately --
				 * the system grows from ( N + 2 ) to ( N + 4 ) in the dense
				 * corner alone, and the trace solve is untouched.
				 */
				if ( isXPointRow( j ) ) return xZeroColumn;
				if ( currentIsUnknown && j == currentIndex ) return zL;
				return exteriorZ[ static_cast<std::size_t>( j - nBorders ) ];
			};

			if ( currentIsUnknown )
			{
				/*
				 * THE CURRENT CONSTRAINT, ALL THREE PIECES ANALYTIC.
				 *
				 *   G_I    = int F/R - mu0 I_p        the constraint
				 *   dR/dL  = ( source term )/L        F is LINEAR in the scale
				 *   dG/dx  = int ( dF/dpsi )/R phi_j  a covector on the potential
				 *   dG/dL  = ( int F/R )/L            for the same linearity
				 *
				 * None of it is differenced, which is the whole reason this is
				 * cheap: prescribing the current costs one more backsolve and
				 * three element loops, not a second factorisation.
				 */
				currentIntegral = assemblePlasmaCurrent( unknown );
				constraintL = currentIntegral - targetMuZeroCurrent;
				assembleCurrentColumn( unknown, columnL );
				assembleCurrentRow( unknown, currentRow, &currentRowSupport );
				currentRows.compress( currentRow, currentRowSupport );
				if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
				     && currentRows.rowCount() > 0 )
					currentRowsDevice.upload( currentRows.support(),
					                          currentRows.values(),
					                          currentRows.rowCount() );
				assembleCurrentNormalisationCorner( unknown, currentAgainstAxis,
				                                    currentAgainstBoundary );
				// Queued, not solved: the flush below takes it with the rest.
				queue( columnL, zL );
			}

			if ( boundaryFluxIsUnknown )
			{
				// dR/d psi_bnd, the second column, by the same route as the
				// first: assembled from the source's own derivative where that
				// is available, and differenced where it is not.
				bool assembled = false;
				if ( borderColumnChoice == BorderColumn::Analytic )
				{
					if ( normalisedSource )
						normalisedSource->setNormalisation( s, sB );
					assembled = assembleNormalisationColumn( unknown, false, columnB );
				}
				if ( !assembled )
				{
					/*
					 * FLUSHED FIRST, BECAUSE A RESIDUAL EVALUATION MAY NOT SIT
					 * BETWEEN THE GRADIENT AND A QUEUED SOLVE.
					 *
					 * fieldResidual() below reaches npc->Mult() -- and, on a moving
					 * support, refreshPlasmaComponent() with it. NPCResidual() is
					 * non-const on the hybridization where NPCReduce() and
					 * NPCRecover() are const, and the support decides the source, so
					 * neither the factored local blocks nor the problem they were
					 * factored for can be assumed to survive it. Queueing a solve
					 * ACROSS this would be a different Jacobian for the columns
					 * queued before it, silently, and with a plausible answer.
					 *
					 * So the queue is emptied here and columnB then takes a queue of
					 * its own, which the final flush sends through ArrayMult at
					 * Size() == 1 -- documented to forward to Mult() and allocate
					 * nothing. That is exactly the order this path had before there
					 * was a queue, and this branch is the only one that needs it:
					 * assemblePlasmaCurrent(), assembleCurrentColumn() and
					 * assembleNormalisationColumn() are element loops into vectors
					 * and touch neither the hybridization nor the support.
					 *
					 * The ANALYTIC column is the default and never reaches here, so
					 * the ordinary path still blocks every column of the step.
					 */
					flush();

					double const hB = normalisationStep( sB );
					double const columnBase = sB;
					sB = columnBase + hB;
					fieldResidual( unknown, s, columnB );
					sB = columnBase - hB;
					fieldResidual( unknown, s, scratch );
					sB = columnBase;
					columnB -= scratch;
					columnB /= 2.0*hB;
				}
				// As columnL above.
				queue( columnB, zB );
			}


			/*
			 * THE ROUTE, DECIDED HERE BECAUSE AFTER THE FLUSH IT CANNOT BE.
			 * Eligibility only -- the mirrors, the row counts and the border
			 * size. Whether the columns actually ARRIVE device-valid is still
			 * `columnIsResident()`'s question below, and a no there falls back
			 * to the host gathers, which funnel for themselves.
			 *
			 * Every border size, the one-row one included: both branches of
			 * the elimination read the device table when the columns arrive
			 * device-valid, and fall back to the host `rowDot()`, which
			 * funnels for itself, when they do not.
			 */
			keepColumnsResident =
				mfem::Device::Allows( mfem::Backend::DEVICE_MASK )
				&& ( transmissionRows.rowCount() == 0
				     || transmissionRowsDevice.valid() )
				&& ( currentRows.rowCount() == 0
				     || currentRowsDevice.valid() )
				// The bordered gauge's rows have no device twin -- a RowView
				// table per step is not built for them -- so its steps take the
				// host dots, which funnel for themselves.
				&& !gaugeBordered;

			// Every column of the step is assembled by here, so this is the one
			// ArrayMult on the ordinary path. See the lambda for what it saves.
			flush();

			// rowDot() AND THE INVERSE TOGETHER, which is what the class comment
			// on LegTimer says to do: ( N + 4 ) squared row contractions against
			// one pair of clock reads. BRACED so the timer ends before the
			// backtracking below, whose residual evaluations are the residual
			// leg's and must not be charged here twice.
			{
			LegTimer const denseTimer( profile.borderSolveSeconds,
			                           profile.borderSolveCpuSeconds,
			                           profile.borderSolveCalls );

			/*
			 * THE DOTS ON THE DEVICE, AND WHY THEY REPLACE THE GATHERS RATHER
			 * THAN SITTING BESIDE THEM -- DEVICE-PLAN.md section 3.3, item 4,
			 * whose first route was one launch per column per row set.
			 *
			 * **BEFORE THE GATHERS AND NOT AFTER, WHICH IS THE WHOLE
			 * POINT.** `CompressedRows::gather()` opens with
			 * `v.HostRead()`, so a gather left in place brings the entire
			 * solution block to the host -- 698 KB on the shipped machine
			 * case -- and the launches below then buy nothing while
			 * costing a second traversal. Measured with the gathers still
			 * running, over the same whole run: transfers went from 3 to
			 * 17.7 and bytes from 0.888 MB to 15.1 MB. *A device route
			 * added in front of the host route it replaces is strictly
			 * worse than either.*
			 *
			 * **AND BOTH ROW SETS MOVE TOGETHER OR NEITHER DOES.** They
			 * have different supports and so need separate mirrors, but
			 * they read the SAME columns: one gather left on the host for
			 * either set pays the full crossing and takes the other's win
			 * with it.
			 *
			 * All or nothing on refusals for the same reason, and the
			 * results are funnelled once here so the dense arithmetic
			 * below stays exactly the host arithmetic it was. The read is
			 * `rowCount()` doubles against the block's 698 KB.
			 */
			/*
			 * EVERY ROW AGAINST EVERY COLUMN, ON THE DEVICE, IN ONE LAUNCH --
			 * when the columns are there, which flush() arranges whenever
			 * keepColumnsResident is set.
			 *
			 * Each border row is a sum from zero of weight times entry in a
			 * fixed order, so all of them are meq::RowView: the transmission
			 * and current rows from their mirrors, and the four short ones --
			 * psi_ax's, psi_bnd's, XP-3's two -- gathered here into one small
			 * table each fill. Ahead of the one-row and the dense branch alike:
			 * a fixed-boundary case's border is psi_ax alone, its columns are
			 * `y` and `z`, and leaving them on the host left every gate on that
			 * case shut. XP-3's `total -= w v` folds into its weights,
			 * exactly -- IEEE subtraction is addition of the negation -- and
			 * psi_bnd's `-limiterValue( v )` keeps its weights and negates the
			 * finished sum, because the two part on an exact zero: `-( +0 )`
			 * is `-0` and a sum of negated terms from `+0` is `+0`. The
			 * probe that first compared this fill with rowDot() found exactly
			 * that, twice a step. The X-point columns are zero
			 * vectors, whose dot rowDot() returns as exactly +0, so they are
			 * not launched at all. One table of `( N + 4 ) x ( N + 5 )`
			 * doubles comes back, and the dense arithmetic below is the host
			 * arithmetic it always was.
			 */
			/*
			 * AND THE ROUTE SELECTS ITSELF ON WHERE THE COLUMNS ALREADY
			 * ARE, WHICH IS THE MEASUREMENT AND NOT A PREFERENCE.
			 *
			 * A kernel wants its operand on the device. Today the columns
			 * are on the HOST, so taking this route unconditionally pushes
			 * each one up, 698 KB at a time. Measured on `machine-f-diiid`
			 * over the WHOLE RUN, which is twelve Newton steps:
			 *
			 *   host gathers, as shipped                3 transfers
			 *   device dots in FRONT of the gathers  17.7 transfers
			 *   device dots INSTEAD of the gathers   33.1 transfers
			 *
			 * -- 0.888 MB against 15.1 MB against 55.1 MB, so the route
			 * costs **11x in transfers and 62x in bytes**. The route is
			 * not wrong; the operand is in the wrong place, and no amount
			 * of kernel makes an h2d of the state cheaper than a gather
			 * from it.
			 *
			 * **THE UNITS ARE WHOLE-RUN AND NOT PER-STEP, WHICH IS WORTH
			 * SAYING BECAUSE THE BASELINE HAS BEEN READ AS A RATE.** The
			 * shipped row is 3 transfers and 0.888 MB for the run --
			 * **0.2 transfers a Newton step** against 893.2 host reads a
			 * step, which is the whole point of counting transfers rather
			 * than reads. The ratios above are unaffected, both sides
			 * being counted the same way.
			 * [M-223](../MEASUREMENTS.md).
			 *
			 * **AND THEY WERE ON THE HOST BECAUSE THE SOLVE DOWNLOADED THEM,
			 * NOT BECAUSE THEY WERE BORN THERE**, which reading them
			 * `H+ D-` at the flush would suggest. `ArrayMult()`'s `SyncFromBlocks()`
			 * copies every block of a host-valid output down --
			 * found with a breakpoint on MFEM's own copy, which the
			 * crossing counter cannot see. flush() now makes the outputs
			 * device-valid first. *A flag read after a library call
			 * reports where the call LEFT the data, not where it made it.*
			 *
			 * So the gate is `DeviceIsValid()` on the columns themselves.
			 * Today that is false and the host path runs, bit for bit as
			 * before; under a resident step the columns never come down
			 * and the same line turns the route on with nothing else
			 * changing. **This is a predicate about the DATA and not a
			 * key about the build**, which is the only form that can be
			 * right both before and after residency arrives.
			 */
			auto columnIsResident = [ & ]( mfem::Vector const &v )
			{
				mfem::Memory<mfem::real_t> const &m = v.GetMemory();
				return m.DeviceIsValid() && !m.HostIsValid();
			};
			bool deviceDots = keepColumnsResident && columnIsResident( y );
			for ( int j = 0; deviceDots && j < nBorderTotal; ++j )
				deviceDots = isXPointRow( j ) || columnIsResident( columnZ( j ) );

			// The short rows' device table, rebuilt per fill: the contact and
			// the X-point move with the iterate.
			std::vector<int> shortIndices;
			std::vector<mfem::real_t> shortWeights;
			std::vector<int> shortStart( static_cast<std::size_t>( nBorderTotal ), -1 );
			std::vector<int> shortCount( static_cast<std::size_t>( nBorderTotal ), 0 );
			std::vector<int> shortNegate( static_cast<std::size_t>( nBorderTotal ), 0 );
			auto addShortRow = [ & ]( int i, mfem::Array<int> const &dofs,
			                          int offset, mfem::Vector const &weights,
			                          int count, mfem::real_t sign,
			                          bool negateSum )
			{
				shortNegate[ static_cast<std::size_t>( i ) ] = negateSum ? 1 : 0;
				countedHostRead( dofs, __LINE__ );
				countedHostRead( weights, __LINE__ );
				shortStart[ static_cast<std::size_t>( i ) ] =
					static_cast<int>( shortIndices.size() );
				for ( int k = 0; k < count; ++k )
				{
					shortIndices.push_back( offset + dofs[ k ] );
					shortWeights.push_back( sign*weights( k ) );
				}
				shortCount[ static_cast<std::size_t>( i ) ] = count;
			};

			mfem::Array<RowView> rowViews;
			mfem::Array<int> shortIndexTable;
			mfem::Vector shortWeightTable;
			mfem::Vector dots;
			if ( deviceDots )
			{
				mfem::Vector const unitWeight( { mfem::real_t( 1 ) } );
				mfem::Array<int> nearest( { boundaryDof } );
				for ( int i = 0; i < nBorderTotal; ++i )
				{
					// rowDot()'s dispatch, branch for branch.
					if ( i == 0 )
						addShortRow( i, borderDofs, 0, border,
						             borderDofs.Size(), 1.0, false );
					else if ( boundaryFluxIsUnknown && i == boundaryIndex )
					{
						// -limiterValue( v ): the sum, THEN the sign, so the
						// flag and not the weights -- see meq::RowView.
						if ( !coupled )
							shortStart[ static_cast<std::size_t>( i ) ] =
								static_cast<int>( shortIndices.size() );
						else if ( limiterConstraintChoice
						          == LimiterConstraint::NearestDof )
							addShortRow( i, nearest, 0, unitWeight, 1, 1.0,
							             true );
						else
							addShortRow( i, limiterDofs, blockOffsets[ 1 ],
							             limiterShape,
							             std::min( limiterDofs.Size(),
							                       limiterShape.Size() ),
							             1.0, true );
					}
					else if ( isXPointRow( i ) )
					{
						mfem::Array<int> const &dofs =
							( i == xPointIndex ) ? xFluxDofsR : xFluxDofsZ;
						// `total -= w v`, which IS `total += ( -w ) v`.
						addShortRow( i, dofs, 0, xFluxShape,
						             std::min( dofs.Size(), xFluxShape.Size() ),
						             -1.0, false );
					}
				}

				// HostWrite() before the fill and the upload after it: these
				// are fresh, so M-211 cannot bite, and the habit costs nothing.
				shortIndexTable.SetSize(
					std::max<int>( 1, static_cast<int>( shortIndices.size() ) ) );
				shortIndexTable.UseDevice( true );
				shortWeightTable.SetSize( shortIndexTable.Size() );
				shortWeightTable.UseDevice( true );
				{
					int *const hostIndices = shortIndexTable.HostWrite();
					mfem::real_t *const hostWeights = shortWeightTable.HostWrite();
					hostIndices[ 0 ] = 0;
					hostWeights[ 0 ] = 0.0;
					for ( std::size_t k = 0; k < shortIndices.size(); ++k )
					{
						hostIndices[ k ] = shortIndices[ k ];
						hostWeights[ k ] = shortWeights[ k ];
					}
				}
				int const *const deviceIndices =
					countedDeviceRead( shortIndexTable, __LINE__ );
				mfem::real_t const *const deviceWeights =
					countedDeviceRead( shortWeightTable, __LINE__ );

				rowViews.SetSize( nBorderTotal );
				rowViews.UseDevice( true );
				{
					RowView *const host = rowViews.HostWrite();
					for ( int i = 0; i < nBorderTotal; ++i )
					{
						std::size_t const at = static_cast<std::size_t>( i );
						if ( shortStart[ at ] >= 0 )
							host[ i ] = RowView{ deviceIndices + shortStart[ at ],
							                     deviceWeights + shortStart[ at ],
							                     shortCount[ at ],
							                     shortNegate[ at ] };
						else if ( currentIsUnknown && i == currentIndex )
							host[ i ] = currentRowsDevice.row( 0 );
						else
							host[ i ] = transmissionRowsDevice.row( i - nBorders );
					}
				}

				// Column 0 is y; then every z_j that is not an X-point's zero.
				mfem::Array<mfem::real_t const *> columnPointers;
				columnPointers.UseDevice( true );
				columnPointers.Append( y.Read() );
				for ( int j = 0; j < nBorderTotal; ++j )
					if ( !isXPointRow( j ) )
						columnPointers.Append( columnZ( j ).Read() );

				deviceDots = dotRowsAgainstColumnsOnDevice( rowViews,
				                                            columnPointers,
				                                            dots );
				if ( deviceDots )
					countedHostRead( dots, __LINE__ );
			}
			borderDotsOnDevice = deviceDots;

			// The table's entry for row i against column 0 ( y ) or z_j.
			auto deviceDot = [ & ]( int i, int column ) -> double
			{
				return static_cast<double>( dots( i + nBorderTotal*column ) );
			};
			std::vector<int> columnSlot( static_cast<std::size_t>( nBorderTotal ), -1 );
			{
				int slot = 1;
				for ( int j = 0; j < nBorderTotal; ++j )
					if ( !isXPointRow( j ) )
						columnSlot[ static_cast<std::size_t>( j ) ] = slot++;
			}

			if ( inverseSolve )
			{
				/*
				 * THE INVERSE CORNER: RECTANGULAR, THE EQUILIBRIUM'S ROWS EXACT
				 * AND THE TARGETS FITTED. INVERSE-AND-RECONSTRUCTION-PLAN.md
				 * section 4.3.
				 *
				 * Rows are every border constraint and then every target;
				 * columns are every border unknown and then every free current.
				 * The entries are what the square branch below forms -- corner
				 * minus row dotted with backsolved column -- with the two new
				 * blocks' corners EXACTLY ZERO: no border row reads a coil
				 * current, and no unknown appears in a target but through psi.
				 *
				 * **THE BORDER ROWS ARE CONSTRAINTS AND ONLY THE TARGETS ARE
				 * FITTED** -- meq::solveConstrainedLeastSquares(). The border
				 * rows are the equilibrium's own equations, and one least
				 * squares over every row trades them against a target the
				 * machine cannot meet: measured on the DIII-D inverse example's
				 * first support sweep, every border left at 1e-08 to 3e-07 and
				 * the step at 1e-13, a stationary point that is not an
				 * equilibrium (MEASUREMENTS.md M-252). Where the targets are
				 * reachable the two forms agree.
				 *
				 * **THE TARGET ROWS ARE WEIGHTED AS THE MERIT WEIGHTS THEM**, so
				 * the fit is the Gauss-Newton step of the targets' share of
				 * augmentedNorm(). The border rows carry their merit weights
				 * too -- XP-3's `xScale` -- which changes nothing about a
				 * constraint and keeps the rank threshold comparing
				 * commensurate rows.
				 *
				 * **THE CURRENT COLUMNS ARE SCALED BY THEIR SEEDS** before the
				 * decomposition and unscaled after it. A column per ampere is
				 * five or six orders below a column per weber, and both the rank
				 * threshold and the minimum norm are statements about a matrix's
				 * columns being commensurate. The regularisation is scaled with
				 * them, so `gamma` keeps its stated units of flux per ampere.
				 */
				int const rows = nBorderTotal + nTargets;
				int const columns = nBorderTotal + nFree;
				auto rowOf = [ & ]( int i, mfem::Vector const &v ) -> double
				{
					return i < nBorderTotal ? rowDot( i, v )
					                        : targetDot( i - nBorderTotal, v );
				};
				auto columnOf = [ & ]( int j ) -> mfem::Vector const &
				{
					return j < nBorderTotal
					       ? columnZ( j )
					       : coilZ[ static_cast<std::size_t>( j - nBorderTotal ) ];
				};

				std::vector<double> matrix(
					static_cast<std::size_t>( rows )*static_cast<std::size_t>( columns ),
					0.0 );
				std::vector<double> rhs( static_cast<std::size_t>( rows ), 0.0 );
				std::vector<double> weights( static_cast<std::size_t>( columns ),
				                             0.0 );
				for ( int k = 0; k < nFree; ++k )
					weights[ static_cast<std::size_t>( nBorderTotal + k ) ] =
						freeCircuitRegularisation[ static_cast<std::size_t>( k ) ]
						*coilScale[ static_cast<std::size_t>( k ) ];

				for ( int i = 0; i < rows; ++i )
				{
					double const weight =
						i < nBorderTotal
						? ( isXPointRow( i ) ? xScale : 1.0 )
						: targetWeight( i - nBorderTotal );
					double const value =
						i < nBorderTotal
						? constraintAt( i )
						: targetValues[ static_cast<std::size_t>( i - nBorderTotal ) ];
					rhs[ static_cast<std::size_t>( i ) ] =
						weight*( rowOf( i, y ) - value );
					for ( int j = 0; j < columns; ++j )
					{
						double entry = 0.0;
						if ( j < nBorderTotal )
							entry = i < nBorderTotal
							        ? cornerEntry( i, j )
							        : targetCorner( i - nBorderTotal, j );
						entry -= rowOf( i, columnOf( j ) );
						if ( j >= nBorderTotal )
							entry *= coilScale[ static_cast<std::size_t>( j - nBorderTotal ) ];
						matrix[ static_cast<std::size_t>( i )*static_cast<std::size_t>( columns )
						        + static_cast<std::size_t>( j ) ] = weight*entry;
					}
				}

				std::size_t const split = static_cast<std::size_t>( nBorderTotal )
				                          *static_cast<std::size_t>( columns );
				std::vector<double> const boundRows( matrix.begin(),
				                                     matrix.begin() + split );
				std::vector<double> const boundRight( rhs.begin(),
				                                      rhs.begin() + nBorderTotal );
				std::vector<double> const fitRows( matrix.begin() + split,
				                                   matrix.end() );
				std::vector<double> const fitRight( rhs.begin() + nBorderTotal,
				                                    rhs.end() );
				ConstrainedStep const solved =
					solveConstrainedLeastSquares( boundRows, nBorderTotal,
					                              boundRight, fitRows, nTargets,
					                              columns, fitRight, weights );
				inverseRankValue = solved.rank;
				inverseNullityValue = solved.nullity;
				inverseSingularValueList = solved.singularValues;

				/*
				 * CONVERGED TO A BEST FIT, WHICH THE MERIT ALONE CANNOT SEE.
				 * Plan section 4.5.
				 *
				 * Where the targets cannot be met -- a set a designer wrote
				 * down, or ONE SWEEP of a support that has not settled, whose
				 * frozen edge is not the equilibrium's -- the least squares
				 * returns the Gauss-Newton step to the best fit and the merit
				 * stalls above the tolerance at a stationary point.
				 * MEASURED: the DIII-D inverse example's first sweep falls
				 * 0.25 to 9.5e-07 in five steps and then holds there for 200.
				 *
				 * So the stop is STATIONARITY: everything but the targets at
				 * the tolerance, and the LINEAR MODEL ITSELF unable to remove
				 * more of the target misfit than the tolerance's worth --
				 * `|| b ||^2 - || A dp - b ||^2` over the target rows, in the
				 * merit's units. Where the targets are reachable that is the
				 * whole misfit and the ordinary test above fires first.
				 */
				{
					double rightSquared = 0.0;
					for ( double v : fitRight )
						rightSquared += v*v;
					double const reducible =
						gamma*std::sqrt( std::max( 0.0, rightSquared
						                                - solved.residualNorm
						                                  *solved.residualNorm ) );
					double targetSquared = 0.0;
					for ( int m = 0; m < nTargets; ++m )
					{
						double const v = targetWeight( m )
						                 *targetValues[ static_cast<std::size_t>( m ) ];
						targetSquared += gamma*gamma*v*v;
					}
					double const others =
						std::sqrt( std::max( 0.0, norm*norm - targetSquared ) );
					// AT THE GATE, NOT THE FLOOR: stationarity has no step
					// that fails to halve the merit to show it, so in single
					// the best fit stops at the request floored at ten eps
					// (M-306); in double that is the request itself.
					double const fitStop = std::max( phaseTarget, roundOffGate );
					bestFitReached = reducible <= fitStop && others <= fitStop;

					// THE SLOPE OF F^2/2 ALONG THE STEP, from the corner's own
					// linearisation: a target row moves by A dp - b.
					double slope = 0.0;
					for ( int m = 0; m < nTargets; ++m )
					{
						double predicted = -fitRight[ static_cast<std::size_t>( m ) ];
						for ( int j = 0; j < columns; ++j )
							predicted += fitRows[ static_cast<std::size_t>( m )
							                      *static_cast<std::size_t>( columns )
							                      + static_cast<std::size_t>( j ) ]
							             *solved.step[ static_cast<std::size_t>( j ) ];
						double const weighted =
							targetWeight( m )*targetValues[ static_cast<std::size_t>( m ) ];
						slope += gamma*gamma*weighted*predicted;
					}
					double const halfTargets = 0.5*targetSquared;
					// Never below F itself, or a step whose targets already
					// descend would weigh the constraints at nothing and be
					// free to undo the equilibrium.
					penaltyWeight = std::max( penaltyWeight,
					                          std::sqrt( targetSquared ) );
					if ( others > 0.0 && slope > 0.0 )
						penaltyWeight = std::max( penaltyWeight, 2.0*slope/others );
					penaltyMerit = halfTargets + penaltyWeight*others;
					penaltySlope = slope - penaltyWeight*others;
				}
				for ( int j = 0; j < columns; ++j )
				{
					double const value = solved.step[ static_cast<std::size_t>( j ) ];
					if ( !std::isfinite( value ) )
						throw std::runtime_error(
							"meq::GradShafranovSolver::solve: the inverse "
							"corner's least-squares step is not finite" );
					if ( j < nBorderTotal )
						step[ static_cast<std::size_t>( j ) ] = value;
					else
						currentStep[ static_cast<std::size_t>( j - nBorderTotal ) ] =
							value*coilScale[ static_cast<std::size_t>( j - nBorderTotal ) ];
				}
			}
			else if ( nBorderTotal == 1 && foldActive )
			{
				/*
				 * THE FOLDED BORDER, A 2 x 2: dS and eta = b_q . dx_q. With
				 * dx = -( y' + dS z' + eta e' ) the border row and eta's own
				 * definition read
				 *
				 *     ( d - b.z' ) dS -        ( b.e' ) eta = b.y' - G
				 *       -( q.z' )  dS - ( 1 + q.e' ) eta  = q.y'
				 *
				 * with q the row's off-potential half. The iterate's update
				 * below reads `y` and `z`, so eta e' is folded into y and the
				 * trial is the Newton step it always was.
				 */
				// The three vectors at the border's dofs only, in the order the
				// loop below sums them.
				mfem::Vector yAt, zAt, eAt;
				entriesAt( y, borderDofs, yAt, __LINE__ );
				entriesAt( z, borderDofs, zAt, __LINE__ );
				entriesAt( foldSolved, borderDofs, eAt, __LINE__ );
				double by = 0.0, bz = 0.0, be = 0.0;
				double qy = 0.0, qz = 0.0, qe = 0.0;
				for ( int i = 0; i < borderDofs.Size(); ++i )
				{
					int const at = borderDofs[ i ];
					double const w = border( i );
					by += w*yAt( i );
					bz += w*zAt( i );
					be += w*eAt( i );
					// b_q: everything off the fold element's potential dofs.
					if ( at < blockOffsets[ 1 ] || at >= blockOffsets[ 2 ]
					     || potentialFes->GetElementForDof( at - blockOffsets[ 1 ] ) != foldElement )
					{
						qy += w*yAt( i );
						qz += w*zAt( i );
						qe += w*eAt( i );
					}
				}
				double const a11 = corner - bz;
				double const a12 = -be;
				double const a21 = -qz;
				double const a22 = -( 1.0 + qe );
				double const r1 = by - constraint;
				double const r2 = qy;
				double const determinant = a11*a22 - a12*a21;
				if ( determinant == 0.0 || !std::isfinite( determinant ) )
					throw std::runtime_error( "meq::GradShafranovSolver::solve: the bordered Jacobian is singular in psi_ax" );
				step[ 0 ] = ( r1*a22 - a12*r2 )/determinant;
				double const eta = ( a11*r2 - a21*r1 )/determinant;
				y.Add( eta, foldSolved );

				borderStepHistory.back().folded = true;
				borderStepHistory.back().foldRho = be;

				// kappa b . J^-1 e_j = rho/( 1 - rho ); keep it positive next
				// step. See setBorderFolding().
				if ( be != 1.0 && be/( 1.0 - be ) < 0.0 )
					foldSign = -foldSign;
			}
			else if ( nBorderTotal == 1 )
			{
				double const borderDotY = deviceDots ? deviceDot( 0, 0 )
				                                     : rowDot( 0, y );
				double const borderDotZ = deviceDots ? deviceDot( 0, 1 )
				                                     : rowDot( 0, z );
				double const denominator = corner - borderDotZ;
				if ( denominator == 0.0 || !std::isfinite( denominator ) )
					throw std::runtime_error( "meq::GradShafranovSolver::solve: the bordered Jacobian is singular in psi_ax" );
				step[ 0 ] = ( borderDotY - constraint )/denominator;
			}
			else
			{
				mfem::DenseMatrix dense( nBorderTotal );
				mfem::Vector right( nBorderTotal ), solved( nBorderTotal );

				/*
				 * ONE GATHER PER COLUMN, NOT ONE PER ( ROW, COLUMN ) PAIR.
				 *
				 * The compressed rows share two supports between them, so a
				 * column restricted to those supports serves every row. Gathered
				 * here, outside the i loop, the cost is ( N + 5 ) gathers rather
				 * than ( N + 4 ) squared -- and the answer is untouched either
				 * way, since a gather is a copy.
				 */
				BorderGather gatheredY;
				std::vector<BorderGather> gatheredZ(
					static_cast<std::size_t>( nBorderTotal ) );


				auto gatherFor = [ & ]( mfem::Vector const &v,
				                        BorderGather &out )
				{
					// Skipped entirely on the device route: every consumer of
					// these gathers is a dot the launch above has already done,
					// and the gather is the crossing.
					if ( deviceDots ) { return; }
					if ( transmissionRows.rowCount() > 0 )
						transmissionRows.gather( v, out.transmission );
					if ( currentRows.rowCount() > 0 )
						currentRows.gather( v, out.current );
				};
				gatherFor( y, gatheredY );
				for ( int j = 0; j < nBorderTotal; ++j )
					gatherFor( columnZ( j ),
					           gatheredZ[ static_cast<std::size_t>( j ) ] );

				for ( int i = 0; i < nBorderTotal; ++i )
				{
					right( i ) = ( deviceDots ? deviceDot( i, 0 )
					                          : rowDot( i, y, &gatheredY ) )
					             - constraintAt( i );
					for ( int j = 0; j < nBorderTotal; ++j )
					{
						std::size_t const c = static_cast<std::size_t>( j );
						double dotZ = 0.0;
						if ( !deviceDots )
							dotZ = rowDot( i, columnZ( j ), &gatheredZ[ c ] );
						else if ( !isXPointRow( j ) )
							dotZ = deviceDot( i, columnSlot[ c ] );
						else if ( coupled && boundaryFluxIsUnknown
						          && i == boundaryIndex )
							// rowDot()'s value against a zero column, sign and
							// all: every arm sums from +0 and gives +0, and the
							// psi_bnd arm then NEGATES, which gives -0.
							dotZ = -0.0;
						dense( i, j ) = cornerEntry( i, j ) - dotZ;
					}
				}

				/*
				 * THE BORDER'S OWN CONDITIONING, FOR FREE, BEFORE IT IS USED.
				 * `dense` is S, the Schur complement, and its rows carry the
				 * units of the constraints they belong to -- which is the thing
				 * the merit has to reconcile and that gamma and xScale guess at.
				 * One 1-norm of S and one of its inverse, on a matrix of order
				 * at most 4 + modes.
				 */
				if ( !borderStepHistory.empty() )
				{
					BorderStep &record = borderStepHistory.back();
					record.schurRowNorms.assign(
						static_cast< std::size_t >( nBorderTotal ), 0.0 );
					double norm1 = 0.0;
					for ( int i = 0; i < nBorderTotal; ++i )
					{
						double rowSquared = 0.0;
						double columnSum = 0.0;
						for ( int j = 0; j < nBorderTotal; ++j )
						{
							rowSquared += dense( i, j )*dense( i, j );
							columnSum += std::abs( dense( j, i ) );
						}
						record.schurRowNorms[ static_cast< std::size_t >( i ) ] =
							std::sqrt( rowSquared );
						norm1 = std::max( norm1, columnSum );
					}

					mfem::DenseMatrix inverted( nBorderTotal );
					mfem::DenseMatrixInverse forCondition( dense );
					forCondition.GetInverseMatrix( inverted );
					double inverseNorm1 = 0.0;
					for ( int j = 0; j < nBorderTotal; ++j )
					{
						double columnSum = 0.0;
						for ( int i = 0; i < nBorderTotal; ++i )
							columnSum += std::abs( inverted( i, j ) );
						inverseNorm1 = std::max( inverseNorm1, columnSum );
					}
					record.schurCondition = norm1*inverseNorm1;
				}

				/*
				 * THE REGULARISED SOLVE, AND IT IS SKIPPED ENTIRELY WHEN OFF.
				 *
				 * At zero coefficients the exact inverse below is taken, not
				 * this path with a zero parameter -- so an unregularised run is
				 * bit-identical rather than merely equal, which is what lets
				 * every published rate stand.
				 *
				 * See setBorderRegularisation() for the form and for why the
				 * relative merit multiplies it: lambda vanishes as the solve
				 * converges, so the quadratic endgame is untouched and only the
				 * far-from-solution steps are damped.
				 */
				bool const regularising =
					borderL2Value > 0.0 || borderCollinearityValue > 0.0;
				if ( regularising && nBorderTotal > 0 )
				{
					double frobenius = 0.0;
					for ( int i = 0; i < nBorderTotal; ++i )
						for ( int j = 0; j < nBorderTotal; ++j )
							frobenius += dense( i, j )*dense( i, j );
					frobenius = std::sqrt( frobenius );

					double const relative =
						reference > 0.0 ? std::min( 1.0, norm/reference ) : 1.0;
					double const lambda =
						borderL2Value*frobenius*relative;

					// THE COLLINEARITY PENALTY, per row, over the Schur
					// complement's own rows -- which is where the degeneracy
					// CLAUDE_FB.md's classification of an exit 2 predicts would
					// show: the X-point rows and the psi_bnd row collapsing
					// onto each other. max over the other rows, as freegsnke's
					// is, so one parallel pair is enough to penalise a row.
					std::vector<double> penalty(
						static_cast< std::size_t >( nBorderTotal ), 0.0 );
					if ( borderCollinearityValue > 0.0 )
					{
						std::vector<double> rowNorm(
							static_cast< std::size_t >( nBorderTotal ), 0.0 );
						for ( int i = 0; i < nBorderTotal; ++i )
						{
							double squared = 0.0;
							for ( int j = 0; j < nBorderTotal; ++j )
								squared += dense( i, j )*dense( i, j );
							rowNorm[ static_cast< std::size_t >( i ) ] =
								std::sqrt( squared );
						}
						for ( int i = 0; i < nBorderTotal; ++i )
							for ( int j = 0; j < nBorderTotal; ++j )
							{
								if ( i == j )
									continue;
								double const ni =
									rowNorm[ static_cast< std::size_t >( i ) ];
								double const nj =
									rowNorm[ static_cast< std::size_t >( j ) ];
								if ( !( ni > 0.0 ) || !( nj > 0.0 ) )
									continue;
								double dot = 0.0;
								for ( int k = 0; k < nBorderTotal; ++k )
									dot += dense( i, k )*dense( j, k );
								double const cosine =
									std::min( 1.0 - 1.0e-12,
									          std::abs( dot )/( ni*nj ) );
								double const term =
									1.0/( ( 1.0 - cosine )*( 1.0 - cosine ) )
									- 1.0;
								penalty[ static_cast< std::size_t >( i ) ] =
									std::max( penalty[ static_cast< std::size_t >( i ) ],
									          term );
							}
					}

					// ( M^T M + lambda^2 ( I + w P ) ) x = M^T b. The normal
					// equations rather than M + lambda I, because M is NOT
					// symmetric -- shifting a non-symmetric spectrum does not
					// guarantee an inverse, and the Gram matrix does.
					mfem::DenseMatrix gram( nBorderTotal );
					mfem::Vector rhs( nBorderTotal );
					for ( int i = 0; i < nBorderTotal; ++i )
					{
						double total = 0.0;
						for ( int k = 0; k < nBorderTotal; ++k )
							total += dense( k, i )*right( k );
						rhs( i ) = total;
						for ( int j = 0; j < nBorderTotal; ++j )
						{
							double entry = 0.0;
							for ( int k = 0; k < nBorderTotal; ++k )
								entry += dense( k, i )*dense( k, j );
							gram( i, j ) = entry;
						}
					}
					for ( int i = 0; i < nBorderTotal; ++i )
						gram( i, i ) +=
							lambda*lambda
							*( 1.0 + borderCollinearityValue
							         *penalty[ static_cast< std::size_t >( i ) ] );

					mfem::DenseMatrixInverse regularised( gram );
					regularised.Mult( rhs, solved );

					/*
					 * THE CURRENT SENSITIVITY IS TAKEN OFF THE UNREGULARISED
					 * SCHUR COMPLEMENT, AND IT HAS TO BE.
					 *
					 * d( mu0 I_p )/d lambda is a statement about the
					 * EQUILIBRIUM MANIFOLD -- it locates the fold --
					 * and the regularisation is a device for getting a step out
					 * of a degenerate matrix, not a change to the physics being
					 * reported. Reading it off `gram` would report the damping's
					 * sensitivity rather than the equilibrium's.
					 *
					 * Which means it can legitimately fail here, since the
					 * matrix may be the singular one regularisation exists to
					 * survive. An infinite sensitivity IS the answer at a fold.
					 */
					if ( currentIsUnknown )
					{
						currentSensitivityValue =
							std::numeric_limits<double>::infinity();
						try
						{
							mfem::DenseMatrixInverse exact( dense );
							mfem::Vector unit( nBorderTotal );
							mfem::Vector response( nBorderTotal );
							unit = 0.0;
							unit( currentIndex ) = 1.0;
							exact.Mult( unit, response );
							double const diagonal = response( currentIndex );
							if ( std::isfinite( diagonal ) && diagonal != 0.0 )
								currentSensitivityValue = 1.0/diagonal;
						}
						catch ( std::exception const & )
						{
							// Left at infinity, which is what a singular border
							// means for this quantity.
						}
					}
					for ( int i = 0; i < nBorderTotal; ++i )
					{
						if ( !std::isfinite( solved( i ) ) )
							throw std::runtime_error( "meq::GradShafranovSolver::solve: the REGULARISED bordered Jacobian is still singular in ( psi_ax, psi_bnd, a ) -- raise setBorderRegularisation()'s l2, or the degeneracy is not the border's" );
						step[ static_cast<std::size_t>( i ) ] = solved( i );
					}
				}
				else
				{

				mfem::DenseMatrixInverse inverse( dense );
				inverse.Mult( right, solved );
				for ( int i = 0; i < nBorderTotal; ++i )
				{
					if ( !std::isfinite( solved( i ) ) )
						throw std::runtime_error(
							"meq::GradShafranovSolver::solve: the bordered "
							"Jacobian is singular in ( psi_ax, psi_bnd, a ) -- "
							"setBorderRegularisation() damps this instead of "
							"throwing.\n" + borderDiagnosis( dense, right,
							                                 nBorderTotal ) );
					step[ static_cast<std::size_t>( i ) ] = solved( i );
				}

				/*
				 * d( mu0 I_p )/d lambda ALONG THE MANIFOLD, FOR FREE.
				 *
				 * `dense` IS the Schur complement of the border, so the
				 * sensitivity of the current residual to the scale with every
				 * other border residual held at zero is 1/( S^-1 )_II -- one
				 * solve against the factorisation two lines above, on a matrix
				 * of order at most 4 + modes. The PARTIAL derivative is not
				 * this and is worthless: F is linear in lambda, so at a frozen
				 * field it is ( int F/R )/lambda and can never be small.
				 *
				 * It is recomputed every iteration and the CONVERGED one is
				 * what plasmaCurrentSensitivity() reports, which is the only
				 * one that means anything -- an intermediate iterate's Jacobian
				 * belongs to a different plasma support.
				 */
				if ( currentIsUnknown )
				{
					mfem::Vector unit( nBorderTotal ), response( nBorderTotal );
					unit = 0.0;
					unit( currentIndex ) = 1.0;
					inverse.Mult( unit, response );
					double const diagonal = response( currentIndex );
					currentSensitivityValue =
						( std::isfinite( diagonal ) && diagonal != 0.0 )
						? 1.0/diagonal
						: std::numeric_limits<double>::infinity();
				}
				}
			}
			}

			if ( bestFitReached )
			{
				// A Picard phase hands off, as it does on reaching its target;
				// the Newton phase stops here, on the iterate it was handed.
				if ( ask( StepRecord::Site::Stopping, newtonResidualHistory.back() ) )
				{
					borderStepHistory.back().handedOff = true;
					continue;
				}
				inverseTargetsMetValue = false;
				converged = true;
				break;
			}

			double const deltaS = step[ 0 ];
			double const deltaB = boundaryFluxIsUnknown
			                      ? step[ static_cast<std::size_t>( boundaryIndex ) ] : 0.0;
			double const deltaL = currentIsUnknown
			                      ? step[ static_cast<std::size_t>( currentIndex ) ] : 0.0;
			// XP-3's two. They move NO field direction -- their columns are zero
			// -- so they appear in the trial below only as themselves.
			double const deltaXr = xPointIsUnknown
			                       ? step[ static_cast<std::size_t>( xPointIndex ) ] : 0.0;
			double const deltaXz = xPointIsUnknown
			                       ? step[ static_cast<std::size_t>( xPointIndex + 1 ) ] : 0.0;

			/*
			 * BACKTRACKING, AND IT IS NOT OPTIONAL HERE.
			 *
			 * Measured, at nu = 4 and a pressure amplitude of 10 on the standard
			 * box: the full step converges for the mild profiles and wanders for
			 * this one, the augmented residual reading 2.7e-1, 6.6e-2, 2.0e0,
			 * 7.7e-1, 2.5e2, 6.7e4, 7.7e6, 3.8e8 before psi_ax crosses zero and
			 * the source refuses the normalisation. That is not the Jacobian
			 * being wrong -- the same Jacobian finishes the milder cases at
			 * observed order 2 -- it is the equilibrium being a MOUNTAIN-PASS
			 * solution of a superlinear problem, where the linearised operator is
			 * indefinite and an undamped step happily leaves the basin.
			 *
			 * Halving on the augmented norm, and the best trial kept if none of
			 * them improves it, so a bad step costs iterations rather than the
			 * solve. The trial evaluation is not wasted: whichever step is
			 * accepted, its residual and constraint are the ones the next
			 * iteration starts from.
			 *
			 * Under NPC the damping scales the fields and the trace TOGETHER,
			 * because they are one vector -- which is the half of a line search a
			 * trace-only operator cannot express.
			 */
			// A COPY CONSTRUCTION IS A RAW HOST READ -- MEASUREMENTS.md M-205 --
			// unless the iterate is resident, when the copy is made where the
			// iterate is and the funnel would be the transfer. Its only readers
			// are the two `unknown = savedState` below, which are device-aware.
			if ( !iterateIsResident( unknown ) )
				countedHostRead( unknown, __LINE__ );
			mfem::Vector const savedState( unknown );
			double const savedS = s;
			double const savedB = sB;
			double const savedL = sL;
			double const savedXr = xR;
			double const savedXz = xZ;
			std::vector<double> const savedCoefficients = exteriorCoefficientValues;
			std::vector<double> const savedCurrents = freeCircuitCurrentValues;
			std::vector<double> const savedGaugeR = gaugeR;
			// The bordered gauge's knots at @a damping, their table installed and
			// the field moved along their columns -- with every other border, so
			// the line search compares ONE state.
			auto applyGauge = [ & ]( double damping )
			{
				for ( int k = 0; k < nGauge; ++k )
				{
					std::size_t const at = static_cast<std::size_t>( k );
					double const delta = step[ static_cast<std::size_t>( gaugeBase + k ) ];
					gaugeR[ at ] = savedGaugeR[ at ] + damping*delta;
					unknown.Add( -damping*delta, gaugeZ[ at ] );
				}
				if ( gaugeBordered )
					installGauge();
			};

			double bestNorm = std::numeric_limits<double>::infinity();
			double bestDamping = 0.0;
			double damping = 1.0;
			bool accepted = false;

			/*
			 * THE DIRECTION, BEFORE ANY STEP LENGTH IS TRIED. The bordered
			 * SOLUTION is checked for finiteness where it is solved, but `y` --
			 * the field direction the line search scales -- is not, so a
			 * non-finite one reaches the loop below and fails all twelve
			 * halvings. That failure is indistinguishable in the message from a
			 * step that is merely too long, and it is a different defect.
			 */
			{
				double const yNorm = y.Norml2();
				borderStepHistory.back().directionNorm = yNorm;
				borderStepHistory.back().directionFinite = std::isfinite( yNorm );
			}

			/*
			 * THE LADDER, AND ITS RUNGS ARE NOT ALL THE SAME SIZE ONCE
			 * setTopologyRetry() IS ON.
			 *
			 * Twelve halvings is the ladder MEQ has always had. What is added is
			 * that a trial which BROKE THE TOPOLOGY -- a constraint that could
			 * not be evaluated at all, as against a merit that came back worse
			 * -- backs off by 0.75 instead, up to setTopologyRetry() times, and
			 * those rungs are extra rather than taken out of the twelve.
			 *
			 * 0.75 because the object there is the largest step that KEEPS the
			 * topology, and a halving overshoots it by up to a factor of two
			 * every time; the twelve halvings remain what bracket a minimum once
			 * the constraints evaluate at all. freegsnke makes the same split and
			 * uses the same factor, unbounded; the cap is MEQ's, because a state
			 * whose topology survives no step is a real outcome and should be
			 * reported rather than spun on.
			 *
			 * With the option off this is `trial < 12` and `damping *= 0.5`
			 * exactly as before, which is what keeps an untouched run
			 * bit-identical.
			 */
			/*
			 * J d ALONG THE STEP'S FIELD DIRECTION, for a policy that reads the
			 * predicted reduction: one residual difference, at the square root
			 * of the working precision of the iterate's scale over the
			 * direction's. Taken before the trials, which re-decide everything
			 * the difference moved.
			 */
			mfem::Vector directionalChange;
			mfem::Vector residualBefore;
			if ( policy->wantsPrediction() )
			{
				double const yNorm = y.Norml2();
				if ( yNorm > 0.0 && std::isfinite( yNorm ) )
				{
					residualBefore = residual;
					double const delta = std::sqrt( static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() ) )
					                     *std::max( 1.0, static_cast< double >( unknown.Norml2() ) )/yNorm;
					mfem::Vector shifted( unknown );
					shifted.Add( -delta, y );
					directionalChange.SetSize( residual.Size() );
					fieldResidual( shifted, s, directionalChange );
					directionalChange -= residualBefore;
					directionalChange /= delta;
				}
			}

			int gentleUsed = 0;
			int const trialBudget = 12 + topologyRetryValue;
			for ( int trial = 0; trial < trialBudget && !accepted; ++trial )
			{
				double trialNorm = std::numeric_limits<double>::infinity();
				double trialField = std::numeric_limits<double>::infinity();
				bool threw = false;
				try
				{
					// `a` FIRST, then the right hand side it changes, and only
					// then the state -- prepare() zeroes the iterate, so the
					// order is not a preference.
					for ( int mode = 0; mode < nModes; ++mode )
						exteriorCoefficientValues[ static_cast<std::size_t>( mode ) ] =
							savedCoefficients[ static_cast<std::size_t>( mode ) ]
							+ damping*step[ static_cast<std::size_t>( nBorders + mode ) ];
					if ( nModes > 0 )
						moveExteriorLoad();

					unknown = savedState;
					unknown.Add( -damping, y );
					unknown.Add( -damping*deltaS, z );
					s = savedS + damping*deltaS;
					if ( boundaryFluxIsUnknown )
					{
						unknown.Add( -damping*deltaB, zB );
						sB = savedB + damping*deltaB;
					}
					if ( currentIsUnknown )
					{
						unknown.Add( -damping*deltaL, zL );
						sL = savedL + damping*deltaL;
						if ( normalisedSource )
							normalisedSource->setCurrentScale( sL );
					}
					for ( int mode = 0; mode < nModes; ++mode )
						unknown.Add( -damping*step[ static_cast<std::size_t>( nBorders + mode ) ],
						             exteriorZ[ static_cast<std::size_t>( mode ) ] );
					if ( nFree > 0 )
					{
						for ( int k = 0; k < nFree; ++k )
						{
							std::size_t const at = static_cast<std::size_t>( k );
							freeCircuitCurrentValues[ at ] =
								savedCurrents[ at ] + damping*currentStep[ at ];
							unknown.Add( -damping*currentStep[ at ], coilZ[ at ] );
						}
						applyFreeCircuitCurrents();
					}
					applyGauge( damping );

					// XP-3's two move only themselves -- no field direction to
					// add -- and are damped with everything else, because the
					// line search has to compare ONE state rather than a field
					// at one damping and an X-point at another.
					if ( xPointIsUnknown )
					{
						xR = savedXr + damping*deltaXr;
						xZ = savedXz + damping*deltaXz;

						/*
						 * THE RELOCATION CAP, refreshXPoint()'s out-of-the-mesh
						 * rejection moved inward: a trial carrying the X-point
						 * further than the cap from its SEED throws, and the
						 * catch below halves it exactly as it halves that one.
						 * Checked before any constraint is re-read, so a
						 * rejected trial costs nothing. Off unless set; see
						 * setXPointRelocationCap() for why it is a branch
						 * control and is only ever applied reactively.
						 */
						if ( xPointCapValue > 0.0 )
						{
							double const moved = std::hypot( xR - xPointSeedRValue,
							                                 xZ - xPointSeedZValue );
							if ( moved > xPointCapValue )
							{
								++xPointCapRejectionCount;
								throw std::runtime_error(
									"meq::GradShafranovSolver::solve: the X-point "
									"relocation cap rejected a trial "
									+ std::to_string( moved ) + " m from the seed "
									"against a cap of "
									+ std::to_string( xPointCapValue ) + " m" );
							}
						}
					}

					peak = hasNormalisation
					       ? peakAt( unknown, s, &argElement, &argDof ) : 0.0;
					constraint = hasNormalisation ? s - peak : 0.0;
					refreshLimiterContact( unknown );
					// BEFORE limiterValue(): this is what moves psi_bnd's row to
					// the new X-point, and it throws when the trial has carried
					// the point out of the mesh -- which the catch below turns
					// into a rejected damping, as it does for a psi_ax through
					// zero.
					refreshXPoint( unknown );
					refreshXPointSplit();
					constraintB = boundaryFluxIsUnknown ? sB - limiterTotal( unknown ) : 0.0;
					if ( currentIsUnknown )
					{
						double const carried = assemblePlasmaCurrent( unknown );
						constraintL = carried - targetMuZeroCurrent;
						/*
						 * AN INVERSE TRIAL THAT LEAVES NO PLASMA IS REJECTED, as
						 * one that carries the X-point out of the mesh is.
						 *
						 * The targets and every border row are invariant to a
						 * uniform offset of the flux, so the currents' step is
						 * free to shift its level -- and the support is frozen
						 * within a sweep in ABSOLUTE flux, so a shift can put
						 * every point below the frozen edge. The plasma current
						 * then assembles to exactly zero, its row is
						 * identically zero, and nothing can bring it back: the
						 * corner fits everything else round the hole.
						 * MEASURED on the benchmark's C and E from their vacuum
						 * seeds: the first full step emptied the support and
						 * every later iterate held the current row at the whole
						 * target while the rest fell to 1e-66. M-253.
						 *
						 * INVERSE SOLVES ONLY. A forward solve's currents are
						 * fixed and it has not been seen to reach this state;
						 * a guard on that path would want the cold table
						 * re-taken to show it moves nothing.
						 */
						if ( inverseSolve && !( carried != 0.0 ) )
							throw std::runtime_error(
								"meq::GradShafranovSolver::solve: the trial left "
								"no plasma current -- the support emptied" );
					}
					fieldResidual( unknown, s, residual );
					transmissionAll( unknown, transmission );
					targetsAll( unknown, targetValues );
					if ( gaugeBordered )
						gaugeAll( unknown, gaugeConstraint );
					// BOTH constraints, or the line search is blind to the one it
					// is not told about and will happily accept a step that has
					// wrecked psi_bnd to improve psi_ax.
					// EVERY constraint, or the line search is blind to the one it
					// is not told about. constraintL was omitted when the current
					// border was added, which is the same mistake this comment
					// already warned against for psi_bnd.
					trialField = residual.Norml2();
					trialNorm = augmentedNorm( trialField, constraint,
					                           constraintB, constraintL,
					                           transmission, xFlux[ 0 ],
					                           xFlux[ 1 ] );
				}
				catch ( std::exception const &broke )
				{
					// A normalisation the source will not accept -- psi_ax through
					// zero, most often -- is a step that left the branch. Reject
					// it like any other non-improving step rather than letting it
					// end the solve.
					//
					// BUT RECORD THAT IT WAS A THROW AND NOT A BAD NUMBER. Both
					// arrive at the Armijo test as an infinite trial norm, and
					// collapsing them would make five of the six cold bordered
					// failures print one message that cannot say which they are. A step
					// that breaks the TOPOLOGY wants a shorter step; a step that
					// merely made the merit worse may want a different
					// direction.
					trialNorm = std::numeric_limits<double>::infinity();
					threw = true;
					++borderStepHistory.back().trialsThrew;
					borderStepHistory.back().lastTrialThrow = broke.what();
				}


				// EVERY TRIAL, ACCEPTED OR NOT, AND THE FULL STEP FIRST. What
				// this separates: a full step barely worse than the iterate
				// means the direction is good and the merit is mis-scaled; a
				// full step orders worse means the direction is bad and no
				// reweighting of the merit can help.
				borderStepHistory.back().trialNorms.push_back( trialNorm );
				// AFTER refreshXPoint(), so this is where the saddle was FOUND
				// at this damping rather than where the border unknown was put.
				borderStepHistory.back().trialXR.push_back( xR );
				borderStepHistory.back().trialXZ.push_back( xZ );
				borderStepHistory.back().trialFieldNorms.push_back( trialField );
				borderStepHistory.back().trialBoundaryConstraint.push_back(
					constraintB );
				borderStepHistory.back().trialXElement.push_back( xElement );

				// AN INVERSE SOLVE JUDGES ITS EXACT-PENALTY MERIT; see
				// penaltyWeight. Everything else judges the augmented norm.
				double trialMerit = trialNorm;
				if ( inverseSolve && std::isfinite( trialNorm ) )
				{
					double const targets = targetMeritSquared();
					trialMerit = 0.5*targets
					             + penaltyWeight*std::sqrt( std::max(
					                   0.0, trialNorm*trialNorm - targets ) );
				}
				if ( std::isfinite( trialMerit ) && trialMerit < bestNorm )
				{
					bestNorm = trialMerit;
					bestDamping = damping;
				}
				// Armijo, with the mildest useful constant: what is wanted is a
				// step that does not make things worse, not an optimal one.
				//
				// AND ON WHICHEVER MERIT WAS ASKED FOR. The field block is the
				// only part of this the step linearises -- see LineSearchMerit
				// -- so comparing it alone is comparing the quantity the
				// direction actually descends. The AUGMENTED norm still decides
				// convergence and still drives the printed history either way:
				// this changes which trial is taken, not what is solved.
				bool const onField =
					lineSearchMeritChoice == LineSearchMerit::Field;
				double const judged = onField ? trialField : trialNorm;
				double const against = onField ? fieldReference : norm;
				/*
				 * UNDER A POLICY'S SLACK, LI & FUKUSHIMA'S DERIVATIVE-FREE
				 * NONMONOTONE RULE: m( u + alpha d ) <= ( 1 + eta ) m( u )
				 * - sigma_1 || alpha d ||^2, on the field direction's length. It
				 * needs no J^T, which MEQ does not have. With no slack, today's
				 * test to the bit.
				 */
				double const slack = linearisationChoiceValue.slack;
				if ( slack == 0.0 )
					accepted = std::isfinite( judged ) && std::isfinite( trialNorm )
					           && judged < ( 1.0 - armijoConstant*damping )*against;
				else
				{
					double const moved = damping*borderStepHistory.back().directionNorm;
					accepted = std::isfinite( judged ) && std::isfinite( trialNorm )
					           && judged <= ( 1.0 + slack )*against - armijoConstant*moved*moved;
				}
				if ( inverseSolve )
					accepted = std::isfinite( trialMerit )
					           && trialMerit <= penaltyMerit
					                            + 1.0e-4*damping*penaltySlope
					           && penaltySlope < 0.0;
				if ( accepted )
				{
					borderStepHistory.back().damping = damping;
					borderStepHistory.back().trials = trial + 1;
					borderStepHistory.back().armijo = true;
					if ( axisRowChoice == AxisRow::Adaptive && damping == 1.0 && trialNorm <= 0.1*norm )
						envelopeEngaged = true;
				}

				// WHICH RUNG COMES NEXT, decided by HOW this one failed rather
				// than by the iteration number. See the comment on the loop.
				if ( threw && gentleUsed < topologyRetryValue )
				{
					damping *= 0.75;
					++gentleUsed;
					++borderStepHistory.back().topologyRetries;
				}
				else
					damping *= 0.5;
			}

			if ( !accepted )
			{
				if ( bestDamping == 0.0 )
				{
					/*
					 * A PICARD PHASE HANDS OFF HERE RATHER THAN FAILING, and
					 * this is the site the whole route exists for. The state is
					 * untouched -- a rejected trial is never applied -- so what
					 * Newton receives is the last accepted iterate, which is
					 * exactly what it would have received had the phase stopped
					 * one step earlier at its tolerance.
					 *
					 * MEASUREMENTS.md M-117 is why this is not merely tidy: on
					 * the B-shaped cold failures the bordered Newton dies at a
					 * SINGLE fatal step out of twenty-odd, and A_lin - K going
					 * near-singular is the candidate mechanism. A_lin cannot,
					 * so a Picard direction at that step is a direction rather
					 * than an overflow.
					 */
					if ( ask( StepRecord::Site::LineSearchFailed, newtonResidualHistory.back() ) )
					{
						borderStepHistory.back().handedOff = true;
						continue;
					}
					// NAME WHAT THREW, not the commonest cause: the benchmark's B
					// was filed as "psi_ax through zero" while every one of its
					// twelve trials had carried the X-point out of the mesh.
					std::string const why =
						borderStepHistory.back().lastTrialThrow.empty()
						? std::string( "every trial's residual was non-finite" )
						: "the last trial threw: "
						  + borderStepHistory.back().lastTrialThrow;
					throw std::runtime_error( "meq::GradShafranovSolver::solve: no damping of the bordered Newton step gave a finite residual -- " + why );
				}
				// The least-bad damping, which is NOT an Armijo step: it is how
				// the residual rises from one iteration to the next, and the
				// trace says so rather than leaving a reader to infer it.
				borderStepHistory.back().damping = bestDamping;
				borderStepHistory.back().trials = 12;
				borderStepHistory.back().armijo = false;

				// EVERY border, or the fallback step puts the fields back on a
				// damping the exterior coefficients and psi_bnd never received,
				// which is a state no equation in this system describes.
				for ( int mode = 0; mode < nModes; ++mode )
					exteriorCoefficientValues[ static_cast<std::size_t>( mode ) ] =
						savedCoefficients[ static_cast<std::size_t>( mode ) ]
						+ bestDamping*step[ static_cast<std::size_t>( nBorders + mode ) ];
				if ( nModes > 0 )
					moveExteriorLoad();

				unknown = savedState;
				unknown.Add( -bestDamping, y );
				unknown.Add( -bestDamping*deltaS, z );
				s = savedS + bestDamping*deltaS;
				if ( boundaryFluxIsUnknown )
				{
					unknown.Add( -bestDamping*deltaB, zB );
					sB = savedB + bestDamping*deltaB;
				}
				if ( currentIsUnknown )
				{
					unknown.Add( -bestDamping*deltaL, zL );
					sL = savedL + bestDamping*deltaL;
					if ( normalisedSource )
						normalisedSource->setCurrentScale( sL );
				}
				for ( int mode = 0; mode < nModes; ++mode )
					unknown.Add( -bestDamping*step[ static_cast<std::size_t>( nBorders + mode ) ],
					             exteriorZ[ static_cast<std::size_t>( mode ) ] );
				if ( nFree > 0 )
				{
					for ( int k = 0; k < nFree; ++k )
					{
						std::size_t const at = static_cast<std::size_t>( k );
						freeCircuitCurrentValues[ at ] =
							savedCurrents[ at ] + bestDamping*currentStep[ at ];
						unknown.Add( -bestDamping*currentStep[ at ], coilZ[ at ] );
					}
					applyFreeCircuitCurrents();
				}
				applyGauge( bestDamping );
				if ( xPointIsUnknown )
				{
					xR = savedXr + bestDamping*deltaXr;
					xZ = savedXz + bestDamping*deltaXz;
				}

				/*
				 * THE SYMMETRIC SUBSPACE, BEFORE ANY CONSTRAINT IS RE-READ.
				 *
				 * The order matters: peakAt() and refreshXPoint() below LOCATE
				 * points on this state, and locating them on an iterate that
				 * still carries an antisymmetric part is how a double null's
				 * two saddles get told apart by numerical noise. Projecting
				 * first makes them genuinely degenerate, which is what they
				 * physically are.
				 *
				 * Inert unless setUpDownSymmetry() asked for it.
				 */
				projectUpDown( unknown );

				peak = hasNormalisation
				       ? peakAt( unknown, s, &argElement, &argDof ) : 0.0;
				constraint = hasNormalisation ? s - peak : 0.0;
				refreshLimiterContact( unknown );
				refreshXPoint( unknown );
				refreshXPointSplit();
				constraintB = boundaryFluxIsUnknown ? sB - limiterTotal( unknown ) : 0.0;
					if ( currentIsUnknown )
						constraintL = assemblePlasmaCurrent( unknown ) - targetMuZeroCurrent;
				fieldResidual( unknown, s, residual );
				transmissionAll( unknown, transmission );
				targetsAll( unknown, targetValues );
				if ( gaugeBordered )
					gaugeAll( unknown, gaugeConstraint );
			}

			// What the policy reads of the step just taken: its damping, its
			// actual against predicted reduction, and the certificates it
			// changed.
			dampingHistory.push_back( borderStepHistory.back().damping );
			if ( directionalChange.Size() == residual.Size() )
			{
				mfem::Vector predicted( residualBefore );
				predicted.Add( borderStepHistory.back().damping, directionalChange );
				actualReduction = fieldReference - residual.Norml2();
				predictedReduction = fieldReference - predicted.Norml2();
			}
			if ( !certificates.empty() )
				decisionFlips = cutCertificates( unknown, certificates );

			// The step is taken, by Armijo or by the fallback: re-base the load
			// at its `a`, and read the residual the next step starts from
			// against it.
			if ( nModes > 0 && rebaseExteriorLoad() )
				fieldResidual( unknown, s, residual );

			/*
			 * THE STALL TEST, setStallLimit()'s. A crawl is a step the line
			 * search shortened below `stallDamping` of the Newton step, Armijo
			 * or not: on DIII-D shaped's cold start the iteration alternates
			 * accepted and refused steps at a damping of 1e-3 for 188 steps in
			 * a row, so a count of Armijo failures never fires and the step
			 * length is what says it has stopped moving.
			 */
			{
				double const stallDamping = 1.0/64.0;
				if ( borderStepHistory.back().damping < stallDamping )
					++crawlSteps;
				else
					crawlSteps = 0;
				longestCrawl = std::max( longestCrawl, crawlSteps );
				if ( stallStepsValue > 0 && crawlSteps >= stallStepsValue )
				{
					// A PICARD PHASE THAT CRAWLS HANDS OFF, as one that runs
					// out of budget does: it is a globalisation, not a solver.
					if ( ask( StepRecord::Site::Crawled, newtonResidualHistory.back() ) )
					{
						borderStepHistory.back().handedOff = true;
						crawlSteps = 0;
					}
					else
					{
						stalled = true;
						break;
					}
				}
			}

			/*
			 * THE STEP IS SETTLED, SO THE ELEMENT-LOCAL SOLVES ARE GIVEN A FRESH
			 * STARTING POINT -- and under the condensation this is the single
			 * thing that makes the border a derivative rather than noise.
			 *
			 * DarcyHybridization takes its local initial guess from the solution
			 * blocks at FormLinearSystem() time and keeps it for the life of the
			 * reduced system. Left alone, every local Newton in every residual
			 * evaluation restarts from the ORIGINAL guess, however far the trace
			 * has since travelled. Measured on nu = 4 at amplitude 10, n = 16,
			 * k = 2: 40,000 to 60,000 element-local iterations per outer step,
			 * most of them hitting the cap of 100 -- and a local solve that ran
			 * out of iterations returns whatever it had reached, which is not a
			 * function of anything. Differencing psi_ax by 9e-6 then moved
			 * max psi_h from 0.8961 to 2.04 and on the next step to 3.84. The
			 * corner of the border read 1.6e5 where it should read about 1, the
			 * step in psi_ax collapsed to 1e-8 against a constraint residual of
			 * 3e-3, and the iteration stalled -- looking exactly like a singular
			 * border and being nothing of the kind.
			 *
			 * Re-forming the system from the recovered state puts every local
			 * solve within one or two iterations of its answer, so it converges,
			 * so it is continuous in psi_ax, so the difference is a derivative.
			 * It also removes the cost: those tens of thousands of local
			 * iterations were the run time.
			 *
			 * The right hand side is rebuilt from zero exactly as prepare() does,
			 * and traceB comes back the same -- the essential trace values have
			 * not moved and the source is on the operator, not the right hand
			 * side -- so the residual being differenced does not drift.
			 *
			 * NONE OF WHICH APPLIES UNDER NPC, and that is the point rather than
			 * an omission: there is no element-local non-linear solve, so there is
			 * no seed to freeze, no local iteration count to blow up, and nothing
			 * for a stale linearisation to corrupt. q and psi are Newton state and
			 * are already in `unknown`.
			 */
			sourceColumn( unknown, s, column );
		}

		psiAxisValue = s;
		psiBoundaryValue = sB;
		// The knots where the solve left them, whose table the source holds.
		if ( gaugeBordered )
			midplaneGaugeCrossingValues = gaugeR;
		/*
		 * A SOLVE THAT CONVERGED ON ITS FIRST RESIDUAL HAS NOT LOCATED ANYTHING
		 * YET, AND IS LOCATED ONCE HERE, ON ITS ANSWER.
		 *
		 * Iteration 0's constraint is the cold reference's, evaluated on a state
		 * with no axis, so the flag reads false for it by construction -- and
		 * the note beside `target` records why that evaluation is left alone.
		 * A solve that ends there, a restart at its own answer, then reported
		 * "the largest NODAL value: NO O-point was reachable" at ( 0, 0 ) while
		 * psi_ax sat exactly at the O-point, and handed the next solve no seed.
		 * One search on the converged iterate takes no Newton step and changes
		 * no number; it makes the report and the next solve's seed true.
		 */
		if ( hasNormalisation && !constraintLocated && !axisIsPrescribed
		     && axisConstraintChoice == AxisConstraint::LocatedAxis )
		{
			double located = 0.0;
			if ( locateAxisPoint( unknown, s, located, nullptr, nullptr ) )
				constraintLocated = true;
		}

		// Where the constraint ended up, so a caller can tell a located axis from
		// the annulus-branch fallback without re-running a search of its own.
		axisLocatedValue = constraintLocated;
		axisRValue = constraintLocated ? previousAxisR : 0.0;
		axisZValue = constraintLocated ? previousAxisZ : 0.0;
		// A PRESCRIBED POINT IS WHERE psi_ax WAS ATTAINED, so it is reported --
		// but the flag stays false, because nothing was located, and that flag
		// is what seeds LocatedAxis's warm start on the next solve. A point
		// handed to a seeded root search as though it were an O-point would be
		// followed to whatever extremum is nearest it.
		if ( axisIsPrescribed )
		{
			axisRValue = axisFluxR;
			axisZValue = axisFluxZ;
		}
		// XP-3: where the border left the X-point, so a re-solve continues from
		// it rather than from the original guess -- the same rule the profile
		// scale follows. `located` says the point was still in the mesh at the
		// end, which is the only way this path can end without having thrown.
		if ( xPointIsUnknown )
		{
			xPointRValue = xR;
			xPointZValue = xZ;
			xPointLocatedValue = xElement >= 0;
		}
		if ( currentIsUnknown )
		{
			currentScaleValue = sL;
			// THE ROW THE LAST MERIT JUDGED, which is the final iterate's: every
			// accepted state re-reads constraintL. `currentIntegral` is the one
			// the last STEP was assembled from, an iterate behind: reported, it
			// gives the cold limited-tokamak run in single I_p = 3.001027e+05
			// for a state carrying 3.000004e+05, and a solve that takes no
			// step the starting iterate's.
			plasmaCurrentValue = targetMuZeroCurrent + constraintL;
			if ( normalisedSource )
				normalisedSource->setCurrentScale( sL );
		}
		normalisationResidualValue = constraint;
		if ( inverseSolve )
			targetResidualValues = targetReport();
		// Both, for the reason above: leaving the source at psi_bnd = 0 after the
		// solve makes every later evaluation -- postProcess(), the estimator, the
		// sampler -- read a different source from the one that was solved.
		if ( normalisedSource )
			normalisedSource->setNormalisation( s, sB );

		readFactorisationCounts( linear, symbolicFactorisationCount,
		                         numericFactorisationCount );

		longestCrawlValue = longestCrawl;
		newtonStoppedAtRoundOffValue = converged && stoppedAtRoundOff;
		if ( stalled )
			throw std::runtime_error( "meq::GradShafranovSolver::solve: the bordered Newton has stopped moving: "
			                          + std::to_string( crawlSteps ) + " steps in a row took less than 1/64 of the "
			                          "Newton step" );
		if ( !converged )
			throw std::runtime_error( "meq::GradShafranovSolver::solve: the non-linear iteration did not converge" );
	}

	void GradShafranovSolver::solve()
	{
		++hybridizationGeneration;
		if ( labelReadingChoice == LabelReading::PostProcessed )
			solveReadingPostProcessedLabels();
		else
		{
			labelReadingPassCount = 0;
			solveChecked();
		}
	}

	void GradShafranovSolver::setLabelReading( LabelReading choice )
	{
		labelReadingChoice = choice;
		axisLabelCorrectionValue = 0.0;
		boundaryLabelCorrectionValue = 0.0;
	}

	GradShafranovSolver::LabelReading GradShafranovSolver::labelReading() const
	{
		return labelReadingChoice;
	}

	int GradShafranovSolver::labelReadingPasses() const
	{
		return labelReadingPassCount;
	}

	double GradShafranovSolver::axisLabelCorrection() const
	{
		return axisLabelCorrectionValue;
	}

	double GradShafranovSolver::boundaryLabelCorrection() const
	{
		return boundaryLabelCorrectionValue;
	}

	double GradShafranovSolver::postProcessedMinusPotentialAt( double radius, double z ) const
	{
		int element = -1;
		mfem::IntegrationPoint reference;
		locateReferencePoint( radius, z, element, reference );
		return postProcessedPotential().GetValue( element, reference )
		       - potential().GetValue( element, reference );
	}

	void GradShafranovSolver::solveReadingPostProcessedLabels()
	{
		/*
		 * THE LABELS FROM psi*, BY DEFECT CORRECTION. Each prescribed label's
		 * row is psi_label - psi_h( x ) - c = 0 with c a constant, so the
		 * bordered Newton inside each pass is exactly the one it always was;
		 * between passes c becomes ( psi* - psi_h )( x ) on the pass's answer.
		 * At the fixed point the label IS psi*( x ), k+2 where psi_h( x ) is
		 * k+1 with a constant that moves with where the point falls in its
		 * element -- and an operator coefficient read through the labels
		 * (setAnisotropy()'s Argument::NormalisedFlux) carries that error into
		 * psi*, which then cannot beat it. ANISOTROPY-PLAN.md, AN-2b.
		 *
		 * Each pass after the first starts from the last one's whole iterate
		 * and labels, so it costs a few Newton steps and not a cold solve.
		 */
		bool const axisPointed = normalisedSource != nullptr
		                         && axisConstraintChoice == AxisConstraint::PrescribedPoint
		                         && axisFluxPointIsSet;
		bool const boundaryPointed = normalisedSource != nullptr && boundaryFluxIsUnknown
		                             && !xPointIsUnknown
		                             && limiterConstraintChoice == LimiterConstraint::ExactPoint;
		if ( !axisPointed && !boundaryPointed )
			throw std::logic_error( "meq::GradShafranovSolver::solve: LabelReading::PostProcessed reads a label from psi* at its prescribed point, and neither label is at one: setAxisFluxPoint() with AxisConstraint::PrescribedPoint, or setBoundaryFluxPoint(), on a normalised source" );

		axisLabelCorrectionValue = 0.0;
		boundaryLabelCorrectionValue = 0.0;
		labelReadingPassCount = 0;

		int const maximumPasses = 12;
		for ( int pass = 0; pass < maximumPasses; ++pass )
		{
			solveChecked();
			++labelReadingPassCount;
			postProcess();

			double const axisCorrection
				= axisPointed ? postProcessedMinusPotentialAt( axisFluxR, axisFluxZ ) : 0.0;
			double const boundaryCorrection
				= boundaryPointed ? postProcessedMinusPotentialAt( boundaryFluxR, boundaryFluxZ ) : 0.0;
			double const change = std::max( std::abs( axisCorrection - axisLabelCorrectionValue ),
			                                 std::abs( boundaryCorrection - boundaryLabelCorrectionValue ) );
			double const span = std::abs( psiAxis() - psiBoundary() );

			// Settled when the correction no longer moves at the scale the
			// labels themselves are resolved to: the pass's answer was solved
			// with corrections this close to its own.
			if ( change <= labelReadingTolerance*span )
				return;

			axisLabelCorrectionValue = axisCorrection;
			boundaryLabelCorrectionValue = boundaryCorrection;

			setInitialState( state(), exteriorCoefficients() );
			setAxisFluxInitial( psiAxis() );
			if ( boundaryFluxIsUnknown )
				setBoundaryFluxInitial( psiBoundary() );
		}

		std::ostringstream message;
		message << "meq::GradShafranovSolver::solve: LabelReading::PostProcessed did not settle in "
		        << maximumPasses << " passes; the labels' correction is still moving by more than "
		        << labelReadingTolerance << " of the span";
		throw std::runtime_error( message.str() );
	}

	void GradShafranovSolver::solveChecked()
	{
		// A Delta that reads psi cannot be checked before the solve, so the
		// solved psi is. A transient excursion past the limit inside Newton is
		// not refused; an ANSWER past it is. And a solve that FAILS with its
		// last iterate past the limit says so, since past it the operator is
		// indefinite and that, not the iteration, is the likely cause.
		bool const readsPsi = anisotropyReadsTheSolution();
		if ( anisotropyValue != nullptr && currentIsUnknown )
			throw std::logic_error( "meq::GradShafranovSolver::solve: a prescribed plasma current (setPlasmaCurrent) beside an anisotropy (setAnisotropy) is not built: the constraint integrates F/R, which is the toroidal current only at Delta = 0" );
		try
		{
			solveBody();
		}
		catch ( std::runtime_error const & )
		{
			if ( readsPsi )
				checkSolvedAnisotropy( false );
			throw;
		}

		if ( readsPsi )
			checkSolvedAnisotropy( transferPath != nullptr || exteriorCoupling != nullptr );
	}

	void GradShafranovSolver::solveBody()
	{
		longestCrawlValue = 0;
		newtonTargetValue = 0.0;
		newtonStoppedAtRoundOffValue = false;
		// IV-3's unknowns are border unknowns, and only the bordered path has a
		// border. Refused before any dispatch, since two of them return early.
		if ( ( !freeCircuitList.empty() || !inverseTargetList.empty() )
		     && !normalisedSource )
			throw std::logic_error(
				"meq::GradShafranovSolver::solve: free coil currents and their "
				"targets are border unknowns and rows of the bordered Newton, "
				"which runs only with setSource( NormalisedSource &, double )" );

		/*
		 * PHASE C OF DEVICE-PLAN.md section 3.3 -- *run the problem on the
		 * device, receiving only diagnostic data*. Crossings counted between
		 * here and downloadSolution() are the ones residency has to drive to
		 * zero; the ones in phase B and phase D are the design.
		 *
		 * A SCOPE AND NOT AN ASSIGNMENT, because solve() is re-entrant:
		 * solveByPicardThenNewton() calls it for its second stage, and every
		 * path calls prepare() -- which is phase B -- from inside it.
		 * PhaseScope restores what it found rather than returning to a
		 * default, so the inner call cannot leave the outer one mislabelled.
		 * Same hazard as `profileStart` being a local rather than a member,
		 * three lines down.
		 */
		PhaseScope const residency( Phase::Solve );

		/*
		 * THE LEG PROFILE IS ZEROED HERE AND THE TOTAL CLOCK STARTS HERE, so the
		 * numbers belong to THIS solve and to nothing before it.
		 *
		 * At the very top, ahead of every dispatch below, because two of those
		 * dispatches leave through a `return` -- solveByPicardThenNewton() and
		 * solveByPicard() -- and a reset placed after them would leave the
		 * Picard paths reporting the legs of whatever ran last. They accumulate
		 * no legs of their own, so what they report is a total and four zeroes,
		 * which is the truthful answer for a path that builds no Jacobian.
		 *
		 * `profileStart` is deliberately a local and not a member: solve() can be
		 * re-entered -- solveByPicardThenNewton() calls it for stage 2 -- and a
		 * member would have the inner call overwrite the outer one's start.
		 */
		profile = StepProfile{};
		/*
		 * BESIDE THE PROFILE AND NOT PER SOLVE, WHICH IS A CORRECTION.
		 *
		 * These were reset at the top of solveWithNormalisation(), so on a
		 * run with several support sweeps they reported the LAST sweep alone
		 * while `profile.axisCalls` beside them counted every one --
		 * `machine-f-diiid` read "6 taken" against 19 axis calls, which looks
		 * like thirteen declines and is three solves. *Two counters printed
		 * on the same line have to be reset in the same place.*
		 */
		axisDeviceTaken = 0;
		axisDeviceDeclined = 0;

		// Level 2. Process-wide and static, so it is reset here beside the legs
		// and read in the same destructor that closes the total. See StepProfile.
		mfem::DarcyHybridization::ResetComputeHTime();
		mfem::DarcyHybridization::ResetNPCTraversalTime();
		mfem::DarcyNPCSolver::ResetStagingTime();

		double const profileStart = profileNow();
		/*
		 * AND THE RUN-LEVEL ACCUMULATION, WHICH IS WHAT MAKES THE LEGS ADD UP
		 * TO A RUN RATHER THAN TO ONE solve().
		 *
		 * `profile` is this solve's and is zeroed above, which is right for
		 * "where did a step go" and useless for "where did the run go": a
		 * moving-support run calls solve() once per sweep and an adaptive one
		 * once per cycle, so the reported legs were the LAST of them and the
		 * driver had no way to add the others up.
		 *
		 * DEPTH-GUARDED, because solveByPicardThenNewton() calls solve()
		 * again for its second stage and an unguarded accumulator would count
		 * that run twice. The inner call still zeroes `profile`, so on that
		 * path what is accumulated is the inner solve's legs under the outer
		 * solve's total -- the same limitation `profile` itself has there, and
		 * documented in StepProfile rather than papered over.
		 */
		struct ProfileTotal
		{
			GradShafranovSolver::StepProfile &p;
			GradShafranovSolver::StepProfile &run;
			int &depth;
			double t0;
			double c0;
			ProfileTotal( GradShafranovSolver::StepProfile &pIn,
			              GradShafranovSolver::StepProfile &runIn,
			              int &depthIn, double t0In )
				: p( pIn ), run( runIn ), depth( depthIn ), t0( t0In ),
				  c0( profileCpuNow() )
			{
				++depth;
			}
			~ProfileTotal()
			{
				p.totalSeconds = profileNow() - t0;
				p.totalCpuSeconds = profileCpuNow() - c0;
				p.computeHSeconds = mfem::DarcyHybridization::GetComputeHTime();
				p.computeHCalls = mfem::DarcyHybridization::GetComputeHCalls();
				p.npcReduceSeconds = mfem::DarcyHybridization::GetNPCReduceTime();
				p.npcRecoverSeconds = mfem::DarcyHybridization::GetNPCRecoverTime();
				p.npcStagingSeconds = mfem::DarcyNPCSolver::GetStagingTime();
				if ( --depth == 0 )
					run.add( p );
			}
		} const profileTotal{ profile, runProfile, solveDepth, profileStart };

		// The Picard paths iterate a fixed point on the POTENTIAL through KINSOL
		// rather than a NewtonSolver, in solveByPicard(). This count is stale on
		// a solver reused across globalisations otherwise; the handoff
		// republishes it after stage 2.
		picardIterationCount = 0;

		// Before the Picard dispatches below, not after: a normalised source with
		// a Picard globalisation would otherwise be routed into a fixed point on
		// the potential that has no idea psi_ax is an unknown, and would converge
		// to the solution of a different problem.
		if ( normalisedSource && globalisationChoice != Globalisation::None
		     && globalisationChoice != Globalisation::BorderedPicardThenNewton )
			throw std::logic_error( "meq::GradShafranovSolver::solve: psi_ax as an unknown is implemented for Globalisation::None and Globalisation::BorderedPicardThenNewton only -- the KINSOL paths drive a residual of their own and the unbordered Picard ones build no Jacobian to border" );

		// AND THE OTHER WAY ROUND, because the failure would otherwise be
		// silent: the bordered handoff has nothing to hand off WITHOUT a border.
		// solveWithNormalisation() is the only function that reads phaseCount,
		// and an unbordered run never reaches it -- so asking for this on a
		// fixed-boundary solve would run an ordinary Newton and report Picard
		// iterations of zero, which reads like a globalisation that did nothing
		// rather than like one that was never run. Globalisation::PicardThenNewton
		// is the unbordered route and the message says so.
		if ( !normalisedSource && !cutPlasmaEdgeSolve()
		     && globalisationChoice == Globalisation::BorderedPicardThenNewton )
			throw std::logic_error( "meq::GradShafranovSolver::solve: Globalisation::BorderedPicardThenNewton needs a border to keep -- set a meq::NormalisedSource, or use Globalisation::PicardThenNewton, which is the unbordered handoff" );

		/*
		 * THE CUT RULE'S SOLVE IS EDGE-NEWTON-PLAN.md SECTION 3's LOOP, AND
		 * NOTHING ELSE. The residual's support is re-decided at every
		 * evaluation, line-search trials included, and an undamped Newton
		 * across a classification switch two-cycles with an exact Jacobian
		 * (M-430): the globalisation is owed. The loop is
		 * solveWithNormalisation()'s, with its Armijo test on the merit and
		 * its linearisation chosen per step by a meq::LinearisationPolicy, so
		 * the KINSOL and Picard routes, which drive iterations of their own,
		 * are refused rather than run beside it.
		 */
		if ( cutPlasmaEdgeSolve() && globalisationChoice != Globalisation::None
		     && globalisationChoice != Globalisation::BorderedPicardThenNewton )
			throw std::logic_error( "meq::GradShafranovSolver::solve: the cut rule at the plasma edge solves by EDGE-NEWTON-PLAN.md section 3's loop, under Globalisation::None or Globalisation::BorderedPicardThenNewton (or a meq::LinearisationPolicy); the KINSOL and unbordered Picard routes drive iterations of their own" );

		/*
		 * XP-1's CONNECTIVITY TEST IS NPC-ONLY, AND IT REFUSES RATHER THAN
		 * QUIETLY GIVING BACK THE POINTWISE SUPPORT.
		 *
		 * The fill reads the POTENTIAL out of the iterate, and under
		 * CondenseThenLinearise the iterate is the trace alone -- psi is a
		 * function of it, recovered element by element inside the elimination,
		 * and there is no state to read a support from at the point the residual
		 * is being assembled. Downgrading silently would leave a run that asked
		 * for a connected plasma solving for a level set instead, which is the
		 * whole defect XP-1 exists to fix, arrived at by a different route.
		 *
		 * The Picard paths below are already out: the fill needs a normalised
		 * source, and solve() refuses one beside any globalisation but None and
		 * BorderedPicardThenNewton before it reaches here.
		 */
		if ( nonlinearSource && globalisationChoice == Globalisation::PicardThenNewton )
		{
			solveByPicardThenNewton();
			return;
		}

		if ( nonlinearSource && ( globalisationChoice == Globalisation::AndersonPicard
		                          || globalisationChoice == Globalisation::PicardOnly ) )
		{
			solveByPicard();
			return;
		}

		/*
		 * WHETHER q AND psi COME BACK IN `solution` OR HAVE TO BE REBUILT.
		 *
		 * Under NonlinearOrdering::NPC they are Newton state: the outer unknown
		 * is the whole ( q, psi, psihat ) vector, which IS `solution`, so they
		 * are already there when the iteration returns and there is nothing to
		 * recover. Under the condensation the unknown is the trace alone and the
		 * fields are a function of it, so RecoverFEMSolution() is what produces
		 * them; the linear path is the same.
		 *
		 * Skipping it under NPC is a correctness decision and not a saving.
		 * RecoverFEMSolution() runs ComputeSolution(), whose element-local solves
		 * are NON-LINEAR under this discretisation, and upstream records that
		 * function as never having been exercised against an NPC solution. Asking
		 * an unchecked back-substitution to reproduce fields MEQ already holds
		 * exactly is a way to lose them, not a way to confirm them.
		 */
		bool const fieldsAreState = usesNonlinearForms();

		// psi_ax has to be in the source before anything assembles, so that
		// prepare() and the first residual evaluation see the same normalisation.
		if ( normalisedSource )
			normalisedSource->setNormalisation( psiAxisValue );

		{
			// THE FIRST ASSEMBLY IS THE SAME LEG AS EVERY LATER ONE. It was
			// untimed, so a full FormLinearSystem() per solve() -- 0.16 s of a
			// 0.7 s diverted-machine step -- sat in `otherSeconds()` while the
			// re-assemblies inside the Newton loop had a leg of their own.
			// Same function, same work, same leg.
			LegTimer const timer( profile.prepareSeconds,
			                      profile.prepareCpuSeconds,
			                      profile.prepareCalls );
			// setInitialState()'s coefficients BEFORE the preparation, since the
			// datum it assembles reads them live.
			if ( initialStateGiven && exteriorCoupling )
				exteriorCoefficientValues = initialStateCoefficients;
			prepare();
			// Consumed by this solve: a later one seeds from the guess again.
			// Remembered, because the cold reference below prepares twice more
			// and the second of those is the one Newton starts from.
			stateGivenThisSolve = initialStateGiven;
			initialStateGiven = false;
		}

		if ( normalisedSource || exteriorCoupling || cutPlasmaEdgeSolve() )
		{
			solveWithNormalisation();
		}
		else if ( nonlinearSource )
		{
			/*
			 * THE COLD REFERENCE IS TAKEN FIRST, AND BY PREPARING WITHOUT THE
			 * GUESS RATHER THAN BY EDITING THE TRACE. Both halves of that are
			 * bug fixes; see the note where the tolerance is set for the
			 * measurement, and note that it has to happen HERE, before anything
			 * binds a reference to the reduced operator, because the second
			 * prepare() replaces it.
			 *
			 * IT IS A NORM OF A DIFFERENT VECTOR UNDER THE TWO ORDERINGS, and
			 * that is correct rather than something to reconcile. NPC's residual
			 * is the full ( q, psi, psihat ) system and the condensation's is the
			 * trace alone, so the two reference values are not comparable -- but
			 * neither is either one's residual history, and the reference exists
			 * only to set a target in the same units as the history it gates.
			 * Comparing the two paths means comparing the SOLUTIONS, which is
			 * what the suite does.
			 */
			auto coldNorm = [ & ]()
			{
				mfem::DarcyNPCOperator cold( *darcy->GetHybridization(),
				                             blockOffsets, darcyRhs );
				mfem::Vector coldResidual( cold.Height() );
				cold.Mult( solution, coldResidual );
				return coldResidual.Norml2();
			};

			double coldReference = -1.0;
			if ( initialGuess )
			{
				mfem::Coefficient *const guess = initialGuess;
				initialGuess = nullptr;
				prepare();

				coldReference = coldNorm();

				// AND THE WHOLE ITERATE AGAIN, IF THERE WAS ONE. The cold
				// preparation above is cold by construction -- the state was
				// consumed before it -- but this one is what Newton starts
				// from, and without the flag it would seed from psi_h alone and
				// discard setInitialState()'s q and psihat: a restart at the
				// answer then started worse than a cold run. M-298.
				initialGuess = guess;
				initialStateGiven = stateGivenThisSolve;
				prepare();
				initialStateGiven = false;
			}

			ResidualRecorder recorder( newtonResidualHistory );

			// NewtonSolver::Mult calls prec->SetOperator( *grad ) on THIS object
			// once per iteration, and the trace system's sparsity does not change
			// between them -- so without the reuse the ordering is recomputed and
			// thrown away every step, at a fifth to a quarter of the factorisation.
			// The pattern is compared entry by entry rather than assumed, so a
			// pattern that did change is re-analysed and the answer is unaffected.
			std::unique_ptr<mfem::Solver> const linearOwned =
				makeTraceSolver( traceSolverChoice, true, traceSolverStatisticsValue,
				                 traceRefinementCapValue );
			mfem::Solver &linear = *linearOwned;

			// The trace leg. Wrapped HERE, before mfem::DarcyNPCSolver receives
			// it, so that the factorisation and the backsolve are timed wherever
			// MFEM chooses to call them from -- and so that ONE wrapper covers
			// both orderings, the condensation handing this straight to Newton
			// while NPC hands it to the elimination.
			TimedSolver timedLinear( linear, profile );

			// The reduced operator is DarcyHybridization itself, whose GetGradient()
			// differentiates the assembled residual rather than the continuous
			// equation. That is the point of doing it this way: CEDRES++ rejected
			// the continuous-level derivative because it "seems to blow up if psi
			// reaches a critical point", and a Jacobian obtained by differentiating
			// the discrete residual cannot disagree with the residual by
			// construction. What it can disagree with is the physics, and only a
			// convergence study against a closed form catches that.
			/*
			 * NPC: THE UNKNOWN IS THE WHOLE SYSTEM, AND MEQ ALREADY HAD IT.
			 *
			 * mfem::DarcyNPCOperator is an Operator on ( q, psi, psihat )
			 * together -- Nguyen, Peraire & Cockburn eqs (14)-(18) -- with the
			 * Jacobian solved by hybridized elimination inside
			 * mfem::DarcyNPCSolver: reduce to the trace, solve there once, recover
			 * the local increments. Every element-local operation is ONE linear
			 * solve against ONE factorisation, and GetNumLocalNLIterations()
			 * staying at zero is the acceptance signal that it really is NPC.
			 *
			 * It costs MEQ almost nothing to give the fields to Newton, because
			 * `solution` has always been a three-block vector on `blockOffsets`
			 * with darcyFlux, potentialGf and traceGf MakeRef'd into it. That IS
			 * the NPC unknown, block for block. So the fields are already in
			 * place when Mult() returns and RecoverFEMSolution() drops out of this
			 * path entirely -- see the guard on it below, which is not an
			 * optimisation: upstream records ComputeSolution() as never having
			 * been exercised against an NPC solution, and running the
			 * condensation's element-local NON-LINEAR back-substitution over an
			 * answer that already satisfies the full system would be asking a
			 * question nobody has checked for an answer MEQ already has.
			 *
			 * `darcyRhs` is the ( flux, potential ) load and is held BY REFERENCE
			 * by the operator, so it must outlive it; it is a member, and
			 * formSystem() has already pointed it at rhs's first two blocks.
			 */
			std::unique_ptr<mfem::DarcyNPCOperator> npc =
				std::make_unique<mfem::DarcyNPCOperator>(
					*darcy->GetHybridization(), blockOffsets, darcyRhs );
			std::unique_ptr<mfem::DarcyNPCSolver> npcLinear =
				std::make_unique<mfem::DarcyNPCSolver>( timedLinear );

			mfem::Operator &bareOperator = *npc;

			/*
			 * XP-1. The plasma's connected component is a functional of the
			 * iterate, so it is refreshed before every residual and every
			 * Jacobian -- which is what wrapping the operator buys and what a
			 * call in one place would not: the two must be taken at the SAME
			 * support or the Jacobian is differentiating a different function.
			 *
			 */
			// The residual and gradient legs. INNERMOST, inside both wrappers
			// below, so the flood fill and the shift are charged elsewhere.
			TimedOperator timedOperator( bareOperator, profile );

			std::unique_ptr<ComponentRefreshed> refreshed;
			if ( plasmaComponentWanted() && !plasmaSupportFrozenValue )
				refreshed = std::make_unique<ComponentRefreshed>(
					timedOperator,
					[ this ]( mfem::Vector const &x )
					{
						// The component leg, taken here rather than inside
						// refreshPlasmaComponent() because this is the only place
						// that knows the call belongs to a Newton step: the same
						// function is also reached from the post-processing.
						double const t0 = profileNow();
						double const c0 = profileCpuNow();
						refreshPlasmaComponent( x );
						profile.componentSeconds += profileNow() - t0;
						profile.componentCpuSeconds += profileCpuNow() - c0;
						++profile.componentCalls;
					} );

			// AND A STALE MASK IS DROPPED BEFORE THE FIRST RESIDUAL rather than
			// left to restrict a solve whose source no longer wants a fill --
			// see refreshPlasmaComponentMask(). Only when one is actually
			// active, so every solve that never filled is untouched, the
			// device's flag upload included.
			if ( !plasmaComponentWanted() && plasmaComponentMask.active() )
				refreshPlasmaComponent( solution );

			mfem::Operator &residualOperator =
				refreshed ? static_cast<mfem::Operator &>( *refreshed )
				          : static_cast<mfem::Operator &>( timedOperator );

			// The unknown, and the right hand side Newton subtracts from the
			// residual. BOTH RIGHT HAND SIDES ARE ZERO AND THEY ARE ZERO FOR
			// DIFFERENT REASONS, which is worth not conflating: under the
			// condensation ReduceRHS() zeroes traceB for a non-linear problem and
			// puts the load inside the operator, while under NPC the load is the
			// ( flux, potential ) pair passed to the operator and the trace row
			// carries none -- MEQ imposes psi = g_D as an ESSENTIAL condition,
			// not as a Neumann datum, and a Neumann datum is the one thing that
			// would have to ride here instead.
			mfem::Vector &unknown = solution;
			mfem::Vector newtonRhs( residualOperator.Height() );
			newtonRhs = 0.0;

			// KINSOL ignores the right hand side handed to Mult(), so the shift
			// has to be in the operator. Built unconditionally and used only on
			// the KINSOL paths: it costs one subtraction per residual evaluation
			// and keeps the two paths reading the same residual, which is what
			// makes a difference between them attributable to the line search.
			ShiftedResidual shifted( residualOperator, newtonRhs );

			std::unique_ptr<mfem::NewtonSolver> nonlinear;
			bool kinsol = false;

			switch ( globalisationChoice )
			{
				case Globalisation::None:
					// NO LINE SEARCH HERE, AND THAT IS MEASURED RATHER THAN
					// ASSUMED. Backtracking on the full residual is the
					// globalisation upstream recommends for NPC; implemented as a
					// NewtonSolver::ComputeScalingFactor subclass and measured, it
					// made EVERY case worse, including the five that converge
					// undamped. The reason is structural and is written up in
					// CLAUDE.md under *Why a line search on the full residual does
					// not work here*: the flux and trace rows of the NPC residual
					// are LINEAR, so a full step annihilates them exactly, and any
					// damping restores ( 1 - alpha ) of them. An l2 merit function
					// over the whole residual therefore rewards the very step that
					// ruins the potential block, alpha collapses to about 1e-2 and
					// the iteration creeps. KINSOL's line search fails identically,
					// on the same merit function. What works is
					// Globalisation::PicardThenNewton, which fixes WHERE the
					// iterate is rather than how far it steps.
					//
					// NOR ANY OF FOUR OTHER STEP CONTROLS, each measured on
					// GS-2 section 4.2 at k = 1 and recorded in CLAUDE_DECLINED.md,
					// *Step controls for the unbordered Newton*: an
					// error-oriented damping, pseudo-transient continuation on
					// the reaction, a Newton-Picard blend and a refusal of steps
					// that multiply the residual. Each either fails or slows the
					// resolved meshes, or moves converging solves to different
					// discrete roots, and none stops the coarse meshes wandering,
					// because what they wander between is several roots.
					nonlinear = std::make_unique<mfem::NewtonSolver>();
					break;
#ifdef MFEM_USE_SUNDIALS
				case Globalisation::LineSearch:
					nonlinear = std::make_unique<mfem::KINSolver>( KIN_LINESEARCH, true );
					kinsol = true;
					break;
				case Globalisation::KinsolNoLineSearch:
					nonlinear = std::make_unique<mfem::KINSolver>( KIN_NONE, true );
					kinsol = true;
					break;
#else
				case Globalisation::LineSearch:
				case Globalisation::KinsolNoLineSearch:
					throw std::logic_error(
						"meq::GradShafranovSolver::solve: a KINSOL globalisation was "
						"asked for but MFEM was built without MFEM_USE_SUNDIALS" );
#endif
				// NAMED RATHER THAN LEFT TO A default:, AND THAT IS THE WHOLE
				// VALUE OF WRITING THEM OUT. These three never arrive here --
				// solve() sends PicardThenNewton to solveByPicardThenNewton() and
				// the other two to solveByPicard() before this block is reached --
				// but the switch had no arm for them and no default either, so
				// falling through left `nonlinear` null and the SetOperator()
				// below dereferenced it. The invariant lived in two places that
				// did not reference each other.
				//
				// A default: would silence -Wswitch permanently, which is exactly
				// what should not happen: naming them keeps the warning live, so
				// a SEVENTH globalisation added tomorrow fails to compile here
				// rather than reaching a null pointer.
				case Globalisation::AndersonPicard:
				case Globalisation::PicardOnly:
				case Globalisation::PicardThenNewton:
					throw std::logic_error(
						"meq::GradShafranovSolver::solve: a Picard globalisation reached "
						"the Newton block, which means the dispatch at the top of solve() "
						"no longer routes it -- these paths iterate a fixed point on the "
						"potential and build no Newton solver" );
				// THE FOURTH, AND IT IS HERE FOR A DIFFERENT REASON FROM THOSE
				// THREE. BorderedPicardThenNewton does build a Newton solver --
				// MEQ's own, in solveWithNormalisation() -- so what makes it
				// unreachable here is not the absence of a Jacobian but the
				// dispatch: solve() sends it to the bordered path, and refuses
				// it outright when there is no border to keep. Arriving here
				// means one of those two has been changed without the other.
				case Globalisation::BorderedPicardThenNewton:
					throw std::logic_error(
						"meq::GradShafranovSolver::solve: Globalisation::BorderedPicardThenNewton "
						"reached the unbordered Newton block -- it is the bordered path's "
						"globalisation and solve() must route it to solveWithNormalisation() "
						"or refuse it" );
			}

			// The reduced operator is DarcyHybridization itself, whose GetGradient()
			// differentiates the assembled residual rather than the continuous
			// equation. That is the point of doing it this way: CEDRES++ rejected
			// the continuous-level derivative because it "seems to blow up if psi
			// reaches a critical point", and a Jacobian obtained by differentiating
			// the discrete residual cannot disagree with the residual by
			// construction. What it can disagree with is the physics, and only a
			// convergence study against a closed form catches that.
			//
			// SetOperator before SetSolver on both paths, because KINSolver
			// requires that order -- its SetSolver documents "must be called after
			// SetOperator()" -- and NewtonSolver does not care.
			if ( kinsol )
				nonlinear->SetOperator( shifted );
			else
				nonlinear->SetOperator( residualOperator );

			// The Jacobian solve. Under NPC it is the hybridized elimination
			// rather than a trace solve, and the difference is not optional: the
			// handle DarcyNPCOperator::GetGradient() returns is SOLVE-ONLY -- the
			// local blocks are factored in place, so J cannot be applied out of
			// them and its Mult() aborts. Handing the trace solver straight to
			// Newton would fail loudly, which is upstream's design and better
			// than the alternative.
			// The probe is a decorator and is installed only when the stage
			// walk is on, so an ordinary run has the solver Newton has always
			// had. It must OUTLIVE the Newton solver, which is why it is held
			// here rather than constructed in the call.
			std::unique_ptr<ProbedSolver> probedLinear;
			if ( stageChecksumWanted() )
			{
				probedLinear = std::make_unique<ProbedSolver>( *npcLinear );
				nonlinear->SetSolver( *probedLinear );
			}
			else
			{
				nonlinear->SetSolver( *npcLinear );
			}
			nonlinear->SetMonitor( recorder );

#ifdef MFEM_USE_SUNDIALS
			// KINSOL calls LinSysSetup every tenth step by default, which under
			// NPC makes this a LAGGED-JACOBIAN Newton: legitimate, and
			// self-consistent because the reduction and the recovery both
			// eliminate with whatever factorisation is currently held, but it
			// costs iterations -- upstream measures 12 against 4 on one case,
			// both converged to round-off. MEQ asks for a Jacobian per step so
			// that a KINSOL run and a plain Newton run differ in the LINE SEARCH
			// and in nothing else, which is what makes
			// kinsolAgreesWithNewtonWhereBothConverge worth asserting.
			if ( kinsol )
				static_cast<mfem::KINSolver &>( *nonlinear ).SetMaxSetupCalls( 1 );
#endif

			/*
			 * THE CONVERGENCE TARGET MUST NOT DEPEND ON WHERE THE ITERATION
			 * STARTED, AND MFEM'S DOES.
			 *
			 * NewtonSolver stops at || R || <= max( rel_tol * || r_0 ||, abs_tol )
			 * with || r_0 || measured at the iterate it was handed. A warm start
			 * makes || r_0 || small, so the target shrinks with it -- and a good
			 * enough guess drives the target below the round-off floor, where it
			 * can never be met. THE BETTER THE GUESS, THE MORE CERTAIN THE
			 * FAILURE, which is the exact opposite of what a restart is for.
			 *
			 * MEASURED on Example 5 at k = 3, n = 8, restarting from the converged
			 * answer. The solve reaches the floor in TWO iterations and is then
			 * reported as a failure at the thirtieth:
			 *
			 *     it 0   1.180694e-03
			 *     it 1   8.782203e-13
			 *     it 2   4.151551e-14      <- converged; the floor
			 *     ...    ~4e-14 for 28 more iterations, then FAIL
			 *
			 * because the target was max( 1e-12 * 1.18e-3, 1e-14 ) = 1e-14, under
			 * the 3.7e-14 this problem can actually reach. The same solve started
			 * cold has || r_0 || = 11.2, a target of 1.1e-11, and converges.
			 *
			 * THE FIX IS A REFERENCE THAT THE GUESS CANNOT MOVE: the residual at
			 * the COLD iterate -- the Dirichlet datum alone, which is where this
			 * solve would have started with no guess. rel_tol then keeps exactly
			 * the meaning it has always had, and a cold solve is bit-identical,
			 * because there the reference IS || r_0 ||. Only a warm one changes,
			 * and it changes from failing to converging in one step.
			 *
			 * It costs one extra residual evaluation, and only when a guess was
			 * set. On this path that is a full set of element-local solves, which
			 * is the price of the criterion meaning something.
			 */
			/*
			 * KINSOL HAS NO ROUND-OFF STOP, so its request is floored at ten
			 * eps by meq::newtonTolerance(). KINSolver runs its own loop and
			 * never consults the monitor below; NPC's NewtonSolver does, and
			 * stops at the round-off floor instead.
			 */
			double const relativeRequest =
				kinsol ? newtonTolerance( newtonRelativeTolerance ) : newtonRelativeTolerance;
			double const absoluteRequest =
				kinsol ? newtonTolerance( newtonAbsoluteTolerance ) : newtonAbsoluteTolerance;
			if ( coldReference >= 0.0 )
			{
				// A pure absolute target at the right scale. SetRelTol( 0 ) rather
				// than leaving it, because MFEM takes the LARGER of the two and a
				// live rel_tol would put || r_0 || back into the test.
				nonlinear->SetRelTol( 0.0 );
				nonlinear->SetAbsTol( std::max( absoluteRequest,
				                                relativeRequest*coldReference ) );
			}
			else
			{
				nonlinear->SetRelTol( relativeRequest );
				nonlinear->SetAbsTol( absoluteRequest );
			}

			/*
			 * THE ROUND-OFF STOP, newtonStoppedAtRoundOff()'s: below the
			 * request floored at ten eps, Newton goes on until the residual is
			 * within four ulps' worth of itself or a step stops halving it.
			 * KINSolver never consults the monitor.
			 */
			if ( !kinsol )
				recorder.setRoundOffStop(
					coldReference >= 0.0
					? std::max( newtonTolerance( newtonAbsoluteTolerance ),
					            newtonTolerance( newtonRelativeTolerance )*coldReference )
					: newtonTolerance( newtonAbsoluteTolerance ),
					newtonTolerance( newtonRelativeTolerance ), coldReference < 0.0,
					newtonMaxIterations, timedOperator );
			nonlinear->SetMaxIter( newtonMaxIterations );
			nonlinear->SetPrintLevel( -1 );

			// The Dirichlet data rides in traceX, so the iteration must start from
			// it rather than from zero. With iterative_mode false NewtonSolver
			// zeroes x on entry and the boundary condition disappears without a
			// word -- the residual is masked on those rows, so nothing complains.
			// KINSolver::Mult has the same line and the same consequence.
			nonlinear->iterative_mode = true;

			// newtonRhs on the Newton path, where Mult() subtracts it; ignored on
			// the KINSOL paths, where ShiftedResidual has already done so. The
			// unknown is `solution` entire under NPC and the trace alone under
			// the condensation.
			/*
			 * A DIVERGING ITERATION IS MEQ'S FAILURE TO REPORT, NOT MFEM'S.
			 * NewtonSolver refuses a non-finite residual norm by MFEM_VERIFY,
			 * an mfem::ErrorException that no caller of solve() expects and
			 * that leaves the non-finite iterate in the unknown. Single
			 * precision overflows a diverging Newton within the budget where
			 * double does not (AnisotropicConvergence's firehose refusal: the
			 * residual reaches 1.3e+06 at step 17 and then inf), so the same
			 * divergence reached the anisotropy's named refusal in one format
			 * and an MFEM verification in the other. Here it is the runtime
			 * error a budget spent is, with the last iterate whose residual was
			 * finite put back, so that solveChecked() checks a Delta that reads
			 * psi on THAT iterate rather than on a NaN. Told apart from any
			 * other MFEM error by the iterate left behind, or its residual,
			 * holding a non-finite entry. MEASUREMENTS.md M-350.
			 */
			try
			{
				nonlinear->Mult( newtonRhs, unknown );
			}
			catch ( mfem::ErrorException const & )
			{
				// Entry by entry, on the host and on this path out only:
				// Vector::Norml2() is the scaled l2 norm, which skips a NaN
				// entry (it compares against the running scale) and so reads
				// a NaN residual as finite, and Dot() overflows to inf where
				// every entry is finite. NewtonSolver's norm is the latter.
				auto allFinite = []( mfem::Vector const &v )
				{
					mfem::real_t const *const data = v.HostRead();
					for ( int i = 0; i < v.Size(); ++i )
						if ( !std::isfinite( static_cast<double>( data[ i ] ) ) )
							return false;
					return true;
				};
				bool diverged = !allFinite( unknown );
				if ( !diverged )
				{
					try
					{
						mfem::Vector left( residualOperator.Height() );
						residualOperator.Mult( unknown, left );
						diverged = !allFinite( left )
						           || !std::isfinite( static_cast<double>( mfem::InnerProduct( left, left ) ) );
					}
					catch ( ... )
					{
						diverged = false;
					}
				}
				mfem::Vector const &kept = recorder.lastFiniteIterate();
				if ( !diverged || kept.Size() != unknown.Size() )
					throw;
				unknown = kept;
				std::ostringstream message;
				message << "meq::GradShafranovSolver::solve: the non-linear iteration reached a"
				        << " residual that is not finite after step " << recorder.lastFiniteIteration()
				        << ", where it was " << ( newtonResidualHistory.empty()
				                                  ? 0.0 : newtonResidualHistory.back() )
				        << ". The solution holds that step's iterate, the last with a finite"
				        << " residual";
				newtonIterationCount = recorder.lastFiniteIteration() + 1;
				throw std::runtime_error( message.str() );
			}
			newtonIterationCount = nonlinear->GetNumIterations();
			newtonStoppedAtRoundOffValue = recorder.stoppedAtRoundOff;
			newtonTargetValue = coldReference >= 0.0
				? std::max( absoluteRequest, relativeRequest*coldReference )
				: std::max( absoluteRequest, relativeRequest
				            *( newtonResidualHistory.empty() ? 0.0
				                                             : newtonResidualHistory.front() ) );

			// Recorded so the reuse can be asserted on rather than timed: a Newton
			// solve refactorises once per iteration and must analyse ONCE.
			readFactorisationCounts( linear, symbolicFactorisationCount,
			                         numericFactorisationCount );

			// Loudly, and without a recovered solution: an iteration that ran out
			// of steps has produced a vector, not an equilibrium.
			if ( !nonlinear->GetConverged() )
				throw std::runtime_error( "meq::GradShafranovSolver::solve: the non-linear iteration did not converge" );
		}
		else
		{
			// No reuse here, deliberately: the linear path factorises once and
			// this object is destroyed straight after, so retaining the analysis
			// would buy nothing and cost a copy of the pattern.
			std::unique_ptr<mfem::Solver> const solver =
				makeTraceSolver( traceSolverChoice, false, traceSolverStatisticsValue,
				                 traceRefinementCapValue );
			solver->SetOperator( *reduced.Ptr() );
			solver->Mult( traceB, traceX );
		}

		if ( !fieldsAreState )
			darcy->RecoverFEMSolution( traceX, darcyRhs, darcySolution );

		// UNDER AN mfem::Device THE SOLVE WROTE THE BLOCKS THROUGH ALIASES OF
		// `solution`, AND darcyFlux / potentialGf / traceGf ARE SEPARATE ALIAS
		// REGISTRATIONS THAT NEVER HEARD ABOUT IT. An alias carries its own
		// validity flags, so reading one on the host after a device solve reads
		// the STALE HOST COPY -- silently, and zero is what it holds. On the
		// host path every flag already says host-valid and these are no-ops.
		solution.SyncToBlocks();
		darcyFlux.SyncMemory( solution.GetBlock( 0 ) );
		potentialGf.SyncMemory( solution.GetBlock( 1 ) );
		traceGf.SyncMemory( solution.GetBlock( 2 ) );

		// PHASE D: the answer returns, once, through counted funnels -- AFTER
		// the syncs above, which make the flags honest and move nothing. See
		// the declaration for why those are not this.
		downloadSolution();

		// The one place the sign convention is undone. See the file comment.
		// After the download, and ON THE HOST: `=` and Neg() are both
		// device-aware, so with `UseDevice()` set they uploaded the flux just
		// downloaded, negated it there, and the post-solve axis check's finder
		// brought it back -- 9.42 MB each way on `fixed-f-diiid`. Every reader
		// of `fluxGf` is host code. `-x` is what Neg() computes, so the values
		// are the same bits.
		{
			MFEM_VERIFY( fluxGf.Size() == darcyFlux.Size(),
			             "fluxGf and the flux block disagree in size" );
			mfem::real_t const *const from = darcyFlux.HostRead();
			mfem::real_t *const to = fluxGf.HostWrite();
			for ( int i = 0; i < darcyFlux.Size(); ++i )
				to[ i ] = -from[ i ];
		}

		// A new solution invalidates the old post-processing rather than being
		// silently paired with it.
		postProcessed = false;
		continuousPotentialGf.reset();
		continuousFluxGf.reset();
	}

	void GradShafranovSolver::downloadSolution()
	{
		PhaseScope const residency( Phase::Download );

		/*
		 * THE BASE AND ALL THREE OF ITS LONG-LIVED ALIASES, AND THE ALIASES
		 * ARE NOT REDUNDANT.
		 *
		 * `darcyFlux`, `potentialGf` and `traceGf` are MakeRef aliases onto the
		 * blocks of `solution`, made in the constructor, and an alias carries
		 * its OWN validity flags -- which is the whole of M-79 and the reason
		 * the three SyncMemory() calls above this exist. So bringing the base
		 * over says nothing about where an alias's data is, and a funnel on the
		 * base alone would leave exactly the three objects the output stage
		 * actually reads still pointing at the device. *A sync on the base
		 * cannot see data that is still on the alias*, and nor can a read.
		 *
		 * `fluxGf` is deliberately NOT here: it is a separate GridFunction that
		 * solve() assigns from `darcyFlux` immediately after this call, so its
		 * contents do not exist yet and reading it would funnel the previous
		 * solve's answer.
		 *
		 * Idempotent by construction -- a funnel on a host-valid buffer is a
		 * read that moves nothing -- so a caller with an outer loop may state
		 * its own phase D without paying twice.
		 *
		 * **ONE COPY, NOT TWO.** The aliases share the base's memory on both
		 * sides, so once the base is host-valid their host ranges are already
		 * current -- but their FLAGS still say device-only, and a funnel on
		 * each then copied its block down a second time: 17.7 MB twice on
		 * `fixed-f-diiid`. `SyncMemory()` copies flags and nothing else, and
		 * after the base's download the flags it copies are true of the
		 * aliases. solve() makes the base the authority before this is
		 * called, with the same syncs; this repeats them after the download
		 * moves the base. The alias funnels stay, as checks, and count no
		 * transfer.
		 */
		countedHostRead( solution, __LINE__ );
		solution.SyncToBlocks();
		darcyFlux.SyncMemory( solution.GetBlock( 0 ) );
		potentialGf.SyncMemory( solution.GetBlock( 1 ) );
		traceGf.SyncMemory( solution.GetBlock( 2 ) );
		countedHostRead( darcyFlux, __LINE__ );
		countedHostRead( potentialGf, __LINE__ );
		countedHostRead( traceGf, __LINE__ );
	}

	void GradShafranovSolver::postProcess()
	{
		++hybridizationGeneration;
		// PHASE E OF DEVICE-PLAN.md section 3.3 -- host, and nothing should
		// cross. A transfer counted here is a block phase D did not bring over,
		// which is a finding rather than a cost.
		PhaseScope const residency( Phase::Output );

		if ( !prepared )
			throw std::logic_error( "meq::GradShafranovSolver::postProcess: solve() has not been called" );

		// THIS USED TO REFUSE THE NON-LINEAR PATH, AND NO LONGER DOES.
		//
		// DarcyForm::ReconstructFluxAndPot() consulted only the LINEAR potential
		// mass form M_p, and MEQ's Newton path puts the whole potential block on
		// Mnl_p -- see buildForms() -- so the local problem got no potential mass
		// and no face constraint, was singular, and was factored and solved
		// anyway. What came back was not a degraded psi* but 1e15, without a word,
		// with psi_h agreeing to six figures either way.
		//
		// MFEM now lifts the non-linear potential integrators as a Jacobian frozen
		// at the computed potential, checking that the face constraint's gradient
		// does not depend on the trace -- which MEQ's constant tau satisfies, and
		// which is one more reason to keep it constant.
		//
		// MEASURED before this line was deleted, because a silent 1e15 is exactly
		// the failure a code read cannot detect. Example 5 on the Newton path,
		// L2( psi* ) over four dyadic meshes:
		//
		//     k = 1    rates 3.240, 3.101, 3.049      47x smaller than psi_h
		//     k = 2    rates 4.289, 4.114, 4.049     113x
		//     k = 3    rates 5.150, 5.062, 5.025     125x
		//
		// k+2 at every order, and buying the order it converges at rather than
		// merely converging. NewtonConvergence.cpp's
		// thePostProcessedPotentialSurvivesNewton is that measurement as an
		// assertion, and it is what would notice the defect returning.

		// DarcyForm::Reconstruct() builds the spaces on first use, so the second
		// call reuses them. The block vector handed in is the TWO-block view over
		// DarcyForm's own offsets, not the three-block solution: the trace arrives
		// separately as sol_r, and a three-block vector is the size mismatch
		// CLAUDE.md records against ReduceRHS().
		//
		// A Delta THAT READS B IS FROZEN AT THE SOLVED FLUX for the
		// reconstruction alone: MFEM lifts a flux law by its value and Jacobian
		// at zero flux, and at zero flux there is no B. See the law.
		struct FrozenField
		{
			GradShafranovSolver &solver;
			explicit FrozenField( GradShafranovSolver &solverIn )
				: solver( solverIn )
			{
				if ( solver.fieldAnisotropyValue == nullptr )
					return;
				solver.solvedFluxHost = solver.darcyFlux.HostRead();
				solver.fluxLawReadsTheSolvedFlux = true;
			}
			~FrozenField()
			{
				solver.fluxLawReadsTheSolvedFlux = false;
				solver.solvedFluxHost = nullptr;
			}
			FrozenField( FrozenField const & ) = delete;
			FrozenField &operator=( FrozenField const & ) = delete;
		} const frozen( *this );
		// A tau THAT FOLLOWS THE REACTION is frozen at the solved psi_h the
		// same way, and for the same kind of reason: Reconstruct() refuses a
		// state-dependent stabilisation. Frozen, it is the converged tau.
		struct FrozenTau
		{
			GradShafranovSolver &solver;
			FrozenTau( GradShafranovSolver &solverIn, mfem::GridFunction const &psi )
				: solver( solverIn )
			{
				solver.freezeReactionStabilisation( &psi );
			}
			~FrozenTau()
			{
				solver.freezeReactionStabilisation( nullptr );
			}
			FrozenTau( FrozenTau const & ) = delete;
			FrozenTau &operator=( FrozenTau const & ) = delete;
		} const frozenTau( *this, potentialGf );
		darcy->Reconstruct( darcySolution, traceX, totalFluxGf, enrichedFluxGf,
		                    postProcessedGf, enrichedTraceGf );

		// The same negation solve() applies to fluxGf, for the same reason: what
		// Reconstruct() writes is DarcyForm's -q. The total flux is deliberately
		// left alone -- it is defined by the constraint equation, which is written
		// in DarcyForm's convention throughout.
		enrichedFluxGf.Neg();

		/*
		 * AND IT IS NOT CHECKED HERE, WHICH IS A DECISION RATHER THAN AN
		 * OVERSIGHT.
		 *
		 * psi* is wrong on any element where dF/dpsi vanishes -- see the header,
		 * and NewtonConvergence.cpp's theReconstructionIsWrongWhereTheJacobianVanishes
		 * for the measurement. A version of this function did detect that, by
		 * comparing || psi* || against || psi_h ||, and it has been taken out: the
		 * condition it detects is a defect in a library MEQ does not own and is one
		 * flag test away from never arising, and a solver should not carry a
		 * standing defence against its dependency. The suite establishes the state
		 * of that defect; this code assumes the library works.
		 */
		postProcessed = true;
		continuousPotentialGf.reset();
		continuousFluxGf.reset();
	}

	void GradShafranovSolver::buildContinuousFields() const
	{
		if ( continuousPotentialGf )
			return;
		if ( !postProcessed )
			throw std::logic_error( "meq::GradShafranovSolver: the continuous fields psi~ and q~ are "
			                        "built from psi* and q*, so postProcess() comes first" );
		ContinuousFields fields = continuousInterpolant().apply( postProcessedGf, enrichedFluxGf, traceGf );
		continuousPotentialGf = std::move( fields.potential );
		continuousFluxGf = std::move( fields.flux );
	}

	ContinuousInterpolant const &GradShafranovSolver::continuousInterpolant() const
	{
		if ( !postProcessed )
			throw std::logic_error( "meq::GradShafranovSolver::continuousInterpolant: psi~ and q~ are "
			                        "interpolated from psi* and q*, so postProcess() comes first" );
		mfem::FiniteElementSpace const &potential = *postProcessedGf.FESpace();
		mfem::FiniteElementSpace const &flux = *enrichedFluxGf.FESpace();
		mfem::FiniteElementSpace const &trace = *traceGf.FESpace();
		if ( !continuousInterpolantValue || !continuousInterpolantValue->builtFor( potential, flux, trace ) )
			continuousInterpolantValue = std::make_shared<ContinuousInterpolant const>( potential, flux, trace );
		return *continuousInterpolantValue;
	}

	void GradShafranovSolver::setContinuousAxis( bool wanted )
	{
		continuousAxisChoice = wanted;
	}

	bool GradShafranovSolver::continuousAxis() const
	{
		return continuousAxisChoice;
	}

	StateInterpolant const &GradShafranovSolver::stateInterpolant() const
	{
		if ( !fluxFes || !potentialFes || !traceFes )
			throw std::logic_error( "meq::GradShafranovSolver::stateInterpolant: the solver has no spaces yet" );
		if ( !stateInterpolantValue || !stateInterpolantValue->builtFor( *fluxFes, *potentialFes, *traceFes ) )
			stateInterpolantValue = std::make_shared<StateInterpolant const>( *fluxFes, *potentialFes, *traceFes );
		return *stateInterpolantValue;
	}

	std::unique_ptr<mfem::GridFunction> GradShafranovSolver::continuousAxisFlux() const
	{
		StateInterpolant const &pair = stateInterpolant();
		bool const device = mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
		mfem::Vector continuous, search;
		pair.apply( solution, continuous, device );
		pair.searchCopy( continuous, solution, search, device );
		// The search's flux block holds -q~_h, the unknown's sign; flux() is q.
		// MFEM's device-aware copy, so it runs where the pair is.
		auto out = std::make_unique<mfem::GridFunction>( fluxFes.get() );
		out->UseDevice( true );
		// The flux block leads, so shrinking keeps it where it is.
		search.SetSize( out->Size() );
		out->Set( -1.0, search );
		return out;
	}

	void GradShafranovSolver::continuousAxisRow( mfem::Vector const &continuous, int element,
	                                             mfem::IntegrationPoint const &ip, double radius, double z,
	                                             bool envelope, bool device, double &value,
	                                             std::vector<int> &valueIndex, std::vector<double> &valueWeight,
	                                             std::vector<int> &envelopeIndex,
	                                             std::vector<double> &envelopeWeight ) const
	{
		StateInterpolant const &pair = stateInterpolant();
		double at[ 9 ];
		pair.pointValues( continuous, element, ip, at, device );

		/*
		 * psi_ax IS THE PHYSICAL FLUX AT THE AXIS: psi~_h plus psi_c, the
		 * latter on the value only and never on the row, since it does not
		 * depend on the unknown (CS-4). Exactly zero with no conductors.
		 */
		value = at[ 0 ] + conductorPsi( radius, z );

		// THE VALUE'S HALF: -dpsi~_h( x* )/du, x* held.
		std::vector<std::pair<int, double>> functional;
		double const none[ 2 ] = { 0.0, 0.0 };
		pair.pointFunctional( element, ip, -1.0, none, functional );
		pair.pullBack( functional, valueIndex, valueWeight );
		envelopeIndex.clear();
		envelopeWeight.clear();
		if ( !envelope )
			return;

		/*
		 * THE ENVELOPE'S HALF. x* is a root of q~_h + q_c, so
		 * d( x* )/du = -( grad( q~_h + q_c ) )^-1 dq~_h( x* )/du and the term
		 * -grad psi . d( x* )/du is w . dq~_h( x* )/du with
		 * w = ( grad( q~_h + q_c ) )^-T grad( psi~_h + psi_c ). The conductors
		 * enter w and not the row's shape; grad q_c is centrally differenced,
		 * as the q-driven tangent's axis root takes it. q~_h's sign is in the
		 * pull-back: the interpolant reads q_h = -( the flux block ).
		 */
		double gradPsi[ 2 ] = { at[ 1 ], at[ 2 ] };
		double gradQ[ 2 ][ 2 ] = { { at[ 5 ], at[ 6 ] }, { at[ 7 ], at[ 8 ] } };
		if ( conductorFieldSet != nullptr )
		{
			double dR = 0.0, dZ = 0.0;
			conductorFieldSet->gradPsi( radius, z, dR, dZ );
			gradPsi[ 0 ] += dR;
			gradPsi[ 1 ] += dZ;
			double const step = 1.0e-6*std::max( 1.0, std::abs( radius ) );
			double aR = 0.0, aZ = 0.0, bR = 0.0, bZ = 0.0;
			conductorFieldSet->flux( radius + step, z, aR, aZ );
			conductorFieldSet->flux( radius - step, z, bR, bZ );
			gradQ[ 0 ][ 0 ] += ( aR - bR )/( 2.0*step );
			gradQ[ 1 ][ 0 ] += ( aZ - bZ )/( 2.0*step );
			conductorFieldSet->flux( radius, z + step, aR, aZ );
			conductorFieldSet->flux( radius, z - step, bR, bZ );
			gradQ[ 0 ][ 1 ] += ( aR - bR )/( 2.0*step );
			gradQ[ 1 ][ 1 ] += ( aZ - bZ )/( 2.0*step );
		}

		/*
		 * THE DEGENERATE AXIS IS SKIPPED RATHER THAN APPROXIMATED: a
		 * near-singular grad q is a fold of the critical point, where d( x* )/du
		 * is unbounded and no finite row describes it. Relative to the
		 * matrix's own size, so scale free.
		 */
		double const determinant = gradQ[ 0 ][ 0 ]*gradQ[ 1 ][ 1 ] - gradQ[ 0 ][ 1 ]*gradQ[ 1 ][ 0 ];
		double const size = std::sqrt( gradQ[ 0 ][ 0 ]*gradQ[ 0 ][ 0 ] + gradQ[ 0 ][ 1 ]*gradQ[ 0 ][ 1 ]
		                               + gradQ[ 1 ][ 0 ]*gradQ[ 1 ][ 0 ] + gradQ[ 1 ][ 1 ]*gradQ[ 1 ][ 1 ] );
		if ( !( std::isfinite( determinant ) && std::isfinite( size )
		        && std::abs( determinant ) > 1.0e-12*size*size ) )
			return;
		// w solves grad q^T w = grad psi.
		double const w[ 2 ] = {
			( gradQ[ 1 ][ 1 ]*gradPsi[ 0 ] - gradQ[ 1 ][ 0 ]*gradPsi[ 1 ] )/determinant,
			( -gradQ[ 0 ][ 1 ]*gradPsi[ 0 ] + gradQ[ 0 ][ 0 ]*gradPsi[ 1 ] )/determinant };
		if ( !std::isfinite( w[ 0 ] ) || !std::isfinite( w[ 1 ] ) )
			return;
		pair.pointFunctional( element, ip, 0.0, w, functional );
		pair.pullBack( functional, envelopeIndex, envelopeWeight );
	}

	mfem::GridFunction const &GradShafranovSolver::continuousPotential() const
	{
		buildContinuousFields();
		return *continuousPotentialGf;
	}

	mfem::GridFunction const &GradShafranovSolver::continuousFlux() const
	{
		buildContinuousFields();
		return *continuousFluxGf;
	}

	bool GradShafranovSolver::isPostProcessed() const
	{
		return postProcessed;
	}

	mfem::GridFunction &GradShafranovSolver::postProcessedPotential()
	{
		return postProcessedGf;
	}

	mfem::GridFunction const &GradShafranovSolver::postProcessedPotential() const
	{
		return postProcessedGf;
	}

	mfem::GridFunction &GradShafranovSolver::postProcessedFlux()
	{
		return enrichedFluxGf;
	}

	mfem::GridFunction const &GradShafranovSolver::postProcessedFlux() const
	{
		return enrichedFluxGf;
	}

	mfem::GridFunction &GradShafranovSolver::totalFlux()
	{
		return totalFluxGf;
	}

	mfem::GridFunction const &GradShafranovSolver::totalFlux() const
	{
		return totalFluxGf;
	}

	mfem::GridFunction &GradShafranovSolver::potential()
	{
		return potentialGf;
	}

	mfem::GridFunction const &GradShafranovSolver::potential() const
	{
		return potentialGf;
	}

	mfem::GridFunction &GradShafranovSolver::flux()
	{
		return fluxGf;
	}

	mfem::GridFunction const &GradShafranovSolver::flux() const
	{
		return fluxGf;
	}

	mfem::GridFunction &GradShafranovSolver::trace()
	{
		return traceGf;
	}

	mfem::GridFunction const &GradShafranovSolver::trace() const
	{
		return traceGf;
	}

	mfem::FiniteElementSpace &GradShafranovSolver::fluxSpace()
	{
		return *fluxFes;
	}

	mfem::FiniteElementSpace &GradShafranovSolver::potentialSpace()
	{
		return *potentialFes;
	}

	mfem::FiniteElementSpace &GradShafranovSolver::traceSpace()
	{
		return *traceFes;
	}

	mfem::Operator &GradShafranovSolver::reducedOperator()
	{
		if ( !prepared )
			throw std::logic_error( "meq::GradShafranovSolver::reducedOperator: prepare() has not been called" );
		return *reduced.Ptr();
	}

	mfem::Vector &GradShafranovSolver::reducedRhs()
	{
		if ( !prepared )
			throw std::logic_error( "meq::GradShafranovSolver::reducedRhs: prepare() has not been called" );
		return traceB;
	}

	mfem::Vector &GradShafranovSolver::reducedSolution()
	{
		if ( !prepared )
			throw std::logic_error( "meq::GradShafranovSolver::reducedSolution: prepare() has not been called" );
		return traceX;
	}

	mfem::Array<int> const &GradShafranovSolver::essentialTraceDofs() const
	{
		if ( !built )
			throw std::logic_error( "meq::GradShafranovSolver::essentialTraceDofs: the forms have not been built" );
		return darcy->GetHybridization()->GetEssentialTrueDofs();
	}

	std::vector<double> const &GradShafranovSolver::newtonResiduals() const
	{
		return newtonResidualHistory;
	}

	std::vector<GradShafranovSolver::BorderStep> const &
	GradShafranovSolver::borderSteps() const
	{
		return borderStepHistory;
	}

	int GradShafranovSolver::picardIterations() const
	{
		return picardIterationCount;
	}

	long GradShafranovSolver::symbolicFactorisations() const
	{
		return symbolicFactorisationCount;
	}

	long GradShafranovSolver::numericFactorisations() const
	{
		return numericFactorisationCount;
	}

	int GradShafranovSolver::newtonIterations() const
	{
		return newtonIterationCount;
	}

	double GradShafranovSolver::newtonTarget() const
	{
		return newtonTargetValue;
	}

	bool GradShafranovSolver::newtonStoppedAtRoundOff() const
	{
		return newtonStoppedAtRoundOffValue;
	}

	GradShafranovSolver::StepProfile const &
	GradShafranovSolver::stepProfile() const
	{
		return profile;
	}

	GradShafranovSolver::StepProfile const &
	GradShafranovSolver::runStepProfile() const
	{
		return runProfile;
	}

	long GradShafranovSolver::localNonlinearIterations() const
	{
		if ( !built )
			throw std::logic_error( "meq::GradShafranovSolver::localNonlinearIterations: the forms have not been built" );
		return darcy->GetHybridization()->GetNumLocalNLIterations();
	}

	namespace
	{
		/// A quadrature rule of order 2k+4 on every geometry, so that the error
		/// integral is not itself what limits a measured rate.
		void errorRules( int order, mfem::IntegrationRule const **irs )
		{
			int const quadratureOrder = 2*order + 4;
			for ( int i = 0; i < mfem::Geometry::NumGeom; ++i )
				irs[ i ] = &( mfem::IntRules.Get( i, quadratureOrder ) );
		}
	}

	double GradShafranovSolver::potentialError( mfem::Coefficient &exact ) const
	{
		mfem::IntegrationRule const *irs[ mfem::Geometry::NumGeom ];
		errorRules( orderValue, irs );
		return potentialGf.ComputeL2Error( exact, irs );
	}

	double GradShafranovSolver::fluxError( mfem::VectorCoefficient &exact ) const
	{
		mfem::IntegrationRule const *irs[ mfem::Geometry::NumGeom ];
		errorRules( orderValue, irs );
		return fluxGf.ComputeL2Error( exact, irs );
	}

	double GradShafranovSolver::exactPotentialNorm( mfem::Coefficient &exact ) const
	{
		mfem::IntegrationRule const *irs[ mfem::Geometry::NumGeom ];
		errorRules( orderValue, irs );
		mfem::GridFunction zero( potentialGf );
		zero = 0.0;
		return zero.ComputeL2Error( exact, irs );
	}

	double GradShafranovSolver::exactFluxNorm( mfem::VectorCoefficient &exact ) const
	{
		mfem::IntegrationRule const *irs[ mfem::Geometry::NumGeom ];
		errorRules( orderValue, irs );
		mfem::GridFunction zero( fluxGf );
		zero = 0.0;
		return zero.ComputeL2Error( exact, irs );
	}

	double GradShafranovSolver::postProcessedPotentialError( mfem::Coefficient &exact ) const
	{
		if ( !postProcessed )
			throw std::logic_error( "meq::GradShafranovSolver::postProcessedPotentialError: postProcess() has not been called" );

		// orderValue + 1, because psi*_h lives one degree up and a rule chosen for
		// psi_h would be what limited the k+2 rate this exists to measure.
		mfem::IntegrationRule const *irs[ mfem::Geometry::NumGeom ];
		errorRules( orderValue + 1, irs );
		return postProcessedGf.ComputeL2Error( exact, irs );
	}

	int GradShafranovSolver::numTraceDofs() const
	{
		return traceFes->GetVSize();
	}

	int GradShafranovSolver::order() const
	{
		return orderValue;
	}

	double GradShafranovSolver::tau() const
	{
		return stabilization.tau();
	}

}
