#ifndef MEQ_NEWTONTAIL_HPP
#define MEQ_NEWTONTAIL_HPP

#include <vector>

namespace meq
{
	/**
	 * THE LINEAR TAIL OF A NEWTON HISTORY: the full Newton steps at its end
	 * that converged no faster than linearly. MFEM-free, so it is unit tested
	 * on histories as well as read off the bordered solve
	 * (GradShafranovSolver::linearTail()).
	 *
	 * WHY IT IS REPORTED. Near a root, a full Newton step on an exact
	 * Jacobian of a differentiable residual is quadratic. A tail of full
	 * steps that contracts at a constant rate says the Jacobian is not the
	 * residual's derivative there, or the residual is not differentiable --
	 * a quantity in it discontinuous in the state, as a reaction-following
	 * tau reading C^1 tables is at every knot. Such a solve converges, so
	 * nothing refuses it, and a crawl detector that reads only the line
	 * search's damping (GradShafranovSolver::longestCrawl()) never sees it:
	 * every step is whole. A converged solve that crawls is a defect report,
	 * and so is this.
	 *
	 * THE DEFINITION, each piece one the suite already uses.
	 * - A STEP IS LINEAR where it and the step before it were both full
	 *   Newton steps (damping 1, the Newton linearisation: a damped step's
	 *   contraction is the line search's, and a Picard step is linear by
	 *   design), both contracted, and the observed order
	 *   log( r_i/r_{i-1} )/log( r_{i-1}/r_{i-2} ) is at most
	 *   linearOrderCeiling, 1.5 -- RotatingMirror's quadraticTail() calls a
	 *   last triple above it quadratic, the midpoint of the linear order 1 and
	 *   the quadratic 2. An order below 1 is a contraction getting WORSE with
	 *   whole steps, which counts too. The triple never starts at the guess,
	 *   as quadraticTail()'s never does: the first step measures how far the
	 *   guess was, not the Jacobian.
	 * - THE TAIL is the run of linear steps that ends the history. The step
	 *   that ends the solve never counts, since a step that lands on the
	 *   round-off floor or under the stopping target reads an order the
	 *   target or the floor capped, but it ends the run unless it reads
	 *   linear too.
	 *   Where the solve stopped at its round-off floor, every residual within
	 *   floorBand of the last is that floor (tests/convergence/RoundOffFloor.hpp,
	 *   aboveTheFloor()) and is skipped, neither counted nor ending the run.
	 * - WHAT IT COST, which is what decides the warning: quadraticSteps is
	 *   how many steps a quadratic tail takes over the same reduction from
	 *   the same first step, the k-th contracting as the first to the power
	 *   2^(k-1); a tail of constant contraction over n steps needs
	 *   ceil( log2( n + 1 ) ) of them, so a linear tail of three steps or more
	 *   costs steps and one of two does not.
	 */
	struct LinearTail
	{
		/// The tail's steps; zero when the history ends quadratically.
		int steps = 0;
		/// The steps a quadratic tail from the tail's first step takes to the
		/// same residual; zero with no tail.
		int quadraticSteps = 0;
		/// The tail's mean contraction a step, ( r_end/r_start )^(1/steps).
		double contraction = 0.0;
		/// The residuals' indices the tail runs between: it takes
		/// r_first to r_last in `steps` steps.
		int first = -1;
		int last = -1;

		/// Whether the tail cost steps: more than a quadratic one would take.
		bool costsSteps() const
		{
			return steps > quadraticSteps;
		}
	};

	/// The observed order at or below which a step is linear: quadraticTail()'s.
	inline constexpr double linearOrderCeiling = 1.5;

	/// How far above the last residual a solve stopped at its round-off floor
	/// is still that floor: aboveTheFloor()'s.
	inline constexpr double floorBand = 4.0;

	/**
	 * The linear tail of @a residuals, r_0 to r_N.
	 *
	 * @param fullNewton  per step, r_i to r_{i+1}, whether it was a full
	 *        Newton step (damping 1, the Newton linearisation). Shorter than
	 *        N reads the missing steps as not full.
	 * @param stoppedAtRoundOff  the solve stopped at its round-off floor
	 *        (GradShafranovSolver::newtonStoppedAtRoundOff()), so r_N is it.
	 */
	LinearTail linearTail( std::vector<double> const &residuals, std::vector<bool> const &fullNewton,
	                       bool stoppedAtRoundOff );
}

#endif // MEQ_NEWTONTAIL_HPP
