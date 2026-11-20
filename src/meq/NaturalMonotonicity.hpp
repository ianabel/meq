#ifndef MEQ_NATURAL_MONOTONICITY_HPP
#define MEQ_NATURAL_MONOTONICITY_HPP

/**
 * @file NaturalMonotonicity.hpp
 * THE BORDERED NEWTON'S STEP ACCEPTANCE: DEUFLHARD'S NATURAL MONOTONICITY
 * TEST, WITH HIS PREDICTOR AND CORRECTOR FOR THE DAMPING.
 *
 * Deuflhard, *Newton Methods for Nonlinear Problems* (Springer 2004), section
 * 3.3, the error-oriented global Newton method NLEQ-ERR (`refs/Refs.md`). With
 * `dx = -J( x )^-1 F( x )` the Newton correction and, at a trial
 * `x + lambda dx`, the SIMPLIFIED correction
 *
 *     dxbar( lambda ) = -J( x )^-1 F( x + lambda dx ),
 *
 * the same factorisation applied to the trial's residual, the trial is
 * accepted when the contraction
 *
 *     Theta( lambda ) = || dxbar( lambda ) || / || dx ||
 *
 * passes `Theta <= 1 - restriction*lambda` (`Theta < 1` at restriction 0, the
 * reference's standard test; 1/4 is its restricted test, the default here).
 *
 * **WHY IT AND NOT A DECREASE OF || F ||.** Theta is invariant under
 * `F -> A F` for any nonsingular A (affine covariance): it measures progress
 * in the unknowns, where a residual norm measures it in whatever scaling the
 * equations happen to carry. MEQ's bordered residual mixes the trace rows, the
 * flux and potential rows and the border constraints; on the `j = 0` box a
 * full Newton step from a stall raises `|| R ||` 39 times and then converges
 * quadratically, so a decrease test on `|| R ||` admits only steps below about
 * 1e-3 and the loop crawls, while Theta accepts a quarter step
 * (MEASUREMENTS.md M-530).
 *
 * **THE DAMPING.** Before the first trial of a step (not the solve's first)
 * the predictor
 *
 *     mu = || dx_prev || || dxbar || / ( || dxbar - dx || || dx || ) lambda_prev,
 *
 * with `dxbar` the accepted simplified correction of the previous step and
 * `dx` this step's Newton correction, both at this iterate; lambda starts at
 * `min( 1, mu )`. After every trial the corrector
 *
 *     mu' = ( lambda^2 || dx ||/2 ) / || dxbar( lambda ) - ( 1 - lambda ) dx ||
 *
 * estimates where Theta would pass: a rejected trial retries at
 * `min( mu', lambda reduction )`, never below `minimumDamping` until a trial
 * there has been rejected; an accepted trial whose `min( 1, mu' )` is at least
 * `increase` times lambda, in a step that has rejected nothing, is retried at
 * it. Those are the reference's rules and its constants.
 *
 * **THE NORM IS THE CALLER'S AND MUST BE SCALED.** The test is invariant to
 * how the residual is scaled, not to how the unknowns are: the reference
 * divides each unknown by its own size, the mean of its magnitudes at this
 * iterate and the last. The bordered loop applies that per physical variable
 * (GradShafranovSolver: each field block by its root-mean-square, each border
 * by the field it is a value of), so units cancel. Everything here takes norms
 * and returns numbers; it owns no vector.
 *
 * MFEM-free and CI-tested (NaturalMonotonicityTests), as RegularisedLeastSquares
 * is.
 */
namespace meq
{
	/**
	 * THE TEST'S CONSTANTS, EACH THE REFERENCE'S VALUE. A library setting
	 * (GradShafranovSolver::setMonotonicityControl()), never a TOML key: the
	 * acceptance decides which root a solve can reach, and CLAUDE.md forbids
	 * exposing a globalisation.
	 */
	struct MonotonicityControl
	{
		/// rho in `Theta <= 1 - rho lambda`. 1/4 is the reference's restricted
		/// test; 0 its standard `Theta < 1`. In [ 0, 1 ).
		double restriction = 0.25;
		/// lambda_min. Below it no trial is made; the loop then takes the
		/// trial with the least Theta, and its stall limit counts the crawl.
		/// 1e-4, the reference's value for a problem that is not extremely
		/// nonlinear. In ( 0, 1 ].
		double minimumDamping = 1.0e-4;
		/// The largest fraction of lambda a rejected trial retries at, 1/2.
		/// In ( 0, 1 ).
		double reduction = 0.5;
		/// The factor an accepted trial's corrector must exceed lambda by for
		/// the step to be retried longer, 4. Above 1.
		double increase = 4.0;
	};

	/// Throws std::invalid_argument, naming the field, for a control outside
	/// the ranges above.
	void validateMonotonicityControl( MonotonicityControl const &control );

	/// Whether a trial at @a damping with contraction @a theta is accepted.
	/// False for a non-finite theta.
	bool monotonicityPasses( double theta, double damping,
	                         MonotonicityControl const &control );

	/**
	 * The corrector mu' from || dx || (@a correction), lambda (@a damping) and
	 * || dxbar( lambda ) - ( 1 - lambda ) dx || (@a deviation). Infinite when
	 * the deviation is zero, where the model says any step passes.
	 */
	double monotonicityCorrector( double correction, double damping,
	                              double deviation );

	/**
	 * The predictor mu, from the previous step's Newton correction and
	 * damping and its accepted simplified correction, and this step's Newton
	 * correction, every norm taken in this step's scaling: || dx_prev ||
	 * (@a previousCorrection), || dxbar || (@a simplified),
	 * || dxbar - dx || (@a difference), || dx || (@a correction), lambda_prev
	 * (@a previousDamping). Infinite where @a difference is zero.
	 */
	double monotonicityPredictor( double previousCorrection, double simplified,
	                              double difference, double correction,
	                              double previousDamping );

	/// The first trial's damping of a step: min( 1, mu ), and not below
	/// minimumDamping. 1 for a non-finite or non-positive mu.
	double predictedDamping( double mu, MonotonicityControl const &control );

	/**
	 * The damping after a rejected trial at @a damping with corrector @a mu:
	 * min( mu, reduction*damping ), raised to minimumDamping unless the
	 * rejected trial was already at or below it. A result below
	 * minimumDamping means no further trial.
	 */
	double rejectedDamping( double mu, double damping,
	                        MonotonicityControl const &control );

	/**
	 * The damping after a trial that could not be evaluated at all (the
	 * reference's failed function evaluation), reduced by the caller's
	 * @a factor, with rejectedDamping()'s floor.
	 */
	double failedDamping( double factor, double damping,
	                      MonotonicityControl const &control );

	/**
	 * After an accepted trial at @a damping with corrector @a mu: the longer
	 * damping to retry at, or zero to keep this one. Only a step that has
	 * rejected nothing (@a reduced false) and is below 1 is retried, and only
	 * at a min( 1, mu ) at least `increase` times @a damping.
	 */
	double increasedDamping( double mu, double damping, bool reduced,
	                         MonotonicityControl const &control );
}

#endif
