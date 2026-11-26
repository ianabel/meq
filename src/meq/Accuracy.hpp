#ifndef MEQ_ACCURACY_HPP
#define MEQ_ACCURACY_HPP

/*
 * THE ACCURACY TARGET: ONE NUMBER, `[accuracy] Target`, AND THE TOLERANCES
 * THAT FOLLOW IT.
 *
 * MEQ asks of a final quantity a relative accuracy of 5e-7, in single as in
 * double (defaultAccuracyTarget). A run that wants less -- 1e-4, 1e-5, and the
 * lower resolution and fewer iterations that go with it -- sets Target; a
 * run that wants more sets it lower and raises the resolution, down to the
 * round-off floor of the format. Every tolerance that IS an accuracy target,
 * or was derived from one, is a function of it here, by the ratio it was
 * measured at.
 *
 * THE RATIOS ARE THE VALUES MEASURED AT THE DEFAULT TARGET. Each constant
 * below is the literal the code carried before the target was a key; atTarget()
 * scales it by target/defaultAccuracyTarget, which is exactly 1 at the
 * default, so the default target reproduces every value bit for bit. A ratio
 * is not a theorem: it keeps each component's tolerance in proportion to the
 * others' as they were tuned together, and nothing more.
 *
 * What does NOT follow the target: round-off guards (a multiple of the
 * working precision's epsilon) and modelling choices. The solver's Newton
 * tolerances keep their own keys, [solver] NewtonRelativeTolerance and
 * NewtonAbsoluteTolerance, which are requests in the residual's units and
 * not a final quantity's error.
 *
 * Each component has a key under [accuracy] that wins over the derivation
 * when set; the band's own ratios (a hundredth for the tail, a thousandth for
 * the step) are in InverseBand.cpp, which reads the target from its options.
 */

namespace meq
{

	/// The accuracy MEQ asks of a final quantity, in both builds.
	inline constexpr double defaultAccuracyTarget = 5.0e-7;

	/// @a valueAtDefault, which was measured at defaultAccuracyTarget, moved to
	/// @a target in proportion. Exactly @a valueAtDefault at the default target.
	inline constexpr double atTarget( double valueAtDefault, double target )
	{
		return valueAtDefault*( target/defaultAccuracyTarget );
	}

	/// The q-driven solve's removable residual (LeastSquaresOptions::tolerance),
	/// relative misfits of the q rows: 1e-9 at the default target.
	inline constexpr double qSolveToleranceAtDefault = 1.0e-9;
	inline constexpr double qSolveTolerance( double target )
	{
		return atTarget( qSolveToleranceAtDefault, target );
	}

	/// The contour tracer's corrector and ray tolerance, relative to the
	/// field's scale (ContourTracer::setTolerance()): 1e-12 at the default
	/// target. The tracer still floors it at the working precision's reach
	/// (newtonTolerance()).
	inline constexpr double tracerToleranceAtDefault = 1.0e-12;
	inline constexpr double tracerTolerance( double target )
	{
		return atTarget( tracerToleranceAtDefault, target );
	}

	/// The gauge-free surface fit's stop (GaugeFreeFitOptions::tolerance), in
	/// metres: 1e-10 at the default target.
	inline constexpr double surfaceFitToleranceAtDefault = 1.0e-10;
	inline constexpr double surfaceFitTolerance( double target )
	{
		return atTarget( surfaceFitToleranceAtDefault, target );
	}

	/// How closely the band-edge extension's tabulated Hermite knots reproduce
	/// its polynomial, against |v| + |w|: the target itself.
	inline constexpr double bandEdgeToleranceFor( double target )
	{
		return target;
	}

}

#endif
