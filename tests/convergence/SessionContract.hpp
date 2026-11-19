#ifndef MEQ_TESTS_SESSION_CONTRACT_HPP
#define MEQ_TESTS_SESSION_CONTRACT_HPP

#include <limits>

#include "mfem/config/config.hpp"

/*
 * THE SESSION'S SMOOTHNESS CONTRACT, IN THE FORMAT'S OWN UNITS -- MANTA-
 * EQUILIBRIUM-PLAN.md section 4.6.
 *
 * A differenced Jacobian at step h wants the map's noise well below
 * h |G'| times its tolerance. That is a statement about noise, not accuracy,
 * so it is written relative to the format: a quantity X read from the solved
 * state may differ between two solves of the same tables by no more than
 *
 *     C kappa_X eps |X|,
 *
 * eps the format's unit round-off, kappa_X the measured amplification from
 * the solve's trace to X, and C one constant. The same expression in every
 * build: in double it puts the geometry's noise near 1e-13, which MaNTA's
 * step of 1e-8 needs; in single near 6e-5, which a step of sqrt( kappa eps ),
 * about 1e-3, tolerates.
 *
 * A JUMP -- a discrete decision in the solve or the extraction changing with
 * the input -- does not scale with the format. A departure from smoothness is
 * asserted below C' times the geometry's noise bound, C' the number of noisy
 * values a jump or a second difference sums: what separates a jump from the
 * noise, in either format.
 */
namespace meq::test::session
{
	/// The format's unit round-off, half its machine epsilon.
	inline double unitRoundoff()
	{
		return 0.5*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
	}

	/// C: the noise allowed, in units of kappa eps. Two solves' traces
	/// reach the same values to 7 to 12 eps in both formats (M-SX-3).
	constexpr double noiseConstant = 32.0;

	/// kappa for the trace itself.
	constexpr double traceAmplification = 1.0;

	/// kappa for the flux-surface geometry MaNTA reads: its noise over the
	/// trace's, 8.9 in double and 29 in single on the box (M-SX-3).
	constexpr double geometryAmplification = 30.0;

	/// C': a jump sums two noisy values and a second difference three; four
	/// is the most noise either can carry.
	constexpr double jumpOverNoise = 4.0;

	/// C kappa eps.
	inline double noiseBound( double amplification )
	{
		return noiseConstant*amplification*unitRoundoff();
	}

	/// C' C kappa_geometry eps.
	inline double jumpBound()
	{
		return jumpOverNoise*noiseBound( geometryAmplification );
	}
}

#endif
