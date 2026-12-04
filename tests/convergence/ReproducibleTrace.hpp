#ifndef MEQ_TESTS_REPRODUCIBLE_TRACE_HPP
#define MEQ_TESTS_REPRODUCIBLE_TRACE_HPP

/*
 * PARDISO'S REPRODUCIBLE MODE AS THE SUITE SWITCHES IT ON (MEASUREMENTS.md
 * M-612, M-620). Threaded, PARDISO's factorisation sums in an order that
 * follows its threads, so its bits move with the thread count AND FROM RUN
 * TO RUN at a fixed count; and its own calls run on the OpenMP budget
 * whatever MKL_NUM_THREADS says ([solver] TraceSolverThreads). A test that
 * compares two separate solves to the bit -- a restart against a resolve, a
 * reused solver against a fresh one, one front end against another, one
 * thread count against another -- runs with this N.
 */

namespace meq::tests
{
	/**
	 * THE N A TEST HANDS setTraceSolverReproducible() (or RunOptions::
	 * traceSolverReproducible, or --trace-solver-reproducible), one constant
	 * for the suite: PARDISO's reproducible mode gives the same bits at every
	 * thread count for a FIXED N, and different bits for a different N, so a
	 * test whose bound was measured at one N is measured again if this moves.
	 * Eight, the most threads a suite run gives a test here.
	 */
	inline constexpr int reproducibleTraceThreads = 8;
}

#endif
