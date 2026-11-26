#ifndef MEQ_CONTENTBAND_HPP
#define MEQ_CONTENTBAND_HPP

/*
 * THE BAND RE-SOLVED INSIDE EACH RESIDUAL EVALUATION -- A TEMPORARY
 * EXCEPTION TO "ONE NEWTON" (MANTA-EQUILIBRIUM-PLAN.md section 8.5.2; the
 * user's decision of 2026-11-26). Where MaNTA's phi varies along the lines,
 * F reads each point's s, and s is the inverse band's: so every residual
 * evaluation that reads phi re-solves the band from the iterate's psi~, warm
 * from the last band and at the session's frozen counts, and reads each
 * point's s through meq::BandLineCoordinates. The Newton's Jacobian carries
 * s's state dependence through the band's tangent, so it stays quadratic.
 * THE FIX IS THE BAND IN THE NEWTON (MC-7b): its nodes border unknowns, and
 * this inner solve gone.
 *
 * The band's F is the content source's at each node's own s
 * (InverseBandProblem::sourceHalfSlope): N_s, the labels and the gauge's W as
 * the solver holds them, read through ContentSource::readAtHalfArc().
 *
 * MFEM-FREE: the solver hands the boundary flux in as a meq::BandFlux.
 */

#include <cstddef>
#include <memory>
#include <vector>

#include "BandLineCoordinates.hpp"
#include "ContentSource.hpp"
#include "InverseBand.hpp"

namespace meq
{
	/// The content source's F as the band reads it, at each node's s: the
	/// band's three source callbacks set on @a problem. @a source must
	/// outlive the problem.
	void setContentBandSource( InverseBandProblem &problem, ContentSource const &source );

	class ContentBand
	{
		public:
			struct Setup
			{
				/// The band's ends, as Run::Impl::bandProblem() makes them.
				BandEnd lowerEnd;
				BandEnd upperEnd;
				/// psi_N in [ alpha, 1 - alpha ].
				double alpha = 0.0;
				/// The solve's options, its counts given (the session's frozen
				/// ones): no ladder runs inside a residual.
				InverseBandOptions options;
				/// The first solve's start, at those counts; empty, the rays'
				/// warm start (meq::inverseBandWarmStart()) from these.
				std::vector<double> startRadius, startZ;
				BandWarmStartOptions rays;
			};

			/// @throws std::invalid_argument for counts not given, or a start
			///         not of their size.
			explicit ContentBand( Setup setup );

			/// What one solve left: its problem, its answer and the line map
			/// over them, kept together for as long as anything reads the map.
			struct Solved
			{
				InverseBandProblem problem;
				InverseBandSolution solution;
				std::unique_ptr<BandLineCoordinates> lines;
			};

			/**
			 * THE BAND AT THESE LABELS AND THIS BOUNDARY FLUX, its F @a
			 * source's as it stands, warm from the last answer. @a source
			 * must outlive the result's problem.
			 * @throws std::runtime_error from the band's Newton, or naming a
			 *         line with no single midplane.
			 */
			std::shared_ptr<Solved const> resolve( double psiInner, double psiBoundary, BandFlux flux,
			                                       ContentSource const &source );

			/// The last answer; null before the first.
			std::shared_ptr<Solved const> last() const { return current; }

			/// Solves taken, their Newton steps, and their seconds.
			std::size_t solves() const { return solveCount; }
			std::size_t newtonSteps() const { return stepCount; }
			double seconds() const { return secondsSpent; }

			double alpha() const { return setupValue.alpha; }

		private:
			Setup setupValue;
			std::shared_ptr<Solved const> current;
			std::size_t solveCount = 0;
			std::size_t stepCount = 0;
			double secondsSpent = 0.0;
	};
}

#endif // MEQ_CONTENTBAND_HPP
