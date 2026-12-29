#ifndef MEQ_RUN_HPP
#define MEQ_RUN_HPP

/*
 * ONE RUN OF MEQ: THE CONFIGURATION READ, AND THE RUN SET UP, SOLVED AND
 * WRITTEN.
 *
 * A LIBRARY CLASS SO THAT EVERY FRONT END RUNS THE SAME RUN. `meq` is one
 * (apps/meq.cpp, which keeps argv and the exit code and nothing else), and the
 * Python module PYTHON-PLAN.md builds is another. A front end assembled out of
 * the library's pieces -- Configuration, makeSource(), GradShafranovSolver --
 * would be a second driver: it would make none of the refusals this one makes
 * on the user's behalf, and two drivers can each converge, to different
 * equilibria, which is what M-264 asserts this one and the library do not.
 *
 * Its report goes to stdout and its diagnostics to stderr, as `meq`'s always
 * have.
 */

#include <array>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "BandTable.hpp"
#include "Dataset.hpp"
#include "EquilibriumSnapshot.hpp"
#include "InverseBand.hpp"
#include "InverseBandFamily.hpp"
#include "MirrorGeometry.hpp"
#include "Profiles.hpp"
#include "SessionInput.hpp"

namespace meq
{
	/// The exit codes docs/running.rst gives the user. apps/meq.cpp's header
	/// says what each means.
	enum ExitCode
	{
		Solved = 0,
		ConfigurationError = 1,
		SolveFailed = 2,
		OutputFailed = 3,
		// An inverse solve converged and was written, to the BEST FIT its
		// free currents allow: the targets were not met. Not a plain success,
		// by INVERSE-AND-RECONSTRUCTION-PLAN.md section 4.5 -- a reader
		// excuses a shape residual they would refuse if it were named.
		TargetsNotMet = 4
	};

	/**
	 * WHAT A RUN TAKES BESIDE ITS CONFIGURATION FILE: the choices that are
	 * about the PROCESS rather than the equilibrium. `meq`'s command line
	 * sets them, and apps/meq.cpp's main() says why each is not a key.
	 */
	struct RunOptions
	{
		/// The TOML file -- or, with `configText`, only the name messages and
		/// the output's `config_file` give the configuration.
		std::string configPath;

		/// The configuration AS TEXT, in place of reading `configPath`: a
		/// front end that holds the document and has no file, such as the
		/// Python module's from_dict(). The text is what the .nc records as
		/// `input_toml`, as it records a file's.
		std::string configText;

		/// With `configText`, the directory its relative input paths resolve
		/// against, as a file's own directory does. Empty leaves them as
		/// given, relative to the working directory.
		std::string baseDirectory;

		/// Profiles as tables in place of the files the configuration names,
		/// by slot: meq::makeSource()'s `tables`. The .nc lists them as
		/// `profile_tables`.
		ProfileTables profiles;

		/// Profiles on the band, by slot, as a mirror's transport code hands
		/// them over (PYTHON-PLAN.md PY-6): the band is the whole plasma,
		/// psi_N in [ 0, 1 ], so each is read as it is (meq::bandTable(),
		/// MIRROR-BAND-PLAN.md MB-0), a density or a temperature refused
		/// where it is not positive, and never read beyond the band. A
		/// rotating box's only; a slot in both maps is refused.
		BandProfiles bandProfiles;

		/// A .nc a previous run of this configuration wrote, to start from in
		/// place of the configuration's [initialguess]: on the same mesh that
		/// is the exact restart, the whole iterate ( q, psi, psihat ), labels,
		/// gauge knots, content unknowns and exterior coefficients, which is
		/// how a front end re-solves warm (PYTHON-PLAN.md, PY-3). Under
		/// [adaptivity] the run resumes on the file's mesh, cut from the
		/// refined background the file carries, and solves once there; a file
		/// without one (the fitted path) is refused beside it.
		std::string restartFrom;

		/// The inputs a session OPENS at, beside restartFrom only: a
		/// content-driven session's contents, angular momentum and species
		/// tables, taken as resolve() takes them, so that the first solve is
		/// at a transport code's state and, from the .nc it wrote there, the
		/// exact restart -- no Newton step at a matching fingerprint
		/// (ADAPTIVE-SESSION-PLAN.md section 2.4). A cold content-driven
		/// first solve is the transport code's continuation's, and refused.
		SessionInput opening;

		/// R_0( Psi ), the midplane crossing an `RMidplane` table is mapped
		/// through, HELD for the whole solve: a front end hands in the last
		/// answer's (Run::midplaneCrossing()). Empty refuses such a table.
		std::vector<Knot> heldCrossing;

		/// BESIDE A BOX, THE MIRROR GEOMETRY'S DECISIONS
		/// (meq::MirrorDecisions): the psi_N of the lines a transport code
		/// reads, and where a fresh run is to reproduce a session's geometry
		/// bit for bit, its node count and the band's three counts (a
		/// snapshot's `mirrorDecisions`). What is left empty is derived by
		/// the first state and frozen for the run -- every later state, a
		/// resolve's included, takes the same lines, nodes and counts. The
		/// lines must lie in the band, psi_N in [ 0, 1 ], the whole plasma:
		/// a transport code's x is psi_N. Refused off a box.
		MirrorDecisions mirrorDecisions;

		/// MEQ_VERSION of the front end's build, which the files written carry.
		/// The front end's because the commit is stamped into the binary at
		/// link time (cmake/GitCommit.cmake), and meq_core is not re-built
		/// when the commit moves.
		std::string version;

		/// `--device`: an mfem::Device backend string, and whether one was
		/// given.
		std::string deviceName;
		bool deviceGiven = false;

		/// Beside [mesh.generate] SizeFromSource, stop Newton at a hundredth of
		/// [accuracy] Target where the file gives no Newton tolerance. For a
		/// front end whose answers are read as they are (`meq`, the module's
		/// Equilibrium); a session differences its answers and responds from
		/// them, so it leaves this false and keeps the file's stop. Ignored
		/// under [adaptivity], a q-driven run and an inverse solve.
		bool stopFollowsTarget = false;

		/// `--mesh-ready`: the caller says the [mesh.generate] mesh is built.
		bool meshReady = false;

		/// `--profile` and `--trace-solver-stats`.
		bool wantProfile = false;
		bool wantTraceSolverStats = false;

		/// `--trace-refinement-cap`; unset leaves the solver's own default.
		std::optional<int> traceRefinementCap;

		/// `--trace-solver-reproducible N` (the module's
		/// trace_solver_reproducible): [solver] TraceSolverReproducible for
		/// this run, in place of the file's, so that two front ends can run
		/// one file to the same bits; unset leaves the file's.
		std::optional<int> traceSolverReproducible;

		/// `--q-iteration-cap`; unset leaves meq::LeastSquaresOptions' own.
		std::optional<int> qIterationCap;

		/// An instrument and not a key: the source rule's order above 2k
		/// (GradShafranovSolver::setSourceQuadratureOrder()), for a test that
		/// asks whether a rate is the rule's; unset leaves the solver's own.
		std::optional<int> sourceQuadratureExtraOrder;

		/// `--gf` and `--vtk`: formats beside the .nc, either asking enough.
		bool wantGridFunctions = false;
		bool wantVtk = false;
	};

	class Run
	{
		public:
			explicit Run( RunOptions const &options );
			~Run();

			Run( Run const & ) = delete;
			Run &operator=( Run const & ) = delete;

			/// Configure, set up, solve and write, in that order, and the exit
			/// code: meq::ExitCode's. Once per object, in place of the three
			/// below.
			int execute();

			/**
			 * THE SAME RUN A PHASE AT A TIME, for a front end that wants to
			 * act between them. Each returns meq::ExitCode's code: Solved
			 * when the phase succeeded, the run's own failure code when it did
			 * not, and write() TargetsNotMet for an inverse best fit, exactly
			 * as execute() would have.
			 *
			 * IN ORDER AND EACH ONCE, AND OUT OF ORDER IS REFUSED: a phase
			 * called before the one it follows has succeeded, again, or after
			 * any phase has failed throws std::logic_error. Calling them in
			 * order is execute(), to the bit.
			 */
			int prepare();          ///< read the configuration and set the run up
			int solve();            ///< solve, and refine if the file asks
			int write();            ///< write what [output] and the options ask for

			/**
			 * THE .nc OF THE SOLVED STATE AT `stem`, AND NOTHING ELSE: no
			 * [output] directory or prefix, no grid functions, no VTK, no flux
			 * surfaces. What a re-solve restarts from (RunOptions::
			 * restartFrom). Any time after a successful solve, and it does not
			 * count as write(): the phase order is untouched.
			 * @throws std::logic_error before a successful solve.
			 */
			int writeRestart( std::string const &stem );

			/**
			 * THE SOLVED STATE'S MIDPLANE CROSSING, R_0( Psi ) on Psi in
			 * [ 0, 1 ], as knots: where each surface crosses z = 0, read off
			 * the answer's own field along the midplane and its labels, as the
			 * .nc's true-midplane densities are (meq::
			 * tabulateMidplaneCrossing()). What an `RMidplane` table of the
			 * next solve is held at.
			 * @throws std::logic_error before a successful solve, or for a
			 *         support that is not a mirror's box.
			 * @throws std::runtime_error as tabulateMidplaneCrossing() does,
			 *         for a midplane flux that is not monotone.
			 */
			std::vector<Knot> midplaneCrossing();

			/**
			 * THE .nc THE LAST write() OR writeRestart() WROTE, IN MEMORY: its
			 * root group, every dimension, variable and attribute, recorded by
			 * the calls that wrote the file (meq::NetCDFWriter::dataset()).
			 * Shared, so it outlives the run that wrote it.
			 * @throws std::logic_error before anything was written.
			 */
			std::shared_ptr<Dataset const> dataset() const;

			/**
			 * psi, B_R AND B_Z AT POINTS OF ONE'S CHOOSING, AS THE .nc's GRID
			 * HAS THEM: the same location, band continuation and sampling the
			 * write phase applies to its lattice (meq::GridSampler's point
			 * set), so at a lattice node's coordinates the values are that
			 * node's, to the bit. `inside` and `extrapolated` are the .nc's
			 * masks; outside, the values are NaN.
			 * @throws std::logic_error before a successful solve, or for two
			 *         lengths or none.
			 */
			struct Samples
			{
				std::vector<double> psi, bR, bZ;
				std::vector<signed char> inside, extrapolated;
			};
			Samples sampleAt( std::vector<double> const &radius,
			                  std::vector<double> const &z );

			/**
			 * THE _surfaces.nc OF THE SOLVED STATE, IN MEMORY: the family the
			 * write phase extracts at [output]'s FluxSurfaceCount,
			 * FluxAngleCount and cuts -- beside a box support, the mirror's
			 * open field lines at its Mirror* keys, read off its band solved as
			 * a field-aligned inverse equilibrium (inverseBand()), the file's
			 * group `mirror` (PYTHON-PLAN.md, PY-5) -- as its file holds it: write()'s, where
			 * [output] FluxSurfaces wrote one, or written now to @a file.
			 * @throws std::logic_error before a successful solve.
			 * @throws std::runtime_error where the extraction fails, as the
			 *         write phase's warning does.
			 */
			std::shared_ptr<Dataset const> fluxSurfaces( std::string const &file );

			/**
			 * A BOX MIRROR'S LINES AT LABELS OF ONE'S CHOOSING, in @a label --
			 * "Psi", "psi_n", "sqrt_psi_n", "psi", "R_midplane" (or "R_mid", its
			 * column's name) or "V" -- each
			 * label's own line read off the band fluxSurfaces() solved, which
			 * is called first (meq::bandLabelToPsiN(), meq::inverseBandFamily()):
			 * no interpolation across lines. Every per-line column under the file's
			 * name, and the per-node columns at the family's s nodes, label
			 * by label (labels.size() rows of s.size()).
			 * @throws std::logic_error before a successful solve, or for a
			 *         support that is not a box.
			 * @throws std::domain_error for a label outside the family, or a
			 *         label name not among the six.
			 */
			struct MirrorSurfaces
			{
				std::vector<double> s;
				std::vector<std::pair<std::string, std::vector<double>>> lines;
				std::vector<std::pair<std::string, std::vector<double>>> nodes;
			};
			MirrorSurfaces mirrorSurfacesAt( std::vector<double> const &labels,
			                                 std::string const &label, std::string const &file );

			/**
			 * THE q-DRIVEN LOOP'S KNOTS ON THIS RUN'S MESH, `Psi_N` ascending:
			 * where a [source] SafetyFactorFile is matched
			 * (meq::toroidalKnotCount(), meq::toroidalKnotCut()), so that a
			 * caller can measure a target there before it runs. After
			 * prepare(); on an adaptive run, the first cycle's.
			 * @throws std::logic_error before prepare().
			 */
			std::vector<double> safetyFactorKnots() const;

			/**
			 * THE FAMILY'S 1-D QUANTITIES AT LABELS rho = sqrt( Psi_N ) OF
			 * ONE'S CHOOSING, under the _surfaces.nc names: V_prime, volume,
			 * cross_section_area, arc_length, surface_area, inverse_R_squared,
			 * grad_psi_squared_over_R_squared, abs_grad_psi, grad_psi_squared,
			 * and safety_factor where the file has it, by the family's monotone
			 * cubic (meq::FluxSurfaceFamily::at()); rho, normalised_flux and psi
			 * exactly. Of the family fluxSurfaces() holds, which is called
			 * first. @throws std::domain_error for a label outside the cut.
			 * @throws std::logic_error beside a box: mirrorSurfacesAt().
			 */
			std::vector<std::pair<std::string, std::vector<double>>>
			fluxSurfacesAt( std::vector<double> const &labels, std::string const &file );

			/**
			 * RE-SOLVE IN MEMORY WITH NEW TABLES: A SESSION
			 * (MANTA-EQUILIBRIUM-PLAN.md section 4.1).
			 *
			 * After a successful solve(), any number of times: @a tables
			 * replace the profile tables of the slots they name -- the rest
			 * stand as they were -- through the same factories and refusals
			 * prepare() applies, and the run solves again on its own mesh,
			 * spaces, forms and psi_c, warm from @a warm, or from the state
			 * it holds when @a warm is null. That is the .nc restart of
			 * PYTHON-PLAN.md's PY-3, field for field, held in memory: no file,
			 * no second setup.
			 *
			 * THE ANSWER IS A FUNCTION OF ( tables, warm ) AND NOTHING ELSE --
			 * not of which state this run held when it was called -- which is
			 * the determinism a transport code's memoised Newton is pinned to.
			 * From the second resolve on, the first solver is the SPARE, the
			 * solver of the state before, its forms, psi_c and PARDISO's trace
			 * analysis kept and everything a solve leaves for the next reset
			 * (GradShafranovSolver::replaceSource(), resetSolveHistory()), so
			 * it is a fresh solver to the bit (MEASUREMENTS.md M-SESSION-5).
			 *
			 * TRANSACTIONAL. On any failure the run is left exactly as it
			 * was -- its solver, sources, tables, snapshot and what write()
			 * would write -- and the code says why: SolveFailed, or
			 * ConfigurationError for tables prepare() would have refused.
			 * On success the run holds the new state, write() may be called
			 * again, and dataset() keeps what the last write wrote until then.
			 *
			 * BESIDE A BOX both labels, psi_inner at the electrode and psi_bnd
			 * at the limiter, are border unknowns of the one bordered Newton,
			 * started at the warm snapshot's; the coils are held.
			 *
			 * A RESOLVE NEVER REMESHES: under [adaptivity] it solves once, on
			 * the mesh the run holds, and only adapt() moves the mesh.
			 *
			 * REFUSED, as ConfigurationError with the run untouched, where a
			 * re-solve cannot restart on the state it holds: an R_midplane table, mapped through a
			 * crossing held for one solve and iterated across solves (PY-2b);
			 * [inverse], whose coil set is shared state; and an mfem::Device,
			 * since a session is MaNTA's and MaNTA is double and host (the
			 * plan's D5).
			 *
			 * @throws std::logic_error before a successful solve.
			 * @throws std::invalid_argument for a snapshot of another run, or
			 *         of another mesh generation of this one (adapt()).
			 */
			int resolve( SessionInput const &input,
			             std::shared_ptr<EquilibriumSnapshot const> const &warm = nullptr );

			/**
			 * MEQ ADAPTS ITS MESH, AT A SAFE POINT A TRANSPORT CODE CHOOSES
			 * (ADAPTIVE-SESSION-PLAN.md section 2): a state it has accepted,
			 * where no answer evaluated before the call is still in use. The
			 * estimate E of the state the run holds is read first. At or below
			 * the target the run is returned UNCHANGED: one estimate, no solve,
			 * the mesh, the answer and every bit as they were. Above it, the
			 * run's [adaptivity] loop runs again FROM THE OPENING MESH, its
			 * first cycle warm from the held answer, to the target: the answer
			 * at the SAME INPUTS on the new mesh, in the next mesh generation.
			 * The mesh is so a function of the accepted state, and refinement a
			 * label line leaves behind as it moves does not accumulate.
			 *
			 * E AND THE TARGET ARE THE LOOP'S OWN. With [accuracy] Target and
			 * no [adaptivity] TargetError, E is the served slots' estimate in
			 * Target's units, max( the interior term, the label term )
			 * (docs/adaptivity.rst, Adapting to [accuracy] Target): the run
			 * is unchanged while E is at or below Target, and an adapt runs
			 * the loop to SessionMargin x Target, so a state that drifts
			 * slowly does not adapt at every safe point (section 2.1's
			 * hysteresis). With TargetError, E is eta and both are TargetError.
			 *
			 * TRANSACTIONAL, mesh included: an adapt whose solve fails, or whose
			 * E does not reach the target within MaxIterations, leaves the run
			 * byte for byte as it was, on the old mesh, and says why (Failed).
			 * One that succeeds drops the spare solver, the old mesh's.
			 *
			 * A SNAPSHOT IS OF ONE GENERATION: its state is numbered by that
			 * generation's mesh, so resolve() and a hold refuse one of another
			 * generation by name. The lines a transport code reads keep their
			 * meaning: meq::MirrorDecisions is the run's, frozen across
			 * generations.
			 *
			 * REFUSED (Refused, the run untouched) where the configuration has
			 * no [adaptivity], on the fitted path, whose mesh refines in place
			 * and has no opening mesh held, and wherever resolve() is refused
			 * but for [adaptivity] itself: an R_midplane table, [inverse] and
			 * an mfem::Device (the session is MaNTA's, double and host, D5).
			 *
			 * @throws std::logic_error before a successful solve.
			 */
			struct AdaptReport
			{
				enum class Outcome
				{
					Unchanged,  ///< E at or below the target: nothing moved
					Adapted,    ///< a new mesh, the next generation, the same inputs
					Failed,     ///< the attempt failed and was undone: the run is as it was
					Refused     ///< this run cannot adapt; nothing was attempted
				};
				Outcome outcome = Outcome::Unchanged;
				std::string reason;
				/// E of the held state, against the target, and of the answer
				/// the run holds after, against the aim: Target and
				/// SessionMargin x Target, or TargetError for both.
				double estimateBefore = -1.0;
				double estimateAfter = -1.0;
				double target = 0.0;
				double aim = 0.0;
				/// The loop's cycles, the opening mesh's solve the first: zero
				/// when nothing was solved.
				int cycles = 0;
				int elementsBefore = 0;
				int elementsAfter = 0;
				/// The generation the run holds after the call.
				std::uint64_t generation = 0;
			};
			AdaptReport adapt();

			/// THE MESH GENERATION the run holds: zero for the first solve's
			/// mesh, one more for each adapt that changed it.
			std::uint64_t generation() const;

			/**
			 * WHERE THE HELD STATE'S TIME WENT: the legs of the solve or
			 * resolve that made it, and of its snapshot once taken, each as
			 * wall and process-CPU seconds (CPU over wall is a leg's busy
			 * cores). A resolve starts every leg at zero, and a failed one
			 * leaves the held state's as they were, so they are the held
			 * state's alone. The band's legs and `post` accrue whenever the
			 * state's lines are read, which snapshot() does: so `snapshot`
			 * CONTAINS `post`, `bandSolve` and `bandRead`, and `newtonTotal`
			 * and its legs are inside `solve`. Timings, not answers: on a
			 * contended machine they are not a measurement.
			 */
			struct StateTimings
			{
				struct Clock
				{
					double wall = 0.0;
					double cpu = 0.0;
				};
				int newtonIterations = 0;
				Clock solve, build, check, post, estimate;
				Clock bandSolve, bandRead, bandTangent, snapshot;
				/// GradShafranovSolver::stepProfile() of the state's solve.
				Clock newtonTotal, residual, gradient, traceFactor, traceSolve, npcTraversal, constraint,
				      borderAssembly, borderSolve, prepare, component;
				/// GradShafranovSolver::contentState() of the state's solve,
				/// Route A's content rows, in none of the legs above: the
				/// steps' preparation (its CPU the sum of its parts'), the
				/// refreshes and the elimination. Zero without content rows.
				Clock contentStep, contentRefresh, contentElimination;
				/// contentStep's parts, which tile it but for its set-up:
				/// the columns C, their face terms under a following tau,
				/// the moments' rows, the moments' point sums, and the rows
				/// through the moments with their LU. With the steps
				/// prepared and the refreshes made, the counts the legs are
				/// spent over.
				std::array<Clock, 5> contentStepParts{};
				int contentStepsPrepared = 0, contentRefreshes = 0;
				/// Newton steps that took the held content step instead
				/// (setContentChord()).
				int contentStepsHeld = 0;
				/// Locating the moments' points, the cut's included: the
				/// builds without the motion (a refresh's the cache did not
				/// serve) and with it (each step's moment rows, inside
				/// contentStepParts[ 2 ], whose rest is the rows' scatter).
				Clock contentPointBuild, contentMotionBuild;
				int contentPointBuilds = 0, contentMotionBuilds = 0;
				/// Refreshes the moment cache did not serve whose points
				/// were the held set's (GradShafranovSolver::HeldMomentPoints)
				/// rather than a build: the first residual's, where a solve
				/// starts where the session's last solver ended.
				int contentPointServes = 0;
				/// The coil field's gradient inside the motion builds:
				/// seconds summed over threads (against contentMotionBuild's
				/// cpu, not its wall) and calls.
				double contentConductorGradientThreadSeconds = 0.0;
				long contentConductorGradientCalls = 0;
				/// The points the builds without and with the motion laid,
				/// summed over the builds.
				long contentPointBuildPoints = 0, contentMotionBuildPoints = 0;
				/// Of those, the points laid above the base order, and the
				/// last build's base order and highest order on an interval.
				long contentPointBuildRaisedPoints = 0, contentMotionBuildRaisedPoints = 0;
				int contentMomentOrder = 0, contentMomentRaisedOrder = 0;
				/// The moments' order chosen per knot interval
				/// (GradShafranovSolver::MomentOrderSelection), where one is held.
				struct MomentSelection
				{
					int floor = 0, top = 0, reference = 0;
					std::vector<int> orders;
					double budget = 0.0, estimateAtFloor = 0.0, estimateSelected = 0.0, seconds = 0.0;
					std::vector<double> atFloor, atTop, wholeAtFloor, cutAtFloor;
				};
				std::optional<MomentSelection> contentMomentSelection;
				/// The entries of the content rows B the elimination
				/// multiplied, and what the full rows would have had
				/// (ContentState::eliminationEntries).
				long contentEliminationEntries = 0, contentEliminationDenseEntries = 0;
			};
			StateTimings stateTimings() const;

			/**
			 * DROP THE SPARE SOLVER: the last state's solver, which the next
			 * resolve reuses as its first rather than build one. The next
			 * resolve builds a fresh solver, as the first after solve() does.
			 * It frees the spare's memory; the answer is the same either way
			 * (RunSession's aResolveThroughTheSpareIsAFreshOnesAndAHoldItsSnapshotsToTheBit).
			 */
			void releaseSpareSolver();

			/**
			 * THE CONTENT STEP HELD ACROSS NEWTON STEPS, for this session's
			 * solves from the next on (GradShafranovSolver::setContentChord(),
			 * CONTENT-CHORD-PLAN.md): each solver takes @a theta and @a uses,
			 * and a resolve's solver starts from the step the session's last
			 * solver held. The answer is the stopping test's either way. Off
			 * by default; a @a theta that is not positive or @a uses below 2
			 * turns it off.
			 */
			void setContentChord( double theta, int uses );

			/**
			 * THE CONTENT MOMENTS' ORDER CHOSEN PER KNOT INTERVAL at the held
			 * answer (GradShafranovSolver::MomentOrderSelection), for this
			 * session's solves from the next on, on this mesh: each interval at
			 * contentMomentFloor or at the order the run asks, whichever keeps
			 * what its quadrature delivers to the profiles within
			 * contentMomentShare of [accuracy] Target; the order asked on every
			 * interval where no choice does (meq::chooseMomentOrders()). A
			 * solve on another mesh
			 * runs at the order asked. False, and nothing chosen, where the
			 * order asked is the floor or there is no content source.
			 * @throws std::logic_error before a solved state.
			 */
			bool selectContentMomentOrders();

			/**
			 * THE SOLVED STATE AS A VALUE: meq::EquilibriumSnapshot, with its
			 * flux-surface family extracted at [output]'s FluxSurfaceCount,
			 * FluxAngleCount and cuts -- beside a box, the mirror's open field
			 * lines at the run's frozen meq::MirrorDecisions, the family
			 * fluxSurfaces() and mirrorSurfacesAt() serve. The same object
			 * until the next successful resolve(), and never changed by one.
			 * @throws std::logic_error before a successful solve.
			 * @throws std::runtime_error where the extraction fails.
			 */
			std::shared_ptr<EquilibriumSnapshot const> snapshot();

			/// Whether the configuration's support is a mirror's box, the one
			/// support midplaneCrossing() answers for. After prepare().
			/// @throws std::logic_error before it.
			bool supportIsBox() const;

			/**
			 * A BOX MIRROR'S BAND AS A FIELD-ALIGNED INVERSE EQUILIBRIUM
			 * (INVERSE-EQUILIBRIUM-PLAN.md, IE-1): X( psi, sigma ) solved by
			 * meq::solveInverseBand() on psi_N in [ alpha, 1 - alpha ] of the
			 * solved state's labels, its four sides read from psi~ + psi_c --
			 * the continuous flux the extraction roots -- and its ends the
			 * box's (the polygons where they are fitted to the field, the
			 * planes |z| = AxialEdge otherwise), warm from psi~'s contours.
			 * F is the solve's own, scaledFInsidePlasma(), with its exact
			 * slopes. The extraction is not run.
			 */
			struct InverseBandRequest
			{
				/// alpha, in [ 0, 1/2 ): the band psi_N in [ alpha, 1 - alpha ].
				/// Zero, the default, is the whole plasma, the run's band.
				double bandEdge = 0.0;
				/// Counts left zero are derived from the coefficient tails
				/// (meq::solveInverseBand()'s ladder); denseSolver, if empty, is
				/// LAPACK's.
				InverseBandOptions options;
				/// The options' psi axis stands as given, one domain or the
				/// elements it names; false takes the file's MirrorBandPsiBasis
				/// and MirrorBandPsiEdges.
				bool psiAxisDecided = false;
				/// The rays' R bracket. Zeros are derived: up to the outer
				/// label's midplane crossing, down to a thousandth of it.
				BandWarmStartOptions warmStart;
				/// A start at the options' nodes, psi-major, in place of the
				/// rays': a session's previous X. Empty: the rays'.
				std::vector<double> startRadius, startZ;
				/// THE LADDER STOPS ON WHAT THE LINES DELIVER (InverseBandOptions::
				/// delivered, MEASUREMENTS.md M-663): with deliver, a ladder reads
				/// each rung's family at deliveredLabels (psi_N; empty: the file's
				/// MirrorLineCount evenly spaced) of deliveredNodes nodes (0:
				/// MirrorNodeCount), every line's slots and their psi-derivatives,
				/// and stops on their change, not on the tails. The run's family
				/// (the session's lines and the output's) asks it.
				bool deliver = false;
				std::vector<double> deliveredLabels;
				std::size_t deliveredNodes = 0;
			};
			struct InverseBandResult
			{
				InverseBandSolution solution;
				double psiInner = 0.0;      ///< the solve's labels
				double psiBoundary = 0.0;
				double bandEdge = 0.0;      ///< alpha
				/// The box's ends, and the inner label's own line's volume,
				/// where V is measured from (meq::bandLineVolume()).
				BandEnds ends;
				double innerVolumeOffset = 0.0;
				/// The warm start at the nodes.
				std::vector<double> startRadius, startZ;
				/// At every node: psi~( X ) - psi, and that over | grad psi~ |,
				/// the node's distance from psi~'s contour of its level.
				std::vector<double> fluxGap, normalGap;
				/// The problem the band was solved for, kept for its tangent
				/// (meq::inverseBandTangent()): its callbacks read this run's
				/// state, so it answers for that state only.
				std::shared_ptr<InverseBandProblem const> problem;
				/// The rays' bracket the start was (or would be) rooted in.
				BandWarmStartOptions rays;
				/// The problem's set-up: the post-processed field on a
				/// state's first call, the point locator, the ends, and the
				/// midplane crossing table the rays' bracket reads.
				double setupSeconds = 0.0;
				/// The set-up's process CPU seconds: over setupSeconds, its
				/// busy cores.
				double setupCpuSeconds = 0.0;
				double warmSeconds = 0.0;   ///< the warm start's root finds
				double solveSeconds = 0.0;  ///< the Newton
			};
			/// @throws std::logic_error before a successful solve, or for a
			///         support that is not a box.
			/// @throws std::runtime_error as meq::solveInverseBand() and
			///         meq::inverseBandWarmStart() do.
			InverseBandResult inverseBand( InverseBandRequest const &request );

			/**
			 * THE TRACED EXTRACTION OF A BOX MIRROR'S LINES
			 * (meq::extractMirrorGeometry()) at [output]'s Mirror* keys: not
			 * what the run serves, which is the band's (fluxSurfaces(),
			 * mirrorSurfacesAt()), but the instrument the band's family is
			 * cross-checked against (INVERSE-EQUILIBRIUM-PLAN.md IE-2).
			 * @throws std::logic_error before a successful solve, or for a
			 *         support that is not a box.
			 */
			MirrorGeometry extractedMirrorGeometry();

			/**
			 * ROUTE A's CONTENT MOMENTS ON A GIVEN RULE at the solved state
			 * (GradShafranovSolver::momentPoints()): the instrument the
			 * moments' derived rule is checked against (MEASUREMENTS.md
			 * M-664). @a order and @a interfaceOrder as
			 * GradShafranovSolver::MomentRule's (zero: the derived order;
			 * an interface order of zero is the chord); @a quadtree splits
			 * four ways in place of the strips. With no rule, the derived
			 * one, [accuracy] Target's.
			 */
			struct ContentMomentRule
			{
				int order = 0;
				int interfaceOrder = 0;
				bool quadtree = false;
			};
			struct ContentMomentReading
			{
				std::vector<double> moments; ///< ContentSystem's layout
				std::size_t points = 0;      ///< the rule's points
			};
			/// @throws std::logic_error before a successful solve, or with no
			///         content source.
			ContentMomentReading contentMomentsOn( std::optional<ContentMomentRule> const &rule = std::nullopt );

			/*
			 * MC-6's E' ON A BOX MIRROR'S FAMILY (MANTA-EQUILIBRIUM-PLAN.md;
			 * INVERSE-EQUILIBRIUM-PLAN.md IE-4): how the session's open lines'
			 * DM4 slots, at its frozen decisions and counts, move with a
			 * direction of the solved state. A state, or a direction of one,
			 * is the HDG iterate ( q, psi, psihat ) as the solver holds it, the
			 * two labels psi_inner and psi_bnd, and the midplane gauge's knots
			 * R_0k where the solve carries them.
			 *
			 * E' d = mirrorFamilyTangent().apply( mirrorDataDirection( d ) ),
			 * forward throughout: psi* and q* by the reconstruction's tangent,
			 * psi~ by the continuous interpolant, read at the band's flux nodes;
			 * F's motion at its source nodes from the source's normalisation
			 * and crossing derivatives; the band's levels from the labels; and
			 * q_h's direction, relabelled to B and sampled, at the tangent's
			 * read points. E'^T is the data level's,
			 * InverseBandFamilyTangent::applyTransposed(): back to the state it
			 * needs the reconstruction's transpose, owed with D7 (TODO).
			 */
			/// A direction of the session's tables: a slot and its entries as
			/// meq::SplineProfile::entries() lays them out (MC-5, below).
			struct TableDirection
			{
				std::string slot;
				std::vector<double> entries;
			};
			struct MirrorState
			{
				std::vector<double> state;
				double psiInner = 0.0;
				double psiBoundary = 0.0;
				/// R_0 at the midplane gauge's knots; empty without the gauge.
				std::vector<double> gaugeCrossings;
			};
			/// The solved state as a MirrorState.
			/// @throws std::logic_error before a successful solve.
			MirrorState mirrorState() const;
			/// The family's tangent at the solved state, built once per
			/// state and kept with the band it linearises.
			/// @throws std::logic_error before a successful solve, or beside
			///         a support that is not a box.
			InverseBandFamilyTangent const &mirrorFamilyTangent();
			/// What a state direction moves of what the band and the family
			/// read: the band's data and the field's direction at the tangent's
			/// read points.
			struct MirrorDataDirection
			{
				BandDataDirection data;
				std::vector<double> bR, bZ;
				/// The q~ direction's gradient at the same points.
				BandFieldGradient gradient;
			};
			/// @a tables, where the direction moves them too, adds F's own
			/// motion at the band's source nodes, dF/dT dT at fixed psi
			/// (Source::tableDerivativesInsidePlasma()): what G' dT, MC-5's
			/// response composed with E', needs beside the state's.
			/// @throws std::invalid_argument for a direction not of this
			///         state's size or gauge.
			MirrorDataDirection mirrorDataDirection( MirrorState const &direction,
			                                         std::vector<TableDirection> const &tables = {} );
			/**
			 * THE FAMILY OF ANOTHER STATE, at this state's frozen decisions and
			 * band counts, the band's Newton started from this state's answer:
			 * psi* and q* reconstructed from @a state, the source's labels and
			 * crossing set to @a state's for the read and restored after. What
			 * MC-6's acceptance differences E' against (the frozen-state
			 * central difference); V is measured from this state's inner line.
			 */
			MirrorGeometry mirrorFamilyOfState( MirrorState const &state );

			/*
			 * MC-5's RESPONSE OF THE STATE TO THE TABLES, on this run's own
			 * solver at its solved state (MANTA-EQUILIBRIUM-PLAN.md section 4.3,
			 * the minimal half: the snapshot-keyed linearisation solver and
			 * batched directions are owed, TODO). A table is named by its
			 * session slot and its entries as meq::SplineProfile::entries()
			 * lays them out (2i the value at knot i, 2i + 1 its slope), the
			 * slot's spline recorded when the source was built
			 * (meq::SlotTables).
			 */
			// TableDirection: declared with MirrorState, above.
			/// The slot's table entries as the source holds them.
			/// @throws std::invalid_argument for a slot no table fills.
			std::vector<double> tableEntries( std::string const &slot ) const;
			/// dR/dT along @a direction, state-sized, at the solved state
			/// (GradShafranovSolver::applyTableDerivative()).
			std::vector<double> tableDerivative( std::vector<TableDirection> const &direction );
			/// ( dR/dT )^T @a weights, one vector of entries per slot of @a slots.
			std::vector<std::vector<double>> tableDerivativeTranspose( std::vector<std::string> const &slots,
			                                                           std::vector<double> const &weights );
			/// [ dx; ds ] = -[ J C; B D ]^-1 [ dR/dT dT; 0 ]: the state, the labels
			/// and the gauge knots' response to @a direction, linearised at the
			/// solved state on this run's solver (linearise() and
			/// linearisedTangent()), as a MirrorState direction.
			/// @throws std::logic_error before a successful solve.
			MirrorState stateResponse( std::vector<TableDirection> const &direction );

			/*
			 * MaNTA's TIER-1 RESPONSE, G' dp (MANTA-EQUILIBRIUM-PLAN.md section
			 * 8.5.9 and MC-8's row): the slots MaNTA reads at its labels moved
			 * along a direction of its inputs, -J^-1 ( dR/dp ) dp through the
			 * linearisation held at the solved state -- N re-solved explicitly
			 * along it, the content rows' chain carried (section 8.5.5) -- and
			 * then E', the open lines' derivative at the session's frozen
			 * decisions (MC-6). Forward only: G'^T is deferred (section 4.4).
			 */

			/**
			 * A DIRECTION OF MaNTA's INPUTS. On the content route (route A):
			 * each ion's content moments by its [[source.species]] Name, and
			 * the angular momentum's, in SessionInput's moments layout on the
			 * contents' knots; T_i, onto every ion's temperature slot, and T_e,
			 * onto the electrons', as band directions on their knots, extended
			 * by the held map; and band tables by slot as resolve() takes them.
			 * On the table route: tables by slot in their own entries, as
			 * tableDerivative() takes them. An absent part is zero; parts add.
			 */
			struct InputDirection
			{
				std::map<std::string, BandProfile> contents;
				BandProfile angularMomentum;
				BandProfile ionTemperature;
				BandProfile electronTemperature;
				BandProfiles bands;
				std::vector<TableDirection> tables;
			};

			/// One line's slots, DM4's: psi and dpsi/dx, the midplane crossing's R and B, dR_mid/dx
			/// (dR_mid/dpsi times dpsi/dx, x MaNTA's label, psi_N on the whole
			/// plasma), V' = dV/dpsi, each half's length, each
			/// throat's R and B, and R, Z, B at the line's s nodes.
			struct ResponseLine
			{
				/// The line's level at its fixed psi_N, ( 1 - psi_N ) psi_inner
				/// + psi_N psi_bnd, and dpsi/dx = psi_bnd - psi_inner: the
				/// labels' motion, for MaNTA's psi and dpsi_dx.
				double psi = 0.0;
				double psiX = 0.0;
				double rMidplane = 0.0;
				double rMidplaneX = 0.0;
				/// The gauge's crossing R_0( Psi ) at the line's label and
				/// its x-derivative (EquilibriumSnapshot::gaugeCrossing),
				/// MaNTA's R_midplane and dR_midplane_dx: the knots'
				/// motion through the gauge's spline. Zero without the
				/// bordered midplane gauge.
				double crossing = 0.0;
				double crossingX = 0.0;
				double bMidplane = 0.0;
				double vPrime = 0.0;
				double lengthLower = 0.0, lengthUpper = 0.0;
				/// The line's derivatives across lines as MaNTA reads them:
				/// dV'/dx and each half's dL/dx, each the psi-derivative
				/// times dpsi/dx.
				double vPrimeX = 0.0, lengthLowerX = 0.0, lengthUpperX = 0.0;
				/// At the s nodes, R's, Z's and B's x-derivatives at fixed s,
				/// the band map's motion (E'' of MirrorFieldLine::radiusPrime,
				/// zPrime and fieldPrime, times dpsi/dx).
				std::vector<double> radiusX, zX, fieldX;
				double rThroatLower = 0.0, rThroatUpper = 0.0;
				double bThroatLower = 0.0, bThroatUpper = 0.0;
				std::vector<double> radius, z, field;
				/// ROUTE A's OUTPUTS on a content-driven session, empty
				/// elsewhere: omega and its x-derivative, phi at the s nodes
				/// (V; the throats are the first and the last), and each
				/// species' n-hat_s with its x-derivative, and its density at
				/// the s nodes, by name.
				double omega = 0.0, omegaX = 0.0;
				std::vector<double> phi;
				std::map<std::string, double> prefactor, prefactorX;
				std::map<std::string, std::vector<double>> density;
				/// phi's and each density's x-derivatives at fixed s, where the
				/// nodes' dR/dx moves (E''); empty where it is not served.
				std::vector<double> phiX;
				std::map<std::string, std::vector<double>> densityX;
			};

			/// G' dp for one direction: each line's slots, the labels and the
			/// gauge's knots, and the state's own response, which the slots
			/// are E' of.
			struct Response
			{
				std::vector<ResponseLine> lines;
				double psiInner = 0.0;
				double psiBoundary = 0.0;
				std::vector<double> gaugeCrossings;
				/// The electrons' content found, its moments' direction in the
				/// contents' layout (EquilibriumSnapshot::
				/// contentElectronMoments'); empty off a content-driven session.
				std::vector<double> electronMoments;
				MirrorState state;
			};

			/**
			 * G' dp FOR EACH OF @a directions, all through one factorisation:
			 * the linearisation is taken once, at the solved state, and every
			 * direction is a back-solve on it.
			 * @throws std::logic_error before a successful solve or off a box;
			 *         std::invalid_argument for a direction that names what the
			 *         run does not have, or is not on its knots.
			 */
			std::vector<Response> applyResponse( std::vector<InputDirection> const &directions );

			/// What a direction may name, and on which knots: each ion's
			/// content knots and the angular momentum's (a content-driven
			/// session's, empty elsewhere), each band slot's knots, and each
			/// table slot's entry count.
			struct ResponseInputs
			{
				std::map<std::string, std::vector<double>> contents;
				std::vector<double> angularMomentum;
				std::map<std::string, std::vector<double>> bands;
				std::map<std::string, std::size_t> tables;
			};
			ResponseInputs responseInputs() const;

		private:
			struct Impl;
			std::unique_ptr<Impl> impl;

			/// Which phase is next, and whether one has failed.
			enum class Stage
			{
				Fresh,
				Prepared,
				Solved,
				Written,
				Failed
			};
			Stage stage = Stage::Fresh;

			/// Refuse a phase whose predecessor is not `from`.
			void advance( Stage from, char const *what );
	};
}

#endif // MEQ_RUN_HPP
