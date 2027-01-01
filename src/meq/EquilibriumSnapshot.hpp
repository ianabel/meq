#ifndef MEQ_EQUILIBRIUM_SNAPSHOT_HPP
#define MEQ_EQUILIBRIUM_SNAPSHOT_HPP

/*
 * ONE CONVERGED EQUILIBRIUM OF A SESSION, BY VALUE -- MANTA-EQUILIBRIUM-PLAN.md
 * section 4.1.
 *
 * WHAT A TRANSPORT CODE HOLDS AS ITS OPAQUE `Equilibrium`. MaNTA keeps several
 * at once -- the last, its Jacobian build's, perturbed ones while it
 * differences -- and asks geometry and responses of one that is not the
 * latest, so a snapshot is a VALUE: nothing in it points into the solver that
 * produced it, and a later meq::Run::resolve() cannot change it. A handle onto
 * one live solver would answer for the newest state, silently.
 *
 * WHAT IT HOLDS IS WHAT PUTS A SOLVER BACK AT THE ANSWER: the whole iterate
 * ( q, psi, psihat ) and every border value the bordered Newton carries, so
 * that meq::Run::resolve() warm from it starts AT that equilibrium -- the
 * in-memory form of the .nc restart, field for field -- and so that
 * `manta/linearised-solve`'s linearisation solver (section 4.3) can load it
 * and assemble its Jacobian there. Beside them, the tables it was solved at,
 * since a linearisation needs its source, and the family its geometry is read
 * from. ~1-2 MB at 46,000 trace dofs; the family is ~55 KB.
 *
 * MFEM-FREE, like the family, so a front end can hold one without the library.
 */

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "FluxFamily.hpp"
#include "MirrorGeometry.hpp"
#include "Profiles.hpp"

namespace meq
{
	class DistributionPressure;
	class PassedDensity;

	struct EquilibriumSnapshot
	{
		/// The meq::Run it belongs to. Its state is numbered by that run's
		/// mesh and spaces, so it means nothing to another, and
		/// meq::Run::resolve() refuses it there.
		std::uint64_t session = 0;

		/// Which of that run's solves it is, from one; a linearisation is
		/// keyed on ( session, sequence ).
		std::uint64_t sequence = 0;

		/// THE MESH GENERATION it was solved on (meq::Run::adapt()): zero
		/// for the run's first mesh, one more for each adapt that changed
		/// it. Its state is numbered by that generation's mesh, so a
		/// resolve or a hold of another generation is refused by name, and
		/// within one generation the input fingerprint decides as it always
		/// has.
		std::uint64_t generation = 0;

		/// THAT GENERATION'S MESH, as MFEM's own text, as the .nc carries
		/// it: shared by every snapshot of the generation, so holding many
		/// costs one copy.
		std::shared_ptr<std::string const> mesh;

		/// The profile tables it was solved at, beside the configuration's
		/// files: meq::RunOptions::profiles and every resolve() since.
		ProfileTables profiles;

		/// The digest of the inputs it answers, the configuration and the
		/// tables, as the .nc's `input_fingerprint`: a resolve warm from it
		/// at the same inputs is the exact restart and takes no step.
		std::string inputFingerprint;

		/// GradShafranovSolver::state(): ( q, psi, psihat ), exactly, its
		/// first fluxSize entries q_h's, the next potentialSize psi_h's, and
		/// the rest the trace psihat's.
		std::vector<double> state;
		std::size_t fluxSize = 0;
		std::size_t potentialSize = 0;

		/// Where state's blocks end: q is [ 0, fluxEnd ), psi
		/// [ fluxEnd, potentialEnd ) and the trace psihat
		/// [ potentialEnd, state.size() ).
		std::size_t fluxEnd = 0;
		std::size_t potentialEnd = 0;

		/// GradShafranovSolver::exteriorCoefficients(); empty on a fixed
		/// boundary.
		std::vector<double> exteriorCoefficients;

		/// The normalisation, psi_ax and psi_bnd, as the solve closed them.
		/// psi_ax is a tokamak's, and zero beside a box, whose inner label
		/// is psiInner.
		double psiAxis = 0.0;
		double psiBoundary = 0.0;

		/// A BOX MIRROR'S INNER LABEL, psi_inner: the flux at the limiting
		/// electrode, [boundary.electrode] R, Z, a border unknown of every
		/// box solve beside psi_bnd. Where the run has it, a resolve warm
		/// from this snapshot starts it here
		/// (GradShafranovSolver::setAxisFluxInitial()), as psi_bnd starts at
		/// psiBoundary.
		bool hasPsiInner = false;
		double psiInner = 0.0;
		double electrodeR = 0.0;
		double electrodeZ = 0.0;
		/// A box's support in Psi, ( lower, upper ]: ( 0, 1 ] but where
		/// [source.extension] continues the profiles past a label, and then
		/// to the extension's zeros (the .nc's plasma_support_lower and
		/// plasma_support_upper).
		double plasmaSupportLower = 0.0;
		double plasmaSupportUpper = 1.0;
		/// The source rule the state was solved on: the exact cut rule at
		/// the plasma edge, or the fixed rule of order 2k plus
		/// sourceQuadratureExtraOrder ([source.extension] takes the fixed
		/// rule wherever it acts).
		bool cutRule = false;
		int sourceQuadratureExtraOrder = 0;

		/// Whether psi_bnd is an unknown of the solve -- a limiter or an
		/// X-point -- and so a seed a restart carries, as the .nc's
		/// `psi_boundary` is written only then.
		bool psiBoundaryIsUnknown = false;

		/// The located magnetic axis, where there was one.
		bool axisLocated = false;
		double axisR = 0.0;
		double axisZ = 0.0;

		/// The other border unknowns, where the run has them: the X-point,
		/// the I_p profile scale, the free coil currents, the q-driven
		/// loop's g^2 at its knots, as the .nc's `g_squared_knots` and
		/// `g_squared` carry it.
		bool xPointLocated = false;
		double xPointR = 0.0;
		double xPointZ = 0.0;
		bool hasProfileScale = false;
		double profileScale = 1.0;
		std::vector<double> inverseCurrents;
		std::vector<double> gSquaredKnots;
		std::vector<double> gSquaredValues;

		/// THE MIDPLANE GAUGE'S KNOTS, where the run is in it ([source]
		/// Gauge = "midplane"): R_0 at each knot, border unknowns of its
		/// Newton (GradShafranovSolver::midplaneGaugeCrossings()), at
		/// Psi = midplaneGaugeKnots. Empty in every other gauge. A mirror
		/// session's gauge (MANTA-EQUILIBRIUM-PLAN.md, DM3): a warm resolve
		/// starts its knots here, verbatim.
		std::vector<double> midplaneGaugeKnots;
		std::vector<double> midplaneGaugeCrossings;

		/// THE GAUGE'S CROSSING ON EACH OF mirror's LINES, and on
		/// outputMirror's: R_0( Psi ) at the line's label, m, where phi is
		/// zero and n-hat_s is taken -- midplaneGaugeCrossings joined by
		/// the gauge's cardinal spline in W = R_0^2/2
		/// (crossingThroughKnots()) -- and dR_0/dpsi, the spline's
		/// Psi-derivative times dPsi/dpsi = -1/( psi_bnd - psi_inner ).
		/// Not the line's own midplane radius, the band map's s = 0 node
		/// (MirrorFieldLine::rMidplane): the two differ by the gauge's
		/// interpolation and the band's discretisation. Empty without the
		/// bordered midplane gauge.
		std::vector<double> gaugeCrossing, gaugeCrossingPrime;
		std::vector<double> outputGaugeCrossing, outputGaugeCrossingPrime;

		/// A CONTENT-DRIVEN SESSION's UNKNOWNS at this state (route A,
		/// MANTA-EQUILIBRIUM-PLAN.md section 8.5): ContentSystem's layout,
		/// each ion's N_s then omega on the face-knot basis -- what a warm
		/// resolve starts from -- and as profiles in Psi: each ion's
		/// midplane density N_s, m^-3, by species name, and omega, rad/s.
		/// The electrons' moments int_band l_j N_e W_e, their content found.
		/// Empty off a content-driven session.
		std::vector<double> contentUnknowns;
		std::map<std::string, std::vector<Knot>> contentPrefactors;
		std::vector<Knot> contentRotation;
		std::vector<double> contentElectronMoments;
		/// Beside [source.extension], per species by name, the electrons
		/// included: the particles the extension puts past the labels over
		/// those on the band, Psi in [ 0, 1 ], which the rows hold
		/// (GradShafranovSolver::contentBeyondLabels()). A modelling
		/// artefact of the extension, not a conserved quantity: MaNTA's
		/// V' < n_s > is the band's. Empty off a content-driven session
		/// whose support reaches past a label.
		std::map<std::string, double> contentBeyondLabels;

		/**
		 * ROUTE A's OUTPUTS ON EACH OF mirror's LINES, at MaNTA's labels
		 * (section 8.5.9): omega; phi at the s nodes, V, phi = 0 where the
		 * gauge's crossing is and phi at s = -1, 1 the throats'; each
		 * species' n-hat_s, the electrons' included, and its density at
		 * the s nodes; each with its x-derivative, x = psi_N on the whole
		 * plasma, at fixed s: through Psi at fixed R and through
		 * the node's R( x ) at fixed s, dR/dV V' dpsi/dx.
		 */
		struct ContentLine
		{
			/// The gauge's crossing R_0( Psi ) at the line's label, where phi
			/// is pinned to zero: the line's midplane radius to the gauge's
			/// interpolation between its knots.
			double crossing = 0.0;
			double omega = 0.0, omegaX = 0.0;
			std::vector<double> phi, phiX;
			std::map<std::string, double> prefactor, prefactorX;
			std::map<std::string, std::vector<double>> density, densityX;
			/// Of a HELD PLASMA's line alone, as HeldLine's of the same names:
			/// what it delivers of each species and of angular momentum, and
			/// its largest residual charge.
			std::map<std::string, double> content;
			double angularMomentum = 0.0;
			double residualCharge = 0.0;
		};
		/// A held plasma's too, the same quantities read off what was handed at
		/// the answer's own lines: omega, phi, the crossing R_0, and each
		/// species' density, n-hat_s the one where phi = 0 at R_0 and B is the
		/// line's midplane B. They jump at the transport cells' faces, as what
		/// was handed does.
		std::vector<ContentLine> contentLines;
		/// The same on outputMirror's lines, for their values only.
		std::vector<ContentLine> outputContentLines;
		/// THE CONTENTS THIS STATE DELIVERS, line by line: on each of
		/// mirror's lines, by species name, 2 pi |psi_bnd - psi_inner|
		/// times the integral of n_s dl/B along it -- V' < n_s > per unit
		/// psi_N, Clenshaw-Curtis on each half at the line's own nodes, n_s
		/// the source's at each node. A diagnostic beside the slots
		/// (MANTA-EQUILIBRIUM-PLAN.md section 8.5.9): the content rows hold
		/// the content in the volume's Galerkin sense, so each line's is the
		/// asked-for content only to the projection's error (section 8.5.3).
		/// Any rotating box's, a table state's included; empty elsewhere.
		std::map<std::string, std::vector<double>> deliveredContents;
		/// THE ANGULAR MOMENTUM THIS STATE DELIVERS, line by line: 2 pi
		/// |psi_bnd - psi_inner| omega times the integral of Sum_s m_s n_s R^2
		/// dl/B, kg m^2/s per unit psi_N -- Ltilde, as deliveredContents is
		/// Ntilde. Any rotating box's, a table state's included, so a
		/// transport code can read the contents a state holds.
		std::vector<double> deliveredAngularMomentum;
		/// EACH SPECIES' TEMPERATURE ON mirror's LINES, by name, J: the
		/// source's own profile at each line's label, what the state was
		/// solved at -- the file's tables at a table state, the transport
		/// code's at a content-driven one. Beside deliveredContents, so a
		/// transport code can state a state's inputs in its own variables.
		std::map<std::string, std::vector<double>> deliveredTemperatures;

		/**
		 * A HELD PLASMA's STATE (SessionInput::held, ANISOTROPY-PLAN.md AN-7):
		 * the pressure its source read, the table built at the state the solve
		 * started from, and its input's digest (meq::heldDigest()). A resolve
		 * warm from this snapshot at the same input reads this same table, so
		 * that it starts at its answer; one at another input builds its own.
		 * Null and zero elsewhere.
		 */
		std::shared_ptr<DistributionPressure const> heldPressure;
		std::uint64_t heldDigest = 0;
		/// Its densities on this state's lines, of what has got to a place from
		/// the midplane (meq::PassedDensity): heldLines' and contentLines'.
		std::shared_ptr<PassedDensity const> heldPassed;

		/// WHAT THE ANSWER SAYS OF A HELD PLASMA ON ONE FIELD LINE of
		/// the band, between the box's ends: nothing here was asked for, all of it is
		/// read off the state.
		struct HeldLine
		{
			/// The line's label, one of the transport cells' nodes.
			double psiN = 0.0;
			/// Each species' delivered content, V' < n_s > per unit psi_N, as
			/// deliveredContents', and the angular momentum's,
			/// deliveredAngularMomentum's.
			std::map<std::string, double> content;
			double angularMomentum = 0.0;
			/// The line's largest | sum_s Z_s n_s |/( sum_s | Z_s | n_s/2 ), zero
			/// where the plasma is neutral, and the z it is at, m.
			double residualCharge = 0.0;
			double residualChargeZ = 0.0;
			/// Delta's least on the line, and its greatest with the z it is at:
			/// the firehose limit's margin is 1 - deltaHigh.
			double deltaLow = 0.0;
			double deltaHigh = 0.0;
			double deltaHighZ = 0.0;
			/// The least of d|q|/dB = 1 - mu0 d2P/dB2, the mirror limit's margin,
			/// and the z it is at.
			double mirrorMargin = 1.0;
			double mirrorMarginZ = 0.0;
			/// How far below an open edge each species' f_s was read, in cells
			/// (DistributionSurface::continuation()), for a species with cells:
			/// by the surface at this line's own node.
			std::map<std::string, double> continuation;
		};
		std::vector<HeldLine> heldLines;

		/// The Newton steps the solve that produced it took: zero for a
		/// resolve that started at its answer.
		int newtonIterations = 0;
		/// The longest run of crawls -- Newton steps damped below 1/64 --
		/// among the solves that produced it: zero for a Newton that never
		/// crawled (GradShafranovSolver::longestCrawl()).
		int longestCrawl = 0;
		/// The full Newton steps at the end of the solve that produced it
		/// that converged no faster than linearly: zero for a quadratic tail
		/// (GradShafranovSolver::linearTail(), meq::linearTail()). Reported,
		/// never refused.
		int linearTail = 0;

		/// The flux-surface family at the run's [output] FluxSurfaceCount,
		/// FluxAngleCount and cuts, which is where its geometry is read: null
		/// until meq::Run::snapshot() has extracted it, and on a box support,
		/// which has no closed surfaces.
		std::shared_ptr<FluxSurfaceFamily const> family;

		/// BESIDE A BOX, THE MIRROR'S OPEN FIELD LINES in its place, at the
		/// session's frozen decisions (`mirrorDecisions`): its lines at the
		/// session's psi_N, each with the node count and band counts every
		/// snapshot of the session shares (MANTA-EQUILIBRIUM-PLAN.md section
		/// 8.4, MC-1). Null until meq::Run::snapshot() has extracted it, and
		/// off a box.
		std::shared_ptr<MirrorGeometry const> mirror;

		/// THE LINES READ FOR THEIR VALUES ONLY (MirrorDecisions::
		/// outputLines), at the same frozen counts as `mirror`: a transport
		/// code's output points, with no response. Null without them.
		std::shared_ptr<MirrorGeometry const> outputMirror;

		/// The decisions `mirror` was read at, which a fresh run handed
		/// them (meq::RunOptions::mirrorDecisions) extracts at too: what pins
		/// a fresh run's geometry to a session's, bit for bit.
		MirrorDecisions mirrorDecisions;

		/// THE BAND `mirror` WAS READ OFF, the run's own (a
		/// meq::Run::InverseBandResult, opaque here): a resolve warm from this
		/// snapshot that comes back to its state to the bit -- no Newton
		/// step, the same inputs, labels, gauge crossings and exterior --
		/// serves this band again rather than solving one, so an exact
		/// restart's open field lines are this snapshot's to the bit whatever
		/// the run solved in between. Its nodes and lines only, not its LU
		/// (the band's unknowns squared): a tangent asked after the restart
		/// refactorises at the answer. Nor its problem, whose callbacks read
		/// the solver and source it was solved on, which the session frees:
		/// the restart poses it again on its own. Null off a box.
		std::shared_ptr<void const> band;
		/**
		 * THE CONTENT STEP HELD AT THIS STATE (CONTENT-CHORD-PLAN.md), opaque,
		 * and its uses: a resolve warm from this snapshot starts from this
		 * step, whatever the session solved since, so the path from here is
		 * the same bits with or without solves between. Null where none is
		 * held.
		 */
		std::shared_ptr<void const> contentChordStep;
		int contentChordUses = 0;
	};
}

#endif // MEQ_EQUILIBRIUM_SNAPSHOT_HPP
