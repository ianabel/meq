#ifndef MEQ_CONFIG_HPP
#define MEQ_CONFIG_HPP

/*
 * Configuration for the fixed-boundary Grad-Shafranov solver.
 *
 * MEQ solves
 *
 *     -div_bar( (1/R) grad_bar( psi ) ) = F( R, z, psi ) / R    in Omega,
 *                                   psi = psi_D                 on Gamma,
 *
 * by HDG, with the nonlinearity in F handled by Newton. A run is described by a
 * TOML file with eight tables. THIS COMMENT SAID SIX FOR A LONG TIME, and the
 * two it omitted are the two that arrived last:
 *
 *     [mesh]            the background box and its subdivision
 *     [discretisation]  polynomial degree and the HDG stabilisation tau
 *     [source]          which F, and its parameters
 *     [boundary]        the Dirichlet data psi_D
 *     [solver]          Newton controls
 *     [output]          where the mesh and grid functions are written
 *     [initialguess]    where Newton starts
 *     [adaptivity]      the refinement loop, when there is one
 *     [accuracy]        the accuracy target the derived tolerances follow
 *
 * and three nested forms beneath those:
 *
 *     [mesh.generate]   how to MAKE the mesh named above, when it is this
 *                       file's own build product rather than an input
 *     [boundary.shape]  the analytic curve Gamma, on the extension path
 *     [[source.species]] an ARRAY of tables, one per species, on the rotating
 *                       path -- the only array of tables in the schema
 *
 * [mesh], [discretisation] and [source] are required; the rest are optional and
 * every key in them has a documented default. See examples/soloviev-nstx.toml
 * and examples/manufactured.toml for annotated, working files.
 *
 * References below are to the two papers in refs/ (see refs/Refs.md):
 *   refs/HDG-GradShafranov.pdf           Sanchez-Vizuet & Solano, CPC 235 (2019)
 *   refs/HDG-GradShafranov-Adaptive.pdf  ... & Cerfon, CPC 255 (2020)
 *
 * NAMING. Two conventions meet in this file and they deliberately disagree:
 * TOML key names are UpperCamelCase (RMin, PolynomialDegree, GGPrimeFile), as
 * they are across the sibling projects, while C++ identifiers -- including the
 * members that hold those keys' values -- are lowerCamelCase (R_min,
 * polynomialDegree, ggPrimeFile). So the string literals in Config.cpp are
 * capitalised and the members they are read into are not. That is intended;
 * please do not "fix" either side into the other.
 *
 * SCHEMA EVOLUTION. Unknown keys are rejected, with a did-you-mean naming the
 * nearest accepted key, because a silently ignored key is how a configuration
 * format grows two readers with different defaults and never says so. The
 * corollary, when a key is renamed later: keep the old spelling as a deprecated
 * alias that warns and still works, rather than deleting it. There are no
 * aliases yet -- this schema is new, and shares no key with the free-boundary
 * configuration it replaces -- so the mechanism is a TODO rather than dead code
 * nothing exercises. It belongs in the Table reader in Config.cpp, beside
 * rejectUnknownKeys().
 *
 * Layering note: this class parses and validates, and nothing more. It does not
 * build a meq::Source, an mfem::Mesh or a solver -- it reports what the file
 * said, as a small tree of plain structs, and leaves construction to a factory
 * that knows about the numerics. That keeps Config free of MFEM and of the
 * source hierarchy, so the configuration can be unit tested on its own (and so
 * that a Source interface still in flux does not force a change here).
 *
 * Every quantity carrying units is documented with them below. Lengths are
 * metres unless a particular benchmark is posed in normalised units, in which
 * case the example file says so.
 */

#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <variant>

#include <toml.hpp>

#include "Accuracy.hpp"
#include "MirrorGeometry.hpp"

namespace meq
{

	// The single exception type thrown for every configuration failure: an
	// unreadable file, a TOML syntax error, a missing or misspelt key, a value
	// of the wrong type, or a value that parses but cannot describe a run
	// (RMax below RMin, a negative polynomial degree, ...).
	//
	// what() always names the file, and names the offending key when there is
	// one. getKey() is the fully qualified key ("mesh.RMin"), or empty for
	// errors that are not about one particular key.
	class ConfigError : public std::runtime_error
	{
		public:
			ConfigError( std::string const & file, std::string const & key, std::string const & message );

			std::string const & getFile() const noexcept { return fileName; };
			std::string const & getKey() const noexcept { return keyName; };

		private:
			std::string fileName;
			std::string keyName;
	};

	/**
	 * `[mesh.generate]` -- THE MESH AS A BUILD PRODUCT OF THIS FILE.
	 *
	 * Everything else in `[mesh]` reads a mesh somebody already made. A free
	 * boundary run cannot be made by `mfem::Mesh::MakeCartesian2D` at all --
	 * it needs a semicircle reaching `R = 0` exactly, with the conductors
	 * fragmented in -- so it comes from `tools/mesh/halfdisc.py`. Without this
	 * block the geometry is stated TWICE: once on that script's command line
	 * and once in the TOML the solve reads, with nothing checking that the two
	 * agree. `examples/diverted-tokamak.toml`'s header is what that looks like.
	 *
	 * **THE COILS ARE NOT REPEATED HERE, AND THAT IS THE POINT.** The
	 * generator's `--coil` rectangles are derived from the `[[coils]]` blocks,
	 * in file order, which is the order `tools/mesh/halfdisc.py` documents its
	 * `10 + i` element attributes in. So a machine's conductors are written
	 * once and the mesh is aligned to the conductors the solve will actually
	 * integrate over. FB-2 measured what that alignment is worth: rates of
	 * **1.99 / 2.88 / 3.01 aligned against 1.33 / 1.27 / 1.09 with the
	 * conductor cut by elements**, so a coil the mesh does not know about
	 * costs a full order, silently.
	 *
	 * **MEQ DOES NOT RUN THE GENERATOR.** `meq` is linked against MFEM and not
	 * against gmsh, deliberately -- `tools/mesh/README.md` records why -- so
	 * what this block buys inside the driver is a REFUSAL and a QUERY:
	 * `meq --mesh-command` prints the generator's argument list from these
	 * values, and `meq` will not solve a configuration carrying this block
	 * unless the caller passes `--mesh-ready` to say the mesh has been made
	 * from it. `meq-run` is the caller that does both.
	 *
	 * **THE UNITS AND THE CONVENTIONS ARE MEQ'S, NOT THE SCRIPT'S.** The box
	 * is `RMin`/`RMax`/`ZMin`/`ZMax` as `[mesh]`'s own box is, where
	 * `halfdisc.py --plasma` takes a corner and two extents; the driver
	 * converts. A schema that exposed the tool's convention would put two
	 * meanings of four numbers in one file.
	 */
	struct MeshGeneratorConfig
	{
		/// Whether the file asked for one. False is every configuration that
		/// names a mesh made somewhere else, which is all of them but one.
		bool given = false;

		/// `Tool` -- which generator. "halfdisc" is the only one there is;
		/// naming it is what lets a second arrive without a second table.
		std::string tool;

		/// `Radius` -- the DISC's radius, metres, strictly positive. The
		/// semicircle is centred on the origin and reaches `R = 0` exactly,
		/// because that is the geometry the exterior expansion of
		/// `meq::ExteriorDtN` is a statement about.
		///
		/// **IT IS NOT GAMMA, AND READING IT AS GAMMA IS THE EASY MISTAKE.**
		/// `D_h` is cut FROM this mesh as the elements lying inside
		/// `[boundary.exterior] Radius`, so the arc gmsh draws is the
		/// BACKGROUND's outer edge and Gamma is the smaller semicircle within
		/// it, with the band between the resulting staircase and Gamma bridged
		/// by the Cockburn-Solano transfer. Gamma must therefore fit STRICTLY
		/// inside this, which the `[boundary.exterior]` parse checks -- before
		/// gmsh has run at all.
		double radius = 0.0;

		/// `Size` -- the background element size, metres, strictly positive.
		double size = 0.0;

		/// `Order` -- the geometric order, >= 1. Above 1 the arc is curved:
		/// the mid-edge nodes are placed on the true circle rather than on the
		/// chord, and the axis stays exact.
		int order = 1;

		/// `CoilSize` -- the element size inside the conductors, metres.
		/// Zero means "the background `Size`", which is the script's own
		/// default and not a special case here.
		double coilSize = 0.0;

		/// `PlasmaRMin` and friends -- a box to refine inside, where the
		/// plasma is expected, with `PlasmaSize` the size in it. Gamma has to
		/// stand far enough out for the exterior expansion to converge and the
		/// plasma occupies a small part of what that encloses, so meshing the
		/// whole disc at the plasma's resolution spends most of the elements on
		/// vacuum. Measured, that is 2.6x at `Radius = 1.5` and 9.0x at 3.0.
		bool plasmaGiven = false;
		double plasmaRMin = 0.0;
		double plasmaRMax = 0.0;
		double plasmaZMin = 0.0;
		double plasmaZMax = 0.0;
		double plasmaSize = 0.0;

		/// `LimiterR`, `LimiterZ`, `LimiterRadius` -- a circular limiter
		/// FRAGMENTED IN rather than cut, so its edges are mesh faces, and
		/// written as element attribute 20. That is what
		/// `[boundary.limiter] SurfaceAttribute` reads, and the two are checked
		/// against each other: a `SurfaceAttribute` naming a region this mesh
		/// will not carry is refused rather than discovered at the solve.
		bool limiterGiven = false;
		double limiterR = 0.0;
		double limiterZ = 0.0;
		double limiterRadius = 0.0;

		/**
		 * `Vessel` -- A CLOSED POLYGON, ALTERNATING `R` AND `Z` IN METRES,
		 * FRAGMENTED IN. Everything inside `Gamma`, outside this, and not a
		 * conductor takes element attribute **30**.
		 *
		 * It exists so that `[source] ExcludeAttributes = [ 30 ]` can say *the
		 * plasma can never be here* ONCE, at mesh time. The support is
		 * re-decided on every residual evaluation and a vessel does not move, so
		 * a per-element geometric test would be paying repeatedly for an answer
		 * that cannot change.
		 *
		 * **IT IS NOT CONFINEMENT.** `psi_bnd` confines the plasma -- `F` is
		 * zero wherever `Psi <= 0` and setting `psi_bnd` IS the confinement --
		 * and meq::PlasmaComponent separates the lobes of `{ Psi > 0 }` that a
		 * level set leaves joined. This covers the one case neither can:
		 * several O-points across a saddle, where connectivity cannot say which
		 * is the plasma.
		 *
		 * Empty is the default. At least three points, so at least six numbers,
		 * every `R >= 0`, and a non-zero area.
		 */
		std::vector<double> vessel;

		/// `Transition` -- the width of the graded transition out of a refined
		/// region, metres. Zero means the script's default of four background
		/// sizes.
		double transition = 0.0;

		/// `Check` -- re-read the written file and assert MEQ's preconditions
		/// on it: that `R` reaches 0 EXACTLY, that Gamma and the axis are the
		/// outer boundary and nothing else, and that each coil attribute covers
		/// its rectangle. **It defaults to TRUE here and to false on the
		/// script's own command line**, which is a deliberate disagreement: a
		/// human meshing interactively reads the printed report, and a mesh
		/// generated inside a run has nobody looking at it.
		bool check = true;

		/**
		 * `Symmetric` -- mesh `z >= 0` and REFLECT it, so the mesh is exactly
		 * mirror-symmetric about `z = 0`.
		 *
		 * **THIS IS WHAT MAKES `[solver] UpDownSymmetry` REACHABLE AT ALL.**
		 * That projection averages every dof with the dof at its own
		 * reflection, so it needs a mesh whose dofs are mirror-paired, and
		 * gmsh's triangulation of a symmetric geometry is NOT symmetric --
		 * it picks a diagonal and it picks freely. Measured on MAST-U's
		 * committed mesh, 3588 of 4735 vertices have no partner.
		 *
		 * The generator REFUSES this on a geometry that is not itself
		 * mirror-symmetric -- an unpaired conductor, a limiter off the
		 * midplane, a vessel outline that is not its own image -- rather than
		 * reflecting a machine into a different machine. `Plasma*` is the
		 * exception and is allowed to be asymmetric: it is a size field and
		 * not geometry, so the half that is meshed is refined as asked and the
		 * other half gets the reflection.
		 *
		 * Defaults false, which is the mesh every existing example has.
		 */
		bool symmetric = false;

		/**
		 * `AlignPlasma` -- FRAGMENT THE `Plasma*` BOX INTO THE GEOMETRY, so its
		 * four edges are element faces and uniform refinement keeps them so.
		 *
		 * **A MIRROR'S BOX SUPPORT IS WHAT WANTS IT.** `[source] SupportShape =
		 * "box"` cuts the source off at `|z| = [source] AxialEdge`, where the
		 * current is not small, so the source JUMPS there -- and a jump across
		 * a line that cuts elements caps the order the way a source stepping
		 * at a plasma edge does (M-262). The line is prescribed, so the mesh is
		 * aligned to it, as it is to a conductor. The `[source]` parse checks
		 * that the box this aligns IS the cutoff, whenever both are in the file.
		 * Beside a box support the ends are meshed instead as the planes
		 * `|z| = AxialEdge` from the axis through `PlasmaRMax` to the arc
		 * (meq::throatPolygonsOf()), so no element straddles them beyond the
		 * box either, and the rectangle is the size field's alone.
		 *
		 * Requires the `Plasma*` box, and under `Symmetric` a box symmetric
		 * about `z = 0`: aligned, the box is geometry and not a size field.
		 */
		bool alignPlasma = false;

		/**
		 * `AlignConductors` -- FRAGMENT THE `[[coils]]` RECTANGLES INTO THE
		 * GEOMETRY AS GEOMETRY ONLY, under a subtracting `[conductors] Model`:
		 * no coil attribute and no `CoilSize` grading, and the remainder
		 * equation sees no source there. `AlignPlasma`'s idea, for the copper.
		 *
		 * **WHAT IT BUYS IS A PURE CELL, NOT A BETTER SOLVE.** Under
		 * subtraction `psi_c` is evaluated analytically and the copper is
		 * vacuum to the remainder equation, so a cell the rectangle cuts costs
		 * nothing numerically; it costs the `.nc`'s element record a
		 * `conductor_boundary` cell, and a plasma boundary passing through such
		 * a cell a `mixed` one. Off by default, to keep the subtraction's
		 * point -- a mesh that need not resolve the conductors -- and its price
		 * in elements is measured (MEASUREMENTS.md).
		 *
		 * Refused under `Model = "meshed"`, whose `--coil` already fragments
		 * every rectangle in with its attribute.
		 */
		bool alignConductors = false;
	};

	/// The element attribute `tools/mesh/halfdisc.py` writes the interior of a
	/// `--limiter` circle as. Named here because `[boundary.limiter]
	/// SurfaceAttribute` is checked against it, and a bare 20 in a comparison
	/// says nothing about where it came from.
	inline constexpr int generatedLimiterAttribute = 20;

	// [mesh]
	//
	// Following HDG-GradShafranov-Adaptive.pdf section 2.1, the computational
	// domain is cut out of a uniform, shape-regular background triangulation of
	// a box containing the plasma region. The box is deliberately NOT fitted to
	// the plasma boundary, so these bounds should enclose it with a margin.
	struct MeshConfig
	{
		// Background box [RMin,RMax] x [ZMin,ZMax], in metres. RMin >= 0: the
		// Grad-Shafranov operator carries a 1/R, so a box reaching R = 0
		// contains the coordinate singularity. That is allowed, but is rarely
		// what is wanted.
		double minRadius = 0.0;
		double maxRadius = 0.0;
		double zMin = 0.0;
		double zMax = 0.0;

		// NR, NZ: cells across the box in each direction before refinement
		// (dimensionless counts, >= 1). Each cell is split into triangles, so
		// the initial mesh diameter is the cell diagonal,
		// h = sqrt( ((RMax-RMin)/NR)^2 + ((ZMax-ZMin)/NZ)^2 ).
		int nR = 1;
		int nZ = 1;

		// RefinementLevels: levels of uniform refinement applied to the
		// background mesh (dimensionless count, >= 0). Each level halves h.
		int refinementLevels = 0;

		// File: an optional alternative to the box -- a mesh in any format MFEM
		// reads. Empty (the usual case) means "generate the box above". When it
		// is set the box bounds are not required and NR/NZ are ignored;
		// RefinementLevels still applies.
		std::string file;

		bool fromFile() const { return !file.empty(); };

		/// `[mesh.generate]` -- how to MAKE the file named above, when the file
		/// is this configuration's own build product. See MeshGeneratorConfig.
		MeshGeneratorConfig generate;
	};

	// [discretisation] TauScaling. Mirrors
	// meq::GradShafranovSolver::TauScaling, which this MFEM-free header cannot
	// name.
	enum class TauScalingType
	{
		// "constant": tau( x ) = Tau. The default, except beside a box support.
		Constant,
		// "diffusion": tau( x ) = Tau/max( R, TauFloorRadius ), Tau read as
		// tau0. A [source] SupportShape = "box" run's default.
		Diffusion
	};

	// [discretisation] LabelReading. Mirrors
	// meq::GradShafranovSolver::LabelReading, which this MFEM-free header
	// cannot name.
	enum class LabelReadingType
	{
		// "potential": each label at a point is psi_h there. The default.
		Potential,
		// "post-processed": each label at a point is psi* there, by the
		// solver's defect-correction passes.
		PostProcessed
	};

	/**
	 * THE MIRROR'S STABILISATION: tau = tau0/max( R, floorRadius ), what a
	 * `[source] SupportShape = "box"` run gets when `[discretisation]` does not
	 * say, and THE ONE PLACE ITS TWO NUMBERS ARE WRITTEN. Config.cpp reads them
	 * for the driver and tests/convergence/MirrorMachine.hpp for the mirror
	 * fixtures, so a library solve and a driver run of the same mirror cannot
	 * drift apart -- RotatingMirrorDriver compares the two dof for dof.
	 *
	 * WHY A MIRROR AND NOT A TOKAMAK. A mirror's plasma sits at R ~ 0.1 to
	 * 0.35 m, where nu = 1/R is 3 to 10 and a constant tau = 1 is weakest
	 * against the operator: one element's local HDG block goes singular there
	 * and the discrete problem folds (meq::DiffusionScaledStabilization). Swept
	 * over tau0 in { 1, 2, 3, 5, 10 } m^-1 and R_f in { 0.05, 0.1, 0.2 } m on
	 * every mirror suite, tau0 = 3 is the smallest that reaches the posed
	 * problem's own fold on the coarsest mesh to about 1%, and 0.1 m is between
	 * its neighbours in every column (MEASUREMENTS.md M-293). A tokamak
	 * keeps constant tau = 1: its fixtures and bounds were measured there.
	 */
	struct MirrorStabilisation
	{
		/// tau0, in m^-1.
		static constexpr double tau0 = 3.0;
		/// R_f, in m.
		static constexpr double floorRadius = 0.1;
	};

	// [discretisation]
	struct DiscretisationConfig
	{
		// PolynomialDegree: the degree k of the HDG spaces (dimensionless,
		// >= 0). Both papers report results for k = 1 ... 5.
		int polynomialDegree = 1;

		// Tau: the HDG stabilisation, > 0. Under TauScaling = "constant" it is
		// tau itself, in m^-2 -- the face term < tau( psi - psihat ), w > has
		// the units of q.n with q = grad psi/R -- and under "diffusion" it is
		// tau0 in tau = tau0/max( R, R_f ), in m^-1. Both papers take
		// tau = 1 and note that optimal convergence needs only tau = O(1), so
		// 1.0 is the default and there is rarely a reason to change it. (The
		// code this replaces used 5.0, with no justification recorded.)
		//
		// BESIDE A BOX SUPPORT -- [source] SupportShape = "box", a mirror --
		// THE DEFAULT IS MirrorStabilisation: TauScaling "diffusion", Tau
		// MirrorStabilisation::tau0 and TauFloorRadius
		// MirrorStabilisation::floorRadius, each unless the file gives it.
		// There Tau WITHOUT TauScaling is refused: it would be tau0 in m^-1 by
		// the box's default and a constant tau in m^-2 by every other run's,
		// and a file that means the second would get a stabilisation 1/R
		// times what it asked for. "diffusion" without Tau takes the mirror's
		// tau0, and "constant" without Tau the constant 1.0.
		double tau = 1.0;

		// TauScaling: "constant" (the default) or "diffusion" (the default
		// beside a box support). See meq::DiffusionScaledStabilization.
		TauScalingType tauScaling = TauScalingType::Constant;

		// TauFloorRadius: R_f in tau = tau0/max( R, R_f ), in m, > 0, and only
		// under a diffusion-scaled tau -- TauScaling = "diffusion", or a box
		// support's default -- and refused, not ignored, under a constant
		// one. The default is MirrorStabilisation::floorRadius on every path,
		// the one value measured to choose it (MEASUREMENTS.md M-292,
		// M-293); meq::DiffusionScaledStabilization::defaultFloorRadius
		// is the same number, which this MFEM-free header cannot name and
		// SolverContract holds equal.
		double tauFloorRadius = MirrorStabilisation::floorRadius;

		// TauFollowsReaction: theta in GradShafranovSolver::
		// setTauFollowsReaction(), > 0, as the file gives it, or 0 where the
		// key is absent. What a run takes is the driver's to resolve
		// (meq::Run): absent, the host's default is the following tau at
		// defaultTauFollowsReaction unless the file fixes tau (tauGiven), the
		// run is under --device, the source is Solov'ev or the run is
		// q-driven.
		double tauFollowsReaction = 0.0;

		// Whether the file fixes tau: Tau, TauScaling or TauFloorRadius
		// given. A fixed tau is the user's, and the host's following-tau
		// default does not override it.
		bool tauGiven = false;

		/*
		 * THE HOST'S DEFAULT MARGIN, theta = 10: AN EMPIRICAL MARGIN, THE
		 * USER'S DOCUMENTED EXCEPTION TO DERIVED DEFAULTS. The following tau
		 * gives lambda_K = ( k + 1 ) int_dK tau ds/|K| >= theta cbar_dK, cbar_dK
		 * the mean reaction over the element's faces, so c_K/lambda_K <=
		 * ( c_K/cbar_dK )/theta: below the fold by construction wherever theta
		 * exceeds how far c peaks inside an element above its faces, which no
		 * constant bounds. What solves is set by the fold instead: GF1's L0
		 * k = 2 needs 6 < theta <= 8, the three-species mirror theta > 2, and
		 * theta = 10 solves all eleven GF1 rungs from the vacuum
		 * (MEASUREMENTS.md M-348, M-349).
		 */
		static constexpr double defaultTauFollowsReaction = 10.0;

		// CutRule: the exact cut rule at the plasma edge (meq::CutPlasmaEdge),
		// or the fixed rule with the pointwise gate. Resolved at parse: true
		// beside a box support unless the key says false, and false
		// elsewhere, where true is refused until EDGE-NEWTON-PLAN.md CE-5. A
		// discretisation choice, not a solver knob (CLAUDE_DRIVER.md, *The two
		// performance keys*). Under a Device it is meq::DeviceCutRoute's for an
		// mhd source; refused there for a source with no device form and beside
		// a target q (Run.cpp).
		bool cutRule = false;
		/// Whether the file wrote `CutRule`: where [source.extension] acts
		/// the run takes the fixed rule in place of the box's default and
		/// refuses a CutRule = true the file wrote.
		bool cutRuleGiven = false;

		// LabelReading: where a label at a point is read from --
		// GradShafranovSolver::setLabelReading(). "potential", the default,
		// is psi_h at the point, k+1 with a constant that moves with where the
		// point falls in its element; "post-processed" is psi* there, k+2, by
		// defect-correction passes (2 to 5 on MEASUREMENTS.md M-623's
		// ladders, 6 on limited-tokamak). The labels at a point are the located axis
		// (a zero of q_h), [source.axis], [boundary.electrode] and
		// [boundary.limiter] R, Z; psi_bnd at an X-point or at a limiter
		// surface is not at a prescribed point and is read as before. A
		// discretisation choice, not a solver knob: it moves psi_ax, and
		// psi with it through every profile written in Psi, by the label's
		// own error. Refused without Normalised = true, where no label is an
		// unknown, and under --device (Run.cpp).
		LabelReadingType labelReading = LabelReadingType::Potential;
		// ContentMomentOrder: route A's content moments' base rule order
		// (GradShafranovSolver::momentPoints()), absent for derived from
		// [accuracy] Target (meq::contentMomentOrderFor(): 8 at 5e-7, 6
		// looser, more below); meq.manta gives 6 unless configured. A
		// discretisation choice: it moves the moments by the rule's error.
		std::optional< int > contentMomentOrder;
		// ContentMomentInterfaceOrder: the order m of the interface element
		// placing each knot in the moments' cut parts, 1 (the chord) to 16;
		// absent for derived (meq::contentMomentInterfaceOrderFor(): 2 at
		// and above 5e-7, more below).
		std::optional< int > contentMomentInterfaceOrder;
		// ContentMomentForm: how an element is cut until each part holds one
		// of the fit's knots -- "strips" between the knots, the default, or
		// "quadtree", four ways at a time (GradShafranovSolver::MomentRule).
		bool contentMomentQuadtree = false;

		// [discretisation.cut]: the exact cut rule's parameters, meq::
		// CutPlasmaEdge's (EDGE-NEWTON-PLAN.md section 4.5), each absent for
		// derived. The driver hands them to GradShafranovSolver::
		// setCutPlasmaEdge() beside CutRule, which says whether the rule is
		// on: they move the answer only where it is.
		//   InterfaceOrder     m, >= 1; derived from InterfaceTolerance and k:
		//                      1 at k = 1, and above it the order that
		//                      reaches the tolerance, from k up to 2k + the
		//                      source rule's extra order, which it is where
		//                      the tolerance is the precision's floor (single)
		//   VolumeDegree       the volume rules' exactness degree, >= 0;
		//                      derived 2k + the source rule's extra order,
		//                      and below the default target two more a
		//                      decade on the nearly affine pieces
		//   MaximumDepth       the subdivision depth, >= 0; derived from the
		//                      precision, 24 in double and 9 in single
		//   InterfaceTolerance R5's, in reference length, > 0 (inf is R5
		//                      off); derived from [accuracy] Target,
		//                      Target/( 20 sqrt( 2 ) ), no lower than
		//                      max( 1e-12, 64 epsilon ); with InterfaceOrder
		//                      given and this not, what that order reaches
		//   OrderLadder        true: each cut element takes the lowest order
		//                      from k up that meets InterfaceTolerance
		//                      unrefined, the derived order where none
		//                      does; false, and absent: the derived order
		//                      everywhere, since the ladder makes the
		//                      residual jump where a rung changes.
		//                      A given InterfaceOrder fixes the order, and
		//                      so does R5 at the precision's floor (single;
		//                      a target below ~2.8e-11 in double).
		// (CutRule.hpp, MEASUREMENTS.md M-599, M-600.)
		std::optional< int > cutInterfaceOrder;
		std::optional< bool > cutOrderLadder;
		std::optional< int > cutVolumeDegree;
		std::optional< int > cutMaximumDepth;
		std::optional< double > cutInterfaceTolerance;
	};

	// [source] -- which right-hand side F( R, z, psi ), and its parameters.
	enum class SourceType
	{
		Soloviev,      // "soloviev"
		MHD,           // "mhd"
		Manufactured,  // "manufactured"
		Rotating       // "rotating"
	};

	// F( R, z, psi ) = -( (1 - A) R^2 + A ), independent of psi and hence
	// linear. See HDG-GradShafranov.pdf eq (10), the NSTX case of
	// HDG-GradShafranov-Adaptive.pdf section 4.1, and Cerfon & Freidberg,
	// Phys. Plasmas 17, 032502 (2010) for the geometry.
	struct SolovievParameters
	{
		// A: dimensionless, and with the flux normalised so that A + C = 1 it
		// is the only free parameter; it fixes the plasma pressure against the
		// magnetic pressure. The NSTX benchmark uses A = -0.52.
		double a = 0.0;
	};

	// Static MHD equilibrium: F is built from the two tabulated flux functions
	//
	//     F( R, z, psi ) = mu0 R^2 p'(psi) + (g g')(psi)
	//
	// (meq::MHDSource, which documents the conventions the tables must follow).
	// Both files are read by meq::SplineProfile, which documents the format:
	// one knot per line, `psi f(psi) f'(psi)`, '#' comments. Relative paths are
	// taken as given, i.e. resolved against the working directory of the run,
	// not against the directory holding the configuration file.
	struct MHDParameters
	{
		// PPrimeFile: path to the tabulated dp/dpsi  [Pa / (Wb per radian)]
		std::string pPrimeFile;
		// SafetyFactorFile: path to a tabulated TARGET q( Psi ), which makes
		// gg' an OUTPUT of the run rather than an input and puts an outer
		// Newton around the whole solve. ROADMAP.md item 10.
		//
		// IT IS AN ALTERNATIVE TO GGPrimeFile AND NAMING BOTH IS REFUSED.
		// The two say opposite things about the same quantity -- one prescribes
		// the toroidal field, the other asks for whatever field delivers a
		// given q -- so a precedence rule would decide which physics a run did
		// on the strength of key order, and both spellings converge.
		//
		// THE TABLE IS IN THE SOURCE'S Psi, one on the axis, like every other
		// profile table in examples/. meq::SafetyFactorSystem owns the
		// reflection to the family's Psi_N; see SafetyFactor.hpp section 2 on
		// why getting it backwards converges to a reversed shear rather than
		// failing.
		std::string safetyFactorFile;

		// ToroidalKnotCount: the knots g^2 is carried at (the q-driven mode,
		// SafetyFactorFile), 0 deriving it from the mesh and the polynomial
		// degree (meq::toroidalKnotCount(), clamped to [ 6, 128 ]); given, at
		// least 6, it is used as it stands, so a run can raise it past the
		// clamp.
		int toroidalKnotCount = 0;

		// ToroidalFieldGuess: g = R B_phi to start from, as a constant, so the
		// loop opens at gg' = 0. Required with SafetyFactorFile beside
		// PlasmaCurrent or ToroidalFlux, and has no default: q determines g
		// through the geometry, but only once there IS a geometry, and a
		// machine's vacuum R0 B0 is the number a user has. REFUSED beside
		// R0B0, which is then where the loop opens.
		double toroidalFieldGuess = 0.0;

		// THE SCALE PIN. Equilibria sharing p( Psi_N ) and q( Psi_N ) form a
		// one-parameter family, so a q-driven run names EXACTLY ONE of R0B0,
		// ToroidalFlux and PlasmaCurrent to select its member; none, or two,
		// is refused (meq::SafetyFactorSystem, MEASUREMENTS.md M-355).
		//
		// R0B0: g = R B_phi on the boundary [T m], the vacuum field the TF
		// coils set, positive; g^2 continued to the boundary is its square. Zero when
		// absent. Read only beside SafetyFactorFile.
		double edgeToroidalField = 0.0;
		// ToroidalFlux: the toroidal flux inside the boundary, Phi_edge [Wb],
		// signed as q is -- VMEC's PHIEDGE. The DELIVERED flux, int g/R dA
		// over the solved equilibrium's plasma with its own g, is what is
		// held to it (MEASUREMENTS.md M-362). Zero when absent. Read only
		// beside SafetyFactorFile.
		double toroidalFlux = 0.0;

		// GGPrimeFile: path to the tabulated g dg/dpsi
		//                                     [T^2 m^2 / (Wb per radian)]
		std::string ggPrimeFile;
		// PPrimeScale, GGPrimeScale: constants multiplying the tables as read.
		// A table arrives in whatever units its author wrote it in, and that is
		// frequently not MEQ's; editing the file would make the file a function
		// of which code reads it. See meq::ScaledProfile.
		double pPrimeScale = 1.0;
		double ggPrimeScale = 1.0;
		// Mu0: the vacuum permeability multiplying the R^2 p' term [H/m]. The
		// SI value by default; set it to 1 for a problem posed in normalised
		// units.
		double mu0 = 4.0e-7*3.14159265358979323846;
		// Normalised: whether the two tables are functions of NORMALISED flux,
		// Psi = psi/psi_ax, rather than of psi itself. That makes psi_ax a
		// functional of the solution and therefore an UNKNOWN of the non-linear
		// system, which the solver closes by a bordered Newton -- see
		// meq::NormalisedSource and CLAUDE_HDGGS.md, "Newton, and the obligation it
		// creates". False by default, because it changes what the tables mean.
		bool normalised = false;
		// PsiAxis: the starting value of psi_ax [Wb per radian]. REQUIRED when
		// Normalised is true and refused otherwise. It is a guess in the Newton
		// sense and not a scale factor: the iteration has to start inside a
		// basin, and at a fixed psi_ax the equation generally has a second,
		// non-physical solution the iteration can reach instead. REFUSED beside
		// SupportShape = "box", where the inner label psi_inner starts at the
		// starting state's flux at [boundary.electrode]; see psiAxisGuess().
		double psiAxis = 0.0;
		// ConfineToPlasma: whether F and dF/dpsi are ZERO wherever the
		// normalised flux is non-positive, so that the plasma's SUPPORT moves
		// with the solution instead of being the whole domain. That is what a
		// free-boundary run needs and what a fixed-boundary run must not have:
		// there the domain IS the plasma, Psi > 0 throughout by construction,
		// and switching this on would only put a branch in the inner loop.
		//
		// REQUIRES Normalised = true, because the test is on Psi and psi_bnd
		// and psi_ax are what define it. Refused otherwise rather than ignored.
		//
		// AND IT REQUIRES A PROFILE THAT VANISHES AT THE EDGE, p'( 0 ) = 0.
		// With p'( 0 ) != 0 the source JUMPS across the plasma boundary, the
		// assembled residual is discontinuous in the unknowns, and there is no
		// Jacobian to iterate with -- measured, Newton fails at every degree
		// and every mesh, from the exact solution, and under PicardThenNewton.
		// Nothing here can check that, the profile being a table; see
		// meq::NormalisedSource::setPlasmaSupport.
		bool confineToPlasma = false;

		// [source] PlasmaCurrent, in AMPERES and signed. Non-zero makes the
		// profile SCALE an unknown of the bordered Newton and prescribes the
		// current instead: the profiles then give the current's SHAPE and this
		// gives its SIZE. Zero, the default, fixes the amplitude as before.
		//
		// AMPERES HERE AND mu0 I_p AT THE LIBRARY, WHICH IS A DELIBERATE
		// DIFFERENCE. meq::GradShafranovSolver::setPlasmaCurrent takes mu0 I_p
		// because everything in the solver already speaks in it -- Ampere's law
		// reads the flux integral as -mu0 I_p and the constraint is assembled as
		// int F/R, which IS mu0 I_p -- and taking amperes THERE would mean the
		// solver knowing a mu0, which could disagree with the source's own and
		// scale two terms of one equation differently. The CONFIGURATION layer
		// has no such problem: the file names exactly one mu0, under [source],
		// and the driver multiplies by it. That is the same rule [[coils]]
		// already follows for its Current, and it is why there is no Mu0 key
		// anywhere but [source].
		double plasmaCurrent = 0.0;
	};

	// The nonlinear manufactured solution of HDG-GradShafranov.pdf Example 5,
	//
	//     psi = sin( Kr ( R + R0 ) ) cos( Kz z ),
	//
	// with F chosen so that psi solves the equation. Its Dirichlet data is not
	// zero, so a run using this source normally sets [boundary] Type = "exact".
	struct ManufacturedParameters
	{
		// R0: the radial offset R_0 in the expression above, in metres. NOT the
		// major radius. Example 5 uses R_0 = -0.5.
		double radius0 = 0.0;
		// Kr: radial wavenumber, in radians per metre. Example 5: 1.15 pi.
		double kr = 0.0;
		// Kz: vertical wavenumber, in radians per metre. Example 5: 1.15.
		double kz = 0.0;
	};

	// One species of a rotating plasma. Each profile is given EITHER as a
	// constant, in the scalar key, OR as a path to a table in the *File key --
	// exactly one of the two. Two keys rather than one that changes meaning by
	// node type, for the reason recorded at the top of Config.cpp: TOML
	// distinguishes 1 from 1.0 and a type-dispatched key would inherit that trap.
	struct SpeciesParameters
	{
		// Name: what this species is called in the output file's variable names.
		// Defaults to "species<i>" if omitted.
		std::string name;
		// Mass: particle mass [kg]. Must be positive.
		double mass = 0.0;
		// Charge: Z_s, signed and DIMENSIONLESS -- +1 for a proton, -1 for an
		// electron, +6 for fully stripped carbon. Not a charge in coulombs.
		double charge = 0.0;
		// Temperature / TemperatureFile: T_s [JOULES, not eV and not keV].
		// TemperatureScale multiplies whichever was given -- so a table in keV
		// becomes Joules with TemperatureScale = 1.602176634e-16 rather than by
		// rewriting the file.
		double temperature = 0.0;
		std::string temperatureFile;
		double temperatureScale = 1.0;
		// Density / DensityFile: n_s0 [m^-3], the density of this species ON
		// THE CURVE R = ReferenceRadius -- or, under Gauge = "midplane", where
		// each flux surface crosses z = 0. Both are absent when Neutralising,
		// and so is DensityScale.
		double density = 0.0;
		std::string densityFile;
		double densityScale = 1.0;
		// Neutralising: whether this species' density is DERIVED from the
		// others by charge neutrality rather than given. Exactly one species
		// must set it. Fixing the gauge removes exactly one function's worth of
		// freedom from the densities, so for n species there are n - 1
		// independent ones; this is where that missing one comes from, and
		// asking for n profiles that happen to balance invites n that do not.
		bool neutralising = false;
	};

	// `[source] Gauge` -- WHERE phi_0 IS PINNED ON EACH FLUX SURFACE. The
	// configuration's spelling of meq::RotatingSource::Gauge, which this layer
	// does not name for the reason PlasmaSupportShapeType gives; SourceFactory
	// maps one onto the other in one switch with no default.
	enum class RotatingGaugeType
	{
		FixedRadius,    // "fixed-radius": phi_0( ReferenceRadius ) = 0, off a box
		Midplane,       // "midplane": phi_0 = 0 where each surface crosses z = 0, a box's default
		VacuumMidplane  // "vacuum-midplane": where the VACUUM's surface crosses it
	};

	// A plasma in sonic toroidal rotation: refs/RotatingGK.pdf eq (136), closed
	// by its (96) for the poloidal density variation and (97) for the
	// electrostatic potential phi_0 that holds quasineutrality against it. The
	// density is NOT a flux function -- centrifugal force sweeps heavy species
	// outboard -- which is the whole content of this source. See
	// meq::RotatingSource, and docs/rotation.rst for the derivation.
	struct RotatingParameters
	{
		// The species, [[source.species]]. Between two and meq::maxSpecies, of
		// both charge signs, exactly one of them Neutralising.
		std::vector<SpeciesParameters> species;
		// Omega / OmegaFile: the rigid rotation frequency omega(psi) [rad/s].
		// BOTH ABSENT MEANS NO ROTATION, and the source then reduces to the
		// static equation meq::MHDSource solves.
		double omega = 0.0;
		std::string omegaFile;
		double omegaScale = 1.0;
		bool omegaGiven = false;
		// GGPrime / GGPrimeFile: the single product g dg/dpsi
		//                                      [T^2 m^2 / (Wb per radian)],
		// exactly as the "mhd" source takes it.
		double ggPrime = 0.0;
		std::string ggPrimeFile;
		double ggPrimeScale = 1.0;
		// ReferenceRadius: R_ref [m]. THE GAUGE. phi_0 vanishes on this curve,
		// which is what makes each Density the physical density there, and it
		// is a CONSTANT -- the geometric axis -- not the magnetic axis and not
		// a flux-surface average. Two sets of densities differing by the gauge
		// describe the same plasma, so a comparison against another code has to
		// agree on this first. Zero, and refused if given, under the two
		// midplane gauges, which have no constant radius.
		double referenceRadius = 1.0;
		// Gauge: "fixed-radius", "midplane" or "vacuum-midplane",
		// docs/rotation.rst, The gauge. The default is "midplane" beside
		// SupportShape = "box" with no ReferenceRadius, "fixed-radius"
		// otherwise: a fixed R_ref need not cut every flux surface of a
		// mirror (MANTA-EQUILIBRIUM-PLAN.md, DM3). The midplane gauge makes each Density the
		// physical density where its flux surface crosses z = 0, which keeps a
		// high-Mach, multi-species mirror's densities within a double; it needs psi
		// monotone along z = 0, so it is accepted only on a mirror --
		// Normalised, SupportShape = "box" -- and refused on a tokamak, whose
		// midplane crosses every surface twice. "vacuum-midplane" pins phi_0
		// on a FIXED curve instead, the vacuum's crossing R_0vac( Psi ), so each
		// Density is the density there and Newton keeps an exact Jacobian; it
		// reads the vacuum as the subtracted conductors' field and is refused
		// without [conductors] subtracting.
		RotatingGaugeType gauge = RotatingGaugeType::FixedRadius;
		// Mu0, Normalised, PsiAxis, ConfineToPlasma: as MHDParameters, and
		// meaning the same.
		double mu0 = 4.0e-7*3.14159265358979323846;
		bool normalised = false;
		double psiAxis = 0.0;
		bool confineToPlasma = false;
		double plasmaCurrent = 0.0;
	};

	using SourceParameters = std::variant< SolovievParameters, MHDParameters,
	                                       ManufacturedParameters, RotatingParameters >;

	/**
	 * `[source] SupportShape` -- WHAT `ConfineToPlasma` CONFINES THE SOURCE TO.
	 *
	 * The configuration's spelling of meq::PlasmaSupportShape, which this layer
	 * cannot name because it is MFEM-free and that enumeration lives with the
	 * source. The driver maps one onto the other in ONE switch with no default;
	 * a third value has to be added there by hand, since `-Wswitch` has been
	 * measured not to fire on such a switch (CLAUDE_DRIVER.md).
	 */
	enum class PlasmaSupportShapeType
	{
		OneSided,  // "one-sided": Psi > 0, a tokamak's, and the default
		Box        // "box": 0 < Psi <= 1 and |z| <= AxialEdge, a mirror's
	};

	/**
	 * THE INNER LABEL AT A PRESCRIBED POINT, and not at a located magnetic
	 * axis. Two keys fill it, one per kind of machine.
	 *
	 * meq::GradShafranovSolver::setAxisFluxPoint: `psi_ax = psi_h( R, Z )` is a
	 * border row, the twin of `[boundary.limiter] R, Z` for `psi_bnd`.
	 *
	 * **`[boundary.electrode]` -- A MIRROR'S, `psi_inner`.** A mirror has no
	 * magnetic axis: its plasma is an annulus between two prescribed flux
	 * surfaces, and the inner one is set by where the limiting electrode is.
	 * Required beside `SupportShape = "box"` and refused without it. Under
	 * `[boundary]` because it is the machine, and its starting value is not a
	 * key: the driver reads it off the starting state at the point, as it does
	 * `psi_bnd` at `[boundary.limiter]`, so `[source] PsiAxis` is refused.
	 *
	 * **`[source.axis]` -- A TOKAMAK'S AXIS PINNED WHERE IT IS KNOWN**, MR-2's
	 * use, with `PsiAxis` its starting value. Refused beside the box.
	 *
	 * A statement of the PROBLEM -- where the label is read -- and not of the
	 * iteration, so neither is a solver knob. Refused without
	 * `Normalised = true`, where `psi_ax` is not an unknown.
	 */
	struct AxisPointConfig
	{
		/// Whether the file named one. False leaves the axis to
		/// AxisConstraint::LocatedAxis, the default.
		bool given = false;

		/// The point, in metres. `R` strictly positive: `psi( 0, z ) = 0` by
		/// construction, so a label on the axis would be the constant zero.
		double radius = 0.0;
		double z = 0.0;
	};

	/// `[source.anisotropy] Type`.
	enum class AnisotropyType
	{
		Prescribed,   ///< "prescribed": Delta( Psi, z ) given
		Closure       ///< "closure": one species' pressures from a kinetic code
	};

	/**
	 * `[source.anisotropy]` -- A PRESSURE ANISOTROPY
	 * Delta = mu0 sum_s ( p_par,s - p_perp,s )/B^2 in the operator,
	 * -div_bar( ( 1 - Delta )/R grad_bar psi ) = F/R (ANISOTROPY-PLAN.md, AN-6f;
	 * docs/rotation.rst, *A pressure anisotropy*).
	 *
	 * `Type = "prescribed"`: Delta( Psi, z ) =
	 * Amplitude f( Psi ) h( z ), f read from `FluxShapeFile` as (Psi, f,
	 * df/dPsi) in MEQ's normalised flux, 1 at the inner label, and h from
	 * `AxialShapeFile` as (z, h, dh/dz), z in metres, both in the format of
	 * every profile table, each zero outside the open interval between its
	 * first and last knot (meq::SeparableAnisotropy). `Amplitude` defaults to 1.
	 *
	 * A box mirror's only, on a normalised source with SupportShape = "box".
	 * `DpParDpsin` and `FastFraction`, geq's [physics.anisotropy] dp_par_dpsin
	 * and fast_fraction, are read and refused unless zero: a prescribed Delta
	 * is the operator's alone, and a species' own source term is the closure's.
	 *
	 * `Type = "closure"` (AN-6e): `Species`' pressures as a kinetic code
	 * tabulated them in ( Psi, |z| ), each a meq::ClosureTable's file.
	 * `PressureFile` is mu0 ( p_par - p_perp ) in T^2, so that Delta reads the
	 * solve's own B (meq::TabulatedFieldAnisotropy); `BracketFile` is
	 * dp_par/dPsi at fixed ( E, mu ), Pa per unit Psi, in the potential's gauge
	 * where `PinnedSpecies`' flux density is its density on the source's Gauge
	 * curve (meq::SpeciesClosure). `Fraction` of the species, 1 by default,
	 * takes the tables' pressures and the rest stays Maxwellian.
	 * `ParallelPressureFile`, p_par in Pa, is read by the outputs alone. A
	 * rotating source's only.
	 *
	 * Absent (`given` false) is the isotropic operator, exactly as without it.
	 */
	struct AnisotropyConfig
	{
		bool given = false;
		AnisotropyType type = AnisotropyType::Prescribed;
		double amplitude = 1.0;
		std::string fluxShapeFile;
		std::string axialShapeFile;
		/// The closure's two species, by their place in [[source.species]].
		std::size_t species = 0;
		std::size_t pinnedSpecies = 0;
		double fraction = 1.0;
		std::string pressureFile;
		std::string bracketFile;
		std::string parallelPressureFile;

		bool isClosure() const
		{
			return given && type == AnisotropyType::Closure;
		}
	};

	/**
	 * `[source.extension]`, SMOOTH-LABEL-EXTENSION-PLAN.md: a box mirror's
	 * profiles continued past its labels to zero through the blend C, F
	 * continuous across each label. Off by default: `Type = "none"` (the
	 * default) or `"smooth"`; the rest are meq::LabelExtensionOptions's,
	 * each a model parameter. A rotating box only, on the fixed rule where
	 * it acts (`[discretisation] CutRule = false`), from files or tables
	 * handed in, not under route A's contents (SL-3) nor under a Device.
	 */
	struct LabelExtensionConfig
	{
		bool smooth = false;
		int zeroOrder = 4;
		int labelOrder = 1;
		double blend = 0.5;
		/// `Width`: the backstop's width at the outer label, in Psi.
		double width = 0.1;
		/// `InnerWidthFraction`, f: the backstop's width at the inner label
		/// is f ( Psi_ax,vac - 1 ), the room the vacuum's field leaves between
		/// the inner label and the axis's Psi (psi = 0 on R = 0), read off the
		/// [[coils]]' field at the two label points before the solve
		/// (meq::innerExtensionRoom()). In ( 0, 1 ).
		double innerWidthFraction = 1.0/3.0;
		/// f times that room, set by the driver before the source is built
		/// (meq::Run); absent, the inner label takes `Width` as the outer.
		std::optional< double > innerWidth;
		/// `QuadratureExtraOrder`: where the extension acts the source rule
		/// is the fixed rule (the exact cut rule cuts at the labels, and F is
		/// continuous there with its kinks at the zeros), of order 2k plus
		/// this. The solver's own 4 by default: the rule's share of the field
		/// falls with h and not steadily with this order, and no order to 25
		/// meets [accuracy] Target on gf1-jump (MEASUREMENTS.md M-680). Non-negative;
		/// MFEM's triangle rules are exact and positive to order 25 only,
		/// so 2k plus it is held to 25 (Run).
		int quadratureExtraOrder = 4;
		/// `MinimumWidth`, w_min: OPT-IN, NO DEFAULT. Absent, a falling
		/// profile's ramp is its slope's, today's. Given, a density falling
		/// past a label more steeply than v/w_min relaxes its slope towards
		/// about -v/w_min over its own slope's width
		/// (SMOOTH-LABEL-EXTENSION-PLAN.md section 2, The minimum ramp
		/// width). Positive and finite; LabelOrder 1 only.
		std::optional< double > minimumWidth;
		double temperatureFloor = 0.5;
		/// `JumpThreshold`: F jumps at a label, and the extension acts there,
		/// where max |F|/R on the label's line exceeds this times its peak; a
		/// profile is flat at a label below this times its largest |value|,
		/// and a density zero there below this times its peak. Derived from
		/// [accuracy] Target, which it equals, unless given.
		std::optional< double > jumpThreshold;
		/// The two label points' radii, [boundary.limiter] R (Psi = 0) and
		/// [boundary.electrode] R (Psi = 1): the straight curve between them
		/// is where the factory reads F's jump at each label before the solve.
		double outerRadius = 0.0;
		double innerRadius = 0.0;
	};

	struct SourceConfig
	{
		SourceType type = SourceType::Soloviev;
		SourceParameters parameters = SolovievParameters{};

		/// `[source.axis]`, or a mirror's `[boundary.electrode]`. See
		/// AxisPointConfig. Beside `parameters` rather than inside one,
		/// because it means the same thing for both source types that have a
		/// normalisation.
		AxisPointConfig axisPoint;

		/**
		 * `[source] SupportShape` and `AxialEdge` -- THE SHAPE OF THE PLASMA
		 * SUPPORT, and with "box" a statement of the problem a mirror poses:
		 * the plasma is `0 < Psi <= 1` between its two labels, and stops at
		 * the throat `|z| = axialEdge`, a prescribed modelling cutoff.
		 *
		 * **A SHAPE OF THE CONFINEMENT, NOT A SECOND CONFINEMENT**, so "box"
		 * requires `ConfineToPlasma = true` explicitly and every consumer of
		 * confinesToPlasma() reads it unchanged. It also requires
		 * `[boundary.electrode] R, Z`, the inner label -- a box around a LOCATED
		 * axis would cut a ring off a tokamak's core, which
		 * meq::PlasmaSupportShape records -- and `[boundary.limiter] R, Z`, the
		 * outer label.
		 *
		 * `axialEdge` is zero unless the shape is Box.
		 */
		PlasmaSupportShapeType supportShape = PlasmaSupportShapeType::OneSided;
		double axialEdge = 0.0;

		/// `[source] MidplaneGaugeKnots`, a rotating box in the midplane gauge:
		/// the knots of the midplane crossing R_0( Psi ) the Newton carries as
		/// border unknowns (GradShafranovSolver::setMidplaneGaugeKnots()). Zero
		/// takes GradShafranovSolver::defaultMidplaneGaugeKnots, 32; given, at
		/// least 4.
		int midplaneGaugeKnots = 0;

		/// `[source] ThroatWarningRatio`, beside a box only, > 0: the
		/// threshold above which the throat's source ratio
		/// mu0 a |j_phi|/B on its faces is warned of (EDGE-NEWTON-PLAN.md
		/// section 1.9, the third assumption). Absent is the solver's default,
		/// GradShafranovSolver::ThroatSourceCheck::defaultWarningRatio, 0.1:
		/// the user's chosen modelling tolerance, not derived, to be tightened
		/// once real mirror runs exist.
		std::optional< double > throatWarningRatio;

		/// `[source.anisotropy]`; see AnisotropyConfig.
		AnisotropyConfig anisotropy;

		/// `[source.extension]`; see LabelExtensionConfig.
		LabelExtensionConfig labelExtension;

		/// Whether the support is a mirror's box. Every driver branch that is
		/// different on a mirror asks this rather than comparing the enum.
		bool supportIsBox() const
		{
			return supportShape == PlasmaSupportShapeType::Box;
		}

		/**
		 * `[source] ExcludeAttributes` -- MESH ELEMENT ATTRIBUTES THAT CAN NEVER
		 * BE PLASMA, WHATEVER THE FLUX SAYS THERE.
		 *
		 * **A STATEMENT ABOUT THE DEVICE AND NOT ABOUT THE SOLUTION**, which is
		 * why it lives beside `parameters` rather than inside one of them: it
		 * means the same thing for every source type that has a plasma support
		 * at all. `psi_bnd` confines the plasma -- `F` is zero wherever
		 * `Psi <= 0`, and setting `psi_bnd` IS the confinement -- and
		 * meq::PlasmaComponent separates the lobes of `{ Psi > 0 }` that a level
		 * set leaves connected. **Neither can know that a lobe is behind a
		 * wall.** That is the gap, and it is a real one only where several
		 * O-points sit across a saddle, since connectivity handles every case
		 * where the lobes are genuinely disjoint.
		 *
		 * AN ATTRIBUTE AND NOT A POLYGON: the support is re-decided on every
		 * residual evaluation and this answer cannot move, so the mesher says it
		 * once and the solve reads a lookup.
		 *
		 * Empty is the default and changes nothing. Refused unless
		 * `Normalised = true`, for ConfineToPlasma's reason.
		 */
		std::vector<int> excludeAttributes;

		// Typed access. Each throws ConfigError if the configured type is not
		// the matching one, so a factory that has already switched on type()
		// can use them without a second check.
		SolovievParameters const & getSoloviev() const;
		MHDParameters const & getMHD() const;
		ManufacturedParameters const & getManufactured() const;
		RotatingParameters const & getRotating() const;

		/// Whether the profiles are functions of normalised flux, so that
		/// psi_ax is an unknown and the solver must be handed the source
		/// through setSource( NormalisedSource &, double ) rather than through
		/// setSource( Source const & ). Exposed so that a driver can branch
		/// without duplicating the switch over type.
		bool isNormalised() const;

		/// The starting psi_ax, meaningful only when isNormalised(). Beside a
		/// box it is 1, the normalisation every normalised source is
		/// constructed at, and NOT a guess: the driver starts psi_inner at the
		/// starting state's flux at `[boundary.electrode]` before the first
		/// residual, through GradShafranovSolver::setAxisFluxInitial().
		double psiAxisGuess() const;

		/// Whether the source is confined to `{ Psi > 0 }`, so that the
		/// plasma's support moves with the solution. False for every source
		/// that is not normalised, since the test is on Psi.
		bool confinesToPlasma() const;

		/// `[source] PlasmaCurrent` in AMPERES, signed, or zero if the file did
		/// not prescribe one. Zero means the profile amplitude is fixed and the
		/// current is whatever it comes out as; non-zero makes the amplitude an
		/// unknown of the bordered Newton. See MHDParameters::plasmaCurrent for
		/// why this is amperes where the library's setPlasmaCurrent is `mu0 I_p`.
		double plasmaCurrent() const;

		/// The permeability this source multiplies its pressure term by.
		///
		/// **EXPOSED SO THE COILS CAN SHARE IT, AND THAT IS THE WHOLE REASON.**
		/// A coil's contribution is `mu0 R I/|Omega_c|` and the plasma's is
		/// `mu0 R^2 p' + g g'`; they are ADDED, so a run in normalised units
		/// that sets `[source] Mu0 = 1` and leaves the coils at the SI value
		/// would be summing two terms scaled a million-fold apart -- and it
		/// would converge, at full order, to a machine nobody described. There
		/// is deliberately no `Mu0` key on `[[coils]]` for that reason: two
		/// keys that must agree are a way of writing down a disagreement.
		///
		/// The benchmark sources (soloviev, manufactured) carry no mu0 of
		/// their own -- it is folded into their coefficients -- and answer with
		/// meq::vacuumPermeability, which is what SI coil currents want.
		double permeability() const;
	};

	// [boundary] -- the Dirichlet data psi_D on Gamma.
	enum class BoundaryDataType
	{
		Zero,   // "zero":  psi = 0, the fixed-boundary problem proper
		Exact   // "exact": psi = the source's known exact solution, for
		        //          convergence studies. Only a source that has one
		        //          (soloviev, manufactured) may ask for this.
	};

	// [boundary.shape] -- the curve Gamma, when it is not the mesh boundary.
	enum class ShapeType
	{
		None,     // "none":   Gamma is the mesh boundary; the fitted path
		Miller,   // "miller": the D-shape, in physical parameters
		Mxh       // "mxh":    the general Miller extended harmonic surface
	};

	// Parameters as written; meq::BoundaryShape is what validates them, since
	// star-shapedness is a property of the curve rather than of any one number.
	// Miller is converted to MXH on construction -- see BoundaryShape.hpp.
	/**
	 * ONE RECTANGULAR-CROSS-SECTION COIL CARRYING A UNIFORM CURRENT DENSITY.
	 *
	 * FB-6, and the coils are "ordinary" -- coil currents are data, and the
	 * source adds
	 * `F_coil = mu0 R I_k / |Omega_ck|` on each coil subdomain. This is the
	 * configuration half of that; `meq::Coil` is the library half and has been
	 * measured since FB-2.
	 *
	 * **THE CURRENT MAY BE GIVEN EITHER WAY AND EXACTLY ONE MUST BE.** `Current`
	 * is the TOTAL through the cross-section in amperes; `CurrentDensity` is the
	 * uniform `j_phi` in A/m^2, and the two are related by the area
	 * `4 * HalfWidth * HalfHeight`. Naming both is refused rather than resolved
	 * by precedence: an author who writes both has two numbers in mind and
	 * silently honouring one of them is how a coil set ends up carrying a
	 * current nobody chose. Naming neither is refused for the same reason.
	 *
	 * The parse resolves whichever was given to a total current, because that is
	 * what meq::Coil takes; `densityGiven` records which the author wrote, so a
	 * diagnostic can quote it back in the units it arrived in.
	 */
	struct CoilParameters
	{
		/// For diagnostics. Defaults to "coil<i>" if the file does not name it.
		std::string name;

		/// The centre, in metres.
		double centreR = 0.0;
		double centreZ = 0.0;

		/// Half-extents, in metres. Strictly positive, and
		/// `centreR - halfWidth` must be strictly positive too: a coil reaching
		/// the axis is refused, because the operator's 1/R is not integrable
		/// through R = 0. Same refusal meq::Coil and meq::BoundaryShape make.
		double halfWidth = 0.0;
		double halfHeight = 0.0;

		/// The TOTAL current through the cross-section, in amperes. Signed.
		/// Resolved at parse time from whichever of Current / CurrentDensity
		/// the file gave.
		double current = 0.0;

		/// True if the file wrote CurrentDensity rather than Current.
		bool densityGiven = false;

		/// `FilamentsR` / `FilamentsZ` -- this block's own stack, overriding
		/// `[conductors] FilamentSize`. Zero means the block named neither and
		/// takes the size's answer.
		///
		/// BOTH OR NEITHER, refused at parse rather than filled in: an author
		/// who writes one has a number in mind for that direction and none for
		/// the other, and inferring the missing one from the size would make a
		/// block's stack half explicit and half derived with nothing saying so.
		/// Same refusal `Current` beside `CurrentDensity` gets, and for the
		/// same reason.
		int filamentsR = 0;
		int filamentsZ = 0;

		/// Did this block name its own stack? Equivalent to both counts being
		/// positive, which the parse guarantees, and named so that a reader of
		/// the resolution below is not left inferring it.
		bool stackGiven() const noexcept
		{ return filamentsR > 0 && filamentsZ > 0; };

		/// `Free` -- the current is an UNKNOWN of an inverse solve and
		/// `current` is its starting value, exactly as `[boundary.xpoint]`'s
		/// position is. INVERSE-AND-RECONSTRUCTION-PLAN.md section 7.1. A coil
		/// in a circuit may not carry it: the circuit's current is the unknown.
		bool free = false;

		/// The `[[circuits]]` block this coil is wired into, or empty. A coil
		/// in a circuit names no current of its own; `current` is resolved
		/// from the circuit's as `multiplier * current`.
		std::string circuit;

		/// This coil's signed share of its circuit's current. Meaningful only
		/// where `circuit` is non-empty.
		double multiplier = 0.0;
	};

	/// One member of a `[[circuits]]` block: a `[[coils]]` block by name, and
	/// its signed multiplier on the circuit's current.
	struct CircuitMember
	{
		std::string coil;
		double multiplier = 0.0;
		/// Its position in CoilConfig::coils.
		std::size_t index = 0;
	};

	/**
	 * CONDUCTORS ON ONE SUPPLY. INVERSE-AND-RECONSTRUCTION-PLAN.md section 7.2.
	 *
	 * **A FLAT COIL LIST IS THE RIGHT INPUT FOR A FORWARD SOLVE AND THE WRONG
	 * ONE FOR AN INVERSE ONE**, and that is measured: freeing every conductor
	 * of a machine that is wired in circuits gives an inverse solve more
	 * freedom than the machine has, and on freegs4e's TCV it does not converge
	 * and on MAST it lands on another branch (MEASUREMENTS.md M-244). A
	 * circuit is ONE current with a fixed signed multiplier per conductor,
	 * which is how freegs4e's `Circuit` is built and how a real machine is
	 * wired; a negative multiplier is an anti-series pair.
	 *
	 * For a forward solve a circuit is a notation: every member's current is
	 * `multiplier * current`, resolved into CoilParameters::current at parse
	 * time, so nothing downstream of the configuration knows circuits exist.
	 * A coil in no circuit is its own one-member circuit and every file
	 * without `[[circuits]]` is unchanged.
	 */
	struct CircuitParameters
	{
		std::string name;
		/// The circuit's current, in amperes; the starting value when `free`.
		double current = 0.0;
		/// `Free` -- the circuit's current is an unknown of an inverse solve.
		bool free = false;
		std::vector< CircuitMember > members;
	};

	/// The coil set, as a sequence of `[[coils]]` blocks, and the circuits
	/// wiring them. Empty is legal and is what every fixed-boundary
	/// configuration has.
	struct CoilConfig
	{
		std::vector< CoilParameters > coils;
		std::vector< CircuitParameters > circuits;

		/// Does any coil or circuit carry `Free = true`? Every such current is
		/// an unknown of an inverse solve.
		bool anyFree() const noexcept
		{
			for ( CoilParameters const & coil : coils )
				if ( coil.free )
					return true;
			for ( CircuitParameters const & circuit : circuits )
				if ( circuit.free )
					return true;
			return false;
		};
	};

	/**
	 * `[conductors] Model` -- HOW the `[[coils]]` enter the equation. Three
	 * values, because there are three things MEQ can do with a conductor and
	 * not two, and the third one cannot be reached any other way.
	 *
	 * **THE DEFAULT IS THE ROUTE THAT HAS ALWAYS WORKED, AND THAT IS A
	 * REQUIREMENT RATHER THAN A CONVENIENCE.** It is a standing constraint on
	 * the split (CLAUDE_FB.md, *The meshed route is the split's instrument,
	 * and it stays first class*): the meshed finite coil never stops working,
	 * the split is an OPTION, and a file that
	 * does not ask for it must be bit-identical to one written before this key
	 * existed. A key whose default changed the answer would be the thing
	 * `CLAUDE.md` forbids outright.
	 *
	 * **AND IT IS A CHANGE OF REPRESENTATION, NOT OF EQUILIBRIUM, WHICH IS WHAT
	 * MAKES IT A LEGAL TOML KEY AT ALL.** `Globalisation` and
	 * `NonlinearOrdering` are withheld because they can report one of two
	 * discrete solutions 9.4 per cent apart; `Subtracted` solves the same
	 * continuous problem written differently and must agree with `Meshed` to
	 * the discretisation. `ConductorSubtraction.cpp`'s meshed-against-
	 * subtracted case is what holds that claim up, and it is the reason the
	 * split is exposed where those two are not.
	 */
	enum class ConductorModel
	{
		/// The rectangle carries a uniform current density and enters as a
		/// DOMAIN SOURCE on the mesh, through meq::CoilAugmentedSource. The
		/// mesh must resolve the conductor; `[mesh.generate] CoilSize` is what
		/// grades it. The default, and the only route that puts the
		/// conductor's own current inside the interior equation.
		Meshed,
		/// The same rectangle, integrated analytically by meq::coilPsi() and
		/// SUBTRACTED: MEQ solves for `psi_p = psi - psi_c` and the mesh need
		/// not carry the conductor at all.
		Subtracted,
		/// A POINT FILAMENT at each rectangle's centre carrying the same total
		/// current, subtracted the same way.
		///
		/// **THIS ONE HAS NO MESHED FORM AND THAT IS STRUCTURAL.** A point
		/// source has no finite-element representation as a current density and
		/// `psi` near it is logarithmic, so subtraction is the only way MEQ can
		/// carry a filament. It is also the cheaper field, one Carlson
		/// evaluation per point per conductor against a tensor quadrature per
		/// rectangle.
		///
		/// **AND IT IS A DIFFERENT MACHINE, MEASURED.** Against the rectangle
		/// on DIII-D's eighteen conductors a filament model is 6.081e-03
		/// globally and 4.143e-02 inside the conductors, against 6.731e-05 off
		/// them for the matched model -- a per-cent-level answer near the coils
		/// and far better away from them. That is a mode to offer and not an
		/// approximation to hide, which is why it is its own value of this key
		/// rather than a tolerance on another one.
		Filament
	};

	/// `[conductors]` -- the conductor model, and nothing else. Absent is
	/// `Meshed`, which is what every configuration written before this table
	/// existed means.
	struct ConductorConfig
	{
		ConductorModel model = ConductorModel::Meshed;

		/// `QuadratureOrder` -- Gauss points per direction per rectangle, or 0
		/// for meq::ConductorField's own default. Rectangles only; a filament
		/// has no cross-section to integrate over and the key is refused with
		/// `Model = "filament"` rather than accepted and ignored, for the
		/// reason `CLAUDE.md` records under the reserved profile keys.
		int quadratureOrder = 0;

		/// `FilamentSize` -- the target CELL size, in metres, each `[[coils]]`
		/// rectangle is divided into filaments at. Zero is the default and
		/// means one filament per block, which is what every file written
		/// before this key existed means and is the answer MEASUREMENTS.md
		/// M-154 is measured against.
		///
		/// Filaments only, and refused under the other two models rather than
		/// accepted and ignored: `Model = "meshed"` divides nothing, and
		/// `"subtracted"` integrates the rectangle exactly so a stack would be
		/// a worse answer at more cost.
		double filamentSize = 0.0;

		/// `CacheFile` -- a netCDF file holding `psi_c` at this run's own
		/// points, read if it is there and matches and written if it is not.
		/// Empty is the default and means the cache is rebuilt every run.
		///
		/// **IT IS A CACHE AND THE RUN MUST NOT DEPEND ON IT.** A file that is
		/// absent, stale or written for another machine costs a rebuild and
		/// changes no number; `src/meq/ConductorStore.hpp` says why the values
		/// are stored at the solver's own points rather than on a grid, and
		/// why every mismatch is refused rather than adapted. What it buys is
		/// the coupled case -- driven from MaNTA the profiles move and the
		/// coils do not, so every solve after the first rebuilds a `psi_c`
		/// that could not have changed, at of order 1e4 Carlson evaluations
		/// per field point for a machine of rectangles.
		///
		/// Refused under `Model = "meshed"`, which subtracts nothing and has
		/// no `psi_c` to cache -- accepted and ignored is the failure
		/// `CLAUDE.md` records under the reserved profile keys.
		std::string cacheFile;

		/// `InterpolatedFlux` -- root the critical points on `q_c`'s
		/// interpolant in MEQ's own flux space rather than on `q_c` itself.
		///
		/// **IT IS A SPEED KEY THAT CAN CHANGE THE ANSWER, WHICH IS WHY IT IS
		/// OFF BY DEFAULT AND WHY IT IS DOCUMENTED RATHER THAN QUIET.** The
		/// element-local Newton evaluates `q_c` per ITERATE, and for a
		/// rectangle that is a cross-section quadrature of elliptic integrals
		/// each time; the interpolant is one polynomial evaluation and takes
		/// the axis leg of a warm subtracted run from 9.5 s to 0.4 s. What it
		/// costs is measured and is not a tolerance: on a COLD normalised
		/// solve it moves `psi_ax` by up to 7.5e-02 against 5.6e-17 for the
		/// exact field, non-monotone in the mesh, because it perturbs WHICH
		/// candidate roots are found and a normalised solve selects among
		/// discrete equilibria.
		///
		/// **SET IT WHEN THE RUN IS WARM.** From a guess near the answer the
		/// search is refining one root rather than choosing among several,
		/// which is the regime it is for -- a transport code re-solving a
		/// machine whose coils have not moved. `MEASUREMENTS.md` M-171.
		///
		/// Refused under `Model = "meshed"`, which has no `q_c`.
		bool interpolatedFlux = false;

		/// `UpDownSymmetric` -- the `[[coils]]` are their own image about
		/// z = 0, checked at parse: each has a partner at -CentreZ with its
		/// centre, size, current and filaments. The equilibrium's field then
		/// has no odd part but the mesh's error, and a box mirror's band is
		/// solved on its upper half (meq::upDownSymmetricProblem()), so that
		/// every line served is its own image. Refused without such lines,
		/// which are all that read it.
		bool upDownSymmetric = false;

		/// Does this configuration solve for a REMAINDER rather than for psi?
		/// The one question every other part of MEQ asks of this table -- the
		/// warm start's meaning, the output's, and whether the source may be
		/// augmented with the coils.
		bool subtracts() const noexcept
		{ return model != ConductorModel::Meshed; };
	};

	struct ShapeConfig
	{
		ShapeType type = ShapeType::None;

		// R0, Z0, R, kappa: MXH's bounding-box parameters, metres and
		// dimensionless. Required unless Type is "none".
		double majorRadius = 0.0;
		double centreHeight = 0.0;
		double minorRadius = 0.0;
		double elongation = 1.0;

		// Type = "miller" only. Triangularity delta, |delta| < 1, entering as
		// s_1 = arcsin( delta ); squareness zeta, entering as s_2 = -zeta.
		double triangularity = 0.0;
		double squareness = 0.0;

		// Type = "mxh" only. CosCoefficients is c_0, c_1, ... c_N and STARTS AT
		// c_0, the tilt; SinCoefficients is s_1, s_2, ... s_N and starts at s_1,
		// there being no s_0. That asymmetry is real and is checked on load.
		std::vector< double > cosCoefficients;
		std::vector< double > sinCoefficients;
	};

	/**
	 * `[boundary.limiter]` -- the contact point that pins `psi_bnd`, FB-3.
	 *
	 * THE PLASMA EDGE IS WHERE THE PROFILES STOP, AND IN A FREE BOUNDARY IT IS
	 * NOT KNOWN IN ADVANCE. The profiles are functions of
	 * `Psi = ( psi - psi_bnd )/( psi_ax - psi_bnd )`, so `psi_bnd` is a
	 * functional of the solution exactly as `psi_ax` is, and it gets a border
	 * row of its own. This block is the point it is pinned at:
	 * meq::GradShafranovSolver::setBoundaryFluxPoint.
	 *
	 * **IT IS MEANINGLESS WITHOUT A NORMALISATION**, and is refused without one.
	 * `psi_bnd` only enters through `Psi`, so a file naming a limiter on a
	 * source that is not `Normalised = true` has asked for an unknown nothing
	 * reads -- which would converge, at full order, to the equilibrium the file
	 * did not describe.
	 */
	struct LimiterConfig
	{
		/// Whether the file named one. False leaves `psi_bnd` fixed at zero and
		/// the bordered solve is the 1x1 it always was.
		bool given = false;

		/// The contact, in metres. `R` must be strictly positive: the axis is
		/// not a limiter, and the nearest potential dof to a point on `R = 0`
		/// is in an element whose flux mass degenerates.
		double radius = 0.0;
		double z = 0.0;

		/**
		 * `SurfaceAttribute` -- THE LIMITER AS A CURVE RATHER THAN A POINT.
		 *
		 * The ELEMENT attribute of the region the limiter encloses, so the
		 * limiter is that region's boundary and `psi_bnd = max psi_h` over it,
		 * with the contact FOUND rather than prescribed:
		 * meq::GradShafranovSolver::setLimiterSurface. Zero when the file did
		 * not name one.
		 *
		 * **IT IS AN ALTERNATIVE TO `R`/`Z` AND NAMING BOTH IS REFUSED.** A
		 * prescribed contact and a found one are different constraints on the
		 * same unknown, and both converge -- to equilibria that differ by the
		 * `O( h )` the point version costs. A file that says the answer twice
		 * has not asked a question with one answer.
		 *
		 * **THE MESH MUST BE FITTED TO THE LIMITER**, which is what makes the
		 * polygon exact rather than approximate: `tools/mesh/halfdisc.py
		 * --limiter` fragments the limiter circle into the geometry, so its
		 * edges are mesh faces and its vertices sit on the true circle -- to
		 * 3.3e-16, measured -- and it writes that region as attribute 20.
		 */
		int surfaceAttribute = 0;
	};

	/**
	 * `[boundary.xpoint]` -- THE X-POINT AS TWO UNKNOWNS OF THE SAME NEWTON,
	 * XP-3, and what `[boundary.limiter]` cannot be for a divertor.
	 *
	 * A LIMITER CONTACT IS HARDWARE AND AN X-POINT IS NOT. `[boundary.limiter]`
	 * pins `psi_bnd` at a PRESCRIBED point, which is exactly right for a
	 * material limiter -- the tile is where the drawings say it is -- and wrong
	 * for a diverted plasma, whose null is a functional of the solution and
	 * moves as Newton moves. This block makes `( R_X, z_X )` unknowns beside
	 * `psi_bnd`, closing
	 *
	 *     q_r( R_X, z_X )             = 0
	 *     q_z( R_X, z_X )             = 0
	 *     psi_bnd - psi_h( R_X, z_X ) = 0
	 *
	 * on the same factorisation as everything else:
	 * meq::GradShafranovSolver::setXPointBoundary, whose documentation carries
	 * the derivation and the two structural facts that make it cheap.
	 *
	 * **`R` AND `Z` ARE A SEED AND NOT AN ANSWER**, which is the whole
	 * difference from the block above. They are the initial value of an unknown,
	 * so a file whose numbers are a few centimetres out describes the same
	 * equilibrium as one whose numbers are exact -- and `meq` reports where the
	 * solve actually put it. Getting them badly wrong selects a different
	 * saddle, since this follows ONE null exactly as the axis constraint follows
	 * one O-point.
	 *
	 * **IT IS AN ALTERNATIVE TO `[boundary.limiter]` AND NAMING BOTH IS
	 * REFUSED**, for that block's own reason: all three routes pin the one
	 * unknown `psi_bnd`, and a precedence rule here would decide which
	 * equilibrium a run reports on the strength of key order.
	 *
	 * **AND IT IS MEANINGLESS WITHOUT A NORMALISATION**, again as the limiter
	 * is: `psi_bnd` enters only through `Psi`.
	 */
	struct XPointConfig
	{
		/// Whether the file named one. False leaves `psi_bnd` to
		/// `[boundary.limiter]` or to zero.
		bool given = false;

		/// Where the X-point is BELIEVED to be, in metres. `R` must be strictly
		/// positive: the symmetry axis carries near-zeros of `q` that are not
		/// X-points, and the flux mass `( R q, v )` degenerates there.
		double radius = 0.0;
		double z = 0.0;
	};

	/**
	 * `[boundary.exterior]` -- the exact exterior Dirichlet-to-Neumann map on
	 * `Gamma`, FB-5, and the block that makes a run FREE boundary.
	 *
	 * **THIS BLOCK DEFINES `Gamma` ITSELF, WHICH `[boundary.shape]` CANNOT.**
	 * meq::BoundaryShape refuses a surface reaching `R <= 0` -- rightly, since a
	 * closed plasma surface through the axis has a non-integrable `1/R` on it --
	 * and the artificial boundary this block describes is a SEMICIRCLE CENTRED
	 * ON THE AXIS, whose flat side IS the axis. That is not a degenerate MXH
	 * surface; it is a different object, and the axis half of it is ordinary
	 * fitted boundary needing no transfer at all. So the two blocks are
	 * alternatives rather than layers, and naming both is refused.
	 *
	 * **THE SEMICIRCLE IS A REQUIREMENT AND NOT A CONVENIENCE.** meq::ExteriorDtN
	 * is diagonal because the Gegenbauer separation holds on a semicircle about
	 * the axis and nowhere else; on any other curve the exterior map is a dense
	 * boundary-integral operator and this class does not represent it. The
	 * `[mesh]` box must therefore reach `R = 0` exactly, which the driver checks
	 * rather than assumes.
	 */
	struct ExteriorConfig
	{
		/// Whether the file named one.
		bool given = false;

		/// `rho_Gamma`, the radius of the semicircle, in metres. > 0, and it
		/// must fit strictly inside the `[mesh]` box.
		double radius = 0.0;

		/// The axial position of its centre, in metres. Zero is the common case.
		double centreZ = 0.0;

		/// How many Gegenbauer modes, degrees 2 .. modes + 1. The truncation is
		/// the ONLY approximation in the exterior -- the map is exact mode by
		/// mode -- and its error converges spectrally in the smoothness of the
		/// trace, so this is small in practice. >= 1.
		int modes = 0;
	};

	struct BoundaryConfig
	{
		BoundaryDataType type = BoundaryDataType::Zero;
		ShapeConfig shape;
		LimiterConfig limiter;
		XPointConfig xpoint;
		ExteriorConfig exterior;
	};

	/// `[[inverse.isoflux]]`: ask that psi( R1, Z1 ) = psi( R2, Z2 ).
	struct IsofluxTargetConfig
	{
		double r1 = 0.0;
		double z1 = 0.0;
		double r2 = 0.0;
		double z2 = 0.0;
	};

	/// `[[inverse.xpoint]]`: an X-point at ( R, Z ). `Track` true pins the
	/// saddle `[boundary.xpoint]` makes an unknown -- the plan's row four, and
	/// the default because it carries the topology guarantee. False asks for
	/// SOME critical point there, freegs4e's row three.
	struct XPointTargetConfig
	{
		double radius = 0.0;
		double z = 0.0;
		bool track = true;
	};

	/**
	 * `[inverse]` -- WHAT DETERMINES THE `Free` CURRENTS.
	 * INVERSE-AND-RECONSTRUCTION-PLAN.md sections 5 and 7.3.
	 *
	 * **A FREE CURRENT AND A TARGET COME TOGETHER OR NOT AT ALL**, and both
	 * halves are refused at parse: a `Free` current with no target is a null
	 * direction of every step, and a target with nothing free is a row only
	 * the equilibrium's own constraints could satisfy.
	 *
	 * `Gamma` is the regularisation of the STEP in every free current, in flux
	 * per ampere (plan section 4.4). **ZERO MEANS NONE**, the minimum-norm
	 * Newton step, and not "derive one": section 7.3 left that open and the
	 * literal reading is the one that cannot surprise anybody.
	 */
	struct InverseConfig
	{
		bool given = false;
		double gamma = 0.0;
		std::vector< IsofluxTargetConfig > isoflux;
		std::vector< XPointTargetConfig > xpoint;

		/// The target ROWS: one per isoflux pair, two per X-point.
		std::size_t rowCount() const noexcept
		{ return isoflux.size() + 2*xpoint.size(); };
	};

	// [solver] AssemblyMode -- who computes the element-local work.
	//
	// A PERFORMANCE choice and never a numerical one: MFEM guarantees the two
	// modes agree BIT FOR BIT, and MEQ asserts it on both a linear and a
	// nonlinear source. So this key can be changed between two runs of the same
	// configuration and the answers must not move.
	//
	// It is spelled as MEQ's own enum rather than as
	// GradShafranovSolver::AssemblyMode because this header is deliberately
	// MFEM-free -- Config, Profiles, Source and SourceFactory are what CI can
	// build without the MFEM branch it cannot obtain. The driver maps it and
	// asks GradShafranovSolver::assemblyModeAvailable() whether the build can
	// honour it, which is a question only the linked library can answer.
	// [solver] LocalFactorMode. See the member in SolverConfig.
	enum class LocalFactorModeType
	{
		Serial,
		Batched
	};

	// [solver] TraceAssemblyMode. See the member in SolverConfig.
	enum class TraceAssemblyModeType
	{
		Serial,
		Batched
	};

	enum class AssemblyModeType
	{
		// One thread.
		Serial,
		// Thread every element-local loop in the hybridization -- assembly, and
		// since MFEM threaded MultNL(), the residual and the Jacobian of every
		// NPC step too. **THE DEFAULT since 2026-09-04**, matching the library's
		// own: worth 2.4x on HighBetaConvergence, which is the case that used to
		// argue against it, and a wash at one thread.
		//
		// Needs an MFEM built with MFEM_USE_OPENMP and MFEM_THREAD_SAFE. A build
		// without them defaults to Serial, and a file that ASKS for "threaded"
		// there is refused by the driver with a message about the build rather
		// than relaying an exception.
		Threaded,
		// The interior-face potential term through one batched kernel instead
		// of a host call per face. **A DEVICE mode**: MFEM's own note is that
		// its D accumulation goes through AtomicAdd, which costs on a host
		// where the per-face loop's plain += does not, so on the CPU path this
		// is a prerequisite for the offload work rather than a speedup. It
		// falls back silently, and the run reports whether it was taken.
		Batched
	};

	// [solver] TraceSolver -- which direct solver factorises the trace system.
	//
	// Also a performance choice, and a LICENCE choice. All three reach the same
	// equilibrium; `theTraceSolversAgree` pins them to 1e-10 and they measure
	// 1e-14 or better.
	enum class TraceSolverType
	{
		// SuiteSparse UMFPACK, METIS ordering. The default, and the only one
		// present in every build -- every rate in the suite was measured with it.
		UMFPack,
		// oneMKL PARDISO. Faster than UMFPack even single-threaded, and it takes
		// MKL threads where UMFPack cannot. Needs MFEM_USE_MKL_PARDISO.
		Pardiso,
		// NVIDIA cuDSS. Correct, and not recommended on the strength of any
		// timing taken on this machine. Needs MFEM_USE_CUDSS and an mfem::Device.
		cuDSS // NOLINT(readability-identifier-naming)
	};

	// [solver] -- Newton on the outside, a linear solve on the inside.
	/// `[solver] LineSearchMerit`. Mirrors
	/// meq::GradShafranovSolver::LineSearchMerit, which this layer cannot name:
	/// Config is deliberately MFEM-free.
	enum class LineSearchMeritChoice
	{
		Augmented,
		Field
	};

	struct SolverConfig
	{
		// Who computes the element-local work, and which direct solver
		// factorises the trace system. Neither changes the answer.
		//
		// THIS DEFAULT IS A PLAIN Threaded RATHER THAN A BUILD-CONDITIONAL ONE,
		// deliberately, and it is the one place the two defaults differ. This
		// header is MFEM-free -- it is one of the four translation units CI
		// compiles without the library -- so it cannot ask whether this build
		// has OpenMP. src/meq/Run.cpp asks assemblyModeAvailable() and falls back
		// to Serial when the answer is no, which is what keeps a file that says
		// nothing working on every build.
		AssemblyModeType assemblyMode = AssemblyModeType::Threaded;

		// [solver] CompensatedResidual -- the residual and the element-local
		// recovery evaluated with error-free products and compensated sums,
		// in working precision (MEASUREMENTS.md M-481). Off by default: it
		// costs, and where both settings converge it moves the answer only
		// at round-off level. Refused until MFEM's SetCompensatedResidual()
		// is in the install (meq::GradShafranovSolver::
		// compensatedResidualAvailable()). Absent, it is on for the q-driven
		// solve in single precision where the install has it, and off
		// otherwise (meq::SafetyFactorEquilibrium::Options); false turns it
		// off there too.
		std::optional<bool> compensatedResidual;

		// [solver] CompensatedAssembly -- MFEM's B ( psi, div v ) and C
		// < psihat, v.n > built from bases, exact monomial integrals and exact
		// geometry in double-word real_t, each entry rounded once
		// (MixedSystemHybridization::SetCompensatedAssembly()). Off by default. A
		// sibling of CompensatedResidual rather than the same key: it acts
		// once per assembly, not per residual, it has its own coverage
		// (CanCompensateAssembly()), and the two are measured apart
		// (MEASUREMENTS.md M-547, M-552). Absent, on for the q-driven solve
		// in single, as CompensatedResidual.
		std::optional<bool> compensatedAssembly;

	// [solver] LocalFactorMode -- how the element-local blocks are factored.
	//
	// A FOURTH AXIS, independent of AssemblyMode, and the one of the batched
	// modes with a measured HOST win: upstream's in-situ figure is 10-12%
	// faster at order 2 and 24% slower at order 6. MEQ's machine cases run at
	// k = 2. Bit exact either way.
	//
	// Serial is the default, which is MFEM's, so a file that says nothing gets
	// what it always got.
	LocalFactorModeType localFactorMode = LocalFactorModeType::Serial;

	// [solver] TraceAssemblyMode -- how the element blocks reach the global
	// trace matrix.
	//
	// **THE ONE KEY HERE THAT IS NOT BIT EXACT**, and it is opt-in for that
	// reason. The two modes agree on the pattern and on every value to the bit,
	// but a row's columns come out in a different ORDER, so SparseMatrix::Mult
	// reassociates and the trace solve differs in its last bits -- and Serial's
	// order cannot be reproduced, being a function of the VALUES. What it buys
	// is the sparse third of ComputeH(), which on a host rebuilds a linked-list
	// matrix every linearisation.
	TraceAssemblyModeType traceAssemblyMode = TraceAssemblyModeType::Serial;
		// PARDISO, matching the library's own defaultTraceSolver(). It is faster
		// than UMFPack single-threaded and it is the only one of the two whose
		// MKL threads are spendable under the threaded assembly above, the two
		// responding to MKL_NUM_THREADS in OPPOSITE directions.
		TraceSolverType traceSolver = TraceSolverType::Pardiso;

		// TraceSolverReproducible: PARDISO's conditional numerical
		// reproducibility, 0 by default for off; a fixed N > 0 makes a run the
		// same bits at every thread count, threaded, the bits depending on N
		// (GradShafranovSolver::setTraceSolverReproducible()).
		int traceSolverReproducible = 0;

		// TraceSolverThreads: MKL's threads for PARDISO's own calls alone,
		// "openmp" by default, the run's OpenMP budget (-1 here); 0 for MKL's
		// inherited count, or N > 0 (GradShafranovSolver::setTraceSolverThreads()).
		int traceSolverThreads = -1;

		// Whether the file SAID "threaded" or "pardiso" or merely inherited
		// them, and the two must behave differently on a build that lacks the
		// backing package. A file that asks is refused, because a caller naming
		// a mode or a solver has a reason; a file that says nothing falls back
		// -- to Serial, and to UMFPack -- and runs. Without these flags the
		// defaults would make MEQ unusable on any build without OpenMP or
		// without oneMKL, which is most of them and is exactly what CI builds.
		bool assemblyModeWasGiven = false;
		bool traceSolverWasGiven = false;

		// AND THE SAME QUESTION FOR LocalFactorMode, WHICH IS ASKED FOR A
		// DIFFERENT REASON. That key is available on every build -- it needs
		// no package -- so it is never refused. What it needs a flag for is
		// the DEVICE default: src/meq/Run.cpp turns it on under --device, where
		// the batched local factorisation is the route to GPUBlasBatchedLinAlg,
		// and a file that named a mode must keep the one it named.
		bool localFactorModeWasGiven = false;

		// Newton stops when either ||r|| <= NewtonAbsoluteTolerance or
		// ||r|| <= NewtonRelativeTolerance * ||R_0||, and fails after
		// NewtonMaxIterations. Both tolerances are in the units of the residual
		// -- dimensionless, once scaled by the initial residual.
		int newtonMaxIterations = 20;
		double newtonRelativeTolerance = 1.0e-8;
		double newtonAbsoluteTolerance = 1.0e-12;

		/*
		 * PlasmaSupportSweeps -- THE SUPPORT'S OWN OUTER LOOP, and the one
		 * discrete state the bordered Newton structurally cannot carry.
		 *
		 * With `ConfineToPlasma = true` the set of elements carrying `F` is a
		 * functional of the iterate: the pointwise `Psi > 0` test moves with
		 * `psi`, and so does the connected component the flood fill reaches.
		 * Its derivative is a surface term on a moving edge and the Jacobian
		 * does not carry it -- which is not a small error. **MEASURED, one key
		 * changed and nothing else: on the diverted machine the bootstrap
		 * stalls at the 200-iteration cap with the support moving and converges
		 * in 21 steps with the confinement off.** MEASUREMENTS.md M-82.
		 *
		 * The answer is to fix the topology within a solve and re-decide it
		 * between solves, applied to the support rather than to the bounding
		 * point (docs/free_boundary.rst, *The plasma support*). This is how
		 * many times the driver may re-decide it -- freeze at the answer just
		 * reached, solve again, and stop when the support stops moving.
		 *
		 * **ZERO IS THE DEFAULT AND MEANS TODAY'S BEHAVIOUR**, the support
		 * moving inside Newton, so every existing file is bit-unchanged. It is
		 * opt-in rather than implied by `ConfineToPlasma` because the LIMITED
		 * machine converges perfectly well without it -- examples/
		 * limited-tokamak.toml takes 11 Newton steps -- and a key that silently
		 * changed which equilibrium those runs report would be exactly the kind
		 * of thing CLAUDE.md refuses to expose.
		 *
		 * One sweep is a freeze and a solve, so `1` is "decide the support from
		 * the initial guess and hold it", and the loop below that is the whole
		 * of the outer iteration XP-3 leaves standing.
		 */
		int plasmaSupportSweeps = 0;

		// [solver] XPointMeritWeight -- a multiplier on the length that puts
		// XP-3's two rows into the LINE SEARCH's merit, and into nothing else.
		// The border solves q_r = q_z = 0 whatever this is, so it changes how
		// many iterations a solve costs and must not change the answer.
		// One is the natural scale ( R h, which turns q into a flux across the
		// X-point's own element ) and is the default. See
		// meq::GradShafranovSolver::setXPointMeritWeight for the plateau it
		// exists to attack.
		//
		// AND THERE IS NO GOOD UNIVERSAL VALUE: the sensitivity INVERTS between
		// cases. MAST goes 56 iterations to 35 at weight 20 and FAILS at 30,
		// while examples/diverted-tokamak.toml goes 14 to 82 at weight 4. The
		// natural scale is right on one and wrong on the other, so this is a
		// per-case knob and 1.0 stays the default. MEASUREMENTS.md M-113.
		double xPointMeritWeight = 1.0;

		/**
		 * `[solver] BorderRegularisation` and
		 * `[solver] BorderCollinearityRegularisation` -- Levenberg damping on
		 * the DENSE border solve, so a near-singular Schur complement gives a
		 * damped step rather than throwing. Both default to zero, which is off
		 * and bit-identical.
		 *
		 * EXPOSED ON THE SAME GROUNDS AS `AssemblyMode`: they change the
		 * Jacobian and so the WORK, and they cannot change the fixed point,
		 * because the fixed points of `x - alpha M^-1 G( x )` are the zeros of
		 * `G` for any non-singular `M`. That is the line `Globalisation` falls
		 * the wrong side of and these do not.
		 *
		 * They exist because `machine-c-mast-shaped`
		 * throws *"the bordered Jacobian is singular in ( psi_ax, psi_bnd, a )"*
		 * once the field block is made non-singular, so what is left degenerate
		 * is the border itself.
		 */
		double borderRegularisation = 0.0;
		double borderCollinearityRegularisation = 0.0;

		/**
		 * `[solver] TopologyRetry` -- how many 0.75 reductions a trial that
		 * BROKE THE TOPOLOGY gets before the halving ladder takes over. Zero is
		 * off and bit-identical.
		 *
		 * A constraint that cannot be evaluated at all and a merit that came
		 * back worse are different failures wanting different responses, and
		 * MEQ's line search reported them identically -- which is why five of
		 * the six cold bordered failures would print one message that cannot say
		 * which they are.
		 */
		int topologyRetry = 0;

		/**
		 * `[solver] UpDownSymmetry` -- find the up-down symmetric solution by
		 * projecting every iterate onto the symmetric subspace. Off by default.
		 *
		 * **A STATEMENT ABOUT WHICH EQUILIBRIUM IS WANTED, exposed for the
		 * reason `[boundary.xpoint]`'s seed is** -- a free boundary has more
		 * than one solution and something must say which. What it replaces is
		 * worse: seeding ONE null of a double null asks the user to break a
		 * symmetry the machine does not break, and MEQ then follows whichever
		 * saddle its search wanders to. On freegsnke's MAST-U, symmetric to
		 * 2.4e-10 in its currents, that lands 1.574 m away on the other side.
		 *
		 * It is also the vertical instability's cure -- see
		 * GradShafranovSolver::setUpDownSymmetry() -- and it REFUSES an
		 * asymmetric mesh rather than deleting the asymmetry.
		 */
		bool upDownSymmetry = false;

		// [solver] LineSearchMerit -- what the Armijo backtracking compares,
		// and NOT what is solved or when it stops. See
		// meq::GradShafranovSolver::LineSearchMerit.
		LineSearchMeritChoice lineSearchMerit = LineSearchMeritChoice::Augmented;


		/**
		 * `PicardSweeps` -- FIND THE BASIN BEFORE DRIVING THE NEWTON.
		 *
		 * A free-boundary Grad-Shafranov problem has SEVERAL solutions and
		 * which one is reported is decided by where the iteration starts.
		 * Measured on freegs4e's TestTokamak from a cold start -- the
		 * conductors at their given currents, a current blob shaped by the
		 * design profiles, and nothing from a converged equilibrium -- MEQ's
		 * bordered Newton converges cleanly to `psi_ax = 1.30e-01` where the
		 * reference has `8.27e-02`, at the same `I_p`. Seeding `PsiAxis` with
		 * the reference's own converged value changes it by not one digit, so
		 * it is the basin and not the normalisation.
		 *
		 * **AND THERE IS NO GLOBALISATION TO REACH FOR.**
		 * `GradShafranovSolver::solve` refuses every
		 * `Globalisation` but `None` once `psi_ax` is an unknown: the KINSOL
		 * paths drive a residual of their own and the Picard ones build no
		 * Jacobian to border. The bordered loop's own Armijo backtracking is
		 * what there is, and on these machines the step it is damping is
		 * already leaving the branch.
		 *
		 * **SO THE PICARD IS OUTSIDE THE BORDER RATHER THAN INSIDE IT.** With
		 * `( psi_ax, psi_bnd )` held FIXED, a normalised source is an ordinary
		 * `meq::Source` -- `F( R, z, psi )` with no unknowns in it -- and the
		 * field solve is the unbordered problem MEQ has always been able to
		 * solve. This key counts sweeps of
		 *
		 *     freeze the normalisation at the current estimate
		 *     solve the unbordered problem
		 *     re-read `psi_ax` at the located O-point and `psi_bnd` at the
		 *         bounding point, and rescale the profiles to the target `I_p`
		 *
		 * which is freegs4e's own algorithm, and which converges globally where
		 * a Newton converges locally. The state it reaches is handed to the
		 * bordered solve as its initial guess.
		 *
		 * **IT IS AN INITIALISER AND NOT A SOLVER.** It is not asked to meet
		 * any tolerance and its answer is not the run's; what it has to do is
		 * choose the branch, which is a topological question and survives a
		 * loose sweep. `Globalisation::PicardThenNewton`'s own documentation
		 * makes the same distinction for the unbordered problem.
		 *
		 * Zero is the default, so every existing configuration is unchanged,
		 * and a run that converges without it does not want it.
		 */
		int picardSweeps = 0;

		/**
		 * `PicardBlend` -- how much of each Picard sweep's answer is taken.
		 *
		 * `1.0` is the plain fixed point and `0.5` is what freegs4e's own
		 * adaptive blending averages out at on these cases. Under-relaxation
		 * is what stops the normalisation and the support chasing each other:
		 * the core is `{ psi > psi_bnd }`, so a `psi_bnd` that overshoots
		 * shrinks the plasma, which concentrates the current, which moves
		 * `psi_bnd` further -- measured here on a standalone reimplementation,
		 * that runaway takes the core from 310 cells to 1 in 150 sweeps.
		 */
		double picardBlend = 0.5;

		// THERE ARE NO INNER-LINEAR-SOLVE CONTROLS HERE, AND THAT IS THE POINT.
		// LinearMaxIterations and LinearTolerance used to sit in this struct,
		// parsed and validated and read by nothing. MEQ's trace solve is
		// DIRECT, so an iteration count and a tolerance have nothing to
		// control; the keys are now refused at parse time with a message that
		// says so. See refuseIterativeSolverKeys in Config.cpp.
	};

	// [initialguess] -- where Newton starts. See docs/running.rst, which names
	// the three restart routes and what each one carries.
	enum class InitialGuessType
	{
		// The Dirichlet datum extended inward, which is what prepare() does
		// anyway. The default, and a cold start.
		None,
		// A ramp putting psi = 0 in the interior rather than on the boundary.
		// Not a nicety: EVERY GS-2 section 4.2-4.5 source vanishes at psi = 0,
		// so with homogeneous data psi = 0 SOLVES the problem and Newton stops
		// on it in zero iterations. See CLAUDE.md under Traps.
		Ramp,
		// THE CONDUCTORS' OWN FIELD, computed from this file's [[coils]] and
		// nothing else. `Type = "conductors"`.
		//
		// **IT EXISTS BECAUSE BUILDING A GOOD GUESS IS MEQ'S WORK.** Every
		// machine example in this tree hands the solver a .gf that
		// tools/freegs4e-benchmark/mkexactguess.py reconstructed by summing
		// Green's functions over the source -- which is MEQ asking the user to
		// do its convergence work, and which no user of a free-boundary code
		// should have to do. freegsnke solves its MAST-U from its own default
		// initialisation with nothing supplied.
		//
		// MEQ ALREADY HAS EVERYTHING THAT GUESS IS MADE OF. The conductors and
		// their currents are in this very file; meq::coilPsi() integrates one
		// analytically by Carlson's elliptic integrals, agreeing with the
		// filament limit to 7.0e-13; and the sum is Delta*-HARMONIC off the
		// conductors at measured rate 2.00, which
		// `the_conductor_field_is_delta_star_harmonic_off_the_conductors`
		// asserts. So the vacuum half of the guess needs no external file and
		// no helper script.
		//
		// THE PLASMA IS OPTIONAL AND IS AN ELLIPTICAL COLUMN. With no
		// `CentreR` this is the vacuum field alone, which has the right scale
		// and topology outside the plasma and says nothing about the core; on
		// MAST-U that converges in 9 iterations to the WRONG branch, which is
		// what a guess describing no plasma buys. `CentreR`/`CentreZ` then
		// place a guessed magnetic axis and `[source] PlasmaCurrent` is spread
		// over an ellipse of semi-axes `RadiusR`/`RadiusZ` about it, defaulting
		// to half the major radius and circular.
		//
		// **NOT A FILAMENT, AND THAT IS MEASURED RATHER THAN PREFERRED.**
		// meq::filamentPsi() diverges logarithmically at the filament, so I_p
		// carried on one at the guessed axis reads 6.667e-01 at 3 mm from it
		// against MAST-U's reference psi_axis of 9.187e-02 -- an unbounded
		// spike at exactly the point the axis search exists to find, and the
		// solve fails. **And an ellipse rather than a rectangle**, which
		// meq::Coil already is and which would be bounded: a uniform current
		// density over a rectangle carries a logarithm in its second
		// derivatives at each of four corners, and those are artefacts of the
		// shape rather than anything the equilibrium puts there.
		Conductors,
		// A paraboloid BUMP: a core, positive inside an ellipse about a
		// prescribed centre and zero outside it.
		//
		// THE RAMP IS THE WRONG SHAPE FOR A FREE BOUNDARY AND THIS IS WHY THERE
		// ARE TWO. A ramp is antisymmetric in z -- it exists to put psi = 0 in
		// the interior so the trivial branch is not a fixed point -- and it
		// describes no plasma at all. A free-boundary solve has to be told
		// WHICH EQUILIBRIUM to find: the fixed-boundary rehearsal against
		// freegs4e measured three converged solutions of one discrete problem,
		// with the physical one lying BETWEEN the two a ramp sweep reaches. So
		// WHICH BRANCH is genuinely the user's to state, and a core is what
		// selects the one that is physical.
		//
		// **THAT IS NOT A LICENCE TO REQUIRE A FIELD FILE.** Stating which
		// equilibrium is wanted -- an X-point near here, this much current --
		// is a physical input and MEQ already takes it as [boundary.xpoint],
		// [source] PsiAxis and PlasmaCurrent. Handing MEQ a .gf reconstructed
		// by a helper script is a different thing: it is the solver asking the
		// user to do its convergence work. Every machine example in this tree
		// does it, and that is a DEFECT those files now name as one rather
		// than a precondition they document.
		Bump,
		// An MFEM GridFunction and its mesh, from a previous MEQ run.
		GridFunction
	};

	// [initialguess]
	/// What a stored `[initialguess] File` HOLDS, which a `.gf` cannot say
	/// for itself. See InitialGuessConfig::content.
	enum class GuessContent
	{
		/// `psi` -- the physical flux, conductors and all. The driver takes
		/// `psi_c` off it at load when this run subtracts, so a guess written
		/// by a MESHED run restarts a subtracted one.
		Total,
		/// `psi_p = psi - psi_c` -- what a subtracted run itself writes, and
		/// what a file written before this key existed means.
		Remainder
	};

	struct InitialGuessConfig
	{
		InitialGuessType type = InitialGuessType::None;

		// GridFunction: the stored potential and the mesh it lives on. The mesh
		// must match the one being solved on -- this is the EXACT restart of
		// docs/running.rst, not the interpolating one.
		//
		// THE INTERPOLATING RESTART IS THE OTHER ROUTE AND IT IS WIRED.
		// meq::FieldTransfer in WarmStart.hpp IS meq::PointLocator -- MEQ's
		// own, and not mfem::FindPointsGSLIB, which is why MFEM_USE_GSLIB is
		// optional and why a single-precision build can have a warm start at
		// all -- and WarmStartConvergence is a registered ctest. src/meq/Run.cpp
		// reaches it: a mesh-count mismatch INTERPOLATES rather than being
		// refused, so restarting from a run at another resolution -- the
		// ordinary way to use a stored answer -- works. The exact restart is
		// still taken when the meshes match, since it is every coefficient
		// rather than an interpolation.
		std::string file;
		std::string meshFile;

		/// Whether `File` is a `.nc` MEQ wrote rather than a `.gf`. Such a file
		/// carries its mesh and says what it holds, so `MeshFile` and `Content`
		/// are refused beside it rather than allowed to disagree with it.
		bool fromNetCDF() const
		{
			return file.size() > 3 && file.compare( file.size() - 3, 3, ".nc" ) == 0;
		}

		/**
		 * `Content` -- `"total"` or `"remainder"`, and it exists because a
		 * `.gf` CANNOT SAY WHICH IT HOLDS.
		 *
		 * `GridFunction::Save` writes the space header and the raw
		 * coefficients, so a file written under `[conductors] Model =
		 * "subtracted"` is a REMAINDER and looks exactly like one written
		 * without it. Refusing such a guess was declined (CLAUDE_DECLINED.md,
		 * *Refusing a `.gf` warm start under a subtracting model*) -- Ian:
		 * *"assume the user knows what they're doing and so the warm start
		 * .gf file changes meaning; warn loudly"* -- and this key is what
		 * lets them say so instead of being warned at.
		 *
		 * **IT IS NOT A SECOND ROUTE TO THE SAME THING; WITHOUT IT ONE
		 * DIRECTION IS UNREACHABLE.** A subtracted run restarting from its own
		 * output wants `remainder`, which is the default and is what every
		 * file written before this key existed means. A run restarting from a
		 * MESHED answer -- which is the whole of the coarse-then-fine pathway,
		 * a cheap filament solve handing a meshed one a starting point --
		 * wants `total`, and there was no way to ask for it: the guess arrived
		 * one entire conductor field away from where the solver believed it
		 * was, and Newton either wandered or reported a different equilibrium.
		 *
		 * **IT CHANGES A GUESS AND NEVER AN ANSWER**, which is what makes it a
		 * legal TOML key where `Globalisation` is not: every other key in this
		 * table already decides which branch a free-boundary problem converges
		 * to, and this one is no stronger than `Amplitude` beside it.
		 *
		 * Ignored, rather than refused, when this run does not subtract:
		 * `psi_c` is then zero and the two spellings mean the same file. That
		 * is the one accepted-and-ignored case in this schema with a reason --
		 * the key describes the FILE, which does not change because the run
		 * reading it did.
		 */
		GuessContent content = GuessContent::Remainder;

		// Ramp: psi runs from -Amplitude to +Amplitude across z, so that the
		// interior crosses zero and the trivial branch is not a fixed point of
		// the iteration.
		//
		// Bump: the PEAK value, at the centre. Positive.
		double amplitude = 0.3;

		// Bump and Conductors. The centre, in metres, and the extent --
		// psi = Amplitude*( 1 - ( dr/RadiusR )^2 - ( dz/RadiusZ )^2 ) where that
		// is positive and zero elsewhere. RadiusZ defaults to RadiusR, which is
		// the circular case.
		//
		// On Conductors the same four numbers place the ELLIPTICAL PLASMA
		// COLUMN instead: CentreR/CentreZ are the guessed magnetic axis,
		// RadiusR/RadiusZ its semi-axes, and RadiusR defaults to half of
		// CentreR -- a default that cannot reach the axis whatever CentreR is.
		// A zero centreR there means no column at all.
		double centreR = 0.0;
		double centreZ = 0.0;
		double radiusR = 0.0;
		double radiusZ = 0.0;
	};

	// [adaptivity] -- the stage-6 loop, exposed rather than rebuilt.
	enum class MarkingStrategy
	{
		Doerfler,
		Maximum
	};

	// [adaptivity]
	struct AdaptivityConfig
	{
		bool enabled = false;
		int maxIterations = 10;
		MarkingStrategy strategy = MarkingStrategy::Doerfler;
		// The Doerfler fraction: refine the smallest set of elements carrying
		// this share of the total estimated error. Ignored for Maximum.
		double theta = 0.6;
		// Stop once the estimate falls below this. Absolute, in the estimator's
		// own norm.
		double targetError = 1.0e-6;
		/// Whether the file gives TargetError. Without it and with
		/// [accuracy] Target, the loop stops on the served-slot estimate in
		/// Target's units (servesTarget()).
		bool targetErrorGiven = false;
		/**
		 * rho, ADAPTIVE-SESSION-PLAN.md section 2.1: the label term
		 * (meq::ResidualEstimator::labelIndicator()) marks every element whose
		 * e_K exceeds rho [accuracy] Target, and an adapt that moves the mesh
		 * aims at rho Target. In ( 0, 1 ]. The default, 1/2, is about one
		 * halving of h on the label strip, whose error falls 1.4 to 3.2 times
		 * a halving (MEASUREMENTS.md M-636).
		 */
		double sessionMargin = defaultSessionMargin;
		static constexpr double defaultSessionMargin = 0.5;
		/**
		 * [adaptivity] OneShot, ADAPTIVE-SESSION-PLAN.md section 3.3: with
		 * the loop stopping on [accuracy] Target, an element the label term
		 * marks is refined along the label, before the next solve, until the
		 * prediction below meets rho Target. Off by default, the user's
		 * decision: on gf1-jump it costs 1.05 to 1.86 times the loop's solve
		 * time for no accuracy, the interior setting the cycle count
		 * (MEASUREMENTS.md M-685).
		 */
		bool oneShot = false;
		/**
		 * p, ADAPTIVE-SESSION-PLAN.md section 3.3: the one-shot marking
		 * predicts the label term of an element a label still cuts after
		 * refinement as e_K ( h / h_K )^p, and refines it again while that
		 * exceeds rho [accuracy] Target, before the next solve. Positive. The
		 * default, 1, is the term's own form: e_K is linear in h_K
		 * (meq::ResidualEstimator::labelIndicator()), and it halves on every
		 * cycle it marks (MEASUREMENTS.md M-683).
		 */
		double labelRate = defaultLabelRate;
		static constexpr double defaultLabelRate = 1.0;
	};

	/**
	 * [accuracy] -- THE ACCURACY TARGET, and the per-component overrides.
	 *
	 * `Target` (default meq::defaultAccuracyTarget, 5e-7), in ( 0, 1 ): the
	 * relative accuracy asked of a final quantity. Every tolerance that is an
	 * accuracy target, or was derived from one, follows it by the ratio it was
	 * measured at (Accuracy.hpp); a looser target runs faster at lower
	 * resolution, a tighter one down to the working precision's round-off. A
	 * key below, when given, wins over its derivation:
	 *
	 *   BandTailTolerance   the band's counts ladder's tail stop (Target/100)
	 *   BandStepTolerance   the band Newton's step stop (Target/1000, and no
	 *                       lower than 64 eps)
	 *   BandDeliveredShare  the share of Target the band's lines' delivered
	 *                       quantities may change by at its last rung (0.1;
	 *                       InverseBandOptions::deliveredShare), in ( 0, 1 ]
	 *   QSolveTolerance     the q-driven solve's removable residual (2e-3 Target)
	 *   TracerTolerance     the flux-surface tracer's corrector (2e-6 Target)
	 *
	 * The solver's own [solver] NewtonRelativeTolerance and
	 * NewtonAbsoluteTolerance are requests in the residual's units, and
	 * keep their keys and their defaults.
	 */
	struct AccuracyConfig
	{
		double target = defaultAccuracyTarget;
		/// Whether the file gives Target.
		bool targetGiven = false;
		std::optional< double > bandTailTolerance;
		std::optional< double > bandStepTolerance;
		std::optional< double > qSolveTolerance;
		std::optional< double > tracerTolerance;
		std::optional< double > bandDeliveredShare;

		/// Each tolerance as the run uses it: the override, or the derivation.
		/// The band's two are zero without one: the band solver derives them
		/// from its accuracyTarget, with its own round-off floor.
		double bandTail() const { return bandTailTolerance.value_or( 0.0 ); }
		double bandStep() const { return bandStepTolerance.value_or( 0.0 ); }
		double bandDelivered() const { return bandDeliveredShare.value_or( 0.0 ); }
		double qSolve() const { return qSolveTolerance.value_or( meq::qSolveTolerance( target ) ); }
		double tracer() const { return tracerTolerance.value_or( meq::tracerTolerance( target ) ); }
	};

	// [output] -- one directory and one prefix; the file names follow from
	// them. (The scheme this replaces named all five output files separately,
	// and drifted out of step with itself.)
	struct OutputConfig
	{
		// Directory: where the files are written. Created by the caller if it
		// does not exist.
		std::string directory = ".";
		// Prefix: the stem of every output file name.
		std::string prefix = "meq";

		// GridNR, GridNZ: the ( R, Z ) sampling grid for the NetCDF file, in
		// NODES. Nothing to do with [mesh] NR/NZ, which are pre-refinement
		// CELLS of the solve -- deriving the output grid from those would tie
		// the resolution of the picture to the coarsest description of the
		// mesh, and give a 4x5 grid for a 1536-element solve.
		int gridNR = 129;
		int gridNZ = 129;

		// GridRMin, GridRMax and GridZMin, GridZMax: the grid's extent, each
		// pair optional and given together. Unset, the grid spans Gamma's
		// bounding box, or the mesh's when there is no Gamma. Set, it is
		// exactly that box, so another code's nodes can be asked for by name
		// rather than interpolated -- tools/geq-benchmark/race_geq.py puts
		// MEQ's grid on geq's. NaN means unset.
		double gridRMin = std::numeric_limits<double>::quiet_NaN();
		double gridRMax = std::numeric_limits<double>::quiet_NaN();
		double gridZMin = std::numeric_limits<double>::quiet_NaN();
		double gridZMax = std::numeric_limits<double>::quiet_NaN();
		bool hasGridRadii() const { return !std::isnan( gridRMin ); }
		bool hasGridHeights() const { return !std::isnan( gridZMin ); }

		// <Directory>/<Prefix>.mesh, the mesh actually solved on.
		std::string getMeshFile() const;
		// <Directory>/<Prefix>_psi.gf, the flux function psi [Wb per radian].
		std::string getPsiFile() const;
		// <Directory>/<Prefix>_grad_psi.gf, the HDG flux variable q.
		std::string getGradPsiFile() const;
		// <Directory>/<Prefix>_psistar.gf, the POST-PROCESSED potential psi*.
		//
		// A SEPARATE FILE FROM _psi.gf AND NOT A REPLACEMENT FOR IT. psi* lives
		// in P_(k+1) and converges at k+2, so it is the better field to look at
		// and the better field to sample -- and it does not fit the degree-k
		// potential space an exact restart reads back into. _psi.gf therefore
		// keeps psi_h and this carries psi*; see src/meq/Run.cpp's write block.
		std::string getPsiStarFile() const;

		// ------------------------------------------------------------------
		// [output] GridFunctions and VTK: the two FORMATS beside the .nc.
		//
		// OFF BY DEFAULT, BECAUSE THE .nc IS THE ANSWER AND THESE ARE VIEWS OF
		// IT. The .nc carries the mesh, every coefficient of psi_h, q and psi*,
		// and the boundary curve, so it is the restart ([initialguess] File =
		// "<stem>.nc") and `meq-convert` makes either format from it after the
		// run, byte for byte what these keys would have written. Writing them
		// in the run costs the output stage most of its time on a large mesh
		// -- the VTK bends the mesh onto Gamma first -- for files most runs are
		// never opened in. MEASUREMENTS.md M-297.
		//
		// GridFunctions: <Prefix>.mesh, _psi.gf, _grad_psi.gf, _psistar.gf, and
		// under a split _psi_total.gf. GLVis, and the .gf restart.
		bool gridFunctions = false;
		// VTK: <Prefix>/<Prefix>.pvd, and an adaptive run's per-cycle series.
		// ParaView.
		bool vtk = false;

		// ------------------------------------------------------------------
		// [output] FluxSurfaces and its four sizes: the ( Psi, theta ) file,
		// stage IN-6.
		//
		// OFF BY DEFAULT, AND NOT BECAUSE IT IS EXPERIMENTAL. It costs a
		// contour trace and an angle fit per surface -- comparable with the
		// solve on a coarse mesh -- and it is the one output that can FAIL on a
		// run that solved perfectly well: a level whose surface is not closed,
		// not star-shaped about the axis, or off the mesh has no flux-surface
		// average, and meq refuses rather than inventing one. A run asking for
		// the answer should not be made to pay for a reduction it did not ask
		// for, and should not be made to fail for one either.
		//
		// FluxSurfaces: write <Directory>/<Prefix>_surfaces.nc.
		bool fluxSurfaces = false;

		// FluxSurfaceCount, FluxAngleCount: surfaces in the family, and nodes
		// on each. Both are resolutions of the OUTPUT and have nothing to do
		// with the mesh, in the same way GridNR and GridNZ do not.
		int fluxSurfaceCount = 24;
		int fluxAngleCount = 128;

		// FluxInnerCut, FluxOuterCut: the range of normalised flux the family
		// covers, 0 on the magnetic axis and 1 on the plasma boundary.
		//
		// BOTH ENDS ARE CUT AND FOR DIFFERENT REASONS -- see
		// src/meq/FluxFamily.hpp, which carries the decision, and CLAUDE.md's
		// IN-6 section, which carries the measurement it was made from. In
		// short: at the inner end a surface shrinks to a point and drho/dpsi is
		// unbounded; at the outer end the surface stops being made of solved
		// data, because on a curved boundary Omega_h is inscribed in Gamma and
		// the outermost surfaces cross the band. Nothing FAILS at either end,
		// which is exactly why the cut has to be a decision.
		double fluxInnerCut = 0.05;
		double fluxOuterCut = 0.95;

		// BESIDE A BOX SUPPORT -- a mirror -- FluxSurfaces writes the open
		// field lines between the throats instead, PYTHON-PLAN.md PY-5, read
		// off the band solved as a field-aligned inverse equilibrium
		// (meq::inverseBandFamily(), INVERSE-EQUILIBRIUM-PLAN.md), as the
		// group `mirror` of the same file, and these four size it. The closed
		// family's four sizes are refused beside a box, and these four beside
		// anything else.
		//
		// MirrorLineCount: lines, evenly spaced in psi_N; 0, the default,
		// derives it: the band's psi nodes. MirrorNodeCount: s nodes per
		// line, odd, Chebyshev-Gauss-Lobatto on each half of s in [ -1, 1 ];
		// 0 derives 2 M - 1, M the band's sigma nodes a half. The lines span the
		// band, which is the whole plasma, psi_N in [ 0, 1 ] (MIRROR-BAND-PLAN.md
		// MB-0). MirrorStatusTolerance: delta, in
		// [ 0, 1 ): a status bit is set where its ratio of field strengths is
		// below 1 - delta, the resolution of B along each line a floor under it.
		int mirrorLineCount = 0;
		int mirrorNodeCount = 0;
		// MirrorBandPsiNodes, MirrorBandSigmaNodes: the band's own counts, in
		// psi and in sigma a half (meq::InverseBandOptions); 0, the default,
		// derives each from its coefficient tails. Given, they hold across
		// runs a comparison of neighbouring states would otherwise see jump.
		int mirrorBandPsiNodes = 0;
		int mirrorBandSigmaNodes = 0;
		// MirrorBandStartNodes, MirrorBandMaxNodes: the ladder's first count
		// and its cap (meq::InverseBandOptions::startNodes, maxNodes); 0, the
		// default, is 9 and 65. The cap is what stops the ladder before the
		// band reaches round-off: raise it to go on.
		int mirrorBandStartNodes = 0;
		int mirrorBandMaxNodes = 0;
		// MirrorBandWarmStart: a state's band, at the counts the last band
		// was solved at, starts Newton from the last band's nodes rather than
		// from the rays (meq::Run::InverseBandRequest::startRadius). The
		// answer is the same discrete solution to the band's step tolerance;
		// only the steps to it differ.
		bool mirrorBandWarmStart = false;
		// MirrorBandNewtonKrylov: at fixed counts, a state's band is solved
		// from the last band's nodes by Newton-Krylov on the last band's kept
		// LU (meq::InverseBandOptions::krylovPreconditioner); a step whose
		// GMRES misses MirrorBandKrylovIterations refactorises there. On by
		// default; false solves every band by the dense Newton from the
		// rays. A tangent asked of a Newton-Krylov band refactorises at its
		// answer first (meq::refactorInverseBand()).
		bool mirrorBandNewtonKrylov = true;
		// MirrorBandKrylovIterations: GMRES's iterations a Newton step before
		// it refactorises; 0 derives meq::inverseBandKrylovCap() from the
		// measured prices of a refactorisation and an iteration.
		int mirrorBandKrylovIterations = 0;
		double mirrorStatusTolerance = mirrorStatusThresholdDefault;

		// <Directory>/<Prefix>_surfaces.nc, the ( Psi, theta ) grid.
		std::string getFluxSurfaceFile() const;
	};

	// A parsed, validated configuration. Construction either succeeds and
	// leaves every accessor meaningful, or throws ConfigError.
	class Configuration
	{
		public:
			// Parse a TOML file. Throws ConfigError if it cannot be read, does
			// not parse, or does not describe a runnable problem.
			//
			// A relative path the file READS -- a profile table, a mesh it does
			// not generate, an initial guess -- is resolved against the
			// directory the file is in, so a configuration and its data move
			// together and a run can be made from any working directory. A path
			// the run WRITES -- [output] Directory, [conductors] CacheFile, the
			// [mesh] File a [mesh.generate] block makes -- stays relative to the
			// working directory, which is where a run's products belong.
			explicit Configuration( std::string const & fileName );

			// Parse an already-loaded document. `source` is used only in error
			// messages, to say where the document came from.
			Configuration( toml::value const & document, std::string const & source );

			// Parse TOML held in memory -- for tests, and for embedding. There
			// is no file to be relative to, so input paths are left as given
			// and resolve against the working directory.
			static Configuration fromString( std::string const & text, std::string const & source = "<string>" );

			// The same, with relative INPUT paths resolved against
			// `directory`, exactly as the file constructor resolves them
			// against the file's own: a front end that has the document but
			// no file, such as the Python module's from_dict(). Empty
			// `directory` is fromString() above.
			static Configuration fromString( std::string const & text, std::string const & source,
			                                 std::string const & directory );

			// THE DOCUMENT BEFORE IT IS A CONFIGURATION, for a front end that
			// edits it first -- meq::Run's re-solve points [initialguess] at
			// the previous solve's state -- and then the configuration of the
			// edited document, input paths resolved against `directory` as a
			// file's are against its own. Each throws ConfigError as the
			// constructors above do.
			static toml::value documentFromFile( std::string const & fileName );
			static toml::value documentFromString( std::string const & text,
			                                       std::string const & source );
			static Configuration fromDocument( toml::value const & document,
			                                   std::string const & source,
			                                   std::string const & directory );

			MeshConfig const & getMesh() const noexcept { return meshOptions; };

			/// The `[[coils]]` blocks, in file order. Empty unless the file has
			/// any, which every fixed-boundary configuration does not.
			CoilConfig const & getCoils() const noexcept { return coilOptions; };

			/// `[conductors]` -- HOW those blocks enter. Defaults to
			/// ConductorModel::Meshed, so a file without the table means what
			/// it meant before the table existed.
			ConductorConfig const & getConductors() const noexcept
			{ return conductorOptions; };
			DiscretisationConfig const & getDiscretisation() const noexcept { return discretisationOptions; };
			SourceConfig const & getSource() const noexcept { return sourceOptions; };
			/// [source.extension]'s inner width, InnerWidthFraction times
			/// @a room, the vacuum's Psi_ax - 1 (meq::innerExtensionRoom()):
			/// the one value the driver derives into the configuration,
			/// since it reads the [[coils]]' field, which the parser does not.
			/// @throws std::invalid_argument for a room that is not positive.
			void setInnerExtensionRoom( double room );
			BoundaryConfig const & getBoundary() const noexcept { return boundaryOptions; };
			/// `[inverse]`. Not given unless the file has `Free` currents.
			InverseConfig const & getInverse() const noexcept { return inverseOptions; };
			SolverConfig const & getSolver() const noexcept { return solverOptions; };
			OutputConfig const & getOutput() const noexcept { return outputOptions; };
			InitialGuessConfig const & getInitialGuess() const noexcept
			{ return initialGuessOptions; };
			AdaptivityConfig const & getAdaptivity() const noexcept
			{ return adaptivityOptions; };
			AccuracyConfig const & getAccuracy() const noexcept
			{ return accuracyOptions; };

			// Where this configuration came from: the file name, or the
			// `source` label given for an in-memory document.
			std::string const & getFileName() const noexcept { return sourceName; };

		private:
			void parse( toml::value const & document );

			/// Prefix every relative INPUT path with `directory`. See the file
			/// constructor for which paths are inputs.
			void resolveInputPaths( std::string const & directory );

			std::string sourceName;

			MeshConfig meshOptions;
			CoilConfig coilOptions;
			ConductorConfig conductorOptions;
			DiscretisationConfig discretisationOptions;
			SourceConfig sourceOptions;
			BoundaryConfig boundaryOptions;
			InverseConfig inverseOptions;
			SolverConfig solverOptions;
			OutputConfig outputOptions;
			InitialGuessConfig initialGuessOptions;
			AdaptivityConfig adaptivityOptions;
			AccuracyConfig accuracyOptions;
	};

}

#endif // MEQ_CONFIG_HPP
