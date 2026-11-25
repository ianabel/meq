#ifndef MEQ_MIRRORGEOMETRY_HPP
#define MEQ_MIRRORGEOMETRY_HPP

/*
 * A MIRROR'S TRANSPORT GEOMETRY, ON ITS OPEN FIELD LINES. PYTHON-PLAN.md PY-5.
 *
 * A box mirror has no closed flux surface and no magnetic axis: every level of
 * psi between the inner label and psi_bnd is a field line running from one
 * throat plane, z = -AxialEdge, to the other. What a 1-D transport code reads
 * off such a line -- MaNTA's mirror physics, MANTA-COUPLING.md section 5 -- is
 * not a flux-surface average but the line itself and a handful of scalars on
 * it. This file holds that family once it is built, and interpolates it across
 * lines; meq::extractMirrorGeometry() (MirrorExtraction.hpp) builds it from a
 * solved field, and meq::MirrorGeometryWriter writes it.
 *
 * MFEM-FREE ON PURPOSE, as FluxFamily.hpp is beside FluxExtraction.cpp:
 * holding a family and interpolating it is plain doubles in and out.
 *
 *
 * THE DEFINITIONS (the user's, PYTHON-PLAN.md PY-5)
 * -------------------------------------------------
 *
 *   * A line runs between the throat planes |z| = AxialEdge, which are
 *     mesh-aligned and fixed, so they add no end terms.
 *   * Lines are served on psi_N in [ alpha, 1 - alpha ] only, psi_N = 0 at
 *     the inner label and 1 at psi_bnd.
 *   * Each line is parametrised by s in [ -1, 1 ]: -1 at the lower throat,
 *     0 where the line crosses the midplane z = 0, +1 at the upper throat,
 *     each half normalised by its own arc length -- s = ( l - l_0 )/l_0 on
 *     the lower half and ( l - l_0 )/( L_par - l_0 ) on the upper, l the
 *     arc length from the lower throat and l_0 the midplane's -- so that
 *     s = 0 is the midplane on every line, symmetric or not: R( psi, s ),
 *     Z( psi, s ), B( psi, s ).
 *   * Per line: L_par, the arc length between the throats, and each half's,
 *     L_lower = l_0 and L_upper = L_par - l_0, which carry s back to arc
 *     length; R_max and R_min along it; B at the midplane and at each
 *     throat; the mirror ratio, the throat's B over the midplane's, at each
 *     end; and a status code.
 *   * Across lines: V( psi ), the volume between the inner label's line and
 *     this one inside the throats, pi times the integral of R^2 dZ along each
 *     line, since the planes contribute nothing; V' = dV/dpsi, which with
 *     g = 0 is 2 pi int dl/B, signed so that V grows towards psi_bnd; psi( V ),
 *     V served as a label; and dR/dV at fixed s.
 *   * The labels: Psi, psi_n, sqrt_psi_n, psi, R_midplane -- the profile
 *     abscissae (meq::ProfileAbscissa) -- and V.
 *
 * B IS THE POLOIDAL FIELD, and with g = 0 it is the field: a box run with a
 * toroidal field is refused (meq::Run).
 *
 *
 * THE STATUS CODE
 * ---------------
 *
 * Each bit claims that a ratio of two field strengths along the line is
 * below one, and claims it only below 1 - delta, delta a threshold
 * (MirrorGeometryOptions::statusTolerance, by default
 * mirrorStatusThresholdDefault) with the fit's resolution as a floor under it:
 * the line reads its bits at delta_line = max( delta, r/B_midplane ), r the
 * worst residual of B's fit.
 *
 * Bit MirrorMinimumOffMidplane: B_min/B_midplane < 1 - delta_line, B_min the
 * least B along the line -- a diamagnetic well, or a field with a bump at
 * z = 0. Bit MirrorMaximumOffThroat: on either half, between the midplane and
 * a throat, B_throat/B_max < 1 - delta_line, B_max that half's greatest B --
 * the throat sits beyond the coil's peak. Where neither bit is set the
 * mirror ratio at each end is B_max/B_min on that half to within delta_line.
 * Both are read off a Chebyshev fit of B along the line at the line's own
 * mode count, rather than off the raw samples, whose element-face jumps
 * would read as extrema.
 *
 * WHY A THRESHOLD AND NOT THE FIT'S RESIDUAL ALONE: a throat at a coil's
 * centre plane has B's peak a short way inside it, B_throat/B_max within a
 * few 1e-4 of one, and a tolerance that falls with the fit's residual under
 * refinement falls through that margin, so the code would turn on line by
 * line as the mesh refines (MEASUREMENTS.md M-446). Bit 1 reads the same way
 * for the same reason: a minimum displaced a little from the midplane, as an
 * up-down asymmetric field makes it, is the same knife edge.
 */

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace meq
{
	/// delta, the status bits' threshold on a ratio's distance from one, by
	/// default (the user's, PYTHON-PLAN.md PY-5).
	inline constexpr double mirrorStatusThresholdDefault = 1.0e-3;

	/// alpha's default, the band psi_N in [ alpha, 1 - alpha ] MaNTA solves
	/// on and the lines span (PYTHON-PLAN.md PY-6, *The edge*): one value
	/// both codes read, which MaNTA owns and passes. The default is the value
	/// MaNTA's coupled GF1 case runs, MaNTA being the one producer of band
	/// tables, so a run that names neither agrees with it.
	inline constexpr double mirrorBandEdgeDefault = 0.08;

	/// The status bits of a mirror field line. See the file comment.
	enum MirrorLineStatus : int
	{
		MirrorMinimumOffMidplane = 1,
		MirrorMaximumOffThroat = 2
	};

	/// The labels a mirror family is served on: the five profile abscissae
	/// (meq::ProfileAbscissa) and the volume.
	enum class MirrorLabel
	{
		Psi,            ///< "Psi": 1 at the inner label, 0 at psi_bnd
		PsiN,           ///< "psi_n": 1 - Psi
		SqrtPsiN,       ///< "sqrt_psi_n"
		PoloidalFlux,   ///< "psi": the level, Wb/rad
		RMidplane,      ///< "R_midplane": where the line crosses z = 0, m
		Volume          ///< "V": the volume from the inner label, m^3
	};

	/// The names above, the ones the file and a front end use.
	/// @throws std::invalid_argument naming all six for any other.
	MirrorLabel mirrorLabelNamed( std::string const &name );
	char const *mirrorLabelName( MirrorLabel label );

	/**
	 * THE SAMPLES A LINE IS FITTED THROUGH, as a session freezes them
	 * (MirrorDecisions::samples): the traced points, the first and last a
	 * step beyond the line's ends so that they bracket them, each with the
	 * unit normal along which a later state's level set is rooted and the unit
	 * tangent that orients it, and how many fit samples each clipped segment
	 * carries. Rooted along fixed normals, a line's samples are a smooth
	 * function of the field, where a fresh trace's are not: its curvature-
	 * and element-controlled steps place them differently on every state
	 * (MEASUREMENTS.md M-SESSION-8).
	 */
	struct MirrorLineSamples
	{
		std::vector<double> radius;
		std::vector<double> z;
		std::vector<double> normalR;
		std::vector<double> normalZ;
		std::vector<double> tangentR;
		std::vector<double> tangentZ;
		/// Fit samples per clipped segment: one more segment than there are
		/// interior points, the clipped ends standing in for the outer two.
		std::vector<std::size_t> pieces;

		bool empty() const
		{
			return radius.empty();
		}
	};

	/// One field line between the throats.
	struct MirrorFieldLine
	{
		/// The labels.
		double psi = 0.0;          ///< the level, Wb/rad
		double normalisedFlux = 0.0;   ///< psi_N, 0 at the inner label
		double rMidplane = 0.0;    ///< R where the line crosses z = 0
		double volume = 0.0;       ///< V( psi ), m^3

		/// dV/dpsi, m^3 rad/Wb: sign( psi_bnd - psi_inner ) 2 pi int dl/B.
		double vPrime = 0.0;

		double length = 0.0;       ///< L_par, m
		double lengthLower = 0.0;  ///< the lower half's, s in [ -1, 0 ], m
		double lengthUpper = 0.0;  ///< the upper half's, s in [ 0, 1 ], m
		double rMax = 0.0;
		double rMin = 0.0;

		double bMidplane = 0.0;
		double bThroatLower = 0.0; ///< at z = -AxialEdge, s = -1
		double bThroatUpper = 0.0; ///< at z = +AxialEdge, s = 1
		double ratioLower = 0.0;   ///< bThroatLower/bMidplane
		double ratioUpper = 0.0;   ///< bThroatUpper/bMidplane

		int status = 0;            ///< MirrorLineStatus bits
		/// delta_line, the threshold the bits were read at: max( delta,
		/// fieldFitResidual/bMidplane ).
		double statusTolerance = 0.0;

		/// Provenance: the Chebyshev modes of the line's fit, its worst
		/// distance from the traced points (m), the worst | psi - level | of
		/// the trace, and the worst residual of B's fit (T).
		std::size_t modes = 0;
		/// Whether the fit's doubling ladder, run on this state, chooses
		/// `modes` again: read where a session froze the count
		/// (MirrorDecisions::modes), and true wherever the count was not
		/// frozen.
		bool modesHold = true;
		/// How many samples the fit is made through.
		std::size_t tracedPoints = 0;
		/// The samples, as MirrorDecisions::samples freezes them; and whether
		/// frozen ones still bracketed the line's ends on this state, so that
		/// they were used (true wherever none was given).
		MirrorLineSamples samples;
		bool samplesHold = true;
		/// Provenance of the line's remaining discrete choices, for an
		/// instrument to lay a departure beside: the element each sample was
		/// read in, and the segment of each end's polygon each clipped end
		/// lies on (-1 on a plane end).
		std::vector<int> sampleElements;
		int lowerEndSegment = -1;
		int upperEndSegment = -1;
		double fitDistance = 0.0;
		double worstResidual = 0.0;
		double fieldFitResidual = 0.0;

		/// At the family's s nodes: R, Z, B and dR/dV at fixed s.
		std::vector<double> radius;
		std::vector<double> z;
		std::vector<double> field;
		std::vector<double> dRdV;
	};

	/// A quantity of a line, for MirrorGeometry::at().
	using MirrorLineQuantity = std::function<double( MirrorFieldLine const & )>;

	/**
	 * THE NAMES, DEFINED ONCE: the `mirror` group of `_surfaces.nc`
	 * (meq::MirrorGeometryWriter) writes these columns under these names, and
	 * Run::mirrorSurfacesAt() serves them under the same, so the file and a
	 * front end cannot disagree about what a column is called.
	 */
	struct MirrorLineColumn
	{
		char const *name;
		char const *longName;
		char const *units;
		double ( *of )( MirrorFieldLine const & );
	};

	/// The per-line doubles, the six labels first in mirrorLabelName()'s
	/// spelling, then the geometry and the provenance.
	std::vector<MirrorLineColumn> const &mirrorLineColumns();

	/// The per-node arrays, ( line, s ).
	struct MirrorNodeColumn
	{
		char const *name;
		char const *longName;
		char const *units;
		std::vector<double> MirrorFieldLine::*member;
	};
	std::vector<MirrorNodeColumn> const &mirrorNodeColumns();

	/**
	 * THE s NODES: @a count of them, odd and at least 3, Chebyshev-Gauss-
	 * Lobatto points on each half, [ -1, 0 ] and [ 0, 1 ], ( count + 1 )/2 on
	 * each, sharing s = 0; -1, 0 and 1 exactly.
	 * @throws std::invalid_argument for an even count or one below 3.
	 */
	std::vector<double> mirrorNodes( std::size_t count );

	/// The integer columns' names, and the group's.
	inline constexpr char const *mirrorGroupName = "mirror";
	inline constexpr char const *mirrorStatusName = "status";
	inline constexpr char const *mirrorModesName = "modes";
	inline constexpr char const *mirrorNodeName = "s";

	/**
	 * THE EXTRACTION'S DISCRETE DECISIONS, which a session freezes
	 * (MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-1): which lines, how many s
	 * nodes, each line's Chebyshev mode count, and the samples each line is
	 * fitted through (MirrorLineSamples), the inner label's own line's (where V
	 * is measured from) among them. Each is otherwise derived
	 * from the field -- the line count from the band's width in elements,
	 * the node count from the largest mode count, each mode count by the fit's
	 * doubling ladder -- and a derived count that changes between two
	 * neighbouring states is a jump in the geometry. Frozen, a slot list of a
	 * fixed length (`nodes`) is MaNTA's to read, and the lines sit at the
	 * label points MaNTA asks for (`lines`), so no interpolation across lines
	 * is between them.
	 *
	 * An empty field is not yet decided: the extraction derives it.
	 */
	struct MirrorDecisions
	{
		/// psi_N of each line, ascending, in [ alpha, 1 - alpha ].
		std::vector<double> lines;
		/// s nodes per line, odd and at least 3; 0 derives it.
		std::size_t nodes = 0;
		/// Each line's Chebyshev modes, one per entry of `lines`; empty
		/// derives each by the ladder.
		std::vector<std::size_t> modes;
		/// The inner label's own line's modes, the line V is measured from;
		/// 0 derives it.
		std::size_t innerModes = 0;
		/// Each line's samples (MirrorLineSamples), one per entry of `lines`,
		/// and the inner label's line's; empty traces them afresh.
		std::vector<MirrorLineSamples> samples;
		MirrorLineSamples innerSamples;
		/// THE BAND'S COUNTS (meq::inverseBandFamily()): psi nodes, sigma
		/// nodes a domain and sigma domains of the field-aligned inverse
		/// equilibrium the lines are read off. 0 derives each, as the
		/// band's own options do; the first state's are frozen, so that the
		/// geometry's discretisation does not move between states.
		std::size_t bandPsiNodes = 0;
		std::size_t bandSigmaNodes = 0;
		std::size_t bandSigmaDomains = 0;
		/// AN INSTRUMENT: trace every line afresh on every state, its samples
		/// never frozen -- the extraction as it is without a session, kept so
		/// that what freezing them removes can be measured (M-SESSION-8).
		bool retrace = false;
		/// THE CONTROL FOR D9 ON THE LINES: B read from q_h's sampling
		/// (eq.at()'s), which jumps at element faces, in place of the
		/// continuous flux q~ the lines are traced on, which a run reads
		/// (the user's D9, 2026-11-22) -- kept so that what the continuous
		/// flux removes, and costs, can be measured (M-SESSION-8).
		bool fieldFromBrokenFlux = false;

		/// Whether every field the band's family reads is decided: the
		/// lines, the nodes along them and the band's three counts.
		bool complete() const
		{
			return !lines.empty() && nodes != 0 && bandPsiNodes != 0 && bandSigmaNodes != 0
			       && bandSigmaDomains != 0;
		}
	};

	/**
	 * THE FAMILY: lines at ascending psi_N in [ alpha, 1 - alpha ], every one
	 * carrying its values at the same s nodes.
	 */
	struct MirrorGeometry
	{
		double psiInner = 0.0;
		double psiBoundary = 0.0;
		double axialEdge = 0.0;
		double bandEdge = 0.0;     ///< alpha
		double statusThreshold = 0.0;  ///< delta

		/// The inner label's own line: where V is measured from, its
		/// Chebyshev modes, and whether its ladder chooses them
		/// (MirrorFieldLine::modesHold).
		double innerVolumeOffset = 0.0;
		std::size_t innerModes = 0;
		bool innerModesHold = true;
		MirrorLineSamples innerSamples;
		bool innerSamplesHold = true;

		/// WHERE THE LINES WERE READ OFF A BAND SOLVED AS A FIELD-ALIGNED
		/// INVERSE EQUILIBRIUM (meq::inverseBandFamily()), its counts: psi
		/// nodes, sigma nodes a domain, and sigma domains -- what a session
		/// freezes so that its geometry's discretisation does not move
		/// between states. Zero for a traced family (meq::extractMirrorGeometry()).
		std::size_t bandPsiNodes = 0;
		std::size_t bandSigmaNodes = 0;
		std::size_t bandSigmaDomains = 0;

		/// s at the nodes, ascending in [ -1, 1 ]: mirrorNodes().
		std::vector<double> s;

		std::vector<MirrorFieldLine> lines;

		std::size_t size() const { return lines.size(); }

		/// The decisions this family was extracted at, every field decided:
		/// its lines' psi_N, its node count and each line's modes.
		MirrorDecisions decisions() const;

		/// A line's value of @a label.
		static double label( MirrorFieldLine const &line, MirrorLabel label );

		/// Whether @a value of @a label lies within the family: between its
		/// first and last line, inclusive.
		bool covers( double value, MirrorLabel label ) const;

		/**
		 * @a of AT @a value OF @a label, by the family's monotone cubic in that
		 * label across lines (meq::monotoneCubicAt()): at a line's own label,
		 * that line's value exactly.
		 * @throws std::domain_error outside the family -- refused, not
		 *         extrapolated.
		 * @throws std::runtime_error if the label is not strictly monotone
		 *         across the lines, so that it names no line.
		 */
		double at( double value, MirrorLabel label, MirrorLineQuantity const &of ) const;

		/// The same for the per-node arrays: @a member's value at every s node.
		std::vector<double> nodesAt( double value, MirrorLabel label,
		                             std::vector<double> MirrorFieldLine::*member ) const;
	};
}

#endif // MEQ_MIRRORGEOMETRY_HPP
