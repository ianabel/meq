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
 *     abscissae (meq::ProfileAbscissa) -- and V. Each is its own column but
 *     R_midplane, whose column is R_mid (MaNTA's R_midplane is another
 *     radius, the midplane gauge's crossing); "R_mid" asks for it too.
 *
 * B IS THE POLOIDAL FIELD, and with g = 0 it is the field: a box run with a
 * toroidal field is refused (meq::Run).
 *
 *
 * THE STATUS CODE
 * ---------------
 *
 * Each of the first two bits claims that a ratio of two field strengths along
 * the line is below one, and claims it only below 1 - delta, delta a threshold
 * (MirrorGeometryOptions::statusTolerance, by default
 * mirrorStatusThresholdDefault) with the fit's resolution as a floor under it:
 * the line reads its bits at delta_line = max( delta, r/B_midplane ), r the
 * worst residual of B's fit.
 *
 * Bit MirrorNotOneWell carries no threshold: between the throats B does not
 * have exactly one minimum, or R exactly one maximum, whatever another's
 * depth. A particle's potential along the line is mu B + q phi
 * - m Omega^2 R^2/2, a bounce average is refused by a second well of it of any
 * depth, and phi needs no reading of its own: with every species isotropic it
 * is a function of R at fixed psi, rising with R^2. Read by
 * meq::inverseBandFamily() off the line as it is served; a traced family
 * (meq::extractMirrorGeometry()) does not read it.
 *
 * Bit MirrorMinimumOffMidplane: B_min/B_midplane < 1 - delta_line, B_min the
 * least B along the line -- a diamagnetic well, or a field with a bump at
 * z = 0. Bit MirrorMaximumOffThroat: on either half, between the midplane and
 * a throat, B_throat/B_max < 1 - delta_line, B_max that half's greatest B --
 * the throat sits beyond the coil's peak. Where neither bit is set the
 * mirror ratio at each end is B_max/B_min on that half to within delta_line.
 * Every bit is read off a Chebyshev fit of B along the line and not off the raw
 * samples, whose element-face jumps would read as extrema.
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

	/// The status bits of a mirror field line. See the file comment.
	enum MirrorLineStatus : int
	{
		MirrorMinimumOffMidplane = 1,
		MirrorMaximumOffThroat = 2,
		MirrorNotOneWell = 4
	};

	/// The labels a mirror family is served on: the five profile abscissae
	/// (meq::ProfileAbscissa) and the volume.
	enum class MirrorLabel
	{
		Psi,            ///< "Psi": 1 at the inner label, 0 at psi_bnd
		PsiN,           ///< "psi_n": 1 - Psi
		SqrtPsiN,       ///< "sqrt_psi_n"
		PoloidalFlux,   ///< "psi": the level, Wb/rad
		RMidplane,      ///< "R_midplane", or "R_mid", its column: where the line crosses z = 0, m
		Volume          ///< "V": the volume from the inner label, m^3
	};

	/// The names above, the ones the file and a front end use.
	/// @throws std::invalid_argument naming all six for any other.
	MirrorLabel mirrorLabelNamed( std::string const &name );
	char const *mirrorLabelName( MirrorLabel label );

	/// One field line between the throats.
	struct MirrorFieldLine
	{
		/// The labels.
		double psi = 0.0;          ///< the level, Wb/rad
		double normalisedFlux = 0.0;   ///< psi_N, 0 at the inner label
		double rMidplane = 0.0;    ///< R where the line crosses z = 0
		/// dR_mid/dpsi, the band map's own: R_psi + R_sigma sigma_0' at the
		/// midplane, the s = 0 node's radiusPrime to the bit (M-611). The
		/// band's family fills it (meq::inverseBandFamily()); the traced
		/// extraction leaves it zero.
		double rMidplanePrime = 0.0;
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
		double fitDistance = 0.0;
		double worstResidual = 0.0;
		double fieldFitResidual = 0.0;

		/// At the family's s nodes: R, Z, B and dR/dV at fixed s.
		std::vector<double> radius;
		std::vector<double> z;
		std::vector<double> field;
		std::vector<double> dRdV;

		/*
		 * THE LINE'S DERIVATIVES ACROSS LINES, which MaNTA's mirror case reads
		 * as x-derivatives (each times dpsi/dx), every one per unit psi. All
		 * but dV'/dpsi are the psi-derivative of the value served, the band's
		 * map read exactly (the user's choice, MEASUREMENTS.md M-605);
		 * dV'/dpsi is the equation's, which is V''s slope to the band's own
		 * truncation and holds on the label lines (M-826). The band's family fills
		 * them (meq::inverseBandFamily()); the traced extraction leaves the
		 * scalars zero and the arrays empty. dRdV above is q~'s, the file's
		 * column (M-591), and not these.
		 */
		/// dV'/dpsi, m^3 rad^2/Wb^2.
		double vPrimePrime = 0.0;
		/// dL_lower/dpsi and dL_upper/dpsi, m rad/Wb.
		double lengthLowerPrime = 0.0;
		double lengthUpperPrime = 0.0;
		/// At the s nodes, at fixed s: dR/dpsi and dZ/dpsi, X_psi + X_sigma
		/// dsigma_j/dpsi off the map, and dB/dpsi, grad| B | . ( dR, dZ )/dpsi.
		std::vector<double> radiusPrime;
		std::vector<double> zPrime;
		std::vector<double> fieldPrime;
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
	/// spelling but R_midplane's, whose column is "R_mid", then the geometry
	/// and the provenance.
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
	 * THE MIRROR GEOMETRY'S DISCRETE DECISIONS, which a session freezes
	 * (MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-1): which lines, how many s
	 * nodes along each, and the counts of the band they are read off
	 * (meq::inverseBandFamily()). Each is otherwise derived -- the line count
	 * from [output]'s MirrorLineCount, the band's counts by its refinement
	 * ladder -- and a derived count that changes between two neighbouring
	 * states is a jump in the geometry. Frozen, a slot list of a fixed length
	 * (`nodes`) is MaNTA's to read, and the lines sit at the label points
	 * MaNTA asks for (`lines`), so no interpolation across lines is between
	 * them.
	 *
	 * An empty field is not yet decided: the first state derives it.
	 */
	struct MirrorDecisions
	{
		/// psi_N of each line, ascending, in [ alpha, 1 - alpha ].
		std::vector<double> lines;
		/// psi_N OF THE LINES READ FOR THEIR VALUES ONLY, ascending, in
		/// [ alpha, 1 - alpha ]: a transport code's output points that are
		/// none of `lines` (MaNTA's OutputPoints). Extracted at every state
		/// beside `lines`, at the same counts, and never among the family
		/// tangent's or a response's lines, so no derivative is assembled
		/// for them. Empty for none; not a decision the first state makes.
		std::vector<double> outputLines;
		/// s nodes per line, odd and at least 3; 0 derives it.
		std::size_t nodes = 0;
		/// THE BAND'S COUNTS (meq::inverseBandFamily()): psi nodes, sigma
		/// nodes a domain and sigma domains of the field-aligned inverse
		/// equilibrium the lines are read off. 0 derives each, as the
		/// band's own options do; the first state's are frozen, so that the
		/// geometry's discretisation does not move between states.
		std::size_t bandPsiNodes = 0;
		std::size_t bandSigmaNodes = 0;
		std::size_t bandSigmaDomains = 0;
		/// The band's elements in psi, where it has more than one: their
		/// interior edges, psi_N ascending inside ( 0, 1 ), and bandPsiNodes is
		/// each element's nodes (InverseBandOptions::psiEdges). Frozen with
		/// the counts; empty for one domain.
		std::vector<double> bandPsiEdges;
		/// The degree of B's fit along each line (MirrorGeometry::
		/// fieldDegree). 0 derives it, from the first state's noise.
		std::size_t fieldDegree = 0;
		/// Whether every field the band's family reads is decided: the
		/// lines, the nodes along them, the band's three counts and the
		/// degree of B's fit.
		bool complete() const
		{
			return !lines.empty() && nodes != 0 && bandPsiNodes != 0 && bandSigmaNodes != 0
			       && bandSigmaDomains != 0 && fieldDegree != 0;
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

		/// The inner label's own line: where V is measured from.
		double innerVolumeOffset = 0.0;

		/// WHERE THE LINES WERE READ OFF A BAND SOLVED AS A FIELD-ALIGNED
		/// INVERSE EQUILIBRIUM (meq::inverseBandFamily()), its counts: psi
		/// nodes, sigma nodes a domain, and sigma domains -- what a session
		/// freezes so that its geometry's discretisation does not move
		/// between states. Zero for a traced family (meq::extractMirrorGeometry()).
		std::size_t bandPsiNodes = 0;
		std::size_t bandSigmaNodes = 0;
		std::size_t bandSigmaDomains = 0;
		/// Its elements' interior edges in psi_N, bandPsiNodes then an
		/// element's; empty for one domain.
		std::vector<double> bandPsiEdges;
		/// The band's Newton steps at those counts (its last rung's): what a
		/// start from the last state's band saves ([output]
		/// MirrorBandWarmStart). Zero for a traced family.
		std::size_t bandNewtonSteps = 0;
		/// The degree of B's fit along each line (BandFamilyOptions::
		/// fieldDegree); zero where B is off the band's map or traced.
		std::size_t fieldDegree = 0;

		/// s at the nodes, ascending in [ -1, 1 ]: mirrorNodes().
		std::vector<double> s;

		std::vector<MirrorFieldLine> lines;

		std::size_t size() const { return lines.size(); }

		/// The decisions this family was read at, every field decided: its
		/// lines' psi_N, its node count, the band's counts and B's degree.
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
