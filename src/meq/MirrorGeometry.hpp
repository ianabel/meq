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
 *   * Each line is parametrised by its normalised arc length s in [ 0, 1 ],
 *     s = 0 at the lower throat: R( psi, s ), Z( psi, s ), B( psi, s ).
 *   * Per line: L_par, the arc length between the throats; R_max and R_min
 *     along it; B at the midplane z = 0 and at each throat; the mirror ratio,
 *     the throat's B over the midplane's, at each end; and a status code.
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
 * Bit MirrorMinimumOffMidplane: B's minimum along the line is below its value
 * at the midplane by more than the tolerance -- a diamagnetic well, or a
 * field with a bump at z = 0. Bit MirrorMaximumOffThroat: on either half of the
 * line, between the midplane and a throat, B's maximum exceeds that throat's
 * value by more than the tolerance -- the throat sits beyond the coil's peak.
 * Where neither bit is set the mirror ratio at each end is B_max/B_min on that
 * half. Both are read off a Chebyshev fit of B( s ), at the line's own mode
 * count, rather than off the raw samples, whose element-face jumps would read
 * as extrema; and the tolerance, relative to B at the midplane, is by default
 * that fit's own worst residual at its samples -- the resolution below which
 * "the same" cannot be told apart -- or the caller's.
 */

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace meq
{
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
		double rMax = 0.0;
		double rMin = 0.0;
		double sMidplane = 0.0;    ///< s where the line crosses z = 0

		double bMidplane = 0.0;
		double bThroatLower = 0.0; ///< at z = -AxialEdge, s = 0
		double bThroatUpper = 0.0; ///< at z = +AxialEdge, s = 1
		double ratioLower = 0.0;   ///< bThroatLower/bMidplane
		double ratioUpper = 0.0;   ///< bThroatUpper/bMidplane

		int status = 0;            ///< MirrorLineStatus bits
		double statusTolerance = 0.0;  ///< the one the bits were read at, relative to bMidplane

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

	/// The integer columns' names, and the group's.
	inline constexpr char const *mirrorGroupName = "mirror";
	inline constexpr char const *mirrorStatusName = "status";
	inline constexpr char const *mirrorModesName = "modes";
	inline constexpr char const *mirrorNodeName = "s";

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

		/// The inner label's own line: where V is measured from.
		double innerVolumeOffset = 0.0;

		/// s at the nodes, ascending in [ 0, 1 ]: Chebyshev-Gauss-Lobatto
		/// points mapped there.
		std::vector<double> s;

		std::vector<MirrorFieldLine> lines;

		std::size_t size() const { return lines.size(); }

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
