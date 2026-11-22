#ifndef MEQ_MIRROREXTRACTION_HPP
#define MEQ_MIRROREXTRACTION_HPP

/*
 * A MIRROR FAMILY FROM A SOLVED FIELD. PYTHON-PLAN.md PY-5; the definitions
 * are MirrorGeometry.hpp's.
 *
 * THE BUILD, PER LINE. The line's midplane crossing is rooted on z = 0 inside
 * the caller's bracket; ContourTracer::traceOpen() traces it both ways from
 * there under an axial window holding the throats (setAxialWindow()); each
 * end is clipped onto the box's end -- the plane |z| = AxialEdge, or the
 * polygon a box's ends fitted to the field are -- by a Newton in R along the
 * end on the level set itself; and the
 * clipped points are fitted by meq::fitOpenSurface() twice -- first against
 * the trace's own Hermite arc length, then against the arc length of that
 * fit, so that the parameter of the second is the curve's normalised arc
 * length to the fit's accuracy rather than to the trace's step. L_par is that
 * second arc length. The mode count is the first rung of a doubling ladder
 * whose successor does not halve the fit's worst distance from the traced
 * points -- where the fit meets the discrete curve's own resolution -- unless
 * the caller names one.
 *
 * EVERY INTEGRAL IS PANELLED ON THE TRACE'S SEGMENTS, each by a Gauss rule:
 * B is read from the caller's MirrorField, which in a run is the continuous
 * flux q~ the lines are traced on (D9 for the lines), continuous with kinks at
 * element faces, so the panels' breaks at the trace's points keep a kink off
 * each rule's interior no better than a global rule would; a field with
 * jumps, as q_h's sampling is, makes every Gauss point that crosses a face a
 * jump in the integral (MEASUREMENTS.md M-SESSION-8).
 *
 * THE PARAMETER. The fit's own parameter is sigma, the whole line's
 * normalised arc length in [ 0, 1 ]; the midplane is sigma_0, where the
 * fit's Z vanishes; and s is sigma mapped linearly on each half,
 * sigma = sigma_0 ( 1 + s ) for s <= 0 and sigma_0 + s ( 1 - sigma_0 ) for
 * s >= 0, so that each half is normalised by its own arc length.
 *
 * dR/dV AT FIXED s is the line's normal displacement per unit psi,
 * N = grad psi/| grad psi |^2, plus the slide along it that keeps s fixed.
 * Under a displacement N + c t, t the unit tangent towards the upper throat
 * and c an arc length per unit psi, the arc length from the lower throat
 * moves by E( l ) + c( l ) - c( 0 ), E( l ) the integral of - N . kappa
 * along the line -- the stretch of arc length under the normal displacement.
 * THREE POINTS ARE PINNED, not two: each throat to its end, and the point
 * s = 0 to z = 0, since s = 0 is the midplane on every line. Each pin keeps
 * the point on its curve, of normal n -- ( 0, 1 ) on a plane, ( - g', 1 ) on
 * an end z = g( R ) -- so it is ( N + c t ) . n = 0, and with
 * c_e = - ( N . n )/( t . n ) at the lower throat, the midplane and the
 * upper throat (e = 0, m, L), and E_m = E( l_0 ), E_L = E( L ),
 *
 *     s <= 0:  c = c_0 - E( l ) + ( 1 + s )( E_m + c_m - c_0 ),
 *     s >= 0:  c = c_m - ( E( l ) - E_m ) + s ( E_L - E_m + c_L - c_m ),
 *
 * each half's length then moving by its own end terms and s holding its
 * ratio on that half. dR/dV = ( N_R + c t_R )/V'. On an up-down symmetric
 * line c_m and the slide at the midplane vanish and this is the whole-line
 * normalisation's; on any other line the midplane pin is what keeps s = 0
 * on z = 0 as psi moves.
 */

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "MirrorGeometry.hpp"

namespace meq
{
	class ContourTracer;

	/// The poloidal field at points: B_R and B_Z at each ( R, z ), in the
	/// caller's sampling. Every point it is handed is inside the box.
	using MirrorField = std::function<void( std::vector<double> const &radius,
	                                        std::vector<double> const &z,
	                                        std::vector<double> &bR,
	                                        std::vector<double> &bZ )>;

	/// A box's end as a polygon in ( R, z ), R increasing from the axis: the
	/// end is z = g( R ), linear between vertices and held level beyond the
	/// last (meq::ThroatPolygon's vertices, as the mesh's ends are).
	struct MirrorEnd
	{
		std::vector<double> radius;
		std::vector<double> z;
	};

	/// What to build. A zero count or tolerance is DERIVED, as each says.
	struct MirrorGeometryOptions
	{
		/// The throat, |z| = axialEdge. Required, positive.
		double axialEdge = 0.0;

		/// THE ENDS THE LINES RUN BETWEEN. Empty: the planes z = -+axialEdge.
		/// Given: the box's ends fitted to the field, the polygons the mesh
		/// carries as element faces and the solve bounds its source by
		/// (meq::throatPolygonsOf()), each starting on the axis at
		/// z = -+axialEdge. A line is clipped onto its end, and each throat
		/// node is pinned to its end in dR/dV.
		std::optional<MirrorEnd> lowerEnd;
		std::optional<MirrorEnd> upperEnd;

		/// alpha: the lines span psi_N in [ alpha, 1 - alpha ]. In ( 0, 1/2 ).
		double bandEdge = mirrorBandEdgeDefault;

		/// The R bracket on z = 0 holding every line's crossing, the inner
		/// label's included. Required, low < high.
		double midplaneLow = 0.0;
		double midplaneHigh = 0.0;

		/// The solve's polynomial degree k, which the defaults below are
		/// derived from. Required, at least 1.
		int polynomialDegree = 0;

		/// Lines, evenly spaced in psi_N. Derived: ( k + 1 ) per element the
		/// band spans on the midplane, plus one -- the family resolving what
		/// the discretisation does.
		std::size_t lines = 0;
		/// THE LINES AT GIVEN LABELS: psi_N of each, strictly ascending in
		/// [ alpha, 1 - alpha ], in place of `lines` evenly spaced -- a
		/// transport code's own label points (MirrorDecisions::lines). At
		/// least two; empty takes `lines`.
		std::vector<double> lineLabels;
		/// EACH LINE'S MODE COUNT, given: one per line, in place of `modes`
		/// and of each line's ladder (MirrorDecisions::modes). Each line
		/// still runs its ladder, and records whether it would choose the
		/// count it is given (MirrorFieldLine::modesHold). Empty takes
		/// `modes`.
		std::vector<std::size_t> lineModes;
		/// The inner label's own line's mode count, given, the line V is
		/// measured from (MirrorDecisions::innerModes); 0 takes `modes`.
		std::size_t innerModes = 0;
		/// EACH LINE'S SAMPLES, given (MirrorDecisions::samples): one per
		/// line, each rooted on this field's level set along its frozen
		/// normals in place of a fresh trace, and the inner label's line's.
		/// Where a frozen set no longer brackets its line's ends the line is
		/// traced afresh and says so (MirrorFieldLine::samplesHold). Empty
		/// traces every line.
		std::vector<MirrorLineSamples> lineSamples;
		MirrorLineSamples innerSamples;

		/// s nodes per line, odd: Chebyshev-Gauss-Lobatto points on each
		/// half, sharing s = 0 (meq::mirrorNodes()). Derived: 2 M - 1, M the
		/// largest mode count of any line's fit, so that each half carries M
		/// nodes and they determine the fit, a polynomial of degree M - 1 in
		/// s on each half.
		std::size_t nodes = 0;

		/// Chebyshev modes of each line's fit. Derived per line, as the file
		/// comment says.
		std::size_t modes = 0;

		/// Gauss points per panel. Derived: k + 2.
		int quadraturePoints = 0;

		/// delta: a status bit is set where its ratio is below 1 - delta, in
		/// [ 0, 1 ), with each line's B fit's worst residual relative to B at
		/// the midplane as a floor under it (MirrorGeometry.hpp). 0 reads the
		/// bits at that floor alone.
		double statusTolerance = mirrorStatusThresholdDefault;
	};

	/// The derived defaults, exposed so that a caller can say what it ran at.
	int mirrorQuadraturePoints( int polynomialDegree );

	/**
	 * The family on psi_N in [ alpha, 1 - alpha ] between @a psiInner and
	 * @a psiBoundary, from the field @a tracer traces and @a field samples.
	 * The tracer is copied, and its copy given the throats as its axial
	 * window; the caller's is not changed.
	 *
	 * @throws std::invalid_argument for an option out of range.
	 * @throws std::runtime_error where a line cannot be built as defined --
	 *         its crossing is not in the bracket, its trace does not run from
	 *         one throat plane to the other, or a fit fails -- naming the
	 *         line. A family is whole or absent.
	 */
	MirrorGeometry extractMirrorGeometry( ContourTracer const &tracer, MirrorField const &field,
	                                      double psiInner, double psiBoundary,
	                                      MirrorGeometryOptions const &options );
}

#endif // MEQ_MIRROREXTRACTION_HPP
