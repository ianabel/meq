#ifndef MEQ_MIRROREXTRACTION_HPP
#define MEQ_MIRROREXTRACTION_HPP

/*
 * A MIRROR FAMILY FROM A SOLVED FIELD. PYTHON-PLAN.md PY-5; the definitions
 * are MirrorGeometry.hpp's.
 *
 * THE BUILD, PER LINE. The line's midplane crossing is rooted on z = 0 inside
 * the caller's bracket; ContourTracer::traceOpen() traces it both ways from
 * there under an axial window at the throats (setAxialWindow()); each end is
 * clipped onto its plane by a Newton in R on the level set itself; and the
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
 * B is read from the caller's MirrorField, which in a run is the sampling
 * eq.at() uses, and that field is discontinuous across element faces, so a
 * global rule would integrate its jumps as though they were the function.
 *
 * dR/dV AT FIXED s is the line's normal displacement per unit psi,
 * grad psi/| grad psi |^2, plus the slide along it that keeps s fixed: the
 * stretch of arc length under that displacement, - N . kappa integrated along
 * the line, and the shift of each end along its line back onto its plane.
 * With N = grad psi/| grad psi |^2, t the unit tangent and E( sigma ) the
 * integral of - N . kappa,
 *
 *     dx/dpsi |_s = N + c( s ) t,
 *     c( s ) = s [ N_z/t_z |_0 + E( L ) - N_z/t_z |_L ] - N_z/t_z |_0 - E( s L ),
 *
 * and dR/dV = ( dR/dpsi |_s )/V'.
 */

#include <cstddef>
#include <functional>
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

	/// What to build. A zero count or tolerance is DERIVED, as each says.
	struct MirrorGeometryOptions
	{
		/// The throat, |z| = axialEdge. Required, positive.
		double axialEdge = 0.0;

		/// alpha: the lines span psi_N in [ alpha, 1 - alpha ]. In ( 0, 1/2 ).
		double bandEdge = 0.05;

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

		/// s nodes per line, Chebyshev-Gauss-Lobatto points on [ 0, 1 ].
		/// Derived: the largest mode count of any line's fit, the nodes then
		/// determining the fit.
		std::size_t nodes = 0;

		/// Chebyshev modes of each line's fit. Derived per line, as the file
		/// comment says.
		std::size_t modes = 0;

		/// Gauss points per panel. Derived: k + 2.
		int quadraturePoints = 0;

		/// The status tolerance, relative to B at the midplane. Derived per
		/// line: the worst residual of B's fit.
		double statusTolerance = 0.0;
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
