#ifndef MEQ_THROATPOLYGON_HPP
#define MEQ_THROATPOLYGON_HPP

#include <functional>
#include <optional>
#include <vector>

#include "ConductorField.hpp"

namespace meq
{
	/**
	 * THE END OF A MIRROR'S BOX, FITTED TO THE FIELD (EDGE-NEWTON-PLAN.md
	 * section 1.9, assumption 2). The box is cut axially at its throat, and the
	 * cut's faces should have the magnetic field as close to their normal as
	 * the mesh can make it, so that the field lines crossing the end cross it
	 * squarely. A curve whose normal is the field is a curve whose tangent is
	 * grad psi: the field-perpendicular line, an orthogonal trajectory of the
	 * vacuum's flux surfaces, which in a current-free region is a level set of
	 * the field's scalar potential. Integrated from the throat on the axis,
	 * ( 0, z_throat ), where by symmetry it leaves radially, out to the mesh's
	 * arc of radius @a radius, along the conductors' vacuum field.
	 *
	 * THE END IS A POLYGON OF STRAIGHT FACES, NOT A CURVED BOUNDARY: its
	 * vertices are on the curve and the mesher puts element faces between
	 * them. A vertex is placed when the arc since the last one reaches the
	 * local mesh size, or when the curve has turned by half the face angle
	 * since it, a step never taking the turning past the face angle -- a
	 * chord is off its arc's tangent anywhere on it by at most the arc's
	 * turning -- so straight runs take the mesh's own faces and bends take
	 * more.
	 *
	 * WHERE THE FIELD IS WEAK the direction is undetermined (a null inside a
	 * winding pack, between two filaments at the pack's midplane): below
	 * weakField of the field at the throat on the axis the curve keeps the
	 * direction it had.
	 *
	 * MFEM-free, like ConductorField: the driver's `meq --mesh-command` emits
	 * the polygon to the mesh generator, and the same function is what the
	 * tests measure.
	 */
	struct ThroatPolygonOptions
	{
		/// The largest angle, radians, a face may make with the curve's
		/// tangent at its ends. Derived: the mesh size at the throat over the
		/// arc's radius, the angle one such face subtends on the mesh's own
		/// arc -- the polygon fits the throat as finely as the mesh resolves
		/// its outer boundary.
		std::optional< double > faceAngle;
		/// The integration's local position error, relative to the local mesh
		/// size. Derived: sqrt( epsilon ).
		std::optional< double > tolerance;
		/// The field fraction, of |B| at ( 0, z_throat ), below which the
		/// direction is held. Derived: sqrt( tolerance ).
		std::optional< double > weakField;
		/// The radius beyond which the end leaves the field and runs straight,
		/// along its last tangent, to the arc. Unset follows the field all the
		/// way, which reaches the arc only where nothing bends the line round a
		/// conductor: the field-perpendicular line passes through a winding's
		/// null and, beyond it, circles the conductor as the field lines do.
		/// meq::throatPolygonsOf() sets it to the plasma box's outer radius,
		/// `[mesh.generate] PlasmaRMax`: the plasma crosses the end inside it,
		/// and beyond it the end need only be faces.
		std::optional< double > followTo;
	};

	struct ThroatPolygon
	{
		/// The vertices, from ( 0, z_throat ) EXACTLY to a point on the arc
		/// EXACTLY at the radius asked for, R increasing.
		std::vector< double > radius;
		std::vector< double > z;
		/// The parameters in force, derived or given.
		double faceAngle = 0.0;
		double tolerance = 0.0;
		double weakField = 0.0;
		/// The integration steps taken, and how many held their direction in
		/// a weak field.
		int steps = 0;
		int heldSteps = 0;
		/// The vertex where the end leaves the field for its straight run to
		/// the arc; the last vertex where it follows the field throughout.
		std::size_t followedTo = 0;
	};

	/**
	 * @param field      the conductors' vacuum field (poloidalField()).
	 * @param zThroat    the throat on the axis.
	 * @param arcRadius  the mesh's arc, where the polygon ends.
	 * @param meshSize   the local target element size at ( R, z ).
	 * @throws std::invalid_argument for a throat outside the arc, a mesh size
	 *         or option that is not positive, a field that vanishes at the
	 *         throat, or a curve that turns back towards the axis (R must
	 *         increase along it: the box's membership reads z against R).
	 * @throws std::runtime_error when the curve does not reach the arc within
	 *         the step budget, a hundred times the arc's length over the
	 *         smallest step the tolerance allows.
	 */
	ThroatPolygon throatPolygon( ConductorField const &field, double zThroat, double arcRadius,
	                             std::function< double( double, double ) > const &meshSize,
	                             ThroatPolygonOptions const &options = {} );

	/**
	 * Which side of the polygon ( @a radius, @a z ) lies on: positive above
	 * it, negative below, z less the polygon's z at that R, the polygon held
	 * level beyond its last vertex. The mesh generator and the tests tell the
	 * box's elements by it.
	 */
	double aboveThroatPolygon( ThroatPolygon const &polygon, double radius, double z );

	/// The element attribute tools/mesh/halfdisc.py gives the vacuum beyond a
	/// box's end polygons (--throat-polygon): the elements the solver keeps
	/// the box's source off. The same number as halfdisc.py's
	/// BEYOND_THROAT_ATTRIBUTE.
	inline constexpr int beyondThroatAttribute = 40;
}

#endif
