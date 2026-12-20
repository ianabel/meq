#ifndef MEQ_THROATPOLYGON_HPP
#define MEQ_THROATPOLYGON_HPP

#include <vector>

namespace meq
{
	/**
	 * THE END OF A MIRROR'S BOX, MESHED (EDGE-NEWTON-PLAN.md section 1.9,
	 * assumption 2): the plane z = z_end, from the axis to the mesh's arc, as
	 * a polygon of element faces. The generator (tools/mesh/halfdisc.py
	 * --throat-polygon) puts element faces along it and tags the vacuum beyond
	 * it meq::beyondThroatAttribute, so the box is bounded axially by element
	 * and no element straddles its end, inside the plasma box or out to the
	 * arc. The ends are planes, not fitted to the field: the field crosses
	 * them within 0.11 degrees of their normal where the plasma does on the
	 * shipped mirrors, and a plane has no vertex for the inverse band's lines
	 * to meet, so the band's psi spectra decay geometrically to its ends
	 * (MEASUREMENTS.md M-691).
	 */
	struct ThroatPolygon
	{
		/// The vertices, from ( 0, z_end ) EXACTLY to a point on the arc
		/// EXACTLY at the radius asked for, R increasing.
		std::vector< double > radius;
		std::vector< double > z;
	};

	/**
	 * The plane z = @a zEnd as an end polygon: ( 0, zEnd ), ( plasmaRMax,
	 * zEnd ), where the plasma box's outer side meets it, and the arc of
	 * radius @a arcRadius at zEnd. MFEM-free: the driver's `meq
	 * --mesh-command` emits it to the generator, and the same function is
	 * what the tests read.
	 * @throws std::invalid_argument for an end outside the arc, or a
	 *         plasmaRMax not strictly between the axis and the arc at zEnd.
	 */
	ThroatPolygon throatPlane( double zEnd, double plasmaRMax, double arcRadius );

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
