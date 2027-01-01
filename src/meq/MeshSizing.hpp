#ifndef MEQ_MESHSIZING_HPP
#define MEQ_MESHSIZING_HPP

/*
 * A MIRROR'S MESH SIZED FROM ITS OWN SOURCE, BEFORE THE SOLVE: MESH-SIZING-PLAN.md,
 * `[mesh.generate] SizeFromSource`.
 *
 * HDG at degree k leaves psi_h a local error h^( k+2 ) | D^( k+2 ) psi |, and
 * two of those derivatives are the source, so the sizes that spread the error
 * evenly are
 *
 *     h = ( tau span/| D^k G | )^( 1/( k+2 ) ),   | D^k G | = | G |/l^k,
 *     l^2 = | G |/| D^2 G |,
 *
 * G = -Delta* psi the source as the operator sees it. startingSource() reads G
 * off the CONFIGURED source on the VACUUM's flux, the coils' own field, so no
 * solve is needed and `meq --mesh-command` can answer from the file alone.
 * meshSizes() is the rule and knows nothing of where G came from.
 *
 * MFEM-free, and host work: like all of meshing it runs before any Device is
 * configured. The point loops are threaded with the same bits at every count.
 */

#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

namespace meq
{
	class Configuration;

	/// The source on a uniform grid from R = 0 and @a zMin, stored by rows of R:
	/// `source[ j*radii + i ]` at ( i spacing, zMin + j spacing ).
	struct SizingField
	{
		double spacing = 0.0;
		double zMin = 0.0;
		std::size_t radii = 0;
		std::size_t heights = 0;
		std::vector<double> source;
		/// Whether the point carries plasma: where the gap bounds the size.
		std::vector<char> inside;
		/// The distance in R between the two labels, by row.
		std::vector<double> gap;
		/// The flux between the labels, signed.
		double span = 0.0;
		/// Whether the gauge reads its crossings off z = 0. It integrates q_h
		/// along that line, and the crossings enter F. A derivative of the
		/// error h^( k+2 ) | D^k G | is ( k+2 )/h of it, over the gap, so the
		/// line's elements take ( tau span/( ( k+2 ) | D^k G | gap ) )^( 1/( k+1 ) )
		/// where that is less.
		bool readsMidplane = false;
		/// The length G is smoothed over, which is also the least size: a
		/// table's knots and G's jump at a label have no second derivative.
		double smoothing = 0.0;
	};

	struct MeshSizingRule
	{
		/// The polynomial degree k, at least 1.
		int degree = 1;
		/// tau, a fraction of the span: meshSizingTolerance().
		double tolerance = 0.0;
		/// The size where there is no source, `[mesh.generate] Size`.
		double outerSize = 0.0;
		/// The disc's radius, `[mesh.generate] Radius`: what the table covers.
		double radius = 0.0;
		/// The size's largest change per unit distance. Past about 0.5 the
		/// mesher's triangles degrade.
		double growth = 0.4;
	};

	/// Sizes on a uniform grid over the disc, R in [ 0, radius ] and z in
	/// [ -radius, radius ].
	struct MeshSizeTable
	{
		double spacing = 0.0;
		double zMin = 0.0;
		std::size_t radii = 0;
		std::size_t heights = 0;
		std::vector<double> size;
		/// Whether the rule asked for less than the least size anywhere: the
		/// tolerance is then not reached there at this degree.
		bool floorReached = false;
		/// How many triangles of these sizes fill the half disc.
		double elements = 0.0;

		/// Bilinear, and held at the edge outside.
		double at( double radius, double z ) const;
		/// Of the sizes as written, in hex.
		std::string digest() const;
		/// The table as `halfdisc.py --size-table` reads it, @a notes first as
		/// comments, which the generator prints.
		void write( std::ostream &out, std::vector<std::string> const &notes ) const;
	};

	/// The rule. @throws std::invalid_argument for a field or a rule that is
	/// not finite, positive or of the stated shape.
	MeshSizeTable meshSizes( SizingField const &field, MeshSizingRule const &rule );

	/// tau for an error of psi of @a target of the span at degree @a degree,
	/// calibrated on five mirrors at degrees 2 to 5 with a margin of 2 on the
	/// error (MESH-SIZING-PLAN.md section 5).
	/// @throws std::invalid_argument below degree 2.
	double meshSizingTolerance( double target, int degree );

	/**
	 * THE CONFIGURED SOURCE ON THE VACUUM'S FLUX. psi is the [[coils]]' field,
	 * the labels its values at [boundary.electrode] and [boundary.limiter], and
	 * a midplane gauge's crossing its own. Under [source.anisotropy] G carries
	 * the operator's Delta, at the vacuum's B:
	 * ( F - grad Delta . grad psi )/( 1 - Delta ).
	 *
	 * @throws ConfigError where the source does not evaluate there, naming why.
	 */
	SizingField startingSource( Configuration const &config );

	/// The rule on startingSource(), at the configuration's degree, target,
	/// Size and Radius.
	MeshSizeTable meshSizes( Configuration const &config );

	/// What the table's comments say of a configuration's sizes.
	std::vector<std::string> meshSizeNotes( Configuration const &config, MeshSizeTable const &table );
}

#endif
