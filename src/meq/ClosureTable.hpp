#ifndef MEQ_CLOSURETABLE_HPP
#define MEQ_CLOSURETABLE_HPP

#include "Anisotropy.hpp"

#include <iosfwd>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace meq
{
	/**
	 * A TABLE f( Psi, |z| ) OF A KINETIC CLOSURE, C^2 (ANISOTROPY-PLAN.md
	 * AN-6e): the tensor-product not-a-knot cubic spline through values at any
	 * increasing knots, which is FITPACK's interpolating bicubic and so
	 * scipy's RectBivariateSpline( Psi, z, f, s = 0 ): two codes handed one
	 * table read one function.
	 *
	 * IN |z|, AND THE FIRST z KNOT IS ZERO: a mirror's closure is a function
	 * of the distance along the line from z = 0 with a slope there, so f has a
	 * corner across z = 0 and a mesh needs element faces along it.
	 *
	 * Psi is MEQ's, 1 at the inner label and 0 at the outer, or whatever
	 * variable the caller reads it in. Psi outside the knots is clamped to the
	 * nearer end, with zero slopes in Psi; past the last z knot f is zero.
	 *
	 * MFEM-free. Reentrant: immutable once built.
	 */
	class ClosureTable
	{
		public:
			/// f and its derivatives at a point: d/dPsi, d2/dPsi2 and d/dz, the
			/// last in z itself, odd across z = 0 and the z > 0 side's on it.
			struct Point
			{
				double value = 0.0;
				double slope = 0.0;
				double curvature = 0.0;
				double axialSlope = 0.0;
			};

			/// @param psi     at least four increasing knots.
			/// @param height  at least four increasing knots in |z|, the first 0.
			/// @param values  f at ( psi[ i ], height[ j ] ), at i*height.size() + j.
			/// @throws std::invalid_argument for anything else, or a non-finite entry.
			ClosureTable( std::vector<double> psi, std::vector<double> height, std::vector<double> values );

			/**
			 * Read a table: lines whose first non-blank character is '#' are
			 * comments; then the two knot counts, the Psi knots, the z knots
			 * and the values, Psi's index the slow one, whitespace separated.
			 * @throws std::runtime_error for a malformed or short stream, and
			 *         as the constructor does.
			 */
			static ClosureTable fromStream( std::istream &is );

			/// @throws std::runtime_error for a file that cannot be opened,
			///         and as fromStream() does, naming the file.
			static ClosureTable fromFile( std::string const &path );

			Point at( double psi, double z ) const;

			std::pair<double, double> psiRange() const;
			/// The last z knot, past which f is zero.
			double axialEdge() const;

		private:
			std::vector<double> psiKnots;
			std::vector<double> heightKnots;
			// At each node f, f_PsiPsi, f_zz and f_PsiPsizz: a cubic spline is
			// its knots' values and curvatures.
			struct Node
			{
				double f, psi2, z2, psi2z2;
			};
			std::vector<Node> nodes;
	};

	/**
	 * THE ANISOTROPY OF A TABULATED CLOSURE: mu0 ( p_par - p_perp ) as a table
	 * in ( Psi, |z| ), in tesla squared, times a fraction of it. Zero outside
	 * 0 < Psi < 1 and past the table's last z knot, as every Delta beside a
	 * box is. The solver divides by B^2 (meq::FieldAnisotropy).
	 */
	class TabulatedFieldAnisotropy : public FieldAnisotropy
	{
		public:
			/// @throws std::invalid_argument for a null table or a non-finite fraction.
			explicit TabulatedFieldAnisotropy( std::shared_ptr<ClosureTable const> table, double fraction = 1.0 );

			double pressure( double radius, double z, double psi ) const override;
			double dPressureDPsi( double radius, double z, double psi ) const override;
			AnisotropySlopes positionSlopes( double radius, double z, double psi ) const override;
			Argument argument() const override;

			ClosureTable const &table() const { return *data; }

		private:
			std::shared_ptr<ClosureTable const> data;
			double share;
	};
}

#endif // MEQ_CLOSURETABLE_HPP
