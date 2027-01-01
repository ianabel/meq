#ifndef MEQ_DISTRIBUTIONMOMENTS_HPP
#define MEQ_DISTRIBUTIONMOMENTS_HPP

/*
 * THE VELOCITY MOMENTS OF ONE SURFACE'S DISTRIBUTION f_s( E, mu ), AT ANY
 * FIELD AND POTENTIAL. ANISOTROPY-PLAN.md AN-7a.
 *
 * f_s is a function of a particle's invariants, a polynomial on each cell of
 * an ( E, mu ) mesh, or one times exp( -E/T ) at one T a surface, and even in
 * w_par. At a point of the surface where the field is B and the species'
 * potential energy U,
 *
 *     W = m w_par^2/2 = E - U - mu B,       d^3w = 4 pi B/m^2 dmu dE/|w_par|,
 *
 *     n      = C B    int int f W^{-1/2} dE dmu,      C = 4 pi/( 2^{1/2} m^{3/2} ),
 *     p_par  = 2 C B  int int f W^{1/2}  dE dmu,
 *     p_perp = C B^2  int int f mu W^{-1/2} dE dmu,
 *
 * over the part of the mesh above the turning surface E = U + mu B. So
 * dp_par/dU = -n and dp_par/dB = ( p_par - p_perp )/B whatever f is.
 *
 * NO QUADRATURE ERROR THE CALLER HAS TO KNOW ABOUT:
 *
 *  - in E, at fixed mu, the variable is t = W^{1/2}, from the turning surface
 *    or the cell's lower edge to its upper one, in which the integrand is a
 *    polynomial: Gauss is exact. With the factor it is one times
 *    exp( -t^2/T ), entire: the points added are set by the range of t^2/T,
 *    and a range too wide for them is cut;
 *  - in mu, those limits are square roots of functions linear in mu. A cell
 *    is halved towards their zeros until a panel either keeps every one of
 *    them within a factor of two, or ends on a zero, where mu's distance from
 *    it is the square of the variable, and until exp( -E/T ) changes by at
 *    most e^2 along either limit. The integrand is then analytic with
 *    its nearest singularity a fixed fraction of the panel away, so the
 *    points a panel needs are a number (setExtraPoints() is the test of it)
 *    and not a function of B and U.
 *
 * WHERE A BARRIER LIES BETWEEN THE POINT AND WHERE f_s IS STATED, its midplane,
 * a particle is at the point only if it passed every place on the way:
 * E above U_i + mu B_i at each of them, and not at the point alone. The lower
 * limit is then the upper envelope of those lines in mu, straight between its
 * corners, and each piece is taken as an edge is. It stands still as the
 * point's own B and U move, so dp_par/dU = -n and dp_par/dB =
 * ( p_par - p_perp )/B hold with it.
 *
 * THE DERIVATIVES IN B AND U are the integrals' own: f's slope in E and its
 * jumps across the cells' edges, and never a difference. They are the second
 * derivatives of p_par. WHERE f JUMPS ACROSS AN EDGE they move, as the turning
 * surface nears the edge's end, as the square root of the distance to it, and
 * are infinite where it lies along the whole edge: that is f's, and not the
 * quadrature's.
 *
 * SI: E and U in J, mu in J/T, B in T, m in kg, f in s^3/m^6. The energy's
 * zero is the caller's, one for E and U.
 *
 * MFEM-FREE, and reentrant: moments() reads the surface and writes its
 * arguments.
 */

#include <cstddef>
#include <limits>
#include <span>
#include <vector>

namespace meq
{
	/**
	 * ONE CELL: mu is a coordinate line of the mesh, so its sides are at
	 * fixed mu and its lower and upper edges straight between them. At one
	 * side the two edges may meet, which is a triangle.
	 */
	struct DistributionCell
	{
		double momentLow = 0.0;
		double momentHigh = 0.0;
		/// E on the lower edge, at momentLow and at momentHigh.
		double lowerAtLow = 0.0;
		double lowerAtHigh = 0.0;
		/// E on the upper edge.
		double upperAtLow = 0.0;
		double upperAtHigh = 0.0;
		/// THE LOWER EDGE STANDS FOR v_par = 0, and not for the end of f: below
		/// it, where a point's field is under the one the mesh was made at, the
		/// polynomial goes on to the turning surface at its value on the edge,
		/// mu by mu. Not as itself: at a triangle's apex any step under the edge
		/// is many heights, and its coefficients' errors would come out
		/// multiplied by a power of that.
		bool openBelow = false;
	};

	/// A place a particle has to have passed: it did if E is above
	/// potentialEnergy + field mu there, J and T.
	struct PassedPlace
	{
		double potentialEnergy = 0.0;
		double field = 0.0;
	};

	/// The moments at one ( B, U ), and their derivatives there.
	struct DistributionMoments
	{
		/// m^-3 and Pa.
		double density = 0.0;
		double pressureParallel = 0.0;
		double pressurePerpendicular = 0.0;
		/// d/dB at fixed U, and d/dU at fixed B. p_par's own are
		/// ( p_par - p_perp )/B and -n.
		double densityByField = 0.0;
		double densityByPotential = 0.0;
		double perpendicularByField = 0.0;
		double perpendicularByPotential = 0.0;
	};

	/// A Gauss-Legendre rule on [ 0, 1 ].
	struct QuadratureRule
	{
		std::vector<double> nodes;
		std::vector<double> weights;
	};

	/// The highest degree read: a point's scratch is on the stack.
	inline constexpr int distributionMaxDegree = 15;

	/// The degree + 1 Gauss-Legendre nodes on [ 0, 1 ], ascending, a cell's
	/// coefficients are values at.
	/// @throws std::invalid_argument for a negative degree.
	std::vector<double> distributionNodes( int degree );

	class DistributionSurface
	{
		public:
			/**
			 * @param mass     the species', kg.
			 * @param degree   of f on each cell, in each of the cell's
			 *                 coordinates: eta in mu from momentLow, xi in E
			 *                 from the lower edge to the upper, both on
			 *                 [ 0, 1 ]. A polynomial of total degree k on a
			 *                 triangle is one of these.
			 * @param values   the polynomial at distributionNodes()'s tensor:
			 *                 entry ( cell ( degree + 1 ) + i )( degree + 1 ) + j
			 *                 is at eta_i, xi_j.
			 * @param slopes   a second function on the same cells and nodes,
			 *                 df/dpsi_N at fixed ( E, mu ); empty is none.
			 * @param temperature T, J: f and the slope are each the polynomial
			 *                 the arrays hold TIMES exp( -E/T ), E from the
			 *                 energy's zero. Infinite is no factor. The slope's
			 *                 polynomial then carries f's own times
			 *                 E dT/dpsi_N/T^2, one degree more in E than f's:
			 *                 @a degree is the higher of the two.
			 * @throws std::invalid_argument for a mass or a temperature that is
			 *         not positive, no cells, an array of the wrong length, a
			 *         non-finite entry, a degree outside 0 to
			 *         distributionMaxDegree, or a cell with mu negative or not
			 *         increasing, an upper edge under its lower one, or no area.
			 */
			DistributionSurface( double mass, int degree, std::vector<DistributionCell> cells,
			                     std::vector<double> const &values, std::vector<double> const &slopes = {},
			                     double temperature = std::numeric_limits<double>::infinity() );

			/// The moments of the values and of the slopes, zero without any.
			/// @param passed the places between the point and the midplane, in
			///        any order, the point itself not needed among them: only
			///        the f_s above all of them counts. The derivatives hold
			///        them still.
			/// @throws std::invalid_argument for a field that is not positive
			///         or an argument that is not finite.
			void moments( double field, double potentialEnergy, DistributionMoments &value,
			              DistributionMoments &slope, std::span<PassedPlace const> passed = {} ) const;

			/// How far below an open edge moments() reads at ( B, U ): the
			/// largest gap in E from an open edge down to the turning surface,
			/// over that cell's height at its taller side. Zero where the
			/// turning surface is above every one.
			double continuation( double field, double potentialEnergy ) const;

			/// The highest E the cells reach, J: at a potential energy of that
			/// or more there is no f_s and every moment is zero.
			double energyEnd() const { return highestEnergy; }

			/// Whether df/dpsi_N was stated.
			bool hasSlopes() const { return withSlopes; }

			/// Points added to every rule, in t and in mu. Zero is the class's
			/// own count; a test adds more and requires the same moments.
			void setExtraPoints( int points );

		private:
			double constant = 0.0;
			/// 1/T, zero without the factor.
			double rate = 0.0;
			double highestEnergy = -std::numeric_limits<double>::infinity();
			int degreeValue = 0;
			bool withSlopes = false;
			std::vector<DistributionCell> cellList;
			/// Legendre coefficients on [ -1, 1 ]^2, values then slopes, each
			/// laid out as the constructor's.
			std::vector<double> coefficients;
			/// In t, by the points added for the factor; in mu on a panel no
			/// limit vanishes in, and on one that ends on a zero.
			std::vector<QuadratureRule> inner;
			QuadratureRule plain, root;
	};
}

#endif // MEQ_DISTRIBUTIONMOMENTS_HPP
