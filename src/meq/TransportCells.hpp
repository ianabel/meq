#ifndef MEQ_TRANSPORTCELLS_HPP
#define MEQ_TRANSPORTCELLS_HPP

/*
 * A FUNCTION OF psi_N HANDED OVER AS MaNTA HOLDS IT: ON THE NODES OF A
 * DISCONTINUOUS GALERKIN GRID, ITS VALUES AND ITS SLOPES. ANISOTROPY-PLAN.md
 * AN-7b.
 *
 * The band [ 0, 1 ] is cut into cells at MaNTA's faces, and each cell carries
 * the k + 1 Chebyshev nodes of the first kind of MaNTA's nodal basis, all
 * strictly inside it: no face value exists. At every node the caller states
 * the function's value AND its psi_N-derivative; MEQ takes no derivative of
 * the values, and none is made up.
 *
 * WHAT IS READ BETWEEN THE NODES IS ONE FUNCTION A CELL, g:
 *
 *  - g' is the polynomial of degree k through the cell's handed slopes, as
 *    MaNTA's own discretisation of a slope is;
 *  - g is its antiderivative, of degree k + 1, and its one free constant is
 *    fixed by the values: the differences g( x_j ) - v_j, weighted by the
 *    cell's interpolatory weights, sum to zero.
 *
 * So the slope a source reads is the handed one, and the value, the slope and
 * the curvature read at a point are one function's. From exact data g is of
 * order k + 2 and g' of order k + 1. g JUMPS AT A FACE, by its own error,
 * and MEQ smooths over nothing: a function of a transport code's cells is
 * discontinuous there.
 *
 * VALUES AND SLOPES ARE TWO STATEMENTS OF ONE FUNCTION, and disagreement() is
 * how far apart they are: g( x_j ) - v_j, which is the data's own error of
 * order k + 2 where they agree, and the function's whole variation across a
 * cell where the slopes are wrong.
 *
 * MFEM-FREE.
 */

#include <array>
#include <cstddef>
#include <vector>

namespace meq
{
	/// The most nodes a cell carries: a point's scratch is on the stack.
	inline constexpr std::size_t transportMaxNodes = 12;

	/// A function at TransportCells::nodes(), cell-major, and its
	/// psi_N-derivative there.
	struct NodalProfile
	{
		std::vector<double> value;
		std::vector<double> slope;
	};

	/// One function's value and its first two psi_N-derivatives at a point.
	struct CellwiseValue
	{
		double value = 0.0;
		double slope = 0.0;
		double curvature = 0.0;
	};

	class TransportCells
	{
		public:
			/// What each of a cell's handed slopes adds to g, g' and g'' at a
			/// point. The values enter g alone, by mean().
			struct Weights
			{
				std::array<double, transportMaxNodes> value;
				std::array<double, transportMaxNodes> slope;
				std::array<double, transportMaxNodes> curvature;
			};

			/// How far g misses the handed values at the nodes.
			struct Disagreement
			{
				/// The largest | g( x_j ) - v_j | over the largest | v_j | of
				/// its cell.
				double relative = 0.0;
				std::size_t cell = 0;
			};

			/**
			 * @param faces  in psi_N, increasing, one more than the cells.
			 * @param degree MaNTA's polynomial degree k, k + 1 nodes a cell.
			 * @throws std::invalid_argument for fewer than two faces, faces that
			 *         are not finite and increasing, or a degree below 0 or
			 *         above transportMaxNodes - 1.
			 */
			TransportCells( std::vector<double> faces, int degree );

			std::size_t cellCount() const { return faceList.size() - 1; }
			std::size_t nodesPerCell() const { return meanWeights.size(); }
			std::size_t nodeCount() const { return nodeList.size(); }
			std::vector<double> const &faces() const { return faceList; }
			/// Every node in psi_N, cell-major, increasing.
			std::vector<double> const &nodes() const { return nodeList; }

			/// The cell holding @a psiN: the upper one at an interior face, the
			/// end one beyond an end.
			std::size_t cell( double psiN ) const;

			/// What each of a cell's handed values adds to g, the same in every
			/// cell and at every point; they sum to one.
			std::vector<double> const &mean() const { return meanWeights; }

			/// The slopes' weights at @a psiN on @a cell's own polynomial, which
			/// goes on beyond the cell's faces.
			Weights weights( std::size_t cell, double psiN ) const;

			/// g at @a psiN.
			/// @throws std::invalid_argument for arrays that are not one entry a
			///         node.
			CellwiseValue evaluate( NodalProfile const &profile, double psiN ) const;

			/// @throws std::invalid_argument as evaluate() does.
			Disagreement disagreement( NodalProfile const &profile ) const;

			/// g( x_j ) - v_j at each of one cell's nodes, from its
			/// nodesPerCell() values and slopes.
			void misses( std::size_t cell, double const *values, double const *slopes, double *miss ) const;

			/// @throws std::invalid_argument, naming @a what, unless @a profile
			///         has one finite value and one finite slope a node.
			void check( NodalProfile const &profile, char const *what ) const;

		private:
			std::vector<double> faceList;
			std::vector<double> nodeList;
			std::vector<double> meanWeights;
			/// Row i: the Chebyshev coefficients on [ -1, 1 ] of the Lagrange
			/// polynomial at node i; and of its antiderivative whose mean over
			/// the nodes, by meanWeights, is zero.
			std::vector<double> lagrange;
			std::vector<double> antiderivative;
	};
}

#endif // MEQ_TRANSPORTCELLS_HPP
