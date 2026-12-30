#pragma once

#include <mfem.hpp>

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace meq
{
	/*
	 * MFEM'S TRIANGLE BASES WITH THE INVERSE VANDERMONDE FORMED ONCE.
	 *
	 * mfem::L2_TriangleElement and mfem::RT_TriangleElement evaluate their
	 * nodal basis at a point as T^-1 u( x ), u a modal basis and T it at the
	 * nodes, by an LU solve: a LAPACK call a point, through MKL's dispatch,
	 * some 20 times the arithmetic of a product at the orders MEQ runs. Every
	 * integrator, the reconstruction and every point read goes through it, and
	 * at one thread it is a fifth of a small mirror's instructions. The
	 * elements here derive from MFEM's and answer with W u( x ), W = T^-1
	 * formed at construction: the same nodes and the same functions, to
	 * round-off and not to the bit.
	 *
	 * ON AN ORTHOGONAL u AND NOT MFEM'S PRODUCTS OF CHEBYSHEV POLYNOMIALS.
	 * A product with W carries a rounding error of |W| |u|, which grows with
	 * T's condition. On these modes that is a few ulps at every order, where
	 * the LU solve on MFEM's loses a hundred at k = 6 (TriangleBasisTests).
	 *
	 * WHERE A SOLVE STANDS AT ROUND-OFF ITS ERROR IS A DRAW OF THE BASIS'S
	 * LAST BITS, and moves by up to four times either way between the two:
	 * the same ulp in every element of a uniform mesh, amplified by 1/h^2. A
	 * rate is read above that floor.
	 *
	 * A collection hands them out for the triangle and MFEM's own elements for
	 * everything else, a degree above explicitBasisDegree among it, under
	 * MFEM's own name, so a grid function saved from
	 * one is read by MFEM as ever. Clone() keeps the type, which is how
	 * MixedSystemForm's reconstruction gets psi*'s and q*'s spaces.
	 */

	/// The highest degree the explicit elements are made for.
	inline constexpr int explicitBasisDegree = 12;

	/// The orthogonal polynomials of a degree on the reference triangle, those
	/// of the top degree last.
	class OrthogonalModes
	{
		public:
			static constexpr int maximumCount = ( explicitBasisDegree + 1 )*( explicitBasisDegree + 2 )/2;

			explicit OrthogonalModes( int degree );

			int degree() const
			{
				return top;
			}
			int count() const
			{
				return ( top + 1 )*( top + 2 )/2;
			}
			/// Every mode at ( @a x, @a y ), count() of them.
			template <typename Real>
			void values( Real x, Real y, Real *phi ) const;
			/// Their slopes, and themselves where @a phi is given.
			void slopes( mfem::real_t x, mfem::real_t y, mfem::real_t *phi, mfem::real_t *phiX,
			             mfem::real_t *phiY ) const;

		private:
			/// One mode's norm, its place in the output, and the recurrence
			/// that reaches it from the two before it.
			struct Step
			{
				mfem::real_t scale = 0.0, slope = 0.0, shift = 0.0, back = 0.0;
				std::size_t place = 0;
			};
			int top;
			std::array<std::array<mfem::real_t, 2>, explicitBasisDegree + 1> legendre{};
			std::array<Step, maximumCount> steps{};
	};

	/// W, column by column, and the size it acts on.
	class ModalInverse
	{
		public:
			/// The inverse of @a vandermonde, u( node ) in its columns.
			explicit ModalInverse( std::vector<long double> const &vandermonde, int size );

			/// Adds to @a nodal, of size(), the @a modes modes from @a first
			/// at the weights @a modal.
			void add( mfem::real_t const *modal, int first, int modes, mfem::real_t *nodal ) const;

			int size() const
			{
				return count;
			}

		private:
			int count;
			std::vector<mfem::real_t> inverse;
	};

	class ExplicitL2Triangle : public mfem::L2_TriangleElement
	{
		public:
			ExplicitL2Triangle( int degree, int basisType );
			void CalcShape( mfem::IntegrationPoint const &ip, mfem::Vector &shape ) const override;
			void CalcDShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &dshape ) const override;

		private:
			OrthogonalModes modes;
			ModalInverse modal;
	};

	class ExplicitRTTriangle : public mfem::RT_TriangleElement
	{
		public:
			/// RT_@a degree, as mfem::RT_TriangleElement counts it.
			explicit ExplicitRTTriangle( int degree );
			using mfem::RT_TriangleElement::CalcVShape;
			void CalcVShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &shape ) const override;
			void CalcDivShape( mfem::IntegrationPoint const &ip, mfem::Vector &divshape ) const override;

		private:
			OrthogonalModes modes;
			ModalInverse modal;
	};

	/// mfem::L2_FECollection with ExplicitL2Triangle on the triangle.
	class L2Collection : public mfem::L2_FECollection
	{
		public:
			L2Collection( int degree, int dimension, int basisType = mfem::BasisType::GaussLegendre );
			mfem::FiniteElement const *FiniteElementForGeometry( mfem::Geometry::Type geometry ) const override;
			mfem::FiniteElementCollection *Clone( int degree ) const override;

		private:
			int meshDimension;
			std::unique_ptr<ExplicitL2Triangle const> triangle; // null: MFEM's
	};

	/// mfem::RT_FECollection with ExplicitRTTriangle on the triangle.
	class RTCollection : public mfem::RT_FECollection
	{
		public:
			RTCollection( int degree, int dimension );
			mfem::FiniteElement const *FiniteElementForGeometry( mfem::Geometry::Type geometry ) const override;
			mfem::FiniteElementCollection *Clone( int degree ) const override;

		private:
			int meshDimension;
			std::unique_ptr<ExplicitRTTriangle const> triangle; // null: MFEM's
	};

	/**
	 * mfem::FiniteElementCollection::New( name ), but an L2Collection where one
	 * has that name: a field read back or carried by its collection's name is
	 * evaluated by the arithmetic it was solved with, so a file made from the
	 * .nc is the run's to the byte.
	 */
	std::unique_ptr<mfem::FiniteElementCollection> collectionNamed( std::string const &name );
}
