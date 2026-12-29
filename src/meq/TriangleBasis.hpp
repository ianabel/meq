#pragma once

#include <mfem.hpp>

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
	 * at one thread it was a fifth of a small mirror's instructions. The
	 * elements here derive from MFEM's and answer with W u( x ), W = T^-1
	 * formed at construction: the same nodes and the same functions, to
	 * round-off and not to the bit, T being conditioned below 1e3.
	 *
	 * A collection hands them out for the triangle and MFEM's own elements for
	 * everything else -- a degree above explicitBasisDegree among it -- under MFEM's own name, so a grid function saved from
	 * one is read by MFEM as ever. Clone() keeps the type, which is how
	 * MixedSystemForm's reconstruction gets psi*'s and q*'s spaces.
	 */

	/// The highest degree the explicit elements are made for.
	inline constexpr int explicitBasisDegree = 12;

	/// W, column by column, and the size it acts on.
	class ModalInverse
	{
		public:
			/// The inverse of @a vandermonde, u( node ) in its columns.
			explicit ModalInverse( std::vector<long double> const &vandermonde, int size );

			/// W @a modal into @a nodal, both of size().
			void apply( mfem::real_t const *modal, mfem::real_t *nodal ) const;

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
