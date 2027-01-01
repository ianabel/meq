#ifndef MEQ_AFFINEMAP_HPP
#define MEQ_AFFINEMAP_HPP

#include <typeinfo>

#include <mfem.hpp>

namespace meq
{
	/*
	 * AN ELEMENT MAP'S WEIGHT AND POINT, WRITTEN OUT ON A STRAIGHT TRIANGLE.
	 *
	 * MFEM forms the Jacobian at every point as PointMat times the slopes of
	 * the geometry's basis, a 2 x 3 by 3 x 2 product through the BLAS's dgemm,
	 * though on a straight triangle it is one matrix for the element. Its
	 * entries there are differences of two vertices, each rounded once, so
	 * written out they are MFEM's to the bit, and so is the point: the same
	 * sums in the same order (TriangleBasisTests). Every other map is MFEM's own.
	 */

	/// @a map as a straight triangle's, or null. A mesh carrying nodes is
	/// evaluated by another basis even at degree one, and is left to MFEM.
	inline mfem::IsoparametricTransformation *straightTriangle( mfem::ElementTransformation &map )
	{
		if ( typeid( map ) != typeid( mfem::IsoparametricTransformation ) )
			return nullptr;
		auto &own = static_cast<mfem::IsoparametricTransformation &>( map );
		mfem::FiniteElement const *const element = own.GetFE();
		return element != nullptr && typeid( *element ) == typeid( mfem::Linear2DFiniteElement )
		       && own.GetPointMat().Height() == 2 ? &own : nullptr;
	}

	/// map.Weight() at the integration point set on it.
	inline mfem::real_t mapWeight( mfem::ElementTransformation &map )
	{
		mfem::IsoparametricTransformation *const own = straightTriangle( map );
		if ( own == nullptr )
			return map.Weight();
		mfem::real_t const *const p = own->GetPointMat().Data();
		return ( p[ 2 ] - p[ 0 ] )*( p[ 5 ] - p[ 1 ] ) - ( p[ 3 ] - p[ 1 ] )*( p[ 4 ] - p[ 0 ] );
	}

	/// map.Transform( ip, point ).
	inline void mapPoint( mfem::ElementTransformation &map, mfem::IntegrationPoint const &ip, mfem::Vector &point )
	{
		mfem::IsoparametricTransformation *const own = straightTriangle( map );
		if ( own == nullptr )
		{
			map.Transform( ip, point );
			return;
		}
		mfem::real_t const *const p = own->GetPointMat().Data();
		mfem::real_t const first = 1.0 - ip.x - ip.y;
		point.SetSize( 2 );
		point( 0 ) = first*p[ 0 ] + ip.x*p[ 2 ] + ip.y*p[ 4 ];
		point( 1 ) = first*p[ 1 ] + ip.x*p[ 3 ] + ip.y*p[ 5 ];
	}
}

#endif // MEQ_AFFINEMAP_HPP
