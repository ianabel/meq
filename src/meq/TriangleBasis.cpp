#include "TriangleBasis.hpp"

#include <Eigen/Dense>

#include <array>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		/// The highest degree the stack scratch below holds.
		constexpr int maximumDegree = explicitBasisDegree;
		constexpr int maximumSize = ( maximumDegree + 1 )*( maximumDegree + 3 );

		using Line = std::array<mfem::real_t, maximumDegree + 1>;
		using Modes = std::array<mfem::real_t, maximumSize>;

		int checked( int degree )
		{
			if ( degree < 0 || degree > maximumDegree )
				throw std::invalid_argument( "meq::TriangleBasis: the degree must lie in [ 0, "
				                             + std::to_string( maximumDegree ) + " ], and is " + std::to_string( degree ) );
			return degree;
		}

		/// mfem::Poly_1D::CalcBasis()'s Chebyshev polynomials on [ 0, 1 ].
		template <typename Real>
		void chebyshev( int degree, Real x, Real *value )
		{
			Real const t = Real( 2 )*x - Real( 1 );
			value[ 0 ] = Real( 1 );
			if ( degree > 0 )
				value[ 1 ] = t;
			for ( int n = 1; n < degree; ++n )
				value[ n + 1 ] = Real( 2 )*t*value[ n ] - value[ n - 1 ];
		}

		/// The same with their derivatives in x: T_n' = n U_(n-1), times two.
		template <typename Real>
		void chebyshev( int degree, Real x, Real *value, Real *slope )
		{
			Real const t = Real( 2 )*x - Real( 1 );
			value[ 0 ] = Real( 1 );
			slope[ 0 ] = Real( 0 );
			if ( degree > 0 )
			{
				value[ 1 ] = t;
				slope[ 1 ] = Real( 2 );
			}
			for ( int n = 1; n < degree; ++n )
			{
				value[ n + 1 ] = Real( 2 )*t*value[ n ] - value[ n - 1 ];
				slope[ n + 1 ] = Real( 4 )*value[ n ] + Real( 2 )*t*slope[ n ] - slope[ n - 1 ];
			}
		}

		/// The L2 element's modes at ( x, y ).
		template <typename Real>
		void scalarModes( int degree, Real x, Real y, Real *u )
		{
			std::array<Real, maximumDegree + 1> a, b, c;
			chebyshev( degree, x, a.data() );
			chebyshev( degree, y, b.data() );
			chebyshev( degree, Real( 1 ) - x - y, c.data() );
			for ( int j = 0; j <= degree; ++j )
				for ( int i = 0; i + j <= degree; ++i )
					*u++ = a[ static_cast<std::size_t>( i ) ]*b[ static_cast<std::size_t>( j ) ]
					       *c[ static_cast<std::size_t>( degree - i - j ) ];
		}

		/// The Raviart-Thomas element's, the two components apart.
		template <typename Real>
		void vectorModes( int degree, Real x, Real y, Real *uX, Real *uY )
		{
			std::array<Real, maximumDegree + 1> a, b, c;
			chebyshev( degree, x, a.data() );
			chebyshev( degree, y, b.data() );
			chebyshev( degree, Real( 1 ) - x - y, c.data() );
			for ( int j = 0; j <= degree; ++j )
				for ( int i = 0; i + j <= degree; ++i )
				{
					Real const s = a[ static_cast<std::size_t>( i ) ]*b[ static_cast<std::size_t>( j ) ]
					               *c[ static_cast<std::size_t>( degree - i - j ) ];
					*uX++ = s;
					*uX++ = Real( 0 );
					*uY++ = Real( 0 );
					*uY++ = s;
				}
			Real const centre = Real( 1 )/Real( 3 );
			for ( int i = 0; i <= degree; ++i )
			{
				Real const s = a[ static_cast<std::size_t>( i ) ]*b[ static_cast<std::size_t>( degree - i ) ];
				*uX++ = ( x - centre )*s;
				*uY++ = ( y - centre )*s;
			}
		}

		std::vector<long double> scalarVandermonde( mfem::IntegrationRule const &nodes, int degree )
		{
			int const size = nodes.GetNPoints();
			std::vector<long double> out( static_cast<std::size_t>( size )*static_cast<std::size_t>( size ) );
			for ( int k = 0; k < size; ++k )
				scalarModes<long double>( degree, nodes.IntPoint( k ).x, nodes.IntPoint( k ).y,
				                     out.data() + static_cast<std::size_t>( k )*static_cast<std::size_t>( size ) );
			return out;
		}

		std::vector<long double> vectorVandermonde( mfem::IntegrationRule const &nodes, int degree )
		{
			// Each dof is the component along a face's normal, |face| long: the
			// three edges' in turn, then the interior's by pairs, along the
			// first edge's and the third's.
			long double const normal[ 3 ][ 2 ] = { { 0.0, -1.0 }, { 1.0, 1.0 }, { -1.0, 0.0 } };
			int const size = nodes.GetNPoints();
			std::size_t const n = static_cast<std::size_t>( size );
			std::vector<long double> out( n*n );
			std::vector<long double> uX( n ), uY( n );
			for ( int k = 0; k < size; ++k )
			{
				int const edge = k/( degree + 1 );
				int const along = edge < 3 ? edge : ( ( k - 3*( degree + 1 ) )%2 == 0 ? 0 : 2 );
				vectorModes<long double>( degree, nodes.IntPoint( k ).x, nodes.IntPoint( k ).y, uX.data(), uY.data() );
				for ( std::size_t i = 0; i < n; ++i )
					out[ i + static_cast<std::size_t>( k )*n ] = uX[ i ]*normal[ along ][ 0 ] + uY[ i ]*normal[ along ][ 1 ];
			}
			return out;
		}
	}

	ModalInverse::ModalInverse( std::vector<long double> const &vandermonde, int size )
		: count( size ), inverse( static_cast<std::size_t>( size )*static_cast<std::size_t>( size ) )
	{
		// In long double, so that W is the inverse of the working precision's T
		// to its own rounding and not to T's condition.
		using Matrix = Eigen::Matrix<long double, Eigen::Dynamic, Eigen::Dynamic>;
		Matrix const matrix = Eigen::Map<Matrix const>( vandermonde.data(), size, size );
		Matrix const inverted = matrix.fullPivLu().inverse();
		for ( int j = 0; j < size; ++j )
			for ( int i = 0; i < size; ++i )
				inverse[ static_cast<std::size_t>( i + j*size ) ] = static_cast<mfem::real_t>( inverted( i, j ) );
	}

	void ModalInverse::apply( mfem::real_t const *modal, mfem::real_t *nodal ) const
	{
		mfem::real_t const *column = inverse.data();
		for ( int i = 0; i < count; ++i )
			nodal[ i ] = column[ i ]*modal[ 0 ];
		for ( int j = 1; j < count; ++j )
		{
			column += count;
			mfem::real_t const scale = modal[ j ];
			for ( int i = 0; i < count; ++i )
				nodal[ i ] += column[ i ]*scale;
		}
	}

	ExplicitL2Triangle::ExplicitL2Triangle( int degree, int basisType )
		: mfem::L2_TriangleElement( checked( degree ), basisType ),
		  modal( scalarVandermonde( GetNodes(), degree ), GetDof() )
	{
	}

	void ExplicitL2Triangle::CalcShape( mfem::IntegrationPoint const &ip, mfem::Vector &shape ) const
	{
		Modes u;
		scalarModes<mfem::real_t>( order, ip.x, ip.y, u.data() );
		modal.apply( u.data(), shape.HostWrite() );
	}

	void ExplicitL2Triangle::CalcDShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &dshape ) const
	{
		Line a, b, c, da, db, dc;
		chebyshev<mfem::real_t>( order, ip.x, a.data(), da.data() );
		chebyshev<mfem::real_t>( order, ip.y, b.data(), db.data() );
		chebyshev<mfem::real_t>( order, mfem::real_t( 1 ) - ip.x - ip.y, c.data(), dc.data() );
		Modes uX, uY;
		std::size_t at = 0;
		for ( int j = 0; j <= order; ++j )
			for ( int i = 0; i + j <= order; ++i, ++at )
			{
				std::size_t const p = static_cast<std::size_t>( i );
				std::size_t const q = static_cast<std::size_t>( j );
				std::size_t const r = static_cast<std::size_t>( order - i - j );
				uX[ at ] = ( da[ p ]*c[ r ] - a[ p ]*dc[ r ] )*b[ q ];
				uY[ at ] = ( db[ q ]*c[ r ] - b[ q ]*dc[ r ] )*a[ p ];
			}
		mfem::real_t *const out = dshape.HostWrite();
		modal.apply( uX.data(), out );
		modal.apply( uY.data(), out + dof );
	}

	ExplicitRTTriangle::ExplicitRTTriangle( int degree )
		: mfem::RT_TriangleElement( checked( degree ) ),
		  modal( vectorVandermonde( GetNodes(), degree ), GetDof() )
	{
	}

	void ExplicitRTTriangle::CalcVShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &shape ) const
	{
		Modes uX, uY;
		vectorModes<mfem::real_t>( order - 1, ip.x, ip.y, uX.data(), uY.data() );
		mfem::real_t *const out = shape.HostWrite();
		modal.apply( uX.data(), out );
		modal.apply( uY.data(), out + dof );
	}

	void ExplicitRTTriangle::CalcDivShape( mfem::IntegrationPoint const &ip, mfem::Vector &divshape ) const
	{
		int const degree = order - 1;
		Line a, b, c, da, db, dc;
		chebyshev<mfem::real_t>( degree, ip.x, a.data(), da.data() );
		chebyshev<mfem::real_t>( degree, ip.y, b.data(), db.data() );
		chebyshev<mfem::real_t>( degree, mfem::real_t( 1 ) - ip.x - ip.y, c.data(), dc.data() );
		Modes u;
		std::size_t at = 0;
		for ( int j = 0; j <= degree; ++j )
			for ( int i = 0; i + j <= degree; ++i )
			{
				std::size_t const p = static_cast<std::size_t>( i );
				std::size_t const q = static_cast<std::size_t>( j );
				std::size_t const r = static_cast<std::size_t>( degree - i - j );
				u[ at++ ] = ( da[ p ]*c[ r ] - a[ p ]*dc[ r ] )*b[ q ];
				u[ at++ ] = ( db[ q ]*c[ r ] - b[ q ]*dc[ r ] )*a[ p ];
			}
		mfem::real_t const centre = mfem::real_t( 1 )/mfem::real_t( 3 );
		for ( int i = 0; i <= degree; ++i )
		{
			std::size_t const p = static_cast<std::size_t>( i );
			std::size_t const q = static_cast<std::size_t>( degree - i );
			u[ at++ ] = ( a[ p ] + ( ip.x - centre )*da[ p ] )*b[ q ] + ( b[ q ] + ( ip.y - centre )*db[ q ] )*a[ p ];
		}
		modal.apply( u.data(), divshape.HostWrite() );
	}

	L2Collection::L2Collection( int degree, int dimension, int basisType )
		: mfem::L2_FECollection( degree, dimension, basisType ), meshDimension( dimension ),
		  triangle( dimension == 2 && degree <= maximumDegree
		            ? std::make_unique<ExplicitL2Triangle const>( degree, basisType ) : nullptr )
	{
	}

	mfem::FiniteElement const *L2Collection::FiniteElementForGeometry( mfem::Geometry::Type geometry ) const
	{
		return geometry == mfem::Geometry::TRIANGLE && triangle
		       ? triangle.get() : mfem::L2_FECollection::FiniteElementForGeometry( geometry );
	}

	mfem::FiniteElementCollection *L2Collection::Clone( int degree ) const
	{
		return new L2Collection( degree, meshDimension, GetBasisType() );
	}

	RTCollection::RTCollection( int degree, int dimension )
		: mfem::RT_FECollection( degree, dimension ), meshDimension( dimension ),
		  triangle( dimension == 2 && degree <= maximumDegree
		            ? std::make_unique<ExplicitRTTriangle const>( degree ) : nullptr )
	{
	}

	mfem::FiniteElement const *RTCollection::FiniteElementForGeometry( mfem::Geometry::Type geometry ) const
	{
		return geometry == mfem::Geometry::TRIANGLE && triangle
		       ? triangle.get() : mfem::RT_FECollection::FiniteElementForGeometry( geometry );
	}

	mfem::FiniteElementCollection *RTCollection::Clone( int degree ) const
	{
		return new RTCollection( degree, meshDimension );
	}

	std::unique_ptr<mfem::FiniteElementCollection> collectionNamed( std::string const &name )
	{
		std::unique_ptr<mfem::FiniteElementCollection> plain( mfem::FiniteElementCollection::New( name.c_str() ) );
		auto const *nodal = dynamic_cast<mfem::L2_FECollection const *>( plain.get() );
		if ( nodal == nullptr )
			return plain;
		auto own = std::make_unique<L2Collection>( nodal->GetConstructorOrder(), 2, nodal->GetBasisType() );
		// The name carries the dimension and the map type, so an equal one is
		// the same space.
		if ( name == own->Name() )
			return own;
		return plain;
	}
}
