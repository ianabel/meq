#include "TriangleBasis.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace meq
{
	namespace
	{
		constexpr int maximumDegree = explicitBasisDegree;

		using Modes = std::array<mfem::real_t, OrthogonalModes::maximumCount>;

		int checked( int degree )
		{
			if ( degree < 0 || degree > maximumDegree )
				throw std::invalid_argument( "meq::TriangleBasis: the degree must lie in [ 0, "
				                             + std::to_string( maximumDegree ) + " ], and is " + std::to_string( degree ) );
			return degree;
		}

		std::vector<long double> scalarVandermonde( OrthogonalModes const &modes, mfem::IntegrationRule const &nodes )
		{
			std::size_t const n = static_cast<std::size_t>( nodes.GetNPoints() );
			std::vector<long double> out( n*n );
			for ( std::size_t k = 0; k < n; ++k )
			{
				mfem::IntegrationPoint const &node = nodes.IntPoint( static_cast<int>( k ) );
				modes.values<long double>( node.x, node.y, out.data() + k*n );
			}
			return out;
		}

		/// Where RT_@a degree's ( x - c ) phi modes are centred.
		constexpr mfem::real_t centre = mfem::real_t( 1 )/mfem::real_t( 3 );

		/*
		 * THE RAVIART-THOMAS MODES: ( phi, 0 ) for each of the m scalar modes,
		 * then ( 0, phi ), then ( x - c ) phi for the degree + 1 of the top
		 * degree, which stand last among the m.
		 */
		std::vector<long double> vectorVandermonde( OrthogonalModes const &modes, mfem::IntegrationRule const &nodes )
		{
			// Each dof is the component along a face's normal, |face| long: the
			// three edges' in turn, then the interior's by pairs, along the
			// first edge's and the third's.
			long double const normal[ 3 ][ 2 ] = { { 0.0, -1.0 }, { 1.0, 1.0 }, { -1.0, 0.0 } };
			int const degree = modes.degree();
			std::size_t const n = static_cast<std::size_t>( nodes.GetNPoints() );
			std::size_t const m = static_cast<std::size_t>( modes.count() );
			std::size_t const top = static_cast<std::size_t>( degree ) + 1;
			std::vector<long double> out( n*n );
			std::vector<long double> phi( m );
			for ( std::size_t k = 0; k < n; ++k )
			{
				mfem::IntegrationPoint const &node = nodes.IntPoint( static_cast<int>( k ) );
				std::size_t const edge = k/top;
				long double const *const along = normal[ edge < 3 ? edge : ( ( k - 3*top )%2 == 0 ? 0 : 2 ) ];
				modes.values<long double>( node.x, node.y, phi.data() );
				long double *const column = out.data() + k*n;
				for ( std::size_t i = 0; i < m; ++i )
				{
					column[ i ] = phi[ i ]*along[ 0 ];
					column[ m + i ] = phi[ i ]*along[ 1 ];
				}
				long double const radial = ( node.x - static_cast<long double>( centre ) )*along[ 0 ]
				                           + ( node.y - static_cast<long double>( centre ) )*along[ 1 ];
				for ( std::size_t i = 0; i < top; ++i )
					column[ 2*m + i ] = radial*phi[ m - top + i ];
			}
			return out;
		}
	}

	OrthogonalModes::OrthogonalModes( int degree )
		: top( checked( degree ) )
	{
		/*
		 * Koornwinder's polynomials on the reference triangle,
		 *
		 *     phi_ij = c_ij ( 1 - y )^i P_i( ( 2x + y - 1 )/( 1 - y ) ) P_j^( 2i+1, 0 )( 2y - 1 ),
		 *
		 * the first factor by Legendre's recurrence made homogeneous, so that
		 * nothing divides at y = 1, the second by Jacobi's (DLMF 18.9.1).
		 * Here only the recurrences' coefficients.
		 */
		for ( int n = 1; n < top; ++n )
		{
			legendre[ static_cast<std::size_t>( n ) ][ 0 ] = static_cast<mfem::real_t>( ( 2.0*n + 1.0 )/( n + 1.0 ) );
			legendre[ static_cast<std::size_t>( n ) ][ 1 ] = static_cast<mfem::real_t>( n/( n + 1.0 ) );
		}
		std::size_t at = 0;
		for ( int i = 0; i <= top; ++i )
			for ( int j = 0; i + j <= top; ++j, ++at )
			{
				double const a = 2.0*i + 1.0;
				double const n = j - 1.0;
				Step &step = steps[ at ];
				step.scale = static_cast<mfem::real_t>( std::sqrt( ( 2.0*i + 1.0 )*( 2.0*i + 2.0*j + 2.0 ) ) );
				if ( j == 1 )
				{
					step.slope = static_cast<mfem::real_t>( 0.5*( a + 2.0 ) );
					step.shift = static_cast<mfem::real_t>( 0.5*a );
				}
				else if ( j > 1 )
				{
					double const below = 2.0*( n + 1.0 )*( n + a + 1.0 )*( 2.0*n + a );
					step.slope = static_cast<mfem::real_t>( ( 2.0*n + a + 1.0 )*( 2.0*n + a + 2.0 )*( 2.0*n + a )/below );
					step.shift = static_cast<mfem::real_t>( ( 2.0*n + a + 1.0 )*a*a/below );
					step.back = static_cast<mfem::real_t>( 2.0*( n + a )*n*( 2.0*n + a + 2.0 )/below );
				}
			}
		// The top degree's last, in place of the loop's order.
		std::size_t low = 0, high = static_cast<std::size_t>( count() - top - 1 );
		at = 0;
		for ( int i = 0; i <= top; ++i )
			for ( int j = 0; i + j <= top; ++j, ++at )
				steps[ at ].place = i + j == top ? high++ : low++;
	}

	template <typename Real>
	void OrthogonalModes::values( Real x, Real y, Real *phi ) const
	{
		Real const r = Real( 2 )*x + y - Real( 1 );
		Real const s = Real( 1 ) - y;
		Real const t = Real( 2 )*y - Real( 1 );
		Real q = Real( 1 ), qBefore = Real( 0 );
		Step const *step = steps.data();
		for ( int i = 0; i <= top; ++i )
		{
			if ( i > 0 )
			{
				Real const next = i == 1 ? r : Real( legendre[ static_cast<std::size_t>( i - 1 ) ][ 0 ] )*r*q
				                               - Real( legendre[ static_cast<std::size_t>( i - 1 ) ][ 1 ] )*s*s*qBefore;
				qBefore = q;
				q = next;
			}
			Real p = Real( 1 ), pBefore = Real( 0 );
			for ( int j = 0; i + j <= top; ++j, ++step )
			{
				if ( j > 0 )
				{
					Real const next = ( Real( step->slope )*t + Real( step->shift ) )*p - Real( step->back )*pBefore;
					pBefore = p;
					p = next;
				}
				phi[ step->place ] = Real( step->scale )*q*p;
			}
		}
	}

	void OrthogonalModes::slopes( mfem::real_t x, mfem::real_t y, mfem::real_t *phi, mfem::real_t *phiX,
	                              mfem::real_t *phiY ) const
	{
		mfem::real_t const r = 2.0*x + y - 1.0;
		mfem::real_t const s = 1.0 - y;
		mfem::real_t const t = 2.0*y - 1.0;
		// q, and its slopes: r's are ( 2, 1 ), s's ( 0, -1 ).
		mfem::real_t q = 1.0, qX = 0.0, qY = 0.0, qBefore = 0.0, qXBefore = 0.0, qYBefore = 0.0;
		Step const *step = steps.data();
		for ( int i = 0; i <= top; ++i )
		{
			if ( i > 0 )
			{
				mfem::real_t const a = i == 1 ? 1.0 : legendre[ static_cast<std::size_t>( i - 1 ) ][ 0 ];
				mfem::real_t const b = i == 1 ? 0.0 : legendre[ static_cast<std::size_t>( i - 1 ) ][ 1 ];
				mfem::real_t const next = a*r*q - b*s*s*qBefore;
				mfem::real_t const nextX = a*( 2.0*q + r*qX ) - b*s*s*qXBefore;
				mfem::real_t const nextY = a*( q + r*qY ) - b*( s*s*qYBefore - 2.0*s*qBefore );
				qBefore = q;
				qXBefore = qX;
				qYBefore = qY;
				q = next;
				qX = nextX;
				qY = nextY;
			}
			mfem::real_t p = 1.0, dp = 0.0, pBefore = 0.0, dpBefore = 0.0;
			for ( int j = 0; i + j <= top; ++j, ++step )
			{
				if ( j > 0 )
				{
					mfem::real_t const factor = step->slope*t + step->shift;
					mfem::real_t const next = factor*p - step->back*pBefore;
					mfem::real_t const dNext = 2.0*step->slope*p + factor*dp - step->back*dpBefore;
					pBefore = p;
					dpBefore = dp;
					p = next;
					dp = dNext;
				}
				if ( phi != nullptr )
					phi[ step->place ] = step->scale*q*p;
				phiX[ step->place ] = step->scale*qX*p;
				phiY[ step->place ] = step->scale*( qY*p + q*dp );
			}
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

	void ModalInverse::add( mfem::real_t const *modal, int first, int modes, mfem::real_t *nodal ) const
	{
		mfem::real_t const *column = inverse.data() + static_cast<std::size_t>( first )*static_cast<std::size_t>( count );
		for ( int j = 0; j < modes; ++j, column += count )
		{
			mfem::real_t const scale = modal[ j ];
			for ( int i = 0; i < count; ++i )
				nodal[ i ] += column[ i ]*scale;
		}
	}

	ExplicitL2Triangle::ExplicitL2Triangle( int degree, int basisType )
		: mfem::L2_TriangleElement( checked( degree ), basisType ), modes( degree ),
		  modal( scalarVandermonde( modes, GetNodes() ), GetDof() )
	{
	}

	void ExplicitL2Triangle::CalcShape( mfem::IntegrationPoint const &ip, mfem::Vector &shape ) const
	{
		Modes phi;
		modes.values<mfem::real_t>( ip.x, ip.y, phi.data() );
		mfem::real_t *const out = shape.HostWrite();
		std::fill_n( out, dof, mfem::real_t( 0 ) );
		modal.add( phi.data(), 0, dof, out );
	}

	void ExplicitL2Triangle::CalcDShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &dshape ) const
	{
		Modes phiX, phiY;
		modes.slopes( ip.x, ip.y, nullptr, phiX.data(), phiY.data() );
		mfem::real_t *const out = dshape.HostWrite();
		std::fill_n( out, 2*dof, mfem::real_t( 0 ) );
		modal.add( phiX.data(), 0, dof, out );
		modal.add( phiY.data(), 0, dof, out + dof );
	}

	ExplicitRTTriangle::ExplicitRTTriangle( int degree )
		: mfem::RT_TriangleElement( checked( degree ) ), modes( degree ),
		  modal( vectorVandermonde( modes, GetNodes() ), GetDof() )
	{
	}

	void ExplicitRTTriangle::CalcVShape( mfem::IntegrationPoint const &ip, mfem::DenseMatrix &shape ) const
	{
		Modes phi;
		modes.values<mfem::real_t>( ip.x, ip.y, phi.data() );
		int const m = modes.count();
		mfem::real_t *const out = shape.HostWrite();
		std::fill_n( out, 2*dof, mfem::real_t( 0 ) );
		modal.add( phi.data(), 0, m, out );
		modal.add( phi.data(), m, m, out + dof );
		// The top degree's, order of them, last among the m.
		std::array<mfem::real_t, maximumDegree + 1> radial;
		mfem::real_t const along[ 2 ] = { ip.x - centre, ip.y - centre };
		for ( int component = 0; component < 2; ++component )
		{
			for ( int i = 0; i < order; ++i )
				radial[ static_cast<std::size_t>( i ) ] = along[ component ]*phi[ static_cast<std::size_t>( m - order + i ) ];
			modal.add( radial.data(), 2*m, order, out + component*dof );
		}
	}

	void ExplicitRTTriangle::CalcDivShape( mfem::IntegrationPoint const &ip, mfem::Vector &divshape ) const
	{
		Modes phi, phiX, phiY;
		modes.slopes( ip.x, ip.y, phi.data(), phiX.data(), phiY.data() );
		int const m = modes.count();
		mfem::real_t *const out = divshape.HostWrite();
		std::fill_n( out, dof, mfem::real_t( 0 ) );
		modal.add( phiX.data(), 0, m, out );
		modal.add( phiY.data(), m, m, out );
		std::array<mfem::real_t, maximumDegree + 1> radial;
		for ( int i = 0; i < order; ++i )
		{
			std::size_t const at = static_cast<std::size_t>( m - order + i );
			radial[ static_cast<std::size_t>( i ) ]
				= 2.0*phi[ at ] + ( ip.x - centre )*phiX[ at ] + ( ip.y - centre )*phiY[ at ];
		}
		modal.add( radial.data(), 2*m, order, out );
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
