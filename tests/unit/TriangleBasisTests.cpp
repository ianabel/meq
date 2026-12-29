// meq::L2Collection and meq::RTCollection hand out MFEM's triangle bases with
// the inverse Vandermonde formed once (TriangleBasis.hpp). MFEM's own elements
// are the reference: the same functions at every order, and the same name, dof
// count and node set. T's condition grows with the order, to 1e3 or so at
// k = 6, and MFEM's own LU solve loses that much too, so the two are held
// together to round-off up to k = 5, RT_3 for the vector element, and, at every
// order, each to the polynomials it must reproduce: the explicit form no worse
// than four times MFEM's.

#define BOOST_TEST_MODULE TriangleBasisTests
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>

#include <mfem.hpp>

#include "meq/AffineMap.hpp"
#include "meq/TriangleBasis.hpp"

namespace
{
	constexpr double eps = std::numeric_limits<mfem::real_t>::epsilon();

	/// The largest entry of |a - b|.
	double apart( mfem::DenseMatrix const &a, mfem::DenseMatrix const &b )
	{
		double worst = 0.0;
		for ( int j = 0; j < a.Width(); ++j )
			for ( int i = 0; i < a.Height(); ++i )
				worst = std::max( worst, static_cast<double>( std::abs( a( i, j ) - b( i, j ) ) ) );
		return worst;
	}

	/// A polynomial of degree k, of size one on the triangle.
	double polynomial( int k, double x, double y )
	{
		return std::pow( 0.8*x - 0.55*y + 0.1, k ) + std::pow( 0.3 + 0.5*y, k );
	}

	double apart( mfem::Vector const &a, mfem::Vector const &b )
	{
		double worst = 0.0;
		for ( int i = 0; i < a.Size(); ++i )
			worst = std::max( worst, static_cast<double>( std::abs( a( i ) - b( i ) ) ) );
		return worst;
	}
}

BOOST_AUTO_TEST_CASE( theL2TriangleIsMfems )
{
	for ( int const type : { mfem::BasisType::GaussLobatto, mfem::BasisType::GaussLegendre } )
		for ( int k = 0; k <= 7; ++k )
		{
			if ( k == 0 && type == mfem::BasisType::GaussLobatto )
				continue;
			meq::L2Collection const collection( k, 2, type );
			mfem::L2_FECollection const reference( k, 2, type );
			BOOST_TEST( std::string( collection.Name() ) == reference.Name() );
			mfem::FiniteElement const &own = *collection.FiniteElementForGeometry( mfem::Geometry::TRIANGLE );
			mfem::FiniteElement const &theirs = *reference.FiniteElementForGeometry( mfem::Geometry::TRIANGLE );
			BOOST_TEST_REQUIRE( dynamic_cast<meq::ExplicitL2Triangle const *>( &own ) != nullptr );
			BOOST_TEST_REQUIRE( own.GetDof() == theirs.GetDof() );

			mfem::Vector a( own.GetDof() ), b( own.GetDof() );
			mfem::DenseMatrix da( own.GetDof(), 2 ), db( own.GetDof(), 2 );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::TRIANGLE, 2*k + 3 );
			double value = 0.0, slope = 0.0, ownMiss = 0.0, theirMiss = 0.0;
			auto at = [ & ]( mfem::IntegrationPoint const &ip )
			{
				own.CalcShape( ip, a );
				theirs.CalcShape( ip, b );
				value = std::max( value, apart( a, b ) );
				own.CalcDShape( ip, da );
				theirs.CalcDShape( ip, db );
				slope = std::max( slope, apart( da, db ) );
				double ownSum = 0.0, theirSum = 0.0;
				for ( int i = 0; i < own.GetDof(); ++i )
				{
					double const nodal = polynomial( k, own.GetNodes().IntPoint( i ).x, own.GetNodes().IntPoint( i ).y );
					ownSum += nodal*a( i );
					theirSum += nodal*b( i );
				}
				ownMiss = std::max( ownMiss, std::abs( ownSum - polynomial( k, ip.x, ip.y ) ) );
				theirMiss = std::max( theirMiss, std::abs( theirSum - polynomial( k, ip.x, ip.y ) ) );
			};
			for ( int i = 0; i < rule.GetNPoints(); ++i )
				at( rule.IntPoint( i ) );
			// Beside the element, where an extrapolated read lands.
			mfem::IntegrationPoint outside;
			outside.Set2( -0.05, 0.4 );
			at( outside );
			std::printf( "  L2 k = %d, basis %d: values %.1e, slopes %.1e; a polynomial missed by %.1e, MFEM's by "
			             "%.1e\n", k, type, value, slope, ownMiss, theirMiss );
			BOOST_TEST( ownMiss <= 4.0*theirMiss + 20.0*eps );
			if ( k > 5 )
				continue;
			BOOST_TEST( value <= 100.0*eps );
			BOOST_TEST( slope <= 1000.0*( k + 1 )*eps );
		}
}

BOOST_AUTO_TEST_CASE( theRaviartThomasTriangleIsMfems )
{
	for ( int k = 0; k <= 6; ++k )
	{
		meq::RTCollection const collection( k, 2 );
		mfem::RT_FECollection const reference( k, 2 );
		BOOST_TEST( std::string( collection.Name() ) == reference.Name() );
		mfem::FiniteElement const &own = *collection.FiniteElementForGeometry( mfem::Geometry::TRIANGLE );
		mfem::FiniteElement const &theirs = *reference.FiniteElementForGeometry( mfem::Geometry::TRIANGLE );
		BOOST_TEST_REQUIRE( dynamic_cast<meq::ExplicitRTTriangle const *>( &own ) != nullptr );
		BOOST_TEST_REQUIRE( own.GetDof() == theirs.GetDof() );
		mfem::DenseMatrix a( own.GetDof(), 2 ), b( own.GetDof(), 2 );
		mfem::Vector da( own.GetDof() ), db( own.GetDof() );
		mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::TRIANGLE, 2*k + 3 );
		// A field of degree k and its projection, which reads the nodes and
		// their normals and no shape function.
		mfem::VectorFunctionCoefficient field( 2, [ k ]( mfem::Vector const &x, mfem::Vector &f )
		{
			f( 0 ) = polynomial( k, x( 0 ), x( 1 ) );
			f( 1 ) = polynomial( k, x( 1 ), x( 0 ) ) - 0.5;
		} );
		mfem::IsoparametricTransformation identity;
		identity.SetIdentityTransformation( mfem::Geometry::TRIANGLE );
		mfem::Vector nodal( own.GetDof() ), exact( 2 ), sum( 2 );
		theirs.Project( field, identity, nodal );
		double value = 0.0, slope = 0.0, ownMiss = 0.0, theirMiss = 0.0;
		for ( int i = 0; i < rule.GetNPoints(); ++i )
		{
			own.CalcVShape( rule.IntPoint( i ), a );
			theirs.CalcVShape( rule.IntPoint( i ), b );
			value = std::max( value, apart( a, b ) );
			own.CalcDivShape( rule.IntPoint( i ), da );
			theirs.CalcDivShape( rule.IntPoint( i ), db );
			slope = std::max( slope, apart( da, db ) );
			mfem::IntegrationPoint const &ip = rule.IntPoint( i );
			identity.SetIntPoint( &ip );
			field.Eval( exact, identity, ip );
			a.MultTranspose( nodal, sum );
			ownMiss = std::max( ownMiss, apart( sum, exact ) );
			b.MultTranspose( nodal, sum );
			theirMiss = std::max( theirMiss, apart( sum, exact ) );
		}
		std::printf( "  RT k = %d: values %.1e, divergence %.1e; a field missed by %.1e, MFEM's by %.1e\n", k, value,
		             slope, ownMiss, theirMiss );
		BOOST_TEST( ownMiss <= 4.0*theirMiss + 20.0*eps );
		if ( k > 3 )
			continue;
		BOOST_TEST( value <= 200.0*eps );
		BOOST_TEST( slope <= 2000.0*( k + 1 )*eps );
	}
}

// The clone is what the reconstruction's own spaces are made from; every other
// geometry is MFEM's.
BOOST_AUTO_TEST_CASE( aCloneKeepsTheTypeAndOtherShapesAreMfems )
{
	meq::L2Collection const flux( 3, 2, mfem::BasisType::GaussLobatto );
	std::unique_ptr<mfem::FiniteElementCollection> const up( flux.Clone( 4 ) );
	BOOST_TEST( dynamic_cast<meq::L2Collection const *>( up.get() ) != nullptr );
	BOOST_TEST( std::string( up->Name() ) == mfem::L2_FECollection( 4, 2, mfem::BasisType::GaussLobatto ).Name() );
	BOOST_TEST( up->FiniteElementForGeometry( mfem::Geometry::TRIANGLE )->GetDof() == 15 );
	BOOST_TEST( dynamic_cast<mfem::L2_QuadrilateralElement const *>(
	            flux.FiniteElementForGeometry( mfem::Geometry::SQUARE ) ) != nullptr );
	std::unique_ptr<mfem::FiniteElementCollection> const total( meq::RTCollection( 2, 2 ).Clone( 3 ) );
	BOOST_TEST( dynamic_cast<meq::RTCollection const *>( total.get() ) != nullptr );
	// By name, as a stored field asks: the explicit element for the name the
	// solve's space has, and MFEM's collection for any other.
	BOOST_TEST( dynamic_cast<meq::L2Collection const *>(
	                meq::collectionNamed( meq::L2Collection( 3, 2, mfem::BasisType::GaussLobatto ).Name() ).get() )
	            != nullptr );
	BOOST_TEST( dynamic_cast<meq::L2Collection const *>( meq::collectionNamed( "L2Int_2D_P2" ).get() ) == nullptr );
	BOOST_TEST( dynamic_cast<meq::L2Collection const *>( meq::collectionNamed( "H1_2D_P2" ).get() ) == nullptr );
	// Past the explicit elements' degree, MFEM's own.
	meq::L2Collection const high( meq::explicitBasisDegree + 1, 2 );
	BOOST_TEST( dynamic_cast<meq::ExplicitL2Triangle const *>( high.FiniteElementForGeometry( mfem::Geometry::TRIANGLE ) )
	            == nullptr );
	BOOST_TEST( high.FiniteElementForGeometry( mfem::Geometry::TRIANGLE ) != nullptr );
}

// meq::mapWeight() and meq::mapPoint() are MFEM's element map to the bit on a
// straight triangle, whatever its orientation, and MFEM's own call on a
// curved one and on a quadrilateral (AffineMap.hpp).
namespace
{
	/// Every rule point of every element, bit for bit.
	void isMfems( mfem::Mesh &mesh, bool expectStraight )
	{
		int apart = 0, weights = 0;
		double worst = 0.0;
		mfem::Vector own, theirs;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation map;
			mesh.GetElementTransformation( e, &map );
			BOOST_TEST( ( meq::straightTriangle( map ) != nullptr ) == expectStraight );
			mfem::IntegrationRule const &rule = mfem::IntRules.Get( mesh.GetElementBaseGeometry( e ), 9 );
			for ( int i = 0; i < rule.GetNPoints(); ++i )
			{
				mfem::IntegrationPoint const &ip = rule.IntPoint( i );
				map.SetIntPoint( &ip );
				map.Transform( ip, theirs );
				meq::mapPoint( map, ip, own );
				if ( own( 0 ) != theirs( 0 ) || own( 1 ) != theirs( 1 ) )
					++apart;
				if ( meq::mapWeight( map ) != map.Weight() )
				{
					++weights;
					worst = std::max( worst, std::abs( meq::mapWeight( map )/map.Weight() - 1.0 ) );
				}
			}
		}
		BOOST_TEST( apart == 0 );
		BOOST_TEST( weights == 0, weights << " weights apart, by up to " << worst );
	}

	mfem::Mesh distorted( mfem::Element::Type type )
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( 7, 9, type, false, 1.7, 2.3 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			double *const x = mesh.GetVertex( v );
			x[ 0 ] += 0.03*std::sin( 7.0*x[ 1 ] + 1.3*v );
			x[ 1 ] += 0.04*std::cos( 5.0*x[ 0 ] ) - 1.1;
		}
		return mesh;
	}
}

BOOST_AUTO_TEST_CASE( aStraightTrianglesMapIsMfemsToTheBit )
{
	mfem::Mesh mesh = distorted( mfem::Element::TRIANGLE );
	isMfems( mesh, true );
	// Straight and carrying nodes: another basis, so MFEM's own.
	mesh.SetCurvature( 1 );
	isMfems( mesh, false );
}

BOOST_AUTO_TEST_CASE( everyOtherMapIsMfemsOwn )
{
	mfem::Mesh curved = distorted( mfem::Element::TRIANGLE );
	curved.SetCurvature( 3 );
	isMfems( curved, false );
	mfem::Mesh quadrilaterals = distorted( mfem::Element::QUADRILATERAL );
	isMfems( quadrilaterals, false );
}
