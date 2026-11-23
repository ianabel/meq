// Unit tests for meq::PointLocator's snap: which element a point just outside
// the mesh lands in, on the host loop's affine and curved routes and on the
// device kernel.
//
// THE SNAP RANKS ITS CANDIDATES BY THE PHYSICAL MISS |pt - T( ip )| of the
// clamped reference point, on every route. A reference-space overshoot cannot
// rank them: on an affine element it is in units of that element's size, and on
// a curved one MFEM's projected Newton writes a point of the closed reference
// element on every Outside result, so the overshoot reads exactly zero and a
// strict `<` keeps the first element in bin order. Each case below puts a
// point outside two elements where the first in bin order is the wrong one,
// so ranking by the overshoot fails it.
//
// The parity case runs the host loop first and then the kernel, under
// "debug" by default and cuda on request, as tests/unit/WarmStartTests.cpp:
//
//     MEQ_TEST_DEVICE=cuda build/tests/PointLocatorTests
//
// ctest registers the cuda arm as PointLocatorTests_cuda wherever MFEM has
// CUDA. The host cases configure no Device, so they come first.

#define BOOST_TEST_MODULE PointLocator
#include <boost/test/unit_test.hpp>

#include "meq/PointLocator.hpp"
#include "unit/DeviceKernels.hpp"

#include "mfem.hpp"

#include <cmath>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
	mfem::Device &deviceOnce()
	{
		char const *const requested = std::getenv( "MEQ_TEST_DEVICE" );
		static mfem::Device device( requested != nullptr && *requested != '\0' ? requested : "debug" );
		return device;
	}

	/*
	 * TWO DISJOINT TRIANGLES, A LARGE ONE FIRST IN BIN ORDER AND A SMALL ONE
	 * SECOND: A = ( 0, 0 ), ( 10, 0 ), ( 0, 10 ) and B = ( 10.5, 0 ),
	 * ( 10.6, 0 ), ( 10.5, 0.1 ). Two elements make one bin, so every point
	 * meets A before B.
	 *
	 * The point ( 10.45, 0.05 ) is 0.5/sqrt( 2 ) = 0.354 from A's hypotenuse
	 * and 0.05 from B's left edge. In reference coordinates it overshoots A by
	 * xi + eta - 1 = 0.05 and B by -xi = 0.5, so the overshoot picks A and the
	 * physical miss picks B, whose nearest point ( 10.5, 0.05 ) is 0.05 away.
	 */
	mfem::Mesh twoTriangles()
	{
		mfem::Mesh mesh( 2, 6, 2, 0, 2 );
		double const vertices[ 6 ][ 2 ] = {
			{ 0.0, 0.0 }, { 10.0, 0.0 }, { 0.0, 10.0 },
			{ 10.5, 0.0 }, { 10.6, 0.0 }, { 10.5, 0.1 } };
		for ( auto const &v : vertices )
			mesh.AddVertex( v[ 0 ], v[ 1 ] );
		int const a[ 3 ] = { 0, 1, 2 };
		int const b[ 3 ] = { 3, 4, 5 };
		mesh.AddTriangle( a, 1 );
		mesh.AddTriangle( b, 1 );
		mesh.FinalizeTriMesh( 1, 0, true );
		return mesh;
	}

	mfem::Vector cloud( std::vector<double> const &r, std::vector<double> const &z )
	{
		mfem::Vector positions( static_cast<int>( 2*r.size() ) );
		int const n = static_cast<int>( r.size() );
		for ( int p = 0; p < n; ++p )
		{
			positions( p ) = static_cast<mfem::real_t>( r[ static_cast<std::size_t>( p ) ] );
			positions( n + p ) = static_cast<mfem::real_t>( z[ static_cast<std::size_t>( p ) ] );
		}
		return positions;
	}

	/// The physical point a located point landed on: its element's map at
	/// the reported reference point.
	void landedPoint( mfem::Mesh &mesh, int element, double xi, double eta, double &r, double &z )
	{
		mfem::IsoparametricTransformation tr;
		mesh.GetElementTransformation( element, &tr );
		mfem::IntegrationPoint ip;
		ip.Set2( xi, eta );
		tr.SetIntPoint( &ip );
		mfem::Vector x( 2 );
		tr.Transform( ip, x );
		r = x( 0 );
		z = x( 1 );
	}

	/// The slack of a physical distance near 0.05 out of a 2x2 map, or out
	/// of a converged projected Newton, in either format.
	double distanceSlack();

	/// The reported reference point maps to B's nearest point, ( 10.5, 0.05 ).
	void expectLandedOnTheNearestPoint( mfem::Mesh &mesh, meq::PointLocator const &locator )
	{
		if ( locator.elements()[ 0 ] < 0 )
			return;
		double r = 0.0, z = 0.0;
		landedPoint( mesh, locator.elements()[ 0 ], locator.references()( 0 ), locator.references()( 1 ), r, z );
		BOOST_TEST( std::hypot( r - 10.5, z - 0.05 ) <= distanceSlack(),
		            "the snapped point lands at ( " << r << ", " << z << " ), not B's nearest point ( 10.5, 0.05 )" );
	}

	/// The slack of a physical distance near 0.05 out of a 2x2 map, or out
	/// of a converged projected Newton, in either format.
	double distanceSlack()
	{
		return std::max( 1.0e-9, 64.0*std::numeric_limits<mfem::real_t>::epsilon() );
	}

	/*
	 * A STRAIGHT-SIDED TRIANGULATION AND A CLOUD AROUND IT for the parity
	 * case: interior points, points a fraction of a bin outside each side,
	 * placed at 0.37 of an edge so that no two elements tie for the nearest
	 * boundary point, and points a long way off that no element may claim.
	 */
	mfem::Mesh triangulation()
	{
		return mfem::Mesh::MakeCartesian2D( 4, 3, mfem::Element::TRIANGLE, false, 1.7, 0.9 );
	}

	mfem::Vector parityCloud()
	{
		std::vector<double> r, z;
		// Interior, off every edge: a fixed scatter.
		for ( int k = 0; k < 40; ++k )
		{
			r.push_back( 0.05 + 1.6*std::fmod( 0.618034*k + 0.137, 1.0 ) );
			z.push_back( 0.04 + 0.82*std::fmod( 0.414214*k + 0.291, 1.0 ) );
		}
		// Just outside each side, at 0.37 of each boundary edge.
		for ( int i = 0; i < 4; ++i )
		{
			double const x = 0.425*( i + 0.37 );
			r.push_back( x ); z.push_back( -0.02 );
			r.push_back( x ); z.push_back( 0.9 + 0.031 );
		}
		for ( int j = 0; j < 3; ++j )
		{
			double const y = 0.3*( j + 0.37 );
			r.push_back( -0.017 ); z.push_back( y );
			r.push_back( 1.7 + 0.023 ); z.push_back( y );
		}
		// Far off: past the snap's one-bin cap.
		r.push_back( -2.0 ); z.push_back( 0.4 );
		r.push_back( 0.8 ); z.push_back( 3.0 );
		return cloud( r, z );
	}
}

// THE AFFINE ROUTE: the large element first in bin order overshoots less, and
// the small one is nearer. The snap must land in the small one, 0.05 away.
BOOST_AUTO_TEST_CASE( theAffineSnapLandsInThePhysicallyNearestElement )
{
	mfem::Mesh mesh = twoTriangles();
	meq::PointLocator locator( mesh );
	locator.locate( cloud( { 10.45 }, { 0.05 } ) );

	BOOST_TEST_REQUIRE( locator.codes()[ 0 ] == 1u, "the point is outside both elements and within a bin of each" );
	BOOST_TEST( locator.elements()[ 0 ] == 1,
	            "snapped into element " << locator.elements()[ 0 ] << ", 0.354 m away, where element 1 is 0.05 m "
	            "away: the snap ranked by the reference-space overshoot, which is in units of each element's size" );
	BOOST_TEST( std::abs( locator.distances()[ 0 ] - 0.05 ) <= distanceSlack(),
	            "distance " << locator.distances()[ 0 ] << " against 0.05" );
	expectLandedOnTheNearestPoint( mesh, locator );
}

// THE CURVED ROUTE: the same two elements on second-order nodes, so every
// element takes the inverse transformation's projected Newton. Both return
// Outside with a point on the closed reference element, an overshoot of
// exactly zero, so the first in bin order wins any ranking by it.
BOOST_AUTO_TEST_CASE( theCurvedSnapLandsInThePhysicallyNearestElement )
{
	mfem::Mesh mesh = twoTriangles();
	mesh.SetCurvature( 2 );
	meq::PointLocator locator( mesh );
	BOOST_TEST_REQUIRE( !locator.grid().affine, "second-order nodes must take the Newton route" );
	locator.locate( cloud( { 10.45 }, { 0.05 } ) );

	BOOST_TEST_REQUIRE( locator.codes()[ 0 ] == 1u, "the point is outside both elements and within a bin of each" );
	BOOST_TEST( locator.elements()[ 0 ] == 1,
	            "snapped into element " << locator.elements()[ 0 ] << " where element 1 is nearest: on a curved "
	            "element every Outside overshoot reads zero, so ranking by it keeps the first in bin order" );
	BOOST_TEST( std::abs( locator.distances()[ 0 ] - 0.05 ) <= distanceSlack(),
	            "distance " << locator.distances()[ 0 ] << " against 0.05" );
	expectLandedOnTheNearestPoint( mesh, locator );
}

// THE SNAP'S REACH IS THE CALLER'S: the point 0.05 m outside, in a mesh whose
// one bin is 10.6 m wide, snaps at the default reach of a bin and is a miss at
// a thousandth of one -- on the affine route, the curved route, and (under a
// Device, in the parity case below) the kernel.
BOOST_AUTO_TEST_CASE( aPointBeyondTheSnapReachIsAMiss )
{
	for ( bool const curved : { false, true } )
	{
		mfem::Mesh mesh = twoTriangles();
		if ( curved )
			mesh.SetCurvature( 2 );
		meq::PointLocator locator( mesh );
		locator.setSnapReach( 1.0e-3 );
		locator.locate( cloud( { 10.45, 10.5 - 1.0e-6 }, { 0.05, 0.05 } ) );
		BOOST_TEST( locator.codes()[ 0 ] == 2u, ( curved ? "curved" : "affine" )
		            << ": a point 0.05 m out snapped with a reach of 0.0106 m" );
		BOOST_TEST( locator.codes()[ 1 ] != 2u, ( curved ? "curved" : "affine" )
		            << ": a point 1e-6 m out of element 1 is a miss at a reach of 0.0106 m" );
	}
	mfem::Mesh mesh = twoTriangles();
	meq::PointLocator locator( mesh );
	BOOST_CHECK_THROW( locator.setSnapReach( 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( locator.setSnapReach( std::numeric_limits<double>::quiet_NaN() ), std::invalid_argument );
}

// THE DEVICE KERNEL ANSWERS AS THE HOST LOOP: the same codes and elements, and
// the same reference points and distances to round-off, over interior points,
// snapped points and misses -- and the wrong-rank point of the first case.
BOOST_AUTO_TEST_CASE( theDeviceKernelSnapsAsTheHostLoopDoes, *meq::tests::requiresDeviceKernels() )
{
	BOOST_TEST_REQUIRE( !mfem::Device::IsConfigured(),
	                    "the host answers are taken before the Device is configured: run this case in its own "
	                    "process, or after the host cases" );

	struct Case
	{
		mfem::Mesh mesh;
		mfem::Vector positions;
	};
	std::vector<Case> cases;
	cases.reserve( 3 );   // the locators borrow the meshes
	cases.push_back( { triangulation(), parityCloud() } );
	cases.push_back( { twoTriangles(), cloud( { 10.45, 5.0, 10.52 }, { 0.05, 5.2, 0.03 } ) } );
	cases.push_back( { twoTriangles(), cloud( { 10.45, 10.5 - 1.0e-4 }, { 0.05, 0.05 } ) } );

	struct Answer
	{
		std::vector<int> element;
		std::vector<unsigned int> code;
		std::vector<double> reference, distance;
	};
	auto answer = [ & ]( Case &c, bool device )
	{
		meq::PointLocator locator( c.mesh );
		// The third case at a thousandth of a bin: one snap, one miss.
		if ( &c == &cases.back() )
			locator.setSnapReach( 1.0e-3 );
		locator.locate( c.positions );
		BOOST_TEST_REQUIRE( locator.usedDevice() == device,
		                    ( device ? "the kernel did not run under the Device" : "the host loop did not run" ) );
		Answer a;
		for ( int p = 0; p < locator.codes().Size(); ++p )
		{
			a.element.push_back( locator.elements()[ p ] );
			a.code.push_back( locator.codes()[ p ] );
			a.distance.push_back( locator.distances()[ p ] );
		}
		mfem::Vector const &reference = locator.references();
		for ( int k = 0; k < reference.Size(); ++k )
			a.reference.push_back( reference( k ) );
		return a;
	};

	std::vector<Answer> host;
	for ( Case &c : cases )
		host.push_back( answer( c, false ) );
	deviceOnce();
	for ( std::size_t i = 0; i < cases.size(); ++i )
	{
		Answer const device = answer( cases[ i ], true );
		Answer const &expected = host[ i ];
		int snapped = 0, missed = 0;
		for ( std::size_t p = 0; p < expected.code.size(); ++p )
		{
			BOOST_TEST( device.code[ p ] == expected.code[ p ], "case " << i << " point " << p << ": code" );
			BOOST_TEST( device.element[ p ] == expected.element[ p ], "case " << i << " point " << p << ": element" );
			double const slack = 16.0*std::numeric_limits<mfem::real_t>::epsilon();
			BOOST_TEST( std::abs( device.distance[ p ] - expected.distance[ p ] )
			            <= slack*( 1.0 + expected.distance[ p ] ), "case " << i << " point " << p << ": distance" );
			for ( std::size_t d = 0; d < 2; ++d )
				BOOST_TEST( std::abs( device.reference[ 2*p + d ] - expected.reference[ 2*p + d ] ) <= slack,
				            "case " << i << " point " << p << ": reference" );
			snapped += expected.code[ p ] == 1u;
			missed += expected.code[ p ] == 2u;
		}
		// The arms must each be exercised, or the case cannot fail.
		BOOST_TEST( snapped > 0, "case " << i << ": no point was snapped" );
		if ( i == 2 )
			BOOST_TEST( ( missed == 1 && expected.code[ 0 ] == 2u ), "case 2: the point beyond the reach must be the miss" );
		if ( i == 0 )
			BOOST_TEST( missed == 2, "case 0: the two far points must be misses" );
		if ( i == 1 )
			BOOST_TEST( device.element[ 0 ] == 1, "the kernel snapped the wrong-rank point into element "
			            << device.element[ 0 ] << ", not the nearer element 1" );
	}
}
