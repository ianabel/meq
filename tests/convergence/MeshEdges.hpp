#ifndef MEQ_TESTS_MESH_EDGES_HPP
#define MEQ_TESTS_MESH_EDGES_HPP

/*
 * THE MIRROR FIXTURE'S ELEMENT EDGES, AND WHETHER A NODE'S STENCIL CROSSES
 * ONE. The family reads B off q~, continuous across faces with a gradient
 * that jumps there, so a line node whose difference stencil crosses a face
 * has no derivative to compare (MEASUREMENTS.md M-673).
 */

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "SessionCases.hpp"

namespace meq::test::session
{
	/// The fixture mesh's edges, each as its two vertices ( R, z ).
	inline std::vector<std::array<double, 4>> meshEdges()
	{
		std::string path = std::string( mirrorScratch() ) + "/session-mirror.msh";
		if ( !std::filesystem::exists( path ) )
			path = "session-mirror.msh";
		BOOST_TEST_REQUIRE( std::filesystem::exists( path ), "the fixture's mesh, session-mirror.msh" );
		mfem::Mesh mesh( path.c_str(), 1, 1 );
		std::vector<std::array<double, 4>> out( static_cast<std::size_t>( mesh.GetNEdges() ) );
		mfem::Array<int> vertices;
		for ( int i = 0; i < mesh.GetNEdges(); ++i )
		{
			mesh.GetEdgeVertices( i, vertices );
			mfem::real_t const *a = mesh.GetVertex( vertices[ 0 ] ), *b = mesh.GetVertex( vertices[ 1 ] );
			out[ static_cast<std::size_t>( i ) ] = { a[ 0 ], a[ 1 ], b[ 0 ], b[ 1 ] };
		}
		return out;
	}

	/// Whether the segment p q crosses an edge, each strictly on its own
	/// side of the other's line: a node moving along a face does not. An end
	/// of p q within round-off of the edge's line is on it -- a line's end
	/// nodes slide along the throat planes' own faces, z = +-1.5 to the last
	/// bit or two.
	inline bool crossesAnEdge( std::vector<std::array<double, 4>> const &edges, double pr, double pz, double qr,
	                           double qz )
	{
		auto orient = []( double ar, double az, double br, double bz, double cr, double cz )
		{
			return ( br - ar )*( cz - az ) - ( bz - az )*( cr - ar );
		};
		double const lowR = std::min( pr, qr ), highR = std::max( pr, qr );
		double const lowZ = std::min( pz, qz ), highZ = std::max( pz, qz );
		for ( std::array<double, 4> const &e : edges )
		{
			if ( std::max( e[ 0 ], e[ 2 ] ) < lowR || std::min( e[ 0 ], e[ 2 ] ) > highR
			     || std::max( e[ 1 ], e[ 3 ] ) < lowZ || std::min( e[ 1 ], e[ 3 ] ) > highZ )
				continue;
			double const length = std::hypot( e[ 2 ] - e[ 0 ], e[ 3 ] - e[ 1 ] );
			double const size = std::max( { std::abs( e[ 0 ] ), std::abs( e[ 1 ] ), std::abs( e[ 2 ] ), std::abs( e[ 3 ] ) } );
			double const onTheLine = 64.0*std::numeric_limits<double>::epsilon()*size*length;
			double const p = orient( e[ 0 ], e[ 1 ], e[ 2 ], e[ 3 ], pr, pz );
			double const q = orient( e[ 0 ], e[ 1 ], e[ 2 ], e[ 3 ], qr, qz );
			if ( std::abs( p ) > onTheLine && std::abs( q ) > onTheLine && p*q < 0.0
			     && orient( pr, pz, qr, qz, e[ 0 ], e[ 1 ] )*orient( pr, pz, qr, qz, e[ 2 ], e[ 3 ] ) < 0.0 )
				return true;
		}
		return false;
	}
}

#endif
