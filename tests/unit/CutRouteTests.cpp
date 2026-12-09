// The exact cut rule's device route, src/meq/CutRoute and CutKernels.hpp:
// EDGE-NEWTON-PLAN.md section 5.3's K1 to K4, stage CE-6.
//
// What is asserted:
//
//   * K3 ON THE HOST: meq::cutRuleLeaves() and meq::cutLeafPoint() -- the
//     device's construction, called as host functions -- give meq::CutRule::
//     build()'s certificate, counts, points and the points' motion
//     (meq::cutLeafPointMotion(), the rule's own derivative) TO THE BIT, in
//     double and in single, on every configuration CutRuleTests builds and
//     on cut polynomials of degree 1 to 4 at the derived construction. They
//     are build()'s arithmetic in build()'s order, so nothing less is right.
//   * K1 ON THE HOST: meq::cutRuleClassify() is CutRule::classify().
//   * THE BOUND: a construction past the leaf capacity or the point bound
//     says OVERFLOW, and the derived bound is what CutRoute.hpp says.
//   * THE KERNELS (a CUDA build; skipped loudly without one): K1 and K2's
//     list against the host's certificate on every element of a mesh, K3's
//     points against build() to the bit, and K4's rows, blocks and border
//     parts against SourceIntegrator's own host loops on the same cut
//     elements.

#define BOOST_TEST_MODULE CutRouteTests
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "meq/CutKernels.hpp"
#include "meq/CutRoute.hpp"
#include "meq/CutRule.hpp"

#include "DeviceKernels.hpp"

using meq::CutClass;
using meq::CutQuadrature;
using meq::CutRule;
using meq::CutRuleOptions;

namespace
{
	using Scalars = boost::mpl::list< double, float >;

	/// Bernstein coefficients of @a f on the reference triangle, from its
	/// values at the rule's lattice, rounded once.
	template< typename Real >
	std::vector< Real > coefficientsOf( CutRule< Real > const &rule, std::function< double( double, double ) > const &f )
	{
		int const count = rule.coefficientCount();
		std::vector< Real > values( static_cast< std::size_t >( count ) );
		std::vector< Real > coefficients( static_cast< std::size_t >( count ) );
		for ( int k = 0; k < count; ++k )
		{
			Real a = 0;
			Real b = 0;
			rule.latticePoint( k, a, b );
			values[ static_cast< std::size_t >( k ) ] = static_cast< Real >( f( a, b ) );
		}
		rule.bernsteinFromLattice( values.data(), coefficients.data() );
		return coefficients;
	}

	/// The discs of CutRuleTests' configurations, as level sets.
	struct Disc
	{
		char const *name;
		double cx, cy, r;
	};

	template< typename Real >
	std::vector< Disc > discs()
	{
		double const depth = std::max( 1.0e-6, 1.0e4*static_cast< double >( std::numeric_limits< Real >::epsilon() ) );
		return { { "one-signed inside", 0.3, 0.3, 2.0 },
		         { "one-signed outside", 3.0, 3.0, 0.5 },
		         { "single cut", 0.0, 0.0, 0.6 },
		         { "single cut, off-centre", 0.55, 0.4, 0.37 },
		         { "through a vertex", 0.5, -0.2, std::sqrt( 0.29 ) },
		         { "tangent to an edge", 0.375, 0.25, 0.25 },
		         { "closed curve", 0.3, 0.3, 0.04 },
		         { "pocket", 0.5, -( 0.3 - depth ), 0.3 } };
	}

	/// A cut polynomial of degree @a n: a tilted plane through the triangle,
	/// bent by every monomial up to n with deterministic small weights.
	std::function< double( double, double ) > bentPlane( int n, int trial )
	{
		return [ n, trial ]( double x, double y )
		{
			double value = 0.37 + 0.11*trial - 0.9*x - 0.6*y;
			for ( int a = 0; a <= n; ++a )
				for ( int b = 0; a + b <= n; ++b )
					if ( a + b >= 2 )
						value += 0.3*std::cos( 1.7*a + 2.3*b + 0.9*trial )*std::pow( x, a )*std::pow( y, b );
			return value;
		};
	}

	/// The device's construction, run on the host, expanded into a
	/// CutQuadrature in build()'s order, with its motion as build()'s
	/// lays it out (each point's dx, dy and dw against every coefficient).
	template< typename Real >
	meq::CutElementRecord deviceRule( CutRule< Real > const &rule, std::vector< Real > const &coefficients,
	                                  int capacity, int pointBound, CutQuadrature< Real > &q )
	{
		meq::CutTables< Real > const t = rule.tables();
		std::vector< meq::CutLeaf< Real > > leaves( static_cast< std::size_t >( capacity ) );
		int const stride = meq::cutLeafMotionStride( t );
		std::vector< Real > motion( static_cast< std::size_t >( capacity*stride ) );
		meq::CutElementRecord record{};
		meq::cutRuleLeaves( t, coefficients.data(), leaves.data(), capacity, pointBound, record, motion.data() );
		int const count = t.count;
		q.inside.assign( static_cast< std::size_t >( record.inside ), {} );
		q.outside.assign( static_cast< std::size_t >( record.outside ), {} );
		q.surface.assign( static_cast< std::size_t >( record.surface ), {} );
		q.insideMotion.assign( static_cast< std::size_t >( 3*count*record.inside ), Real( 0 ) );
		q.outsideMotion.assign( static_cast< std::size_t >( 3*count*record.outside ), Real( 0 ) );
		q.motionCount = count;
		q.classification = static_cast< CutClass >( record.classification );
		if ( record.overflow )
			return record;
		for ( int l = 0; l < record.leaves; ++l )
		{
			meq::CutLeaf< Real > const &leaf = leaves[ static_cast< std::size_t >( l ) ];
			for ( int index = 0; index < meq::cutLeafPointCount( t, leaf ); ++index )
			{
				int side = 0, at = 0;
				Real x = 0, y = 0, w = 0, nx = 0, ny = 0;
				meq::cutLeafPoint( t, leaf, index, side, at, x, y, w, nx, ny );
				std::size_t const k = static_cast< std::size_t >( at );
				if ( side == static_cast< int >( meq::CutRuleSide::Inside ) )
					q.inside[ k ] = { x, y, w };
				else if ( side == static_cast< int >( meq::CutRuleSide::Outside ) )
					q.outside[ k ] = { x, y, w };
				else
					q.surface[ k ] = { x, y, w, nx, ny };
				if ( side == static_cast< int >( meq::CutRuleSide::Surface ) )
					continue;
				Real *const into = ( side == static_cast< int >( meq::CutRuleSide::Inside ) ? q.insideMotion
				                                                                             : q.outsideMotion ).data()
				                   + 3*count*at;
				meq::cutLeafPointMotion( t, leaf, motion.data() + l*stride, index, into, into + count,
				                         into + 2*count );
			}
		}
		return record;
	}

	/// build() and the device's construction, held to each other to the bit.
	template< typename Real >
	void requireTheSameRule( CutRule< Real > const &rule, std::vector< Real > const &coefficients,
	                         std::string const &name )
	{
		CutQuadrature< Real > host;
		CutClass const certificate = rule.build( coefficients.data(), host, true );
		CutQuadrature< Real > device;
		meq::CutElementRecord const record = deviceRule( rule, coefficients, 4096, 1 << 30, device );
		BOOST_TEST_CONTEXT( name << ", degree " << rule.degree() << ", m " << rule.options().interfaceOrder
		                         << ", p " << rule.options().gaussPoints )
		{
			BOOST_TEST_REQUIRE( record.overflow == 0 );
			BOOST_TEST( record.classification == static_cast< int >( certificate ) );
			BOOST_TEST( static_cast< int >( rule.classify( coefficients.data() ) )
			            == meq::cutRuleClassify( rule.tables(), coefficients.data() ) );
			BOOST_TEST( record.levelSetEvaluations == host.counts.levelSetEvaluations );
			BOOST_TEST( record.subdivisions == host.counts.subdivisions );
			BOOST_TEST( record.deepest == host.counts.deepest );
			BOOST_TEST( record.capped == host.counts.capped );
			BOOST_TEST( record.cutLeaves == host.counts.cutLeaves );
			BOOST_TEST( record.uncutLeaves == host.counts.uncutLeaves );
			BOOST_TEST( record.snappedCorners == host.counts.snappedCorners );
			BOOST_TEST( record.snappedEdges == host.counts.snappedEdges );
			BOOST_TEST( record.interfaceRefinements == host.counts.interfaceRefinements );
			BOOST_TEST_REQUIRE( device.inside.size() == host.inside.size() );
			BOOST_TEST_REQUIRE( device.outside.size() == host.outside.size() );
			BOOST_TEST_REQUIRE( device.surface.size() == host.surface.size() );
			int mismatched = 0;
			for ( std::size_t i = 0; i < host.inside.size(); ++i )
				mismatched += !( host.inside[ i ].x == device.inside[ i ].x && host.inside[ i ].y == device.inside[ i ].y
				                 && host.inside[ i ].weight == device.inside[ i ].weight );
			for ( std::size_t i = 0; i < host.outside.size(); ++i )
				mismatched += !( host.outside[ i ].x == device.outside[ i ].x
				                 && host.outside[ i ].y == device.outside[ i ].y
				                 && host.outside[ i ].weight == device.outside[ i ].weight );
			for ( std::size_t i = 0; i < host.surface.size(); ++i )
				mismatched += !( host.surface[ i ].x == device.surface[ i ].x
				                 && host.surface[ i ].y == device.surface[ i ].y
				                 && host.surface[ i ].weight == device.surface[ i ].weight
				                 && host.surface[ i ].normalX == device.surface[ i ].normalX
				                 && host.surface[ i ].normalY == device.surface[ i ].normalY );
			BOOST_TEST( mismatched == 0, mismatched << " points differ from build()'s" );
			BOOST_TEST_REQUIRE( host.motionCount == device.motionCount );
			BOOST_TEST_REQUIRE( device.insideMotion.size() == host.insideMotion.size() );
			BOOST_TEST_REQUIRE( device.outsideMotion.size() == host.outsideMotion.size() );
			int moved = 0;
			for ( std::size_t i = 0; i < host.insideMotion.size(); ++i )
				moved += !( host.insideMotion[ i ] == device.insideMotion[ i ] );
			for ( std::size_t i = 0; i < host.outsideMotion.size(); ++i )
				moved += !( host.outsideMotion[ i ] == device.outsideMotion[ i ] );
			BOOST_TEST( moved == 0, moved << " motion entries differ from build()'s" );
		}
	}

	/// The derived construction at degree @a k (meq::cutRuleOptions()'s,
	/// at extraOrder 4): m = 2k + 4, p for the volume degree 2k + 4.
	template< typename Real >
	CutRuleOptions< Real > derived( int k )
	{
		CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
		options.interfaceOrder = 2*k + 4;
		options.gaussPoints = meq::cutGaussPoints( 2*k + 4, 2*k + 4 );
		return options;
	}
}

BOOST_AUTO_TEST_CASE_TEMPLATE( theDevicesConstructionIsBuildsOnEveryConfiguration, Real, Scalars )
{
	CutRule< Real > const rule( 2 );
	for ( Disc const &disc : discs< Real >() )
	{
		std::vector< Real > const coefficients = coefficientsOf< Real >( rule, [ & ]( double x, double y )
		{
			return disc.r*disc.r - ( x - disc.cx )*( x - disc.cx ) - ( y - disc.cy )*( y - disc.cy );
		} );
		requireTheSameRule( rule, coefficients, disc.name );
	}
}

BOOST_AUTO_TEST_CASE_TEMPLATE( theDevicesConstructionIsBuildsAtTheDerivedConstruction, Real, Scalars )
{
	for ( int k = 1; k <= 4; ++k )
	{
		CutRule< Real > const rule( k, derived< Real >( k ) );
		for ( int trial = 0; trial < 4; ++trial )
			requireTheSameRule( rule, coefficientsOf< Real >( rule, bentPlane( k, trial ) ),
			                    "bent plane " + std::to_string( trial ) );
		// A closed curve, which only R2's refinement finds.
		requireTheSameRule( rule, coefficientsOf< Real >( rule, []( double x, double y )
		{
			return 0.05*0.05 - ( x - 0.3 )*( x - 0.3 ) - ( y - 0.31 )*( y - 0.31 );
		} ), "closed curve" );
	}
}

BOOST_AUTO_TEST_CASE_TEMPLATE( aConstructionPastItsBoundOverflows, Real, Scalars )
{
	CutRule< Real > const rule( 2 );
	int const rows = rule.options().gaussPoints*rule.options().gaussPoints;
	// The closed curve refines: one leaf is not room for it.
	std::vector< Real > const closed = coefficientsOf< Real >( rule, []( double x, double y )
	{
		return 0.04*0.04 - ( x - 0.3 )*( x - 0.3 ) - ( y - 0.3 )*( y - 0.3 );
	} );
	CutQuadrature< Real > q;
	BOOST_TEST( deviceRule( rule, closed, 1, 1 << 30, q ).overflow == 1 );
	// A straight cut, with no Bernstein coefficient exactly zero (which
	// Descartes' rule refuses, and the refinement takes), is one leaf of 2 p^2
	// volume points, the interface element exact: under that, overflow.
	std::vector< Real > const single = coefficientsOf< Real >( rule, []( double x, double y )
	{
		return 0.45 - x - 0.8*y;
	} );
	meq::CutElementRecord const free = deviceRule( rule, single, 16, 1 << 30, q );
	BOOST_TEST_REQUIRE( free.leaves == 1, "the straight cut took " << free.leaves << " leaves, "
	                    << free.inside + free.outside << " volume points, " << free.interfaceRefinements
	                    << " interface refinements, " << free.subdivisions << " subdivisions" );
	BOOST_TEST( deviceRule( rule, single, 16, 2*rows - 1, q ).overflow == 1 );
	BOOST_TEST( deviceRule( rule, single, 16, 2*rows, q ).overflow == 0 );
	// A rule whose depth is past the device's stack builds nothing there.
	CutRuleOptions< Real > deep = CutRuleOptions< Real >::defaults();
	deep.maximumDepth = meq::cutStackDepth + 1;
	CutRule< Real > const deeper( 2, deep );
	BOOST_TEST( deviceRule( deeper, single, 16, 1 << 30, q ).overflow == 1 );
	BOOST_TEST( meq::cutRuleClassify( deeper.tables(), single.data() ) == -1 );
}

/// THE ORDER LADDER'S FIRST RUNG ON THE DEVICE (CutTables::stopAtRefinement,
/// meq::CutPlasmaEdge::orderLadder): where CutRule::buildUnrefined() passes,
/// the device's construction is build()'s to the bit, as without the flag;
/// where it fails, the device stops at the same child as overflow of its own
/// kind, cutOverflowClimb, which the route counts apart from a passed bound
/// and hands to the host to climb. On discs of falling radius, m = 2 at a
/// tolerance the flattest meets unrefined and the tightest does not.
BOOST_AUTO_TEST_CASE_TEMPLATE( theFirstRungStopsWhereTheHostClimbs, Real, Scalars )
{
	CutRuleOptions< Real > options = CutRuleOptions< Real >::defaults();
	options.interfaceOrder = 2;
	options.gaussPoints = meq::cutGaussPoints( 8, 2 );
	options.interfaceTolerance = std::max( options.interfaceTolerance, Real( 1e-6 ) );
	CutRule< Real > const rule( 2, options );
	meq::CutTables< Real > climbing = rule.tables();
	BOOST_TEST( climbing.stopAtRefinement == 0, "tables() must not stop at a refinement" );
	climbing.stopAtRefinement = 1;
	int passed = 0;
	int climbed = 0;
	for ( double radius : { 1e4, 40.0, 8.0, 2.0, 0.6, 0.35 } )
	{
		double const centre = 0.3 - radius/std::sqrt( 2.0 );
		std::vector< Real > const coefficients = coefficientsOf< Real >( rule, [ = ]( double x, double y )
		{
			return radius*radius - ( x - centre )*( x - centre ) - ( y - centre )*( y - centre );
		} );
		CutQuadrature< Real > trial;
		bool const unrefined = rule.buildUnrefined( coefficients.data(), trial );
		std::vector< meq::CutLeaf< Real > > leaves( 4096 );
		meq::CutElementRecord record{};
		meq::cutRuleLeaves( climbing, coefficients.data(), leaves.data(), 4096, 1 << 30, record );
		if ( unrefined )
		{
			++passed;
			BOOST_TEST( record.overflow == 0, "radius " << radius );
			requireTheSameRule( rule, coefficients, "radius " + std::to_string( radius ) );
		}
		else
		{
			++climbed;
			BOOST_TEST( record.overflow == meq::cutOverflowClimb, "radius " << radius );
			BOOST_TEST( record.interfaceRefinements == 1, "radius " << radius );
		}
	}
	BOOST_TEST( passed > 0 );
	BOOST_TEST( climbed > 0 );
}

BOOST_AUTO_TEST_CASE( theDerivedPointBoundIsATangencyToTheDepthCap )
{
	BOOST_TEST( meq::cutDevicePointBound( std::nullopt, 24, 9 ) == 36*9*24*24 );
	BOOST_TEST( meq::cutDevicePointBound( std::nullopt, 24, 0 ) == 36*24*24 );
	BOOST_TEST( meq::cutDevicePointBound( 1000, 24, 9 ) == 1000 );
	BOOST_CHECK_THROW( meq::cutDevicePointBound( 24*24 - 1, 24, 9 ), std::invalid_argument );
}

// ---------------------------------------------------------------------------
// THE KERNELS, under the Device MEQ_TEST_DEVICE configures (CMakeLists.txt
// registers a `debug` and a `cuda` arm). Each case needs device kernels and a
// Device, and says so where it has neither.
// ---------------------------------------------------------------------------

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"
#include "meq/SourceView.hpp"

#include <cstdlib>
#include <memory>

namespace
{
	struct DeviceFromEnvironment
	{
		DeviceFromEnvironment()
		{
			if ( char const *const requested = std::getenv( "MEQ_TEST_DEVICE" ) )
				device = std::make_unique< mfem::Device >( requested );
		}
		std::unique_ptr< mfem::Device > device;
	};

	bool deviceConfigured( char const *name )
	{
		if ( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) )
			return true;
		std::printf( "\n  %s: SKIPPED -- no Device configured; MEQ_TEST_DEVICE=debug or cuda runs it\n", name );
		return false;
	}

	/// The tilted, off-centre bump of CutSourceJacobian: its level zero a
	/// closed curve of radius about 0.3 inside the box [ 0.5, 1.5 ] x
	/// [ -0.5, 0.5 ], cutting elements in every orientation.
	double bumpState( double radius, double z )
	{
		double const dr = radius - 1.03;
		double const dz = z - 0.02;
		return 1.0 - ( dr*dr + 1.3*dz*dz )/( 0.3*0.3 ) + 0.2*( radius - 1.0 )*z;
	}

	mfem::Mesh boxMesh( int n )
	{
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( n, n, mfem::Element::TRIANGLE, true, 1.0, 1.0 );
		for ( int v = 0; v < mesh.GetNV(); ++v )
		{
			mfem::real_t *const x = mesh.GetVertex( v );
			x[ 0 ] += mfem::real_t( 0.5 );
			x[ 1 ] -= mfem::real_t( 0.5 );
		}
		return mesh;
	}

	/// The host's certificate coefficients, as SourceIntegrator::certify()
	/// forms them, at label 0 and sign +1.
	std::vector< mfem::real_t > hostCoefficients( CutRule< mfem::real_t > const &rule, mfem::FiniteElement const &el,
	                                             mfem::Vector const &elfun )
	{
		int const count = rule.coefficientCount();
		int const dof = el.GetDof();
		std::vector< mfem::real_t > values( static_cast< std::size_t >( count ) );
		std::vector< mfem::real_t > coefficients( static_cast< std::size_t >( count ) );
		mfem::Vector shape( dof );
		mfem::IntegrationPoint ip;
		for ( int q = 0; q < count; ++q )
		{
			mfem::real_t x = 0, y = 0;
			rule.latticePoint( q, x, y );
			ip.Set2( x, y );
			el.CalcShape( ip, shape );
			mfem::real_t psi = 0;
			for ( int i = 0; i < dof; ++i )
				psi += shape( i )*elfun( i );
			values[ static_cast< std::size_t >( q ) ] = static_cast< mfem::real_t >( 1.0*( psi - 0.0 ) );
		}
		rule.bernsteinFromLattice( values.data(), coefficients.data() );
		return coefficients;
	}

	/// Whether the device's rule @a device (with its record) is @a host's to
	/// the bit: every point, weight and normal, and the construction's counts.
	bool sameRule( CutQuadrature< mfem::real_t > const &host, CutQuadrature< mfem::real_t > const &device,
	               meq::CutElementRecord const &record )
	{
		bool same = record.overflow == 0 && device.inside.size() == host.inside.size()
		            && device.outside.size() == host.outside.size()
		            && device.surface.size() == host.surface.size()
		            && record.subdivisions == host.counts.subdivisions
		            && record.levelSetEvaluations == host.counts.levelSetEvaluations;
		for ( std::size_t q = 0; same && q < host.inside.size(); ++q )
			same = host.inside[ q ].x == device.inside[ q ].x && host.inside[ q ].y == device.inside[ q ].y
			       && host.inside[ q ].weight == device.inside[ q ].weight;
		for ( std::size_t q = 0; same && q < host.outside.size(); ++q )
			same = host.outside[ q ].x == device.outside[ q ].x && host.outside[ q ].y == device.outside[ q ].y
			       && host.outside[ q ].weight == device.outside[ q ].weight;
		for ( std::size_t q = 0; same && q < host.surface.size(); ++q )
			same = host.surface[ q ].x == device.surface[ q ].x && host.surface[ q ].y == device.surface[ q ].y
			       && host.surface[ q ].weight == device.surface[ q ].weight
			       && host.surface[ q ].normalX == device.surface[ q ].normalX
			       && host.surface[ q ].normalY == device.surface[ q ].normalY;
		return same;
	}

	/// SourceIntegrator::throatMembership() as the route reads it.
	mfem::Array< int > membershipOf( meq::SourceIntegrator const &integrator )
	{
		std::vector< signed char > const &throat = integrator.throatMembership();
		mfem::Array< int > out( static_cast< int >( throat.size() ) );
		out.HostWrite();
		for ( std::size_t e = 0; e < throat.size(); ++e )
			out[ static_cast< int >( e ) ] = throat[ e ];
		return out;
	}

	/// The labels as GradShafranovSolver::cutLabels() forms them.
	meq::CutLabels labelsOf( meq::NormalisedSource const &source )
	{
		meq::CutLabels labels{};
		labels.outer = source.supportBoundary();
		labels.inner = source.supportAxis();
		labels.sign = labels.inner - labels.outer > 0.0 ? 1.0 : -1.0;
		labels.box = source.plasmaSupportShape() == meq::PlasmaSupportShape::Box ? 1 : 0;
		return labels;
	}

	struct BumpCase
	{
		mfem::Mesh mesh;
		mfem::L2_FECollection collection;
		mfem::FiniteElementSpace space;
		mfem::GridFunction psi;
		mfem::Array< int > component;

		explicit BumpCase( int degree, int n = 8 )
			: mesh( boxMesh( n ) ), collection( degree, 2 ), space( &mesh, &collection ), psi( &space )
		{
			mfem::FunctionCoefficient bump( []( mfem::Vector const &x ) { return bumpState( x( 0 ), x( 1 ) ); } );
			psi.ProjectCoefficient( bump );
			component.SetSize( mesh.GetNE() );
			component.HostWrite();
			for ( int e = 0; e < mesh.GetNE(); ++e )
				component[ e ] = 1;
		}

		mfem::Vector elementState( int e )
		{
			mfem::Array< int > dofs;
			space.GetElementVDofs( e, dofs );
			mfem::Vector elfun;
			psi.HostRead();
			psi.GetSubVector( dofs, elfun );
			return elfun;
		}
	};

	/**
	 * THE TRANSPORT FORM'S EDGE PART, AS THE ROUND-OFF OF ITS |grad psi_h|
	 * AMPLIFIES IT: sum over the element's surface points of |a| kappa phi,
	 * where a = w [F] |det J| w_q/( R |grad_xi psi_h| ) is the point's edge
	 * coefficient (SourceIntegrator::integrateCutBorder()), kappa =
	 * |( sum_i |d phi_i/d xi psi_i| )|/|grad_xi psi_h| the condition of the
	 * gradient's sum, and phi the largest shape there (squared on the block).
	 * K4 forms |grad psi_h| from meq::DeviceTriangleBasis' monomials and the
	 * host from CalcDShape(), so the two edge parts differ by about eps times
	 * this; zero where the quantity carries no edge part at the label that
	 * cuts the element (MEASUREMENTS.md M-644).
	 */
	double transportEdgeAmplification( meq::SourceIntegrator const &integrator,
	                                   meq::NormalisedMHDSource const &source, meq::CutPlasmaEdge const &settings,
	                                   meq::CutQuantity quantity, mfem::FiniteElement const &fe,
	                                   mfem::ElementTransformation &tr, mfem::Vector const &elfun, int element,
	                                   bool block )
	{
		CutQuadrature< mfem::real_t > rule;
		integrator.cutElement( fe, elfun, rule, element, true );
		bool const inner = rule.levelSet == 1;
		bool edge = false;
		switch ( quantity )
		{
			case meq::CutQuantity::Jacobian:
			case meq::CutQuantity::CurrentRow:
				edge = true;
				break;
			case meq::CutQuantity::AxisColumn:
			case meq::CutQuantity::CornerAxis:
				edge = inner;
				break;
			case meq::CutQuantity::BoundaryColumn:
			case meq::CutQuantity::CornerBoundary:
				edge = !inner;
				break;
			default:
				break;
		}
		if ( !edge )
			return 0.0;
		double const weight = ( inner ? settings.innerLabelEdgeWeight : settings.outerLabelEdgeWeight )
		                      *settings.edgeWeight*settings.borderEdgeWeight;
		int const dof = fe.GetDof();
		mfem::Vector shape( dof );
		mfem::DenseMatrix dshape( dof, 2 );
		mfem::Vector point;
		double sum = 0.0;
		for ( auto const &p : rule.surface )
		{
			mfem::IntegrationPoint ip;
			ip.Set2( p.x, p.y );
			tr.SetIntPoint( &ip );
			tr.Transform( ip, point );
			fe.CalcShape( ip, shape );
			fe.CalcDShape( ip, dshape );
			double gx = 0.0, gy = 0.0, ax = 0.0, ay = 0.0, phi = 0.0;
			for ( int i = 0; i < dof; ++i )
			{
				gx += dshape( i, 0 )*elfun( i );
				gy += dshape( i, 1 )*elfun( i );
				ax += std::abs( dshape( i, 0 )*elfun( i ) );
				ay += std::abs( dshape( i, 1 )*elfun( i ) );
				phi = std::max( phi, std::abs( shape( i ) ) );
			}
			double const gradient = std::sqrt( gx*gx + gy*gy );
			double const jump = inner ? source.innerEdgeJump( point( 0 ), point( 1 ) )
			                          : source.edgeJump( point( 0 ), point( 1 ) );
			double const a = weight*std::abs( jump*tr.Weight() )*p.weight/( point( 0 )*gradient );
			double const kappa = std::sqrt( ax*ax + ay*ay )/gradient;
			sum += a*kappa*( block ? phi*phi : phi );
		}
		return sum;
	}
}

BOOST_TEST_GLOBAL_FIXTURE( DeviceFromEnvironment );

/// THE ORDER LADDER IS OFF UNLESS ASKED FOR (cutLadderOrDefault()), on the
/// host and under a Device alike: it chooses each element's interface order
/// from the iterate, so the residual jumps where an element changes rung
/// and a Newton step can stall on it (TODO, "The cut rule's order ladder").
/// An explicit true or false is honoured on either. Run by both arms, the
/// host's and MEQ_TEST_DEVICE's, so the default is read both ways. At R5 =
/// 1e-5, where single as double has rungs at k = 2.
BOOST_AUTO_TEST_CASE( theOrderLadderIsOffUnlessAskedFor )
{
	bool const device = mfem::Device::Allows( mfem::Backend::DEVICE_MASK );
	meq::CutPlasmaEdge unset;
	unset.interfaceTolerance = 1e-5;
	meq::CutPlasmaEdge on = unset;
	on.orderLadder = true;
	meq::CutPlasmaEdge off = unset;
	off.orderLadder = false;
	BOOST_TEST( !meq::cutLadderOrDefault( unset ) );
	BOOST_TEST( meq::cutLadderOrDefault( on ) );
	BOOST_TEST( !meq::cutLadderOrDefault( off ) );
	BOOST_TEST( meq::cutLadderOptions( unset, 2, 4 ).empty() );
	BOOST_TEST( !meq::cutLadderOptions( on, 2, 4 ).empty() );
	BOOST_TEST( meq::cutLadderOptions( off, 2, 4 ).empty() );
	std::printf( "\n  the order ladder unset %s %s\n", device ? "under a Device:" : "on the host:",
	             meq::cutLadderOrDefault( unset ) ? "on" : "off" );
}

/// K1 AND K2 LIST THE ELEMENTS THE HOST CERTIFIES CUT, AND K3 BUILDS THEIR
/// RULES TO THE BIT: on a mesh of the bump at k = 1, 2, 3, the device's list
/// against CutRule::classify() on every element, the device's points against
/// CutRule::build() on every listed one, at the derived construction. And no
/// element overflows the derived point bound.
BOOST_AUTO_TEST_CASE( theKernelsCertifyAndBuildTheHostsRules, *meq::tests::requiresDeviceKernels() )
{
	if ( !deviceConfigured( "theKernelsCertifyAndBuildTheHostsRules" ) )
		return;
	for ( int k = 1; k <= 3; ++k )
	{
		BumpCase c( k );
		CutRule< mfem::real_t > const rule( k, derived< mfem::real_t >( k ) );
		meq::DeviceCutRoute route;
		int const bound = meq::cutDevicePointBound( std::nullopt, rule.options().gaussPoints, rule.options().maximumDepth );
		BOOST_TEST_REQUIRE( route.prepare( c.space, rule, {}, bound ) );
		BOOST_TEST_REQUIRE( route.locate( c.psi, 0, c.component, nullptr, {}, meq::CutLabels{ 0.0, 1.0, 1.0, 0 },
		                                  []( int, mfem::Vector const & ) { return false; } ) );
		std::vector< int > hostCut;
		for ( int e = 0; e < c.mesh.GetNE(); ++e )
		{
			std::vector< mfem::real_t > const coefficients
				= hostCoefficients( rule, *c.space.GetFE( e ), c.elementState( e ) );
			if ( rule.classify( coefficients.data() ) == CutClass::Cut )
				hostCut.push_back( e );
		}
		mfem::Array< int > const &listed = route.elements();
		int const *const listHost = listed.HostRead();
		std::vector< int > const deviceCut( listHost, listHost + listed.Size() );
		BOOST_TEST( deviceCut == hostCut, "k = " << k << ": the device lists " << deviceCut.size()
		            << " cut elements and the host certifies " << hostCut.size() );
		BOOST_TEST( route.overflowCount() == 0 );
		int mismatched = 0;
		for ( std::size_t i = 0; i < deviceCut.size() && deviceCut == hostCut; ++i )
		{
			int const e = deviceCut[ i ];
			std::vector< mfem::real_t > const coefficients
				= hostCoefficients( rule, *c.space.GetFE( e ), c.elementState( e ) );
			CutQuadrature< mfem::real_t > host;
			rule.build( coefficients.data(), host );
			CutQuadrature< mfem::real_t > device;
			meq::CutElementRecord record{};
			route.hostRule( static_cast< int >( i ), device, record );
			bool const same = sameRule( host, device, record );
			mismatched += same ? 0 : 1;
		}
		std::printf( "  k = %d: %zu cut elements of %d, K3 overflow %d, %d rules not build()'s to the bit\n", k,
		             deviceCut.size(), c.mesh.GetNE(), route.overflowCount(), mismatched );
		BOOST_TEST( mismatched == 0 );
	}
}

/// K1 CERTIFIES BOTH OF A BOX'S LABELS AS certifyBox() DOES, AND K3 BUILDS
/// EACH CUT ELEMENT'S RULE ON THE LABEL THAT CUTS IT, TO THE BIT: on the bump
/// boxed between psi_bnd = 0 and psi_inner = 0.6 at k = 1, 2, 3, with the
/// throat beyond the mesh and at the face plane |z| = 0.25, the device's list
/// against SourceIntegrator::classifyElement()'s Cut on every element, the
/// doubly cut elements (DeviceCutRoute::doublyCut()) against its flag, and
/// every listed rule against cutElement()'s. The labels lie about one element
/// apart at n = 8, so both are cut and some elements by both. The route is
/// prepared as the solver prepares it, on the order ladder's first rung: an
/// element the device builds is the host's at that rung to the bit, and one
/// it hands the host to climb (cutOverflowClimb) the host builds higher. At
/// the derived construction and at R5 given 1e-5, where the ladder climbs in
/// single too.
BOOST_AUTO_TEST_CASE( theKernelsCertifyBothOfABoxsLabels, *meq::tests::requiresDeviceKernels() )
{
	if ( !deviceConfigured( "theKernelsCertifyBothOfABoxsLabels" ) )
		return;
	int innerCut = 0;
	int doublyCut = 0;
	int throatOutside = 0;
	int climbs = 0;
	int climbsBefore = 0;
	int wrongClimbs = 0;
	for ( bool const given : { false, true } )
	for ( int k = 1; k <= 3; ++k )
		for ( double const edge : { 10.0, 0.25 } )
		{
			BumpCase c( k );
			meq::NormalisedMHDSource source( std::make_shared< meq::ConstantProfile const >( 0.8 ),
			                                 std::make_shared< meq::ConstantProfile const >( 0.5 ), 1.0, 1.0 );
			source.setNormalisation( 0.6, 0.0 );
			source.setPlasmaSupport( true );
			source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, edge );
			meq::CutPlasmaEdge settings;
			settings.enabled = true;
			// The ladder asked for: unset, it is off (cutLadderOrDefault()),
			// and this case is the device's climb.
			settings.orderLadder = true;
			// A given tolerance, so that the order ladder climbs in single as
			// in double: derived, single's R5 is at its floor, where there is
			// no ladder (cutLadderOptions()).
			if ( given )
				settings.interfaceTolerance = 1e-5;
			meq::SourceIntegrator integrator( source );
			integrator.setCutPlasmaEdge( &settings );
			integrator.buildCutTables( c.space );
			// As the solver prepares it (cutRouteReady()): the order ladder's
			// first rung, climbing to the host.
			std::shared_ptr< CutRule< mfem::real_t > const > const derived = integrator.cutRuleOf( k );
			std::shared_ptr< CutRule< mfem::real_t > const > const rule = integrator.firstRungOf( k );
			BOOST_TEST_REQUIRE( rule != nullptr );
			mfem::Array< int > const membership = membershipOf( integrator );
			BOOST_TEST_REQUIRE( membership.Size() == c.mesh.GetNE() );
			meq::DeviceCutRoute route;
			BOOST_TEST_REQUIRE( route.prepare( c.space, *rule, {},
			                                   meq::cutDevicePointBound( std::nullopt, rule->options().gaussPoints,
			                                                             rule->options().maximumDepth ),
			                                   nullptr, rule != derived ) );
			meq::CutLabels const labels = labelsOf( source );
			BOOST_TEST_REQUIRE( labels.box == 1 );
			BOOST_TEST_REQUIRE( route.locate( c.psi, 0, c.component, &membership, {}, labels,
			                                  []( int, mfem::Vector const & ) { return false; } ) );
			std::vector< int > deviceDoubly;
			BOOST_TEST_REQUIRE( route.doublyCut( c.psi, 0, c.component, &membership, labels, deviceDoubly ) );

			std::vector< int > hostCut;
			std::vector< int > hostDoubly;
			for ( int e = 0; e < c.mesh.GetNE(); ++e )
			{
				bool doubly = false;
				if ( integrator.classifyElement( *c.space.GetFE( e ), c.elementState( e ), e, &doubly )
				     == CutClass::Cut )
					hostCut.push_back( e );
				if ( doubly )
					hostDoubly.push_back( e );
				throatOutside += membership.HostRead()[ e ] < 0 ? 1 : 0;
			}
			mfem::Array< int > const &listed = route.elements();
			int const *const listHost = listed.HostRead();
			std::vector< int > const deviceCut( listHost, listHost + listed.Size() );
			BOOST_TEST( deviceCut == hostCut, "k = " << k << ", throat " << edge << ": the device lists "
			            << deviceCut.size() << " cut elements and the host certifies " << hostCut.size() );
			BOOST_TEST( deviceDoubly == hostDoubly, "k = " << k << ", throat " << edge << ": the device finds "
			            << deviceDoubly.size() << " doubly cut elements and the host " << hostDoubly.size() );
			BOOST_TEST( route.overflowCount() == 0 );
			int mismatched = 0;
			int innerHere = 0;
			for ( std::size_t i = 0; i < deviceCut.size() && deviceCut == hostCut; ++i )
			{
				int const e = deviceCut[ i ];
				CutQuadrature< mfem::real_t > host;
				integrator.cutElement( *c.space.GetFE( e ), c.elementState( e ), host, e );
				innerHere += host.levelSet == 1 ? 1 : 0;
				CutQuadrature< mfem::real_t > device;
				meq::CutElementRecord record{};
				route.hostRule( static_cast< int >( i ), device, record );
				// A climb is the host's: its ladder took a higher rung there,
				// and the first rung everywhere the device built.
				if ( record.overflow == meq::cutOverflowClimb )
				{
					++climbs;
					wrongClimbs += host.interfaceOrder > rule->options().interfaceOrder ? 0 : 1;
					continue;
				}
				wrongClimbs += host.interfaceOrder == rule->options().interfaceOrder ? 0 : 1;
				mismatched += sameRule( host, device, record ) ? 0 : 1;
			}
			innerCut += innerHere;
			doublyCut += static_cast< int >( hostDoubly.size() );
			std::printf( "  %s, k = %d, throat %.2f: %zu cut elements of %d (%d on the inner label), %zu doubly "
			             "cut, K3 overflow %d, %d climbing to m > %d on the host, %d rules not the host's to the bit\n",
			             given ? "R5 at 1e-5" : "derived", k, edge, deviceCut.size(), c.mesh.GetNE(), innerHere,
			             hostDoubly.size(), route.overflowCount(), route.climbCount(), rule->options().interfaceOrder,
			             mismatched );
			BOOST_TEST( route.climbCount() == climbs - climbsBefore );
			climbsBefore = climbs;
			BOOST_TEST( mismatched == 0 );
			BOOST_TEST( wrongClimbs == 0, "an element's ladder order is not the route's choice" );
		}
	// The fixture exercises what it claims to: elements cut by the inner
	// label, by both, and beyond the throat.
	BOOST_TEST( innerCut > 0 );
	BOOST_TEST( doublyCut > 0 );
	BOOST_TEST( throatOutside > 0 );
	BOOST_TEST( climbs > 0, "no element climbed the order ladder: the route's climb is untested" );
}

/// K1 COUNTS THE CROSSINGS AS THE HOST DOES: the elements whose cutting
/// label crosses their boundary more than twice (DeviceCutRoute::multiArc())
/// against SourceIntegrator::labelCrossings() above 2 on every element, on a
/// saddle whose zero set is two crossing lines -- the element holding the
/// crossing is cut into two arcs -- one-sided, and boxed between psi_bnd = 0
/// and psi_inner = 0.05 with the throat at the plane |z| = 0.25, at k = 2, 3.
BOOST_AUTO_TEST_CASE( theKernelsCountTheCrossingsAsTheHostDoes, *meq::tests::requiresDeviceKernels() )
{
	if ( !deviceConfigured( "theKernelsCountTheCrossingsAsTheHostDoes" ) )
		return;
	int found = 0;
	for ( bool const box : { false, true } )
		for ( int k = 2; k <= 3; ++k )
		{
			BumpCase c( k );
			mfem::FunctionCoefficient saddle( []( mfem::Vector const &x )
			{
				return 4.0*( x( 0 ) - 1.03 )*( x( 1 ) - 0.02 ) + 0.3*( x( 0 ) - 1.03 )*( x( 0 ) - 1.03 );
			} );
			c.psi.ProjectCoefficient( saddle );
			meq::NormalisedMHDSource source( std::make_shared< meq::ConstantProfile const >( 0.8 ),
			                                 std::make_shared< meq::ConstantProfile const >( 0.5 ), 1.0, 1.0 );
			source.setNormalisation( box ? 0.05 : 1.0, 0.0 );
			source.setPlasmaSupport( true );
			if ( box )
				source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 0.25 );
			meq::CutPlasmaEdge settings;
			settings.enabled = true;
			meq::SourceIntegrator integrator( source );
			integrator.setCutPlasmaEdge( &settings );
			integrator.buildCutTables( c.space );
			std::shared_ptr< CutRule< mfem::real_t > const > const rule = integrator.cutRuleOf( k );
			BOOST_TEST_REQUIRE( rule != nullptr );
			mfem::Array< int > const membership = membershipOf( integrator );
			meq::DeviceCutRoute route;
			BOOST_TEST_REQUIRE( route.prepare( c.space, *rule, {},
			                                   meq::cutDevicePointBound( std::nullopt, rule->options().gaussPoints,
			                                                             rule->options().maximumDepth ) ) );
			std::vector< int > device;
			BOOST_TEST_REQUIRE( route.multiArc( c.psi, 0, box ? &c.component : nullptr, box ? &membership : nullptr,
			                                    {}, labelsOf( source ), device ) );
			std::vector< int > host;
			for ( int e = 0; e < c.mesh.GetNE(); ++e )
				if ( integrator.labelCrossings( *c.space.GetFE( e ), c.elementState( e ), e ) > 2 )
					host.push_back( e );
			found += static_cast< int >( host.size() );
			std::printf( "  %s, k = %d: %zu elements cut into more than one arc on the host, %zu on the device\n",
			             box ? "box" : "one-sided", k, host.size(), device.size() );
			BOOST_TEST( device == host, ( box ? "box" : "one-sided" ) << ", k = " << k << ": the device lists "
			            << device.size() << " multi-arc elements and the host " << host.size() );
		}
	// The fixture exercises what it claims to.
	BOOST_TEST( found > 0 );
}

/// K4 IS THE INTEGRATOR'S HOST LOOP ON EVERY CUT ELEMENT: the residual's rows
/// (SourceIntegrator::AssembleElementVector()), the potential block with J^Gamma
/// (AssembleElementGrad()), and each border quantity's rows and total
/// (integrateCutBorder() with the host loops' integrands, edges and, on the
/// rule's own derivative, the integrands each border differentiates, as
/// GradShafranovSolver::hostCutBorder() passes them), on the bump at j = 0 --
/// constant profiles, so the source jumps at the edge and every edge part is
/// live -- at k = 1, 2, 3; one-sided at the default label weights, and boxed
/// between psi_bnd = 0 and psi_inner = 0.6 with each label's weight off its
/// default, where psi_ax's column and corner and the current's row take the
/// inner label's edge (EDGE-NEWTON-PLAN.md section 1.9) on the elements it
/// cuts; on the rule's own derivative (CutPlasmaEdge::ownDerivative, the
/// default: K3's construction in double and its motion, cutMotionKernel())
/// and on the transport form. Held per element to 64 eps of the element's
/// largest entry: the device evaluates its shapes through
/// meq::DeviceTriangleBasis and its map through meq::AffineTriangle, which
/// differ from CalcShape() and Transform() in the last bits, and each sum is
/// compensated on both sides. The route is prepared on the order ladder's
/// first rung, as the solver prepares it; the elements it hands the host
/// (the ladder's climbs, double's construction apart) take the integrator's
/// own terms there, so the comparison is on the elements the device built.
BOOST_AUTO_TEST_CASE( theCutSourceIsTheIntegratorsOnEveryCutElement, *meq::tests::requiresDeviceKernels() )
{
	if ( !deviceConfigured( "theCutSourceIsTheIntegratorsOnEveryCutElement" ) )
		return;
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	int innerElements = 0;
	for ( bool const own : { true, false } )
	for ( bool const box : { false, true } )
	for ( int k = 1; k <= 3; ++k )
	{
		BumpCase c( k );
		meq::NormalisedMHDSource source( std::make_shared< meq::ConstantProfile const >( 0.8 ),
		                                 std::make_shared< meq::ConstantProfile const >( 0.5 ), 1.0, 1.0 );
		source.setNormalisation( box ? 0.6 : 1.0, 0.0 );
		source.setPlasmaSupport( true );
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.ownDerivative = own;
		if ( box )
		{
			source.setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 10.0 );
			settings.outerLabelEdgeWeight = 0.75;
			settings.innerLabelEdgeWeight = 0.5;
		}
		meq::SourceIntegrator integrator( source );
		integrator.setCutPlasmaEdge( &settings );
		integrator.buildCutTables( c.space );
		// As the solver prepares it: the order ladder's first rung, whose
		// climbs are the host's (their terms the integrator's own, by
		// construction, so not compared here).
		std::shared_ptr< CutRule< mfem::real_t > const > const derived = integrator.cutRuleOf( k );
		std::shared_ptr< CutRule< mfem::real_t > const > const rule = integrator.firstRungOf( k );
		BOOST_TEST_REQUIRE( rule != nullptr );
		meq::DeviceCutRoute route;
		BOOST_TEST_REQUIRE( route.prepare( c.space, *rule, {},
		                                   meq::cutDevicePointBound( std::nullopt, rule->options().gaussPoints, rule->options().maximumDepth ),
		                                   nullptr, rule != derived ) );
		route.setMotion( own );
		mfem::Array< int > const membership = membershipOf( integrator );
		BOOST_TEST_REQUIRE( route.locate( c.psi, 0, c.component, box ? &membership : nullptr, {},
		                                  labelsOf( source ), []( int, mfem::Vector const & ) { return false; } ) );

		meq::CutSourcePhysics physics{};
		std::vector< meq::KnotView > knotList;
		BOOST_TEST_REQUIRE( meq::makePlasmaSourceView( source, physics.source, knotList ) );
		mfem::Array< meq::KnotView > knots( std::max< int >( 1, static_cast< int >( knotList.size() ) ) );
		knots.HostWrite();
		for ( std::size_t i = 0; i < knotList.size(); ++i )
			knots[ static_cast< int >( i ) ] = knotList[ i ];
		mfem::Array< meq::CoilView > coils( 1 );
		coils.HostWrite();
		coils[ 0 ] = meq::CoilView{};
		physics.knots = knots.Read();
		physics.coils = coils.Read();
		physics.coilCount = 0;
		physics.permeability = 1;
		physics.reaction = 1;
		physics.edge = 1;
		physics.scale = 1;
		physics.outerWeight = static_cast< mfem::real_t >( settings.outerLabelEdgeWeight );
		physics.innerWeight = static_cast< mfem::real_t >( settings.innerLabelEdgeWeight );
		physics.ownDerivative = own ? 1 : 0;

		mfem::Array< int > const &listed = route.elements();
		int const dof = c.space.GetFE( 0 )->GetDof();
		meq::CutHostTerm const noHost = []( int, mfem::Vector const &, mfem::Vector & ) {};
		auto const jump = std::function< double( double, double ) >( [ & ]( double r, double z )
		{
			return source.edgeJump( r, z );
		} );
		auto const negativeJump = std::function< double( double, double ) >( [ & ]( double r, double z )
		{
			return -source.edgeJump( r, z );
		} );
		auto const innerJump = std::function< double( double, double ) >( [ & ]( double r, double z )
		{
			return source.innerEdgeJump( r, z );
		} );
		auto const negativeInnerJump = std::function< double( double, double ) >( [ & ]( double r, double z )
		{
			return -source.innerEdgeJump( r, z );
		} );
		auto const derivative = [ & ]( double r, double z, double psi, bool axis )
		{
			double a = 0.0, b = 0.0;
			source.normalisationDerivativesInsidePlasma( r, z, psi, a, b );
			return axis ? a : b;
		};
		// The integrands each border differentiates on the rule's own
		// derivative, hostCutBorder()'s: the residual's, -F inside and -F_out
		// outside, and the delivered current's, F_p inside.
		meq::CutIntegrand residualMoved;
		residualMoved.inside = [ & ]( double r, double z, double p, double *gradient )
		{
			source.fInsidePlasmaSlopes( r, z, p, gradient[ 0 ], gradient[ 1 ] );
			gradient[ 0 ] = -gradient[ 0 ];
			gradient[ 1 ] = -gradient[ 1 ];
			gradient[ 2 ] = -source.dFdPsiInsidePlasma( r, z, p );
			return -source.fInsidePlasma( r, z, p );
		};
		residualMoved.outside = [ & ]( double r, double z, double *gradient )
		{
			source.fOutsidePlasmaSlopes( r, z, gradient[ 0 ], gradient[ 1 ] );
			gradient[ 0 ] = -gradient[ 0 ];
			gradient[ 1 ] = -gradient[ 1 ];
			return -source.fOutsidePlasma( r, z );
		};
		meq::CutIntegrand currentMoved;
		currentMoved.inside = [ & ]( double r, double z, double p, double *gradient )
		{
			source.scaledFInsidePlasmaSlopes( r, z, p, gradient[ 0 ], gradient[ 1 ] );
			gradient[ 2 ] = source.scaledDFdPsiInsidePlasma( r, z, p );
			return source.scaledFInsidePlasma( r, z, p );
		};
		struct Quantity
		{
			meq::CutQuantity quantity;
			char const *name;
			std::function< double( double, double, double ) > inside;
			std::function< double( double, double ) > const *edge;
			// The host loops' inner edge (GradShafranovSolver's border callers).
			std::function< double( double, double ) > const *innerEdge;
			meq::CutIntegrand const *moved;
			bool movedAlongDofs;
		};
		std::vector< Quantity > const quantities = {
			{ meq::CutQuantity::Residual, "residual", {}, nullptr, nullptr, nullptr, false },
			{ meq::CutQuantity::Jacobian, "jacobian", {}, nullptr, nullptr, nullptr, false },
			{ meq::CutQuantity::AxisColumn, "psi_ax column",
			  [ & ]( double r, double z, double p ) { return -derivative( r, z, p, true ); }, nullptr, &innerJump,
			  &residualMoved, false },
			{ meq::CutQuantity::BoundaryColumn, "psi_bnd column",
			  [ & ]( double r, double z, double p ) { return -derivative( r, z, p, false ); }, &jump, nullptr,
			  &residualMoved, false },
			{ meq::CutQuantity::CurrentColumn, "current column",
			  [ & ]( double r, double z, double p ) { return -source.scaledFInsidePlasma( r, z, p ); }, nullptr,
			  nullptr, nullptr, false },
			{ meq::CutQuantity::CurrentRow, "current row",
			  [ & ]( double r, double z, double p ) { return source.scaledDFdPsiInsidePlasma( r, z, p ); }, &jump,
			  &innerJump, &currentMoved, true },
			{ meq::CutQuantity::CornerAxis, "corner, psi_ax",
			  [ & ]( double r, double z, double p ) { return derivative( r, z, p, true ); }, nullptr,
			  &negativeInnerJump, &currentMoved, false },
			{ meq::CutQuantity::CornerBoundary, "corner, psi_bnd",
			  [ & ]( double r, double z, double p ) { return derivative( r, z, p, false ); }, &negativeJump,
			  nullptr, &currentMoved, false },
			{ meq::CutQuantity::Current, "current",
			  [ & ]( double r, double z, double p ) { return source.fInsidePlasma( r, z, p ); }, nullptr,
			  nullptr, nullptr, false } };
		for ( Quantity const &q : quantities )
		{
			bool const block = meq::cutQuantityIsBlock( q.quantity );
			mfem::Vector out;
			mfem::Vector totals;
			BOOST_TEST_REQUIRE( route.integrate( q.quantity, physics, c.psi, 0, out, block ? nullptr : &totals,
			                                     noHost ) );
			// After the launch: a device read re-protects the host page under
			// `debug` until the next HostRead().
			int const *const listHost = listed.HostRead();
			mfem::real_t const *const outHost = out.HostRead();
			mfem::real_t const *const totalHost = block ? nullptr : totals.HostRead();
			double worst = 0.0;
			// The worst element's difference over its allowance, and its
			// amplification.
			double worstShare = 0.0;
			double worstAmplification = 0.0;
			std::vector< int > const &hosts = route.hostElements();
			for ( int i = 0; i < listed.Size(); ++i )
			{
				int const e = listHost[ i ];
				if ( std::find( hosts.begin(), hosts.end(), e ) != hosts.end() )
					continue;
				mfem::Vector const elfun = c.elementState( e );
				mfem::IsoparametricTransformation tr;
				c.mesh.GetElementTransformation( e, &tr );
				mfem::FiniteElement const &fe = *c.space.GetFE( e );
				std::vector< double > reference;
				if ( q.quantity == meq::CutQuantity::Residual )
				{
					mfem::Vector rows;
					integrator.AssembleElementVector( fe, tr, elfun, rows );
					for ( int j = 0; j < dof; ++j )
						reference.push_back( rows( j ) );
				}
				else if ( block )
				{
					mfem::DenseMatrix elmat;
					integrator.AssembleElementGrad( fe, tr, elfun, elmat );
					for ( int j = 0; j < dof*dof; ++j )
						reference.push_back( elmat.GetData()[ j ] );
				}
				else
				{
					CutQuadrature< mfem::real_t > rule;
					integrator.cutElement( fe, elfun, rule, e, true );
					mfem::Vector local( dof );
					local = 0.0;
					double total = 0.0;
					integrator.integrateCutBorder( fe, tr, elfun, rule, q.inside, q.edge, local, total, nullptr,
					                               q.innerEdge, q.moved, q.movedAlongDofs );
					for ( int j = 0; j < dof; ++j )
						reference.push_back( local( j ) );
					reference.push_back( total );
				}
				int const width = block ? dof*dof : dof;
				double scale = 0.0;
				for ( double v : reference )
					scale = std::max( scale, std::abs( v ) );
				double difference = 0.0;
				for ( int j = 0; j < width; ++j )
					difference = std::max( difference, std::abs( reference[ static_cast< std::size_t >( j ) ]
					                                             - static_cast< double >( outHost[ i*width + j ] ) ) );
				if ( !block && q.quantity != meq::CutQuantity::Residual )
					difference = std::max( difference, std::abs( reference.back()
					                                             - static_cast< double >( totalHost[ i ] ) ) );
				// The transport form's edge part reads |grad psi_h|, which K4
				// forms from DeviceTriangleBasis' monomials and the host from
				// CalcDShape(): its round-off, amplified by the gradient's
				// cancellation, is the element's allowance beyond 64 eps.
				double const amplification = !own && scale > 0.0
					? transportEdgeAmplification( integrator, source, settings, q.quantity, fe, tr, elfun, e, block )/scale
					: 0.0;
				double const allowed = ( 64.0 + 4.0*amplification )*eps;
				if ( scale > 0.0 )
				{
					worst = std::max( worst, difference/scale );
					if ( difference/scale > worstShare*allowed )
					{
						worstShare = difference/scale/allowed;
						worstAmplification = amplification;
					}
				}
			}
			std::printf( "  %s, %s, k = %d, %-16s on %d cut elements (%d the host's in double's construction, %d "
			             "climbing the order ladder): worst %.2f eps of the element's largest entry, %.2f of its "
			             "allowance (edge amplification %.1f)\n",
			             own ? "own derivative" : "transport form", box ? "box" : "one-sided", k, q.name,
			             listed.Size(), route.motionDifferCount(), route.climbCount(), worst/eps, worstShare,
			             worstAmplification );
			BOOST_TEST( worstShare <= 1.0, ( own ? "own derivative, " : "transport form, " )
			            << ( box ? "box" : "one-sided" ) << ", k = " << k << ", " << q.name << ": " << worst/eps
			            << " eps, " << worstShare << " of the element's allowance ( 64 + 4 x "
			            << worstAmplification << " ) eps" );
		}
		if ( box )
		{
			int const *const listHost = listed.HostRead();
			for ( int i = 0; i < listed.Size(); ++i )
			{
				CutQuadrature< mfem::real_t > rule;
				integrator.cutElement( *c.space.GetFE( listHost[ i ] ), c.elementState( listHost[ i ] ), rule,
				                       listHost[ i ] );
				innerElements += rule.levelSet == 1 ? 1 : 0;
			}
		}
	}
	// The inner label's edge is exercised: elements it cuts were compared.
	BOOST_TEST( innerElements > 0 );
}
