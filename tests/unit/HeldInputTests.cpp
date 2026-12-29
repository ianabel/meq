// Unit tests for a held plasma as a session is handed it: meq::heldPlasma()
// and meq::potentialOnHeights(), ANISOTROPY-PLAN.md AN-7d.
//
// What is asserted:
//
//   * the plasma made is the input's own, entry by entry, its species in the
//     configuration's order;
//   * what is missing, misplaced or not read beside a held plasma is refused,
//     naming it;
//   * a potential on lines whose nodes move with psi_N comes back as the
//     function of z it is, with its slope at fixed z, at order six in the
//     nodes' spacing in the value and five in the slope;
//   * two inputs that differ anywhere have different digests;
//   * a state's points become samples in every transport cell its elements
//     reach, each on that cell's own lines;
//   * past a line's end it goes on by its value and slope, and says how far.

#define BOOST_TEST_MODULE HeldInputTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/HeldInput.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
	using meq::BandProfile;
	using meq::HeldIdentity;
	using meq::HeldPlasma;
	using meq::SessionInput;
	using meq::TransportCells;

	std::vector<HeldIdentity> const named = { { "electron", 0.2, -1.0 }, { "D", 1.3, 1.0 } };
	std::vector<double> const faces = { 0.0, 0.4, 1.0 };
	int const transportDegree = 2;
	std::size_t const heights = 5;

	BandProfile onNodes( std::function<double( double )> const &value, std::function<double( double )> const &slope )
	{
		BandProfile out;
		out.x = TransportCells( faces, transportDegree ).nodes();
		for ( double const x : out.x )
		{
			out.value.push_back( value( x ) );
			out.derivative.push_back( slope( x ) );
		}
		return out;
	}

	/// Two cells a surface, a trapezoid and a triangle, their edges moving with
	/// psi_N, and f of degree one.
	meq::NumericalDistribution cells()
	{
		meq::NumericalDistribution out;
		out.degree = 1;
		out.openBelow = { 1, 0 };
		for ( double const x : TransportCells( faces, transportDegree ).nodes() )
		{
			for ( double const entry : { 0.0, 1.0, 0.1, 0.9, 2.0 + x, 2.5, 1.0, 2.0, 0.9, 1.7, 2.5, 1.7 } )
				out.cells.push_back( entry );
			for ( int i = 0; i < 8; ++i )
			{
				out.values.push_back( 1.0 + 0.1*i + x );
				out.slopes.push_back( 1.0 );
			}
			out.temperature.push_back( 1.0 + x );
		}
		return out;
	}

	SessionInput whole()
	{
		SessionInput input;
		input.held.faces = faces;
		input.held.degree = transportDegree;
		input.held.low = -1.0;
		input.held.high = 1.0;
		input.held.rotation = onNodes( []( double x ) { return 0.9 + x; }, []( double ) { return 1.0; } );
		input.held.midplaneRadius = onNodes( []( double x ) { return 0.5 + 0.2*x; }, []( double ) { return 0.2; } );
		input.held.potential.x = input.held.rotation.x;
		input.held.potential.width = heights;
		for ( double const x : input.held.potential.x )
			for ( std::size_t j = 0; j < heights; ++j )
			{
				double const z = -1.0 + 0.5*double( j );
				input.held.potential.value.push_back( ( 1.0 + x )*z*z );
				input.held.potential.derivative.push_back( z*z );
			}
		meq::AnalyticMaxwellian ion;
		ion.density = onNodes( []( double x ) { return 1.0 + x; }, []( double ) { return 1.0; } );
		ion.temperature = onNodes( []( double x ) { return 2.0 - x; }, []( double ) { return -1.0; } );
		input.species[ "D" ].maxwellians = { ion };
		input.species[ "electron" ].numerical = cells();
		meq::AnalyticMaxwellian hot = ion;
		hot.density = onNodes( []( double ) { return 0.1; }, []( double ) { return 0.0; } );
		input.species[ "electron" ].maxwellians = { hot };
		return input;
	}
}

BOOST_AUTO_TEST_CASE( thePlasmaIsTheInputsOwn )
{
	SessionInput const input = whole();
	HeldPlasma const plasma = meq::heldPlasma( input, named );
	BOOST_TEST( plasma.cells.nodes() == input.held.rotation.x, boost::test_tools::per_element() );
	BOOST_TEST( plasma.potential.low == -1.0 );
	BOOST_TEST( plasma.potential.high == 1.0 );
	BOOST_TEST( plasma.potential.count == heights );
	BOOST_TEST( plasma.potential.profile.value == input.held.potential.value, boost::test_tools::per_element() );
	BOOST_TEST( plasma.potential.profile.slope == input.held.potential.derivative, boost::test_tools::per_element() );
	BOOST_TEST( plasma.rotation.value == input.held.rotation.value, boost::test_tools::per_element() );
	BOOST_TEST( plasma.rotation.slope == input.held.rotation.derivative, boost::test_tools::per_element() );
	BOOST_TEST( plasma.midplaneRadius.value == input.held.midplaneRadius.value, boost::test_tools::per_element() );
	BOOST_TEST( plasma.midplaneRadius.slope == input.held.midplaneRadius.derivative, boost::test_tools::per_element() );

	BOOST_REQUIRE( plasma.species.size() == 2 );
	meq::HeldSpecies const &electron = plasma.species[ 0 ], &ion = plasma.species[ 1 ];
	BOOST_TEST( electron.mass == 0.2 );
	BOOST_TEST( electron.charge == -1.0 );
	BOOST_TEST( ion.mass == 1.3 );
	BOOST_TEST( ion.charge == 1.0 );
	BOOST_TEST( ion.surfaces.empty() );
	BOOST_REQUIRE( ion.maxwellians.size() == 1 );
	meq::AnalyticMaxwellian const &given = input.species.at( "D" ).maxwellians[ 0 ];
	BOOST_TEST( ion.maxwellians[ 0 ].density.value == given.density.value, boost::test_tools::per_element() );
	BOOST_TEST( ion.maxwellians[ 0 ].density.slope == given.density.derivative, boost::test_tools::per_element() );
	BOOST_TEST( ion.maxwellians[ 0 ].temperature.value == given.temperature.value, boost::test_tools::per_element() );
	BOOST_TEST( ion.maxwellians[ 0 ].temperature.slope == given.temperature.derivative, boost::test_tools::per_element() );

	// The surfaces, against ones made by hand: every moment and slope the same.
	BOOST_TEST( electron.maxwellians.size() == 1 );
	BOOST_REQUIRE( electron.surfaces.size() == plasma.cells.nodeCount() );
	for ( std::size_t i = 0; i < electron.surfaces.size(); ++i )
	{
		double const x = plasma.cells.nodes()[ i ];
		std::vector<meq::DistributionCell> own( 2 );
		own[ 0 ] = { 0.0, 1.0, 0.1, 0.9, 2.0 + x, 2.5, true };
		own[ 1 ] = { 1.0, 2.0, 0.9, 1.7, 2.5, 1.7, false };
		std::vector<double> values, slopes( 8, 1.0 );
		for ( int j = 0; j < 8; ++j )
			values.push_back( 1.0 + 0.1*j + x );
		meq::DistributionSurface const hand( 0.2, 1, own, values, slopes, 1.0 + x );
		for ( double const field : { 0.4, 0.8 } )
		{
			meq::DistributionMoments a, aSlope, b, bSlope;
			electron.surfaces[ i ].moments( field, 0.05, a, aSlope );
			hand.moments( field, 0.05, b, bSlope );
			BOOST_TEST( a.density > 0.0 );
			BOOST_TEST( a.density == b.density );
			BOOST_TEST( a.pressurePerpendicular == b.pressurePerpendicular );
			BOOST_TEST( aSlope.density == bSlope.density );
			BOOST_TEST( electron.surfaces[ i ].continuation( 0.5*field, 0.05 ) == hand.continuation( 0.5*field, 0.05 ) );
		}
	}

	SessionInput bare = whole();
	bare.species[ "electron" ].numerical.temperature.clear();
	meq::DistributionMoments with, without, slope;
	electron.surfaces[ 0 ].moments( 0.4, 0.05, with, slope );
	meq::heldPlasma( bare, named ).species[ 0 ].surfaces[ 0 ].moments( 0.4, 0.05, without, slope );
	BOOST_TEST( without.density > 1.2*with.density );
}

BOOST_AUTO_TEST_CASE( whatIsNotAHeldPlasmaIsRefusedByName )
{
	auto const refused = []( std::function<void( SessionInput & )> const &spoil, std::string const &what )
	{
		SessionInput input = whole();
		spoil( input );
		try
		{
			meq::heldPlasma( input, named );
			BOOST_ERROR( "not refused: " << what );
		}
		catch ( std::invalid_argument const &error )
		{
			BOOST_TEST( std::string( error.what() ).find( what ) != std::string::npos,
			            "\"" << error.what() << "\" does not name \"" << what << "\"" );
		}
	};
	refused( []( SessionInput &in ) { in.held = {}; }, "no transport cells" );
	refused( []( SessionInput &in ) { in.held.faces = { 0.0, 0.5, 0.9 }; }, "from 0 to 1" );
	refused( []( SessionInput &in ) { in.species.erase( "D" ); }, "\"D\"" );
	refused( []( SessionInput &in ) { in.species[ "D" ] = {}; }, "\"D\"" );
	refused( []( SessionInput &in ) { in.species[ "T" ] = in.species[ "D" ]; }, "\"T\"" );
	refused( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].content = in.held.rotation; }, "content" );
	refused( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].rotation = in.held.rotation; }, "rotation" );
	refused( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].temperature = {}; }, "temperature" );
	refused( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].density = {}; }, "density" );
	refused( []( SessionInput &in ) { in.angularMomentum = in.held.rotation; }, "angular momentum" );
	refused( []( SessionInput &in ) { in.profiles[ "Omega" ] = {}; }, "\"Omega\"" );
	refused( []( SessionInput &in ) { in.bandProfiles[ "species.D.Density" ] = in.held.rotation; }, "\"species.D.Density\"" );
	refused( []( SessionInput &in ) { in.held.rotation.x[ 1 ] += 1.0e-6; }, "rotation" );
	refused( []( SessionInput &in ) { in.held.midplaneRadius = {}; }, "midplane radius" );
	refused( []( SessionInput &in ) { in.held.potential.width = 1; }, "potential" );
	refused( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].density.width = 2; }, "\"D\"" );
	refused( []( SessionInput &in ) { in.species[ "electron" ].numerical.cells.pop_back(); }, "\"electron\"" );
	refused( []( SessionInput &in ) { in.species[ "electron" ].numerical.values.pop_back(); }, "\"electron\"" );
	refused( []( SessionInput &in ) { in.species[ "electron" ].numerical.slopes.clear(); }, "\"electron\"" );
	refused( []( SessionInput &in ) { in.species[ "electron" ].numerical.temperature.pop_back(); }, "\"electron\"" );
	refused( []( SessionInput &in ) { in.species[ "electron" ].numerical.openBelow.clear(); }, "\"electron\"" );
}

BOOST_AUTO_TEST_CASE( theDigestIsTheInputs )
{
	std::uint64_t const own = meq::heldDigest( whole() );
	BOOST_TEST( meq::heldDigest( whole() ) == own );
	auto const moved = [ & ]( std::function<void( SessionInput & )> const &change )
	{
		SessionInput input = whole();
		change( input );
		BOOST_TEST( meq::heldDigest( input ) != own );
	};
	moved( []( SessionInput &in ) { in.held.faces[ 1 ] += 1.0e-15; } );
	moved( []( SessionInput &in ) { ++in.held.degree; } );
	moved( []( SessionInput &in ) { in.held.low -= 1.0e-14; } );
	moved( []( SessionInput &in ) { in.held.high += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.held.potential.value[ 7 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.held.potential.derivative[ 7 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.held.rotation.derivative[ 1 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.held.midplaneRadius.value[ 1 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { ++in.held.fieldNodes; } );
	moved( []( SessionInput &in ) { ++in.held.potentialNodes; } );
	moved( []( SessionInput &in ) { in.held.margin += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].density.value[ 0 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "D" ].maxwellians[ 0 ].temperature.derivative[ 0 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { std::swap( in.species[ "D" ], in.species[ "electron" ] ); } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.degree = 3; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.openBelow[ 1 ] = 1; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.cells[ 3 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.values[ 3 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.slopes[ 3 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.temperature[ 3 ] += 1.0e-14; } );
	moved( []( SessionInput &in ) { in.species[ "electron" ].numerical.temperature.clear(); } );
}

BOOST_AUTO_TEST_CASE( everyTransportCellHasSamplesOnItsOwnLines )
{
	// psi_N = R^2 ( 1 + z^2 )/2 from the axis to one, B = 1 + z^2, on elements
	// three transport cells wide, two of them past the plasma.
	TransportCells const cells( { 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 }, 2 );
	std::vector<std::vector<meq::StatePoint>> elements;
	for ( int e = 0; e < 6; ++e )
	{
		std::vector<meq::StatePoint> points;
		for ( double const at : { 0.2, 0.5, 0.8 } )
			for ( double const z : { -0.4, 0.1 } )
			{
				double const psiN = 0.3*( e + at ), g = 1.0 + z*z;
				points.push_back( { psiN, std::sqrt( 2.0*psiN/g ), z, g, g } );
			}
		elements.push_back( points );
	}
	elements.emplace_back();
	std::vector<meq::PressureSample> const samples = meq::pressureSamples( cells, elements );
	std::vector<double> low( cells.cellCount(), 2.0 ), high( cells.cellCount(), -1.0 );
	std::vector<int> atEach( cells.cellCount(), 0 );
	for ( meq::PressureSample const &s : samples )
	{
		BOOST_TEST( s.psiN >= 0.0 );
		BOOST_TEST( s.psiN <= 1.0 );
		BOOST_TEST( std::abs( 0.5*s.radius*s.radius*( 1.0 + s.z*s.z ) - s.psiN ) < 1.0e-14 );
		BOOST_TEST( s.field == 1.0 + s.z*s.z );
		// Its cell as ranges() has it: a face is one cell's alone.
		std::size_t const c = cells.cell( s.psiN );
		low[ c ] = std::min( low[ c ], s.psiN );
		high[ c ] = std::max( high[ c ], s.psiN );
		++atEach[ c ];
	}
	for ( std::size_t c = 0; c < cells.cellCount(); ++c )
	{
		BOOST_TEST( atEach[ c ] >= 4 );
		// The first cell's lower face is the axis, where no R carries a point to.
		BOOST_TEST( low[ c ] <= cells.faces()[ c ] + ( c == 0 ? 0.07 : 0.0 ) );
		BOOST_TEST( std::abs( high[ c ] - cells.faces()[ c + 1 ] ) < 1.0e-14 );
	}
	// An element's every height, and the B there, at both faces of each cell its
	// points lie in and at the cell's own nodes: the plasma may be anywhere
	// between the faces, and U least or greatest there.
	for ( std::vector<meq::StatePoint> const &element : elements )
		for ( meq::StatePoint const &p : element )
		{
			if ( !( p.psiN > 0.0 && p.psiN < 1.0 ) )
				continue;
			std::size_t const c = cells.cell( p.psiN );
			int lower = 0, upper = 0, within = 0;
			for ( meq::PressureSample const &s : samples )
				if ( s.z == p.z && s.field == p.field && cells.cell( s.psiN ) == c )
				{
					lower += std::abs( s.psiN - cells.faces()[ c ] ) < 1.0e-14;
					upper += std::abs( s.psiN - cells.faces()[ c + 1 ] ) < 1.0e-14;
					for ( std::size_t j = 0; j < cells.nodesPerCell(); ++j )
						within += s.psiN == cells.nodes()[ c*cells.nodesPerCell() + j ];
				}
			// The first cell's lower face is the axis.
			BOOST_TEST( ( c == 0 || lower > 0 ), "no sample at z = " << p.z << " on cell " << c << "'s lower face" );
			BOOST_TEST( upper > 0, "no sample at z = " << p.z << " on cell " << c << "'s upper face" );
			BOOST_TEST( ( c == 0 || within >= 3 ), "cell " << c << "'s nodes have " << within << " samples at z = " << p.z );
		}
	// Every point of the plasma is a sample where it is.
	int own = 0;
	for ( std::vector<meq::StatePoint> const &element : elements )
		for ( meq::StatePoint const &p : element )
			if ( p.psiN <= 1.0 )
			{
				++own;
				BOOST_TEST( std::any_of( samples.begin(), samples.end(), [ & ]( meq::PressureSample const &s )
				{
					return p.psiN == s.psiN && p.radius == s.radius && p.z == s.z;
				} ), "the point at psi_N = " << p.psiN << " is no sample" );
			}
	BOOST_TEST( own == 20 );
	BOOST_TEST( meq::pressureSamples( cells, {} ).empty() );
}

namespace
{
	/// phi( psi_N, z ), and lines whose nodes are at z = reach( x )( s + 0.1 x
	/// ( 1 - s^2 ) ), s the nodes of each half on [ -1, 1 ].
	double phi( double x, double z ) { return ( 1.0 + x*x )*std::sin( 2.0*z + 0.3*x ) + 0.2*z; }
	double phiByPsi( double x, double z ) { return 2.0*x*std::sin( 2.0*z + 0.3*x ) + 0.3*( 1.0 + x*x )*std::cos( 2.0*z + 0.3*x ); }
	double phiByZ( double x, double z ) { return 2.0*( 1.0 + x*x )*std::cos( 2.0*z + 0.3*x ) + 0.2; }

	std::vector<double> const lineLabels = { 0.05, 0.4, 0.95 };

	meq::LinePotentials along( std::size_t half, double reach )
	{
		meq::LinePotentials out;
		out.nodes = 2*half - 1;
		for ( double const x : lineLabels )
			for ( std::size_t j = 0; j < out.nodes; ++j )
			{
				bool const lower = j < half;
				double const c = std::cos( std::numbers::pi*double( lower ? j : j - half + 1 )/double( half - 1 ) );
				double const s = lower ? -0.5*( 1.0 + c ) : 0.5*( 1.0 - c );
				double const scale = reach*( 1.0 + 0.05*x ), bend = s + 0.1*x*( 1.0 - s*s );
				double const z = scale*bend, zSlope = 0.05*reach*bend + scale*0.1*( 1.0 - s*s );
				out.z.push_back( z );
				out.zSlope.push_back( zSlope );
				out.value.push_back( phi( x, z ) );
				out.slope.push_back( phiByPsi( x, z ) + phiByZ( x, z )*zSlope );
			}
		return out;
	}
}

BOOST_AUTO_TEST_CASE( aPotentialAlongLinesIsItsOwnFunctionOfZ )
{
	std::size_t const count = 41;
	double before[ 2 ] = { 0.0, 0.0 };
	for ( std::size_t const half : { 17, 33, 65 } )
	{
		meq::PotentialOnHeights const out = meq::potentialOnHeights( along( half, 1.1 ), -1.0, 1.0, count );
		BOOST_REQUIRE( out.value.size() == lineLabels.size()*count );
		BOOST_REQUIRE( out.slope.size() == lineLabels.size()*count );
		BOOST_TEST( out.continued == 0.0 );
		double miss[ 2 ] = { 0.0, 0.0 };
		for ( std::size_t l = 0; l < lineLabels.size(); ++l )
			for ( std::size_t j = 0; j < count; ++j )
			{
				double const z = -1.0 + 2.0*double( j )/double( count - 1 );
				miss[ 0 ] = std::max( miss[ 0 ], std::abs( out.value[ l*count + j ] - phi( lineLabels[ l ], z ) ) );
				miss[ 1 ] = std::max( miss[ 1 ], std::abs( out.slope[ l*count + j ] - phiByPsi( lineLabels[ l ], z ) ) );
			}
		BOOST_TEST_MESSAGE( half << " nodes a half: phi " << miss[ 0 ] << ", slope " << miss[ 1 ] );
		if ( half > 17 )
		{
			BOOST_TEST( miss[ 0 ] < before[ 0 ]/std::pow( 2.0, 5.5 ) );
			BOOST_TEST( miss[ 1 ] < before[ 1 ]/std::pow( 2.0, 4.5 ) );
		}
		before[ 0 ] = miss[ 0 ];
		before[ 1 ] = miss[ 1 ];
	}
	BOOST_TEST( before[ 0 ] < 1.0e-9 );
	BOOST_TEST( before[ 1 ] < 1.0e-8 );
}

BOOST_AUTO_TEST_CASE( pastALinesEndItGoesOnByItsValueAndSlope )
{
	double const reach = 0.94;
	meq::LinePotentials const lines = along( 33, reach );
	meq::PotentialOnHeights const out = meq::potentialOnHeights( lines, -1.0, 1.0, 3 );
	double furthest = 0.0;
	for ( std::size_t l = 0; l < lineLabels.size(); ++l )
	{
		double const x = lineLabels[ l ];
		double const end = lines.z[ ( l + 1 )*lines.nodes - 1 ];
		double const past = std::max( 0.0, 1.0 - end );
		furthest = std::max( furthest, past );
		double const h = 1.0e-5;
		double const slopeByZ = ( phiByPsi( x, end + h ) - phiByPsi( x, end - h ) )/( 2.0*h );
		BOOST_TEST( std::abs( out.value[ 3*l + 2 ] - ( phi( x, end ) + phiByZ( x, end )*past ) ) < 1.0e-7 );
		BOOST_TEST( std::abs( out.slope[ 3*l + 2 ] - ( phiByPsi( x, end ) + slopeByZ*past ) ) < 1.0e-5 );
	}
	BOOST_TEST( furthest > 0.03 );
	BOOST_TEST( std::abs( out.continued - furthest ) < 1.0e-14 );
}

BOOST_AUTO_TEST_CASE( aPotentialThatCannotBeReadIsRefused )
{
	meq::LinePotentials const good = along( 9, 1.1 );
	auto const refused = [ & ]( std::function<void( meq::LinePotentials & )> const &spoil )
	{
		meq::LinePotentials lines = good;
		spoil( lines );
		BOOST_CHECK_THROW( meq::potentialOnHeights( lines, -1.0, 1.0, 9 ), std::invalid_argument );
	};
	refused( []( meq::LinePotentials &l ) { std::swap( l.z[ 3 ], l.z[ 4 ] ); } );
	refused( []( meq::LinePotentials &l ) { l.value.pop_back(); } );
	refused( []( meq::LinePotentials &l ) { l.slope[ 2 ] = std::nan( "" ); } );
	refused( []( meq::LinePotentials &l ) { l.nodes = 3; } );
	refused( []( meq::LinePotentials &l ) { l.nodes = 0; } );
	BOOST_CHECK_THROW( meq::potentialOnHeights( good, -1.0, 1.0, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::potentialOnHeights( good, 1.0, -1.0, 9 ), std::invalid_argument );
}
