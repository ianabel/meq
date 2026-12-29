// Unit tests for src/meq/MeshSizing: a mirror's mesh sized from its own source
// (MESH-SIZING-PLAN.md).
//
// What is asserted:
//
//   * THE RULE on a source with a closed form, G = exp( R/l ), whose every
//     derivative is G/l^n: h = ( tau span l^k/G )^( 1/( k + 2 ) ) at k = 1 to 4.
//   * THE INVARIANCES: the sizes are the source's shape against the span, so
//     the two scaled together change nothing, and tau enters as tau^( 1/( k + 2 ) ).
//   * THE THREE BOUNDS: the label gap inside the plasma, the smoothing length
//     from below with the report that it was reached, and the outer size where
//     there is no source.
//   * THE MIDPLANE where the gauge integrates q along it: ( X/( ( k + 2 ) gap ) )^( 1/( k + 1 ) )
//     there, X = h^( k + 2 ) the rule's.
//   * THE GRADING: no two points of the table differ by more than the growth
//     times their distance.
//   * THE SAME BITS AT EVERY THREAD COUNT, and a digest that moves with a size.
//   * THE CONFIGURED SOURCE on the vacuum's flux: its span and gaps are the
//     coils' own, a colder plasma is meshed coarser, and an up-down symmetric
//     machine gives symmetric sizes.
//
// MFEM-FREE, like the unit under test, so CI can run it.

#define BOOST_TEST_MODULE MeshSizingTests
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "SourceTree.hpp"

#include "meq/Config.hpp"
#include "meq/MeshSizing.hpp"
#include "meq/SourceFactory.hpp"

namespace
{
	/// G on R in [ 0, 0.8 ] and z in [ -1, 1 ], "the plasma" everywhere.
	meq::SizingField fieldOf( std::function<double( double, double )> const &g, double smoothing = 0.0125,
	                          double gap = 10.0 )
	{
		meq::SizingField f;
		f.spacing = 0.5*smoothing;
		f.smoothing = smoothing;
		f.span = 0.06;
		f.radii = static_cast<std::size_t>( std::lround( 0.8/f.spacing ) ) + 1;
		f.heights = static_cast<std::size_t>( std::lround( 2.0/f.spacing ) ) + 1;
		f.zMin = -1.0;
		f.source.resize( f.radii*f.heights );
		f.inside.assign( f.radii*f.heights, 1 );
		f.gap.assign( f.heights, gap );
		for ( std::size_t j = 0; j < f.heights; ++j )
			for ( std::size_t i = 0; i < f.radii; ++i )
				f.source[ j*f.radii + i ] = g( f.spacing*static_cast<double>( i ),
				                               f.zMin + f.spacing*static_cast<double>( j ) );
		return f;
	}

	meq::MeshSizingRule ruleOf( int degree, double tolerance )
	{
		meq::MeshSizingRule rule;
		rule.degree = degree;
		rule.tolerance = tolerance;
		rule.outerSize = 0.6;
		rule.radius = 3.4;
		return rule;
	}

	std::string mirrorText( std::string const &temperatureScale = "1.602176634e-19" )
	{
		std::string const cases = meq::test::sourcePath( "tools/geq-benchmark/cases/gf1" );
		std::string text = R"(
[mesh]
File = "mirror.msh"
[mesh.generate]
Tool = "halfdisc"
Radius = 3.4
Size = 0.6
PlasmaRMin = 0.0
PlasmaRMax = 0.75
PlasmaZMin = -1.5
PlasmaZMax = 1.5
AlignPlasma = true
Symmetric = true
SizeFromSource = true
[discretisation]
PolynomialDegree = 2
[accuracy]
Target = 1.0e-3
[source]
Type = "rotating"
Normalised = true
ConfineToPlasma = true
SupportShape = "box"
AxialEdge = 1.5
Gauge = "midplane"
Mu0 = 1.2566370614359173e-06
GGPrime = 0.0
OmegaFile = "CASES/omega.dat"
[[source.species]]
Name = "electron"
Mass = 9.1093837139e-31
Charge = -1.0
TemperatureFile = "CASES/T_electron.dat"
TemperatureScale = SCALE
DensityFile = "CASES/n_electron.dat"
[[source.species]]
Name = "deuterium"
Mass = 3.3435837768e-27
Charge = 1.0
TemperatureFile = "CASES/T_deuterium.dat"
TemperatureScale = SCALE
Neutralising = true
[boundary]
Type = "zero"
[boundary.electrode]
R = 0.1
Z = 0.0
[boundary.limiter]
R = 0.35
Z = 0.0
[boundary.exterior]
Radius = 3.0
Modes = 32
[conductors]
Model = "filament"
[[coils]]
Name = "lower"
CentreR = 0.82
CentreZ = -1.5
HalfWidth = 0.035
HalfHeight = 0.5
Current = 5.9e6
FilamentsR = 1
FilamentsZ = 10
[[coils]]
Name = "upper"
CentreR = 0.82
CentreZ = 1.5
HalfWidth = 0.035
HalfHeight = 0.5
Current = 5.9e6
FilamentsR = 1
FilamentsZ = 10
[output]
Directory = "."
Prefix = "x"
)";
		auto const replace = [ &text ]( std::string const &from, std::string const &to )
		{
			for ( std::size_t at = 0; ( at = text.find( from, at ) ) != std::string::npos; at += to.size() )
				text.replace( at, from.size(), to );
		};
		replace( "CASES", cases );
		replace( "SCALE", temperatureScale );
		return text;
	}

	meq::Configuration configurationOf( std::string const &text )
	{
		return meq::Configuration::fromString( text, "mirror.toml" );
	}
}

BOOST_AUTO_TEST_CASE( theSizeIsTheRulesOnAnExponentialSource )
{
	double const l = 0.2, tolerance = 0.1;
	meq::SizingField const field = fieldOf( [ l ]( double r, double ) { return std::exp( r/l ); } );
	for ( int k = 1; k <= 4; ++k )
	{
		meq::MeshSizingRule rule = ruleOf( k, tolerance );
		rule.growth = 1.0e3;
		meq::MeshSizeTable const table = meq::meshSizes( field, rule );
		for ( double const r : { 0.2, 0.4, 0.6 } )
		{
			double const expected = std::pow( tolerance*field.span*std::pow( l, k )/std::exp( r/l ), 1.0/( k + 2 ) );
			BOOST_TEST( table.at( r, 0.1 ) == expected, boost::test_tools::tolerance( 0.06 ) );
			// Never coarser than the rule: the table takes the least over a cell.
			BOOST_TEST( table.at( r, 0.1 ) <= 1.005*expected );
		}
	}
}

BOOST_AUTO_TEST_CASE( theSizesAreTheSourcesShapeAgainstTheSpan )
{
	auto const bump = []( double r, double z ) { return std::exp( -( ( r - 0.3 )*( r - 0.3 ) + z*z )/0.02 ); };
	meq::SizingField field = fieldOf( bump );
	meq::MeshSizeTable const first = meq::meshSizes( field, ruleOf( 2, 1.0e-3 ) );
	for ( double &g : field.source )
		g *= -7.0;
	field.span *= -7.0;
	meq::MeshSizeTable const scaled = meq::meshSizes( field, ruleOf( 2, 1.0e-3 ) );
	for ( std::size_t n = 0; n < first.size.size(); ++n )
		BOOST_REQUIRE_CLOSE_FRACTION( first.size[ n ], scaled.size[ n ], 1.0e-12 );

	meq::MeshSizeTable const finer = meq::meshSizes( field, ruleOf( 2, 1.0e-3/16.0 ) );
	BOOST_TEST( first.at( 0.3, 0.0 )/finer.at( 0.3, 0.0 ) == 2.0, boost::test_tools::tolerance( 1.0e-6 ) );
}

BOOST_AUTO_TEST_CASE( theThreeBoundsHold )
{
	meq::SizingField const quiet = fieldOf( []( double, double ) { return 0.0; }, 0.0125, 0.15 );
	meq::MeshSizeTable const capped = meq::meshSizes( quiet, ruleOf( 2, 1.0e-3 ) );
	BOOST_TEST( capped.at( 0.4, 0.0 ) == 0.15, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( capped.at( 0.4, 3.0 ) == 0.6, boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( !capped.floorReached );

	meq::SizingField const sharp = fieldOf( []( double r, double ) { return std::cos( r/0.03 ); } );
	meq::MeshSizeTable const floored = meq::meshSizes( sharp, ruleOf( 2, 1.0e-9 ) );
	BOOST_TEST( *std::min_element( floored.size.begin(), floored.size.end() ) == 0.0125 );
	BOOST_TEST( floored.floorReached );
}

BOOST_AUTO_TEST_CASE( theLineTheGaugeIntegratesIsSizedOneOrderLower )
{
	double const l = 0.2, tolerance = 0.1, gap = 0.25, r = 0.6;
	meq::SizingField field = fieldOf( [ l ]( double x, double ) { return std::exp( x/l ); }, 0.0125, gap );
	field.readsMidplane = true;
	meq::MeshSizingRule rule = ruleOf( 2, tolerance );
	rule.growth = 1.0e3;
	meq::MeshSizeTable const table = meq::meshSizes( field, rule );
	double const bulk = tolerance*field.span*l*l/std::exp( r/l );
	BOOST_TEST( table.at( r, 0.1 ) == std::pow( bulk, 0.25 ), boost::test_tools::tolerance( 0.06 ) );
	BOOST_TEST( table.at( r, 0.0 ) == std::pow( bulk/( 4.0*gap ), 1.0/3.0 ), boost::test_tools::tolerance( 0.06 ) );
}

BOOST_AUTO_TEST_CASE( neighbouringSizesAreGraded )
{
	meq::MeshSizingRule const rule = ruleOf( 3, 1.0e-4 );
	meq::MeshSizeTable const t = meq::meshSizes(
		fieldOf( []( double r, double z ) { return std::exp( -( ( r - 0.3 )*( r - 0.3 ) + z*z )/0.001 ); } ), rule );
	double worst = 0.0;
	for ( std::size_t j = 0; j + 1 < t.heights; ++j )
		for ( std::size_t i = 1; i + 1 < t.radii; ++i )
		{
			double const here = t.size[ j*t.radii + i ];
			worst = std::max( { worst, std::abs( t.size[ j*t.radii + i + 1 ] - here )/t.spacing,
			                    std::abs( t.size[ ( j + 1 )*t.radii + i ] - here )/t.spacing,
			                    std::abs( t.size[ ( j + 1 )*t.radii + i + 1 ] - here )/( std::sqrt( 2.0 )*t.spacing ),
			                    std::abs( t.size[ ( j + 1 )*t.radii + i - 1 ] - here )/( std::sqrt( 2.0 )*t.spacing ) } );
		}
	BOOST_TEST( worst <= rule.growth*( 1.0 + 1.0e-9 ) );
	BOOST_TEST( worst > 0.9*rule.growth );
}

BOOST_AUTO_TEST_CASE( aRuleOrAFieldThatMeansNothingIsRefused )
{
	meq::SizingField const field = fieldOf( []( double, double ) { return 1.0; } );
	BOOST_CHECK_THROW( meq::meshSizes( field, ruleOf( 0, 1.0e-3 ) ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::meshSizes( field, ruleOf( 2, 0.0 ) ), std::invalid_argument );
	meq::SizingField broken = field;
	broken.span = 0.0;
	BOOST_CHECK_THROW( meq::meshSizes( broken, ruleOf( 2, 1.0e-3 ) ), std::invalid_argument );
	broken = field;
	broken.source.pop_back();
	BOOST_CHECK_THROW( meq::meshSizes( broken, ruleOf( 2, 1.0e-3 ) ), std::invalid_argument );
}

BOOST_AUTO_TEST_CASE( theToleranceFollowsTheTarget )
{
	BOOST_CHECK_THROW( meq::meshSizingTolerance( 1.0e-3, 1 ), std::invalid_argument );
	for ( int k = 2; k <= 5; ++k )
	{
		BOOST_TEST( meq::meshSizingTolerance( 1.0e-3, k ) > meq::meshSizingTolerance( 1.0e-4, k ) );
		BOOST_TEST( meq::meshSizingTolerance( 1.0e-4, k ) > 0.0 );
		// A higher degree reaches a target on larger elements.
		BOOST_TEST( meq::meshSizingTolerance( 1.0e-4, k ) >= meq::meshSizingTolerance( 1.0e-4, k - ( k > 2 ? 1 : 0 ) ) );
	}
}

BOOST_AUTO_TEST_CASE( theConfiguredSourceIsReadOnTheVacuumsFlux )
{
	meq::Configuration const config = configurationOf( mirrorText() );
	meq::SizingField const field = meq::startingSource( config );

	std::shared_ptr<meq::ConductorField const> const coils
		= meq::makeConductorField( config.getCoils(), config.getConductors(), config.getSource().permeability() );
	double const inner = coils->psi( 0.1, 0.0 ), outer = coils->psi( 0.35, 0.0 );
	BOOST_TEST( std::abs( field.span ) == std::abs( outer - inner ), boost::test_tools::tolerance( 1.0e-12 ) );
	BOOST_TEST( field.smoothing == 0.25/20.0, boost::test_tools::tolerance( 1.0e-12 ) );
	// The gap on z = 0 is the label points' own, and at the throat what flux
	// conservation leaves of it.
	BOOST_TEST( field.gap[ field.heights/2 ] == 0.25, boost::test_tools::tolerance( 1.0e-3 ) );
	BOOST_TEST( field.gap.front() < 0.2 );
	BOOST_TEST( field.gap.front() > 0.05 );
	BOOST_TEST( std::any_of( field.source.begin(), field.source.end(), []( double g ) { return g != 0.0; } ) );

	meq::MeshSizeTable const table = meq::meshSizes( config );
	for ( double const r : { 0.1, 0.2, 0.35, 0.5 } )
		for ( double const z : { 0.1, 0.7, 1.4 } )
			BOOST_TEST( table.at( r, z ) == table.at( r, -z ), boost::test_tools::tolerance( 1.0e-6 ) );
	BOOST_TEST( table.elements > 100.0 );

	meq::MeshSizeTable const colder = meq::meshSizes( configurationOf( mirrorText( "1.602176634e-20" ) ) );
	BOOST_TEST( colder.elements < table.elements );
}

BOOST_AUTO_TEST_CASE( theSizesAndTheirDigestDoNotDependOnTheThreads )
{
	meq::Configuration const config = configurationOf( mirrorText() );
#ifdef _OPENMP
	int const threads = omp_get_max_threads();
	omp_set_num_threads( 1 );
	meq::MeshSizeTable const one = meq::meshSizes( config );
	omp_set_num_threads( 4 );
	meq::MeshSizeTable const four = meq::meshSizes( config );
	omp_set_num_threads( threads );
	BOOST_TEST( ( one.size == four.size ) );
	BOOST_TEST( one.digest() == four.digest() );
#endif
	meq::MeshSizeTable moved = meq::meshSizes( config );
	std::string const digest = moved.digest();
	moved.size[ 5 ] *= 0.5;
	BOOST_TEST( moved.digest() != digest );
	std::ostringstream text;
	moved.write( text, { "sized for a test" } );
	BOOST_TEST( text.str().rfind( "# meq mesh sizes", 0 ) == 0 );
	BOOST_TEST( text.str().find( "# sized for a test\n" ) != std::string::npos );
	BOOST_TEST( text.str().find( "\ndigest " + moved.digest() + "\n" ) != std::string::npos );
}
