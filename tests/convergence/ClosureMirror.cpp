// A KINETIC CLOSURE THROUGH meq::Run (tools/geq-benchmark/cases/closure,
// closure_case.py's docstring): [source.anisotropy] Type = "closure" on GF1's
// machine at n_e = 2e19, three species, the midplane gauge, a mesh with faces
// on z = 0. That the driver poses what the library does is RotatingMirror's
// driver suite's; here is what the run says of its answer -- the fields in the
// .nc, the ParaView file and the open field lines -- where Delta reads the
// solve's own B (ANISOTROPY-PLAN.md AN-6f).

#define BOOST_TEST_MODULE ClosureMirror
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "MirrorSlots.hpp"
#include "SourceTree.hpp"

#include "meq/ClosureTable.hpp"
#include "meq/Dataset.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/Profiles.hpp"
#include "meq/Run.hpp"
#include "meq/StoredEquilibrium.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include <unistd.h>

#if !defined( MEQ_RUN_PATH ) || !defined( MEQ_CONVERT_PATH )
#error "tests/CMakeLists.txt defines MEQ_RUN_PATH and MEQ_CONVERT_PATH"
#endif

namespace
{
	char const *const caseFile = "tools/geq-benchmark/cases/closure/meq.toml";
	double const mu0 = 1.2566370614359173e-06;
	double const electronVolt = 1.602176634e-19;

	/// The case's file at a degree, writing at @a stem's name and directory.
	std::string caseText( std::filesystem::path const &stem, int degree, std::string const &output = "" )
	{
		std::string text = meq::test::shippedConfig( caseFile );
		auto replace = [ &text ]( std::string const &from, std::string const &to )
		{
			std::size_t const at = text.find( from );
			BOOST_TEST_REQUIRE( at != std::string::npos, "the closure case has no " << from );
			text.replace( at, from.size(), to );
		};
		replace( "File = \"mirror-closure.msh\"", "File = \"" + stem.string() + ".msh\"" );
		replace( "\nPolynomialDegree = 2\n", "\nPolynomialDegree = " + std::to_string( degree ) + "\n" );
		replace( "Directory = \".\"", "Directory = \"" + stem.parent_path().string() + "\"" );
		replace( "Prefix = \"mirror-closure\"\n", "Prefix = \"" + stem.filename().string() + "\"\n" + output );
		return text;
	}

	/// The run solved, its mesh made by meq-run at @a stem, its lines at
	/// @a lines, psi_N, or [output]'s.
	std::unique_ptr<meq::Run> solved( std::filesystem::path const &stem, std::string const &text,
	                                  std::vector<double> const &lines = {} )
	{
		std::filesystem::create_directories( stem.parent_path() );
		std::string const config = stem.string() + ".toml";
		std::ofstream( config ) << text;
		int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only " + config
		                                  + " > " + stem.string() + "-mesh.log 2>&1" ).c_str() );
		BOOST_TEST_REQUIRE( status == 0, "meq-run made no mesh; see " << stem.string() << "-mesh.log" );
		meq::RunOptions options;
		options.configPath = config;
		options.configText = text;
		options.meshReady = true;
		options.version = "ClosureMirror";
		options.mirrorDecisions.lines = lines;
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}

	std::string bytesOf( std::filesystem::path const &path )
	{
		std::ifstream in( path, std::ios::binary );
		BOOST_TEST_REQUIRE( in.good(), "no " << path );
		return std::string( std::istreambuf_iterator<char>( in ), std::istreambuf_iterator<char>() );
	}

	meq::ClosureTable table( char const *name )
	{
		return meq::ClosureTable::fromFile( meq::test::sourcePath( std::string( "tools/geq-benchmark/reference/closure/" )
		                                                           + name + ".dat" ) );
	}
}

/*
 * THE FILE SAYS WHAT THE CLOSURE IS, here of half the deuterium, the rest its
 * Maxwellian. At every node in the plasma, off the
 * file's own psi, B and densities: Delta B^2 is the pressure table, p_par the
 * parallel table and the other species' n T, p_perp what Delta leaves of it,
 * and the margins geq's anisotropy_stability() at them -- its firehose margin
 * is -2 ( 1 - Delta ), its mirror margin the negative of the file's. The least
 * of each is the attribute.
 *
 * AND THE ParaView FILE DRAWS THAT B: field_coefficients interpolated agrees
 * with the grid's B to the discretisation, where q relabelled is Delta away;
 * and meq-convert draws it from the .nc byte for byte.
 */
BOOST_AUTO_TEST_CASE( theFileSaysWhatTheClosureIs )
{
	std::filesystem::path const stem = std::filesystem::absolute( "closure-scratch/said" );
	double const fraction = 0.5;
	std::string text = caseText( stem, 2, "VTK = true\n" );
	text.insert( text.find( "Species = \"deuterium\"\n" ), "Fraction = 0.5\n" );
	std::unique_ptr<meq::Run> const run = solved( stem, text );
	BOOST_TEST_REQUIRE( run->write() == meq::Solved );
	std::shared_ptr<meq::Dataset const> const file = run->dataset();
	auto const grid = [ & ]( std::string const &name ) -> std::vector<double> const &
	{
		meq::DatasetVariable const *const found = file->variable( name );
		BOOST_TEST_REQUIRE( found != nullptr, "the .nc has no " << name );
		return std::get<std::vector<double>>( found->values );
	};
	auto const attribute = [ & ]( std::string const &name )
	{
		meq::DatasetAttribute const *const found = file->attribute( name );
		BOOST_TEST_REQUIRE( found != nullptr, "the .nc has no attribute " << name );
		return std::get<std::vector<double>>( found->value ).front();
	};
	std::shared_ptr<meq::EquilibriumSnapshot const> const answer = run->snapshot();
	meq::ClosureTable const pressure = table( "pressure" ), along = table( "parallel" );
	std::map<std::string, meq::SplineProfile> temperature;
	for ( char const *name : { "electron", "deuterium", "carbon" } )
		temperature.emplace( name, meq::SplineProfile::fromFile( meq::test::sourcePath(
			std::string( "tools/geq-benchmark/cases/gf1/T_" ) + name + ".dat" ) ) );

	std::vector<double> const &R = grid( "R" ), &Z = grid( "Z" ), &psi = grid( "psi" ), &bR = grid( "B_R" ),
	                          &bZ = grid( "B_Z" ), &delta = grid( "delta" ), &parallel = grid( "p_par" ),
	                          &perpendicular = grid( "p_perp" ), &margin = grid( "mirror_margin" );
	double worstDelta = 0.0, worstParallel = 0.0, worstPerpendicular = 0.0, worstMargin = 0.0, largest = 0.0;
	double leastFirehose = std::numeric_limits<double>::infinity(), leastMirror = leastFirehose, deepest = 0.0;
	int inPlasma = 0;
	for ( std::size_t node = 0; node < psi.size(); ++node )
	{
		if ( !std::isfinite( parallel[ node ] ) )
			continue;
		++inPlasma;
		double const z = Z[ node/R.size() ];
		double const x = ( psi[ node ] - answer->psiBoundary )/( answer->psiInner - answer->psiBoundary );
		double const square = bR[ node ]*bR[ node ] + bZ[ node ]*bZ[ node ];
		double p = fraction*along.at( x, z ).value;
		for ( auto const &[ name, T ] : temperature )
			p += ( name == "deuterium" ? 1.0 - fraction : 1.0 )*grid( "n_" + name )[ node ]*T( x )*electronVolt;
		double const across = p - fraction*pressure.at( x, z ).value/mu0;
		// geq's, from the two pressures.
		double const betaPar = 2.0*mu0*p/square, betaPerp = 2.0*mu0*across/square;
		double const firehose = betaPar - betaPerp - 2.0, mirror = betaPerp*( betaPerp/betaPar - 1.0 ) - 1.0;
		largest = std::max( largest, p );
		worstDelta = std::max( worstDelta, std::abs( -2.0*( 1.0 - delta[ node ] ) - firehose ) );
		worstParallel = std::max( worstParallel, std::abs( parallel[ node ] - p ) );
		worstPerpendicular = std::max( worstPerpendicular, std::abs( perpendicular[ node ] - across ) );
		worstMargin = std::max( worstMargin, std::abs( margin[ node ] + mirror ) );
		deepest = std::min( deepest, delta[ node ] );
		leastFirehose = std::min( leastFirehose, 1.0 - delta[ node ] );
		leastMirror = std::min( leastMirror, margin[ node ] );
	}
	std::printf( "\n  the closure's file, %d nodes in the plasma: Delta to %.4f; from the tables Delta %.1e, p_par %.1e and "
	             "p_perp %.1e of %.3e Pa, the mirror margin %.1e; the least 1 - Delta %.6f, mirror margin %.4f\n",
	             inPlasma, deepest, worstDelta, worstParallel, worstPerpendicular, largest, worstMargin, leastFirehose,
	             leastMirror );
	BOOST_TEST( inPlasma > 300 );
	BOOST_TEST( deepest < -0.1 );
	BOOST_TEST( worstDelta < 1.0e-10 );
	BOOST_TEST( worstParallel < 1.0e-10*largest );
	BOOST_TEST( worstPerpendicular < 1.0e-10*largest );
	BOOST_TEST( worstMargin < 1.0e-9 );
	BOOST_TEST( attribute( "least_firehose_margin" ) == leastFirehose );
	BOOST_TEST( attribute( "least_mirror_margin" ) == leastMirror );

	// The drawn field, at the grid's nodes, the conductors' part put back as
	// the grid's B less it is q's: compared through their difference.
	meq::StoredEquilibrium const stored( stem.string() + ".nc" );
	BOOST_TEST_REQUIRE( stored.anisotropicField() != nullptr );
	mfem::GridFunction const &drawn = *stored.anisotropicField(), &flux = stored.flux();
	mfem::Mesh &mesh = *flux.FESpace()->GetMesh();
	double gap = 0.0, moved = 0.0, size = 0.0;
	std::vector<double> atR, atZ;
	std::vector<std::pair<double, double>> field, relabelled;
	for ( int e = 0; e < mesh.GetNE(); e += 3 )
	{
		mfem::ElementTransformation &map = *mesh.GetElementTransformation( e );
		mfem::IntegrationPoint const &centre = mfem::Geometries.GetCenter( mfem::Geometry::TRIANGLE );
		mfem::Vector point, value( 2 ), q( 2 );
		map.SetIntPoint( &centre );
		map.Transform( centre, point );
		drawn.GetVectorValue( map, centre, value );
		flux.GetVectorValue( map, centre, q );
		atR.push_back( point( 0 ) );
		atZ.push_back( point( 1 ) );
		field.emplace_back( value( 0 ), value( 1 ) );
		relabelled.emplace_back( -q( 1 ), q( 0 ) );
	}
	meq::Run::Samples const sampled = run->sampleAt( atR, atZ );
	for ( std::size_t i = 0; i < atR.size(); ++i )
	{
		double const x = ( sampled.psi[ i ] - answer->psiBoundary )/( answer->psiInner - answer->psiBoundary );
		if ( !( x > 0.0 && x < 1.0 ) || std::abs( atZ[ i ] ) > 1.5 )
			continue;
		// B less what the drawn field adds to q relabelled is ( 1 - Delta ) B.
		double const total = std::hypot( sampled.bR[ i ], sampled.bZ[ i ] );
		double const tension = 1.0 - fraction*pressure.at( x, atZ[ i ] ).value/( total*total );
		double const addedR = field[ i ].first - relabelled[ i ].first, addedZ = field[ i ].second - relabelled[ i ].second;
		gap = std::max( gap, std::hypot( addedR - ( 1.0 - tension )*sampled.bR[ i ], addedZ - ( 1.0 - tension )*sampled.bZ[ i ] ) );
		moved = std::max( moved, std::hypot( addedR, addedZ ) );
		size = std::max( size, total );
	}
	std::printf( "    the drawn B: Delta moves it by %.3e of %.3e T, to %.3e of the grid's\n", moved, size, gap );
	BOOST_TEST( moved > 0.02 );
	BOOST_TEST( gap < 0.1*moved );

	std::string const remade = stem.string() + "-remade";
	int const status = std::system( ( std::string( MEQ_CONVERT_PATH ) + " --vtk --output " + remade + " " + stem.string()
	                                  + ".nc > " + remade + ".log 2>&1" ).c_str() );
	BOOST_TEST_REQUIRE( status == 0, bytesOf( remade + ".log" ) );
	BOOST_TEST( ( bytesOf( stem/"Cycle000000/proc000000.vtu" )
	              == bytesOf( std::filesystem::path( remade )/"Cycle000000/proc000000.vtu" ) ) );
}

namespace
{
	/// The band's lines against the traced ones at two degrees, every slot
	/// closing: the case's file as @a posed makes it.
	void theLinesClose( std::string const &name, std::function<std::string( std::string const & )> const &posed )
	{
		std::vector<std::map<std::string, double>> gaps;
		for ( int const degree : { 2, 3 } )
		{
			std::filesystem::path const stem = std::filesystem::absolute( "closure-scratch/lines-" + name + "-" + std::to_string( degree ) );
			std::unique_ptr<meq::Run> const run = solved( stem, posed( caseText( stem, degree,
				"FluxSurfaces = true\nMirrorLineCount = 13\nMirrorNodeCount = 33\nMirrorBandPsiNodes = 33\n"
				"MirrorBandSigmaNodes = 33\n" ) ) );
			meq::MirrorGeometry const traced = run->extractedMirrorGeometry();
			std::shared_ptr<meq::EquilibriumSnapshot const> const answer = run->snapshot();
			meq::MirrorGeometry const &band = *( answer->outputMirror ? answer->outputMirror : answer->mirror );
			std::string const what = "k = " + std::to_string( degree ) + ", the " + name + "'s band against its traced lines";
			gaps.push_back( meq::tests::slotsApart( band, traced, what.c_str() ) );
			for ( std::size_t l = 0; l < band.lines.size(); ++l )
				std::printf( "    psi_N %.3f: status %d, traced %d\n", band.lines[ l ].normalisedFlux,
				             static_cast<int>( band.lines[ l ].status ), static_cast<int>( traced.lines[ l ].status ) );
			std::fflush( stdout );
		}
		for ( auto const &[ slot, gap ] : gaps.back() )
			BOOST_TEST( gap < 0.6*gaps.front().at( slot ), slot << " does not close with the degree" );
	}
}

/*
 * THE CLOSURE'S LINES ARE ITS FIELD'S, by HeldSession's
 * anAnisotropicPlasmasLinesAreItsFields' measure: the band solves the equation
 * with its own 1 - Delta in it from its four sides, and the traced lines are
 * the solved field's contours. Two discretisations of one equilibrium, they
 * close on each other as the degree rises.
 */
BOOST_AUTO_TEST_CASE( theClosuresLinesAreItsFields )
{
	theLinesClose( "closure", []( std::string const &text ) { return text; } );
}

/// AND A PRESCRIBED Delta'S ARE, on the same plasma, its deuterium Maxwellian:
/// Delta = -0.3 ( 4 Psi ( 1 - Psi ) )^3 ( 1 - ( z/1.2 )^2 )^3, two tables.
BOOST_AUTO_TEST_CASE( aPrescribedDeltasLinesAreItsFields )
{
	std::filesystem::path const scratch = std::filesystem::absolute( "closure-scratch" );
	std::filesystem::create_directories( scratch );
	{
		std::ofstream flux( scratch/"flux.dat" ), axial( scratch/"axial.dat" );
		flux.precision( 17 );
		axial.precision( 17 );
		for ( int i = 0; i <= 256; ++i )
		{
			double const x = i/256.0, g = 4.0*x*( 1.0 - x ), z = -1.2 + 2.4*x, h = 1.0 - z*z/1.44;
			flux << x << " " << g*g*g << " " << 12.0*g*g*( 1.0 - 2.0*x ) << "\n";
			axial << z << " " << h*h*h << " " << -6.0*h*h*z/1.44 << "\n";
		}
	}
	theLinesClose( "prescribed", [ & ]( std::string text )
	{
		std::size_t const first = text.find( "[source.anisotropy]" ), last = text.find( "[boundary]", first );
		return text.replace( first, last - first, "[source.anisotropy]\nType = \"prescribed\"\nAmplitude = -0.3\nFluxShapeFile = \""
			+ ( scratch/"flux.dat" ).string() + "\"\nAxialShapeFile = \"" + ( scratch/"axial.dat" ).string() + "\"\n\n" );
	} );
}

/*
 * THE BAND'S 1 - Delta ON A LABEL LINE IS THE PLASMA'S LIMIT THERE. A table need
 * not end at zero, and Delta is zero off the open interval between the labels,
 * so read at the label itself 1 - Delta is one, a jump on the band's edge node
 * that its psi-derivatives amplify with the count (MEASUREMENTS.md M-826). Held
 * against its value a short way in, with its psi-slope, which the lines'
 * dV'/dpsi reads.
 */
BOOST_AUTO_TEST_CASE( theLabelsDeltaIsThePlasmasLimit )
{
	std::filesystem::path const stem = std::filesystem::absolute( "closure-scratch/label" );
	std::unique_ptr<meq::Run> const run = solved( stem, caseText( stem, 1 ) );
	meq::Run::InverseBandRequest request;
	request.options.psiNodes = 9;
	request.options.sigmaNodes = 17;
	meq::Run::InverseBandResult const band = run->inverseBand( request );
	meq::InverseBandSolution const &s = band.solution;
	std::size_t const ns = s.sigmaAxis.size(), np = s.psiAxis.size();
	for ( std::size_t const i : { std::size_t( 0 ), np - 1 } )
	{
		auto const row = [ & ]( std::vector<double> const &all )
		{ return std::vector<double>( all.begin() + static_cast<long>( i*ns ), all.begin() + static_cast<long>( ( i + 1 )*ns ) ); };
		std::vector<double> const field( ns, 1.0 );
		auto const lawAt = [ & ]( double in )
		{
			double const psi = s.psiAxis.nodes[ i ] + in*( s.psiAxis.nodes[ i == 0 ? np - 1 : 0 ] - s.psiAxis.nodes[ i ] );
			meq::BandLawValues values;
			band.problem->law( std::vector<double>( ns, psi ), s.sigmaAxis.nodes, row( s.radius ), row( s.z ), field, values );
			return values;
		};
		double const h = 1.0e-5;
		meq::BandLawValues const label = lawAt( 0.0 ), inside = lawAt( h ), further = lawAt( 2.0*h );
		double const step = h*( s.psiAxis.nodes[ i == 0 ? np - 1 : 0 ] - s.psiAxis.nodes[ i ] );
		double worst = 0.0, worstSlope = 0.0, delta = 0.0, slope = 0.0;
		for ( std::size_t j = 0; j < ns; ++j )
		{
			// The limit by the line through the two inside, and their slope.
			worst = std::max( worst, std::abs( label.tension[ j ] - ( 2.0*inside.tension[ j ] - further.tension[ j ] ) ) );
			worstSlope = std::max( worstSlope, std::abs( label.tensionByPsi[ j ]
			                                             - ( further.tension[ j ] - inside.tension[ j ] )/step ) );
			delta = std::max( delta, std::abs( inside.tension[ j ] - 1.0 ) );
			slope = std::max( slope, std::abs( label.tensionByPsi[ j ] ) );
		}
		std::printf( "    label %zu: Delta to %.2e, the label's off its limit by %.1e; its psi-slope %.2e, off by %.1e\n", i,
		             delta, worst, slope, worstSlope );
		BOOST_TEST( delta > 1.0e-6 );
		BOOST_TEST( worst < 1.0e-3*delta );
		BOOST_TEST( slope > 0.0 );
		BOOST_TEST( worstSlope < 1.0e-2*slope );
	}
}

/*
 * AND THE LABEL LINES' B IS THE PLASMA'S LIMIT TOO. psi~ on a label line falls
 * to either side of the label by the band's distance from its contour, so B
 * divided out of q~ at that psi~ takes the plasma's 1 - Delta at some points of
 * the line and one at the others, and the line's dB/dpsi loses Delta's
 * psi-slope where it does. Each label line against the line through the two
 * just inside it.
 */
BOOST_AUTO_TEST_CASE( theLabelLinesFieldIsThePlasmasLimit )
{
	std::filesystem::path const stem = std::filesystem::absolute( "closure-scratch/label-field" );
	double const h = 1.0e-5;
	std::unique_ptr<meq::Run> const run = solved( stem, caseText( stem, 2, "FluxSurfaces = true\nMirrorBandPsiNodes = 25\nMirrorBandSigmaNodes = 25\n" ),
	                                              { 0.0, h, 2.0*h, 1.0 - 2.0*h, 1.0 - h, 1.0 } );
	std::shared_ptr<meq::EquilibriumSnapshot const> const answer = run->snapshot();
	meq::MirrorGeometry const &family = *answer->mirror;
	BOOST_TEST_REQUIRE( family.lines.size() == 6u );
	for ( auto const &[ label, inside, further ] : { std::array<std::size_t, 3>{ 0, 1, 2 }, std::array<std::size_t, 3>{ 5, 4, 3 } } )
	{
		auto const off = [ & ]( std::vector<double> meq::MirrorFieldLine::*member )
		{
			std::vector<double> const &at = family.lines[ label ].*member, &one = family.lines[ inside ].*member,
			                          &two = family.lines[ further ].*member;
			double worst = 0.0, size = 0.0;
			for ( std::size_t j = 0; j < at.size(); ++j )
			{
				worst = std::max( worst, std::abs( at[ j ] - ( 2.0*one[ j ] - two[ j ] ) ) );
				size = std::max( size, std::abs( one[ j ] ) );
			}
			return worst/size;
		};
		double const field = off( &meq::MirrorFieldLine::field ), across = off( &meq::MirrorFieldLine::fieldPrime );
		std::printf( "    the label line %zu: B %.1e and dB/dpsi %.1e off their limits, of their largest\n", label, field, across );
		BOOST_TEST( field < 1.0e-5 );
		BOOST_TEST( across < 1.0e-3 );
	}
}

/// A GIVEN MESH WITH ELEMENTS ACROSS z = 0 IS WARNED OF, where a generated one
/// is refused at the key: GF1's, whose geometry is the case's without the
/// symmetry. The case's own mesh is not.
BOOST_AUTO_TEST_CASE( aMeshAcrossTheTablesCornerIsWarnedOf )
{
	std::filesystem::path const stem = std::filesystem::absolute( "closure-scratch/across" );
	std::filesystem::create_directories( stem.parent_path() );
	auto const said = [ & ]( char const *shipped, char const *mesh, bool given )
	{
		std::string const made = stem.string() + "-" + mesh;
		std::string text = meq::test::shippedConfig( shipped );
		std::string const file = "File = \"" + std::string( mesh ) + ".msh\"";
		std::size_t const at = text.find( file );
		BOOST_TEST_REQUIRE( at != std::string::npos, shipped << " has no " << file );
		text.replace( at, file.size(), "File = \"" + made + ".msh\"" );
		std::ofstream( made + ".toml" ) << text;
		BOOST_TEST_REQUIRE( std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only " + made
		                                   + ".toml > " + made + "-mesh.log 2>&1" ).c_str() ) == 0 );
		std::string posed = caseText( stem, 1 );
		std::size_t const old = posed.find( stem.string() + ".msh" );
		posed.replace( old, stem.string().size() + 4, made + ".msh" );
		if ( given )
		{
			std::size_t const first = posed.find( "[mesh.generate]" ), last = posed.find( "[discretisation]" );
			posed.erase( first, last - first );
		}
		meq::RunOptions options;
		options.configPath = made + "-closure.toml";
		options.configText = posed;
		options.meshReady = true;
		options.version = "ClosureMirror";
		std::string const log = made + "-prepare.log";
		std::fflush( stdout );
		int const kept = dup( STDOUT_FILENO );
		BOOST_TEST_REQUIRE( kept >= 0 );
		BOOST_TEST_REQUIRE( std::freopen( log.c_str(), "w", stdout ) != nullptr );
		int const status = meq::Run( options ).prepare();
		std::fflush( stdout );
		dup2( kept, STDOUT_FILENO );
		close( kept );
		BOOST_TEST( status == meq::Solved );
		return bytesOf( log );
	};
	std::string const across = said( "tools/geq-benchmark/cases/gf1/meq.toml", "mirror-gf1", true );
	BOOST_TEST( across.find( "lie across z = 0" ) != std::string::npos, across );
	std::string const aligned = said( caseFile, "mirror-closure", true );
	BOOST_TEST( aligned.find( "lie across z = 0" ) == std::string::npos, aligned );
}
