// INVERSE-EQUILIBRIUM-PLAN.md IE-1: A SHIPPED MIRROR'S BAND AS A FIELD-ALIGNED
// INVERSE EQUILIBRIUM, warm from psi~'s contours (meq::Run::inverseBand()).
//
// THE CASES are examples/mirror-rotating.toml and GF1
// (tools/geq-benchmark/cases/gf1/meq.toml), each solved through meq::Run on
// meq-run's mesh. The extraction is never run.

#define BOOST_TEST_MODULE MirrorInverseBand
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "mfem.hpp"

#include "SourceTree.hpp"

#include "meq/InverseBand.hpp"
#include "meq/InverseBandFamily.hpp"
#include "meq/InverseBandField.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/Run.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <utility>
#include <cstdlib>
#include <cstring>
#include <type_traits>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <omp.h>
#include <time.h>

#ifndef MEQ_RUN_PATH
#error "MirrorInverseBand makes its meshes with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "inverse-band-scratch";

	/// Newton's constant, each step at most this times the square of the one
	/// before: measured at most 4 on the rotating mirror and 173 on GF1's
	/// coarsest mesh (M-580); a linear iteration at a tenth per step would read
	/// 1e5 by its fourth.
	double const quadraticConstant = 1000.0;

	struct Case
	{
		char const *name;
		char const *config;
		char const *mesh;     // the file's [mesh] File
		char const *prefix;   // the file's [output] Prefix
		char const *size;     // the file's [mesh.generate] PlasmaSize line
	};
	Case const rotating{ "rotating", "examples/mirror-rotating.toml", "mirror-rotating.msh", "mirror-rotating",
	                     "PlasmaSize = 0.02" };
	Case const gf1{ "gf1", "tools/geq-benchmark/cases/gf1/meq.toml", "mirror-gf1.msh", "mirror-gf1",
	                "PlasmaSize = 0.1" };

	void replaceOnce( std::string &text, std::string const &from, std::string const &to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the configuration has no " << from );
		text.replace( at, from.size(), to );
	}

	/// The case at PlasmaSize @a size (empty: the file's own) and degree @a k
	/// (0: the file's), solved.
	std::unique_ptr<meq::Run> solved( Case const &c, std::string const &size = std::string(), int k = 0 )
	{
		std::filesystem::create_directories( scratch );
		std::string text = meq::test::shippedConfig( c.config );
		std::string const stem = std::string( c.name ) + ( size.empty() ? "" : "-" + size )
		                         + ( k > 0 ? "-k" + std::to_string( k ) : "" )
		                         + ( std::getenv( "MEQ_INVERSE_BAND_TABLES" ) ? "-tables" : "" )
		                         + ( std::getenv( "MEQ_INVERSE_BAND_PLANES" ) ? "-planes" : "" );
		replaceOnce( text, "File = \"" + std::string( c.mesh ) + "\"", "File = \"" + stem + ".msh\"" );
		replaceOnce( text, "\nDirectory = \".\"\n", "\nDirectory = \"" + std::string( scratch ) + "\"\n" );
		replaceOnce( text, "\nPrefix = \"" + std::string( c.prefix ) + "\"\n", "\nPrefix = \"" + stem + "\"\n" );
		if ( !size.empty() )
			replaceOnce( text, c.size, "PlasmaSize = " + size );
		// Planar ends in place of the field-fitted polygons: no corners.
		if ( std::getenv( "MEQ_INVERSE_BAND_PLANES" ) )
			replaceOnce( text, "AlignPlasma = true", "AlignPlasma = false" );
		// A study's own tables in place of the shipped ones.
		if ( char const *tables = std::getenv( "MEQ_INVERSE_BAND_TABLES" ) )
		{
			std::string const shipped = meq::test::sourcePath( "tools/geq-benchmark/reference/rotating" );
			for ( std::size_t at = text.find( shipped ); at != std::string::npos; at = text.find( shipped, at ) )
				text.replace( at, shipped.size(), tables );
		}
		if ( k > 0 )
		{
			std::size_t const at = text.find( "PolynomialDegree = " );
			BOOST_TEST_REQUIRE( at != std::string::npos );
			text.replace( at, std::string( "PolynomialDegree = 2" ).size(), "PolynomialDegree = " + std::to_string( k ) );
		}
		std::string const config = std::string( scratch ) + "/" + stem + ".toml";
		std::ofstream( config ) << text;
		if ( !std::filesystem::exists( stem + ".msh" ) )
		{
			int const status = std::system( ( "MKL_NUM_THREADS=1 " + std::string( MEQ_RUN_PATH ) + " --mesh-only "
			                                  + config + " > " + scratch + "/" + stem + "-mesh.log 2>&1" ).c_str() );
			BOOST_TEST_REQUIRE( status == 0, "meq-run did not mesh " << stem );
		}
		meq::RunOptions options;
		// Read where meq-run wrote the mesh: the working directory.
		options.configPath = stem + ".toml";
		options.configText = text;
		options.meshReady = true;
		options.version = "MirrorInverseBand";
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == 0, stem << " did not prepare" );
		auto const start = std::chrono::steady_clock::now();
		BOOST_TEST_REQUIRE( run->solve() == 0, stem << " did not solve" );
		std::printf( "%s: HDG solve %.1f s\n", stem.c_str(),
		             std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count() );
		return run;
	}

	meq::Run::InverseBandResult band( meq::Run &run, std::size_t psiNodes, std::size_t sigmaNodes,
	                                  std::size_t sigmaDomains = 0 )
	{
		meq::Run::InverseBandRequest request;
		request.options.psiNodes = psiNodes;
		request.options.sigmaNodes = sigmaNodes;
		request.options.sigmaDomains = sigmaDomains;
		request.smoothEnds = std::getenv( "MEQ_INVERSE_BAND_SMOOTH_ENDS" ) != nullptr;
		return run.inverseBand( request );
	}

	/// X at fixed ( psi_N, sigma ) points, uniform in each: the counts'
	/// common ground.
	void sampled( meq::Run::InverseBandResult const &b, std::vector<double> &radius, std::vector<double> &z )
	{
		radius.clear();
		z.clear();
		double const lo = b.solution.psiAxis.nodes.front(), hi = b.solution.psiAxis.nodes.back();
		for ( int i = 0; i <= 8; ++i )
			for ( int j = 0; j <= 40; ++j )
			{
				double r = 0.0, zz = 0.0;
				b.solution.at( lo + ( hi - lo )*i/8.0, -1.0 + 2.0*j/40.0, r, zz );
				radius.push_back( r );
				z.push_back( zz );
			}
	}

	double worstApart( std::vector<double> const &r0, std::vector<double> const &z0, std::vector<double> const &r1,
	                   std::vector<double> const &z1 )
	{
		double worst = 0.0;
		for ( std::size_t m = 0; m < r0.size(); ++m )
			worst = std::max( worst, std::hypot( r0[ m ] - r1[ m ], z0[ m ] - z1[ m ] ) );
		return worst;
	}

	/// The same over sampled()'s points with | sigma | <= 0.8, away from the ends.
	double worstApartInside( std::vector<double> const &r0, std::vector<double> const &z0,
	                         std::vector<double> const &r1, std::vector<double> const &z1 )
	{
		double worst = 0.0;
		for ( std::size_t m = 0; m < r0.size(); ++m )
			if ( m%41 >= 4 && m%41 <= 36 )
				worst = std::max( worst, std::hypot( r0[ m ] - r1[ m ], z0[ m ] - z1[ m ] ) );
		return worst;
	}

	void report( char const *what, meq::Run::InverseBandResult const &b )
	{
		meq::InverseBandSolution const &s = b.solution;
		std::size_t const np = s.psiAxis.size(), ns = s.sigmaAxis.size();
		std::printf( "%s: %zu x %zu, warm start %.3f s, Newton %.3f s, extent %.4f m\n", what, np, ns,
		             b.warmSeconds, b.solveSeconds, s.extent );
		std::printf( "  Newton steps (residual, step, damping):" );
		for ( auto const &step : s.steps )
			std::printf( " (%.2e, %.2e, %.2g)", step.residual, step.step, step.damping );
		std::printf( "\n" );
		double dMin = 1e300, dMax = 0.0;
		for ( double d : s.jacobian )
		{
			dMin = std::min( dMin, d*( s.psiAxis.nodes.back() - s.psiAxis.nodes.front() ) );
			dMax = std::max( dMax, d*( s.psiAxis.nodes.back() - s.psiAxis.nodes.front() ) );
		}
		std::printf( "  D (psi_b - psi_a) in [ %.4e, %.4e ]\n", dMin, dMax );
		double gapInterior = 0.0, gapAll = 0.0;
		for ( std::size_t i = 0; i < np; ++i )
			for ( std::size_t j = 0; j < ns; ++j )
			{
				double const g = std::abs( b.normalGap[ i*ns + j ] );
				gapAll = std::max( gapAll, g );
				if ( i > 0 && i + 1 < np && j > 0 && j + 1 < ns )
					gapInterior = std::max( gapInterior, g );
			}
		std::printf( "  distance from psi~'s contours: interior %.3e m, every node %.3e m\n", gapInterior, gapAll );
		// The edges' interface nodes, X_sigma continuous and so off the
		// contour by the sigma interpolant's error (M-690).
		double gapInterface = 0.0;
		for ( std::size_t left : s.sigmaAxis.interfaces )
			for ( std::size_t i : { std::size_t( 0 ), np - 1 } )
				gapInterface = std::max( gapInterface, std::abs( b.normalGap[ i*ns + left + 1 ] ) );
		std::printf( "  the edges' interface nodes: %.3e m from the contour\n", gapInterface );
		std::printf( "  L(psi) from %.6f to %.6f m\n", s.length.front(), s.length.back() );
		if ( !b.startRadius.empty() )
		{
			std::printf( "  the start's worst distance from the answer: " );
			double worst = 0.0;
			std::size_t where = 0;
			for ( std::size_t m = 0; m < b.startRadius.size(); ++m )
			{
				double const d = std::hypot( b.startRadius[ m ] - s.radius[ m ], b.startZ[ m ] - s.z[ m ] );
				if ( d > worst )
				{
					worst = d;
					where = m;
				}
			}
			std::printf( "%.3e m at node ( %zu, %zu ): start ( %.4f, %.4f ), answer ( %.4f, %.4f )\n", worst,
			             where/ns, where%ns, b.startRadius[ where ], b.startZ[ where ], s.radius[ where ], s.z[ where ] );
		}
		// Domain by domain in sigma: each is its own Chebyshev block.
		std::vector<std::size_t> starts{ 0 };
		for ( std::size_t left : s.sigmaAxis.interfaces )
			starts.push_back( left + 1 );
		starts.push_back( ns );
		for ( std::size_t d = 0; d + 1 < starts.size(); ++d )
		{
			std::size_t const width = starts[ d + 1 ] - starts[ d ];
			for ( int which = 0; which < 2; ++which )
			{
				std::vector<double> const &all = which == 0 ? s.radius : s.z;
				std::vector<double> v( np*width );
				for ( std::size_t i = 0; i < np; ++i )
					for ( std::size_t j = 0; j < width; ++j )
						v[ i*width + j ] = all[ i*ns + starts[ d ] + j ];
				std::vector<double> inPsi, inSigma;
				meq::chebyshevDecay( meq::chebyshevCoefficients2D( v, np, width ), np, width, inPsi, inSigma );
				std::printf( "  sigma domain %zu, %s coefficients, max over the other degree, in psi:", d,
				             which == 0 ? "R" : "Z" );
				for ( double c : inPsi )
					std::printf( " %.1e", c );
				std::printf( "\n  ... in sigma:" );
				for ( double c : inSigma )
					std::printf( " %.1e", c );
				std::printf( "\n" );
			}
		}
		// In psi along the ends against the midplane-ish interior line.
		for ( std::size_t j : { std::size_t( 0 ), ns/2, ns - 1 } )
		{
			std::vector<double> line( np );
			for ( std::size_t i = 0; i < np; ++i )
				line[ i ] = s.radius[ i*ns + j ];
			std::vector<double> const c = meq::chebyshevCoefficients( line );
			std::printf( "  R( psi, sigma = %+.3f ) coefficients:", s.sigmaAxis.nodes[ j ] );
			for ( double x : c )
				std::printf( " %.1e", std::abs( x ) );
			std::printf( "\n" );
		}
		// Z along psi at each end, where the polygon's corners would show.
		for ( std::size_t j : { std::size_t( 0 ), ns - 1 } )
		{
			std::vector<double> line( np );
			for ( std::size_t i = 0; i < np; ++i )
				line[ i ] = s.z[ i*ns + j ];
			std::vector<double> const c = meq::chebyshevCoefficients( line );
			std::printf( "  Z( psi, sigma = %+.0f ) coefficients:", s.sigmaAxis.nodes[ j ] );
			for ( double x : c )
				std::printf( " %.1e", std::abs( x ) );
			std::printf( "\n" );
		}
		// The psi tail, the top half of the degrees, line by line in sigma.
		std::printf( "  psi tail of X by sigma node:" );
		for ( std::size_t j = 0; j < ns; j += std::max<std::size_t>( 1, ns/16 ) )
		{
			std::vector<double> lineR( np ), lineZ( np );
			for ( std::size_t i = 0; i < np; ++i )
			{
				lineR[ i ] = s.radius[ i*ns + j ];
				lineZ[ i ] = s.z[ i*ns + j ];
			}
			std::vector<double> const cr = meq::chebyshevCoefficients( lineR );
			std::vector<double> const cz = meq::chebyshevCoefficients( lineZ );
			double tail = 0.0;
			for ( std::size_t k = np/2; k < np; ++k )
				tail = std::max( { tail, std::abs( cr[ k ] ), std::abs( cz[ k ] ) } );
			std::printf( " %+.2f:%.1e", s.sigmaAxis.nodes[ j ], tail );
		}
		std::printf( "\n" );
		// The middle line's curvature along sigma: where the current bends it.
		{
			std::size_t const i = np/2;
			std::vector<double> rs( ns ), zs( ns ), rss( ns ), zss( ns );
			auto differentiate = [ & ]( std::vector<double> const &f, std::vector<double> &df )
			{
				for ( std::size_t j = 0; j < ns; ++j )
				{
					df[ j ] = 0.0;
					for ( std::size_t l = 0; l < ns; ++l )
						df[ j ] += s.sigmaAxis.derivative[ j*ns + l ]*f[ l ];
				}
			};
			std::vector<double> lineR( ns ), lineZ( ns );
			for ( std::size_t j = 0; j < ns; ++j )
			{
				lineR[ j ] = s.radius[ i*ns + j ];
				lineZ[ j ] = s.z[ i*ns + j ];
			}
			differentiate( lineR, rs );
			differentiate( lineZ, zs );
			differentiate( rs, rss );
			differentiate( zs, zss );
			std::printf( "  middle line's curvature (1/m) at ( z, kappa ):" );
			for ( std::size_t j = 0; j < ns; j += std::max<std::size_t>( 1, ns/24 ) )
			{
				double const speed = std::hypot( rs[ j ], zs[ j ] );
				std::printf( " (%.3f, %.2f)", lineZ[ j ], ( rs[ j ]*zss[ j ] - zs[ j ]*rss[ j ] )/( speed*speed*speed ) );
			}
			std::printf( "\n" );
		}
		// The end polygons' vertices inside each end's span of the band.
		for ( int end = 0; end < 2; ++end )
		{
			std::vector<double> const &vr = end == 0 ? b.ends.lowerRadius : b.ends.upperRadius;
			std::size_t const j = end == 0 ? 0 : ns - 1;
			double const lo = std::min( s.radius[ j ], s.radius[ ( np - 1 )*ns + j ] );
			double const hi = std::max( s.radius[ j ], s.radius[ ( np - 1 )*ns + j ] );
			int inside = 0;
			for ( double r : vr )
				inside += ( r > lo && r < hi ) ? 1 : 0;
			std::printf( "  %s end: R in [ %.5f, %.5f ], %d of its %zu polygon vertices inside\n",
			             end == 0 ? "lower" : "upper", lo, hi, inside, vr.size() );
		}
	}
}

/*
 * IE-1'S ACCEPTANCE on examples/mirror-rotating.toml as shipped (k = 2,
 * PlasmaSize 0.02), MEASUREMENTS.md M-580:
 *
 *   - Newton from psi~'s contours: at most three full steps, quadratic (two
 *     in single, where psi~ is float and the derived tolerance its round-off);
 *   - D ( psi_b - psi_a ) > 0 at every node;
 *   - every node within 3e-7 m of psi~'s contour of its level -- HDG's
 *     discretisation error, 1.6e-7 m here, falling at HDG's rate (1.6e-6,
 *     1.6e-7 and 9.4e-9 m at PlasmaSize 0.04, 0.02, 0.01);
 *   - at fixed boundary data, geometric in each count: tenfold or better per
 *     step of the ladder against the finest, down to where the boundary data
 *     stop being smooth -- psi~'s face kinks on the edges, the throat
 *     polygon's corners at the ends.
 *   - the same bits from this state at every thread count (M-614).
 *
 * On the default sigma axis, two domains split at the midplane, from the rays.
 *
 * M-580 measured these on psi_N in [ 0.08, 0.92 ]. The band is now the whole
 * plasma (MIRROR-BAND-PLAN.md MB-0), and from label to label the nodes read
 * 3.9e-7 m from psi~'s contours and the psi ladder's 17 against 33 nodes
 * 9.3e-7 m against its 3e-7 floor: RED until MB-3 serves the whole band at
 * the solve's own error.
 */
BOOST_AUTO_TEST_CASE( theShippedMirrorsBandSolvesWarmFromItsContours )
{
	auto run = solved( rotating );
	meq::Run::InverseBandResult const b = band( *run, 17, 17 );
	report( "rotating 17 x 2 x 17", b );

	std::vector<meq::InverseBandStep> const &steps = b.solution.steps;
	BOOST_TEST( steps.size() <= 3u );
	for ( std::size_t k = 0; k < steps.size(); ++k )
	{
		BOOST_TEST( steps[ k ].damping == 1.0 );
		if ( k > 0 && steps[ k - 1 ].step > 1.0e-10 )
			BOOST_TEST( steps[ k ].step <= quadraticConstant*steps[ k - 1 ].step*steps[ k - 1 ].step );
	}
	double const width = b.solution.psiAxis.nodes.back() - b.solution.psiAxis.nodes.front();
	for ( double d : b.solution.jacobian )
		BOOST_TEST( d*width > 0.0 );
	double gap = 0.0;
	for ( double g : b.normalGap )
		gap = std::max( gap, std::abs( g ) );
	BOOST_TEST( gap <= 3.0e-7, "the band's nodes lie up to " << gap << " m from psi~'s contours: on the whole "
	                            "plasma, label to label, the band is not yet within HDG's error of the solve "
	                            "(MIRROR-BAND-PLAN.md MB-3)" );

	// THE SAME BITS AT EVERY THREAD COUNT (MEASUREMENTS.md M-614): the
	// band from this state at OpenMP 1, 2 and 8 threads, and with the LU's
	// own threads at 1 and 4 (InverseBandOptions::threads), every array
	// it answers with the same bits as the derived count's.
	{
		auto same = []( std::vector<double> const &a, std::vector<double> const &b )
		{
			return a.size() == b.size() && std::memcmp( a.data(), b.data(), a.size()*sizeof( double ) ) == 0;
		};
		int const ambient = omp_get_max_threads();
		for ( int omp : { 1, 2, 8 } )
			for ( std::size_t threads : { 0u, 1u, 4u } )
			{
				omp_set_num_threads( omp );
				meq::Run::InverseBandRequest request;
				request.options.psiNodes = 17;
				request.options.sigmaNodes = 17;
				request.options.threads = threads;
				meq::Run::InverseBandResult const t = run->inverseBand( request );
				omp_set_num_threads( ambient );
				BOOST_TEST_CONTEXT( "OpenMP " << omp << ", the LU on " << threads << " threads (0: derived)" )
				{
					BOOST_TEST( same( t.solution.radius, b.solution.radius ) );
					BOOST_TEST( same( t.solution.z, b.solution.z ) );
					BOOST_TEST( same( t.solution.jacobian, b.solution.jacobian ) );
					BOOST_TEST( same( t.solution.length, b.solution.length ) );
					BOOST_TEST( same( t.fluxGap, b.fluxGap ) );
					BOOST_TEST( same( t.normalGap, b.normalGap ) );
					BOOST_TEST( same( t.solution.lastRowScales, b.solution.lastRowScales ) );
					BOOST_TEST( t.solution.steps.size() == b.solution.steps.size() );
				}
			}
	}

	// sigma a half, psi held at 33; then psi, sigma held at 25 a half.
	auto ladder = [ & ]( std::vector<std::pair<std::size_t, std::size_t>> const &counts, double floor )
	{
		std::vector<double> r0, z0;
		sampled( band( *run, counts.back().first, counts.back().second ), r0, z0 );
		double previous = 0.0;
		for ( std::size_t c = 0; c + 1 < counts.size(); ++c )
		{
			std::vector<double> r, z;
			sampled( band( *run, counts[ c ].first, counts[ c ].second ), r, z );
			double const apart = worstApart( r, z, r0, z0 );
			BOOST_TEST_MESSAGE( counts[ c ].first << " x " << counts[ c ].second << " against "
			                    << counts.back().first << " x " << counts.back().second << ": " << apart << " m" );
			if ( previous > 0.0 && previous > 10.0*floor )
				BOOST_TEST( apart <= previous/10.0 );
			previous = apart;
		}
		BOOST_TEST( previous <= floor, "the band's finest rung is " << previous << " m from the reference "
		                                "against a floor of " << floor << " m: on the whole plasma, label to "
		                                "label, its expansion has not converged there (MIRROR-BAND-PLAN.md MB-3)" );
	};
	ladder( { { 33, 9 }, { 33, 13 }, { 33, 17 }, { 33, 25 } }, 1.0e-7 );
	ladder( { { 9, 25 }, { 13, 25 }, { 17, 25 }, { 33, 25 } }, 3.0e-7 );
}

/*
 * IE-2'S ACCEPTANCE on examples/mirror-rotating.toml as shipped
 * (MEASUREMENTS.md M-581): THE FAMILY THE RUN SERVES IS READ OFF THE BAND.
 *
 *   - the band's counts derived from its coefficient tails, each rung's
 *     Newton full steps, every node within HDG's error of psi~'s contours;
 *   - every line of the family within that error too, at its own nodes;
 *   - a line asked for by R_midplane (its column R_mid, a name it is also
 *     asked by) or by V is the line whose R_mid or V that is
 *     (bandLabelToPsiN()), its psi_N to 1e-12;
 *   - z = 0 at s = 0, the halves summing to L_par, V rising across lines.
 */
BOOST_AUTO_TEST_CASE( theMirrorFamilyIsReadOffTheBand )
{
	auto run = solved( rotating );
	std::string const file = std::string( scratch ) + "/rotating-ie2_surfaces.nc";
	meq::Run::MirrorSurfaces const at = run->mirrorSurfacesAt( { 0.1, 0.3, 0.5, 0.7, 0.9 }, "psi_n", file );
	meq::Run::InverseBandResult const b = run->inverseBand( meq::Run::InverseBandRequest() );
	for ( meq::InverseBandRung const &rung : b.solution.rungs )
		BOOST_TEST_MESSAGE( "rung " << rung.psiNodes << " x 2 x " << rung.sigmaNodes << ": tails " << rung.psiTail
		                    << ", " << rung.sigmaTail << ", " << rung.newtonSteps << " Newton steps" );
	for ( meq::InverseBandStep const &step : b.solution.steps )
		BOOST_TEST( step.damping == 1.0 );
	double gap = 0.0;
	for ( double g : b.normalGap )
		gap = std::max( gap, std::abs( g ) );
	BOOST_TEST( gap <= 3.0e-7 );

	auto column = [ & ]( std::vector<std::pair<std::string, std::vector<double>>> const &columns,
	                     std::string const &name )
	{
		for ( auto const &c : columns )
			if ( c.first == name )
				return c.second;
		BOOST_FAIL( "no column " << name );
		return std::vector<double>();
	};
	std::vector<double> const psiN = column( at.lines, "psi_n" );
	std::vector<double> const fit = column( at.lines, "fit_distance" );
	for ( double d : fit )
		BOOST_TEST( d <= 3.0e-7 );
	std::vector<double> const length = column( at.lines, "L_parallel" );
	std::vector<double> const lower = column( at.lines, "L_parallel_lower" );
	std::vector<double> const upper = column( at.lines, "L_parallel_upper" );
	std::vector<double> const volume = column( at.lines, "V" );
	std::vector<double> const z = column( at.nodes, "Z" );
	std::size_t const nodes = at.s.size();
	for ( std::size_t k = 0; k < psiN.size(); ++k )
	{
		BOOST_TEST( std::abs( lower[ k ] + upper[ k ] - length[ k ] ) <= 1.0e-14*length[ k ] );
		BOOST_TEST( std::abs( z[ k*nodes + ( nodes - 1 )/2 ] ) <= 1.0e-12 );
		if ( k > 0 )
			BOOST_TEST( volume[ k ] > volume[ k - 1 ] );
	}
	// Each label against the column its values are: R_midplane's is R_mid,
	// a name it is also asked by.
	for ( auto const &[ label, name ] : { std::pair<std::string, std::string>{ "R_midplane", "R_mid" },
	                                     { "R_mid", "R_mid" }, { "V", "V" } } )
	{
		meq::Run::MirrorSurfaces const back = run->mirrorSurfacesAt( column( at.lines, name ), label, file );
		std::vector<double> const again = column( back.lines, "psi_n" );
		for ( std::size_t k = 0; k < psiN.size(); ++k )
			BOOST_TEST( std::abs( again[ k ] - psiN[ k ] ) <= 1.0e-12, label << " at line " << k );
	}
}

namespace
{
	/// GF1 as gf1.py configures it, solved once for the cases below.
	meq::Run &gf1Run()
	{
		static std::unique_ptr<meq::Run> run = solved( gf1 );
		return *run;
	}
}

/*
 * GF1 ON THE DEFAULT SIGMA AXIS, TWO DOMAINS SPLIT AT THE MIDPLANE
 * (MEASUREMENTS.md M-580): its midplane current bends every line within a few
 * centimetres of z = 0, and the split puts Chebyshev's clustering there (one
 * domain does not resolve it). Newton in four quadratic steps from the rays,
 * D ( psi_b - psi_a ) > 0, and every node within HDG's own error of psi~'s
 * contours: 1.2e-3 m on this mesh, the case's coarsest (5.2e-5 and 3.1e-6 m
 * at PlasmaSize 0.05 and 0.025).
 */
BOOST_AUTO_TEST_CASE( gf1sBandSolvesOnTheDefaultSigmaAxis )
{
	meq::Run::InverseBandResult const b = band( gf1Run(), 17, 33 );
	report( "gf1 17 x 2 x 33", b );
	std::vector<meq::InverseBandStep> const &steps = b.solution.steps;
	BOOST_TEST( steps.size() <= 4u );
	for ( std::size_t k = 0; k < steps.size(); ++k )
	{
		BOOST_TEST( steps[ k ].damping == 1.0 );
		if ( k > 0 && steps[ k - 1 ].step > 1.0e-10 )
			BOOST_TEST( steps[ k ].step <= quadraticConstant*steps[ k - 1 ].step*steps[ k - 1 ].step );
	}
	double const width = b.solution.psiAxis.nodes.back() - b.solution.psiAxis.nodes.front();
	for ( double d : b.solution.jacobian )
		BOOST_TEST( d*width > 0.0 );
	double gap = 0.0;
	for ( double g : b.normalGap )
		gap = std::max( gap, std::abs( g ) );
	BOOST_TEST( gap <= 1.5e-3 );
}

/*
 * A FIRST RUNG THAT CANNOT HOLD THE ANSWER IS REFINED (MEASUREMENTS.md M-581),
 * posed so that it fails by construction: GF1 at alpha = 102/1024 on ONE
 * sigma domain, the ladder started at five nodes a direction, a quartic in
 * sigma over the whole line that cannot follow the midplane current's bend
 * (gf1sBandSolvesOnTheDefaultSigmaAxis's reason for the split). Each
 * failed rung is recorded (infinite tails) and the next refines both
 * directions, n -> 2 n - 1, from the rays, until one solves: 65 a
 * direction. On two domains every start from three solves its first rung,
 * the edge's two sigma polynomials meeting C^1 (M-690), so the split cannot
 * pose the failure.
 */
BOOST_AUTO_TEST_CASE( gf1sBandSolvesWhereItsFirstRungCannot )
{
	meq::Run::InverseBandRequest request;
	request.bandEdge = 102.0/1024.0;
	request.options.startNodes = 5;
	request.options.sigmaDomains = 1;
	meq::Run::InverseBandResult const b = gf1Run().inverseBand( request );
	for ( meq::InverseBandRung const &rung : b.solution.rungs )
		BOOST_TEST_MESSAGE( "rung " << rung.psiNodes << " x " << rung.sigmaNodes << ": tails " << rung.psiTail
		                    << ", " << rung.sigmaTail << ", gap " << rung.gap << ", " << rung.newtonSteps << " steps" );
	BOOST_TEST_REQUIRE( b.solution.rungs.size() >= 2u );
	std::vector<meq::InverseBandRung> const &rungs = b.solution.rungs;
	BOOST_TEST( std::isinf( rungs[ 0 ].psiTail ) );
	BOOST_TEST( rungs[ 0 ].psiNodes == 5u );
	BOOST_TEST( rungs[ 0 ].sigmaNodes == 5u );
	for ( std::size_t k = 0; k + 1 < rungs.size() && std::isinf( rungs[ k ].psiTail ); ++k )
	{
		BOOST_TEST( rungs[ k + 1 ].psiNodes == 2*rungs[ k ].psiNodes - 1 );
		BOOST_TEST( rungs[ k + 1 ].sigmaNodes == 2*rungs[ k ].sigmaNodes - 1 );
	}
	BOOST_TEST( std::isfinite( rungs.back().psiTail ) );
	BOOST_TEST( std::isfinite( rungs.back().gap ) );
}

extern "C"
{
	void dgetrf_( int *, int *, double *, int *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
	void dgetrs_( char *, int *, int *, double *, int *, int *, double *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
}

namespace
{
	/// LAPACK's own dgetrf on the MKL threads in force (ctest's one): the
	/// blocked LU's control.
	class PlainDgetrf : public meq::BandDenseSolver
	{
		public:
			void factor( std::size_t size, meq::BandMatrix &&matrix ) override
			{
				stored = std::move( matrix );
				n = static_cast<int>( size );
				pivots.assign( size, 0 );
				int info = 0;
				dgetrf_( &n, &n, stored.data(), &n, pivots.data(), &info );
			}
			void solve( double *rhs ) const override { trs( 'T', rhs ); }
			void solveTransposed( double *rhs ) const override { trs( 'N', rhs ); }

		private:
			void trs( char how, double *rhs ) const
			{
				int one = 1, info = 0, size = n;
				dgetrs_( &how, &size, &one, const_cast<double *>( stored.data() ), &size,
				         const_cast<int *>( pivots.data() ), rhs, &size, &info );
			}
			meq::BandMatrix stored;
			std::vector<int> pivots;
			int n = 0;
	};
}

/*
 * STUDY (THREADING, M-609): the band from one state at OpenMP 1, 2 and 8,
 * with the LU on the derived threads and on one, against OpenMP 8's.
 */
BOOST_AUTO_TEST_CASE( printBandAgainstThreads, *boost::unit_test::disabled() )
{
	auto diff = []( std::vector<double> const &a, std::vector<double> const &b )
	{
		double worst = 0.0, scale = 0.0;
		for ( std::size_t m = 0; m < a.size(); ++m )
		{
			worst = std::max( worst, std::abs( a[ m ] - b[ m ] ) );
			scale = std::max( scale, std::abs( b[ m ] ) );
		}
		return scale > 0.0 ? worst/scale : worst;
	};
	int const ambient = omp_get_max_threads();
	auto study = [ & ]( meq::Run &run, char const *name, std::size_t np, std::size_t ns )
	{
		for ( int luOne = 0; luOne < 3; ++luOne )
		{
			auto take = [ & ]( int threads )
			{
				omp_set_num_threads( threads );
				meq::Run::InverseBandRequest request;
				request.options.psiNodes = np;
				request.options.sigmaNodes = ns;
				if ( luOne == 1 )
					request.options.denseSolver = []( std::size_t ) { return meq::lapackDenseSolver( 1 ); };
				if ( luOne == 2 )
					request.options.denseSolver = []( std::size_t ) { return std::make_unique<PlainDgetrf>(); };
				meq::Run::InverseBandResult b = run.inverseBand( request );
				omp_set_num_threads( ambient );
				return b;
			};
			meq::Run::InverseBandResult const reference = take( 8 );
			for ( int threads : { 1, 2, 8 } )
			{
				meq::Run::InverseBandResult const b = take( threads );
				std::printf( "%s %zu x %zu, LU %s, OMP %d: start R %.2e Z %.2e; R %.2e Z %.2e D %.2e L %.2e; "
				             "steps %zu (ref %zu)\n",
				             name, np, ns, luOne == 0 ? "derived" : luOne == 1 ? "1 thread" : "plain dgetrf", threads,
				             diff( b.startRadius, reference.startRadius ), diff( b.startZ, reference.startZ ),
				             diff( b.solution.radius, reference.solution.radius ),
				             diff( b.solution.z, reference.solution.z ),
				             diff( b.solution.jacobian, reference.solution.jacobian ),
				             diff( b.solution.length, reference.solution.length ), b.solution.steps.size(),
				             reference.solution.steps.size() );
			}
		}
	};
	auto run = solved( rotating );
	{
		// The blocked LU against plain dgetrf, one thread each, from one start.
		auto take = [ & ]( bool plain )
		{
			meq::Run::InverseBandRequest request;
			request.options.psiNodes = 33;
			request.options.sigmaNodes = 25;
			if ( plain )
				request.options.denseSolver = []( std::size_t ) { return std::make_unique<PlainDgetrf>(); };
			else
				request.options.denseSolver = []( std::size_t ) { return meq::lapackDenseSolver( 1 ); };
			return run->inverseBand( request );
		};
		meq::Run::InverseBandResult const blocked = take( false ), plain = take( true );
		std::printf( "rotating 33 x 25, blocked against plain dgetrf: R %.2e Z %.2e D %.2e L %.2e\n",
		             diff( blocked.solution.radius, plain.solution.radius ), diff( blocked.solution.z, plain.solution.z ),
		             diff( blocked.solution.jacobian, plain.solution.jacobian ),
		             diff( blocked.solution.length, plain.solution.length ) );
	}
	study( *run, "rotating", 17, 17 );
	study( *run, "rotating", 33, 25 );
	study( gf1Run(), "gf1", 17, 33 );
}

/*
 * STUDY: the shipped rotating mirror's psi*, B and band, written per build at
 * fixed places, so that single can be compared with double by place: psi and
 * B on a lattice over the box (Run::sampleAt()), the band's nodes at fixed
 * counts, and the family's nodes' R and dR/dV at fixed labels.
 */
BOOST_AUTO_TEST_CASE( printBandForBuildComparison, *boost::unit_test::disabled() )
{
	char const *const build = std::is_same_v<mfem::real_t, float> ? "single" : "double";
	auto run = solved( rotating );
	std::vector<double> radius, z;
	for ( int i = 0; i <= 20; ++i )
		for ( int j = 0; j <= 52; ++j )
		{
			radius.push_back( 0.12 + 0.21*i/20.0 );
			z.push_back( -1.4 + 2.8*j/52.0 );
		}
	meq::Run::Samples const found = run->sampleAt( radius, z );
	{
		std::ofstream out( std::string( "rotating-lattice-" ) + build + ".txt" );
		out.precision( 17 );
		for ( std::size_t m = 0; m < radius.size(); ++m )
			out << radius[ m ] << " " << z[ m ] << " " << found.psi[ m ] << " " << found.bR[ m ] << " " << found.bZ[ m ]
			    << "\n";
	}
	meq::Run::InverseBandRequest request;
	request.options.psiNodes = 33;
	request.options.sigmaNodes = 33;
	meq::Run::InverseBandResult const b = run->inverseBand( request );
	{
		std::ofstream out( std::string( "rotating-band-" ) + build + ".txt" );
		out.precision( 17 );
		for ( std::size_t m = 0; m < b.solution.radius.size(); ++m )
			out << b.solution.radius[ m ] << " " << b.solution.z[ m ] << "\n";
	}
	meq::Run::MirrorSurfaces const f = run->mirrorSurfacesAt( { 0.2, 0.5, 0.8 }, "psi_n",
		std::string( scratch ) + "/rotating-compare-" + build + "_surfaces.nc" );
	{
		std::ofstream out( std::string( "rotating-family-" ) + build + ".txt" );
		out.precision( 17 );
		for ( auto const &column : f.nodes )
			if ( column.first == "R" || column.first == "Z" || column.first == "dR_dV" || column.first == "B" )
			{
				out << column.first;
				for ( double v : column.second )
					out << " " << v;
				out << "\n";
			}
		for ( auto const &column : f.lines )
		{
			out << column.first;
			for ( double v : column.second )
				out << " " << v;
			out << "\n";
		}
	}
	std::printf( "  wrote rotating-{lattice,band,family}-%s.txt\n", build );
}

BOOST_AUTO_TEST_CASE( printRotatingMirror, *boost::unit_test::disabled() )
{
	auto run = solved( rotating );
	report( "rotating 17 x 33", band( *run, 17, 33, 1 ) );

	// Spectral convergence in the counts at fixed boundary data.
	std::vector<std::pair<std::size_t, std::size_t>> const counts{ { 9, 17 }, { 13, 25 }, { 17, 33 }, { 25, 49 },
	                                                                 { 33, 65 } };
	std::vector<std::vector<double>> radii, heights;
	for ( auto const &c : counts )
	{
		meq::Run::InverseBandResult const b = band( *run, c.first, c.second, 1 );
		std::printf( "rotating %zu x %zu: Newton %.2f s, %zu steps\n", c.first, c.second, b.solveSeconds,
		             b.solution.steps.size() );
		std::vector<double> r, z;
		sampled( b, r, z );
		radii.push_back( r );
		heights.push_back( z );
	}
	for ( std::size_t c = 0; c + 1 < counts.size(); ++c )
		std::printf( "  %zu x %zu against %zu x %zu: %.3e m\n", counts[ c ].first, counts[ c ].second,
		             counts.back().first, counts.back().second,
		             worstApart( radii[ c ], heights[ c ], radii.back(), heights.back() ) );
	// Each count alone, the other held at the finest.
	for ( std::size_t np : { 9u, 13u, 17u, 25u } )
	{
		std::vector<double> r, z;
		sampled( band( *run, np, 65, 1 ), r, z );
		std::printf( "  psi %zu x 65 against 33 x 65: %.3e m\n", np, worstApart( r, z, radii.back(), heights.back() ) );
	}
	for ( std::size_t ns : { 17u, 25u, 33u, 49u } )
	{
		std::vector<double> r, z;
		sampled( band( *run, 33, ns, 1 ), r, z );
		std::printf( "  33 x sigma %zu against 33 x 65: %.3e m\n", ns, worstApart( r, z, radii.back(), heights.back() ) );
	}
}

namespace
{
	/// The psi count alone, sigma held at 65, against 33 x 65.
	void psiCounts( meq::Run &run, char const *what )
	{
		std::vector<double> r0, z0;
		meq::Run::InverseBandResult const finest = band( run, 33, 65, 1 );
		report( ( std::string( what ) + " 33 x 65" ).c_str(), finest );
		sampled( finest, r0, z0 );
		auto against = [ & ]( std::size_t np, std::size_t ns )
		{
			try
			{
				std::vector<double> r, z;
				meq::Run::InverseBandResult const b = band( run, np, ns, 1 );
				sampled( b, r, z );
				std::printf( "  %s %zu x %zu against 33 x 65: %.3e m, | sigma | <= 0.8 %.3e m, %zu steps\n", what,
				             np, ns, worstApart( r, z, r0, z0 ), worstApartInside( r, z, r0, z0 ),
				             b.solution.steps.size() );
			}
			catch ( std::exception const &e )
			{
				std::printf( "  %s %zu x %zu: %s\n", what, np, ns, e.what() );
			}
		};
		for ( std::size_t np : { 9u, 13u, 17u, 21u, 25u } )
			against( np, 65 );
		for ( std::size_t ns : { 17u, 25u, 33u, 49u } )
			against( 33, ns );
	}
}

BOOST_AUTO_TEST_CASE( printRotatingMirrorUnderRefinement, *boost::unit_test::disabled() )
{
	for ( char const *size : { "0.04", "0.02", "0.01" } )
	{
		auto run = solved( rotating, size );
		psiCounts( *run, ( std::string( "rotating PlasmaSize " ) + size ).c_str() );
	}
	auto run = solved( rotating, "", 3 );
	psiCounts( *run, "rotating k = 3" );
}

BOOST_AUTO_TEST_CASE( printGf1, *boost::unit_test::disabled() )
{
	for ( char const *size : { "0.1", "0.05", "0.025" } )
	{
		auto run = solved( gf1, size );
		psiCounts( *run, ( std::string( "gf1 PlasmaSize " ) + size ).c_str() );
	}
}

/// GF1 under HDG refinement, sigma split at the midplane.
BOOST_AUTO_TEST_CASE( printGf1DomainsUnderRefinement, *boost::unit_test::disabled() )
{
	for ( char const *size : { "0.1", "0.05", "0.025" } )
	{
		auto run = solved( gf1, size );
		report( ( std::string( "gf1 PlasmaSize " ) + size + " 17 x 2 x 33" ).c_str(), band( *run, 17, 33, 2 ) );
		report( ( std::string( "gf1 PlasmaSize " ) + size + " 25 x 2 x 49" ).c_str(), band( *run, 25, 49, 2 ) );
	}
}

/// The psi tail against the source's table spacing: run with
/// MEQ_INVERSE_BAND_TABLES naming a directory of the rotating case's tables.
BOOST_AUTO_TEST_CASE( printTableSpacing, *boost::unit_test::disabled() )
{
	auto run = solved( rotating );
	psiCounts( *run, "rotating, the study's tables" );
}

/// The shipped mirror's counts, the ends apart from the interior.
BOOST_AUTO_TEST_CASE( printRotatingCounts, *boost::unit_test::disabled() )
{
	auto run = solved( rotating );
	psiCounts( *run, "rotating" );
}

/// GF1 on its coarsest mesh: a count that fails from the rays, started
/// instead from the finest count's answer at its own nodes.
BOOST_AUTO_TEST_CASE( printGf1CoarseStart, *boost::unit_test::disabled() )
{
	auto run = solved( gf1 );
	meq::Run::InverseBandResult const finest = band( *run, 33, 65, 1 );
	for ( std::size_t ns : { 17u, 25u } )
	{
		meq::Run::InverseBandRequest request;
		request.options.psiNodes = 33;
		request.options.sigmaNodes = ns;
		meq::BandAxis const psiAxis = meq::chebyshevAxis( 33, finest.solution.psiAxis.nodes.front(),
		                                                  finest.solution.psiAxis.nodes.back() );
		meq::BandAxis const sigmaAxis = meq::chebyshevAxis( ns, -1.0, 1.0 );
		for ( std::size_t i = 0; i < 33; ++i )
			for ( std::size_t j = 0; j < ns; ++j )
			{
				double r = 0.0, z = 0.0;
				finest.solution.at( psiAxis.nodes[ i ], sigmaAxis.nodes[ j ], r, z );
				request.startRadius.push_back( r );
				request.startZ.push_back( z );
			}
		try
		{
			report( ( "gf1 33 x " + std::to_string( ns ) + " from 33 x 65" ).c_str(), run->inverseBand( request ) );
		}
		catch ( std::exception const &e )
		{
			std::printf( "gf1 33 x %zu from 33 x 65: %s\n", ns, e.what() );
		}
	}
}

/// GF1 in sigma beyond 65: whether its gap to psi~'s contours is the band's
/// own resolution at the midplane.
BOOST_AUTO_TEST_CASE( printGf1Sigma, *boost::unit_test::disabled() )
{
	auto run = solved( gf1, "0.05" );
	std::vector<double> r0, z0;
	meq::Run::InverseBandResult const finest = band( *run, 17, 193, 1 );
	report( "gf1 0.05 17 x 193", finest );
	sampled( finest, r0, z0 );
	for ( std::size_t ns : { 65u, 97u, 129u } )
	{
		try
		{
			meq::Run::InverseBandResult const b = band( *run, 17, ns, 1 );
			std::vector<double> r, z;
			sampled( b, r, z );
			double gap = 0.0;
			for ( double g : b.normalGap )
				gap = std::max( gap, std::abs( g ) );
			std::printf( "  gf1 0.05 17 x %zu against 17 x 193: %.3e m; gap to psi~ %.3e m; Newton %.1f s, %zu steps\n",
			             ns, worstApart( r, z, r0, z0 ), gap, b.solveSeconds, b.solution.steps.size() );
		}
		catch ( std::exception const &e )
		{
			std::printf( "  gf1 0.05 17 x %zu: %s\n", ns, e.what() );
		}
	}
}

/// GF1 with sigma split at the midplane into two Chebyshev domains.
BOOST_AUTO_TEST_CASE( printGf1Domains, *boost::unit_test::disabled() )
{
	auto run = solved( gf1, "0.05" );
	std::vector<double> r0, z0;
	meq::Run::InverseBandResult const finest = band( *run, 17, 97, 2 );
	report( "gf1 0.05 17 x 2 x 97", finest );
	sampled( finest, r0, z0 );
	for ( std::size_t ns : { 17u, 25u, 33u, 49u, 65u } )
	{
		try
		{
			meq::Run::InverseBandResult const b = band( *run, 17, ns, 2 );
			std::vector<double> r, z;
			sampled( b, r, z );
			double gap = 0.0;
			for ( double g : b.normalGap )
				gap = std::max( gap, std::abs( g ) );
			std::printf( "  gf1 0.05 17 x 2 x %zu against 17 x 2 x 97: %.3e m; gap to psi~ %.3e m; Newton %.2f s, "
			             "%zu steps\n", ns, worstApart( r, z, r0, z0 ), gap, b.solveSeconds, b.solution.steps.size() );
		}
		catch ( std::exception const &e )
		{
			std::printf( "  gf1 0.05 17 x 2 x %zu: %s\n", ns, e.what() );
		}
	}
	// And the rotating mirror, which CGL already resolves, on two domains.
	auto rot = solved( rotating );
	std::vector<double> rr0, rz0;
	sampled( band( *rot, 17, 65, 1 ), rr0, rz0 );
	for ( std::size_t ns : { 9u, 13u, 17u, 25u, 33u } )
	{
		meq::Run::InverseBandResult const b = band( *rot, 17, ns, 2 );
		std::vector<double> r, z;
		sampled( b, r, z );
		double gap = 0.0;
		for ( double g : b.normalGap )
			gap = std::max( gap, std::abs( g ) );
		std::printf( "  rotating 17 x 2 x %zu against 17 x 65: %.3e m; gap to psi~ %.3e m; Newton %.2f s\n", ns,
		             worstApart( r, z, rr0, rz0 ), gap, b.solveSeconds );
	}
}

namespace
{
	/// The band's family against the traced extraction, slot by slot, at the
	/// extraction's own lines and nodes, on one solved state; and each one's
	/// cost (IE-2's cross-check, run once, never a ladder).
	void crossCheck( meq::Run &run, char const *what )
	{
		auto const extractStart = std::chrono::steady_clock::now();
		meq::MirrorGeometry const traced = run.extractedMirrorGeometry();
		double const extractSeconds
			= std::chrono::duration<double>( std::chrono::steady_clock::now() - extractStart ).count();

		auto const bandStart = std::chrono::steady_clock::now();
		meq::Run::InverseBandResult const b = run.inverseBand( meq::Run::InverseBandRequest() );
		meq::BandFamilyOptions options;
		for ( meq::MirrorFieldLine const &line : traced.lines )
			options.labels.push_back( line.normalisedFlux );
		options.nodes = traced.s.size();
		options.statusTolerance = traced.statusThreshold;
		meq::MirrorGeometry const family = meq::inverseBandFamily( b.solution, b.psiInner, b.psiBoundary, b.bandEdge,
		                                                          traced.axialEdge, b.innerVolumeOffset, b.ends,
		                                                          options );
		double const bandSeconds
			= std::chrono::duration<double>( std::chrono::steady_clock::now() - bandStart ).count();

		std::printf( "%s: extraction %.2f s (%zu lines, %zu nodes, modes", what, extractSeconds, traced.lines.size(),
		             traced.s.size() );
		for ( meq::MirrorFieldLine const &line : traced.lines )
			std::printf( " %zu", line.modes );
		std::printf( "); band %.2f s (warm %.2f, Newton %.2f) at", bandSeconds, b.warmSeconds, b.solveSeconds );
		for ( meq::InverseBandRung const &rung : b.solution.rungs )
			std::printf( " %zu x 2 x %zu (tails %.1e, %.1e, %zu steps)", rung.psiNodes, rung.sigmaNodes, rung.psiTail,
			             rung.sigmaTail, rung.newtonSteps );
		std::printf( "\n  inner volume offset: traced %.10e, band %.10e\n", traced.innerVolumeOffset,
		             b.innerVolumeOffset );

		// Per column, the worst relative difference over the lines, and the
		// extraction's own provenance beside it.
		for ( meq::MirrorLineColumn const &column : meq::mirrorLineColumns() )
		{
			double worst = 0.0, scale = 0.0;
			for ( std::size_t k = 0; k < traced.lines.size(); ++k )
			{
				worst = std::max( worst, std::abs( column.of( family.lines[ k ] ) - column.of( traced.lines[ k ] ) ) );
				scale = std::max( scale, std::abs( column.of( traced.lines[ k ] ) ) );
			}
			std::printf( "  %-22s worst %.3e (relative %.3e)\n", column.name, worst, scale > 0.0 ? worst/scale : 0.0 );
		}
		for ( meq::MirrorNodeColumn const &column : meq::mirrorNodeColumns() )
		{
			double worst = 0.0, scale = 0.0;
			for ( std::size_t k = 0; k < traced.lines.size(); ++k )
				for ( std::size_t j = 0; j < traced.s.size(); ++j )
				{
					double const t = ( traced.lines[ k ].*column.member )[ j ];
					worst = std::max( worst, std::abs( ( family.lines[ k ].*column.member )[ j ] - t ) );
					scale = std::max( scale, std::abs( t ) );
				}
			std::printf( "  node %-17s worst %.3e (relative %.3e)\n", column.name, worst, worst/scale );
		}
		double fit = 0.0, residual = 0.0;
		for ( meq::MirrorFieldLine const &line : traced.lines )
		{
			fit = std::max( fit, line.fitDistance );
			residual = std::max( residual, line.fieldFitResidual/line.bMidplane );
		}
		std::printf( "  the extraction's own: fit distance %.3e m, B fit residual %.3e of B_mid\n", fit, residual );
	}
}

BOOST_AUTO_TEST_CASE( printCrossCheck, *boost::unit_test::disabled() )
{
	auto rot = solved( rotating );
	crossCheck( *rot, "rotating" );
	auto g = solved( gf1 );
	crossCheck( *g, "gf1" );
}

/// The family as the run serves it, timed: fluxSurfaces() on each mesh, the
/// band's counts derived (IE-2's cost; the extraction is not run).
BOOST_AUTO_TEST_CASE( printBandCost, *boost::unit_test::disabled() )
{
	for ( auto const &which : { std::pair<Case const *, std::vector<char const *>>{ &gf1, { "0.1", "0.05", "0.025" } },
	                            std::pair<Case const *, std::vector<char const *>>{ &rotating,
	                                                                                 { "0.04", "0.02", "0.01" } } } )
		for ( char const *size : which.second )
		{
			auto run = solved( *which.first, size );
			std::string const file = std::string( scratch ) + "/" + which.first->name + "-" + size + "-cost_surfaces.nc";
			auto const start = std::chrono::steady_clock::now();
			run->fluxSurfaces( file );
			double const seconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			meq::Run::InverseBandResult const b = run->inverseBand( meq::Run::InverseBandRequest() );
			double gap = 0.0;
			for ( double g : b.normalGap )
				gap = std::max( gap, std::abs( g ) );
			std::printf( "%s %s: the family %.2f s; band", which.first->name, size, seconds );
			for ( meq::InverseBandRung const &rung : b.solution.rungs )
				std::printf( " %zu x 2 x %zu (tails %.1e, %.1e, gap %.1e, %zu steps)", rung.psiNodes, rung.sigmaNodes,
				             rung.psiTail, rung.sigmaTail, rung.gap, rung.newtonSteps );
			std::printf( "; gap %.3e m\n", gap );
		}
}

namespace
{
	void printTimings( char const *what, double wall, meq::Run::InverseBandResult const &b )
	{
		meq::InverseBandTimings const &t = b.solution.timings;
		std::printf( "  %s: wall %.3f s = set-up %.3f + warm %.3f + residual %.3f + flux %.3f + source %.3f + "
		             "assembly %.3f + equilibration %.3f + LU %.3f + triangular %.3f + folds %.3f + rest %.3f; "
		             "%zu LUs, last %zu unknowns\n", what, wall, b.setupSeconds, t.warmStart, t.residual, t.flux,
		             t.source, t.assembly, t.equilibration, t.factor, t.triangular, t.folds,
		             wall - b.setupSeconds - t.total(), t.factorisations, t.unknowns );
		auto cores = []( double seconds, double cpu ) { return seconds > 0.0 ? cpu/seconds : 0.0; };
		std::printf( "  %s: cores warm %.2f, residual %.2f, flux %.2f, source %.2f, assembly %.2f, equilibration "
		             "%.2f, LU %.2f, triangular %.2f, folds %.2f\n", what, cores( t.warmStart, t.warmStartCpu ),
		             cores( t.residual, t.residualCpu ), cores( t.flux, t.fluxCpu ), cores( t.source, t.sourceCpu ),
		             cores( t.assembly, t.assemblyCpu ), cores( t.equilibration, t.equilibrationCpu ),
		             cores( t.factor, t.factorCpu ), cores( t.triangular, t.triangularCpu ),
		             cores( t.folds, t.foldsCpu ) );
	}
}

namespace
{
	double processCpu()
	{
		timespec t{};
		clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &t );
		return static_cast<double>( t.tv_sec ) + 1.0e-9*static_cast<double>( t.tv_nsec );
	}

	/// A dense solver's factorisations timed, wall and process CPU.
	class TimedSolver : public meq::BandDenseSolver
	{
		public:
			TimedSolver( std::unique_ptr<meq::BandDenseSolver> inner, double &wall, double &cpu )
				: inner( std::move( inner ) ), wall( wall ), cpu( cpu ) {}
			void factor( std::size_t size, meq::BandMatrix &&matrix ) override
			{
				auto const start = std::chrono::steady_clock::now();
				double const c = processCpu();
				inner->factor( size, std::move( matrix ) );
				cpu += processCpu() - c;
				wall += std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			}
			void solve( double *rhs ) const override { inner->solve( rhs ); }
			void solveTransposed( double *rhs ) const override { inner->solveTransposed( rhs ); }
			meq::BandMatrix release() override { return inner->release(); }

		private:
			std::unique_ptr<meq::BandDenseSolver> inner;
			double &wall;
			double &cpu;
	};
}

/// The LU's cost: the blocked LU on the derived threads against plain dgetrf
/// on the MKL threads in force (run with MKL_NUM_THREADS = OMP_NUM_THREADS for
/// main's LU), one solve each, by default at 33 x 2 x 65 on GF1 at PlasmaSize
/// 0.05 (MEQ_BAND_LU_CASE).
BOOST_AUTO_TEST_CASE( printBandLuCost, *boost::unit_test::disabled() )
{
	// MEQ_BAND_LU_CASE = "size,psi,sigma" (default "0.05,33,65").
	std::string size = "0.05";
	std::size_t psiNodes = 33, sigmaNodes = 65;
	if ( char const *given = std::getenv( "MEQ_BAND_LU_CASE" ) )
	{
		std::string const text( given );
		std::size_t const a = text.find( ',' ), b = text.find( ',', a + 1 );
		size = text.substr( 0, a );
		psiNodes = std::stoul( text.substr( a + 1, b - a - 1 ) );
		sigmaNodes = std::stoul( text.substr( b + 1 ) );
	}
	auto run = solved( gf1, size == "0.1" ? std::string() : size );
	for ( int take = 0; take < 2; ++take )
		for ( int plain = 0; plain < 2; ++plain )
		{
			double wall = 0.0, cpu = 0.0;
			meq::Run::InverseBandRequest request;
			request.options.psiNodes = psiNodes;
			request.options.sigmaNodes = sigmaNodes;
			request.options.sigmaDomains = 2;
			request.options.denseSolver = [ &, plain ]( std::size_t threads ) -> std::unique_ptr<meq::BandDenseSolver>
			{
				std::unique_ptr<meq::BandDenseSolver> inner;
				if ( plain )
					inner = std::make_unique<PlainDgetrf>();
				else
					inner = meq::lapackDenseSolver( threads );
				return std::make_unique<TimedSolver>( std::move( inner ), wall, cpu );
			};
			auto const start = std::chrono::steady_clock::now();
			double const c0 = processCpu();
			meq::Run::InverseBandResult const b = run->inverseBand( request );
			double const solveWall = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			double const solveCpu = processCpu() - c0;
			std::printf( "take %d, %s: %zu LUs, %.3f s at %.2f cores; the solve %.3f s at %.2f cores\n", take,
			             plain ? "plain dgetrf" : "blocked", b.solution.timings.factorisations, wall, cpu/wall,
			             solveWall, solveCpu/solveWall );
			printTimings( plain ? "plain" : "blocked", solveWall, b );
		}
}

/// Where one band solve's time goes: the ladder at the derived counts, then
/// one solve at the counts it settled on, on GF1 and on a larger box
/// (MEQ_INVERSE_BAND_PROFILE = "gf1:0.05,rotating:0.01" picks the cases).
BOOST_AUTO_TEST_CASE( printBandProfile, *boost::unit_test::disabled() )
{
	std::string const cases = std::getenv( "MEQ_INVERSE_BAND_PROFILE" ) ? std::getenv( "MEQ_INVERSE_BAND_PROFILE" )
	                                                                    : "gf1:,gf1:0.05";
	std::size_t from = 0;
	while ( from < cases.size() )
	{
		std::size_t const comma = std::min( cases.find( ',', from ), cases.size() );
		std::string const item = cases.substr( from, comma - from );
		from = comma + 1;
		std::size_t const colon = item.find( ':' );
		Case const &c = item.substr( 0, colon ) == "gf1" ? gf1 : rotating;
		auto run = solved( c, item.substr( colon + 1 ) );
		// The LU's threads, each in turn (MEQ_INVERSE_BAND_THREADS = "1,4";
		// unset: derived).
		std::vector<std::size_t> threadCounts{ 0 };
		if ( char const *list = std::getenv( "MEQ_INVERSE_BAND_THREADS" ) )
		{
			threadCounts.clear();
			for ( char const *at = list; *at; )
			{
				char *end = nullptr;
				threadCounts.push_back( static_cast<std::size_t>( std::strtoul( at, &end, 10 ) ) );
				at = *end == ',' ? end + 1 : end;
			}
		}
		std::vector<double> firstR, firstZ;
		for ( std::size_t threads : threadCounts )
		{
			meq::Run::InverseBandRequest request;
			request.options.threads = threads;
			std::printf( "%s, the LU on %zu threads (0: derived)\n", item.c_str(), threads );
			auto start = std::chrono::steady_clock::now();
			meq::Run::InverseBandResult const ladder = run->inverseBand( request );
			double wall = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			std::printf( "%s: ladder", item.c_str() );
			for ( meq::InverseBandRung const &rung : ladder.solution.rungs )
				std::printf( " %zu x 2 x %zu (%zu steps)", rung.psiNodes, rung.sigmaNodes, rung.newtonSteps );
			std::printf( "\n" );
			printTimings( "the ladder", wall, ladder );
			std::size_t const np = ladder.solution.rungs.back().psiNodes;
			std::size_t const ns = ladder.solution.rungs.back().sigmaNodes;
			request.options.psiNodes = np;
			request.options.sigmaNodes = ns;
			request.options.sigmaDomains = 2;
			start = std::chrono::steady_clock::now();
			meq::Run::InverseBandResult const one = run->inverseBand( request );
			wall = std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count();
			char label[ 64 ];
			std::snprintf( label, sizeof label, "one solve at %zu x 2 x %zu, %zu steps", np, ns,
			               one.solution.steps.size() );
			printTimings( label, wall, one );
			double apart = 0.0;
			for ( std::size_t m = 0; m < one.solution.radius.size(); ++m )
				apart = std::max( apart, std::hypot( one.solution.radius[ m ] - ladder.solution.radius[ m ],
				                                     one.solution.z[ m ] - ladder.solution.z[ m ] ) );
			std::printf( "  the two apart by %.3e m at the nodes\n", apart );
			if ( firstR.empty() )
			{
				firstR = ladder.solution.radius;
				firstZ = ladder.solution.z;
			}
			else if ( firstR.size() == ladder.solution.radius.size() )
			{
				double fromFirst = 0.0;
				for ( std::size_t m = 0; m < firstR.size(); ++m )
					fromFirst = std::max( fromFirst, std::hypot( firstR[ m ] - ladder.solution.radius[ m ],
					                                             firstZ[ m ] - ladder.solution.z[ m ] ) );
				std::printf( "  the ladder's answer %.3e m from the first thread count's\n", fromFirst );
			}
		}
	}
}

/// GF1's sub-band at alpha = 82/1024 to 123/1024, whose first rung from the
/// rays fails at 102/1024: the start, and each rung's Newton.
BOOST_AUTO_TEST_CASE( printGf1AtAlpha, *boost::unit_test::disabled() )
{
	auto run = solved( gf1 );
	for ( double alpha : { 82.0/1024.0, 102.0/1024.0, 123.0/1024.0 } )
	{
		meq::Run::InverseBandRequest request;
		request.bandEdge = alpha;
		request.options.psiNodes = 9;
		request.options.sigmaNodes = 9;
		try
		{
			meq::Run::InverseBandResult const b = run->inverseBand( request );
			report( ( "gf1 alpha " + std::to_string( alpha ) ).c_str(), b );
		}
		catch ( std::exception const &e )
		{
			std::printf( "gf1 alpha %.6f: %s\n", alpha, e.what() );
		}
		// The rays' start alone, line by line: R at each sigma node.
		meq::Run::InverseBandRequest one = request;
		one.options.maxIterations = 1;
		try
		{
			run->inverseBand( one );
		}
		catch ( std::exception const & )
		{
		}
	}
}

