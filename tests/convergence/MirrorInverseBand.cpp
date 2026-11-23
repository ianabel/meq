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

#include "SourceTree.hpp"

#include "meq/InverseBand.hpp"
#include "meq/Run.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#ifndef MEQ_RUN_PATH
#error "MirrorInverseBand makes its meshes with meq-run; tests/CMakeLists.txt defines MEQ_RUN_PATH"
#endif

namespace
{
	char const *const scratch = "inverse-band-scratch";

	/// Newton's constant, each step at most this times the square of the one
	/// before: measured at most 4 on the rotating mirror and 173 on GF1's
	/// coarsest mesh (M-577); a linear iteration at a tenth per step would read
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
		std::printf( "  L(psi) from %.6f to %.6f m\n", s.length.front(), s.length.back() );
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
			std::vector<double> const &vr = end == 0 ? b.lowerEndRadius : b.upperEndRadius;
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
 * PlasmaSize 0.02), MEASUREMENTS.md M-577:
 *
 *   - Newton from psi~'s contours: at most three full steps, quadratic (two
 *     in single, where psi~ is float and the derived tolerance its round-off);
 *   - D ( psi_b - psi_a ) > 0 at every node;
 *   - every node within 3e-7 m of psi~'s contour of its level -- HDG's
 *     discretisation error, 1.6e-7 m here, falling at HDG's rate (1.6e-6,
 *     1.6e-7 and 9.4e-9 m at PlasmaSize 0.04, 0.02, 0.01);
 *   - at fixed boundary data, geometric in each count: tenfold or better per
 *     step of the ladder against the finest, down to where the boundary data
 *     and the source stop being smooth.
 */
BOOST_AUTO_TEST_CASE( theShippedMirrorsBandSolvesWarmFromItsContours )
{
	auto run = solved( rotating );
	meq::Run::InverseBandResult const b = band( *run, 17, 33 );
	report( "rotating 17 x 33", b );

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
	BOOST_TEST( gap <= 3.0e-7 );

	// sigma, psi held at 33, against 33 x 49.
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
		BOOST_TEST( previous <= floor );
	};
	ladder( { { 33, 17 }, { 33, 25 }, { 33, 33 }, { 33, 49 } }, 1.0e-7 );
	ladder( { { 9, 49 }, { 13, 49 }, { 17, 49 }, { 33, 49 } }, 3.0e-7 );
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
 * GF1 ON TWO SIGMA DOMAINS (MEASUREMENTS.md M-577): its midplane current bends
 * every line within a few centimetres of z = 0, and the split at sigma = 0
 * puts Chebyshev's clustering there. Newton in four quadratic steps from the
 * rays, D ( psi_b - psi_a ) > 0, and every node within HDG's own error of
 * psi~'s contours: 1.2e-3 m on this mesh, the case's coarsest (5.2e-5 and
 * 3.1e-6 m at PlasmaSize 0.05 and 0.025).
 */
BOOST_AUTO_TEST_CASE( gf1sBandSolvesOnTwoSigmaDomains )
{
	meq::Run::InverseBandResult const b = band( gf1Run(), 17, 33, 2 );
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
 * RED BY DESIGN UNTIL THE USER DECIDES THE SIGMA AXIS (M-577): on the plan's
 * single Chebyshev domain in sigma, GF1's band does not solve at 17 x 33 --
 * Newton wanders at 33 nodes and below, from the rays or from the 65-node
 * answer, and 65 nodes leave 1.3e-3 m against psi~'s contours on every mesh,
 * the band's own error. Two domains (InverseBandOptions::sigmaDomains = 2)
 * resolve it; the default is the user's decision.
 */
BOOST_AUTO_TEST_CASE( gf1sBandSolvesOnTheDefaultSigmaAxis )
{
	bool solves = false;
	try
	{
		band( gf1Run(), 17, 33 );
		solves = true;
	}
	catch ( std::runtime_error const &e )
	{
		BOOST_TEST_MESSAGE( e.what() );
	}
	BOOST_TEST( solves, "GF1's band does not solve on one Chebyshev domain in sigma at 17 x 33: its midplane "
	                    "current is narrower than CGL's spacing there; two domains resolve it (M-577), and the "
	                    "default sigma axis is the user's decision" );
}

BOOST_AUTO_TEST_CASE( printRotatingMirror, *boost::unit_test::disabled() )
{
	auto run = solved( rotating );
	report( "rotating 17 x 33", band( *run, 17, 33 ) );

	// Spectral convergence in the counts at fixed boundary data.
	std::vector<std::pair<std::size_t, std::size_t>> const counts{ { 9, 17 }, { 13, 25 }, { 17, 33 }, { 25, 49 },
	                                                                 { 33, 65 } };
	std::vector<std::vector<double>> radii, heights;
	for ( auto const &c : counts )
	{
		meq::Run::InverseBandResult const b = band( *run, c.first, c.second );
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
		sampled( band( *run, np, 65 ), r, z );
		std::printf( "  psi %zu x 65 against 33 x 65: %.3e m\n", np, worstApart( r, z, radii.back(), heights.back() ) );
	}
	for ( std::size_t ns : { 17u, 25u, 33u, 49u } )
	{
		std::vector<double> r, z;
		sampled( band( *run, 33, ns ), r, z );
		std::printf( "  33 x sigma %zu against 33 x 65: %.3e m\n", ns, worstApart( r, z, radii.back(), heights.back() ) );
	}
}

namespace
{
	/// The psi count alone, sigma held at 65, against 33 x 65.
	void psiCounts( meq::Run &run, char const *what )
	{
		std::vector<double> r0, z0;
		meq::Run::InverseBandResult const finest = band( run, 33, 65 );
		report( ( std::string( what ) + " 33 x 65" ).c_str(), finest );
		sampled( finest, r0, z0 );
		auto against = [ & ]( std::size_t np, std::size_t ns )
		{
			try
			{
				std::vector<double> r, z;
				meq::Run::InverseBandResult const b = band( run, np, ns );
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
	meq::Run::InverseBandResult const finest = band( *run, 33, 65 );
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
	meq::Run::InverseBandResult const finest = band( *run, 17, 193 );
	report( "gf1 0.05 17 x 193", finest );
	sampled( finest, r0, z0 );
	for ( std::size_t ns : { 65u, 97u, 129u } )
	{
		try
		{
			meq::Run::InverseBandResult const b = band( *run, 17, ns );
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
	sampled( band( *rot, 17, 65 ), rr0, rz0 );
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
