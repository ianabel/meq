/*
 * A HELD PLASMA THROUGH A SESSION (SessionInput::held, ANISOTROPY-PLAN.md
 * AN-7d): the species' distributions, phi and omega given and not found.
 *
 * THE ANSWER OF ROUTE A, HANDED BACK. A content-driven session finds omega,
 * n-hat_s and phi from the contents and the temperatures; handed back on a
 * transport grid's nodes as Maxwellians with their omega, R_0 and phi( psi_N,
 * z ), they are the same plasma, so the equilibrium is the same one, to the
 * interpolation of what was handed, and it delivers the contents and the
 * angular momentum route A was asked for with nothing asked of it.
 *
 * What is asserted:
 *
 *   * that, on GF1, three species at M = 6, and on geq's mirror;
 *   * a Maxwellian handed as f_s on ( E, mu ) cells is the Maxwellian;
 *   * an unchanged input takes no Newton step, and a snapshot is held, to the
 *     bit; a changed one is the same answer warm and from the route A state;
 *   * its lines carry what was handed, route A's omega, phi and densities with
 *     their x-derivatives, and what each delivers;
 *   * a run of inputs whose plasma, phi and omega all change is the same bits
 *     run again, by one session or another;
 *   * the mode is what the input states: a content ends it, a table beside it
 *     is refused;
 *   * a bi-Maxwellian's answer: the .nc's Delta, pressures and margins are its
 *     closed form at the file's own B, and the lines' are the field's;
 *   * where the ions' potential energy peaks inside the line, the densities it
 *     reports, on its lines and in the .nc, and the contents are of what got
 *     there from the midplane, by a Maxwellian's own integral;
 *   * its open field lines, off a band whose equation carries 1 - Delta, are
 *     the solved field's own contours, and B along them the solve's;
 *   * what the mode does not do is refused by name, the run untouched.
 */

#define BOOST_TEST_MODULE HeldSession
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <unistd.h>

#include "meq/Dataset.hpp"
#include "meq/DistributionMoments.hpp"
#include "meq/HeldInput.hpp"
#include "meq/InverseBand.hpp"
#include "meq/MirrorGeometry.hpp"

#include "MirrorSlots.hpp"
#include "SessionCases.hpp"

namespace
{
	using namespace meq::test::session;
	using meq::BandProfile;
	using meq::EquilibriumSnapshot;
	using meq::SessionInput;
	using Snapshot = std::shared_ptr<EquilibriumSnapshot const>;

	double constexpr charge = meq::elementaryCharge;

	/// The potential half of a state.
	std::vector<double> potential( EquilibriumSnapshot const &one )
	{
		return { one.state.begin() + static_cast<std::ptrdiff_t>( one.fluxEnd ),
		         one.state.begin() + static_cast<std::ptrdiff_t>( one.potentialEnd ) };
	}

	/// The largest difference of two states' potentials over the plasma's own
	/// span of flux: a split run's state is the plasma's part of it alone.
	double potentialGap( EquilibriumSnapshot const &one, EquilibriumSnapshot const &other )
	{
		std::vector<double> const a = potential( one ), b = potential( other );
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		double gap = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
			gap = std::max( gap, std::abs( a[ i ] - b[ i ] ) );
		return gap/std::abs( other.psiBoundary - other.psiInner );
	}

	std::vector<double> uniformFaces( int cells )
	{
		std::vector<double> out;
		for ( int i = 0; i <= cells; ++i )
			out.push_back( i == cells ? 1.0 : i/static_cast<double>( cells ) );
		return out;
	}

	/// A band profile's Hermite cubic and its slope at @a at.
	BandProfile onNodes( BandProfile const &band, std::vector<double> const &at )
	{
		std::vector<meq::Knot> knots;
		for ( std::size_t i = 0; i < band.size(); ++i )
			knots.push_back( meq::Knot{ band.x[ i ], band.value[ i ], band.derivative[ i ] } );
		meq::SplineProfile const spline( knots );
		BandProfile out;
		out.x = at;
		for ( double const x : at )
		{
			out.value.push_back( spline( x ) );
			out.derivative.push_back( spline.prime( x ) );
		}
		return out;
	}

	/// Which of @a answer's values-only lines is at @a psiN.
	std::size_t lineAt( EquilibriumSnapshot const &answer, double psiN )
	{
		std::vector<meq::MirrorFieldLine> const &lines = answer.outputMirror->lines;
		std::size_t l = 0;
		while ( l < lines.size() && lines[ l ].normalisedFlux != psiN )
			++l;
		BOOST_TEST_REQUIRE( l < lines.size(), "no line at " << psiN );
		return l;
	}

	/**
	 * The held plasma of a content-driven answer whose values-only lines hold
	 * the transport grid's nodes: omega, R_0 and n-hat_s with their slopes, phi
	 * carried from the lines' nodes to uniform heights over |z| <= @a edge, and
	 * the temperatures @a asked of it.
	 */
	SessionInput handedBack( EquilibriumSnapshot const &answer, SessionInput const &asked,
	                         std::vector<double> const &faces, int degree, double edge, std::size_t heights )
	{
		std::vector<double> const nodes = meq::TransportCells( faces, degree ).nodes();
		BOOST_TEST_REQUIRE( bool( answer.outputMirror ) );
		std::vector<meq::MirrorFieldLine> const &lines = answer.outputMirror->lines;
		std::vector<std::size_t> which;
		for ( double const node : nodes )
			which.push_back( lineAt( answer, node ) );
		double const span = answer.psiBoundary - answer.psiInner;
		SessionInput out;
		meq::HeldFields &held = out.held;
		held.faces = faces;
		held.degree = degree;
		held.low = -edge;
		held.high = edge;
		held.rotation.x = held.midplaneRadius.x = held.potential.x = nodes;
		meq::LinePotentials along;
		along.nodes = answer.outputMirror->s.size();
		for ( std::size_t const l : which )
		{
			EquilibriumSnapshot::ContentLine const &line = answer.outputContentLines[ l ];
			held.rotation.value.push_back( line.omega );
			held.rotation.derivative.push_back( line.omegaX );
			held.midplaneRadius.value.push_back( line.crossing );
			held.midplaneRadius.derivative.push_back( answer.outputGaugeCrossingPrime[ l ]*span );
			for ( std::size_t j = 0; j < along.nodes; ++j )
			{
				along.z.push_back( lines[ l ].z[ j ] );
				along.zSlope.push_back( lines[ l ].zPrime[ j ]*span );
				along.value.push_back( line.phi[ j ] );
				along.slope.push_back( line.phiX[ j ] );
			}
		}
		meq::PotentialOnHeights const phi = meq::potentialOnHeights( along, -edge, edge, heights );
		held.potential.width = heights;
		held.potential.value = phi.value;
		held.potential.derivative = phi.slope;
		for ( auto const &species : asked.species )
		{
			meq::AnalyticMaxwellian one;
			one.temperature = onNodes( species.second.maxwellians.front().temperature, nodes );
			one.density.x = nodes;
			for ( std::size_t const l : which )
			{
				one.density.value.push_back( answer.outputContentLines[ l ].prefactor.at( species.first ) );
				one.density.derivative.push_back( answer.outputContentLines[ l ].prefactorX.at( species.first ) );
			}
			out.species[ species.first ].maxwellians = { one };
		}
		return out;
	}

	/// @a text with the box's default stabilisation written, so that it is the
	/// one a held plasma's solve takes: route A's own follows the reaction.
	std::string onFixedTau( std::string text )
	{
		std::string const from = "\nPolynomialDegree = ";
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		return text.insert( at + 1, "Tau = 3.0\nTauScaling = \"diffusion\"\n" );
	}

	/**
	 * The worst miss of what @a answer delivers on its lines from what route A
	 * did on the same ones, each content by its own largest and the angular
	 * momentum by its: 2 pi | span | int n dl/B over the values-only lines'
	 * densities, Clenshaw and Curtis's rule on each half.
	 */
	double worstDelivery( EquilibriumSnapshot const &answer, EquilibriumSnapshot const &routeA,
	                      std::map<std::string, double> const &masses )
	{
		std::vector<meq::MirrorFieldLine> const &lines = routeA.outputMirror->lines;
		std::size_t const nodes = routeA.outputMirror->s.size(), middle = ( nodes - 1 )/2;
		std::vector<double> const weights = meq::clenshawCurtisWeights( middle + 1 );
		double const span = std::abs( routeA.psiBoundary - routeA.psiInner );
		auto const along = [ & ]( meq::MirrorFieldLine const &line, std::function<double( std::size_t )> const &f )
		{
			double sum = 0.0;
			for ( std::size_t j = 0; j < nodes; ++j )
			{
				if ( j <= middle )
					sum += 0.5*line.lengthLower*weights[ j ]*f( j )/line.field[ j ];
				if ( j >= middle )
					sum += 0.5*line.lengthUpper*weights[ j - middle ]*f( j )/line.field[ j ];
			}
			return 2.0*M_PI*span*sum;
		};
		std::map<std::string, double> miss, scale;
		auto const compare = [ & ]( std::string const &what, double wanted, double found )
		{
			scale[ what ] = std::max( scale[ what ], std::abs( wanted ) );
			miss[ what ] = std::max( miss[ what ], std::abs( found - wanted ) );
		};
		for ( EquilibriumSnapshot::HeldLine const &held : answer.heldLines )
		{
			std::size_t const l = lineAt( routeA, held.psiN );
			EquilibriumSnapshot::ContentLine const &line = routeA.outputContentLines[ l ];
			double momentum = 0.0;
			for ( auto const &species : line.density )
			{
				compare( species.first, along( lines[ l ], [ & ]( std::size_t j ) { return species.second[ j ]; } ),
				         held.content.at( species.first ) );
				momentum += masses.at( species.first )*line.omega*along( lines[ l ], [ & ]( std::size_t j )
				{
					return species.second[ j ]*lines[ l ].radius[ j ]*lines[ l ].radius[ j ];
				} );
			}
			compare( "momentum", momentum, held.angularMomentum );
		}
		double worst = 0.0;
		for ( auto const &one : miss )
		{
			std::printf( "    %-10s delivered to %.3e of route A's\n", one.first.c_str(), one.second/scale[ one.first ] );
			worst = std::max( worst, one.second/scale[ one.first ] );
		}
		return worst;
	}

	std::map<std::string, double> const gf1Charges = { { "electron", -1.0 }, { "deuterium", 1.0 }, { "carbon", 6.0 } };
	std::map<std::string, double> const gf1Masses = { { "electron", 9.1093837139e-31 },
	                                                  { "deuterium", 3.3435837768e-27 },
	                                                  { "carbon", 1.9921003191e-26 } };

	/// The largest | sum Z n |/( sum | Z | n/2 ) of @a held at the points of
	/// @a routeA's values-only lines, where route A's own is round-off.
	double chargeCarried( EquilibriumSnapshot const &routeA, SessionInput const &held )
	{
		std::vector<meq::HeldIdentity> named;
		std::vector<double> numbers;
		for ( auto const &one : held.species )
		{
			numbers.push_back( gf1Charges.at( one.first ) );
			named.push_back( { one.first, gf1Masses.at( one.first ), numbers.back()*charge } );
		}
		meq::DistributionPressure const law( meq::heldPlasma( held, named ) );
		double worst = 0.0;
		for ( meq::MirrorFieldLine const &line : routeA.outputMirror->lines )
			for ( std::size_t j = 0; j < line.radius.size(); ++j )
			{
				double net = 0.0, all = 0.0;
				for ( std::size_t i = 0; i < named.size(); ++i )
				{
					double const density
						= law.species( i, line.normalisedFlux, line.radius[ j ], line.z[ j ], line.field[ j ] ).density;
					net += numbers[ i ]*density;
					all += 0.5*std::abs( numbers[ i ] )*density;
				}
				worst = std::max( worst, std::abs( net/all ) );
			}
		return worst;
	}

	double constexpr electronMass = 9.1093837139e-31, deuteronMass = 3.3435837768e-27;

	/// Short of where geq's mirror's B peaks, 1.4936 m, the box ending at 1.5.
	double constexpr fieldPeak = 1.49;

	/// geq's mirror, electrons and deuterons, in the midplane gauge at a fixed
	/// tau, with values-only lines at the nodes of @a cells transport cells of
	/// degree 3.
	meq::RunOptions mirrorAtNodes( int cells, std::string text = onFixedTau( mirrorText( 2, true ) ) )
	{
		meq::RunOptions options = mirrorOptions( text );
		options.mirrorDecisions.lines = bandKnots( 17 );
		options.mirrorDecisions.outputLines = meq::TransportCells( uniformFaces( cells ), 3 ).nodes();
		return options;
	}

	/**
	 * @a held with every Maxwellian handed as its f_s on ( E, mu ) cells, times
	 * ( 1 + tilt mu/T ), @a tilt in T, the same for both species so that they
	 * stay neutral. Its moments are closed forms: at a point
	 *
	 *     n = n_M ( 1 + tilt/B ),  p_par = n_M T ( 1 + tilt/B ),
	 *     p_perp = n_M T ( 1 + 2 tilt/B ),  n_M = N exp( -U/T ).
	 *
	 * Two cells to 24 T, a wedge whose lower edge is under every turning surface
	 * of a B above @a leastField.
	 */
	SessionInput asCells( SessionInput held, double tilt, double leastField )
	{
		for ( auto &entry : held.species )
		{
			double const mass = gf1Masses.at( entry.first );
			meq::AnalyticMaxwellian const one = entry.second.maxwellians.front();
			meq::NumericalDistribution &f = entry.second.numerical;
			f.degree = 2;
			f.openBelow = { 0, 0 };
			std::vector<double> const nodes = meq::distributionNodes( 2 );
			for ( std::size_t i = 0; i < one.density.x.size(); ++i )
			{
				double const T = one.temperature.value[ i ], dT = one.temperature.derivative[ i ];
				double const N = one.density.value[ i ]*std::pow( mass/( 2.0*M_PI*T ), 1.5 );
				double const rate = one.density.derivative[ i ]/one.density.value[ i ] - 1.5*dT/T;
				double const top = 24.0*T, rise = 0.6*leastField;
				double const middle = 0.3*top/rise, last = ( top + 2.0*T )/rise;
				for ( std::vector<double> const &cell : { std::vector<double>{ 0.0, middle, -2.0*T, 0.3*top - 2.0*T, top, top },
				                                          std::vector<double>{ middle, last, 0.3*top - 2.0*T, top, top, top } } )
				{
					f.cells.insert( f.cells.end(), cell.begin(), cell.end() );
					for ( double const eta : nodes )
						for ( double const xi : nodes )
						{
							double const mu = cell[ 0 ] + eta*( cell[ 1 ] - cell[ 0 ] );
							double const lower = cell[ 2 ] + eta*( cell[ 3 ] - cell[ 2 ] );
							double const energy = lower + xi*( top - lower ), more = 1.0 + tilt*mu/T;
							f.values.push_back( N*more );
							f.slopes.push_back( N*( more*( rate + energy*dT/( T*T ) ) - tilt*mu*dT/( T*T ) ) );
						}
				}
				f.temperature.push_back( T );
			}
			entry.second.maxwellians.clear();
		}
		return held;
	}

	/// What @a act prints on stderr, where a refusal's reason goes.
	std::string onStderr( std::function<void()> const &act )
	{
		std::string const name = std::string( mirrorScratch() ) + "/held-stderr.log";
		std::fflush( stderr );
		int const kept = dup( STDERR_FILENO );
		BOOST_TEST_REQUIRE( kept >= 0 );
		BOOST_TEST_REQUIRE( std::freopen( name.c_str(), "w", stderr ) != nullptr );
		act();
		std::fflush( stderr );
		dup2( kept, STDERR_FILENO );
		close( kept );
		std::ifstream in( name );
		return { std::istreambuf_iterator<char>( in ), std::istreambuf_iterator<char>() };
	}

	/// The most a species' content on a line of @a one is from the same of
	/// @a other, and the furthest its f_s was continued.
	std::pair<double, double> contentGap( EquilibriumSnapshot const &one, EquilibriumSnapshot const &other )
	{
		double content = 0.0, continued = 0.0;
		for ( std::size_t l = 0; l < one.heldLines.size(); ++l )
			for ( auto const &entry : one.heldLines[ l ].content )
			{
				content = std::max( content, std::abs( entry.second/other.heldLines[ l ].content.at( entry.first ) - 1.0 ) );
				continued = std::max( continued, one.heldLines[ l ].continuation.at( entry.first ) );
			}
		return { content, continued };
	}

	double leastField( EquilibriumSnapshot const &routeA )
	{
		double least = std::numeric_limits<double>::infinity();
		for ( meq::MirrorFieldLine const &line : routeA.outputMirror->lines )
			least = std::min( least, *std::min_element( line.field.begin(), line.field.end() ) );
		return least;
	}
}

#ifdef MEQ_RUN_PATH
/*
 * ONE ROUTE A ANSWER, HANDED BACK ON TWO TRANSPORT GRIDS. What stands between it
 * and the held plasma's, each asserted on its own:
 *
 *   * WHAT THE GRID CANNOT CARRY. The held plasma at route A's own field-line
 *     points, on every line and not its nodes alone, is neutral as route A's is,
 *     to the cells' interpolation: a degree-k grid carries each function at
 *     k + 2, so halving the cells takes the charge down by most of 2^( k + 2 ).
 *     The last cell is the worst, where carbon gives way to an empty edge.
 *   * THE LINES' PLACE. phi is handed on psi_N and z, along lines whose R is the
 *     band's; the state's own contours are elsewhere by the field's resolution,
 *     and carbon, whose exponent is a hundred, reads it. So psi stops falling
 *     with the grid and goes on falling with the mesh's degree.
 *   * WHAT IS READ ON THE LINES IS READ WHERE phi WAS HANDED: both answers'
 *     lines are their bands', so they are one another's and so are the contents.
 *   * NOTHING ELSE: Newton starts at the answer and takes a step or two.
 */
BOOST_AUTO_TEST_CASE( routeAsAnswerHandedBackIsTheAnswerOnGF1 )
{
	int const degree = 3;
	std::vector<int> const grids = { 16, 32 };
	std::vector<double> lines;
	for ( int const cells : grids )
	{
		std::vector<double> const nodes = meq::TransportCells( uniformFaces( cells ), degree ).nodes();
		lines.insert( lines.end(), nodes.begin(), nodes.end() );
	}
	std::sort( lines.begin(), lines.end() );
	lines.erase( std::unique( lines.begin(), lines.end() ), lines.end() );

	std::vector<double> gaps, misses;
	for ( int const order : { 2, 3 } )
	{
		meq::RunOptions options = gf1Options( order );
		options.configText = onFixedTau( options.configText );
		options.mirrorDecisions.outputLines = lines;
		auto run = solvedMirror( options );
		SessionInput const asked = gf1RouteAInput( *run->snapshot() );
		BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
		Snapshot const routeA = run->snapshot();

		std::vector<double> carried;
		for ( int const cells : grids )
		{
			SessionInput const held = handedBack( *routeA, asked, uniformFaces( cells ), degree, 1.5, 129 );
			carried.push_back( chargeCarried( *routeA, held ) );
			// The coarser grid is asked for the first statement alone.
			if ( cells != grids.back() )
				continue;
			BOOST_TEST_REQUIRE( run->resolve( held, routeA ) == meq::Solved, "the held plasma's resolve" );
			Snapshot const answer = run->snapshot();
			gaps.push_back( potentialGap( *answer, *routeA ) );
			double const span = std::abs( routeA->psiBoundary - routeA->psiInner );
			double const labels = std::max( std::abs( answer->psiInner - routeA->psiInner ),
			                                std::abs( answer->psiBoundary - routeA->psiBoundary ) )/span;
			std::printf( "\n  GF1 at k = %d handed back on %d transport cells of degree %d: %d Newton steps; psi %.3e and "
			             "the labels %.3e of the span from route A's\n", order, cells, degree, answer->newtonIterations,
			             gaps.back(), labels );
			BOOST_TEST( answer->newtonIterations <= 2 );
			BOOST_TEST( labels < 1.0e-6 );
			BOOST_TEST_REQUIRE( answer->heldLines.size() == meq::TransportCells( uniformFaces( cells ), degree ).nodeCount() );
			for ( EquilibriumSnapshot::HeldLine const &line : answer->heldLines )
			{
				BOOST_TEST( std::abs( line.deltaLow ) < 1.0e-14 );
				BOOST_TEST( std::abs( line.deltaHigh ) < 1.0e-14 );
				BOOST_TEST( line.continuation.empty() );
			}
			for ( auto const &[ slot, gap ] : meq::tests::slotsApart( *answer->mirror, *routeA->mirror, "its lines against route A's" ) )
				BOOST_TEST( gap < 5.0e-6, slot << " is " << gap << " from route A's" );
			misses.push_back( worstDelivery( *answer, *routeA, gf1Masses ) );
			if ( order > 2 )
				continue;
			// AND AS f_s ON ( E, mu ) CELLS: a potential ten temperatures deep
			// and more over elements several transport cells wide, which the
			// pressure's table holds everywhere the plasma is.
			BOOST_TEST_REQUIRE( run->resolve( asCells( held, 0.0, leastField( *routeA ) ), answer ) == meq::Solved,
			                    "the same plasma's resolve as f_s on cells" );
			Snapshot const onCells = run->snapshot();
			auto const [ content, continued ] = contentGap( *onCells, *answer );
			std::printf( "    and as f_s on cells: %d Newton steps, psi %.3e of the span from the Maxwellians', a content at "
			             "most %.3e, f_s continued by %.3e\n", onCells->newtonIterations, potentialGap( *onCells, *answer ),
			             content, continued );
			BOOST_TEST( onCells->newtonIterations <= 2 );
			BOOST_TEST( potentialGap( *onCells, *answer ) < 1.0e-7 );
			BOOST_TEST( content < 1.0e-4 );
			BOOST_TEST( continued == 0.0 );
		}
		std::printf( "    the charge the grids carry at route A's own points: %.3e, %.3e of the electrons'\n",
		             carried.front(), carried.back() );
		BOOST_TEST( carried.back() < 0.125*carried.front() );
	}
	BOOST_TEST( gaps.front() < 1.0e-5 );
	BOOST_TEST( gaps.back() < 0.7*gaps.front() );
	BOOST_TEST( misses.front() < 1.0e-5 );
	BOOST_TEST( misses.back() < 0.7*misses.front() );
}

/*
 * WHAT A HELD RESOLVE COSTS, on GF1 at k = 2 and 32 transport cells of degree 3,
 * three species, warm from route A's answer: the wall of the resolve and of the
 * snapshot that reads its lines, and the Newton steps. Disabled, since it is a
 * timing: run it by name on an idle machine.
 */
BOOST_AUTO_TEST_CASE( theCostOfAHeldResolve, *boost::unit_test::disabled() )
{
	int const cells = 32, degree = 3;
	meq::RunOptions options = gf1Options( 2 );
	options.configText = onFixedTau( options.configText );
	options.mirrorDecisions.outputLines = meq::TransportCells( uniformFaces( cells ), degree ).nodes();
	auto run = solvedMirror( options );
	SessionInput const asked = gf1RouteAInput( *run->snapshot() );
	BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
	Snapshot const routeA = run->snapshot();
	SessionInput const maxwellians = handedBack( *routeA, asked, uniformFaces( cells ), degree, 1.5, 129 );
	SessionInput const onCells = asCells( maxwellians, 0.0, leastField( *routeA ) );
	auto const since = []( std::chrono::steady_clock::time_point from )
	{
		return std::chrono::duration<double>( std::chrono::steady_clock::now() - from ).count();
	};
	std::map<std::string, SessionInput const *> const inputs = { { "Maxwellians", &maxwellians }, { "f_s on cells", &onCells },
	                                                             { "route A", &asked } };
	for ( int pass = 0; pass < 2; ++pass )
		for ( auto const &input : inputs )
		{
			auto const started = std::chrono::steady_clock::now();
			BOOST_TEST_REQUIRE( run->resolve( *input.second, routeA ) == meq::Solved );
			double const solve = since( started );
			auto const reading = std::chrono::steady_clock::now();
			Snapshot const answer = run->snapshot();
			std::printf( "\n  COST %-14s %.2f s and its snapshot %.2f s, %d Newton steps\n", input.first.c_str(), solve,
			             since( reading ), answer->newtonIterations );
		}
}

/*
 * A HELD PLASMA IS AN INPUT AS ANY OTHER, on geq's mirror: stated again it is
 * the state, to the bit and with no Newton step; its answer is its own and not
 * the start's; f_s on cells is the Maxwellian it is; a content stated after it
 * ends the mode and is route A's answer again; and what stands beside it or is
 * not whole is refused with the run untouched.
 */
BOOST_AUTO_TEST_CASE( aHeldPlasmaIsAnInputAsAnyOther )
{
	auto run = solvedMirror( reproducible( mirrorAtNodes( 8 ) ) );
	SessionInput const asked = routeAInput();
	BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
	Snapshot const routeA = run->snapshot();
	SessionInput const held = handedBack( *routeA, asked, uniformFaces( 8 ), 3, 1.5, 65 );
	BOOST_TEST_REQUIRE( run->resolve( held ) == meq::Solved );
	Snapshot const first = run->snapshot();
	BOOST_TEST( first->heldLines.size() == 32u );
	// Its lines are route A's: the band's equation on the pressure is the
	// rotating source's there, to what was handed.
	BOOST_TEST_REQUIRE( bool( first->mirror ) );
	for ( auto const &[ slot, gap ] : meq::tests::slotsApart( *first->mirror, *routeA->mirror, "geq's mirror held, its lines against route A's" ) )
		BOOST_TEST( gap < 5.0e-6, slot << " is " << gap << " from route A's" );
	// The surfaces' file is those lines.
	{
		std::shared_ptr<meq::Dataset const> const file = run->fluxSurfaces( ( std::filesystem::absolute( mirrorScratch() )/"held_surfaces.nc" ).string() );
		meq::Dataset const *const group = file->group( meq::mirrorGroupName );
		BOOST_TEST_REQUIRE( group != nullptr );
		meq::DatasetVariable const *const found = group->variable( "B" );
		BOOST_TEST_REQUIRE( found != nullptr, "the surfaces' file has no B" );
		std::vector<double> lines;
		for ( meq::MirrorFieldLine const &line : first->mirror->lines )
			lines.insert( lines.end(), line.field.begin(), line.field.end() );
		BOOST_TEST( std::get<std::vector<double>>( found->values ) == lines, boost::test_tools::per_element() );
	}

	BOOST_TEST_REQUIRE( run->resolve( held ) == meq::Solved );
	BOOST_TEST( run->snapshot()->newtonIterations == 0 );
	BOOST_TEST( run->snapshot()->state == first->state, boost::test_tools::per_element() );
	BOOST_TEST( run->snapshot()->inputFingerprint == first->inputFingerprint );

	SessionInput denser = held;
	for ( auto &entry : denser.species )
		for ( std::vector<double> *list : { &entry.second.maxwellians.front().density.value,
		                                    &entry.second.maxwellians.front().density.derivative } )
			for ( double &one : *list )
				one *= 1.05;
	BOOST_TEST_REQUIRE( run->resolve( denser ) == meq::Solved );
	Snapshot const warm = run->snapshot();
	BOOST_TEST( warm->inputFingerprint != first->inputFingerprint );
	BOOST_TEST_REQUIRE( run->resolve( denser, routeA ) == meq::Solved );
	double const between = potentialGap( *run->snapshot(), *warm ), moved = potentialGap( *warm, *first );
	std::printf( "\n  geq's mirror held: 1.05 times the density moves psi by %.3e of the span, %.3e between its two starts\n",
	             moved, between );
	BOOST_TEST( moved > 1.0e-5 );
	BOOST_TEST( between < 1.0e-9*moved/1.0e-5 );

	SessionInput holding = held;
	holding.hold = true;
	BOOST_TEST_REQUIRE( run->resolve( holding, first ) == meq::Solved );
	BOOST_TEST( run->snapshot()->state == first->state, boost::test_tools::per_element() );
	for ( std::size_t l = 0; l < first->mirror->lines.size(); ++l )
		BOOST_TEST( run->snapshot()->mirror->lines[ l ].field == first->mirror->lines[ l ].field, boost::test_tools::per_element() );

	BOOST_TEST_REQUIRE( run->resolve( asCells( held, 0.0, leastField( *routeA ) ), first ) == meq::Solved );
	Snapshot const cells = run->snapshot();
	auto const [ content, continued ] = contentGap( *cells, *first );
	std::printf( "    its Maxwellians as f_s on cells: psi %.3e of the span from theirs, a content at most %.3e, f_s continued "
	             "by %.3e\n", potentialGap( *cells, *first ), content, continued );
	// f_s's moments are carried between the nodes and the Maxwellian's N and T
	// are, so the two differ by what eight cells carry; sixteen are held to a
	// tenth of it (aBiMaxwellianIsItsClosedFormInTheFileAndOnTheLines).
	BOOST_TEST( potentialGap( *cells, *first ) < 2.0e-6 );
	BOOST_TEST( content < 1.0e-3 );
	BOOST_TEST( continued == 0.0 );

	// Refused, the run untouched.
	auto const refused = [ & ]( char const *what, std::function<void( SessionInput & )> const &spoil, SessionInput input )
	{
		spoil( input );
		BOOST_TEST( run->resolve( input ) == meq::ConfigurationError, what << " was not refused" );
		BOOST_TEST( run->snapshot() == cells, what << " moved the run" );
	};
	refused( "a table beside a held plasma", []( SessionInput &in ) { in.profiles[ "Omega" ] = mirrorTable( "Omega" ); }, held );
	refused( "a table alone while the plasma is held", []( SessionInput &in ) { in.profiles[ "Omega" ] = mirrorTable( "Omega" ); }, {} );
	refused( "an angular momentum beside a held plasma", [ & ]( SessionInput &in ) { in.angularMomentum = asked.angularMomentum; }, held );
	refused( "a species left out", []( SessionInput &in ) { in.species.erase( "electron" ); }, held );
	refused( "a potential that ends inside the box", []( SessionInput &in ) { in.held.high = 1.4; }, held );
	refused( "a rotation off the nodes", []( SessionInput &in ) { in.held.rotation.x.front() += 1.0e-3; }, held );

	// Its response is a later stage's, and every way in says so.
	std::vector<meq::Run::TableDirection> const table = { { "Omega", {} } };
	auto const named = [ & ]( char const *what, std::function<void()> const &ask, std::string const &says )
	{
		bool threw = false;
		try
		{
			ask();
		}
		catch ( std::exception const &error )
		{
			threw = true;
			BOOST_TEST( std::string( error.what() ).find( says ) != std::string::npos, what << " says: " << error.what() );
		}
		BOOST_TEST( threw, what << " was not refused" );
		BOOST_TEST( run->snapshot() == cells, what << " moved the run" );
	};
	named( "applyResponse()", [ & ] { run->applyResponse( { meq::Run::InputDirection() } ); }, "held plasma" );
	named( "mirrorFamilyTangent()", [ & ] { run->mirrorFamilyTangent(); }, "held plasma" );
	named( "stateResponse()", [ & ] { run->stateResponse( table ); }, "held plasma" );
	named( "tableDerivative()", [ & ] { run->tableDerivative( table ); }, "held plasma" );
	named( "tableDerivativeTranspose()", [ & ] { run->tableDerivativeTranspose( { "Omega" }, {} ); }, "held plasma" );
	named( "tableEntries()", [ & ] { run->tableEntries( "Omega" ); }, "held plasma" );

	BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
	Snapshot const again = run->snapshot();
	BOOST_TEST( again->heldLines.empty() );
	BOOST_TEST( bool( again->mirror ) );
	BOOST_TEST( potentialGap( *again, *routeA ) < 1.0e-9 );
}

namespace
{
	/// @a held with every density times 1 + @a more( 1/2 - psi_N ), omega times
	/// 1 + @a more/2 and phi the more by what the centrifugal potential is, each
	/// with its slope: another plasma, near neutral as @a held is.
	SessionInput movedPlasma( SessionInput held, double more )
	{
		double const faster = 1.0 + 0.5*more;
		for ( std::vector<double> *list : { &held.held.rotation.value, &held.held.rotation.derivative } )
			for ( double &one : *list )
				one *= faster;
		for ( std::vector<double> *list : { &held.held.potential.value, &held.held.potential.derivative } )
			for ( double &one : *list )
				one *= faster*faster;
		for ( auto &entry : held.species )
		{
			BandProfile &density = entry.second.maxwellians.front().density;
			for ( std::size_t i = 0; i < density.x.size(); ++i )
			{
				double const factor = 1.0 + more*( 0.5 - density.x[ i ] );
				density.derivative[ i ] = density.derivative[ i ]*factor - more*density.value[ i ];
				density.value[ i ] *= factor;
			}
		}
		return held;
	}

	/// Every number an answer serves of its lines, in one list.
	std::vector<double> served( EquilibriumSnapshot const &one )
	{
		std::vector<double> out = one.state;
		auto const take = [ & ]( std::vector<double> const &list ) { out.insert( out.end(), list.begin(), list.end() ); };
		out.insert( out.end(), { one.psiInner, one.psiBoundary } );
		for ( auto const &[ lines, content ] : { std::pair{ one.mirror, &one.contentLines }, { one.outputMirror, &one.outputContentLines } } )
		{
			for ( meq::MirrorFieldLine const &line : lines->lines )
				for ( std::vector<double> const *list : { &line.radius, &line.z, &line.field, &line.radiusPrime, &line.zPrime, &line.fieldPrime } )
					take( *list );
			for ( EquilibriumSnapshot::ContentLine const &line : *content )
			{
				take( line.phi );
				take( line.phiX );
				out.insert( out.end(), { line.omega, line.omegaX, line.crossing, line.angularMomentum, line.residualCharge } );
				for ( auto const &entry : line.density )
				{
					take( entry.second );
					take( line.densityX.at( entry.first ) );
					out.insert( out.end(), { line.prefactor.at( entry.first ), line.prefactorX.at( entry.first ), line.content.at( entry.first ) } );
				}
			}
		}
		return out;
	}
}

/*
 * A HELD PLASMA'S LINES CARRY WHAT WAS HANDED, in route A's own slots, on
 * every line the session serves and not the transport nodes alone: handed
 * route A's answer they are route A's, each with its x-derivative at fixed s,
 * to what the transport cells carry of each function, k + 2 in the value and
 * k + 1 in the slope, so that sixteen cells are nearer than eight by most of
 * those orders. The contents, the angular momentum and the residual charge on
 * a line are held_line's where it is one of the nodes.
 */
BOOST_AUTO_TEST_CASE( aHeldPlasmasLinesCarryWhatWasHanded )
{
	std::vector<std::map<std::string, double>> gaps;
	for ( int const cells : { 8, 16 } )
	{
		auto run = solvedMirror( mirrorAtNodes( cells ) );
		SessionInput const asked = routeAInput();
		BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
		Snapshot const routeA = run->snapshot();
		SessionInput const plain = handedBack( *routeA, asked, uniformFaces( cells ), 3, 1.5, 65 );
		for ( SessionInput const &held : { plain, asCells( plain, 0.0, leastField( *routeA ) ) } )
		{
			BOOST_TEST_REQUIRE( run->resolve( held, routeA ) == meq::Solved );
			Snapshot const answer = run->snapshot();
			BOOST_TEST_REQUIRE( answer->contentLines.size() == routeA->contentLines.size() );
			BOOST_TEST_REQUIRE( answer->outputContentLines.size() == routeA->outputContentLines.size() );
			std::map<std::string, double> miss, size;
			auto const compare = [ & ]( std::string const &what, std::vector<double> const &found, std::vector<double> const &wanted )
			{
				BOOST_TEST_REQUIRE( found.size() == wanted.size() );
				for ( std::size_t i = 0; i < found.size(); ++i )
				{
					miss[ what ] = std::max( miss[ what ], std::abs( found[ i ] - wanted[ i ] ) );
					size[ what ] = std::max( size[ what ], std::abs( wanted[ i ] ) );
				}
			};
			for ( std::size_t l = 0; l < answer->contentLines.size(); ++l )
			{
				EquilibriumSnapshot::ContentLine const &one = answer->contentLines[ l ], &other = routeA->contentLines[ l ];
				compare( "omega", { one.omega }, { other.omega } );
				compare( "domega/dx", { one.omegaX }, { other.omegaX } );
				compare( "R_0", { one.crossing }, { other.crossing } );
				compare( "phi", one.phi, other.phi );
				compare( "dphi/dx", one.phiX, other.phiX );
				for ( std::string const name : { "electron", "deuterium" } )
				{
					compare( "n-hat", { one.prefactor.at( name ) }, { other.prefactor.at( name ) } );
					compare( "dn-hat/dx", { one.prefactorX.at( name ) }, { other.prefactorX.at( name ) } );
					// B peaks 6 mm short of the box's ends, and f_s on cells
					// does not fill what is past it.
					auto const shortOfPeak = [ & ]( std::vector<double> const &along )
					{
						std::vector<double> out;
						for ( std::size_t j = 0; j < along.size(); ++j )
							if ( std::abs( answer->mirror->lines[ l ].z[ j ] ) < fieldPeak )
								out.push_back( along[ j ] );
						return out;
					};
					compare( "n", shortOfPeak( one.density.at( name ) ), shortOfPeak( other.density.at( name ) ) );
					compare( "dn/dx", shortOfPeak( one.densityX.at( name ) ), shortOfPeak( other.densityX.at( name ) ) );
					compare( "content", { one.content.at( name ) }, { routeA->deliveredContents.at( name )[ l ] } );
				}
				compare( "momentum", { one.angularMomentum }, { routeA->deliveredAngularMomentum[ l ] } );
			}
			compare( "R_0 served", answer->gaugeCrossing, routeA->gaugeCrossing );
			compare( "dR_0/dpsi served", answer->gaugeCrossingPrime, routeA->gaugeCrossingPrime );
			std::printf( "\n  %d cells, %s:", cells, held.species.begin()->second.numerical.empty() ? "Maxwellians" : "f_s on cells" );
			gaps.emplace_back();
			for ( auto const &entry : miss )
			{
				gaps.back()[ entry.first ] = entry.second/size.at( entry.first );
				std::printf( " %s %.2e", entry.first.c_str(), gaps.back().at( entry.first ) );
			}
			std::printf( "\n" );
			for ( EquilibriumSnapshot::HeldLine const &line : answer->heldLines )
			{
				EquilibriumSnapshot::ContentLine const &same = answer->outputContentLines[ lineAt( *answer, line.psiN ) ];
				BOOST_TEST( std::abs( same.residualCharge - line.residualCharge ) < 1.0e-12 );
				BOOST_TEST( std::abs( same.angularMomentum/line.angularMomentum - 1.0 ) < 1.0e-12 );
				for ( auto const &entry : line.content )
					BOOST_TEST( std::abs( same.content.at( entry.first )/entry.second - 1.0 ) < 1.0e-12 );
			}
		}
	}
	// Sixteen cells' faces are the knots of the content and of omega, and eight
	// cells hold a knot each, where no polynomial is the profile.
	for ( std::size_t i = 0; i < 2; ++i )
		for ( auto const &[ what, gap ] : gaps[ i + 2 ] )
		{
			bool const slope = what.find( "/d" ) != std::string::npos;
			BOOST_TEST( gap < ( slope ? 5.0e-4 : 1.0e-5 ), what << " is " << gap << " from route A's" );
			BOOST_TEST( gap < 0.25*gaps[ i ].at( what ), what << " does not close with the cells" );
		}
}

/*
 * WHAT IS REPORTED BEYOND AN INTERIOR PEAK IS WHAT GOT THERE. The deuterons of
 * geq's mirror as f_s on cells, and phi raised by a bump at 0.9 m of a
 * temperature, so that their U peaks there. At a place with U and B, the
 * Maxwellian above the places passed is, x = mu B/T,
 *
 *     n/( N exp( -U/T ) ) = int_0^inf exp( -x ) erfc( sqrt( y( x ) ) ) dx,
 *     y = the largest of zero and ( U_j - U )/T + x ( B_j/B - 1 ) over them.
 */
BOOST_AUTO_TEST_CASE( whatIsReportedBeyondAPeakIsWhatGotThere )
{
	int const cells = 8;
	auto run = solvedMirror( mirrorAtNodes( cells ) );
	SessionInput const asked = routeAInput();
	BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
	Snapshot const routeA = run->snapshot();
	SessionInput held = handedBack( *routeA, asked, uniformFaces( cells ), 3, 1.5, 129 );
	meq::AnalyticMaxwellian const ions = held.species.at( "deuterium" ).maxwellians.front();
	std::size_t const heights = held.held.potential.width, nodes = ions.density.x.size();
	double const bump = ions.temperature.value[ nodes/2 ]/charge;
	for ( std::size_t i = 0; i < nodes; ++i )
		for ( std::size_t j = 0; j < heights; ++j )
		{
			double const z = -1.5 + 3.0*static_cast<double>( j )/static_cast<double>( heights - 1 ), y = z*z/0.81;
			held.held.potential.value[ i*heights + j ] += bump*y*y*std::exp( 2.0*( 1.0 - y ) );
		}
	SessionInput stated = asCells( held, 0.0, leastField( *routeA ) );
	stated.species.at( "electron" ) = held.species.at( "electron" );
	BOOST_TEST_REQUIRE( run->resolve( stated, routeA ) == meq::Solved );
	Snapshot const answer = run->snapshot();

	auto const reached = []( double T, std::vector<double> const &potential, std::vector<double> const &field, std::size_t here )
	{
		// x = s^2, so that the integrand has its slope at zero.
		int const steps = 400;
		double const far = 6.0;
		double sum = 0.0;
		for ( int i = 0; i < steps; ++i )
		{
			double const s = far*( i + 0.5 )/steps, x = s*s;
			double y = 0.0;
			for ( std::size_t j = 0; j < here; ++j )
				y = std::max( y, ( potential[ j ] - potential[ here ] )/T + x*( field[ j ]/field[ here ] - 1.0 ) );
			sum += 2.0*s*std::exp( -x )*std::erfc( std::sqrt( y ) )*far/steps;
		}
		return sum;
	};
	double worst = 0.0, excess = 0.0;
	std::size_t beyond = 0;
	for ( std::size_t l = 0; l < nodes; ++l )
	{
		std::size_t const which = lineAt( *answer, ions.density.x[ l ] );
		meq::MirrorFieldLine const &line = answer->outputMirror->lines[ which ];
		EquilibriumSnapshot::ContentLine const &said = answer->outputContentLines[ which ];
		std::size_t const middle = line.z.size()/2;
		double const T = ions.temperature.value[ l ];
		std::vector<double> potential, field, whole;
		for ( std::size_t j = middle; j < line.z.size(); ++j )
		{
			double const R = line.radius[ j ], R0 = held.held.midplaneRadius.value[ l ], omega = held.held.rotation.value[ l ];
			potential.push_back( charge*said.phi[ j ] - 0.5*deuteronMass*omega*omega*( R*R - R0*R0 ) );
			field.push_back( line.field[ j ] );
			whole.push_back( ions.density.value[ l ]*std::exp( -potential.back()/T ) );
		}
		for ( std::size_t j = 0; j < whole.size(); ++j )
		{
			double const share = reached( T, potential, field, j ), found = said.density.at( "deuterium" )[ middle + j ];
			worst = std::max( worst, std::abs( found - share*whole[ j ] )/whole[ 0 ] );
			excess = std::max( excess, ( whole[ j ] - share*whole[ j ] )/whole[ 0 ] );
			beyond += share < 0.9 ? 1 : 0;
		}
	}
	std::printf( "\n  an interior peak: %zu places past it, where the whole Maxwellian is up to %.3e of the midplane's too many; "
	             "what is reported is within %.3e\n", beyond, excess, worst );
	BOOST_TEST( beyond > 100u );
	BOOST_TEST( excess > 0.05 );
	BOOST_TEST( worst < 0.05*excess );

	// The .nc's density is the lines': at a grid node past the peak it is under
	// the whole Maxwellian's.
	BOOST_TEST_REQUIRE( run->write() == meq::Solved );
	std::shared_ptr<meq::Dataset const> const file = run->dataset();
	auto const grid = [ & ]( std::string const &name ) -> std::vector<double> const &
	{
		return std::get<std::vector<double>>( file->variable( name )->values );
	};
	std::vector<double> const &R = grid( "R" ), &Z = grid( "Z" ), &psi = grid( "psi" ), &n = grid( "n_deuterium" ), &potential = grid( "e_phi_0" );
	meq::TransportCells const across( uniformFaces( cells ), 3 );
	auto const at = [ & ]( BandProfile const &one, double x ) { return across.evaluate( { one.value, one.derivative }, x ).value; };
	std::size_t past = 0;
	double least = std::numeric_limits<double>::infinity(), most = 0.0;
	for ( std::size_t j = 0; j < Z.size(); ++j )
		for ( std::size_t i = 0; i < R.size(); ++i )
		{
			std::size_t const node = j*R.size() + i;
			if ( !std::isfinite( n[ node ] ) || std::abs( Z[ j ] ) < 1.3 || std::abs( Z[ j ] ) > fieldPeak )
				continue;
			double const x = ( psi[ node ] - answer->psiInner )/( answer->psiBoundary - answer->psiInner );
			double const omega = at( held.held.rotation, x ), middle = at( held.held.midplaneRadius, x );
			double const U = potential[ node ] - 0.5*deuteronMass*omega*omega*( R[ i ]*R[ i ] - middle*middle );
			double const share = n[ node ]/( at( ions.density, x )*std::exp( -U/at( ions.temperature, x ) ) );
			least = std::min( least, share );
			most = std::max( most, share );
			++past;
		}
	std::printf( "    in the .nc, %zu nodes from 1.3 m: %.3f to %.3f of the whole Maxwellian\n", past, least, most );
	BOOST_TEST( past > 20u );
	BOOST_TEST( most < 0.9 );
	BOOST_TEST( least > 0.0 );
}

/*
 * A LOOP'S INPUTS, EACH ANOTHER PLASMA: f_s, phi and omega all change from one
 * resolve to the next, each warm from the last. Run again from the same start
 * every answer is the same bits, state and lines, by the same session and by a
 * new one; stated once more an input takes no step; and the answer is the
 * input's and not the path's. PARDISO's reproducible mode, as every comparison
 * of two solves to the bit takes.
 */
BOOST_AUTO_TEST_CASE( aRunOfHeldPlasmasIsTheSameBitsRunAgain )
{
	std::vector<SessionInput> inputs;
	std::vector<std::vector<double>> first;
	for ( int session = 0; session < 2; ++session )
	{
		auto run = solvedMirror( reproducible( mirrorAtNodes( 8 ) ) );
		SessionInput const asked = routeAInput();
		BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
		Snapshot const start = run->snapshot();
		if ( session == 0 )
		{
			SessionInput const held = handedBack( *start, asked, uniformFaces( 8 ), 3, 1.5, 65 );
			double const least = leastField( *start );
			for ( double const more : { 0.0, 0.1, -0.1, 0.05 } )
				inputs.push_back( asCells( movedPlasma( held, more ), 0.2*least, least ) );
		}
		Snapshot last;
		for ( int again = 0; again < ( session == 0 ? 2 : 1 ); ++again )
			for ( std::size_t i = 0; i < inputs.size(); ++i )
			{
				BOOST_TEST_REQUIRE( run->resolve( inputs[ i ], i == 0 ? start : last ) == meq::Solved );
				last = run->snapshot();
				std::vector<double> const now = served( *last );
				if ( session == 0 && again == 0 )
				{
					std::printf( "  held input %zu: %d Newton steps\n", i, last->newtonIterations );
					BOOST_TEST( last->newtonIterations > 0 );
					first.push_back( now );
				}
				else
					BOOST_TEST( ( now == first[ i ] ), "session " << session << ", run " << again << ", input " << i << " is not the same bits" );
			}
		BOOST_TEST_REQUIRE( run->resolve( inputs.back() ) == meq::Solved );
		BOOST_TEST( run->snapshot()->newtonIterations == 0 );
		BOOST_TEST( ( served( *run->snapshot() ) == first.back() ) );
		if ( session == 0 )
		{
			BOOST_TEST_REQUIRE( run->resolve( inputs.back(), start ) == meq::Solved );
			double const path = potentialGap( *run->snapshot(), *last );
			std::printf( "  the last by another path: psi %.3e of the span away\n", path );
			BOOST_TEST( path < 1.0e-7 );
		}
	}
}

/*
 * WHAT A CONFIGURATION ASKS FOR THAT A HELD PLASMA DOES NOT HAVE is refused by
 * its key's name when the plasma is stated, on a run that solves without it.
 */
BOOST_AUTO_TEST_CASE( aConfigurationAHeldPlasmaCannotTakeIsRefusedByItsKey )
{
	std::string const plainText = onFixedTau( mirrorText( 2, true ) );
	std::string const scratch = std::filesystem::absolute( mirrorScratch() ).string();
	SessionInput held;
	{
		auto run = solvedMirror( mirrorAtNodes( 4 ) );
		SessionInput const asked = routeAInput();
		BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
		held = handedBack( *run->snapshot(), asked, uniformFaces( 4 ), 3, 1.5, 65 );
		BOOST_TEST_REQUIRE( run->resolve( held ) == meq::Solved );
	}
	auto const with = []( std::string text, std::string const &after, std::string const &lines )
	{
		std::size_t const at = text.find( after );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the fixture has no " << after );
		return text.insert( at + after.size(), lines );
	};
	auto const replaced = [ &with ]( std::string const &text, std::string const &from, std::string const &to )
	{
		std::string whole = with( text, from, "" );
		return whole.replace( whole.find( from ), from.size(), to );
	};
	{
		std::ofstream flux( scratch + "/held-flux.dat" ), axial( scratch + "/held-axial.dat" );
		for ( int i = 0; i <= 8; ++i )
		{
			flux << i/8.0 << " 1.0 0.0\n";
			axial << -1.0 + 0.25*i << " 1.0 0.0\n";
		}
	}
	std::string const shapes = "FluxShapeFile = \"" + scratch + "/held-flux.dat\"\nAxialShapeFile = \"" + scratch
		+ "/held-axial.dat\"\n";
	struct Stated
	{
		char const *key;
		std::string text;
	};
	// Nor does a session open at one: its table is made at a solved state.
	{
		meq::RunOptions options = mirrorAtNodes( 4 );
		options.opening = held;
		meq::Run run( options );
		int status = meq::Solved;
		std::string const said = onStderr( [ & ] { status = run.prepare(); } );
		BOOST_TEST( status == meq::ConfigurationError );
		BOOST_TEST( said.find( "does not open at a held plasma" ) != std::string::npos, "refused with: " << said );
	}
	for ( Stated const &one : {
	          Stated{ "TauFollowsReaction", with( mirrorText( 2, true ), "\n[discretisation]\n", "TauFollowsReaction = 10.0\n" ) },
	          Stated{ "GGPrime", replaced( plainText, "\nGGPrime = 0.0\n", "\nGGPrime = 1.0e-3\n" ) },
	          Stated{ "VTK", with( plainText, "\n[output]\n", "VTK = true\n" ) },
	          Stated{ "[source.extension]", with( onFixedTau( mirrorText( 2, false ) ), "\n[boundary]\n", "" )
	                                          + "\n[source.extension]\nType = \"smooth\"\n" },
	          Stated{ "[source.anisotropy]", plainText + "\n[source.anisotropy]\nType = \"prescribed\"\nAmplitude = 1.0e-3\n" + shapes } } )
	{
		auto run = solvedMirror( mirrorOptions( one.text ) );
		std::vector<double> const before = run->mirrorState().state;
		int status = meq::Solved;
		std::string const said = onStderr( [ & ] { status = run->resolve( held ); } );
		BOOST_TEST( status == meq::ConfigurationError, one.key << " was not refused" );
		BOOST_TEST( said.find( one.key ) != std::string::npos, one.key << " is refused with: " << said );
		BOOST_TEST( run->mirrorState().state == before, boost::test_tools::per_element() );
	}
}

/*
 * AN ANISOTROPIC PLASMA'S LINES ARE ITS FIELD'S. The band solves the equation
 * with ( 1 - Delta ) in it, from psi~ on its four sides and nothing inside; the
 * traced lines are the solved field's contours, B the solve's own. They are two
 * discretisations of one equilibrium, as they are of an isotropic one, so they
 * close on each other as the degree rises. Leaving Delta out of the band's
 * equation moves R by 5e-2 of Delta, and out of B's reading B by a quarter of
 * it, whatever the degree (MEASUREMENTS.md M-796): at k = 3 the two are held to
 * a tenth of the first and a fifth of the second.
 */
BOOST_AUTO_TEST_CASE( anAnisotropicPlasmasLinesAreItsFields )
{
	int const cells = 16;
	double const denser = 6.0;
	std::map<double, std::vector<std::map<std::string, double>>> gaps;
	for ( int const order : { 2, 3 } )
	{
		// The traced lines' own labels, evenly spaced, among the lines the
		// band is read at beside the transport nodes.
		std::vector<double> labels = uniformFaces( 12 );
		std::string text = onFixedTau( mirrorText( order, true ) );
		text.insert( text.find( "\n[output]\n" ) + 10, "MirrorLineCount = 13\nMirrorNodeCount = 33\n" );
		meq::RunOptions options = mirrorAtNodes( cells, text );
		std::vector<double> &lines = options.mirrorDecisions.outputLines;
		lines.insert( lines.end(), labels.begin(), labels.end() );
		std::sort( lines.begin(), lines.end() );
		lines.erase( std::unique( lines.begin(), lines.end() ), lines.end() );
		auto run = solvedMirror( options );
		SessionInput const asked = routeAInput();
		BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
		Snapshot const routeA = run->snapshot();
		SessionInput plain = handedBack( *routeA, asked, uniformFaces( cells ), 3, 1.5, 65 );
		for ( auto &entry : plain.species )
			for ( std::vector<double> *list : { &entry.second.maxwellians.front().density.value,
			                                    &entry.second.maxwellians.front().density.derivative } )
				for ( double &one : *list )
					one *= denser;
		// Six times the pressure moves B by more than the default margin.
		plain.held.margin = 0.5;
		double const least = leastField( *routeA );
		for ( double const tilt : { 0.0, 1.5*least, -0.3*least } )
		{
			BOOST_TEST_REQUIRE( run->resolve( asCells( plain, tilt, least ), routeA ) == meq::Solved, "tilt " << tilt );
			Snapshot const answer = run->snapshot();
			double low = 0.0, high = 0.0;
			for ( EquilibriumSnapshot::HeldLine const &line : answer->heldLines )
			{
				low = std::min( low, line.deltaLow );
				high = std::max( high, line.deltaHigh );
			}
			char what[ 160 ];
			std::snprintf( what, sizeof what, "k = %d, tilt %+.3f T, Delta in [ %.3e, %.3e ], the band's lines against the traced", order,
			               tilt, low, high );
			BOOST_TEST( std::max( -low, high ) > ( tilt == 0.0 ? -1.0 : 5.0e-3 ) );
			meq::MirrorGeometry const traced = run->extractedMirrorGeometry();
			meq::MirrorGeometry band = *answer->outputMirror;
			band.lines.clear();
			for ( meq::MirrorFieldLine const &line : traced.lines )
				band.lines.push_back( answer->outputMirror->lines[ lineAt( *answer, line.normalisedFlux ) ] );
			gaps[ tilt/least ].push_back( meq::tests::slotsApart( band, traced, what ) );
			std::map<std::string, double> const &gap = gaps.at( tilt/least ).back();
			double const delta = std::max( -low, high );
			// dB/dpsi at fixed s, summed across the lines between two of
			// them, is the change of B: the solved field's roughness from
			// line to line averages out of it.
			{
				std::vector<meq::MirrorFieldLine> const &family = answer->outputMirror->lines;
				std::size_t const from = lineAt( *answer, 0.25 ), to = lineAt( *answer, 0.75 );
				double const span = answer->psiBoundary - answer->psiInner;
				double miss = 0.0, size = 0.0;
				for ( std::size_t j = 0; j < answer->outputMirror->s.size(); ++j )
				{
					double sum = 0.0;
					for ( std::size_t l = from; l < to; ++l )
						sum += 0.5*span*( family[ l + 1 ].normalisedFlux - family[ l ].normalisedFlux )
						       *( family[ l + 1 ].fieldPrime[ j ] + family[ l ].fieldPrime[ j ] );
					double const change = family[ to ].field[ j ] - family[ from ].field[ j ];
					miss = std::max( miss, std::abs( sum - change ) );
					size = std::max( size, std::abs( change ) );
				}
				std::printf( "    dB/dpsi summed over half the plasma misses B's change by %.3e of its largest\n", miss/size );
				// Delta left out of the slope misses by 3.5 of itself or more.
				if ( order == 3 && tilt != 0.0 )
					BOOST_TEST( miss < delta*size );
			}
			if ( order == 3 && tilt != 0.0 )
			{
				BOOST_TEST( gap.at( "R" ) < 5.0e-3*delta );
				BOOST_TEST( gap.at( "B" ) < 5.0e-2*delta );
			}
			for ( meq::MirrorFieldLine const &line : answer->mirror->lines )
				BOOST_TEST( ( line.status & meq::MirrorNotOneWell ) == 0, "the line at " << line.normalisedFlux << " has not one well" );
		}
	}
	for ( auto const &[ tilt, pair ] : gaps )
		for ( auto const &[ slot, gap ] : pair.back() )
			BOOST_TEST( gap < 0.6*pair.front().at( slot ), slot << " at tilt " << tilt << " does not close with the degree" );
}

/*
 * AN ANISOTROPIC ANSWER SAYS WHAT IT IS. A bi-Maxwellian's pressures, densities,
 * Delta and mirror margin are closed forms in N, T, phi, omega and the file's
 * own B, so the .nc's grid is checked at every node in the plasma; and the
 * lines' extremes are the grid's.
 */
BOOST_AUTO_TEST_CASE( aBiMaxwellianIsItsClosedFormInTheFileAndOnTheLines )
{
	int const cells = 16;
	auto run = solvedMirror( mirrorAtNodes( cells ) );
	SessionInput const asked = routeAInput();
	BOOST_TEST_REQUIRE( run->resolve( asked ) == meq::Solved );
	Snapshot const routeA = run->snapshot();
	SessionInput const plain = handedBack( *routeA, asked, uniformFaces( cells ), 3, 1.5, 65 );
	std::vector<meq::HeldIdentity> named;
	for ( auto const &one : plain.species )
		named.push_back( { one.first, gf1Masses.at( one.first ), gf1Charges.at( one.first )*charge } );
	meq::DistributionPressure const isotropic( meq::heldPlasma( plain, named ) );
	double const least = leastField( *routeA );
	struct Cell
	{
		double tilt;
		std::size_t fieldNodes, potentialNodes;
	};
	std::map<std::string, double> coarse;
	for ( Cell const &cell : { Cell{ 0.4*least, 17, 9 }, Cell{ 0.4*least, 33, 17 }, Cell{ -0.1*least, 17, 9 } } )
	{
		double const tilt = cell.tilt;
		SessionInput stated = asCells( plain, tilt, least );
		stated.held.fieldNodes = cell.fieldNodes;
		stated.held.potentialNodes = cell.potentialNodes;
		BOOST_TEST_REQUIRE( run->resolve( stated, routeA ) == meq::Solved );
		Snapshot const answer = run->snapshot();
		BOOST_TEST_REQUIRE( run->write() == meq::Solved );
		std::shared_ptr<meq::Dataset const> const file = run->dataset();
		auto const grid = [ & ]( std::string const &name ) -> std::vector<double> const &
		{
			meq::DatasetVariable const *const found = file->variable( name );
			BOOST_TEST_REQUIRE( found != nullptr, "the .nc has no " << name );
			return std::get<std::vector<double>>( found->values );
		};
		std::vector<double> const &R = grid( "R" ), &Z = grid( "Z" ), &psi = grid( "psi" ), &bR = grid( "B_R" ), &bZ = grid( "B_Z" );
		std::vector<double> const &delta = grid( "delta" ), &margin = grid( "mirror_margin" ), &along = grid( "p_par" ),
			&across = grid( "p_perp" ), &potentialEnergy = grid( "e_phi_0" );
		meq::TransportCells const nodes( uniformFaces( cells ), 3 );
		auto const at = [ & ]( BandProfile const &one, double x )
		{
			return nodes.evaluate( { one.value, one.derivative }, x ).value;
		};
		double const mu0 = 1.2566370614359173e-06;
		std::map<std::string, double> miss, size;
		auto const compare = [ & ]( std::string const &what, double found, double wanted )
		{
			miss[ what ] = std::max( miss[ what ], std::abs( found - wanted ) );
			size[ what ] = std::max( size[ what ], std::abs( wanted ) );
		};
		double low = 0.0, high = 0.0, leastMargin = std::numeric_limits<double>::infinity();
		std::size_t inPlasma = 0;
		for ( std::size_t j = 0; j < Z.size(); ++j )
			for ( std::size_t i = 0; i < R.size(); ++i )
			{
				std::size_t const node = j*R.size() + i;
				if ( !std::isfinite( along[ node ] ) || std::abs( Z[ j ] ) > 1.5 )
					continue;
				++inPlasma;
				double const x = ( psi[ node ] - answer->psiInner )/( answer->psiBoundary - answer->psiInner );
				double const B = std::hypot( bR[ node ], bZ[ node ] ), omega = at( plain.held.rotation, x );
				double const middle = at( plain.held.midplaneRadius, x );
				double parallel = 0.0;
				for ( auto const &entry : plain.species )
				{
					bool const electron = entry.first == "electron";
					double const T = at( entry.second.maxwellians.front().temperature, x );
					double const U = ( electron ? -1.0 : 1.0 )*potentialEnergy[ node ]
						- 0.5*( electron ? electronMass : deuteronMass )*omega*omega*( R[ i ]*R[ i ] - middle*middle );
					double const maxwellian = at( entry.second.maxwellians.front().density, x )*std::exp( -U/T );
					if ( std::abs( Z[ j ] ) < fieldPeak )
						compare( "n_" + entry.first, grid( "n_" + entry.first )[ node ], maxwellian*( 1.0 + tilt/B ) );
					parallel += maxwellian*T;
				}
				compare( "p_par", along[ node ], parallel*( 1.0 + tilt/B ) );
				compare( "p_perp", across[ node ], parallel*( 1.0 + 2.0*tilt/B ) );
				compare( "delta", delta[ node ], -mu0*parallel*tilt/( B*B*B ) );
				compare( "mirror margin", 1.0 - margin[ node ], 2.0*mu0*parallel*tilt/( B*B*B ) );
				low = std::min( low, delta[ node ] );
				high = std::max( high, delta[ node ] );
				leastMargin = std::min( leastMargin, margin[ node ] );
			}
		BOOST_TEST( inPlasma > 500u );
		std::printf( "\n  a bi-Maxwellian, tilt %+.3f T, its table on %zu fields and %zu energies: Delta in [ %.3e, %.3e ] on %zu "
		             "nodes; from the closed form\n", tilt, cell.fieldNodes, cell.potentialNodes, low, high, inPlasma );
		for ( auto const &one : miss )
		{
			// The densities and pressures to what the transport cells carry, of
			// their largest. Delta and the margin are the table's first and
			// second slopes in B, against limits that are one.
			bool const slope = one.first == "delta" || one.first == "mirror margin";
			double const found = slope ? one.second : one.second/size[ one.first ];
			double const bound = one.first == "delta" ? 1.0e-6 : one.first == "mirror margin" ? 3.0e-5 : 1.0e-4;
			std::printf( "    %-14s %.3e%s\n", one.first.c_str(), found, slope ? "" : " of its largest" );
			BOOST_TEST( found < bound, one.first << " misses its closed form by " << found );
			if ( slope && coarse.count( one.first ) == 0 )
				coarse[ one.first ] = found;
			else if ( slope && tilt > 0.0 )
				BOOST_TEST( found < 0.35*coarse.at( one.first ), one.first << " does not fall with the table's nodes" );
		}

		double lineLow = 0.0, lineHigh = 0.0, lineMargin = std::numeric_limits<double>::infinity(), charged = 0.0;
		for ( EquilibriumSnapshot::HeldLine const &line : answer->heldLines )
		{
			lineLow = std::min( lineLow, line.deltaLow );
			lineHigh = std::max( lineHigh, line.deltaHigh );
			lineMargin = std::min( lineMargin, line.mirrorMargin );
			charged = std::max( charged, line.residualCharge );
		}
		std::printf( "    the lines' Delta in [ %.3e, %.3e ], least margin %.6f and the grid's %.6f, charge at most %.3e\n", lineLow,
		             lineHigh, lineMargin, leastMargin, charged );
		// Each line's extremes are the closed form's at that line's own points,
		// the Maxwellians' pressure being theirs and no table's.
		double lineMiss = 0.0, marginMiss = 0.0;
		for ( EquilibriumSnapshot::HeldLine const &said : answer->heldLines )
		{
			meq::MirrorFieldLine const &line = answer->outputMirror->lines[ lineAt( *answer, said.psiN ) ];
			double least = std::numeric_limits<double>::infinity(), most = -least, stiffness = least;
			for ( std::size_t j = 0; j < line.radius.size(); ++j )
			{
				double const B = line.field[ j ];
				double parallel = 0.0;
				for ( std::size_t i = 0; i < named.size(); ++i )
					parallel += isotropic.species( i, said.psiN, line.radius[ j ], line.z[ j ], B ).parallel;
				double const wanted = -mu0*parallel*tilt/( B*B*B );
				least = std::min( least, wanted );
				most = std::max( most, wanted );
				stiffness = std::min( stiffness, 1.0 + 2.0*wanted );
			}
			lineMiss = std::max( { lineMiss, std::abs( said.deltaLow - least ), std::abs( said.deltaHigh - most ) } );
			marginMiss = std::max( marginMiss, std::abs( said.mirrorMargin - stiffness ) );
		}
		std::printf( "    from the closed form on the lines: Delta %.3e, the margin %.3e\n", lineMiss, marginMiss );
		BOOST_TEST( lineMiss < 1.0e-6 );
		BOOST_TEST( marginMiss < 3.0e-5 );
		auto const attribute = [ & ]( char const *name )
		{
			meq::DatasetAttribute const *const found = file->attribute( name );
			BOOST_TEST_REQUIRE( found != nullptr, "the .nc has no attribute " << name );
			return std::get<std::vector<double>>( found->value ).front();
		};
		BOOST_TEST( attribute( "least_mirror_margin" ) == lineMargin );
		BOOST_TEST( attribute( "least_firehose_margin" ) == 1.0 - std::max_element( answer->heldLines.begin(), answer->heldLines.end(),
			[]( auto const &a, auto const &b ) { return a.deltaHigh < b.deltaHigh; } )->deltaHigh );
		BOOST_TEST( grid( "held_delta_low" ).size() == answer->heldLines.size() );
	}
}
#endif
