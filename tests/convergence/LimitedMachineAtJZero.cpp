/*
 * THE LIMITED MACHINE AT j = 0 ON THE CUT RULE, UNDER REFINEMENT
 * (EDGE-NEWTON-PLAN.md CE-7, MEQ's own half).
 *
 * examples/limited-tokamak.toml is FB-6's limited circular machine, freegs4e's
 * H_limited_circular: vertical-field coils only, so no X-point in range, and
 * psi_bnd the flux at the limiter point the file names
 * (LimiterConstraint::ExactPoint), as the driver solves it. Its profiles go as
 * Psi^2 (j = 2); each of p' and g g' is raised by a pedestal, a fraction of
 * its own value at Psi = 1/2 (meqtest::completeMachine(), M-443), so the
 * source does not vanish at the edge: j = 0. The same pedestals as the
 * diverted machine's refinement study, 0.02 and 0.03 (M-683), so the two
 * line up, and the machine's own profiles (pedestal 0) as the j >= 1
 * control.
 *
 * The bordered Newton as production runs it: psi_ax at the located axis,
 * psi_bnd at the limiter point, the plasma current prescribed, the exterior
 * expansion's coefficients beside them, on the exact cut rule. Through the
 * library, as CutBorderJacobian's diverted machine is: the driver refuses
 * CutRule = true for a tokamak until CE-5.
 *
 * THE LADDER. The shipped mesh at j >= 1 from the file's guess, continued in
 * the pedestal on that mesh in stages of 0.01, each stage warm from the last;
 * then each uniform refinement from the one below, warm, its potential
 * carried across by meq::FieldTransfer with psi_bnd and the scale, as
 * M-683's ladder is. The differences between neighbouring levels' psi_ax,
 * psi_b and scale, and each pair's order, against the fixed-mesh target
 * min( k+1, j+1.5 ) (EDGE-NEWTON-PLAN.md section 0).
 */

#define BOOST_TEST_MODULE LimitedMachineAtJZero
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "DivertedMachine.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/WarmStart.hpp"

namespace
{
	/// The limited machine at @a refinements uniform refinements of its
	/// shipped mesh, degree @a degree, with @a pedestal on each profile, on
	/// the exact cut rule, psi_bnd at the file's limiter point.
	std::unique_ptr< meqtest::Machine > limitedMachine( int refinements, double pedestal, int degree )
	{
		auto m = std::make_unique< meqtest::Machine >(
			meqtest::buildMachine( refinements, meqtest::limitedMachineFile ) );
		meqtest::completeMachine( *m, pedestal, degree );
		m->solver->setBoundaryFluxPoint( m->limiterR, m->limiterZ );
		// MEQ_CUT_RULE=0: the control, the fixed rule, for an instrument run.
		meq::CutPlasmaEdge cut;
		cut.enabled = std::getenv( "MEQ_CUT_RULE" ) == nullptr || std::string( std::getenv( "MEQ_CUT_RULE" ) ) != "0";
		m->solver->setCutPlasmaEdge( cut );
		return m;
	}

	std::string solveOf( meqtest::Machine &m )
	{
		try
		{
			m.solver->solve();
		}
		catch ( std::exception const &failed )
		{
			return failed.what();
		}
		return "";
	}

	/// Solve @a m from @a from's answer: the whole state when the two share a
	/// mesh, the potential carried by meq::FieldTransfer when they do not; and
	/// psi_bnd and the scale in both cases.
	std::string solveFrom( meqtest::Machine &m, meqtest::Machine &from )
	{
		if ( m.sub->GetNE() == from.sub->GetNE() )
			m.solver->setInitialState( from.solver->state(), from.solver->exteriorCoefficients() );
		else
		{
			meq::FieldTransfer transfer( *from.sub );
			transfer.transfer( from.solver->potential(), m.zero, *m.carried );
			m.solver->setInitialGuess( *m.carried );
		}
		m.solver->setBoundaryFluxInitial( from.solver->psiBoundary() );
		m.solver->setPlasmaCurrentScaleInitial( from.solver->plasmaCurrentScale() );
		return solveOf( m );
	}

	/// One solve's outcome, as the ladder reads and prints it.
	struct Level
	{
		int elements = 0;
		bool converged = false;
		std::string failure;
		std::size_t steps = 0;
		int longestCrawl = 0;
		int linearTailSteps = 0;
		bool meritFalls = true;
		double axis = 0.0, boundary = 0.0, scale = 0.0, axisR = 0.0, axisZ = 0.0;
	};

	Level levelOf( meqtest::Machine &m, std::string const &failure )
	{
		Level l;
		l.elements = m.sub->GetNE();
		l.converged = failure.empty();
		l.failure = failure;
		l.steps = m.solver->borderSteps().size();
		l.longestCrawl = m.solver->longestCrawl();
		l.linearTailSteps = m.solver->linearTail().steps;
		std::vector< double > const &merit = m.solver->newtonResiduals();
		for ( std::size_t i = 1; i < merit.size(); ++i )
			if ( !( merit[ i ] < merit[ i - 1 ] ) )
				l.meritFalls = false;
		l.axis = m.solver->psiAxis();
		l.boundary = m.solver->psiBoundary();
		l.scale = m.solver->plasmaCurrentScale();
		l.axisR = m.solver->axisR();
		l.axisZ = m.solver->axisZ();
		return l;
	}

	void printLevel( char const *label, Level const &l, meqtest::Machine &m )
	{
		std::printf( "    %-16s %6d elements: %s in %zu, longest crawl %d, linear tail %d, merit %s; psi_ax %.12e, "
		             "psi_b %.12e, scale %.12e, axis ( %.5f, %.5f )\n", label, l.elements,
		             l.converged ? "converged" : l.failure.substr( 0, 160 ).c_str(), l.steps, l.longestCrawl,
		             l.linearTailSteps, l.meritFalls ? "falling" : "NOT FALLING", l.axis, l.boundary, l.scale, l.axisR,
		             l.axisZ );
		std::printf( "      merit   " );
		for ( double v : m.solver->newtonResiduals() )
			std::printf( " %.2e", v );
		std::printf( "\n      field   " );
		for ( auto const &s : m.solver->borderSteps() )
			std::printf( " %.2e", s.fieldNorm );
		std::printf( "\n      axis    " );
		for ( auto const &s : m.solver->borderSteps() )
			std::printf( " %.2e", s.axis );
		std::printf( "\n      boundary" );
		for ( auto const &s : m.solver->borderSteps() )
			std::printf( " %.2e", s.boundary );
		std::printf( "\n      current " );
		for ( auto const &s : m.solver->borderSteps() )
			std::printf( " %.2e", s.current );
		std::printf( "\n      damping " );
		for ( auto const &s : m.solver->borderSteps() )
			std::printf( " %.2e", s.damping );
		std::printf( "\n" );
		std::fflush( stdout );
	}

	/// One pedestal's ladder at one degree.
	struct Ladder
	{
		int degree = 0;
		double pedestal = 0.0;
		std::vector< Level > stages;
		std::vector< Level > levels;
		/// The differences' pair orders per quantity: psi_ax, psi_b, scale.
		std::vector< double > orders[ 3 ];
	};

	/// The pedestals' ladders at @a degree: the cold j >= 1 solve on the
	/// shipped mesh, the continuation in stages of @a stage to the largest
	/// pedestal asked for, and each pedestal's levels to @a finest
	/// refinements. A ladder stops at the first stage or level that does not
	/// converge, and says so.
	std::vector< Ladder > ladders( int degree, std::vector< double > const &pedestals, int finest, double stage )
	{
		std::printf( "\n  the limited machine at k = %d on the cut rule\n", degree );
		std::vector< std::unique_ptr< meqtest::Machine > > stages;
		std::vector< Level > stageLevels;
		auto cold = limitedMachine( 0, 0.0, degree );
		std::string failure = solveOf( *cold );
		stageLevels.push_back( levelOf( *cold, failure ) );
		printLevel( "pedestal 0.000", stageLevels.back(), *cold );
		BOOST_TEST_REQUIRE( failure.empty(), "k = " << degree << ": the cold j >= 1 solve on the shipped mesh: "
		                    << failure );
		stages.push_back( std::move( cold ) );
		double const top = *std::max_element( pedestals.begin(), pedestals.end() );
		int const count = static_cast< int >( std::lround( top/stage ) );
		for ( int i = 1; i <= count; ++i )
		{
			auto m = limitedMachine( 0, stage*i, degree );
			failure = solveFrom( *m, *stages.back() );
			char label[ 32 ];
			std::snprintf( label, sizeof label, "pedestal %.3f", stage*i );
			stageLevels.push_back( levelOf( *m, failure ) );
			printLevel( label, stageLevels.back(), *m );
			BOOST_TEST_REQUIRE( failure.empty(), "k = " << degree << ", " << label << ", warm from the stage below: "
			                    << failure );
			stages.push_back( std::move( m ) );
		}

		std::vector< Ladder > out;
		for ( double const pedestal : pedestals )
		{
			Ladder ladder;
			ladder.degree = degree;
			ladder.pedestal = pedestal;
			std::size_t const index = static_cast< std::size_t >( std::lround( pedestal/stage ) );
			ladder.stages.assign( stageLevels.begin(), stageLevels.begin() + static_cast< long >( index ) + 1 );
			meqtest::Machine *below = stages[ index ].get();
			std::printf( "\n  k = %d, pedestal %.3f under refinement\n", degree, pedestal );
			ladder.levels.push_back( stageLevels[ index ] );
			printLevel( "level 0", ladder.levels.back(), *below );
			std::unique_ptr< meqtest::Machine > kept;
			for ( int refinements = 1; refinements <= finest; ++refinements )
			{
				auto m = limitedMachine( refinements, pedestal, degree );
				std::string const level = solveFrom( *m, *below );
				char label[ 32 ];
				std::snprintf( label, sizeof label, "level %d", refinements );
				Level const l = levelOf( *m, level );
				printLevel( label, l, *m );
				if ( !level.empty() )
				{
					ladder.levels.push_back( l );
					break;
				}
				ladder.levels.push_back( l );
				// Only the level below is needed from here.
				kept = std::move( m );
				below = kept.get();
			}
			double Level::*const fields[ 3 ] = { &Level::axis, &Level::boundary, &Level::scale };
			char const *names[ 3 ] = { "psi_ax", "psi_b", "the scale" };
			std::size_t converged = 0;
			while ( converged < ladder.levels.size() && ladder.levels[ converged ].converged )
				++converged;
			double const target = std::min( degree + 1.0, ( pedestal == 0.0 ? 2.0 : 0.0 ) + 1.5 );
			std::printf( "    k = %d, pedestal %.3f, the target min( k+1, j+1.5 ) = %.1f\n", degree, pedestal, target );
			for ( int q = 0; q < 3; ++q )
			{
				std::vector< double > differences;
				for ( std::size_t i = 1; i < converged; ++i )
					differences.push_back( ladder.levels[ i ].*fields[ q ] - ladder.levels[ i - 1 ].*fields[ q ] );
				for ( std::size_t i = 1; i < differences.size(); ++i )
					ladder.orders[ q ].push_back( std::log2( std::abs( differences[ i - 1 ]/differences[ i ] ) ) );
				std::printf( "      %-9s differences", names[ q ] );
				for ( double d : differences )
					std::printf( " %+.3e", d );
				std::printf( "; pair orders" );
				for ( double o : ladder.orders[ q ] )
					std::printf( " %.2f", o );
				std::printf( "\n" );
			}
			std::fflush( stdout );
			out.push_back( ladder );
		}
		return out;
	}

	std::vector< double > listFromEnvironment( char const *name, char const *fallback )
	{
		std::vector< double > out;
		std::stringstream list( std::getenv( name ) ? std::getenv( name ) : fallback );
		std::string one;
		while ( std::getline( list, one, ';' ) )
			out.push_back( std::atof( one.c_str() ) );
		return out;
	}
}

/// A REQUESTED MODE MUST CONVERGE: THE LIMITED MACHINE AT j = 0 ON THE CUT
/// RULE UNDER REFINEMENT, k = 2, at pedestals 0.02 and 0.03, the diverted
/// machine's (CutBorderJacobian's theDivertedMachineAtJZeroConvergesUnderRefinement,
/// M-683) on a machine with no X-point. The ladder above, to 105924 elements
/// (peak 3.8 GB). Asserted: every stage and level converges with no crawl
/// and its merit falling at every step, every warm level within a bounded
/// step count, and the finest pair of neighbouring levels' differences in
/// psi_ax, psi_b and the scale at an order of at least the fixed-mesh target
/// min( k+1, j+1.5 ) less the suite's pair slack, 0.30, so 1.2, on the
/// finest pair only. Measured 1.95 to 4.61 (M-750); psi_ax's and the
/// scale's differences change sign from one pair to the next, so the ladder
/// is not yet in its asymptotic range and the orders above the target are
/// not a rate. Not asserted, and open (TODO, *The limited machine at j = 0*):
/// k = 3, where psi_b's differences grow on the third level at j = 0 and at
/// j >= 1 alike, on the cut rule and on the fixed rule alike (M-751).
BOOST_AUTO_TEST_CASE( theLimitedMachineAtJZeroConvergesUnderRefinement )
{
	int const j = 0;
	int const degree = 2;
	double const pairSlack = 0.30;
	double const floorOrder = std::min( degree + 1.0, j + 1.5 ) - pairSlack;
	// 105924 elements, the finest level within 8 GB at k = 2 (3.8 GB).
	int const finest = 3;
	// A warm level from its neighbour's answer; measured 4 or 5 (M-750).
	std::size_t const stepBound = 8;
	for ( Ladder const &ladder : ladders( degree, { 0.02, 0.03 }, finest, 0.01 ) )
	{
		auto const check = [ & ]( Level const &l, bool warmLevel )
		{
			BOOST_TEST( l.converged, "pedestal " << ladder.pedestal << ", " << l.elements << " elements: " << l.failure );
			BOOST_TEST( l.longestCrawl == 0, "pedestal " << ladder.pedestal << ", " << l.elements
			            << " elements: the solve crawled " << l.longestCrawl << " steps" );
			BOOST_TEST( l.meritFalls, "pedestal " << ladder.pedestal << ", " << l.elements
			            << " elements: a step raised the merit" );
			if ( warmLevel )
				BOOST_TEST( l.steps <= stepBound, "pedestal " << ladder.pedestal << ", " << l.elements << " elements: "
				            << l.steps << " steps, above " << stepBound );
		};
		for ( Level const &l : ladder.stages )
			check( l, false );
		for ( std::size_t i = 1; i < ladder.levels.size(); ++i )
			check( ladder.levels[ i ], true );
		BOOST_TEST_REQUIRE( ladder.levels.size() == static_cast< std::size_t >( finest ) + 1,
		                    "pedestal " << ladder.pedestal << ": the ladder stopped at "
		                    << ladder.levels.back().elements << " elements: " << ladder.levels.back().failure );
		char const *names[ 3 ] = { "psi_ax", "psi_b", "the scale" };
		for ( int q = 0; q < 3; ++q )
		{
			BOOST_TEST_REQUIRE( !ladder.orders[ q ].empty() );
			BOOST_TEST( ladder.orders[ q ].back() >= floorOrder, "the limited machine at j = 0, k = " << degree
			            << ", pedestal " << ladder.pedestal << ": " << names[ q ] << "'s finest pair converges at "
			            << ladder.orders[ q ].back() << ", short of " << floorOrder << " (min( k+1, j+1.5 ) less the "
			            "pair slack " << pairSlack << "). A requested mode must converge with h" );
		}
	}
}

/// THE LIMITED MACHINE AT j = 0 UNDER REFINEMENT: an instrument, run by name,
/// for MEASUREMENTS.md. Nothing is asserted but that each stage reaches its
/// root. MEQ_DEGREES ("2") sets k; MEQ_PEDESTALS ("0;0.02;0.03") which
/// pedestals, 0 the j >= 1 control; MEQ_REFINEMENTS (default 3) the finest
/// level; MEQ_CUT_RULE=0 the fixed rule instead of the cut rule.
BOOST_AUTO_TEST_CASE( theLimitedMachineUnderRefinementAtJZero, * boost::unit_test::disabled() )
{
	std::vector< double > const degrees = listFromEnvironment( "MEQ_DEGREES", "2" );
	std::vector< double > const pedestals = listFromEnvironment( "MEQ_PEDESTALS", "0;0.02;0.03" );
	int const finest = std::getenv( "MEQ_REFINEMENTS" ) ? std::atoi( std::getenv( "MEQ_REFINEMENTS" ) ) : 3;
	for ( double const degree : degrees )
		ladders( static_cast< int >( degree ), pedestals, finest, 0.01 );
}
