#define BOOST_TEST_MODULE RunSession
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <regex>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

#include <omp.h>
#include <time.h>

#include "meq/Accuracy.hpp"
#include "meq/ContentSource.hpp"
#include "meq/EquilibriumSnapshot.hpp"
#include "meq/InverseBand.hpp"
#include "meq/MirrorGeometry.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Run.hpp"

#include "SessionCases.hpp"
#include "SourceTree.hpp"

/*
 * THE SESSION -- MANTA-EQUILIBRIUM-PLAN.md section 4.1: meq::Run::resolve()
 * and meq::EquilibriumSnapshot.
 *
 * A transport code calls an equilibrium hundreds of times a transient with
 * tables that move a little each time, keeps several answers at once, and
 * pins its own Newton to the equilibrium being a deterministic function of
 * the input and the warm start. These are its contract, case by case, on
 * examples/rotating-normalised.toml -- RotatingSource, the source MaNTA's
 * tables feed -- and each is what PYTHON-PLAN.md's PY-3 asserts of the
 * file-restart route, made of the in-memory one:
 *
 *   - an unchanged resolve is the answer in no Newton step, to the bit;
 *   - a changed table resolves warm to the cold solve of the same tables;
 *   - a resolve IS the .nc restart of the same tables, to the bit;
 *   - a failed resolve leaves the run as it was, and it resolves after;
 *   - the answer depends on the tables and the warm start and on nothing
 *     else the run holds, and a snapshot is a value;
 *   - what a session cannot restart on is refused, with the run untouched.
 *
 * And the same of the rotating mirror (the suite `mirror`,
 * MANTA-EQUILIBRIUM-PLAN.md section 8.4, MC-0 and MC-1): a box, both labels
 * border unknowns of the one bordered Newton, at k = 2 and 3, on the cut rule
 * and off it; and its open field lines at a transport code's labels, frozen
 * per session.
 */
namespace
{
	std::string const rotating = meq::test::sourcePath( "examples/rotating-normalised.toml" );

	/// rotating-normalised's constant Omega as a table, in Psi, across the
	/// range its own density table covers.
	meq::ProfileTable omega( double value )
	{
		meq::ProfileTable table;
		table.abscissa = meq::ProfileAbscissa::Psi;
		table.knots = { meq::Knot{ -0.5, value, 0.0 }, meq::Knot{ 1.5, value, 0.0 } };
		return table;
	}

	std::unique_ptr<meq::Run> prepared( std::string const &config,
	                                    meq::ProfileTables const &profiles = {},
	                                    std::string const &restart = "" )
	{
		meq::RunOptions options;
		options.configPath = config;
		options.profiles = profiles;
		options.restartFrom = restart;
		options.version = "RunSession";
		// Every case below compares one solve with another to the bit (a
		// resolve, a file restart, a reused solver), so in PARDISO's
		// reproducible mode: threaded, its bits move from run to run
		// (ReproducibleTrace.hpp, M-620).
		options.traceSolverReproducible = meq::tests::reproducibleTraceThreads;
		auto run = std::make_unique<meq::Run>( options );
		BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
		return run;
	}

	std::unique_ptr<meq::Run> solved( std::string const &config,
	                                  meq::ProfileTables const &profiles = {},
	                                  std::string const &restart = "" )
	{
		auto run = prepared( config, profiles, restart );
		BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
		return run;
	}

	bool sameBits( std::vector<double> const &a, std::vector<double> const &b )
	{
		return a.size() == b.size()
		       && std::memcmp( a.data(), b.data(), a.size()*sizeof( double ) ) == 0;
	}

	/// max |a - b| over max |b|.
	double relativeGap( std::vector<double> const &a, std::vector<double> const &b )
	{
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		double gap = 0.0, scale = 0.0;
		for ( std::size_t i = 0; i < a.size(); ++i )
		{
			gap = std::max( gap, std::abs( a[ i ] - b[ i ] ) );
			scale = std::max( scale, std::abs( b[ i ] ) );
		}
		return gap/scale;
	}

	/// relativeGap() over one block of two states, [ begin, end ), against
	/// that block's own largest value.
	double blockGap( std::vector<double> const &a, std::vector<double> const &b,
	                 std::size_t begin, std::size_t end )
	{
		BOOST_TEST_REQUIRE( ( begin < end && end <= a.size() && a.size() == b.size() ) );
		return relativeGap( std::vector<double>( a.begin() + begin, a.begin() + end ),
		                    std::vector<double>( b.begin() + begin, b.begin() + end ) );
	}

	/// Every variable of two datasets, byte for byte, and every global
	/// attribute but those saying how long a phase took or which binary ran.
	void requireSameDataset( meq::Dataset const &a, meq::Dataset const &b )
	{
		BOOST_TEST_REQUIRE( a.variables().size() == b.variables().size() );
		for ( std::size_t i = 0; i < a.variables().size(); ++i )
		{
			meq::DatasetVariable const &x = a.variables()[ i ];
			meq::DatasetVariable const &y = b.variables()[ i ];
			BOOST_TEST_REQUIRE( x.name == y.name );
			bool same = x.values.index() == y.values.index();
			if ( same && std::holds_alternative<std::vector<double>>( x.values ) )
				same = sameBits( std::get<std::vector<double>>( x.values ),
				                 std::get<std::vector<double>>( y.values ) );
			else if ( same )
				same = x.values == y.values;
			BOOST_TEST( same, "variable " << x.name << " differs" );
		}
		auto timing = []( std::string const &name )
		{
			return name.find( "seconds" ) != std::string::npos
			       || name.find( "time" ) != std::string::npos
			       || name == "meq_version" || name == "history";
		};
		BOOST_TEST_REQUIRE( a.attributes().size() == b.attributes().size() );
		for ( std::size_t i = 0; i < a.attributes().size(); ++i )
		{
			meq::DatasetAttribute const &x = a.attributes()[ i ];
			meq::DatasetAttribute const &y = b.attributes()[ i ];
			BOOST_TEST_REQUIRE( x.name == y.name );
			if ( !timing( x.name ) )
				BOOST_TEST( ( x.value == y.value ), "attribute " << x.name << " differs" );
		}
	}

	std::string stem( std::string const &name )
	{
		std::filesystem::create_directories( "RunSession-files" );
		return std::filesystem::absolute( "RunSession-files/" + name ).string();
	}
}

BOOST_AUTO_TEST_CASE( anUnchangedResolveIsTheAnswerInNoNewtonStep )
{
	auto run = solved( rotating );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	BOOST_TEST_REQUIRE( first->family );
	BOOST_TEST( first->sequence == 1u );

	BOOST_TEST_REQUIRE( run->resolve( {} ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const again = run->snapshot();

	BOOST_TEST( again->sequence == 2u );
	BOOST_TEST( again->newtonIterations == 0,
		"an unchanged resolve took " << again->newtonIterations << " Newton steps; "
		"it starts AT the answer, so its first residual is the converged one" );
	BOOST_TEST( sameBits( again->state, first->state ),
		"an unchanged resolve moved the state by " << relativeGap( again->state, first->state ) );
	BOOST_TEST( again->psiAxis == first->psiAxis );
	BOOST_TEST_REQUIRE( again->family );
	BOOST_TEST( again->family->surfaces.size() == first->family->surfaces.size() );
	for ( std::size_t i = 0; i < first->family->surfaces.size(); ++i )
		BOOST_TEST( again->family->surfaces[ i ].vPrime
		            == first->family->surfaces[ i ].vPrime );
}

BOOST_AUTO_TEST_CASE( aChangedTableResolvesWarmToTheColdSolve )
{
	meq::ProfileTables const faster = { { "Omega", omega( 4.4e5 ) } };
	auto run = solved( rotating );
	BOOST_TEST_REQUIRE( run->resolve( faster ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run->snapshot();

	auto cold = solved( rotating, faster );
	std::shared_ptr<meq::EquilibriumSnapshot const> const reference = cold->snapshot();

	double const gap = relativeGap( warm->state, reference->state );
	BOOST_TEST_REQUIRE( ( warm->fluxEnd == reference->fluxEnd
	                      && warm->potentialEnd == reference->potentialEnd ) );
	std::size_t const fluxEnd = reference->fluxEnd, potentialEnd = reference->potentialEnd;
	double const fluxGap = blockGap( warm->state, reference->state, 0, fluxEnd );
	double const potentialGap = blockGap( warm->state, reference->state, fluxEnd, potentialEnd );
	double const traceGap = blockGap( warm->state, reference->state, potentialEnd,
	                                  reference->state.size() );
	std::printf( "\n  Omega 10%% up, warm against cold: %.3e of the state's max, "
	             "psi_ax %.3e apart; Newton %d against %d\n", gap,
	             std::abs( warm->psiAxis - reference->psiAxis )/std::abs( reference->psiAxis ),
	             warm->newtonIterations, reference->newtonIterations );
	std::printf( "  by block, each of its own max: trace %.3e, psi_h %.3e, q_h %.3e\n",
	             traceGap, potentialGap, fluxGap );
	/*
	 * THE WARM RESOLVE IS THE COLD SOLVE TO MEQ's ACCURACY, 5e-7 of each
	 * block's largest value and of psi_ax, in every build: what a warm start
	 * may not cost. Double reads 1e-14 to 1e-15 here. RED IN SINGLE, an
	 * accuracy defect the single-parity campaign owns: the trace (4.9e-7)
	 * and psi_ax (1.8e-7) sit a few eps apart, above 1e-7, and q_h, the
	 * gradient recovered from that trace, about 19 times its gap -- double's
	 * q_h is 13 times its own -- so the whole state, which is q_h's, reads
	 * 9.3e-6 (M-SX-3).
	 */
	BOOST_TEST( traceGap < 5.0e-7,
		"warm and cold differ by " << traceGap << " of the trace's max; in single, open with "
		"the single-parity campaign (M-SX-3)" );
	BOOST_TEST( gap < 5.0e-7,
		"warm and cold differ by " << gap << " of the state's max: trace " << traceGap
		<< ", psi_h " << potentialGap << ", q_h " << fluxGap << ", each of its own max; in "
		"single, q_h's accuracy, open with the single-parity campaign (M-SX-3)" );
	BOOST_TEST( std::abs( warm->psiAxis - reference->psiAxis ) < 5.0e-7*std::abs( reference->psiAxis ),
		"warm and cold psi_ax differ by " << std::abs( warm->psiAxis - reference->psiAxis )/
		std::abs( reference->psiAxis ) << " relative; in single, open with the single-parity "
		"campaign (M-SX-3)" );
	BOOST_TEST( warm->newtonIterations < reference->newtonIterations,
		"the warm resolve took no fewer Newton steps than the cold solve" );
	BOOST_TEST( ( warm->profiles.count( "Omega" ) == 1 ) );
}

BOOST_AUTO_TEST_CASE( aResolveIsTheFileRestartToTheBit )
{
	meq::ProfileTables const faster = { { "Omega", omega( 4.4e5 ) } };

	auto session = solved( rotating );
	BOOST_TEST_REQUIRE( session->writeRestart( stem( "restart-from" ) ) == meq::Solved );
	BOOST_TEST_REQUIRE( session->resolve( faster ) == meq::Solved );

	// PY-3's route: a new run of the same configuration, restarted from the
	// file the last one wrote, with the new tables.
	auto restarted = solved( rotating, faster, stem( "restart-from" ) + ".nc" );

	std::shared_ptr<meq::EquilibriumSnapshot const> const a = session->snapshot();
	std::shared_ptr<meq::EquilibriumSnapshot const> const b = restarted->snapshot();
	BOOST_TEST( sameBits( a->state, b->state ),
		"the in-memory resolve and the file restart differ by "
		<< relativeGap( a->state, b->state ) << " of the state" );
	BOOST_TEST( a->psiAxis == b->psiAxis );
	BOOST_TEST( a->newtonIterations == b->newtonIterations );
}

/*
 * AND STILL WHEN THE RESOLVE REUSES A SOLVER. From the second resolve on, the
 * first solver of each is the spare -- the solver of the state before --
 * re-bound and reset (Run::Impl::spareSolver): its forms, psi_c and trace
 * analysis are kept and nothing it last solved may reach the answer. Three
 * resolves through other tables first, so the one compared runs on a solver
 * that has solved twice.
 */
BOOST_AUTO_TEST_CASE( aResolveOnAReusedSolverIsTheFileRestartToTheBit )
{
	meq::ProfileTables const faster = { { "Omega", omega( 4.4e5 ) } };

	auto session = solved( rotating );
	for ( double value : { 3.8e5, 4.2e5, 3.9e5 } )
		BOOST_TEST_REQUIRE( session->resolve( { { "Omega", omega( value ) } } ) == meq::Solved );
	BOOST_TEST_REQUIRE( session->writeRestart( stem( "reused-from" ) ) == meq::Solved );
	BOOST_TEST_REQUIRE( session->resolve( faster ) == meq::Solved );

	auto restarted = solved( rotating, faster, stem( "reused-from" ) + ".nc" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const a = session->snapshot();
	std::shared_ptr<meq::EquilibriumSnapshot const> const b = restarted->snapshot();
	BOOST_TEST( sameBits( a->state, b->state ),
		"a resolve on a reused solver and the file restart differ by "
		<< relativeGap( a->state, b->state ) << " of the state: something the reused "
		"solver last solved reached this answer (GradShafranovSolver::resetSolveHistory())" );
	BOOST_TEST( a->psiAxis == b->psiAxis );
	BOOST_TEST( a->newtonIterations == b->newtonIterations );
}

BOOST_AUTO_TEST_CASE( aFailedResolveLeavesTheRunAsItWas )
{
	auto run = solved( rotating );
	std::shared_ptr<meq::EquilibriumSnapshot const> const before = run->snapshot();
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "before" ) ) == meq::Solved );
	std::shared_ptr<meq::Dataset const> const written = run->dataset();

	// Omega at 3e6 does not solve (PythonResolve's failing case).
	int const code = run->resolve( { { "Omega", omega( 3.0e6 ) } } );
	BOOST_TEST_REQUIRE( code != meq::Solved );
	BOOST_TEST( code == meq::SolveFailed );

	BOOST_TEST( run->dataset() == written, "a failed resolve replaced dataset()" );
	BOOST_TEST( run->snapshot() == before,
		"a failed resolve replaced the snapshot the run holds" );
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "after" ) ) == meq::Solved );
	requireSameDataset( *written, *run->dataset() );

	// And it resolves again from there.
	BOOST_TEST_REQUIRE( run->resolve( { { "Omega", omega( 4.4e5 ) } } ) == meq::Solved );
	BOOST_TEST( run->snapshot()->sequence == before->sequence + 1 );

	// AND A FAILURE ON A REUSED SOLVER, the spare now being the first state's:
	// the run is the 4.4e5 state, byte for byte, afterwards.
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "before-reused" ) ) == meq::Solved );
	std::shared_ptr<meq::Dataset const> const second = run->dataset();
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( { { "Omega", omega( 3.0e6 ) } } ) == meq::SolveFailed );
	BOOST_TEST( run->snapshot() == held );
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "after-reused" ) ) == meq::Solved );
	requireSameDataset( *second, *run->dataset() );
	BOOST_TEST_REQUIRE( run->resolve( { { "Omega", omega( 4.0e5 ) } } ) == meq::Solved );
}

BOOST_AUTO_TEST_CASE( theAnswerDependsOnTheTablesAndTheWarmStartAlone )
{
	meq::ProfileTables const one = { { "Omega", omega( 4.4e5 ) } };
	meq::ProfileTables const two = { { "Omega", omega( 3.6e5 ) } };

	auto run = solved( rotating );
	std::shared_ptr<meq::EquilibriumSnapshot const> const start = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( one ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	std::vector<double> const firstState = first->state;

	BOOST_TEST_REQUIRE( run->resolve( two ) == meq::Solved );
	// From the start, with the run now holding another state.
	BOOST_TEST_REQUIRE( run->resolve( one, start ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const repeat = run->snapshot();

	BOOST_TEST( sameBits( repeat->state, firstState ),
		"the same tables from the same warm start differ by "
		<< relativeGap( repeat->state, firstState )
		<< ": the answer depends on the state the run held when it was called" );
	BOOST_TEST( sameBits( first->state, firstState ), "a later resolve changed a snapshot" );
	BOOST_TEST( repeat->sequence == 4u );
}

BOOST_AUTO_TEST_CASE( whatASessionCannotRestartOnIsRefused )
{
	auto unsolved = prepared( rotating );
	BOOST_CHECK_THROW( unsolved->resolve( {} ), std::logic_error );
	BOOST_CHECK_THROW( unsolved->snapshot(), std::logic_error );

	auto one = solved( rotating );
	auto other = solved( rotating );
	BOOST_CHECK_THROW( one->resolve( {}, other->snapshot() ), std::invalid_argument );

	// A table no slot takes is prepare()'s refusal, and the run is untouched.
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = one->snapshot();
	meq::ProfileTable nothing = omega( 1.0 );
	BOOST_TEST( one->resolve( { { "NoSuchSlot", nothing } } ) == meq::ConfigurationError );
	BOOST_TEST( one->snapshot() == held );
	BOOST_TEST( one->resolve( {} ) == meq::Solved );

	// [adaptivity] is not refused: a resolve solves on the mesh the run
	// holds and never remeshes (Run::adapt() does, the mirror suite's).
	auto adaptive = solved( meq::test::sourcePath( "examples/miller-adaptive.toml" ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const adapted = adaptive->snapshot();
	BOOST_TEST_REQUIRE( adaptive->resolve( {} ) == meq::Solved );
	BOOST_TEST( adaptive->snapshot()->mesh == adapted->mesh, "a resolve remeshed" );
	BOOST_TEST( adaptive->snapshot()->state.size() == adapted->state.size() );
	BOOST_TEST( adaptive->writeRestart( stem( "adaptive" ) ) == meq::Solved );
}

/*
 * WHAT A RESOLVE COSTS AGAINST PY-3's FILE RESTART, which pays a whole
 * prepare() -- configuration, mesh, spaces -- and a file each way. Printed,
 * not asserted: no wall time on a shared machine is a measurement
 * (MEASUREMENTS.md M-SESSION-3 reads ratios).
 */
BOOST_AUTO_TEST_CASE( theCostOfAResolveAgainstTheFileRestart )
{
	using Clock = std::chrono::steady_clock;
	auto seconds = []( Clock::time_point from )
	{
		return std::chrono::duration<double>( Clock::now() - from ).count();
	};
	int const repeats = 4;
	auto run = solved( rotating );
	double inMemory = 0.0, viaFile = 0.0;
	for ( int i = 0; i < repeats; ++i )
	{
		meq::ProfileTables const step = { { "Omega", omega( 4.0e5*( 1.0 + 1.0e-3*( i + 1 ) ) ) } };
		// Both from the same state, to the same tables.
		Clock::time_point t0 = Clock::now();
		BOOST_TEST_REQUIRE( run->writeRestart( stem( "cost" ) ) == meq::Solved );
		auto next = solved( rotating, step, stem( "cost" ) + ".nc" );
		viaFile += seconds( t0 );

		t0 = Clock::now();
		BOOST_TEST_REQUIRE( run->resolve( step ) == meq::Solved );
		inMemory += seconds( t0 );
	}
	std::printf( "\n  a 0.1%% Omega step, mean of %d: resolve %.3f s, file restart %.3f s, "
	             "ratio %.2f\n", repeats, inMemory/repeats, viaFile/repeats,
	             viaFile/inMemory );
}

// ===========================================================================
// THE ROTATING MIRROR: MC-0 and MC-1.
// ===========================================================================

#ifdef MEQ_RUN_PATH

BOOST_AUTO_TEST_SUITE( mirror, *boost::unit_test::label( "long" ) )

namespace
{
	using namespace meq::test::session;

	/// What the electron density is multiplied by for a resolve that fails:
	/// ten times the 40 that solves on the whole band (MB-0). The fixed
	/// rule's Newton makes no progress in its 24 steps, and on the cut rule
	/// the labels close in until elements are cut by both.
	double const failingFactor = 400.0;

	struct Variant
	{
		int degree;
		bool cutRule;
	};
	Variant const variants[] = { { 2, true }, { 2, false }, { 3, true }, { 3, false } };

	std::string nameOf( Variant const &v )
	{
		return "k = " + std::to_string( v.degree ) + ( v.cutRule ? ", the cut rule" : ", the fixed rule" );
	}

	/// The step a transport code takes: Omega 1% up.
	meq::ProfileTables changed()
	{
		return { { "Omega", mirrorTable( "Omega", 1.01 ) } };
	}

	/// Every per-line column and every per-node array of a family, in the
	/// file's names.
	std::vector<std::vector<double>> columnsOf( meq::MirrorGeometry const &family )
	{
		std::vector<std::vector<double>> out;
		for ( meq::MirrorLineColumn const &column : meq::mirrorLineColumns() )
		{
			std::vector<double> values;
			for ( meq::MirrorFieldLine const &line : family.lines )
				values.push_back( column.of( line ) );
			out.push_back( values );
		}
		for ( meq::MirrorNodeColumn const &column : meq::mirrorNodeColumns() )
		{
			std::vector<double> values;
			for ( meq::MirrorFieldLine const &line : family.lines )
				values.insert( values.end(), ( line.*column.member ).begin(), ( line.*column.member ).end() );
			out.push_back( values );
		}
		return out;
	}

	/// A transport code's labels in psi_n: MaNTA's x in [ 0, 1 ], the whole
	/// plasma (MIRROR-BAND-PLAN.md MB-0) -- four cells' faces and two Gauss
	/// points in each, both labels among them.
	std::vector<double> transportLabels()
	{
		std::vector<double> x;
		double const g = 0.5/std::sqrt( 3.0 );
		for ( int cell = 0; cell < 4; ++cell )
		{
			x.push_back( 0.25*cell );
			x.push_back( 0.25*( cell + 0.5 - g ) );
			x.push_back( 0.25*( cell + 0.5 + g ) );
		}
		x.push_back( 1.0 );
		return x;
	}
}

/*
 * THE SESSION'S CONTRACT ON THE MIRROR, on each variant from one cold solve:
 *
 *   - a failed resolve leaves the run as it was -- the snapshot, dataset()
 *     and every byte of the restart file -- and it resolves after. The
 *     run's first resolve, so on a fresh solver: a failure leaves no spare;
 *   - an unchanged resolve is the answer in no Newton step, to the bit,
 *     both labels and the open lines included;
 *   - a changed table resolves warm to the cold solve of the same tables,
 *     to MEQ's accuracy, in fewer Newton steps. On a fresh solver, the
 *     spare released, as the first resolve after a solve is.
 */
BOOST_AUTO_TEST_CASE( anUnchangedAFailedAndAChangedResolve )
{
	std::printf( "\n  THE MIRROR: Omega 1%% up, the warm resolve against the cold solve\n" );
	for ( Variant const &v : variants )
	{
		BOOST_TEST_CONTEXT( nameOf( v ) )
		{
			std::string const text = mirrorText( v.degree, v.cutRule );
			auto run = solvedMirror( mirrorOptions( text ) );
			std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
			BOOST_TEST_REQUIRE( first->hasPsiInner, "a box's snapshot carries psi_inner" );
			BOOST_TEST( first->electrodeR == 0.1 );
			BOOST_TEST( first->electrodeZ == 0.0 );
			BOOST_TEST( first->psiAxis == 0.0, "a box has no psi_ax; its inner label is psi_inner" );
			BOOST_TEST( first->psiBoundaryIsUnknown );
			BOOST_TEST_REQUIRE( first->mirror, "a box's snapshot carries its open field lines" );
			BOOST_TEST( first->mirrorDecisions.complete() );

			// A FAILED RESOLVE LEAVES THE RUN AS IT WAS: the electron
			// density so far up does not solve.
			std::string const tag = "mirror-k" + std::to_string( v.degree ) + ( v.cutRule ? "c" : "f" );
			BOOST_TEST_REQUIRE( run->writeRestart( stem( tag + "-before" ) ) == meq::Solved );
			std::shared_ptr<meq::Dataset const> const written = run->dataset();
			int const code = run->resolve( { { "species.electron.Density",
			                                   mirrorTable( "species.electron.Density", failingFactor ) } } );
			BOOST_TEST_REQUIRE( code != meq::Solved );
			BOOST_TEST( code == meq::SolveFailed );
			BOOST_TEST( run->dataset() == written, "a failed resolve replaced dataset()" );
			BOOST_TEST( run->snapshot() == first, "a failed resolve replaced the snapshot the run holds" );
			BOOST_TEST_REQUIRE( run->writeRestart( stem( tag + "-after" ) ) == meq::Solved );
			requireSameDataset( *written, *run->dataset() );

			// AN UNCHANGED RESOLVE IS THE ANSWER IN NO NEWTON STEP, and the
			// first resolve after the failure.
			BOOST_TEST_REQUIRE( run->resolve( {} ) == meq::Solved );
			std::shared_ptr<meq::EquilibriumSnapshot const> const again = run->snapshot();
			BOOST_TEST( again->sequence == first->sequence + 1,
				"the resolve after the failed one is not the next sequence" );
			BOOST_TEST( again->newtonIterations == 0,
				"an unchanged resolve took " << again->newtonIterations << " Newton steps; it "
				"starts AT the answer, both labels included" );
			BOOST_TEST( sameBits( again->state, first->state ),
				"an unchanged resolve moved the state by " << relativeGap( again->state, first->state ) );
			BOOST_TEST( again->psiInner == first->psiInner );
			BOOST_TEST( again->psiBoundary == first->psiBoundary );
			BOOST_TEST_REQUIRE( again->mirror );
			std::vector<std::vector<double>> const a = columnsOf( *first->mirror );
			std::vector<std::vector<double>> const b = columnsOf( *again->mirror );
			for ( std::size_t c = 0; c < a.size(); ++c )
				BOOST_TEST( sameBits( a[ c ], b[ c ] ), "column " << c << " of the open lines moved" );

			// A CHANGED TABLE RESOLVES WARM TO THE COLD SOLVE.
			run->releaseSpareSolver();
			BOOST_TEST_REQUIRE( run->resolve( changed() ) == meq::Solved );
			std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run->snapshot();
			BOOST_TEST( warm->sequence == first->sequence + 2,
				"the second resolve after the failed one is not the sequence after the first's" );
			auto cold = solvedMirror( mirrorOptions( text, changed() ) );
			std::shared_ptr<meq::EquilibriumSnapshot const> const reference = cold->snapshot();

			double const gap = relativeGap( warm->state, reference->state );
			// BY BLOCK, each against its own largest value: q_h, psi_h, the trace.
			auto block = [ & ]( std::size_t from, std::size_t to )
			{
				std::vector<double> const x( warm->state.begin() + static_cast<std::ptrdiff_t>( from ),
				                             warm->state.begin() + static_cast<std::ptrdiff_t>( to ) );
				std::vector<double> const y( reference->state.begin() + static_cast<std::ptrdiff_t>( from ),
				                             reference->state.begin() + static_cast<std::ptrdiff_t>( to ) );
				return relativeGap( x, y );
			};
			std::size_t const q = reference->fluxSize, psi = q + reference->potentialSize;
			std::printf( "    %-22s by block: q_h %.3e, psi_h %.3e, the trace %.3e of its own max\n",
			             nameOf( v ).c_str(), block( 0, q ), block( q, psi ),
			             block( psi, reference->state.size() ) );
			double const inner = std::abs( warm->psiInner - reference->psiInner )/std::abs( reference->psiInner );
			double const outer = std::abs( warm->psiBoundary - reference->psiBoundary )
			                     /std::abs( reference->psiBoundary );
			std::printf( "    %-22s state %.3e, psi_inner %.3e, psi_bnd %.3e apart; Newton %d against %d\n",
			             nameOf( v ).c_str(), gap, inner, outer, warm->newtonIterations,
			             reference->newtonIterations );
			// MEQ's accuracy, 5e-7, in every build: what a warm start may not cost.
			BOOST_TEST( gap < 5.0e-7, "warm and cold differ by " << gap << " of the state's max" );
			BOOST_TEST( inner < 5.0e-7, "warm and cold psi_inner differ by " << inner << " relative" );
			BOOST_TEST( outer < 5.0e-7, "warm and cold psi_bnd differ by " << outer << " relative" );
			BOOST_TEST( warm->newtonIterations < reference->newtonIterations,
				"the warm resolve took no fewer Newton steps than the cold solve" );
		}
	}
}

/*
 * WHAT A WARM RESOLVE COSTS against the route a front end has without a
 * session -- PY-3's set_profile() and solve(): the state written, a new run
 * prepared from the configuration and restarted from the file. Printed, not
 * asserted (MEASUREMENTS.md reads ratios): a timing, run by name.
 */
BOOST_AUTO_TEST_CASE( theCostOfAWarmResolveAgainstTheFileRestart, *boost::unit_test::disabled() )
{
	using Clock = std::chrono::steady_clock;
	auto seconds = []( Clock::time_point from )
	{
		return std::chrono::duration<double>( Clock::now() - from ).count();
	};
	int const repeats = 3;
	std::printf( "\n  THE MIRROR: a 0.1%% Omega step, mean of %d\n", repeats );
	for ( Variant const &v : variants )
	{
		std::string const text = mirrorText( v.degree, v.cutRule );
		auto run = solvedMirror( mirrorOptions( text ) );
		std::string const tag = "mirror-cost-k" + std::to_string( v.degree ) + ( v.cutRule ? "c" : "f" );
		double inMemory = 0.0, viaFile = 0.0;
		int warmSteps = 0, fileSteps = 0;
		for ( int i = 0; i < repeats; ++i )
		{
			meq::ProfileTables const step = { { "Omega", mirrorTable( "Omega", 1.0 + 1.0e-3*( i + 1 ) ) } };
			Clock::time_point t0 = Clock::now();
			BOOST_TEST_REQUIRE( run->writeRestart( stem( tag ) ) == meq::Solved );
			meq::RunOptions options = mirrorOptions( text, step );
			options.restartFrom = stem( tag ) + ".nc";
			auto next = solvedMirror( options );
			viaFile += seconds( t0 );
			fileSteps += next->snapshot()->newtonIterations;

			t0 = Clock::now();
			BOOST_TEST_REQUIRE( run->resolve( step ) == meq::Solved );
			inMemory += seconds( t0 );
			warmSteps += run->snapshot()->newtonIterations;
		}
		std::printf( "    %-22s resolve %.3f s (%d Newton steps), file restart %.3f s (%d), ratio %.2f\n",
		             nameOf( v ).c_str(), inMemory/repeats, warmSteps, viaFile/repeats, fileSteps,
		             viaFile/inMemory );
	}
}

/*
 * WHAT READING THE LINES COSTS (MEASUREMENTS.md M-SESSION-10): k = 3 on the
 * cut rule, thirteen lines at a transport code's labels, the decisions frozen
 * by the first; each take a resolve of Omega moved a step further and then
 * snapshot(), which solves the band and reads the lines off it, timed.
 * Printed, not asserted: a timing, run by name.
 */
BOOST_AUTO_TEST_CASE( theCostOfReadingTheLines, *boost::unit_test::disabled() )
{
	using Clock = std::chrono::steady_clock;
	int const takes = 3;
	meq::RunOptions options = mirrorOptions( mirrorText( 3, true ) );
	options.mirrorDecisions.lines = transportLabels();
	auto run = solvedMirror( options );
	run->snapshot();   // the first state decides, and is not timed
	double seconds = 0.0;
	for ( int i = 0; i < takes; ++i )
	{
		BOOST_TEST_REQUIRE( run->resolve( { { "Omega", mirrorTable( "Omega", 1.0 + 0.01*( i + 1 ) ) } } ) == meq::Solved );
		Clock::time_point const t0 = Clock::now();
		BOOST_TEST_REQUIRE( run->snapshot()->mirror );
		seconds += std::chrono::duration<double>( Clock::now() - t0 ).count();
	}
	std::printf( "\n  THE MIRROR'S LINES, k = 3, cut rule, 13 lines, mean of %d: %.3f s\n", takes,
	             seconds/takes );
}

BOOST_AUTO_TEST_CASE( whatAMirrorSessionCannotCarryIsRefusedAndItsGaugeIsCarried )
{
	auto run = solvedMirror( mirrorOptions( mirrorText( 2, true ) ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = run->snapshot();

	// An R_midplane table: a crossing held for one solve, iterated across
	// solves.
	meq::ProfileTable inRadius;
	inRadius.abscissa = meq::ProfileAbscissa::RMidplane;
	inRadius.knots = { meq::Knot{ 0.05, 6.0e5, 0.0 }, meq::Knot{ 0.5, 6.0e5, 0.0 } };
	BOOST_TEST( run->resolve( { { "Omega", inRadius } } ) == meq::ConfigurationError );
	BOOST_TEST( run->snapshot() == held );
	BOOST_TEST( run->resolve( {} ) == meq::Solved );

	// THE MIDPLANE GAUGE IS A MIRROR SESSION'S (DM3): the fixture is in it, its
	// knots ride the snapshot, and an unchanged resolve keeps them, and the
	// state, to the bit.
	BOOST_TEST( held->midplaneGaugeCrossings.size() == held->midplaneGaugeKnots.size() );
	BOOST_TEST( !held->midplaneGaugeCrossings.empty(),
		"the snapshot carries the midplane gauge's knots, border unknowns of its Newton" );
	BOOST_TEST_REQUIRE( run->resolve( {} ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const again = run->snapshot();
	BOOST_TEST( again->newtonIterations == 0 );
	BOOST_TEST( again->midplaneGaugeCrossings == held->midplaneGaugeCrossings );
	BOOST_TEST( again->state == held->state );

	// A run's decisions off its band, the whole plasma [ 0, 1 ], or off a
	// box, are prepare()'s refusal.
	for ( std::vector<double> const &lines : { std::vector<double>{ -0.01, 0.5 }, std::vector<double>{ 0.5, 1.01 } } )
	{
		meq::RunOptions off = mirrorOptions( mirrorText( 2, true ) );
		off.mirrorDecisions.lines = lines;
		meq::Run offBand( off );
		BOOST_TEST( offBand.prepare() == meq::ConfigurationError, "lines " << lines.front() << ", " << lines.back() );
	}
	meq::RunOptions tokamak;
	tokamak.configPath = rotating;
	tokamak.mirrorDecisions.lines = { 0.1, 0.5 };
	meq::Run notABox( tokamak );
	BOOST_TEST( notABox.prepare() == meq::ConfigurationError );
}

/*
 * THE CONTENT CROSSES THE BAND AS IT IS, AND WITH f_s = 0 IT IS THE BAND
 * TABLES ROUTE (DM3, MC-3's session half): MaNTA's profiles on the whole
 * plasma, psi_N in [ 0, 1 ], through resolve() reach the same state as a fresh run handed the same band tables, to MEQ's
 * 5e-7; each species one analytic Maxwellian -- density, temperature, the
 * rotation -- and an empty numerical part resolve to the same bits as the same
 * profiles handed in as band tables; what MEQ's source does not read yet is
 * refused by name with the run untouched.
 */
BOOST_AUTO_TEST_CASE( theContentCrossesTheBandAndIsotropicIsTheBandTablesRoute, *boost::unit_test::label( "content" ) )
{
	std::string const text = mirrorText( 2, false );
	meq::BandProfile const faster = mirrorBand( "Omega", 1.01 );
	meq::BandProfiles bands;
	for ( std::string const &slot : mirrorSlots() )
		bands[ slot ] = slot == "Omega" ? faster : mirrorBand( slot );

	// The band tables through resolve() against a cold run handed them. Each
	// run in PARDISO's reproducible mode: the isotropic content below is
	// held to these tables' state to the bit (M-620).
	auto tables = solvedMirror( reproducible( mirrorOptions( text ) ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const opening = tables->snapshot();
	meq::SessionInput banded;
	banded.bandProfiles = bands;
	BOOST_TEST_REQUIRE( tables->resolve( banded ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const viaTables = tables->snapshot();
	meq::RunOptions coldOptions = reproducible( mirrorOptions( text ) );
	coldOptions.profiles.clear();
	coldOptions.bandProfiles = bands;
	auto cold = solvedMirror( coldOptions );
	double const gap = relativeGap( viaTables->state, cold->snapshot()->state );
	std::printf( "\n  MC-3 in the session: band tables through resolve() against a cold run handed "
	             "them, %.3e of the state's max\n", gap );
	BOOST_TEST( gap < 5.0e-7, "a resolve's band tables reach a state " << gap << " of the state's max "
		"from a cold run handed the same band tables" );
	BOOST_TEST( viaTables->inputFingerprint == cold->snapshot()->inputFingerprint,
		"the resolve's band tables are not the cold run's" );
	cold.reset();

	// The same profiles as the content, resolved on the same run from the
	// same opening state: a resolve's answer is the tables' and the warm
	// start's alone, and a reused solver's is a fresh one's
	// (theAnswerDependsOnTheTablesAndTheWarmStartAlone,
	// aResolveOnAReusedSolverIsTheFileRestartToTheBit).
	std::unique_ptr<meq::Run> const &content = tables;
	meq::SessionInput input;
	meq::AnalyticMaxwellian electron;
	electron.density = bands.at( "species.electron.Density" );
	electron.temperature = bands.at( "species.electron.Temperature" );
	electron.rotation = faster;
	meq::AnalyticMaxwellian deuterium;   // neutralising: its density is quasineutrality's
	deuterium.temperature = bands.at( "species.deuterium.Temperature" );
	deuterium.rotation = faster;
	input.species[ "electron" ].maxwellians = { electron };
	input.species[ "deuterium" ].maxwellians = { deuterium };
	BOOST_TEST_REQUIRE( content->resolve( input, opening ) == meq::Solved );
	BOOST_TEST( sameBits( content->snapshot()->state, viaTables->state ),
		"the isotropic content and the same band tables differ by "
		<< relativeGap( content->snapshot()->state, viaTables->state ) << ", each resolved from the "
		"same opening state on one run, the content through the spare solver" );
	BOOST_TEST( content->snapshot()->psiInner == viaTables->psiInner );

	// Refused by name, the run untouched.
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = content->snapshot();
	meq::SessionInput numerical = input;
	meq::NumericalDistribution &f = numerical.species[ "electron" ].numerical;
	// One cell on one surface: an f_s, which only a held plasma reads.
	f.openBelow = { 1 };
	f.cells = { 0.0, 1.0, 0.0, 1.0, 1.0, 1.0 };
	f.values = { 1.0 };
	f.slopes = { 0.0 };
	BOOST_TEST( content->resolve( numerical ) == meq::ConfigurationError );
	meq::SessionInput twice = input;
	twice.species[ "electron" ].maxwellians.push_back( electron );
	BOOST_TEST( content->resolve( twice ) == meq::ConfigurationError );
	meq::SessionInput differing = input;
	differing.species[ "deuterium" ].maxwellians.front().rotation = mirrorBand( "Omega", 1.02 );
	BOOST_TEST( content->resolve( differing ) == meq::ConfigurationError );
	meq::SessionInput doubled = input;
	doubled.profiles[ "Omega" ] = mirrorTable( "Omega", 1.01 );
	BOOST_TEST( content->resolve( doubled ) == meq::ConfigurationError );
	BOOST_TEST( content->snapshot() == held );
}

/*
 * MC-1: THE OPEN FIELD LINES IN THE SNAPSHOT, at a transport code's labels,
 * every decision frozen for the session: the lines at those labels, so no
 * interpolation is between them; the node count; the band's counts.
 */
/*
 * MC-7, ROUTE A, THROUGH A SESSION (MANTA-EQUILIBRIUM-PLAN.md section 8.5):
 * the deuterons' content and the angular momentum as their moments on the
 * face knots, both temperatures on the same knots (routeAInput()); omega,
 * the midplane densities and phi are MEQ's. The content resolves on the cut
 * rule; an unchanged content resolves in no Newton step to the same bits; a
 * changed content reaches the same answer warm from the last content state
 * and from the table state; and what route A does not pose is refused with
 * the run untouched -- a content without the angular momentum, a rotation
 * beside a content, a content of the electrons, and ions at two
 * temperatures.
 */
namespace
{
	void contentDrivenSessionResolves( bool fixedTau )
	{
	std::string text = mirrorText( 2, true );
	if ( fixedTau )
	{
		// The mirror's own tau, written: a written tau is a fixed one.
		std::string const from = "\n[discretisation]\nPolynomialDegree = 2\n";
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.replace( at, from.size(), from + "Tau = 3.0\nTauScaling = \"diffusion\"\n" );
	}
	auto run = solvedMirror( mirrorOptions( text ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const tableState = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0 ) ) == meq::Solved, "the first content resolve" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	std::printf( "\n  a content-driven session: the first resolve took %d Newton steps\n", first->newtonIterations );
	BOOST_TEST( !first->contentUnknowns.empty() );
	BOOST_TEST( first->contentLines.size() == first->mirror->lines.size() );

	// Unchanged: no step, the same bits.
	BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0 ) ) == meq::Solved );
	BOOST_TEST( run->snapshot()->newtonIterations == 0 );
	BOOST_TEST( sameBits( run->snapshot()->state, first->state ) );

	// Changed: the same answer warm from the last content state and from the
	// table state.
	BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.01, 1.01 ) ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.01, 1.01 ), tableState ) == meq::Solved );
	double const gap = relativeGap( run->snapshot()->state, warm->state );
	std::printf( "  content 1%% up: %d steps warm, %d from the table state, %.3e apart\n", warm->newtonIterations,
	             run->snapshot()->newtonIterations, gap );
	BOOST_TEST( gap <= meq::defaultAccuracyTarget );

	// Refused, the run untouched.
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = run->snapshot();
	auto refused = [ & ]( meq::SessionInput const &in, char const *what )
	{
		BOOST_TEST( run->resolve( in ) == meq::ConfigurationError, what );
		BOOST_TEST( sameBits( run->snapshot()->state, held->state ), what );
		BOOST_TEST( run->snapshot()->sequence == held->sequence, what );
	};
	meq::SessionInput noMomentum = routeAInput( 1.0 );
	noMomentum.angularMomentum = {};
	refused( noMomentum, "a content without the angular momentum" );
	meq::SessionInput rotating = routeAInput( 1.0 );
	rotating.species[ "deuterium" ].maxwellians.front().rotation = mirrorBand( "Omega", 1.0, 17 );
	refused( rotating, "a rotation beside a content" );
	meq::SessionInput electrons = routeAInput( 1.0 );
	electrons.species[ "electron" ].maxwellians.front().content =
		electrons.species[ "deuterium" ].maxwellians.front().content;
	refused( electrons, "a content of the electrons" );

	/*
	 * A CONTENT FALLING STEEPLY INTO THE OUTER LABEL (routeAInput()'s
	 * outerEdgeRatio), positive on the whole band: it solves, and its
	 * Newton is quadratic to the end, no linear tail
	 * (MIRROR-BAND-PLAN.md MB-0; tests/convergence/ContentDrivenMirror.cpp
	 * asserts the tail's order on both edges).
	 */
	if ( fixedTau )
		return;
	BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0, 1.0, 17, 12.0 ) ) == meq::Solved, "a steep edge solves" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const steep = run->snapshot();
	std::printf( "  a steep outer edge: %d Newton steps\n", steep->newtonIterations );
	}
}

/// Under the host's following tau, as a session runs by default.
BOOST_AUTO_TEST_CASE( aContentDrivenSessionResolves, *boost::unit_test::label( "content" ) )
{
	contentDrivenSessionResolves( false );
}

/// And under the mirror's own fixed tau, written.
BOOST_AUTO_TEST_CASE( aContentDrivenSessionResolvesUnderAFixedTau, *boost::unit_test::label( "content" ) )
{
	contentDrivenSessionResolves( true );
}

/*
 * EACH LINE'S DELIVERED CONTENT, AND ROUTE A's OUTPUTS ON THE LINES
 * (MANTA-EQUILIBRIUM-PLAN.md sections 8.5.3, 8.5.8 and 8.5.9). The rows hold
 * each ion's content in the Galerkin sense on the band, through W( Psi )'s
 * fit in the face-knot Hermite space (ContentSystem, MEASUREMENTS.md M-635),
 * read on a rule that resolves the fit's knots; each line's own
 * content, 2 pi |span| times the integral of n_s dl/B along it, differs from
 * the content asked for by the projection's and the fit's error. The
 * snapshot returns it (deliveredContents) and route A's outputs
 * (contentLines); this case checks them against what they promise:
 *
 *  - the electrons' delivered content is the deuterons' times Z on every
 *    line, to round-off: quasineutrality at every node;
 *  - phi at each line's s = 0 node is zero to the gauge's interpolation
 *    between its knots, which is printed;
 *  - the deuterons' density at the nodes is N_D e^A with A from the
 *    tables' T, omega and phi written out, against the snapshot's own;
 *  - the gap from the content asked for converges where each error does
 *    (MEASUREMENTS.md M-635, M-693): on the lines inside the band beyond
 *    the first knot interval of 17 knots, the projection's, with h and k
 *    -- smaller at PlasmaSize 0.05 than at 0.1 at each k, and smaller at
 *    k = 3 than at k = 2 at each size; on the lines in that interval,
 *    where the inner label's slopes are tied not-a-knot
 *    (ContentSystem::innerSlopeTie()) and the tied space does not hold
 *    the request, the tie's, with the knots; on the inner label's line,
 *    whose content is the fit's end value read through q ~ Psi^2, the
 *    fit's, with the knots. Both with the knots means smaller at each
 *    doubling, 9, 17 and 33, at k = 3, PlasmaSize 0.1. The request is
 *    the table's Hermite cubic at the knots, so it refines with them. On
 *    the outer label's line, whose fit error is below the mesh's from 9
 *    knots on, with h at each k.
 */
BOOST_AUTO_TEST_CASE( theDeliveredContentsConvergeToTheContentsAskedFor, *boost::unit_test::label( "content" ) )
{
	double const mass = 3.3435837768e-27;
	// Each line's gap, the asked content at @a knots knots.
	struct Gaps
	{
		double inside = 0.0, first = 0.0, inner = 0.0, outer = 0.0;
	};
	// The first knot interval at the 17 knots the h and k ladders ask at;
	// its lines are the same lines at every knot count.
	double const firstEdge = mirrorBand( "species.electron.Density", 1.0, 17 ).x[ 1 ];
	auto gapsAt = [ & ]( int k, double size, int knots )
	{
		// T_D as the session holds it: routeAInput()'s band, the Hermite
		// cubic through its knots' values and slopes, in psi_N.
		meq::BandProfile const tBand =
			routeAInput( 1.0, 1.0, knots ).species.at( "deuterium" ).maxwellians.front().temperature;
		std::vector<meq::Knot> tKnots;
		for ( std::size_t i = 0; i < tBand.size(); ++i )
			tKnots.push_back( { tBand.x[ i ], tBand.value[ i ], tBand.derivative[ i ] } );
		meq::SplineProfile const temperatureInPsiN( tKnots );
		meq::BandProfile const content = mirrorBand( "species.electron.Density", 0.06, knots );
		std::vector<meq::Knot> contentKnots;
		for ( std::size_t i = 0; i < content.size(); ++i )
			contentKnots.push_back( { content.x[ i ], content.value[ i ], content.derivative[ i ] } );
		meq::SplineProfile const asked( contentKnots );
		Gaps gaps;
		meq::RunOptions options = mirrorOptionsAt( mirrorTextAt( k, true, size ), size );
		options.mirrorDecisions.lines = transportLabels();
		auto run = solvedMirror( options );
		BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0, 1.0, knots ) ) == meq::Solved, "k = " << k
		                    << ", PlasmaSize " << size << ", " << knots << " knots" );
		std::shared_ptr<meq::EquilibriumSnapshot const> const snapshot = run->snapshot();
		BOOST_TEST_REQUIRE( snapshot->mirror );
		meq::MirrorGeometry const &family = *snapshot->mirror;
		BOOST_TEST_REQUIRE( snapshot->contentLines.size() == family.lines.size() );
		for ( auto const &name : { std::string( "electron" ), std::string( "deuterium" ) } )
			BOOST_TEST_REQUIRE( snapshot->deliveredContents.at( name ).size() == family.lines.size() );

		meq::SplineProfile const prefactor( snapshot->contentPrefactors.at( "deuterium" ) );
		meq::SplineProfile const rotation( snapshot->contentRotation );
		std::shared_ptr<meq::Profile const> const crossing = meq::crossingThroughKnots(
			std::make_shared<meq::CardinalSpline const>( 0.0, 1.0, snapshot->midplaneGaugeCrossings.size() ),
			snapshot->midplaneGaugeCrossings );
		std::size_t const middle = ( family.s.size() - 1 )/2;
		double worstNeutral = 0.0, worstDensity = 0.0, worstGauge = 0.0;
		std::printf( "\n  k = %d, PlasmaSize %.3g, %d knots: each line's delivered content against the content "
		             "asked for\n", k, size, knots );
		for ( std::size_t l = 0; l < family.lines.size(); ++l )
		{
			meq::MirrorFieldLine const &line = family.lines[ l ];
			meq::EquilibriumSnapshot::ContentLine const &out = snapshot->contentLines[ l ];
			double const x = line.normalisedFlux;
			double const psi = 1.0 - x;
			double const w = rotation( psi ), t = temperatureInPsiN( x ), r0 = ( *crossing )( psi );
			for ( std::size_t j = 0; j < family.s.size(); ++j )
			{
				double const a = ( mass*w*w*( line.radius[ j ]*line.radius[ j ] - r0*r0 )/2.0
				                   - meq::elementaryCharge*out.phi[ j ] )/t;
				double const n = prefactor( psi )*std::exp( a );
				worstDensity = std::max( worstDensity, std::abs( out.density.at( "deuterium" )[ j ] - n )/n );
			}
			worstGauge = std::max( worstGauge, std::abs( out.phi[ middle ] )*meq::elementaryCharge/t );
			double const delivered = snapshot->deliveredContents.at( "deuterium" )[ l ];
			double const electrons = snapshot->deliveredContents.at( "electron" )[ l ];
			worstNeutral = std::max( worstNeutral, std::abs( electrons - delivered )/delivered );
			double const signedGap = delivered/asked( x ) - 1.0;
			double const d = std::abs( signedGap );
			if ( x == 0.0 )
				gaps.inner = d;
			else if ( x == 1.0 )
				gaps.outer = d;
			else if ( x < firstEdge )
				gaps.first = std::max( gaps.first, d );
			else
				gaps.inside = std::max( gaps.inside, d );
			std::printf( "    psi_N %.4f: deuterons %+.3e, omega %.4e, phi at the throats %.4e V\n", x, signedGap,
			             out.omega, out.phi.back() );
		}
		std::printf( "    inside %.3e (psi_N < %.4f: %.3e), inner label %.3e, outer label %.3e; electrons against "
		             "deuterons %.3e; the densities against N e^A written out %.3e; e phi/T_D at s = 0 %.3e\n",
		             gaps.inside, firstEdge, gaps.first, gaps.inner, gaps.outer, worstNeutral, worstDensity,
		             worstGauge );
		BOOST_TEST( worstNeutral <= meq::quasineutralityRootTolerance,
			"the electrons' delivered content is not the deuterons': " << worstNeutral );
		BOOST_TEST( worstDensity <= meq::defaultAccuracyTarget,
			"the snapshot's densities are not N e^A of its own phi: " << worstDensity );
		return gaps;
	};

	// The lines inside the band beyond the first knot interval: with h and
	// with k.
	std::vector<double> const sizes{ 0.1, 0.05 };
	std::vector<int> const degrees{ 2, 3 };
	std::map<std::pair<int, double>, Gaps> gap;
	for ( int k : degrees )
		for ( double size : sizes )
			gap[ { k, size } ] = gapsAt( k, size, 17 );
	for ( int k : degrees )
		for ( double size : sizes )
		{
			Gaps const &g = gap[ std::make_pair( k, size ) ];
			std::printf( "  k = %d, PlasmaSize %.3g: inside %.3e, first interval %.3e, labels %.3e and %.3e\n", k,
			             size, g.inside, g.first, g.inner, g.outer );
		}
	for ( int k : degrees )
	{
		double const coarse = gap[ std::make_pair( k, 0.1 ) ].inside, fine = gap[ std::make_pair( k, 0.05 ) ].inside;
		BOOST_TEST( fine < coarse, "k = " << k << ": the lines inside the band miss their contents by " << fine
			<< " at PlasmaSize 0.05 and " << coarse << " at 0.1; the projection's error falls with h, and the "
			"moments' own rule (contentMomentOrderFor() on the parts momentPoints() cuts) is what lets it" );
	}
	for ( double size : sizes )
	{
		double const two = gap[ std::make_pair( 2, size ) ].inside, three = gap[ std::make_pair( 3, size ) ].inside;
		BOOST_TEST( three < two, "PlasmaSize " << size << ": the lines inside the band miss their contents by "
			<< three << " at k = 3 and " << two << " at k = 2; the projection's error falls with k, and the "
			"moments' own rule is what lets it" );
	}

	// The first interval's lines and the inner label's: with the knots, at
	// k = 3 on the coarser mesh.
	std::map<int, Gaps> byKnots;
	byKnots[ 17 ] = gap[ std::make_pair( 3, 0.1 ) ];
	for ( int knots : { 9, 33 } )
		byKnots[ knots ] = gapsAt( 3, 0.1, knots );
	for ( auto const &[ knots, g ] : byKnots )
		std::printf( "  %d knots: labels %.3e and %.3e, first interval %.3e, inside %.3e\n", knots, g.inner, g.outer,
		             g.first, g.inside );
	for ( int knots : { 9, 17 } )
	{
		Gaps const &coarse = byKnots[ knots ], &fine = byKnots[ 2*knots - 1 ];
		BOOST_TEST( fine.inner < coarse.inner, "the inner label misses its content by " << fine.inner << " at "
			<< 2*knots - 1 << " knots and " << coarse.inner << " at " << knots << "; the fit's end value falls "
			"with the knots" );
		BOOST_TEST( fine.first < coarse.first, "the lines at psi_N < " << firstEdge << " miss their contents by "
			<< fine.first << " at " << 2*knots - 1 << " knots and " << coarse.first << " at " << knots << "; the "
			"not-a-knot tie's error falls with the knots" );
	}
	// The outer label's fit error is below its mesh's already at 9 knots
	// (the ladder above, printed), so it is the mesh's it must lose: with h
	// at each k (TODO, "Route A's outer label at k = 3").
	for ( int k : degrees )
	{
		double const coarse = gap[ std::make_pair( k, 0.1 ) ].outer, fine = gap[ std::make_pair( k, 0.05 ) ].outer;
		BOOST_TEST( fine < coarse, "k = " << k << ": the outer label misses its content by " << fine
			<< " at PlasmaSize 0.05 and " << coarse << " at 0.1; it is to fall with h (TODO, \"Route A's outer "
			"label at k = 3\")" );
	}
}

/*
 * THE MOMENTS' RULE FOLLOWS [accuracy] Target (MEASUREMENTS.md M-664): at
 * two targets off the default, 1e-3 (order 6) and 1e-7 (order 9), the
 * solved content session's
 * moments on the derived rule (strips between the knots,
 * contentMomentOrderFor() and contentMomentInterfaceOrderFor()) are within
 * contentMomentShare of the target of the same moments on a reference
 * rule, strips at order 16 with a cubic interface, itself within a hundredth
 * of that of order 14's; and the looser target reads fewer points. At the
 * tighter, the chord at the derived order misses the share: the control,
 * and what the interface order's floor of 2 is for.
 */
BOOST_AUTO_TEST_CASE( theMomentRuleFollowsTheTarget, *boost::unit_test::label( "content" ) )
{
	std::size_t loosePoints = 0;
	for ( double target : { 1.0e-3, 1.0e-7 } )
	{
		char accuracy[ 64 ];
		std::snprintf( accuracy, sizeof accuracy, "\n[accuracy]\nTarget = %.17g\n", target );
		meq::RunOptions options = mirrorOptions( mirrorText( 3, true ) + accuracy );
		options.mirrorDecisions.lines = transportLabels();
		auto run = solvedMirror( options );
		BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0, 1.0, 17 ) ) == meq::Solved, "target " << target );
		auto apart = []( std::vector<double> const &a, std::vector<double> const &b )
		{
			BOOST_TEST_REQUIRE( a.size() == b.size() );
			double worst = 0.0, scale = 0.0;
			for ( std::size_t i = 0; i < a.size(); ++i )
			{
				worst = std::max( worst, std::abs( a[ i ] - b[ i ] ) );
				scale = std::max( scale, std::abs( b[ i ] ) );
			}
			return worst/scale;
		};
		meq::Run::ContentMomentReading const derived = run->contentMomentsOn();
		meq::Run::ContentMomentReading const reference = run->contentMomentsOn( meq::Run::ContentMomentRule{ 16, 3 } );
		meq::Run::ContentMomentReading const check = run->contentMomentsOn( meq::Run::ContentMomentRule{ 14, 3 } );
		int const order = meq::contentMomentOrderFor( target );
		meq::Run::ContentMomentReading const chord = run->contentMomentsOn( meq::Run::ContentMomentRule{ order, 1 } );
		double const miss = apart( derived.moments, reference.moments ),
		             resolved = apart( check.moments, reference.moments ),
		             chordMiss = apart( chord.moments, reference.moments );
		std::printf( "  target %.0e: the derived rule (order %d, interface %d) %zu points, %.3e from the reference "
		             "(%zu points, %.3e from order 14's); the chord at order %d %.3e\n", target, order,
		             meq::contentMomentInterfaceOrderFor( target ), derived.points, miss, reference.points, resolved,
		             order, chordMiss );
		BOOST_TEST( resolved <= 0.01*meq::contentMomentShare*target, "the reference rule is not resolved at "
		            << target << ": order 14's moments are " << resolved << " from order 16's" );
		BOOST_TEST( miss <= meq::contentMomentShare*target, "at [accuracy] Target " << target << " the moments' "
		            "derived rule misses by " << miss << ", above the share " << meq::contentMomentShare*target
		            << ": contentMomentOrderFor() or contentMomentInterfaceOrderFor() is too low for this target" );
		if ( loosePoints > 0 )
		{
			BOOST_TEST( loosePoints < derived.points, "the looser target reads " << loosePoints << " points, the "
			            "tighter " << derived.points );
			// The control: at the tighter target the chord misses the share,
			// which is what the interface order's floor of 2 is for.
			BOOST_TEST( chordMiss > meq::contentMomentShare*target, "the chord meets the share at " << target
			            << " (" << chordMiss << "): this target no longer tells the interface orders apart" );
		}
		loosePoints = derived.points;
	}
}

/*
 * THE MOMENTS' RULE KEYS REPLACE THE DERIVED RULE ([discretisation]
 * ContentMomentOrder, ContentMomentInterfaceOrder, ContentMomentForm): at
 * the default target, whose derived rule is strips at order 8 with m = 2, a
 * session given order 5 reads its moments on strips at order 5, the same
 * points and the same bits as that rule given by hand and not order 8's;
 * given order 5, m = 3 and the quadtree, on that rule.
 */
BOOST_AUTO_TEST_CASE( theMomentRuleKeysReplaceTheDerivedRule, *boost::unit_test::label( "content" ) )
{
	BOOST_TEST_REQUIRE( meq::contentMomentOrderFor( meq::defaultAccuracyTarget ) == 8 );
	BOOST_TEST_REQUIRE( meq::contentMomentInterfaceOrderFor( meq::defaultAccuracyTarget ) == 2 );
	auto keyed = []( std::string const &keys )
	{
		std::string text = mirrorText( 3, true );
		std::size_t const at = text.find( "\nPolynomialDegree = 3\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		text.insert( at + 1, keys );
		meq::RunOptions options = mirrorOptions( text );
		options.mirrorDecisions.lines = transportLabels();
		auto run = solvedMirror( options );
		BOOST_TEST_REQUIRE( run->resolve( routeAInput( 1.0, 1.0, 17 ) ) == meq::Solved, keys );
		return run;
	};
	{
		auto run = keyed( "ContentMomentOrder = 5\n" );
		meq::Run::ContentMomentReading const given = run->contentMomentsOn();
		meq::Run::ContentMomentReading const byHand = run->contentMomentsOn( meq::Run::ContentMomentRule{ 5, 2 } );
		meq::Run::ContentMomentReading const derived = run->contentMomentsOn( meq::Run::ContentMomentRule{ 8, 2 } );
		BOOST_TEST( given.points == byHand.points );
		BOOST_TEST( given.points != derived.points );
		BOOST_TEST( given.moments == byHand.moments, "the key's order-5 moments are not the order-5 rule's" );
	}
	{
		auto run = keyed( "ContentMomentOrder = 5\nContentMomentInterfaceOrder = 3\nContentMomentForm = \"quadtree\"\n" );
		meq::Run::ContentMomentReading const given = run->contentMomentsOn();
		meq::Run::ContentMomentReading const byHand =
			run->contentMomentsOn( meq::Run::ContentMomentRule{ 5, 3, true } );
		meq::Run::ContentMomentReading const strips = run->contentMomentsOn( meq::Run::ContentMomentRule{ 5, 3 } );
		BOOST_TEST( given.points == byHand.points );
		BOOST_TEST( given.points != strips.points );
		BOOST_TEST( given.moments == byHand.moments, "the keys' quadtree moments are not that rule's" );
	}
}

BOOST_AUTO_TEST_CASE( theSnapshotsLinesAreTheLiveRunsAtTheSessionsLabels )
{
	meq::RunOptions options = mirrorOptions( ladderBand( mirrorText( 3, true ) ) );
	std::vector<double> const labels = transportLabels();
	options.mirrorDecisions.lines = labels;
	auto run = solvedMirror( options );

	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	BOOST_TEST_REQUIRE( first->mirror );
	meq::MirrorGeometry const &family = *first->mirror;
	BOOST_TEST_REQUIRE( family.lines.size() == labels.size() );
	for ( std::size_t i = 0; i < labels.size(); ++i )
		BOOST_TEST( family.lines[ i ].normalisedFlux == labels[ i ], "line " << i << " is not at its label" );
	meq::MirrorDecisions const decided = first->mirrorDecisions;
	BOOST_TEST( decided.complete() );
	BOOST_TEST( decided.lines == labels );
	BOOST_TEST( decided.nodes == family.s.size() );

	// THE LIVE RUN'S, TO THE BIT, at the family's own labels: the same
	// decisions, the same state, a second extraction.
	auto requireLive = [ & ]( meq::EquilibriumSnapshot const &snapshot, std::string const &file )
	{
		meq::Run::MirrorSurfaces const live = run->mirrorSurfacesAt( labels, "psi_n", stem( file ) );
		BOOST_TEST_REQUIRE( live.s.size() == snapshot.mirror->s.size() );
		BOOST_TEST( sameBits( live.s, snapshot.mirror->s ) );
		std::vector<std::vector<double>> const mine = columnsOf( *snapshot.mirror );
		std::size_t c = 0;
		for ( auto const &column : live.lines )
		{
			BOOST_TEST( sameBits( column.second, mine[ c ] ),
				column.first << ": the snapshot's and the live run's differ" );
			++c;
		}
		for ( auto const &column : live.nodes )
		{
			BOOST_TEST( sameBits( column.second, mine[ c ] ),
				column.first << ": the snapshot's and the live run's differ at the nodes" );
			++c;
		}
	};
	requireLive( *first, "mirror-live-first" );
	std::vector<std::vector<double>> const firstColumns = columnsOf( family );

	// A RESOLVE: the decisions are the session's, the old snapshot a value.
	BOOST_TEST_REQUIRE( run->resolve( changed() ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const second = run->snapshot();
	BOOST_TEST_REQUIRE( second->mirror );
	BOOST_TEST( second->mirrorDecisions.lines == decided.lines );
	BOOST_TEST( second->mirrorDecisions.nodes == decided.nodes );
	BOOST_TEST( second->mirrorDecisions.bandPsiNodes == decided.bandPsiNodes );
	BOOST_TEST( second->mirrorDecisions.bandSigmaNodes == decided.bandSigmaNodes );
	BOOST_TEST( second->mirrorDecisions.bandSigmaDomains == decided.bandSigmaDomains );
	BOOST_TEST( second->mirrorDecisions.fieldDegree == decided.fieldDegree );
	std::vector<std::vector<double>> const after = columnsOf( *first->mirror );
	for ( std::size_t c = 0; c < after.size(); ++c )
		BOOST_TEST( sameBits( after[ c ], firstColumns[ c ] ), "a resolve changed an older snapshot's lines" );
	std::vector<std::vector<double>> const moved = columnsOf( *second->mirror );
	bool anyMoved = false;
	for ( std::size_t c = 0; c < moved.size(); ++c )
		anyMoved = anyMoved || !sameBits( moved[ c ], firstColumns[ c ] );
	BOOST_TEST( anyMoved, "the lines did not move with Omega" );
	requireLive( *second, "mirror-live-second" );

	std::printf( "\n  MC-1: %zu lines at the transport code's labels, %zu nodes, the band's %zu psi nodes "
	             "and %zu sigma nodes in each of %zu domains\n", labels.size(), decided.nodes,
	             decided.bandPsiNodes, decided.bandSigmaNodes, decided.bandSigmaDomains );
}

/*
 * [output] MirrorBandWarmStart, OFF THE DEFAULT, against the dense Newton
 * from the rays, both with MirrorBandNewtonKrylov off (on by default, it
 * starts from the last state's band too, so the rays' arm would not be the
 * rays'): a state's band started from
 * the last state's band at the session's frozen counts serves the lines the
 * rays' start serves, to the share of the target the band's delivered stop
 * grants (InverseBandOptions::deliveredShare, 0.1 of [accuracy] Target): in
 * fewer of the band's Newton steps at the first state, where the ladder's
 * last rung at the same state is the start, and in no more after a resolve,
 * where Newton from either start ends on the step that meets the band's
 * step tolerance (3 against 3 on this fixture, Omega 1% up). The default
 * path's start from the last band, Newton-Krylov on its kept LU, is
 * covered by M-668's warm-Solve timings and not by this test.
 */
BOOST_AUTO_TEST_CASE( aBandStartedFromTheLastStatesServesTheRaysLinesInFewerSteps )
{
	std::vector<double> const labels = transportLabels();
	std::string const text = ladderBand( mirrorText( 3, true ) );
	std::string warmText = text;
	std::string const directory = "\nDirectory = \"" + std::string( mirrorScratch() ) + "\"\n";
	std::size_t const at = warmText.find( directory );
	BOOST_TEST_REQUIRE( at != std::string::npos );
	warmText.replace( at, directory.size(),
	                  directory + "MirrorBandWarmStart = true\nMirrorBandNewtonKrylov = false\n" );
	std::string raysText = text;
	raysText.replace( at, directory.size(), directory + "MirrorBandNewtonKrylov = false\n" );
	meq::RunOptions rays = mirrorOptions( raysText );
	meq::RunOptions warm = mirrorOptions( warmText );
	rays.mirrorDecisions.lines = warm.mirrorDecisions.lines = labels;
	auto fromRays = solvedMirror( rays );
	auto fromLast = solvedMirror( warm );
	double const bound = 0.1*meq::defaultAccuracyTarget;
	auto agree = [ & ]( char const *when, bool fewer )
	{
		std::shared_ptr<meq::EquilibriumSnapshot const> const a = fromRays->snapshot();
		std::shared_ptr<meq::EquilibriumSnapshot const> const b = fromLast->snapshot();
		BOOST_TEST_REQUIRE( a->mirror );
		BOOST_TEST_REQUIRE( b->mirror );
		BOOST_TEST( ( fewer ? b->mirror->bandNewtonSteps < a->mirror->bandNewtonSteps
		                    : b->mirror->bandNewtonSteps <= a->mirror->bandNewtonSteps ),
		            when << ": the band started from the last took " << b->mirror->bandNewtonSteps
		                 << " Newton steps against the rays' " << a->mirror->bandNewtonSteps );
		std::vector<std::vector<double>> const x = columnsOf( *a->mirror ), y = columnsOf( *b->mirror );
		BOOST_TEST_REQUIRE( x.size() == y.size() );
		double worst = 0.0;
		for ( std::size_t c = 0; c < x.size(); ++c )
		{
			BOOST_TEST_REQUIRE( x[ c ].size() == y[ c ].size() );
			double big = 0.0, miss = 0.0;
			for ( std::size_t i = 0; i < x[ c ].size(); ++i )
			{
				big = std::max( big, std::abs( x[ c ][ i ] ) );
				miss = std::max( miss, std::abs( x[ c ][ i ] - y[ c ][ i ] ) );
			}
			worst = std::max( worst, big > 0.0 ? miss/big : miss );
		}
		BOOST_TEST( worst <= bound, when << ": the lines differ by " << worst << " of a column's largest" );
		std::printf( "\n  %s: the band in %zu Newton steps from the last state's, %zu from the rays; the lines "
		             "%.3e apart\n", when, b->mirror->bandNewtonSteps, a->mirror->bandNewtonSteps, worst );
	};
	agree( "the first state", true );
	BOOST_TEST_REQUIRE( fromRays->resolve( changed() ) == meq::Solved );
	BOOST_TEST_REQUIRE( fromLast->resolve( changed() ) == meq::Solved );
	agree( "after a resolve", false );
}

/*
 * GF1 CONTENT-DRIVEN AT k = 3 (MANTA-EQUILIBRIUM-PLAN.md section 8.5): GF1's
 * species -- electrons, deuterons and fully stripped carbon on
 * mirror-rotating's machine at M = 6 -- stated in route A's inputs
 * (gf1RouteAInput(): both ions' contents and the angular momentum as moments
 * on 17 face knots, T_i and T_e), solved from the table state and resolved
 * through the session: an unchanged input in no Newton step and the same
 * bits; a changed one warm and from the table state to the same answer; on
 * every line the electrons' delivered content the ions' times their charges,
 * quasineutrality at every node, and phi at the midplane node printed, the
 * gauge's interpolation between its knots.
 */
/*
 * A TIMING, NOT A TEST, run by name (disabled()): GF1 at k = 3 solved from
 * its tables and then resolved by content from that state, each with its
 * wall clock and the run's legs by phase and busy cores (--profile's
 * report), the content rows' step by part. Run at OMP_NUM_THREADS=8 with
 * OMP_WAIT_POLICY=passive on a quiet machine.
 */
BOOST_AUTO_TEST_CASE( profileOneContentDrivenGF1Solve, *boost::unit_test::disabled() )
{
	meq::RunOptions options = gf1Options( 3 );
	options.wantProfile = true;
	auto run = std::make_unique<meq::Run>( options );
	BOOST_TEST_REQUIRE( run->prepare() == meq::Solved );
	auto t0 = std::chrono::steady_clock::now();
	BOOST_TEST_REQUIRE( run->solve() == meq::Solved );
	double const tableSeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
	std::printf( "PROFILE table solve: %.1f s, %d Newton steps\n", tableSeconds, run->snapshot()->newtonIterations );
	std::fflush( stdout );
	run->write();
	std::shared_ptr<meq::EquilibriumSnapshot const> const table = run->snapshot();
	meq::SessionInput const in = gf1RouteAInput( *table );
	t0 = std::chrono::steady_clock::now();
	BOOST_TEST_REQUIRE( run->resolve( in ) == meq::Solved );
	double const contentSeconds = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
	// The extraction, timed apart: snapshot() solves the band at the frozen
	// counts and reads the lines and the contents off it.
	auto cpu = []()
	{
		timespec now{};
		clock_gettime( CLOCK_PROCESS_CPUTIME_ID, &now );
		return static_cast<double>( now.tv_sec ) + 1.0e-9*static_cast<double>( now.tv_nsec );
	};
	t0 = std::chrono::steady_clock::now();
	double c0 = cpu();
	std::shared_ptr<meq::EquilibriumSnapshot const> const content = run->snapshot();
	double wall = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
	std::printf( "PROFILE content resolve: %.1f s, %d Newton steps; its snapshot %.3f s at %.2f cores\n",
	             contentSeconds, content->newtonIterations, wall, ( cpu() - c0 )/wall );
	// The band alone at the session's counts, its phases with their cores.
	{
		meq::MirrorDecisions const &d = content->mirrorDecisions;
		meq::Run::InverseBandRequest request;
		request.options.psiNodes = d.bandPsiNodes;
		request.options.sigmaNodes = d.bandSigmaNodes;
		request.options.sigmaDomains = d.bandSigmaDomains;
		t0 = std::chrono::steady_clock::now();
		c0 = cpu();
		meq::Run::InverseBandResult const b = run->inverseBand( request );
		wall = std::chrono::duration<double>( std::chrono::steady_clock::now() - t0 ).count();
		meq::InverseBandTimings const &t = b.solution.timings;
		auto leg = []( char const *name, double seconds, double cpuSeconds )
		{
			std::printf( "PROFILE   %-14s %7.3f s %6.2f cores\n", name, seconds, seconds > 0.0 ? cpuSeconds/seconds : 0.0 );
		};
		std::printf( "PROFILE band %zu x %zu x %zu, %zu unknowns, %zu LUs: %.3f s at %.2f cores\n", d.bandPsiNodes,
		             d.bandSigmaDomains, d.bandSigmaNodes, t.unknowns, t.factorisations, wall, ( cpu() - c0 )/wall );
		leg( "set-up", b.setupSeconds, b.setupCpuSeconds );
		leg( "warm start", t.warmStart, t.warmStartCpu );
		leg( "residual", t.residual, t.residualCpu );
		leg( "flux", t.flux, t.fluxCpu );
		leg( "source", t.source, t.sourceCpu );
		leg( "assembly", t.assembly, t.assemblyCpu );
		leg( "equilibration", t.equilibration, t.equilibrationCpu );
		leg( "LU", t.factor, t.factorCpu );
		leg( "triangular", t.triangular, t.triangularCpu );
		leg( "folds", t.folds, t.foldsCpu );
		leg( "rest", wall - b.setupSeconds - t.total(), 0.0 );
	}
	std::fflush( stdout );
	run->write();
	// MEQ_PROFILE_DUMP: the content state's state, open lines and content
	// lines as raw doubles, for a bit comparison of two binaries.
	if ( char const *dump = std::getenv( "MEQ_PROFILE_DUMP" ) )
	{
		std::shared_ptr<meq::EquilibriumSnapshot const> const s = run->snapshot();
		std::ofstream out( dump, std::ios::binary );
		auto put = [ &out ]( std::vector<double> const &v )
		{
			out.write( reinterpret_cast<char const *>( v.data() ), static_cast<std::streamsize>( v.size()*sizeof( double ) ) );
		};
		put( s->state );
		put( s->contentUnknowns );
		for ( std::vector<double> const &c : columnsOf( *s->mirror ) )
			put( c );
		for ( meq::EquilibriumSnapshot::ContentLine const &line : s->contentLines )
		{
			put( line.phi );
			put( line.phiX );
			for ( auto const &entry : line.density )
				put( entry.second );
			for ( auto const &entry : line.densityX )
				put( entry.second );
		}
		for ( auto const &entry : s->deliveredContents )
			put( entry.second );
	}
}

BOOST_AUTO_TEST_CASE( aContentDrivenGF1ResolvesAtDegreeThree, *boost::unit_test::label( "content" ) )
{
	auto run = solvedMirror( gf1Options( 3 ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const table = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table ) ) == meq::Solved, "GF1's first content resolve" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	meq::MirrorGeometry const &family = *first->mirror;
	BOOST_TEST_REQUIRE( first->contentLines.size() == family.lines.size() );
	std::size_t const middle = ( family.s.size() - 1 )/2;
	double worstNeutral = 0.0, worstGauge = 0.0, omegaLow = 1.0e300, omegaHigh = 0.0;
	for ( std::size_t l = 0; l < family.lines.size(); ++l )
	{
		meq::EquilibriumSnapshot::ContentLine const &out = first->contentLines[ l ];
		double const electrons = first->deliveredContents.at( "electron" )[ l ];
		double const ions = first->deliveredContents.at( "deuterium" )[ l ]
		                    + 6.0*first->deliveredContents.at( "carbon" )[ l ];
		worstNeutral = std::max( worstNeutral, std::abs( electrons - ions )/ions );
		for ( std::size_t j = 0; j < family.s.size(); ++j )
		{
			double const net = out.density.at( "deuterium" )[ j ] + 6.0*out.density.at( "carbon" )[ j ]
			                   - out.density.at( "electron" )[ j ];
			worstNeutral = std::max( worstNeutral, std::abs( net )/out.density.at( "electron" )[ j ] );
		}
		double const te = 1.602176634e-19*meq::SplineProfile::fromFile(
			meq::test::sourcePath( "examples/mirror-three-species-T-electron.dat" ) )( 1.0 - family.lines[ l ].normalisedFlux );
		worstGauge = std::max( worstGauge, std::abs( out.phi[ middle ] )*meq::elementaryCharge/te );
		omegaLow = std::min( omegaLow, out.omega );
		omegaHigh = std::max( omegaHigh, out.omega );
	}
	// The inputs are the table state's own contents, so the content-driven
	// state is the table state's to the rows' Galerkin error.
	std::printf( "\n  GF1 content-driven at k = 3: %d Newton steps from the table state; omega %.4e .. %.4e rad/s; "
	             "the electrons against the ions' charge, worst %.3e; e phi/T_e at the midplane node, worst %.3e; "
	             "%.3e from the table state\n",
	             first->newtonIterations, omegaLow, omegaHigh, worstNeutral, worstGauge,
	             relativeGap( first->state, table->state ) );
	BOOST_TEST( worstNeutral <= 16.0*meq::quasineutralityRootTolerance );

	// Unchanged: no step, the same bits.
	BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table ) ) == meq::Solved );
	BOOST_TEST( run->snapshot()->newtonIterations == 0 );
	BOOST_TEST( sameBits( run->snapshot()->state, first->state ) );

	// Changed by 1%: the same answer warm and from the table state.
	BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table, 1.01, 1.01 ) ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table, 1.01, 1.01 ), table ) == meq::Solved );
	double const gap = relativeGap( run->snapshot()->state, warm->state );
	std::printf( "  GF1 content 1%% up: %d steps warm, %d from the table state, %.3e apart\n", warm->newtonIterations,
	             run->snapshot()->newtonIterations, gap );
	BOOST_TEST( gap <= meq::defaultAccuracyTarget );
}

/*
 * THE EXTRACTION IS THE SAME BITS AT EVERY THREAD COUNT (MEASUREMENTS.md
 * M-614; CLAUDE.md, fixed-order reductions): GF1 at k = 3, its content-driven
 * resolve from the table state, solved and extracted at OpenMP 8, 1 and 2
 * threads, PARDISO in its reproducible mode at a fixed N (M-612) so that the
 * state is one state. The state first, then every array the snapshot
 * carries: the band's lines, route A's content lines, the delivered contents.
 */
BOOST_AUTO_TEST_CASE( theSnapshotIsTheSameBitsAtEveryThreadCount, *boost::unit_test::label( "threads" ) )
{
	auto take = []( int threads )
	{
		int const ambient = omp_get_max_threads();
		omp_set_num_threads( threads );
		auto run = solvedMirror( reproducible( gf1Options( 3 ) ) );
		std::shared_ptr<meq::EquilibriumSnapshot const> const table = run->snapshot();
		BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table ) ) == meq::Solved );
		std::shared_ptr<meq::EquilibriumSnapshot const> const out = run->snapshot();
		omp_set_num_threads( ambient );
		return out;
	};
	auto lines = []( std::vector<meq::EquilibriumSnapshot::ContentLine> const &c )
	{
		std::vector<std::vector<double>> out;
		for ( meq::EquilibriumSnapshot::ContentLine const &line : c )
		{
			out.push_back( { line.crossing, line.omega, line.omegaX } );
			out.push_back( line.phi );
			out.push_back( line.phiX );
			for ( auto const &m : { line.prefactor, line.prefactorX } )
				for ( auto const &entry : m )
					out.push_back( { entry.second } );
			for ( auto const &m : { line.density, line.densityX } )
				for ( auto const &entry : m )
					out.push_back( entry.second );
		}
		return out;
	};
	std::shared_ptr<meq::EquilibriumSnapshot const> const reference = take( 8 );
	BOOST_TEST_REQUIRE( reference->mirror );
	for ( int threads : { 1, 2 } )
	{
		std::shared_ptr<meq::EquilibriumSnapshot const> const s = take( threads );
		BOOST_TEST_CONTEXT( "OpenMP " << threads << " against 8" )
		{
			BOOST_TEST_REQUIRE( sameBits( s->state, reference->state ),
			                    "the state moved by " << relativeGap( s->state, reference->state ) );
			BOOST_TEST( s->psiInner == reference->psiInner );
			BOOST_TEST( s->psiBoundary == reference->psiBoundary );
			BOOST_TEST( sameBits( s->contentUnknowns, reference->contentUnknowns ) );
			BOOST_TEST( sameBits( s->contentElectronMoments, reference->contentElectronMoments ) );
			BOOST_TEST_REQUIRE( s->mirror );
			std::vector<std::vector<double>> const a = columnsOf( *s->mirror ), b = columnsOf( *reference->mirror );
			BOOST_TEST_REQUIRE( a.size() == b.size() );
			for ( std::size_t c = 0; c < a.size(); ++c )
				BOOST_TEST( sameBits( a[ c ], b[ c ] ), "column " << c << " of the open lines moved by "
				            << ( a[ c ].size() == b[ c ].size() ? relativeGap( a[ c ], b[ c ] ) : -1.0 ) );
			BOOST_TEST( ( !s->outputMirror ) == ( !reference->outputMirror ) );
			if ( s->outputMirror && reference->outputMirror )
			{
				std::vector<std::vector<double>> const oa = columnsOf( *s->outputMirror );
				std::vector<std::vector<double>> const ob = columnsOf( *reference->outputMirror );
				for ( std::size_t c = 0; c < oa.size(); ++c )
					BOOST_TEST( sameBits( oa[ c ], ob[ c ] ), "column " << c << " of the output lines moved" );
			}
			for ( auto const &pair : { std::make_pair( &s->contentLines, &reference->contentLines ),
			                           std::make_pair( &s->outputContentLines, &reference->outputContentLines ) } )
			{
				std::vector<std::vector<double>> const la = lines( *pair.first ), lb = lines( *pair.second );
				BOOST_TEST_REQUIRE( la.size() == lb.size() );
				for ( std::size_t c = 0; c < la.size(); ++c )
					BOOST_TEST( sameBits( la[ c ], lb[ c ] ), "content line array " << c << " moved by "
					            << ( la[ c ].size() == lb[ c ].size() ? relativeGap( la[ c ], lb[ c ] ) : -1.0 ) );
			}
			for ( auto const &entry : reference->deliveredContents )
				BOOST_TEST( sameBits( s->deliveredContents.at( entry.first ), entry.second ), entry.first );
			BOOST_TEST( sameBits( s->deliveredAngularMomentum, reference->deliveredAngularMomentum ) );
		}
	}
}


/*
 * A RESOLVE THROUGH THE SPARE SOLVER IS A FRESH ONE'S, TO THE BIT: each
 * resolve's first solver is the last state's, reused (the source replaced,
 * PARDISO's symbolic analysis kept), and Run::releaseSpareSolver() makes the
 * next one fresh. GF1 at k = 3 in two runs with the same history -- the
 * table state, its content-driven resolve -- then a changed content resolved
 * warm from that answer, through the spare in one and a fresh solver in the
 * other. PARDISO in its reproducible mode (M-612), so the two runs are one
 * computation where the solver objects are the same.
 */
namespace
{
	meq::RunOptions reproducibleGf1()
	{
		meq::RunOptions options = gf1Options( 3 );
		std::size_t const at = options.configText.find( "\n[solver]\n" );
		BOOST_TEST_REQUIRE( at != std::string::npos );
		options.configText.insert( at + 10, "TraceSolverReproducible = 8\n" );
		return options;
	}

	void requireSameState( meq::EquilibriumSnapshot const &a, meq::EquilibriumSnapshot const &b )
	{
		BOOST_TEST_REQUIRE( sameBits( a.state, b.state ), "the state moved by " << relativeGap( a.state, b.state ) );
		BOOST_TEST( a.psiInner == b.psiInner );
		BOOST_TEST( a.psiBoundary == b.psiBoundary );
		BOOST_TEST( sameBits( a.midplaneGaugeCrossings, b.midplaneGaugeCrossings ) );
		BOOST_TEST( sameBits( a.contentUnknowns, b.contentUnknowns ) );
		BOOST_TEST( a.newtonIterations == b.newtonIterations );
		BOOST_TEST_REQUIRE( a.mirror );
		BOOST_TEST_REQUIRE( b.mirror );
		std::vector<std::vector<double>> const x = columnsOf( *a.mirror ), y = columnsOf( *b.mirror );
		BOOST_TEST_REQUIRE( x.size() == y.size() );
		for ( std::size_t c = 0; c < x.size(); ++c )
			BOOST_TEST( sameBits( x[ c ], y[ c ] ), "column " << c << " of the open lines moved" );
	}
}

/*
 * AND A HOLD REINSTATES ITS SNAPSHOT TO THE BIT (SessionInput::hold), on the
 * spared run's own history: its content-driven answer, that answer's
 * response, the changed content's resolve, then the answer held again at its
 * own inputs. The run's snapshot is that very answer, under its sequence;
 * the response read again is the first's to the bit; the next resolve takes
 * a sequence no state has had. A hold at other inputs, or with no snapshot
 * named, is refused with the run untouched. The fresh run reads the same
 * response at the same point, so the two runs' histories stay one
 * computation up to their solvers.
 */
BOOST_AUTO_TEST_CASE( aResolveThroughTheSpareIsAFreshOnesAndAHoldItsSnapshotsToTheBit, *boost::unit_test::label( "spare" ) )
{
	auto history = []()
	{
		auto run = solvedMirror( reproducibleGf1() );
		std::shared_ptr<meq::EquilibriumSnapshot const> const table = run->snapshot();
		BOOST_TEST_REQUIRE( run->resolve( gf1RouteAInput( *table ) ) == meq::Solved );
		return std::make_pair( std::move( run ), table );
	};
	auto [ spared, table ] = history();
	auto [ fresh, tableToo ] = history();
	std::shared_ptr<meq::EquilibriumSnapshot const> const answer = spared->snapshot();
	requireSameState( *answer, *fresh->snapshot() );

	// The answer's response, on both runs.
	meq::SessionInput const first = gf1RouteAInput( *table );
	meq::Run::InputDirection direction;
	direction.contents[ "deuterium" ] = first.species.at( "deuterium" ).maxwellians.front().content;
	direction.contents[ "carbon" ] = first.species.at( "carbon" ).maxwellians.front().content;
	direction.angularMomentum = first.angularMomentum;
	std::vector<meq::Run::Response> const before = spared->applyResponse( { direction } );
	fresh->applyResponse( { direction } );

	// THE SPARE: a changed content resolved warm from that answer, through
	// the spare in one run and a fresh solver in the other.
	fresh->releaseSpareSolver();
	meq::SessionInput const other = gf1RouteAInput( *table, 1.01, 1.01 );
	BOOST_TEST_REQUIRE( spared->resolve( other, answer ) == meq::Solved );
	BOOST_TEST_REQUIRE( fresh->resolve( gf1RouteAInput( *tableToo, 1.01, 1.01 ), fresh->snapshot() ) == meq::Solved );
	std::printf( "\n  a changed content resolved through the spare and through a fresh solver: %d and %d "
	             "Newton steps\n", spared->snapshot()->newtonIterations, fresh->snapshot()->newtonIterations );
	requireSameState( *spared->snapshot(), *fresh->snapshot() );
	fresh.reset();

	// THE HOLD, on the spared run.
	std::shared_ptr<meq::EquilibriumSnapshot const> const elsewhere = spared->snapshot();
	BOOST_TEST_REQUIRE( !sameBits( elsewhere->state, answer->state ) );

	// Refused: other inputs, and no snapshot named.
	meq::SessionInput wrong = other;
	wrong.hold = true;
	BOOST_TEST( spared->resolve( wrong, answer ) == meq::ConfigurationError );
	meq::SessionInput unnamed = first;
	unnamed.hold = true;
	BOOST_TEST( spared->resolve( unnamed ) == meq::ConfigurationError );
	BOOST_TEST( spared->snapshot() == elsewhere, "a refused hold moved the run" );

	meq::SessionInput held = first;
	held.hold = true;
	BOOST_TEST_REQUIRE( spared->resolve( held, answer ) == meq::Solved );
	BOOST_TEST( spared->snapshot() == answer, "the run's snapshot is not the one held" );
	std::vector<meq::Run::Response> const after = spared->applyResponse( { direction } );
	BOOST_TEST_REQUIRE( after.size() == before.size() );
	BOOST_TEST( sameBits( after.front().state.state, before.front().state.state ),
	            "the response moved by " << relativeGap( after.front().state.state, before.front().state.state ) );
	BOOST_TEST( after.front().psiInner == before.front().psiInner );
	BOOST_TEST( after.front().psiBoundary == before.front().psiBoundary );
	BOOST_TEST( sameBits( after.front().gaugeCrossings, before.front().gaugeCrossings ) );
	BOOST_TEST_REQUIRE( after.front().lines.size() == before.front().lines.size() );
	for ( std::size_t k = 0; k < after.front().lines.size(); ++k )
	{
		BOOST_TEST( sameBits( after.front().lines[ k ].radius, before.front().lines[ k ].radius ) );
		BOOST_TEST( sameBits( after.front().lines[ k ].field, before.front().lines[ k ].field ) );
		BOOST_TEST( after.front().lines[ k ].vPrime == before.front().lines[ k ].vPrime );
	}

	// The next resolve's sequence is one no state has had.
	BOOST_TEST_REQUIRE( spared->resolve( other, answer ) == meq::Solved );
	BOOST_TEST( spared->snapshot()->sequence > elsewhere->sequence );
}

// ===========================================================================
// THE SESSION ADAPTS ITS MESH: AS-3's plumbing (ADAPTIVE-SESSION-PLAN.md
// section 2). The mirror at k = 2 on the cut rule, adaptive; the
// configuration gives [adaptivity] TargetError, so E and the target are eta
// and TargetError, not AS-2's served stop.
// ===========================================================================

namespace
{
	/// The loop's target, between eta on the mesh the first solve refines
	/// once and eta on the opening mesh, so that the first solve stops on its
	/// second cycle; and the electron density's factor that takes eta on that
	/// mesh back above it. probeTheAdaptiveMirrorsEstimates measures both:
	/// eta 3.72e-3, 1.84e-3, 1.01e-3 over three cycles, and 3.64e-3 on the
	/// once-refined mesh at twice the density, eta growing about in
	/// proportion with it.
	double const adaptTarget = 2.5e-3;
	double const strongerFactor = 2.0;

	std::string adaptiveMirrorText( double target, int cycles )
	{
		char block[ 192 ];
		std::snprintf( block, sizeof block,
		               "\n[adaptivity]\nEnabled = true\nMaxIterations = %d\nStrategy = \"doerfler\"\n"
		               "Theta = 0.6\nTargetError = %.6e\n", cycles, target );
		// The ladder's counts, which an adapt carries across generations.
		return ladderBand( mirrorText( 2, true ) ) + block;
	}

	std::unique_ptr<meq::Run> adaptiveMirror( double target = adaptTarget, int cycles = 4 )
	{
		return solvedMirror( reproducible( mirrorOptions( adaptiveMirrorText( target, cycles ) ) ) );
	}

	meq::ProfileTables stronger()
	{
		return { { "species.electron.Density", mirrorTable( "species.electron.Density", strongerFactor ) } };
	}

	using Outcome = meq::Run::AdaptReport::Outcome;
}

/*
 * THE PROBE BEHIND THE SESSION FIXTURES' SIZES (TEST-SPEED-PLAN.md, Tier 5):
 * a cold solve with its snapshot, and one resolve, on the mirror (Omega 1%
 * up) and on GF1 (its content-driven resolve from the table state), at each
 * degree and with the band's counts derived or fixed, in PARDISO's
 * reproducible mode as the bit-for-bit cases run.
 * Printed; run by name.
 */
BOOST_AUTO_TEST_CASE( probeTheSessionFixturesCost, *boost::unit_test::disabled() )
{
	using Clock = std::chrono::steady_clock;
	auto seconds = []( Clock::time_point from )
	{
		return std::chrono::duration<double>( Clock::now() - from ).count();
	};
	// The band's counts, fixed in [output] (0: derived on the ladder).
	auto banded = []( meq::RunOptions options, int nodes )
	{
		options.configText = derivedBand( options.configText );
		if ( nodes > 0 )
			options.configText = withBandNodes( options.configText, nodes );
		return options;
	};
	std::printf( "\n  fixture, k, band nodes: unknowns, cold s with its snapshot (Newton), resolve s (Newton)\n" );
	for ( int nodes : { 0, 25, 17 } )
		for ( int k : { 2, 3 } )
		{
			Clock::time_point start = Clock::now();
			auto run = solvedMirror( reproducible( banded( mirrorOptions( mirrorText( k, true ) ), nodes ) ) );
			std::shared_ptr<meq::EquilibriumSnapshot const> const cold = run->snapshot();
			double const coldSeconds = seconds( start );
			start = Clock::now();
			BOOST_TEST( run->resolve( changed() ) == meq::Solved );
			std::printf( "  mirror, %d, %d: %zu, %.1f (%d), %.1f (%d)\n", k, nodes, cold->state.size(), coldSeconds,
			             cold->newtonIterations, seconds( start ), run->snapshot()->newtonIterations );
			std::fflush( stdout );
		}
	for ( int nodes : { 0, 25, 17 } )
		for ( int k : { 2, 3 } )
		{
			Clock::time_point start = Clock::now();
			auto run = solvedMirror( reproducible( banded( gf1Options( k ), nodes ) ) );
			std::shared_ptr<meq::EquilibriumSnapshot const> const table = run->snapshot();
			double const coldSeconds = seconds( start );
			start = Clock::now();
			BOOST_TEST( run->resolve( gf1RouteAInput( *table ) ) == meq::Solved );
			std::printf( "  GF1, %d, %d: %zu, %.1f (%d), %.1f (%d)\n", k, nodes, table->state.size(), coldSeconds,
			             table->newtonIterations, seconds( start ), run->snapshot()->newtonIterations );
			std::fflush( stdout );
		}
}

/*
 * THE PROBE BEHIND adaptTarget AND strongerFactor: eta on the opening mesh
 * and after each refinement, and eta on the once-refined mesh after a
 * resolve at each factor. Printed; run by name.
 */
BOOST_AUTO_TEST_CASE( probeTheAdaptiveMirrorsEstimates, *boost::unit_test::disabled() )
{
	for ( int cycles = 1; cycles <= 3; ++cycles )
	{
		auto run = adaptiveMirror( 1.0e-14, cycles );
		meq::Run::AdaptReport const report = run->adapt();
		std::printf( "\n  %d cycle%s: eta %.4e on %d elements\n", cycles, cycles == 1 ? "" : "s",
		             report.estimateBefore, report.elementsBefore );
	}
	for ( double factor : { 1.0, 1.5, 2.0, 4.0, 8.0 } )
	{
		auto run = adaptiveMirror( 1.0e-14, 2 );
		BOOST_TEST_REQUIRE( run->resolve( { { "species.electron.Density",
		                                      mirrorTable( "species.electron.Density", factor ) } } ) == meq::Solved );
		meq::Run::AdaptReport const report = run->adapt();
		std::printf( "  density x %.2g on the once-refined mesh: eta %.4e, %d Newton steps\n", factor,
		             report.estimateBefore, run->snapshot()->newtonIterations );
	}
}

/*
 * AT OR BELOW THE TARGET AN ADAPT CHANGES NOTHING: no solve, the same
 * generation, the same snapshot, every byte of the dataset. And ETA IS THE
 * SAME BITS AT EVERY THREAD COUNT (ADAPTIVE-SESSION-PLAN.md section 5): the
 * estimate an adapt reads, on the cut rule with the exterior coupling and
 * the transferred datum, at one thread and at four, on the one held state.
 * The mesh an adapt marks at each count is
 * anAdaptiveSessionResolvesAdaptsAndReopens'.
 */
BOOST_AUTO_TEST_CASE( anAdaptBelowTargetChangesNothingAtEveryThreadCount, *boost::unit_test::label( "adapt" ) )
{
	auto run = adaptiveMirror();
	std::shared_ptr<meq::EquilibriumSnapshot const> const before = run->snapshot();
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "adapt-below-before" ) ) == meq::Solved );
	std::shared_ptr<meq::Dataset const> const written = run->dataset();

	meq::Run::AdaptReport const report = run->adapt();
	BOOST_TEST_REQUIRE( ( report.outcome == Outcome::Unchanged ), "eta " << report.estimateBefore
	                    << " against " << report.target << ": " << report.reason );
	BOOST_TEST( report.estimateBefore <= adaptTarget );
	BOOST_TEST( report.cycles == 0 );
	BOOST_TEST( report.generation == 0u );
	BOOST_TEST( run->generation() == 0u );
	BOOST_TEST( run->snapshot() == before, "an unchanged adapt replaced the snapshot" );
	BOOST_TEST( run->dataset() == written, "an unchanged adapt replaced dataset()" );
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "adapt-below-after" ) ) == meq::Solved );
	requireSameDataset( *written, *run->dataset() );

	// Eta at one thread and at four.
	int const threads = omp_get_max_threads();
	omp_set_num_threads( 1 );
	meq::Run::AdaptReport const one = run->adapt();
	omp_set_num_threads( 4 );
	meq::Run::AdaptReport const four = run->adapt();
	omp_set_num_threads( threads );
	BOOST_TEST_REQUIRE( ( one.outcome == Outcome::Unchanged && four.outcome == Outcome::Unchanged ) );
	BOOST_TEST( std::memcmp( &one.estimateBefore, &four.estimateBefore, sizeof( double ) ) == 0,
	            "eta " << one.estimateBefore << " at one thread, " << four.estimateBefore << " at four" );
}

/*
 * ONE ADAPTIVE SESSION THROUGH ITS GENERATIONS (ADAPTIVE-SESSION-PLAN.md
 * section 2), under PARDISO's reproducible mode, with two more sessions that
 * meet it at the stronger density:
 *
 *  - A RESOLVE NEVER REMESHES, under [adaptivity] too: it solves once, on
 *    the mesh the run holds, in the generation it holds.
 *  - ABOVE THE TARGET, THE NEXT GENERATION AT THE SAME INPUTS: the loop
 *    from the opening mesh to the target, its answer the same inputs' (the
 *    fingerprint the held state's), so a resolve of unchanged tables takes
 *    no Newton step; and a snapshot of the older generation is refused by
 *    name, by resolve() and by a hold, with the run untouched.
 *  - THE ADAPTED MESH IS A FUNCTION OF THE STATE ALONE (section 2.1): this
 *    session, and another that went to the stronger density, on, and was
 *    held back at the same state to the bit, adapt to the same mesh, the
 *    same answer. Both adapt at four threads, so that only the history
 *    differs.
 *  - ETA IS THE SAME BITS AT EVERY THREAD COUNT (section 5): the mesh an
 *    adapt marks, from two sessions at the same state, this one adapting at
 *    four threads and a third at one.
 *  - THE LINES A TRANSPORT CODE READS KEEP THEIR MEANING ACROSS
 *    GENERATIONS: the same decisions, the same psi_N and node counts, and
 *    each line's values those of the same inputs on another mesh.
 *  - A RESOLVE AFTER AN ADAPT IS A FRESH SESSION ON THAT MESH, to the bit
 *    (section 2.4). The adapted session's .nc reopens a session on the mesh
 *    it was adapted to: the restart rebuilds the domain from the file's
 *    refined background, takes the whole iterate and, at the file's inputs,
 *    no Newton step, so the reopened session holds the adapted one's state
 *    byte for byte, in its own generation 0. From there the two resolve the
 *    same step to the same bits, each on a fresh solver (this session's
 *    spare released); and each adapts from the configuration's opening mesh,
 *    not the file's, to the same mesh.
 */
BOOST_AUTO_TEST_CASE( anAdaptiveSessionResolvesAdaptsAndReopens, *boost::unit_test::label( "adapt" ) )
{
	int const threads = omp_get_max_threads();
	auto run = adaptiveMirror();

	// A RESOLVE NEVER REMESHES.
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	BOOST_TEST_REQUIRE( first->mesh != nullptr, "a snapshot carries its generation's mesh" );
	BOOST_TEST( first->generation == 0u );
	BOOST_TEST_REQUIRE( run->resolve( stronger() ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const before = run->snapshot();
	BOOST_TEST( before->generation == 0u );
	BOOST_TEST( before->mesh == first->mesh, "a resolve changed the mesh" );
	BOOST_TEST( before->state.size() == first->state.size() );
	BOOST_TEST( run->generation() == 0u );

	// The session that went there, on, and was held back at the inputs it
	// answers: Omega back too.
	auto wandered = adaptiveMirror();
	BOOST_TEST_REQUIRE( wandered->resolve( stronger() ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const there = wandered->snapshot();
	BOOST_TEST_REQUIRE( wandered->resolve( changed() ) == meq::Solved );
	meq::SessionInput hold;
	hold.profiles = stronger();
	hold.profiles[ "Omega" ] = mirrorTable( "Omega" );
	hold.hold = true;
	BOOST_TEST_REQUIRE( wandered->resolve( hold, there ) == meq::Solved );
	bool const wanderedHere = sameBits( before->state, wandered->snapshot()->state );
	BOOST_TEST( wanderedHere, "the two sessions' states differ before the adapt" );

	// The session that adapts at one thread.
	auto serial = adaptiveMirror();
	BOOST_TEST_REQUIRE( serial->resolve( stronger() ) == meq::Solved );
	bool const serialHere = sameBits( serial->snapshot()->state, before->state );
	BOOST_TEST( serialHere, "the one-thread session's state differs from the four-thread one's before the adapt" );

	omp_set_num_threads( 4 );
	meq::Run::AdaptReport const report = run->adapt();
	meq::Run::AdaptReport const byWandered = wandered->adapt();
	omp_set_num_threads( 1 );
	meq::Run::AdaptReport const bySerial = serial->adapt();
	omp_set_num_threads( threads );

	// ABOVE THE TARGET, THE NEXT GENERATION.
	BOOST_TEST_REQUIRE( ( report.outcome == Outcome::Adapted ), "eta " << report.estimateBefore
	                    << " against " << report.target << ": " << report.reason );
	std::printf( "\n  an adapt: eta %.4e -> %.4e against %.4e, %d -> %d elements in %d cycles\n",
	             report.estimateBefore, report.estimateAfter, report.target, report.elementsBefore,
	             report.elementsAfter, report.cycles );
	BOOST_TEST( report.estimateBefore > adaptTarget );
	BOOST_TEST( report.estimateAfter <= adaptTarget );
	BOOST_TEST( report.generation == 1u );
	BOOST_TEST( run->generation() == 1u );

	std::shared_ptr<meq::EquilibriumSnapshot const> const adapted = run->snapshot();
	BOOST_TEST( adapted->generation == 1u );
	BOOST_TEST( adapted->sequence > before->sequence );
	BOOST_TEST_REQUIRE( ( adapted->mesh && before->mesh ) );
	BOOST_TEST( *adapted->mesh != *before->mesh, "the adapt kept the mesh" );
	BOOST_TEST( adapted->inputFingerprint == before->inputFingerprint, "the adapt changed the inputs" );

	// THE ADAPTED MESH IS A FUNCTION OF THE STATE ALONE.
	BOOST_TEST( ( byWandered.outcome == Outcome::Adapted ), "the wandered session did not adapt: "
	            << byWandered.reason );
	if ( wanderedHere && byWandered.outcome == Outcome::Adapted )
	{
		BOOST_TEST( *adapted->mesh == *wandered->snapshot()->mesh, "the two adapted to different meshes" );
		BOOST_TEST( sameBits( adapted->state, wandered->snapshot()->state ) );
	}
	wandered.reset();

	// ETA, AND THE MESH IT MARKS, AT ONE THREAD AND AT FOUR.
	BOOST_TEST( ( bySerial.outcome == Outcome::Adapted ), "the one-thread session did not adapt: "
	            << bySerial.reason );
	if ( serialHere && bySerial.outcome == Outcome::Adapted )
	{
		BOOST_TEST( std::memcmp( &bySerial.estimateAfter, &report.estimateAfter, sizeof( double ) ) == 0 );
		BOOST_TEST( *serial->snapshot()->mesh == *adapted->mesh,
		            "one thread and four adapted to different meshes" );
	}
	serial.reset();

	// THE SERVED LINES KEEP THEIR MEANING.
	BOOST_TEST_REQUIRE( ( before->mirror && adapted->mirror ) );
	BOOST_TEST( adapted->mirrorDecisions.lines == before->mirrorDecisions.lines );
	BOOST_TEST( adapted->mirrorDecisions.nodes == before->mirrorDecisions.nodes );
	BOOST_TEST( adapted->mirrorDecisions.bandPsiNodes == before->mirrorDecisions.bandPsiNodes );
	BOOST_TEST( adapted->mirrorDecisions.bandSigmaNodes == before->mirrorDecisions.bandSigmaNodes );
	BOOST_TEST( adapted->mirrorDecisions.bandSigmaDomains == before->mirrorDecisions.bandSigmaDomains );
	BOOST_TEST( adapted->mirrorDecisions.fieldDegree == before->mirrorDecisions.fieldDegree );
	BOOST_TEST_REQUIRE( adapted->mirror->lines.size() == before->mirror->lines.size() );
	{
		std::vector<std::vector<double>> const a = columnsOf( *adapted->mirror );
		std::vector<std::vector<double>> const b = columnsOf( *before->mirror );
		BOOST_TEST_REQUIRE( a.size() == b.size() );
		for ( std::size_t c = 0; c < a.size(); ++c )
			BOOST_TEST( a[ c ].size() == b[ c ].size(), "column " << c << " changed its length" );
		double gap = 0.0;
		for ( std::size_t k = 0; k < adapted->mirror->lines.size(); ++k )
		{
			meq::MirrorFieldLine const &x = adapted->mirror->lines[ k ];
			meq::MirrorFieldLine const &y = before->mirror->lines[ k ];
			BOOST_TEST( x.normalisedFlux == y.normalisedFlux );
			gap = std::max( gap, std::abs( x.rMidplane - y.rMidplane )/std::abs( y.rMidplane ) );
		}
		std::printf( "\n  R_mid across the adapt, largest relative move over the lines: %.3e\n", gap );
		BOOST_TEST( gap < 1.0e-3, "the lines moved by " << gap << " at the same inputs" );
	}

	// A RESOLVE AFTER AN ADAPT IS A FRESH SESSION ON THAT MESH: the adapted
	// state written and reopened.
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "adapted" ) ) == meq::Solved );
	meq::RunOptions options = reproducible( mirrorOptions( adaptiveMirrorText( adaptTarget, 4 ), stronger() ) );
	options.restartFrom = stem( "adapted" ) + ".nc";
	auto reopened = solvedMirror( options );
	std::shared_ptr<meq::EquilibriumSnapshot const> const opened = reopened->snapshot();
	BOOST_TEST( opened->generation == 0u, "a restarted run is a fresh session" );
	BOOST_TEST_REQUIRE( ( opened->mesh && adapted->mesh ) );
	BOOST_TEST_REQUIRE( *opened->mesh == *adapted->mesh, "the restart did not reopen on the adapted mesh" );
	BOOST_TEST( opened->inputFingerprint == adapted->inputFingerprint );
	BOOST_TEST( opened->newtonIterations == 0, "the restart at the file's inputs took "
	            << opened->newtonIterations << " Newton steps" );
	BOOST_TEST_REQUIRE( sameBits( opened->state, adapted->state ), "the restart's state is not the file's" );
	// And the border's unknowns beside the state.
	auto same = []( double a, double b ) { return std::memcmp( &a, &b, sizeof( double ) ) == 0; };
	BOOST_TEST( same( opened->psiAxis, adapted->psiAxis ), opened->psiAxis << " against " << adapted->psiAxis );
	BOOST_TEST( same( opened->psiBoundary, adapted->psiBoundary ),
	            opened->psiBoundary << " against " << adapted->psiBoundary );
	BOOST_TEST( same( opened->psiInner, adapted->psiInner ), opened->psiInner << " against " << adapted->psiInner );
	BOOST_TEST( same( opened->profileScale, adapted->profileScale ) );
	BOOST_TEST( sameBits( opened->exteriorCoefficients, adapted->exteriorCoefficients ) );
	BOOST_TEST( sameBits( opened->midplaneGaugeKnots, adapted->midplaneGaugeKnots ) );
	BOOST_TEST( sameBits( opened->midplaneGaugeCrossings, adapted->midplaneGaugeCrossings ) );
	BOOST_TEST( ( same( opened->axisR, adapted->axisR ) && same( opened->axisZ, adapted->axisZ ) ) );

	// THE SAME INPUTS WITHIN THE GENERATION: no Newton step.
	BOOST_TEST_REQUIRE( run->resolve( {} ) == meq::Solved );
	BOOST_TEST( run->snapshot()->newtonIterations == 0 );
	BOOST_TEST( run->snapshot()->mesh == adapted->mesh );

	// The older generation's snapshot, by name, the run untouched.
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = run->snapshot();
	try
	{
		run->resolve( {}, before );
		BOOST_ERROR( "a resolve warm from the older generation's snapshot was taken" );
	}
	catch ( std::invalid_argument const &error )
	{
		BOOST_TEST( std::string( error.what() ).find( "generation" ) != std::string::npos, error.what() );
	}
	meq::SessionInput older;
	older.profiles = stronger();
	older.hold = true;
	BOOST_CHECK_THROW( run->resolve( older, before ), std::invalid_argument );
	BOOST_TEST( run->snapshot() == held, "a refused snapshot moved the run" );

	// The adapted session and the reopened one resolve the same step, each on
	// a fresh solver, as the first resolve after an adapt and after a solve.
	run->releaseSpareSolver();
	BOOST_TEST_REQUIRE( run->resolve( changed() ) == meq::Solved );
	BOOST_TEST_REQUIRE( reopened->resolve( changed() ) == meq::Solved );
	BOOST_TEST( reopened->snapshot()->newtonIterations == run->snapshot()->newtonIterations );
	BOOST_TEST( sameBits( reopened->snapshot()->state, run->snapshot()->state ),
	            "a resolve after the adapt is not the fresh session's" );

	// Each adapts from the configuration's opening mesh, at a density the
	// adapted mesh no longer meets.
	meq::ProfileTables const strongest =
		{ { "species.electron.Density", mirrorTable( "species.electron.Density", 2.0*strongerFactor ) } };
	BOOST_TEST_REQUIRE( run->resolve( strongest ) == meq::Solved );
	BOOST_TEST_REQUIRE( reopened->resolve( strongest ) == meq::Solved );
	meq::Run::AdaptReport const again = run->adapt();
	meq::Run::AdaptReport const reopenedAgain = reopened->adapt();
	std::printf( "\n  after the restart, an adapt at %.2g x the density: eta %.4e -> %.4e, %d -> %d elements\n",
	             2.0*strongerFactor, reopenedAgain.estimateBefore, reopenedAgain.estimateAfter,
	             reopenedAgain.elementsBefore, reopenedAgain.elementsAfter );
	BOOST_TEST_REQUIRE( ( again.outcome == Outcome::Adapted && reopenedAgain.outcome == Outcome::Adapted ),
	                    "eta " << again.estimateBefore << " and " << reopenedAgain.estimateBefore
	                    << " against " << adaptTarget );
	BOOST_TEST( reopened->generation() == 1u );
	BOOST_TEST( *reopened->snapshot()->mesh == *run->snapshot()->mesh,
	            "the reopened session did not adapt from the opening mesh" );
	BOOST_TEST( sameBits( reopened->snapshot()->state, run->snapshot()->state ) );
}

/*
 * A FAILED ADAPT LEAVES THE SESSION AS IT WAS: a target the loop cannot reach
 * in its cycles, so the adapt runs them all and is undone -- the mesh, the
 * generation, the snapshot and every byte of dataset() -- and the session
 * resolves after it.
 */
BOOST_AUTO_TEST_CASE( aFailedAdaptLeavesTheSessionAsItWas, *boost::unit_test::label( "adapt" ) )
{
	auto run = adaptiveMirror( 1.0e-14, 2 );
	std::shared_ptr<meq::EquilibriumSnapshot const> const before = run->snapshot();
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "adapt-failed-before" ) ) == meq::Solved );
	std::shared_ptr<meq::Dataset const> const written = run->dataset();

	meq::Run::AdaptReport const report = run->adapt();
	BOOST_TEST_REQUIRE( ( report.outcome == Outcome::Failed ), "the adapt did not fail: " << report.reason );
	BOOST_TEST( !report.reason.empty() );
	BOOST_TEST( report.generation == 0u );
	BOOST_TEST( run->generation() == 0u );
	BOOST_TEST( run->snapshot() == before, "a failed adapt replaced the snapshot" );
	BOOST_TEST( run->dataset() == written, "a failed adapt replaced dataset()" );
	BOOST_TEST_REQUIRE( run->writeRestart( stem( "adapt-failed-after" ) ) == meq::Solved );
	requireSameDataset( *written, *run->dataset() );

	BOOST_TEST_REQUIRE( run->resolve( changed() ) == meq::Solved );
	BOOST_TEST( run->snapshot()->sequence == before->sequence + 1 );
	BOOST_TEST( run->snapshot()->mesh == before->mesh );
}

/*
 * WHAT CANNOT ADAPT IS REFUSED BY NAME, the run untouched: a configuration
 * with no [adaptivity], and an adaptive run on the fitted path, which
 * refines its mesh in place and holds no opening mesh -- and so writes no
 * refined background, and a re-solve from its file is refused.
 */
BOOST_AUTO_TEST_CASE( whatCannotAdaptIsRefusedByName, *boost::unit_test::label( "adapt" ) )
{
	auto fixed = solvedMirror( mirrorOptions( mirrorText( 2, true ) ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const held = fixed->snapshot();
	meq::Run::AdaptReport const report = fixed->adapt();
	BOOST_TEST( ( report.outcome == Outcome::Refused ) );
	BOOST_TEST( report.reason.find( "[adaptivity]" ) != std::string::npos, report.reason );
	BOOST_TEST( fixed->snapshot() == held );

	std::string text = meq::test::shippedConfig( "examples/rotating-normalised.toml" );
	text += "\n[adaptivity]\nEnabled = true\nMaxIterations = 2\nTargetError = 1.0e-14\n";
	meq::RunOptions options;
	options.configPath = rotating;
	options.configText = text;
	options.version = "RunSession";
	auto fitted = std::make_unique<meq::Run>( options );
	BOOST_TEST_REQUIRE( fitted->prepare() == meq::Solved );
	BOOST_TEST_REQUIRE( fitted->solve() == meq::Solved );
	meq::Run::AdaptReport const onFitted = fitted->adapt();
	BOOST_TEST( ( onFitted.outcome == Outcome::Refused ) );
	BOOST_TEST( onFitted.reason.find( "fitted path" ) != std::string::npos, onFitted.reason );

	// Nor can it resume on its adapted mesh: its file carries no refined
	// background, so a re-solve from it is refused rather than adapted again.
	BOOST_TEST_REQUIRE( fitted->writeRestart( stem( "fitted-adaptive" ) ) == meq::Solved );
	options.restartFrom = stem( "fitted-adaptive" ) + ".nc";
	auto refitted = std::make_unique<meq::Run>( options );
	BOOST_TEST( refitted->prepare() == meq::ConfigurationError );

	auto unsolved = std::make_unique<meq::Run>( mirrorOptions( adaptiveMirrorText( adaptTarget, 4 ) ) );
	BOOST_TEST_REQUIRE( unsolved->prepare() == meq::Solved );
	BOOST_CHECK_THROW( unsolved->adapt(), std::logic_error );
}

BOOST_AUTO_TEST_SUITE_END()

#endif

/*
 * THE INNER LABEL'S WIDTH IS InnerWidthFraction OF THE VACUUM'S ROOM
 * (SMOOTH-LABEL-EXTENSION-PLAN.md section 3, Where the inner extension
 * ends): the fixture's densities are flat at the inner label, so its zero is
 * exactly f ( Psi_ax,vac - 1 ) past it, the room the [[coils]]' filaments
 * leave between the electrode's flux and the axis's (psi = 0 on R = 0),
 * computed independently (tools/mirror-band/width_cells.py, the filaments'
 * elliptic integrals in scipy): 0.09324324790070505. At the default third
 * and off it, at a half; the outer label keeps Width.
 */
BOOST_AUTO_TEST_CASE( theInnerWidthIsTheFractionOfTheVacuumsRoom, *boost::unit_test::label( "long" ) *boost::unit_test::label( "extension" ) )
{
	namespace session = meq::test::session;
	double const room = 0.09324324790070505;
	for ( double fraction : { 1.0/3.0, 0.5 } )
	{
		std::string text = session::mirrorText( 2, false ) + "\n[source.extension]\nType = \"smooth\"\nWidth = 0.05\n";
		if ( fraction != 1.0/3.0 )
			text += "InnerWidthFraction = 0.5\n";
		auto run = session::solvedMirror( session::mirrorOptions( text ) );
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run->snapshot();
		std::printf( "  InnerWidthFraction %g: the support ( %.12f, %.12f ]\n", fraction, state->plasmaSupportLower,
		             state->plasmaSupportUpper );
		BOOST_TEST( state->plasmaSupportUpper - 1.0 == fraction*room, boost::test_tools::tolerance( 1.0e-9 ) );
		BOOST_TEST( -state->plasmaSupportLower == 0.05, boost::test_tools::tolerance( 1.0e-9 ) );
	}
}

/*
 * THE FIXED RULE WHERE THE EXTENSION ACTS (SMOOTH-LABEL-EXTENSION-PLAN.md
 * SL-2): the box's default cut rule gives way to the fixed rule of order 2k
 * plus [source.extension] QuadratureExtraOrder (4, and 6 off the default)
 * where the extension acts, in the midplane gauge, where omega's term puts
 * a jump in F at both labels; a CutRule = true the file writes is refused
 * there, and so is an order past MFEM's positive triangle rules; where the
 * extension acts at neither label -- the fixed radius, every table flat
 * there, F exactly zero -- the cut rule stays.
 */
BOOST_AUTO_TEST_CASE( whereTheExtensionActsTheFixedRuleIsTaken, *boost::unit_test::label( "long" ) *boost::unit_test::label( "extension" ) )
{
	namespace session = meq::test::session;
	std::string const extension = "\n[source.extension]\nType = \"smooth\"\nWidth = 0.05\n";
	auto edited = []( std::string text, std::string const &from, std::string const &to )
	{
		std::size_t const at = text.find( from );
		BOOST_TEST_REQUIRE( at != std::string::npos, "the mirror fixture has no " << from );
		return text.replace( at, from.size(), to );
	};
	std::string const midplane = session::mirrorText( 2, true );
	BOOST_TEST_REQUIRE( midplane.find( "CutRule" ) == std::string::npos );
	for ( int order : { -1, 6 } )
	{
		std::string const text = midplane + extension
		                         + ( order < 0 ? std::string() : "QuadratureExtraOrder = " + std::to_string( order ) + "\n" );
		auto run = session::solvedMirror( session::mirrorOptions( text ) );
		std::shared_ptr<meq::EquilibriumSnapshot const> const state = run->snapshot();
		BOOST_TEST( state->plasmaSupportLower < 0.0 );
		BOOST_TEST( !state->cutRule );
		BOOST_TEST( state->sourceQuadratureExtraOrder == ( order < 0 ? 4 : order ) );
	}
	{
		meq::Run run( session::mirrorOptions( edited( midplane, "\nPolynomialDegree = 2\n",
		                                              "\nPolynomialDegree = 2\nCutRule = true\n" ) + extension ) );
		BOOST_TEST( run.prepare() == meq::ConfigurationError );
	}
	{
		meq::Run run( session::mirrorOptions( midplane + extension + "QuadratureExtraOrder = 22\n" ) );
		BOOST_TEST( run.prepare() == meq::ConfigurationError );
	}
	std::string const fixedRadius = edited( midplane, "\nMu0 = ", "\nReferenceRadius = 0.213\nMu0 = " );
	auto run = session::solvedMirror( session::mirrorOptions( fixedRadius + extension ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const state = run->snapshot();
	BOOST_TEST( state->plasmaSupportLower == 0.0 );
	BOOST_TEST( state->plasmaSupportUpper == 1.0 );
	BOOST_TEST( state->cutRule );
}

/*
 * ROUTE A'S CONTENTS BESIDE [source.extension] (SMOOTH-LABEL-EXTENSION-PLAN.md
 * SL-3): the rows hold the contents on the band, Psi in [ 0, 1 ], MaNTA's
 * V' < n_s > there, and the extension's particles past the labels are a
 * modelling artefact recorded beside them, per species, positive. The
 * fixture in the midplane gauge, where its flat tables' F jumps at the
 * labels through omega and the extension acts, on the fixed rule, its flat
 * densities ending at Width 0.05 outside and at a third of the vacuum's room
 * inside, short of the axis. The content resolves; an
 * unchanged content resolves in no Newton step to the same bits; a changed
 * content reaches the same answer warm from the last content state and from
 * the table state -- which holds only if the extension, its support and the
 * gauge's knots over it are the inputs' alone, the same from every start
 * and on the session's reused solver.
 */
BOOST_AUTO_TEST_CASE( aContentSessionBesideTheLabelExtensionResolvesWarm, *boost::unit_test::label( "long" ) *boost::unit_test::label( "extension" ) )
{
	namespace session = meq::test::session;
	std::string const text = session::mirrorText( 2, false )
	                         + "\n[source.extension]\nType = \"smooth\"\nWidth = 0.05\n";
	auto run = session::solvedMirror( session::mirrorOptions( text ) );
	std::shared_ptr<meq::EquilibriumSnapshot const> const tableState = run->snapshot();
	BOOST_TEST_REQUIRE( run->resolve( session::routeAInput( 1.0 ) ) == meq::Solved, "the first content resolve" );
	std::shared_ptr<meq::EquilibriumSnapshot const> const first = run->snapshot();
	std::printf( "\n  route A beside the extension: the first resolve took %d Newton steps\n",
	             first->newtonIterations );
	BOOST_TEST_REQUIRE( first->contentBeyondLabels.size() == 2u );
	for ( auto const &entry : first->contentBeyondLabels )
	{
		std::printf( "  %s: %.4e of its band content past the labels\n", entry.first.c_str(), entry.second );
		BOOST_TEST( entry.second > 0.0, entry.first );
	}

	auto support = []( char const *what, meq::EquilibriumSnapshot const &state )
	{
		std::printf( "  %s: the support ( %.15f, %.15f ], %d Newton steps\n", what, state.plasmaSupportLower,
		             state.plasmaSupportUpper, state.newtonIterations );
	};
	support( "the table state", *tableState );
	support( "the first content resolve", *first );
	BOOST_TEST_REQUIRE( run->resolve( session::routeAInput( 1.0 ) ) == meq::Solved );
	support( "the same content again", *run->snapshot() );
	BOOST_TEST( run->snapshot()->newtonIterations == 0 );
	BOOST_TEST( sameBits( run->snapshot()->state, first->state ) );

	BOOST_TEST_REQUIRE( run->resolve( session::routeAInput( 1.01, 1.01 ) ) == meq::Solved );
	std::shared_ptr<meq::EquilibriumSnapshot const> const warm = run->snapshot();
	support( "content 1% up, warm", *warm );
	BOOST_TEST_REQUIRE( run->resolve( session::routeAInput( 1.01, 1.01 ), tableState ) == meq::Solved );
	support( "content 1% up, from the table state", *run->snapshot() );
	double const gap = relativeGap( run->snapshot()->state, warm->state );
	std::printf( "  content 1%% up: %d steps warm, %d from the table state, %.3e apart\n", warm->newtonIterations,
	             run->snapshot()->newtonIterations, gap );
	BOOST_TEST( gap <= meq::defaultAccuracyTarget );
}
