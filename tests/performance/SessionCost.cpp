/*
 * WHERE A RESOLVE'S TIME GOES -- a timing, so not a ctest (tests/performance).
 *
 *     SessionCost <config.toml> [ <resolves> ]
 *
 * Prepares and solves the configuration, then resolves it <resolves> times
 * (default 4), each with the rotating source's Omega 0.1% further up, and after
 * each writes the restart file with [--profile]'s leg table on stdout: the
 * fresh solver's construction ("of which makeSolver"), the solve's own legs
 * (re-assembly, trace factorisation -- which includes the symbolic analysis --
 * backsolves, constraint location) and what the driver does around them. The
 * whole resolve and the whole file restart (PY-3's route: a new run restarted
 * from the .nc) are timed beside them, from the same state to the same tables.
 *
 *     SessionCost --solver [ <cells> ]
 *
 * THE SAME QUESTION ONE LEVEL DOWN, of GradShafranovSolver itself, on
 * SafetyFactorSolver's box: equilibrium A, then B (gg' 1% stronger) warm from
 * A's state, three ways -- a FRESH solver seeded with A's state; the SAME solver
 * that solved A, its source's gg' swapped in place and re-seeded with A's state;
 * and that again with setTraceAnalysisRetained(), so the symbolic analysis
 * carries over -- and B once more on the reused solver after it has solved B,
 * which is the history question. Wall time of solve(), its re-assembly and
 * trace-factorisation legs, the symbolic analyses, and whether each B is the
 * fresh B to the bit. MEASUREMENTS.md M-SESSION-5.
 *
 * MKL_NUM_THREADS=1, and read ratios: no wall time on a shared machine is a
 * measurement (MEASUREMENTS.md, M-SESSION-3).
 */

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <filesystem>
#include <memory>
#include <string>

#include "mfem.hpp"

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Run.hpp"
#include "meq/Source.hpp"


namespace
{
	meq::ProfileTable omega( double value )
	{
		meq::ProfileTable table;
		table.knots = { meq::Knot{ -0.5, value, 0.0 }, meq::Knot{ 1.5, value, 0.0 } };
		return table;
	}

	std::unique_ptr<meq::Run> solved( std::string const &config, meq::ProfileTables const &tables,
	                                  std::string const &restart, bool profile )
	{
		meq::RunOptions options;
		options.configPath = config;
		options.profiles = tables;
		options.restartFrom = restart;
		options.wantProfile = profile;
		options.version = "SessionCost";
		auto run = std::make_unique<meq::Run>( options );
		if ( run->prepare() != meq::Solved || run->solve() != meq::Solved )
		{
			std::fprintf( stderr, "SessionCost: %s does not solve\n", config.c_str() );
			std::exit( 1 );
		}
		return run;
	}
}

namespace
{
	std::shared_ptr<meq::Profile const> linearGGPrime( double a, double b )
	{
		std::vector<meq::Knot> knots;
		for ( double x : { 0.0, 1.0 } )
			knots.push_back( meq::Knot{ x, b*( a + b*x ), b*b } );
		return std::make_shared<meq::SplineProfile const>( std::move( knots ) );
	}

	struct Seeded
	{
		std::unique_ptr<meq::NormalisedMHDSource> source;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		std::unique_ptr<mfem::GridFunction> guess;
	};

	void seed( Seeded &s, mfem::Vector const &state, double psiAxis )
	{
		s.guess = std::make_unique<mfem::GridFunction>( s.solver->potential().FESpace() );
		int const offset = s.solver->flux().Size();
		for ( int i = 0; i < s.guess->Size(); ++i )
			( *s.guess )( i ) = state( offset + i );
		s.solver->setInitialGuess( *s.guess );
		s.solver->setInitialState( state, {} );
		s.solver->setAxisFluxInitial( psiAxis );
	}

	Seeded make( mfem::Mesh &mesh, std::shared_ptr<meq::Profile const> const &ggPrime,
	             double psiAxisGuess, bool retained )
	{
		Seeded s;
		s.source = std::make_unique<meq::NormalisedMHDSource>(
			std::make_shared<meq::ConstantProfile const>( 0.45 ), ggPrime, 1.0, 1.0 );
		s.solver = std::make_unique<meq::GradShafranovSolver>( mesh, 2 );
		s.solver->setSource( *s.source, psiAxisGuess );
		static mfem::ConstantCoefficient zero( 0.0 );
		s.solver->setBoundaryData( zero );
		s.solver->setNewtonControl( 1.0e-12, 1.0e-14, 60 );
		s.solver->setTraceAnalysisRetained( retained );
		return s;
	}

	struct Timed
	{
		double wall = 0.0;
		double prepare = 0.0;
		double factor = 0.0;
		long symbolic = 0;
		int newton = 0;
		mfem::Vector state;
		double psiAxis = 0.0;
	};

	Timed timedSolve( meq::GradShafranovSolver &solver )
	{
		using Clock = std::chrono::steady_clock;
		Clock::time_point const t0 = Clock::now();
		solver.solve();
		Timed out;
		out.wall = std::chrono::duration<double>( Clock::now() - t0 ).count();
		out.prepare = solver.stepProfile().prepareSeconds;
		out.factor = solver.stepProfile().traceFactorSeconds;
		out.symbolic = solver.symbolicFactorisations();
		out.newton = solver.newtonIterations();
		out.state = solver.state();
		out.psiAxis = solver.psiAxis();
		return out;
	}

	bool sameBits( mfem::Vector const &a, mfem::Vector const &b )
	{
		return a.Size() == b.Size()
		       && std::memcmp( a.GetData(), b.GetData(), sizeof( mfem::real_t )*a.Size() ) == 0;
	}

	double gap( mfem::Vector const &a, mfem::Vector const &b )
	{
		mfem::Vector d( a );
		d -= b;
		return d.Normlinf()/b.Normlinf();
	}

	int solverExperiment( int cells )
	{
		// SafetyFactorSolver's box, tests/convergence/ConvergenceHarness.hpp's
		// standardBox() and makeMesh(), without the harness's Boost.Test.
		struct
		{
			double minRadius = 0.6, zMin = -0.6;
			double width() const { return 0.8; }
			double height() const { return 1.2; }
		} const box;
		mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D( cells, cells, mfem::Element::TRIANGLE,
		                                               false, box.width(), box.height() );
		mesh.Transform( []( mfem::Vector const &in, mfem::Vector &out )
		{
			out( 0 ) = in( 0 ) + 0.6;
			out( 1 ) = in( 1 ) - 0.6;
		} );
		auto ggA = linearGGPrime( 2.20, 0.55 );
		auto ggB = linearGGPrime( 2.20, 0.55*1.01 );
		mfem::FunctionCoefficient bump(
			[ box ]( mfem::Vector const &x )
			{
				return 0.30*std::sin( M_PI*( x( 0 ) - box.minRadius )/box.width() )
				       *std::sin( M_PI*( x( 1 ) - box.zMin )/box.height() );
			} );

		using Clock = std::chrono::steady_clock;
		Clock::time_point t0 = Clock::now();
		Seeded first = make( mesh, ggA, 0.30, false );
		double const construct = std::chrono::duration<double>( Clock::now() - t0 ).count();
		first.solver->setInitialGuess( bump );
		Timed const a = timedSolve( *first.solver );

		// Fresh B, the reference.
		t0 = Clock::now();
		Seeded fresh = make( mesh, ggB, a.psiAxis, false );
		double const freshConstruct = std::chrono::duration<double>( Clock::now() - t0 ).count();
		seed( fresh, a.state, a.psiAxis );
		Timed const freshB = timedSolve( *fresh.solver );

		std::printf( "\nSESSIONCOST solver on the box, n = %d, k = 2: %d trace dofs\n", cells,
		             fresh.solver->numTraceDofs() );
		std::printf( "SESSIONCOST %-34s %9s %9s %9s %6s %6s  %s\n", "", "solve s", "prepare",
		             "factor", "symb", "Newton", "against fresh B" );
		std::printf( "SESSIONCOST %-34s %9.4f %9s %9s %6s %6s\n", "construction (ctor .. setters)",
		             freshConstruct, "", "", "", "" );
		std::printf( "SESSIONCOST %-34s %9.4f %9.4f %9.4f %6ld %6d\n", "A, cold", a.wall, a.prepare,
		             a.factor, a.symbolic, a.newton );
		std::printf( "SESSIONCOST %-34s %9.4f %9.4f %9.4f %6ld %6d  reference\n", "B on a fresh solver",
		             freshB.wall, freshB.prepare, freshB.factor, freshB.symbolic, freshB.newton );
		(void)construct;

		for ( int variant = 0; variant < 3; ++variant )
		{
			bool const retained = variant == 2;
			bool const reset = variant >= 1;
			Seeded reused = make( mesh, ggA, 0.30, retained );
			reused.solver->setInitialGuess( bump );
			Timed const again = timedSolve( *reused.solver );
			(void)again;
			reused.source->setGGPrime( ggB );
			if ( reset )
				reused.solver->resetSolveHistory();
			seed( reused, a.state, a.psiAxis );
			Timed const b1 = timedSolve( *reused.solver );
			if ( reset )
				reused.solver->resetSolveHistory();
			seed( reused, a.state, a.psiAxis );
			Timed const b2 = timedSolve( *reused.solver );
			char label[ 64 ];
			std::snprintf( label, sizeof label, "B on A's solver%s%s", reset ? ", reset" : "",
			               retained ? ", analysis kept" : "" );
			std::printf( "SESSIONCOST %-34s %9.4f %9.4f %9.4f %6ld %6d  %s (%.2e)\n", label, b1.wall,
			             b1.prepare, b1.factor, b1.symbolic, b1.newton,
			             sameBits( b1.state, freshB.state ) ? "same bits" : "DIFFERENT",
			             gap( b1.state, freshB.state ) );
			std::snprintf( label, sizeof label, "  and B again on it" );
			std::printf( "SESSIONCOST %-34s %9.4f %9.4f %9.4f %6ld %6d  %s (%.2e)\n", label, b2.wall,
			             b2.prepare, b2.factor, b2.symbolic, b2.newton,
			             sameBits( b2.state, freshB.state ) ? "same bits" : "DIFFERENT",
			             gap( b2.state, freshB.state ) );
		}
		return 0;
	}
}

int main( int argc, char **argv )
{
	if ( argc >= 2 && std::string( argv[ 1 ] ) == "--solver" )
		return solverExperiment( argc > 2 ? std::atoi( argv[ 2 ] ) : 24 );
	if ( argc < 2 )
	{
		std::fprintf( stderr, "usage: SessionCost <config.toml> [ <resolves> ]\n" );
		return 1;
	}
	std::string const config = std::filesystem::absolute( argv[ 1 ] ).string();
	int const resolves = argc > 2 ? std::atoi( argv[ 2 ] ) : 4;
	std::string const stem = std::filesystem::absolute( "SessionCost-state" ).string();

	using Clock = std::chrono::steady_clock;
	auto seconds = []( Clock::time_point from )
	{
		return std::chrono::duration<double>( Clock::now() - from ).count();
	};

	auto run = solved( config, {}, "", true );
	for ( int i = 1; i <= resolves; ++i )
	{
		meq::ProfileTables const step = { { "Omega", omega( 4.0e5*( 1.0 + 1.0e-3*i ) ) } };

		run->writeRestart( stem );
		Clock::time_point t0 = Clock::now();
		auto viaFile = solved( config, step, stem + ".nc", false );
		double const file = seconds( t0 );

		t0 = Clock::now();
		if ( run->resolve( step ) != meq::Solved )
		{
			std::fprintf( stderr, "SessionCost: resolve %d failed\n", i );
			return 1;
		}
		double const memory = seconds( t0 );
		std::printf( "\nSESSIONCOST resolve %d: %.4f s in memory, %.4f s through the file "
		             "(ratio %.2f), Newton %d\n", i, memory, file, file/memory,
		             run->snapshot()->newtonIterations );
		std::printf( "SESSIONCOST the resolve's legs follow\n" );
		std::fflush( stdout );
		run->writeRestart( stem );
	}
	return 0;
}
