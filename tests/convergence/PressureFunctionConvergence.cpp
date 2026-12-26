#define BOOST_TEST_MODULE PressureFunctionConvergence
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "mfem.hpp"

#if defined( MFEM_USE_OPENMP ) && defined( MFEM_THREAD_SAFE )
	// For omp_get_max_threads() alone, so that the threaded case can say
	// whether the run it reports could have exhibited a race.
	#include <omp.h>
#endif

#include "RoundOffFloor.hpp"

#include "meq/Anisotropy.hpp"
#include "meq/ConductorField.hpp"
#include "meq/Estimator.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PressureSource.hpp"

#include "analytic/ManufacturedPressure.hpp"
#include "convergence/ConvergenceHarness.hpp"

/*
 * AN EQUILIBRIUM POSED BY ONE PRESSURE FUNCTION P( psi_N, R, z, B ), through
 * GradShafranovSolver::setSource() on a meq::PressureSource: the acceptance of
 * ANISOTROPY-PLAN.md's AN-7c against a closed form,
 * tests/analytic/ManufacturedPressure.hpp, at both signs of Delta.
 *
 *  - psi and q at k+1 and psi* at k+2, k = 1 to 4;
 *  - the same with conductors subtracted, whose field B reads;
 *  - Newton quadratic, by restarts from the solved state;
 *  - threaded assembly the serial solve to the bit;
 *  - the labels as border unknowns, read at two points;
 *  - what is refused, by name.
 */
namespace
{
	using meq::PressureSource;
	using meq::tests::ManufacturedPressure;

	double const rateSlack = 0.15;
	std::vector<int> const meshSizes = { 4, 8, 16, 32 };

	/// |q| > 0 and the mirror limit well away on it, at strength 0.25 too.
	meq::tests::Rectangle box()
	{
		return meq::tests::Rectangle{ 0.6, 1.2, -0.5, 0.5 };
	}

	std::shared_ptr<PressureSource> sourceOf( ManufacturedPressure const &eq )
	{
		return std::make_shared<PressureSource>( std::make_shared<ManufacturedPressure const>( eq ), eq.inner(), eq.outer(),
		                                         eq.permeability() );
	}

	/// The exact psi and q of the field the solver holds: the remainder's,
	/// beside @a conductors.
	struct Exact
	{
		Exact( ManufacturedPressure const &eq, meq::ConductorField const *conductors )
			: total( []( mfem::Vector const &x ) { return ManufacturedPressure::solution( x( 0 ), x( 1 ) ).psi; } ),
			  psi( [ conductors ]( mfem::Vector const &x )
			  {
			      double const value = ManufacturedPressure::solution( x( 0 ), x( 1 ) ).psi;
			      return conductors == nullptr ? value : value - conductors->psi( x( 0 ), x( 1 ) );
			  } ),
			  flux( 2, [ eq, conductors ]( mfem::Vector const &x, mfem::Vector &value )
			  {
			      double qR = 0.0, qZ = 0.0;
			      eq.flux( x( 0 ), x( 1 ), qR, qZ );
			      if ( conductors != nullptr )
			      {
			          double cR = 0.0, cZ = 0.0;
			          conductors->flux( x( 0 ), x( 1 ), cR, cZ );
			          qR -= cR;
			          qZ -= cZ;
			      }
			      value( 0 ) = qR;
			      value( 1 ) = qZ;
			  } )
		{
		}

		/// What setBoundaryData() takes, the physical psi.
		mfem::FunctionCoefficient total;
		mfem::FunctionCoefficient psi;
		mfem::VectorFunctionCoefficient flux;
	};

	/// Two filaments far enough off the box that the remainder is resolved on
	/// the coarsest mesh at k = 3.
	meq::ConductorField conductorsOf( ManufacturedPressure const &eq )
	{
		meq::ConductorField conductors( eq.permeability() );
		conductors.add( meq::CurrentFilament( 2.0, 0.4, 0.8 ) );
		conductors.add( meq::CurrentFilament( 1.9, -0.9, -0.5 ) );
		return conductors;
	}

	struct Measurement
	{
		double h = 0.0;
		int traceDofs = 0;
		double psi = 0.0, flux = 0.0, star = 0.0;
		double normPsi = 0.0, normFlux = 0.0;
		int iterations = 0;
		std::vector<double> history;
		double axis = 0.0, boundary = 0.0;
	};

	Measurement report( meq::GradShafranovSolver &solver, Exact &exact, int n )
	{
		Measurement out;
		out.h = box().width()/static_cast<double>( n );
		out.traceDofs = solver.numTraceDofs();
		out.psi = solver.potentialError( exact.psi );
		out.flux = solver.fluxError( exact.flux );
		out.star = solver.postProcessedPotentialError( exact.psi );
		out.normPsi = solver.exactPotentialNorm( exact.psi );
		out.normFlux = solver.exactFluxNorm( exact.flux );
		out.iterations = solver.newtonIterations();
		out.history = solver.newtonResiduals();
		return out;
	}

	Measurement measure( ManufacturedPressure const &eq, int order, int n, bool split )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box(), n );
		meq::ConductorField const conductors = conductorsOf( eq );
		Exact exact( eq, split ? &conductors : nullptr );
		auto const source = sourceOf( eq );
		meq::GradShafranovSolver solver( mesh, order );
		solver.setSource( static_cast<meq::Source const &>( *source ) );
		if ( split )
			solver.setConductorField( conductors );
		solver.setBoundaryData( exact.total );
		// To round-off: the default target leaves 40% of q's error at k = 4 on
		// the finest mesh to Newton.
		solver.setNewtonControl( 1.0e-14, 1.0e-16, 20 );
		solver.solve();
		solver.postProcess();
		return report( solver, exact, n );
	}

	void printTable( char const *label, int order, std::vector<Measurement> const &points )
	{
		std::printf( "\n  %s, k = %d\n  %8s %8s %13s %6s %13s %6s %13s %6s %7s\n", label, order, "h", "trace", "L2(psi)", "rate",
		             "L2(q)", "rate", "L2(psi*)", "rate", "Newton" );
		for ( std::size_t i = 0; i < points.size(); ++i )
		{
			Measurement const &p = points[ i ];
			Measurement const &c = points[ i > 0 ? i - 1 : 0 ];
			auto const rate = [ & ]( double coarse, double fine )
			{
				return i > 0 ? meq::tests::rate( coarse, fine, c.h/p.h ) : 0.0;
			};
			std::printf( "  %8.5f %8d %13.6e %6.3f %13.6e %6.3f %13.6e %6.3f %7d\n", p.h, p.traceDofs, p.psi, rate( c.psi, p.psi ),
			             p.flux, rate( c.flux, p.flux ), p.star, rate( c.star, p.star ), p.iterations );
		}
		std::fflush( stdout );
	}

	/// The rates, psi*'s only where @a star.
	void checkRates( std::vector<Measurement> const &points, int order, bool star )
	{
		if ( !meq::tests::rateIsMeasurable( order ) )
		{
			BOOST_TEST_MESSAGE( meq::tests::rateNotMeasurableNotice( order ) );
			return;
		}
		for ( std::size_t i = 1; i < points.size(); ++i )
		{
			Measurement const &c = points[ i - 1 ];
			Measurement const &p = points[ i ];
			double const ratio = c.h/p.h;
			BOOST_TEST( meq::tests::rate( c.psi, p.psi, ratio ) >= order + 1.0 - rateSlack, "k = " << order << ", h = " << p.h << ": psi" );
			BOOST_TEST( meq::tests::rate( c.flux, p.flux, ratio ) >= order + 1.0 - rateSlack, "k = " << order << ", h = " << p.h << ": q" );
			if ( !star )
				continue;
			if ( p.star < meq::tests::roundOffFloor( p.normPsi ) )
				BOOST_TEST_MESSAGE( "  k = " << order << ", h = " << p.h << ": psi* under the round-off floor, rate not asserted" );
			else
				BOOST_TEST( meq::tests::rate( c.star, p.star, ratio ) >= order + 2.0 - rateSlack, "k = " << order << ", h = " << p.h << ": psi*" );
		}
	}

	/// The finest mesh's errors, at three times their measured values.
	struct Ceiling
	{
		double psi, flux;
	};

	void checkOrders( double strength, bool split, std::vector<Ceiling> const &ceilings )
	{
		ManufacturedPressure const eq( strength );
		for ( int order = 1; order <= static_cast<int>( ceilings.size() ); ++order )
		{
			std::vector<Measurement> points;
			for ( int n : meshSizes )
				points.push_back( measure( eq, order, n, split ) );
			std::string const label = "P( psi_N, R, z, B ), c = " + std::to_string( strength ) + ( split ? ", conductors subtracted" : "" );
			printTable( label.c_str(), order, points );
			checkRates( points, order, true );
			for ( Measurement const &p : points )
				BOOST_TEST( p.iterations >= 2 );
			Ceiling const &ceiling = ceilings[ static_cast<std::size_t>( order - 1 ) ];
			meq::tests::checkCeilings( order, points.back().psi, points.back().normPsi, ceiling.psi, points.back().flux,
			                           points.back().normFlux, ceiling.flux );
		}
	}

	/// A manufactured P whose table ends at B = @a top.
	class Tabulated : public meq::PressureFunction
	{
		public:
			Tabulated( ManufacturedPressure const &of, double topIn )
				: whole( of ), top( topIn )
			{
			}

			meq::PressureValue at( double psiN, double radius, double z, double field ) const override
			{
				meq::PressureValue out = whole.at( psiN, radius, z, field );
				out.inside = field <= top;
				return out;
			}

			meq::FieldStrength fieldStrength( double psiN, double radius, double z, double flux, double mu0 ) const override
			{
				meq::FieldStrength out = whole.fieldStrength( psiN, radius, z, flux, mu0 );
				out.inside = out.pressure.inside = out.field <= top;
				return out;
			}

		private:
			ManufacturedPressure whole;
			double top;
	};

	std::string refusal( std::function<void()> const &act )
	{
		try
		{
			act();
		}
		catch ( std::exception const &e )
		{
			return e.what();
		}
		return "";
	}
}

BOOST_AUTO_TEST_CASE( everyFieldConvergesWhereTheTensionIsRaised )
{
	checkOrders( 0.25, false, { { 4.0e-5, 9.7e-5 }, { 2.3e-7, 3.9e-7 }, { 5.5e-10, 1.6e-9 }, { 2.9e-12, 6.0e-12 } } );
}

BOOST_AUTO_TEST_CASE( everyFieldConvergesWhereTheTensionIsLowered )
{
	checkOrders( -0.25, false, { { 4.6e-5, 1.2e-4 }, { 2.7e-7, 4.4e-7 }, { 6.9e-10, 1.6e-9 }, { 5.2e-12, 1.0e-11 } } );
}

/// B IS THE WHOLE FIELD'S: with two filaments' field subtracted the remainder
/// converges to psi - psi_c, which it does not where the law reads the
/// remainder's flux.
BOOST_AUTO_TEST_CASE( everyFieldConvergesWithConductorsSubtracted )
{
	checkOrders( 0.25, true, { { 3.6e-5, 9.0e-5 }, { 2.3e-7, 4.6e-7 }, { 7.1e-10, 2.6e-9 } } );
}

/// Restarted from the solved state with q and psi moved by 1e-2, 1e-3 and
/// 1e-4, the first step leaves C r_0^2 with one C: an exact Jacobian's
/// signature, on the path the solve drives.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticAtBothSigns )
{
	for ( auto const &[ strength, split ] : { std::pair{ -0.25, false }, std::pair{ 0.25, false }, std::pair{ 0.25, true } } )
	{
		ManufacturedPressure const eq( strength );
		meq::ConductorField const conductors = conductorsOf( eq );
		Exact exact( eq, split ? &conductors : nullptr );
		auto const source = sourceOf( eq );
		mfem::Mesh mesh = meq::tests::makeMesh( box(), 16 );
		meq::GradShafranovSolver solved( mesh, 2 );
		solved.setSource( static_cast<meq::Source const &>( *source ) );
		if ( split )
			solved.setConductorField( conductors );
		solved.setBoundaryData( exact.total );
		solved.solve();
		int const fields = solved.fluxSpace().GetVSize() + solved.potentialSpace().GetVSize();

		std::vector<double> constants, firstSteps;
		for ( double const delta : { 1.0e-2, 1.0e-3, 1.0e-4 } )
		{
			mfem::Vector state( solved.state() );
			for ( int i = 0; i < fields; ++i )
				state( i ) += delta*std::sin( 1.7*i + 0.4 );
			meq::GradShafranovSolver solver( mesh, 2 );
			solver.setSource( static_cast<meq::Source const &>( *source ) );
			if ( split )
				solver.setConductorField( conductors );
			solver.setBoundaryData( exact.total );
			solver.setInitialState( state, {} );
			solver.solve();
			std::vector<double> const &history = solver.newtonResiduals();
			BOOST_TEST_REQUIRE( history.size() >= 2 );
			constants.push_back( history[ 1 ]/( history[ 0 ]*history[ 0 ] ) );
			firstSteps.push_back( history[ 1 ] );
			std::printf( "  c = %+.2f%s, restart at %.0e:", strength, split ? ", split" : "", delta );
			for ( double r : history )
				std::printf( " %.3e", r );
			std::printf( "; r_1/r_0^2 = %.4e\n", constants.back() );
		}
		// In single the constant is under the floor at every restart, and what
		// can be read is that each first step reaches it: AnisotropicConvergence
		// .cpp's reading and its bound (M-350).
#ifdef MFEM_USE_SINGLE
		for ( double r : firstSteps )
			BOOST_TEST( r <= 4.0*firstSteps.back() );
#else
		for ( double c : constants )
			BOOST_TEST( std::abs( c/constants.back() - 1.0 ) < 1.0e-2, "c = " << strength << ": r_1/r_0^2 = " << c << " against "
			            << constants.back() << " at the smallest restart" );
#endif
	}
}

BOOST_AUTO_TEST_CASE( threadedAssemblyIsTheSerialSolve )
{
#if !defined( MFEM_USE_OPENMP ) || !defined( MFEM_THREAD_SAFE )
	std::printf( "\n  threaded assembly: skipped, this MFEM has no OpenMP or no thread safety\n" );
#else
	using AssemblyMode = meq::GradShafranovSolver::AssemblyMode;
	std::printf( "\n  threaded against serial: omp_get_max_threads() = %d%s\n", omp_get_max_threads(),
	             omp_get_max_threads() > 1 ? "" : "  <- ONE THREAD: this run cannot exhibit a race" );
	ManufacturedPressure const eq( 0.25 );
	meq::ConductorField const conductors = conductorsOf( eq );
	Exact exact( eq, &conductors );
	auto const source = sourceOf( eq );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 16 );
	auto const solveIn = [ & ]( AssemblyMode mode )
	{
		auto solver = std::make_unique<meq::GradShafranovSolver>( mesh, 3 );
		solver->setAssemblyMode( mode );
		solver->setSource( static_cast<meq::Source const &>( *source ) );
		solver->setConductorField( conductors );
		solver->setBoundaryData( exact.total );
		solver->setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
		solver->solve();
		solver->postProcess();
		return solver;
	};
	auto const serial = solveIn( AssemblyMode::Serial );
	auto const threaded = solveIn( AssemblyMode::Threaded );
	auto const same = []( mfem::GridFunction const &a, mfem::GridFunction const &b )
	{
		int differing = 0;
		for ( int i = 0; i < a.Size(); ++i )
			differing += a( i ) != b( i );
		return differing;
	};
	BOOST_TEST( same( threaded->potential(), serial->potential() ) == 0 );
	BOOST_TEST( same( threaded->flux(), serial->flux() ) == 0 );
	BOOST_TEST( same( threaded->postProcessedPotential(), serial->postProcessedPotential() ) == 0 );
	BOOST_TEST( serial->newtonIterations() == threaded->newtonIterations() );
	double const current = serial->deliveredPlasmaCurrent();
	BOOST_TEST( std::abs( current ) > 0.0 );
	BOOST_TEST( current == threaded->deliveredPlasmaCurrent() );
#endif
}

/// THE LABELS AS BORDER UNKNOWNS, each psi at a point the exact solution has
/// it: psi and q at k+1, the labels tending to the exact ones, and Newton
/// quadratic by restarts, which it is not where a label's column misses either
/// row.
BOOST_AUTO_TEST_CASE( theLabelsAreFoundWithTheField )
{
	double const innerPoint[ 2 ] = { 0.71, 0.03 };
	double const outerPoint[ 2 ] = { 1.13, -0.06 };
	double const inner = ManufacturedPressure::solution( innerPoint[ 0 ], innerPoint[ 1 ] ).psi;
	double const outer = ManufacturedPressure::solution( outerPoint[ 0 ], outerPoint[ 1 ] ).psi;
	for ( double const strength : { -0.25, 0.25 } )
	{
		ManufacturedPressure const eq( strength, inner, outer );
		Exact exact( eq, nullptr );
		auto const pose = [ & ]( meq::GradShafranovSolver &solver, PressureSource &source, double axisGuess )
		{
			solver.setSource( source, axisGuess );
			solver.setBoundaryData( exact.total );
			solver.setAxisFluxPoint( innerPoint[ 0 ], innerPoint[ 1 ] );
			solver.setBoundaryFluxPoint( outerPoint[ 0 ], outerPoint[ 1 ] );
		};
		for ( int order : { 1, 2, 3 } )
		{
			std::vector<Measurement> points;
			for ( int n : meshSizes )
			{
				mfem::Mesh mesh = meq::tests::makeMesh( box(), n );
				auto const source = sourceOf( eq );
				meq::GradShafranovSolver solver( mesh, order );
				pose( solver, *source, 1.1*inner );
				solver.setBoundaryFluxInitial( 0.95*outer );
				solver.solve();
				solver.postProcess();
				points.push_back( report( solver, exact, n ) );
				points.back().axis = std::abs( solver.psiAxis() - inner );
				points.back().boundary = std::abs( solver.psiBoundary() - outer );
			}
			std::string const label = "labels unknown, c = " + std::to_string( strength );
			printTable( label.c_str(), order, points );
			std::printf( "  the labels' errors:" );
			for ( Measurement const &p : points )
				std::printf( " ( %.2e, %.2e )", p.axis, p.boundary );
			std::printf( "\n" );
			// psi* carries the labels' own error, psi_h's at a point, k+1.
			checkRates( points, order, false );
			// The two together: a pointwise error passes through zero.
			BOOST_TEST( std::max( points.back().axis, points.back().boundary )
			            < 0.1*std::max( points.front().axis, points.front().boundary ) );
		}

		mfem::Mesh mesh = meq::tests::makeMesh( box(), 8 );
		auto const source = sourceOf( eq );
		meq::GradShafranovSolver solved( mesh, 2 );
		pose( solved, *source, 1.1*inner );
		solved.setBoundaryFluxInitial( 0.95*outer );
		solved.solve();
		int const fields = solved.fluxSpace().GetVSize() + solved.potentialSpace().GetVSize();
		std::vector<double> constants;
		for ( double const delta : { 1.0e-3, 1.0e-4 } )
		{
			mfem::Vector state( solved.state() );
			for ( int i = 0; i < fields; ++i )
				state( i ) += delta*std::sin( 1.7*i + 0.4 );
			auto const again = sourceOf( eq );
			meq::GradShafranovSolver solver( mesh, 2 );
			pose( solver, *again, solved.psiAxis() );
			solver.setInitialState( state, {} );
			solver.setAxisFluxInitial( solved.psiAxis() + delta );
			solver.setBoundaryFluxInitial( solved.psiBoundary() - 2.0*delta );
			solver.solve();
			std::vector<double> const &history = solver.newtonResiduals();
			BOOST_TEST_REQUIRE( history.size() >= 2 );
			constants.push_back( history[ 1 ]/( history[ 0 ]*history[ 0 ] ) );
			std::printf( "  labels unknown, c = %+.2f, restart at %.0e:", strength, delta );
			for ( double r : history )
				std::printf( " %.3e", r );
			std::printf( "; r_1/r_0^2 = %.4e\n", constants.back() );
		}
#ifndef MFEM_USE_SINGLE
		BOOST_TEST( std::abs( constants.front()/constants.back() - 1.0 ) < 5.0e-2 );
#endif
	}
}

/// int F/R is the plasma's toroidal current, by Stokes minus the boundary's
/// integral of q.n, and what deliveredPlasmaCurrent() reports.
BOOST_AUTO_TEST_CASE( theReportedCurrentIsTheSourcesIntegral )
{
	ManufacturedPressure const eq( 0.25 );
	Exact exact( eq, nullptr );
	auto const source = sourceOf( eq );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 16 );
	meq::GradShafranovSolver solver( mesh, 3 );
	solver.setSource( static_cast<meq::Source const &>( *source ) );
	solver.setBoundaryData( exact.total );
	solver.solve();
	double expected = 0.0;
	mfem::IntegrationRule const &rule = mfem::IntRules.Get( mfem::Geometry::SQUARE, 30 );
	for ( int i = 0; i < rule.GetNPoints(); ++i )
	{
		double const r = box().minRadius + box().width()*rule.IntPoint( i ).x;
		double const z = box().zMin + box().height()*rule.IntPoint( i ).y;
		expected += rule.IntPoint( i ).weight*box().width()*box().height()*eq.source( r, z )/r;
	}
	double const scale = expected/solver.deliveredPlasmaCurrent();
	std::printf( "  int F/R = %.10e, reported %.10e\n", expected, solver.deliveredPlasmaCurrent() );
	BOOST_TEST( std::abs( scale - 1.0 ) < 1.0e-6 );
}

/// Each refusal names what is refused.
BOOST_AUTO_TEST_CASE( whatIsNotBuiltIsRefusedByName )
{
	ManufacturedPressure const eq( 0.25 );
	Exact exact( eq, nullptr );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 4 );
	class NoDelta : public meq::PositionAnisotropy
	{
		public:
			double delta( double, double ) const override
			{
				return 0.0;
			}
	} const anisotropy;
	auto const solve = [ & ]( std::function<void( meq::GradShafranovSolver & )> const &also, double strength = 0.25 )
	{
		return refusal( [ & ]()
		{
			auto const source = sourceOf( ManufacturedPressure( strength ) );
			meq::GradShafranovSolver solver( mesh, 2 );
			solver.setSource( *source, eq.inner() );
			solver.setBoundaryData( exact.total );
			solver.setAxisFluxPoint( 0.71, 0.03 );
			also( solver );
			solver.solve();
		} );
	};
	auto const says = []( std::string const &what, char const *words )
	{
		BOOST_TEST( what.find( "PressureSource" ) != std::string::npos, "said: " << what );
		BOOST_TEST( what.find( words ) != std::string::npos, "wanted \"" << words << "\", said: " << what );
	};
	says( solve( [ & ]( meq::GradShafranovSolver &solver ) { solver.setAnisotropy( anisotropy ); } ), "setAnisotropy" );
	says( solve( []( meq::GradShafranovSolver &solver ) { solver.setPlasmaCurrent( 1.0 ); } ), "setPlasmaCurrent" );
	says( solve( []( meq::GradShafranovSolver &solver ) { solver.setTauFollowsReaction( 10.0 ); } ), "setTauFollowsReaction" );
	says( solve( []( meq::GradShafranovSolver &solver )
	{
		solver.setXPointBoundary( 0.8, 0.05 );
		solver.setCutPlasmaEdge( true );
	} ), "setCutPlasmaEdge" );

	auto const source = sourceOf( eq );
	meq::GradShafranovSolver solver( mesh, 2 );
	solver.setSource( static_cast<meq::Source const &>( *source ) );
	solver.setBoundaryData( exact.total );
	solver.solve();
	solver.postProcess();
	mfem::GridFunction psi, flux;
	mfem::Vector const state( solver.state() );
	mfem::Vector out;
	says( refusal( [ & ]() { solver.linearise( state ); } ), "linearise" );
	says( refusal( [ & ]() { solver.reducedOperator(); } ), "reducedOperator" );
	says( refusal( [ & ]() { solver.reconstructFields( state, psi, flux ); } ), "reconstructFields" );
	says( refusal( [ & ]() { solver.assembleSourceDerivative( state, []( double, double, double ) { return 1.0; }, out ); } ),
	      "assembleSourceDerivative" );
	says( refusal( [ & ]()
	{
		mfem::ConstantCoefficient zero( 0.0 );
		meq::ResidualEstimator estimator( solver, zero );
		estimator.GetLocalErrors();
	} ), "ResidualEstimator" );
}

/// An ANSWER past the mirror limit is refused and the point named: |q| there is
/// below any that a B carries.
BOOST_AUTO_TEST_CASE( anAnswerPastTheMirrorLimitIsRefused )
{
	ManufacturedPressure const eq( 0.25 );
	Exact exact( eq, nullptr );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 4 );
	// The same equation with c four times what the boundary's field carries.
	auto const source = sourceOf( ManufacturedPressure( 1.5 ) );
	meq::GradShafranovSolver solver( mesh, 1 );
	solver.setSource( static_cast<meq::Source const &>( *source ) );
	mfem::ConstantCoefficient flat( 0.5 );
	solver.setBoundaryData( flat );
	std::string const what = refusal( [ & ]() { solver.solve(); } );
	BOOST_TEST( what.find( "mirror limit" ) != std::string::npos, "said: " << what );
}

/// An answer that reads P beyond its table is refused, with the B a wider one
/// would have to hold; the same table wide enough is not.
BOOST_AUTO_TEST_CASE( anAnswerOffTheTableIsRefused )
{
	ManufacturedPressure const eq( 0.25 );
	Exact exact( eq, nullptr );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 4 );
	for ( double const top : { 1.0, 100.0 } )
	{
		PressureSource const source( std::make_shared<Tabulated>( eq, top ), eq.inner(), eq.outer(), eq.permeability() );
		meq::GradShafranovSolver solver( mesh, 2 );
		solver.setSource( static_cast<meq::Source const &>( source ) );
		solver.setBoundaryData( exact.total );
		std::string const what = refusal( [ & ]() { solver.solve(); } );
		if ( top > 10.0 )
			BOOST_TEST( what == "" );
		else
			BOOST_TEST( what.find( "table does not hold B" ) != std::string::npos, "said: " << what );
	}
}

/// Under an mfem::Device the one host integrator that reads P is refused, and
/// says so. LAST IN THE FILE, since a Device is configured once per process and
/// stays.
BOOST_AUTO_TEST_CASE( underADeviceItIsRefused )
{
	mfem::Device device( "debug" );
	BOOST_TEST_REQUIRE( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) );
	ManufacturedPressure const eq( 0.25 );
	Exact exact( eq, nullptr );
	mfem::Mesh mesh = meq::tests::makeMesh( box(), 4 );
	auto const source = sourceOf( eq );
	std::string const what = refusal( [ & ]()
	{
		meq::GradShafranovSolver solver( mesh, 2 );
		solver.setSource( static_cast<meq::Source const &>( *source ) );
		solver.setBoundaryData( exact.total );
		solver.solve();
	} );
	BOOST_TEST( what.find( "PressureSource" ) != std::string::npos, "said: " << what );
	BOOST_TEST( what.find( "mfem::Device" ) != std::string::npos, "said: " << what );
}
