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
	/// The instruments' band refinement: MEQ_REFINE_BEYOND, the radius beyond
	/// which the background's elements are bisected, MEQ_REFINE_BEYOND_TIMES
	/// (default 1) how often, MEQ_REFINE_DEGREES "from;to" the window in
	/// |elevation| (default the whole band). Unset, the uniform mesh.
	/// The machine's file: MEQ_LIMITED_FILE, a configuration built the same
	/// way on another mesh, in place of examples/limited-tokamak.toml.
	std::string limitedFile()
	{
		char const *file = std::getenv( "MEQ_LIMITED_FILE" );
		return file ? std::string( file ) : meqtest::limitedMachineFile;
	}

	meqtest::BandRefinement bandFromEnvironment()
	{
		meqtest::BandRefinement band;
		if ( char const *radius = std::getenv( "MEQ_REFINE_BEYOND" ) )
		{
			band.radius = std::atof( radius );
			band.times = std::getenv( "MEQ_REFINE_BEYOND_TIMES" ) ? std::atoi( std::getenv( "MEQ_REFINE_BEYOND_TIMES" ) )
			                                                       : 1;
			if ( char const *window = std::getenv( "MEQ_REFINE_DEGREES" ) )
			{
				std::stringstream list( window );
				char separator = 0;
				list >> band.fromDegrees >> separator >> band.toDegrees;
			}
		}
		return band;
	}

	/// The limited machine at @a refinements uniform refinements of its
	/// shipped mesh, degree @a degree, with @a pedestal on each profile, on
	/// the exact cut rule, psi_bnd at the file's limiter point.
	///
	/// AN INSTRUMENT RUN'S KNOBS, each inert when unset: MEQ_CUT_RULE=0 the
	/// fixed rule; MEQ_EXTERIOR_MODES the exterior expansion's mode count in
	/// place of the file's; MEQ_LABEL_POST the labels read from psi*
	/// (LabelReading::PostProcessed); MEQ_REFINE_BEYOND the band refinement
	/// (bandFromEnvironment()).
	std::unique_ptr< meqtest::Machine > limitedMachine( int refinements, double pedestal, int degree )
	{
		auto m = std::make_unique< meqtest::Machine >(
			meqtest::buildMachine( refinements, limitedFile(), bandFromEnvironment() ) );
		meqtest::completeMachine( *m, pedestal, degree );
		m->solver->setBoundaryFluxPoint( m->limiterR, m->limiterZ );
		meq::CutPlasmaEdge cut;
		cut.enabled = std::getenv( "MEQ_CUT_RULE" ) == nullptr || std::string( std::getenv( "MEQ_CUT_RULE" ) ) != "0";
		m->solver->setCutPlasmaEdge( cut );
		if ( char const *modes = std::getenv( "MEQ_EXTERIOR_MODES" ) )
		{
			meq::ExteriorConfig const &exteriorConfig = m->config->getBoundary().exterior;
			m->exterior = std::make_unique< meq::ExteriorDtN >( exteriorConfig.centreZ, exteriorConfig.radius,
			                                                   std::atoi( modes ) );
			m->solver->setExteriorCoupling( *m->exterior );
		}
		if ( std::getenv( "MEQ_LABEL_POST" ) != nullptr )
			m->solver->setLabelReading( meq::GradShafranovSolver::LabelReading::PostProcessed );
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
		if ( std::getenv( "MEQ_DIAGNOSE" ) != nullptr && l.converged )
		{
			// MEQ_DIAGNOSE: psi_h and psi* at the limiter point and at the
			// located axis, the read's own error psi* - psi_h beside the label.
			m.solver->postProcess();
			mfem::Mesh &mesh = *m.solver->potential().FESpace()->GetMesh();
			auto at = [ & ]( double r, double z )
			{
				mfem::DenseMatrix points( 2, 1 );
				points( 0, 0 ) = r;
				points( 1, 0 ) = z;
				mfem::Array< int > elements;
				mfem::Array< mfem::IntegrationPoint > local;
				mesh.FindPoints( points, elements, local );
				double const h = m.solver->potential().GetValue( elements[ 0 ], local[ 0 ] );
				double const star = m.solver->postProcessedPotential().GetValue( elements[ 0 ], local[ 0 ] );
				std::printf( "( %.5f, %.5f ) in %d at ( %.4f, %.4f ): psi_h %.12e, psi* %.12e, psi* - psi_h %+.3e\n",
				             r, z, elements[ 0 ], local[ 0 ].x, local[ 0 ].y, h, star, star - h );
			};
			std::printf( "      limiter  " );
			at( m.limiterR, m.limiterZ );
			std::printf( "      axis     " );
			at( l.axisR, l.axisZ );
			std::printf( "      label corrections: axis %+.3e, boundary %+.3e, passes %d\n",
			             m.solver->axisLabelCorrection(), m.solver->boundaryLabelCorrection(),
			             m.solver->labelReadingPasses() );
		}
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

namespace
{
	/// The assertions of the two cases below, at @a degree on @a finest + 1
	/// levels: every stage and level converges with no crawl and its merit
	/// falling at every step, every warm level within @a stepBound steps,
	/// and the finest pair of neighbouring levels' differences in psi_ax,
	/// psi_b and the scale at an order of at least the fixed-mesh target
	/// min( k+1, j+1.5 ) less the suite's pair slack, 0.30, so 1.2, on the
	/// finest pair only.
	void assertTheLimitedLadders( int degree, int finest, std::size_t stepBound )
	{
		int const j = 0;
		double const pairSlack = 0.30;
		double const floorOrder = std::min( degree + 1.0, j + 1.5 ) - pairSlack;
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
}

/// A REQUESTED MODE MUST CONVERGE: THE LIMITED MACHINE AT j = 0 ON THE CUT
/// RULE UNDER REFINEMENT, k = 2, at pedestals 0.02 and 0.03, the diverted
/// machine's (CutBorderJacobian's theDivertedMachineAtJZeroConvergesUnderRefinement,
/// M-683) on a machine with no X-point. The ladder above, four levels to
/// 126466 elements. Asserted as assertTheLimitedLadders() says, warm levels
/// within 8 steps. Measured on the shipped mesh, whose strip between P1U/P1L
/// and Gamma the generator sizes from the gap, at 20 modes: 3.61, 1.59, 3.50
/// (0.02) and 5.43, 2.90, 5.04 (0.03) in psi_ax, psi_b and the scale, warm
/// levels in 4 to 6 steps (M-764). psi_b's finest difference at j = 0 grows
/// in proportion to the pedestal, the jump in F at the edge, which passes
/// through the limiter point, with a constant that depends on the
/// triangulation: on another mesh of the same sizes the k = 3 pair at 0.03
/// reads 1.09 (M-765, TODO, *The limited machine at j = 0*).
BOOST_AUTO_TEST_CASE( theLimitedMachineAtJZeroConvergesUnderRefinement )
{
	assertTheLimitedLadders( 2, 3, 8 );
}

/// The same at k = 3, three levels to 31459 elements: 5.41, 5.46, 5.63
/// (0.02) and 6.13, 4.08, 6.77 (0.03), warm levels in 3 to 5 steps (M-764).
/// The shipped mesh before the strip was sized read psi_b's finest pair at
/// -1.60 and -1.62, the strip's error on its second level (M-751, M-760).
BOOST_AUTO_TEST_CASE( theLimitedMachineAtJZeroConvergesUnderRefinementAtK3 )
{
	assertTheLimitedLadders( 3, 2, 8 );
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

/// THE LIMITED MACHINE'S VACUUM UNDER REFINEMENT: an instrument, run by name,
/// for MEASUREMENTS.md M-760 and M-761. The machine's mesh, Gamma, extension
/// and exterior expansion with its meshed coils as the only source and no
/// plasma, so the exact field is the coils' own closed form
/// (meq::CoilSet::psi()) and the errors are the coupling's and the coils'
/// alone: psi_h's L2 error over the mesh, and psi*'s at the file's limiter
/// point, at the located axis of M-750's solve, ( 1.0557, 0 ), and the
/// largest over a polar grid on the plasma's disc, R0 = 1, a = 0.35.
/// MEQ_DEGREES ("3;5"), MEQ_REFINEMENTS (default 1), MEQ_EXTERIOR_MODES (the
/// file's), MEQ_EXTENSION_ORDER and MEQ_TRANSMISSION_ORDER (the solver's
/// defaults), MEQ_VACUUM_COILS (the file's coils kept, by index: "0;1" the
/// pair nearest Gamma, "2;3" the other), MEQ_REFINE_BEYOND (the band,
/// bandFromEnvironment()), MEQ_LIMITED_FILE (another machine's file, built the
/// same way) and MEQ_VACUUM_DISC ("R0;Z0;a", the disc read, whose centre then
/// stands for the axis, and for the limiter point where the file has none).
BOOST_AUTO_TEST_CASE( theLimitedMachinesVacuumUnderRefinement, * boost::unit_test::disabled() )
{
	struct MeshedCoilSource : public meq::Source
	{
		explicit MeshedCoilSource( meq::CoilSet const &c ) : coils( c ) {}
		double f( double radius, double z, double ) const override
		{
			return coils.f( radius, z );
		}
		double dFdPsi( double, double, double ) const override
		{
			return 0.0;
		}
		meq::CoilSet const &coils;
	};
	std::vector< double > const degrees = listFromEnvironment( "MEQ_DEGREES", "3;5" );
	int const finest = std::getenv( "MEQ_REFINEMENTS" ) ? std::atoi( std::getenv( "MEQ_REFINEMENTS" ) ) : 1;
	for ( double const degreeValue : degrees )
	{
		int const degree = static_cast< int >( degreeValue );
		std::printf( "\n  the limited machine's vacuum at k = %d\n", degree );
		for ( int refinements = 0; refinements <= finest; ++refinements )
		{
			meqtest::Machine m = meqtest::buildMachine( refinements, limitedFile(),
			                                            bandFromEnvironment() );
			meq::SourceConfig const &sourceConfig = m.config->getSource();
			auto coils = meq::makeCoilSet( m.config->getCoils(), sourceConfig.permeability(), m.file );
			if ( std::getenv( "MEQ_VACUUM_COILS" ) != nullptr )
			{
				auto kept = std::make_shared< meq::CoilSet >();
				for ( double const index : listFromEnvironment( "MEQ_VACUUM_COILS", "" ) )
					kept->add( coils->coil( static_cast< std::size_t >( index ) ) );
				coils = kept;
			}
			meq::ExteriorConfig const &exteriorConfig = m.config->getBoundary().exterior;
			int const modes = std::getenv( "MEQ_EXTERIOR_MODES" ) ? std::atoi( std::getenv( "MEQ_EXTERIOR_MODES" ) )
			                                                      : exteriorConfig.modes;
			meq::ExteriorDtN const dtn( exteriorConfig.centreZ, exteriorConfig.radius, modes );
			MeshedCoilSource const source( *coils );
			meq::GradShafranovSolver solver( *m.sub, degree );
			solver.setSource( source );
			solver.setBoundaryData( m.zero );
			solver.setExtension( *m.path, m.gammaHMarker );
			solver.setExteriorCoupling( dtn );
			if ( char const *order = std::getenv( "MEQ_EXTENSION_ORDER" ) )
				solver.setExtensionQuadratureOrder( std::atoi( order ) );
			if ( char const *order = std::getenv( "MEQ_TRANSMISSION_ORDER" ) )
				solver.setTransmissionQuadratureOrder( std::atoi( order ) );
			solver.solve();
			solver.postProcess();
			mfem::FunctionCoefficient exact( [ & ]( mfem::Vector const &x ) { return coils->psi( x( 0 ), x( 1 ) ); } );
			double const l2 = solver.potential().ComputeL2Error( exact );
			// psi* - psi at a set of points, located in one pass:
			// mfem::Mesh::FindPoints is O( elements x points ).
			std::vector< double > radii, heights;
			std::vector< double > const circle = listFromEnvironment( "MEQ_VACUUM_DISC", "1;0;0.35" );
			BOOST_TEST_REQUIRE( circle.size() == 3u, "MEQ_VACUUM_DISC is \"R0;Z0;a\"" );
			bool const ownDisc = std::getenv( "MEQ_VACUUM_DISC" ) != nullptr;
			meq::LimiterConfig const &limiter = m.config->getBoundary().limiter;
			radii.push_back( limiter.given ? limiter.radius : circle[ 0 ] );
			heights.push_back( limiter.given ? limiter.z : circle[ 1 ] );
			radii.push_back( ownDisc ? circle[ 0 ] : 1.0557 );
			heights.push_back( ownDisc ? circle[ 1 ] : 0.0 );
			for ( int i = 1; i <= 7; ++i )
				for ( int j = 0; j < 24; ++j )
				{
					double const rho = circle[ 2 ]*i/7.0, angle = 2.0*M_PI*( j + 0.5 )/24.0;
					radii.push_back( circle[ 0 ] + rho*std::cos( angle ) );
					heights.push_back( circle[ 1 ] + rho*std::sin( angle ) );
				}
			mfem::DenseMatrix points( 2, static_cast< int >( radii.size() ) );
			for ( std::size_t i = 0; i < radii.size(); ++i )
			{
				points( 0, static_cast< int >( i ) ) = radii[ i ];
				points( 1, static_cast< int >( i ) ) = heights[ i ];
			}
			mfem::Array< int > elements;
			mfem::Array< mfem::IntegrationPoint > local;
			BOOST_TEST_REQUIRE( m.sub->FindPoints( points, elements, local ) == points.Width() );
			std::vector< double > error( radii.size() );
			for ( std::size_t i = 0; i < radii.size(); ++i )
				error[ i ] = solver.postProcessedPotential().GetValue( elements[ static_cast< int >( i ) ],
				                                                        local[ static_cast< int >( i ) ] )
				             - coils->psi( radii[ i ], heights[ i ] );
			double disc = 0.0;
			for ( std::size_t i = 2; i < error.size(); ++i )
				disc = std::max( disc, std::abs( error[ i ] ) );
			std::printf( "    level %d, %6d elements, %d modes: L2 psi_h %.3e; psi* - psi at the limiter %+.3e, at the "
			             "axis %+.3e, largest on the disc %.3e\n", refinements, m.sub->GetNE(), modes, l2, error[ 0 ],
			             error[ 1 ], disc );
			std::fflush( stdout );
		}
	}
}
