/*
 * THE FOLLOWING tau READS THE CUT RULE'S EDGE SHARE, AND ITS JACOBIAN THE
 * SHARE'S EXACT DERIVATIVE (SourceIntegrator::edgeShare(); MEASUREMENTS.md
 * M-642).
 *
 * On an element the cut rule cuts, the edge term J^Gamma is a reaction
 * concentrated on the label, and the following tau reads its share beside
 * c = ( 1/R ) dF/dpsi:
 *
 *     E_K = ( 1/|K| ) int_{Gamma cap K} s [F]/( R |grad psi_h| ) ds,
 *     tau = max( tau_b, theta |K|/( ( k + 1 ) |dK| ) ( c + E_K ) ),
 *
 * joined C^1 over half-width join times tau_b about the crossing
 * (meq::followingTauJoin()).
 *
 * THE FIXTURE: ContinuousReaction's confined rotating box at n = 8, k = 2,
 * theta = 10, the cut rule continued from the fixed rule's answer. Before
 * E_K this continuation stalls at 6.4e-5 on element 14 (M-634): J^Gamma
 * makes that element's local block indefinite while tau sits on its floor.
 *
 *   * theContinuationConvergesQuadratically: the continuation converges;
 *     its last steps contract quadratically; 1/sigma_min of the bordered
 *     Jacobian (linearisedInverseNorm()) stays below 1e3 at the start, after
 *     1, 2, 3 and 5 steps and at the answer; and element 14's condensed
 *     local block S (elementLocalSpectra()) is definite at the answer, its
 *     least eigenvalue at least ten times M-634's stall's. Its M_p, which
 *     the edge term's negative reaction makes indefinite, is printed.
 * THE DERIVATIVE CHECKS run on the same functions without knots
 * (KnotFree): a C^1 table's knots kink R wherever a quadrature point's Psi
 * crosses one (M-642), and a label step moves every point's Psi. Their
 * differences are Richardson's of central ones, O(h^4), at steps wide
 * enough that round-off's eps/h is small; each reads the least miss over its
 * ladder against checkBound, and a mutation misses by ten times it at
 * least.
 *
 *   * theJacobianCarriesTheEdgeSharesDerivative: on a cut element whose
 *     E_K is non-zero and where tau follows at some face point, the bordered
 *     Jacobian applied (applyLinearised()) against differences of the
 *     residual (evaluateResidual()), along a direction on that element's
 *     psi_h dofs -- which moves the label through it -- and along each
 *     bordered label, psi_ax (F's normalisation, which [F] reads) and
 *     psi_bnd where it is a border (the label itself). The precondition: no
 *     element changes its cut and no face point its admission (the cut
 *     rule's gate, a jump in c) within the widest step. tau's join to its
 *     floor is C^1, so a step may cross it.
 *   * theMutationIsCaught: the same check with setTauEdgeShareDerivative(
 *     false) -- tau still reads E_K, its Jacobian drops d E_K.
 *   * theJoinOffItsDefaultKeepsTheJacobianExact: the same check at a join
 *     of a quarter of tau_b, the parameter off its default.
 *   * theReconstructionsTangentCarriesTheEdgeShare: reconstructFields()
 *     along the element's direction, the labels held and psi_ax moving,
 *     against the reconstruction's difference, below checkBound.
 *   * theEdgeSharesLabelDerivativesAreExact: E_K's derivative in psi_bnd --
 *     the cutting label, which the fixture's wall fixes, so no border here
 *     carries it -- and in psi_ax, element by element, against differences
 *     of E_K.
 *
 * WHAT IT DOES NOT COVER: the X-point's patch, whose edge share is not
 * read (E_K 0 there, named); a box's inner label as the cutting label
 * (EdgeShare::levelSet 1), which this fixture does not cut; psi_bnd's
 * column in a bordered Jacobian, which the fixture does not border; and a
 * device, under which the following tau is refused beside the cut rule
 * (CutRouteParity holds elementFold()'s E_K there).
 */
#define BOOST_TEST_MODULE EdgeShareTau
#include <boost/test/unit_test.hpp>

#include "meq/DeviceNPC.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Source.hpp"

#include "convergence/ConvergenceHarness.hpp"
#include "convergence/ReconstructionMiss.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace
{
	double const eps = std::numeric_limits<mfem::real_t>::epsilon();

	/// The following tau's margin: production's suggested theta.
	double const theta = 10.0;

	/// The tables' knots in psi_N, ContinuousReaction's.
	int const intervals = 5;

	/// M-634's element: a cut element in the box's bottom-right cell.
	int const stalledElement = 14;

	/// The derivative checks' bound on the least miss over a ladder (as
	/// M-543's); a mutation misses by ten times it at least.
	double const checkBound = 1.0e-4;

	std::shared_ptr<meq::SplineProfile const> wavy( double a, double b, double c, double wave, double frequency,
	                                                double phase )
	{
		return std::make_shared<meq::SplineProfile const>(
			[ = ]( double x ) { return a + b*x + c*x*x + wave*std::sin( frequency*x + phase ); },
			[ = ]( double x ) { return b + 2.0*c*x + wave*frequency*std::cos( frequency*x + phase ); }, intervals );
	}

	/// The same function as wavy(), analytic: no knots, every derivative
	/// exact (the derivative checks' tables).
	class KnotFree : public meq::Profile
	{
		public:
			KnotFree( double a, double b, double c, double wave, double frequency, double phase )
				: a( a ), b( b ), c( c ), wave( wave ), frequency( frequency ), phase( phase )
			{
			}
			double operator()( double x ) const override
			{
				return a + b*x + c*x*x + wave*std::sin( frequency*x + phase );
			}
			double prime( double x ) const override
			{
				return b + 2.0*c*x + wave*frequency*std::cos( frequency*x + phase );
			}
			double doublePrime( double x ) const override
			{
				return 2.0*c - wave*frequency*frequency*std::sin( frequency*x + phase );
			}
			double thirdPrime( double x ) const override
			{
				return -wave*frequency*frequency*frequency*std::cos( frequency*x + phase );
			}

		private:
			double a, b, c, wave, frequency, phase;
	};

	struct Fixture
	{
		std::unique_ptr<mfem::Mesh> mesh;
		std::vector<std::shared_ptr<meq::Profile const>> tables;
		std::unique_ptr<meq::NormalisedRotatingSource> source;
		mfem::ConstantCoefficient wall{ -0.02 };
		std::unique_ptr<meq::GradShafranovSolver> solver;
		/// The fixed rule's answer, where the continuation starts.
		mfem::Vector start;
		/// What the continuation's solve threw, if it did.
		std::string failure;
	};

	/**
	 * ContinuousReaction's fixture at n = 8: the fixed rule solved, then the
	 * cut rule continued from its answer with at most @a steps Newton steps
	 * (0: the fixed rule's answer, the cut rule switched on and not solved).
	 * @a knotFree: the same functions analytic (KnotFree), for the
	 * derivative checks -- a C^1 table's knots kink R wherever a quadrature
	 * point's Psi crosses one (M-642), and a label step moves every point's.
	 * @a join: the following tau's join to its floor, over tau_b.
	 */
	std::unique_ptr<Fixture> continued( int steps, bool shareDerivative = true, bool cutRule = true,
	                                    bool knotFree = false,
	                                    double join = meq::GradShafranovSolver::followingJoinDefault )
	{
		auto f = std::make_unique<Fixture>();
		auto table = [ & ]( double a, double b, double c, double wave, double frequency, double phase )
			-> std::shared_ptr<meq::Profile const>
		{
			if ( knotFree )
				return std::make_shared<KnotFree const>( a, b, c, wave, frequency, phase );
			return wavy( a, b, c, wave, frequency, phase );
		};
		f->tables = { table( 0.5, 0.15, 0.1, 0.03, 5.0, 0.0 ), table( 0.55, 0.15, 0.1, 0.03, 5.0, 1.0 ),
		              table( 0.1, 0.1, 0.02, 0.005, 4.0, 0.5 ), table( 1.2, 0.25, 0.1, 0.05, 6.0, 0.0 ),
		              table( 0.05, -0.02, 0.0, 0.0, 1.0, 0.0 ) };
		std::vector<meq::Species> species( 2 );
		species[ 0 ].mass = 1.0;
		species[ 0 ].charge = 1.0;
		species[ 0 ].temperature = f->tables[ 0 ];
		species[ 0 ].density = f->tables[ 2 ];
		species[ 1 ].mass = 1.0e-4;
		species[ 1 ].charge = -1.0;
		species[ 1 ].temperature = f->tables[ 1 ];
		species[ 1 ].density = meq::neutralisingDensity( species, 1 );
		f->source = std::make_unique<meq::NormalisedRotatingSource>( species, f->tables[ 3 ], f->tables[ 4 ], 1.0,
		                                                             0.1, 1.0 );
		f->source->setPlasmaSupport( true );
		f->mesh = std::make_unique<mfem::Mesh>( meq::tests::makeMesh( meq::tests::standardBox(), 8 ) );
		f->solver = std::make_unique<meq::GradShafranovSolver>( *f->mesh, 2 );
		meq::GradShafranovSolver &solver = *f->solver;
		mfem::FunctionCoefficient guess( []( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 1.0, dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.35*0.35 );
			return ( t > 0.0 ? 0.12*t : 0.0 ) - 0.02;
		} );
		solver.setInitialGuess( guess );
		solver.setSource( *f->source, 0.1 );
		solver.setBoundaryData( f->wall );
		solver.setTauFollowsReaction( theta, join );
		solver.setTauEdgeShareDerivative( shareDerivative );
		solver.setNewtonControl( 1.0e-10, 1.0e-14, 40 );
		solver.solve();
		f->start = solver.state();
		solver.setInitialState( solver.state(), {} );
		solver.setCutPlasmaEdge( cutRule );
		solver.setNewtonControl( 1.0e-10, 1.0e-14, steps );
		try
		{
			solver.solve();
		}
		catch ( std::exception const &stopped )
		{
			f->failure = stopped.what();
		}
		return f;
	}

	/// 1/sigma_min of the bordered Jacobian at the solver's state.
	double inverseNorm( meq::GradShafranovSolver &solver, mfem::Vector const &state )
	{
		solver.linearise( state );
		double change = 0.0;
		double const estimate = solver.linearisedInverseNorm( 60, &change );
		return estimate;
	}

	std::string historyOf( meq::GradShafranovSolver const &solver )
	{
		std::string out;
		for ( double r : solver.newtonResiduals() )
		{
			char one[ 32 ];
			std::snprintf( one, sizeof one, " %.2e", r );
			out += one;
		}
		return out;
	}

	/// The essential trace entries of the state, which no direction moves.
	std::vector<bool> essentialOf( meq::GradShafranovSolver &solver )
	{
		int const size = solver.state().Size();
		int const traceStart = size - solver.reducedSolution().Size();
		std::vector<bool> essential( static_cast<std::size_t>( size ), false );
		mfem::Array<int> const &dofs = solver.essentialTraceDofs();
		for ( int i = 0; i < dofs.Size(); ++i )
			essential[ static_cast<std::size_t>( traceStart + dofs[ i ] ) ] = true;
		return essential;
	}

	/// Every element's cut and point counts, for the precondition.
	std::vector<std::pair<int, std::size_t>> classesOf( meq::GradShafranovSolver &solver, mfem::Vector const &x )
	{
		std::vector<std::pair<int, std::size_t>> out;
		mfem::FiniteElementSpace &space = solver.potentialSpace();
		int const potentialStart = solver.fluxSpace().GetVSize();
		mfem::Array<int> dofs;
		for ( int e = 0; e < space.GetNE(); ++e )
		{
			space.GetElementVDofs( e, dofs );
			mfem::Vector elfun( dofs.Size() );
			for ( int i = 0; i < dofs.Size(); ++i )
				elfun( i ) = x( potentialStart + dofs[ i ] );
			meq::CutQuadrature<mfem::real_t> rule;
			bool const cut = solver.cutRuleAt( e, elfun, rule );
			out.emplace_back( cut ? 1 : 0, rule.inside.size() + rule.outside.size() + rule.surface.size() );
		}
		return out;
	}

	/// Each face point's admission by the cut rule's gate where tau reads
	/// the pointwise c, whose gate jumps, and 2 where tau reads the
	/// element's reaction, which has none. Not its branch: tau's join to its
	/// floor is C^1.
	std::vector<int> admissionsOf( meq::GradShafranovSolver &solver, mfem::Vector const &x )
	{
		std::vector<int> out;
		for ( auto const &r : solver.followingTauReading( x ) )
			out.push_back( r.elementReaction ? 2 : r.admitted ? 1 : 0 );
		return out;
	}

	/// Each face point's place against tau's join to its floor
	/// (meq::tests::joinRegion()).
	std::vector<int> bandsOf( meq::GradShafranovSolver &solver, mfem::Vector const &x )
	{
		std::vector<int> out;
		for ( auto const &r : solver.followingTauReading( x ) )
			out.push_back( meq::tests::joinRegion( r ) );
		return out;
	}

	/// The direction: a smooth pattern on @a element's psi_h dofs, which
	/// moves the label through the element, times the labels' span.
	mfem::Vector elementDirection( Fixture &f, int element )
	{
		meq::GradShafranovSolver &solver = *f.solver;
		int const potentialStart = solver.fluxSpace().GetVSize();
		mfem::Vector d( solver.state().Size() );
		d = 0.0;
		mfem::Array<int> dofs;
		solver.potentialSpace().GetElementDofs( element, dofs );
		double const span = std::abs( f.source->normalisation() - f.source->boundaryNormalisation() );
		for ( int i = 0; i < dofs.Size(); ++i )
			d( potentialStart + dofs[ i ] ) = span*( 0.6 + 0.4*std::sin( 1.3*i + 0.2 ) );
		return d;
	}

	struct JacobianCheck
	{
		std::vector<double> steps;       ///< along the element's dofs, times the span
		std::vector<double> labelSteps;  ///< along a label, times the span
		std::vector<double> misses;      ///< along the element's dofs, relative
		std::vector<double> axisMisses;  ///< along psi_ax, relative
		std::vector<double> boundaryMisses; ///< along psi_bnd where it is a border, relative
		/// Per rung, whether no face point crosses an edge of tau's join to
		/// its floor within the step (bandsOf()): where one does, tau is C^1
		/// but not C^2 there, and Richardson's difference first order.
		std::vector<bool> bandSteady, axisBandSteady, boundaryBandSteady;
		bool boundaryBordered = false;
		int element = -1;
		bool held = true;
		bool dofsHeld = true, axisHeld = true, boundaryHeld = true;
	};

	/**
	 * THE CHECK at a converged n = 8 cut answer: J applied against
	 * differences of R along @a element's psi_h dofs, and along each label
	 * the linearisation borders -- psi_ax always, psi_bnd where it is one --
	 * at @a levels halvings of each widest step (times the span), each miss
	 * relative to |J d|. Each difference is Richardson's of the central ones
	 * at h and h/2, O(h^4), so a step wide enough that eps/h is small still
	 * resolves the derivative.
	 *
	 * ON KNOT-FREE TABLES (continued()'s knotFree). F's slope jumps at every
	 * knot of a C^1 table, so R has a kink wherever a quadrature point's Psi
	 * crosses one, and a label moves every point's Psi at once: on the
	 * knotted tables a central difference along psi_ax at 1e-4 the span
	 * misses by 5e-2 after 2 and 5 steps -- the base's own column (93ab6f8,
	 * no E_K) too, on an uncut element's rows -- and reaches 1e-10 only below
	 * 1e-5 the span (M-642). The classes and branches above do not see a
	 * knot.
	 */
	JacobianCheck checkJacobian( Fixture &f, int element, double dofsWidest = 1.0e-3, double labelWidest = 1.0e-2,
	                             int levels = 6 )
	{
		meq::GradShafranovSolver &solver = *f.solver;
		mfem::Vector const at( solver.state() );
		int const size = at.Size();
		JacobianCheck check;
		check.element = element;

		mfem::Vector const d = elementDirection( f, element );
		double const axis = f.source->normalisation(), boundary = f.source->boundaryNormalisation();
		double const span = std::abs( axis - boundary );

		solver.linearise( at );
		meq::GradShafranovSolver::LinearisedBorders const layout = solver.linearisedLayout();
		BOOST_TEST_REQUIRE( layout.axis >= 0, "psi_ax is not a border of the linearisation" );
		check.boundaryBordered = layout.boundary >= 0;
		std::vector<double> none( static_cast<std::size_t>( layout.count ), 0.0 ), borders;
		mfem::Vector zero( size );
		zero = 0.0;
		mfem::Vector applied, appliedAxis, appliedBoundary;
		solver.applyLinearised( d, none, applied, borders );
		std::vector<double> unit( none );
		unit[ static_cast<std::size_t>( layout.axis ) ] = 1.0;
		solver.applyLinearised( zero, unit, appliedAxis, borders );
		if ( check.boundaryBordered )
		{
			unit = none;
			unit[ static_cast<std::size_t>( layout.boundary ) ] = 1.0;
			solver.applyLinearised( zero, unit, appliedBoundary, borders );
		}
		std::vector<bool> const essential = essentialOf( solver );
		auto fieldMax = [ & ]( mfem::Vector const &v )
		{
			double out = 0.0;
			for ( int i = 0; i < v.Size(); ++i )
				if ( !essential[ static_cast<std::size_t>( i ) ] )
					out = std::max( out, std::abs( static_cast<double>( v( i ) ) ) );
			return out;
		};
		auto const centreClasses = classesOf( solver, at );
		auto const centreAdmissions = admissionsOf( solver, at );
		auto const centreBands = bandsOf( solver, at );
		auto unchanged = [ & ]( mfem::Vector const &x )
		{
			return classesOf( solver, x ) == centreClasses && admissionsOf( solver, x ) == centreAdmissions;
		};
		// The central difference of R along d at step h, and along the labels
		// moved by ( dAxis, dBoundary ) times h -- each R at the state with
		// the source's labels moved -- and Richardson's extrapolation of the
		// two at h and h/2, ( 4 D( h/2 ) - D( h ) )/3, O(h^4).
		auto central = [ & ]( double h, double dAxis, double dBoundary, bool alongDofs )
		{
			mfem::Vector plus( at ), minus( at ), forward, backward;
			if ( alongDofs )
			{
				plus.Add( h, d );
				minus.Add( -h, d );
			}
			f.source->setNormalisation( axis + h*dAxis, boundary + h*dBoundary );
			solver.evaluateResidual( plus, forward );
			f.source->setNormalisation( axis - h*dAxis, boundary - h*dBoundary );
			solver.evaluateResidual( minus, backward );
			f.source->setNormalisation( axis, boundary );
			forward -= backward;
			forward /= 2.0*h;
			return forward;
		};
		auto richardson = [ & ]( double h, double dAxis, double dBoundary, bool alongDofs )
		{
			mfem::Vector out( central( 0.5*h, dAxis, dBoundary, alongDofs ) );
			out *= 4.0;
			out -= central( h, dAxis, dBoundary, alongDofs );
			out /= 3.0;
			return out;
		};
		auto missOf = [ & ]( mfem::Vector difference, mfem::Vector const &column )
		{
			difference -= column;
			return fieldMax( difference )/fieldMax( column );
		};
		// The precondition at the widest step, either side.
		auto heldAt = [ & ]( double h, double dAxis, double dBoundary, bool alongDofs )
		{
			bool held = true;
			for ( double sign : { 1.0, -1.0 } )
			{
				mfem::Vector x( at );
				if ( alongDofs )
					x.Add( sign*h, d );
				f.source->setNormalisation( axis + sign*h*dAxis, boundary + sign*h*dBoundary );
				held = held && unchanged( x );
				f.source->setNormalisation( axis, boundary );
			}
			return held;
		};
		// No face point across a join's edge at either side of the step.
		auto bandsAt = [ & ]( double h, double dAxis, double dBoundary, bool alongDofs )
		{
			bool steady = true;
			for ( double sign : { 1.0, -1.0 } )
			{
				mfem::Vector x( at );
				if ( alongDofs )
					x.Add( sign*h, d );
				f.source->setNormalisation( axis + sign*h*dAxis, boundary + sign*h*dBoundary );
				steady = steady && bandsOf( solver, x ) == centreBands;
				f.source->setNormalisation( axis, boundary );
			}
			return steady;
		};

		// A label step is h of the span, so its difference is span times the
		// label's column.
		mfem::Vector alongAxis( appliedAxis ), alongBoundary( appliedBoundary );
		alongAxis *= span;
		alongBoundary *= span;
		check.dofsHeld = heldAt( dofsWidest, 0.0, 0.0, true );
		check.axisHeld = heldAt( labelWidest, span, 0.0, false );
		if ( check.boundaryBordered )
			check.boundaryHeld = heldAt( labelWidest, 0.0, span, false );
		for ( int level = 0; level < levels; ++level )
		{
			double const h = dofsWidest/std::pow( 2.0, level );
			double const labelH = labelWidest/std::pow( 2.0, level );
			check.steps.push_back( h );
			check.labelSteps.push_back( labelH );
			check.misses.push_back( missOf( richardson( h, 0.0, 0.0, true ), applied ) );
			check.axisMisses.push_back( missOf( richardson( labelH, span, 0.0, false ), alongAxis ) );
			check.bandSteady.push_back( bandsAt( h, 0.0, 0.0, true ) );
			check.axisBandSteady.push_back( bandsAt( labelH, span, 0.0, false ) );
			if ( check.boundaryBordered )
			{
				check.boundaryMisses.push_back( missOf( richardson( labelH, 0.0, span, false ), alongBoundary ) );
				check.boundaryBandSteady.push_back( bandsAt( labelH, 0.0, span, false ) );
			}
		}
		check.held = check.dofsHeld && check.axisHeld && check.boundaryHeld;
		return check;
	}

	/// A cut element at @a f's answer with E_K non-zero where tau follows at
	/// one of its face points, M-634's element first.
	int followingCutElement( Fixture &f, double &share )
	{
		auto const reading = f.solver->followingTauReading( f.solver->state() );
		int best = -1;
		share = 0.0;
		for ( auto const &r : reading )
			if ( r.following && r.edgeShare != 0.0
			     && ( best < 0 || r.element == stalledElement
			          || ( best != stalledElement && std::abs( r.edgeShare ) > std::abs( share ) ) ) )
			{
				best = r.element;
				share = r.edgeShare;
			}
		return best;
	}
}

BOOST_AUTO_TEST_CASE( theContinuationConvergesQuadratically )
{
	std::unique_ptr<Fixture> answer = continued( 40 );
	meq::GradShafranovSolver &solver = *answer->solver;
	std::printf( "  the n = 8 continuation: %s, %d Newton steps, psi_ax %.7f; residuals%s\n",
	             answer->failure.empty() ? "converged" : "stopped", solver.newtonIterations(),
	             answer->source->normalisation(), historyOf( solver ).c_str() );
	BOOST_TEST_REQUIRE( answer->failure.empty(), "the n = 8 cut-rule continuation does not converge: "
	                    << answer->failure.substr( 0, 200 ) << "; residuals" << historyOf( solver ) );

	// QUADRATIC: the order between successive steps, where the residual is
	// below 1e-2 of its first and above 1e2 epsilon of it, the precision's
	// floor.
	std::vector<double> const &r = solver.newtonResiduals();
	double best = 0.0;
	for ( std::size_t i = 2; i < r.size(); ++i )
		if ( r[ i - 1 ] < 1.0e-2*r[ 0 ] && r[ i ] > 1.0e2*eps*r[ 0 ] && r[ i - 2 ] > r[ i - 1 ] )
			best = std::max( best, std::log( r[ i ]/r[ i - 1 ] )/std::log( r[ i - 1 ]/r[ i - 2 ] ) );
	std::printf( "  the tail's best order %.2f\n", best );
	BOOST_TEST( best >= 1.8, "the continuation's tail is not quadratic: best order " << best << "; residuals"
	            << historyOf( solver ) );
	BOOST_TEST( solver.newtonIterations() <= 12, "the continuation took " << solver.newtonIterations()
	            << " Newton steps" );

	/*
	 * ELEMENT 14's LOCAL BLOCK at the answer: S, the condensed block Newton
	 * inverts, is definite with a margin -- its least eigenvalue at least
	 * ten times M-634's stall's 2.3e-3. M_p alone is printed, not asserted:
	 * the edge term's reaction on the label is strongly negative, which makes
	 * M_p indefinite physically, and E_K, a mean over the element, does not
	 * bound that reaction's Rayleigh quotient. What the stall broke was S,
	 * and with it sigma_min (below).
	 */
	auto const spectra = solver.elementLocalSpectra( { stalledElement } );
	BOOST_TEST_REQUIRE( spectra.size() == 1u );
	meq::GradShafranovSolver::LocalSpectrum const &s = spectra.front();
	std::printf( "  element %d at ( %.3f, %.3f ): M_p least %.3e (%d negative), S least %.3e (%d negative), "
	             "reaction on the constant %.3e\n", s.element, s.radius, s.z, s.potentialLeast,
	             s.potentialNegative, s.schurLeast, s.schurNegative, s.reactionOnConstant );
	BOOST_TEST( std::abs( s.radius - 1.333 ) < 2.0e-3, "element 14 is no longer M-634's" );
	BOOST_TEST( std::abs( s.z + 0.5 ) < 2.0e-3, "element 14 is no longer M-634's" );
	BOOST_TEST( s.schurNegative == 0, "element 14's S has " << s.schurNegative << " negative eigenvalues" );
	BOOST_TEST( s.schurLeast >= 10.0*2.3e-3, "element 14's S's least eigenvalue " << s.schurLeast
	            << " is within ten times M-634's stall's 2.3e-3" );
	meq::GradShafranovSolver::ElementFold const fold = solver.elementFold( 3 );
	std::printf( "  elementFold: %d past, worst c_K/lambda_K %.3e", fold.past, fold.worst );
	for ( auto const &w : fold.worstElements )
		std::printf( "; element %d %.3e (E_K %.3e)", w.element, w.ratio, w.edgeShare );
	std::printf( "\n" );
	BOOST_TEST( fold.past == 0, fold.past << " elements are past the fold at the answer" );

	// 1/sigma_min ALONG THE PATH: the start, steps 1, 2, 3, 5, the answer.
	double const atAnswer = inverseNorm( solver, solver.state() );
	std::vector<std::pair<int, double>> path;
	for ( int steps : { 0, 1, 2, 3, 5 } )
	{
		std::unique_ptr<Fixture> f = steps == 0 ? continued( 0 ) : continued( steps );
		mfem::Vector const state = steps == 0 ? f->start : f->solver->state();
		path.emplace_back( steps, inverseNorm( *f->solver, state ) );
	}
	path.emplace_back( solver.newtonIterations(), atAnswer );
	for ( auto const &[ steps, value ] : path )
	{
		std::printf( "  1/sigma_min after %d steps: %.3e\n", steps, value );
		BOOST_TEST( value < 1.0e3, "1/sigma_min is " << value << " after " << steps << " steps: the bordered "
		            "Jacobian is near-singular on the path" );
	}
}

namespace
{
	/// The Jacobian check on @a join's fixture, asserted.
	void jacobianIsExact( double join )
	{
		std::unique_ptr<Fixture> f = continued( 40, true, true, true, join );
		BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
		std::printf( "  the join %.3g tau_b\n", join );
		double share = 0.0;
		int const element = followingCutElement( *f, share );
		BOOST_TEST_REQUIRE( element >= 0, "no cut element has tau following with E_K non-zero at the answer" );
		JacobianCheck const exact = checkJacobian( *f, element );
		std::printf( "  element %d, E_K %.4e, psi_bnd %s; the precondition along the dofs %s, psi_ax %s, psi_bnd %s\n",
		             element, share, exact.boundaryBordered ? "a border" : "fixed", exact.dofsHeld ? "holds" : "FAILS",
		             exact.axisHeld ? "holds" : "FAILS", exact.boundaryHeld ? "holds" : "FAILS" );
		for ( std::size_t i = 0; i < exact.steps.size(); ++i )
			std::printf( "  h = %.3e: along the element's dofs %.3e%s; h = %.3e: along psi_ax %.3e%s%s\n",
			             exact.steps[ i ], exact.misses[ i ], exact.bandSteady[ i ] ? "" : " (a join's edge crossed)",
			             exact.labelSteps[ i ], exact.axisMisses[ i ],
			             exact.axisBandSteady[ i ] ? "" : " (a join's edge crossed)",
			             exact.boundaryBordered
			                 ? ( ", along psi_bnd " + std::to_string( exact.boundaryMisses[ i ] ) ).c_str() : "" );
		BOOST_TEST_REQUIRE( exact.held, "an element changes its cut, or a face point its admission, within the "
		                    "widest step: move the fixture" );
		// Falling with h to the floor: each halving cuts the miss by three at
		// least, until it is within 1e3 epsilon/h of rounding, between two
		// rungs that cross no edge of tau's join -- across one tau is C^1 and
		// the difference first order there; the least miss over the ladder
		// within checkBound.
		auto secondOrder = [ & ]( std::vector<double> const &misses, std::vector<double> const &steps,
		                          std::vector<bool> const &steady, char const *along )
		{
			for ( std::size_t i = 1; i < misses.size(); ++i )
			{
				double const floor = 1.0e3*eps/steps[ i ];
				if ( misses[ i ] < floor )
					break;
				if ( !steady[ i ] || !steady[ i - 1 ] )
					continue;
				BOOST_TEST( misses[ i ] <= misses[ i - 1 ]/3.0,
				            along << ": the miss " << misses[ i ] << " at h = " << steps[ i ] << " against "
				            << misses[ i - 1 ] << " at twice that is not second order" );
			}
			double const least = *std::min_element( misses.begin(), misses.end() );
			BOOST_TEST( least < checkBound, along << ": the Jacobian misses the difference by " << least
			            << " at least" );
		};
		secondOrder( exact.misses, exact.steps, exact.bandSteady, "along the element's dofs" );
		secondOrder( exact.axisMisses, exact.labelSteps, exact.axisBandSteady, "along psi_ax" );
		if ( exact.boundaryBordered )
			secondOrder( exact.boundaryMisses, exact.labelSteps, exact.boundaryBandSteady, "along psi_bnd" );
	}
}

BOOST_AUTO_TEST_CASE( theJacobianCarriesTheEdgeSharesDerivative )
{
	jacobianIsExact( meq::GradShafranovSolver::followingJoinDefault );
}

/// The join is a parameter: the Jacobian stays exact off its default.
BOOST_AUTO_TEST_CASE( theJoinOffItsDefaultKeepsTheJacobianExact )
{
	jacobianIsExact( 0.25 );
}

BOOST_AUTO_TEST_CASE( theMutationIsCaught )
{
	std::unique_ptr<Fixture> f = continued( 40, true, true, true );
	BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
	double share = 0.0;
	int const element = followingCutElement( *f, share );
	BOOST_TEST_REQUIRE( element >= 0 );
	JacobianCheck const exact = checkJacobian( *f, element );
	f->solver->setTauEdgeShareDerivative( false );
	JacobianCheck const mutated = checkJacobian( *f, element );
	f->solver->setTauEdgeShareDerivative( true );
	auto least = []( std::vector<double> const &v ) { return *std::min_element( v.begin(), v.end() ); };
	std::printf( "  element %d: the least miss along the dofs %.3e, along psi_ax %.3e; dropping d E_K %.3e and "
	             "%.3e\n", element, least( exact.misses ), least( exact.axisMisses ), least( mutated.misses ),
	             least( mutated.axisMisses ) );
	BOOST_TEST( least( mutated.misses ) >= 10.0*checkBound, "dropping d E_K misses along the dofs by "
	            << least( mutated.misses ) << " at least: the check cannot see the share's derivative" );
	BOOST_TEST( least( mutated.axisMisses ) >= 10.0*checkBound, "dropping d E_K misses along psi_ax by "
	            << least( mutated.axisMisses ) << " at least: the check cannot see the share's parameter "
	            "derivative" );
}

/// Dropping cbar_K's motion (setTauReactionMotion( false )) misses along the
/// element's dofs by ten times checkBound at least: the check sees it.
BOOST_AUTO_TEST_CASE( theReactionMotionMutationIsCaught )
{
	std::unique_ptr<Fixture> f = continued( 40, true, true, true );
	BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
	double share = 0.0;
	int const element = followingCutElement( *f, share );
	BOOST_TEST_REQUIRE( element >= 0 );
	f->solver->setTauReactionMotion( false );
	JacobianCheck const mutated = checkJacobian( *f, element );
	f->solver->setTauReactionMotion( true );
	double const least = *std::min_element( mutated.misses.begin(), mutated.misses.end() );
	std::printf( "  element %d: dropping cbar_K's motion, the least miss along the dofs %.3e\n", element, least );
	BOOST_TEST( least >= 10.0*checkBound, "dropping cbar_K's motion misses along the dofs by " << least
	            << " at least: the check cannot see the inside points' motion" );
}

/*
 * tau HAS NO JUMP AS A LABEL CROSSES A FACE POINT: at the answer, on the
 * face point of a cut element nearest psi_bnd among those whose pointwise
 * c would move tau by a tenth of itself at least, psi_bnd put a hair
 * either side of the point's total, delta = 1e-5 of the span. The cut
 * rule's gate flips there (the precondition). tau reads cbar_K + E_K, which
 * has no gate, so it moves by a thousandth of the jump the pointwise c's
 * gate makes at the same point -- join( tau_b, scale( c + E_K ) ) either
 * side, from the same reading -- at most. tau's reading is checked against
 * join( tau_b, scale( cbar_K + E_K ) ) on the way, to 1e3 eps.
 * WHAT IT DOES NOT COVER: the X-point's patch and a box's doubly cut
 * element, where c is still read pointwise.
 */
BOOST_AUTO_TEST_CASE( theTauIsContinuousAsALabelCrossesAFacePoint )
{
	std::unique_ptr<Fixture> f = continued( 40, true, true, true );
	BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
	meq::GradShafranovSolver &solver = *f->solver;
	mfem::Vector const at( solver.state() );
	double const axis = f->source->normalisation(), boundary = f->source->boundaryNormalisation();
	double const span = std::abs( axis - boundary );
	double const join = meq::GradShafranovSolver::followingJoinDefault;
	auto joined = [ join ]( double floor, double follow )
	{
		double weight = 0.0;
		return meq::followingTauJoin( floor, follow, join, &weight );
	};
	auto pointwise = [ & ]( meq::GradShafranovSolver::FaceReading const &r )
	{
		return joined( r.floor, r.scale*( r.reaction + r.edgeShare ) );
	};
	std::vector<meq::GradShafranovSolver::FaceReading> const centre = solver.followingTauReading( at );
	double worstReading = 0.0;
	std::size_t chosen = centre.size();
	for ( std::size_t p = 0; p < centre.size(); ++p )
	{
		meq::GradShafranovSolver::FaceReading const &r = centre[ p ];
		if ( r.elementReaction )
			worstReading = std::max( worstReading, std::abs( r.tau - joined( r.floor, r.scale*( r.elementValue
			                                                                             + r.edgeShare ) ) )/r.tau );
		if ( !r.elementReaction || r.edgeShare == 0.0 || !r.admitted )
			continue;
		double const gateJump = std::abs( pointwise( r ) - joined( r.floor, r.scale*r.edgeShare ) );
		if ( gateJump < 0.1*r.tau )
			continue;
		if ( chosen == centre.size()
		     || std::abs( r.total - boundary ) < std::abs( centre[ chosen ].total - boundary ) )
			chosen = p;
	}
	std::printf( "  tau against join( tau_b, scale( cbar_K + E_K ) ): worst %.3e relative\n", worstReading );
	BOOST_TEST( worstReading <= 1.0e3*eps,
	            "tau's reading is not join( tau_b, scale( cbar_K + E_K ) ): " << worstReading );
	BOOST_TEST_REQUIRE( chosen < centre.size(), "no admitted face point of a cut element whose pointwise c "
	                    "moves tau by a tenth" );
	double const total = centre[ chosen ].total;
	double const delta = 1.0e-5*span;
	auto readingAt = [ & ]( double label )
	{
		f->source->setNormalisation( axis, label );
		std::vector<meq::GradShafranovSolver::FaceReading> const out = solver.followingTauReading( at );
		f->source->setNormalisation( axis, boundary );
		BOOST_REQUIRE( out.size() == centre.size() );
		return out[ chosen ];
	};
	meq::GradShafranovSolver::FaceReading const below = readingAt( total - delta );
	meq::GradShafranovSolver::FaceReading const above = readingAt( total + delta );
	double const tauJump = std::abs( above.tau - below.tau );
	double const gateJump = std::abs( pointwise( above ) - pointwise( below ) );
	std::printf( "  element %d, ( R, z ) = ( %.4f, %.4f ), psi_bnd %.6e - total %.3e: admitted %d and %d; tau "
	             "%.6e and %.6e, moving %.3e; the pointwise c's tau moves %.3e\n", centre[ chosen ].element,
	             centre[ chosen ].radius, centre[ chosen ].z, boundary, boundary - total, below.admitted ? 1 : 0,
	             above.admitted ? 1 : 0, below.tau, above.tau, tauJump, gateJump );
	BOOST_TEST_REQUIRE( below.admitted != above.admitted, "the label's step does not cross the face point" );
	BOOST_TEST_REQUIRE( ( below.elementReaction && above.elementReaction ) );
	BOOST_TEST( gateJump >= 0.1*centre[ chosen ].tau, "the pointwise c's gate moves tau by " << gateJump
	            << " only: the case has no teeth" );
	BOOST_TEST( tauJump <= 1.0e-3*gateJump, "tau moves by " << tauJump << " as psi_bnd crosses the face point "
	            "by " << 2.0*delta << ", against the pointwise c's " << gateJump );
}

/*
 * THE RECONSTRUCTION'S TANGENT CARRIES E_K TOO (ReactionTangent): at the
 * answer, after postProcess(), reconstructFields() along the element's
 * direction -- the labels held -- and along it with psi_ax moving by the
 * span per unit step (tangentSourceMotion()), against the difference of
 * the reconstruction with the source moved with the state. The tangent
 * misses by less than checkBound and within twice the ladder's spread, and
 * without d E_K (setTauEdgeShareDerivative( false )) by ten times that
 * spread and checkBound at least. On the knot-free tables.
 */
BOOST_AUTO_TEST_CASE( theReconstructionsTangentCarriesTheEdgeShare )
{
	std::unique_ptr<Fixture> f = continued( 40, true, true, true );
	BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
	meq::GradShafranovSolver &solver = *f->solver;
	solver.postProcess();
	double share = 0.0;
	int const element = followingCutElement( *f, share );
	BOOST_TEST_REQUIRE( element >= 0 );
	mfem::Vector const dx = elementDirection( *f, element );
	double const axis0 = f->source->normalisation(), boundary0 = f->source->boundaryNormalisation();
	double const dAxis = std::abs( axis0 - boundary0 );
	std::vector<double> const ladder{ 3.0e-2, 1.0e-2, 3.0e-3, 1.0e-3, 3.0e-4, 1.0e-4, 3.0e-5, 1.0e-5, 3.0e-6,
	                                  1.0e-6 };
	auto tangentOf = [ & ]( double axisRate )
	{
		meq::GradShafranovSolver::SourceMotion const motion = solver.tangentSourceMotion( axisRate, 0.0, nullptr );
		mfem::GridFunction psiStar( solver.postProcessedPotential() ), qStar( solver.postProcessedFlux() );
		solver.reconstructFields( dx, psiStar, qStar, motion );
		return meq::tests::withContinuous( solver, dx, psiStar, qStar );
	};
	for ( double axisRate : { 0.0, dAxis } )
	{
		std::string const name = axisRate == 0.0 ? "the labels held" : "psi_ax moving";
		auto moveSource = [ & ]( double h ) { f->source->setNormalisation( axis0 + h*axisRate, boundary0 ); };
		meq::tests::ReconstructedFields const tangent = tangentOf( axisRate );
		solver.setTauEdgeShareDerivative( false );
		meq::tests::ReconstructedFields const mutated = tangentOf( axisRate );
		solver.setTauEdgeShareDerivative( true );
		meq::tests::ReconstructionMiss const exact = meq::tests::measureReconstructionMiss(
			solver, dx, "element " + std::to_string( element ) + ", " + name, ladder, &tangent, moveSource );
		meq::tests::ReconstructionMiss const dropped = meq::tests::measureReconstructionMiss(
			solver, dx, "without d E_K, " + name, ladder, &mutated, moveSource );
		f->source->setNormalisation( axis0, boundary0 );
		BOOST_TEST_REQUIRE( exact.resolved, "along " << name << " no two neighbouring rungs are free of a kink" );
		for ( int q = 0; q < 4; ++q )
		{
			std::printf( "  %s, %s: the tangent misses by %.3e, the ladder's spread %.3e; without d E_K %.3e\n",
			             name.c_str(), meq::tests::reconstructedName( q ), exact.miss[ q ], exact.spread[ q ],
			             dropped.miss[ q ] );
			BOOST_TEST( exact.miss[ q ] <= 2.0*exact.spread[ q ], meq::tests::reconstructedName( q ) << " along "
			            << name << ": the tangent misses the difference by " << exact.miss[ q ]
			            << ", the ladder's spread " << exact.spread[ q ] );
			BOOST_TEST( exact.miss[ q ] < checkBound, meq::tests::reconstructedName( q ) << " along " << name
			            << ": the tangent misses the difference by " << exact.miss[ q ] );
			BOOST_TEST( dropped.miss[ q ] >= 10.0*std::max( checkBound, exact.spread[ q ] ),
			            meq::tests::reconstructedName( q ) << " along " << name << ": without d E_K the "
			            "tangent misses only by " << dropped.miss[ q ] << ", the ladder's spread "
			            << exact.spread[ q ] << ": the check cannot see the share" );
		}
	}
}

/*
 * E_K'S LABEL DERIVATIVES, ELEMENT BY ELEMENT: the cutting label psi_bnd's,
 * which no border here carries (the wall fixes it) -- EdgeShare::
 * alongCutLabel, the surface points' motion and [F]'s reading at the
 * label's flux, plus [F]'s normalisation at fixed flux over the samples --
 * and psi_ax's, the samples' alone. Against Richardson's of central
 * differences of E_K (edgeShares()) in each label at the knot-free answer's
 * state, on every cut element, falling with h to the floor, the least miss
 * within checkBound; no element changes its cut within the step.
 */
BOOST_AUTO_TEST_CASE( theEdgeSharesLabelDerivativesAreExact )
{
	std::unique_ptr<Fixture> f = continued( 40, true, true, true );
	BOOST_TEST_REQUIRE( f->failure.empty(), "the continuation does not converge: " << f->failure.substr( 0, 200 ) );
	meq::GradShafranovSolver &solver = *f->solver;
	meq::NormalisedRotatingSource &source = *f->source;
	mfem::Vector const at( solver.state() );
	double const axis = source.normalisation(), boundary = source.boundaryNormalisation();
	double const span = std::abs( axis - boundary );
	std::vector<meq::SourceIntegrator::EdgeShare> const shares = solver.edgeShares( at, true );
	auto cutsOf = [ & ]( std::vector<meq::SourceIntegrator::EdgeShare> const &of )
	{
		std::vector<int> out;
		for ( auto const &share : of )
			out.push_back( share.cut ? 1 + share.levelSet : 0 );
		return out;
	};
	std::vector<int> const cuts = cutsOf( shares );
	int cut = 0, onAxis = 0;
	for ( auto const &share : shares )
	{
		cut += share.cut ? 1 : 0;
		onAxis += share.cut && share.levelSet == 1 ? 1 : 0;
	}
	BOOST_TEST_REQUIRE( cut > 0 );
	BOOST_TEST_REQUIRE( onAxis == 0, "the fixture's cut label is psi_bnd alone" );
	for ( bool alongAxis : { false, true } )
	{
		// The analytic derivative per element.
		std::vector<double> exact( shares.size(), 0.0 );
		for ( std::size_t e = 0; e < shares.size(); ++e )
		{
			if ( !shares[ e ].cut )
				continue;
			if ( !alongAxis )
				exact[ e ] += shares[ e ].alongCutLabel;
			for ( auto const &sample : shares[ e ].samples )
			{
				double dAxis = 0.0, dBoundary = 0.0;
				source.normalisationDerivativesInsidePlasma( sample.radius, sample.z, sample.psi, dAxis, dBoundary );
				exact[ e ] += sample.factor*( alongAxis ? dAxis : dBoundary );
			}
		}
		std::vector<double> misses;
		bool held = true;
		double const widest = 1.0e-3;
		// E_K at the labels moved by sign h along the one checked.
		auto sharesAt = [ & ]( double h )
		{
			source.setNormalisation( axis + ( alongAxis ? h : 0.0 ), boundary + ( alongAxis ? 0.0 : h ) );
			std::vector<meq::SourceIntegrator::EdgeShare> out = solver.edgeShares( at, false );
			source.setNormalisation( axis, boundary );
			held = held && cutsOf( out ) == cuts;
			return out;
		};
		for ( int level = 0; level < 6; ++level )
		{
			double const h = widest*span/std::pow( 2.0, level );
			// Richardson's of the central differences at h and h/2.
			auto const plus = sharesAt( h ), minus = sharesAt( -h ), halfPlus = sharesAt( 0.5*h ),
			           halfMinus = sharesAt( -0.5*h );
			double worst = 0.0, size = 0.0;
			for ( std::size_t e = 0; e < shares.size(); ++e )
			{
				if ( !shares[ e ].cut )
					continue;
				double const wide = ( plus[ e ].value - minus[ e ].value )/( 2.0*h );
				double const narrow = ( halfPlus[ e ].value - halfMinus[ e ].value )/h;
				double const difference = ( 4.0*narrow - wide )/3.0;
				worst = std::max( worst, std::abs( difference - exact[ e ] ) );
				size = std::max( size, std::abs( exact[ e ] ) );
			}
			misses.push_back( worst/size );
			std::printf( "  E_K along %s, h = %.3e the span: worst miss %.3e of max |d E_K| %.3e over %d cut "
			             "elements\n", alongAxis ? "psi_ax" : "psi_bnd", h/span, worst/size, size, cut );
		}
		BOOST_TEST_REQUIRE( held, "an element changes its cut within the step" );
		for ( std::size_t i = 1; i < misses.size(); ++i )
		{
			double const floor = 1.0e3*eps/( widest/std::pow( 2.0, static_cast<double>( i ) ) );
			if ( misses[ i ] < floor )
				break;
			BOOST_TEST( misses[ i ] <= misses[ i - 1 ]/3.0, ( alongAxis ? "psi_ax" : "psi_bnd" ) << ": the miss "
			            << misses[ i ] << " against " << misses[ i - 1 ] << " at twice the step does not fall" );
		}
		double const least = *std::min_element( misses.begin(), misses.end() );
		BOOST_TEST( least < checkBound, ( alongAxis ? "psi_ax" : "psi_bnd" ) << ": E_K's label derivative "
		            "misses the difference by " << least << " at least" );
	}
}

/*
 * EACH EVALUATION READS THE LABELS AND TABLES AS THEY STAND. The share table
 * cbar_K + E_K is filled per residual and per gradient from the state handed
 * and the source as it stands, and none outlives its call; so after only
 * psi_bnd moves, or only a table is replaced, a solver that has evaluated
 * before gives the residual and the linearisation a solver that never did
 * gives -- bit for bit -- and both differ from the first evaluation's. A table
 * kept across calls and keyed on the potential alone reads the old labels or
 * table, and fails this.
 */
BOOST_AUTO_TEST_CASE( eachEvaluationReadsTheLabelsAndTablesAsTheyStand )
{
	std::unique_ptr<Fixture> const used = continued( 2 );
	mfem::Vector const x( used->solver->state() );
	double const axis = used->source->normalisation(), boundary = used->source->boundaryNormalisation();
	mfem::Vector const direction( elementDirection( *used, used->mesh->GetNE()/2 ) );

	struct Evaluated
	{
		mfem::Vector residual, applied;
	};
	// The residual, and the linearisation applied along one element's dofs.
	auto evaluate = [ & ]( Fixture &f )
	{
		Evaluated out;
		f.solver->evaluateResidual( x, out.residual );
		f.solver->linearise( x );
		std::vector<double> const none( static_cast<std::size_t>( f.solver->linearisedLayout().count ), 0.0 );
		std::vector<double> borders;
		f.solver->applyLinearised( direction, none, out.applied, borders );
		return out;
	};
	// @a change made to the solver that has evaluated and to one that never
	// has, built the same way: the two agree bit for bit, and differ from
	// the first evaluation.
	auto check = [ & ]( char const *what, auto const &change )
	{
		std::unique_ptr<Fixture> const fresh = continued( 2 );
		BOOST_TEST_REQUIRE( meq::tests::maxApart( x, fresh->solver->state() ) == 0.0 );
		Evaluated const before = evaluate( *used );
		change( *used );
		change( *fresh );
		Evaluated const after = evaluate( *used ), reference = evaluate( *fresh );
		std::printf( "  after %s alone: residual %.3e and J d %.3e from a fresh solver's; moved %.3e and %.3e\n", what,
		             meq::tests::maxApart( after.residual, reference.residual ),
		             meq::tests::maxApart( after.applied, reference.applied ),
		             meq::tests::maxApart( after.residual, before.residual ),
		             meq::tests::maxApart( after.applied, before.applied ) );
		BOOST_TEST( meq::tests::maxApart( after.residual, reference.residual ) == 0.0,
		            "after " << what << " alone changed, the residual is not a fresh solver's" );
		BOOST_TEST( meq::tests::maxApart( after.applied, reference.applied ) == 0.0,
		            "after " << what << " alone changed, the linearisation is not a fresh solver's" );
		BOOST_TEST( meq::tests::maxApart( after.residual, before.residual ) > 0.0,
		            "changing " << what << " moved no residual" );
		BOOST_TEST( meq::tests::maxApart( after.applied, before.applied ) > 0.0,
		            "changing " << what << " moved no linearisation" );
	};

	check( "psi_bnd", [ & ]( Fixture &f )
	{
		f.source->setNormalisation( axis, boundary + 1.0e-3*( axis - boundary ) );
	} );
	used->source->setNormalisation( axis, boundary );
	auto const omega = wavy( 1.3, 0.25, 0.1, 0.05, 6.0, 0.0 );
	check( "omega's table", [ & ]( Fixture &f )
	{
		std::vector<std::shared_ptr<meq::Profile const>> densities;
		for ( meq::Species const &one : f.source->unnormalised().species() )
			densities.push_back( one.density );
		f.source->unnormalised().replaceProfiles( densities, omega );
	} );
}
