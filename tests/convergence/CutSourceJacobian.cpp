// The cut source and the edge Jacobian on the serial route: stage CE-1 of
// EDGE-NEWTON-PLAN.md.
//
// With meq::CutPlasmaEdge on, SourceIntegrator integrates the source exactly
// over the plasma's part of every element the edge cuts and carries the edge's
// domain derivative J^Gamma in the Jacobian. What this file asserts, at
// j = 0, 1, 2 (p' and g g' vanishing at the edge to order j):
//
//   * ONE ELEMENT: AssembleElementGrad() against a central difference of
//     AssembleElementVector(), on every element the certificate calls cut, at
//     k = 1, 2, 3. At j = 0 this is the test, since the residual is now
//     continuous in the unknowns and its derivative is the edge term.
//   * ASSEMBLED: the NPC Jacobian -- what production's Newton steps with --
//     against a central difference of the NPC residual, with no element
//     changing its cut within the step (asserted).
//   * THE RULE SWITCH: an element crossing inside <-> cut jumps by the fixed
//     rule's quadrature error and no more, the cut rule's limit being the
//     whole element's integral.
//   * THE CONTROL: the edge term switched off (theta_Gamma = 0) fails both at
//     j = 0 by O( 1 ). A check that cannot see the term would pass it.
//   * AT j >= 1 the jump [F] is zero, so the edge term is exactly nothing: the
//     Jacobian with it is the Jacobian without it, to the bit. And on every
//     element the certificate calls uncut, at every j, the residual and the
//     Jacobian are today's to the bit.
//   * THE RULE'S PARAMETERS: each derived as meq::CutPlasmaEdge says when
//     unset, each read when set, and a value the rule cannot take refused.
//     Everything above runs at the derived construction (EDGE-NEWTON-PLAN.md
//     section 4.5).
//   * WHAT IT TAKES AND WHAT IT REFUSES: the conductor split, a box support on
//     mesh-aligned ends, a normalisation border and a reaction-following tau,
//     the last switched on before the rule or after it, are taken; a source
//     that does not admit it, a box's plane end straddled by an element, the
//     reaction-following tau beside the X-point border, and a Device where
//     CE-6's route cannot run, are refused.

#define BOOST_TEST_MODULE CutSourceJacobian
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "mfem.hpp"

#include "ConvergenceHarness.hpp"
#include "meq/Accuracy.hpp"
#include "meq/ConductorField.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

namespace
{
	/// a Psi^j for Psi > 0, and its even extension below: what a profile
	/// vanishing at the edge to order j looks like. j = 0 is a constant, so
	/// F( 0 ) = a and the source jumps across the edge.
	class PowerProfile : public meq::Profile
	{
		public:
			PowerProfile( double amplitudeIn, int powerIn )
				: amplitude( amplitudeIn ), power( powerIn )
			{
			}

			double operator()( double psi ) const override
			{
				return amplitude*std::pow( std::abs( psi ), power );
			}

			double prime( double psi ) const override
			{
				if ( power == 0 )
					return 0.0;
				return amplitude*power*std::pow( std::abs( psi ), power - 1 )*( psi < 0.0 ? -1.0 : 1.0 );
			}

			double doublePrime( double psi ) const override
			{
				if ( power < 2 )
					return 0.0;
				return amplitude*power*( power - 1 )*std::pow( std::abs( psi ), power - 2 );
			}

		private:
			double amplitude;
			int power;
	};

	/// A confined normalised source with p' = 0.8 a Psi^j and g g' = 0.5 a Psi^j,
	/// mu0 = 1 so the pressure term is not negligible, psi_ax = 1, psi_b = 0.
	/// The assembled check takes a = 25, which puts F at about the bump's own
	/// -Delta*, so that the source is as much of the operator as it is in an
	/// equilibrium.
	std::shared_ptr< meq::NormalisedMHDSource > makeSource( int j, double amplitude = 1.0 )
	{
		auto source = std::make_shared< meq::NormalisedMHDSource >(
			std::make_shared< PowerProfile >( 0.8*amplitude, j ), std::make_shared< PowerProfile >( 0.5*amplitude, j ),
			1.0, 1.0 );
		source->setNormalisation( 1.0, 0.0 );
		source->setPlasmaSupport( true );
		return source;
	}

	/// The state: a tilted, off-centre bump whose level psi = 0 is a closed
	/// curve of radius about 0.3 inside the box, so the edge cuts elements in
	/// every orientation and passes no vertex by construction.
	double bump( double radius, double z )
	{
		double const dr = radius - 1.03;
		double const dz = z - 0.02;
		return 1.0 - ( dr*dr + 1.3*dz*dz )/( 0.3*0.3 ) + 0.2*( radius - 1.0 )*z;
	}

	meq::tests::Rectangle const box{ 0.5, 1.5, -0.5, 0.5 };

	char const *jName( int j )
	{
		return j == 0 ? "j = 0" : ( j == 1 ? "j = 1" : "j = 2" );
	}

	/// Smooth, deterministic directions, normalised.
	void directionOf( int trial, int size, mfem::Vector &d, std::vector< bool > const *fixed = nullptr )
	{
		d.SetSize( size );
		for ( int i = 0; i < size; ++i )
			d( i ) = ( fixed && ( *fixed )[ static_cast< std::size_t >( i ) ] )
			         ? 0.0 : std::cos( 2.3*i + 1.1*trial ) + 0.5*std::sin( 0.7*i - 0.3*trial );
		d /= d.Norml2();
	}

	struct ElementCheck
	{
		int cutElements = 0;
		double worst = 0.0;          ///< relative, over cut elements and directions
		double worstEdgeOff = 0.0;   ///< the same with theta_Gamma = 0, at the element with most
		double worstFixed = 0.0;     ///< the same check on the fixed rule, on the same elements
		double worstUncut = 0.0;     ///< the same check on the fixed rule, on the uncut elements
		double worstTruncation = 0.0; ///< the Richardson difference's own truncation on the cut elements
		bool uncutIdentical = true;  ///< cut on against off on uncut elements, residual and Jacobian
		/// On the transport form (CutPlasmaEdge::ownDerivative false), J with
		/// theta_Gamma = 1 against 0, bit for bit: [F] is its whole edge term.
		bool edgeTermNothing = true;
		/// On the rule's own derivative, |J - J( theta_Gamma = 0 )|/|J|, the
		/// worst over the cut elements: the rule's quadrature error's
		/// derivative, all that is left of the edge term where [F] = 0.
		double edgeTermSize = 0.0;
	};

	/// AssembleElementGrad() against a central difference of
	/// AssembleElementVector(), on every element of an n x n mesh at degree k.
	ElementCheck checkElements( int j, int k, int n, meq::CutPlasmaEdge on = {} )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		auto const source = makeSource( j );

		on.enabled = true;
		meq::CutPlasmaEdge edgeOff = on;
		edgeOff.edgeWeight = 0.0;

		meq::SourceIntegrator cut( *source );
		cut.setCutPlasmaEdge( &on );
		cut.buildCutTables( space );
		meq::SourceIntegrator noEdge( *source );
		noEdge.setCutPlasmaEdge( &edgeOff );
		noEdge.buildCutTables( space );
		meq::CutPlasmaEdge transport = on;
		transport.ownDerivative = false;
		meq::SourceIntegrator transportCut( *source );
		transportCut.setCutPlasmaEdge( &transport );
		transportCut.buildCutTables( space );
		meq::SourceIntegrator fixed( *source );

		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

		/*
		 * RICHARDSON-EXTRAPOLATED, BECAUSE ONE ELEMENT'S DIFFERENCE IS LIMITED
		 * BY ITS TRUNCATION. At a step of 1e-5 a plain central difference
		 * reads 4e-9 here at j = 0 in double, and that is step^2 times the
		 * third derivative to three figures (3.7e-5 at 1e-3, 3.7e-7 at 1e-4),
		 * not the Jacobian. ( 4 D( h ) - D( 2h ) )/3 removes the step^2 term.
		 *
		 * ONE STEP IN BOTH BUILDS, 1e-2 (M-543). A difference of a
		 * working-precision residual carries a noise of about
		 * eps |F|/( h |J d| ), which in single sets the step: near 1e-2 it
		 * balances the step^4 remainder (M-425, M-431). What remains is the
		 * rule's: its error moves with the interface, and the Jacobian is the
		 * exact cut integral's derivative, so the two differ by d eps/du
		 * (EDGE-NEWTON-PLAN.md section 4.2) -- R5's tolerance at j = 0, and
		 * at j >= 1, where the integrand is smooth across the edge, the volume
		 * rules' quadrature error as their points move with the cut.
		 */
		double const step = 1.0e-2;
		auto difference = [ & ]( meq::SourceIntegrator &integrator, mfem::FiniteElement const &el,
		                         mfem::ElementTransformation &tr, mfem::Vector const &at,
		                         mfem::Vector const &d, double h, mfem::Vector &out )
		{
			mfem::Vector shifted( at ), forward, backward;
			shifted.Add( h, d );
			integrator.AssembleElementVector( el, tr, shifted, forward );
			shifted = at;
			shifted.Add( -h, d );
			integrator.AssembleElementVector( el, tr, shifted, backward );
			out = forward;
			out -= backward;
			out /= 2.0*h;
		};

		ElementCheck check;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::FiniteElement const &el = *space.GetFE( e );
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector elfun( el.GetDof() );
			el.Project( state, tr, elfun );

			meq::CutQuadrature< mfem::real_t > rule;
			bool const isCut = cut.cutElement( el, elfun, rule ) == meq::CutClass::Cut;

			mfem::Vector r, rFixed;
			mfem::DenseMatrix jac, jacNoEdge, jacFixed, jacTransport;
			cut.AssembleElementVector( el, tr, elfun, r );
			cut.AssembleElementGrad( el, tr, elfun, jac );
			noEdge.AssembleElementGrad( el, tr, elfun, jacNoEdge );
			transportCut.AssembleElementGrad( el, tr, elfun, jacTransport );

			if ( !isCut )
			{
				fixed.AssembleElementVector( el, tr, elfun, rFixed );
				fixed.AssembleElementGrad( el, tr, elfun, jacFixed );
				for ( int i = 0; i < r.Size(); ++i )
					check.uncutIdentical = check.uncutIdentical && r( i ) == rFixed( i );
				for ( int i = 0; i < jac.Height()*jac.Width(); ++i )
					check.uncutIdentical = check.uncutIdentical && jac.GetData()[ i ] == jacFixed.GetData()[ i ];
				// The instrument's own floor: the same difference, step and
				// directions on an element whose integrand is smooth, where the
				// fixed rule's Jacobian is its residual's exact derivative. An
				// element outside the plasma, or inside it at j = 0, has none.
				if ( jacFixed.FNorm() > 0.0 )
					for ( int trial = 0; trial < 3; ++trial )
					{
						mfem::Vector d;
						directionOf( trial + e, el.GetDof(), d );
						mfem::Vector fine, coarse;
						difference( fixed, el, tr, elfun, d, step, fine );
						difference( fixed, el, tr, elfun, d, 2.0*step, coarse );
						fine *= 4.0/3.0;
						fine.Add( -1.0/3.0, coarse );
						mfem::Vector applied( el.GetDof() );
						jacFixed.Mult( d, applied );
						fine -= applied;
						check.worstUncut = std::max( check.worstUncut,
						                             static_cast< double >( fine.Norml2()/jacFixed.FNorm() ) );
					}
				continue;
			}

			++check.cutElements;
			if ( j >= 1 )
			{
				for ( int i = 0; i < jac.Height()*jac.Width(); ++i )
					check.edgeTermNothing = check.edgeTermNothing
					                        && jacTransport.GetData()[ i ] == jacNoEdge.GetData()[ i ];
				mfem::DenseMatrix edgeTerm( jac );
				edgeTerm -= jacNoEdge;
				check.edgeTermSize = std::max( check.edgeTermSize,
				                               static_cast< double >( edgeTerm.FNorm()/jac.FNorm() ) );
			}

			for ( int trial = 0; trial < 3; ++trial )
			{
				mfem::Vector d;
				directionOf( trial + e, el.GetDof(), d );
				mfem::Vector fine, coarse;
				difference( cut, el, tr, elfun, d, step, fine );
				difference( cut, el, tr, elfun, d, 2.0*step, coarse );
				mfem::Vector derivative( fine );
				derivative *= 4.0/3.0;
				derivative.Add( -1.0/3.0, coarse );

				/*
				 * THE DIFFERENCE'S OWN TRUNCATION, measured here: the same
				 * Richardson combination at half the step, ( 4 D( h/2 ) - D( h ) )/3,
				 * whose remainder is a sixteenth of this one's, so the two differ
				 * by 15/16 of the remainder at h. It reads no Jacobian, so it
				 * cannot absorb a wrong one; the edge-off control below is held
				 * to ten times the bound it sets.
				 */
				{
					mfem::Vector half;
					difference( cut, el, tr, elfun, d, 0.5*step, half );
					half *= 4.0/3.0;
					half.Add( -1.0/3.0, fine );
					half -= derivative;
					check.worstTruncation = std::max( check.worstTruncation,
					                                  16.0/15.0*static_cast< double >( half.Norml2() )/jac.FNorm() );
				}

				mfem::Vector applied( el.GetDof() ), appliedNoEdge( el.GetDof() );
				jac.Mult( d, applied );
				jacNoEdge.Mult( d, appliedNoEdge );
				// Relative to the element's Jacobian, || J ||_F || d ||: an
				// element whose cut piece is a sliver responds little along d,
				// and its round-off over that response is not an error of J.
				double const scale = jac.FNorm();
				mfem::Vector error( derivative );
				error -= applied;
				check.worst = std::max( check.worst, error.Norml2()/scale );
				error = derivative;
				error -= appliedNoEdge;
				check.worstEdgeOff = std::max( check.worstEdgeOff, error.Norml2()/scale );

				// The fixed rule's own check on the same element, direction and
				// step: the instrument's floor, as the assembled check reads its
				// own on the fixed rule.
				mfem::DenseMatrix jacFixedHere;
				fixed.AssembleElementGrad( el, tr, elfun, jacFixedHere );
				difference( fixed, el, tr, elfun, d, step, fine );
				difference( fixed, el, tr, elfun, d, 2.0*step, coarse );
				derivative = fine;
				derivative *= 4.0/3.0;
				derivative.Add( -1.0/3.0, coarse );
				jacFixedHere.Mult( d, applied );
				error = derivative;
				error -= applied;
				// At j = 0 the fixed rule's Jacobian is zero (F is constant
				// inside), and so is its difference: there is no floor to read.
				if ( jacFixedHere.FNorm() > 0.0 )
					check.worstFixed = std::max( check.worstFixed,
					                             static_cast< double >( error.Norml2()/jacFixedHere.FNorm() ) );
			}
		}
		return check;
	}

	struct AssembledCheck
	{
		double worst = 0.0;
		double worstEdgeOff = 0.0;
		double worstRefined = 0.0;       ///< the same, the tangent refined against applyRetainedJacobian()
		bool edgeTermNothing = true;
		int classificationChanges = 0;   ///< elements whose cut changes within the step: the precondition
	};

	/// The perturbation of the seeded state: smooth, deterministic, off the
	/// bump, and zero on the Dirichlet dofs.
	double const perturbation = 0.01;

	/*
	 * WHAT PRODUCTION DIFFERENTIATES: THE NPC RESIDUAL R( q, psi, psihat ) AND
	 * THE JACOBIAN THE NPC NEWTON STEPS WITH. NPC is the only ordering, and its
	 * Newton runs no element-local non-linear solve; the condensed residual
	 * R( psihat ) does, and its undamped local Newton two-cycles across a
	 * classification switch (M-430), which is a property of that instrument
	 * and not of the operator. So: GradShafranovSolver::evaluateResidual(),
	 * mfem::MixedSystemNPCOperator's Mult on the whole state, differenced along d,
	 * and the Jacobian checked through its own factorisation:
	 * solveTangent( FD ) is -J^{-1} FD, which is -d to the check's accuracy
	 * when J is the derivative. Relative to |d|.
	 *
	 * WITH NO REFINEMENT PASS, AND THEN WITH IT. The factorisation alone is
	 * the NPC gradient; solveTangent()'s refinement passes apply the
	 * Jacobian through applyRetainedJacobian(), whose source slope is
	 * sourceTerm()'s plasma loop -- a consumer of EDGE-NEWTON-PLAN.md section
	 * 5.1, which reads the cut rule with the edge term -- so the refined
	 * tangent must reach the same floor. On the fixed rule's slope it refined
	 * towards the fixed rule's Jacobian.
	 *
	 * THE STEP IS 1e-4, THE SAME IN BOTH BUILDS, along the step actually
	 * taken: through J^{-1} the residual's round-off over the step is
	 * amplified by the operator's conditioning, and in double the fixed rule
	 * reads 6e-08 at 1e-5, 6e-09 at 1e-4 and 6e-10 at 1e-3 at k = 2 -- the
	 * floor falling as the step -- while the step's reach over the vertices
	 * (the precondition) grows with it: at 1e-3 one element of k = 2 changes
	 * its cut, at 3e-3 three (M-543).
	 *
	 * THE PRECONDITION: no element changes its cut within the step. An element
	 * the certificate calls inside on one side of the difference and cut on
	 * the other switches from the fixed rule to the cut rule, and the
	 * residual jumps by the fixed rule's quadrature error there -- round-off
	 * the difference divides by the step (theRuleSwitchJumpsByTheFixedRulesError).
	 * Checked on every element at x - h d, x and x + h d, with the classes and
	 * the cut elements' point counts, and a fixture that violates it fails
	 * loudly rather than reading a jump as a Jacobian error.
	 */
	AssembledCheck checkAssembled( int j, int k, int n, bool cut = true )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		auto const source = makeSource( j, 25.0 );
		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

		meq::GradShafranovSolver solver( mesh, k );
		solver.setSource( *source );
		solver.setBoundaryData( state );
		solver.setInitialGuess( state );
		solver.setCutPlasmaEdge( cut );
		solver.prepare();

		mfem::Vector at( solver.state() );
		int const size = at.Size();
		int const traceOffset = size - solver.reducedSolution().Size();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( traceOffset + essential[ i ] ) ] = true;
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += perturbation*std::sin( 1.7*i + 0.4 );

		double const step = 1.0e-4;
		int const directions = 4;

		// The classification on every element, from the potential block.
		mfem::FiniteElementSpace &potential = solver.potentialSpace();
		int const potentialOffset = solver.fluxSpace().GetVSize();
		meq::CutPlasmaEdge classifier;
		classifier.enabled = true;
		meq::SourceIntegrator certificate( *source );
		certificate.setCutPlasmaEdge( &classifier );
		certificate.buildCutTables( potential );
		auto classes = [ & ]( mfem::Vector const &x )
		{
			std::vector< std::pair< int, std::size_t > > out;
			mfem::Array< int > dofs;
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				potential.GetElementVDofs( e, dofs );
				mfem::Vector elfun( dofs.Size() );
				for ( int i = 0; i < dofs.Size(); ++i )
					elfun( i ) = x( potentialOffset + dofs[ i ] );
				meq::CutQuadrature< mfem::real_t > rule;
				int const c = static_cast< int >( certificate.cutElement( *potential.GetFE( e ), elfun, rule ) );
				out.emplace_back( c, rule.inside.size() + rule.outside.size() );
			}
			return out;
		};

		AssembledCheck check;
		std::vector< mfem::Vector > d( directions ), differences( directions );
		for ( int trial = 0; trial < directions; ++trial )
		{
			directionOf( trial, size, d[ static_cast< std::size_t >( trial ) ], &isEssential );
			auto const centre = classes( at );
			mfem::Vector &direction = d[ static_cast< std::size_t >( trial ) ];
			mfem::Vector forward, backward, plusState( at ), minusState( at );
			plusState.Add( step, direction );
			minusState.Add( -step, direction );
			auto const plus = classes( plusState );
			auto const minus = classes( minusState );
			for ( std::size_t e = 0; e < centre.size(); ++e )
				check.classificationChanges += ( plus[ e ] != centre[ e ] || minus[ e ] != centre[ e ] ) ? 1 : 0;
			solver.evaluateResidual( plusState, forward );
			solver.evaluateResidual( minusState, backward );
			mfem::Vector &difference = differences[ static_cast< std::size_t >( trial ) ];
			difference = forward;
			difference -= backward;
			difference /= 2.0*step;
			// The direction as the step actually took it.
			direction = plusState;
			direction -= minusState;
			direction /= 2.0*step;
		}

		// The control first, the Jacobian second, each by its own
		// factorisation at the same state.
		std::vector< mfem::Vector > tangentsOff( directions );
		solver.setCutPlasmaEdge( cut, 0.0 );
		for ( int trial = 0; trial < directions; ++trial )
		{
			mfem::Vector &tangent = tangentsOff[ static_cast< std::size_t >( trial ) ];
			solver.solveTangent( at, differences[ static_cast< std::size_t >( trial ) ], nullptr, tangent, 0 );
			mfem::Vector error( tangent );
			error += d[ static_cast< std::size_t >( trial ) ];
			check.worstEdgeOff = std::max( check.worstEdgeOff, static_cast< double >( error.Norml2() ) );
		}
		// The transport form's edge term, which [F] = 0 makes nothing.
		{
			meq::CutPlasmaEdge transport = solver.cutPlasmaEdge();
			transport.edgeWeight = 1.0;
			transport.ownDerivative = false;
			solver.setCutPlasmaEdge( transport );
			for ( int trial = 0; trial < directions; ++trial )
			{
				mfem::Vector tangent;
				solver.solveTangent( at, differences[ static_cast< std::size_t >( trial ) ], nullptr, tangent, 0 );
				for ( int i = 0; i < size; ++i )
					check.edgeTermNothing = check.edgeTermNothing
					                        && tangent( i ) == tangentsOff[ static_cast< std::size_t >( trial ) ]( i );
			}
		}
		solver.setCutPlasmaEdge( cut, 1.0 );
		for ( int trial = 0; trial < directions; ++trial )
		{
			mfem::Vector tangent;
			solver.solveTangent( at, differences[ static_cast< std::size_t >( trial ) ], nullptr, tangent, 0 );
			mfem::Vector error( tangent );
			error += d[ static_cast< std::size_t >( trial ) ];
			double const relative = error.Norml2();
			std::printf( "  %s, k = %d, cut rule %s: -J^{-1} of the NPC residual's central difference against "
			             "the direction, direction %d: %.3e\n", jName( j ), k, cut ? "on" : "off", trial, relative );
			check.worst = std::max( check.worst, relative );
			// The refined tangent in the first direction: its passes apply the
			// Jacobian on the cut rule's host loop, which is what costs.
			if ( trial == 0 )
			{
				mfem::Vector refined;
				solver.solveTangent( at, differences[ static_cast< std::size_t >( trial ) ], nullptr, refined );
				refined += d[ static_cast< std::size_t >( trial ) ];
				check.worstRefined = static_cast< double >( refined.Norml2() );
			}
		}
		std::printf( "  %s, k = %d, cut rule %s: the refined tangent against the direction, worst %.3e\n",
		             jName( j ), k, cut ? "on" : "off", check.worstRefined );
		std::printf( "  %s, k = %d: with the edge term off, %.3e; %d classification changes within the step\n",
		             jName( j ), k, check.worstEdgeOff, check.classificationChanges );
		std::fflush( stdout );
		return check;
	}
}

/// ONE ELEMENT AT A TIME, at k = 1, 2, 3: the cut element's Jacobian is the
/// derivative of its residual, the edge term included, and the control
/// without the edge term fails at j = 0.
///
/// ONE INSTRUMENT AND ONE BOUND IN BOTH BUILDS (M-543): the Richardson
/// difference at checkElements()'s step, against 3e-4. At j = 0 single reads
/// 4.9e-5 to 9.6e-5 and double 4.8e-5 to 9.3e-5 -- the difference's own
/// step^4 remainder, which the truncation estimate beside it reads to two
/// figures in double -- and at j = 1, 2 single 4.4e-6 to 5.2e-6, double
/// 1.1e-6 to 2.9e-6. At 3e-3 the remainder falls to 7.3e-7 in double and
/// single's rounding rises to 1.4e-4.
/// Printed beside it, as the instrument's floor and not asserted: the same
/// difference of the fixed rule on the uncut elements, where the integrand is
/// smooth and its Jacobian its residual's exact derivative, and the
/// difference's truncation on the cut elements. The edge term off reads
/// 0.61 to 0.95 at j = 0 in both builds, held to ten times the bound.
BOOST_AUTO_TEST_CASE( theCutElementsJacobianIsTheDerivativeOfItsResidual )
{
	double const bound = 3.0e-4;
	for ( int k : { 1, 2, 3 } )
	{
		ElementCheck checks[ 3 ];
		for ( int j : { 0, 1, 2 } )
			checks[ j ] = checkElements( j, k, 8 );
		std::printf( "  k = %d: the instrument's floor, the fixed rule on the uncut elements at j = 1, 2: %.3e, "
		             "%.3e\n", k, checks[ 1 ].worstUncut, checks[ 2 ].worstUncut );
		for ( int j : { 0, 1, 2 } )
		{
			ElementCheck const &check = checks[ j ];
			std::printf( "  %s, k = %d: %d cut elements, worst %.3e, edge term off %.3e, fixed rule on them %.3e; "
			             "the difference's truncation %.3e, the bound %.3e; the edge term %.3e of J\n", jName( j ), k,
			             check.cutElements, check.worst, check.worstEdgeOff, check.worstFixed, check.worstTruncation,
			             bound, check.edgeTermSize );
			std::fflush( stdout );
			BOOST_TEST( check.cutElements > 10, "the bump's edge cuts too few elements to test anything" );
			BOOST_TEST( check.worst < bound,
			            jName( j ) << ", k = " << k << ": the cut element's Jacobian differs from a central "
			            "difference of its residual by " << check.worst << " relative, against " << bound
			            << ". The cut rule's error moves with the interface (EDGE-NEWTON-PLAN.md section 4.2)" );
			BOOST_TEST( check.uncutIdentical,
			            jName( j ) << ", k = " << k << ": an element certified uncut no longer assembles "
			            "today's residual and Jacobian to the bit" );
			if ( j == 0 )
				BOOST_TEST( check.worstEdgeOff > 10.0*bound,
				            "k = " << k << ": with the edge term off the check is within ten times its bound, at "
				            << check.worstEdgeOff << " -- it cannot see the term" );
			else
				BOOST_TEST( check.edgeTermNothing,
				            jName( j ) << ", k = " << k << ": [F] is zero at the edge and the transport form's "
				            "edge term still moved the Jacobian" );
		}
	}
}

/// ASSEMBLED: the NPC residual's Jacobian -- what production's Newton steps
/// with -- against a central difference of that residual, with the control,
/// at k = 1, 2, 3 (checkAssembled() says how).
///
/// ONE BOUND IN BOTH BUILDS, 1e-3 of |d| (M-543). Double reads 1.9e-9 to
/// 1.1e-8, the residual's round-off over the step carried through J^{-1}, as
/// the fixed rule at j = 1 does (printed beside it, the instrument's floor);
/// the edge term off reads 0.41 to 0.58 at j = 0, held to ten times the bound.
///
/// SINGLE IS RED, AND THE INSTRUMENT IS WHY: the same rounding, eps |F|/h,
/// through the same conditioning reads 0.55 to 0.78, 2.0 to 2.6 and 4.5 to
/// 5.7 at k = 1, 2, 3 at this step, the fixed rule at j = 1 the same and
/// the edge term off no different, and falls only as the step
/// rises (1.0e-2 to 6.8e-2 at 1e-2), past where double's elements change
/// their cut. At k = 3 single changes four elements' cut even at 1e-4.
///
/// THE PRECONDITION, ASSERTED: no element changes its cut within the step,
/// which would put the fixed rule's quadrature error, divided by the step,
/// in the difference.
BOOST_AUTO_TEST_CASE( theAssembledJacobianIsTheDerivativeOfTheAssembledResidual )
{
	double const bound = 1.0e-3;
	for ( int k : { 1, 2, 3 } )
	{
		AssembledCheck const fixedRule = checkAssembled( 1, k, 8, false );
		std::printf( "  k = %d: the instrument's floor, the fixed rule at j = 1: %.3e, %d classification changes\n", k,
		             fixedRule.worst, fixedRule.classificationChanges );
		for ( int j : { 0, 1, 2 } )
		{
			AssembledCheck const check = checkAssembled( j, k, 8 );
			BOOST_TEST( check.classificationChanges == 0,
			            jName( j ) << ", k = " << k << ": " << check.classificationChanges
			            << " elements change their cut within the difference's step, so the difference "
			            "reads the rule switching and not the Jacobian: move the fixture" );
			BOOST_TEST( check.worst < bound,
			            jName( j ) << ", k = " << k << ": the NPC Jacobian differs from a central difference of the "
			            "NPC residual by " << check.worst << " relative, against " << bound );
			BOOST_TEST( check.worstRefined < bound,
			            jName( j ) << ", k = " << k << ": the tangent refined against applyRetainedJacobian() misses "
			            "the direction by " << check.worstRefined << ", against " << bound
			            << ": the retained linearisation's source slope is not the cut rule's Jacobian" );
			if ( j == 0 )
				BOOST_TEST( check.worstEdgeOff > 10.0*bound,
				            "k = " << k << ": with the edge term off the assembled check is within ten times its "
				            "bound, at " << check.worstEdgeOff << ": it cannot see the edge term" );
			else
				BOOST_TEST( check.edgeTermNothing,
				            jName( j ) << ", k = " << k << ": [F] is zero at the edge and the transport form's edge "
				            "term still moved the assembled Jacobian" );
		}
	}
}

/// THE RULE SWITCH: AN ELEMENT TAKEN ACROSS INSIDE <-> CUT JUMPS BY THE FIXED
/// RULE'S OWN QUADRATURE ERROR, AND NO MORE. CE-1 keeps today's rule on every
/// element the certificate calls uncut, to the bit; the cut rule's limit as
/// the edge leaves a vertex is the whole element integrated by the cut rule,
/// so the residual jumps there by the difference of the two rules on a smooth
/// integrand. It is asserted directly: an affine psi on one element, psi_b
/// moved by delta either side of its lowest vertex, against the reference
/// rule of degree 25, the highest MFEM tabulates, on the whole element.
/// delta is 100 epsilon, above R1's snap and far below the element's scale,
/// so the sliver the cut rule takes away is negligible; what moving psi_b by
/// 2 delta does to the integrand itself is a slope, measured on the reference
/// and allowed for. At j = 0 the fixed rule integrates F on the whole inside
/// element, and the cut rule's limit must match it.
BOOST_AUTO_TEST_CASE( theRuleSwitchJumpsByTheFixedRulesError )
{
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
	std::printf( "  %2s %s %12s %12s %12s %12s %12s\n", "k", "j", "|source|", "jump", "fixed error", "cut error",
	             "2 delta slope" );
	for ( int k : { 1, 2, 3 } )
	{
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		// An element near R = 1, z = 0.1, and an affine psi on it, which every
		// degree represents exactly, so its lowest value is at a vertex.
		mfem::Vector centre( 2 );
		centre( 0 ) = 1.02;
		centre( 1 ) = 0.11;
		mfem::Array< int > found;
		mfem::Array< mfem::IntegrationPoint > where;
		mfem::DenseMatrix points( 2, 1 );
		points( 0, 0 ) = centre( 0 );
		points( 1, 0 ) = centre( 1 );
		mesh.FindPoints( points, found, where );
		int const e = found[ 0 ];
		BOOST_TEST_REQUIRE( e >= 0 );
		mfem::FiniteElement const &el = *space.GetFE( e );
		mfem::IsoparametricTransformation tr;
		mesh.GetElementTransformation( e, &tr );
		auto affine = []( mfem::Vector const &x ) { return 0.3 + 0.8*( x( 0 ) - 1.0 ) + 0.5*x( 1 ); };
		mfem::FunctionCoefficient field( affine );
		mfem::Vector elfun( el.GetDof() );
		el.Project( field, tr, elfun );
		mfem::Array< int > vertices;
		mesh.GetElementVertices( e, vertices );
		double lowest = 1e300;
		for ( int v : vertices )
		{
			mfem::Vector x( mesh.GetVertex( v ), 2 );
			lowest = std::min( lowest, affine( x ) );
		}
		double const delta = 100.0*eps;
		for ( int j : { 0, 1, 2 } )
		{
			auto const source = makeSource( j );
			meq::CutPlasmaEdge on;
			on.enabled = true;
			// The cut rule's limit at round-off: the tight target's rule.
			on.accuracyTarget = 1e-12;
			// The rule switch on; a reference without it, the fixed rule and
			// its gate at degree 25.
			auto assemble = [ & ]( double boundary, int extraOrder, meq::CutClass *klass )
			{
				source->setNormalisation( 1.0, boundary );
				meq::SourceIntegrator integrator( *source, extraOrder );
				if ( klass )
				{
					integrator.setCutPlasmaEdge( &on );
					integrator.buildCutTables( space );
				}
				if ( klass )
				{
					meq::CutQuadrature< mfem::real_t > rule;
					*klass = integrator.cutElement( el, elfun, rule );
				}
				mfem::Vector r;
				integrator.AssembleElementVector( el, tr, elfun, r );
				return r;
			};
			meq::CutClass inside = meq::CutClass::Outside, cut = meq::CutClass::Outside;
			mfem::Vector const fixedRule = assemble( lowest - delta, 4, &inside );
			mfem::Vector const cutRule = assemble( lowest + delta, 4, &cut );
			// The highest tabulated triangle rule, degree 25: above it MFEM
			// falls back to Grundmann-Moller, whose negative weights lose
			// digits in double.
			int const referenceExtra = 25 - 2*k;
			mfem::Vector const reference = assemble( lowest - delta, referenceExtra, nullptr );
			// The reference on the cut side: the same high-degree rule, gated
			// at psi_b + delta, whose points the sliver holds none of. What
			// separates the two references is the integrand's own motion with
			// psi_b over 2 delta, a slope and not a jump.
			mfem::Vector const referenceCut = assemble( lowest + delta, referenceExtra, nullptr );
			BOOST_TEST_REQUIRE( ( inside == meq::CutClass::Inside ), "k = " << k << ", " << jName( j ) );
			BOOST_TEST_REQUIRE( ( cut == meq::CutClass::Cut ), "k = " << k << ", " << jName( j ) );
			double const size = reference.Norml2();
			mfem::Vector difference( cutRule );
			difference -= fixedRule;
			double const jump = difference.Norml2()/size;
			difference = fixedRule;
			difference -= reference;
			double const fixedError = difference.Norml2()/size;
			difference = cutRule;
			difference -= referenceCut;
			double const cutError = difference.Norml2()/size;
			difference = referenceCut;
			difference -= reference;
			double const slope = difference.Norml2()/size;
			std::printf( "  %2d %d %12.3e %12.3e %12.3e %12.3e %12.3e\n", k, j, size, jump, fixedError, cutError, slope );
			BOOST_TEST( jump <= fixedError + cutError + slope + 100.0*eps,
			            "k = " << k << ", " << jName( j ) << ": the switch jumps by " << jump << " relative, beyond "
			            "the two rules' errors " << fixedError << " and " << cutError );
			BOOST_TEST( cutError < 100.0*eps,
			            "k = " << k << ", " << jName( j ) << ": the cut rule's limit at the switch is " << cutError
			            << " relative from the whole element's integral" );
		}
	}
	std::fflush( stdout );
}

/// THE COST, printed and not asserted (a time is a measurement only on an
/// idle machine): the source's residual and Jacobian over every element with
/// the cut rule on against off, at j = 0, and per cut element.
BOOST_AUTO_TEST_CASE( theCutSourceCostsThisMuchAgainstTheFixedRule )
{
	std::printf( "  %2s %3s %6s %5s %10s %10s %10s %10s %8s %14s\n", "k", "n", "elems", "cut", "points",
	             "rule (us)", "fixed (ms)", "cut (ms)", "ratio", "per cut / uncut" );
	for ( int k : { 1, 2, 3 } )
		for ( int n : { 16, 32 } )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, n );
			mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
			mfem::FiniteElementSpace space( &mesh, &collection );
			auto const source = makeSource( 0 );
			meq::CutPlasmaEdge on;
			on.enabled = true;
			meq::SourceIntegrator cut( *source );
			cut.setCutPlasmaEdge( &on );
			cut.buildCutTables( space );
			meq::SourceIntegrator fixed( *source );
			mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

			std::vector< mfem::Vector > elfuns( static_cast< std::size_t >( mesh.GetNE() ) );
			int cutCount = 0;
			double points = 0.0;
			double ruleSeconds = 0.0;
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				mfem::IsoparametricTransformation tr;
				mesh.GetElementTransformation( e, &tr );
				elfuns[ static_cast< std::size_t >( e ) ].SetSize( space.GetFE( e )->GetDof() );
				space.GetFE( e )->Project( state, tr, elfuns[ static_cast< std::size_t >( e ) ] );
				meq::CutQuadrature< mfem::real_t > rule;
				auto const start = std::chrono::steady_clock::now();
				bool const isCut = cut.cutElement( *space.GetFE( e ), elfuns[ static_cast< std::size_t >( e ) ], rule )
				                   == meq::CutClass::Cut;
				if ( !isCut )
					continue;
				ruleSeconds += std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
				++cutCount;
				points += static_cast< double >( rule.inside.size() + rule.outside.size() );
			}
			auto sweep = [ & ]( meq::SourceIntegrator &integrator )
			{
				auto const start = std::chrono::steady_clock::now();
				int const repeats = 5;
				for ( int r = 0; r < repeats; ++r )
					for ( int e = 0; e < mesh.GetNE(); ++e )
					{
						mfem::IsoparametricTransformation tr;
						mesh.GetElementTransformation( e, &tr );
						mfem::Vector vector;
						mfem::DenseMatrix matrix;
						integrator.AssembleElementVector( *space.GetFE( e ), tr, elfuns[ static_cast< std::size_t >( e ) ], vector );
						integrator.AssembleElementGrad( *space.GetFE( e ), tr, elfuns[ static_cast< std::size_t >( e ) ], matrix );
					}
				return 1e3*std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count()/repeats;
			};
			double const fixedTime = sweep( fixed );
			double const cutTime = sweep( cut );
			double const perUncut = fixedTime/mesh.GetNE();
			double const perCut = ( cutTime - fixedTime )/cutCount + perUncut;
			std::printf( "  %2d %3d %6d %5d %10.0f %10.1f %10.2f %10.2f %8.2f %14.1f\n", k, n, mesh.GetNE(), cutCount,
			             points/cutCount, 1e6*ruleSeconds/cutCount, fixedTime, cutTime, cutTime/fixedTime,
			             perCut/perUncut );
		}
	std::fflush( stdout );
}

namespace
{
	/// What SourceIntegrator's rule is over the bump's cut elements at k = 2,
	/// n = 8, under @a settings: enough of it that changing any one parameter
	/// changes some figure.
	struct RuleTotals
	{
		int cutElements = 0;
		std::size_t volumePoints = 0;
		std::size_t surfacePoints = 0;
		double insideArea = 0.0;
		int deepest = 0;
		int interfaceRefinements = 0;
		// Per cut element, in element order: the order the rule was built at
		// (CutQuadrature::interfaceOrder), its R5 refinements, its volume
		// points and its inside area in reference measure.
		std::vector< int > order;
		std::vector< int > refinements;
		std::vector< std::size_t > points;
		std::vector< double > area;
	};

	RuleTotals ruleTotals( meq::CutPlasmaEdge settings, int extraOrder = 4, int degree = 2 )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
		mfem::L2_FECollection collection( degree, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		auto const source = makeSource( 0 );
		settings.enabled = true;
		meq::SourceIntegrator integrator( *source, extraOrder );
		integrator.setCutPlasmaEdge( &settings );
		integrator.buildCutTables( space );
		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );
		RuleTotals totals;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			mfem::Vector elfun( space.GetFE( e )->GetDof() );
			space.GetFE( e )->Project( state, tr, elfun );
			meq::CutQuadrature< mfem::real_t > rule;
			if ( integrator.cutElement( *space.GetFE( e ), elfun, rule ) != meq::CutClass::Cut )
				continue;
			++totals.cutElements;
			totals.volumePoints += rule.inside.size() + rule.outside.size();
			totals.surfacePoints += rule.surface.size();
			double area = 0.0;
			for ( auto const &point : rule.inside )
				area += static_cast< double >( point.weight );
			totals.insideArea += area;
			totals.deepest = std::max( totals.deepest, rule.counts.deepest );
			totals.interfaceRefinements += rule.counts.interfaceRefinements;
			totals.order.push_back( rule.interfaceOrder );
			totals.refinements.push_back( rule.counts.interfaceRefinements );
			totals.points.push_back( rule.inside.size() + rule.outside.size() );
			totals.area.push_back( area );
		}
		return totals;
	}
}

/// EVERY ORDER, DEPTH AND TOLERANCE OF THE RULE IS A PARAMETER
/// (EDGE-NEWTON-PLAN.md section 4.5), AND UNSET THEY FOLLOW THE ACCURACY
/// TARGET (CutRule.hpp, MEASUREMENTS.md M-599): R5's tolerance
/// 0.1 Target/( 2 sqrt( 2 ) ) above the precision's floor, the interface
/// order 1 at k = 1 and above it the order that reaches that tolerance, the
/// reference 2k + extraOrder where the floor binds, the volume degree the uncut rule's 2k + extraOrder whatever
/// the target, the depth from the precision. At a tight target -- 1e-12 --
/// R5 is at the precision's floor and m is M-429's 2k + extraOrder in both
/// builds. The Gauss count is what the tolerance asks of the volume degree
/// and m (meq::cutGaussPointsWithin()). Each key set to a value other
/// than its derived one changes the rule SourceIntegrator builds, so a
/// parameter nothing reads fails here; a given order with no given
/// tolerance loosens R5 to what that order reaches. The depth and R5 are
/// read at m = 2 under R5's floor, where R5 refines and the depth is spent.
/// The solver records them with the rule off, which is how the driver hands
/// the run file's over, and refuses a value the rule cannot take.
BOOST_AUTO_TEST_CASE( theCutRulesParametersAreDerivedAndEachIsRead )
{
	meq::CutRuleOptions< mfem::real_t > const precision = meq::CutRuleOptions< mfem::real_t >::defaults();
	double const eps = static_cast< double >( std::numeric_limits< mfem::real_t >::epsilon() );
	double const floor = std::max( 1e-12, 64.0*eps );
	BOOST_TEST( precision.maximumDepth == ( sizeof( mfem::real_t ) == sizeof( double ) ? 24 : 9 ) );
	BOOST_TEST( static_cast< double >( precision.interfaceTolerance ) == floor, boost::test_tools::tolerance( 1e-6 ) );
	meq::CutPlasmaEdge tight;
	tight.accuracyTarget = 1e-12;
	meq::CutPlasmaEdge loose;
	loose.accuracyTarget = 1e-3;
	for ( int k : { 1, 2, 3 } )
	{
		// The tight target: R5 at the precision's floor and the order that
		// reaches the target's share, M-429's 2k + extraOrder in both builds.
		meq::CutRuleOptions< mfem::real_t > const reference = meq::cutRuleOptions( tight, k, 4 );
		BOOST_TEST( reference.interfaceOrder == ( k == 1 ? 1 : 2*k + 4 ) );
		BOOST_TEST( reference.gaussPoints == meq::cutGaussPointsWithin( meq::cutVolumeDegreeFor( 2*k + 4, 1e-12 ),
		                                                                reference.interfaceOrder ) );
		BOOST_TEST( reference.interfaceTolerance == precision.interfaceTolerance );
		BOOST_TEST( reference.maximumDepth == precision.maximumDepth );
		if ( k > 1 )
			BOOST_TEST( meq::cutRuleOptions( tight, k, 6 ).interfaceOrder == 2*k + 6,
			            "the reference order does not follow the source rule's extra order" );
		// The default target and a loose one: the tolerance and the order follow.
		meq::CutRuleOptions< mfem::real_t > const derived = meq::cutRuleOptions( meq::CutPlasmaEdge{}, k, 4 );
		double const share = 0.1*meq::defaultAccuracyTarget/( 2.0*std::sqrt( 2.0 ) );
		double const tolerance = std::max( floor, share );
		BOOST_TEST( static_cast< double >( derived.interfaceTolerance ) == tolerance,
		            boost::test_tools::tolerance( 1e-6 ) );
		// The order from the tolerance, and the reference order where the
		// floor binds (single).
		BOOST_TEST( derived.interfaceOrder
		            == ( share < floor ? ( k == 1 ? 1 : 2*k + 4 ) : meq::cutInterfaceOrderFor( k, tolerance, 2*k + 4 ) ) );
		BOOST_TEST( derived.gaussPoints == meq::cutGaussPointsWithin( 2*k + 4, derived.interfaceOrder ),
		            "at the default target the volume rules are the neighbours'" );
		meq::CutRuleOptions< mfem::real_t > const coarse = meq::cutRuleOptions( loose, k, 4 );
		BOOST_TEST( coarse.interfaceTolerance > derived.interfaceTolerance );
		BOOST_TEST( coarse.interfaceOrder <= derived.interfaceOrder );
		BOOST_TEST( derived.interfaceOrder <= reference.interfaceOrder );
		BOOST_TEST( coarse.interfaceOrder >= k );
		std::printf( "  k = %d: m %d, %d, %d and Gauss points %d, %d, %d a direction at targets 1e-12, %.0e, 1e-3\n", k,
		             reference.interfaceOrder, derived.interfaceOrder, coarse.interfaceOrder, reference.gaussPoints,
		             derived.gaussPoints, coarse.gaussPoints, meq::defaultAccuracyTarget );
	}
	BOOST_TEST( meq::cutRuleOptions( meq::CutPlasmaEdge{}, 1, 4 ).interfaceOrder == 1,
	            "at k = 1 the level set is linear and m = 1 is exact" );
	// A given order with no given tolerance: R5 at what that order reaches.
	meq::CutPlasmaEdge orderOnly;
	orderOnly.interfaceOrder = 2;
	BOOST_TEST( static_cast< double >( meq::cutRuleOptions( orderOnly, 2, 4 ).interfaceTolerance )
	            == meq::cutInterfaceToleranceReached( 2, 2, 8 ), boost::test_tools::tolerance( 1e-6 ) );
	meq::CutPlasmaEdge badTarget;
	badTarget.accuracyTarget = 1.5;
	BOOST_CHECK_THROW( meq::cutRuleOptions( badTarget, 2, 4 ), std::invalid_argument );

	RuleTotals const base = ruleTotals( tight );
	RuleTotals const atTarget = ruleTotals( {} );
	RuleTotals const atLoose = ruleTotals( loose );
	std::printf( "  k = 2, the bump: %d cut; volume points %zu, %zu, %zu at targets 1e-12, %.0e, 1e-3; R5 refinements "
	             "%d, %d, %d; inside area %.15f, %.15f, %.15f\n", base.cutElements, base.volumePoints,
	             atTarget.volumePoints, atLoose.volumePoints, meq::defaultAccuracyTarget, base.interfaceRefinements,
	             atTarget.interfaceRefinements, atLoose.interfaceRefinements, base.insideArea, atTarget.insideArea,
	             atLoose.insideArea );
	BOOST_TEST_REQUIRE( base.cutElements > 10 );
	// Below the floor's target the tolerance, and so the construction, is the
	// floor's at both (single: 5e-7 and 1e-12 are the same rule); the loose
	// target reads it in both builds.
	if ( meq::cutInterfaceToleranceFor( meq::defaultAccuracyTarget, 0.0 ) > floor )
		BOOST_TEST( atTarget.volumePoints < base.volumePoints, "the target is read by nothing" );
	else
		BOOST_TEST( atTarget.volumePoints <= base.volumePoints );
	BOOST_TEST( atLoose.volumePoints < atTarget.volumePoints, "the target is read by nothing" );
	// The area of the plasma within the target's share at each target.
	BOOST_TEST( std::abs( atTarget.insideArea - base.insideArea ) <= 0.1*meq::defaultAccuracyTarget*base.insideArea );
	BOOST_TEST( std::abs( atLoose.insideArea - base.insideArea ) <= 0.1*1e-3*base.insideArea );

	meq::CutPlasmaEdge low = tight;
	low.interfaceOrder = 2;
	low.interfaceTolerance = floor;
	RuleTotals const lowOrder = ruleTotals( low );
	BOOST_TEST( lowOrder.volumePoints != base.volumePoints, "the interface order is read by nothing" );
	BOOST_TEST( lowOrder.interfaceRefinements > base.interfaceRefinements,
	            "a lower interface order leaves R5 more to refine" );
	BOOST_TEST( lowOrder.deepest > 0 );
	meq::CutPlasmaEdge lowAlone;
	lowAlone.interfaceOrder = 2;
	RuleTotals const movedWithOrder = ruleTotals( lowAlone );
	BOOST_TEST( movedWithOrder.interfaceRefinements < lowOrder.interfaceRefinements,
	            "R5's tolerance does not move with a given order" );

	// Two given degrees, each integrated exactly, on one interface order.
	meq::CutPlasmaEdge degree = tight;
	degree.volumeDegree = 3;
	meq::CutPlasmaEdge uncutDegree = tight;
	uncutDegree.volumeDegree = 8;
	std::size_t const atUncutDegree = ruleTotals( uncutDegree ).volumePoints;
	BOOST_TEST( ruleTotals( degree ).volumePoints < atUncutDegree, "the volume degree is read by nothing" );
	BOOST_TEST( atUncutDegree > base.volumePoints, "a given degree is not integrated exactly" );
	// The derived degree at the interface's order and tolerance held, since
	// a higher order leaves R5 fewer sub-elements to take points on.
	meq::CutPlasmaEdge held = tight;
	held.interfaceOrder = 8;
	held.interfaceTolerance = floor;
	BOOST_TEST( ruleTotals( held, 6 ).volumePoints > ruleTotals( held ).volumePoints,
	            "the derived volume degree does not follow the source rule's extra order" );

	meq::CutPlasmaEdge depth = low;
	depth.maximumDepth = 0;
	BOOST_TEST( ruleTotals( depth ).deepest == 0, "the depth is read by nothing" );

	meq::CutPlasmaEdge tolerance = low;
	tolerance.interfaceTolerance = std::numeric_limits< double >::infinity();
	RuleTotals const byTolerance = ruleTotals( tolerance );
	BOOST_TEST( lowOrder.interfaceRefinements > 0 );
	BOOST_TEST( byTolerance.interfaceRefinements == 0, "R5's tolerance is read by nothing" );
	BOOST_TEST( byTolerance.insideArea != lowOrder.insideArea );

	mfem::Mesh mesh = meq::tests::makeMesh( box, 2 );
	meq::GradShafranovSolver solver( mesh, 2 );
	meq::CutPlasmaEdge recorded;
	recorded.interfaceOrder = 3;
	recorded.volumeDegree = 5;
	recorded.maximumDepth = 7;
	recorded.interfaceTolerance = 1e-9;
	solver.setCutPlasmaEdge( recorded );
	BOOST_TEST( !solver.cutPlasmaEdge().enabled );
	BOOST_TEST( solver.cutPlasmaEdge().interfaceOrder.value_or( 0 ) == 3 );
	solver.setCutPlasmaEdge( false, 0.5 );
	BOOST_TEST( solver.cutPlasmaEdge().volumeDegree.value_or( 0 ) == 5,
	            "switching the rule dropped its parameters" );
	BOOST_TEST( solver.cutPlasmaEdge().maximumDepth.value_or( 0 ) == 7 );
	BOOST_TEST( solver.cutPlasmaEdge().interfaceTolerance.value_or( 0.0 ) == 1e-9 );
	auto refused = [ & ]( auto change )
	{
		meq::CutPlasmaEdge bad;
		change( bad );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( bad ), std::invalid_argument );
	};
	refused( []( meq::CutPlasmaEdge &bad ) { bad.interfaceOrder = 0; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.interfaceOrder = 17; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.volumeDegree = -1; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.maximumDepth = -1; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.interfaceTolerance = 0.0; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.edgeWeight = 2.0; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.accuracyTarget = 0.0; } );
	refused( []( meq::CutPlasmaEdge &bad ) { bad.xPointHessianColumnWeight = std::numeric_limits< double >::quiet_NaN(); } );
	BOOST_TEST( solver.cutPlasmaEdge().interfaceOrder.value_or( 0 ) == 3, "a refused setting was kept" );
}

/// THE ORDER LADDER (CutPlasmaEdge::orderLadder, MEASUREMENTS.md M-600):
/// each cut element takes the lowest interface order from k up that meets
/// the derived R5 tolerance on it without refining, and the derived order
/// where none does. The oracle is the fixed construction at each order and
/// the same tolerance, element by element: an element's ladder order is the
/// first at which that construction refines nothing, and its rule is that
/// construction's to the bit; an element no rung takes is the derived
/// rule's, refinements and all. On M-425's bump at k = 2 and 3, at the
/// default target, at 1e-9 and at 1e-12: where the derived tolerance is the
/// target's share some element climbs past k and some stays below the
/// derived order; where it is the precision's floor -- 1e-12, and every
/// target in single -- there is no ladder, every element at the derived
/// order. Each element's area is within its
/// R5 budget, 2 sqrt( 2 ) tau of the reference triangle's 1/2, of the tight
/// fixed construction's. The ladder off -- the default, set or not -- and a
/// given order are the fixed derived construction, and four threads building
/// at once agree with one to the bit. The ladder is set on by name in each
/// case that is about it.
BOOST_AUTO_TEST_CASE( theOrderLadderClimbsOnlyWhereR5WouldRefine )
{
	meq::CutPlasmaEdge tightFixed;
	tightFixed.accuracyTarget = 1e-12;
	tightFixed.orderLadder = false;
	double const floor = static_cast< double >( meq::CutRuleOptions< mfem::real_t >::defaults().interfaceTolerance );
	int laddered = 0;
	for ( int k : { 2, 3 } )
		for ( double target : { meq::defaultAccuracyTarget, 1e-9, 1e-12 } )
		{
			meq::CutPlasmaEdge ladder;
			ladder.accuracyTarget = target;
			ladder.orderLadder = true;
			meq::CutPlasmaEdge fixed = ladder;
			fixed.orderLadder = false;
			meq::CutRuleOptions< mfem::real_t > const derived = meq::cutRuleOptions( fixed, k, 4 );
			std::vector< meq::CutRuleOptions< mfem::real_t > > const rungs = meq::cutLadderOptions( ladder, k, 4 );
			// Where R5's floor binds, no ladder: a rung would be certified to
			// less than the target's share.
			bool const binds = meq::cutInterfaceToleranceFor( target, 0.0 ) < floor;
			BOOST_TEST_REQUIRE( rungs.size()
			                    == ( binds ? 0u : static_cast< std::size_t >( derived.interfaceOrder - k ) ) );
			laddered += binds ? 0 : 1;
			for ( std::size_t r = 0; r < rungs.size(); ++r )
			{
				BOOST_TEST( rungs[ r ].interfaceOrder == k + static_cast< int >( r ) );
				BOOST_TEST( rungs[ r ].interfaceTolerance == derived.interfaceTolerance );
				BOOST_TEST( rungs[ r ].maximumDepth == derived.maximumDepth );
				BOOST_TEST( rungs[ r ].gaussPoints <= derived.gaussPoints );
			}
			RuleTotals const climbed = ruleTotals( ladder, 4, k );
			RuleTotals const whole = ruleTotals( fixed, 4, k );
			RuleTotals const reference = ruleTotals( tightFixed, 4, k );
			BOOST_TEST_REQUIRE( climbed.cutElements > 10 );
			BOOST_TEST_REQUIRE( climbed.cutElements == whole.cutElements );
			BOOST_TEST_REQUIRE( climbed.cutElements == reference.cutElements );

			// The oracle: the fixed construction at each rung's order and the
			// derived tolerance.
			std::vector< RuleTotals > atOrder;
			for ( meq::CutRuleOptions< mfem::real_t > const &rung : rungs )
			{
				meq::CutPlasmaEdge given = fixed;
				given.interfaceOrder = rung.interfaceOrder;
				given.interfaceTolerance = static_cast< double >( derived.interfaceTolerance );
				atOrder.push_back( ruleTotals( given, 4, k ) );
			}
			std::map< int, int > histogram;
			int mismatches = 0;
			double worst = 0.0;
			double const budget = 2.0*std::sqrt( 2.0 )*static_cast< double >( derived.interfaceTolerance )*0.5;
			for ( int e = 0; e < climbed.cutElements; ++e )
			{
				std::size_t const i = static_cast< std::size_t >( e );
				int expected = derived.interfaceOrder;
				RuleTotals const *by = &whole;
				for ( RuleTotals const &rung : atOrder )
					if ( rung.refinements[ i ] == 0 )
					{
						expected = rung.order[ i ];
						by = &rung;
						break;
					}
				++histogram[ climbed.order[ i ] ];
				if ( climbed.order[ i ] != expected || climbed.points[ i ] != by->points[ i ]
				     || climbed.area[ i ] != by->area[ i ] || climbed.refinements[ i ] != by->refinements[ i ] )
					++mismatches;
				BOOST_TEST( whole.order[ i ] == derived.interfaceOrder );
				worst = std::max( worst, std::abs( climbed.area[ i ] - reference.area[ i ] )/budget );
			}
			std::printf( "  k = %d, target %.0e, tau %.2e, derived m %d: %d cut elements, by order", k, target,
			             static_cast< double >( derived.interfaceTolerance ), derived.interfaceOrder,
			             climbed.cutElements );
			for ( auto const &[ order, elements ] : histogram )
				std::printf( " %d:%d", order, elements );
			std::printf( "; volume points %zu laddered, %zu fixed; R5 refinements %d, %d; worst area over "
			             "budget %.3e\n", climbed.volumePoints, whole.volumePoints, climbed.interfaceRefinements,
			             whole.interfaceRefinements, worst );
			BOOST_TEST( mismatches == 0, "an element's ladder order or rule is not the fixed construction's" );
			BOOST_TEST( worst <= 1.0, "an element is outside its R5 budget" );
			BOOST_TEST( climbed.volumePoints <= whole.volumePoints );
			BOOST_TEST( climbed.interfaceRefinements <= whole.interfaceRefinements );
			if ( binds )
				BOOST_TEST( ( histogram.size() == 1 && histogram.begin()->first == derived.interfaceOrder ),
				            "the floor binds and yet an element left the derived order" );
			else
			{
				BOOST_TEST( histogram.rbegin()->first > k, "no element climbs" );
				BOOST_TEST( histogram.begin()->first < derived.interfaceOrder,
				            "no element takes a rung below the derived order" );
			}
		}
	// Double climbs at the default target and at 1e-9; single's floor binds
	// at every target.
	BOOST_TEST( laddered == ( floor == 1e-12 ? 4 : 0 ) );

	// Off, unset, and a given order: the fixed construction.
	meq::CutPlasmaEdge off;
	off.orderLadder = false;
	BOOST_TEST( meq::cutLadderOptions( off, 2, 4 ).empty() );
	BOOST_TEST( meq::cutLadderOptions( meq::CutPlasmaEdge{}, 2, 4 ).empty(), "an unset ladder climbs" );
	meq::CutPlasmaEdge given;
	given.orderLadder = true;
	given.interfaceOrder = 5;
	BOOST_TEST( meq::cutLadderOptions( given, 2, 4 ).empty() );
	meq::CutPlasmaEdge on;
	on.orderLadder = true;
	BOOST_TEST( meq::cutLadderOptions( on, 1, 4 ).empty(), "k = 1's derived order is its first" );
	RuleTotals const byGiven = ruleTotals( given );
	for ( int order : byGiven.order )
		BOOST_TEST( order == 5 );

	// Threads: four at once on one integrator, each to the bit the serial.
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, 8 );
		mfem::L2_FECollection collection( 2, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		auto const source = makeSource( 0 );
		meq::CutPlasmaEdge settings;
		settings.enabled = true;
		settings.accuracyTarget = 1e-9;
		settings.orderLadder = true;
		meq::SourceIntegrator integrator( *source, 4 );
		integrator.setCutPlasmaEdge( &settings );
		integrator.buildCutTables( space );
		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );
		std::vector< mfem::Vector > elfuns( static_cast< std::size_t >( mesh.GetNE() ) );
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			elfuns[ static_cast< std::size_t >( e ) ].SetSize( space.GetFE( e )->GetDof() );
			space.GetFE( e )->Project( state, tr, elfuns[ static_cast< std::size_t >( e ) ] );
		}
		auto sweep = [ & ]( std::vector< double > &into, int start )
		{
			into.assign( static_cast< std::size_t >( 2*mesh.GetNE() ), -1.0 );
			for ( int i = 0; i < mesh.GetNE(); ++i )
			{
				int const e = ( i + start ) % mesh.GetNE();
				meq::CutQuadrature< mfem::real_t > rule;
				if ( integrator.cutElement( *space.GetFE( e ), elfuns[ static_cast< std::size_t >( e ) ], rule )
				     != meq::CutClass::Cut )
					continue;
				double area = 0.0;
				for ( auto const &point : rule.inside )
					area += static_cast< double >( point.weight );
				into[ static_cast< std::size_t >( 2*e ) ] = area;
				into[ static_cast< std::size_t >( 2*e + 1 ) ] = rule.interfaceOrder;
			}
		};
		std::vector< double > serial;
		sweep( serial, 0 );
		std::vector< std::vector< double > > parallel( 4 );
		std::vector< std::thread > threads;
		for ( int t = 0; t < 4; ++t )
			threads.emplace_back( [ &, t ]() { sweep( parallel[ static_cast< std::size_t >( t ) ], 17*t ); } );
		for ( std::thread &thread : threads )
			thread.join();
		for ( std::vector< double > const &one : parallel )
			BOOST_TEST( ( one == serial ), "a thread's ladder is not the serial one's" );
	}
}

/// OFF BY DEFAULT: a solver nobody asked is unchanged.
BOOST_AUTO_TEST_CASE( theCutRuleIsOffByDefault )
{
	mfem::Mesh mesh = meq::tests::makeMesh( box, 2 );
	meq::GradShafranovSolver solver( mesh, 1 );
	BOOST_TEST( !solver.cutPlasmaEdge().enabled );
	BOOST_TEST( solver.cutPlasmaEdge().edgeWeight == 1.0 );
	BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true, 1.5 ), std::invalid_argument );
	BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true, -0.1 ), std::invalid_argument );
}

/// THE REFUSALS that need no Device: each case the cut rule does not yet
/// cover is refused, not integrated wrongly.
BOOST_AUTO_TEST_CASE( whatTheCutRuleDoesNotCoverIsRefused )
{
	mfem::Mesh mesh = meq::tests::makeMesh( box, 2 );
	mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

	// A source that does not admit it: the unnormalised MHD source.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		meq::MHDSource source( std::make_shared< PowerProfile >( 0.8, 0 ), std::make_shared< PowerProfile >( 0.5, 0 ) );
		solver.setSource( source );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::logic_error );
	}
	// A box support is taken: its two labels and its ends are CE-8's
	// (EDGE-NEWTON-PLAN.md section 1.9; MirrorBoxCutRule). Plane ends must
	// be mesh-aligned: on this 2 x 2 mesh |z| = 0.5 is, and 0.4 is straddled
	// by every element that reaches it, which is refused.
	for ( double const end : { 0.5, 0.4 } )
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		source->setPlasmaSupportShape( meq::PlasmaSupportShape::Box, end );
		solver.setSource( *source );
		if ( end == 0.5 )
			BOOST_CHECK_NO_THROW( solver.setCutPlasmaEdge( true ) );
		else
			BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::invalid_argument );
	}
	// The conductor split is taken: its level set is psi_p,h + I_r psi_c
	// (EDGE-NEWTON-PLAN.md section 1.2; PlasmaEdgeConvergence's
	// theConductorSplitSolvesOnTheCutRule).
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		meq::ConductorField const conductors;
		solver.setSource( *source );
		solver.setConductorField( conductors );
		BOOST_CHECK_NO_THROW( solver.setCutPlasmaEdge( true ) );
	}
	// A normalisation border is taken: its columns and rows carry their edge
	// parts (CE-3, CutBorderJacobian). So is a reaction-following tau, whose
	// face term reads each face point by the cut rule's classification of it
	// (MirrorBoxCutRule's following-tau cases), set before the rule or after
	// it, and so through the forms' build either way.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setSource( *source, 1.0 );
		BOOST_CHECK_NO_THROW( solver.setCutPlasmaEdge( true ) );
	}
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setSource( *source, 1.0 );
		solver.setTauFollowsReaction( 2.0 );
		BOOST_CHECK_NO_THROW( solver.setCutPlasmaEdge( true ) );
		solver.setBoundaryData( state );
		BOOST_CHECK_NO_THROW( solver.prepare() );
	}
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setCutPlasmaEdge( true );
		solver.setSource( *source, 1.0 );
		solver.setTauFollowsReaction( 2.0 );
		solver.setBoundaryData( state );
		BOOST_CHECK_NO_THROW( solver.prepare() );
	}
	// Except beside the X-point border, whose patch the cut rule reads by its
	// dividing line and the face term does not: refused whichever comes last.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setSource( *source, 1.0 );
		solver.setTauFollowsReaction( 2.0 );
		solver.setCutPlasmaEdge( true );
		BOOST_CHECK_THROW( solver.setXPointBoundary( 1.0, 0.0 ), std::logic_error );
	}
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setSource( *source, 1.0 );
		solver.setTauFollowsReaction( 2.0 );
		solver.setXPointBoundary( 1.0, 0.0 );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::logic_error );
	}
}

/// UNDER A DEVICE IT IS REFUSED WHERE ITS DEVICE ROUTE CANNOT TAKE IT,
/// LOUDLY: here a source with no POD form (a PowerProfile), whose elements
/// would be the element loop's on one host core, and in a build without
/// device kernels any source (CE-6, meq::DeviceCutRoute). LAST IN THE FILE,
/// since a Device is configured once per process and stays.
BOOST_AUTO_TEST_CASE( underADeviceTheCutRuleIsRefused )
{
	mfem::Device device( "debug" );
	BOOST_REQUIRE( mfem::Device::Allows( mfem::Backend::DEVICE_MASK ) );
	mfem::Mesh mesh = meq::tests::makeMesh( box, 2 );
	meq::GradShafranovSolver solver( mesh, 1 );
	auto const source = makeSource( 0 );
	solver.setSource( *source );
	try
	{
		solver.setCutPlasmaEdge( true );
		BOOST_ERROR( "the cut rule was switched on under a Device" );
	}
	catch ( std::logic_error const &refusal )
	{
		std::string const message = refusal.what();
		BOOST_TEST( message.find( "CE-6" ) != std::string::npos, "the refusal does not name CE-6: " << message );
	}
	BOOST_TEST( !solver.cutPlasmaEdge().enabled );

	// And beside a reaction-following tau, on a source the route can take:
	// the face term's reading of the cut rule is a host loop over the faces.
	// A build without device kernels refuses it first, for that reason.
	meq::GradShafranovSolver following( mesh, 1 );
	meq::NormalisedMHDSource pod( std::make_shared< meq::ConstantProfile >( 1.0 ),
	                              std::make_shared< meq::ConstantProfile >( 0.5 ), 1.0 );
	following.setSource( pod, 1.0 );
	following.setTauFollowsReaction( 2.0 );
	try
	{
		following.setCutPlasmaEdge( true );
		BOOST_ERROR( "the cut rule was switched on under a Device beside a reaction-following tau" );
	}
	catch ( std::logic_error const &refusal )
	{
		std::string const message = refusal.what();
		BOOST_TEST( ( message.find( "setTauFollowsReaction" ) != std::string::npos
		              || message.find( "without device kernels" ) != std::string::npos ),
		            "the refusal names neither the following tau nor the build: " << message );
	}
}




