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
//   * ASSEMBLED: the reduced operator's Jacobian against a central difference
//     of the reduced residual, NewtonConvergence's check, at its floor.
//   * THE CONTROL: the edge term switched off (theta_Gamma = 0) fails both at
//     j = 0 by O( 1 ). A check that cannot see the term would pass it.
//   * AT j >= 1 the jump [F] is zero, so the edge term is exactly nothing: the
//     Jacobian with it is the Jacobian without it, to the bit. And on every
//     element the certificate calls uncut, at every j, the residual and the
//     Jacobian are today's to the bit.
//   * THE REFUSALS: a Device (CE-6 is the device route), the conductor split,
//     a normalisation border, a box support, a source that does not admit it.

#define BOOST_TEST_MODULE CutSourceJacobian
#include <boost/test/unit_test.hpp>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "ConvergenceHarness.hpp"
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
		bool uncutIdentical = true;  ///< cut on against off on uncut elements, residual and Jacobian
		bool edgeTermNothing = true; ///< J with theta_Gamma = 1 against 0, bit for bit
	};

	/// AssembleElementGrad() against a central difference of
	/// AssembleElementVector(), on every element of an n x n mesh at degree k.
	ElementCheck checkElements( int j, int k, int n )
	{
		mfem::Mesh mesh = meq::tests::makeMesh( box, n );
		mfem::L2_FECollection collection( k, 2, mfem::BasisType::GaussLobatto );
		mfem::FiniteElementSpace space( &mesh, &collection );
		auto const source = makeSource( j );

		meq::CutPlasmaEdge on;
		on.enabled = true;
		meq::CutPlasmaEdge edgeOff = on;
		edgeOff.edgeWeight = 0.0;

		meq::SourceIntegrator cut( *source );
		cut.setCutPlasmaEdge( &on );
		cut.buildCutTables( space );
		meq::SourceIntegrator noEdge( *source );
		noEdge.setCutPlasmaEdge( &edgeOff );
		noEdge.buildCutTables( space );
		meq::SourceIntegrator fixed( *source );

		mfem::FunctionCoefficient state( []( mfem::Vector const &x ) { return bump( x( 0 ), x( 1 ) ); } );

		/*
		 * RICHARDSON-EXTRAPOLATED, BECAUSE ONE ELEMENT'S DIFFERENCE IS LIMITED
		 * BY ITS TRUNCATION. At a step of 1e-5 a plain central difference
		 * reads 4e-9 here at j = 0, and that is step^2 times the third
		 * derivative to three figures (3.7e-5 at 1e-3, 3.7e-7 at 1e-4), not
		 * the Jacobian. ( 4 D( h ) - D( 2h ) )/3 removes the step^2 term. Its
		 * step balances the step^4 truncation against the rule's own noise,
		 * R5's epsilon-scaled tolerance over the step: measured best at 1e-4
		 * in double and near 1e-2 in single, which eps^(1/4)/2 floored at
		 * 1e-4 gives both. What remains at j = 0 is R5's: the
		 * rule's error moves with the interface by about its tolerance, and
		 * the Jacobian is the exact cut integral's derivative, so the two
		 * differ by d eps/du (EDGE-NEWTON-PLAN.md section 4.2). It reads 7e-10
		 * at k = 3 at the shipped 1e-12, and 3e-11 at 64 eps (M-CE-1).
		 */
		double const step = std::max( 1.0e-4, 0.5*std::pow( static_cast< double >(
			std::numeric_limits< mfem::real_t >::epsilon() ), 0.25 ) );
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
			mfem::DenseMatrix jac, jacNoEdge, jacFixed;
			cut.AssembleElementVector( el, tr, elfun, r );
			cut.AssembleElementGrad( el, tr, elfun, jac );
			noEdge.AssembleElementGrad( el, tr, elfun, jacNoEdge );

			if ( !isCut )
			{
				fixed.AssembleElementVector( el, tr, elfun, rFixed );
				fixed.AssembleElementGrad( el, tr, elfun, jacFixed );
				for ( int i = 0; i < r.Size(); ++i )
					check.uncutIdentical = check.uncutIdentical && r( i ) == rFixed( i );
				for ( int i = 0; i < jac.Height()*jac.Width(); ++i )
					check.uncutIdentical = check.uncutIdentical && jac.GetData()[ i ] == jacFixed.GetData()[ i ];
				continue;
			}

			++check.cutElements;
			if ( j >= 1 )
				for ( int i = 0; i < jac.Height()*jac.Width(); ++i )
					check.edgeTermNothing = check.edgeTermNothing && jac.GetData()[ i ] == jacNoEdge.GetData()[ i ];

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
			}
		}
		return check;
	}

	struct AssembledCheck
	{
		double worst = 0.0;
		double worstEdgeOff = 0.0;
		bool edgeTermNothing = true;
	};

	/// NewtonConvergence's check, on the reduced operator of a solver with the
	/// cut rule on -- or off, for the fixture's own floor -- at a state seeded
	/// from the bump.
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

		mfem::Operator &residual = solver.reducedOperator();
		int const size = solver.reducedSolution().Size();
		std::vector< bool > isEssential( static_cast< std::size_t >( size ), false );
		mfem::Array< int > const &essential = solver.essentialTraceDofs();
		for ( int i = 0; i < essential.Size(); ++i )
			isEssential[ static_cast< std::size_t >( essential[ i ] ) ] = true;

		// The seeded trace, moved off the bump a little so nothing lines up.
		mfem::Vector at( solver.reducedSolution() );
		for ( int i = 0; i < size; ++i )
			if ( !isEssential[ static_cast< std::size_t >( i ) ] )
				at( i ) += 0.01*std::sin( 1.7*i + 0.4 );

		// The linearisation established before any residual, as
		// NewtonConvergence says why.
		residual.GetGradient( at );

		double const step = meq::tests::jacobianDifferenceStep( 1.0e-5 );
		int const directions = 4;
		std::vector< mfem::Vector > d( directions ), differences( directions );
		for ( int trial = 0; trial < directions; ++trial )
		{
			directionOf( trial, size, d[ static_cast< std::size_t >( trial ) ], &isEssential );
			mfem::Vector forward( size ), backward( size ), shifted( at );
			shifted.Add( step, d[ static_cast< std::size_t >( trial ) ] );
			residual.Mult( shifted, forward );
			shifted = at;
			shifted.Add( -step, d[ static_cast< std::size_t >( trial ) ] );
			residual.Mult( shifted, backward );
			mfem::Vector &difference = differences[ static_cast< std::size_t >( trial ) ];
			difference = forward;
			difference -= backward;
			difference /= 2.0*step;
		}

		/*
		 * The control first and the Jacobian second, both at `at` with no
		 * residual between them: each GetGradient() re-solves the element
		 * locals from where the last call left them, so two gradients taken
		 * back to back at one state see the same locals, and the comparison
		 * between them is of the edge term and nothing else.
		 */
		AssembledCheck check;
		std::vector< mfem::Vector > appliedOff( directions );
		solver.setCutPlasmaEdge( cut, 0.0 );
		{
			mfem::Operator &jacobian = residual.GetGradient( at );
			for ( int trial = 0; trial < directions; ++trial )
			{
				mfem::Vector &applied = appliedOff[ static_cast< std::size_t >( trial ) ];
				applied.SetSize( size );
				jacobian.Mult( d[ static_cast< std::size_t >( trial ) ], applied );
				mfem::Vector error( differences[ static_cast< std::size_t >( trial ) ] );
				error -= applied;
				check.worstEdgeOff = std::max( check.worstEdgeOff, static_cast< double >( error.Norml2()/applied.Norml2() ) );
			}
		}
		solver.setCutPlasmaEdge( cut, 1.0 );
		{
			mfem::Operator &jacobian = residual.GetGradient( at );
			for ( int trial = 0; trial < directions; ++trial )
			{
				mfem::Vector applied( size );
				jacobian.Mult( d[ static_cast< std::size_t >( trial ) ], applied );
				mfem::Vector error( differences[ static_cast< std::size_t >( trial ) ] );
				error -= applied;
				double const relative = error.Norml2()/applied.Norml2();
				std::printf( "  %s, k = %d, cut rule %s: assembled Jacobian vs central difference, "
				             "direction %d: %.3e\n", jName( j ), k, cut ? "on" : "off", trial, relative );
				check.worst = std::max( check.worst, relative );
				for ( int i = 0; i < size; ++i )
					check.edgeTermNothing = check.edgeTermNothing
					                        && applied( i ) == appliedOff[ static_cast< std::size_t >( trial ) ]( i );
			}
		}
		std::printf( "  %s, k = %d: with the edge term off, %.3e\n", jName( j ), k, check.worstEdgeOff );
		std::fflush( stdout );
		return check;
	}
}

/// ONE ELEMENT AT A TIME, at k = 1, 2, 3: the cut element's Jacobian is the
/// derivative of its residual, the edge term included, and the control
/// without the edge term fails at j = 0.
BOOST_AUTO_TEST_CASE( theCutElementsJacobianIsTheDerivativeOfItsResidual )
{
	double const tolerance = meq::tests::jacobianDifferenceTolerance( 1.0e-8 );
	for ( int j : { 0, 1, 2 } )
		for ( int k : { 1, 2, 3 } )
		{
			ElementCheck const check = checkElements( j, k, 8 );
			std::printf( "  %s, k = %d: %d cut elements, worst %.3e, edge term off %.3e\n", jName( j ), k,
			             check.cutElements, check.worst, check.worstEdgeOff );
			std::fflush( stdout );
			BOOST_TEST( check.cutElements > 10, "the bump's edge cuts too few elements to test anything" );
			BOOST_TEST( check.worst < tolerance,
			            jName( j ) << ", k = " << k << ": the cut element's Jacobian differs from a central "
			            "difference of its residual by " << check.worst << " relative" );
			BOOST_TEST( check.uncutIdentical,
			            jName( j ) << ", k = " << k << ": an element certified uncut no longer assembles "
			            "today's residual and Jacobian to the bit" );
			if ( j == 0 )
				BOOST_TEST( check.worstEdgeOff > 1.0e-2,
				            "k = " << k << ": with the edge term off the check still passes, at "
				            << check.worstEdgeOff << " -- it cannot see the term" );
			else
				BOOST_TEST( check.edgeTermNothing,
				            jName( j ) << ", k = " << k << ": [F] is zero at the edge and the edge term "
				            "still moved the Jacobian" );
		}
}

/// ASSEMBLED: the reduced operator's Jacobian against a central difference of
/// the reduced residual, as NewtonConvergence checks Example 5, with the
/// control.
///
/// AT THE FIXTURE'S OWN FLOOR, WHICH IS MEASURED AND NOT ASSUMED. The floor of
/// this difference is the element-local solves' round-off over the step, the
/// same with the rule on or off: it is read here on the fixed rule at j = 1,
/// where the residual is C^1 and the fixed rule's Jacobian is its exact
/// derivative, and the cut rule is held to it at every j. A wrong edge term
/// is far above it: leaving it out entirely moves the check by 5.5e-03
/// against a floor of 6e-10 (M-CE-1).
BOOST_AUTO_TEST_CASE( theAssembledJacobianIsTheDerivativeOfTheAssembledResidual )
{
	double const tolerance = meq::tests::jacobianDifferenceTolerance( 1.0e-8 );
	double const floor = checkAssembled( 1, 2, 8, false ).worst;
	std::printf( "  the fixture's floor, the fixed rule at j = 1: %.3e\n", floor );
	// In double the instrument is the existing check's; in single this
	// fixture's element-local solves stall at round-off, and the floor is
	// above a plain difference's tolerance on the fixed rule too. The cut rule
	// is held to the floor in both.
	if ( sizeof( mfem::real_t ) == sizeof( double ) )
		BOOST_TEST( floor < tolerance );
	else if ( !( floor < tolerance ) )
		std::printf( "  single: the fixture's floor %.3e is above a plain difference's tolerance %.3e; "
		             "the cut rule is held to the floor\n", floor, tolerance );
	double const bound = 3.0*floor;
	for ( int j : { 0, 1, 2 } )
	{
		AssembledCheck const check = checkAssembled( j, 2, 8 );
		BOOST_TEST( check.worst < bound,
		            jName( j ) << ": the assembled Jacobian differs from a central difference of the "
		            "assembled residual by " << check.worst << " relative, against the fixture's floor "
		            << floor );
		if ( j == 0 )
			BOOST_TEST( check.worstEdgeOff > 2.0*bound,
			            "with the edge term off the assembled check is within twice its bound, at "
			            << check.worstEdgeOff << ": it cannot see the edge term" );
		else
			BOOST_TEST( check.edgeTermNothing,
			            jName( j ) << ": [F] is zero at the edge and the edge term still moved the "
			            "assembled Jacobian" );
	}
}

/// THE COST, printed and not asserted (a time is a measurement only on an
/// idle machine): the source's residual and Jacobian over every element with
/// the cut rule on against off, at j = 0, and per cut element.
BOOST_AUTO_TEST_CASE( theCutSourceCostsThisMuchAgainstTheFixedRule )
{
	std::printf( "  %2s %3s %6s %5s %12s %12s %12s %14s\n", "k", "n", "elems", "cut", "fixed (ms)",
	             "cut (ms)", "ratio", "per cut / uncut" );
	for ( int k : { 2, 3 } )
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
			for ( int e = 0; e < mesh.GetNE(); ++e )
			{
				mfem::IsoparametricTransformation tr;
				mesh.GetElementTransformation( e, &tr );
				elfuns[ static_cast< std::size_t >( e ) ].SetSize( space.GetFE( e )->GetDof() );
				space.GetFE( e )->Project( state, tr, elfuns[ static_cast< std::size_t >( e ) ] );
				meq::CutQuadrature< mfem::real_t > rule;
				cutCount += cut.cutElement( *space.GetFE( e ), elfuns[ static_cast< std::size_t >( e ) ], rule )
				            == meq::CutClass::Cut;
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
			std::printf( "  %2d %3d %6d %5d %12.2f %12.2f %12.2f %14.1f\n", k, n, mesh.GetNE(), cutCount,
			             fixedTime, cutTime, cutTime/fixedTime, perCut/perUncut );
		}
	std::fflush( stdout );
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
	// A box support.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		source->setPlasmaSupportShape( meq::PlasmaSupportShape::Box, 0.4 );
		solver.setSource( *source );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::logic_error );
	}
	// The conductor split: its level set is CE-3's interpolant.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		meq::ConductorField const conductors;
		solver.setSource( *source );
		solver.setConductorField( conductors );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::logic_error );
	}
	// A normalisation border: CE-3 assembles its edge parts.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setSource( *source, 1.0 );
		BOOST_CHECK_THROW( solver.setCutPlasmaEdge( true ), std::logic_error );
	}
	// And switched on first, the border refused when the forms are built.
	{
		meq::GradShafranovSolver solver( mesh, 1 );
		auto const source = makeSource( 0 );
		solver.setCutPlasmaEdge( true );
		solver.setSource( *source, 1.0 );
		solver.setBoundaryData( state );
		BOOST_CHECK_THROW( solver.prepare(), std::logic_error );
	}
}

/// UNDER A DEVICE IT IS REFUSED, LOUDLY: the cut elements are a host loop
/// until CE-6's kernels. LAST IN THE FILE, since a Device is configured once
/// per process and stays.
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
}
