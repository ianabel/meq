#define BOOST_TEST_MODULE InnerSolveStall
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <memory>
#include <random>
#include <vector>

#include "mfem.hpp"

#include "meq/ContinuousField.hpp"
#include "meq/CriticalPoints.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/SafetyFactor.hpp"
#include "meq/SafetyFactorTangent.hpp"
#include "meq/Source.hpp"

#include "SourceTree.hpp"

/*
 * THE BORDERED INNER NEWTON REACHES A SHARP g g' NEAR THE AXIS FROM ITS
 * NEIGHBOUR, AS CONTINUATION DOES (MEASUREMENTS.md M-398, M-IS-1).
 *
 * The q-driven box at level 0, k = 2, g^2 the closed form of
 * QDrivenConsistency at the loop's own knots (meq::toroidalKnotCount()). The
 * innermost knot, Psi_N = 0.0083, alone raised by 0.3%: the end cubic carries
 * that onto the axis as g g' from 1.16 to 1.94. Four quarter steps of
 * continuation reach the equilibrium; the warm Newton from the closed form's
 * own must too, within 15 iterations.
 *
 * Two mechanisms stalled it, each measured (M-IS-1). Past the axis the end
 * piece's cubic, steep with the innermost knot's spacing, made the trials
 * orders worse than Newton's model, and the iteration settled on a point of
 * small residual twice as far from the answer as its start; gg' is the end
 * piece's tangent line there now (EndPieceSplineProfile's right limit). And
 * the axis row without its envelope term converges the constraint linearly,
 * 0.13 a step; AxisRow::Adaptive carries the term once a full step has cut
 * the residual tenfold. It converges in 9.
 *
 * Not the axis on a face row, which was suspected (M-392) and is falsified:
 * smooth changes of g g' that move the axis across the z = 0 row converge in
 * 5 or 6 iterations on this mesh as on one moved off it (M-398).
 */
namespace
{
	double closedGSquared( double psi )
	{
		return 2.2*2.2 + ( std::exp( 2.0*psi ) - 1.0 )/( std::exp( 2.0 ) - 1.0 );
	}

	struct Box
	{
		std::unique_ptr<mfem::Mesh> mesh;
		std::unique_ptr<meq::NormalisedMHDSource> source;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		mfem::ConstantCoefficient zero{ 0.0 };
		std::unique_ptr<mfem::FunctionCoefficient> guess;
		mfem::Vector warm;

		explicit Box( std::shared_ptr<meq::Profile const> ggPrime, bool limited = false,
		              bool continuousAxis = false )
		{
			mesh = std::make_unique<mfem::Mesh>( mfem::Mesh::MakeCartesian2D(
				8, 8, mfem::Element::TRIANGLE, false, 0.8, 1.2 ) );
			mesh->Transform( []( mfem::Vector const &in, mfem::Vector &out )
			{
				out = in;
				out( 0 ) += 0.6;
				out( 1 ) -= 0.6;
			} );
			auto pPrime = std::make_shared<meq::SplineProfile const>(
				meq::SplineProfile::fromFile( meq::test::sourcePath( "examples/q-driven-pprime.dat" ) ) );
			source = std::make_unique<meq::NormalisedMHDSource>( pPrime, ggPrime, 0.3, 1.0 );
			solver = std::make_unique<meq::GradShafranovSolver>( *mesh, 2 );
			guess = std::make_unique<mfem::FunctionCoefficient>( []( mfem::Vector const &x )
			{
				return 0.3*std::sin( M_PI*( x( 0 ) - 0.6 )/0.8 )*std::sin( M_PI*( x( 1 ) + 0.6 )/1.2 );
			} );
			solver->setSource( *source, 0.3 );
			solver->setBoundaryData( zero );
			// QDrivenConsistency's limited box: psi_bnd pinned at ( 1.3, 0 ).
			if ( limited )
				solver->setBoundaryFluxPoint( 1.3, 0.0 );
			solver->setInitialGuess( *guess );
			solver->setNewtonControl( 1.0e-12, 1.0e-14, 60 );
			solver->setContinuousAxis( continuousAxis );
		}

		bool solve( std::shared_ptr<meq::Profile const> ggPrime )
		{
			source->setGGPrime( std::move( ggPrime ) );
			if ( warm.Size() > 0 )
				solver->setInitialState( warm, {} );
			try
			{
				solver->solve();
			}
			catch ( std::exception const &error )
			{
				std::printf( "    the solve refused: %s\n", error.what() );
				return false;
			}
			warm = solver->state();
			return true;
		}
	};
}

namespace
{
	/// The closed form's g^2 at the box's own knots, the innermost knot
	/// scaled by @a factor, as the source's g g'.
	std::shared_ptr<meq::Profile const> innerKnotScaled( double factor )
	{
		mfem::Mesh probe = mfem::Mesh::MakeCartesian2D( 8, 8, mfem::Element::TRIANGLE, false, 0.8, 1.2 );
		std::size_t const knots = meq::toroidalKnotCount( meq::plasmaCells( probe ), 2 );
		meq::ToroidalFieldSpline spline( meq::toroidalKnotLabels( knots ) );
		std::vector<double> values;
		for ( double label : spline.labels() )
			values.push_back( closedGSquared( 1.0 - label ) );
		values[ 0 ] *= factor;
		spline.setValues( values );
		return spline.ggPrime();
	}
}

BOOST_AUTO_TEST_CASE( aWarmSolveReachesWhatContinuationReaches )
{
	auto with = []( double factor ) { return innerKnotScaled( factor ); };
	double const factor = 1.003;

	// The precondition: the equilibrium exists, reached by continuation.
	Box path( with( 1.0 ) );
	BOOST_TEST_REQUIRE( path.solve( with( 1.0 ) ) );
	bool reached = true;
	for ( int k = 1; k <= 4 && reached; ++k )
		reached = path.solve( with( 1.0 + ( factor - 1.0 )*k/4.0 ) );
	BOOST_TEST_REQUIRE( reached, "continuation does not reach the profile either, so this case "
	                             "is not the stall it is about" );

	Box warm( with( 1.0 ) );
	BOOST_TEST_REQUIRE( warm.solve( with( 1.0 ) ) );
	bool const solved = warm.solve( with( factor ) );
	int const iterations = warm.solver->newtonIterations();
	std::printf( "\n  THE INNERMOST KNOT x %.3f, g g' on the axis %.3f: warm Newton %s in %d iterations\n",
	             factor, ( *with( factor ) )( 1.0 ), solved ? "converged" : "did not converge", iterations );
	BOOST_TEST( ( solved && iterations <= 15 ),
		"the warm bordered Newton " << ( solved ? "converged" : "did not converge" ) << " in "
		<< iterations << " iterations from its neighbour's equilibrium, where four quarter steps "
		"of continuation reach the answer: a stall on a sharp g g' near the axis -- the end piece "
		"read past the axis, or the axis row without its envelope term (MEASUREMENTS.md M-IS-1)" );
}

/*
 * ONE g g', ONE EQUILIBRIUM, WHATEVER THE START (MEASUREMENTS.md M-IS-5,
 * M-CA-1).
 *
 * The limited box of QDrivenConsistency: the box above with psi_bnd pinned at
 * ( 1.3, 0 ). Its magnetic axis sits on the z = 0 row of faces, where q_h is
 * discontinuous. Located as a root of q_h, each neighbouring element's
 * polynomial has a root of its own and the constraint can close on either: in
 * single, gg' within 1e-5 gave psi_ax = 0.19985 or 0.20044 by the warm start.
 * Located on the continuous pair (GradShafranovSolver::setContinuousAxis()),
 * the root is one point. One g g' is solved from five starts -- the cold
 * guess and the equilibria of the innermost knot moved by -0.1%, -0.05%,
 * +0.04% and +0.08%, starts the continuous axis reaches; nearer +0.1% the
 * branch folds under either axis (M-CA-2) -- and psi_ax must agree to 1e-5
 * relative, far inside the 3e-3 gap of M-IS-5's two branches. The q_h axis is
 * run as the control and printed.
 */
BOOST_AUTO_TEST_CASE( oneProfileHasOneAxisFromEveryStart )
{
	std::vector<double> const starts{ 0.0, 0.999, 0.9995, 1.0004, 1.0008 };
	double spread[ 2 ] = { 0.0, 0.0 };
	for ( bool continuous : { false, true } )
	{
		std::vector<double> axes;
		std::printf( "\n  THE LIMITED BOX, ONE g g', FIVE STARTS, the axis a root of %s\n",
		             continuous ? "q~_h" : "q_h (the control)" );
		std::printf( "    %10s %20s %12s %12s %6s\n", "start", "psi_ax", "R_ax", "z_ax", "its" );
		for ( double start : starts )
		{
			Box box( innerKnotScaled( 1.0 ), true, continuous );
			if ( start > 0.0 && !box.solve( innerKnotScaled( start ) ) )
			{
				std::printf( "    %10.4f: the start does not solve, skipped\n", start );
				continue;
			}
			if ( !box.solve( innerKnotScaled( 1.0 ) ) || !box.solver->axisWasLocated() )
			{
				std::printf( "    %10.4f: the base does not solve from it\n", start );
				axes.push_back( std::numeric_limits<double>::quiet_NaN() );
				continue;
			}
			axes.push_back( box.solver->psiAxis() );
			std::printf( "    %10.4f %20.12e %12.8f %12.3e %6d\n", start, box.solver->psiAxis(),
			             box.solver->axisR(), box.solver->axisZ(), box.solver->newtonIterations() );
		}
		double low = std::numeric_limits<double>::infinity(), high = -low;
		for ( double a : axes )
		{
			low = std::min( low, a );
			high = std::max( high, a );
		}
		bool const allSolved = std::all_of( axes.begin(), axes.end(), []( double a ) { return std::isfinite( a ); } );
		spread[ continuous ? 1 : 0 ] = allSolved ? ( high - low )/std::abs( high ) : std::nan( "" );
		std::printf( "    psi_ax spread %.3e relative over %zu starts\n", spread[ continuous ? 1 : 0 ], axes.size() );
		if ( continuous )
		{
			BOOST_TEST( axes.size() >= 4, "fewer than four starts solve, so the case measures nothing" );
			BOOST_TEST( allSolved, "the base profile does not solve from every start that solves its own" );
			BOOST_TEST( spread[ 1 ] < 1.0e-5,
				"one g g' reaches psi_ax " << low << " to " << high << " ( " << spread[ 1 ] << " relative ) "
				"by the start: the inner problem is two-valued. On the continuous pair the located axis is a "
				"root of q~_h, which is one point (MEASUREMENTS.md M-IS-5, M-CA-1)" );
		}
	}
}

/*
 * THE LOCATED AXIS'S ROW IS THE DERIVATIVE OF ITS CONSTRAINT (M-CA-1).
 *
 * G = psi_ax - psi~_h( x* ) - psi_c( x* ), x* a root of q~_h + q_c, the
 * continuous pair of the unknown (meq::StateInterpolant). The row the solve
 * borders with, GradShafranovSolver::continuousAxisRow(), is the pull-back of
 * dpsi~_h( x* )/du through the interpolant's transpose, the envelope half
 * included; against a central difference of psi~_h( x*( u + t d ) ) along a
 * random direction, x* re-rooted on the same element's polynomials at each
 * step, the two must agree to the difference's own accuracy.
 */
BOOST_AUTO_TEST_CASE( theAxisRowIsTheDerivativeOfItsConstraint )
{
	Box box( innerKnotScaled( 1.0 ), true, true );
	BOOST_TEST_REQUIRE( box.solve( innerKnotScaled( 1.0 ) ) );
	meq::GradShafranovSolver const &solver = *box.solver;
	meq::StateInterpolant const &pair = solver.stateInterpolant();
	mfem::Vector const state( solver.state() );

	std::unique_ptr<mfem::GridFunction> const flux = solver.continuousAxisFlux();
	meq::CriticalPointFinder const finder( solver, *flux );
	meq::CriticalPoint axis;
	BOOST_TEST_REQUIRE( finder.tryFindCriticalPointFrom( solver.axisR(), solver.axisZ(),
	                                                     meq::AxisSense::Maximum, axis ) );
	mfem::IntegrationPoint const reference = axis.referencePoint();

	mfem::Vector continuous;
	pair.apply( state, continuous, false );
	double value = 0.0;
	std::vector<int> valueIndex, envelopeIndex;
	std::vector<double> valueWeight, envelopeWeight;
	solver.continuousAxisRow( continuous, axis.element, reference, axis.radius, axis.z, true, false, value,
	                          valueIndex, valueWeight, envelopeIndex, envelopeWeight );
	BOOST_TEST_REQUIRE( !envelopeIndex.empty() );

	// psi~_h at the root of the perturbed pair, Newton in reference coordinates
	// on the axis element's own polynomials.
	mfem::Mesh &mesh = *solver.potential().FESpace()->GetMesh();
	auto rootValue = [ & ]( mfem::Vector const &u )
	{
		mfem::Vector c;
		pair.apply( u, c, false );
		mfem::IntegrationPoint ip = reference;
		mfem::IsoparametricTransformation transform;
		mesh.GetElementTransformation( axis.element, &transform );
		double at[ 9 ];
		for ( int iteration = 0; iteration < 50; ++iteration )
		{
			pair.pointValues( c, axis.element, ip, at, false );
			transform.SetIntPoint( &ip );
			mfem::DenseMatrix const &jacobian = transform.Jacobian();
			// d q/d xi = ( d q/d x )( d x/d xi )
			double g[ 2 ][ 2 ];
			for ( int i = 0; i < 2; ++i )
				for ( int j = 0; j < 2; ++j )
					g[ i ][ j ] = at[ 5 + 2*i ]*jacobian( 0, j ) + at[ 6 + 2*i ]*jacobian( 1, j );
			double const det = g[ 0 ][ 0 ]*g[ 1 ][ 1 ] - g[ 0 ][ 1 ]*g[ 1 ][ 0 ];
			double const dx = ( g[ 1 ][ 1 ]*at[ 3 ] - g[ 0 ][ 1 ]*at[ 4 ] )/det;
			double const dy = ( -g[ 1 ][ 0 ]*at[ 3 ] + g[ 0 ][ 0 ]*at[ 4 ] )/det;
			ip.x -= dx;
			ip.y -= dy;
			if ( std::hypot( dx, dy ) < 1.0e-15 )
				break;
		}
		pair.pointValues( c, axis.element, ip, at, false );
		return at[ 0 ];
	};
	// THE DIFFERENCE NEEDS DOUBLE: in single the constraint's own rounding,
	// 2e-7 of psi_ax, is the size of a difference at the steps below, so the
	// table is printed and not asserted (SafetyFactorSolver's
	// theShapeDerivativeIsTheDifferencedExtraction does the same, M-406).
	bool const asserted = std::numeric_limits<mfem::real_t>::epsilon() < 1.0e-10;
	if ( asserted )
		BOOST_TEST( std::abs( rootValue( state ) - value ) < 1.0e-12 );

	std::mt19937 generator( 20261110u );
	std::normal_distribution<double> normal( 0.0, 1.0 );
	mfem::Vector direction( state.Size() );
	for ( int i = 0; i < direction.Size(); ++i )
		direction( i ) = normal( generator );
	direction *= state.Normlinf()/direction.Normlinf();

	double row = 0.0, valueOnly = 0.0;
	for ( std::size_t i = 0; i < valueIndex.size(); ++i )
		valueOnly += valueWeight[ i ]*direction( valueIndex[ i ] );
	row = valueOnly;
	for ( std::size_t i = 0; i < envelopeIndex.size(); ++i )
		row += envelopeWeight[ i ]*direction( envelopeIndex[ i ] );

	std::printf( "\n  THE AXIS ROW AGAINST A CENTRAL DIFFERENCE OF ITS CONSTRAINT\n" );
	std::printf( "    %10s %16s %16s %12s\n", "step", "difference", "row", "relative" );
	double best = 1.0;
	for ( double t : { 1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6 } )
	{
		mfem::Vector plus( state ), minus( state );
		plus.Add( t, direction );
		minus.Add( -t, direction );
		double const difference = -( rootValue( plus ) - rootValue( minus ) )/( 2.0*t );
		double const relative = std::abs( difference - row )/std::abs( row );
		best = std::min( best, relative );
		std::printf( "    %10.1e %16.9e %16.9e %12.3e\n", t, difference, row, relative );
	}
	std::printf( "    the value half alone: %.9e\n", valueOnly );
	if ( !asserted )
	{
		std::printf( "  (single: the differences are rounding-dominated; not asserted)\n" );
		return;
	}
	BOOST_TEST( best < 1.0e-6,
		"the located axis's row differs from a central difference of its own constraint by "
		<< best << " relative at best: the pull-back through the interpolant's transpose, or the "
		"envelope half, describes a different function (GradShafranovSolver::continuousAxisRow())" );
}

