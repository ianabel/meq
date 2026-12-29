#define BOOST_TEST_MODULE PressureCutRule
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <vector>

#include "mfem.hpp"

#include "ReproducibleTrace.hpp"

#include "meq/ConductorField.hpp"
#include "meq/CutRule.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/PressureSource.hpp"

#include "analytic/TwoLabelPressure.hpp"
#include "convergence/ConvergenceHarness.hpp"

/*
 * AN EQUILIBRIUM POSED BY ONE PRESSURE FUNCTION ON THE EXACT CUT RULE,
 * ANISOTROPY-PLAN.md AN-7c: a box between two labels at which Delta and F both
 * jump, against tests/analytic/TwoLabelPressure.hpp's closed form.
 */
namespace
{
	using meq::PressureSource;
	using meq::tests::TwoLabelPressure;

	meq::tests::Rectangle const box{ 0.5, 1.5, -0.5, 0.5 };

	/// A mesh line of every n = 8 2^l mesh of the box, beyond the annulus.
	double const throat = 0.375;

	/// The electrode and the limiter: on the solution's inner and outer label,
	/// off the mesh's lines.
	double const labelAngle = 0.7;

	/// psi_h's and q_h's L2 errors, on a rule exact for both labels: a cut
	/// rule on the product of the two circles' level sets, so that each piece's
	/// integrand is smooth across neither kink. And q_h's over the elements that
	/// lie farther than @a away from both labels.
	double const away = 0.04;
	struct Errors
	{
		double psi = 0.0, flux = 0.0, farFlux = 0.0;
	};

	Errors errorsOf( meq::GradShafranovSolver const &solver, TwoLabelPressure const &eq, meq::ConductorField const *conductors )
	{
		mfem::Mesh &mesh = *solver.potential().FESpace()->GetMesh();
		double const width = eq.outer()*eq.outer() - eq.inner()*eq.inner();
		meq::CutRule<double> const rule( 4 );
		std::vector<double> values( static_cast<std::size_t>( rule.coefficientCount() ) ), coefficients( values.size() );
		double psi = 0.0, flux = 0.0, farFlux = 0.0;
		mfem::Vector x, u;
		mfem::IntegrationPoint ip;
		for ( int e = 0; e < mesh.GetNE(); ++e )
		{
			mfem::IsoparametricTransformation tr;
			mesh.GetElementTransformation( e, &tr );
			for ( int i = 0; i < rule.coefficientCount(); ++i )
			{
				double a = 0.0, b = 0.0;
				rule.latticePoint( i, a, b );
				ip.Set2( a, b );
				tr.Transform( ip, x );
				double const phi = eq.levelSet( x( 0 ), x( 1 ) );
				values[ static_cast<std::size_t>( i ) ] = phi*( phi - width );
			}
			rule.bernsteinFromLattice( values.data(), coefficients.data() );
			meq::CutQuadrature<double> cut;
			rule.build( coefficients.data(), cut );
			double own = 0.0;
			bool far = cut.classification != meq::CutClass::Cut;
			for ( auto const *side : { &cut.inside, &cut.outside } )
				for ( auto const &p : *side )
				{
					ip.Set2( p.x, p.y );
					tr.SetIntPoint( &ip );
					tr.Transform( ip, x );
					double const r = std::hypot( x( 0 ) - eq.centre( 0 ), x( 1 ) - eq.centre( 1 ) );
					far = far && std::abs( r - eq.outer() ) > away && std::abs( r - eq.inner() ) > away;
					double qR = 0.0, qZ = 0.0, cR = 0.0, cZ = 0.0, cPsi = 0.0;
					eq.flux( x( 0 ), x( 1 ), qR, qZ );
					if ( conductors != nullptr )
					{
						cPsi = conductors->psi( x( 0 ), x( 1 ) );
						conductors->flux( x( 0 ), x( 1 ), cR, cZ );
					}
					solver.flux().GetVectorValue( tr, ip, u );
					double const weight = p.weight*tr.Weight();
					double const miss = solver.potential().GetValue( tr, ip ) + cPsi - eq.psi( x( 0 ), x( 1 ) );
					psi += weight*miss*miss;
					own += weight*( std::pow( u( 0 ) + cR - qR, 2 ) + std::pow( u( 1 ) + cZ - qZ, 2 ) );
				}
			flux += own;
			if ( far )
				farFlux += own;
		}
		return { std::sqrt( psi ), std::sqrt( flux ), std::sqrt( farFlux ) };
	}

	/// The fixture's pressure in its box, and the background beside it.
	class BoxSource : public PressureSource
	{
		public:
			BoxSource( TwoLabelPressure const &eqIn, std::shared_ptr<meq::PressureFunction const> law )
				: PressureSource( std::move( law ), eqIn.innerLabel(), eqIn.outerLabel(), eqIn.permeability() ), eq( eqIn )
			{
				setPlasmaSupport( true );
				setPlasmaSupportShape( meq::PlasmaSupportShape::Box, throat );
			}

			double fOutsidePlasma( double radius, double ) const override
			{
				return eq.background( radius );
			}

		private:
			TwoLabelPressure eq;
	};

	struct Setting
	{
		meq::CutPlasmaEdge cut;
		/// The labels unknowns read at the electrode and the limiter; given
		/// otherwise.
		bool bordered = true;
		meq::ConductorField const *conductors = nullptr;
		/// The pressure, where it is not the fixture's own.
		std::shared_ptr<meq::PressureFunction const> law = nullptr;
		meq::GradShafranovSolver::AssemblyMode mode = meq::GradShafranovSolver::AssemblyMode::Threaded;
	};

	struct Solve
	{
		std::unique_ptr<BoxSource> source;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		Errors error;
		double inner = 0.0, outer = 0.0;
	};

	/// Started from phi, which has neither label's kink; from @a state where
	/// given, with the labels moved by @a delta and twice it.
	Solve solve( TwoLabelPressure const &eq, mfem::Mesh &mesh, int order, Setting const &setting, mfem::Vector const *state = nullptr,
	             double innerStart = 0.0, double outerStart = 0.0 )
	{
		Solve out;
		out.source = std::make_unique<BoxSource>( eq, setting.law != nullptr ? setting.law : std::make_shared<TwoLabelPressure const>( eq ) );
		mfem::FunctionCoefficient exact( [ &eq ]( mfem::Vector const &x ) { return eq.psi( x( 0 ), x( 1 ) ); } );
		double const sign = eq.innerLabel() > 0.0 ? 1.0 : -1.0;
		mfem::FunctionCoefficient start( [ &eq, sign ]( mfem::Vector const &x ) { return sign*eq.levelSet( x( 0 ), x( 1 ) ); } );
		double const cosine = std::cos( labelAngle ), sine = std::sin( labelAngle );
		double const electrode[ 2 ] = { eq.centre( 0 ) + eq.inner()*cosine, eq.centre( 1 ) + eq.inner()*sine };
		double const limiter[ 2 ] = { eq.centre( 0 ) - eq.outer()*cosine, eq.centre( 1 ) - eq.outer()*sine };
		out.solver = std::make_unique<meq::GradShafranovSolver>( mesh, order );
		meq::GradShafranovSolver &solver = *out.solver;
		solver.setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
		solver.setAssemblyMode( setting.mode );
		if ( setting.bordered )
		{
			solver.setSource( *out.source, state != nullptr ? innerStart : sign*eq.levelSet( electrode[ 0 ], electrode[ 1 ] ) );
			solver.setAxisFluxPoint( electrode[ 0 ], electrode[ 1 ] );
			solver.setBoundaryFluxPoint( limiter[ 0 ], limiter[ 1 ] );
			solver.setBoundaryFluxInitial( state != nullptr ? outerStart : sign*eq.levelSet( limiter[ 0 ], limiter[ 1 ] ) );
		}
		else
			solver.setSource( static_cast<meq::Source const &>( *out.source ) );
		if ( setting.conductors != nullptr )
			solver.setConductorField( *setting.conductors );
		solver.setBoundaryData( exact );
		if ( state != nullptr )
			solver.setInitialState( *state, {} );
		else
			solver.setInitialGuess( start );
		meq::CutPlasmaEdge cut( setting.cut );
		cut.enabled = true;
		solver.setCutPlasmaEdge( cut );
		solver.setNewtonControl( 1.0e-12, 1.0e-14, 40 );
		solver.solve();
		out.error = errorsOf( solver, eq, setting.conductors );
		out.inner = out.source->normalisation() - eq.innerLabel();
		out.outer = out.source->boundaryNormalisation() - eq.outerLabel();
		return out;
	}
}

namespace
{
	/// The labels given, k = 1 to 3: psi_h and q_h fall at their orders in h,
	/// no pair more than 0.3 short of it and the whole sequence no more than
	/// 0.15, and q_h's error away from both labels stays under 0.03 h, about
	/// twice what it is on any of these meshes at any Delta.
	void checkRates( TwoLabelPressure const &eq, double psiOrder, double fluxOrder )
	{
		std::array<double, 2> const orders = { psiOrder, fluxOrder };
		for ( int const order : { 1, 2, 3 } )
		{
			std::vector<std::array<double, 2>> errors;
			std::printf( "  k = %d:", order );
			for ( int const n : order == 3 ? std::vector<int>{ 32, 64 } : std::vector<int>{ 32, 64, 128 } )
			{
				mfem::Mesh mesh = meq::tests::makeMesh( box, n );
				Setting setting;
				setting.bordered = false;
				Solve const s = solve( eq, mesh, order, setting );
				errors.push_back( { s.error.psi, s.error.flux } );
				std::printf( "  psi %.2e, q %.2e, away %.2e, %d steps", s.error.psi, s.error.flux, s.error.farFlux, s.solver->newtonIterations() );
				std::fflush( stdout );
				BOOST_TEST( s.error.farFlux*n < 0.03, "k = " << order << ", n = " << n << ": q away from the labels, " << s.error.farFlux );
			}
			for ( std::size_t which = 0; which < orders.size(); ++which )
			{
				char const *const name = which == 0 ? "psi" : "q";
				double worst = 10.0;
				std::printf( "; %s", name );
				for ( std::size_t i = 1; i < errors.size(); ++i )
				{
					double const rate = std::log2( errors[ i - 1 ][ which ]/errors[ i ][ which ] );
					std::printf( " %.2f", rate );
					worst = std::min( worst, rate );
				}
				double const whole = std::log2( errors.front()[ which ]/errors.back()[ which ] )/static_cast<double>( errors.size() - 1 );
				BOOST_TEST( worst > orders[ which ] - 0.3, "k = " << order << ", " << name << ": a pair's rate is " << worst );
				BOOST_TEST( whole > orders[ which ] - 0.15, "k = " << order << ", " << name << ": the whole rate is " << whole );
			}
			std::printf( "\n" );
		}
	}

	/// 1/( 1 - Delta ) at the outer label and at the inner: none, 0.1 and 0.2,
	/// -0.1 and -0.2.
	TwoLabelPressure::Tension const isotropic{ 1.0, 1.0 };
	TwoLabelPressure::Tension const lowered{ 1.0/0.9, 1.0/0.8 };
	TwoLabelPressure::Tension const raised{ 1.0/1.1, 1.0/1.2 };
}

/// F alone jumps: q has a kink at each label and psi a jump of curvature, and
/// both are 1.5, as meq::analytic::TwoLabelEdge's psi is.
BOOST_AUTO_TEST_CASE( withNoDeltaBothFieldsConvergeAtOneAndAHalf )
{
	checkRates( TwoLabelPressure( isotropic, -1.0 ), 1.5, 1.5 );
}

/// WHAT A JUMP OF Delta COSTS: psi's slope jumps with it, which no polynomial
/// on a cut element follows, so grad psi_h is off by a fixed part of the jump
/// there, and q_h with it: a half order, over the band of cut elements. psi_h
/// keeps its rate.
BOOST_AUTO_TEST_CASE( aRaisedTensionCostsTheFluxAnOrderAndThePotentialNothing )
{
	checkRates( TwoLabelPressure( raised, -1.0 ), 1.5, 0.5 );
}

BOOST_AUTO_TEST_CASE( aLoweredTensionCostsTheFluxAnOrderAndThePotentialNothing )
{
	checkRates( TwoLabelPressure( lowered, 1.0 ), 1.5, 0.5 );
}

/// THE LABELS AS BORDER UNKNOWNS, read where the cut elements are: each is
/// found to first order in h, psi_h's own pointwise order on a cut element
/// with F's jump alone. And int F/R over the cut plasma tends to the
/// annulus's, which is none: q through the two labels is one flux.
BOOST_AUTO_TEST_CASE( theLabelsAndTheCurrentAreFoundOnTheCutElements )
{
	for ( auto const &[ tension, sigma ] : { std::pair{ isotropic, -1.0 }, std::pair{ raised, -1.0 }, std::pair{ lowered, 1.0 } } )
	{
		TwoLabelPressure const eq( tension, sigma );
		for ( int const n : { 32, 64 } )
		{
			mfem::Mesh mesh = meq::tests::makeMesh( box, n );
			Solve const s = solve( eq, mesh, 2, {} );
			double const delivered = s.solver->deliveredPlasmaCurrent();
			double const magnitude = s.solver->plasmaCurrentMagnitude( s.solver->state() );
			std::printf( "  n = %d: psi_inner off by %.2e, psi_bnd %.2e; int F/R %.2e, int |F|/R %.4e; %d steps\n", n, s.inner, s.outer,
			             delivered, magnitude, s.solver->newtonIterations() );
			BOOST_TEST( std::max( std::abs( s.inner ), std::abs( s.outer ) )*n < 0.03 );
			BOOST_TEST( std::abs( delivered )*n < 0.3*magnitude );
		}
	}
}

/// NEWTON WITH BOTH LABELS UNKNOWN AND BOTH EDGES MOVING: restarted from the
/// solved state moved by 1e-4 and 1e-5 in q and by as much of the span in psi
/// and the labels, the first step leaves C r_0^2 with one C, at either sign of
/// Delta and with none. Without the edges' terms it leaves a fixed part of r_0.
BOOST_AUTO_TEST_CASE( newtonIsQuadraticWithBothEdgesMoving )
{
	for ( auto const &[ tension, sigma ] : { std::pair{ isotropic, -1.0 }, std::pair{ raised, -1.0 }, std::pair{ lowered, 1.0 } } )
	{
		TwoLabelPressure const eq( tension, sigma );
		mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
		Solve const root = solve( eq, mesh, 2, {} );
		int const fluxDofs = root.solver->fluxSpace().GetVSize();
		int const fields = fluxDofs + root.solver->potentialSpace().GetVSize();
		double const span = std::abs( eq.innerLabel() );
		for ( double const edges : { 1.0, 0.0 } )
		{
			Setting setting;
			setting.cut.edgeWeight = edges;
			std::vector<std::array<double, 2>> steps;
			for ( double const delta : { 1.0e-4, 1.0e-5 } )
			{
				mfem::Vector state( root.solver->state() );
				for ( int i = 0; i < fields; ++i )
					state( i ) += delta*( i < fluxDofs ? 1.0 : span )*std::sin( 1.7*i + 0.4 );
				Solve const again = solve( eq, mesh, 2, setting, &state, root.source->normalisation() + delta*span,
				                           root.source->boundaryNormalisation() - delta*span );
				std::vector<double> const &history = again.solver->newtonResiduals();
				BOOST_TEST_REQUIRE( history.size() >= 2 );
				steps.push_back( { history[ 0 ], history[ 1 ] } );
			}
			double const order = std::log( steps[ 0 ][ 1 ]/steps[ 1 ][ 1 ] )/std::log( steps[ 0 ][ 0 ]/steps[ 1 ][ 0 ] );
			std::printf( "  sigma %+.0f, edges %.0f: r_1/r_0^2 %.4e and %.4e, r_1/r_0 %.2e and %.2e, order %.3f\n", sigma, edges,
			             steps[ 0 ][ 1 ]/std::pow( steps[ 0 ][ 0 ], 2 ), steps[ 1 ][ 1 ]/std::pow( steps[ 1 ][ 0 ], 2 ),
			             steps[ 0 ][ 1 ]/steps[ 0 ][ 0 ], steps[ 1 ][ 1 ]/steps[ 1 ][ 0 ], order );
			if ( edges == 1.0 )
				BOOST_TEST( std::abs( order - 2.0 ) < 0.05 );
			else
				BOOST_TEST( order < 1.2 );
		}
	}
}

/// THE CONDUCTORS' FIELD SUBTRACTED, and read at the cut rule's points: the
/// same equilibrium to well inside the discretisation's own miss of it. And
/// threaded is serial, to the bit.
BOOST_AUTO_TEST_CASE( theSplitSolveIsTheWholeOneAndThreadedIsSerial )
{
	TwoLabelPressure const eq( raised, -1.0 );
	mfem::Mesh mesh = meq::tests::makeMesh( box, 32 );
	meq::ConductorField conductors( eq.permeability() );
	conductors.add( meq::CurrentFilament( 1.9, 0.6, 0.05 ) );
	Setting split;
	split.conductors = &conductors;
	Setting serial( split );
	serial.mode = meq::GradShafranovSolver::AssemblyMode::Serial;
	Solve const whole = solve( eq, mesh, 2, {} );
	Solve const remainder = solve( eq, mesh, 2, split );
	Solve const one = solve( eq, mesh, 2, serial );
	mfem::GridFunction const &a = whole.solver->potential();
	mfem::GridFunction const &b = remainder.solver->potential();
	mfem::Mesh &on = *b.FESpace()->GetMesh();
	double worst = 0.0;
	mfem::Vector x;
	for ( int e = 0; e < on.GetNE(); ++e )
	{
		mfem::IntegrationPoint const &centre = mfem::Geometries.GetCenter( mfem::Geometry::TRIANGLE );
		on.GetElementTransformation( e )->Transform( centre, x );
		worst = std::max( worst, std::abs( b.GetValue( e, centre ) + conductors.psi( x( 0 ), x( 1 ) ) - a.GetValue( e, centre ) ) );
	}
	std::printf( "  split less whole %.2e, their errors %.2e and %.2e; labels %.2e, %.2e\n", worst, remainder.error.psi, whole.error.psi,
	             remainder.inner - whole.inner, remainder.outer - whole.outer );
	BOOST_TEST( worst < 1.0e-6 );
	BOOST_TEST( std::abs( remainder.outer - whole.outer ) < 1.0e-6 );
	int differing = 0;
	for ( int i = 0; i < one.solver->state().Size(); ++i )
		differing += one.solver->state()( i ) != remainder.solver->state()( i );
	BOOST_TEST( differing == 0 );
	BOOST_TEST( one.solver->deliveredPlasmaCurrent() == remainder.solver->deliveredPlasmaCurrent() );
}

/// AN ELEMENT BOTH LABELS CUT stops a solve with the elements named, for the
/// adaptive loop to refine; a state that also reads P past its table leaves the
/// failure its type.
BOOST_AUTO_TEST_CASE( aDoublyCutElementIsStillNamedBesideAFault )
{
	class OffTheTable : public TwoLabelPressure
	{
		public:
			using TwoLabelPressure::TwoLabelPressure;
			meq::PressureValue at( double psiN, double r, double z, double field ) const override
			{
				meq::PressureValue out = TwoLabelPressure::at( psiN, r, z, field );
				out.inside = false;
				return out;
			}
	};
	TwoLabelPressure const eq( raised, -1.0 );
	mfem::Mesh mesh = meq::tests::makeMesh( box, 16 );
	Setting setting;
	setting.bordered = false;
	BOOST_CHECK_THROW( solve( eq, mesh, 1, setting ), meq::DoublyCutElementsError );
	setting.law = std::make_shared<OffTheTable const>( raised, -1.0 );
	BOOST_CHECK_THROW( solve( eq, mesh, 1, setting ), meq::DoublyCutElementsError );
}
