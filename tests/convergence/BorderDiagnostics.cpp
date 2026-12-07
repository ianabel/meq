// What the bordered Newton reports about its own steps, read off a solve:
// GradShafranovSolver::localisedElement(), the per-element figure
// localiseBorderStep() prints under MEQ_BORDER_LOCALISE, and
// GradShafranovSolver::linearTail(), the crawl longestCrawl() cannot see.
//
// WHAT IT ASSERTS.
// - The localisation reads the following tau at the face integrators' own
//   points: on every element, its face point count is the number of points
//   at which MFEM's own HDGDiffusionIntegrator::AssembleHDGFaceVector() calls
//   a stabilisation on the same faces, counted by a stabilisation that counts
//   its calls. A diagnostic sampling other points reports a tau branch switch
//   the residual never sees, and misses one it does.
// - A bordered solve whose dF/dpsi is halved, the residual exact, ends in a
//   linear tail of whole steps that costs steps over a quadratic one, and
//   the exact Jacobian's does not; longestCrawl() reads 0 on both.
//
// WHAT IT DOES NOT COVER: where the localisation samples c_K (a maximum over
// 2k + 2 points, not the source's rule), the fold check's own lambda_K, and
// the driver's warning and .nc attribute, which read linearTail() as given.
//
// The fixture is FollowingTauSeam's: PlasmaConnectivity's confined
// eigenproblem with p' quadratic in Psi_N, so dF/dpsi varies across the plasma
// and a reaction-following tau binds.

#define BOOST_TEST_MODULE BorderDiagnostics
#include <boost/test/unit_test.hpp>

#include "meq/GradShafranov.hpp"
#include "meq/NewtonTail.hpp"
#include "meq/Profiles.hpp"
#include "meq/Source.hpp"

#include "convergence/ReproducibleTrace.hpp"

#include "mfem.hpp"

#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

using meq::GradShafranovSolver;

namespace
{
	/// The same source with dF/dpsi scaled: a Jacobian wrong by a known
	/// factor and a residual left exact, as RotatingMirror's SkewedJacobian.
	class SkewedJacobian : public meq::NormalisedMHDSource
	{
		public:
			SkewedJacobian( double factorIn, std::shared_ptr<meq::Profile const> pPrime,
			                std::shared_ptr<meq::Profile const> ggPrime, double psiAxis )
				: meq::NormalisedMHDSource( std::move( pPrime ), std::move( ggPrime ), psiAxis, 1.0 ),
				  factor( factorIn )
			{
			}

			double dFdPsi( double radius, double z, double psi ) const override
			{
				return factor*meq::NormalisedMHDSource::dFdPsi( radius, z, psi );
			}

			double dFdPsiInsidePlasma( double radius, double z, double psi ) const override
			{
				return factor*meq::NormalisedMHDSource::dFdPsiInsidePlasma( radius, z, psi );
			}

		private:
			double factor;
	};

	/// A stabilisation that counts the points it is evaluated at.
	class CountingStabilization : public mfem::HDGStabilization
	{
		public:
			bool IsConstant() const override // NOLINT(readability-identifier-naming)
			{
				return false;
			}

			mfem::real_t Eval( mfem::real_t, mfem::real_t, mfem::real_t, mfem::real_t, // NOLINT(readability-identifier-naming)
			                   mfem::ElementTransformation & ) const override
			{
				++calls;
				return 1.0;
			}

			void EvalGrad( mfem::real_t, mfem::real_t, mfem::real_t, mfem::real_t, // NOLINT(readability-identifier-naming)
			               mfem::ElementTransformation &, mfem::real_t &d1s, mfem::real_t &d2s ) const override
			{
				d1s = 0.0;
				d2s = 0.0;
			}

			mutable int calls = 0;
	};

	struct Fixture
	{
		static constexpr int order = 2;
		mfem::Mesh mesh;
		std::shared_ptr<meq::Profile const> pPrime;
		std::shared_ptr<meq::Profile const> ggPrime;
		std::unique_ptr<meq::NormalisedMHDSource> source;
		std::unique_ptr<GradShafranovSolver> solver;

		/// @param theta  setTauFollowsReaction()'s, zero for none.
		/// @param factor dF/dpsi's in the Jacobian, one for the exact one.
		Fixture( double theta, double factor )
		{
			std::vector<meq::Knot> knots;
			for ( double psi : { -1.0, 0.0, 1.0, 2.0 } )
				knots.push_back( meq::Knot{ psi, 0.6*psi + 0.4*psi*psi, 0.6 + 0.8*psi } );
			pPrime = std::make_shared<meq::SplineProfile const>( knots );
			ggPrime = std::make_shared<meq::ConstantProfile const>( 0.0 );
			double const start = 0.2;

			mesh = mfem::Mesh::MakeCartesian2D( 8, 16, mfem::Element::TRIANGLE, false, 0.8, 1.6 );
			for ( int v = 0; v < mesh.GetNV(); ++v )
			{
				mesh.GetVertex( v )[ 0 ] += 0.6;
				mesh.GetVertex( v )[ 1 ] -= 0.8;
			}
			mfem::FunctionCoefficient guess( [ start ]( mfem::Vector const &x )
			{
				double const dr = x( 0 ) - 1.0;
				double const dz = x( 1 );
				double const t = 1.0 - ( dr*dr + dz*dz )/( 0.40*0.40 );
				return t > 0.0 ? start*t : 0.0;
			} );
			mfem::ConstantCoefficient zero( 0.0 );
			if ( factor == 1.0 )
				source = std::make_unique<meq::NormalisedMHDSource>( pPrime, ggPrime, start, 1.0 );
			else
				source = std::make_unique<SkewedJacobian>( factor, pPrime, ggPrime, start );
			source->setPlasmaSupport( true );

			solver = std::make_unique<GradShafranovSolver>( mesh, order );
			solver->setTraceSolverReproducible( meq::tests::reproducibleTraceThreads );
			if ( theta > 0.0 )
				solver->setTauFollowsReaction( theta );
			solver->setInitialGuess( guess );
			solver->setNewtonControl( 1.0e-9, meq::newtonTolerance( 1.0e-12 ), 100 );
			solver->setSource( *source, start );
			solver->setBoundaryData( zero );
			solver->solve();
		}
	};

	void printHistory( char const *label, GradShafranovSolver const &solver )
	{
		std::printf( "    %s: %d steps, longest crawl %d; residuals", label, solver.newtonIterations(),
		             solver.longestCrawl() );
		for ( double r : solver.newtonResiduals() )
			std::printf( " %.2e", r );
		std::printf( "\n" );
		std::fflush( stdout );
	}
}

/*
 * THE LOCALISATION READS tau WHERE THE FACE INTEGRATORS DO. Each element's
 * face point count against the stabilisation calls MFEM's
 * HDGDiffusionIntegrator makes on the same faces, one side each, at the
 * solver's degree on the solver's spaces. At k = 2 the integrators' rule
 * holds three points a face and a rule of 2k + 2 four, so a diagnostic on
 * its own rule fails on every element.
 */
BOOST_AUTO_TEST_CASE( theLocalisationReadsTauWhereTheFaceIntegratorsDo )
{
	Fixture f( 50.0, 1.0 );
	mfem::Mesh &mesh = f.mesh;
	mfem::L2_FECollection potentialColl( Fixture::order, 2, mfem::BasisType::GaussLobatto );
	mfem::DG_Interface_FECollection traceColl( Fixture::order, 2 );
	mfem::FiniteElementSpace potential( &mesh, &potentialColl );
	mfem::FiniteElementSpace trace( &mesh, &traceColl );
	mfem::ConstantCoefficient one( 1.0 );
	CountingStabilization counting;
	mfem::HDGDiffusionIntegrator integrator( one );
	integrator.SetStabilization( counting );

	mfem::Vector const &state = f.solver->state();
	int mismatched = 0, firstMismatch = -1, firstLocalised = 0, firstCounted = 0;
	int withLambda = 0;
	for ( int e = 0; e < mesh.GetNE(); ++e )
	{
		GradShafranovSolver::LocalisedElement const at = f.solver->localisedElement( e, state, &state );
		mfem::Array<int> faces, orientation;
		mesh.GetElementEdges( e, faces, orientation );
		counting.calls = 0;
		for ( int face : faces )
		{
			mfem::FaceElementTransformations faceTr;
			mfem::IsoparametricTransformation e1, e2;
			mesh.GetFaceElementTransformations( face, faceTr, e1, e2 );
			int const side = faceTr.Elem2No == e ? 1 : 0;
			mfem::FiniteElement const &el = *potential.GetFE( e );
			mfem::FiniteElement const &traceEl = *trace.GetFaceElement( face );
			mfem::Vector elfun( el.GetDof() ), trfun( traceEl.GetDof() ), elvec;
			elfun = 0.0;
			trfun = 0.0;
			integrator.AssembleHDGFaceVector( mfem::NonlinearFormIntegrator::HDGFaceType::ELEM | side, traceEl, el,
			                                  faceTr, trfun, elfun, elvec );
		}
		if ( at.facePoints != counting.calls && mismatched++ == 0 )
		{
			firstMismatch = e;
			firstLocalised = at.facePoints;
			firstCounted = counting.calls;
		}
		if ( at.lambda > 0.0 )
			++withLambda;
		// One state against itself switches no branch.
		BOOST_TEST( at.switched == 0 );
	}
	std::printf( "\n  THE LOCALISATION'S FACE POINTS on %d elements at k = %d: %d differ from the "
	             "integrator's", mesh.GetNE(), Fixture::order, mismatched );
	if ( mismatched > 0 )
		std::printf( ", element %d first: %d against %d", firstMismatch, firstLocalised, firstCounted );
	std::printf( "; %d elements with lambda_K > 0\n", withLambda );
	std::fflush( stdout );
	BOOST_TEST( mismatched == 0, mismatched << " elements read tau at points other than the face integrators', "
	            "element " << firstMismatch << " at " << firstLocalised << " against " << firstCounted
	            << ": localisedElement() must ask the integrator for its rule" );
	BOOST_TEST( withLambda == mesh.GetNE() );
}

/*
 * A WRONG JACOBIAN IS A LINEAR TAIL, AND THE CRAWL DETECTOR CANNOT SEE IT.
 * dF/dpsi halved, the residual exact: the solve converges to the same
 * equilibrium on whole steps at a constant contraction, so longestCrawl()
 * reads 0 and linearTail() is what reports it; the exact Jacobian's tail is
 * quadratic. No following tau, which reads dF/dpsi in the residual too.
 */
BOOST_AUTO_TEST_CASE( aWrongJacobianEndsInALinearTail )
{
	Fixture const exact( 0.0, 1.0 );
	Fixture const wrong( 0.0, 0.5 );
	std::printf( "\n  THE LINEAR TAIL, dF/dpsi in the Jacobian x 1 and x 0.5\n" );
	printHistory( "exact", *exact.solver );
	printHistory( "x 0.5", *wrong.solver );
	auto print = []( char const *label, meq::LinearTail const &t )
	{
		std::printf( "    %s: linear tail %d steps, r_%d to r_%d at %.3e a step; a quadratic one takes %d\n",
		             label, t.steps, t.first, t.last, t.contraction, t.quadraticSteps );
	};
	print( "exact", exact.solver->linearTail() );
	print( "x 0.5", wrong.solver->linearTail() );
	std::fflush( stdout );

	double const gap = [ & ]
	{
		mfem::GridFunction difference( wrong.solver->potential() );
		difference -= exact.solver->potential();
		return difference.Normlinf()/exact.solver->potential().Normlinf();
	}();
	BOOST_TEST( gap < 1.0e-7, "the wrong Jacobian moved the answer by " << gap << ": it should move only the route" );
	BOOST_TEST( wrong.solver->longestCrawl() == 0, "the control crawled, so its tail is not whole steps" );
	BOOST_TEST( wrong.solver->linearTail().costsSteps(),
	            "a Jacobian wrong by half ends in a tail of " << wrong.solver->linearTail().steps
	            << " linear steps, which a quadratic tail would take too: linearTail() cannot see it" );
	BOOST_TEST( !exact.solver->linearTail().costsSteps(),
	            "the exact Jacobian's tail reads " << exact.solver->linearTail().steps << " linear steps" );
}
