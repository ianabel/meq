/*
 * THE RECONSTRUCTION'S TANGENT AGAINST THE RECONSTRUCTION'S DERIVATIVE
 * (MEASUREMENTS.md M-575; convergence/ReconstructionMiss.hpp says what is
 * compared).
 *
 * The fixture is the q-driven loop's own: the box QRefiningStudy solves, a
 * NormalisedMHDSource with the flat pressure slope of examples/q-driven.toml
 * and g^2 a ToroidalFieldSpline, k = 2. The directions are the loop's
 * tangents -- linearise(), assembleGGPrimeDerivative() along a cardinal,
 * linearisedTangent() -- and the state itself.
 *
 *   * AT A FIXED tau the reconstruction is linear in the state: the frozen
 *     map is reconstructFields() to the bit, and the difference meets it.
 *   * UNDER A FOLLOWING tau (setTauFollowsReaction()) the frozen map is still
 *     linear -- the control -- and the difference of the reconstruction
 *     itself misses it by tau's own derivative, printed.
 *   * AND THE TANGENT THE LOOP READS, reconstructFields(), is the
 *     derivative under a following tau: MFEM's ReconstructTangent() with
 *     d tau from MEQ's face-column machinery, along the state and, with the
 *     tangent's motion of the source (tangentSourceMotion()), along psi_ax
 *     and the knot's gg' too -- against the difference with the source
 *     moved with the state.
 */
#define BOOST_TEST_MODULE ReconstructionTangent
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "mfem.hpp"
#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/SafetyFactor.hpp"
#include "meq/Source.hpp"

#include "SourceTree.hpp"
#include "convergence/AppliedLinearity.hpp"
#include "convergence/ReconstructionMiss.hpp"

namespace
{
	double const g0 = 2.2;

	/// The ladder of relative steps, descending.
	std::vector<double> const ladder{ 1.0e-1, 3.0e-2, 1.0e-2, 3.0e-3, 1.0e-3, 3.0e-4, 1.0e-4, 3.0e-5, 1.0e-5,
	                                  3.0e-6, 1.0e-6 };

	std::unique_ptr<mfem::Mesh> boxMesh()
	{
		auto mesh = std::make_unique<mfem::Mesh>( mfem::Mesh::MakeCartesian2D(
			8, 8, mfem::Element::TRIANGLE, false, 0.8, 1.2 ) );
		// QRefiningStudy's box, every interior row of faces moved off z = 0.
		mesh->Transform( []( mfem::Vector const &in, mfem::Vector &out )
		{
			out = in;
			out( 0 ) += 0.6;
			out( 1 ) -= 0.6;
			out( 1 ) += 0.03*std::sin( M_PI*out( 1 )/1.2 + M_PI/2.0 );
		} );
		return mesh;
	}

	/// The q-driven loop's machine, solved and post-processed, at margin
	/// @a theta (zero: the constant tau = 1).
	struct Machine
	{
		std::unique_ptr<mfem::Mesh> mesh;
		meq::ToroidalFieldSpline spline{ meq::toroidalKnotLabels( 6 ) };
		std::unique_ptr<meq::NormalisedMHDSource> source;
		std::unique_ptr<meq::GradShafranovSolver> solver;
		mfem::ConstantCoefficient zero{ 0.0 };
		std::unique_ptr<mfem::FunctionCoefficient> guess;

		explicit Machine( double theta )
		{
			mesh = boxMesh();
			std::vector<double> values;
			for ( double label : spline.labels() )
			{
				double const psi = 1.0 - label;
				values.push_back( g0*g0 + ( std::exp( 2.0*psi ) - 1.0 )/( std::exp( 2.0 ) - 1.0 ) );
			}
			spline.setValues( values );
			auto pPrime = std::make_shared<meq::SplineProfile const>(
				meq::SplineProfile::fromFile( meq::test::sourcePath( "examples/q-driven-pprime.dat" ) ) );
			source = std::make_unique<meq::NormalisedMHDSource>( pPrime, spline.ggPrime(), 0.3, 1.0 );
			solver = std::make_unique<meq::GradShafranovSolver>( *mesh, 2 );
			if ( theta > 0.0 )
				solver->setTauFollowsReaction( theta );
			guess = std::make_unique<mfem::FunctionCoefficient>( []( mfem::Vector const &x )
			{
				return 0.3*std::sin( M_PI*( x( 0 ) - 0.6 )/0.8 )*std::sin( M_PI*( x( 1 ) + 0.6 )/1.2 );
			} );
			solver->setSource( *source, 0.3 );
			solver->setBoundaryData( zero );
			solver->setInitialGuess( *guess );
			solver->setNewtonControl( 1.0e-12, 1.0e-14, 60 );
			solver->solve();
			solver->postProcess();
		}

		/// The q-driven loop's tangent along knot @a j (differentiate()'s).
		mfem::Vector tangent( std::size_t j )
		{
			mfem::Vector const state( solver->state() );
			solver->linearise( state );
			mfem::Vector dRdu, dx;
			solver->assembleGGPrimeDerivative( state, *spline.cardinalGGPrime( j ), dRdu );
			std::vector<double> ds;
			solver->linearisedTangent( dRdu, {}, nullptr, dx, ds );
			return dx;
		}

		/// The loop's tangents at the first and a middle knot, and the state.
		std::vector<std::pair<std::string, mfem::Vector>> directions()
		{
			std::vector<std::pair<std::string, mfem::Vector>> out;
			out.emplace_back( "the tangent along knot 0", tangent( 0 ) );
			out.emplace_back( "the tangent along knot 3", tangent( 3 ) );
			out.emplace_back( "the state itself", mfem::Vector( solver->state() ) );
			return out;
		}
	};

	Machine &fixedTau()
	{
		static Machine machine( 0.0 );
		return machine;
	}

	/*
	 * theta = 10, THE HOST'S DEFAULT: tau follows at 249 of the 1152 face
	 * points. Points near the floor's kink are crossed by every step down to
	 * a few 1e-5 of the state, so the ladder runs to 1e-6, where single's
	 * round-off is the whole difference: the box resolves tau's derivative in
	 * double only, and RotatingMirror's case 5d in both (M-575).
	 */
	Machine &followingTau()
	{
		static Machine machine( 10.0 );
		return machine;
	}

	void printFollowing( Machine &m )
	{
		auto const [ following, points ] = meq::tests::followingPoints( *m.solver );
		std::printf( "  theta = %.0f: %d of %d face points on the following branch; Newton %d steps\n",
		             m.solver->tauFollowsReaction(), following, points, m.solver->newtonIterations() );
	}
}

/*
 * AT A FIXED tau: the frozen map of a direction is reconstructFields()'s to the
 * bit, and the reconstruction's difference meets it at every rung to the
 * rung's round-off -- the control that the instrument reads a linear map as
 * linear.
 */
BOOST_AUTO_TEST_CASE( atAFixedTauTheTangentIsTheReconstructionsDerivative )
{
	Machine &m = fixedTau();
	for ( auto &[ name, dx ] : m.directions() )
	{
		mfem::GridFunction psiStar( m.solver->postProcessedPotential() ), qStar( m.solver->postProcessedFlux() );
		m.solver->reconstructFields( dx, psiStar, qStar );
		meq::tests::ReconstructedFields const frozen =
			meq::tests::reconstructedAt( *m.solver, dx, &m.solver->state() );
		BOOST_TEST( meq::tests::maxApart( psiStar, frozen.quantity[ 0 ] ) == 0.0 );
		BOOST_TEST( meq::tests::maxApart( qStar, frozen.quantity[ 1 ] ) == 0.0 );
		meq::tests::ReconstructionMiss const miss =
			meq::tests::measureReconstructionMiss( *m.solver, dx, "fixed tau, " + name, ladder );
		meq::tests::ReconstructionRung const &first = miss.rungs.front();
		for ( int q = 0; q < 4; ++q )
			BOOST_TEST( first.miss[ q ] < meq::tests::linearDifferenceFloor( first.step ),
				meq::tests::reconstructedName( q ) << " along " << name << ": the difference of a linear map "
				"misses it by " << first.miss[ q ] << " at step " << first.step );
	}
}

/*
 * THE TANGENT THE q-DRIVEN LOOP READS IS THE RECONSTRUCTION'S DERIVATIVE UNDER
 * A FOLLOWING tau: reconstructFields() of a direction against the difference,
 * to the ladder's spread (M-575). The labels and the profile held.
 */
BOOST_AUTO_TEST_CASE( underAFollowingTauTheTangentIsTheReconstructionsDerivative )
{
	Machine &m = followingTau();
	printFollowing( m );
	for ( auto &[ name, dx ] : m.directions() )
	{
		meq::tests::ReconstructedFields tangent;
		try
		{
			tangent = meq::tests::tangentFields( *m.solver, dx );
		}
		catch ( std::logic_error const &refused )
		{
			BOOST_ERROR( "along " << name << ", reconstructFields() refuses the following tau: " << refused.what() );
			continue;
		}
		meq::tests::ReconstructionMiss const miss = meq::tests::measureReconstructionMiss(
			*m.solver, dx, "following tau, the tangent, " + name, ladder, &tangent );
		BOOST_TEST_REQUIRE( miss.resolved, "along " << name << " no two neighbouring rungs are free of a kink" );
		meq::tests::ReconstructionMiss const frozen =
			meq::tests::measureReconstructionMiss( *m.solver, dx, "following tau, the frozen map, " + name, ladder );
		for ( int q = 0; q < 4; ++q )
		{
			BOOST_TEST( miss.miss[ q ] <= 2.0*miss.spread[ q ], meq::tests::reconstructedName( q ) << " along "
				<< name << ": the tangent misses the difference by " << miss.miss[ q ] << ", the ladder's spread "
				<< miss.spread[ q ] );
			// The frozen map is linear: its own difference meets it.
			meq::tests::ReconstructionRung const &first = frozen.rungs.front();
			BOOST_TEST( first.control[ q ] < meq::tests::linearDifferenceFloor( first.step ),
				meq::tests::reconstructedName( q ) << " along " << name << ": the frozen map's own "
				"difference misses it by " << first.control[ q ] << " at step " << first.step );
		}
		// What the ladder resolves of tau's derivative: printed. RotatingMirror's
		// case 5d asserts it, where single resolves it too.
		std::printf( "    along %s the frozen map misses by %.3g times the ladder's spread at most\n", name.c_str(),
		             meq::tests::resolvedRatio( frozen ) );
	}
}

/*
 * AND THE q-DRIVEN LOOP'S WHOLE TANGENT: knot j's tangent moves the state,
 * psi_ax (the box's psi_bnd is fixed) and gg' along the knot's cardinal, and
 * a following tau reads all three. reconstructFields() with
 * tangentSourceMotion() against the difference of the reconstruction with the
 * source moved with the state: its normalisation by t d psi_ax and gg' by t
 * times the cardinal.
 */
namespace
{
	/// gg' + t direction, exactly, with both derivatives.
	class Moved : public meq::Profile
	{
		public:
			Moved( std::shared_ptr<meq::Profile const> baseIn, std::shared_ptr<meq::Profile const> directionIn,
			       double tIn )
				: base( std::move( baseIn ) ), direction( std::move( directionIn ) ), t( tIn )
			{
			}
			double operator()( double psi ) const override { return ( *base )( psi ) + t*( *direction )( psi ); }
			double prime( double psi ) const override { return base->prime( psi ) + t*direction->prime( psi ); }
			double doublePrime( double psi ) const override
			{
				return base->doublePrime( psi ) + t*direction->doublePrime( psi );
			}

		private:
			std::shared_ptr<meq::Profile const> base, direction;
			double t;
	};
}

BOOST_AUTO_TEST_CASE( theQDrivenTangentCarriesTheFollowingTauThroughItsLabelAndKnot )
{
	Machine &m = followingTau();
	for ( std::size_t j : { std::size_t( 0 ), std::size_t( 3 ) } )
	{
		mfem::Vector const state( m.solver->state() );
		m.solver->linearise( state );
		meq::GradShafranovSolver::LinearisedBorders const layout = m.solver->linearisedLayout();
		std::shared_ptr<meq::Profile const> const direction = m.spline.cardinalGGPrime( j );
		mfem::Vector dRdu, dx;
		m.solver->assembleGGPrimeDerivative( state, *direction, dRdu );
		std::vector<double> ds;
		m.solver->linearisedTangent( dRdu, {}, nullptr, dx, ds );
		BOOST_TEST_REQUIRE( layout.axis >= 0 );
		double const dAxis = ds[ static_cast<std::size_t>( layout.axis ) ];
		double const dBoundary = layout.boundary >= 0 ? ds[ static_cast<std::size_t>( layout.boundary ) ] : 0.0;
		meq::GradShafranovSolver::SourceMotion const motion =
			m.solver->tangentSourceMotion( dAxis, dBoundary, direction );
		BOOST_TEST_REQUIRE( static_cast<bool>( motion ) );

		mfem::GridFunction psiStar( m.solver->postProcessedPotential() ), qStar( m.solver->postProcessedFlux() );
		m.solver->reconstructFields( dx, psiStar, qStar, motion );
		meq::tests::ReconstructedFields const tangent =
			meq::tests::withContinuous( *m.solver, dx, psiStar, qStar );
		meq::tests::ReconstructedFields const stateOnly = meq::tests::tangentFields( *m.solver, dx );

		double const axis0 = m.source->normalisation();
		double const boundary0 = m.source->boundaryNormalisation();
		std::shared_ptr<meq::Profile const> const ggPrime0 = m.spline.ggPrime();
		double const scale = meq::tests::maxAbs( state )/meq::tests::maxAbs( dx );
		auto moveSource = [ & ]( double h )
		{
			// h is the state's step; the source moves by the same t = h.
			m.source->setGGPrime( std::make_shared<Moved const>( ggPrime0, direction, h ) );
			m.source->setNormalisation( axis0 + h*dAxis, boundary0 + h*dBoundary );
		};
		std::string const name = "knot " + std::to_string( j ) + ", psi_ax and gg' moved";
		std::printf( "\n  knot %zu: d psi_ax %.6e, d psi_bnd %.6e, step scale %.3e\n", j, dAxis, dBoundary, scale );
		meq::tests::ReconstructionMiss const whole = meq::tests::measureReconstructionMiss(
			*m.solver, dx, "following tau, the whole tangent, " + name, ladder, &tangent, moveSource );
		meq::tests::ReconstructionMiss const partial = meq::tests::measureReconstructionMiss(
			*m.solver, dx, "following tau, the state's part alone, " + name, ladder, &stateOnly, moveSource );
		m.source->setGGPrime( ggPrime0 );
		m.source->setNormalisation( axis0, boundary0 );
		BOOST_TEST_REQUIRE( whole.resolved, "along " << name << " no two neighbouring rungs are free of a kink" );
		for ( int q = 0; q < 4; ++q )
		{
			BOOST_TEST( whole.miss[ q ] <= 2.0*whole.spread[ q ], meq::tests::reconstructedName( q ) << " along "
				<< name << ": the whole tangent misses the difference by " << whole.miss[ q ]
				<< ", the ladder's spread " << whole.spread[ q ] );
		}
		// What the ladder resolves of the source's motion: printed.
		std::printf( "    along %s the state's part alone misses by %.3g times the ladder's spread at most\n",
		             name.c_str(), meq::tests::resolvedRatio( partial ) );
	}
}

/*
 * THE LOOP'S APPLIED OPERATOR IS LINEAR TO WORKING PRECISION (MEASUREMENTS.md
 * M-582): the held linearisation the loop's tangents are refined against,
 * at the constant tau and under the host's following tau, checked by
 * meq::tests::appliedLinearity() -- one bound in both builds. The tangents'
 * refinement converges to whatever operator the apply is, so a miss here is
 * a tangent off by it.
 */
BOOST_AUTO_TEST_CASE( theLoopsAppliedOperatorIsLinear )
{
	for ( Machine *m : { &fixedTau(), &followingTau() } )
	{
		m->solver->linearise( m->solver->state() );
		meq::tests::AppliedLinearity const probe = meq::tests::appliedLinearity( *m->solver );
		double const theta = m->solver->tauFollowsReaction();
		std::printf( "  theta = %.0f: ||A v + A w - A( v + w )|| %.3e against C u ||A|| ( ||v|| + ||w|| ) = %.3e "
		             "(||A|| >= %.3e)\n", theta, probe.miss, probe.bound, probe.operatorNorm );
		std::fflush( stdout );
		BOOST_TEST( probe.miss <= probe.bound, "theta = " << theta << ": the applied operator misses linearity by "
		            << probe.miss << ", over C u ||A|| ( ||v|| + ||w|| ) = " << probe.bound << ": a non-linear "
		            "term of the residual is evaluated at the moved state x + s t and subtracted, where holding it "
		            "out (applyRetainedJacobian()) leaves nothing of the moved state's size" );
	}
}

/*
 * AN INSTRUMENT, RUN BY NAME: THE LOOP'S TANGENTS, written to
 * ReconstructionTangent-tangents-<format>.txt for a comparison across
 * builds or commits -- along knots 0 and 3 under the following tau, refined
 * (the loop's) and the bare back-solve, every entry, and d psi_ax.
 */
BOOST_AUTO_TEST_CASE( theLoopsTangentsWritten, *boost::unit_test::disabled() )
{
	char const *const format = sizeof( mfem::real_t ) == sizeof( double ) ? "double" : "single";
	std::string const file = std::string( "ReconstructionTangent-tangents-" ) + format + ".txt";
	std::FILE *out = std::fopen( file.c_str(), "w" );
	BOOST_TEST_REQUIRE( out != nullptr );
	Machine &m = followingTau();
	mfem::Vector const state( m.solver->state() );
	m.solver->linearise( state );
	for ( std::size_t j : { std::size_t( 0 ), std::size_t( 3 ) } )
	{
		mfem::Vector dRdu;
		m.solver->assembleGGPrimeDerivative( state, *m.spline.cardinalGGPrime( j ), dRdu );
		for ( int passes : { meq::GradShafranovSolver::linearisedRefinementPasses, 0 } )
		{
			mfem::Vector dx;
			std::vector<double> ds;
			m.solver->linearisedTangent( dRdu, {}, nullptr, dx, ds, passes );
			std::fprintf( out, "tangent %zu passes %d dpsiax %.17g\n", j, passes, ds.empty() ? 0.0 : ds[ 0 ] );
			for ( int i = 0; i < dx.Size(); ++i )
				std::fprintf( out, "x %zu %d %d %.17g\n", j, passes, i, dx( i ) );
		}
	}
	std::fclose( out );
}
