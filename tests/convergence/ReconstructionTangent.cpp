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
 *     itself misses it by tau's own derivative: the measurement.
 *   * AND THE TANGENT THE LOOP READS, reconstructFields(), must be the
 *     derivative under a following tau. It refuses one today: MFEM's
 *     Reconstruct() has no way to take tau's derivative
 *     (../mfem-hdg-dev/doc/HDG-RECONSTRUCT-TAU-DERIVATIVE-FROM-MEQ.md). Red
 *     until that lands and MEQ hands it d tau.
 */
#define BOOST_TEST_MODULE ReconstructionTangent
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdio>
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
#include "convergence/ReconstructionMiss.hpp"

namespace
{
	double const g0 = 2.2;

	/// The ladder of relative steps, descending.
	std::vector<double> const ladder{ 1.0e-1, 3.0e-2, 1.0e-2, 3.0e-3, 1.0e-3, 3.0e-4, 1.0e-4 };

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

	/// theta = 10, the host default: how many face points it raises tau at is
	/// printed with each case.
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
 * UNDER A FOLLOWING tau, THE MEASUREMENT: the frozen map is still linear (the
 * control, asserted), and the reconstruction's own difference misses it by
 * tau's derivative (printed: M-575).
 */
BOOST_AUTO_TEST_CASE( theFrozenMapMissesTheFollowingTausDerivative )
{
	Machine &m = followingTau();
	printFollowing( m );
	for ( auto &[ name, dx ] : m.directions() )
	{
		meq::tests::ReconstructionMiss const miss =
			meq::tests::measureReconstructionMiss( *m.solver, dx, "following tau, " + name, ladder );
		meq::tests::ReconstructionRung const &first = miss.rungs.front();
		for ( int q = 0; q < 4; ++q )
		{
			BOOST_TEST( first.control[ q ] < meq::tests::linearDifferenceFloor( first.step ),
				meq::tests::reconstructedName( q ) << " along " << name << ": the frozen map's own "
				"difference misses it by " << first.control[ q ] << " at step " << first.step );
			std::printf( "    %s: the frozen map misses the derivative by %.3e, the ladder's spread %.3e\n",
			             meq::tests::reconstructedName( q ), miss.miss[ q ], miss.spread[ q ] );
		}
	}
}

/*
 * THE TANGENT THE q-DRIVEN LOOP READS IS THE RECONSTRUCTION'S DERIVATIVE UNDER
 * A FOLLOWING tau: reconstructFields() of a direction against the difference,
 * to the ladder's spread. RED until MFEM's reconstruction takes tau's
 * derivative and reconstructFields() hands it d tau (M-575).
 */
BOOST_AUTO_TEST_CASE( underAFollowingTauTheTangentIsTheReconstructionsDerivative )
{
	Machine &m = followingTau();
	for ( auto &[ name, dx ] : m.directions() )
	{
		meq::tests::ReconstructedFields tangent;
		try
		{
			tangent = meq::tests::tangentFields( *m.solver, dx );
		}
		catch ( std::logic_error const &refused )
		{
			BOOST_ERROR( "along " << name << ", reconstructFields() refuses the following tau: MFEM's "
				"Reconstruct() takes no d tau (HDG-RECONSTRUCT-TAU-DERIVATIVE-FROM-MEQ.md): " << refused.what() );
			continue;
		}
		meq::tests::ReconstructionMiss const miss = meq::tests::measureReconstructionMiss(
			*m.solver, dx, "following tau, the tangent, " + name, ladder, &tangent );
		for ( int q = 0; q < 4; ++q )
			BOOST_TEST( miss.miss[ q ] <= 2.0*miss.spread[ q ], meq::tests::reconstructedName( q ) << " along "
				<< name << ": the tangent misses the difference by " << miss.miss[ q ] << ", the ladder's spread "
				<< miss.spread[ q ] );
	}
}
