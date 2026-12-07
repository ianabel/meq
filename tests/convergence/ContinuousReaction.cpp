/*
 * THE RESIDUAL IS CONTINUOUS AS A FACE POINT CROSSES A PROFILE KNOT, UNDER A
 * REACTION-FOLLOWING tau (GradShafranovSolver::setTauFollowsReaction()).
 *
 * The following tau reads c = ( 1/R ) dF/dpsi at every face point, and a
 * rotating source's dF/dpsi reads its profiles' curvature as a level. A
 * C^1 table's curvature jumps at every knot, so on the table's own c would,
 * and with it tau and the residual wherever a face point's psi crosses a
 * knot: a discrete problem with no root beside the jump, which holds
 * MaNTA's GF1 mirror at 4.4e-6 of its first residual. c reads
 * Profile::continuousCurvature() (meq::ContinuousCurvature; MEASUREMENTS.md
 * M-634); F and its Jacobian read the tables' own.
 *
 * THE FIXTURE: TableDerivative's bordered rotating box -- a normalised
 * rotating source, two species by the closed form, its tables in psi_N on
 * five intervals with a wave on top so their curvature jumps at each knot --
 * confined to its plasma on the standard box at n = 16, k = 2, solved with
 * the following tau, then perturbed by a non-smooth field so that u - u_hat
 * is not small at the face points, on the fixed rule and on the cut rule,
 * the cut rule continued from the fixed rule's answer. The direction is a shift s of psi_h
 * on the one element a chosen face point reads -- its shapes sum to one, so
 * every point of that element moves by s and no other point moves -- and the
 * chosen point, on the following branch, sits on a knot at s_k, to
 * rounding.
 *
 * WHAT IS ASSERTED, both arms:
 *
 *   * THE RESIDUAL'S JUMP AT s_k, each side's value at s_k extrapolated
 *     linearly from s_k +- eps and +- 2 eps, is no more than twice the
 *     second differences either side carry that extrapolation -- the
 *     remainder of a function continuous there -- and the evaluation's
 *     rounding. The control is the knot itself: c's slope differs either
 *     side of it, so the point is on a knot whose curvature jumps.
 *   * tau's DERIVATIVE ACROSS THE KNOT: c's central difference over
 *     [ s_k - h, s_k + h ] tends to the mean of the exact one-sided slopes
 *     EvalGrad() reads (FaceReading::reactionSlope) -- its miss falls at
 *     least by half as h falls by four. A step in c would make it grow by
 *     four.
 *   * The residual at the knot is the same to the bit on one thread and on
 *     every thread.
 *
 * WHAT IT DOES NOT COVER: a face point crossing a LABEL, where c steps
 * between its inside value and zero at j = 0 by the support's own design
 * (M-563) -- the precondition is that no face point's admission changes
 * within the steps; the frozen reconstruction and the border columns, whose
 * reads of c are the same reactionAt() under the same scope and are held to
 * differences of it in ReconstructionTangent and the border suites; and a
 * device, which has no form of a rotating source.
 */
#define BOOST_TEST_MODULE ContinuousReaction
#include <boost/test/unit_test.hpp>

#include "meq/GradShafranov.hpp"
#include "meq/Profiles.hpp"
#include "meq/RotatingSource.hpp"
#include "meq/Source.hpp"

#include "convergence/ConvergenceHarness.hpp"

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#ifdef MFEM_USE_OPENMP
	#include <omp.h>
#endif

namespace
{
	double const eps = std::numeric_limits<mfem::real_t>::epsilon();

	/// The following tau's margin: production's suggested theta
	/// (docs/configuration.rst).
	double const theta = 10.0;

	/// The tables' knots in psi_N.
	int const intervals = 5;

	std::shared_ptr<meq::SplineProfile const> wavy( double a, double b, double c, double wave, double frequency,
	                                                double phase )
	{
		return std::make_shared<meq::SplineProfile const>(
			[ = ]( double x ) { return a + b*x + c*x*x + wave*std::sin( frequency*x + phase ); },
			[ = ]( double x ) { return b + 2.0*c*x + wave*frequency*std::cos( frequency*x + phase ); }, intervals );
	}

	struct Fixture
	{
		std::unique_ptr<mfem::Mesh> mesh;
		std::vector<std::shared_ptr<meq::SplineProfile const>> tables;
		std::unique_ptr<meq::NormalisedRotatingSource> source;
		/// The wall's psi, below psi_bnd = 0, so the label is a curve inside
		/// the box and not the wall itself, which the cut rule could not cut.
		mfem::ConstantCoefficient wall{ -0.02 };
		std::unique_ptr<meq::GradShafranovSolver> solver;
	};

	std::unique_ptr<Fixture> solved( bool cutRule )
	{
		auto f = std::make_unique<Fixture>();
		// Two temperatures, the ions' density, omega and g g', as
		// TableDerivative's bordered case with a wave on each.
		f->tables = { wavy( 0.5, 0.15, 0.1, 0.03, 5.0, 0.0 ), wavy( 0.55, 0.15, 0.1, 0.03, 5.0, 1.0 ),
		              wavy( 0.1, 0.1, 0.02, 0.005, 4.0, 0.5 ), wavy( 1.2, 0.25, 0.1, 0.05, 6.0, 0.0 ),
		              wavy( 0.05, -0.02, 0.0, 0.0, 1.0, 0.0 ) };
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
		// Confined, so the cut rule has a label to cut at.
		f->source->setPlasmaSupport( true );
		f->mesh = std::make_unique<mfem::Mesh>( meq::tests::makeMesh( meq::tests::standardBox(), 16 ) );
		f->solver = std::make_unique<meq::GradShafranovSolver>( *f->mesh, 2 );
		meq::GradShafranovSolver &solver = *f->solver;
		// The start: a bump at the box's centre on the wall's level, psi_ax's
		// guess at its peak, so the confined plasma does not start empty.
		mfem::FunctionCoefficient guess( []( mfem::Vector const &x )
		{
			double const dr = x( 0 ) - 1.0, dz = x( 1 );
			double const t = 1.0 - ( dr*dr + dz*dz )/( 0.35*0.35 );
			return ( t > 0.0 ? 0.12*t : 0.0 ) - 0.02;
		} );
		solver.setInitialGuess( guess );
		solver.setSource( *f->source, 0.1 );
		solver.setBoundaryData( f->wall );
		solver.setTauFollowsReaction( theta );
		solver.setNewtonControl( 1.0e-10, 1.0e-14, 40 );
		solver.solve();
		if ( cutRule )
		{
			// Continued from the fixed rule's answer, so both arms read the
			// same root: cold from the bump the cut rule's bordered Newton
			// stops on elements cut into more than one arc.
			solver.setInitialState( solver.state(), {} );
			solver.setCutPlasmaEdge( true );
			solver.solve();
		}
		return f;
	}

	/// The non-essential entries of the state.
	struct Directions
	{
		mfem::Vector perturbation;
	};

	Directions directionsOf( meq::GradShafranovSolver &solver, double amplitude )
	{
		mfem::Vector const &state = solver.state();
		int const size = state.Size();
		int const traceStart = size - solver.reducedSolution().Size();
		std::vector<bool> essential( static_cast<std::size_t>( size ), false );
		mfem::Array<int> const &dofs = solver.essentialTraceDofs();
		for ( int i = 0; i < dofs.Size(); ++i )
			essential[ static_cast<std::size_t>( traceStart + dofs[ i ] ) ] = true;
		Directions out;
		out.perturbation.SetSize( size );
		for ( int i = 0; i < size; ++i )
		{
			bool const free = !essential[ static_cast<std::size_t>( i ) ];
			out.perturbation( i ) = free ? amplitude*std::sin( 1.7*i + 0.4 ) : 0.0;
		}
		return out;
	}

	/// One on @a element's psi_h dofs, zero elsewhere.
	mfem::Vector elementShift( meq::GradShafranovSolver &solver, int element )
	{
		mfem::Vector out( solver.state().Size() );
		out = 0.0;
		int const potentialStart = solver.fluxSpace().GetVSize();
		mfem::Array<int> dofs;
		solver.potentialSpace().GetElementDofs( element, dofs );
		for ( int i = 0; i < dofs.Size(); ++i )
			out( potentialStart + dofs[ i ] ) = 1.0;
		return out;
	}

	mfem::Vector shifted( mfem::Vector const &base, mfem::Vector const &shift, double s )
	{
		mfem::Vector out( base );
		out.Add( s, shift );
		return out;
	}

	struct Knot
	{
		std::size_t point = 0;
		double at = 0.0;       ///< s_k
		double knot = 0.0;     ///< the knot in psi_N
	};

	/// Every following face point against every interior knot in psi_N,
	/// nearest first: the shift s_k that puts the point on the knot.
	std::vector<Knot> knotsByDistance( std::vector<meq::GradShafranovSolver::FaceReading> const &reading,
	                                   double axis, double boundary )
	{
		std::vector<Knot> out;
		double const span = axis - boundary;
		for ( std::size_t p = 0; p < reading.size(); ++p )
		{
			if ( !reading[ p ].following )
				continue;
			for ( int k = 1; k < intervals; ++k )
			{
				double const knot = static_cast<double>( k )/intervals;
				out.push_back( { p, boundary + knot*span - reading[ p ].total, knot } );
			}
		}
		std::sort( out.begin(), out.end(),
		           []( Knot const &a, Knot const &b ) { return std::abs( a.at ) < std::abs( b.at ); } );
		return out;
	}

	double maxNorm( mfem::Vector const &v )
	{
		return v.Normlinf();
	}

	void runArm( bool cutRule )
	{
		char const *const arm = cutRule ? "the cut rule" : "the fixed rule";
		std::unique_ptr<Fixture> f = solved( cutRule );
		meq::GradShafranovSolver &solver = *f->solver;
		double const axis = f->source->normalisation();
		double const boundary = f->source->boundaryNormalisation();
		double const span = axis - boundary;
		std::printf( "  %s: psi_ax %.6e, psi_bnd %.6e, %d Newton iterations\n", arm, axis, boundary,
		             solver.newtonIterations() );
		BOOST_TEST_REQUIRE( std::abs( span ) > 1.0e-2, arm << ": the solve left no plasma, psi_ax - psi_bnd = "
		                    << span );
		Directions const d = directionsOf( solver, 1.0e-3*std::abs( span ) );
		mfem::Vector perturbed( solver.state() );
		perturbed += d.perturbation;

		// The derivative's widest step: a sixteenth of a knot interval in
		// psi, so no other knot of the point's is within it.
		double const widest = std::abs( span )/intervals/16.0;
		auto readingNear = [ & ]( mfem::Vector const &base, mfem::Vector const &shift, double s )
		{
			return solver.followingTauReading( shifted( base, shift, s ) );
		};

		// THE PRECONDITION: the nearest following point and knot over whose
		// widest step no face point's admission changes and the point stays
		// on the following branch. The candidates are tried nearest first.
		auto const first = solver.followingTauReading( perturbed );
		std::vector<Knot> const candidates = knotsByDistance( first, axis, boundary );
		BOOST_TEST_REQUIRE( !candidates.empty(), arm << ": no face point is on the following branch" );
		Knot knot;
		bool found = false;
		std::size_t tried = 0;
		for ( Knot const &candidate : candidates )
		{
			if ( ++tried > 32 )
				break;
			mfem::Vector const shift = elementShift( solver, first[ candidate.point ].element );
			mfem::Vector const base = shifted( perturbed, shift, candidate.at );
			auto const centre = readingNear( base, shift, 0.0 );
			bool held = centre[ candidate.point ].following;
			for ( double s : { -widest, widest } )
			{
				auto const moved = readingNear( base, shift, s );
				for ( std::size_t p = 0; held && p < moved.size(); ++p )
					held = moved[ p ].admitted == centre[ p ].admitted;
				held = held && moved[ candidate.point ].following;
			}
			if ( held )
			{
				knot = candidate;
				found = true;
				break;
			}
		}
		BOOST_TEST_REQUIRE( found, arm << ": of the " << tried - 1 << " nearest following points and knots, every "
		                    "one has a face point change its admission, or leaves the following branch, within "
		                    << widest << " of the knot" );
		mfem::Vector const shift = elementShift( solver, first[ knot.point ].element );
		mfem::Vector const atKnot = shifted( perturbed, shift, knot.at );
		auto readingAt = [ & ]( double s ) { return readingNear( atKnot, shift, s ); };
		auto const centre = readingAt( 0.0 );
		std::printf( "  %s: %zu face points, %d following; the point at R = %.4f, z = %.4f on the knot psi_N = %.1f "
		             "(%.3e off it in psi), candidate %zu\n", arm, centre.size(),
		             static_cast<int>( std::count_if( centre.begin(), centre.end(),
		                                              []( auto const &r ) { return r.following; } ) ),
		             centre[ knot.point ].radius, centre[ knot.point ].z, knot.knot,
		             centre[ knot.point ].total - ( boundary + knot.knot*span ), tried );

		// THE RESIDUAL'S JUMP at the knot, by one-sided linear extrapolation.
		double const step = std::sqrt( eps )*std::abs( span );
		std::vector<mfem::Vector> r( 7 );
		for ( int i = -3; i <= 3; ++i )
			solver.evaluateResidual( shifted( atKnot, shift, i*step ), r[ static_cast<std::size_t>( i + 3 ) ] );
		auto at = [ & ]( int i ) -> mfem::Vector const & { return r[ static_cast<std::size_t>( i + 3 ) ]; };
		mfem::Vector jump( at( 1 ) );
		jump *= 2.0;
		jump -= at( 2 );
		jump.Add( -2.0, at( -1 ) );
		jump += at( -2 );
		auto second = [ & ]( int sign )
		{
			mfem::Vector out( at( 3*sign ) );
			out.Add( -2.0, at( 2*sign ) );
			out += at( sign );
			return maxNorm( out );
		};
		double largest = 0.0;
		for ( mfem::Vector const &v : r )
			largest = std::max( largest, maxNorm( v ) );
		double const rounding = 6.0*16.0*eps*largest;
		double const bound = 2.0*( second( 1 ) + second( -1 ) ) + rounding;
		std::printf( "  %s: the residual's jump at the knot %.3e, against %.3e (second differences %.3e and %.3e, "
		             "rounding %.3e; |R| %.3e)\n", arm, maxNorm( jump ), bound, second( -1 ), second( 1 ), rounding,
		             largest );
		BOOST_TEST( maxNorm( jump ) <= bound, arm << ": the residual jumps by " << maxNorm( jump ) << " as a face "
		            "point crosses a knot, against " << bound );

		// THE CONTROL: c's exact slope differs either side of the knot.
		auto const below = readingAt( -step ), above = readingAt( step );
		double const slopeBelow = below[ knot.point ].reactionSlope, slopeAbove = above[ knot.point ].reactionSlope;
		double const slopeNoise = 16.0*eps*( std::abs( slopeBelow ) + std::abs( slopeAbove ) );
		std::printf( "  %s: c's slope either side of the knot %.6e and %.6e\n", arm, slopeBelow, slopeAbove );
		BOOST_TEST( std::abs( slopeAbove - slopeBelow ) > slopeNoise,
		            arm << ": c's slope does not change across the knot, so the point is not on one" );

		// tau's DERIVATIVE ACROSS THE KNOT: c's central difference against the
		// mean of the exact one-sided slopes, at h, h/4 and h/16.
		double const mean = 0.5*( slopeBelow + slopeAbove );
		std::vector<double> misses;
		for ( double h : { widest, widest/4.0, widest/16.0 } )
		{
			double const difference = ( readingAt( h )[ knot.point ].reaction
			                            - readingAt( -h )[ knot.point ].reaction )/( 2.0*h );
			misses.push_back( std::abs( difference - mean ) );
			std::printf( "  %s: h = %.3e, central difference %.6e, miss %.3e\n", arm, h, difference, misses.back() );
		}
		double const c = std::abs( centre[ knot.point ].reaction );
		for ( std::size_t i = 1; i < misses.size(); ++i )
		{
			double const h = widest/std::pow( 4.0, static_cast<double>( i ) );
			double const roundingMiss = 16.0*eps*c/h;
			BOOST_TEST( misses[ i ] <= 0.5*misses[ i - 1 ] + roundingMiss,
			            arm << ": c's central difference across the knot misses the mean one-sided slope by "
			            << misses[ i ] << " at h = " << h << ", against " << misses[ i - 1 ] << " at four times "
			            "that: it does not converge to EvalGrad()'s slopes" );
		}

#ifdef MFEM_USE_OPENMP
		// ONE THREAD AND EVERY THREAD: the scope is each thread's own.
		int const threads = omp_get_max_threads();
		omp_set_num_threads( 1 );
		mfem::Vector serial;
		solver.evaluateResidual( atKnot, serial );
		omp_set_num_threads( threads );
		mfem::Vector threaded;
		solver.evaluateResidual( atKnot, threaded );
		int differ = 0;
		for ( int i = 0; i < serial.Size(); ++i )
			differ += serial( i ) != threaded( i ) ? 1 : 0;
		BOOST_TEST( differ == 0, arm << ": " << differ << " entries of the residual at the knot differ between one "
		            "thread and " << threads );
#endif
	}
}

BOOST_AUTO_TEST_CASE( theResidualIsContinuousAsAFacePointCrossesAKnotOnTheFixedRule )
{
	runArm( false );
}

BOOST_AUTO_TEST_CASE( theResidualIsContinuousAsAFacePointCrossesAKnotOnTheCutRule )
{
	runArm( true );
}
