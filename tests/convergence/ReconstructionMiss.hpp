#ifndef MEQ_TESTS_RECONSTRUCTION_MISS_HPP
#define MEQ_TESTS_RECONSTRUCTION_MISS_HPP

/*
 * THE RECONSTRUCTION'S LINEARISATION AGAINST A CENTRAL DIFFERENCE OF THE
 * RECONSTRUCTION ITSELF (MEASUREMENTS.md M-575).
 *
 * GradShafranovSolver::reconstructState( x ) is psi* and q* of the state x as
 * postProcess() would make them were x the solution: a reaction-following tau
 * read at x's own psi. Its derivative at the solved state x0 along dx is what
 * a tangent's psi* has to be. Three things are compared along dx, at four
 * quantities -- psi*, q*, and the continuous psi~ and q~ the solver's kept
 * interpolant makes of them with the state's trace:
 *
 *   D_h   the central difference of reconstructState() at step h,
 *   F_h   the same with tau frozen at x0 (reconstructState( ., x0 )),
 *   L     the frozen-coefficient map of dx, reconstructState( dx, x0 ),
 *
 * on a ladder of steps. F_h against L is the control: the frozen map is linear,
 * so F_h equals L to round-off at every rung. D_h against L is the miss: what
 * the frozen map leaves out is tau's own derivative, and nothing else moves
 * between the two. Each miss is read against the ladder's own spread, the
 * largest change of D_h between neighbouring rungs.
 *
 * Every figure is a dof max, relative to that quantity's max over D_h at the
 * rung. What it does NOT cover: the labels and the source's parameters are
 * held, so tau's derivative through psi_ax, psi_bnd or a profile's knots --
 * which a q-driven tangent also moves -- is not differenced here.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "mfem.hpp"
#include "meq/ContinuousField.hpp"
#include "meq/GradShafranov.hpp"

namespace meq::tests
{
	/// psi*, q*, psi~ and q~ of one state, as four flat vectors.
	struct ReconstructedFields
	{
		mfem::Vector quantity[ 4 ];
	};

	inline char const *reconstructedName( int i )
	{
		static char const *const names[ 4 ] = { "psi*", "q*", "psi~", "q~" };
		return names[ i ];
	}

	/// psi* and q* of @a state with the continuous pair of them and the
	/// state's own trace.
	inline ReconstructedFields withContinuous( meq::GradShafranovSolver &solver, mfem::Vector const &state,
	                                          mfem::GridFunction const &psiStar, mfem::GridFunction const &qStar )
	{
		mfem::GridFunction trace( solver.trace() );
		int const offset = solver.fluxSpace().GetVSize() + solver.potentialSpace().GetVSize();
		mfem::real_t const *s = state.HostRead();
		mfem::real_t *t = trace.HostWrite();
		for ( int i = 0; i < trace.Size(); ++i )
			t[ i ] = s[ offset + i ];
		meq::ContinuousFields const continuous = solver.continuousInterpolant().apply( psiStar, qStar, trace );
		ReconstructedFields out;
		out.quantity[ 0 ] = psiStar;
		out.quantity[ 1 ] = qStar;
		out.quantity[ 2 ] = *continuous.potential;
		out.quantity[ 3 ] = *continuous.flux;
		for ( mfem::Vector &v : out.quantity )
			v.HostRead();
		return out;
	}

	/// reconstructState( @a state, @a frozenAt ) and the continuous pair of it.
	inline ReconstructedFields reconstructedAt( meq::GradShafranovSolver &solver, mfem::Vector const &state,
	                                           mfem::Vector const *frozenAt )
	{
		mfem::GridFunction psiStar( solver.postProcessedPotential() );
		mfem::GridFunction qStar( solver.postProcessedFlux() );
		solver.reconstructState( state, psiStar, qStar, frozenAt );
		return withContinuous( solver, state, psiStar, qStar );
	}

	/// The tangent the q-driven loop reads: reconstructFields() of @a dx, and
	/// the continuous pair of it.
	inline ReconstructedFields tangentFields( meq::GradShafranovSolver &solver, mfem::Vector const &dx )
	{
		mfem::GridFunction psiStar( solver.postProcessedPotential() );
		mfem::GridFunction qStar( solver.postProcessedFlux() );
		solver.reconstructFields( dx, psiStar, qStar );
		return withContinuous( solver, dx, psiStar, qStar );
	}

	/**
	 * What a difference of two reconstructions at relative step @a step
	 * resolves of a linear map, relative: roundOffFloor()'s 2048 eps on each
	 * reconstruction, over the step. 4.5e-12 at a step of 0.1 in double, where
	 * a linear map's difference reads 1e-13; a frozen coefficient left moving
	 * reads 1e-4 (M-575).
	 */
	inline double linearDifferenceFloor( double step )
	{
		return 2048.0*static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() )/step;
	}

	inline double maxAbs( mfem::Vector const &v )
	{
		double out = 0.0;
		mfem::real_t const *x = v.HostRead();
		for ( int i = 0; i < v.Size(); ++i )
			out = std::max( out, std::abs( static_cast<double>( x[ i ] ) ) );
		return out;
	}

	inline double maxApart( mfem::Vector const &a, mfem::Vector const &b )
	{
		double out = 0.0;
		mfem::real_t const *x = a.HostRead();
		mfem::real_t const *y = b.HostRead();
		for ( int i = 0; i < a.Size(); ++i )
			out = std::max( out, std::abs( static_cast<double>( x[ i ] ) - static_cast<double>( y[ i ] ) ) );
		return out;
	}

	/// One rung of the ladder: the relative step, and per quantity the miss
	/// | D_h - L |, the control | F_h - L | and the size | D_h |.
	struct ReconstructionRung
	{
		double step = 0.0;
		double miss[ 4 ] = {}, control[ 4 ] = {}, size[ 4 ] = {};
		/// | D_h - D_{previous rung} |, zero on the first rung.
		double spread[ 4 ] = {};
	};

	struct ReconstructionMiss
	{
		std::vector<ReconstructionRung> rungs;
		/// Per quantity, at the rung the ladder has settled at -- the least
		/// change of D_h from the rung before -- the relative miss and that
		/// change, the ladder's spread; and the largest relative control.
		double miss[ 4 ] = {}, control[ 4 ] = {}, spread[ 4 ] = {};
	};

	/**
	 * The comparison along @a dx at the solver's solved state, after a
	 * postProcess(), at relative steps @a steps -- each h = step |x0|/|dx| in
	 * dof max -- descending. Prints one table under @a name. The miss is read
	 * against @a tangent where it is given -- the tangent under test -- and
	 * against the frozen map L otherwise; the control is against L either way.
	 */
	inline ReconstructionMiss measureReconstructionMiss( meq::GradShafranovSolver &solver, mfem::Vector const &dx,
	                                                     std::string const &name,
	                                                     std::vector<double> const &steps,
	                                                     ReconstructedFields const *tangent = nullptr )
	{
		mfem::Vector const x0( solver.state() );
		ReconstructedFields const linear = reconstructedAt( solver, dx, &x0 );
		ReconstructedFields const &against = tangent ? *tangent : linear;
		double const scale = maxAbs( x0 )/maxAbs( dx );
		ReconstructionMiss out;
		std::vector<ReconstructedFields> differences;
		std::printf( "\n  %s: |x0| %.3e, |dx| %.3e\n", name.c_str(), maxAbs( x0 ), maxAbs( dx ) );
		std::printf( "    %9s", "step" );
		for ( int q = 0; q < 4; ++q )
			std::printf( " | %-5s %9s %9s %9s", reconstructedName( q ), "miss", "control", "spread" );
		std::printf( "\n" );
		for ( double step : steps )
		{
			double const h = step*scale;
			mfem::Vector plus( x0 ), minus( x0 );
			plus.Add( h, dx );
			minus.Add( -h, dx );
			ReconstructedFields const p = reconstructedAt( solver, plus, nullptr );
			ReconstructedFields const m = reconstructedAt( solver, minus, nullptr );
			ReconstructedFields const pf = reconstructedAt( solver, plus, &x0 );
			ReconstructedFields const mf = reconstructedAt( solver, minus, &x0 );
			ReconstructedFields d, f;
			ReconstructionRung rung;
			rung.step = step;
			for ( int q = 0; q < 4; ++q )
			{
				d.quantity[ q ] = p.quantity[ q ];
				d.quantity[ q ] -= m.quantity[ q ];
				d.quantity[ q ] *= 1.0/( 2.0*h );
				f.quantity[ q ] = pf.quantity[ q ];
				f.quantity[ q ] -= mf.quantity[ q ];
				f.quantity[ q ] *= 1.0/( 2.0*h );
				rung.size[ q ] = maxAbs( d.quantity[ q ] );
				rung.miss[ q ] = maxApart( d.quantity[ q ], against.quantity[ q ] )/rung.size[ q ];
				rung.control[ q ] = maxApart( f.quantity[ q ], linear.quantity[ q ] )/rung.size[ q ];
				if ( !differences.empty() )
					rung.spread[ q ] = maxApart( d.quantity[ q ], differences.back().quantity[ q ] )/rung.size[ q ];
			}
			differences.push_back( d );
			out.rungs.push_back( rung );
			std::printf( "    %9.2e", step );
			for ( int q = 0; q < 4; ++q )
				std::printf( " | %-5s %9.2e %9.2e %9.2e", "", rung.miss[ q ], rung.control[ q ], rung.spread[ q ] );
			std::printf( "\n" );
		}
		for ( int q = 0; q < 4; ++q )
		{
			// The rung the ladder has settled at: the least change from the
			// rung before it. The first rung has no spread of its own.
			std::size_t settled = out.rungs.size() > 1 ? 1 : 0;
			for ( std::size_t r = 0; r < out.rungs.size(); ++r )
			{
				out.control[ q ] = std::max( out.control[ q ], out.rungs[ r ].control[ q ] );
				if ( r >= 1 && out.rungs[ r ].spread[ q ] < out.rungs[ settled ].spread[ q ] )
					settled = r;
			}
			out.miss[ q ] = out.rungs[ settled ].miss[ q ];
			out.spread[ q ] = out.rungs[ settled ].spread[ q ];
		}
		std::printf( "    settled" );
		for ( int q = 0; q < 4; ++q )
			std::printf( "  %s %.2e (spread %.2e, control %.2e)", reconstructedName( q ), out.miss[ q ],
			             out.spread[ q ], out.control[ q ] );
		std::printf( "\n" );
		std::fflush( stdout );
		return out;
	}

	/// How many of the face points the face integrators visit are on the
	/// following branch at the solved state, of how many.
	inline std::pair<int, int> followingPoints( meq::GradShafranovSolver const &solver )
	{
		std::vector<meq::GradShafranovSolver::FaceReading> const reading =
			solver.followingTauReading( solver.state() );
		int following = 0;
		for ( auto const &point : reading )
			following += point.following ? 1 : 0;
		return { following, static_cast<int>( reading.size() ) };
	}
}

#endif
