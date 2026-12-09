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
 * so F_h equals L to round-off at every rung. D_h against L is the frozen
 * map's miss: what it leaves out is tau's own derivative, and nothing else
 * moves between the two. D_h against a tangent under test -- reconstructFields(),
 * which carries that derivative -- is the tangent's miss. Each is read
 * against the ladder's own spread, D_h's change from the rung before.
 *
 * Every figure is a dof max, relative to that quantity's max over D_h at the
 * rung. The settled rung is one whose step crosses no kink of tau
 * (measureReconstructionMiss()). The labels and the
 * source's parameters are held unless the caller moves them with the state
 * (measureReconstructionMiss()'s @a moveSource).
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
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
		/// The face points (followingTauReading(), at both rules) that
		/// switchedPoints() counts between x0 and x0 + h dx or x0 - h dx: a
		/// jump of c, or of tau's second derivative, inside the step.
		int switched = 0;
	};

	struct ReconstructionMiss
	{
		std::vector<ReconstructionRung> rungs;
		/// Per quantity, at the rung the ladder has settled at (below) the
		/// relative miss and the change of D_h from the rung before, the
		/// ladder's spread; and the largest relative control.
		double miss[ 4 ] = {}, control[ 4 ] = {}, spread[ 4 ] = {};
		/// The settled rung's step, per quantity.
		double settledStep[ 4 ] = {};
		/// Whether two neighbouring rungs switch no face point.
		bool resolved = false;
	};

	/// A face point's place against tau's join to its floor
	/// (followingTauJoin()): 0 on the floor, 2 on the following branch, 1
	/// inside the join, whose edges are tau's second derivative's jumps.
	inline int joinRegion( meq::GradShafranovSolver::FaceReading const &r )
	{
		return !( r.weight > 0.0 ) ? 0 : r.weight < 1.0 ? 1 : 2;
	}

	/// How many of @a at's points differ from @a base's in what costs a
	/// difference its order: the admission, where tau reads the pointwise c
	/// (or whether it reads cbar_K), whose gate jumps; or the place against
	/// tau's join (joinRegion()), whose edges jump in tau's second
	/// derivative, so that a step across one keeps O( h ) per point there
	/// and not the difference's O( h^2 ). Not an admission where tau
	/// reads the element's reaction cbar_K, which has no gate.
	inline int switchedPoints( std::vector<meq::GradShafranovSolver::FaceReading> const &base,
	                           std::vector<meq::GradShafranovSolver::FaceReading> const &at )
	{
		int out = 0;
		for ( std::size_t i = 0; i < std::min( base.size(), at.size() ); ++i )
			out += base[ i ].elementReaction != at[ i ].elementReaction
			       || ( !base[ i ].elementReaction && base[ i ].admitted != at[ i ].admitted )
			       || joinRegion( base[ i ] ) != joinRegion( at[ i ] ) ? 1 : 0;
		return out;
	}

	/**
	 * The comparison along @a dx at the solver's solved state, after a
	 * postProcess(), at relative steps @a steps -- each h = step |x0|/|dx| in
	 * dof max -- descending. Prints one table under @a name. The miss is read
	 * against @a tangent where it is given -- the tangent under test -- and
	 * against the frozen map L otherwise; the control is against L either way.
	 * @a moveSource, where given, moves what else the direction moves in the
	 * source (labels, profile parameters) by t times their rates before each
	 * reconstruction at x0 + t dx, and back with t = 0: the difference is then
	 * the reconstruction's total derivative, and the control, whose tau still
	 * reads the moved source, is not one.
	 *
	 * THE GATE AND THE JOIN. Where tau reads the pointwise c on the cut rule,
	 * c is gated (cutAdmits()), so a step that takes a face point across the
	 * gate differences across a jump of c, and no tangent meets it. tau's
	 * join to its floor is C^1 (followingTauJoin()): crossing one of its
	 * edges costs a face point's difference h times the jump of its second
	 * derivative, a first-order error the difference's own order does not
	 * cancel (switchedPoints()). The settled rung
	 * is read off the rungs that, with the rung before, switch no face point.
	 * The switches are read at both rules the reconstruction reads tau at
	 * (followingTauReading()): the face integrators', which the total flux
	 * takes, and the local problems' one-sided enriched one.
	 */
	inline ReconstructionMiss measureReconstructionMiss( meq::GradShafranovSolver &solver, mfem::Vector const &dx,
	                                                     std::string const &name,
	                                                     std::vector<double> const &steps,
	                                                     ReconstructedFields const *tangent = nullptr,
	                                                     std::function<void( double )> const &moveSource = {} )
	{
		mfem::Vector const x0( solver.state() );
		ReconstructedFields const linear = reconstructedAt( solver, dx, &x0 );
		ReconstructedFields const &against = tangent ? *tangent : linear;
		double const scale = maxAbs( x0 )/maxAbs( dx );
		ReconstructionMiss out;
		// The kinks at both rules the reconstruction reads tau at: the face
		// integrators' (the total flux) and the enriched one-sided one (the
		// local problems), order 2 ( k + 1 ).
		int const enriched = 2*( solver.potentialSpace().GetMaxElementOrder() + 1 );
		std::vector<meq::GradShafranovSolver::FaceReading> const reading = solver.followingTauReading( x0 );
		std::vector<meq::GradShafranovSolver::FaceReading> const readingEnriched =
			solver.followingTauReading( x0, enriched );

		std::vector<ReconstructedFields> differences, frozenDifferences;
		for ( double step : steps )
		{
			double const h = step*scale;
			mfem::Vector plus( x0 ), minus( x0 );
			plus.Add( h, dx );
			minus.Add( -h, dx );
			auto move = [ & ]( double t )
			{
				if ( moveSource )
					moveSource( t );
			};
			ReconstructionRung rung;
			rung.step = step;
			move( h );
			ReconstructedFields const p = reconstructedAt( solver, plus, nullptr );
			ReconstructedFields const pf = reconstructedAt( solver, plus, &x0 );
			rung.switched += switchedPoints( reading, solver.followingTauReading( plus ) )
			                 + switchedPoints( readingEnriched, solver.followingTauReading( plus, enriched ) );
			move( -h );
			ReconstructedFields const m = reconstructedAt( solver, minus, nullptr );
			ReconstructedFields const mf = reconstructedAt( solver, minus, &x0 );
			rung.switched += switchedPoints( reading, solver.followingTauReading( minus ) )
			                 + switchedPoints( readingEnriched, solver.followingTauReading( minus, enriched ) );
			move( 0.0 );
			ReconstructedFields d, f;
			for ( int q = 0; q < 4; ++q )
			{
				d.quantity[ q ] = p.quantity[ q ];
				d.quantity[ q ] -= m.quantity[ q ];
				d.quantity[ q ] *= 1.0/( 2.0*h );
				f.quantity[ q ] = pf.quantity[ q ];
				f.quantity[ q ] -= mf.quantity[ q ];
				f.quantity[ q ] *= 1.0/( 2.0*h );
			}
			differences.push_back( d );
			frozenDifferences.push_back( f );
			out.rungs.push_back( rung );
		}

		std::printf( "\n  %s: |x0| %.3e, |dx| %.3e\n", name.c_str(), maxAbs( x0 ), maxAbs( dx ) );
		std::printf( "    %9s", "step" );
		for ( int q = 0; q < 4; ++q )
			std::printf( " | %-5s %9s %9s %9s", reconstructedName( q ), "miss", "control", "spread" );
		std::printf( " | kinks\n" );
		for ( std::size_t r = 0; r < out.rungs.size(); ++r )
		{
			ReconstructionRung &rung = out.rungs[ r ];
			for ( int q = 0; q < 4; ++q )
			{
				ReconstructedFields const &d = differences[ r ];
				rung.size[ q ] = maxAbs( d.quantity[ q ] );
				rung.miss[ q ] = maxApart( d.quantity[ q ], against.quantity[ q ] )/rung.size[ q ];
				rung.control[ q ] = maxApart( frozenDifferences[ r ].quantity[ q ], linear.quantity[ q ] )/rung.size[ q ];
				if ( r > 0 )
					rung.spread[ q ] = maxApart( d.quantity[ q ], differences[ r - 1 ].quantity[ q ] )/rung.size[ q ];
			}
			std::printf( "    %9.2e", rung.step );
			for ( int q = 0; q < 4; ++q )
				std::printf( " | %-5s %9.2e %9.2e %9.2e", "", rung.miss[ q ], rung.control[ q ], rung.spread[ q ] );
			std::printf( " | %d\n", rung.switched );
		}

		/*
		 * THE RUNG THE LADDER HAS SETTLED AT: of the rungs where neither it
		 * nor the rung before it switches a face point, the least change from
		 * the rung before. Without one, the least change over the ladder,
		 * and resolved is false.
		 */
		auto smooth = [ & ]( std::size_t r )
		{
			return r > 0 && out.rungs[ r ].switched == 0 && out.rungs[ r - 1 ].switched == 0;
		};
		for ( std::size_t r = 1; r < out.rungs.size(); ++r )
			out.resolved = out.resolved || smooth( r );
		for ( int q = 0; q < 4; ++q )
		{
			std::size_t settled = 0;
			for ( std::size_t r = 0; r < out.rungs.size(); ++r )
			{
				out.control[ q ] = std::max( out.control[ q ], out.rungs[ r ].control[ q ] );
				if ( r == 0 || ( out.resolved && !smooth( r ) ) )
					continue;
				if ( settled == 0 || out.rungs[ r ].spread[ q ] < out.rungs[ settled ].spread[ q ] )
					settled = r;
			}
			out.settledStep[ q ] = out.rungs[ settled ].step;
			out.miss[ q ] = out.rungs[ settled ].miss[ q ];
			out.spread[ q ] = out.rungs[ settled ].spread[ q ];
		}
		std::printf( "    settled%s", out.resolved ? "" : " (NO TWO RUNGS FREE OF A KINK)" );
		for ( int q = 0; q < 4; ++q )
			std::printf( "  %s %.2e at %.0e (spread %.2e)", reconstructedName( q ), out.miss[ q ],
			             out.settledStep[ q ], out.spread[ q ] );
		std::printf( "\n" );
		std::fflush( stdout );
		return out;
	}

	/// The largest miss over the ladder's spread at the settled rung, over the
	/// four quantities: above one, the ladder resolves what @a miss misses.
	inline double resolvedRatio( ReconstructionMiss const &miss )
	{
		double out = 0.0;
		for ( int q = 0; q < 4; ++q )
			out = std::max( out, miss.miss[ q ]/std::max( miss.spread[ q ], 1.0e-300 ) );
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
