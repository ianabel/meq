#ifndef MEQ_TESTS_APPLIED_LINEARITY_HPP
#define MEQ_TESTS_APPLIED_LINEARITY_HPP

/*
 * THE RETAINED LINEARISATION'S APPLIED OPERATOR IS LINEAR TO WORKING PRECISION
 * (MEASUREMENTS.md M-582).
 *
 * GradShafranovSolver::applyLinearised() applies [ J C ; B D ] with J applied
 * and not through the factors: the residual's linear part recovered as the
 * difference of residuals at the state x and at x + s t, s t at x's own size,
 * every non-linear term of the residual held out, and their derivatives added.
 * Each of v, w and v + w moves the state to a different place, so whatever a
 * moved residual carries beyond J t -- a non-linear term evaluated there and
 * subtracted, which cancels only to the rounding of its own size -- comes
 * back as the miss ||A v + A w - A( v + w )||. It is asserted under
 * C u ||A|| ( ||v|| + ||w|| ), u real_t's epsilon, ||A|| the larger of
 * ||A v||/||v|| and ||A w||/||w||, C = 1e3: a row of J at k = 2 couples about
 * 1e2 entries, each rounding in the apply. One formula in both builds.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include "mfem.hpp"

#include "meq/GradShafranov.hpp"

namespace meq::tests
{
	/// One probe of applyLinearised()'s linearity.
	struct AppliedLinearity
	{
		double miss = 0.0;
		double bound = 0.0;
		double operatorNorm = 0.0;
	};

	/// The miss at @a solver's held linearisation (linearise() first), on two
	/// fixed oscillating directions over the state and the borders.
	inline AppliedLinearity appliedLinearity( meq::GradShafranovSolver const &solver )
	{
		double const u = static_cast<double>( std::numeric_limits<mfem::real_t>::epsilon() );
		double const operationCount = 1.0e3;
		int const n = solver.state().Size();
		std::size_t const nb = static_cast<std::size_t>( solver.linearisedBorders() );
		mfem::Vector v( n ), w( n ), sum( n );
		std::vector<double> dv( nb ), dw( nb ), dsum( nb );
		for ( int i = 0; i < n; ++i )
		{
			v( i ) = std::sin( 0.731*i + 0.3 );
			w( i ) = std::cos( 0.413*i + 1.9 );
		}
		for ( std::size_t j = 0; j < nb; ++j )
		{
			dv[ j ] = std::cos( 0.37*static_cast<double>( j ) );
			dw[ j ] = std::sin( 0.53*static_cast<double>( j ) + 0.7 );
			dsum[ j ] = dv[ j ] + dw[ j ];
		}
		sum = v;
		sum += w;
		mfem::Vector av, aw, asum;
		std::vector<double> bv, bw, bsum;
		solver.applyLinearised( v, dv, av, bv );
		solver.applyLinearised( w, dw, aw, bw );
		solver.applyLinearised( sum, dsum, asum, bsum );
		auto norm = []( mfem::Vector const &x, std::vector<double> const &b )
		{
			double total = x.Norml2()*x.Norml2();
			for ( double y : b )
				total += y*y;
			return std::sqrt( total );
		};
		AppliedLinearity out;
		out.operatorNorm = std::max( norm( av, bv )/norm( v, dv ), norm( aw, bw )/norm( w, dw ) );
		mfem::Vector miss( av );
		miss += aw;
		miss -= asum;
		std::vector<double> borderMiss( nb );
		for ( std::size_t j = 0; j < nb; ++j )
			borderMiss[ j ] = bv[ j ] + bw[ j ] - bsum[ j ];
		out.miss = norm( miss, borderMiss );
		out.bound = operationCount*u*out.operatorNorm*( norm( v, dv ) + norm( w, dw ) );
		return out;
	}
}

#endif
