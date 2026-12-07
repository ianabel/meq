#include "NewtonTail.hpp"

#include <cmath>
#include <cstddef>

namespace meq
{
	LinearTail linearTail( std::vector<double> const &residuals, std::vector<bool> const &fullNewton,
	                       bool stoppedAtRoundOff )
	{
		LinearTail out;
		int const end = static_cast<int>( residuals.size() ) - 1;
		if ( end < 3 )
			return out;
		auto r = [ & ]( int i ) { return residuals[ static_cast<std::size_t>( i ) ]; };
		auto full = [ & ]( int step )
		{
			return step >= 0 && step < static_cast<int>( fullNewton.size() )
			       && fullNewton[ static_cast<std::size_t>( step ) ];
		};
		// The floor, where the solve stopped on it: every residual within
		// floorBand of the last.
		int informative = end;
		if ( stoppedAtRoundOff )
			while ( informative >= 0 && r( informative ) <= floorBand*r( end ) )
				--informative;
		// Step i takes r_{i-1} to r_i; its order reads the triple ending at
		// r_i, which never starts at the guess: the first step measures how
		// far the guess was, not the Jacobian.
		auto linear = [ & ]( int i )
		{
			if ( !full( i - 1 ) || !full( i - 2 ) )
				return false;
			if ( !( r( i ) > 0.0 && r( i ) < r( i - 1 ) && r( i - 1 ) < r( i - 2 ) ) )
				return false;
			double const order = std::log( r( i )/r( i - 1 ) )/std::log( r( i - 1 )/r( i - 2 ) );
			return order <= linearOrderCeiling;
		};
		for ( int i = end; i >= 3; --i )
		{
			if ( i > informative )
				continue;
			bool const isLinear = linear( i );
			if ( !isLinear )
				break;
			// The step that ends the solve: its order is capped by the target
			// or the floor it landed under, so it counts for nothing.
			if ( i == end )
				continue;
			if ( out.last < 0 )
				out.last = i;
			out.first = i - 1;
			++out.steps;
		}
		if ( out.steps == 0 )
			return out;
		double const reduction = r( out.last )/r( out.first );
		double const firstContraction = r( out.first + 1 )/r( out.first );
		out.contraction = std::pow( reduction, 1.0/out.steps );
		// A quadratic tail from the same first step: after m steps the
		// residual has fallen by firstContraction^( 2^m - 1 ). The smallest m
		// that reaches the same reduction, to the rounding of the logarithms
		// (a constant contraction over n steps gives exactly n).
		double const needed = std::log( reduction )/std::log( firstContraction );
		int m = 1;
		while ( std::ldexp( 1.0, m ) - 1.0 < needed*( 1.0 - 1.0e-12 ) )
			++m;
		out.quadraticSteps = m;
		return out;
	}
}
