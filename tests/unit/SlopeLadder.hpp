#ifndef MEQ_TESTS_UNIT_SLOPELADDER_HPP
#define MEQ_TESTS_UNIT_SLOPELADDER_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>

/*
 * A SOURCE'S EXACT SLOPE AGAINST A LADDER OF DIFFERENCES: the control that
 * meq::NormalisedSource::fInsidePlasmaSlopes() and its kin are held to. The
 * five-point central difference, fourth order, at h, 2h and h/2 about the
 * point, and the exact slope must lie within the ladder's own spread,
 *
 *     | exact - D( h ) |  <=  | D( h ) - D( 2h ) | + | D( h ) - D( h/2 ) |
 *                              + ( 1 + 8 + 8 + 1 ) eps max_k | f_k |/( 12 h ),
 *
 * truncation, the ladder's rounding over the step, and the stencil's own
 * rounding of its five values, which is all there is where f is a
 * polynomial of degree four or less in the coordinate and the truncation
 * vanishes. h is ( 16 eps )^( 1/5 ) of @a scale, f's own scale: there a
 * truncation that does not vanish, ( h/scale )^4, is sixteen times the
 * rounding, eps scale/h, so the coarse rung, fifteen times the truncation,
 * carries the bound. Nothing is chosen. A slope that is exactly zero against
 * an f with no dependence reads a zero difference.
 */
namespace meq::tests
{
	struct SlopeMiss
	{
		double miss = 0.0;
		double spread = 0.0;
	};

	inline double fourthOrderDifference( std::function< double( double ) > const &f, double h,
	                                     double *largest = nullptr )
	{
		double const values[ 4 ] = { f( -2.0*h ), f( -h ), f( h ), f( 2.0*h ) };
		if ( largest )
			for ( double v : values )
				*largest = std::max( *largest, std::abs( v ) );
		return ( values[ 0 ] - 8.0*values[ 1 ] + 8.0*values[ 2 ] - values[ 3 ] )/( 12.0*h );
	}

	/// @a f( d ) the function at the point displaced by d; @a exact its slope
	/// there; @a scale the coordinate's own size. @a noise, where f is a
	/// difference of terms far larger than itself -- a residual near its
	/// root -- is f's measured evaluation noise, which the stencil's rounding
	/// takes in place of eps |f_k| when it is the larger.
	inline SlopeMiss slopeAgainstLadder( double exact, std::function< double( double ) > const &f, double scale,
	                                     double noise = 0.0 )
	{
		double const h = std::pow( 16.0*std::numeric_limits< double >::epsilon(), 0.2 )*scale;
		double largest = 0.0;
		double const coarse = fourthOrderDifference( f, 2.0*h );
		double const middle = fourthOrderDifference( f, h, &largest );
		double const fine = fourthOrderDifference( f, 0.5*h );
		SlopeMiss out;
		out.miss = std::abs( exact - middle );
		out.spread = std::abs( middle - coarse ) + std::abs( middle - fine )
		             + 18.0*std::max( std::numeric_limits< double >::epsilon()*largest, noise )/( 12.0*h );
		return out;
	}
}

#endif
