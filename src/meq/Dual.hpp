#pragma once

/**
 * meq::Dual -- A FIXED-WIDTH MULTI-DUAL NUMBER, AND THE IMPLICIT-FUNCTION STEP.
 *
 * Forward-mode derivatives along `Width` directions at once: a value and its
 * derivative along each direction, carried through ordinary arithmetic. Code
 * templated on its scalar runs on `double` for the answer and on
 * `Dual<double, W>` for the answer and its derivatives in W directions, from
 * the same source. MANTA-EQUILIBRIUM-PLAN.md MC-6's E' (the mirror
 * extraction's derivative) and the cut rule's motion in device-fallback are
 * its users.
 *
 * WHY NOT mfem::future::dual. MFEM's mixes a dual with a plain number through
 * `real_t`, so with MFEM built in single precision a `dual<double, ...>` times
 * a double rounds the double to float first, silently, and a single build of a
 * double-valued derivative loses seven digits wherever a constant multiplies
 * it. Here every mixed operation takes the dual's OWN scalar type, so the
 * precision is the one the caller chose, in either build.
 *
 * ROOT FINDS ARE NOT DIFFERENTIATED THROUGH THEIR ITERATIONS. A Newton or
 * bisection run in the dual type differentiates the iterations, which reach
 * the root's derivative only as they converge and cost every iteration again.
 * The root is found in the plain scalar, and its derivative is the implicit
 * function theorem's, given by ONE Newton step in the dual type from the
 * converged root: x = x* - F( x* )/F'( x* ), with F( x* ) evaluated in the dual
 * type. Its value part is held at x* -- the root as found, so the dual
 * replay's values are the plain run's bit for bit -- and its derivative part is
 * -dF/F', which is exact at the root (implicitRoot(), implicitRoot2()).
 *
 * A LEAST-SQUARES FIT IS THE SAME STEP on its optimality condition
 * A^T ( y - A c ) = 0, in Dual.cpp: implicitLeastSquares().
 *
 * Every member and operation is MFEM_HOST_DEVICE except implicitLeastSquares(),
 * which is host-only (Eigen).
 */

#include "mfem.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace meq
{
	namespace dualdetail
	{
		/// The scalar of a mixed operation, kept out of deduction so that a
		/// literal of another type converts to the dual's own.
		template< typename T >
		struct Identity
		{
			using Type = T;
		};
	}

	/// A value and its derivatives along Width directions.
	template< typename Real, int Width >
	struct Dual
	{
		static_assert( Width >= 1, "meq::Dual needs at least one direction" );

		Real value;
		Real gradient[ Width ];

		/// Zero, with no derivative.
		MFEM_HOST_DEVICE constexpr Dual() : value( Real( 0 ) ), gradient{} {}

		/// A constant: @a v with no derivative. Implicit, so a constant may
		/// stand wherever a dual is asked for.
		MFEM_HOST_DEVICE constexpr Dual( Real v ) : value( v ), gradient{} {} // NOLINT(google-explicit-constructor)

		/// An independent variable: @a v, with derivative one along
		/// @a direction and zero along the others.
		MFEM_HOST_DEVICE static constexpr Dual seeded( Real v, int direction )
		{
			Dual out( v );
			out.gradient[ direction ] = Real( 1 );
			return out;
		}
	};

	// ---------------------------------------------------------------- arithmetic

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator-( Dual< Real, W > const &a )
	{
		Dual< Real, W > out( -a.value );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = -a.gradient[ k ];
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator+( Dual< Real, W > const &a, Dual< Real, W > const &b )
	{
		Dual< Real, W > out( a.value + b.value );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = a.gradient[ k ] + b.gradient[ k ];
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator-( Dual< Real, W > const &a, Dual< Real, W > const &b )
	{
		Dual< Real, W > out( a.value - b.value );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = a.gradient[ k ] - b.gradient[ k ];
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator*( Dual< Real, W > const &a, Dual< Real, W > const &b )
	{
		Dual< Real, W > out( a.value*b.value );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = a.gradient[ k ]*b.value + a.value*b.gradient[ k ];
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator/( Dual< Real, W > const &a, Dual< Real, W > const &b )
	{
		Real const q = a.value/b.value;
		Dual< Real, W > out( q );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = ( a.gradient[ k ] - q*b.gradient[ k ] )/b.value;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator+( Dual< Real, W > const &a,
	                                                      typename dualdetail::Identity< Real >::Type b )
	{
		Dual< Real, W > out = a;
		out.value += b;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator+( typename dualdetail::Identity< Real >::Type a,
	                                                      Dual< Real, W > const &b )
	{
		return b + a;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator-( Dual< Real, W > const &a,
	                                                      typename dualdetail::Identity< Real >::Type b )
	{
		Dual< Real, W > out = a;
		out.value -= b;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator-( typename dualdetail::Identity< Real >::Type a,
	                                                      Dual< Real, W > const &b )
	{
		Dual< Real, W > out = -b;
		out.value += a;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator*( Dual< Real, W > const &a,
	                                                      typename dualdetail::Identity< Real >::Type b )
	{
		Dual< Real, W > out( a.value*b );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = a.gradient[ k ]*b;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator*( typename dualdetail::Identity< Real >::Type a,
	                                                      Dual< Real, W > const &b )
	{
		return b*a;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator/( Dual< Real, W > const &a,
	                                                      typename dualdetail::Identity< Real >::Type b )
	{
		Dual< Real, W > out( a.value/b );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = a.gradient[ k ]/b;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > operator/( typename dualdetail::Identity< Real >::Type a,
	                                                      Dual< Real, W > const &b )
	{
		Real const q = a/b.value;
		Dual< Real, W > out( q );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = -q*b.gradient[ k ]/b.value;
		return out;
	}

	template< typename Real, int W, typename Other >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > &operator+=( Dual< Real, W > &a, Other const &b )
	{
		return a = a + b;
	}

	template< typename Real, int W, typename Other >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > &operator-=( Dual< Real, W > &a, Other const &b )
	{
		return a = a - b;
	}

	template< typename Real, int W, typename Other >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > &operator*=( Dual< Real, W > &a, Other const &b )
	{
		return a = a*b;
	}

	template< typename Real, int W, typename Other >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > &operator/=( Dual< Real, W > &a, Other const &b )
	{
		return a = a/b;
	}

	// ------------------------------------------- comparisons: on the value alone

	/// The value of a dual, or a plain number itself: what a branch reads, so
	/// that code templated on its scalar takes the same branch in either.
	template< typename Real >
	MFEM_HOST_DEVICE constexpr Real valueOf( Real x )
	{
		return x;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Real valueOf( Dual< Real, W > const &x )
	{
		return x.value;
	}

#define MEQ_DUAL_COMPARISON( op )                                                                      \
	template< typename Real, int W >                                                                   \
	MFEM_HOST_DEVICE constexpr bool operator op( Dual< Real, W > const &a, Dual< Real, W > const &b ) \
	{                                                                                                  \
		return a.value op b.value;                                                                     \
	}                                                                                                  \
	template< typename Real, int W >                                                                   \
	MFEM_HOST_DEVICE constexpr bool operator op( Dual< Real, W > const &a,                             \
	                                             typename dualdetail::Identity< Real >::Type b )        \
	{                                                                                                  \
		return a.value op b;                                                                           \
	}                                                                                                  \
	template< typename Real, int W >                                                                   \
	MFEM_HOST_DEVICE constexpr bool operator op( typename dualdetail::Identity< Real >::Type a,        \
	                                             Dual< Real, W > const &b )                             \
	{                                                                                                  \
		return a op b.value;                                                                           \
	}
	MEQ_DUAL_COMPARISON( < )
	MEQ_DUAL_COMPARISON( <= )
	MEQ_DUAL_COMPARISON( > )
	MEQ_DUAL_COMPARISON( >= )
	MEQ_DUAL_COMPARISON( == )
	MEQ_DUAL_COMPARISON( != )
#undef MEQ_DUAL_COMPARISON

	// ------------------------------------------------------------------ functions

	namespace dualdetail
	{
		/// f( a ) with derivative f'( a.value ) along every direction.
		template< typename Real, int W >
		MFEM_HOST_DEVICE constexpr Dual< Real, W > chain( Dual< Real, W > const &a, Real f, Real fPrime )
		{
			Dual< Real, W > out( f );
			for ( int k = 0; k < W; ++k )
				out.gradient[ k ] = fPrime*a.gradient[ k ];
			return out;
		}
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > sqrt( Dual< Real, W > const &a )
	{
		using std::sqrt;
		Real const s = sqrt( a.value );
		return dualdetail::chain( a, s, Real( 0.5 )/s );
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > exp( Dual< Real, W > const &a )
	{
		using std::exp;
		Real const e = exp( a.value );
		return dualdetail::chain( a, e, e );
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > log( Dual< Real, W > const &a )
	{
		using std::log;
		return dualdetail::chain( a, Real( log( a.value ) ), Real( 1 )/a.value );
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > sin( Dual< Real, W > const &a )
	{
		using std::sin;
		using std::cos;
		return dualdetail::chain( a, Real( sin( a.value ) ), Real( cos( a.value ) ) );
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > cos( Dual< Real, W > const &a )
	{
		using std::sin;
		using std::cos;
		return dualdetail::chain( a, Real( cos( a.value ) ), Real( -sin( a.value ) ) );
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > atan( Dual< Real, W > const &a )
	{
		using std::atan;
		return dualdetail::chain( a, Real( atan( a.value ) ), Real( 1 )/( Real( 1 ) + a.value*a.value ) );
	}

	/// The angle of ( x, y ), atan2's argument order.
	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > atan2( Dual< Real, W > const &y, Dual< Real, W > const &x )
	{
		using std::atan2;
		Real const r2 = x.value*x.value + y.value*y.value;
		Dual< Real, W > out( Real( atan2( y.value, x.value ) ) );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = ( x.value*y.gradient[ k ] - y.value*x.gradient[ k ] )/r2;
		return out;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > hypot( Dual< Real, W > const &a, Dual< Real, W > const &b )
	{
		using std::hypot;
		Real const h = hypot( a.value, b.value );
		Dual< Real, W > out( h );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = ( a.value*a.gradient[ k ] + b.value*b.gradient[ k ] )/h;
		return out;
	}

	/// a^p for a constant exponent.
	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > pow( Dual< Real, W > const &a, typename dualdetail::Identity< Real >::Type p )
	{
		using std::pow;
		Real const f = pow( a.value, p );
		return dualdetail::chain( a, f, p*pow( a.value, p - Real( 1 ) ) );
	}

	/// |a|, with the derivative of the side a.value is on (+ at zero).
	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > abs( Dual< Real, W > const &a )
	{
		return a.value < Real( 0 ) ? -a : a;
	}

	template< typename Real, int W >
	MFEM_HOST_DEVICE Dual< Real, W > fabs( Dual< Real, W > const &a )
	{
		return abs( a );
	}

	// ------------------------------------------------ the implicit-function step

	/**
	 * THE ROOT OF F( x ) = 0 WITH ITS DERIVATIVES, from the root @a root found
	 * in the plain scalar, F evaluated AT that root in the dual type as
	 * @a residual, and F's derivative in x there as @a slope: one Newton step
	 * in the dual type. The value is @a root, as found; the derivative along
	 * each direction is -dF/slope, the implicit function theorem's.
	 *
	 * @a residual's value is not read: it is F( x* ), zero to the root find's
	 * tolerance, and folding it in would move the value off the root the
	 * plain run uses.
	 */
	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr Dual< Real, W > implicitRoot( Real root, Dual< Real, W > const &residual,
	                                                         typename dualdetail::Identity< Real >::Type slope )
	{
		Dual< Real, W > out( root );
		for ( int k = 0; k < W; ++k )
			out.gradient[ k ] = -residual.gradient[ k ]/slope;
		return out;
	}

	/**
	 * implicitRoot() for a root of two equations in two unknowns: @a root
	 * found in the plain scalar, F at it in the dual type as @a residual, and
	 * the Jacobian dF_i/dx_j at it as @a jacobian[ i ][ j ]. The derivatives
	 * solve J dx = -dF along each direction, by Cramer's rule.
	 */
	template< typename Real, int W >
	MFEM_HOST_DEVICE constexpr void implicitRoot2( Real const ( &root )[ 2 ], Dual< Real, W > const ( &residual )[ 2 ],
	                                               Real const ( &jacobian )[ 2 ][ 2 ], Dual< Real, W > ( &out )[ 2 ] )
	{
		Real const det = jacobian[ 0 ][ 0 ]*jacobian[ 1 ][ 1 ] - jacobian[ 0 ][ 1 ]*jacobian[ 1 ][ 0 ];
		out[ 0 ] = Dual< Real, W >( root[ 0 ] );
		out[ 1 ] = Dual< Real, W >( root[ 1 ] );
		for ( int k = 0; k < W; ++k )
		{
			Real const f0 = residual[ 0 ].gradient[ k ], f1 = residual[ 1 ].gradient[ k ];
			out[ 0 ].gradient[ k ] = -( jacobian[ 1 ][ 1 ]*f0 - jacobian[ 0 ][ 1 ]*f1 )/det;
			out[ 1 ].gradient[ k ] = -( jacobian[ 0 ][ 0 ]*f1 - jacobian[ 1 ][ 0 ]*f0 )/det;
		}
	}

	/**
	 * THE LEAST-SQUARES FIT c = argmin | y - A c | WITH ITS DERIVATIVES, from
	 * its optimality condition A^T ( y - A c ) = 0: differentiated,
	 *
	 *     A^T A dc = dA^T r + A^T ( dy - dA c ),    r = y - A c,
	 *
	 * solved along each direction through the base A's column-pivoted QR.
	 * Doubles only, host only. @a coefficients is the fit the plain run made
	 * (the values of the result are those, as found); @a design is A row-major,
	 * @a rows by @a columns, in the dual type, and @a data is y.
	 *
	 * @throws std::invalid_argument if the sizes disagree or A has not full
	 *         column rank.
	 */
	void implicitLeastSquares( int rows, int columns, int width, double const *design,
	                           double const *designTangents, double const *data, double const *dataTangents,
	                           double const *coefficients, double *coefficientTangents );

	template< int W >
	std::vector< Dual< double, W > > implicitLeastSquares( int rows, int columns,
	                                                        std::vector< Dual< double, W > > const &design,
	                                                        std::vector< Dual< double, W > > const &data,
	                                                        std::vector< double > const &coefficients )
	{
		std::size_t const entries = static_cast< std::size_t >( rows )*static_cast< std::size_t >( columns );
		if ( rows < 1 || columns < 1 || design.size() != entries || data.size() != static_cast< std::size_t >( rows )
		     || coefficients.size() != static_cast< std::size_t >( columns ) )
			throw std::invalid_argument( "meq::implicitLeastSquares: the design is rows by columns, the data "
			                             "one per row and the coefficients one per column" );
		std::vector< double > a( entries ), da( W*entries ), y( data.size() ), dy( W*data.size() );
		for ( std::size_t i = 0; i < entries; ++i )
		{
			a[ i ] = design[ i ].value;
			for ( int k = 0; k < W; ++k )
				da[ k*entries + i ] = design[ i ].gradient[ k ];
		}
		for ( std::size_t i = 0; i < data.size(); ++i )
		{
			y[ i ] = data[ i ].value;
			for ( int k = 0; k < W; ++k )
				dy[ k*data.size() + i ] = data[ i ].gradient[ k ];
		}
		std::vector< double > dc( W*coefficients.size() );
		implicitLeastSquares( rows, columns, W, a.data(), da.data(), y.data(), dy.data(), coefficients.data(),
		                      dc.data() );
		std::vector< Dual< double, W > > out( coefficients.size() );
		for ( std::size_t j = 0; j < coefficients.size(); ++j )
		{
			out[ j ] = Dual< double, W >( coefficients[ j ] );
			for ( int k = 0; k < W; ++k )
				out[ j ].gradient[ k ] = dc[ k*coefficients.size() + j ];
		}
		return out;
	}
}
