// Unit tests for meq::BandEdgeExtension: a mirror's profiles from the band
// [ alpha, 1 - alpha ] to the labels (PYTHON-PLAN.md PY-6, *The edge*).
//
// What is asserted, against closed forms written out here rather than read
// back from the class:
//
//   * the extension's knots are the shape functions of BandEdge.hpp, and the
//     band's are the band's, bit for bit;
//   * the tabulated extension, as the SplineProfile the source reads, is the
//     polynomial to bandEdgeTolerance of |v| + |w| at the derived interval
//     count, at every edge order and both smoothnesses, and exactly where the
//     polynomial is a cubic;
//   * the derivative against a central difference, to round-off, and the
//     transpose by the dot-product test, at width 1 (isotropic profiles);
//   * the sign checks either side of their closed-form thresholds, and the
//     band's ends against alpha.

#define BOOST_TEST_MODULE BandEdgeTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/BandEdge.hpp"
#include "meq/Profiles.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace
{
	double const eps = std::numeric_limits<double>::epsilon();

	/// The closed form of BandEdge.hpp's header, written out again: f( t )
	/// for the edge's v, w = D f' and kappa = D^2 f''.
	double closedForm( meq::BandEdgeKind kind, int j, int c, double t, double v, double w, double kappa )
	{
		double const u = t - 1.0;
		if ( kind == meq::BandEdgeKind::Held )
			return c == 1 ? v + w*( u + u*u/2.0 )
			              : v + w*( u - u*u*u/3.0 ) + kappa*( u*u/2.0 + u*u*u/3.0 );
		double const p = j + 1.0;
		double const c2 = c == 2 ? ( kappa - p*( p - 1.0 )*v - 2.0*p*( w - p*v ) )/2.0 : 0.0;
		return std::pow( t, p )*( v + ( w - p*v )*u + c2*u*u );
	}

	/// The rounding scale of edgeCurvature(): its terms' sizes, not their sum.
	double curvatureScale( meq::BandProfile const &b, int side )
	{
		std::size_t const e = side == 0 ? 0 : b.size() - 1;
		std::size_t const n = side == 0 ? 1 : b.size() - 2;
		double const h = std::fabs( b.x[ n ] - b.x[ e ] );
		double const d = b.x[ e ] - side;
		return d*d*( 12.0*( std::fabs( b.value[ e ] ) + std::fabs( b.value[ n ] ) )/( h*h )
		             + 6.0*( std::fabs( b.derivative[ e ] ) + std::fabs( b.derivative[ n ] ) )/h );
	}

	/// kappa = D^2 f'' at the band edge, f'' the band's Hermite cubic's on its
	/// edge interval, written out from the cubic's coefficients.
	double edgeCurvature( meq::BandProfile const &b, int side )
	{
		std::size_t const e = side == 0 ? 0 : b.size() - 1;
		std::size_t const n = side == 0 ? 1 : b.size() - 2;
		double const lo = std::min( b.x[ e ], b.x[ n ] ), hi = std::max( b.x[ e ], b.x[ n ] );
		std::size_t const i0 = side == 0 ? e : n, i1 = side == 0 ? n : e;
		double const h = hi - lo;
		// H''( s )/h^2 with H = f0 h00 + m0 h10 + f1 h01 + m1 h11, s = 0 or 1.
		double const f0 = b.value[ i0 ], f1 = b.value[ i1 ];
		double const m0 = b.derivative[ i0 ]*h, m1 = b.derivative[ i1 ]*h;
		double const s = side == 0 ? 0.0 : 1.0;
		double const second = f0*( 12.0*s - 6.0 ) + m0*( 6.0*s - 4.0 ) + f1*( 6.0 - 12.0*s ) + m1*( 6.0*s - 2.0 );
		double const d = b.x[ e ] - side;
		return second/( h*h )*d*d;
	}

	/// A band on [ alpha, 1 - alpha ]: knots at the Chebyshev-Gauss-Lobatto
	/// points of x in [ 0, 1 ], psi_N = alpha + ( 1 - 2 alpha ) x, as MaNTA's
	/// nodes would be, with the given values and slopes from a smooth
	/// positive profile plus a perturbation of size @a noise.
	meq::BandProfile band( double alpha, std::size_t knots, std::size_t width, std::mt19937 &random,
	                       double noise )
	{
		std::uniform_real_distribution<double> uniform( -1.0, 1.0 );
		meq::BandProfile out;
		out.width = width;
		for ( std::size_t i = 0; i < knots; ++i )
		{
			double const x = 0.5*( 1.0 - std::cos( M_PI*i/( knots - 1.0 ) ) );
			double const psiN = i + 1 == knots ? 1.0 - alpha : alpha + ( 1.0 - 2.0*alpha )*x;
			out.x.push_back( psiN );
			for ( std::size_t c = 0; c < width; ++c )
			{
				double const centre = 0.5 + 0.05*c;
				double const g = std::exp( -( psiN - centre )*( psiN - centre )/0.08 );
				out.value.push_back( ( 1.0 + c )*g + noise*uniform( random ) );
				out.derivative.push_back( -( 1.0 + c )*g*( psiN - centre )/0.04 + noise*uniform( random ) );
			}
		}
		return out;
	}

	meq::BandEdgeOptions options( double alpha, int j, int c, int intervals = 0 )
	{
		meq::BandEdgeOptions o;
		o.alpha = alpha;
		o.edgeOrder = j;
		o.smoothness = c;
		o.intervals = intervals;
		return o;
	}

	double dot( meq::BandProfile const &a, meq::BandProfile const &b )
	{
		double sum = 0.0;
		for ( std::size_t i = 0; i < a.value.size(); ++i )
			sum += a.value[ i ]*b.value[ i ] + a.derivative[ i ]*b.derivative[ i ];
		return sum;
	}

	double norm( meq::BandProfile const &a )
	{
		return std::sqrt( dot( a, a ) );
	}
}

BOOST_AUTO_TEST_CASE( eachSlotTakesItsKind )
{
	BOOST_TEST( ( meq::bandEdgeKindOfSlot( "species.electron.Density" ) == meq::BandEdgeKind::Vanishing ) );
	BOOST_TEST( ( meq::bandEdgeKindOfSlot( "species.deuterium.Temperature" ) == meq::BandEdgeKind::Held ) );
	BOOST_TEST( ( meq::bandEdgeKindOfSlot( "Omega" ) == meq::BandEdgeKind::Held ) );
	// The quantities shaped in and not yet read: f_s vanishes with the
	// density it carries. No potential crosses the band: MEQ computes it.
	BOOST_TEST( ( meq::bandEdgeKindOfSlot( "species.electron.Distribution" ) == meq::BandEdgeKind::Vanishing ) );
	BOOST_CHECK_THROW( meq::bandEdgeKindOfSlot( "Potential" ), std::invalid_argument );
	BOOST_TEST( meq::bandEdgeSignFree( "Omega" ) );
	BOOST_TEST( !meq::bandEdgeSignFree( "species.electron.Temperature" ) );
	BOOST_TEST( meq::bandEdgeSlotIsRead( "species.electron.Density" ) );
	BOOST_TEST( meq::bandEdgeSlotIsRead( "species.electron.Temperature" ) );
	BOOST_TEST( meq::bandEdgeSlotIsRead( "Omega" ) );
	BOOST_TEST( !meq::bandEdgeSlotIsRead( "species.electron.Distribution" ) );
	BOOST_CHECK_THROW( meq::bandEdgeKindOfSlot( "GGPrime" ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKindOfSlot( "species..Density" ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKindOfSlot( "Density" ), std::invalid_argument );
}

/// The extension's knots ARE the closed form, its labels are 0 and 1, and the
/// band's knots are the band's, bit for bit, at every order and smoothness.
BOOST_AUTO_TEST_CASE( theKnotsAreTheClosedFormAndTheBandIsUnchanged )
{
	std::mt19937 random( 7 );
	double const alpha = 0.08;
	meq::BandProfile const b = band( alpha, 33, 1, random, 0.0 );
	for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
		for ( int j = 0; j <= 4; ++j )
			for ( int c = 1; c <= 2; ++c )
			{
				meq::BandEdgeExtension const e( options( alpha, j, c, 5 ), kind );
				meq::BandProfile const out = e.apply( b );
				BOOST_REQUIRE_EQUAL( out.size(), b.size() + 10 );
				BOOST_TEST( out.x.front() == 0.0 );
				BOOST_TEST( out.x.back() == 1.0 );
				for ( std::size_t i = 0; i < b.size(); ++i )
				{
					BOOST_TEST( out.x[ 5 + i ] == b.x[ i ] );
					BOOST_TEST( out.value[ 5 + i ] == b.value[ i ] );
					BOOST_TEST( out.derivative[ 5 + i ] == b.derivative[ i ] );
				}
				for ( int side = 0; side < 2; ++side )
				{
					double const label = side;
					std::size_t const edge = side == 0 ? 0 : b.size() - 1;
					double const d = b.x[ edge ] - label;
					double const v = b.value[ edge ];
					double const w = d*b.derivative[ edge ];
					double const kappa = edgeCurvature( b, side );
					for ( int i = 0; i < 5; ++i )
					{
						std::size_t const row = side == 0 ? i : out.size() - 1 - i;
						double const t = i/5.0;
						BOOST_TEST( std::fabs( out.x[ row ] - ( label + d*t ) ) <= 4.0*eps );
						// The first knot off the label carries 3 f/( t D ) as
						// its slope where a density's degree is 4 or more; its
						// value is the closed form's.
						double const scale = std::fabs( v ) + std::fabs( w )
						                     + ( c == 2 ? curvatureScale( b, side ) : 0.0 );
						BOOST_TEST( std::fabs( out.value[ row ] - closedForm( kind, j, c, t, v, w, kappa ) )
						            <= 64.0*eps*scale );
					}
				}
			}
}

/// The table the source reads, a SplineProfile in psi_N, against the
/// polynomial between the knots: within bandEdgeTolerance of |v| + |w| at the
/// derived count, and to round-off where the polynomial is a cubic or less
/// and the derived count is one interval.
BOOST_AUTO_TEST_CASE( theTabulatedExtensionHoldsThePolynomial )
{
	std::mt19937 random( 11 );
	double const alpha = 0.06;
	meq::BandProfile const b = band( alpha, 17, 1, random, 0.0 );
	for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
		for ( int j = 0; j <= 4; ++j )
			for ( int c = 1; c <= 2; ++c )
			{
				meq::BandEdgeExtension const e( options( alpha, j, c ), kind );
				meq::ProfileTable const table = e.table( b, kind == meq::BandEdgeKind::Held );
				meq::SplineProfile const spline( table.knots );
				double worst = 0.0, scale = 0.0;
				for ( int side = 0; side < 2; ++side )
				{
					std::size_t const edge = side == 0 ? 0 : b.size() - 1;
					double const d = b.x[ edge ] - side;
					double const v = b.value[ edge ];
					double const w = d*b.derivative[ edge ];
					double const kappa = edgeCurvature( b, side );
					scale = std::max( scale, std::fabs( v ) + std::fabs( w ) + std::fabs( kappa ) );
					for ( int k = 0; k <= 2000; ++k )
					{
						double const t = k/2000.0;
						double const exact = closedForm( kind, j, c, t, v, w, kappa );
						worst = std::max( worst, std::fabs( spline( side + d*t ) - exact ) );
					}
				}
				bool const cubic = ( kind == meq::BandEdgeKind::Held ? c + 1 : j + 1 + c ) <= 3;
				std::printf( "  %s j = %d C^%d: %d intervals, worst %.3e of |v| + |w| + |kappa|\n",
				             kind == meq::BandEdgeKind::Held ? "held     " : "vanishing", j, c,
				             e.intervals(), worst/scale );
				if ( cubic )
				{
					BOOST_TEST( e.intervals() == 1 );
					BOOST_TEST( worst <= 64.0*eps*scale );
				}
				else
					BOOST_TEST( worst <= meq::bandEdgeTolerance*scale );
			}
}

/// THE DERIVATIVE against a central difference of apply(), to round-off: the
/// map is linear, so the difference is exact but for rounding, and the
/// derivative must be the same map.
BOOST_AUTO_TEST_CASE( theDerivativeMatchesACentralDifference )
{
	std::mt19937 random( 3 );
	double const alpha = 0.05;
	for ( int j : { 0, 2, 3 } )
		for ( int c = 1; c <= 2; ++c )
			for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
			{
				meq::BandEdgeExtension const e( options( alpha, j, c ), kind );
				meq::BandProfile const u = band( alpha, 25, 1, random, 0.1 );
				meq::BandProfile const du = band( alpha, 25, 1, random, 1.0 );
				for ( double h : { 1.0e-2, 1.0e-4 } )
				{
					meq::BandProfile plus = u, minus = u;
					for ( std::size_t i = 0; i < u.value.size(); ++i )
					{
						plus.value[ i ] += h*du.value[ i ];
						plus.derivative[ i ] += h*du.derivative[ i ];
						minus.value[ i ] -= h*du.value[ i ];
						minus.derivative[ i ] -= h*du.derivative[ i ];
					}
					meq::BandProfile const fPlus = e.apply( plus );
					meq::BandProfile const fMinus = e.apply( minus );
					meq::BandProfile const exact = e.derivative( u, du );
					double gap = 0.0;
					for ( std::size_t i = 0; i < exact.value.size(); ++i )
					{
						gap = std::max( gap, std::fabs( ( fPlus.value[ i ] - fMinus.value[ i ] )/( 2.0*h )
						                                - exact.value[ i ] ) );
						gap = std::max( gap, std::fabs( ( fPlus.derivative[ i ] - fMinus.derivative[ i ] )/( 2.0*h )
						                                - exact.derivative[ i ] ) );
					}
					// Rounding in u +- h du, divided by 2h: a few ulps of the
					// largest entry of the image of u, over h.
					double const bound = 16.0*eps*norm( e.apply( u ) )/h;
					BOOST_TEST( gap <= bound, "j = " << j << " C^" << c << " h = " << h << ": gap " << gap
					                          << " against " << bound );
				}
			}
}

/// THE TRANSPOSE by the dot-product test, < w, A u > = < A^T w, u >, for
/// random u and w, to round-off.
BOOST_AUTO_TEST_CASE( theTransposePassesTheDotProductTest )
{
	std::mt19937 random( 5 );
	std::normal_distribution<double> gauss( 0.0, 1.0 );
	for ( double alpha : { 0.02, 0.08, 0.2 } )
		for ( int j : { 0, 1, 2, 3, 4 } )
			for ( int c = 1; c <= 2; ++c )
				for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
				{
					meq::BandEdgeExtension const e( options( alpha, j, c ), kind );
					meq::BandProfile u = band( alpha, 21, 1, random, 0.0 );
					for ( double &x : u.value )
						x = gauss( random );
					for ( double &x : u.derivative )
						x = gauss( random );
					meq::BandProfile w = e.apply( u );
					for ( double &x : w.value )
						x = gauss( random );
					for ( double &x : w.derivative )
						x = gauss( random );
					double const left = dot( w, e.apply( u ) );
					double const right = dot( e.transpose( u, w ), u );
					double const scale = norm( w )*norm( e.apply( u ) ) + norm( e.transpose( u, w ) )*norm( u );
					BOOST_TEST( std::fabs( left - right ) <= 64.0*eps*scale,
					            "alpha " << alpha << " j = " << j << " C^" << c << ": " << left << " against "
					                     << right );
				}
}

/// A density stays non-negative while D f' <= ( j + 2 ) f at the edge, and is
/// refused just past it; a held profile keeps its sign while D f' < 2 f.
BOOST_AUTO_TEST_CASE( theSignChecksSitAtTheirClosedFormThresholds )
{
	double const alpha = 0.1;
	auto twoSided = [ & ]( double value, double innerW )
	{
		// The inner edge's w = alpha f'; the outer edge mirrors it, D = -alpha.
		meq::BandProfile b;
		b.x = { alpha, 0.5, 1.0 - alpha };
		b.value = { value, 2.0, value };
		b.derivative = { innerW/alpha, 0.0, -innerW/alpha };
		return b;
	};
	for ( int j : { 0, 1, 2, 3, 4 } )
	{
		meq::BandEdgeExtension const density( options( alpha, j, 1 ), meq::BandEdgeKind::Vanishing );
		double const limit = ( j + 2.0 )*0.3;
		BOOST_CHECK_NO_THROW( density.extend( twoSided( 0.3, limit*( 1.0 - 1.0e-3 ) ) ) );
		BOOST_CHECK_THROW( density.extend( twoSided( 0.3, limit*( 1.0 + 1.0e-3 ) ) ), std::invalid_argument );
		BOOST_CHECK_THROW( density.extend( twoSided( -0.3, 0.0 ) ), std::invalid_argument );
		// The derivative takes any direction: it is not a profile.
		BOOST_CHECK_NO_THROW( density.apply( twoSided( -0.3, 5.0 ) ) );
	}
	meq::BandEdgeExtension const held( options( alpha, 2, 1 ), meq::BandEdgeKind::Held );
	BOOST_CHECK_NO_THROW( held.extend( twoSided( 0.3, 0.6*( 1.0 - 1.0e-3 ) ) ) );
	BOOST_CHECK_THROW( held.extend( twoSided( 0.3, 0.6*( 1.0 + 1.0e-3 ) ) ), std::invalid_argument );
	// omega may change sign.
	BOOST_CHECK_NO_THROW( held.extend( twoSided( 0.3, 3.0 ), true ) );
}

/// The band's ends are alpha and 1 - alpha to rounding, and no further; and
/// the parameters' own refusals.
BOOST_AUTO_TEST_CASE( theBandMustSpanAlphaToOneLessAlpha )
{
	std::mt19937 random( 1 );
	meq::BandEdgeExtension const e( options( 0.05, 2, 1 ), meq::BandEdgeKind::Vanishing );
	meq::BandProfile b = band( 0.05, 9, 1, random, 0.0 );
	b.x.front() = 0.05 + 1.0e-13;
	BOOST_CHECK_NO_THROW( e.apply( b ) );
	b.x.front() = 0.05 + 1.0e-9;
	BOOST_CHECK_THROW( e.apply( b ), std::invalid_argument );
	b.x.front() = 0.05;
	b.x.back() = 0.9;
	BOOST_CHECK_THROW( e.apply( b ), std::invalid_argument );

	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.0, 2, 1 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.5, 2, 1 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.05, -1, 1 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.05, 2, 0 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.05, 2, 3 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
	BOOST_CHECK_THROW( meq::BandEdgeExtension( options( 0.05, 2, 1, -1 ), meq::BandEdgeKind::Held ),
	                   std::invalid_argument );
}

/// The derived interval counts, which are a function of the order and the
/// smoothness only, as printed: one where the extension is a cubic, and at
/// least two where the first knot's slope keeps a density non-negative.
BOOST_AUTO_TEST_CASE( theDerivedIntervalCounts )
{
	for ( int j = 0; j <= 4; ++j )
	{
		int const n1 = meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, j, 1 );
		int const n2 = meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, j, 2 );
		std::printf( "  j = %d: %d intervals at C^1, %d at C^2\n", j, n1, n2 );
		BOOST_TEST( ( j <= 1 ? n1 == 1 : n1 > 1 ) );
		BOOST_TEST( ( j == 0 ? n2 == 1 : n2 > 1 ) );
		BOOST_TEST( n1 <= 64 );
		BOOST_TEST( n2 <= 64 );
	}
	BOOST_TEST( meq::bandEdgeIntervals( meq::BandEdgeKind::Held, 3, 1 ) == 1 );
	BOOST_TEST( meq::bandEdgeIntervals( meq::BandEdgeKind::Held, 3, 2 ) == 1 );
	// A finer tolerance asks for more, as h^4.
	BOOST_TEST( meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, 2, 1, meq::bandEdgeTolerance/16.0 )
	            >= 2*meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, 2, 1 ) - 1 );
}

/// Every refusal of the operator's own: a band profile that is not one, a
/// direction or a cotangent on the wrong knots, a table of more than one
/// component, and the interval count's arguments.
BOOST_AUTO_TEST_CASE( theOperatorRefusesWhatItCannotMap )
{
	std::mt19937 random( 9 );
	meq::BandEdgeExtension const e( options( 0.05, 2, 1 ), meq::BandEdgeKind::Vanishing );
	meq::BandProfile const b = band( 0.05, 9, 1, random, 0.0 );

	meq::BandProfile bad = b;
	bad.width = 0;
	BOOST_CHECK_THROW( e.apply( bad ), std::invalid_argument );
	bad = b;
	bad.value.pop_back();
	BOOST_CHECK_THROW( e.apply( bad ), std::invalid_argument );
	bad = b;
	bad.x[ 3 ] = bad.x[ 2 ];
	BOOST_CHECK_THROW( e.apply( bad ), std::invalid_argument );
	bad = b;
	bad.derivative[ 4 ] = std::numeric_limits<double>::quiet_NaN();
	BOOST_CHECK_THROW( e.apply( bad ), std::invalid_argument );
	bad = b;
	bad.x.resize( 1 );
	bad.value.resize( 1 );
	bad.derivative.resize( 1 );
	BOOST_CHECK_THROW( e.apply( bad ), std::invalid_argument );

	meq::BandProfile shifted = b;
	shifted.x[ 4 ] += 1.0e-3;
	BOOST_CHECK_THROW( e.derivative( b, shifted ), std::invalid_argument );
	meq::BandProfile wide = band( 0.05, 9, 2, random, 0.0 );
	BOOST_CHECK_THROW( e.derivative( b, wide ), std::invalid_argument );
	BOOST_CHECK_THROW( e.table( wide ), std::invalid_argument );

	meq::BandProfile cotangent = e.apply( b );
	cotangent.value.pop_back();
	BOOST_CHECK_THROW( e.transpose( b, cotangent ), std::invalid_argument );
	BOOST_CHECK_THROW( e.transpose( b, b ), std::invalid_argument );

	BOOST_CHECK_THROW( meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, 2, 1, 0.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, -1, 1 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeIntervals( meq::BandEdgeKind::Vanishing, 2, 0 ), std::invalid_argument );

	// A held temperature whose edge value is zero has no sign to keep.
	meq::BandEdgeExtension const held( options( 0.05, 2, 1 ), meq::BandEdgeKind::Held );
	meq::BandProfile cold = b;
	cold.value.front() = 0.0;
	BOOST_CHECK_THROW( held.extend( cold ), std::invalid_argument );
}

/*
 * THE HELD PROFILES' VANISHING ORDERS (BandEdgeOptions::slotOrders): a
 * temperature or omega named with q vanishes as t^q -- the Vanishing kind at
 * edge order q - 1, bit for bit -- and one not named is held; each kind's
 * derivative is its map applied to the direction, against a central
 * difference of the map along it, to round-off; an order on a density, or
 * below one, is refused by name.
 */
BOOST_AUTO_TEST_CASE( aTemperatureOrOmegaVanishesAtItsOwnOrder )
{
	std::mt19937 random( 23 );
	double const alpha = 0.08;
	meq::BandProfile const b = band( alpha, 17, 1, random, 0.0 );
	meq::BandProfile const d = band( alpha, 17, 1, random, 0.3 );
	meq::BandEdgeOptions o = options( alpha, 2, 1 );
	o.slotOrders[ "species.electron.Temperature" ] = 3;
	o.slotOrders[ "Omega" ] = 1;
	struct Case
	{
		char const *slot;
		meq::BandEdgeKind kind;
		int power;
	};
	for ( Case const &c : { Case{ "species.electron.Temperature", meq::BandEdgeKind::Vanishing, 3 },
	                        Case{ "species.deuterium.Temperature", meq::BandEdgeKind::Held, 0 },
	                        Case{ "Omega", meq::BandEdgeKind::Vanishing, 1 },
	                        Case{ "species.deuterium.Density", meq::BandEdgeKind::Vanishing, 3 } } )
	{
		meq::BandEdgeExtension const e = meq::bandEdgeExtensionOf( o, c.slot );
		BOOST_TEST( ( e.kind() == c.kind ), c.slot );
		BOOST_TEST( ( meq::bandEdgeKindOfSlot( c.slot, o ) == c.kind ), c.slot );
		BOOST_TEST( e.power() == c.power, c.slot );
		meq::BandProfile const out = e.apply( b );
		if ( c.kind == meq::BandEdgeKind::Vanishing )
		{
			// The density's map at edge order power - 1, bit for bit.
			meq::BandEdgeExtension const same( options( alpha, c.power - 1, 1 ), meq::BandEdgeKind::Vanishing );
			meq::BandProfile const reference = same.apply( b );
			BOOST_TEST( out.value == reference.value, boost::test_tools::per_element() );
			BOOST_TEST( out.derivative == reference.derivative, boost::test_tools::per_element() );
			BOOST_TEST( out.value.front() == 0.0 );
			BOOST_TEST( out.value.back() == 0.0 );
		}
		// The derivative against a central difference of the map, linear, so
		// to round-off of the map's own size.
		meq::BandProfile const exact = e.derivative( b, d );
		double const h = 1.0e-3;
		meq::BandProfile up = b, down = b;
		for ( std::size_t i = 0; i < b.value.size(); ++i )
		{
			up.value[ i ] += h*d.value[ i ];
			up.derivative[ i ] += h*d.derivative[ i ];
			down.value[ i ] -= h*d.value[ i ];
			down.derivative[ i ] -= h*d.derivative[ i ];
		}
		meq::BandProfile const plus = e.apply( up ), minus = e.apply( down );
		double worst = 0.0;
		for ( std::size_t i = 0; i < exact.value.size(); ++i )
		{
			worst = std::max( worst, std::fabs( ( plus.value[ i ] - minus.value[ i ] )/( 2.0*h ) - exact.value[ i ] ) );
			worst = std::max( worst, std::fabs( ( plus.derivative[ i ] - minus.derivative[ i ] )/( 2.0*h )
			                                    - exact.derivative[ i ] ) );
		}
		BOOST_TEST( worst <= 64.0*eps*( norm( plus ) + norm( minus ) )/h, c.slot << ": " << worst );
	}
	meq::BandEdgeOptions wrong = o;
	wrong.slotOrders[ "species.deuterium.Density" ] = 2;
	BOOST_CHECK_THROW( meq::bandEdgeExtensionOf( wrong, "species.deuterium.Density" ), std::invalid_argument );
	meq::BandEdgeOptions zero = o;
	zero.slotOrders[ "Omega" ] = 0;
	BOOST_CHECK_THROW( meq::bandEdgeExtensionOf( zero, "Omega" ), std::invalid_argument );
}
