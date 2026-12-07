// Unit tests for meq::BandEdgeExtension: a mirror's profiles from the band
// [ alpha, 1 - alpha ] to the labels (PYTHON-PLAN.md PY-6, *The edge*).
//
// What is asserted, against closed forms written out here rather than read
// back from the class:
//
//   * the extension's knots are the shapes of BandEdge.hpp, and the band's
//     are the band's, bit for bit;
//   * the tabulated extension, as the SplineProfile the source reads, is the
//     polynomial to bandEdgeTolerance of |v| + |w| at the derived interval
//     count, at every edge order and both smoothnesses, and exactly where the
//     polynomial is a cubic; and the knee to bandEdgeTolerance of |v| at its
//     derived knots, for edge slopes up to a thousand times the value;
//   * THE KNEE, a temperature's held map, keeps its sign and stays within
//     ( 1 -/+ c ) of its edge value for every edge slope from -1e3 to 1e3
//     times the value, 0, GF1's 2.05 and 66 among them, at both
//     smoothnesses, joins the band at C^smoothness, reaches its label flat,
//     and is the polynomial where the slope is gentle;
//   * the derivative against a central difference -- to round-off where the
//     map is linear, as h^2 to round-off for the knee, its layout held -- and
//     the transpose by the dot-product test against the derivative;
//   * the sign checks of the linear maps either side of their closed-form
//     thresholds, and the band's ends against alpha.

#define BOOST_TEST_MODULE BandEdgeTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif

#include <boost/test/unit_test.hpp>

#include "meq/BandEdge.hpp"
#include "meq/Profiles.hpp"

#include <algorithm>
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
	/// for the edge's v, w = D f' and kappa = D^2 f''; a held profile's is
	/// the knee at @a knee > 0 and the polynomial at 0.
	double closedForm( meq::BandEdgeKind kind, int j, int c, double t, double v, double w, double kappa,
	                   double knee = 0.0 )
	{
		double const u = t - 1.0;
		if ( kind == meq::BandEdgeKind::Held )
		{
			double const p = c == 1 ? w*( u + u*u/2.0 ) : w*( u - u*u*u/3.0 ) + kappa*( u*u/2.0 + u*u*u/3.0 );
			return knee > 0.0 ? v + knee*v*std::tanh( p/( knee*v ) ) : v + p;
		}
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
	// A density, omega's polynomial (sign free) and a temperature's knee.
	for ( int variant = 0; variant < 3; ++variant )
		for ( int j = 0; j <= 4; ++j )
			for ( int c = 1; c <= 2; ++c )
			{
				meq::BandEdgeKind const kind = variant == 0 ? meq::BandEdgeKind::Vanishing : meq::BandEdgeKind::Held;
				meq::BandEdgeExtension const e( options( alpha, j, c, 5 ), kind, variant == 1 );
				BOOST_TEST( e.bounded() == ( variant == 2 ) );
				double const knee = variant == 2 ? meq::bandEdgeKneeDefault : 0.0;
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
						BOOST_TEST( std::fabs( out.value[ row ] - closedForm( kind, j, c, t, v, w, kappa, knee ) )
						            <= 64.0*eps*scale );
					}
				}
			}
}

/// The table the source reads, a SplineProfile in psi_N, against the
/// polynomial between the knots: within bandEdgeTolerance of |v| + |w| at the
/// derived count, and to round-off where the polynomial is a cubic or less
/// and the derived count is one interval. omega's held polynomial; the knee
/// is theKneeLayoutHoldsTheToleranceForSteepEdges'.
BOOST_AUTO_TEST_CASE( theTabulatedExtensionHoldsThePolynomial )
{
	std::mt19937 random( 11 );
	double const alpha = 0.06;
	meq::BandProfile const b = band( alpha, 17, 1, random, 0.0 );
	for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
		for ( int j = 0; j <= 4; ++j )
			for ( int c = 1; c <= 2; ++c )
			{
				meq::BandEdgeExtension const e( options( alpha, j, c ), kind, true );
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

/// THE DERIVATIVE against a central difference of apply(), to round-off,
/// where the map is linear (a density's, omega's): the difference is exact
/// but for rounding, and the derivative must be the same map. The knee's is
/// theKneeDerivativeIsExactAndItsTransposeItsAdjoint's.
BOOST_AUTO_TEST_CASE( theDerivativeMatchesACentralDifference )
{
	std::mt19937 random( 3 );
	double const alpha = 0.05;
	for ( int j : { 0, 2, 3 } )
		for ( int c = 1; c <= 2; ++c )
			for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
			{
				meq::BandEdgeExtension const e( options( alpha, j, c ), kind, true );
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
/// random u and w, to round-off, where the map is linear.
BOOST_AUTO_TEST_CASE( theTransposePassesTheDotProductTest )
{
	std::mt19937 random( 5 );
	std::normal_distribution<double> gauss( 0.0, 1.0 );
	for ( double alpha : { 0.02, 0.08, 0.2 } )
		for ( int j : { 0, 1, 2, 3, 4 } )
			for ( int c = 1; c <= 2; ++c )
				for ( meq::BandEdgeKind kind : { meq::BandEdgeKind::Vanishing, meq::BandEdgeKind::Held } )
				{
					meq::BandEdgeExtension const e( options( alpha, j, c ), kind, true );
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
/// refused just past it; the held polynomial keeps its sign while D f' < 2 f,
/// which is why a temperature takes the knee, which extends past it.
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
	meq::BandEdgeExtension const held( options( alpha, 2, 1 ), meq::BandEdgeKind::Held, true );
	BOOST_CHECK_NO_THROW( held.extend( twoSided( 0.3, 0.6*( 1.0 - 1.0e-3 ) ) ) );
	BOOST_CHECK_THROW( held.extend( twoSided( 0.3, 0.6*( 1.0 + 1.0e-3 ) ) ), std::invalid_argument );
	// omega may change sign.
	BOOST_CHECK_NO_THROW( held.extend( twoSided( 0.3, 3.0 ), true ) );
	meq::BandEdgeExtension const knee( options( alpha, 2, 1 ), meq::BandEdgeKind::Held );
	BOOST_CHECK_NO_THROW( knee.extend( twoSided( 0.3, 0.6*( 1.0 + 1.0e-3 ) ) ) );
	BOOST_CHECK_NO_THROW( knee.extend( twoSided( 0.3, 300.0 ) ) );
	BOOST_CHECK_NO_THROW( knee.extend( twoSided( -0.3, 300.0 ) ) );
}

/// signs() IS extend()'s check, reported: it says a density changes sign
/// exactly where extend() refuses, at C^1 and C^2, and its minimum is the
/// least of the polynomial and of the tabulated pieces the source reads --
/// pinned against the C^1 closed form, f( t* ) at t* = p ( c1 - v )/
/// ( ( p + 1 ) c1 ), c1 = w - p v, and against both sampled densely at C^2.
BOOST_AUTO_TEST_CASE( theSignsAreExtendsCheckWithTheExactMinimum )
{
	double const alpha = 0.1;
	auto twoSided = [ & ]( double value, double innerW )
	{
		meq::BandProfile b;
		b.x = { alpha, 0.5, 1.0 - alpha };
		b.value = { value, 2.0, value };
		b.derivative = { innerW/alpha, 0.0, -innerW/alpha };
		return b;
	};
	// The Hermite cubic through knots ( a, b ) at x.
	auto hermiteAt = [ & ]( meq::BandProfile const &e, std::size_t a, double x )
	{
		double const h = e.x[ a + 1 ] - e.x[ a ], s = ( x - e.x[ a ] )/h, s2 = s*s, s3 = s2*s;
		return e.value[ a ]*( 2.0*s3 - 3.0*s2 + 1.0 ) + e.derivative[ a ]*h*( s3 - 2.0*s2 + s )
		       + e.value[ a + 1 ]*( -2.0*s3 + 3.0*s2 ) + e.derivative[ a + 1 ]*h*( s3 - s2 );
	};
	int const samples = 20000;
	double const v = 0.3;
	for ( int c : { 1, 2 } )
		for ( int j : { 0, 1, 2, 3, 4 } )
		{
			meq::BandEdgeExtension const density( options( alpha, j, c ), meq::BandEdgeKind::Vanishing );
			double const p = j + 1.0;
			for ( double w : { -3.0*v, 0.5*v, ( p + 1.0 )*v*( 1.0 - 1.0e-3 ), ( p + 1.0 )*v*( 1.0 + 1.0e-3 ),
			                   2.0*( p + 1.0 )*v, 6.0*( p + 1.0 )*v } )
			{
				meq::BandProfile const b = twoSided( v, w );
				std::vector<meq::BandEdgeSign> const signs = density.signs( b );
				BOOST_TEST_REQUIRE( signs.size() == 2u );
				bool refused = false;
				try
				{
					density.extend( b );
				}
				catch ( std::invalid_argument const & )
				{
					refused = true;
				}
				bool const any = signs[ 0 ].changesSign || signs[ 1 ].changesSign;
				BOOST_TEST( any == refused, "C^" << c << ", j = " << j << ", w = " << w );
				meq::BandProfile const e = density.apply( b );
				for ( int side = 0; side < 2; ++side )
				{
					meq::BandEdgeSign const &s = signs[ static_cast<std::size_t>( side ) ];
					BOOST_TEST( s.side == side );
					BOOST_TEST( s.power == j + 1 );
					BOOST_TEST( std::fabs( s.value - v ) <= 4.0*eps*v );
					BOOST_TEST( std::fabs( s.slopeAcross - w ) <= 16.0*eps*( v + std::fabs( w ) ) );
					// The polynomial and the tabulated pieces, sampled.
					double const kappa = c == 2 ? edgeCurvature( b, side ) : 0.0;
					double polynomial = 0.0;
					for ( int i = 0; i <= samples; ++i )
						polynomial = std::min( polynomial, closedForm( meq::BandEdgeKind::Vanishing, j, c,
						                                               static_cast<double>( i )/samples, v, w,
						                                               kappa ) );
					std::size_t const extra = static_cast<std::size_t>( density.intervals() );
					double tabulated = 0.0;
					for ( std::size_t k = 0; k < extra; ++k )
					{
						std::size_t const a = side == 0 ? k : e.size() - 2 - k;
						for ( int i = 0; i <= samples/static_cast<int>( extra ); ++i )
							tabulated = std::min( tabulated, hermiteAt( e, a, e.x[ a ] + ( e.x[ a + 1 ] - e.x[ a ] )*i
							                                                         /( samples/static_cast<double>( extra ) ) ) );
					}
					double const sampled = std::min( polynomial, tabulated );
					double const scale = v + std::fabs( w ) + std::fabs( kappa );
					BOOST_TEST( s.minimum <= sampled + 64.0*eps*scale,
					            "an exact minimum is no higher than any sample: C^" << c << ", j = " << j << ", w = "
					                << w << ": " << s.minimum << " against " << sampled );
					BOOST_TEST( s.minimum >= sampled - 1.0e-8*scale,
					            "and within the sampling's own error of the lowest: C^" << c << ", j = " << j
					                << ", w = " << w << ": " << s.minimum << " against " << sampled );
					if ( c == 1 )
					{
						// The C^1 threshold, w = ( p + 1 ) v, on either side of it.
						if ( w <= ( p + 1.0 )*v*( 1.0 - 1.0e-3 ) )
							BOOST_TEST( !s.changesSign, "j = " << j << ", w = " << w << ", side " << side );
						else
							BOOST_TEST( s.changesSign, "j = " << j << ", w = " << w << ", side " << side );
						if ( w >= 2.0*( p + 1.0 )*v )
							BOOST_TEST( s.minimum < -1.0e-6*v, "j = " << j << ", w = " << w );
						// The C^1 closed form: the polynomial's own minimum.
						double const c1 = w - p*v;
						double const t = c1 != 0.0 ? p*( c1 - v )/( ( p + 1.0 )*c1 ) : -1.0;
						double const exact = t > 0.0 && t < 1.0 ? std::min( 0.0, std::pow( t, p )*( v + c1*( t - 1.0 ) ) )
						                                        : 0.0;
						double const tolerance = meq::bandEdgeTolerance*( v + std::fabs( w ) );
						BOOST_TEST( s.minimum <= exact + 64.0*eps*scale );
						BOOST_TEST( s.minimum >= exact - tolerance,
						            "C^1, j = " << j << ", w = " << w << ": " << s.minimum << " against the closed form "
						                        << exact );
					}
				}
			}
		}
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
	for ( double knee : { 0.0, 1.0, -0.5, std::numeric_limits<double>::quiet_NaN() } )
	{
		meq::BandEdgeOptions o = options( 0.05, 2, 1 );
		o.knee = knee;
		BOOST_CHECK_THROW( meq::BandEdgeExtension( o, meq::BandEdgeKind::Held ), std::invalid_argument );
	}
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
		// A held temperature takes the knee; everything else here is linear.
		BOOST_TEST( e.bounded() == ( c.kind == meq::BandEdgeKind::Held ), c.slot );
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
		// to round-off of the map's own size; the knee's is its own case's.
		if ( e.bounded() )
			continue;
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

namespace
{
	/// The edge slopes in units of the edge value across the gap, w/v: both
	/// signs over six decades, zero, and GF1's cold (2.05) and warm (66).
	std::vector<double> const kneeRatios = { -1.0e3, -66.0, -2.05, -1.0, -1.0e-3, 0.0, 1.0e-3, 1.0, 2.0,
	                                         2.05, 10.0, 66.0, 1.0e3 };

	/// A band at alpha whose inner edge has value v and w = alpha f' = r v,
	/// and whose outer edge mirrors it, D = -alpha, w = r v too; positive and
	/// smooth between, its edge interval's curvature kappaRatio v alpha^2/h^2.
	meq::BandProfile kneeBand( double alpha, double v, double r, double kappaRatio = 0.0 )
	{
		meq::BandProfile b;
		double const h = 0.05;
		b.x = { alpha, alpha + h, 0.5, 1.0 - alpha - h, 1.0 - alpha };
		double const slope = r*v/alpha;
		// The neighbour's value and slope put the edge interval's curvature
		// at kappaRatio v/alpha^2 in psi_N: f_n = f_e + d_e h + k h^2/2,
		// d_n = d_e + k h, the cubic's own quadratic.
		double const k = kappaRatio*v/( alpha*alpha );
		b.value = { v, v + slope*h + 0.5*k*h*h, 2.0*std::fabs( v ) + std::fabs( v + slope*h ),
		            v + slope*h + 0.5*k*h*h, v };
		b.derivative = { slope, slope + k*h, 0.0, -slope - k*h, -slope };
		return b;
	}
}

/*
 * THE KNEE KEEPS ITS SIGN AND ITS BOUND FOR ANY SLOPE (the user's decision:
 * the steepness is physics). For every ratio w/v in kneeRatios, either sign
 * of v, both smoothnesses and both sides, the table the source reads, a
 * SplineProfile in psi_N on 4001 points a side:
 *   * stays within ( 1 -/+ c ) v, to the tolerance of |v| -- so keeps v's sign;
 *   * joins the band at C^smoothness: the closed form's value, slope and, at
 *     C^2, curvature at the edge are the band's (the curvature by a central
 *     difference of the closed form), and the table's edge knot is the band's;
 *   * reaches its label flat, slope zero;
 *   * is the polynomial where the slope is gentle: within |P|^3/( 3 c^2 v^2 )
 *     plus the tolerance, |P| <= |w|/2 at C^1.
 * And at an off-default c = 0.2 the bound is c's.
 */
BOOST_AUTO_TEST_CASE( theKneeKeepsItsSignAndBoundForAnySlope )
{
	double const alpha = 0.08;
	for ( double knee : { meq::bandEdgeKneeDefault, 0.2 } )
		for ( int c = 1; c <= 2; ++c )
			for ( double r : kneeRatios )
				for ( double v : { 8.02e-17, -3.0 } )
				{
					meq::BandEdgeOptions o = options( alpha, 2, c );
					o.knee = knee;
					meq::BandEdgeExtension const e = meq::bandEdgeExtensionOf( o, "species.deuterium.Temperature" );
					BOOST_REQUIRE( e.bounded() );
					meq::BandProfile const b = kneeBand( alpha, v, r, c == 2 ? 0.5*r : 0.0 );
					meq::ProfileTable table;
					BOOST_REQUIRE_NO_THROW( table = e.table( b ) );
					meq::SplineProfile const spline( table.knots );
					double const tol = meq::bandEdgeTolerance*std::fabs( v );
					double low = std::numeric_limits<double>::infinity(), high = -low, gentle = 0.0;
					for ( int side = 0; side < 2; ++side )
					{
						std::size_t const edge = side == 0 ? 0 : b.size() - 1;
						double const d = b.x[ edge ] - side;
						double const w = d*b.derivative[ edge ];
						double const kappa = c == 2 ? edgeCurvature( b, side ) : 0.0;
						for ( int k = 0; k <= 4000; ++k )
						{
							double const t = k/4000.0;
							double const f = spline( side + d*t );
							low = std::min( low, f/v );
							high = std::max( high, f/v );
							if ( c == 1 )
							{
								double const p = w*( ( t - 1.0 ) + 0.5*( t - 1.0 )*( t - 1.0 ) );
								gentle = std::max( gentle, std::fabs( f - ( v + p ) )
								                           - std::fabs( p*p*p )/( 3.0*knee*knee*v*v ) - tol );
							}
						}
						// The join: value and slope at t = 1 are the band's by
						// construction of the closed form, its slope and at C^2
						// its curvature by central differences across t = 1, at
						// a step inside the knee's turn, c |v|/|w| wide.
						double const step = 1.0e-3/( 1.0 + std::fabs( r )/knee );
						auto at = [ & ]( double t )
						{
							return closedForm( meq::BandEdgeKind::Held, 2, c, t, v, w, kappa, knee );
						};
						double const slopeAtEdge = ( at( 1.0 + step ) - at( 1.0 - step ) )/( 2.0*step );
						double const second = ( at( 1.0 + step ) - 2.0*at( 1.0 ) + at( 1.0 - step ) )/( step*step );
						double const scale = std::fabs( w ) + std::fabs( v );
						BOOST_TEST( std::fabs( slopeAtEdge - w ) <= 1.0e-5*scale,
						            "C^" << c << " w/v " << r << ": the slope at the join, " << slopeAtEdge << " against " << w );
						if ( c == 2 )
							BOOST_TEST( std::fabs( second - kappa )
							            <= 1.0e-5*( scale + std::fabs( kappa ) )*( 1.0 + std::pow( std::fabs( r )/knee, 2 ) ),
							            "C^2 w/v " << r << ": the curvature at the join, " << second << " against " << kappa );
						// Flat at the label.
						std::size_t const labelRow = side == 0 ? 0 : table.knots.size() - 1;
						BOOST_TEST( std::fabs( table.knots[ labelRow ].derivative ) <= 64.0*eps*std::fabs( w/d ) + 1e-300,
						            "w/v " << r << ": the label's slope " << table.knots[ labelRow ].derivative );
					}
					BOOST_TEST( low >= 1.0 - knee - meq::bandEdgeTolerance,
					            "c " << knee << " C^" << c << " w/v " << r << " v " << v << ": down to " << low << " v" );
					BOOST_TEST( high <= 1.0 + knee + meq::bandEdgeTolerance,
					            "c " << knee << " C^" << c << " w/v " << r << " v " << v << ": up to " << high << " v" );
					if ( c == 1 )
						BOOST_TEST( gentle <= 0.0, "w/v " << r << ": the knee is not the polynomial plus "
						                           "|P|^3/( 3 c^2 v^2 ), by " << gentle );
				}
}

/*
 * THE KNEE'S DERIVATIVE IS THE MAP'S AND ITS TRANSPOSE ITS ADJOINT. For each
 * ratio, both smoothnesses and a band whose interior moves too: the central
 * difference of apply() along a direction, at steps h and h/10 relative to
 * the band, falls to the derivative as h^2 (the second at most a fiftieth of
 * the first) until it reaches round-off, the layout held -- a step that moves
 * the layout is not a central difference of one map; and the dot-product
 * test, < c, J d > = < J^T c, d >, to round-off of its terms' sizes.
 */
BOOST_AUTO_TEST_CASE( theKneeDerivativeIsExactAndItsTransposeItsAdjoint )
{
	double const alpha = 0.08;
	std::mt19937 random( 31 );
	std::normal_distribution<double> gauss( 0.0, 1.0 );
	for ( int c = 1; c <= 2; ++c )
		for ( double r : kneeRatios )
		{
			meq::BandEdgeExtension const e = meq::bandEdgeExtensionOf( options( alpha, 2, c ), "species.carbon.Temperature" );
			double const v = 8.02e-17;
			meq::BandProfile const u = kneeBand( alpha, v, r, c == 2 ? 0.3 : 0.0 );
			meq::BandProfile du = u;
			for ( std::size_t i = 0; i < du.value.size(); ++i )
			{
				du.value[ i ] = v*gauss( random );
				du.derivative[ i ] = v/alpha*( 1.0 + std::fabs( r ) )*gauss( random );
			}
			meq::BandProfile const exact = e.derivative( u, du );
			// The relative size of the perturbation the knee is nonlinear on:
			// its argument moves by z dv/v, z up to |w|/( c v ).
			double const base = 1.0e-3/( 1.0 + std::fabs( r )/meq::bandEdgeKneeDefault );
			auto gap = [ & ]( double h, bool &moved )
			{
				meq::BandProfile plus = u, minus = u;
				for ( std::size_t i = 0; i < u.value.size(); ++i )
				{
					plus.value[ i ] += h*du.value[ i ];
					plus.derivative[ i ] += h*du.derivative[ i ];
					minus.value[ i ] -= h*du.value[ i ];
					minus.derivative[ i ] -= h*du.derivative[ i ];
				}
				meq::BandProfile const fPlus = e.apply( plus ), fMinus = e.apply( minus );
				moved = fPlus.x != exact.x || fMinus.x != exact.x;
				double worst = 0.0;
				if ( moved )
					return worst;
				for ( std::size_t i = 0; i < exact.value.size(); ++i )
				{
					// Slopes in t, D f', so both columns are in the value's units.
					double const d = exact.x[ i ] < 0.5 ? alpha : -alpha;
					worst = std::max( worst, std::fabs( ( fPlus.value[ i ] - fMinus.value[ i ] )/( 2.0*h ) - exact.value[ i ] ) );
					worst = std::max( worst, std::fabs( d*( ( fPlus.derivative[ i ] - fMinus.derivative[ i ] )/( 2.0*h )
					                                        - exact.derivative[ i ] ) ) );
				}
				return worst;
			};
			// A step that crosses a layout change is not a difference of one
			// map: take a shorter one (the layout is piecewise constant in
			// the data, so one is reached).
			double h = base;
			bool movedCoarse = false, movedFine = false;
			double coarse = gap( h, movedCoarse ), fine = gap( h/10.0, movedFine );
			for ( int tries = 0; ( movedCoarse || movedFine ) && tries < 12; ++tries )
			{
				h /= 4.0;
				coarse = gap( h, movedCoarse );
				fine = gap( h/10.0, movedFine );
			}
			BOOST_TEST_REQUIRE( !( movedCoarse || movedFine ),
			                    "C^" << c << " w/v " << r << ": the layout moves at every step down to " << h );
			double scale = 0.0;
			meq::BandProfile const image = e.apply( u );
			for ( std::size_t i = 0; i < image.value.size(); ++i )
				scale = std::max( { scale, std::fabs( image.value[ i ] ), alpha*std::fabs( image.derivative[ i ] ) } );
			double const roundOff = 256.0*eps*scale/( h/10.0 );
			std::printf( "  knee C^%d w/v %9.3g: %3d intervals, central difference at h = %.1e %.2e then %.2e of %.2e\n",
			             c, r, e.intervals( u ), h, coarse, fine, scale );
			BOOST_TEST( fine <= std::max( coarse/50.0, roundOff ),
			            "C^" << c << " w/v " << r << ": " << coarse << " then " << fine << ", round-off " << roundOff );

			meq::BandProfile w = exact;
			for ( double &x : w.value )
				x = gauss( random );
			for ( double &x : w.derivative )
				x = alpha*gauss( random );
			double const left = dot( w, exact );
			meq::BandProfile const back = e.transpose( u, w );
			double const right = dot( back, du );
			double const size = norm( w )*norm( exact ) + norm( back )*norm( du );
			BOOST_TEST( std::fabs( left - right ) <= 64.0*eps*size,
			            "C^" << c << " w/v " << r << ": " << left << " against " << right );
		}
}

/*
 * THE KNEE'S LAYOUT HOLDS THE TOLERANCE FOR A STEEP EDGE, DERIVED: the table
 * the source reads against the closed form on 20001 points a side, within
 * the tolerance of |v|, for every ratio, at the default tolerance and at a
 * sixteenth of it, and at c = 0.2 and 0.9; the counts printed, and finite --
 * the knee's turn is c |v|/|w| wide in t, and the dyadic layout grades into
 * it, so the count grows as the logarithm of the slope, not as the slope.
 * And a knee no double can place is refused by name.
 */
BOOST_AUTO_TEST_CASE( theKneeLayoutHoldsTheToleranceForSteepEdges )
{
	double const alpha = 0.08;
	for ( double tolerance : { meq::bandEdgeTolerance, meq::bandEdgeTolerance/16.0 } )
		for ( double knee : { meq::bandEdgeKneeDefault, 0.2, 0.9 } )
			for ( int c = 1; c <= 2; ++c )
			{
				int most = 0;
				for ( double r : kneeRatios )
				{
					meq::BandEdgeOptions o = options( alpha, 2, c );
					o.knee = knee;
					o.tolerance = tolerance;
					meq::BandEdgeExtension const e( o, meq::BandEdgeKind::Held );
					double const v = 8.02e-17;
					meq::BandProfile const b = kneeBand( alpha, v, r, c == 2 ? -0.7 : 0.0 );
					meq::SplineProfile const spline( e.table( b ).knots );
					double worst = 0.0;
					for ( int side = 0; side < 2; ++side )
					{
						std::size_t const edge = side == 0 ? 0 : b.size() - 1;
						double const d = b.x[ edge ] - side;
						double const w = d*b.derivative[ edge ];
						double const kappa = c == 2 ? edgeCurvature( b, side ) : 0.0;
						for ( int k = 0; k <= 20000; ++k )
						{
							double const t = k/20000.0;
							worst = std::max( worst, std::fabs( spline( side + d*t )
							                                    - closedForm( meq::BandEdgeKind::Held, 2, c, t, v, w, kappa, knee ) ) );
						}
					}
					int const n = e.intervals( b );
					most = std::max( most, n );
					BOOST_TEST( worst <= tolerance*v, "tolerance " << tolerance << " c " << knee << " C^" << c << " w/v "
					                                  << r << ": " << worst/v << " of v at " << n << " intervals" );
				}
				std::printf( "  knee c = %.2g C^%d, tolerance %.3g: at most %d intervals a side over w/v to 1e3\n",
				             knee, c, tolerance, most );
				BOOST_TEST( most <= 256 );
			}
	// The count follows the slope's logarithm: a thousand times steeper,
	// a few dozen more.
	meq::BandEdgeExtension const e( options( alpha, 2, 1 ), meq::BandEdgeKind::Held );
	int const at1e3 = e.intervals( kneeBand( alpha, 1.0, 1.0e3 ) );
	int const at1e6 = e.intervals( kneeBand( alpha, 1.0, 1.0e6 ) );
	std::printf( "  knee C^1: %d intervals at w/v = 1e3, %d at 1e6\n", at1e3, at1e6 );
	BOOST_TEST( at1e6 <= at1e3 + 64 );
	BOOST_CHECK_THROW( e.apply( kneeBand( alpha, 1.0, 1.0e14 ) ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKneeKnots( { 0.0 }, { 1.0 }, { 0.0 }, 1, 0.5 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKneeKnots( { 1.0 }, { 1.0 }, { 0.0 }, 1, 1.0 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKneeKnots( { 1.0 }, { 1.0 }, { 0.0 }, 3, 0.5 ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::bandEdgeKneeKnots( { 1.0 }, { 1.0 }, { 0.0 }, 1, 0.5, 0.0 ), std::invalid_argument );
	// The knots start at the label and stay short of the edge.
	std::vector<double> const knots = meq::bandEdgeKneeKnots( { 1.0 }, { 66.0 }, { 0.0 }, 1, 0.5 );
	BOOST_TEST( knots.front() == 0.0 );
	BOOST_TEST( knots.back() < 1.0 );
	BOOST_TEST( std::is_sorted( knots.begin(), knots.end() ) );
}

/*
 * MaNTA'S GF1 EDGES, WHICH THE POLYNOMIAL REFUSED: the deuterium temperature
 * at the band edge psi_N = 0.08, 8.02e-17 J, its slope 2.05e-15 per psi_N
 * from a cold start (w/v = 2.05) and 6.6e-14 warm and at GF1's own steady
 * state (w/v = 66). The polynomial, sign free, changes sign there, as
 * extend() refused it; the knee extends both, within ( 1 -/+ c ) v.
 */
BOOST_AUTO_TEST_CASE( theGF1EdgesThePolynomialRefusedExtend )
{
	double const alpha = 0.08, v = 8.02e-17;
	for ( double slope : { 2.05e-15, 6.6e-14 } )
	{
		meq::BandProfile b;
		b.x = { alpha, 0.2, 0.5, 0.8, 1.0 - alpha };
		b.value = { v, 2.0e-16, 3.0e-16, 2.0e-16, 1.0e-16 };
		b.derivative = { slope, 1.0e-16, 0.0, -1.0e-16, -1.0e-16 };
		meq::BandEdgeExtension const polynomial( options( alpha, 2, 1 ), meq::BandEdgeKind::Held, true );
		BOOST_CHECK_THROW( polynomial.extend( b ), std::invalid_argument );
		meq::BandEdgeOptions o = options( alpha, 2, 1 );
		meq::BandEdgeExtension const knee = meq::bandEdgeExtensionOf( o, "species.deuterium.Temperature" );
		meq::ProfileTable table;
		BOOST_REQUIRE_NO_THROW( table = knee.table( b ) );
		meq::SplineProfile const spline( table.knots );
		double low = std::numeric_limits<double>::infinity();
		for ( int k = 0; k <= 8000; ++k )
			low = std::min( low, spline( alpha*k/8000.0 ) );
		std::printf( "  GF1 edge, slope %.3g per psi_N (w/v %.3g): %d intervals, the label at %.6g v, the least %.6g v\n",
		             slope, alpha*slope/v, knee.intervals( b ), spline( 0.0 )/v, low/v );
		BOOST_TEST( low >= ( 1.0 - meq::bandEdgeKneeDefault - meq::bandEdgeTolerance )*v );
	}
}
