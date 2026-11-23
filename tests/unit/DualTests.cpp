/*
 * meq::Dual and the implicit-function step, against closed forms.
 *
 * WHAT EACH CASE WOULD CATCH: a wrong derivative rule in any operation or
 * function fails the closed-form table; a mixed operation that rounds its
 * plain operand through MFEM's real_t (single builds) fails the literal case;
 * a sign or a transposed Jacobian in the implicit step fails the root cases,
 * whose closed forms are independent of the step; and a least-squares
 * tangent that drops dA^T r (the residual's term, the one a fit through
 * moving abscissae has) or reads the permutation backwards fails against the
 * closed-form line fit and against the normal equations differentiated
 * through Gaussian elimination, an algorithm the step does not share.
 *
 * The bounds are the scalar's: every case runs on Dual< double, W > in both
 * builds, at the same bounds, and the float cases on Dual< float, W >.
 */
#define BOOST_TEST_MODULE MeqDualTests
#include <boost/test/unit_test.hpp>

#include "meq/Dual.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
	using D3 = meq::Dual< double, 3 >;
	using D2 = meq::Dual< double, 2 >;

	/// |a - b| against a relative bound, with the scale floored at one.
	template< typename Real >
	bool near( Real a, Real b, Real relative )
	{
		return std::fabs( a - b ) <= relative*std::fmax( Real( 1 ), std::fmax( std::fabs( a ), std::fabs( b ) ) );
	}

	double const tight = 64.0*std::numeric_limits< double >::epsilon();

	/// f's value and its gradient along x (direction 0) and y (direction 1),
	/// against the closed forms, and nothing along direction 2.
	void check( char const *name, D3 const &f, double value, double dx, double dy )
	{
		BOOST_TEST( near( f.value, value, tight ), name << ": value " << f.value << " against " << value );
		BOOST_TEST( near( f.gradient[ 0 ], dx, tight ), name << ": d/dx " << f.gradient[ 0 ] << " against " << dx );
		BOOST_TEST( near( f.gradient[ 1 ], dy, tight ), name << ": d/dy " << f.gradient[ 1 ] << " against " << dy );
		BOOST_TEST( f.gradient[ 2 ] == 0.0, name << ": a derivative along an unseeded direction" );
	}
}

BOOST_AUTO_TEST_CASE( eachOperationCarriesItsClosedFormDerivative )
{
	double const a = 0.7, b = 1.3;
	D3 const x = D3::seeded( a, 0 ), y = D3::seeded( b, 1 );
	check( "x + y", x + y, a + b, 1.0, 1.0 );
	check( "x - y", x - y, a - b, 1.0, -1.0 );
	check( "x y", x*y, a*b, b, a );
	check( "x / y", x/y, a/b, 1.0/b, -a/( b*b ) );
	check( "-x", -x, -a, -1.0, 0.0 );
	check( "x + 2", x + 2.0, a + 2.0, 1.0, 0.0 );
	check( "2 + x", 2.0 + x, a + 2.0, 1.0, 0.0 );
	check( "x - 2", x - 2.0, a - 2.0, 1.0, 0.0 );
	check( "2 - x", 2.0 - x, 2.0 - a, -1.0, 0.0 );
	check( "3 x", 3.0*x, 3.0*a, 3.0, 0.0 );
	check( "x 3", x*3.0, 3.0*a, 3.0, 0.0 );
	check( "x / 4", x/4.0, a/4.0, 0.25, 0.0 );
	check( "5 / x", 5.0/x, 5.0/a, -5.0/( a*a ), 0.0 );
	check( "sqrt", sqrt( x ), std::sqrt( a ), 0.5/std::sqrt( a ), 0.0 );
	check( "exp", exp( x ), std::exp( a ), std::exp( a ), 0.0 );
	check( "log", log( x ), std::log( a ), 1.0/a, 0.0 );
	check( "sin", sin( x ), std::sin( a ), std::cos( a ), 0.0 );
	check( "cos", cos( x ), std::cos( a ), -std::sin( a ), 0.0 );
	check( "atan", atan( x ), std::atan( a ), 1.0/( 1.0 + a*a ), 0.0 );
	check( "atan2", atan2( y, x ), std::atan2( b, a ), -b/( a*a + b*b ), a/( a*a + b*b ) );
	check( "hypot", hypot( x, y ), std::hypot( a, b ), a/std::hypot( a, b ), b/std::hypot( a, b ) );
	check( "pow", pow( x, 2.5 ), std::pow( a, 2.5 ), 2.5*std::pow( a, 1.5 ), 0.0 );
	check( "abs of a negative", abs( -x ), a, 1.0, 0.0 );
	D3 z = x;
	z += y;
	z *= x;
	z -= 1.0;
	z /= y;
	// ( ( x + y ) x - 1 )/y
	double const g = ( ( a + b )*a - 1.0 )/b;
	check( "the compound assignments", z, g, ( 2.0*a + b )/b, a/b - g/b );
	// A composition: the chain rule through three functions.
	check( "exp( sin( x y ) )", exp( sin( x*y ) ), std::exp( std::sin( a*b ) ),
	       std::exp( std::sin( a*b ) )*std::cos( a*b )*b, std::exp( std::sin( a*b ) )*std::cos( a*b )*a );
	BOOST_TEST( ( x < y ) );
	BOOST_TEST( ( x < 1.0 ) );
	BOOST_TEST( ( 1.0 < y ) );
	BOOST_TEST( !( x == y ) );
	BOOST_TEST( meq::valueOf( x ) == a );
	BOOST_TEST( meq::valueOf( a ) == a );
}

/*
 * A PLAIN OPERAND IS TAKEN IN THE DUAL'S OWN SCALAR. MFEM's dual takes it as
 * real_t, which is float in a single build: there 0.1 would arrive as
 * 0.100000001490116 and the sum below would be wrong in its eighth digit.
 */
BOOST_AUTO_TEST_CASE( aPlainOperandKeepsTheDualsOwnPrecision )
{
	meq::Dual< double, 1 > const one = meq::Dual< double, 1 >::seeded( 1.0, 0 );
	BOOST_TEST( ( one*0.1 ).value == 0.1 );
	BOOST_TEST( ( one*0.1 ).gradient[ 0 ] == 0.1 );
	BOOST_TEST( ( one + 1.0e-12 ).value == 1.0 + 1.0e-12 );
	BOOST_TEST( ( 0.1/one ).value == 0.1 );
}

/*
 * THE ROOT OF x^3 + p x - 1 = 0 IN p: the root found by Newton in double, its
 * derivative by one step in the dual type, against the closed form
 * dx/dp = -x/( 3 x^2 + p ). Its value is the root as found, bit for bit.
 */
BOOST_AUTO_TEST_CASE( aRootsDerivativeIsTheImplicitFunctionTheorems )
{
	for ( double const p : { 0.5, 2.0, 7.0 } )
	{
		double x = 1.0;
		for ( int i = 0; i < 60; ++i )
			x -= ( x*x*x + p*x - 1.0 )/( 3.0*x*x + p );
		D2 const pd = D2::seeded( p, 1 );
		D2 const residual = x*x*x + pd*x - 1.0;
		D2 const root = meq::implicitRoot( x, residual, 3.0*x*x + p );
		BOOST_TEST( root.value == x );
		BOOST_TEST( root.gradient[ 0 ] == 0.0 );
		double const closed = -x/( 3.0*x*x + p );
		BOOST_TEST( near( root.gradient[ 1 ], closed, tight ), "p = " << p << ": " << root.gradient[ 1 ]
		            << " against " << closed );
	}
}

/*
 * TWO EQUATIONS: the circle x^2 + y^2 = r^2 meets the line y = m x at
 * x = r/sqrt( 1 + m^2 ), y = m x. Directions: r, then m.
 */
BOOST_AUTO_TEST_CASE( aPairOfRootsTakesTheJacobiansInverse )
{
	double const r = 1.7, m = 0.6;
	double const s = std::sqrt( 1.0 + m*m );
	double const x = r/s, y = m*r/s;
	D2 const rd = D2::seeded( r, 0 ), md = D2::seeded( m, 1 );
	D2 const residual[ 2 ] = { D2( x*x + y*y ) - rd*rd, D2( y ) - md*x };
	double const jacobian[ 2 ][ 2 ] = { { 2.0*x, 2.0*y }, { -m, 1.0 } };
	double const root[ 2 ] = { x, y };
	D2 found[ 2 ];
	meq::implicitRoot2( root, residual, jacobian, found );
	double const dxdm = -r*m/( s*s*s ), dydm = r/( s*s*s );
	BOOST_TEST( found[ 0 ].value == x );
	BOOST_TEST( found[ 1 ].value == y );
	BOOST_TEST( near( found[ 0 ].gradient[ 0 ], 1.0/s, tight ), found[ 0 ].gradient[ 0 ] );
	BOOST_TEST( near( found[ 1 ].gradient[ 0 ], m/s, tight ), found[ 1 ].gradient[ 0 ] );
	BOOST_TEST( near( found[ 0 ].gradient[ 1 ], dxdm, tight ), found[ 0 ].gradient[ 1 ] );
	BOOST_TEST( near( found[ 1 ].gradient[ 1 ], dydm, tight ), found[ 1 ].gradient[ 1 ] );
}

namespace
{
	/// Abscissae and data that both move with the two parameters ( p, q ):
	/// a fit through moving abscissae, as a traced line's arc length is.
	template< typename Scalar >
	void movingData( int n, Scalar const &p, Scalar const &q, std::vector< Scalar > &s, std::vector< Scalar > &y )
	{
		s.clear();
		y.clear();
		for ( int i = 0; i < n; ++i )
		{
			double const t = static_cast< double >( i )/( n - 1 );
			Scalar const si = t + p*std::sin( 3.0*i )*0.02;
			s.push_back( si );
			y.push_back( exp( q*si ) + 0.05*std::cos( 5.0*i ) );
		}
	}

	/// The normal equations A^T A c = A^T y solved by Gaussian elimination,
	/// in whatever scalar: an algorithm the implicit step does not share.
	template< typename Scalar >
	std::vector< Scalar > normalEquations( int rows, int columns, std::vector< Scalar > const &a,
	                                       std::vector< Scalar > const &y )
	{
		std::vector< Scalar > m( static_cast< std::size_t >( columns*( columns + 1 ) ) );
		auto at = [ & ]( int i, int j ) -> Scalar & { return m[ static_cast< std::size_t >( i*( columns + 1 ) + j ) ]; };
		for ( int i = 0; i < columns; ++i )
		{
			for ( int j = 0; j < columns; ++j )
			{
				Scalar sum( 0.0 );
				for ( int r = 0; r < rows; ++r )
					sum += a[ static_cast< std::size_t >( r*columns + i ) ]*a[ static_cast< std::size_t >( r*columns + j ) ];
				at( i, j ) = sum;
			}
			Scalar sum( 0.0 );
			for ( int r = 0; r < rows; ++r )
				sum += a[ static_cast< std::size_t >( r*columns + i ) ]*y[ static_cast< std::size_t >( r ) ];
			at( i, columns ) = sum;
		}
		for ( int k = 0; k < columns; ++k )
			for ( int i = k + 1; i < columns; ++i )
			{
				Scalar const f = at( i, k )/at( k, k );
				for ( int j = k; j <= columns; ++j )
					at( i, j ) -= f*at( k, j );
			}
		std::vector< Scalar > c( static_cast< std::size_t >( columns ) );
		for ( int i = columns - 1; i >= 0; --i )
		{
			Scalar sum = at( i, columns );
			for ( int j = i + 1; j < columns; ++j )
				sum -= at( i, j )*c[ static_cast< std::size_t >( j ) ];
			c[ static_cast< std::size_t >( i ) ] = sum/at( i, i );
		}
		return c;
	}

	/// Chebyshev columns T_0 .. T_{columns-1} at t = 2 s - 1, row-major.
	template< typename Scalar >
	std::vector< Scalar > chebyshevDesign( std::vector< Scalar > const &s, int columns )
	{
		std::vector< Scalar > a;
		for ( Scalar const &si : s )
		{
			Scalar const t = 2.0*si - 1.0;
			Scalar t0( 1.0 ), t1 = t;
			for ( int k = 0; k < columns; ++k )
			{
				if ( k == 0 )
					a.push_back( t0 );
				else if ( k == 1 )
					a.push_back( t1 );
				else
				{
					Scalar const next = 2.0*t*t1 - t0;
					t0 = t1;
					t1 = next;
					a.push_back( next );
				}
			}
		}
		return a;
	}
}

/*
 * A STRAIGHT LINE THROUGH MOVING POINTS: slope and intercept in closed form,
 * differentiated in the dual type, against the implicit step from the
 * double fit. The residual of this data is far from zero, so dropping the
 * dA^T r term is a difference of order one.
 */
BOOST_AUTO_TEST_CASE( aLinesFitDerivativeIsTheClosedForms )
{
	int const n = 9;
	D2 const p = D2::seeded( 0.3, 0 ), q = D2::seeded( 1.1, 1 );
	std::vector< D2 > s, y;
	movingData( n, p, q, s, y );
	D2 sumS( 0.0 ), sumY( 0.0 ), sumSS( 0.0 ), sumSY( 0.0 );
	for ( int i = 0; i < n; ++i )
	{
		sumS += s[ static_cast< std::size_t >( i ) ];
		sumY += y[ static_cast< std::size_t >( i ) ];
		sumSS += s[ static_cast< std::size_t >( i ) ]*s[ static_cast< std::size_t >( i ) ];
		sumSY += s[ static_cast< std::size_t >( i ) ]*y[ static_cast< std::size_t >( i ) ];
	}
	D2 const slope = ( n*sumSY - sumS*sumY )/( n*sumSS - sumS*sumS );
	D2 const intercept = ( sumY - slope*sumS )/static_cast< double >( n );
	std::vector< D2 > design;
	for ( D2 const &si : s )
	{
		design.push_back( D2( 1.0 ) );
		design.push_back( si );
	}
	std::vector< D2 > const fit
		= meq::implicitLeastSquares< 2 >( n, 2, design, y, { intercept.value, slope.value } );
	for ( int k = 0; k < 2; ++k )
	{
		BOOST_TEST( near( fit[ 0 ].gradient[ k ], intercept.gradient[ k ], 1.0e-13 ),
		            "intercept along " << k << ": " << fit[ 0 ].gradient[ k ] << " against " << intercept.gradient[ k ] );
		BOOST_TEST( near( fit[ 1 ].gradient[ k ], slope.gradient[ k ], 1.0e-13 ),
		            "slope along " << k << ": " << fit[ 1 ].gradient[ k ] << " against " << slope.gradient[ k ] );
	}
	BOOST_TEST( fit[ 0 ].value == intercept.value );
	BOOST_TEST( fit[ 1 ].value == slope.value );
}

/*
 * A CHEBYSHEV FIT, AS THE MIRROR EXTRACTION MAKES ONE: five columns through
 * twenty-one moving points, against the normal equations differentiated
 * through Gaussian elimination in the dual type.
 */
BOOST_AUTO_TEST_CASE( aChebyshevFitsDerivativeIsTheNormalEquations )
{
	int const n = 21, columns = 5;
	D2 const p = D2::seeded( 0.3, 0 ), q = D2::seeded( 1.1, 1 );
	std::vector< D2 > s, y;
	movingData( n, p, q, s, y );
	std::vector< D2 > const design = chebyshevDesign( s, columns );
	std::vector< D2 > const reference = normalEquations( n, columns, design, y );
	std::vector< double > coefficients;
	for ( D2 const &c : reference )
		coefficients.push_back( c.value );
	std::vector< D2 > const fit = meq::implicitLeastSquares< 2 >( n, columns, design, y, coefficients );
	for ( int j = 0; j < columns; ++j )
		for ( int k = 0; k < 2; ++k )
			BOOST_TEST( near( fit[ static_cast< std::size_t >( j ) ].gradient[ k ],
			                  reference[ static_cast< std::size_t >( j ) ].gradient[ k ], 1.0e-10 ),
			            "c_" << j << " along " << k << ": " << fit[ static_cast< std::size_t >( j ) ].gradient[ k ]
			                 << " against " << reference[ static_cast< std::size_t >( j ) ].gradient[ k ] );
}

/*
 * A FIT WHOSE PIVOTS CYCLE: the Chebyshev design with its columns scaled by
 * 2, 1, 3, 0.5 and 4, so that the column-pivoted QR takes them in an order
 * that is no involution, and a permutation applied the wrong way round moves
 * every coefficient's derivative to another column's.
 */
BOOST_AUTO_TEST_CASE( aFitWhosePivotsCycleKeepsEachColumnsDerivative )
{
	int const n = 21, columns = 5;
	double const scales[ columns ] = { 2.0, 1.0, 3.0, 0.5, 4.0 };
	D2 const p = D2::seeded( 0.3, 0 ), q = D2::seeded( 1.1, 1 );
	std::vector< D2 > s, y;
	movingData( n, p, q, s, y );
	std::vector< D2 > design = chebyshevDesign( s, columns );
	for ( std::size_t i = 0; i < design.size(); ++i )
		design[ i ] *= scales[ i % columns ];
	std::vector< D2 > const reference = normalEquations( n, columns, design, y );
	std::vector< double > coefficients;
	for ( D2 const &c : reference )
		coefficients.push_back( c.value );
	std::vector< D2 > const fit = meq::implicitLeastSquares< 2 >( n, columns, design, y, coefficients );
	for ( int j = 0; j < columns; ++j )
		for ( int k = 0; k < 2; ++k )
			BOOST_TEST( near( fit[ static_cast< std::size_t >( j ) ].gradient[ k ],
			                  reference[ static_cast< std::size_t >( j ) ].gradient[ k ], 1.0e-10 ),
			            "c_" << j << " along " << k << ": " << fit[ static_cast< std::size_t >( j ) ].gradient[ k ]
			                 << " against " << reference[ static_cast< std::size_t >( j ) ].gradient[ k ] );
}

BOOST_AUTO_TEST_CASE( aFitWithoutAUniqueDerivativeIsRefused )
{
	std::vector< D2 > const design = { D2( 1.0 ), D2( 2.0 ), D2( 2.0 ), D2( 4.0 ), D2( 3.0 ), D2( 6.0 ) };
	std::vector< D2 > const data = { D2( 1.0 ), D2( 2.0 ), D2( 3.0 ) };
	BOOST_CHECK_THROW( meq::implicitLeastSquares< 2 >( 3, 2, design, data, { 0.0, 0.5 } ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::implicitLeastSquares< 2 >( 3, 2, design, data, { 0.0 } ), std::invalid_argument );
	BOOST_CHECK_THROW( meq::implicitLeastSquares< 2 >( 2, 3, design, data, { 0.0, 0.5, 1.0 } ),
	                   std::invalid_argument );
}

/*
 * THE SAME STEP IN FLOAT, at float's bound in both builds: the root of
 * x^3 + p x - 1, and an operation table's worth of chain rule.
 */
BOOST_AUTO_TEST_CASE( theStepHoldsInFloat )
{
	using F2 = meq::Dual< float, 2 >;
	float const loose = 64.0f*std::numeric_limits< float >::epsilon();
	float const p = 2.0f;
	float x = 1.0f;
	for ( int i = 0; i < 40; ++i )
		x -= ( x*x*x + p*x - 1.0f )/( 3.0f*x*x + p );
	F2 const pd = F2::seeded( p, 0 );
	F2 const root = meq::implicitRoot( x, x*x*x + pd*x - 1.0f, 3.0f*x*x + p );
	float const closed = -x/( 3.0f*x*x + p );
	BOOST_TEST( near( root.gradient[ 0 ], closed, loose ), root.gradient[ 0 ] << " against " << closed );
	F2 const a = F2::seeded( 0.7f, 1 );
	F2 const f = exp( sin( a*a ) );
	float const df = std::exp( std::sin( 0.49f ) )*std::cos( 0.49f )*1.4f;
	BOOST_TEST( near( f.gradient[ 1 ], df, loose ), f.gradient[ 1 ] << " against " << df );
}
