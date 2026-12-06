// Unit tests for src/meq/SmallDense.cpp: the compiled dgetrf_/dgetrs_/dgemm_
// that the meq executable puts in front of the BLAS/LAPACK it links.
//
// The reference is the library the layer forwards to, reached the way the
// layer reaches it, dlsym( RTLD_NEXT ). Both are called on the same data:
//
//   * THE LU must pick the same pivots and report the same `info` as LAPACK's
//     -- they decide every later solve -- on random matrices, on a matrix with
//     a zero column (info > 0, the factorisation carries on past it), and on
//     one whose candidate pivots tie in magnitude, where idamax's "first of
//     the largest" is the rule. The factors themselves agree to rounding, not
//     to the bit. NOT on a matrix that is singular only in exact arithmetic --
//     a repeated column, say: its later pivots are chosen among rounding
//     noise, which two LU implementations need not round alike, and in 4 of
//     48 such cases (n = 19, 26, 32, 33) the choice differs from MKL's.
//   * THE SOLVE is given LAPACK's own factors, so it is the solve alone that
//     is measured.
//   * THE PRODUCT, both op(A), with alpha and beta not 1 and with beta = 0
//     over a C full of NaN, which BLAS does not read. Leading dimensions are
//     padded, and the padding must come back untouched.
//   * A CALL OUTSIDE THE LIMITS is forwarded, so it must be LAPACK's answer to
//     the bit.
//
// THE CONTROLS are that the symbols under test are not the reference, and
// that the factors and products differ from the reference's somewhere, by
// rounding: if the link bound this file's dgemm_ to the BLAS's, or
// MEQ_SMALL_DENSE=0 forwarded every call, each comparison would pass by
// comparing a library with itself.
//
// Sizes run to 48, the layer's limit; MEQ's largest block is 2 n_k = 42 at
// k = 5.

#define BOOST_TEST_MODULE SmallDenseTests
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif
#include <boost/test/unit_test.hpp>

#include <dlfcn.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

extern "C"
{
	void dgetrf_( int const *, int const *, double *, int const *, int *, int * );
	void dgetrs_( char const *, int const *, int const *, double const *, int const *, int const *, double *,
	              int const *, int * );
	void dgemm_( char const *, char const *, int const *, int const *, int const *, double const *, double const *,
	             int const *, double const *, int const *, double const *, double *, int const * );
	void dgemv_( char const *, int const *, int const *, double const *, double const *, int const *, double const *,
	             int const *, double const *, double *, int const * );
}

// NOTHING ELSE IN THIS FILE NEEDS THE BLAS: every call it makes resolves to
// the layer's own definitions, so an as-needed link would leave the library
// out of the process and the reference below would find nothing. dgemv_,
// which the layer does not define, keeps it in.
void ( *volatile const keepTheBlasLinked )() = reinterpret_cast< void ( * )() >( &dgemv_ );

namespace
{
	using GetrfFn = decltype( &dgetrf_ );
	using GetrsFn = decltype( &dgetrs_ );
	using GemmFn = decltype( &dgemm_ );

	template < class F > F next( char const *name ) { return reinterpret_cast< F >( dlsym( RTLD_NEXT, name ) ); }

	GetrfFn const refGetrf = next< GetrfFn >( "dgetrf_" );
	GetrsFn const refGetrs = next< GetrsFn >( "dgetrs_" );
	GemmFn const refGemm = next< GemmFn >( "dgemm_" );

	constexpr int MaxSize = 48;

	double maxAbs( std::vector< double > const &x, int rows, int cols, int ld )
	{
		double m = 0.0;
		for ( int j = 0; j < cols; j++ )
			for ( int i = 0; i < rows; i++ )
				m = std::max( m, std::fabs( x[i + j * ld] ) );
		return m;
	}
}

BOOST_AUTO_TEST_CASE( theSymbolsUnderTestAreNotTheReference )
{
	BOOST_REQUIRE( keepTheBlasLinked );
	BOOST_REQUIRE( refGetrf && refGetrs && refGemm );
	BOOST_TEST( reinterpret_cast< void * >( refGetrf ) != reinterpret_cast< void * >( &dgetrf_ ) );
	BOOST_TEST( reinterpret_cast< void * >( refGetrs ) != reinterpret_cast< void * >( &dgetrs_ ) );
	BOOST_TEST( reinterpret_cast< void * >( refGemm ) != reinterpret_cast< void * >( &dgemm_ ) );
}

BOOST_AUTO_TEST_CASE( theLuPivotsAndInfoAreLapacksAndTheSolveAgreesToRounding )
{
	std::mt19937 gen( 7 );
	std::uniform_real_distribution< double > u( -1.0, 1.0 );
	std::uniform_int_distribution< int > pad( 0, 3 );
	double worstFactor = 0.0, worstSolve = 0.0;
	int zeroPivotCases = 0;
	for ( int n = 1; n <= MaxSize; n++ )
		for ( int rep = 0; rep < 12; rep++ )
		{
			int const lda = n + pad( gen ), ldb = n + pad( gen ), nrhs = 1 + int( gen() % 12 );
			std::vector< double > a( lda * n );
			for ( double &x : a )
				x = u( gen );
			if ( rep == 0 && n > 2 )
				for ( int i = 0; i < n; i++ )
					a[i + lda] = 0.0;   // a zero column
			if ( rep == 1 )
				for ( int j = 0; j < n; j++ )
					for ( int i = 0; i < n; i++ )
						a[i + j * lda] = ( i > j ? 0.5 : 2.0 ) * ( ( i + j ) % 2 ? 1.0 : -1.0 );   // ties
			std::vector< double > lu = a, luRef = a;
			std::vector< int > ip( n ), ipRef( n );
			int info = -1, infoRef = -2;
			dgetrf_( &n, &n, lu.data(), &lda, ip.data(), &info );
			refGetrf( &n, &n, luRef.data(), &lda, ipRef.data(), &infoRef );
			BOOST_TEST_CONTEXT( "n = " << n << ", case " << rep )
			{
				BOOST_TEST( info == infoRef );
				BOOST_TEST( ip == ipRef, boost::test_tools::per_element() );
			}
			zeroPivotCases += infoRef > 0;
			double const scale = maxAbs( luRef, n, n, lda );
			for ( int j = 0; j < n; j++ )
				for ( int i = 0; i < n; i++ )
					worstFactor = std::max( worstFactor, std::fabs( lu[i + j * lda] - luRef[i + j * lda] ) / scale );
			if ( rep < 2 )
				continue;
			std::vector< double > b( ldb * nrhs );
			for ( double &x : b )
				x = u( gen );
			std::vector< double > bRef = b;
			dgetrs_( "N", &n, &nrhs, luRef.data(), &lda, ipRef.data(), b.data(), &ldb, &info );
			refGetrs( "N", &n, &nrhs, luRef.data(), &lda, ipRef.data(), bRef.data(), &ldb, &infoRef );
			BOOST_TEST( info == 0 );
			double const s = maxAbs( bRef, n, nrhs, ldb );
			for ( int r = 0; r < nrhs; r++ )
				for ( int i = 0; i < n; i++ )
					worstSolve = std::max( worstSolve, std::fabs( b[i + r * ldb] - bRef[i + r * ldb] ) / s );
		}
	BOOST_TEST_MESSAGE( "worst factor difference " << worstFactor << ", worst solve difference " << worstSolve
	                                               << ", zero-pivot cases " << zeroPivotCases );
	BOOST_TEST( zeroPivotCases >= MaxSize - 2 );   // the zero column is reached at every n > 2
	BOOST_TEST( worstFactor < 1e-13 );
	BOOST_TEST( worstFactor > 0.0, "the kernels ran: the factors are not the reference's bits" );
	BOOST_TEST( worstSolve < 1e-13 );
}

BOOST_AUTO_TEST_CASE( theProductAgreesToRoundingAndLeavesPaddingAlone )
{
	std::mt19937 gen( 11 );
	std::uniform_real_distribution< double > u( -1.0, 1.0 );
	std::uniform_int_distribution< int > pad( 0, 3 );
	double const alphas[] = { 1.0, -1.0, 2.5 }, betas[] = { 0.0, 1.0, -0.5 };
	double worst = 0.0;
	for ( int m = 1; m <= MaxSize; m++ )
		for ( int rep = 0; rep < 9; rep++ )
			for ( bool ta : { false, true } )
			{
				int const n = 1 + int( gen() % MaxSize ), k = 1 + int( gen() % MaxSize );
				int const lda = ( ta ? k : m ) + pad( gen ), ldb = k + pad( gen ), ldc = m + pad( gen );
				double const alpha = alphas[rep % 3], beta = betas[rep / 3];
				std::vector< double > a( lda * ( ta ? m : k ) ), b( ldb * n ), c( ldc * n );
				for ( double &x : a )
					x = u( gen );
				for ( double &x : b )
					x = u( gen );
				for ( double &x : c )
					x = beta == 0.0 ? std::nan( "" ) : u( gen );
				std::vector< double > cRef = c;
				char const *t = ta ? "T" : "N";
				dgemm_( t, "N", &m, &n, &k, &alpha, a.data(), &lda, b.data(), &ldb, &beta, c.data(), &ldc );
				refGemm( t, "N", &m, &n, &k, &alpha, a.data(), &lda, b.data(), &ldb, &beta, cRef.data(), &ldc );
				for ( int j = 0; j < n; j++ )
				{
					for ( int i = 0; i < m; i++ )
					{
						double const d = std::fabs( c[i + j * ldc] - cRef[i + j * ldc] );
						BOOST_TEST_REQUIRE( d <= 1e-14 * k, "m " << m << " n " << n << " k " << k << " op(A) "
						                                          << t << ": difference " << d );
						worst = std::max( worst, d );
					}
					for ( int i = m; i < ldc; i++ )
						BOOST_TEST_REQUIRE( ( c[i + j * ldc] == cRef[i + j * ldc]
						                      || ( std::isnan( c[i + j * ldc] ) && std::isnan( cRef[i + j * ldc] ) ) ) );
				}
			}
	BOOST_TEST_MESSAGE( "worst product difference " << worst );
	BOOST_TEST( worst > 0.0, "the kernels ran: the products are not the reference's bits" );
}

BOOST_AUTO_TEST_CASE( aCallOutsideTheLimitsIsLapacksToTheBit )
{
	std::mt19937 gen( 13 );
	std::uniform_real_distribution< double > u( -1.0, 1.0 );
	int const n = MaxSize + 5, nrhs = 3, m = 7, k = 4;
	std::vector< double > a( n * n );
	for ( double &x : a )
		x = u( gen );
	std::vector< double > lu = a, luRef = a;
	std::vector< int > ip( n ), ipRef( n );
	int info, infoRef;
	dgetrf_( &n, &n, lu.data(), &n, ip.data(), &info );
	refGetrf( &n, &n, luRef.data(), &n, ipRef.data(), &infoRef );
	BOOST_TEST( lu == luRef, boost::test_tools::per_element() );
	std::vector< double > b( n * nrhs );
	for ( double &x : b )
		x = u( gen );
	std::vector< double > bRef = b;
	dgetrs_( "N", &n, &nrhs, lu.data(), &n, ip.data(), b.data(), &n, &info );
	refGetrs( "N", &n, &nrhs, luRef.data(), &n, ipRef.data(), bRef.data(), &n, &infoRef );
	BOOST_TEST( b == bRef, boost::test_tools::per_element() );
	// op(B) = B^T is outside the layer's cases at any size
	std::vector< double > x( m * k ), y( n * k ), c( m * n, 0.0 ), cRef( m * n, 0.0 );
	for ( double &v : x )
		v = u( gen );
	for ( double &v : y )
		v = u( gen );
	double const one = 1.0, zero = 0.0;
	dgemm_( "N", "T", &m, &n, &k, &one, x.data(), &m, y.data(), &n, &zero, c.data(), &m );
	refGemm( "N", "T", &m, &n, &k, &one, x.data(), &m, y.data(), &n, &zero, cRef.data(), &m );
	BOOST_TEST( c == cRef, boost::test_tools::per_element() );
}
