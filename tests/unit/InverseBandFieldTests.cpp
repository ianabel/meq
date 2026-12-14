#define BOOST_TEST_MODULE InverseBandFieldTests
#include <boost/test/included/unit_test.hpp>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <vector>
#include "meq/InverseBand.hpp"
#include "meq/InverseBandField.hpp"

/*
 * meq::lapackDenseSolver()'s TRIANGULAR SWEEPS, threaded (Newton-Krylov's
 * preconditioner, applied once a GMRES iteration): J x = b and J^T x = b on
 * the blocked LU solve their systems to round-off, against the matrix
 * itself, and give the same bits at one, two, four and eight threads. The
 * size is no multiple of the sweeps' block or chunk, so the ragged edges
 * are read.
 */
extern "C"
{
	void dgetrf_( int *, int *, double *, int *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
	void dgetrs_( char *, int *, int *, double *, int *, int *, double *, int *, int * );   // NOLINT(readability-identifier-naming): LAPACK's name
}

namespace
{
	/// A row-major J, n x n: smooth entries plus a diagonal of order n, so
	/// it is well conditioned but needs pivoting (the diagonal is
	/// smaller than the largest off-diagonal in each row's half).
	meq::BandMatrix matrix( std::size_t n )
	{
		meq::BandMatrix j( n*n );
		for ( std::size_t r = 0; r < n; ++r )
			for ( std::size_t c = 0; c < n; ++c )
			{
				double const x = static_cast<double>( r ), y = static_cast<double>( c );
				j[ r*n + c ] = std::sin( 0.013*x*y + 0.7*x - 0.3*y ) + ( r == c ? 0.4*std::sqrt( n ) : 0.0 );
			}
		return j;
	}

	/// max_r | ( J x - b )_r | over max | J | max | x |.
	double residual( meq::BandMatrix const &j, std::vector<double> const &x, std::vector<double> const &b,
	                 bool transposed )
	{
		std::size_t const n = b.size();
		double worst = 0.0, jScale = 0.0, xScale = 0.0;
		for ( double v : j )
			jScale = std::max( jScale, std::abs( v ) );
		for ( double v : x )
			xScale = std::max( xScale, std::abs( v ) );
		for ( std::size_t r = 0; r < n; ++r )
		{
			double sum = -b[ r ];
			for ( std::size_t c = 0; c < n; ++c )
				sum += ( transposed ? j[ c*n + r ] : j[ r*n + c ] )*x[ c ];
			worst = std::max( worst, std::abs( sum ) );
		}
		return worst/( jScale*xScale*static_cast<double>( n ) );
	}
}

BOOST_AUTO_TEST_CASE( theThreadedSweepsSolveToRoundOffWithTheSameBitsAtEveryThreadCount )
{
	std::size_t const n = 1301;
	meq::BandMatrix const j = matrix( n );
	std::vector<double> b( n );
	for ( std::size_t m = 0; m < n; ++m )
		b[ m ] = std::cos( 0.37*static_cast<double>( m ) ) + 0.1;
	for ( bool transposed : { false, true } )
	{
		std::vector<double> first;
		for ( std::size_t threads : { 1u, 2u, 4u, 8u } )
		{
			std::unique_ptr<meq::BandDenseSolver> solver = meq::lapackDenseSolver( threads );
			solver->factor( n, meq::BandMatrix( j ) );
			std::vector<double> x( b );
			if ( transposed )
				solver->solveTransposed( x.data() );
			else
				solver->solve( x.data() );
			double const miss = residual( j, x, b, transposed );
			BOOST_TEST_MESSAGE( ( transposed ? "J^T x = b" : "J x = b" ) << ", " << threads
			                                                              << " threads: residual " << miss
			                                                              << " of | J | | x | n" );
			BOOST_TEST( miss <= 4.0*std::numeric_limits<double>::epsilon() );
			if ( first.empty() )
				first = x;
			else
				BOOST_TEST( std::memcmp( first.data(), x.data(), n*sizeof( double ) ) == 0 );
		}
	}
}

/*
 * TIMING, NOT A TEST (disabled; run by name): the sweeps at the band's
 * 65 x 65 size, 16,900 unknowns (2.3 GB), at 1, 2, 4 and 8 threads, J x = b
 * five times each. MEQ_SWEEP_SIZE overrides the size. MEASUREMENTS.md M-668.
 */
BOOST_AUTO_TEST_CASE( theSweepsScaleWithTheThreads, *boost::unit_test::disabled() )
{
	std::size_t const n = std::getenv( "MEQ_SWEEP_SIZE" ) ? std::stoul( std::getenv( "MEQ_SWEEP_SIZE" ) ) : 16900;
	std::vector<double> b( n );
	for ( std::size_t m = 0; m < n; ++m )
		b[ m ] = std::cos( 0.37*static_cast<double>( m ) ) + 0.1;
	{
		// The reference: dgetrf, then dgetrs 'T' (MKL_NUM_THREADS=1), what
		// the sweeps replace.
		meq::BandMatrix a = matrix( n );
		std::vector<int> pivots( n );
		int size = static_cast<int>( n ), one = 1, info = 0;
		dgetrf_( &size, &size, a.data(), &size, pivots.data(), &info );
		double best = 1e300;
		for ( int take = 0; take < 5; ++take )
		{
			std::vector<double> x( b );
			char trans = 'T';
			auto const start = std::chrono::steady_clock::now();
			dgetrs_( &trans, &size, &one, a.data(), &size, pivots.data(), x.data(), &size, &info );
			best = std::min( best, std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count() );
		}
		std::printf( "dgetrs at n = %zu: %.4f s (best of 5)\n", n, best );
	}
	for ( int threads : { 1, 2, 4, 8 } )
	{
		// Factored at each count: the factors' bits do not move with it.
		std::unique_ptr<meq::BandDenseSolver> solver = meq::lapackDenseSolver( static_cast<std::size_t>( threads ) );
		solver->factor( n, matrix( n ) );
		double best = 1e300, bestT = 1e300;
		for ( int take = 0; take < 5; ++take )
		{
			std::vector<double> x( b );
			auto const start = std::chrono::steady_clock::now();
			solver->solve( x.data() );
			best = std::min( best, std::chrono::duration<double>( std::chrono::steady_clock::now() - start ).count() );
			x = b;
			auto const startT = std::chrono::steady_clock::now();
			solver->solveTransposed( x.data() );
			bestT = std::min( bestT,
			                  std::chrono::duration<double>( std::chrono::steady_clock::now() - startT ).count() );
		}
		std::printf( "sweeps at n = %zu, %d threads: J x = b %.4f s, J^T x = b %.4f s (best of 5)\n", n, threads, best,
		             bestT );
	}
}
