/*
 * PARDISO'S REPRODUCIBLE MODE, iparm[33], ON ONE RIGHT-HAND SIDE AND ON
 * SEVERAL: the bits of the solution and the solve phase's time at a given
 * thread count. MEASUREMENTS.md M-612 is its table. Not a ctest: it prints a
 * hash and a timing, and a reader compares hashes across thread counts.
 *
 * MFEM's PardisoSolver settings (iparm[1] = 2, METIS; iparm[9] = 13;
 * iparm[10] = 1; iparm[34] = 1; iparm[27] in single), MEQ's refinement cap
 * of 0, on a nonsymmetric 9-point operator on an n x n grid -- the matrix
 * upstream's own probe used -- factorised once and then solved either as
 * one blocked call of `columns` right-hand sides or as `columns` calls of
 * one. PARDISO's threads are its MKL domain's, set here.
 *
 *   PardisoReproducibilityProbe <threads> <iparm33> <single 0|1> <n>
 *                               <mtype 1|11> <columns> <blocked 0|1>
 *                               [iparm24] [iparm23]
 *
 * prints `... thr T solve S s hash H`; equal H at two thread counts is the
 * same bits.
 */
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

#include "mfem/config/config.hpp"

#ifdef MFEM_USE_MKL_PARDISO
#include <mkl.h>

namespace
{
	template <typename T>
	int probe( int threads, int reproducible, int n, int single, MKL_INT matrixType,
	           MKL_INT columns, bool blocked, int solveControl, int factorControl )
	{
		int const rows = n*n;
		std::vector<MKL_INT> rowStart( rows + 1, 0 );
		std::vector<MKL_INT> column;
		std::vector<T> value;
		for ( int r = 0; r < n; r++ )
			for ( int c = 0; c < n; c++ )
			{
				int const row = r*n + c;
				for ( int dr = -1; dr <= 1; dr++ )
					for ( int dc = -1; dc <= 1; dc++ )
					{
						int const rr = r + dr;
						int const cc = c + dc;
						if ( rr < 0 || rr >= n || cc < 0 || cc >= n )
							continue;
						double const v = ( dr == 0 && dc == 0 )
							? 8.0 + 0.3*std::sin( row )
							: -1.0 + 0.4*dc + 0.15*dr + 0.01*std::cos( 3.0*row + dr + 5*dc );
						column.push_back( rr*n + cc );
						value.push_back( static_cast<T>( v ) );
					}
				rowStart[ row + 1 ] = static_cast<MKL_INT>( column.size() );
			}
		std::vector<T> rhs( static_cast<std::size_t>( rows )*columns );
		std::vector<T> x( rhs.size() );
		for ( std::size_t i = 0; i < rhs.size(); i++ )
			rhs[ i ] = static_cast<T>( std::sin( 0.37*i + 1.0 ) );

		void *handle[ 64 ] = {};
		MKL_INT iparm[ 64 ] = {};
		iparm[ 0 ] = 1;
		iparm[ 1 ] = 2;
		iparm[ 9 ] = 13;
		iparm[ 10 ] = 1;
		iparm[ 26 ] = 1;
		iparm[ 27 ] = single;
		iparm[ 34 ] = 1;
		iparm[ 33 ] = reproducible;
		iparm[ 24 ] = solveControl;
		iparm[ 23 ] = factorControl;
		MKL_INT maxfct = 1;
		MKL_INT mnum = 1;
		MKL_INT phase = 12;
		MKL_INT messages = 0;
		MKL_INT error = 0;
		MKL_INT unused = 0;
		MKL_INT size = rows;
		MKL_INT one = 1;
		T dummy = 0;

		mkl_domain_set_num_threads( threads, MKL_DOMAIN_PARDISO );
		pardiso( handle, &maxfct, &mnum, &matrixType, &phase, &size, value.data(), rowStart.data(),
		         column.data(), &unused, &one, iparm, &messages, &dummy, &dummy, &error );
		if ( error != 0 )
		{
			std::printf( "analysis and factorisation failed: %d\n", static_cast<int>( error ) );
			return 1;
		}

		phase = 33;
		double const start = dsecnd();
		if ( blocked )
			pardiso( handle, &maxfct, &mnum, &matrixType, &phase, &size, value.data(), rowStart.data(),
			         column.data(), &unused, &columns, iparm, &messages, rhs.data(), x.data(), &error );
		else
			for ( MKL_INT k = 0; k < columns && error == 0; k++ )
				pardiso( handle, &maxfct, &mnum, &matrixType, &phase, &size, value.data(),
				         rowStart.data(), column.data(), &unused, &one, iparm, &messages,
				         rhs.data() + static_cast<std::size_t>( k )*rows,
				         x.data() + static_cast<std::size_t>( k )*rows, &error );
		double const seconds = dsecnd() - start;
		if ( error != 0 )
		{
			std::printf( "solve failed: %d\n", static_cast<int>( error ) );
			return 1;
		}

		std::uint64_t hash = 1469598103934665603ull;
		auto const *bytes = reinterpret_cast<unsigned char const *>( x.data() );
		for ( std::size_t k = 0; k < x.size()*sizeof( T ); k++ )
			hash = ( hash ^ bytes[ k ] )*1099511628211ull;
		std::printf( "mtype %d columns %d %s %s iparm33 %d iparm24 %d iparm23 %d thr %d "
		             "solve %.3f s hash %016llx\n",
		             static_cast<int>( matrixType ), static_cast<int>( columns ),
		             blocked ? "blocked" : "one-by-one", single ? "single" : "double", reproducible,
		             solveControl, factorControl, threads, seconds,
		             static_cast<unsigned long long>( hash ) );

		phase = -1;
		pardiso( handle, &maxfct, &mnum, &matrixType, &phase, &size, value.data(), rowStart.data(),
		         column.data(), &unused, &one, iparm, &messages, &dummy, &dummy, &error );
		return 0;
	}
}

int main( int argc, char **argv )
{
	if ( argc < 8 )
	{
		std::printf( "usage: %s <threads> <iparm33> <single 0|1> <n> <mtype 1|11> <columns> "
		             "<blocked 0|1> [iparm24] [iparm23]\n", argv[ 0 ] );
		return 2;
	}
	int const threads = std::atoi( argv[ 1 ] );
	int const reproducible = std::atoi( argv[ 2 ] );
	int const single = std::atoi( argv[ 3 ] );
	int const n = std::atoi( argv[ 4 ] );
	MKL_INT const matrixType = std::atoi( argv[ 5 ] );
	MKL_INT const columns = std::atoi( argv[ 6 ] );
	bool const blocked = std::atoi( argv[ 7 ] ) != 0;
	int const solveControl = argc > 8 ? std::atoi( argv[ 8 ] ) : 0;
	int const factorControl = argc > 9 ? std::atoi( argv[ 9 ] ) : 0;
	return single
		? probe<float>( threads, reproducible, n, 1, matrixType, columns, blocked, solveControl, factorControl )
		: probe<double>( threads, reproducible, n, 0, matrixType, columns, blocked, solveControl, factorControl );
}
#else
int main()
{
	std::printf( "PardisoReproducibilityProbe: skipped -- no PARDISO in this build\n" );
	return 0;
}
#endif
