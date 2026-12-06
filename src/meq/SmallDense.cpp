/*
 * meq::smalldense -- the element-local dense algebra MFEM hands to LAPACK and
 * BLAS, done by compiled kernels when the matrices are small.
 *
 * WHAT IT REPLACES. MFEM is built with MFEM_USE_LAPACK, so every
 * LUFactors::Factor()/Solve() is a dgetrf_/dgetrs_ and every dense
 * mfem::Mult(), MultAtB(), AddMult() is a dgemm_, whatever the size. On MEQ's
 * runs the sizes are tiny: the element blocks of DarcyHybridization's
 * condensation and NPC traversal (A is 2 n_k square, S is n_k square, n_k =
 * (k+1)(k+2)/2, the trace blocks k+1 wide), the Vandermonde solve inside every
 * L2_TriangleElement::CalcShape() (n_k by 1), and the 2x3 times 3x2 Jacobian
 * inside every ElementTransformation::Weight(). At those sizes a library
 * call's entry costs more than its arithmetic.
 *
 * HOW. The three Fortran symbols are defined here, in the executable, so the
 * static link binds MFEM's references to them. They are HIDDEN: absent from
 * the executable's dynamic symbol table, so a shared library's references --
 * UMFPACK's and CHOLMOD's dgemm_, MKL's own -- resolve to the BLAS directly:
 * the kernels serve the calls they were measured on, MFEM's, and nothing
 * else. (UMFPACK's products are op(B) = B^T, which the layer would forward
 * anyway; on the eight rungs of the A/B study, exported or hidden, MEQ's
 * output is the same bits.) Hidden symbols bind only what is linked
 * statically into the executable, so the layer needs MFEM as an archive;
 * CMakeLists.txt adds it only then. A call inside the limits below runs a
 * compiled kernel; every other call is forwarded, unchanged, to the next
 * definition in the lookup order -- the BLAS/LAPACK the executable links --
 * found once with dlsym(RTLD_NEXT). Only the double-precision entries are
 * defined, so a single-precision build is untouched.
 *
 * THE KERNELS. LU with partial pivoting (unblocked, right-looking, the pivot
 * chosen as LAPACK's idamax chooses it: the first of the largest magnitudes),
 * so the pivots and `info` follow dgetf2's conventions, including a zero pivot
 * reported and skipped rather than divided by. The solves advance every
 * right-hand side together, so their recurrences interleave. The products are
 * column-oriented for op(A) = A and four interleaved dot products for A^T. The
 * leading size (n for the LU, m for the product) is a compile-time constant
 * dispatched through a table; the other sizes stay runtime. The answers are
 * not MKL's to the bit: the order of the floating-point operations differs.
 *
 * MEQ_SMALL_DENSE=0 in the environment forwards every call, for comparing the
 * two in one binary.
 */
#include <dlfcn.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <utility>

namespace
{
	constexpr int MaxSize = 48;   ///< largest dimension taken: 2 n_k at k = 5 is 42

	bool enabled()
	{
		static const bool on = []
		{
			char const *v = std::getenv( "MEQ_SMALL_DENSE" );
			return !( v && v[0] == '0' );
		}();
		return on;
	}

	template < class F > F forward( char const *name )
	{
		void *p = dlsym( RTLD_NEXT, name );
		if ( !p )
		{
			std::fprintf( stderr, "meq: no %s after MEQ's own; MEQ_SMALL_DENSE needs a shared BLAS/LAPACK\n", name );
			std::abort();
		}
		return reinterpret_cast< F >( p );
	}

	using GetrfFn = void ( * )( int const *, int const *, double *, int const *, int *, int * );
	using GetrsFn = void ( * )( char const *, int const *, int const *, double const *, int const *, int const *,
	                            double *, int const *, int * );
	using GemmFn = void ( * )( char const *, char const *, int const *, int const *, int const *, double const *,
	                           double const *, int const *, double const *, int const *, double const *, double *,
	                           int const * );

	// ------------------------------------------------------------------ kernels

	template < int N > int getrf( double *__restrict a, int const lda, int *ip )
	{
		int info = 0;
		for ( int i = 0; i < N; i++ )
		{
			int p = i;
			double m = std::fabs( a[i + i * lda] );
			for ( int j = i + 1; j < N; j++ )
			{
				double const v = std::fabs( a[j + i * lda] );
				if ( v > m )
				{
					m = v;
					p = j;
				}
			}
			ip[i] = p + 1;
			if ( a[p + i * lda] == 0.0 )
			{
				// dgetf2: report the first zero pivot and leave the column; the
				// rank-one update below it is a no-op, the column being zero
				if ( info == 0 )
					info = i + 1;
				continue;
			}
			if ( p != i )
				for ( int j = 0; j < N; j++ )
					std::swap( a[i + j * lda], a[p + j * lda] );
			double const r = 1.0 / a[i + i * lda];
			for ( int j = i + 1; j < N; j++ )
				a[j + i * lda] *= r;
			for ( int k = i + 1; k < N; k++ )
			{
				double const aik = a[i + k * lda];
				for ( int j = i + 1; j < N; j++ )
					a[j + k * lda] -= aik * a[j + i * lda];
			}
		}
		return info;
	}

	template < int N > void getrs( int const R, double const *__restrict lu, int const lda, int const *ip,
	                               double *__restrict X, int const ldx )
	{
		for ( int i = 0; i < N; i++ )
		{
			int const p = ip[i] - 1;
			if ( p != i )
				for ( int r = 0; r < R; r++ )
					std::swap( X[i + r * ldx], X[p + r * ldx] );
		}
		for ( int j = 0; j < N; j++ )
			for ( int r = 0; r < R; r++ )
			{
				double const xj = X[j + r * ldx];
				for ( int i = j + 1; i < N; i++ )
					X[i + r * ldx] -= lu[i + j * lda] * xj;
			}
		for ( int j = N - 1; j >= 0; j-- )
		{
			double const d = lu[j + j * lda];
			for ( int r = 0; r < R; r++ )
			{
				double const xj = ( X[j + r * ldx] /= d );
				for ( int i = 0; i < j; i++ )
					X[i + r * ldx] -= lu[i + j * lda] * xj;
			}
		}
	}

	// C (M x N) = alpha op(A) B + beta C, op(A) = A (M x K) or A^T (A is K x M)
	template < int M > void gemm( bool const ta, int const N, int const K, double const alpha,
	                              double const *__restrict A, int const lda, double const *__restrict B, int const ldb,
	                              double const beta, double *__restrict C, int const ldc )
	{
		if ( !ta )
		{
			for ( int n = 0; n < N; n++ )
			{
				double acc[M];
				for ( int m = 0; m < M; m++ )
					acc[m] = 0.0;
				for ( int k = 0; k < K; k++ )
				{
					double const b = B[k + n * ldb];
					double const *a = A + k * lda;
					for ( int m = 0; m < M; m++ )
						acc[m] += a[m] * b;
				}
				double *c = C + n * ldc;
				if ( beta == 0.0 )
					for ( int m = 0; m < M; m++ )
						c[m] = alpha * acc[m];
				else
					for ( int m = 0; m < M; m++ )
						c[m] = beta * c[m] + alpha * acc[m];
			}
			return;
		}
		for ( int n = 0; n < N; n++ )
		{
			double const *b = B + n * ldb;
			double *c = C + n * ldc;
			int m = 0;
			for ( ; m + 4 <= M; m += 4 )
			{
				double const *a0 = A + m * lda, *a1 = a0 + lda, *a2 = a1 + lda, *a3 = a2 + lda;
				double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
				for ( int k = 0; k < K; k++ )
				{
					double const bk = b[k];
					s0 += a0[k] * bk;
					s1 += a1[k] * bk;
					s2 += a2[k] * bk;
					s3 += a3[k] * bk;
				}
				if ( beta == 0.0 )
				{
					c[m] = alpha * s0;
					c[m + 1] = alpha * s1;
					c[m + 2] = alpha * s2;
					c[m + 3] = alpha * s3;
				}
				else
				{
					c[m] = beta * c[m] + alpha * s0;
					c[m + 1] = beta * c[m + 1] + alpha * s1;
					c[m + 2] = beta * c[m + 2] + alpha * s2;
					c[m + 3] = beta * c[m + 3] + alpha * s3;
				}
			}
			for ( ; m < M; m++ )
			{
				double const *a0 = A + m * lda;
				double s = 0.0;
				for ( int k = 0; k < K; k++ )
					s += a0[k] * b[k];
				c[m] = beta == 0.0 ? alpha * s : beta * c[m] + alpha * s;
			}
		}
	}

	// ------------------------------------------------------------- dispatch

	using GetrfK = int ( * )( double *, int, int * );
	using GetrsK = void ( * )( int, double const *, int, int const *, double *, int );
	using GemmK = void ( * )( bool, int, int, double, double const *, int, double const *, int, double, double *, int );

	template < std::size_t... I > constexpr std::array< GetrfK, sizeof...( I ) > getrfTable( std::index_sequence< I... > )
	{
		return { { &getrf< int( I ) + 1 >... } };
	}
	template < std::size_t... I > constexpr std::array< GetrsK, sizeof...( I ) > getrsTable( std::index_sequence< I... > )
	{
		return { { &getrs< int( I ) + 1 >... } };
	}
	template < std::size_t... I > constexpr std::array< GemmK, sizeof...( I ) > gemmTable( std::index_sequence< I... > )
	{
		return { { &gemm< int( I ) + 1 >... } };
	}
	constexpr auto getrfKernels = getrfTable( std::make_index_sequence< MaxSize >() );
	constexpr auto getrsKernels = getrsTable( std::make_index_sequence< MaxSize >() );
	constexpr auto gemmKernels = gemmTable( std::make_index_sequence< MaxSize >() );

	bool isN( char c ) { return c == 'N' || c == 'n'; }
	bool isT( char c ) { return c == 'T' || c == 't' || c == 'C' || c == 'c'; }
}

extern "C"
{
	__attribute__( ( visibility( "hidden" ) ) ) void dgetrf_( int const *m, int const *n, double *a, int const *lda, int *ipiv, int *info )
	{
		static GetrfFn const next = forward< GetrfFn >( "dgetrf_" );
		if ( enabled() && *m == *n && *n >= 1 && *n <= MaxSize && *lda >= *n )
		{
			*info = getrfKernels[*n - 1]( a, *lda, ipiv );
			return;
		}
		next( m, n, a, lda, ipiv, info );
	}

	__attribute__( ( visibility( "hidden" ) ) ) void dgetrs_( char const *trans, int const *n, int const *nrhs, double const *a, int const *lda, int const *ipiv,
	              double *b, int const *ldb, int *info )
	{
		static GetrsFn const next = forward< GetrsFn >( "dgetrs_" );
		if ( enabled() && isN( *trans ) && *n >= 1 && *n <= MaxSize && *nrhs >= 1 && *nrhs <= MaxSize
		     && *lda >= *n && *ldb >= *n )
		{
			getrsKernels[*n - 1]( *nrhs, a, *lda, ipiv, b, *ldb );
			*info = 0;
			return;
		}
		next( trans, n, nrhs, a, lda, ipiv, b, ldb, info );
	}

	__attribute__( ( visibility( "hidden" ) ) ) void dgemm_( char const *transa, char const *transb, int const *m, int const *n, int const *k,
	             double const *alpha, double const *a, int const *lda, double const *b, int const *ldb,
	             double const *beta, double *c, int const *ldc )
	{
		static GemmFn const next = forward< GemmFn >( "dgemm_" );
		bool const ta = isT( *transa );
		if ( enabled() && isN( *transb ) && ( ta || isN( *transa ) ) && *m >= 1 && *m <= MaxSize && *n >= 1
		     && *n <= MaxSize && *k >= 1 && *k <= MaxSize && *alpha != 0.0 && *ldc >= *m
		     && *lda >= ( ta ? *k : *m ) && *ldb >= *k )
		{
			gemmKernels[*m - 1]( ta, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc );
			return;
		}
		next( transa, transb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc );
	}
}
