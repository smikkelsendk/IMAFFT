/* Private: run-time choice of the AVX2 fills (pairwise.c, dpalign.c).
 *
 * CMAFFT_SIMD_X86 is defined where gcc/clang can compile single functions
 * for AVX2 with __attribute__(( target( "avx2" ) )) while the rest of the
 * program keeps the default instruction set; cmafft_have_avx2() then says
 * whether this CPU runs them.  Elsewhere only the plain C fills exist.
 * CMAFFT_NOAVX2 in the environment turns the AVX2 fills off (for tests).
 * The AVX2 fills give the same output as the plain ones, bit for bit. */
#ifndef CMAFFT_SIMD_H
#define CMAFFT_SIMD_H

#if defined( __GNUC__ ) && ( defined( __x86_64__ ) || defined( __i386__ ) )
#define CMAFFT_SIMD_X86 1
#include <immintrin.h>
#include <stdlib.h>

static inline int cmafft_have_avx2( void )
{
	static int have = -1;
	int h = __atomic_load_n( &have, __ATOMIC_RELAXED );
	if( h < 0 )
	{
		__builtin_cpu_init();
		h = __builtin_cpu_supports( "avx2" ) && !getenv( "CMAFFT_NOAVX2" );
		__atomic_store_n( &have, h, __ATOMIC_RELAXED );
	}
	return h;
}
#endif

#endif
