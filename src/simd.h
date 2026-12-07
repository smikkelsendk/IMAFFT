/* Private: the vector fills (pairwise.c) and when they run.
 *
 * CMAFFT_SIMD_X86: gcc/clang on x86, where single functions are compiled
 * for AVX2 with __attribute__(( target( "avx2" ) )) while the rest of the
 * program keeps the default instruction set; they run if the CPU has
 * AVX2.  CMAFFT_SIMD_NEON: 64-bit ARM, where NEON is always present.
 * Elsewhere only the plain C fills exist.  cmafft_simd() says whether the
 * vector fills run; CMAFFT_NOSIMD in the environment turns them off (for
 * tests).  They give the same output as the plain ones, bit for bit. */
#ifndef CMAFFT_SIMD_H
#define CMAFFT_SIMD_H

#include <stdlib.h>

#if defined( __GNUC__ ) && ( defined( __x86_64__ ) || defined( __i386__ ) )
#define CMAFFT_SIMD_X86 1
#include <immintrin.h>
#elif defined( __aarch64__ ) && defined( __ARM_NEON )
#define CMAFFT_SIMD_NEON 1
#include <arm_neon.h>
#endif

#if defined( CMAFFT_SIMD_X86 ) || defined( CMAFFT_SIMD_NEON )
static inline int cmafft_simd( void )
{
	static int have = -1;
	int h = __atomic_load_n( &have, __ATOMIC_RELAXED );
	if( h < 0 )
	{
#ifdef CMAFFT_SIMD_X86
		__builtin_cpu_init();
		h = __builtin_cpu_supports( "avx2" ) != 0;
#else
		h = 1;
#endif
		h = h && !getenv( "CMAFFT_NOSIMD" );
		__atomic_store_n( &have, h, __ATOMIC_RELAXED );
	}
	return h;
}
#endif

#endif
