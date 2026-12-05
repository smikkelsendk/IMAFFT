/* spscore: sum-of-pairs scores of aligned sequences.
 *
 * Ports of naivepairscore11 / naivepairscorefast and intergroup_score from
 * MAFFT's mltaln9.c.  The order of floating point additions is upstream's.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef __SSE2__
#include <emmintrin.h>
#endif

#include "spscore.h"

/* All scores here are integers, so the sums are exact and are kept in
 * integers (any order gives the same, exactly representable, double). */
double sp_pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal )
{
	const unsigned char *a = (const unsigned char *)seq1, *b = (const unsigned char *)seq2;
	long long v = 0, opens = 0;
	int lasta = 0, lastb = 0, k = 0, len = (int)strlen( seq1 );

	/* naivepairscore11 on the strings without their common gap columns
	 * (commongappickpair): residue pairs score amino_dis, and a gap run
	 * (penal) opens at a column where one string has a gap and did not
	 * have one in the previous column that is not gap-gap (lasta, lastb).
	 * Gap-gap columns change nothing, so they are skipped 16 at a time.
	 * The same as upstream's run-skipping loop (checked on random gapped
	 * pairs); all integers, so the order of the sums does not matter. */
#define SP_COLUMN( kk ) do { \
		int ga_ = a[kk] == '-', gb_ = b[kk] == '-'; \
		v += sc->amino_dis[a[kk]][b[kk]] & -!( ga_ | gb_ ); \
		opens += ( ga_ & !lasta ) | ( gb_ & !lastb ); \
		lasta = ga_; lastb = gb_; \
	} while( 0 )
#ifdef __SSE2__
	{
		const __m128i gap = _mm_set1_epi8( '-' );
		for( ; k+16<=len; k+=16 )
		{
			__m128i va = _mm_loadu_si128( (const __m128i *)( a+k ) ), vb = _mm_loadu_si128( (const __m128i *)( b+k ) );
			unsigned live = ~(unsigned)_mm_movemask_epi8( _mm_and_si128( _mm_cmpeq_epi8( va, gap ), _mm_cmpeq_epi8( vb, gap ) ) ) & 0xffffu;
			while( live )
			{
				int kk = k + __builtin_ctz( live );
				live &= live - 1;
				SP_COLUMN( kk );
			}
		}
	}
#endif
	for( ; k<len; k++ )
		if( !( a[k] == '-' && b[k] == '-' ) ) SP_COLUMN( k );
#undef SP_COLUMN
	return (double)( v + opens * penal );
}

/* ---- residue masks ------------------------------------------------------
 *
 * The same score from one bit per column (1: residue).  Per 64 columns,
 * with ra, rb the residue bits of the two strings and D = ~(ra | rb) the
 * gap-gap columns:
 *   - residue pairs: the bits of ra & rb, one table lookup each;
 *   - gap runs of a: a live column with a gap in a (rb & ~ra) opens a run
 *     when the previous live column has a residue in a.  "Previous live
 *     column in ra" is ra spread forward over the gap-gap columns after it
 *     (F: adding a run's lowest bit to D clears exactly that run), so the
 *     openings are popcount( (rb & ~ra) & ((ra | F) << 1) ).  Before the
 *     first column a counts as a residue (lasta = 0).
 * Gap runs of b likewise.  All integers: the result equals the loops'. */

int sp_mask_words( int len )
{
	return ( len + 63 ) >> 6;
}

void sp_mask_build( uint64_t *m, const char *seq, int len )
{
	const unsigned char *s = (const unsigned char *)seq;
	int w, nw = sp_mask_words( len ), k = 0;
	for( w=0; w<nw; w++ ) m[w] = 0;
#ifdef __SSE2__
	{
		const __m128i gap = _mm_set1_epi8( '-' );
		for( ; k+16<=len; k+=16 )
		{
			unsigned res = ~(unsigned)_mm_movemask_epi8( _mm_cmpeq_epi8( _mm_loadu_si128( (const __m128i *)( s+k ) ), gap ) ) & 0xffffu;
			m[k>>6] |= (uint64_t)res << ( k & 63 );
		}
	}
#endif
	for( ; k<len; k++ )
		if( s[k] != '-' ) m[k>>6] |= (uint64_t)1 << ( k & 63 );
}

uint64_t *sp_masks_new( int n, char **seq, int len )
{
	int i, nw = sp_mask_words( len );
	uint64_t *m = malloc( (size_t)( n ? n : 1 ) * ( nw ? nw : 1 ) * sizeof( uint64_t ) );
	if( !m ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ ) sp_mask_build( m + (size_t)i * nw, seq[i], len );
	return m;
}

uint64_t *sp_masks_aligned( int n, char **seq, int *nw )
{
	int i, len = n ? (int)strlen( seq[0] ) : 0;
	for( i=1; i<n; i++ )
		if( (int)strlen( seq[i] ) != len ) return NULL;
	*nw = sp_mask_words( len );
	return sp_masks_new( n, seq, len );
}

static inline __attribute__((always_inline)) long long pair_masked_body( const int (*dis)[128], const char *seq1, const char *seq2,
                                                                         const uint64_t *ma, const uint64_t *mb, int nw, long long penal )
{
	const unsigned char *a = (const unsigned char *)seq1, *b = (const unsigned char *)seq2;
	long long v = 0, opens = 0;
	uint64_t ta = 1, tb = 1;   /* the column before: residue (a, b), or gap-gap after one */
	int w;
	for( w=0; w<nw; w++ )
	{
		uint64_t ra = ma[w], rb = mb[w], d = ~( ra | rb ), both = ra & rb, pa, pb, s;
		s = ( ( ra << 1 ) | ta ) & d;
		pa = ra | ( d & ~( d + s ) );
		s = ( ( rb << 1 ) | tb ) & d;
		pb = rb | ( d & ~( d + s ) );
		opens += __builtin_popcountll( rb & ~ra & ( ( pa << 1 ) | ta ) )
		       + __builtin_popcountll( ra & ~rb & ( ( pb << 1 ) | tb ) );
		ta = pa >> 63;
		tb = pb >> 63;
		while( both )
		{
			int k = ( w << 6 ) + __builtin_ctzll( both );
			both &= both - 1;
			v += dis[a[k]][b[k]];
		}
	}
	return v + opens * penal;
}

static long long pair_masked_generic( const int (*dis)[128], const char *a, const char *b, const uint64_t *ma, const uint64_t *mb, int nw, long long penal )
{
	return pair_masked_body( dis, a, b, ma, mb, nw, penal );
}

#if defined( __GNUC__ ) && ( defined( __x86_64__ ) || defined( __i386__ ) )
__attribute__((target("popcnt")))
static long long pair_masked_popcnt( const int (*dis)[128], const char *a, const char *b, const uint64_t *ma, const uint64_t *mb, int nw, long long penal )
{
	return pair_masked_body( dis, a, b, ma, mb, nw, penal );
}
#define HAVE_POPCNT_VARIANT 1
#endif

long long sp_pair_masked( const int (*dis)[128], const char *a, const char *b, const uint64_t *ma, const uint64_t *mb, int nw, long long penal )
{
#ifdef HAVE_POPCNT_VARIANT
	if( __builtin_cpu_supports( "popcnt" ) ) return pair_masked_popcnt( dis, a, b, ma, mb, nw, penal );
#endif
	return pair_masked_generic( dis, a, b, ma, mb, nw, penal );
}

/* ---- compact rows ---------------------------------------------------------
 *
 * For all pairs of a large alignment: per row its residue mask, its
 * residues only, and the number of residues before each 64-column word.
 * A residue pair at column k is then res[pre[w] + popcount( bits below k )]
 * on each side: about a fifth of the memory the gapped rows take (HomFam
 * aat: 1 KB against 5 KB a row), which is what limits the threads. */
struct sp_compact {
	int n, nw;
	uint64_t *mask;
	uint32_t *pre;
	unsigned char *res;
	size_t *resoff;
};

sp_compact *sp_compact_new( int n, char **seq )
{
	int i, w, k, len = n ? (int)strlen( seq[0] ) : 0;
	sp_compact *c;
	size_t total = 0;
	for( i=1; i<n; i++ )
		if( (int)strlen( seq[i] ) != len ) return NULL;
	c = calloc( 1, sizeof *c );
	if( !c ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	c->n = n;
	c->nw = sp_mask_words( len );
	c->mask = sp_masks_new( n, seq, len );
	c->pre = malloc( (size_t)( n ? n : 1 ) * ( c->nw ? c->nw : 1 ) * sizeof( uint32_t ) );
	c->resoff = malloc( ( (size_t)n + 1 ) * sizeof( size_t ) );
	if( !c->pre || !c->resoff ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
	{
		c->resoff[i] = total;
		for( w=0; w<c->nw; w++ ) total += (size_t)__builtin_popcountll( c->mask[(size_t)i*c->nw+w] );
	}
	c->resoff[n] = total;
	c->res = malloc( total ? total : 1 );
	if( !c->res ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
	{
		unsigned char *r = c->res + c->resoff[i];
		uint32_t cnt = 0;
		for( w=0; w<c->nw; w++ )
		{
			c->pre[(size_t)i*c->nw+w] = cnt;
			for( k=w*64; k<w*64+64 && k<len; k++ )
				if( seq[i][k] != '-' ) r[cnt++] = (unsigned char)seq[i][k];
		}
	}
	return c;
}

void sp_compact_free( sp_compact *c )
{
	if( !c ) return;
	free( c->mask );
	free( c->pre );
	free( c->res );
	free( c->resoff );
	free( c );
}

static inline __attribute__((always_inline)) long long pair_compact_body( const int (*dis)[128], const sp_compact *c, int i, int j, long long penal )
{
	const uint64_t *ma = c->mask + (size_t)i * c->nw, *mb = c->mask + (size_t)j * c->nw;
	const uint32_t *prea = c->pre + (size_t)i * c->nw, *preb = c->pre + (size_t)j * c->nw;
	const unsigned char *resa = c->res + c->resoff[i], *resb = c->res + c->resoff[j];
	long long v = 0, opens = 0;
	uint64_t ta = 1, tb = 1;
	int w, nw = c->nw;
	for( w=0; w<nw; w++ )
	{
		uint64_t ra = ma[w], rb = mb[w], d = ~( ra | rb ), both = ra & rb, pa, pb, s;
		s = ( ( ra << 1 ) | ta ) & d;
		pa = ra | ( d & ~( d + s ) );
		s = ( ( rb << 1 ) | tb ) & d;
		pb = rb | ( d & ~( d + s ) );
		opens += __builtin_popcountll( rb & ~ra & ( ( pa << 1 ) | ta ) )
		       + __builtin_popcountll( ra & ~rb & ( ( pb << 1 ) | tb ) );
		ta = pa >> 63;
		tb = pb >> 63;
		if( both )
		{
			const unsigned char *as = resa + prea[w], *bs = resb + preb[w];
			while( both )
			{
				uint64_t below = ( both & -both ) - 1;
				both &= both - 1;
				v += dis[as[__builtin_popcountll( ra & below )]][bs[__builtin_popcountll( rb & below )]];
			}
		}
	}
	return v + opens * penal;
}

static long long pair_compact_generic( const int (*dis)[128], const sp_compact *c, int i, int j, long long penal )
{
	return pair_compact_body( dis, c, i, j, penal );
}

#ifdef HAVE_POPCNT_VARIANT
__attribute__((target("popcnt")))
static long long pair_compact_popcnt( const int (*dis)[128], const sp_compact *c, int i, int j, long long penal )
{
	return pair_compact_body( dis, c, i, j, penal );
}
#endif

double sp_pairscore_compact( const scoring *sc, const sp_compact *c, int i, int j, int penal )
{
	const int (*dis)[128] = (const int (*)[128])sc->amino_dis;
#ifdef HAVE_POPCNT_VARIANT
	if( __builtin_cpu_supports( "popcnt" ) ) return (double)pair_compact_popcnt( dis, c, i, j, penal );
#endif
	return (double)pair_compact_generic( dis, c, i, j, penal );
}

double sp_pairscore_masked( const scoring *sc, const char *seq1, const char *seq2, const uint64_t *m1, const uint64_t *m2, int nw, int penal )
{
	return (double)sp_pair_masked( (const int (*)[128])sc->amino_dis, seq1, seq2, m1, m2, nw, penal );
}

/* one pair of intergroup_score; T is the type of the sum */
#define INTERGROUP_PAIR( T, dis, pen ) do { \
	T tmpscore = 0; \
	for( k=0; k<len; k++ ) \
	{ \
		ms1 = (unsigned char)mseq1[k]; \
		ms2 = (unsigned char)mseq2[k]; \
		if( ms1 == '-' && ms2 == '-' ) continue; \
		tmpscore += dis[ms1][ms2]; \
		if( ms1 == '-' ) \
		{ \
			tmpscore += pen; \
			tmpscore += dis[ms1][ms2];   /* sic: counted twice */ \
			while( ( ms1 = (unsigned char)mseq1[++k] ) == '-' ) \
				tmpscore += dis[ms1][ms2]; \
			k--; \
			if( k > len2 ) break; \
			continue; \
		} \
		if( ms2 == '-' ) \
		{ \
			tmpscore += pen; \
			tmpscore += dis[ms1][ms2]; \
			while( ( ms2 = (unsigned char)mseq2[++k] ) == '-' ) \
				tmpscore += dis[ms1][ms2]; \
			k--; \
			if( k > len2 ) break; \
			continue; \
		} \
	} \
	value += (double)tmpscore * efficient; \
} while( 0 )

double sp_intergroup_score( const scoring *sc, char **seq1, char **seq2, const double *eff1, const double *eff2,
                            int clus1, int clus2, int len )
{
	int i, j, k, len2 = len - 2;
	unsigned char ms1, ms2;
	double efficient, value = 0.0;

	/* With integer scores and a zero gap row and column, a pair's sum is
	 * sp_pairscore's on these tables (the quirky gap-row additions add 0;
	 * a gap run, as there, is a run of one string's gaps among the columns
	 * that are not gap-gap), so the masked kernel gives the same integer. */
	if( sc->dis_integral )
	{
		int gapzero = 1;
		for( k=0; k<128 && gapzero; k++ )
			if( sc->amino_dis_cw_int['-'][k] || sc->amino_dis_cw_int[k]['-'] ) gapzero = 0;
		if( gapzero )
		{
			int nw = sp_mask_words( len );
			uint64_t *m1 = sp_masks_new( clus1, seq1, len ), *m2 = sp_masks_new( clus2, seq2, len );
			for( i=0; i<clus1; i++ )
				for( j=0; j<clus2; j++ )
				{
					long long tmpscore = sp_pair_masked( (const int (*)[128])sc->amino_dis_cw_int, seq1[i], seq2[j],
					                                     m1 + (size_t)i * nw, m2 + (size_t)j * nw, nw, sc->penalty );
					efficient = eff1[i] * eff2[j];
					value += (double)tmpscore * efficient;
				}
			free( m1 );
			free( m2 );
			return value;
		}
	}

	for( i=0; i<clus1; i++ )
	{
		for( j=0; j<clus2; j++ )
		{
			const char *mseq1 = seq1[i], *mseq2 = seq2[j];
			efficient = eff1[i] * eff2[j];
			if( sc->dis_integral )
				INTERGROUP_PAIR( long long, sc->amino_dis_cw_int, (long long)sc->penalty );
			else
				INTERGROUP_PAIR( double, sc->amino_dis_consweight_multi, (double)sc->penalty );
		}
	}
	return value;
}
