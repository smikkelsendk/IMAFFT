/* self_spscore: the sum-of-pairs kernels of spscore.c (masked, compact)
 * against the column loops they replace, on random gapped strings:
 * sp_pairscore, sp_pairscore_masked, sp_pairscore_compact and
 * intergroup_score's per-pair loop (copied here from spscore.c, as
 * upstream's mltaln9.c) must give the same integers.
 * Exit status 0 when every case matches. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scoring.h"
#include "spscore.h"

static unsigned long long rng = 88172645463325252ULL;
static unsigned rnd( unsigned n )
{
	rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
	return (unsigned)( rng % n );
}

/* intergroup_score's pair loop (integer tables) */
static long long intergroup_pair( const int (*dis)[128], const char *mseq1, const char *mseq2, int len, long long pen )
{
	int k, len2 = len - 2;
	unsigned char ms1, ms2;
	long long tmpscore = 0;
	for( k=0; k<len; k++ )
	{
		ms1 = (unsigned char)mseq1[k];
		ms2 = (unsigned char)mseq2[k];
		if( ms1 == '-' && ms2 == '-' ) continue;
		tmpscore += dis[ms1][ms2];
		if( ms1 == '-' )
		{
			tmpscore += pen;
			tmpscore += dis[ms1][ms2];
			while( ( ms1 = (unsigned char)mseq1[++k] ) == '-' )
				tmpscore += dis[ms1][ms2];
			k--;
			if( k > len2 ) break;
			continue;
		}
		if( ms2 == '-' )
		{
			tmpscore += pen;
			tmpscore += dis[ms1][ms2];
			while( ( ms2 = (unsigned char)mseq2[++k] ) == '-' )
				tmpscore += dis[ms1][ms2];
			k--;
			if( k > len2 ) break;
			continue;
		}
	}
	return tmpscore;
}

/* a random gapped string: gap density and run lengths vary per string */
static void randseq( char *s, int len, const char *alpha, int na )
{
	int k = 0, dens = (int)rnd( 101 ), maxrun = 1 + (int)rnd( 80 );
	while( k < len )
	{
		if( (int)rnd( 100 ) < dens )
		{
			int r = 1 + (int)rnd( maxrun );
			while( r-- && k < len ) s[k++] = '-';
		}
		else
			s[k++] = alpha[rnd( na )];
	}
	s[len] = 0;
}

int main( void )
{
	static const char *types = "pd", *alphas[] = { "ARNDCQEGHILKMFPSTWYVBZX", "acgtnrykm" };
	int t, iter, bad = 0, cases = 0;
	for( t=0; t<2; t++ )
	{
		scoring_opts o;
		scoring sc;
		char *one[1] = { (char *)( t ? "acgt" : "ARND" ) };
		scoring_opts_default( &o );
		o.seqtype = types[t];
		if( scoring_init( &sc, &o, 1, one ) ) { printf( "scoring_init failed\n" ); return 1; }
		for( iter=0; iter<200000; iter++ )
		{
			int len = (int)rnd( iter < 1000 ? 8 : 400 ), nw = sp_mask_words( len ), pen;
			char a[512], b[512];
			uint64_t ma[8], mb[8];
			long long want, got;
			randseq( a, len, alphas[t], (int)strlen( alphas[t] ) );
			randseq( b, len, alphas[t], (int)strlen( alphas[t] ) );
			if( iter % 7 == 0 ) memcpy( b, a, (size_t)len + 1 );
			sp_mask_build( ma, a, len );
			sp_mask_build( mb, b, len );
			pen = iter & 1 ? sc.penalty : 0;

			want = (long long)sp_pairscore( &sc, a, b, pen );
			got = (long long)sp_pairscore_masked( &sc, a, b, ma, mb, nw, pen );
			cases++;
			if( want != got )
			{
				if( bad++ < 5 ) printf( "pairscore %c len %d: %lld != %lld\n%s\n%s\n", types[t], len, want, got, a, b );
			}
			if( iter % 4 == 0 )
			{
				char *rows[2] = { a, b };
				sp_compact *c = sp_compact_new( 2, rows );
				got = (long long)sp_pairscore_compact( &sc, c, 0, 1, pen );
				sp_compact_free( c );
				cases++;
				if( want != got )
				{
					if( bad++ < 5 ) printf( "compact %c len %d: %lld != %lld\n%s\n%s\n", types[t], len, want, got, a, b );
				}
			}
			want = intergroup_pair( (const int (*)[128])sc.amino_dis_cw_int, a, b, len, sc.penalty );
			got = sp_pair_masked( (const int (*)[128])sc.amino_dis_cw_int, a, b, ma, mb, nw, sc.penalty );
			cases++;
			if( want != got )
			{
				if( bad++ < 5 ) printf( "intergroup %c len %d: %lld != %lld\n%s\n%s\n", types[t], len, want, got, a, b );
			}
		}
	}
	printf( "self_spscore: %d cases, %d mismatches\n", cases, bad );
	return bad != 0;
}
