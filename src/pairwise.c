/* pairwise: all-pairs alignment (MAFFT's pairlocalalign / pairalign).
 *
 * Ports of L__align11, L__align11_noalign (Lalign11.c), genL__align11
 * (genalign11.c), G__align11_noalign (Galign11.c) and the all-pairs loop
 * of pairlocalalign.c.  G__align11 itself is dp_align11 (dpalign.c).
 * Only the paths cmafft uses are ported: no shift penalty (trywarp), no
 * specificity offsets (-u 0), no added sequences, no target lists.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>

#include "pairwise.h"
#include "parallel.h"
#include "dpalign.h"
#include "spscore.h"

#define MAXRESULTLEN 5000000   /* upstream's N */

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void pairwise_opts_default( pairwise_opts *o )
{
	o->alg = PAIRWISE_LOCAL;
	o->naivescore = 0;
	o->store_localhom = 1;
	o->outgap = 1;
	o->nthreads = 0;
	o->specificity = 0.0;
}

/* ---- scratch memory ------------------------------------------------------ */

typedef struct pw_ws {
	int orlgth1, orlgth2;
	double *w1, *w2, *initverticalw, *lastverticalw, *m, *largeM;
	int *mp, *Mp;
	char *mseq1, *mseq2;
	int **ijpi, **ijpj, nijp1, nijp2;
	double (*amino_dyn)[256];
	int (*amino_int)[256];   /* amino_dyn as integers, if every entry is one */
	int maxabs;              /* largest |entry| of amino_int */
	struct lfill *lf;        /* vector fill buffers, NULL until used */
} pw_ws;

struct lfill;
static void lfill_free( struct lfill *f );

static void pw_free_rows( int **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

static void pw_ws_free( pw_ws *w )
{
	free( w->w1 ); free( w->w2 ); free( w->initverticalw ); free( w->lastverticalw );
	free( w->m ); free( w->largeM ); free( w->mp ); free( w->Mp );
	free( w->mseq1 ); free( w->mseq2 );
	pw_free_rows( w->ijpi, w->nijp1 );
	pw_free_rows( w->ijpj, w->nijp1 );
	free( w->amino_dyn );
	free( w->amino_int );
	if( w->lf ) { lfill_free( w->lf ); free( w->lf ); }
	memset( w, 0, sizeof *w );
}

static void pw_grow( pw_ws *w, int lgth1, int lgth2, int needjp )
{
	int i, ll1, ll2;
	if( lgth1 > w->orlgth1 || lgth2 > w->orlgth2 )
	{
		ll1 = ( (int)( 1.3*lgth1 ) > w->orlgth1 ? (int)( 1.3*lgth1 ) : w->orlgth1 ) + 100;
		ll2 = ( (int)( 1.3*lgth2 ) > w->orlgth2 ? (int)( 1.3*lgth2 ) : w->orlgth2 ) + 100;
		free( w->w1 ); free( w->w2 ); free( w->initverticalw ); free( w->lastverticalw );
		free( w->m ); free( w->largeM ); free( w->mp ); free( w->Mp );
		free( w->mseq1 ); free( w->mseq2 );
		w->w1 = xcalloc( ll2+2, sizeof( double ) );
		w->w2 = xcalloc( ll2+2, sizeof( double ) );
		w->initverticalw = xcalloc( ll1+2, sizeof( double ) );
		w->lastverticalw = xcalloc( ll1+2, sizeof( double ) );
		w->m = xcalloc( ll2+2, sizeof( double ) );
		w->largeM = xcalloc( ll2+2, sizeof( double ) );
		w->mp = xcalloc( ll2+2, sizeof( int ) );
		w->Mp = xcalloc( ll2+2, sizeof( int ) );
		w->mseq1 = xcalloc( ll1+ll2+1, 1 );
		w->mseq2 = xcalloc( ll1+ll2+1, 1 );
		w->orlgth1 = ll1 - 100;
		w->orlgth2 = ll2 - 100;
	}
	if( needjp && ( w->orlgth1 + 10 > w->nijp1 || w->orlgth2 + 10 > w->nijp2 ) )
	{
		int a = w->orlgth1 + 10 > w->nijp1 ? w->orlgth1 + 10 : w->nijp1;
		int b = w->orlgth2 + 10 > w->nijp2 ? w->orlgth2 + 10 : w->nijp2;
		pw_free_rows( w->ijpi, w->nijp1 );
		pw_free_rows( w->ijpj, w->nijp1 );
		w->ijpi = xcalloc( a, sizeof( int * ) );
		w->ijpj = xcalloc( a, sizeof( int * ) );
		for( i=0; i<a; i++ )
		{
			w->ijpi[i] = xcalloc( b, sizeof( int ) );
			w->ijpj[i] = xcalloc( b, sizeof( int ) );
		}
		w->nijp1 = a;
		w->nijp2 = b;
	}
}

/* letter-indexed copy of the substitution matrix */
static void pw_set_matrix( pw_ws *w, const scoring *sc, double (*dyn)[26] )
{
	int i, j;
	if( !w->amino_dyn ) w->amino_dyn = xcalloc( 256, sizeof *w->amino_dyn );
	for( i=0; i<sc->nalphabets; i++ ) for( j=0; j<sc->nalphabets; j++ )
		w->amino_dyn[sc->amino[i]][sc->amino[j]] = dyn[i][j];
	scoring_alias_matrix( sc, w->amino_dyn );

	/* integer copy: only if every entry is a whole number of moderate size
	 * and none is -0.0, so that integer sums equal the double ones */
	free( w->amino_int );
	w->amino_int = NULL;
	w->amino_int = xcalloc( 256, sizeof *w->amino_int );
	w->maxabs = 0;
	for( i=0; i<256; i++ ) for( j=0; j<256; j++ )
	{
		double v = w->amino_dyn[i][j];
		if( !( v >= -1e6 && v <= 1e6 ) || v != (double)(int)v || ( v == 0.0 && signbit( v ) ) )
		{
			free( w->amino_int );
			w->amino_int = NULL;
			return;
		}
		w->amino_int[i][j] = (int)v;
		if( abs( (int)v ) > w->maxabs ) w->maxabs = abs( (int)v );
	}
}

static void match_calc_mtx( double (*mtx)[256], double *match, const char *s1, const char *seq2, int i1, int lgth2 )
{
	const double *row = mtx[(unsigned char)s1[i1]];
	while( lgth2-- ) *match++ = row[(unsigned char)*seq2++];
}

/* ---- local alignment (L__align11) --------------------------------------- */

/* the traceback entry of cell (i, j): 0 diagonal, < 0 horizontal gap
 * from column j+entry, > 0 vertical gap from row i-entry, localstop */
typedef struct {
	int **ijp;                /* the full table (double and scalar fills) */
	const struct lfill *lf;   /* or the move kinds of the vector fill */
	int localstop;
} lt_src;

static int lt_get( const lt_src *src, int i, int j );

static void ltracking( const char *seq1, const char *seq2, char **r1, char **r2, char *mseq1, char *mseq2,
                       const lt_src *src, int *off1pt, int *off2pt, int endi, int endj )
{
	int l, iin, jin, k, limk, ifi = 0, jfi = 0, e, localstop = src->localstop;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	char *p1, *p2;

	p1 = mseq1 + lgth1+lgth2; *p1 = 0;
	p2 = mseq2 + lgth1+lgth2; *p2 = 0;
	iin = endi; jin = endj;
	limk = lgth1+lgth2;
	for( k=0; k<=limk; k++ )
	{
		e = lt_get( src, iin, jin );
		if( e < 0 )
		{
			ifi = iin-1; jfi = jin+e;
		}
		else if( e > 0 )
		{
			ifi = iin-e; jfi = jin-1;
		}
		else
		{
			ifi = iin-1; jfi = jin-1;
		}
		l = iin - ifi;
		while( --l > 0 )
		{
			*--p1 = seq1[ifi+l];
			*--p2 = '-';
			k++;
		}
		l = jin - jfi;
		while( --l > 0 )
		{
			*--p1 = '-';
			*--p2 = seq2[jfi+l];
			k++;
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--p1 = seq1[ifi];
		*--p2 = seq2[jfi];
		if( lt_get( src, ifi, jfi ) == localstop ) break;
		k++;
		iin = ifi; jin = jfi;
	}
	*off1pt = ( ifi == -1 ) ? 0 : ifi;
	*off2pt = ( jfi == -1 ) ? 0 : jfi;
	*r1 = p1;
	*r2 = p2;
}

/* local_align in integers: with whole-number scores the double recurrence
 * computes exact integers (no rounding, no -0.0), so int arithmetic makes
 * the same comparisons, ties and traceback.  Returns 0 if not applicable. */
static int local_int_params( const pw_ws *w, const scoring *sc, double scoreoffset, int lgth1, int lgth2, int *thr );

static int local_align_int( pw_ws *w, const scoring *sc, double scoreoffset, const char *seq1, const char *seq2,
                            int *endi, int *endj, double *maxwmpt )
{
	int i, j, lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 ), localstop;
	int thr, pen = sc->penalty, pen_ex = sc->penalty_ex, maxwm = 0, endali = 0, endalj = 0, first = 1;
	int *cur, *prev, *init, *m, *mp, **ijp;

	if( !local_int_params( w, sc, scoreoffset, lgth1, lgth2, &thr ) ) return 0;

	ijp = w->ijpi;
	cur = (int *)w->w1; prev = (int *)w->w2;
	init = (int *)w->initverticalw;
	m = (int *)w->m; mp = w->mp;
	localstop = lgth1+lgth2+1;

	{
		const int *row = w->amino_int[(unsigned char)seq2[0]];
		for( i=0; i<lgth1; i++ ) init[i] = row[(unsigned char)seq1[i]];
		row = w->amino_int[(unsigned char)seq1[0]];
		for( j=0; j<lgth2; j++ ) cur[j] = row[(unsigned char)seq2[j]];
	}
	for( j=1; j<lgth2+1; j++ ) { m[j] = cur[j-1]; mp[j] = 0; }

	for( i=1; i<lgth1+1; i++ )
	{
		int *tmp = prev, mi, mpi, *ijppt = ijp[i];
		const int *row = w->amino_int[(unsigned char)seq1[i]];
		prev = cur; cur = tmp;
		prev[0] = init[i-1];
		for( j=0; j<lgth2; j++ ) cur[j] = row[(unsigned char)seq2[j]];   /* seq1[lgth1] is NUL: row 0 */
		cur[0] = init[i];
		mi = prev[0]; mpi = 0;
		for( j=1; j<lgth2+1; j++ )
		{
			int pv = prev[j-1], wm = pv, ij = 0, g;
			g = mi + pen;
			if( g > wm ) { wm = g; ij = -( j - mpi ); }
			if( pv > mi ) { mi = pv; mpi = j-1; }
			mi += pen_ex;
			g = m[j] + pen;
			if( g > wm ) { wm = g; ij = i - mp[j]; }
			if( pv > m[j] ) { m[j] = pv; mp[j] = i-1; }
			m[j] += pen_ex;
			if( first || maxwm < wm ) { maxwm = wm; endali = i; endalj = j; first = 0; }
			if( wm < thr ) { ij = localstop; wm = thr; }
			cur[j] += wm;
			ijppt[j] = ij;
		}
	}
	*endi = endali; *endj = endalj;
	*maxwmpt = (double)maxwm;
	return 1;
}


/* ---- local alignment, vector fill ------------------------------------------
 *
 * In L__align11 every predecessor of cell (i, j) comes from row i-1: the
 * diagonal prev[j-1], the vertical state m[j] (a running maximum down the
 * column of prev[j-1]) and the horizontal state mi (a running maximum along
 * row i-1).  So a whole row can be computed at once: the vertical state per
 * column, the horizontal one as a prefix maximum (shift steps within a
 * block of 8 cells with AVX2 or 4 with NEON, and one carry between
 * blocks).  The fill keeps every row's values (W) and the kind of move
 * of each cell (K); the traceback recomputes the start of each gap on its
 * path by replaying upstream's update rule over the stored values, so
 * ties pick the same origin.
 * Integer scores only (local_int_params); the idea is from the AVX2 and
 * NEON fills of Josh Walker and Alan Rockefeller's MAFFT fork
 * (core/l11_avx2.h, core/Lalign11.c).
 */

enum { LK_DIAG = 0, LK_H = 1, LK_V = 2, LK_STOP = 3 };

typedef struct lfill {
	int *W;                 /* (lgth1+1) rows of stride ints: the w row of each i */
	unsigned char *K;       /* (lgth1+1) rows of stride kinds */
	int stride, lgth1, lgth2, pen_ex, w0raw;   /* w0raw: row 0's w[0] before upstream overwrote it */
	size_t capW, capK;
	int *prof, *mv, *wrow;  /* per pair: score rows, vertical states, one row's wm */
	size_t capP, capR;
	char *tb;               /* gfill_traceback's two strings */
	size_t capT;
} lfill;

static int lt_get( const lt_src *src, int i, int j )
{
	const lfill *f = src->lf;
	if( i == 0 || j == 0 ) return src->localstop;
	if( !f ) return src->ijp[i][j];
	switch( f->K[(size_t)i*f->stride+j] )
	{
		case LK_DIAG: return 0;
		case LK_STOP: return src->localstop;
		case LK_H:
		{
			/* mi as upstream had it at cell j of row i */
			const int *pw = f->W + (size_t)(i-1)*f->stride;
			int jj, mi = pw[0], mpi = 0;
			for( jj=1; jj<j; jj++ )
			{
				if( pw[jj-1] > mi ) { mi = pw[jj-1]; mpi = jj-1; }
				mi += f->pen_ex;
			}
			return -( j - mpi );
		}
		default:
		{
			/* m[j] and mp[j] as upstream had them at row i */
			int r, m = j == 1 ? f->w0raw : f->W[j-1], mp = 0;
			for( r=1; r<i; r++ )
			{
				int pv = f->W[(size_t)(r-1)*f->stride+j-1];
				if( pv > m ) { m = pv; mp = r-1; }
				m += f->pen_ex;
			}
			return i - mp;
		}
	}
}

/* the integer parameters of local_align, if they apply: whole-number
 * matrix, threshold and penalties, and every cell (a sum of at most
 * lgth1+lgth2+2 bounded terms) inside +-2^29, which also keeps them above
 * upstream's initial maximum of -999999999.9 */
static int local_int_params( const pw_ws *w, const scoring *sc, double scoreoffset, int lgth1, int lgth2, int *thr )
{
	double dthr = -sc->offset + scoreoffset * 600;
	long long bound;
	if( !w->amino_int ) return 0;
	if( !( dthr >= -1e6 && dthr <= 1e6 ) || dthr != (double)(int)dthr ) return 0;
	*thr = (int)dthr;
	bound = (long long)( lgth1 + lgth2 + 2 ) * ( w->maxabs + abs( sc->penalty ) + abs( sc->penalty_ex ) + abs( *thr ) );
	return bound < ( 1LL << 29 );
}

#include "simd.h"
#if defined( CMAFFT_SIMD_X86 ) || defined( CMAFFT_SIMD_NEON )
#define LFILL_SIMD 1

static void *grow_buf( void *p, size_t *cap, size_t need )
{
	if( need <= *cap ) return p;
	free( p );
	*cap = need + need / 4;
	return xcalloc( *cap, 1 );
}

/* CMAFFT_LFILL_CHECK (tests): run the plain fill too and stop at the
 * first difference from the vector one */
static int lfill_check( void )
{
	static int on = -1;
	int v = __atomic_load_n( &on, __ATOMIC_RELAXED );
	if( v < 0 )
	{
		v = getenv( "CMAFFT_LFILL_CHECK" ) != NULL;
		__atomic_store_n( &on, v, __ATOMIC_RELAXED );
	}
	return v;
}

#define LF_NEG ( -( 1 << 29 ) )

/* The vector fill of local_align, nl cells at a time.  Rows of f->W and
 * f->K have stride cells, column 0 and then blocks of nl cells from
 * column 1; the cells after lgth2 are padding.  lfill_prep sets up the
 * buffers, a score row per letter of seq1 (*slot: its row in f->prof)
 * and row 0; the vector code fills rows 1..lgth1. */
static void lfill_prep( const pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2,
                        int nl, short slot[256] )
{
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	int stride = ( lgth2 + 1 + nl - 1 ) / nl * nl + nl;
	int i, j, nslot = 0, *W, *mv;

	f->stride = stride; f->lgth1 = lgth1; f->lgth2 = lgth2; f->pen_ex = sc->penalty_ex;
	f->W = grow_buf( f->W, &f->capW, (size_t)( lgth1 + 1 ) * stride * sizeof( int ) );
	f->K = grow_buf( f->K, &f->capK, (size_t)( lgth1 + 1 ) * stride );
	W = f->W;

	/* score rows for the letters of seq1 (and its terminating NUL, which
	 * upstream's last match_calc reads) */
	memset( slot, -1, 256 * sizeof( short ) );
	for( i=0; i<=lgth1; i++ )
		if( slot[(unsigned char)seq1[i]] < 0 ) slot[(unsigned char)seq1[i]] = (short)nslot++;
	f->prof = grow_buf( f->prof, &f->capP, (size_t)nslot * stride * sizeof( int ) );
	f->mv = grow_buf( f->mv, &f->capR, (size_t)4 * stride * sizeof( int ) );   /* mv, a row of wm, 2 rows for lfill_rows */
	mv = f->mv;
	for( i=0; i<256; i++ )
		if( slot[i] >= 0 )
		{
			int *pr = f->prof + (size_t)slot[i] * stride;
			const int *row = w->amino_int[i];
			/* upstream's w row: cell j adds the score of seq2[j] (sic: cell
			 * lgth2 adds to a value its match_calc never wrote, which nothing
			 * reads back) */
			for( j=0; j<lgth2; j++ ) pr[j] = row[(unsigned char)seq2[j]];
			for( j=lgth2; j<stride; j++ ) pr[j] = 0;
		}

	/* row 0: w = match of seq1[0]; m[j] = w[j-1]; then w[0] = initverticalw[0] */
	{
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[0]] * stride;
		for( j=0; j<lgth2; j++ ) W[j] = pr[j];
		for( j=lgth2; j<stride; j++ ) W[j] = LF_NEG;
		f->w0raw = W[0];
		for( j=1; j<=lgth2; j++ ) mv[j] = W[j-1];
		for( j=lgth2+1; j<stride; j++ ) mv[j] = LF_NEG;
		W[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[0]];
	}
}

/* upstream's maximum: the first cell, row by row, above all before; wrow
 * holds row i's values (before the threshold) from column 1 */
static void lfill_rowmax( int rowmax, int i, const int *wrow, int *maxwm, int *endi, int *endj )
{
	int j;
	if( rowmax > *maxwm )
	{
		for( j=1; wrow[j] != rowmax; j++ ) ;
		*maxwm = rowmax; *endi = i; *endj = j;
	}
}

/* Each block of cells j0 .. j0+nl-1 of row i, from d = W[i-1][j-1] and
 * the vertical state m = mv[j] (both of row i-1):
 *   h_j = max( hc + (j-j0) pe, max_{j0<=t<j} d_t + (j-t) pe ), hc the
 *         horizontal state carried from the block before (a prefix
 *         maximum, by shifts of 1, 2, 4 lanes);
 *   wm  = d; h + pen if greater; m + pen if greater (upstream's order);
 *   mv  = max( m, d ) + pe;  kind: DIAG, H, V or STOP (wm < thr);
 *   W[i][j] = score of row i at j + max( wm, thr ). */

#ifdef CMAFFT_SIMD_X86
#define LF_LANES 8

/* As the NEON fill below: the horizontal state from a running maximum of
 * u_t = W[i-1][t] - t pe kept in a vector (h_j = (j-1) pe + max_{t<=j-1}
 * u_t, the same integers), offsets from tables.  The prefix maximum within
 * a block: byte shifts within each 128-bit half with INT_MIN shifted in,
 * then lane 3 into the upper half. */
__attribute__(( target( "avx2" ), always_inline ))
static inline __m128i lf_ablock( int j0, const int *pw, int *mv, int *wrow, int *cw, const int *pr,
                                 const int *kx, const int *kp, __m256i *cm, __m256i *vmax,
                                 __m256i mask, int masked, __m256i vpen, __m256i vpe, __m256i vthr, __m256i vneg )
{
	const __m256i nmin = _mm256_set1_epi32( INT_MIN );
	const __m256i fill1 = _mm256_setr_epi32( INT_MIN, 0, 0, 0, INT_MIN, 0, 0, 0 );
	const __m256i fill2 = _mm256_setr_epi32( INT_MIN, INT_MIN, 0, 0, INT_MIN, INT_MIN, 0, 0 );
	__m256i d = _mm256_loadu_si256( (const __m256i *)( pw + j0 - 1 ) );
	__m256i m = _mm256_loadu_si256( (const __m256i *)( mv + j0 ) );
	__m256i u, x, hp, mp, wm, hgt, vgt, stop, kind;

	u = _mm256_sub_epi32( d, _mm256_loadu_si256( (const __m256i *)( kx + j0 - 1 ) ) );
	x = _mm256_max_epi32( u, _mm256_or_si256( _mm256_bslli_epi128( u, 4 ), fill1 ) );
	x = _mm256_max_epi32( x, _mm256_or_si256( _mm256_bslli_epi128( x, 8 ), fill2 ) );
	x = _mm256_max_epi32( x, _mm256_blend_epi32( nmin, _mm256_permutevar8x32_epi32( x, _mm256_set1_epi32( 3 ) ), 0xf0 ) );
	x = _mm256_max_epi32( x, *cm );
	*cm = _mm256_permutevar8x32_epi32( x, _mm256_set1_epi32( 7 ) );
	hp = _mm256_add_epi32( x, _mm256_loadu_si256( (const __m256i *)( kp + j0 - 1 ) ) );   /* h + pen */

	hgt = _mm256_cmpgt_epi32( hp, d );
	wm = _mm256_max_epi32( d, hp );
	mp = _mm256_add_epi32( m, vpen );
	vgt = _mm256_cmpgt_epi32( mp, wm );
	wm = _mm256_max_epi32( wm, mp );
	_mm256_storeu_si256( (__m256i *)( mv + j0 ), _mm256_add_epi32( _mm256_max_epi32( m, d ), vpe ) );

	_mm256_storeu_si256( (__m256i *)( wrow + j0 ), wm );
	*vmax = _mm256_max_epi32( *vmax, masked ? _mm256_blendv_epi8( vneg, wm, mask ) : wm );

	stop = _mm256_cmpgt_epi32( vthr, wm );
	kind = _mm256_and_si256( hgt, _mm256_set1_epi32( LK_H ) );
	kind = _mm256_blendv_epi8( kind, _mm256_set1_epi32( LK_V ), vgt );
	kind = _mm256_blendv_epi8( kind, _mm256_set1_epi32( LK_STOP ), stop );
	wm = _mm256_max_epi32( wm, vthr );
	_mm256_storeu_si256( (__m256i *)( cw + j0 ),
	                     _mm256_add_epi32( _mm256_loadu_si256( (const __m256i *)( pr + j0 ) ), wm ) );
	return _mm_packs_epi32( _mm256_castsi256_si128( kind ), _mm256_extracti128_si256( kind, 1 ) );   /* 8 x int16 */
}

__attribute__(( target( "avx2" ) ))
static void lfill_rows( const pw_ws *w, lfill *f, const scoring *sc, int thr, const char *seq1, const char *seq2,
                        const short slot[256], int *endi, int *endj, int *maxwmpt )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2, stride = f->stride, nb = ( lgth2 + 7 ) / 8;
	const int pen = sc->penalty, pe = sc->penalty_ex;
	int i, b, k, maxwm = INT_MIN, endali = 0, endalj = 0;
	int *W = f->W, *mv = f->mv, *wrow = f->mv + stride, *kx = f->mv + 2*(size_t)stride, *kp = f->mv + 3*(size_t)stride;
	unsigned char *K = f->K;
	__m256i vpen = _mm256_set1_epi32( pen ), vpe = _mm256_set1_epi32( pe );
	__m256i vthr = _mm256_set1_epi32( thr ), vneg = _mm256_set1_epi32( LF_NEG );
	__m256i lastmask;   /* lanes of the last block that are real cells */
	{
		int nreal = lgth2 - ( nb - 1 ) * 8, l, mk[8];   /* 1..8 */
		for( l=0; l<8; l++ ) mk[l] = l < nreal ? -1 : 0;
		lastmask = _mm256_loadu_si256( (const __m256i *)mk );
	}
	for( k=0; k<stride; k++ ) { kx[k] = k * pe; kp[k] = k * pe + pen; }

	for( i=1; i<=lgth1; i++ )
	{
		const int *pw = W + (size_t)( i-1 ) * stride;
		int *cw = W + (size_t)i * stride;
		unsigned char *ck = K + (size_t)i * stride;
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[i]] * stride;
		__m256i vmax = vneg, cm = _mm256_set1_epi32( INT_MIN );

		/* blocks 0 .. nb-2 in pairs, then the rest; the last one masked */
		for( b=0; b+2<nb; b+=2 )
		{
			__m128i ka = lf_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, 0, vpen, vpe, vthr, vneg );
			__m128i kb = lf_ablock( 9 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, 0, vpen, vpe, vthr, vneg );
			_mm_storeu_si128( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, kb ) );
		}
		for( ; b<nb; b++ )
		{
			__m128i ka = lf_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, b == nb-1, vpen, vpe, vthr, vneg );
			_mm_storel_epi64( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, ka ) );
		}
		cw[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[i]];   /* initverticalw[i] */
		{
			__m128i h4 = _mm_max_epi32( _mm256_castsi256_si128( vmax ), _mm256_extracti128_si256( vmax, 1 ) );
			h4 = _mm_max_epi32( h4, _mm_shuffle_epi32( h4, 0x4e ) );
			h4 = _mm_max_epi32( h4, _mm_shuffle_epi32( h4, 0xb1 ) );
			lfill_rowmax( _mm_cvtsi128_si32( h4 ), i, wrow, &maxwm, &endali, &endalj );
		}
	}
	*endi = endali; *endj = endalj; *maxwmpt = maxwm;
}

#else   /* CMAFFT_SIMD_NEON */
#define LF_LANES 4

/* The horizontal state as a running maximum of u_t = W[i-1][t] - t pe:
 *   h_j = (j-1) pe + max_{t<=j-1} u_t,
 * the same integers as the carry above (max and + are exact, and
 * local_int_params bounds |u_t| below 2^30).  The carry cm stays a vector
 * (no move through a general register on the loop's critical path);
 * kx[k] = k pe and kp[k] = k pe + pen are loads, not adds.  Two blocks
 * per step, their 8 kinds one store. */
static inline __attribute__(( always_inline )) int16x4_t lf_nblock( int j0, const int *pw, int *mv, int *wrow, int *cw, const int *pr,
                                                                     const int *kx, const int *kp, int32x4_t *cm, int32x4_t *vmax,
                                                                     uint32x4_t mask, int masked, int32x4_t vpen, int32x4_t vpe,
                                                                     int32x4_t vthr, int32x4_t vneg )
{
	const int32x4_t nmin = vdupq_n_s32( INT_MIN );
	int32x4_t d = vld1q_s32( pw + j0 - 1 ), m = vld1q_s32( mv + j0 );
	int32x4_t u, x, hp, mp, wm, kind;
	uint32x4_t hgt, vgt, stop;

	u = vsubq_s32( d, vld1q_s32( kx + j0 - 1 ) );
	x = vmaxq_s32( u, vextq_s32( nmin, u, 3 ) );   /* lane l gets lane l-1 */
	x = vmaxq_s32( x, vextq_s32( nmin, x, 2 ) );
	x = vmaxq_s32( x, *cm );
	*cm = vdupq_laneq_s32( x, 3 );
	hp = vaddq_s32( x, vld1q_s32( kp + j0 - 1 ) );   /* h + pen */

	hgt = vcgtq_s32( hp, d );
	wm = vmaxq_s32( d, hp );
	mp = vaddq_s32( m, vpen );
	vgt = vcgtq_s32( mp, wm );
	wm = vmaxq_s32( wm, mp );
	vst1q_s32( mv + j0, vaddq_s32( vmaxq_s32( m, d ), vpe ) );

	vst1q_s32( wrow + j0, wm );
	*vmax = vmaxq_s32( *vmax, masked ? vbslq_s32( mask, wm, vneg ) : wm );

	stop = vcgtq_s32( vthr, wm );
	kind = vandq_s32( vreinterpretq_s32_u32( hgt ), vdupq_n_s32( LK_H ) );
	kind = vbslq_s32( vgt, vdupq_n_s32( LK_V ), kind );
	kind = vbslq_s32( stop, vdupq_n_s32( LK_STOP ), kind );
	wm = vmaxq_s32( wm, vthr );
	vst1q_s32( cw + j0, vaddq_s32( vld1q_s32( pr + j0 ), wm ) );
	return vmovn_s32( kind );
}

static void lfill_rows( const pw_ws *w, lfill *f, const scoring *sc, int thr, const char *seq1, const char *seq2,
                        const short slot[256], int *endi, int *endj, int *maxwmpt )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2, stride = f->stride, nb = ( lgth2 + 3 ) / 4;
	const int pen = sc->penalty, pe = sc->penalty_ex;
	int i, b, k, maxwm = INT_MIN, endali = 0, endalj = 0;
	int *W = f->W, *mv = f->mv, *wrow = f->mv + stride, *kx = f->mv + 2*(size_t)stride, *kp = f->mv + 3*(size_t)stride;
	unsigned char *K = f->K;
	const int32x4_t vpen = vdupq_n_s32( pen ), vpe = vdupq_n_s32( pe );
	const int32x4_t vthr = vdupq_n_s32( thr ), vneg = vdupq_n_s32( LF_NEG );
	uint32x4_t lastmask;   /* lanes of the last block that are real cells */
	{
		int nreal = lgth2 - ( nb - 1 ) * 4, l;   /* 1..4 */
		unsigned int mk[4];
		for( l=0; l<4; l++ ) mk[l] = l < nreal ? 0xffffffffu : 0;
		lastmask = vld1q_u32( mk );
	}
	for( k=0; k<stride; k++ ) { kx[k] = k * pe; kp[k] = k * pe + pen; }

	for( i=1; i<=lgth1; i++ )
	{
		const int *pw = W + (size_t)( i-1 ) * stride;
		int *cw = W + (size_t)i * stride;
		unsigned char *ck = K + (size_t)i * stride;
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[i]] * stride;
		int32x4_t vmax = vneg, cm = vdupq_n_s32( INT_MIN );

		/* blocks 0 .. nb-2 in pairs, then the rest; the last one masked */
		for( b=0; b+2<nb; b+=2 )
		{
			int16x4_t ka = lf_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, 0, vpen, vpe, vthr, vneg );
			int16x4_t kb = lf_nblock( 5 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, 0, vpen, vpe, vthr, vneg );
			vst1_u8( ck + 1 + 4*b, vreinterpret_u8_s8( vmovn_s16( vcombine_s16( ka, kb ) ) ) );
		}
		for( ; b<nb; b++ )
		{
			int16x4_t ka = lf_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, lastmask, b == nb-1, vpen, vpe, vthr, vneg );
			uint32_t k4 = vget_lane_u32( vreinterpret_u32_s8( vmovn_s16( vcombine_s16( ka, ka ) ) ), 0 );
			memcpy( ck + 1 + 4*b, &k4, 4 );
		}
		cw[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[i]];   /* initverticalw[i] */
		lfill_rowmax( vmaxvq_s32( vmax ), i, wrow, &maxwm, &endali, &endalj );
	}
	*endi = endali; *endj = endalj; *maxwmpt = maxwm;
}
#endif

/* the vector fill of local_align: endpoint and maximum as upstream finds
 * them; f->W and f->K for lt_get */
static void lfill_simd( pw_ws *w, lfill *f, const scoring *sc, int thr, const char *seq1, const char *seq2,
                        int *endi, int *endj, int *maxwmpt )
{
	short slot[256];
	lfill_prep( w, f, sc, seq1, seq2, LF_LANES, slot );
	lfill_rows( w, f, sc, thr, seq1, seq2, slot, endi, endj, maxwmpt );
}
#endif

static void lfill_free( lfill *f )
{
	free( f->W ); free( f->K ); free( f->prof ); free( f->mv ); free( f->tb );
	memset( f, 0, sizeof *f );
}

#ifdef LFILL_SIMD
/* G-INS-i's all-pairs alignment (dp_align11 with head and tail gaps
 * scored, no shift) on the vector fill.  The recurrence is local_align's
 * without the threshold, with ">=" ties for the gap starts, no
 * horizontal extension on the last row (i = lgth1) and no vertical one at
 * the last column (j = lgth2), and the head gap penalty on row 0 and
 * column 0.  Integer scores only; the traceback replays the gap starts
 * (gt_get) as lt_get does.  Returns the score as dp_align11 does: the gap
 * part of cell (lgth1, lgth2). */
static void gfill_prep( pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2, short slot[256] )
{
	int j, *W, *mv, lgth2 = (int)strlen( seq2 ), pen = sc->penalty;
	lfill_prep( w, f, sc, seq1, seq2, LF_LANES, slot );
	/* upstream: currentw[j] += fpenalty (j >= 1), then m[j] = currentw[j-1],
	 * then row 1 starts from initverticalw[0] (no penalty) */
	W = f->W; mv = f->mv;
	for( j=1; j<lgth2; j++ ) W[j] += pen;
	for( j=2; j<=lgth2; j++ ) mv[j] = W[j-1];
}

#ifdef CMAFFT_SIMD_X86
__attribute__(( target( "avx2" ) ))
#endif
static int gfill_rows( const pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2,
                       const short slot[256] )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2, stride = f->stride, nb = ( lgth2 + LF_LANES - 1 ) / LF_LANES;
	const int pen = sc->penalty, pe = sc->penalty_ex;
	int i, b, k, score = 0;
	int *W = f->W, *mv = f->mv, *wrow = f->mv + stride, *kx = f->mv + 2*(size_t)stride, *kp = f->mv + 3*(size_t)stride;
	unsigned char *K = f->K;
#ifdef CMAFFT_SIMD_X86
	const __m256i vpen = _mm256_set1_epi32( pen ), vpe = _mm256_set1_epi32( pe );
	const __m256i vthr = _mm256_set1_epi32( INT_MIN ), vneg = _mm256_set1_epi32( LF_NEG ), nomask = _mm256_setzero_si256();
#else
	const int32x4_t vpen = vdupq_n_s32( pen ), vpe = vdupq_n_s32( pe );
	const int32x4_t vthr = vdupq_n_s32( INT_MIN ), vneg = vdupq_n_s32( LF_NEG );
	const uint32x4_t nomask = vdupq_n_u32( 0 );
#endif

	for( i=1; i<=lgth1; i++ )
	{
		const int *pw = W + (size_t)( i-1 ) * stride;
		int *cw = W + (size_t)i * stride;
		unsigned char *ck = K + (size_t)i * stride;
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[i]] * stride;
		const int exi = i < lgth1 ? pe : 0;
		if( i == 1 || i == lgth1 )
			for( k=0; k<stride; k++ ) { kx[k] = k * exi; kp[k] = k * exi + pen; }
#ifdef CMAFFT_SIMD_X86
		{
			__m256i vmax = vneg, cm = _mm256_set1_epi32( INT_MIN );
			for( b=0; b+2<=nb; b+=2 )
			{
				__m128i ka = lf_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				__m128i kb = lf_ablock( 9 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				_mm_storeu_si128( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, kb ) );
			}
			for( ; b<nb; b++ )
			{
				__m128i ka = lf_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				_mm_storel_epi64( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, ka ) );
			}
		}
#else
		{
			int32x4_t vmax = vneg, cm = vdupq_n_s32( INT_MIN );
			for( b=0; b+2<=nb; b+=2 )
			{
				int16x4_t ka = lf_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				int16x4_t kb = lf_nblock( 5 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				vst1_u8( ck + 1 + 4*b, vreinterpret_u8_s8( vmovn_s16( vcombine_s16( ka, kb ) ) ) );
			}
			for( ; b<nb; b++ )
			{
				int16x4_t ka = lf_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, &cm, &vmax, nomask, 0, vpen, vpe, vthr, vneg );
				uint32_t k4 = vget_lane_u32( vreinterpret_u32_s8( vmovn_s16( vcombine_s16( ka, ka ) ) ), 0 );
				memcpy( ck + 1 + 4*b, &k4, 4 );
			}
		}
#endif
		mv[lgth2] -= pe;   /* no vertical extension at the last column */
		cw[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[i]] + pen;   /* initverticalw[i] */
		if( i == lgth1 ) score = wrow[lgth2];
	}
	return score;
}

/* dp_align11's ijp entry at cell (i, j), i, j >= 1 */
static int gt_get( const lfill *f, int i, int j )
{
	switch( f->K[(size_t)i*f->stride+j] )
	{
		case LK_DIAG: return 0;
		case LK_H:
		{
			const int *pw = f->W + (size_t)(i-1)*f->stride, exi = i < f->lgth1 ? f->pen_ex : 0;
			int jj, mi = pw[0], mpi = 0;
			for( jj=1; jj<j; jj++ )
			{
				if( pw[jj-1] >= mi ) { mi = pw[jj-1]; mpi = jj-1; }
				mi += exi;
			}
			return -( j - mpi );
		}
		default:
		{
			const int ex = j < f->lgth2 ? f->pen_ex : 0;
			int r, m = j == 1 ? f->w0raw : f->W[j-1], mp = 0;
			for( r=1; r<i; r++ )
			{
				int pv = f->W[(size_t)(r-1)*f->stride+j-1];
				if( pv >= m ) { m = pv; mp = r-1; }
				m += ex;
			}
			return i - mp;
		}
	}
}

/* traceback11 with tailgp == 1 and no shift; writes the result into
 * seq1/seq2 (alloclen as dp_align11 checks it) */
static void gfill_traceback( lfill *f, char *seq1, char *seq2, int alloclen )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2;
	char *m1, *m2;
	int iin = lgth1, jin = lgth2, ifi, jfi, l, k, limk = lgth1 + lgth2 + 1, resultlen;
	f->tb = grow_buf( f->tb, &f->capT, 2 * (size_t)( lgth1 + lgth2 + 1 ) );
	m1 = f->tb + lgth1 + lgth2; *m1 = 0;
	m2 = f->tb + 2 * ( lgth1 + lgth2 ) + 1; *m2 = 0;
	for( k=0; k<limk; k++ )
	{
		int v = iin == 0 ? -( jin + 1 ) : jin == 0 ? iin + 1 : gt_get( f, iin, jin );
		if( v < 0 ) { ifi = iin-1; jfi = jin+v; }
		else if( v > 0 ) { ifi = iin-v; jfi = jin-1; }
		else { ifi = iin-1; jfi = jin-1; }
		l = iin - ifi;
		while( --l > 0 ) { *--m1 = seq1[ifi+l]; *--m2 = '-'; k++; }
		l = jin - jfi;
		while( --l > 0 ) { *--m1 = '-'; *--m2 = seq2[jfi+l]; k++; }
		if( iin <= 0 || jin <= 0 ) break;
		*--m1 = seq1[ifi];
		*--m2 = seq2[jfi];
		k++;
		iin = ifi; jin = jfi;
	}
	resultlen = (int)strlen( m1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	strcpy( seq1, m1 );
	strcpy( seq2, m2 );
}

static int gfill_ok( const pw_ws *w, const scoring *sc, int lgth1, int lgth2 )
{
	long long bound;
	if( !w->amino_int || sc->trywarp || sc->penalty > 0 || lgth1 < 1 || lgth2 < 1 ) return 0;
	bound = (long long)( lgth1 + lgth2 + 2 ) * ( w->maxabs + abs( sc->penalty ) + abs( sc->penalty_ex ) );
	return bound < ( 1LL << 29 );
}
#endif

/* dp_align11 for the all-pairs stage with t->w's matrix (dyn), on the
 * vector fill where it applies */
static double global_align11( pw_ws *w, dp_workspace *ws, const scoring *sc, double dyn[26][26],
                              char *seq1, char *seq2, int alloclen, int outgap )
{
#ifdef LFILL_SIMD
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	if( outgap == 1 && cmafft_simd() && gfill_ok( w, sc, lgth1, lgth2 ) )
	{
		short slot[256];
		double score;
		char *c1 = NULL, *c2 = NULL;
		if( !w->lf ) w->lf = xcalloc( 1, sizeof( lfill ) );
		if( lfill_check() )
		{
			c1 = xcalloc( (size_t)alloclen + lgth1 + lgth2 + 2, 1 ); strcpy( c1, seq1 );
			c2 = xcalloc( (size_t)alloclen + lgth1 + lgth2 + 2, 1 ); strcpy( c2, seq2 );
		}
		gfill_prep( w, w->lf, sc, seq1, seq2, slot );
		score = (double)gfill_rows( w, w->lf, sc, seq1, seq2, slot );
		gfill_traceback( w->lf, seq1, seq2, alloclen );
		if( c1 )
		{
			double s2 = dp_align11( ws, sc, dyn, c1, c2, alloclen, 1, 1, '-' );
			if( s2 != score || strcmp( c1, seq1 ) || strcmp( c2, seq2 ) )
			{
				fprintf( stderr, "GFILL %d x %d: score %.1f vs %.1f, %s\n", lgth1, lgth2, score, s2,
				         strcmp( c1, seq1 ) || strcmp( c2, seq2 ) ? "alignment differs" : "alignment same" );
				exit( 1 );
			}
			free( c1 ); free( c2 );
		}
		return score;
	}
#else
	(void)w;
#endif
	return dp_align11( ws, sc, dyn, seq1, seq2, alloclen, outgap, outgap, '-' );
}

static double local_align( pw_ws *w, const scoring *sc, double scoreoffset, char *seq1, char *seq2,
                           int alloclen, int *off1pt, int *off2pt )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, mpi, *mp, *mpjpt, *ijppt, **ijp, localstop;
	int endali = 0, endalj = 0;
	double wm = 0.0, g, mi, maxwm, *m, *currentw, *previousw, *wtmp, *mjpt, *prept, *curpt;
	double localthr = -sc->offset + scoreoffset * 600;
	double localthr2 = -sc->offset + scoreoffset * 600;
	double fpenalty = (double)sc->penalty, fpenalty_ex = (double)sc->penalty_ex;
	char *r1, *r2;
	lt_src src = { NULL, NULL, 0 };

	if( sc->trywarp ) { fprintf( stderr, "imafft: shift penalty is not supported with --localpair\n" ); exit( 1 ); }

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	pw_grow( w, lgth1, lgth2, 1 );
	ijp = w->ijpi;
	m = w->m; mp = w->mp;

#ifdef LFILL_SIMD
	{
		int thr, imax;
		/* pen > 0: the fill's prefix max would also offer the diagonal cell
		 * itself as a gap origin (upstream's running max excludes it) */
		if( cmafft_simd() && sc->penalty <= 0 && local_int_params( w, sc, scoreoffset, lgth1, lgth2, &thr ) )
		{
			if( !w->lf ) w->lf = xcalloc( 1, sizeof( lfill ) );
			lfill_simd( w, w->lf, sc, thr, seq1, seq2, &endali, &endalj, &imax );
			maxwm = (double)imax;
			src.lf = w->lf;
			if( lfill_check() )
			{
				int ei, ej, ii, jj, ls = lgth1+lgth2+1;
				double sm;
				lt_src s2 = { ijp, NULL, ls };
				src.localstop = ls;
				local_align_int( w, sc, scoreoffset, seq1, seq2, &ei, &ej, &sm );
				if( ei != endali || ej != endalj || sm != maxwm )
				{
					fprintf( stderr, "LFILL end %d %d %g vs %d %d %g (%d x %d)\n", endali, endalj, maxwm, ei, ej, sm, lgth1, lgth2 );
					exit( 1 );
				}
				for( ii=1; ii<=lgth1; ii++ ) for( jj=1; jj<=lgth2; jj++ )
					if( lt_get( &src, ii, jj ) != lt_get( &s2, ii, jj ) )
					{
						fprintf( stderr, "LFILL cell %d %d: %d vs %d kind %d (%d x %d)\n", ii, jj, lt_get( &src, ii, jj ), lt_get( &s2, ii, jj ),
						         w->lf->K[(size_t)ii*w->lf->stride+jj], lgth1, lgth2 );
						exit( 1 );
					}
			}
			goto traceback;
		}
	}
#endif
	if( local_align_int( w, sc, scoreoffset, seq1, seq2, &endali, &endalj, &maxwm ) )
		goto traceback;

	currentw = w->w1;
	previousw = w->w2;

	match_calc_mtx( w->amino_dyn, w->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	lasti = lgth2+1;
	for( j=1; j<lasti; ++j )
	{
		m[j] = currentw[j-1]; mp[j] = 0;
	}
	w->lastverticalw[0] = currentw[lgth2-1];
	lasti = lgth1+1;

	localstop = lgth1+lgth2+1;
	maxwm = -999999999.9;

	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = w->initverticalw[i-1];
		match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = w->initverticalw[i];

		mi = previousw[0]; mpi = 0;

		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		lastj = lgth2+1;
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			*ijppt = 0;

			if( ( g = mi + fpenalty ) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
			if( *prept > mi )
			{
				mi = *prept;
				mpi = j-1;
			}
			mi += fpenalty_ex;

			if( ( g = *mjpt + fpenalty ) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
			if( *prept > *mjpt )
			{
				*mjpt = *prept;
				*mpjpt = i-1;
			}
			*mjpt += fpenalty_ex;

			if( maxwm < wm )
			{
				maxwm = wm;
				endali = i;
				endalj = j;
			}
			if( wm < localthr )
			{
				*ijppt = localstop;
				wm = localthr2;
			}
			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
		}
		w->lastverticalw[i] = currentw[lgth2-1];
	}

traceback:
	localstop = lgth1+lgth2+1;
	src.ijp = ijp;
	src.localstop = localstop;
	if( lt_get( &src, endali, endalj ) == localstop )
	{
		seq1[0] = 0;
		seq2[0] = 0;
		*off1pt = *off2pt = 0;
		fprintf( stderr, "maxwm <- 0.0 \n" );
		return 0.0;
	}

	ltracking( seq1, seq2, &r1, &r2, w->mseq1, w->mseq2, &src, off1pt, off2pt, endali, endalj );
	resultlen = (int)strlen( r1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	strcpy( seq1, r1 );
	strcpy( seq2, r2 );
	return maxwm;
}

/* L__align11_noalign: the score only */
static double local_noalign( pw_ws *w, const scoring *sc, const char *seq1, const char *seq2 )
{
	int i, j, lasti, lastj, lgth1, lgth2;
	double wm = 0.0, g, mi, maxwm, *m, *currentw, *previousw, *wtmp, *mjpt, *prept, *curpt;
	double localthr = -sc->offset, localthr2 = -sc->offset;
	double fpenalty = (double)sc->penalty, fpenalty_ex = (double)sc->penalty_ex;

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	pw_grow( w, lgth1, lgth2, 0 );
	m = w->m;
	currentw = w->w1;
	previousw = w->w2;

	match_calc_mtx( w->amino_dyn, w->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	lasti = lgth2+1;
	for( j=1; j<lasti; ++j ) m[j] = currentw[j-1];
	w->lastverticalw[0] = currentw[lgth2-1];
	lasti = lgth1+1;
	maxwm = -999999999.9;

	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[0] = w->initverticalw[i-1];
		match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = w->initverticalw[i];
		mi = previousw[0];
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		lastj = lgth2+1;
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			if( ( g = mi + fpenalty ) > wm ) wm = g;
			if( *prept > mi ) mi = *prept;
			mi += fpenalty_ex;
			if( ( g = *mjpt + fpenalty ) > wm ) wm = g;
			if( *prept > *mjpt ) *mjpt = *prept;
			*mjpt += fpenalty_ex;
			if( maxwm < wm ) maxwm = wm;
			if( wm < localthr ) wm = localthr2;
			*curpt++ += wm;
			mjpt++;
			prept++;
		}
		w->lastverticalw[i] = currentw[lgth2-1];
	}
	if( maxwm < localthr ) return 0.0;
	return maxwm;
}

pairwise_ws *pairwise_ws_new( const scoring *sc )
{
	pairwise_ws *w = xcalloc( 1, sizeof *w );
	pw_set_matrix( w, sc, (double (*)[26])sc->n_dis_consweight_multi );
	return w;
}

pairwise_ws *pairwise_ws_new_matrix( const scoring *sc, double dyn[26][26] )
{
	pairwise_ws *w = xcalloc( 1, sizeof *w );
	pw_set_matrix( w, sc, dyn );
	return w;
}

void pairwise_ws_free( pairwise_ws *w )
{
	if( !w ) return;
	pw_ws_free( w );
	free( w );
}

double pairwise_local_score( pairwise_ws *w, const scoring *sc, const char *seq1, const char *seq2 )
{
	return local_noalign( w, sc, seq1, seq2 );
}

/* ---- generalized affine local alignment (genL__align11) ------------------ */

static void gentracking( const char *seq1, const char *seq2, char **r1, char **r2, char *mseq1, char *mseq2,
                         int **ijpi, int **ijpj, int *off1pt, int *off2pt, int endi, int endj, int localstop )
{
	int i, j, l, iin, jin, k, limk, ifi = 0, jfi = 0;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	char *p1, *p2;

	for( i=0; i<lgth1+1; i++ )
	{
		ijpi[i][0] = localstop;
		ijpj[i][0] = localstop;
	}
	for( j=0; j<lgth2+1; j++ )
	{
		ijpi[0][j] = localstop;
		ijpj[0][j] = localstop;
	}

	p1 = mseq1 + lgth1+lgth2; *p1 = 0;
	p2 = mseq2 + lgth1+lgth2; *p2 = 0;
	iin = endi; jin = endj;
	limk = lgth1+lgth2;
	for( k=0; k<=limk; k++ )
	{
		ifi = ijpi[iin][jin];
		jfi = ijpj[iin][jin];
		l = iin - ifi;
		while( --l )
		{
			*--p1 = seq1[ifi+l];
			*--p2 = '-';
			k++;
		}
		l = jin - jfi;
		while( --l )
		{
			*--p1 = '-';
			*--p2 = seq2[jfi+l];
			k++;
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--p1 = seq1[ifi];
		*--p2 = seq2[jfi];
		if( ijpi[ifi][jfi] == localstop ) break;
		if( ijpj[ifi][jfi] == localstop ) break;
		k++;
		iin = ifi; jin = jfi;
	}
	*off1pt = ( ifi == -1 ) ? 0 : ifi;
	*off2pt = ( jfi == -1 ) ? 0 : jfi;
	*r1 = p1;
	*r2 = p2;
}

static double genaf_align_plain( pw_ws *w, const scoring *sc, char *seq1, char *seq2, int alloclen, int *off1pt, int *off2pt )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, localstop;
	int mpi, Mpi, *mp, *Mp, *mpjpt, *Mpjpt, *ijpipt, *ijpjpt, **ijpi, **ijpj, tbki, tbkj, endali, endalj;
	double wm = 0.0, g, mi, Mi, maxwm, tbk, *m, *largeM, *currentw, *previousw, *wtmp, *mjpt, *Mjpt, *prept, *curpt;
	double fpenalty = (double)sc->penalty, fpenalty_OP = (double)sc->penalty_OP, fpenalty_ex = (double)sc->penalty_ex;
	double foffset = (double)sc->offset, localthr = -foffset, localthr2 = -foffset;
	char *r1, *r2;

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	pw_grow( w, lgth1, lgth2, 1 );
	ijpi = w->ijpi; ijpj = w->ijpj;
	m = w->m; mp = w->mp; largeM = w->largeM; Mp = w->Mp;

	currentw = w->w1;
	previousw = w->w2;

	match_calc_mtx( w->amino_dyn, w->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	lasti = lgth2+1;
	for( j=1; j<lasti; ++j )
	{
		m[j] = currentw[j-1]; mp[j] = 0;
		largeM[j] = currentw[j-1]; Mp[j] = 0;
	}
	w->lastverticalw[0] = currentw[lgth2-1];

	localstop = lgth1+lgth2+1;
	maxwm = -999999999.9;
	endali = endalj = 0;

	lasti = lgth1+1;
	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[0] = w->initverticalw[i-1];
		match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = w->initverticalw[i];

		mi = previousw[0]; mpi = 0;
		Mi = previousw[0]; Mpi = 0;

		ijpipt = ijpi[i] + 1;
		ijpjpt = ijpj[i] + 1;
		mjpt = m + 1;
		Mjpt = largeM + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		Mpjpt = Mp + 1;
		tbk = -999999.9;
		tbki = 0;
		tbkj = 0;
		lastj = lgth2+1;
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			*ijpipt = i-1;
			*ijpjpt = j-1;

			g = mi + fpenalty;
			if( g > wm )
			{
				wm = g;
				*ijpjpt = mpi;
			}
			g = *prept;
			if( g > mi )
			{
				mi = g;
				mpi = j-1;
			}
			mi += fpenalty_ex;

			g = *mjpt + fpenalty;
			if( g > wm )
			{
				wm = g;
				*ijpipt = *mpjpt;
				*ijpjpt = j - 1;
			}
			g = *prept;
			if( g > *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			*mjpt += fpenalty_ex;

			g = tbk + fpenalty_OP;
			if( g > wm )
			{
				wm = g;
				*ijpipt = tbki;
				*ijpjpt = tbkj;
			}
			if( Mi > tbk )
			{
				tbk = Mi;   /* sic (upstream: "error desu") */
				tbki = i-1;
				tbkj = Mpi;
			}
			if( *Mjpt > tbk )
			{
				tbk = *Mjpt;
				tbki = *Mpjpt;
				tbkj = j-1;
			}
			if( *prept > *Mjpt )
			{
				*Mjpt = *prept;
				*Mpjpt = i-1;
			}
			if( *prept > Mi )
			{
				Mi = *prept;
				Mpi = j-1;
			}

			if( maxwm < wm )
			{
				maxwm = wm;
				endali = i;
				endalj = j;
			}
			if( wm < localthr )
			{
				*ijpipt = localstop;
				wm = localthr2;
			}
			*curpt += wm;
			ijpipt++;
			ijpjpt++;
			mjpt++;
			Mjpt++;
			prept++;
			mpjpt++;
			Mpjpt++;
			curpt++;
		}
		w->lastverticalw[i] = currentw[lgth2-1];
	}

	if( ijpi[endali][endalj] == localstop )
	{
		seq1[0] = 0;
		seq2[0] = 0;
		*off1pt = *off2pt = 0;
		return 0.0;
	}

	gentracking( seq1, seq2, &r1, &r2, w->mseq1, w->mseq2, ijpi, ijpj, off1pt, off2pt, endali, endalj, localstop );
	resultlen = (int)strlen( r1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	strcpy( seq1, r1 );
	strcpy( seq2, r2 );
	return maxwm;
}

#ifdef LFILL_SIMD
/* E-INS-i's all-pairs alignment (genL__align11) on the vector fill.  The
 * recurrence is local_align's (threshold -offset) plus a long gap: from
 * tbk + penalty_OP, tbk a running maximum along the row of two states,
 * Mi (row i-1 up to column j-2) and largeM[j] (column j-1 down to row
 * i-2).  So at cell (i, j), j >= 2,
 *   tbk = max( C[c] for c <= j-2, W[i-1][t] for t <= max(0, j-3) ),
 * C[c] the column maximum of rows 0 .. i-2: per lane j the prefix maximum
 * of max( C[j-2], W[i-1][j-3] ), carried between blocks and started at
 * W[i-1][0] (at j = 1 upstream's tbk is -999999.9; W[i-1][0] + penalty_OP
 * cannot beat the diagonal W[i-1][0] there, penalty_OP <= 0).  Kinds are
 * kept as for local_align; the traceback replays a long gap's origin: tbk
 * is the first of upstream's candidates (Mi, then largeM[j], step by
 * step) equal to its value, which the cell's value gives.  The C rows
 * alternate between two buffers; W starts 8 cells into f->W and the two
 * cells before each row are -2^29 (the loads at W[i-1][j-3]). */
enum { GK_L = 4 };
#define GA_PAD 8

static int genaf_ok( const pw_ws *w, const scoring *sc, int lgth1, int lgth2 )
{
	long long bound, thr = -(long long)sc->offset;
	if( !w->amino_int || sc->penalty > 0 || sc->penalty_OP > 0 || lgth1 < 1 || lgth2 < 1 ) return 0;
	if( w->maxabs + llabs( thr ) + abs( sc->penalty_OP ) + abs( sc->penalty ) >= 900000 ) return 0;   /* above -999999.9 */
	bound = (long long)( lgth1 + lgth2 + 2 ) * ( w->maxabs + abs( sc->penalty ) + abs( sc->penalty_ex ) + llabs( thr ) + abs( sc->penalty_OP ) );
	return bound < ( 1LL << 29 );
}

static void genaf_prep( const pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2, short slot[256] )
{
	const int nl = LF_LANES;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	int stride = ( lgth2 + 1 + nl - 1 ) / nl * nl + nl;
	int i, j, nslot = 0, *W, *mv, *la, *lb;

	f->stride = stride; f->lgth1 = lgth1; f->lgth2 = lgth2; f->pen_ex = sc->penalty_ex;
	f->W = grow_buf( f->W, &f->capW, ( (size_t)( lgth1 + 1 ) * stride + GA_PAD ) * sizeof( int ) );
	f->K = grow_buf( f->K, &f->capK, (size_t)( lgth1 + 1 ) * stride );
	W = f->W + GA_PAD;
	for( i=0; i<GA_PAD; i++ ) f->W[i] = LF_NEG;
	for( i=0; i<=lgth1; i++ ) W[(size_t)i*stride+stride-2] = W[(size_t)i*stride+stride-1] = LF_NEG;

	memset( slot, -1, 256 * sizeof( short ) );
	for( i=0; i<=lgth1; i++ )
		if( slot[(unsigned char)seq1[i]] < 0 ) slot[(unsigned char)seq1[i]] = (short)nslot++;
	f->prof = grow_buf( f->prof, &f->capP, (size_t)nslot * stride * sizeof( int ) );
	f->mv = grow_buf( f->mv, &f->capR, (size_t)6 * stride * sizeof( int ) );   /* mv, wm row, kx, kp, 2 C rows */
	mv = f->mv; la = mv + 4*(size_t)stride; lb = mv + 5*(size_t)stride;
	for( i=0; i<256; i++ )
		if( slot[i] >= 0 )
		{
			int *pr = f->prof + (size_t)slot[i] * stride;
			const int *row = w->amino_int[i];
			for( j=0; j<lgth2; j++ ) pr[j] = row[(unsigned char)seq2[j]];
			for( j=lgth2; j<stride; j++ ) pr[j] = 0;
		}
	{
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[0]] * stride;
		for( j=0; j<lgth2; j++ ) W[j] = pr[j];
		for( j=lgth2; j<stride-2; j++ ) W[j] = LF_NEG;
		f->w0raw = W[0];
		for( j=1; j<=lgth2; j++ ) mv[j] = la[j] = W[j-1];   /* m[j], largeM[j] */
		for( j=lgth2+1; j<stride; j++ ) mv[j] = la[j] = LF_NEG;
		mv[0] = la[0] = lb[0] = LF_NEG;
		W[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[0]];
	}
}

#ifdef CMAFFT_SIMD_X86
/* lf_ablock plus the long gap (la: C of this row, lb: the next row's) */
__attribute__(( target( "avx2" ), always_inline ))
static inline __m128i ga_ablock( int j0, const int *pw, int *mv, int *wrow, int *cw, const int *pr,
                                 const int *kx, const int *kp, const int *la, int *lb, __m256i *cm, __m256i *tc,
                                 __m256i *vmax, __m256i mask, int masked, __m256i vpen, __m256i vpe,
                                 __m256i vop, __m256i vthr, __m256i vneg )
{
	const __m256i nmin = _mm256_set1_epi32( INT_MIN );
	const __m256i fill1 = _mm256_setr_epi32( INT_MIN, 0, 0, 0, INT_MIN, 0, 0, 0 );
	const __m256i fill2 = _mm256_setr_epi32( INT_MIN, INT_MIN, 0, 0, INT_MIN, INT_MIN, 0, 0 );
	const __m256i i3 = _mm256_set1_epi32( 3 ), i7 = _mm256_set1_epi32( 7 );
	__m256i d = _mm256_loadu_si256( (const __m256i *)( pw + j0 - 1 ) );
	__m256i m = _mm256_loadu_si256( (const __m256i *)( mv + j0 ) );
	__m256i u, x, q, hp, mp, tg, wm, hgt, vgt, lgt, stop, kind;

	u = _mm256_sub_epi32( d, _mm256_loadu_si256( (const __m256i *)( kx + j0 - 1 ) ) );
	x = _mm256_max_epi32( u, _mm256_or_si256( _mm256_bslli_epi128( u, 4 ), fill1 ) );
	x = _mm256_max_epi32( x, _mm256_or_si256( _mm256_bslli_epi128( x, 8 ), fill2 ) );
	x = _mm256_max_epi32( x, _mm256_blend_epi32( nmin, _mm256_permutevar8x32_epi32( x, i3 ), 0xf0 ) );
	x = _mm256_max_epi32( x, *cm );
	*cm = _mm256_permutevar8x32_epi32( x, i7 );
	hp = _mm256_add_epi32( x, _mm256_loadu_si256( (const __m256i *)( kp + j0 - 1 ) ) );   /* h + pen */

	q = _mm256_max_epi32( _mm256_loadu_si256( (const __m256i *)( la + j0 - 1 ) ),
	                      _mm256_loadu_si256( (const __m256i *)( pw + j0 - 3 ) ) );
	q = _mm256_max_epi32( q, _mm256_or_si256( _mm256_bslli_epi128( q, 4 ), fill1 ) );
	q = _mm256_max_epi32( q, _mm256_or_si256( _mm256_bslli_epi128( q, 8 ), fill2 ) );
	q = _mm256_max_epi32( q, _mm256_blend_epi32( nmin, _mm256_permutevar8x32_epi32( q, i3 ), 0xf0 ) );
	q = _mm256_max_epi32( q, *tc );
	*tc = _mm256_permutevar8x32_epi32( q, i7 );
	tg = _mm256_add_epi32( q, vop );   /* tbk + penalty_OP */

	hgt = _mm256_cmpgt_epi32( hp, d );
	wm = _mm256_max_epi32( d, hp );
	mp = _mm256_add_epi32( m, vpen );
	vgt = _mm256_cmpgt_epi32( mp, wm );
	wm = _mm256_max_epi32( wm, mp );
	lgt = _mm256_cmpgt_epi32( tg, wm );
	wm = _mm256_max_epi32( wm, tg );
	_mm256_storeu_si256( (__m256i *)( mv + j0 ), _mm256_add_epi32( _mm256_max_epi32( m, d ), vpe ) );
	_mm256_storeu_si256( (__m256i *)( lb + j0 ),
	                     _mm256_max_epi32( _mm256_loadu_si256( (const __m256i *)( la + j0 ) ), d ) );

	_mm256_storeu_si256( (__m256i *)( wrow + j0 ), wm );
	*vmax = _mm256_max_epi32( *vmax, masked ? _mm256_blendv_epi8( vneg, wm, mask ) : wm );

	stop = _mm256_cmpgt_epi32( vthr, wm );
	kind = _mm256_and_si256( hgt, _mm256_set1_epi32( LK_H ) );
	kind = _mm256_blendv_epi8( kind, _mm256_set1_epi32( LK_V ), vgt );
	kind = _mm256_blendv_epi8( kind, _mm256_set1_epi32( GK_L ), lgt );
	kind = _mm256_blendv_epi8( kind, _mm256_set1_epi32( LK_STOP ), stop );
	wm = _mm256_max_epi32( wm, vthr );
	_mm256_storeu_si256( (__m256i *)( cw + j0 ),
	                     _mm256_add_epi32( _mm256_loadu_si256( (const __m256i *)( pr + j0 ) ), wm ) );
	return _mm_packs_epi32( _mm256_castsi256_si128( kind ), _mm256_extracti128_si256( kind, 1 ) );
}

__attribute__(( target( "avx2" ) ))
static void genaf_rows( const pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2,
                        const short slot[256], int *endi, int *endj, int *maxwmpt )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2, stride = f->stride, nb = ( lgth2 + 7 ) / 8;
	const int pen = sc->penalty, pe = sc->penalty_ex;
	int i, b, k, maxwm = INT_MIN, endali = 0, endalj = 0;
	int *W = f->W + GA_PAD, *mv = f->mv, *wrow = f->mv + stride, *kx = f->mv + 2*(size_t)stride, *kp = f->mv + 3*(size_t)stride;
	int *la = f->mv + 4*(size_t)stride, *lb = f->mv + 5*(size_t)stride;
	unsigned char *K = f->K;
	const __m256i vpen = _mm256_set1_epi32( pen ), vpe = _mm256_set1_epi32( pe ), vop = _mm256_set1_epi32( sc->penalty_OP );
	const __m256i vthr = _mm256_set1_epi32( -sc->offset ), vneg = _mm256_set1_epi32( LF_NEG );
	__m256i lastmask;
	{
		int nreal = lgth2 - ( nb - 1 ) * 8, l, mk[8];
		for( l=0; l<8; l++ ) mk[l] = l < nreal ? -1 : 0;
		lastmask = _mm256_loadu_si256( (const __m256i *)mk );
	}
	for( k=0; k<stride; k++ ) { kx[k] = k * pe; kp[k] = k * pe + pen; }

	for( i=1; i<=lgth1; i++ )
	{
		const int *pw = W + (size_t)( i-1 ) * stride;
		int *cw = W + (size_t)i * stride, *tmp;
		unsigned char *ck = K + (size_t)i * stride;
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[i]] * stride;
		__m256i vmax = vneg, cm = _mm256_set1_epi32( INT_MIN ), tc = _mm256_set1_epi32( pw[0] );

		for( b=0; b+2<nb; b+=2 )
		{
			__m128i ka = ga_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, 0, vpen, vpe, vop, vthr, vneg );
			__m128i kb = ga_ablock( 9 + 8*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, 0, vpen, vpe, vop, vthr, vneg );
			_mm_storeu_si128( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, kb ) );
		}
		for( ; b<nb; b++ )
		{
			__m128i ka = ga_ablock( 1 + 8*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, b == nb-1, vpen, vpe, vop, vthr, vneg );
			_mm_storel_epi64( (__m128i *)( ck + 1 + 8*b ), _mm_packs_epi16( ka, ka ) );
		}
		cw[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[i]];   /* initverticalw[i] */
		tmp = la; la = lb; lb = tmp;
		{
			__m128i h4 = _mm_max_epi32( _mm256_castsi256_si128( vmax ), _mm256_extracti128_si256( vmax, 1 ) );
			h4 = _mm_max_epi32( h4, _mm_shuffle_epi32( h4, 0x4e ) );
			h4 = _mm_max_epi32( h4, _mm_shuffle_epi32( h4, 0xb1 ) );
			lfill_rowmax( _mm_cvtsi128_si32( h4 ), i, wrow, &maxwm, &endali, &endalj );
		}
	}
	*endi = endali; *endj = endalj; *maxwmpt = maxwm;
}

#else   /* CMAFFT_SIMD_NEON */
static inline __attribute__(( always_inline )) int16x4_t ga_nblock( int j0, const int *pw, int *mv, int *wrow, int *cw, const int *pr,
                                                                     const int *kx, const int *kp, const int *la, int *lb,
                                                                     int32x4_t *cm, int32x4_t *tc, int32x4_t *vmax,
                                                                     uint32x4_t mask, int masked, int32x4_t vpen, int32x4_t vpe,
                                                                     int32x4_t vop, int32x4_t vthr, int32x4_t vneg )
{
	const int32x4_t nmin = vdupq_n_s32( INT_MIN );
	int32x4_t d = vld1q_s32( pw + j0 - 1 ), m = vld1q_s32( mv + j0 );
	int32x4_t u, x, q, hp, mp, tg, wm, kind;
	uint32x4_t hgt, vgt, lgt, stop;

	u = vsubq_s32( d, vld1q_s32( kx + j0 - 1 ) );
	x = vmaxq_s32( u, vextq_s32( nmin, u, 3 ) );
	x = vmaxq_s32( x, vextq_s32( nmin, x, 2 ) );
	x = vmaxq_s32( x, *cm );
	*cm = vdupq_laneq_s32( x, 3 );
	hp = vaddq_s32( x, vld1q_s32( kp + j0 - 1 ) );

	q = vmaxq_s32( vld1q_s32( la + j0 - 1 ), vld1q_s32( pw + j0 - 3 ) );
	q = vmaxq_s32( q, vextq_s32( nmin, q, 3 ) );
	q = vmaxq_s32( q, vextq_s32( nmin, q, 2 ) );
	q = vmaxq_s32( q, *tc );
	*tc = vdupq_laneq_s32( q, 3 );
	tg = vaddq_s32( q, vop );

	hgt = vcgtq_s32( hp, d );
	wm = vmaxq_s32( d, hp );
	mp = vaddq_s32( m, vpen );
	vgt = vcgtq_s32( mp, wm );
	wm = vmaxq_s32( wm, mp );
	lgt = vcgtq_s32( tg, wm );
	wm = vmaxq_s32( wm, tg );
	vst1q_s32( mv + j0, vaddq_s32( vmaxq_s32( m, d ), vpe ) );
	vst1q_s32( lb + j0, vmaxq_s32( vld1q_s32( la + j0 ), d ) );

	vst1q_s32( wrow + j0, wm );
	*vmax = vmaxq_s32( *vmax, masked ? vbslq_s32( mask, wm, vneg ) : wm );

	stop = vcgtq_s32( vthr, wm );
	kind = vandq_s32( vreinterpretq_s32_u32( hgt ), vdupq_n_s32( LK_H ) );
	kind = vbslq_s32( vgt, vdupq_n_s32( LK_V ), kind );
	kind = vbslq_s32( lgt, vdupq_n_s32( GK_L ), kind );
	kind = vbslq_s32( stop, vdupq_n_s32( LK_STOP ), kind );
	wm = vmaxq_s32( wm, vthr );
	vst1q_s32( cw + j0, vaddq_s32( vld1q_s32( pr + j0 ), wm ) );
	return vmovn_s32( kind );
}

static void genaf_rows( const pw_ws *w, lfill *f, const scoring *sc, const char *seq1, const char *seq2,
                        const short slot[256], int *endi, int *endj, int *maxwmpt )
{
	const int lgth1 = f->lgth1, lgth2 = f->lgth2, stride = f->stride, nb = ( lgth2 + 3 ) / 4;
	const int pen = sc->penalty, pe = sc->penalty_ex;
	int i, b, k, maxwm = INT_MIN, endali = 0, endalj = 0;
	int *W = f->W + GA_PAD, *mv = f->mv, *wrow = f->mv + stride, *kx = f->mv + 2*(size_t)stride, *kp = f->mv + 3*(size_t)stride;
	int *la = f->mv + 4*(size_t)stride, *lb = f->mv + 5*(size_t)stride;
	unsigned char *K = f->K;
	const int32x4_t vpen = vdupq_n_s32( pen ), vpe = vdupq_n_s32( pe ), vop = vdupq_n_s32( sc->penalty_OP );
	const int32x4_t vthr = vdupq_n_s32( -sc->offset ), vneg = vdupq_n_s32( LF_NEG );
	uint32x4_t lastmask;
	{
		int nreal = lgth2 - ( nb - 1 ) * 4, l;
		unsigned int mk[4];
		for( l=0; l<4; l++ ) mk[l] = l < nreal ? 0xffffffffu : 0;
		lastmask = vld1q_u32( mk );
	}
	for( k=0; k<stride; k++ ) { kx[k] = k * pe; kp[k] = k * pe + pen; }

	for( i=1; i<=lgth1; i++ )
	{
		const int *pw = W + (size_t)( i-1 ) * stride;
		int *cw = W + (size_t)i * stride, *tmp;
		unsigned char *ck = K + (size_t)i * stride;
		const int *pr = f->prof + (size_t)slot[(unsigned char)seq1[i]] * stride;
		int32x4_t vmax = vneg, cm = vdupq_n_s32( INT_MIN ), tc = vdupq_n_s32( pw[0] );

		for( b=0; b+2<nb; b+=2 )
		{
			int16x4_t ka = ga_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, 0, vpen, vpe, vop, vthr, vneg );
			int16x4_t kb = ga_nblock( 5 + 4*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, 0, vpen, vpe, vop, vthr, vneg );
			vst1_u8( ck + 1 + 4*b, vreinterpret_u8_s8( vmovn_s16( vcombine_s16( ka, kb ) ) ) );
		}
		for( ; b<nb; b++ )
		{
			int16x4_t ka = ga_nblock( 1 + 4*b, pw, mv, wrow, cw, pr, kx, kp, la, lb, &cm, &tc, &vmax, lastmask, b == nb-1, vpen, vpe, vop, vthr, vneg );
			uint32_t k4 = vget_lane_u32( vreinterpret_u32_s8( vmovn_s16( vcombine_s16( ka, ka ) ) ), 0 );
			memcpy( ck + 1 + 4*b, &k4, 4 );
		}
		cw[0] = w->amino_int[(unsigned char)seq2[0]][(unsigned char)seq1[i]];
		tmp = la; la = lb; lb = tmp;
		lfill_rowmax( vmaxvq_s32( vmax ), i, wrow, &maxwm, &endali, &endalj );
	}
	*endi = endali; *endj = endalj; *maxwmpt = maxwm;
}
#endif

/* genaf_align_plain's (ijpi, ijpj) at cell (i, j), i, j >= 1, not a stop */
static void genaf_origin( const pw_ws *w, const lfill *f, const scoring *sc, const char *seq1, const char *seq2,
                          int i, int j, int *oi, int *oj )
{
	const int stride = f->stride, pe = f->pen_ex;
	const int *W = f->W + GA_PAD, *pw = W + (size_t)( i-1 ) * stride;
	switch( f->K[(size_t)i*stride+j] )
	{
		case LK_DIAG: *oi = i-1; *oj = j-1; return;
		case LK_H:
		{
			int jj, mi = pw[0], mpi = 0;
			for( jj=1; jj<j; jj++ )
			{
				if( pw[jj-1] > mi ) { mi = pw[jj-1]; mpi = jj-1; }
				mi += pe;
			}
			*oi = i-1; *oj = mpi;
			return;
		}
		case LK_V:
		{
			int r, m = j == 1 ? f->w0raw : W[j-1], mp = 0;
			for( r=1; r<i; r++ )
			{
				int pv = W[(size_t)(r-1)*stride+j-1];
				if( pv > m ) { m = pv; mp = r-1; }
				m += pe;
			}
			*oi = mp; *oj = j-1;
			return;
		}
		default:
		{
			/* tbk's value, from the cell: W = tbk + penalty_OP + score */
			int sc_ij = j < f->lgth2 ? w->amino_int[(unsigned char)seq1[i]][(unsigned char)seq2[j]] : 0;
			int v = W[(size_t)i*stride+j] - sc_ij - sc->penalty_OP;
			int t, tmax = j >= 3 ? j-3 : 0, a = INT_MAX, ta = -1, r, rmax = i >= 2 ? i-2 : 0, lim, bc = -1, br = -1;
			/* Mi: the first column t of row i-1 with the value, a candidate
			 * from step max(1, t+2) on */
			for( t=0; t<=tmax; t++ ) if( pw[t] == v ) { ta = t; a = t ? t+2 : 1; break; }
			/* largeM[c+1], a candidate at step c+1: before a (Mi first at
			 * equal steps) */
			lim = a == INT_MAX ? j-2 : ( a-2 < j-2 ? a-2 : j-2 );
			for( r=0; r<=rmax && lim >= 0; r++ )
			{
				const int *row = W + (size_t)r * stride;
				int c;
				if( r == 0 && ( f->w0raw == v || row[0] == v ) ) { bc = 0; br = 0; break; }
				for( c=0; c<=lim; c++ ) if( row[c] == v ) { bc = c; br = r; lim = c-1; break; }
			}
			if( bc >= 0 ) { *oi = br; *oj = bc; return; }
			if( ta < 0 ) { fprintf( stderr, "genaf_origin: no origin at %d %d\n", i, j ); exit( 1 ); }
			*oi = i-1; *oj = ta;
			return;
		}
	}
}

static double genaf_simd( pw_ws *w, const scoring *sc, char *seq1, char *seq2, int alloclen, int *off1pt, int *off2pt )
{
	short slot[256];
	lfill *f;
	int endali, endalj, maxwm, lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	int iin, jin, ifi = 0, jfi = 0, l, k, limk = lgth1 + lgth2, resultlen;
	char *p1, *p2;
	if( !w->lf ) w->lf = xcalloc( 1, sizeof( lfill ) );
	f = w->lf;
	genaf_prep( w, f, sc, seq1, seq2, slot );
	genaf_rows( w, f, sc, seq1, seq2, slot, &endali, &endalj, &maxwm );
#define GA_STOP( a, b ) ( (a) == 0 || (b) == 0 || f->K[(size_t)(a)*f->stride+(b)] == LK_STOP )
	if( GA_STOP( endali, endalj ) )
	{
		seq1[0] = 0; seq2[0] = 0;
		*off1pt = *off2pt = 0;
		return 0.0;
	}
	/* gentracking */
	f->tb = grow_buf( f->tb, &f->capT, 2 * (size_t)( lgth1 + lgth2 + 1 ) );
	p1 = f->tb + lgth1 + lgth2; *p1 = 0;
	p2 = f->tb + 2 * ( lgth1 + lgth2 ) + 1; *p2 = 0;
	iin = endali; jin = endalj;
	for( k=0; k<=limk; k++ )
	{
		genaf_origin( w, f, sc, seq1, seq2, iin, jin, &ifi, &jfi );
		l = iin - ifi;
		while( --l ) { *--p1 = seq1[ifi+l]; *--p2 = '-'; k++; }
		l = jin - jfi;
		while( --l ) { *--p1 = '-'; *--p2 = seq2[jfi+l]; k++; }
		*--p1 = seq1[ifi];
		*--p2 = seq2[jfi];
		if( GA_STOP( ifi, jfi ) ) break;
		k++;
		iin = ifi; jin = jfi;
	}
#undef GA_STOP
	*off1pt = ifi;
	*off2pt = jfi;
	resultlen = (int)strlen( p1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	memmove( seq1, p1, (size_t)resultlen + 1 );
	strcpy( seq2, p2 );
	return (double)maxwm;
}
#endif

/* genL__align11, on the vector fill where it applies */
static double genaf_align( pw_ws *w, const scoring *sc, char *seq1, char *seq2, int alloclen, int *off1pt, int *off2pt )
{
#ifdef LFILL_SIMD
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	if( cmafft_simd() && genaf_ok( w, sc, lgth1, lgth2 ) )
	{
		double score, s2;
		int o1, o2;
		char *c1 = NULL, *c2 = NULL;
		if( lfill_check() )
		{
			c1 = xcalloc( (size_t)alloclen + lgth1 + lgth2 + 2, 1 ); strcpy( c1, seq1 );
			c2 = xcalloc( (size_t)alloclen + lgth1 + lgth2 + 2, 1 ); strcpy( c2, seq2 );
		}
		score = genaf_simd( w, sc, seq1, seq2, alloclen, off1pt, off2pt );
		if( c1 )
		{
			s2 = genaf_align_plain( w, sc, c1, c2, alloclen, &o1, &o2 );
			if( s2 != score || strcmp( c1, seq1 ) || strcmp( c2, seq2 ) || o1 != *off1pt || o2 != *off2pt )
			{
				fprintf( stderr, "GENAF %d x %d: score %.1f vs %.1f, off %d %d vs %d %d, %s\n", lgth1, lgth2, score, s2,
				         *off1pt, *off2pt, o1, o2, strcmp( c1, seq1 ) || strcmp( c2, seq2 ) ? "alignment differs" : "alignment same" );
				exit( 1 );
			}
			free( c1 ); free( c2 );
		}
		return score;
	}
#endif
	return genaf_align_plain( w, sc, seq1, seq2, alloclen, off1pt, off2pt );
}

/* ---- global alignment score (G__align11_noalign) ------------------------- */

static double global_noalign( pw_ws *w, int penal, int penal_ex, const char *seq1, const char *seq2 )
{
	int i, j, lasti, lgth1, lgth2;
	double wm = 0.0, g, mi, *m, *currentw, *previousw, *wtmp, *mjpt, *prept, *curpt;
	double fpenalty = (double)penal, fpenalty_ex = (double)penal_ex, fpenalty_ex_i;

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	pw_grow( w, lgth1, lgth2, 0 );
	m = w->m;
	currentw = w->w1;
	previousw = w->w2;

	match_calc_mtx( w->amino_dyn, w->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	for( i=1; i<lgth1+1; i++ ) w->initverticalw[i] += fpenalty;
	for( j=1; j<lgth2+1; j++ ) currentw[j] += fpenalty;
	for( j=1; j<lgth2+1; ++j ) m[j] = currentw[j-1];
	if( lgth2 == 0 )
		w->lastverticalw[0] = 0.0;
	else
		w->lastverticalw[0] = currentw[lgth2-1];

	lasti = lgth1+1;
	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[0] = w->initverticalw[i-1];
		match_calc_mtx( w->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = w->initverticalw[i];
		mi = previousw[0];
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		fpenalty_ex_i = ( i < lgth1 ) ? fpenalty_ex : 0.0;
		for( j=1; j<lgth2+1; j++ )
		{
			wm = *prept;
			if( ( g = mi + fpenalty ) > wm ) wm = g;
			if( ( g = *prept ) > mi ) mi = g;
			mi += fpenalty_ex_i;
			if( ( g = *mjpt + fpenalty ) > wm ) wm = g;
			if( ( g = *prept ) > *mjpt ) *mjpt = g;
			if( j < lgth2 ) m[j] += fpenalty_ex;
			*curpt++ += wm;
			mjpt++;
			prept++;
		}
		w->lastverticalw[i] = currentw[lgth2-1];
	}
	return wm;
}

double pairwise_global_score( pairwise_ws *w, int penal, int penal_ex, const char *seq1, const char *seq2 )
{
	return global_noalign( w, penal, penal_ex, seq1, seq2 );
}

/* ---- all pairs ----------------------------------------------------------- */

static double score2dist( double pscore, double selfscore1, double selfscore2 )
{
	double val, bunbo;
	if( ( bunbo = selfscore1 < selfscore2 ? selfscore1 : selfscore2 ) == 0.0 )
		val = 2.0;
	else if( bunbo < pscore )
		val = 0.0;
	else
		val = ( 1.0 - pscore / bunbo ) * 2.0;
	return val;
}

static int removex( char *d, const char *m )
{
	int val = 0;
	while( *m != 0 )
	{
		if( *m == 'X' || *m == 'x' )
		{
			m++;
			val++;
		}
		else
			*d++ = *m++;
	}
	*d = 0;
	return val;
}

/* ---- all pairs ----------------------------------------------------------- */

/* scratch memory of one thread */
typedef struct {
	pw_ws w;
	dp_workspace *ws;
	char *aseq0, *aseq1, *dumseq1, *dumseq2;
	double dynmtx[26][26];   /* --unalignlevel */
} pw_thread;

typedef struct {
	const pairwise_opts *o;
	const scoring *sc;
	enum pairwise_alg alg;
	int nseq, norg, alloclen, rect;   /* rect: pairs i < norg <= j, rectangular tables */
	char **bseq, **dseq;
	int *thereisxineachseq;
	double *selfscore;
	hdist **dist;          /* half matrix (pairwise_all) */
	double **rdist;        /* or rectangular (pairwise_add) */
	localhom **lh;
	pw_thread *th;
	int *rep;              /* first sequence with the same residues, or NULL */
} pw_ctx;

/* the preprocessing of pairlocalalign: ungapped copies, and copies
 * without X for BLOSUM protein matrices (scores), self scores */
static void pw_ctx_init( pw_ctx *c, const pairwise_opts *o, const scoring *sc, int nseq, char **seqin )
{
	int i, nlenmax = 0;
	memset( c, 0, sizeof *c );
	c->o = o;
	c->sc = sc;
	c->alg = o->alg;
	c->nseq = nseq;
	for( i=0; i<nseq; i++ )
	{
		int l = (int)strlen( seqin[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	c->alloclen = nlenmax*2;
	c->thereisxineachseq = xcalloc( nseq, sizeof( int ) );
	c->bseq = xcalloc( nseq, sizeof( char * ) );
	c->dseq = xcalloc( nseq, sizeof( char * ) );
	c->selfscore = xcalloc( nseq, sizeof( double ) );
	for( i=0; i<nseq; i++ )
	{
		const char *p;
		char *q;
		c->bseq[i] = xcalloc( c->alloclen+10, 1 );
		c->dseq[i] = xcalloc( c->alloclen+10, 1 );
		for( p=seqin[i], q=c->bseq[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;
		*q = 0;
		if( sc->seqtype == 'p' && sc->scoremtx == 1 && sc->nblosum > 0 )   /* not --aamatrix */
			c->thereisxineachseq[i] = removex( c->dseq[i], c->bseq[i] );
		else
		{
			strcpy( c->dseq[i], c->bseq[i] );
			c->thereisxineachseq[i] = 0;
		}
	}
}

static void pw_ctx_selfscores( pw_ctx *c )
{
	int i;
	for( i=0; i<c->nseq; i++ )
	{
		const char *pt;
		double pscore = 0.0;
		for( pt=c->bseq[i]; *pt; pt++ )
			pscore += c->sc->amino_dis[(unsigned char)*pt][(unsigned char)*pt];
		c->selfscore[i] = pscore;
	}
}

static void pw_ctx_threads( pw_ctx *c, int nthreads, int needws )
{
	int t;
	c->th = xcalloc( nthreads, sizeof( pw_thread ) );
	for( t=0; t<nthreads; t++ )
	{
		pw_thread *th = c->th + t;
		pw_set_matrix( &th->w, c->sc, (double (*)[26])c->sc->n_dis_consweight_multi );
		if( needws ) th->ws = dp_workspace_new();
		th->aseq0 = xcalloc( c->alloclen+10, 1 );
		th->aseq1 = xcalloc( c->alloclen+10, 1 );
		if( c->alg == PAIRWISE_GENAF )
		{
			th->dumseq1 = xcalloc( c->alloclen+10, 1 );
			th->dumseq2 = xcalloc( c->alloclen+10, 1 );
		}
	}
}

static void pw_ctx_free( pw_ctx *c, int nthreads )
{
	int i, t;
	for( t=0; t<nthreads; t++ )
	{
		pw_thread *th = c->th + t;
		free( th->aseq0 ); free( th->aseq1 ); free( th->dumseq1 ); free( th->dumseq2 );
		pw_ws_free( &th->w );
		if( th->ws ) dp_workspace_free( th->ws );
	}
	free( c->th );
	for( i=0; i<c->nseq; i++ ) { free( c->bseq[i] ); free( c->dseq[i] ); }
	free( c->bseq ); free( c->dseq );
	free( c->selfscore );
	free( c->thereisxineachseq );
}

/* one pair: distance, and the blocks into *lhpt */
static double pw_pair( pw_ctx *c, pw_thread *t, int i, int j, localhom *lhpt )
{
	const pairwise_opts *o = c->o;
	const scoring *sc = c->sc;
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	char *aseq0 = t->aseq0, *aseq1 = t->aseq1;
	int off1, off2, dum1, dum2, thereisx;
	double pscore = 0.0;

	if( c->bseq[i][0] == 0 || c->bseq[j][0] == 0 ) return 3.0;
	strcpy( aseq0, c->bseq[i] );
	strcpy( aseq1, c->bseq[j] );
	thereisx = c->thereisxineachseq[i] + c->thereisxineachseq[j];
	off1 = off2 = 0;

	switch( c->alg )
	{
		case PAIRWISE_GLOBAL:
			if( o->naivescore )
			{
				global_align11( &t->w, t->ws, sc, dyn, aseq0, aseq1, c->alloclen, o->outgap );
				pscore = sp_pairscore( sc, aseq0, aseq1, 0 );
			}
			else if( o->store_localhom )
			{
				pscore = global_align11( &t->w, t->ws, sc, dyn, aseq0, aseq1, c->alloclen, o->outgap );
				if( thereisx ) pscore = global_noalign( &t->w, sc->penalty, sc->penalty_ex, c->dseq[i], c->dseq[j] );
				if( o->specificity > 0.0 )
				{
					/* the constraints come from an alignment with a lowered
					 * matrix; the distance stays */
					double d = score2dist( pscore, c->selfscore[i], c->selfscore[j] );
					if( scoring_dist2offset( o->specificity, d ) < 0.0 )
					{
						scoring_dynamic_matrix( sc, o->specificity, 0.5 * d, t->dynmtx );
						strcpy( aseq0, c->bseq[i] );
						strcpy( aseq1, c->bseq[j] );
						dp_align11( t->ws, sc, t->dynmtx, aseq0, aseq1, c->alloclen, o->outgap, o->outgap, '-' );
					}
				}
			}
			else
				pscore = global_noalign( &t->w, sc->penalty, sc->penalty_ex, c->dseq[i], c->dseq[j] );
			off1 = off2 = 0;
			break;
		case PAIRWISE_GENAF:
			if( o->naivescore )
			{
				genaf_align( &t->w, sc, aseq0, aseq1, c->alloclen, &off1, &off2 );
				pscore = sp_pairscore( sc, aseq0, aseq1, 0 );
			}
			else
			{
				pscore = genaf_align( &t->w, sc, aseq0, aseq1, c->alloclen, &off1, &off2 );
				if( thereisx )
				{
					strcpy( t->dumseq1, c->dseq[i] );
					strcpy( t->dumseq2, c->dseq[j] );
					pscore = genaf_align( &t->w, sc, t->dumseq1, t->dumseq2, c->alloclen, &dum1, &dum2 );
				}
			}
			break;
		case PAIRWISE_LOCAL:
		default:
			if( o->naivescore )
			{
				local_align( &t->w, sc, 0.0, aseq0, aseq1, c->alloclen, &off1, &off2 );
				pscore = sp_pairscore( sc, aseq0, aseq1, 0 );
			}
			else if( o->store_localhom )
			{
				pscore = local_align( &t->w, sc, 0.0, aseq0, aseq1, c->alloclen, &off1, &off2 );
				if( thereisx ) pscore = local_noalign( &t->w, sc, c->dseq[i], c->dseq[j] );
			}
			else
				pscore = local_noalign( &t->w, sc, c->dseq[i], c->dseq[j] );
			break;
	}

	if( aseq0[0] != 0 && aseq1[0] != 0 )
	{
		if( o->store_localhom )
			lh_put( sc, aseq0, aseq1, lhpt, off1, off2, 'h' );
		return score2dist( pscore, c->selfscore[i], c->selfscore[j] );
	}
	return 2.0;
}

/* pair (i, j) of pairwise_all repeats the earlier pair (rep i, rep j):
 * the same residues in the same order give the same alignment */
static int pw_copied( const pw_ctx *c, int i, int j )
{
	return c->rep && c->rep[i] < c->rep[j] && ( c->rep[i] != i || c->rep[j] != j );
}

typedef struct { const char *s; int i; } seq_idx;

static int cmp_seqidx( const void *a, const void *b )
{
	const seq_idx *x = a, *y = b;
	int r = strcmp( x->s, y->s );
	if( r ) return r;
	return ( x->i > y->i ) - ( x->i < y->i );
}

/* rep[i]: the first sequence equal to sequence i; NULL if all differ */
static int *pw_find_repeats( char **bseq, int n )
{
	seq_idx *v = xcalloc( n, sizeof( seq_idx ) );
	int *rep = xcalloc( n, sizeof( int ) ), i, ndup = 0;
	for( i=0; i<n; i++ ) { v[i].s = bseq[i]; v[i].i = i; }
	qsort( v, n, sizeof( seq_idx ), cmp_seqidx );
	for( i=0; i<n; i++ )
	{
		if( i > 0 && !strcmp( v[i].s, v[i-1].s ) ) { rep[v[i].i] = rep[v[i-1].i]; ndup++; }
		else rep[v[i].i] = v[i].i;
	}
	free( v );
	if( !ndup ) { free( rep ); return NULL; }
	return rep;
}

static void lh_copy_pair( localhom *dst, const localhom *src )
{
	localhom *d = dst;
	const localhom *s = src;
	*dst = *src;
	dst->next = NULL;
	if( src->last == src ) dst->last = dst;
	for( s=src->next; s; s=s->next )
	{
		d->next = xcalloc( 1, sizeof( localhom ) );
		d = d->next;
		*d = *s;
		d->next = NULL;
		if( src->last == s ) dst->last = d;
	}
}

static void pw_copy_row( void *vctx, int tid, int i )
{
	pw_ctx *c = vctx;
	int j;
	(void)tid;
	for( j=i+1; j<c->nseq; j++ )
	{
		int si, sj;
		if( !pw_copied( c, i, j ) ) continue;
		si = c->rep[i]; sj = c->rep[j];
		c->dist[i][j-i] = c->dist[si][sj-si];
		if( c->lh ) lh_copy_pair( c->lh[i]+j-i, c->lh[si]+sj-si );
	}
}

static void pw_row( void *vctx, int tid, int i )
{
	pw_ctx *c = vctx;
	int j, j0 = c->rect ? c->norg : i+1, base = c->rect ? c->norg : i;
	fprintf( stderr, "% 5d / %d\r", i, c->nseq );
	for( j=j0; j<c->nseq; j++ )
	{
		if( !c->rect && pw_copied( c, i, j ) ) continue;
		double d = pw_pair( c, c->th + tid, i, j, c->lh ? c->lh[i]+j-base : NULL );
		if( c->rect ) c->rdist[i][j-base] = d;
		else c->dist[i][j-base] = d;
	}
}

/* pairlocalalign -Y (alg 'Y', nadd > 0): local alignment of every existing
 * sequence i < nseq-nadd with every added one j; dist[i][j-norg] and
 * lh[i][j-norg] (rectangular tables). */
void pairwise_add( const pairwise_opts *o, const scoring *sc, int nseq, int nadd, char **seqin,
                   double **dist, localhom **lh )
{
	pw_ctx c;
	int nthreads = par_nthreads( o->nthreads );
	pw_ctx_init( &c, o, sc, nseq, seqin );
	c.alg = PAIRWISE_LOCAL;
	c.rect = 1;
	c.norg = nseq - nadd;
	c.rdist = dist;
	c.lh = lh;
	pw_ctx_selfscores( &c );
	pw_ctx_threads( &c, nthreads, 0 );
	par_for( nthreads, c.norg, pw_row, &c );
	pw_ctx_free( &c, nthreads );
}

void pairwise_all( const pairwise_opts *o, const scoring *sc, int nseq, char **seqin, hdist **dist, localhom **lh )
{
	pw_ctx c;
	int nthreads = par_nthreads( o->nthreads );
	pw_ctx_init( &c, o, sc, nseq, seqin );
	c.dist = dist;
	c.lh = lh;
	fprintf( stderr, "All-to-all alignment.\n" );
	pw_ctx_selfscores( &c );
	pw_ctx_threads( &c, nthreads, 1 );
	c.rep = pw_find_repeats( c.bseq, nseq );
	par_for( nthreads, nseq-1, pw_row, &c );
	if( c.rep ) par_for( nthreads, nseq-1, pw_copy_row, &c );
	free( c.rep );
	pw_ctx_free( &c, nthreads );
}
