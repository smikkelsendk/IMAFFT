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
} pw_ws;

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
	if( getenv( "CMAFFT_NOINTDP" ) ) return;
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

static void ltracking( const char *seq1, const char *seq2, char **r1, char **r2, char *mseq1, char *mseq2,
                       int **ijp, int *off1pt, int *off2pt, int endi, int endj, int localstop )
{
	int i, j, l, iin, jin, k, limk, ifi = 0, jfi = 0;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 );
	char *p1, *p2;

	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = localstop;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = localstop;

	p1 = mseq1 + lgth1+lgth2; *p1 = 0;
	p2 = mseq2 + lgth1+lgth2; *p2 = 0;
	iin = endi; jin = endj;
	limk = lgth1+lgth2;
	for( k=0; k<=limk; k++ )
	{
		if( ijp[iin][jin] < 0 )
		{
			ifi = iin-1; jfi = jin+ijp[iin][jin];
		}
		else if( ijp[iin][jin] > 0 )
		{
			ifi = iin-ijp[iin][jin]; jfi = jin-1;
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
		if( ijp[ifi][jfi] == localstop ) break;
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
static int local_align_int( pw_ws *w, const scoring *sc, double scoreoffset, const char *seq1, const char *seq2,
                            int *endi, int *endj, double *maxwmpt )
{
	int i, j, lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 ), localstop;
	double dthr = -sc->offset + scoreoffset * 600;
	int thr, pen = sc->penalty, pen_ex = sc->penalty_ex, maxwm = 0, endali = 0, endalj = 0, first = 1;
	int *cur, *prev, *init, *m, *mp, **ijp;
	long long bound;

	if( !w->amino_int ) return 0;
	if( !( dthr >= -1e6 && dthr <= 1e6 ) || dthr != (double)(int)dthr ) return 0;
	thr = (int)dthr;
	/* every cell is a sum of at most lgth1+lgth2+2 terms, each bounded below */
	bound = (long long)( lgth1 + lgth2 + 2 ) * ( w->maxabs + abs( pen ) + abs( pen_ex ) + abs( thr ) );
	if( bound >= ( 1LL << 29 ) ) return 0;   /* also keeps cells above upstream's -999999999.9 */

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

	if( sc->trywarp ) { fprintf( stderr, "imafft: shift penalty is not supported with --localpair\n" ); exit( 1 ); }

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	pw_grow( w, lgth1, lgth2, 1 );
	ijp = w->ijpi;
	m = w->m; mp = w->mp;

	if( sc->offset == (int)sc->offset && local_align_int( w, sc, scoreoffset, seq1, seq2, &endali, &endalj, &maxwm ) )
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
	if( ijp[endali][endalj] == localstop )
	{
		seq1[0] = 0;
		seq2[0] = 0;
		*off1pt = *off2pt = 0;
		fprintf( stderr, "maxwm <- 0.0 \n" );
		return 0.0;
	}

	ltracking( seq1, seq2, &r1, &r2, w->mseq1, w->mseq2, ijp, off1pt, off2pt, endali, endalj, localstop );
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

static double genaf_align( pw_ws *w, const scoring *sc, char *seq1, char *seq2, int alloclen, int *off1pt, int *off2pt )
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
				dp_align11( t->ws, sc, dyn, aseq0, aseq1, c->alloclen, o->outgap, o->outgap, '-' );
				pscore = sp_pairscore( sc, aseq0, aseq1, 0 );
			}
			else if( o->store_localhom )
			{
				pscore = dp_align11( t->ws, sc, dyn, aseq0, aseq1, c->alloclen, o->outgap, o->outgap, '-' );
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

static int cmp_seqidx( const void *a, const void *b )
{
	const char *const *x = a, *const *y = b;
	int r = strcmp( x[0], y[0] );
	if( r ) return r;
	return x[1] < y[1] ? -1 : x[1] > y[1];
}

static int *pw_find_repeats( char **bseq, int n )
{
	const char **v = xcalloc( (size_t)n * 2, sizeof( char * ) );
	int *rep = xcalloc( n, sizeof( int ) ), i, ndup = 0;
	for( i=0; i<n; i++ ) { v[2*i] = bseq[i]; v[2*i+1] = (const char *)(size_t)i; }
	/* the index rides in the pointer slot: compare it as an integer */
	qsort( v, n, 2 * sizeof( char * ), cmp_seqidx );
	for( i=0; i<n; i++ )
	{
		int me = (int)(size_t)v[2*i+1];
		if( i > 0 && !strcmp( v[2*i], v[2*i-2] ) ) { rep[me] = rep[(int)(size_t)v[2*i-1]]; ndup++; }
		else rep[me] = me;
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
	if( !getenv( "CMAFFT_NODUP" ) ) c.rep = pw_find_repeats( c.bseq, nseq );
	par_for( nthreads, nseq-1, pw_row, &c );
	if( c.rep ) par_for( nthreads, nseq-1, pw_copy_row, &c );
	free( c.rep );
	pw_ctx_free( &c, nthreads );
}
