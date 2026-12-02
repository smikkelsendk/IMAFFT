/* msalign: linear-memory profile-profile alignment (MAFFT's MSalignmm).
 *
 * Divide and conquer: a forward pass to the middle row and a backward pass
 * from the end find where the optimal path crosses the middle; both halves
 * are aligned recursively, and blocks shorter than DPTANNI are aligned with
 * a plain quadratic-memory DP.  Used for sequences longer than 30,000.
 *
 * Port of MSalignmm, MSalignmm_rec and MSalignmm_tanni (MSalignmm.c),
 * keeping upstream's floating point order.  Upstream builds the merged
 * gap-opening/closing profiles from local buffers that stay zero when a
 * child profile comes from the cache; cmafft uses the child's actual
 * values (upstream's way under CMAFFT_UPSTREAM_QUIRKS).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "dpalign.h"
#include "dpalign_ws.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DPTANNI 100

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static double **alloc_rows( int n, int len )
{
	int i;
	double **m = xcalloc( n + 1, sizeof( double * ) );
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, sizeof( double ) );
	return m;
}

static int **alloc_irows( int n, int len )
{
	int i, **m = xcalloc( n + 1, sizeof( int * ) );
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, sizeof( int ) );
	return m;
}

static void free_rows( void **m )
{
	int i;
	if( !m ) return;
	for( i=0; m[i]; i++ ) free( m[i] );
	free( m );
}

typedef struct {
	const scoring *sc;
	double (*dyn)[26];
	char gapchar;
	int icyc, jcyc;
	char **seq1, **seq2;
	double **cpmx1, **cpmx2;
	double *ogcp1, *fgcp1, *ogcp2, *fgcp2, *gapfreq1, *gapfreq2;
	int fulllen1, fulllen2;
	int headgp, tailgp;
	double headgapfreq1_g, headgapfreq2_g;
} ms_ctx;

/* match[j] for column i1 of profile 1 against columns start2.. of profile 2 */
static void match_calc_alphabet_seq( const ms_ctx *c, double *match, double **cpmx1, double **cpmx2, int i1, int start2,
                                     int lgth2, double **doublework, int **intwork, int initialize, double *scarr )
{
	int j, l, p, nalphabets = c->sc->nalphabets;
	double *matchpt, *cpmxpdpt;
	int *cpmxpdnpt;

	if( initialize )
	{
		for( j=0, p=start2; j<lgth2; j++, p++ )
		{
			int count = 0;
			for( l=0; l<nalphabets; l++ )
			{
				if( cpmx2[l][p] )
				{
					doublework[j][count] = cpmx2[l][p];
					intwork[j][count] = l;
					count++;
				}
			}
			intwork[j][count] = -1;
		}
	}
	for( l=0; l<nalphabets; l++ )
	{
		scarr[l] = 0.0;
		for( j=0; j<nalphabets; j++ ) scarr[l] += c->dyn[j][l] * cpmx1[j][i1];
	}
	matchpt = match;
	for( j=0; j<lgth2; j++ )
	{
		*matchpt = 0.0;
		cpmxpdnpt = intwork[j];
		cpmxpdpt = doublework[j];
		while( *cpmxpdnpt > -1 ) *matchpt += scarr[*cpmxpdnpt++] * *cpmxpdpt++;
		matchpt++;
	}
}

static void traceback_ms( const ms_ctx *c, double *lasthorizontalw, double *lastverticalw, char **mseq1, char **mseq2,
                          int **ijp, int ist, int ien, int jst, int jen, char *gt1bk, char *gt2bk, char **gt1, char **gt2 )
{
	int i, j, l, iin, jin, ifi, jfi, k, klim;
	int lgth1 = ien-ist+1, lgth2 = jen-jst+1;
	char *gaptable1 = gt1bk + lgth1+lgth2, *gaptable2 = gt2bk + lgth1+lgth2;
	double wm;

	*gaptable1 = 0;
	*gaptable2 = 0;
	if( c->tailgp == 1 )
		;
	else if( ien == c->fulllen1-1 || jen == c->fulllen2-1 )
	{
		wm = lastverticalw[0];
		for( i=0; i<lgth1; i++ )
		{
			if( lastverticalw[i] >= wm )
			{
				wm = lastverticalw[i];
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		for( j=0; j<lgth2; j++ )
		{
			if( lasthorizontalw[j] >= wm )
			{
				wm = lasthorizontalw[j];
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
	}
	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = i + 1;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = -( j + 1 );

	iin = lgth1; jin = lgth2;
	klim = lgth1+lgth2;
	for( k=0; k<=klim; k++ )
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
		while( --l )
		{
			*--gaptable1 = 'o';
			*--gaptable2 = '-';
			k++;
		}
		l = jin - jfi;
		while( --l )
		{
			*--gaptable1 = '-';
			*--gaptable2 = 'o';
			k++;
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--gaptable1 = 'o';
		*--gaptable2 = 'o';
		k++;
		iin = ifi; jin = jfi;
	}

	klim = (int)( gt1bk + lgth1+lgth2 - gaptable1 );
	if( strchr( gaptable1, '-' ) )
		for( i=0; i<c->icyc; i++ ) dpu_gapireru( mseq1[i], c->seq1[i]+ist, gaptable1, c->gapchar );
	else
		for( i=0; i<c->icyc; i++ )
		{
			strncpy( mseq1[i], c->seq1[i]+ist, klim );
			mseq1[i][klim] = 0;
		}
	if( strchr( gaptable2, '-' ) )
		for( j=0; j<c->jcyc; j++ ) dpu_gapireru( mseq2[j], c->seq2[j]+jst, gaptable2, c->gapchar );
	else
		for( j=0; j<c->jcyc; j++ )
		{
			strncpy( mseq2[j], c->seq2[j]+jst, klim );
			mseq2[j][klim] = 0;
		}
	*gt1 = gaptable1;
	*gt2 = gaptable2;
}

/* quadratic DP for a small block (MSalignmm_tanni) */
static double align_block( const ms_ctx *c, int ist, int ien, int jst, int jen, char **mseq1, char **mseq2, char *mgt1, char *mgt2 )
{
	int i, j, ll1, ll2, lasti, lastj, lgth1, lgth2, mpi, nalphabets = c->sc->nalphabets;
	double wm = 0.0, g, mi, *currentw, *previousw, *wtmp, *mjpt, *prept, *curpt, *m;
	double *w1, *w2, *initverticalw, *lastverticalw, **doublework, *scarr;
	int *ijppt, *mpjpt, *mp, **ijp, **intwork;
	double *ogcp1 = c->ogcp1 + ist, *fgcp1 = c->fgcp1 + ist, *ogcp2 = c->ogcp2 + jst, *fgcp2 = c->fgcp2 + jst;
	double *gapfreq1f = c->gapfreq1 + ist, *gapfreq2f = c->gapfreq2 + jst;
	double headgapfreq1 = ist > 0 ? gapfreq1f[-1] : c->headgapfreq1_g;
	double headgapfreq2 = jst > 0 ? gapfreq2f[-1] : c->headgapfreq2_g;
	char *gt1, *gt1bk, *gt2, *gt2bk;

	lgth1 = ien-ist+1;
	lgth2 = jen-jst+1;
	ll1 = lgth1 + 100;
	ll2 = lgth2 + 100;
	w1 = xcalloc( ll2+2, sizeof( double ) );
	w2 = xcalloc( ll2+2, sizeof( double ) );
	initverticalw = xcalloc( ll1+2, sizeof( double ) );
	lastverticalw = xcalloc( ll1+2, sizeof( double ) );
	m = xcalloc( ll2+2, sizeof( double ) );
	mp = xcalloc( ll2+2, sizeof( int ) );
	doublework = alloc_rows( ( ll1 > ll2 ? ll1 : ll2 )+2, nalphabets+1 );
	intwork = alloc_irows( ( ll1 > ll2 ? ll1 : ll2 )+2, nalphabets+1 );
	ijp = alloc_irows( ll1+1, ll2+1 );
	scarr = xcalloc( nalphabets, sizeof( double ) );

	currentw = w1;
	previousw = w2;

	match_calc_alphabet_seq( c, initverticalw, c->cpmx2, c->cpmx1, jst, ist, lgth1, doublework, intwork, 1, scarr );
	match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist, jst, lgth2, doublework, intwork, 1, scarr );

	if( c->headgp || ist != 0 )
		for( i=1; i<lgth1+1; i++ )
			initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2f[0] );
	if( c->headgp || jst != 0 )
		for( j=1; j<lgth2+1; j++ )
			currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1f[0] );

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2f[j-1]; mp[j] = 0;
	}
	lastverticalw[0] = currentw[lgth2-1];

	if( c->tailgp || jen != c->fulllen2-1 ) lasti = lgth1+1; else lasti = lgth1;

	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[0] = initverticalw[i-1];
		match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist+i, jst, lgth2, doublework, intwork, 0, scarr );
		currentw[0] = initverticalw[i];

		mi = previousw[0] + ogcp2[1] * gapfreq1f[i-1];
		mpi = 0;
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
			g = mi + fgcp2[j-1] * gapfreq1f[i];
			if( g > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
			g = *prept + ogcp2[j] * gapfreq1f[i-1];
			if( g >= mi )
			{
				mi = g;
				mpi = j-1;
			}
			g = *mjpt + fgcp1[i-1] * gapfreq2f[j];
			if( g > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
			g = *prept + ogcp1[i] * gapfreq2f[j-1];
			if( g >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			*curpt += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
			curpt++;
		}
		lastverticalw[i] = currentw[lgth2-1];
	}

	gt1bk = xcalloc( ien-ist+jen-jst+3, 1 );
	gt2bk = xcalloc( ien-ist+jen-jst+3, 1 );
	traceback_ms( c, currentw, lastverticalw, mseq1, mseq2, ijp, ist, ien, jst, jen, gt1bk, gt2bk, &gt1, &gt2 );
	strcpy( mgt1, gt1 );
	strcpy( mgt2, gt2 );

	free( gt1bk ); free( gt2bk );
	free( w1 ); free( w2 ); free( initverticalw ); free( lastverticalw );
	free( m ); free( mp ); free( scarr );
	free_rows( (void **)doublework );
	free_rows( (void **)intwork );
	free_rows( (void **)ijp );
	return wm;
}

/* MSalignmm_rec */
static double align_rec( const ms_ctx *c, int ist, int ien, int jst, int jen, char **mseq1, char **mseq2, char *mgt1, char *mgt2 )
{
	int alnlen, i, j, ll1, ll2, l, len, lasti, lastj, imid, jmid = 0, lgth1, lgth2, mpi;
	int jumpi, jumpj = 0, ijpi, ijpj, firstmp, nalphabets = c->sc->nalphabets;
	double value = 0.0, wm = 0.0, g, mi, maxwm, firstm;
	double *currentw, *previousw, *wtmp, *mjpt, *prept, *curpt, *m, *w1, *w2;
	double *initverticalw, *lastverticalw, **doublework, *midw, *midm, *midn, *scarr;
	int *mpjpt, *mp, **intwork, *jumpforwi, *jumpforwj, *jumpbacki, *jumpbackj;
	char **aseq1, **aseq2, *agt1, *agt2, *gaps;
	double *ogcp1 = c->ogcp1 + ist, *fgcp1 = c->fgcp1 + ist, *ogcp2 = c->ogcp2 + jst, *fgcp2 = c->fgcp2 + jst;
	double *gapfreq1f = c->gapfreq1 + ist, *gapfreq2f = c->gapfreq2 + jst;
	double headgapfreq1 = ist > 0 ? gapfreq1f[-1] : c->headgapfreq1_g;
	double headgapfreq2 = jst > 0 ? gapfreq2f[-1] : c->headgapfreq2_g;

	lgth1 = ien-ist+1;
	lgth2 = jen-jst+1;

	if( lgth2 <= 0 )
	{
		for( i=0; i<c->icyc; i++ )
		{
			strncpy( mseq1[i], c->seq1[i]+ist, lgth1 );
			mseq1[i][lgth1] = 0;
		}
		for( j=0; j<lgth1; j++ ) mseq2[0][j] = c->gapchar;
		mseq2[0][lgth1] = 0;
		for( i=1; i<c->jcyc; i++ ) strcpy( mseq2[i], mseq2[0] );
		for( j=0; j<lgth1; j++ ) mgt1[j] = 'o';
		mgt1[lgth1] = 0;
		for( j=0; j<lgth1; j++ ) mgt2[j] = '-';
		mgt2[lgth1] = 0;
		return 0.0;
	}

	aseq1 = xcalloc( c->icyc, sizeof( char * ) );
	aseq2 = xcalloc( c->jcyc, sizeof( char * ) );
	for( i=0; i<c->icyc; i++ ) aseq1[i] = mseq1[i];
	for( i=0; i<c->jcyc; i++ ) aseq2[i] = mseq2[i];
	agt1 = mgt1;
	agt2 = mgt2;

	if( lgth1 < DPTANNI || lgth2 < DPTANNI )
	{
		value = align_block( c, ist, ien, jst, jen, aseq1, aseq2, agt1, agt2 );
		free( aseq1 );
		free( aseq2 );
		return value;
	}

	ll1 = lgth1 + 100;
	ll2 = lgth2 + 100;
	w1 = xcalloc( ll2+2, sizeof( double ) );
	w2 = xcalloc( ll2+2, sizeof( double ) );
	midw = xcalloc( ll2+2, sizeof( double ) );
	midn = xcalloc( ll2+2, sizeof( double ) );
	midm = xcalloc( ll2+2, sizeof( double ) );
	jumpbacki = xcalloc( ll2+2, sizeof( int ) );
	jumpbackj = xcalloc( ll2+2, sizeof( int ) );
	jumpforwi = xcalloc( ll2+2, sizeof( int ) );
	jumpforwj = xcalloc( ll2+2, sizeof( int ) );
	initverticalw = xcalloc( ll1+2, sizeof( double ) );
	lastverticalw = xcalloc( ll1+2, sizeof( double ) );
	m = xcalloc( ll2+2, sizeof( double ) );
	mp = xcalloc( ll2+2, sizeof( int ) );
	gaps = xcalloc( ( ll1 > ll2 ? ll1 : ll2 ) + 2, 1 );
	doublework = alloc_rows( ( ll1 > ll2 ? ll1 : ll2 )+2, nalphabets );
	intwork = alloc_irows( ( ll1 > ll2 ? ll1 : ll2 )+2, nalphabets );
	scarr = xcalloc( nalphabets, sizeof( double ) );

	currentw = w1;
	previousw = w2;

	match_calc_alphabet_seq( c, initverticalw, c->cpmx2, c->cpmx1, jst, ist, lgth1, doublework, intwork, 1, scarr );
	match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist, jst, lgth2, doublework, intwork, 1, scarr );

	for( i=1; i<lgth1+1; i++ )
		initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2f[0] );
	for( j=1; j<lgth2+1; j++ )
		currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1f[0] );

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2f[j-1];
		mp[j] = 0;
	}
	lastverticalw[0] = currentw[lgth2-1];

	imid = lgth1 * 0.5;
	jumpi = 0;
	lasti = lgth1+1;

	/* forward pass to the middle row */
	for( i=1; i<=imid; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[0] = initverticalw[i-1];
		match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist+i, jst, lgth2, doublework, intwork, 0, scarr );
		currentw[0] = initverticalw[i];

		m[0] = ogcp1[i];
		if( i == imid ) midm[0] = m[0];

		mi = previousw[0] + ogcp2[1] * gapfreq1f[i-1];
		mpi = 0;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		lastj = lgth2+1;
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			g = mi + fgcp2[j-1] * gapfreq1f[i];
			if( g > wm ) wm = g;
			g = *prept + ogcp2[j] * gapfreq1f[i-1];
			if( g >= mi )
			{
				mi = g;
				mpi = j-1;
			}
			g = *mjpt + fgcp1[i-1] * gapfreq2f[j];
			if( g > wm ) wm = g;
			g = *prept + ogcp1[i] * gapfreq2f[j-1];
			if( g >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			*curpt += wm;
			if( i == imid )
			{
				jumpbackj[j] = *mpjpt;
				jumpbacki[j] = mpi;
				midw[j] = *curpt;
				midm[j] = *mjpt;
				midn[j] = mi;
			}
			mjpt++;
			prept++;
			mpjpt++;
			curpt++;
		}
		lastverticalw[i] = currentw[lgth2-1];
	}
	(void)lasti;

	/* backward pass from the end */
	match_calc_alphabet_seq( c, initverticalw, c->cpmx2, c->cpmx1, jst+lgth2-1, ist, lgth1, doublework, intwork, 1, scarr );
	match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist+lgth1-1, jst, lgth2, doublework, intwork, 1, scarr );

	for( i=0; i<lgth1-1; i++ )
		initverticalw[i] += ( fgcp1[lgth1-1] * gapfreq2f[lgth2] + ogcp1[i+1] * gapfreq2f[lgth2-1] );
	for( j=0; j<lgth2-1; j++ )
		currentw[j] += ( fgcp2[lgth2-1] * gapfreq1f[lgth1] + ogcp2[j+1] * gapfreq1f[lgth1-1] );

	for( j=lgth2-1; j>-1; --j )
	{
		m[j] = currentw[j+1] + fgcp1[lgth1-2] * gapfreq2f[j+1];
		mp[j] = lgth1-1;
	}

	firstm = -9999999.9;
	firstmp = lgth1;
	for( i=lgth1-2; i>-1; i-- )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		previousw[lgth2-1] = initverticalw[i+1];
		match_calc_alphabet_seq( c, currentw, c->cpmx1, c->cpmx2, ist+i, jst, lgth2, doublework, intwork, 0, scarr );
		currentw[lgth2-1] = initverticalw[i];

		mi = previousw[lgth2-1] + fgcp2[lgth2-2] * gapfreq1f[i+1];
		mpi = lgth2 - 1;
		mjpt = m + lgth2 - 2;
		prept = previousw + lgth2 - 1;
		curpt = currentw + lgth2 - 2;
		mpjpt = mp + lgth2 - 2;

		for( j=lgth2-2; j>-1; j-- )
		{
			wm = *prept;
			ijpi = i+1;
			ijpj = j+1;

			g = mi + ogcp2[j+1] * gapfreq1f[i];
			if( g > wm )
			{
				wm = g;
				ijpj = mpi;
				ijpi = i+1;
			}
			g = *prept + fgcp2[j] * gapfreq1f[i+1];
			if( g >= mi )
			{
				mi = g;
				mpi = j + 1;
			}
			g = *mjpt + ogcp1[i+1] * gapfreq2f[j];
			if( g > wm )
			{
				wm = g;
				ijpi = *mpjpt;
				ijpj = j+1;
			}
			g = *prept + fgcp1[i] * gapfreq2f[j+1];
			if( g >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i + 1;
			}
			if( i == jumpi || i == imid - 1 )
			{
				jumpforwi[j] = ijpi;
				jumpforwj[j] = ijpj;
			}
			if( i == imid )
			{
				midw[j] += wm;
				midm[j+1] += *mjpt;
			}
			if( i == imid - 1 )
				midn[j] += mi;

			*curpt += wm;
			mjpt--;
			prept--;
			mpjpt--;
			curpt--;
		}

		g = *prept + fgcp1[i];
		if( firstm < g )
		{
			firstm = g;
			firstmp = i + 1;
		}
		if( i == imid ) midm[j+1] += firstm;

		if( i == imid - 1 )
		{
			maxwm = midw[1];
			jmid = 0;
			for( j=2; j<lgth2-1; j++ )
			{
				wm = midw[j];
				if( wm > maxwm )
				{
					jmid = j;
					maxwm = wm;
				}
			}
			for( j=0; j<lgth2+1; j++ )
			{
				wm = midm[j];
				if( wm > maxwm )
				{
					jmid = j;
					maxwm = wm;
				}
			}
			wm = midw[jmid];
			jumpi = imid-1;
			jumpj = jmid-1;
			if( jmid > 0 && midn[jmid-1] > wm )
			{
				jumpi = imid-1;
				jumpj = jumpbacki[jmid];
				wm = midn[jmid-1];
			}
			if( midm[jmid] > wm )
			{
				jumpi = jumpbackj[jmid];
				jumpj = jmid-1;
				wm = midm[jmid];
			}
		}
		if( i == jumpi )
		{
			if( jmid == 0 )
			{
				jumpj = 0; jmid = 1;
				if( imid < firstmp-1 )
				{
					jumpi = firstmp;
					imid = firstmp+1;
				}
			}
			else if( jmid >= lgth2 )
			{
				jumpi = imid-1; jmid = lgth2;
				jumpj = lgth2-1;
			}
			else
			{
				imid = jumpforwi[jumpj];
				jmid = jumpforwj[jumpj];
				if( imid == jumpi ) jumpi = imid-1;
			}
			break;
		}
	}

	free( w1 ); free( w2 ); free( initverticalw ); free( lastverticalw );
	free( midw ); free( midm ); free( midn );
	free( jumpbacki ); free( jumpbackj ); free( jumpforwi ); free( jumpforwj );
	free( m ); free( mp ); free( scarr );
	free_rows( (void **)doublework );
	free_rows( (void **)intwork );

	value = align_rec( c, ist, ist+jumpi, jst, jst+jumpj, aseq1, aseq2, agt1, agt2 );

	len = (int)strlen( mseq1[0] );
	l = jmid - jumpj - 1;
	if( l > 0 )
	{
		for( i=0; i<l; i++ ) gaps[i] = c->gapchar;
		gaps[i] = 0;
		for( i=0; i<c->icyc; i++ )
		{
			strcat( mseq1[i], gaps );
			mseq1[i][len+l] = 0;
		}
		for( j=0; j<c->jcyc; j++ )
		{
			strncat( mseq2[j], c->seq2[j]+jst+jumpj+1, l );
			mseq2[j][len+l] = 0;
		}
		for( i=0, j=len; i<l; i++, j++ ) mgt1[j] = '-';
		mgt1[j] = 0;
		for( i=0, j=len; i<l; i++, j++ ) mgt2[j] = 'o';
		mgt2[j] = 0;
		value += ( ogcp2[jumpj+1] + fgcp2[jmid-1] );
	}
	len = (int)strlen( mseq1[0] );
	l = imid - jumpi - 1;
	if( l > 0 )
	{
		for( i=0; i<l; i++ ) gaps[i] = c->gapchar;
		gaps[i] = 0;
		for( i=0; i<c->icyc; i++ )
		{
			strncat( mseq1[i], c->seq1[i]+ist+jumpi+1, l );
			mseq1[i][len+l] = 0;
		}
		for( j=0; j<c->jcyc; j++ )
		{
			strcat( mseq2[j], gaps );
			mseq2[j][len+l] = 0;
		}
		for( i=0, j=len; i<l; i++, j++ ) mgt1[j] = 'o';
		mgt1[j] = 0;
		for( i=0, j=len; i<l; i++, j++ ) mgt2[j] = '-';
		mgt2[j] = 0;
		value += ( ogcp1[jumpi+1] + fgcp1[imid-1] );
	}

	alnlen = (int)strlen( aseq1[0] );
	for( i=0; i<c->icyc; i++ ) aseq1[i] += alnlen;
	for( i=0; i<c->jcyc; i++ ) aseq2[i] += alnlen;
	agt1 += alnlen;
	agt2 += alnlen;

	value += align_rec( c, ist+imid, ien, jst+jmid, jen, aseq1, aseq2, agt1, agt2 );

	free( gaps );
	free( aseq1 );
	free( aseq2 );
	return value;
}

/* merged-profile cache entries (MSalignmm's versions: rows preallocated) */
static void ms_createcpmxresult( int nalphabets, double **cpmxresult, double eff1, double eff2, double **cpmx1, double **cpmx2,
                                 const char *gaptable1, const char *gaptable2 )
{
	int i, j, p, alen = (int)strlen( gaptable1 );
	for( i=0; i<nalphabets; i++ )
	{
		for( j=0; j<alen; j++ ) cpmxresult[i][j] = 0.0;
		for( j=0, p=0; j<alen; j++ ) if( gaptable1[j] != '-' ) cpmxresult[i][j] += cpmx1[i][p++] * eff1;
		for( j=0, p=0; j<alen; j++ ) if( gaptable2[j] != '-' ) cpmxresult[i][j] += cpmx2[i][p++] * eff2;
	}
}

static void ms_creategapfreqresult( double *gapfresult, double eff1, double eff2, const double *gapf1, const double *gapf2,
                                    const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	for( j=0; j<alen+1; j++ ) gapfresult[j] = 0.0;
	for( j=0, p=0; j<alen+1; j++ ) if( gaptable1[j] != '-' ) gapfresult[j] += gapf1[p++] * eff1;
	for( j=0, p=0; j<alen; j++ ) if( gaptable2[j] != '-' ) gapfresult[j] += gapf2[p++] * eff2;
	gapfresult[j] = 1.0;
}

static void ms_createogresult( double *gapfresult, double eff1, double eff2, const double *ori1, const double *ori2,
                               const double *gf1, const double *gf2, const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	for( j=0; j<alen; j++ ) gapfresult[j] = 0.0;
	for( j=0, p=0; j<alen; j++ )
	{
		if( gaptable1[j] == '-' )
		{
			if( j == 0 ) gapfresult[j] += 1.0 * eff1;
			else if( gaptable1[j-1] != '-' ) gapfresult[j] += ( gf1[p-1] ) * eff1;
		}
		else
		{
			if( j == 0 || gaptable1[j-1] != '-' ) gapfresult[j] += ori1[p] * eff1;
			p++;
		}
	}
	for( j=0, p=0; j<alen; j++ )
	{
		if( gaptable2[j] == '-' )
		{
			if( j == 0 ) gapfresult[j] += 1.0 * eff2;
			else if( gaptable2[j-1] != '-' ) gapfresult[j] += ( gf2[p-1] ) * eff2;
		}
		else
		{
			if( j == 0 || gaptable2[j-1] != '-' ) gapfresult[j] += ori2[p] * eff2;
			p++;
		}
	}
}

static void ms_createfgresult( double *gapfresult, double eff1, double eff2, const double *ori1, const double *ori2,
                               const double *gf1, const double *gf2, const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	for( j=0; j<alen; j++ ) gapfresult[j] = 0.0;
	for( j=0, p=0; j<alen; j++ )
	{
		if( gaptable1[j] == '-' )
		{
			if( j == alen-1 ) gapfresult[j] += eff1;
			else if( gaptable1[j+1] != '-' ) gapfresult[j] += gf1[p] * eff1;
		}
		else
		{
			if( gaptable1[j+1] != '-' ) gapfresult[j] += ori1[p] * eff1;
			p++;
		}
	}
	for( j=0, p=0; j<alen; j++ )
	{
		if( gaptable2[j] == '-' )
		{
			if( j == alen-1 ) gapfresult[j] += eff2;
			else if( gaptable2[j+1] != '-' ) gapfresult[j] += gf2[p] * eff2;
		}
		else
		{
			if( gaptable2[j+1] != '-' ) gapfresult[j] += ori2[p] * eff2;
			p++;
		}
	}
}

static int nongaplen( const char *s )
{
	int n = 0;
	for( ; *s; s++ ) if( *s != '-' ) n++;
	return n;
}

double dp_align_profile_memsave( const scoring *sc, const dp_profile_args *a, char **seq1, char **seq2,
                                 double *eff1, double *eff2, int icyc, int jcyc, int alloclen )
{
	int i, j, ll1, ll2, lgth1, lgth2, nglen1, nglen2, nalphabets = sc->nalphabets;
	double wm, fpenalty = (double)a->penalty, headgapfreq1, headgapfreq2;
	char **mseq1, **mseq2, *mgt1, *mgt2;
	double *ogcp1, *ogcp1o, *ogcp1opt, *ogcp2, *ogcp2o, *ogcp2opt;
	double *fgcp1, *fgcp1o, *fgcp1opt, *fgcp2, *fgcp2o, *fgcp2opt;
	double **cpmx1, **cpmx1pt, **cpmx2, **cpmx2pt;
	double *gapfreq1f, *gapfreq1pt, *gapfreq2f, *gapfreq2pt;
	ms_ctx c;

	(void)alloclen;
	nglen1 = nongaplen( seq1[0] );
	nglen2 = nongaplen( seq2[0] );
	lgth1 = (int)strlen( seq1[0] );
	lgth2 = (int)strlen( seq2[0] );
	ll1 = lgth1 + 100;
	ll2 = lgth2 + 100;

	mseq1 = xcalloc( icyc, sizeof( char * ) );
	mseq2 = xcalloc( jcyc, sizeof( char * ) );
	for( i=0; i<icyc; i++ ) mseq1[i] = xcalloc( ll1+ll2, 1 );
	for( j=0; j<jcyc; j++ ) mseq2[j] = xcalloc( ll1+ll2, 1 );
	mgt1 = xcalloc( ll1+ll2, 1 );
	mgt2 = xcalloc( ll1+ll2, 1 );
	ogcp1 = xcalloc( ll1+2, sizeof( double ) );
	ogcp2 = xcalloc( ll2+2, sizeof( double ) );
	fgcp1 = xcalloc( ll1+2, sizeof( double ) );
	fgcp2 = xcalloc( ll2+2, sizeof( double ) );
	ogcp1o = xcalloc( ll1+2, sizeof( double ) );
	ogcp2o = xcalloc( ll2+2, sizeof( double ) );
	fgcp1o = xcalloc( ll1+2, sizeof( double ) );
	fgcp2o = xcalloc( ll2+2, sizeof( double ) );
	cpmx1 = alloc_rows( nalphabets, ll1+2 );
	cpmx2 = alloc_rows( nalphabets, ll2+2 );
	gapfreq1f = xcalloc( ll1+2, sizeof( double ) );
	gapfreq2f = xcalloc( ll2+2, sizeof( double ) );

	for( i=0; i<icyc; i++ )
		if( (int)strlen( seq1[i] ) != lgth1 ) { fprintf( stderr, "bug! hairetsu ga kowareta!\n" ); exit( 1 ); }
	for( j=0; j<jcyc; j++ )
		if( (int)strlen( seq2[j] ) != lgth2 ) { fprintf( stderr, "bug! hairetsu ga kowareta!\n" ); exit( 1 ); }

	if( a->cpmxresult && a->cache_ok )
	{
		if( a->sgap1 )
		{
			fprintf( stderr, "The combination of sgap1 and cpmxhit is not supported. See Salignmm.c\n" );
			exit( 1 );
		}
		if( a->cpmxchild0 && *a->cpmxchild0 )
		{
			cpmx1pt = *a->cpmxchild0;
			gapfreq1pt = ( *a->cpmxchild0 )[nalphabets];
			ogcp1opt = ( *a->cpmxchild0 )[nalphabets+1];
			fgcp1opt = ( *a->cpmxchild0 )[nalphabets+2];
		}
		else
		{
			cpmx1pt = cpmx1;
			dpu_cpmx_calc_new( sc, seq1, cpmx1pt, eff1, lgth1, icyc );
			gapfreq1pt = gapfreq1f;
			dpu_gapcountf( gapfreq1pt, seq1, icyc, eff1, lgth1 );
			for( i=0; i<lgth1; i++ ) gapfreq1pt[i] = 1.0 - gapfreq1pt[i];
			ogcp1opt = ogcp1o;
			fgcp1opt = fgcp1o;
			dpu_st_OpeningGapCount( ogcp1opt, icyc, seq1, eff1, lgth1 );
			dpu_st_FinalGapCount( fgcp1opt, icyc, seq1, eff1, lgth1 );
		}
		if( a->cpmxchild1 && *a->cpmxchild1 )
		{
			cpmx2pt = *a->cpmxchild1;
			gapfreq2pt = ( *a->cpmxchild1 )[nalphabets];
			ogcp2opt = ( *a->cpmxchild1 )[nalphabets+1];
			fgcp2opt = ( *a->cpmxchild1 )[nalphabets+2];
		}
		else
		{
			cpmx2pt = cpmx2;
			dpu_cpmx_calc_new( sc, seq2, cpmx2pt, eff2, lgth2, jcyc );
			gapfreq2pt = gapfreq2f;
			dpu_gapcountf( gapfreq2pt, seq2, jcyc, eff2, lgth2 );
			for( i=0; i<lgth2; i++ ) gapfreq2pt[i] = 1.0 - gapfreq2pt[i];
			ogcp2opt = ogcp2o;
			fgcp2opt = fgcp2o;
			dpu_st_OpeningGapCount( ogcp2opt, jcyc, seq2, eff2, lgth2 );
			dpu_st_FinalGapCount( fgcp2opt, jcyc, seq2, eff2, lgth2 );
		}
		headgapfreq1 = 1.0;
		headgapfreq2 = 1.0;
		gapfreq1pt[lgth1] = 1.0;
		gapfreq2pt[lgth2] = 1.0;
	}
	else
	{
		cpmx1pt = cpmx1;
		cpmx2pt = cpmx2;
		gapfreq1pt = gapfreq1f;
		gapfreq2pt = gapfreq2f;
		ogcp1opt = ogcp1o;
		ogcp2opt = ogcp2o;
		fgcp1opt = fgcp1o;
		fgcp2opt = fgcp2o;
		dpu_cpmx_calc_new( sc, seq1, cpmx1pt, eff1, lgth1, icyc );
		dpu_cpmx_calc_new( sc, seq2, cpmx2pt, eff2, lgth2, jcyc );
		if( a->sgap1 )
		{
			dpu_new_OpeningGapCount( ogcp1opt, icyc, seq1, eff1, lgth1, a->sgap1 );
			dpu_new_FinalGapCount( fgcp1opt, icyc, seq1, eff1, lgth1, a->egap1 );
			dpu_new_OpeningGapCount( ogcp2opt, jcyc, seq2, eff2, lgth2, a->sgap2 );
			dpu_new_FinalGapCount( fgcp2opt, jcyc, seq2, eff2, lgth2, a->egap2 );
			dpu_outgapcount( &headgapfreq1, icyc, a->sgap1, eff1 );
			dpu_outgapcount( &headgapfreq2, jcyc, a->sgap2, eff2 );
			dpu_outgapcount( gapfreq1pt+lgth1, icyc, a->egap1, eff1 );
			dpu_outgapcount( gapfreq2pt+lgth2, jcyc, a->egap2, eff2 );
		}
		else
		{
			dpu_st_OpeningGapCount( ogcp1opt, icyc, seq1, eff1, lgth1 );
			dpu_st_FinalGapCount( fgcp1opt, icyc, seq1, eff1, lgth1 );
			dpu_st_OpeningGapCount( ogcp2opt, jcyc, seq2, eff2, lgth2 );
			dpu_st_FinalGapCount( fgcp2opt, jcyc, seq2, eff2, lgth2 );
			headgapfreq1 = 0.0;
			headgapfreq2 = 0.0;
			gapfreq1pt[lgth1] = 0.0;
			gapfreq2pt[lgth2] = 0.0;
		}
		if( a->legacygapcost == 0 )
		{
			dpu_gapcountf( gapfreq1pt, seq1, icyc, eff1, lgth1 );
			dpu_gapcountf( gapfreq2pt, seq2, jcyc, eff2, lgth2 );
			for( i=0; i<lgth1+1; i++ ) gapfreq1pt[i] = 1.0 - gapfreq1pt[i];
			for( i=0; i<lgth2+1; i++ ) gapfreq2pt[i] = 1.0 - gapfreq2pt[i];
			headgapfreq1 = 1.0 - headgapfreq1;
			headgapfreq2 = 1.0 - headgapfreq2;
		}
		else
		{
			for( i=0; i<lgth1+1; i++ ) gapfreq1pt[i] = 1.0;
			for( i=0; i<lgth2+1; i++ ) gapfreq2pt[i] = 1.0;
			headgapfreq1 = 1.0;
			headgapfreq2 = 1.0;
		}
	}

	for( i=0; i<lgth1; i++ )
	{
		ogcp1[i] = 0.5 * ( 1.0 - ogcp1opt[i] ) * fpenalty * ( gapfreq1pt[i] );
		fgcp1[i] = 0.5 * ( 1.0 - fgcp1opt[i] ) * fpenalty * ( gapfreq1pt[i] );
	}
	for( i=0; i<lgth2; i++ )
	{
		ogcp2[i] = 0.5 * ( 1.0 - ogcp2opt[i] ) * fpenalty * ( gapfreq2pt[i] );
		fgcp2[i] = 0.5 * ( 1.0 - fgcp2opt[i] ) * fpenalty * ( gapfreq2pt[i] );
	}

	c.sc = sc;
	c.dyn = a->dyn;
	c.gapchar = a->gapchar;
	c.icyc = icyc; c.jcyc = jcyc;
	c.seq1 = seq1; c.seq2 = seq2;
	c.cpmx1 = cpmx1pt; c.cpmx2 = cpmx2pt;
	c.ogcp1 = ogcp1; c.fgcp1 = fgcp1; c.ogcp2 = ogcp2; c.fgcp2 = fgcp2;
	c.gapfreq1 = gapfreq1pt; c.gapfreq2 = gapfreq2pt;
	c.fulllen1 = lgth1; c.fulllen2 = lgth2;
	c.headgp = a->headgp; c.tailgp = a->tailgp;
	c.headgapfreq1_g = headgapfreq1; c.headgapfreq2_g = headgapfreq2;

	wm = align_rec( &c, 0, lgth1-1, 0, lgth2-1, mseq1, mseq2, mgt1, mgt2 );

	if( a->cpmxresult )
	{
		if( icyc + jcyc > 20 )
		{
			double totaleff1 = 0.0, totaleff2 = 0.0;
			int alen = (int)strlen( mgt1 );
			for( i=0; i<icyc; i++ ) totaleff1 += eff1[i];
			for( j=0; j<jcyc; j++ ) totaleff2 += eff2[j];
			if( fabs( totaleff1-1.0 ) > 0.001 || fabs( totaleff2-1.0 ) > 0.001 )
			{
				fprintf( stderr, "Warning: rounding error may be large.  totaleff1 = %50.40f\n", totaleff1 );
				exit( 1 );
			}
			totaleff1 = totaleff1 * a->orieff1 / ( a->orieff1 + a->orieff2 );
			totaleff2 = totaleff2 * a->orieff2 / ( a->orieff1 + a->orieff2 );
			*a->cpmxresult = alloc_rows( nalphabets+3, alen+1 );
			ms_createcpmxresult( nalphabets, *a->cpmxresult, totaleff1, totaleff2, cpmx1pt, cpmx2pt, mgt1, mgt2 );
			ms_creategapfreqresult( ( *a->cpmxresult )[nalphabets], totaleff1, totaleff2, gapfreq1pt, gapfreq2pt, mgt1, mgt2 );
#ifdef CMAFFT_UPSTREAM_QUIRKS
			/* upstream: the local ogcp/fgcp buffers, which stay zero when a
			 * child came from the cache */
			ms_createogresult( ( *a->cpmxresult )[nalphabets+1], totaleff1, totaleff2, ogcp1o, ogcp2o, gapfreq1pt, gapfreq2pt, mgt1, mgt2 );
			ms_createfgresult( ( *a->cpmxresult )[nalphabets+2], totaleff1, totaleff2, fgcp1o, fgcp2o, gapfreq1pt, gapfreq2pt, mgt1, mgt2 );
#else
			/* the children's actual gap counts, cached or computed (as A__align) */
			ms_createogresult( ( *a->cpmxresult )[nalphabets+1], totaleff1, totaleff2, ogcp1opt, ogcp2opt, gapfreq1pt, gapfreq2pt, mgt1, mgt2 );
			ms_createfgresult( ( *a->cpmxresult )[nalphabets+2], totaleff1, totaleff2, fgcp1opt, fgcp2opt, gapfreq1pt, gapfreq2pt, mgt1, mgt2 );
#endif
		}
		else
			*a->cpmxresult = NULL;
	}

	if( cpmx1pt != cpmx1 && a->cpmxchild0 && *a->cpmxchild0 )
	{
		dp_profile_cache_free( *a->cpmxchild0 );
		*a->cpmxchild0 = NULL;
	}
	if( cpmx2pt != cpmx2 && a->cpmxchild1 && *a->cpmxchild1 )
	{
		dp_profile_cache_free( *a->cpmxchild1 );
		*a->cpmxchild1 = NULL;
	}

	for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	for( i=0; i<jcyc; i++ ) strcpy( seq2[i], mseq2[i] );
	if( nongaplen( seq1[0] ) != nglen1 || nongaplen( seq2[0] ) != nglen2 )
	{
		fprintf( stderr, "bug! hairetsu ga kowareta! (nglen)\n" );
		exit( 1 );
	}

	free( ogcp1 ); free( ogcp2 ); free( ogcp1o ); free( ogcp2o );
	free( fgcp1 ); free( fgcp2 ); free( fgcp1o ); free( fgcp2o );
	free_rows( (void **)cpmx1 );
	free_rows( (void **)cpmx2 );
	free( gapfreq1f ); free( gapfreq2f );
	for( i=0; i<icyc; i++ ) free( mseq1[i] );
	for( j=0; j<jcyc; j++ ) free( mseq2[j] );
	free( mseq1 ); free( mseq2 );
	free( mgt1 ); free( mgt2 );
	return wm;
}
