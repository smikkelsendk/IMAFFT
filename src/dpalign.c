/* dpalign: dynamic-programming aligners (see dpalign.h).
 *
 * dp_align11 is a port of G__align11 and its Atracking (Galign11.c).
 * Loop structure and floating point operation order are kept exactly.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "dpalign.h"
#include "dpalign_ws.h"
#include "simd.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define TERMGAPFAC 0.0
#define TERMGAPFAC_EX 0.0
#define MAXRESULTLEN 5000000   /* upstream's N */



static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* a > b ? a : b, branch-free: maxsd returns its second operand unless the
 * first is greater (also for +-0 and NaN), exactly the ternary */
static inline double sel_gt( double a, double b )
{
#if defined( __SSE2__ ) && defined( __GNUC__ )
	__asm__( "maxsd %1, %0" : "+x" ( a ) : "x" ( b ) );   /* a = a > b ? a : b */
	return a;
#else
	return a > b ? a : b;
#endif
}

/* x > y ? a : b and x >= y ? a : b, without a branch (compilers turn the
 * ternaries into branches when an operand comes from memory, and these
 * conditions are random).  comisd sets CF and ZF for unordered operands,
 * so a NaN selects b, as the C comparison does. */
static inline int sel_gt_i( double x, double y, int a, int b )
{
#if defined( __x86_64__ ) && defined( __GNUC__ )
	__asm__( "comisd %2, %1\n\tcmova %3, %0" : "+r" ( b ) : "x" ( x ), "x" ( y ), "r" ( a ) : "cc" );
	return b;
#else
	return x > y ? a : b;
#endif
}

static inline int sel_ge_i( double x, double y, int a, int b )
{
#if defined( __x86_64__ ) && defined( __GNUC__ )
	__asm__( "comisd %2, %1\n\tcmovae %3, %0" : "+r" ( b ) : "x" ( x ), "x" ( y ), "r" ( a ) : "cc" );
	return b;
#else
	return x >= y ? a : b;
#endif
}

static int dp_cancelled( const dp_profile_args *a, int i )
{
	return a->cancel && ( i & 31 ) == 0 && __atomic_load_n( a->cancel, __ATOMIC_RELAXED ) != a->cancel_ver;
}

dp_workspace *dp_workspace_new( void )
{
	dp_workspace *ws = xcalloc( 1, sizeof *ws );
	ws->amino_dyn = xcalloc( 256, sizeof *ws->amino_dyn );
	return ws;
}

static void free_ijp( dp_workspace *ws )
{
	int i;
	if( !ws->ijp ) return;
	for( i=0; i<ws->ijp1; i++ ) free( ws->ijp[i] );
	free( ws->ijp );
	ws->ijp = NULL;
	ws->ijp1 = ws->ijp2 = 0;
}

static void free_pair( dp_workspace *ws )
{
	free( ws->w1 ); free( ws->w2 ); free( ws->match );
	free( ws->initverticalw ); free( ws->lastverticalw );
	free( ws->m ); free( ws->mp );
	free( ws->mseq1 ); free( ws->mseq2 );
	ws->w1 = ws->w2 = ws->match = ws->initverticalw = ws->lastverticalw = ws->m = NULL;
	ws->mp = NULL;
	ws->mseq1 = ws->mseq2 = NULL;
	ws->len1 = ws->len2 = 0;
}

static void free_rows( double **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

static void free_profile( dp_workspace *ws )
{
	free( ws->pf.w1 ); free( ws->pf.w2 );
	free( ws->pf.initverticalw ); free( ws->pf.lastverticalw );
	free( ws->pf.m ); free( ws->pf.mp );
	free( ws->pf.ogcp1 ); free( ws->pf.ogcp1o ); free( ws->pf.ogcp2 ); free( ws->pf.ogcp2o );
	free( ws->pf.fgcp1 ); free( ws->pf.fgcp1o ); free( ws->pf.fgcp2 ); free( ws->pf.fgcp2o );
	free_rows( ws->pf.cpmx1, ws->pf.nalpha );
	free_rows( ws->pf.cpmx2, ws->pf.nalpha );
	free( ws->pf.gapfreq1 ); free( ws->pf.gapfreq2 );
	free( ws->pf.scarr );
	memset( &ws->pf, 0, sizeof ws->pf );
}

void dp_workspace_free( dp_workspace *ws )
{
	if( !ws ) return;
	free( ws->mr.rep ); free( ws->mr.hash ); free( ws->mr.rows );
	free( ws->pfv.W ); free( ws->pfv.minit ); free( ws->pfv.K );
	fft_state_free( ws->fft );
	free_profile( ws );
	free_pair( ws );
	free_ijp( ws );
	free( ws->amino_dyn );
	free( ws );
}

/* traceback matrix of at least n1 x n2 */
void dp_workspace_trim( dp_workspace *ws, size_t limit )
{
	if( ws->ijp && (size_t)ws->ijp1 * (size_t)ws->ijp2 * sizeof( int ) > limit ) free_ijp( ws );
	if( ws->pfv.capW > limit )
	{
		free( ws->pfv.W ); free( ws->pfv.K );
		ws->pfv.W = NULL; ws->pfv.K = NULL; ws->pfv.capW = ws->pfv.capK = 0;
	}
}

static int **get_ijp( dp_workspace *ws, int n1, int n2 )
{
	int i;
	if( n1 > ws->ijp1 || n2 > ws->ijp2 )
	{
		int a = n1 > ws->ijp1 ? n1 : ws->ijp1;
		int b = n2 > ws->ijp2 ? n2 : ws->ijp2;
		free_ijp( ws );
		ws->ijp = xcalloc( a, sizeof( int * ) );
		for( i=0; i<a; i++ ) ws->ijp[i] = xcalloc( b, sizeof( int ) );
		ws->ijp1 = a;
		ws->ijp2 = b;
	}
	return ws->ijp;
}

static void match_calc_mtx( double (*mtx)[256], double *match, const char *s1, const char *seq2, int i1, int lgth2 )
{
	const double *row = mtx[(unsigned char)s1[i1]];
	while( lgth2-- ) *match++ = row[(unsigned char)*seq2++];
}

/* Traceback (Atracking in Galign11.c).  Writes the aligned strings into
 * ws->mseq1/mseq2 and returns the start pointers through r1/r2. */
static double traceback11( const scoring *sc, double *lasthorizontalw, double *lastverticalw,
                           const char *seq1, const char *seq2, char *mseq1, char *mseq2, char **r1, char **r2,
                           int **ijp, int tailgp, const int *warpis, const int *warpjs, int warpbase, char gap )
{
	int i, j, l, ifi, jfi, k, limk;
	int lgth1 = (int)strlen( seq1 ), lgth2 = (int)strlen( seq2 ), iin, jin;
	double wm = 0.0, g;
	double fpenalty = (double)sc->penalty;
	double fpenalty_ex = (double)sc->penalty_ex;

	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = i + 1;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = -( j + 1 );

	if( tailgp != 1 )
	{
		wm = lasthorizontalw[lgth2-1] - 1.0;
		for( j=lgth2-2; j>=0; j-- )
		{
			if( ( g = lasthorizontalw[j] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth2-1-j ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
		for( i=lgth1-2; i>=0; i-- )
		{
			if( ( g = lastverticalw[i] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth1-1-i ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		if( lasthorizontalw[lgth2-1] > wm )
		{
			wm = lasthorizontalw[lgth2-1];
			ijp[lgth1][lgth2] = 0;
		}
	}

	mseq1 += lgth1 + lgth2;
	*mseq1 = 0;
	mseq2 += lgth1 + lgth2;
	*mseq2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1 + lgth2 + 1;
	for( k=0; k<limk; k++ )
	{
		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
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

		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				*--mseq1 = seq1[l];
				*--mseq2 = gap;
				k++;
			}
			l = jin;
			while( --l >= 0 )
			{
				*--mseq1 = gap;
				*--mseq2 = seq2[l];
				k++;
			}
			break;
		}
		else
		{
			l = iin - ifi;
			while( --l > 0 )
			{
				*--mseq1 = seq1[ifi+l];
				*--mseq2 = gap;
				k++;
			}
			l = jin - jfi;
			while( --l > 0 )
			{
				*--mseq1 = gap;
				*--mseq2 = seq2[jfi+l];
				k++;
			}
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--mseq1 = seq1[ifi];
		*--mseq2 = seq2[jfi];
		k++;
		iin = ifi; jin = jfi;
	}
	*r1 = mseq1;
	*r2 = mseq2;
	return wm;
}

double dp_align11( dp_workspace *ws, const scoring *sc, double dyn[26][26],
                   char *seq1, char *seq2, int alloclen, int headgp, int tailgp, char gapchar )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, warpbase, warpn = 0;
	double wm, wmo, g, mi, *currentw, *previousw, *wtmp;
	double fpenalty = (double)sc->penalty;
	double fpenalty_shift = (double)sc->penalty_shift;
	double fpenalty_ex = (double)sc->penalty_ex;
	double fpenalty_tmp, fpenalty_ex_i;
	double *m, *mjpt, *prept, *curpt;
	int *mp, *mpjpt, *ijppt, mpi, **ijp;
	int *warpis = NULL, *warpjs = NULL;
	int *warpi = NULL, *warpj = NULL, *prevwarpi = NULL, *prevwarpj = NULL;
	double *wmrecords = NULL, *prevwmrecords = NULL;
	double curm = 0.0, *wmrecordspt = NULL, *wmrecords1pt = NULL, *prevwmrecordspt = NULL;
	int *warpipt = NULL, *warpjpt = NULL;
	char *r1, *r2;

	lgth1 = (int)strlen( seq1 );
	lgth2 = (int)strlen( seq2 );
	warpbase = lgth1 + lgth2;

	if( sc->trywarp )
	{
		if( headgp == 0 || tailgp == 0 )
		{
			fprintf( stderr, "At present, headgp and tailgp must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = xcalloc( lgth2+1, sizeof( double ) );
		warpi = xcalloc( lgth2+1, sizeof( int ) );
		warpj = xcalloc( lgth2+1, sizeof( int ) );
		prevwmrecords = xcalloc( lgth2+1, sizeof( double ) );
		prevwarpi = xcalloc( lgth2+1, sizeof( int ) );
		prevwarpj = xcalloc( lgth2+1, sizeof( int ) );
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}

	if( lgth1 == 0 && lgth2 == 0 ) return 0.0;
	if( lgth1 == 0 )
	{
		seq1[lgth2] = 0;
		while( lgth2 ) seq1[--lgth2] = gapchar;
		return 0.0;
	}
	if( lgth2 == 0 )
	{
		seq2[lgth1] = 0;
		while( lgth1 ) seq2[--lgth1] = gapchar;
		return 0.0;
	}

	wm = 0.0;
	if( lgth1 > ws->len1 || lgth2 > ws->len2 )
	{
		int ll1 = (int)( 1.3*lgth1 ) > ws->len1 ? (int)( 1.3*lgth1 ) : ws->len1;
		int ll2 = (int)( 1.3*lgth2 ) > ws->len2 ? (int)( 1.3*lgth2 ) : ws->len2;
		free_pair( ws );
		ll1 += 100;
		ll2 += 100;
		ws->w1 = xcalloc( ll2+2, sizeof( double ) );
		ws->w2 = xcalloc( ll2+2, sizeof( double ) );
		ws->match = xcalloc( ll2+2, sizeof( double ) );
		ws->initverticalw = xcalloc( ll1+2, sizeof( double ) );
		ws->lastverticalw = xcalloc( ll1+2, sizeof( double ) );
		ws->m = xcalloc( ll2+2, sizeof( double ) );
		ws->mp = xcalloc( ll2+2, sizeof( int ) );
		ws->mseq1 = xmalloc( ll1+ll2+1 );
		ws->mseq2 = xmalloc( ll1+ll2+1 );
		ws->len1 = ll1 - 100;
		ws->len2 = ll2 - 100;
	}
	for( i=0; i<sc->nalphabets; i++ ) for( j=0; j<sc->nalphabets; j++ )
		ws->amino_dyn[sc->amino[i]][sc->amino[j]] = dyn[i][j];
	scoring_alias_matrix( sc, ws->amino_dyn );

	ijp = get_ijp( ws, ws->len1 + 10, ws->len2 + 10 );
	m = ws->m;
	mp = ws->mp;
	currentw = ws->w1;
	previousw = ws->w2;

	match_calc_mtx( ws->amino_dyn, ws->initverticalw, seq2, seq1, 0, lgth1 );
	match_calc_mtx( ws->amino_dyn, currentw, seq1, seq2, 0, lgth2 );

	if( headgp == 1 )
	{
		for( i=1; i<lgth1+1; i++ ) ws->initverticalw[i] += fpenalty;
		for( j=1; j<lgth2+1; j++ ) currentw[j] += fpenalty;
	}
	else
	{
		for( i=1; i<lgth1+1; i++ )
		{
			ws->initverticalw[i] += fpenalty * TERMGAPFAC;
			ws->initverticalw[i] += fpenalty_ex * i * TERMGAPFAC_EX;
		}
		for( j=1; j<lgth2+1; j++ )
		{
			currentw[j] += fpenalty * TERMGAPFAC;
			currentw[j] += fpenalty_ex * j * TERMGAPFAC_EX;
		}
	}

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1]; mp[j] = 0;
	}
	ws->lastverticalw[0] = currentw[lgth2-1];

	if( tailgp ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;

	for( i=1; i<lasti; i++ )
	{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;

		previousw[0] = ws->initverticalw[i-1];
		match_calc_mtx( ws->amino_dyn, currentw, seq1, seq2, i, lgth2 );
		currentw[0] = ws->initverticalw[i];

		mi = previousw[0]; mpi = 0;
		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		if( sc->trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}

		if( i < lgth1 ) fpenalty_ex_i = fpenalty_ex;
		else fpenalty_ex_i = 0.0;

		if( !sc->trywarp )
		{
			/* the loop below without warp, indexed and branch-free (see
			 * dp_align_profile: the same comparisons and ties) */
			const double *restrict prev = previousw;
			double *restrict cur = currentw, *restrict mm = m;
			int *restrict mpp = mp, *restrict ijpi = ijp[i];
			double mi_ = mi, w = 0.0;
			int mpi_ = mpi;
			for( j=1; j<lastj; j++ )
			{
				const double pv = prev[j-1];
				double mj = mm[j];
				int ij, mpj = mpp[j];
				g = mi_ + fpenalty;
				ij = sel_gt_i( g, pv, -( j - mpi_ ), 0 );      w = sel_gt( g, pv );
				mpi_ = sel_ge_i( pv, mi_, j-1, mpi_ );         mi_ = sel_gt( mi_, pv );
				mi_ += fpenalty_ex_i;
				g = mj + fpenalty;
				ij = sel_gt_i( g, w, i - mpj, ij );            w = sel_gt( g, w );
				mpp[j] = sel_ge_i( pv, mj, i-1, mpj );         mj = sel_gt( mj, pv );
				mm[j] = j < lgth2 ? mj + fpenalty_ex : mj;
				ijpi[j] = ij;
				cur[j] += w;
			}
			mi = mi_; mpi = mpi_; wm = w;
		}
		else
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			*ijppt = 0;

			if( ( g = mi+fpenalty ) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
			if( ( g = *prept ) >= mi )
			{
				mi = g;
				mpi = j-1;
			}
			mi += fpenalty_ex_i;

			if( ( g = *mjpt + fpenalty ) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
			if( ( g = *prept ) >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			if( j < lgth2 ) m[j] += fpenalty_ex;

			if( sc->trywarp )
			{
				fpenalty_tmp = fpenalty_shift + fpenalty_ex * ( i - prevwarpi[j-1] + j - prevwarpj[j-1] );
				if( ( g = *prevwmrecordspt++ + fpenalty_tmp ) > wm )
				{
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof( int ) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof( int ) * ( warpn+1 ) );
						if( !warpis || !warpjs ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					wm = g;
				}
				curm = *curpt + wm;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt = *( warpipt-1 );
					*warpjpt = *( warpjpt-1 );
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++;
				wmrecords1pt++;
				warpipt++;
				warpjpt++;
			}

			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
		}
		ws->lastverticalw[i] = currentw[lgth2-1];

		if( sc->trywarp )
		{
			memcpy( prevwmrecords, wmrecords, lastj * sizeof( double ) );
			memcpy( prevwarpi, warpi, lastj * sizeof( int ) );
			memcpy( prevwarpj, warpj, lastj * sizeof( int ) );
		}
	}

	if( sc->trywarp )
	{
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}

	wmo = traceback11( sc, currentw, ws->lastverticalw, seq1, seq2, ws->mseq1, ws->mseq2, &r1, &r2,
	                   ijp, tailgp, warpis, warpjs, warpbase, gapchar );
	if( !tailgp ) wm = wmo;
	free( warpis );
	free( warpjs );

	resultlen = (int)strlen( r1 );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	strcpy( seq1, r1 );
	strcpy( seq2, r2 );
	return wm;
}

/* ======================================================================== */
/* profile-profile alignment (A__align)                                     */

void dp_profile_args_default( dp_profile_args *a, const scoring *sc, double dyn[26][26] )
{
	memset( a, 0, sizeof *a );
	a->dyn = dyn;
	a->penalty = sc->penalty;
	a->penalty_ex = sc->penalty_ex;
	a->headgp = a->tailgp = 1;
	a->gapchar = '-';
	a->firstmem = -1;
	a->allow_reuse = 1;
	a->cache_ok = 1;
}


void dp_profile_cache_free( double **entry )
{
	int i;
	if( !entry ) return;
	for( i=0; entry[i]; i++ ) free( entry[i] );
	free( entry );
}

static double **alloc_rows( int n, int len )
{
	int i;
	double **m = xcalloc( n + 1, sizeof( double * ) );
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, sizeof( double ) );
	return m;
}

/* residue profile: cpmx[code][column] = summed weights */
void dpu_cpmx_calc_new( const scoring *sc, char **seq, double **cpmx, const double *eff, int lgth, int clus )
{
	int i, j, k;
	for( j=0; j<sc->nalphabets; j++ ) for( i=0; i<lgth; i++ ) cpmx[j][i] = 0.0;
	for( k=0; k<clus; k++ )
	{
		double feff = (double)eff[k];
		const char *seqpt = seq[k];
		for( j=0; j<lgth; j++ )
			cpmx[(unsigned char)sc->amino_n[(unsigned char)*seqpt++]][j] += feff;
	}
}

/* add the last member to a profile computed for the others */
static void cpmx_calc_add( const scoring *sc, char **seq, double **cpmx, const double *eff, int lgth, int clus )
{
	int newmem = clus-1, i, j;
	double neweff = eff[clus-1], orieff = 1.0-neweff;
	for( j=0; j<lgth; j++ )
	{
		for( i=0; i<sc->nalphabets; i++ ) cpmx[i][j] *= orieff;
		cpmx[(unsigned char)sc->amino_n[(unsigned char)seq[newmem][j]]][j] += neweff;
	}
}

/* Gap counts without a branch per character (they vectorise): each
 * column gets eff or +0.0 added, sequence by sequence as upstream.  The
 * sums start at +0.0 and never become -0.0, so adding +0.0 changes
 * nothing. */
static void gap_open_add( double *fpt, const char *s, int len, int gap0, double feff )
{
	int i;
	if( len <= 0 ) return;
	fpt[0] += ( !gap0 && s[0] == '-' ) ? feff : 0.0;
	for( i=1; i<len; i++ ) fpt[i] += ( s[i-1] != '-' && s[i] == '-' ) ? feff : 0.0;
}

/* column i: a gap at i ends (s[i+1], s[len] the NUL, is no gap) */
static void gap_close_add( double *fpt, const char *s, int len, double feff )
{
	int i;
	for( i=0; i<len; i++ ) fpt[i] += ( s[i] == '-' && s[i+1] != '-' ) ? feff : 0.0;
}

void dpu_gapcountf( double *freq, char **seq, int nseq, const double *eff, int lgth )
{
	int i, j;
	for( i=0; i<lgth; i++ ) freq[i] = 0.0;
	for( j=0; j<nseq; j++ )
	{
		const char *s = seq[j];
		const double e = eff[j];
		for( i=0; i<lgth; i++ ) freq[i] += s[i] == '-' ? e : 0.0;
	}
}

static void gapcountadd( double *freq, char **seq, int nseq, const double *eff, int lgth )
{
	int i, j = nseq-1;
	double newfr = eff[j], orifr = 1.0 - newfr;
	for( i=0; i<lgth; i++ )
	{
		freq[i] = 1.0 - freq[i];
		freq[i] *= orifr;
		if( seq[j][i] == '-' ) freq[i] += newfr;
	}
}

void dpu_outgapcount( double *freq, int nseq, const char *gappat, const double *eff )
{
	int j;
	double fr = 0.0;
	for( j=0; j<nseq; j++ ) if( gappat[j] == '-' ) fr += eff[j];
	*freq = fr;
}

/* weighted counts of gap openings / gap ends per column */
void dpu_st_OpeningGapCount( double *ogcp, int clus, char **seq, const double *eff, int len )
{
	int i, j;
	for( i=0; i<len; i++ ) ogcp[i] = 0.0;
	for( j=0; j<clus; j++ ) gap_open_add( ogcp, seq[j], len, 0, (double)eff[j] );
	ogcp[len] = 0.0;
}

static void st_OpeningGapAdd( double *ogcp, int clus, char **seq, const double *eff, int len )
{
	int i, gc, gb, j = clus-1;
	double neweff = eff[clus-1], orieff = 1.0 - neweff, feff = (double)eff[j], *fpt = ogcp;
	const char *spt = seq[j];
	gc = 0;
	for( i=len; i--; )
	{
		gb = gc;
		gc = ( *spt++ == '-' );
		*fpt *= orieff;
		if( !gb && gc ) *fpt += feff;
		fpt++;
	}
	ogcp[len] = 0.0;
}

void dpu_st_FinalGapCount( double *fgcp, int clus, char **seq, const double *eff, int len )
{
	int i, j;
	for( i=0; i<len; i++ ) fgcp[i] = 0.0;
	for( j=0; j<clus; j++ )
	{
		double feff = (double)eff[j];
		gap_close_add( fgcp, seq[j], len, feff );
		/* upstream: column len after the last, seq[j][len+1] read as no gap */
		if( seq[j][len] == '-' ) fgcp[len] += feff;
	}
}

static void st_FinalGapAdd( double *fgcp, int clus, char **seq, const double *eff, int len )
{
	int i, gc, gb, j = clus-1;
	double neweff = eff[clus-1], orieff = 1.0 - neweff, feff = (double)eff[j], *fpt = fgcp;
	const char *spt = seq[j];
	gc = ( *spt == '-' );
	for( i=len; i--; )
	{
		*fpt *= orieff;
		gb = gc;
		gc = ( *++spt == '-' );
		if( gb && !gc ) *fpt += feff;
		fpt++;
	}
	*fpt *= orieff;
	gb = gc;
	gc = 0;
	if( gb && !gc ) *fpt += feff;
}

void dpu_new_OpeningGapCount( double *ogcp, int clus, char **seq, const double *eff, int len, const char *sgappat )
{
	int i, j;
	for( i=0; i<len; i++ ) ogcp[i] = 0.0;
	for( j=0; j<clus; j++ ) gap_open_add( ogcp, seq[j], len, sgappat[j] == '-', (double)eff[j] );
}

void dpu_new_FinalGapCount( double *fgcp, int clus, char **seq, const double *eff, int len, const char *egappat )
{
	int i, j;
	for( i=0; i<len; i++ ) fgcp[i] = 0.0;
	for( j=0; j<clus; j++ )
	{
		double feff = (double)eff[j];
		gap_close_add( fgcp, seq[j], len, feff );
		/* column len: its gap state is seq[j][len], then egappat[j] */
		if( seq[j][len] == '-' && egappat[j] != '-' ) fgcp[len] += feff;
	}
}

/* match[j] = score of column i1 of profile 1 against column j of profile 2.
 *
 * Upstream sums scarr[l] * cpmx2[l][j] over the non-zero cpmx2[l][j] only,
 * in increasing l (tables built when initialize is set), with
 * scarr[l] = sum over all j of dyn[j][l] * cpmx1[j][i1].  Leaving out
 * terms that are +-0 gives the same doubles: a sum that starts at +0 and
 * gets +-0 added stays +0, a non-zero sum is unchanged, so no +-0 term
 * can matter.  Here the sums run over rows1 / rows2, the rows of each
 * profile that have any non-zero entry (prof_rows; for DNA ~4 of the 26),
 * in increasing order; every row left out contributes only +-0 terms.
 * Summed over whole rows the loop over j vectorises, each j keeping
 * upstream's order of additions. */
static int prof_rows( double **cpmx, int nalphabets, int len, int *rows )
{
	int l, j, n = 0;
	for( l=0; l<nalphabets; l++ )
	{
		const double *c = cpmx[l];
		for( j=0; j<len; j++ ) if( c[j] != 0.0 ) break;
		if( j < len ) rows[n++] = l;
	}
	return n;
}

#define MC_BLOCK 16
/* An AVX2 clone (the same operations, no FMA: -ffp-contract=off).  Needs
 * ifunc, so ELF only (not Windows or macOS).  Not in sanitizer builds: the
 * ifunc resolver runs before their runtime is up. */
#if defined( __x86_64__ ) && defined( __GNUC__ ) && defined( __ELF__ ) && !defined( __SANITIZE_THREAD__ ) && !defined( __SANITIZE_ADDRESS__ )
__attribute__(( target_clones( "avx2", "default" ) ))
#endif
static void match_calc( dp_workspace *ws, double (*dyn)[26], double *match,
                        double **cpmx1, const int *rows1, int n1,
                        double **cpmx2, const int *rows2, int n2, int i1, int lgth2 )
{
	int j, a, b;
	double *scarr = ws->pf.scarr;

	for( b=0; b<n2; b++ )
	{
		const int l = rows2[b];
		double s = 0.0;
		for( a=0; a<n1; a++ ) s += dyn[rows1[a]][l] * cpmx1[rows1[a]][i1];
		scarr[b] = s;
	}
	/* blocks of MC_BLOCK columns stay in registers across all the rows */
	for( j=0; j+MC_BLOCK<=lgth2; j+=MC_BLOCK )
	{
		double acc[MC_BLOCK];
		int k;
		for( k=0; k<MC_BLOCK; k++ ) acc[k] = 0.0;
		for( b=0; b<n2; b++ )
		{
			const double s = scarr[b], *c = cpmx2[rows2[b]] + j;
			for( k=0; k<MC_BLOCK; k++ ) acc[k] += s * c[k];
		}
		for( k=0; k<MC_BLOCK; k++ ) match[j+k] = acc[k];
	}
	for( ; j<lgth2; j++ )
	{
		double acc = 0.0;
		for( b=0; b<n2; b++ ) acc += scarr[b] * cpmx2[rows2[b]][j];
		match[j] = acc;
	}
}

/* Reuse of match rows (an idea of the MAFFT fork by Walker and Rockefeller,
 * github.com/joshuaowalker/mafft).  match_calc's row i1 depends only on
 * the doubles cpmx1[rows1[a]][i1]; a column whose doubles are bit for bit
 * those of an earlier column gets the same row, which is copied instead of
 * computed.  In refinement most columns repeat an earlier one (conserved
 * columns).  match_reuse sets rep[i] (the first column equal to column i,
 * i < len) and slot[r] for each first column r that repeats later: where
 * its row is kept, row slot[r] of ws->mr.rows (lgth2 doubles each, at most
 * MR_MAXBYTES in all; -1: not kept, computed every time). */
#define MR_MAXBYTES ( (size_t)16 << 20 )

static void *mr_grow( void *p, size_t *cap, size_t need, size_t size )
{
	if( need <= *cap ) return p;
	free( p );
	*cap = need + need / 4;
	return xmalloc( *cap * size );
}

static unsigned long long mr_bits( double x )
{
	unsigned long long u;
	memcpy( &u, &x, sizeof u );
	return u;
}

static int mr_same( double **cpmx1, const int *rows1, int n1, int i, int k )
{
	int a;
	for( a=0; a<n1; a++ )
		if( mr_bits( cpmx1[rows1[a]][i] ) != mr_bits( cpmx1[rows1[a]][k] ) ) return 0;
	return 1;
}

static void match_reuse( dp_workspace *ws, double **cpmx1, const int *rows1, int n1, int len, int lgth2 )
{
	int i, a, nslot = 0, maxslot;
	size_t nh = 64, h;
	int *rep, *slot, *tab;

	while( nh < (size_t)len * 2 ) nh *= 2;
	ws->mr.rep = rep = mr_grow( ws->mr.rep, &ws->mr.caprep, (size_t)len * 2, sizeof( int ) );
	ws->mr.slot = slot = rep + len;
	ws->mr.hash = tab = mr_grow( ws->mr.hash, &ws->mr.caphash, nh, sizeof( int ) );
	for( h=0; h<nh; h++ ) tab[h] = -1;
	for( i=0; i<len; i++ )
	{
		unsigned long long x = 0x9e3779b97f4a7c15ULL;
		for( a=0; a<n1; a++ ) x = ( x ^ mr_bits( cpmx1[rows1[a]][i] ) ) * 0xff51afd7ed558ccdULL;
		x ^= x >> 29;
		for( h = (size_t)x & ( nh - 1 ); tab[h] >= 0; h = ( h + 1 ) & ( nh - 1 ) )
			if( mr_same( cpmx1, rows1, n1, i, tab[h] ) ) break;
		if( tab[h] < 0 ) tab[h] = i;
		rep[i] = tab[h];
		slot[i] = -1;
	}
	maxslot = lgth2 > 0 ? (int)( MR_MAXBYTES / ( (size_t)lgth2 * sizeof( double ) ) ) : 0;
	for( i=0; i<len; i++ )
		if( rep[i] != i && slot[rep[i]] < 0 && nslot < maxslot ) slot[rep[i]] = nslot++;
	ws->mr.rows = mr_grow( ws->mr.rows, &ws->mr.caprows, (size_t)nslot * lgth2, sizeof( double ) );
}

/* match_calc for row i1, through the rows kept by match_reuse */
static void match_calc_reuse( dp_workspace *ws, double (*dyn)[26], double *match,
                              double **cpmx1, const int *rows1, int n1,
                              double **cpmx2, const int *rows2, int n2, int i1, int lgth2 )
{
	const int r = ws->mr.rep[i1], s = ws->mr.slot[r];
	if( s >= 0 && r != i1 )
	{
		memcpy( match, ws->mr.rows + (size_t)s * lgth2, (size_t)lgth2 * sizeof( double ) );
		return;
	}
	match_calc( ws, dyn, match, cpmx1, rows1, n1, cpmx2, rows2, n2, i1, lgth2 );
	if( s >= 0 ) memcpy( ws->mr.rows + (size_t)s * lgth2, match, (size_t)lgth2 * sizeof( double ) );
}

/* --- merged-profile cache (createcpmxresult and friends) --- */

static void createcpmxresult( int nalphabets, double **cpmxresult, int limk, double eff1, double eff2,
                              double ***cpmx1, double ***cpmx2, const char *gaptable1, const char *gaptable2,
                              int usehist1, int usehist2 )
{
	int i, j, p, alen = (int)strlen( gaptable1 );
	for( i=0; i<nalphabets; i++ )
	{
		cpmxresult[i] = xcalloc( limk+1, sizeof( double ) );
		for( j=0; j<alen; j++ ) cpmxresult[i][j] = 0.0;
		for( j=0,p=0; j<alen; j++ )
			if( gaptable1[j] != '-' ) cpmxresult[i][j] += ( *cpmx1 )[i][p++] * eff1;
		for( j=0,p=0; j<alen; j++ )
			if( gaptable2[j] != '-' ) cpmxresult[i][j] += ( *cpmx2 )[i][p++] * eff2;
		if( usehist1 ) { free( ( *cpmx1 )[i] ); ( *cpmx1 )[i] = NULL; }
		if( usehist2 ) { free( ( *cpmx2 )[i] ); ( *cpmx2 )[i] = NULL; }
	}
	if( usehist1 ) { free( *cpmx1 ); *cpmx1 = NULL; }
	if( usehist2 ) { free( *cpmx2 ); *cpmx2 = NULL; }
}

static void creategapfreqresult( double **gapfresult, int limk, double eff1, double eff2, const double *gapf1,
                                 const double *gapf2, const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	*gapfresult = xcalloc( limk+1, sizeof( double ) );
	for( j=0; j<alen+1; j++ ) ( *gapfresult )[j] = 0.0;
	for( j=0,p=0; j<alen+1; j++ )
		if( gaptable1[j] != '-' ) ( *gapfresult )[j] += gapf1[p++] * eff1;
	for( j=0,p=0; j<alen; j++ )
		if( gaptable2[j] != '-' ) ( *gapfresult )[j] += gapf2[p++] * eff2;
	( *gapfresult )[j] = 1.0;
}

static void createogresult( double **gapfresult, int limk, double eff1, double eff2, const double *ori1, const double *ori2,
                            const double *gf1, const double *gf2, const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	*gapfresult = xcalloc( limk+1, sizeof( double ) );
	for( j=0; j<alen; j++ ) ( *gapfresult )[j] = 0.0;
	for( j=0,p=0; j<alen; j++ )
	{
		if( gaptable1[j] == '-' )
		{
			if( j == 0 ) ( *gapfresult )[j] += 1.0 * eff1;
			else if( gaptable1[j-1] != '-' ) ( *gapfresult )[j] += ( gf1[p-1] ) * eff1;
		}
		else
		{
			if( j == 0 || gaptable1[j-1] != '-' ) ( *gapfresult )[j] += ori1[p] * eff1;
			p++;
		}
	}
	for( j=0,p=0; j<alen; j++ )
	{
		if( gaptable2[j] == '-' )
		{
			if( j == 0 ) ( *gapfresult )[j] += 1.0 * eff2;
			else if( gaptable2[j-1] != '-' ) ( *gapfresult )[j] += ( gf2[p-1] ) * eff2;
		}
		else
		{
			if( j == 0 || gaptable2[j-1] != '-' ) ( *gapfresult )[j] += ori2[p] * eff2;
			p++;
		}
	}
}

static void createfgresult( double **gapfresult, int limk, double eff1, double eff2, const double *ori1, const double *ori2,
                            const double *gf1, const double *gf2, const char *gaptable1, const char *gaptable2 )
{
	int j, p, alen = (int)strlen( gaptable1 );
	*gapfresult = xcalloc( limk+1, sizeof( double ) );
	for( j=0; j<alen; j++ ) ( *gapfresult )[j] = 0.0;
	for( j=0,p=0; j<alen; j++ )
	{
		if( gaptable1[j] == '-' )
		{
			if( j == alen-1 ) ( *gapfresult )[j] += eff1;
			else if( gaptable1[j+1] != '-' ) ( *gapfresult )[j] += gf1[p] * eff1;
		}
		else
		{
			if( gaptable1[j+1] != '-' ) ( *gapfresult )[j] += ori1[p] * eff1;
			p++;
		}
	}
	for( j=0,p=0; j<alen; j++ )
	{
		if( gaptable2[j] == '-' )
		{
			if( j == alen-1 ) ( *gapfresult )[j] += eff2;
			else if( gaptable2[j+1] != '-' ) ( *gapfresult )[j] += gf2[p] * eff2;
		}
		else
		{
			if( gaptable2[j+1] != '-' ) ( *gapfresult )[j] += ori2[p] * eff2;
			p++;
		}
	}
}

/* insert gaps into ori following the gap table */
void dpu_gapireru( char *res, const char *ori, const char *gt, char gapchar )
{
	char g;
	while( ( g = *gt++ ) )
	{
		if( g == '-' ) *res++ = gapchar;
		else *res++ = *ori++;
	}
	*res = 0;
}

/* Traceback for the profile aligner (Atracking in Salignmm.c).  Builds the
 * gap tables in gt1bk/gt2bk (returned through gt1/gt2) and the aligned
 * groups in mseq1/mseq2. */
__attribute__((noinline)) static double traceback_profile( double *lasthorizontalw, double *lastverticalw, double fpenalty, double fpenalty_ex,
                                 char **seq1, char **seq2, char **mseq1, char **mseq2, int **ijp, int icyc, int jcyc,
                                 int tailgp, const int *warpis, const int *warpjs, int warpbase, int *ngap1, int *ngap2,
                                 int reuseprofiles, char *gt1bk, char *gt2bk, char **gt1, char **gt2, char gapchar )
{
	int i, j, l, iin, jin, ifi, jfi, k, limk;
	int lgth1 = (int)strlen( seq1[0] ), lgth2 = (int)strlen( seq2[0] );
	double wm = 0.0;
	char *gaptable1, *gaptable2;

	if( tailgp != 1 )
	{
		double g;
		wm = lasthorizontalw[lgth2-1] - 1.0;
		for( j=lgth2-2; j>=0; j-- )
		{
			if( ( g = lasthorizontalw[j] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth2-1-j ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = -( lgth2 - j );
			}
		}
		for( i=lgth1-2; i>=0; i-- )
		{
			if( ( g = lastverticalw[i] + ( fpenalty * TERMGAPFAC + fpenalty_ex * ( lgth1-1-i ) * TERMGAPFAC_EX ) ) > wm )
			{
				wm = g;
				ijp[lgth1][lgth2] = +( lgth1 - i );
			}
		}
		if( lasthorizontalw[lgth2-1] > wm )
		{
			wm = lasthorizontalw[lgth2-1];
			ijp[lgth1][lgth2] = 0;
		}
	}
	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = i + 1;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = -( j + 1 );

	gaptable1 = gt1bk + lgth1+lgth2;
	*gaptable1 = 0;
	gaptable2 = gt2bk + lgth1+lgth2;
	*gaptable2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1+lgth2 + 1;
	for( k=0; k<limk; k++ )
	{
		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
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
		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l = jin;
			while( --l >= 0 )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
				k++;
			}
			break;
		}
		else
		{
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
		}
		if( iin <= 0 || jin <= 0 ) break;
		*--gaptable1 = 'o';
		*--gaptable2 = 'o';
		k++;
		iin = ifi; jin = jfi;
	}

	*ngap1 = strchr( gaptable1, '-' ) ? 1 : 0;
	*ngap2 = strchr( gaptable2, '-' ) ? 1 : 0;

	if( *ngap1 == 0 && reuseprofiles )
		;
	else if( *ngap1 == 0 )
	{
		limk = (int)( gt1bk + lgth1+lgth2 - gaptable1 );
		for( i=0; i<icyc; i++ )
		{
			strncpy( mseq1[i], seq1[i], limk );
			mseq1[i][limk] = 0;
		}
	}
	else
		for( i=0; i<icyc; i++ ) dpu_gapireru( mseq1[i], seq1[i], gaptable1, gapchar );

	if( *ngap2 == 0 && reuseprofiles )
		;
	else if( *ngap2 == 0 )
	{
		limk = (int)( gt2bk + lgth1+lgth2 - gaptable2 );
		for( j=0; j<jcyc; j++ )
		{
			strncpy( mseq2[j], seq2[j], limk );
			mseq2[j][limk] = 0;
		}
	}
	else
		for( j=0; j<jcyc; j++ ) dpu_gapireru( mseq2[j], seq2[j], gaptable2, gapchar );

	*gt1 = gaptable1;
	*gt2 = gaptable2;
	return wm;
}

/* Traceback with constraints (Atracking_localhom in Salignmm.c): unless
 * terminal gaps are scored the path ends at the best cell of the last row
 * or column (no terminal gap penalty), and the bonus of the matched cells
 * is summed into *impwmpt. */
__attribute__((noinline)) static void traceback_localhom( double *impwmpt, double **imp, int outgap, double *lasthorizontalw, double *lastverticalw,
                                char **seq1, char **seq2, char **mseq1, char **mseq2, int **ijp, int icyc, int jcyc,
                                const int *warpis, const int *warpjs, int warpbase, int *ngap1, int *ngap2,
                                int reuseprofiles, char *gt1bk, char *gt2bk, char **gt1, char **gt2, char gapchar )
{
	int i, j, l, iin, jin, ifi, jfi, k, limk;
	int lgth1 = (int)strlen( seq1[0] ), lgth2 = (int)strlen( seq2[0] );
	double wm;
	char *gaptable1, *gaptable2;

	if( outgap != 1 )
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

	gaptable1 = gt1bk + lgth1+lgth2;
	*gaptable1 = 0;
	gaptable2 = gt2bk + lgth1+lgth2;
	*gaptable2 = 0;

	iin = lgth1; jin = lgth2;
	limk = lgth1+lgth2 + 1;
	*impwmpt = 0.0;
	for( k=0; k<limk; k++ )
	{
		if( ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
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
		if( ifi == -warpbase && jfi == -warpbase )
		{
			l = iin;
			while( --l >= 0 )
			{
				*--gaptable1 = 'o';
				*--gaptable2 = '-';
				k++;
			}
			l = jin;
			while( --l >= 0 )
			{
				*--gaptable1 = '-';
				*--gaptable2 = 'o';
				k++;
			}
			break;
		}
		else
		{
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
		}
		if( iin == lgth1 || jin == lgth2 )
			;
		else
			*impwmpt += imp[iin][jin];
		if( iin <= 0 || jin <= 0 ) break;
		*--gaptable1 = 'o';
		*--gaptable2 = 'o';
		k++;
		iin = ifi; jin = jfi;
	}

	*ngap1 = strchr( gaptable1, '-' ) ? 1 : 0;
	*ngap2 = strchr( gaptable2, '-' ) ? 1 : 0;

	if( *ngap1 == 0 && reuseprofiles )
		;
	else if( *ngap1 == 0 )
	{
		limk = (int)( gt1bk + lgth1+lgth2 - gaptable1 );
		for( i=0; i<icyc; i++ )
		{
			strncpy( mseq1[i], seq1[i], limk );
			mseq1[i][limk] = 0;
		}
	}
	else
		for( i=0; i<icyc; i++ ) dpu_gapireru( mseq1[i], seq1[i], gaptable1, gapchar );

	if( *ngap2 == 0 && reuseprofiles )
		;
	else if( *ngap2 == 0 )
	{
		limk = (int)( gt2bk + lgth1+lgth2 - gaptable2 );
		for( j=0; j<jcyc; j++ )
		{
			strncpy( mseq2[j], seq2[j], limk );
			mseq2[j][limk] = 0;
		}
	}
	else
		for( j=0; j<jcyc; j++ ) dpu_gapireru( mseq2[j], seq2[j], gaptable2, gapchar );

	*gt1 = gaptable1;
	*gt2 = gaptable2;
}

static void grow_profile( dp_workspace *ws, int nalphabets, int lgth1, int lgth2 )
{
	int ll1, ll2;
	if( !( lgth1 > ws->pf.orlgth1 || lgth2 > ws->pf.orlgth2 ) && ws->pf.nalpha == nalphabets ) return;
	ll1 = ( (int)( 1.3*lgth1 ) > ws->pf.orlgth1 ? (int)( 1.3*lgth1 ) : ws->pf.orlgth1 ) + 100;
	ll2 = ( (int)( 1.3*lgth2 ) > ws->pf.orlgth2 ? (int)( 1.3*lgth2 ) : ws->pf.orlgth2 ) + 100;
	{
		/* keep the reuse bookkeeping, as A__align does across regrowth */
		int a = ws->pf.previousfirstmem, b = ws->pf.previouscall;
		free_profile( ws );
		ws->pf.previousfirstmem = a;
		ws->pf.previouscall = b;
	}
	ws->pf.nalpha = nalphabets;
	ws->pf.w1 = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.w2 = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.initverticalw = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.lastverticalw = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.m = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.mp = xcalloc( ll2+2, sizeof( int ) );
	ws->pf.ogcp1 = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.ogcp1o = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.ogcp2 = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.ogcp2o = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.fgcp1 = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.fgcp1o = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.fgcp2 = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.fgcp2o = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.cpmx1 = alloc_rows( nalphabets, ll1+2 );
	ws->pf.cpmx2 = alloc_rows( nalphabets, ll2+2 );
	ws->pf.gapfreq1 = xcalloc( ll1+2, sizeof( double ) );
	ws->pf.gapfreq2 = xcalloc( ll2+2, sizeof( double ) );
	ws->pf.scarr = xcalloc( nalphabets, sizeof( double ) );
	ws->pf.previousfirstlen = -1;
	ws->pf.previousicyc = -1;
	ws->pf.orlgth1 = ll1 - 100;
	ws->pf.orlgth2 = ll2 - 100;
}

/* One cell (i, j) of A__align's row loop without warp, branch-free.
 * pv = previous row at j-1; mi, mpi: the horizontal gap state, mj, mpj:
 * the vertical one at column j (both returned with the extension added).
 * Returns the gap part wm added to the cell; *ij is the traceback entry.
 * The selects keep upstream's ties: "if( g > w ) w = g" is sel_gt( g, w )
 * and "if( g >= y ) y = g" is sel_gt( y, g ) (the same for non-NaN, also
 * for +-0). */
static inline double dp_cell( int i, int j, double pv, double fg2, double og2, double gf2j, double gf2jm1,
                              double fgcp1va, double ogcp1va, double gf1va, double gf1vapre, double ex,
                              double *mi, int *mpi, double *mj, int *mpj, int *ij )
{
	double g, w;
	int t;
	g = *mi + fg2 * gf1va;
	t = sel_gt_i( g, pv, -( j - *mpi ), 0 );       w = sel_gt( g, pv );
	g = pv + og2 * gf1vapre;
	*mpi = sel_ge_i( g, *mi, j-1, *mpi );          *mi = sel_gt( *mi, g ) + ex;
	g = *mj + fgcp1va * gf2j;
	t = sel_gt_i( g, w, i - *mpj, t );             w = sel_gt( g, w );
	g = pv + ogcp1va * gf2jm1;
	*mpj = sel_ge_i( g, *mj, i-1, *mpj );          *mj = sel_gt( *mj, g ) + ex;
	*ij = t;
	return w;
}

/* ------------------------------------------------------------------------ */
/* The vector fill of the profile DPs (dp_align_profile, ">=" ties and the
 * extension ex, here 0; dp_align_profile_part, ">" ties, no extension),
 * without shift and with tail gaps scored.  The horizontal gap state is a
 * running maximum of values that do not depend on it, so a block of
 * columns takes it at once (a maximum rounds nothing); the vector code
 * keeps only values: each row (W) and the kind of each cell (K).  The
 * traceback's cells get their ijp entries afterwards (pf_prewalk), the
 * gap starts replayed from W with the plain loop's operations and ties.
 * With -ffp-contract=off every product and sum is the plain code's, so
 * the alignment is the same. */
enum { PK_D = 0, PK_H = 1, PK_V = 2 };

typedef struct pf_fill {
	int ge, lgth1, lgth2, stride;
	double ex;
	double *W, *minit;
	unsigned char *K;
	const double *ogcp1, *ogcp2, *gf1, *gf2;
} pf_fill;

typedef struct pf_rowargs {
	int n;
	double fgcp1va, ogcp1va, gf1va, gf1vapre;
	const double *prev, *fgcp2, *ogcp2, *gf2;
	double *cur, *mm;
} pf_rowargs;

#define PF_MAXBYTES ( (size_t)1 << 30 )

static void *pf_grow( void *p, size_t *cap, size_t need )
{
	if( need <= *cap ) return p;
	free( p );
	*cap = need + need / 8;
	return xmalloc( *cap );
}

/* row 0 (after the head gaps), the first row's predecessor value at
 * column 0 and m's initial row; 0 if the matrices would be too large */
static int pf_begin( dp_workspace *ws, pf_fill *f, int ge, double ex, int lgth1, int lgth2, const double *row0,
                     double iv0, const double *m, const double *ogcp1, const double *ogcp2, const double *gf1,
                     const double *gf2 )
{
	int stride = lgth2 + 4;
	size_t cells = (size_t)( lgth1 + 1 ) * stride;
	if( cells * ( sizeof( double ) + 1 ) > PF_MAXBYTES ) return 0;
	f->ge = ge; f->ex = ex; f->lgth1 = lgth1; f->lgth2 = lgth2; f->stride = stride;
	f->ogcp1 = ogcp1; f->ogcp2 = ogcp2; f->gf1 = gf1; f->gf2 = gf2;
	f->W = ws->pfv.W = pf_grow( ws->pfv.W, &ws->pfv.capW, cells * sizeof( double ) );
	f->K = ws->pfv.K = pf_grow( ws->pfv.K, &ws->pfv.capK, cells );
	f->minit = ws->pfv.minit = pf_grow( ws->pfv.minit, &ws->pfv.capM, (size_t)stride * sizeof( double ) );
	memcpy( f->W, row0, (size_t)( lgth2 + 1 ) * sizeof( double ) );
	f->W[0] = iv0;   /* row 1 starts from initverticalw[0] */
	memcpy( f->minit, m, (size_t)( lgth2 + 1 ) * sizeof( double ) );
	return 1;
}

/* columns j..n as the plain loop (dp_cell / the part loop), with kinds */
static void pf_plain( const pf_fill *f, const pf_rowargs *p, int j, double *mi, double *wlast, unsigned char *krow )
{
	for( ; j<=p->n; j++ )
	{
		double pv = p->prev[j-1], mj = p->mm[j], g, w;
		int th, tv;
		g = *mi + p->fgcp2[j-1] * p->gf1va;
		th = g > pv;                                   w = sel_gt( g, pv );
		g = pv + p->ogcp2[j] * p->gf1vapre;
		if( f->ge ) *mi = sel_gt( *mi, g ) + f->ex; else *mi = sel_gt( g, *mi );
		g = mj + p->fgcp1va * p->gf2[j];
		tv = g > w;                                    w = sel_gt( g, w );
		g = pv + p->ogcp1va * p->gf2[j-1];
		if( f->ge ) p->mm[j] = sel_gt( mj, g ) + f->ex; else p->mm[j] = sel_gt( g, mj );
		krow[j] = tv ? PK_V : th ? PK_H : PK_D;
		p->cur[j] += w;
		*wlast = w;
	}
}

#if defined( CMAFFT_SIMD_X86 )
#define PF_SIMD 1
#define PF_SP( m ) ( (uint32_t)( (m) & 1 ) | (uint32_t)( ( (m) >> 1 ) & 1 ) << 8 | (uint32_t)( ( (m) >> 2 ) & 1 ) << 16 | (uint32_t)( ( (m) >> 3 ) & 1 ) << 24 )
static const uint32_t pf_spread[16] = {
	PF_SP( 0 ), PF_SP( 1 ), PF_SP( 2 ), PF_SP( 3 ), PF_SP( 4 ), PF_SP( 5 ), PF_SP( 6 ), PF_SP( 7 ),
	PF_SP( 8 ), PF_SP( 9 ), PF_SP( 10 ), PF_SP( 11 ), PF_SP( 12 ), PF_SP( 13 ), PF_SP( 14 ), PF_SP( 15 ) };

/* 4 columns per step; the carry (car: the running maximum, broadcast)
 * advances by one max against the block's last lane; the operand order
 * of each max is the plain code's (max(a, b) is a > b ? a : b) */
__attribute__(( target( "avx2" ), always_inline ))
static inline int pf_vec_( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow, const int ge )
{
	const int n = p->n;
	const double *restrict prev = p->prev, *restrict fgcp2 = p->fgcp2, *restrict ogcp2 = p->ogcp2, *restrict gf2 = p->gf2;
	double *restrict cur = p->cur, *restrict mm = p->mm;
	const __m256d ninf = _mm256_set1_pd( -HUGE_VAL ), vex = _mm256_set1_pd( f->ex );
	const __m256d vfg1 = _mm256_set1_pd( p->fgcp1va ), vog1 = _mm256_set1_pd( p->ogcp1va );
	const __m256d vgf1 = _mm256_set1_pd( p->gf1va ), vgf1p = _mm256_set1_pd( p->gf1vapre );
	__m256d car = _mm256_set1_pd( *mi ), carv = car, w = _mm256_setzero_pd();
	int j;
	for( j=1; j+3<=n; j+=4 )
	{
		__m256d pv = _mm256_loadu_pd( prev + j-1 );
		__m256d c = _mm256_add_pd( pv, _mm256_mul_pd( _mm256_loadu_pd( ogcp2 + j ), vgf1p ) );
		__m256d l, P, Pv, E, h, g, mj, th, tv;
		uint32_t a, b, k4;
		l = _mm256_blend_pd( _mm256_permute4x64_pd( c, 0x90 ), ninf, 0x1 );
		c = ge ? _mm256_max_pd( l, c ) : _mm256_max_pd( c, l );
		l = _mm256_blend_pd( _mm256_permute4x64_pd( c, 0x40 ), ninf, 0x3 );
		c = ge ? _mm256_max_pd( l, c ) : _mm256_max_pd( c, l );
		P = ge ? _mm256_max_pd( car, c ) : _mm256_max_pd( c, car );
		Pv = ge ? _mm256_add_pd( P, vex ) : P;
		E = _mm256_blend_pd( _mm256_permute4x64_pd( Pv, 0x90 ), carv, 0x1 );
		{
			__m256d bc = _mm256_permute4x64_pd( c, 0xff );
			car = ge ? _mm256_max_pd( car, bc ) : _mm256_max_pd( bc, car );
		}
		carv = _mm256_permute4x64_pd( Pv, 0xff );
		h = _mm256_add_pd( E, _mm256_mul_pd( _mm256_loadu_pd( fgcp2 + j-1 ), vgf1 ) );
		th = _mm256_cmp_pd( h, pv, _CMP_GT_OQ );
		w = _mm256_max_pd( h, pv );
		mj = _mm256_loadu_pd( mm + j );
		g = _mm256_add_pd( mj, _mm256_mul_pd( vfg1, _mm256_loadu_pd( gf2 + j ) ) );
		tv = _mm256_cmp_pd( g, w, _CMP_GT_OQ );
		w = _mm256_max_pd( g, w );
		g = _mm256_add_pd( pv, _mm256_mul_pd( vog1, _mm256_loadu_pd( gf2 + j-1 ) ) );
		mj = ge ? _mm256_add_pd( _mm256_max_pd( mj, g ), vex ) : _mm256_max_pd( g, mj );
		_mm256_storeu_pd( mm + j, mj );
		_mm256_storeu_pd( cur + j, _mm256_add_pd( _mm256_loadu_pd( cur + j ), w ) );
		a = (uint32_t)_mm256_movemask_pd( th ); b = (uint32_t)_mm256_movemask_pd( tv );
		k4 = pf_spread[a & ~b] | pf_spread[b] << 1;
		memcpy( krow + j, &k4, 4 );
	}
	if( j > 1 )
	{
		double tmp[4];
		_mm256_storeu_pd( tmp, carv ); *mi = tmp[0];
		_mm256_storeu_pd( tmp, w ); *wlast = tmp[3];
	}
	return j;
}

__attribute__(( target( "avx2" ) ))
static int pf_vec_ge( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow )
{
	return pf_vec_( f, p, mi, wlast, krow, 1 );
}
__attribute__(( target( "avx2" ) ))
static int pf_vec_gt( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow )
{
	return pf_vec_( f, p, mi, wlast, krow, 0 );
}
#elif defined( CMAFFT_SIMD_NEON )
#define PF_SIMD 1
/* NEON: 2 columns per step, as the AVX2 loop.  The maxima are vmaxq_f64
 * (one instruction; a compare and select are two, and this loop is bound
 * by instruction throughput on a Cortex-A76).  It differs from a > b ? a : b
 * only for NaN (none here) and for +0 against -0, which are equal values:
 * every later comparison, so the alignment, is the same; only the sign of
 * a zero cell may differ (pf_check_cmp allows that). */
static inline __attribute__(( always_inline )) float64x2_t pf_mx( float64x2_t a, float64x2_t b )
{
	return vmaxq_f64( a, b );
}

static inline __attribute__(( always_inline )) int pf_vec_( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow, const int ge )
{
	const int n = p->n;
	const double *restrict prev = p->prev, *restrict fgcp2 = p->fgcp2, *restrict ogcp2 = p->ogcp2, *restrict gf2 = p->gf2;
	double *restrict cur = p->cur, *restrict mm = p->mm;
	const float64x2_t ninf = vdupq_n_f64( -HUGE_VAL ), vex = vdupq_n_f64( f->ex );
	const float64x2_t vfg1 = vdupq_n_f64( p->fgcp1va ), vog1 = vdupq_n_f64( p->ogcp1va );
	const float64x2_t vgf1 = vdupq_n_f64( p->gf1va ), vgf1p = vdupq_n_f64( p->gf1vapre );
	const uint64x2_t one = vdupq_n_u64( PK_H ), two = vdupq_n_u64( PK_V );
	static const uint8_t kidx_[8] = { 0, 8, 0, 8, 0, 8, 0, 8 };
	const uint8x8_t kidx = vld1_u8( kidx_ );
	float64x2_t car = vdupq_n_f64( *mi ), carv = car, w = vdupq_n_f64( 0.0 );
	int j;
	for( j=1; j+1<=n; j+=2 )
	{
		float64x2_t pv = vld1q_f64( prev + j-1 );
		float64x2_t c = vaddq_f64( pv, vmulq_f64( vld1q_f64( ogcp2 + j ), vgf1p ) );
		float64x2_t l, P, Pv, E, h, g, mj;
		uint64x2_t th, tv, k;
		l = vextq_f64( ninf, c, 1 );   /* lane 1 gets lane 0 */
		c = ge ? pf_mx( l, c ) : pf_mx( c, l );
		P = ge ? pf_mx( car, c ) : pf_mx( c, car );
		Pv = ge ? vaddq_f64( P, vex ) : P;
		E = vextq_f64( carv, Pv, 1 );
		{
			float64x2_t bc = vdupq_laneq_f64( c, 1 );
			car = ge ? pf_mx( car, bc ) : pf_mx( bc, car );
		}
		carv = vdupq_laneq_f64( Pv, 1 );
		h = vaddq_f64( E, vmulq_f64( vld1q_f64( fgcp2 + j-1 ), vgf1 ) );
		th = vcgtq_f64( h, pv );
		w = vbslq_f64( th, h, pv );
		mj = vld1q_f64( mm + j );
		g = vaddq_f64( mj, vmulq_f64( vfg1, vld1q_f64( gf2 + j ) ) );
		tv = vcgtq_f64( g, w );
		w = vbslq_f64( tv, g, w );
		g = vaddq_f64( pv, vmulq_f64( vog1, vld1q_f64( gf2 + j-1 ) ) );
		mj = ge ? vaddq_f64( pf_mx( mj, g ), vex ) : pf_mx( g, mj );
		vst1q_f64( mm + j, mj );
		vst1q_f64( cur + j, vaddq_f64( vld1q_f64( cur + j ), w ) );
		k = vbslq_u64( tv, two, vandq_u64( th, one ) );
		{
			uint16_t k2 = vget_lane_u16( vreinterpret_u16_u8( vqtbl1_u8( vreinterpretq_u8_u64( k ), kidx ) ), 0 );
			memcpy( krow + j, &k2, 2 );
		}
	}
	if( j > 1 )
	{
		*mi = vgetq_lane_f64( carv, 0 );
		*wlast = vgetq_lane_f64( w, 1 );
	}
	return j;
}

static int pf_vec_ge( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow )
{
	return pf_vec_( f, p, mi, wlast, krow, 1 );
}
static int pf_vec_gt( const pf_fill *f, const pf_rowargs *p, double *mi, double *wlast, unsigned char *krow )
{
	return pf_vec_( f, p, mi, wlast, krow, 0 );
}
#endif

#ifdef PF_SIMD
/* row i: the cells (cur, which is W's row i, mm, mi, the last cell's gap
 * part) as the plain loop leaves them, and K's row */
static void pf_row( pf_fill *f, const pf_rowargs *p, int i, double *mi, double *wlast )
{
	unsigned char *krow = f->K + (size_t)i * f->stride;
	int j = f->ge ? pf_vec_ge( f, p, mi, wlast, krow ) : pf_vec_gt( f, p, mi, wlast, krow );
	pf_plain( f, p, j, mi, wlast, krow );
}

/* the plain loop's ijp entry at (i, j), i, j >= 1 */
static int pf_get( const pf_fill *f, int i, int j )
{
	switch( f->K[(size_t)i*f->stride+j] )
	{
		case PK_D: return 0;
		case PK_H:
		{
			const double *pw = f->W + (size_t)( i-1 ) * f->stride, gf = f->gf1[i-1];
			double mi = pw[0] + f->ogcp2[1] * gf, g;
			int jj, mpi = 0;
			for( jj=1; jj<j; jj++ )
			{
				g = pw[jj-1] + f->ogcp2[jj] * gf;
				if( f->ge ) { mpi = sel_ge_i( g, mi, jj-1, mpi ); mi = sel_gt( mi, g ) + f->ex; }
				else        { mpi = sel_gt_i( g, mi, jj-1, mpi ); mi = sel_gt( g, mi ); }
			}
			return -( j - mpi );
		}
		default:
		{
			double m = f->minit[j], g, gf = f->gf2[j-1];
			int r, mp = 0;
			for( r=1; r<i; r++ )
			{
				g = f->W[(size_t)( r-1 ) * f->stride + j-1] + f->ogcp1[r] * gf;
				if( f->ge ) { mp = sel_ge_i( g, m, r-1, mp ); m = sel_gt( m, g ) + f->ex; }
				else        { mp = sel_gt_i( g, m, r-1, mp ); m = sel_gt( g, m ); }
			}
			return i - mp;
		}
	}
}

/* ijp along the traceback's path (it starts at (lgth1, lgth2) and reads
 * only these cells and row and column 0, which it sets itself); with
 * check, compares instead (ijp from the plain loop) */
static void pf_prewalk( const pf_fill *f, int **ijp, int check )
{
	int i = f->lgth1, j = f->lgth2;
	while( i > 0 && j > 0 )
	{
		int v = pf_get( f, i, j );
		if( check && v != ijp[i][j] )
		{
			fprintf( stderr, "PFILL path cell %d %d: %d vs %d\n", i, j, v, ijp[i][j] );
			exit( 1 );
		}
		ijp[i][j] = v;
		if( v < 0 ) { i--; j += v; }
		else if( v > 0 ) { i -= v; j--; }
		else { i--; j--; }
	}
}

static int pf_check( void )
{
	static int c = -1;
	if( c < 0 ) c = getenv( "CMAFFT_LFILL_CHECK" ) != NULL;
	return c;
}

/* check mode: the vector row on copies (into W and K), then compared with
 * the plain loop's row (pf_check_cmp, after it ran) */
typedef struct pf_snap { double *cur, *mm, mi, w; } pf_snap;

static void pf_check_run( pf_fill *f, const pf_rowargs *p, int i, double mi, pf_snap *s )
{
	size_t n = (size_t)p->n + 1;
	pf_rowargs q = *p;
	s->cur = xmalloc( n * sizeof( double ) ); memcpy( s->cur, p->cur, n * sizeof( double ) );
	s->mm = xmalloc( n * sizeof( double ) ); memcpy( s->mm, p->mm, n * sizeof( double ) );
	q.cur = s->cur; q.mm = s->mm;
	s->mi = mi; s->w = 0.0;
	pf_row( f, &q, i, &s->mi, &s->w );
}

/* bit for bit, except that +0 and -0 count as the same (see pf_mx) */
static int pf_same( double a, double b )
{
	return !memcmp( &a, &b, sizeof a ) || ( a == 0.0 && b == 0.0 );
}

static void pf_check_cmp( const pf_fill *f, const pf_rowargs *p, int i, pf_snap *s, double mi, double w, int **ijp )
{
	int j;
	const unsigned char *krow = f->K + (size_t)i * f->stride;
	for( j=1; j<=p->n; j++ )
	{
		int k = ijp[i][j] < 0 ? PK_H : ijp[i][j] > 0 ? PK_V : PK_D;
		if( !pf_same( s->cur[j], p->cur[j] ) || !pf_same( s->mm[j], p->mm[j] ) || krow[j] != k )
		{
			fprintf( stderr, "PFILL row %d column %d differs (n %d ge %d)\n", i, j, p->n, f->ge );
			exit( 1 );
		}
	}
	if( p->n > 0 && ( s->mi != mi || s->w != w ) )
	{
		fprintf( stderr, "PFILL row %d: carry differs\n", i );
		exit( 1 );
	}
	free( s->cur ); free( s->mm );
}
#endif

double dp_align_profile( dp_workspace *ws, const scoring *sc, const dp_profile_args *a,
                         char **seq1, char **seq2, double *eff1, double *eff2,
                         int icyc, int jcyc, int alloclen )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, reuseprofiles, ngap1, ngap2;
	int nalphabets = sc->nalphabets, headgp = a->headgp, tailgp = a->tailgp;
	int rows1[26], rows2[26], nrows1, nrows2;
	const int trywarp = sc->trywarp;
	double wm = 0.0, wmo, g, mi;
	double fpenalty = (double)a->penalty;
	double fpenalty_ex = (double)a->penalty_ex;
	double fpenalty_shift = (double)sc->penalty_shift;
	double *currentw, *previousw, *wtmp, *m, *mjpt, *prept, *curpt;
	int *mp, *mpjpt, *ijppt, mpi, **ijp;
	double *ogcp1, *ogcp2, *fgcp1, *fgcp2;
	double ***cpmx1pt, ***cpmx2pt;
	double *gapfreq1pt, *gapfreq2pt, *ogcp1opt, *ogcp2opt, *fgcp1opt, *fgcp2opt;
	double headgapfreq1, headgapfreq2;
	double *fgcp2pt, *ogcp2pt, fgcp1va, ogcp1va, *gf2pt, *gf2ptpre, gf1va, gf1vapre;
	int *warpis = NULL, *warpjs = NULL, *warpi = NULL, *warpj = NULL, *prevwarpi = NULL, *prevwarpj = NULL;
	double *wmrecords = NULL, *prevwmrecords = NULL;
	int warpn = 0, warpbase;
	double curm = 0.0, *wmrecordspt = NULL, *wmrecords1pt = NULL, *prevwmrecordspt = NULL;
	int *warpipt = NULL, *warpjpt = NULL;
	char **mseq1, **mseq2, *mseqbuf, *gt1, *gt2, *gt1bk, *gt2bk;
	double (*dyn)[26] = a->dyn;

	lgth1 = (int)strlen( seq1[0] );
	lgth2 = (int)strlen( seq2[0] );

	if( lgth1 == 0 && lgth2 == 0 ) return 0.0;
	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = a->gapchar;
		}
		return 0.0;
	}
	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = a->gapchar;
		}
		return 0.0;
	}

	warpbase = lgth1 + lgth2;
	if( sc->trywarp )
	{
		if( headgp == 0 || tailgp == 0 )
		{
			fprintf( stderr, "At present, headgp and tailgp must be 1 to allow shift.\n" );
			exit( 1 );
		}
		wmrecords = xcalloc( lgth2+1, sizeof( double ) );
		warpi = xcalloc( lgth2+1, sizeof( int ) );
		warpj = xcalloc( lgth2+1, sizeof( int ) );
		prevwmrecords = xcalloc( lgth2+1, sizeof( double ) );
		prevwarpi = xcalloc( lgth2+1, sizeof( int ) );
		prevwarpj = xcalloc( lgth2+1, sizeof( int ) );
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) prevwarpj[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpi[i] = -warpbase;
		for( i=0; i<lgth2+1; i++ ) warpj[i] = -warpbase;
	}

	mseq1 = xcalloc( icyc, sizeof( char * ) );
	mseq2 = xcalloc( jcyc, sizeof( char * ) );
	mseqbuf = xcalloc( (size_t)( icyc+jcyc ) * ( lgth1+lgth2+100 ), 1 );

	grow_profile( ws, nalphabets, lgth1, lgth2 );

	for( i=0; i<icyc; i++ )
	{
		mseq1[i] = mseqbuf + (size_t)i * ( lgth1+lgth2+100 );
		seq1[i][lgth1] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] = mseqbuf + (size_t)( icyc+j ) * ( lgth1+lgth2+100 );
		seq2[j][lgth2] = 0;
	}

	ijp = get_ijp( ws, ws->pf.orlgth1 + 10, ws->pf.orlgth2 + 10 );
	m = ws->pf.m;
	mp = ws->pf.mp;
	ogcp1 = ws->pf.ogcp1; ogcp2 = ws->pf.ogcp2;
	fgcp1 = ws->pf.fgcp1; fgcp2 = ws->pf.fgcp2;

	if( a->calledbyfulltreebase == 1 && ws->pf.previouscall && a->firstmem >= 0 && a->firstmem == ws->pf.previousfirstmem
	    && lgth1 == ws->pf.previousfirstlen && a->allow_reuse && icyc == ws->pf.previousicyc+1 )
		reuseprofiles = 1;
	else
		reuseprofiles = 0;

	if( sc->n_dis[0][sc->amino_n['-']] != 0 )
	{
		fprintf( stderr, "Error. n_dis[0][amino_n['-']] = %d\n", sc->n_dis[0][sc->amino_n['-']] );
		exit( 1 );
	}

	if( a->cpmxresult && a->cache_ok )
	{
		if( a->sgap1 )
		{
			fprintf( stderr, "The combination of sgap1 and cpmxresult is not supported.\n" );
			exit( 1 );
		}
		if( a->cpmxchild0 && *a->cpmxchild0 )
		{
			cpmx1pt = a->cpmxchild0;
			gapfreq1pt = ( *a->cpmxchild0 )[nalphabets];
			ogcp1opt = ( *a->cpmxchild0 )[nalphabets+1];
			fgcp1opt = ( *a->cpmxchild0 )[nalphabets+2];
		}
		else
		{
			cpmx1pt = &ws->pf.cpmx1;
			dpu_cpmx_calc_new( sc, seq1, *cpmx1pt, eff1, lgth1, icyc );
			gapfreq1pt = ws->pf.gapfreq1;
			dpu_gapcountf( gapfreq1pt, seq1, icyc, eff1, lgth1 );
			for( i=0; i<lgth1; i++ ) gapfreq1pt[i] = 1.0 - gapfreq1pt[i];
			ogcp1opt = ws->pf.ogcp1o;
			fgcp1opt = ws->pf.fgcp1o;
			dpu_st_OpeningGapCount( ogcp1opt, icyc, seq1, eff1, lgth1 );
			dpu_st_FinalGapCount( fgcp1opt, icyc, seq1, eff1, lgth1 );
		}
		if( a->cpmxchild1 && *a->cpmxchild1 )
		{
			cpmx2pt = a->cpmxchild1;
			gapfreq2pt = ( *a->cpmxchild1 )[nalphabets];
			ogcp2opt = ( *a->cpmxchild1 )[nalphabets+1];
			fgcp2opt = ( *a->cpmxchild1 )[nalphabets+2];
		}
		else
		{
			cpmx2pt = &ws->pf.cpmx2;
			dpu_cpmx_calc_new( sc, seq2, *cpmx2pt, eff2, lgth2, jcyc );
			gapfreq2pt = ws->pf.gapfreq2;
			dpu_gapcountf( gapfreq2pt, seq2, jcyc, eff2, lgth2 );
			for( i=0; i<lgth2; i++ ) gapfreq2pt[i] = 1.0 - gapfreq2pt[i];
			ogcp2opt = ws->pf.ogcp2o;
			fgcp2opt = ws->pf.fgcp2o;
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
		cpmx1pt = &ws->pf.cpmx1;
		cpmx2pt = &ws->pf.cpmx2;
		gapfreq1pt = ws->pf.gapfreq1;
		gapfreq2pt = ws->pf.gapfreq2;
		ogcp1opt = ws->pf.ogcp1o;
		ogcp2opt = ws->pf.ogcp2o;
		fgcp1opt = ws->pf.fgcp1o;
		fgcp2opt = ws->pf.fgcp2o;

		if( reuseprofiles )
			cpmx_calc_add( sc, seq1, *cpmx1pt, eff1, lgth1, icyc );
		else
			dpu_cpmx_calc_new( sc, seq1, *cpmx1pt, eff1, lgth1, icyc );
		dpu_cpmx_calc_new( sc, seq2, *cpmx2pt, eff2, lgth2, jcyc );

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
			if( reuseprofiles )
			{
				st_OpeningGapAdd( ogcp1opt, icyc, seq1, eff1, lgth1 );
				st_FinalGapAdd( fgcp1opt, icyc, seq1, eff1, lgth1 );
			}
			else
			{
				dpu_st_OpeningGapCount( ogcp1opt, icyc, seq1, eff1, lgth1 );
				dpu_st_FinalGapCount( fgcp1opt, icyc, seq1, eff1, lgth1 );
			}
			dpu_st_OpeningGapCount( ogcp2opt, jcyc, seq2, eff2, lgth2 );
			dpu_st_FinalGapCount( fgcp2opt, jcyc, seq2, eff2, lgth2 );
			headgapfreq1 = 0.0;
			headgapfreq2 = 0.0;
			gapfreq1pt[lgth1] = 0.0;
			gapfreq2pt[lgth2] = 0.0;
		}

		if( a->legacygapcost == 0 )
		{
			if( reuseprofiles )
				gapcountadd( gapfreq1pt, seq1, icyc, eff1, lgth1 );
			else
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

	currentw = ws->pf.w1;
	previousw = ws->pf.w2;

	nrows1 = prof_rows( *cpmx1pt, nalphabets, lgth1+1, rows1 );   /* row i = lgth1 reads column lgth1 */
	nrows2 = prof_rows( *cpmx2pt, nalphabets, lgth2, rows2 );
	match_calc( ws, dyn, ws->pf.initverticalw, *cpmx2pt, rows2, nrows2, *cpmx1pt, rows1, nrows1, 0, lgth1 );
	if( a->imp )   /* imp_match_out_vead_tate */
		for( i=0; i<lgth1; i++ ) ws->pf.initverticalw[i] += a->imp[i][0];
	match_reuse( ws, *cpmx1pt, rows1, nrows1, lgth1+1, lgth2 );
	match_calc_reuse( ws, dyn, currentw, *cpmx1pt, rows1, nrows1, *cpmx2pt, rows2, nrows2, 0, lgth2 );
	if( a->imp )   /* imp_match_out_vead */
		for( j=0; j<lgth2; j++ ) currentw[j] += a->imp[0][j];

	if( headgp == 1 )
	{
		for( i=1; i<lgth1+1; i++ )
		{
			ws->pf.initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2pt[0] );
			ws->pf.initverticalw[i] += fpenalty_ex * i;
		}
		for( j=1; j<lgth2+1; j++ )
		{
			currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1pt[0] );
			currentw[j] += fpenalty_ex * j;
		}
	}
	else
	{
		for( i=1; i<lgth1+1; i++ )
		{
			ws->pf.initverticalw[i] += fpenalty * TERMGAPFAC;
			ws->pf.initverticalw[i] += fpenalty_ex * i * TERMGAPFAC_EX;
		}
		for( j=1; j<lgth2+1; j++ )
		{
			currentw[j] += fpenalty * TERMGAPFAC;
			currentw[j] += fpenalty_ex * j * TERMGAPFAC_EX;
		}
	}

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2pt[j-1]; mp[j] = 0;
	}
	ws->pf.lastverticalw[0] = currentw[lgth2-1];
#ifdef PF_SIMD
	pf_fill pff;
	const int pfon = !trywarp && tailgp == 1 && fpenalty_ex == 0.0 && lgth1 > 0 && lgth2 > 0 && cmafft_simd()
	                 && pf_begin( ws, &pff, 1, fpenalty_ex, lgth1, lgth2, currentw, ws->pf.initverticalw[0], m,
	                              ogcp1, ogcp2, gapfreq1pt, gapfreq2pt );
	const int pfchk = pfon && pf_check();
#endif

	if( tailgp ) lasti = lgth1+1; else lasti = lgth1;
	lastj = lgth2+1;

	for( i=1; i<lasti; i++ )
	{
#ifdef PF_SIMD
		if( pfon )   /* the rows are W's */
		{
			previousw = pff.W + (size_t)( i-1 ) * pff.stride;
			currentw = pff.W + (size_t)i * pff.stride;
		}
		else
#endif
		{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		}

		previousw[0] = ws->pf.initverticalw[i-1];
		match_calc_reuse( ws, dyn, currentw, *cpmx1pt, rows1, nrows1, *cpmx2pt, rows2, nrows2, i, lgth2 );
		if( a->imp )
		{
			const double *pt = a->imp[i];
			double *cw = currentw;
			for( j=0; j<lgth2; j++ ) *cw++ += *pt++;
		}
		currentw[0] = ws->pf.initverticalw[i];

		mi = previousw[0] + ogcp2[1] * gapfreq1pt[i-1]; mpi = 0;

		ijppt = ijp[i] + 1;
		mjpt = m + 1;
		prept = previousw;
		curpt = currentw + 1;
		mpjpt = mp + 1;
		fgcp2pt = fgcp2;
		ogcp2pt = ogcp2 + 1;
		fgcp1va = fgcp1[i-1];
		ogcp1va = ogcp1[i];
		gf1va = gapfreq1pt[i];
		gf1vapre = gapfreq1pt[i-1];
		gf2pt = gapfreq2pt+1;
		gf2ptpre = gapfreq2pt;

		if( sc->trywarp )
		{
			prevwmrecordspt = prevwmrecords;
			wmrecordspt = wmrecords+1;
			wmrecords1pt = wmrecords;
			warpipt = warpi + 1;
			warpjpt = warpj + 1;
		}

		if( !trywarp && dp_cancelled( a, i ) )
		{
			ws->pf.previouscall = 0;   /* no profile reuse after this */
			free( mseq1 ); free( mseq2 ); free( mseqbuf );
			return 0.0;
		}
		if( !trywarp )
		{
#ifdef PF_SIMD
			pf_rowargs pra = { lgth2, fgcp1va, ogcp1va, gf1va, gf1vapre, previousw, fgcp2, ogcp2, gapfreq2pt, currentw, m };
			pf_snap pfs;
			if( pfchk ) pf_check_run( &pff, &pra, i, mi, &pfs );
			if( pfon && !pfchk ) { double w = 0.0; pf_row( &pff, &pra, i, &mi, &w ); wm = w; }
			else
#endif
		{
			/* the loop below without warp (dp_cell) */
			const double *restrict prev = previousw;
			double *restrict cur = currentw, *restrict mm = m;
			int *restrict mpp = mp, *restrict ijpi = ijp[i];
			const double *restrict gf2 = gapfreq2pt;
			double mi_ = mi, w = 0.0;
			int mpi_ = mpi;
			for( j=1; j<lastj; j++ )
			{
				double mj = mm[j];
				int mpj = mpp[j];
				w = dp_cell( i, j, prev[j-1], fgcp2[j-1], ogcp2[j], gf2[j], gf2[j-1], fgcp1va, ogcp1va, gf1va, gf1vapre,
				             fpenalty_ex, &mi_, &mpi_, &mj, &mpj, &ijpi[j] );
				mm[j] = mj; mpp[j] = mpj;
				cur[j] += w;
			}
			mi = mi_; mpi = mpi_; wm = w;
		}
#ifdef PF_SIMD
			if( pfchk ) pf_check_cmp( &pff, &pra, i, &pfs, mi, wm, ijp );
#endif
		}
		else
		for( j=1; j<lastj; j++ )
		{
			wm = *prept;
			*ijppt = 0;

			if( ( g = mi + *fgcp2pt * gf1va ) > wm )
			{
				wm = g;
				*ijppt = -( j - mpi );
			}
			if( ( g = *prept + *ogcp2pt * gf1vapre ) >= mi )
			{
				mi = g;
				mpi = j-1;
			}
			mi += fpenalty_ex;

			if( ( g = *mjpt + fgcp1va * *gf2pt ) > wm )
			{
				wm = g;
				*ijppt = +( i - *mpjpt );
			}
			if( ( g = *prept + ogcp1va * *gf2ptpre ) >= *mjpt )
			{
				*mjpt = g;
				*mpjpt = i-1;
			}
			m[j] += fpenalty_ex;

			if( sc->trywarp )
			{
				if( ( g = *prevwmrecordspt++ + fpenalty_shift + fpenalty_ex * ( i - prevwarpi[j-1] + j - prevwarpj[j-1] ) ) > wm )
				{
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
					{
						*ijppt = warpbase + warpn - 1;
					}
					else
					{
						*ijppt = warpbase + warpn;
						warpis = realloc( warpis, sizeof( int ) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof( int ) * ( warpn+1 ) );
						if( !warpis || !warpjs ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					wm = g;
				}
				curm = *curpt + wm;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt = *( warpipt-1 );
					*warpjpt = *( warpjpt-1 );
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++;
				wmrecords1pt++;
				warpipt++;
				warpjpt++;
			}

			*curpt++ += wm;
			ijppt++;
			mjpt++;
			prept++;
			mpjpt++;
			fgcp2pt++;
			ogcp2pt++;
			gf2ptpre++;
			gf2pt++;
		}
		ws->pf.lastverticalw[i] = currentw[lgth2-1];

		if( sc->trywarp )
		{
			memcpy( prevwmrecords, wmrecords, lastj * sizeof( double ) );
			memcpy( prevwarpi, warpi, lastj * sizeof( int ) );
			memcpy( prevwarpj, warpj, lastj * sizeof( int ) );
		}
	}

	if( sc->trywarp )
	{
		free( wmrecords );
		free( prevwmrecords );
		free( warpi );
		free( warpj );
		free( prevwarpi );
		free( prevwarpj );
	}

#ifdef PF_SIMD
	if( pfon ) pf_prewalk( &pff, ijp, pfchk );
#endif
	gt1bk = xcalloc( lgth1+lgth2+1, 1 );
	gt2bk = xcalloc( lgth1+lgth2+1, 1 );
	if( a->imp )
		traceback_localhom( a->impmatch, a->imp, tailgp, currentw, ws->pf.lastverticalw, seq1, seq2, mseq1, mseq2, ijp,
		                    icyc, jcyc, warpis, warpjs, warpbase, &ngap1, &ngap2, reuseprofiles,
		                    gt1bk, gt2bk, &gt1, &gt2, a->gapchar );
	else
	{
		wmo = traceback_profile( currentw, ws->pf.lastverticalw, fpenalty, fpenalty_ex, seq1, seq2, mseq1, mseq2, ijp,
		                         icyc, jcyc, tailgp, warpis, warpjs, warpbase, &ngap1, &ngap2, reuseprofiles,
		                         gt1bk, gt2bk, &gt1, &gt2, a->gapchar );
		if( !tailgp ) wm = wmo;
	}

	if( a->cpmxresult )
	{
		if( icyc + jcyc > 20 )
		{
			int limk = (int)( gt1bk + lgth1+lgth2 - gt1 );
			double totaleff1 = 0.0, totaleff2 = 0.0;
			int usehist1 = ( ws->pf.cpmx1 != *cpmx1pt ), usehist2 = ( ws->pf.cpmx2 != *cpmx2pt );
			limk = (int)( ( ( limk+1000 ) / 1000 ) * 1000 );
			for( i=0; i<icyc; i++ ) totaleff1 += eff1[i];
			for( j=0; j<jcyc; j++ ) totaleff2 += eff2[j];
			if( fabs( totaleff1-1.0 ) > 0.001 || fabs( totaleff2-1.0 ) > 0.001 )
			{
				fprintf( stderr, "totaleff1 = %f, totaleff2 = %f\n", totaleff1, totaleff2 );
				exit( 1 );
			}
			totaleff1 = totaleff1 * a->orieff1 / ( a->orieff1 + a->orieff2 );
			totaleff2 = totaleff2 * a->orieff2 / ( a->orieff1 + a->orieff2 );

			*a->cpmxresult = xcalloc( nalphabets+3+1, sizeof( double * ) );
			createcpmxresult( nalphabets, *a->cpmxresult, limk, totaleff1, totaleff2, cpmx1pt, cpmx2pt, gt1, gt2, usehist1, usehist2 );
			creategapfreqresult( *a->cpmxresult+nalphabets, limk, totaleff1, totaleff2, gapfreq1pt, gapfreq2pt, gt1, gt2 );
			createogresult( *a->cpmxresult+nalphabets+1, limk, totaleff1, totaleff2, ogcp1opt, ogcp2opt, gapfreq1pt, gapfreq2pt, gt1, gt2 );
			if( usehist1 ) free( ogcp1opt );
			if( usehist2 ) free( ogcp2opt );
			createfgresult( *a->cpmxresult+nalphabets+2, limk, totaleff1, totaleff2, fgcp1opt, fgcp2opt, gapfreq1pt, gapfreq2pt, gt1, gt2 );
			if( usehist1 ) free( fgcp1opt );
			if( usehist2 ) free( fgcp2opt );
			if( usehist1 ) free( gapfreq1pt );
			if( usehist2 ) free( gapfreq2pt );
		}
		else
			*a->cpmxresult = NULL;
	}

	free( gt1bk );
	free( gt2bk );
	free( warpis );
	free( warpjs );

	resultlen = (int)strlen( mseq1[0] );
	if( alloclen < resultlen || resultlen > MAXRESULTLEN )
	{
		fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
		fprintf( stderr, "LENGTH OVER!\n" );
		exit( 1 );
	}
	if( ngap1 || !reuseprofiles )
		for( i=0; i<icyc; i++ ) strcpy( seq1[i], mseq1[i] );
	if( ngap2 || !reuseprofiles )
		for( j=0; j<jcyc; j++ ) strcpy( seq2[j], mseq2[j] );

	ws->pf.previousfirstlen = lgth1;
	ws->pf.previousfirstmem = a->firstmem;
	ws->pf.previousicyc = icyc;
	ws->pf.previouscall = a->calledbyfulltreebase;

	free( mseq1 );
	free( mseq2 );
	free( mseqbuf );
	return wm;
}

/* ---- partA__align (partSalignmm.c) ---------------------------------------- */

/* Traceback of the segment aligner with constraints (Atracking_localhom in
 * partSalignmm.c); terminal gaps are always scored (outgap == 1). */
static void traceback_part( double *impwmpt, double **imp, char **seq1, char **seq2, char **mseq1, char **mseq2,
                            int **ijp, int icyc, int jcyc, int start1, int start2, const int *gapmap1, const int *gapmap2,
                            char gap, const int *warpis, const int *warpjs, int warpbase )
{
	int i, j, l, iin, jin, ifi, jfi, k, limk, pos, n, *src1, *src2;
	int lgth1 = (int)strlen( seq1[0] ), lgth2 = (int)strlen( seq2[0] );

	for( i=0; i<lgth1+1; i++ ) ijp[i][0] = i + 1;
	for( j=0; j<lgth2+1; j++ ) ijp[0][j] = -( j + 1 );

	for( i=0; i<icyc; i++ )
	{
		mseq1[i] += lgth1+lgth2;
		*mseq1[i] = 0;
	}
	for( j=0; j<jcyc; j++ )
	{
		mseq2[j] += lgth1+lgth2;
		*mseq2[j] = 0;
	}
	/* the path as source columns (-1: gap), right to left; the rows are
	 * written from it afterwards, one sequence at a time */
	src1 = xcalloc( 2 * (size_t)( lgth1 + lgth2 + 1 ), sizeof( int ) );
	src2 = src1 + lgth1 + lgth2 + 1;
	pos = lgth1 + lgth2;
#define TB_EMIT( a, b ) do { --pos; src1[pos] = (a); src2[pos] = (b); } while( 0 )
	iin = lgth1; jin = lgth2;
	*impwmpt = 0.0;
	limk = lgth1+lgth2+1;
	for( k=0; k<limk; k++ )
	{
		if( warpis && ijp[iin][jin] >= warpbase )
		{
			ifi = warpis[ijp[iin][jin]-warpbase];
			jfi = warpjs[ijp[iin][jin]-warpbase];
		}
		else if( ijp[iin][jin] < 0 )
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
		if( ifi == -warpbase && jfi == -warpbase )
		{
			/* a shift back to the start: the rest unaligned */
			l = iin;
			while( --l >= 0 )
			{
				TB_EMIT( l, -1 );
				k++;
			}
			l = jin;
			while( --l >= 0 )
			{
				TB_EMIT( -1, l );
				k++;
			}
			break;
		}
		l = iin - ifi;
		while( --l )
		{
			TB_EMIT( ifi+l, -1 );
			k++;
		}
		l = jin - jfi;
		while( --l )
		{
			TB_EMIT( -1, jfi+l );
			k++;
		}
		if( iin != lgth1 && jin != lgth2 )
			*impwmpt += imp[gapmap1[iin]+start1][gapmap2[jin]+start2];
		if( iin <= 0 || jin <= 0 ) break;
		TB_EMIT( ifi, jfi );
		k++;
		iin = ifi; jin = jfi;
	}
#undef TB_EMIT
	n = lgth1 + lgth2 - pos;
	for( i=0; i<icyc; i++ )
	{
		char *d = mseq1[i] -= n;
		const char *sq = seq1[i];
		for( l=0; l<n; l++ ) d[l] = src1[pos+l] < 0 ? gap : sq[src1[pos+l]];
	}
	for( j=0; j<jcyc; j++ )
	{
		char *d = mseq2[j] -= n;
		const char *sq = seq2[j];
		for( l=0; l<n; l++ ) d[l] = src2[pos+l] < 0 ? gap : sq[src2[pos+l]];
	}
	free( src1 );
}

/* --- partA__align_variousdist's match rows --------------------------- */

/* the codes present in each column of a class profile, ascending
 * (upstream's doublework/intwork lists): column j has entries
 * start[j] .. start[j+1]-1 */
typedef struct { int *start, *code; double *val; } col_list;

typedef struct {
	int lgth1, lgth2;
	double **cpmx1s[11], **cpmx2s[11];   /* [class][code][column]; at most 11 classes */
	col_list cols1[11], cols2[11];
	int nmask[11], *mask1[11], *mask2[11];
} various_ws;

static void col_list_build( col_list *cl, double **cpmx, int nalphabets, int lgth )
{
	int j, l, n = 0;
	cl->start = xcalloc( lgth + 1, sizeof( int ) );
	for( j=0; j<lgth; j++ ) for( l=0; l<nalphabets; l++ ) if( cpmx[l][j] ) n++;
	cl->code = xcalloc( n + 1, sizeof( int ) );
	cl->val = xcalloc( n + 1, sizeof( double ) );
	n = 0;
	for( j=0; j<lgth; j++ )
	{
		cl->start[j] = n;
		for( l=0; l<nalphabets; l++ )
			if( cpmx[l][j] ) { cl->code[n] = l; cl->val[n] = cpmx[l][j]; n++; }
	}
	cl->start[lgth] = n;
}

/* match_calc_add: match[j] += sum over the codes l present in column j of
 * cpmxB (ascending) of scarr[l] * cpmxB[l][j], one term at a time */
static void match_calc_add( int nalphabets, double (*mtx)[26], double *match, double **cpmxA, const col_list *colsB,
                            int i1, int lgthB )
{
	double scarr[26];
	int j, l, e;
	for( l=0; l<nalphabets; l++ )
	{
		scarr[l] = 0.0;
		for( j=0; j<nalphabets; j++ )
			scarr[l] += mtx[j][l] * cpmxA[j][i1];
	}
	for( j=0; j<lgthB; j++ )
	{
		double mj = match[j];
		for( e=colsB->start[j]; e<colsB->start[j+1]; e++ ) mj += scarr[colsB->code[e]] * colsB->val[e];
		match[j] = mj;
	}
}

/* match_calc_del: take out the pairs (mask) that were counted in class
 * mid but belong to another one */
static void match_calc_del( const scoring *sc, double (*mtx)[26], double *match, char **seqA, const double *effA,
                            char **seqB, const double *effB, int i1, int lgthB, int nmask, const int *maskA, const int *maskB )
{
	int k, m;
	for( k=0; k<lgthB; k++ )
		for( m=0; m<nmask; m++ )
		{
			int i = maskA[m], j = maskB[m];
			int c1 = sc->amino_n[(unsigned char)seqA[i][i1]];
			int c2 = sc->amino_n[(unsigned char)seqB[j][k]];
			if( seqA[i][i1] == '-' || seqB[j][k] == '-' ) continue;
			if( c1 < 0 || c2 < 0 ) continue;
			match[k] -= mtx[c1][c2] * effA[i] * effB[j];
		}
}

static void various_init( various_ws *v, const scoring *sc, const dp_various *d, char **seq1, char **seq2,
                          int icyc, int jcyc, int lgth1, int lgth2 )
{
	int c, i, j;
	if( d->nclass > 11 ) { fprintf( stderr, "imafft: too many distance classes\n" ); exit( 1 ); }
	v->lgth1 = lgth1;
	v->lgth2 = lgth2;
	for( c=0; c<d->nclass; c++ )
	{
		v->cpmx1s[c] = alloc_rows( sc->nalphabets, lgth1+2 );
		v->cpmx2s[c] = alloc_rows( sc->nalphabets, lgth2+2 );
		dpu_cpmx_calc_new( sc, seq1, v->cpmx1s[c], d->eff1s[c], lgth1, icyc );
		dpu_cpmx_calc_new( sc, seq2, v->cpmx2s[c], d->eff2s[c], lgth2, jcyc );
		col_list_build( &v->cols1[c], v->cpmx1s[c], sc->nalphabets, lgth1 );
		col_list_build( &v->cols2[c], v->cpmx2s[c], sc->nalphabets, lgth2 );
		v->nmask[c] = 0;
		v->mask1[c] = v->mask2[c] = NULL;
		for( i=0; i<icyc; i++ ) for( j=0; j<jcyc; j++ )
			if( d->eff1s[c][i] * d->eff2s[c][j] != 0.0 && c != d->which[i][j] )
			{
				v->mask1[c] = realloc( v->mask1[c], sizeof( int ) * ( v->nmask[c] + 1 ) );
				v->mask2[c] = realloc( v->mask2[c], sizeof( int ) * ( v->nmask[c] + 1 ) );
				if( !v->mask1[c] || !v->mask2[c] ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
				v->mask1[c][v->nmask[c]] = i;
				v->mask2[c][v->nmask[c]] = j;
				v->nmask[c]++;
			}
	}
	for( c=0; c<d->nclass; c++ ) if( v->nmask[c] ) break;
	if( c < d->nclass ) fprintf( stderr, "Found a complex grouping. This step may be a bit slow.\n" );
}

static void various_free( various_ws *v, const scoring *sc, const dp_various *d )
{
	int c, i;
	for( c=0; c<d->nclass; c++ )
	{
		for( i=0; i<sc->nalphabets; i++ ) { free( v->cpmx1s[c][i] ); free( v->cpmx2s[c][i] ); }
		free( v->cpmx1s[c] ); free( v->cpmx2s[c] );
		free( v->mask1[c] ); free( v->mask2[c] );
		free( v->cols1[c].start ); free( v->cols1[c].code ); free( v->cols1[c].val );
		free( v->cols2[c].start ); free( v->cols2[c].code ); free( v->cols2[c].val );
	}
}

/* initverticalw (side 1: rows of group 2 against column 0 of group 1, the
 * roles swapped) or a row of group 1 against group 2 */
static void various_match( const various_ws *v, const scoring *sc, const dp_various *d, double *match, int swapped,
                           char **seq1, const double *eff1, char **seq2, const double *eff2, int i1 )
{
	int c, lgthB = swapped ? v->lgth1 : v->lgth2;
	for( c=0; c<lgthB; c++ ) match[c] = 0.0;   /* fillzero */
	for( c=0; c<d->nclass; c++ )
	{
		if( swapped )
		{
			match_calc_add( sc->nalphabets, d->mats[c], match, v->cpmx2s[c], &v->cols1[c], i1, lgthB );
			if( v->nmask[c] )
				match_calc_del( sc, d->mats[c], match, seq2, eff2, seq1, eff1, i1, lgthB, v->nmask[c], v->mask2[c], v->mask1[c] );
		}
		else
		{
			match_calc_add( sc->nalphabets, d->mats[c], match, v->cpmx1s[c], &v->cols2[c], i1, lgthB );
			if( v->nmask[c] )
				match_calc_del( sc, d->mats[c], match, seq1, eff1, seq2, eff2, i1, lgthB, v->nmask[c], v->mask1[c], v->mask2[c] );
		}
	}
}

/* part_imp_match_out_vead_gapmap: w[j] += imp[r][start2+gapmap2[j]].  With
 * lo/hi, the cells of row r outside [lo[r], hi[r]] are +0.0 and are not
 * added (upstream adds them: that changes no value, only a -0.0 to +0.0,
 * which no comparison sees).  gapmap2 increases, so the read stretch is
 * one interval [a, b) of j. */
static void imp_row_add( double *w, double **imp, const int *lo, const int *hi, int r, int start2,
                         const int *gapmap2, int lgth2 )
{
	const double *row = imp[r] + start2;
	int j, a = 0, b = lgth2;
	if( lo )
	{
		int l = lo[r] - start2, h = hi[r] - start2, m, e;
		if( lo[r] > hi[r] ) return;
		for( a=0, e=lgth2; a<e; ) { m = ( a + e ) >> 1; if( gapmap2[m] < l ) a = m + 1; else e = m; }
		for( b=a, e=lgth2; b<e; ) { m = ( b + e ) >> 1; if( gapmap2[m] <= h ) b = m + 1; else e = m; }
	}
	for( j=a; j<b; j++ ) w[j] += row[gapmap2[j]];
}

double dp_align_profile_part( dp_workspace *ws, const scoring *sc, const dp_profile_args *a,
                              char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int alloclen,
                              double **imp, double *impmatch, int start1, int start2,
                              const int *gapmap1, const int *gapmap2 )
{
	int i, j, lasti, lastj, lgth1, lgth2, resultlen, mpi, *mp, **ijp;
	int nalphabets = sc->nalphabets;
	int rows1[26], rows2[26], nrows1, nrows2;
	double wm = 0.0, g, mi, *m, *currentw, *previousw, *wtmp;
	double fpenalty = (double)a->penalty;
	double *ogcp1, *ogcp2, *fgcp1, *fgcp2, *gapfreq1, *gapfreq2, headgapfreq1, headgapfreq2;
	double fgcp1va, ogcp1va, gf1va, gf1vapre;
	double **cpmx1, **cpmx2, *initverticalw, *lastverticalw;
	double (*dyn)[26] = a->dyn;
	char **mseq1, **mseq2, *mseqbuf;
	various_ws vw = { 0 };
	/* shift penalty (trywarp, no extension term here: USE_PENALTY_EX 0) */
	double fpenalty_shift = (double)sc->penalty_shift;
	int warpbase, warpn = 0, *warpis = NULL, *warpjs = NULL;
	int *warpi = NULL, *warpj = NULL, *prevwarpi = NULL, *prevwarpj = NULL;
	double *wmrecords = NULL, *prevwmrecords = NULL;

	lgth1 = (int)strlen( seq1[0] );
	lgth2 = (int)strlen( seq2[0] );
	if( lgth1 == 0 && lgth2 == 0 ) return 0.0;
	if( lgth1 == 0 )
	{
		for( i=0; i<icyc; i++ )
		{
			j = lgth2;
			seq1[i][j] = 0;
			while( j ) seq1[i][--j] = a->gapchar;
		}
		return 0.0;
	}
	if( lgth2 == 0 )
	{
		for( i=0; i<jcyc; i++ )
		{
			j = lgth1;
			seq2[i][j] = 0;
			while( j ) seq2[i][--j] = a->gapchar;
		}
		return 0.0;
	}

	warpbase = lgth1 + lgth2;
	if( sc->trywarp )
	{
		wmrecords = xcalloc( lgth2+1, sizeof( double ) );
		prevwmrecords = xcalloc( lgth2+1, sizeof( double ) );
		warpi = xcalloc( lgth2+1, sizeof( int ) );
		warpj = xcalloc( lgth2+1, sizeof( int ) );
		prevwarpi = xcalloc( lgth2+1, sizeof( int ) );
		prevwarpj = xcalloc( lgth2+1, sizeof( int ) );
		for( i=0; i<lgth2+1; i++ ) prevwarpi[i] = prevwarpj[i] = warpi[i] = warpj[i] = -warpbase;
	}

	grow_profile( ws, nalphabets, lgth1, lgth2 );
	mseq1 = xcalloc( icyc, sizeof( char * ) );
	mseq2 = xcalloc( jcyc, sizeof( char * ) );
	mseqbuf = xcalloc( (size_t)( icyc+jcyc ) * ( ws->pf.orlgth1 + ws->pf.orlgth2 + 200 ), 1 );
	for( i=0; i<icyc; i++ ) mseq1[i] = mseqbuf + (size_t)i * ( ws->pf.orlgth1 + ws->pf.orlgth2 + 200 );
	for( j=0; j<jcyc; j++ ) mseq2[j] = mseqbuf + (size_t)( icyc+j ) * ( ws->pf.orlgth1 + ws->pf.orlgth2 + 200 );

	ijp = get_ijp( ws, ws->pf.orlgth1 + 10, ws->pf.orlgth2 + 10 );
	m = ws->pf.m; mp = ws->pf.mp;
	ogcp1 = ws->pf.ogcp1; ogcp2 = ws->pf.ogcp2;
	fgcp1 = ws->pf.fgcp1; fgcp2 = ws->pf.fgcp2;
	gapfreq1 = ws->pf.gapfreq1; gapfreq2 = ws->pf.gapfreq2;
	cpmx1 = ws->pf.cpmx1; cpmx2 = ws->pf.cpmx2;
	initverticalw = ws->pf.initverticalw;
	lastverticalw = ws->pf.lastverticalw;

	dpu_cpmx_calc_new( sc, seq1, cpmx1, eff1, lgth1, icyc );
	dpu_cpmx_calc_new( sc, seq2, cpmx2, eff2, lgth2, jcyc );

	if( a->sgap1 )
	{
		dpu_new_OpeningGapCount( ogcp1, icyc, seq1, eff1, lgth1, a->sgap1 );
		dpu_new_OpeningGapCount( ogcp2, jcyc, seq2, eff2, lgth2, a->sgap2 );
		dpu_new_FinalGapCount( fgcp1, icyc, seq1, eff1, lgth1, a->egap1 );
		dpu_new_FinalGapCount( fgcp2, jcyc, seq2, eff2, lgth2, a->egap2 );
		dpu_outgapcount( &headgapfreq1, icyc, a->sgap1, eff1 );
		dpu_outgapcount( &headgapfreq2, jcyc, a->sgap2, eff2 );
		dpu_outgapcount( gapfreq1+lgth1, icyc, a->egap1, eff1 );
		dpu_outgapcount( gapfreq2+lgth2, jcyc, a->egap2, eff2 );
	}
	else
	{
		dpu_st_OpeningGapCount( ogcp1, icyc, seq1, eff1, lgth1 );
		dpu_st_OpeningGapCount( ogcp2, jcyc, seq2, eff2, lgth2 );
		dpu_st_FinalGapCount( fgcp1, icyc, seq1, eff1, lgth1 );
		dpu_st_FinalGapCount( fgcp2, jcyc, seq2, eff2, lgth2 );
		headgapfreq1 = 0.0;
		headgapfreq2 = 0.0;
		gapfreq1[lgth1] = 0.0;
		gapfreq2[lgth2] = 0.0;
	}

	if( a->legacygapcost == 0 )
	{
		dpu_gapcountf( gapfreq1, seq1, icyc, eff1, lgth1 );
		dpu_gapcountf( gapfreq2, seq2, jcyc, eff2, lgth2 );
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0 - gapfreq1[i];
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0 - gapfreq2[i];
		headgapfreq1 = 1.0 - headgapfreq1;
		headgapfreq2 = 1.0 - headgapfreq2;
	}
	else
	{
		for( i=0; i<lgth1+1; i++ ) gapfreq1[i] = 1.0;
		for( i=0; i<lgth2+1; i++ ) gapfreq2[i] = 1.0;
		headgapfreq1 = 1.0;
		headgapfreq2 = 1.0;
	}

	for( i=0; i<lgth1; i++ )
	{
		ogcp1[i] = 0.5 * ( 1.0 - ogcp1[i] ) * fpenalty * ( gapfreq1[i] );
		fgcp1[i] = 0.5 * ( 1.0 - fgcp1[i] ) * fpenalty * ( gapfreq1[i] );
	}
	for( i=0; i<lgth2; i++ )
	{
		ogcp2[i] = 0.5 * ( 1.0 - ogcp2[i] ) * fpenalty * ( gapfreq2[i] );
		fgcp2[i] = 0.5 * ( 1.0 - fgcp2[i] ) * fpenalty * ( gapfreq2[i] );
	}

	currentw = ws->pf.w1;
	previousw = ws->pf.w2;

	nrows1 = prof_rows( cpmx1, nalphabets, lgth1+1, rows1 );
	nrows2 = prof_rows( cpmx2, nalphabets, lgth2, rows2 );
	if( a->various )
	{
		various_init( &vw, sc, a->various, seq1, seq2, icyc, jcyc, lgth1, lgth2 );
		various_match( &vw, sc, a->various, initverticalw, 1, seq1, eff1, seq2, eff2, 0 );
	}
	else
		match_calc( ws, dyn, initverticalw, cpmx2, rows2, nrows2, cpmx1, rows1, nrows1, 0, lgth1 );
	for( i=0; i<lgth1; i++ )   /* part_imp_match_out_vead_tate_gapmap */
		initverticalw[i] += imp[start1+gapmap1[i]][gapmap2[0]+start2];
	if( a->various )
		various_match( &vw, sc, a->various, currentw, 0, seq1, eff1, seq2, eff2, 0 );
	else
	{
		match_reuse( ws, cpmx1, rows1, nrows1, lgth1+1, lgth2 );
		match_calc_reuse( ws, dyn, currentw, cpmx1, rows1, nrows1, cpmx2, rows2, nrows2, 0, lgth2 );
	}
	/* part_imp_match_out_vead_gapmap */
	imp_row_add( currentw, imp, a->implo, a->imphi, gapmap1[0]+start1, start2, gapmap2, lgth2 );

	/* outgap == 1 (dvtditr); no extension penalty in this aligner */
	for( i=1; i<lgth1+1; i++ )
		initverticalw[i] += ( ogcp1[0] * headgapfreq2 + fgcp1[i-1] * gapfreq2[0] );
	for( j=1; j<lgth2+1; j++ )
		currentw[j] += ( ogcp2[0] * headgapfreq1 + fgcp2[j-1] * gapfreq1[0] );

	for( j=1; j<lgth2+1; ++j )
	{
		m[j] = currentw[j-1] + ogcp1[1] * gapfreq2[j-1]; mp[j] = 0;
	}
#ifdef PF_SIMD
	pf_fill pff;
	const int pfon = !sc->trywarp && lgth1 > 0 && lgth2 > 0 && cmafft_simd()
	                 && pf_begin( ws, &pff, 0, 0.0, lgth1, lgth2, currentw, initverticalw[0], m,
	                              ogcp1, ogcp2, gapfreq1, gapfreq2 );
	const int pfchk = pfon && pf_check();
#endif
	lastverticalw[0] = currentw[lgth2-1];

	lasti = lgth1+1;
	lastj = lgth2+1;
	for( i=1; i<lasti; i++ )
	{
#ifdef PF_SIMD
		if( pfon )   /* the rows are W's */
		{
			previousw = pff.W + (size_t)( i-1 ) * pff.stride;
			currentw = pff.W + (size_t)i * pff.stride;
		}
		else
#endif
		{
		wtmp = previousw;
		previousw = currentw;
		currentw = wtmp;
		}
		previousw[0] = initverticalw[i-1];

		if( a->various )
			various_match( &vw, sc, a->various, currentw, 0, seq1, eff1, seq2, eff2, i );
		else
			match_calc_reuse( ws, dyn, currentw, cpmx1, rows1, nrows1, cpmx2, rows2, nrows2, i, lgth2 );
		imp_row_add( currentw, imp, a->implo, a->imphi, gapmap1[i]+start1, start2, gapmap2, lgth2 );
		currentw[0] = initverticalw[i];

		mi = previousw[0] + ogcp2[1] * gapfreq1[i-1]; mpi = 0;
		fgcp1va = fgcp1[i-1];
		ogcp1va = ogcp1[i];
		gf1va = gapfreq1[i];
		gf1vapre = gapfreq1[i-1];

		if( dp_cancelled( a, i ) )
		{
			if( a->various ) various_free( &vw, sc, a->various );
			free( mseq1 ); free( mseq2 ); free( mseqbuf );
			free( wmrecords ); free( prevwmrecords ); free( warpi ); free( warpj );
			free( prevwarpi ); free( prevwarpj ); free( warpis ); free( warpjs );
			return 0.0;
		}
		if( sc->trywarp )
		{
			/* partA__align's row with the shift penalty, as written */
			double *prevwmrecordspt = prevwmrecords, *wmrecordspt = wmrecords+1, *wmrecords1pt = wmrecords;
			int *warpipt = warpi+1, *warpjpt = warpj+1;
			double w = 0.0, curm;
			for( j=1; j<lastj; j++ )
			{
				int ij = 0;
				w = previousw[j-1];
				if( ( g = mi + fgcp2[j-1] * gf1va ) > w ) { w = g; ij = -( j - mpi ); }
				if( ( g = previousw[j-1] + ogcp2[j] * gf1vapre ) > mi ) { mi = g; mpi = j-1; }
				if( ( g = m[j] + fgcp1va * gapfreq2[j] ) > w ) { w = g; ij = +( i - mp[j] ); }
				if( ( g = previousw[j-1] + ogcp1va * gapfreq2[j-1] ) > m[j] ) { m[j] = g; mp[j] = i-1; }
				if( ( g = *prevwmrecordspt++ + fpenalty_shift ) > w )
				{
					if( warpn && prevwarpi[j-1] == warpis[warpn-1] && prevwarpj[j-1] == warpjs[warpn-1] )
						ij = warpbase + warpn - 1;
					else
					{
						ij = warpbase + warpn;
						warpis = realloc( warpis, sizeof( int ) * ( warpn+1 ) );
						warpjs = realloc( warpjs, sizeof( int ) * ( warpn+1 ) );
						if( !warpis || !warpjs ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
						warpis[warpn] = prevwarpi[j-1];
						warpjs[warpn] = prevwarpj[j-1];
						warpn++;
					}
					w = g;
				}
				curm = currentw[j] + w;
				if( *wmrecords1pt > *wmrecordspt )
				{
					*wmrecordspt = *wmrecords1pt;
					*warpipt = *( warpipt-1 );
					*warpjpt = *( warpjpt-1 );
				}
				if( curm > *wmrecordspt )
				{
					*wmrecordspt = curm;
					*warpipt = i;
					*warpjpt = j;
				}
				wmrecordspt++; wmrecords1pt++; warpipt++; warpjpt++;
				ijp[i][j] = ij;
				currentw[j] += w;
			}
			wm = w;
			lastverticalw[i] = currentw[lgth2-1];
			memcpy( prevwmrecords, wmrecords, lastj * sizeof( double ) );
			memcpy( prevwarpi, warpi, lastj * sizeof( int ) );
			memcpy( prevwarpj, warpj, lastj * sizeof( int ) );
			continue;
		}
#ifdef PF_SIMD
		pf_rowargs pra = { lgth2, fgcp1va, ogcp1va, gf1va, gf1vapre, previousw, fgcp2, ogcp2, gapfreq2, currentw, m };
		pf_snap pfs;
		if( pfchk ) pf_check_run( &pff, &pra, i, mi, &pfs );
		if( pfon && !pfchk ) { double w = 0.0; pf_row( &pff, &pra, i, &mi, &w ); wm = w; }
		else
#endif
		{
			/* upstream's row loop (as in dp_align_profile), indexed and
			 * branch-free; all four comparisons are '>' here */
			const double *restrict prev = previousw;
			double *restrict cur = currentw, *restrict mm = m;
			int *restrict mpp = mp, *restrict ijpi = ijp[i];
			const double *restrict gf2 = gapfreq2;
			double mi_ = mi, w = 0.0;
			int mpi_ = mpi;
			for( j=1; j<lastj; j++ )
			{
				const double pv = prev[j-1];
				double mj = mm[j];
				int ij, mpj = mpp[j];
				g = mi_ + fgcp2[j-1] * gf1va;
				ij = sel_gt_i( g, pv, -( j - mpi_ ), 0 );      w = sel_gt( g, pv );
				g = pv + ogcp2[j] * gf1vapre;   /* '>' here, as upstream (2018/Apr) */
				mpi_ = sel_gt_i( g, mi_, j-1, mpi_ );          mi_ = sel_gt( g, mi_ );
				g = mj + fgcp1va * gf2[j];
				ij = sel_gt_i( g, w, i - mpj, ij );            w = sel_gt( g, w );
				g = pv + ogcp1va * gf2[j-1];
				mpp[j] = sel_gt_i( g, mj, i-1, mpj );          mm[j] = sel_gt( g, mj );
				ijpi[j] = ij;
				cur[j] += w;
			}
			mi = mi_; mpi = mpi_; wm = w;
		}
#ifdef PF_SIMD
		if( pfchk ) pf_check_cmp( &pff, &pra, i, &pfs, mi, wm, ijp );
#endif
		lastverticalw[i] = currentw[lgth2-1];
	}

	{
		char **r1 = xcalloc( icyc, sizeof( char * ) ), **r2 = xcalloc( jcyc, sizeof( char * ) );
		memcpy( r1, mseq1, icyc * sizeof( char * ) );
		memcpy( r2, mseq2, jcyc * sizeof( char * ) );
#ifdef PF_SIMD
		if( pfon ) pf_prewalk( &pff, ijp, pfchk );
#endif
		traceback_part( impmatch, imp, seq1, seq2, r1, r2, ijp, icyc, jcyc, start1, start2, gapmap1, gapmap2, a->gapchar,
		                warpis, warpjs, warpbase );
		resultlen = (int)strlen( r1[0] );
		if( alloclen < resultlen || resultlen > MAXRESULTLEN )
		{
			fprintf( stderr, "alloclen=%d, resultlen=%d, N=%d\n", alloclen, resultlen, MAXRESULTLEN );
			fprintf( stderr, "LENGTH OVER!\n" );
			exit( 1 );
		}
		for( i=0; i<icyc; i++ ) strcpy( seq1[i], r1[i] );
		for( j=0; j<jcyc; j++ ) strcpy( seq2[j], r2[j] );
		free( r1 );
		free( r2 );
	}
	if( a->various ) various_free( &vw, sc, a->various );
	free( wmrecords ); free( prevwmrecords ); free( warpi ); free( warpj );
	free( prevwarpi ); free( prevwarpj ); free( warpis ); free( warpjs );
	free( mseq1 );
	free( mseq2 );
	free( mseqbuf );
	return wm;
}

