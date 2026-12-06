/* direction: --adjustdirection / --adjustdirectionaccurately
 * (upstream makedirectionlist.c, alg 'm', mode 'a'; setdirection.c;
 * sreverse/creverse in io.c).
 *
 * Each sequence, in "contrast" order, is compared in both orientations with
 * the sequences already oriented (at most reflim of them); it is reversed
 * if the reverse complement scores higher on average.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "sort.h"
#include "direction.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "scoring.h"
#include "pairwise.h"
#include "parallel.h"

#define END_OF_VEC -1
#define TSIZE 4096   /* 4^6 */

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* ---- reverse complement (io.c) ------------------------------------------ */

static char creverse( char f )
{
	switch( f )
	{
		case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
		case 'U': return 'A'; case 'M': return 'K'; case 'R': return 'Y'; case 'W': return 'W';
		case 'S': return 'S'; case 'Y': return 'R'; case 'K': return 'M'; case 'V': return 'B';
		case 'H': return 'D'; case 'D': return 'H'; case 'B': return 'V'; case 'N': return 'N';
		case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
		case 'u': return 'a'; case 'm': return 'k'; case 'r': return 'y'; case 'w': return 'w';
		case 's': return 's'; case 'y': return 'r'; case 'k': return 'm'; case 'v': return 'b';
		case 'h': return 'd'; case 'd': return 'h'; case 'b': return 'v'; case 'n': return 'n';
		default: return f;
	}
}

/* sreverse(): r = reverse complement of s; T -> U when U outnumbers T */
static void sreverse( char *r, const char *s )
{
	int numt = 0, numu = 0;
	size_t len = strlen( s ), k;
	for( k=0; k<len; k++ )
	{
		if( s[k] == 't' || s[k] == 'T' ) numt++;
		if( s[k] == 'u' || s[k] == 'U' ) numu++;
	}
	for( k=0; k<len; k++ ) r[len-1-k] = creverse( s[k] );
	r[len] = 0;
	if( numu > numt )
		for( k=0; k<len; k++ )
		{
			if( r[k] == 't' ) r[k] = 'u';
			else if( r[k] == 'T' ) r[k] = 'U';
		}
}

static void gappick0( char *aseq, const char *seq )
{
	for( ; *seq; seq++ ) if( *seq != '-' ) *aseq++ = *seq;
	*aseq = 0;
}

/* ---- 6-mers --------------------------------------------------------------- */

static void seq_grp_nuc( const scoring *sc, int *grp, const char *seq )
{
	int *grpbk = grp;
	for( ; *seq; seq++ )
	{
		int tmp = sc->amino_grp[(unsigned char)*seq];
		if( tmp < 4 ) *grp++ = tmp;
	}
	*grp = END_OF_VEC;
	if( grp - grpbk < 6 ) *grpbk = -1;
}

static void makepointtable_nuc( int *pointt, const int *n )
{
	int point;
	const int *p;
	if( *n == -1 ) { *pointt = -1; return; }
	p = n;
	point  = *n++ * 1024;
	point += *n++ *  256;
	point += *n++ *   64;
	point += *n++ *   16;
	point += *n++ *    4;
	point += *n++;
	*pointt++ = point;
	while( *n != END_OF_VEC )
	{
		point -= *p++ * 1024;
		point *= 4;
		point += *n++;
		*pointt++ = point;
	}
	*pointt = END_OF_VEC;
}

static void makecompositiontable_p( int *table, const int *pointt )
{
	int point;
	while( ( point = *pointt++ ) != END_OF_VEC ) table[point]++;
}

/* number of 6-mers of pointt that are also counted in table (with
 * multiplicity); memo is TSIZE zeros on entry and on return */
static int localcommonsextet_p2( const int *table, const int *pointt, int *memo, int *ct )
{
	int value = 0, point, *cp = ct;
	unsigned int tmp;
	if( *pointt == -1 ) return 0;
	while( ( point = *pointt++ ) != END_OF_VEC )
	{
		tmp = memo[point]++;
		if( tmp < (unsigned int)table[point] ) value++;   /* as upstream: unsigned comparison */
		if( tmp == 0 ) *cp++ = point;
	}
	*cp = END_OF_VEC;
	for( cp=ct; *cp != END_OF_VEC; cp++ ) memo[*cp] = 0;
	return value;
}

/* ---- contrast order ------------------------------------------------------- */

typedef struct { int pos; double dif; } contrastarr;

static int compfunc( const void *a, const void *b )
{
	return ((const contrastarr *)b)->dif - ((const contrastarr *)a)->dif;   /* int conversion, as upstream */
}

/* order[i] = shift + positions sorted by res, descending (qsort, as upstream) */
static void sort_contrast( int *order, const double *res, int n, int shift )
{
	contrastarr *arr = xcalloc( n, sizeof *arr );
	int i;
	for( i=0; i<n; i++ ) { arr[i].pos = i; arr[i].dif = res[i]; }
	glibc_qsort( arr, n, sizeof *arr, compfunc );
	for( i=0; i<n; i++ ) order[i] = arr[i].pos + shift;
	free( arr );
}

/* ---- the local alignment scores, in parallel (accurate mode) ----------- */

/* Each score is an integer from one local alignment; the scores of a step
 * are summed in index order afterwards, so computing them in parallel
 * (one pairwise workspace per thread) gives the same result. */
typedef struct {
	const scoring *sc;
	pairwise_ws **pw;
	char **seq;
	const char *fwd, *rev;   /* step 2: the sequence in both orientations */
	const int *map;
	int *resf, *resr;
	int istart;              /* self scores: res[j] for seq[istart+j] */
	double *res;
} dir_par;

static void dir_step_score( void *vctx, int tid, int j )
{
	dir_par *d = vctx;
	d->resf[j] = (int)pairwise_local_score( d->pw[tid], d->sc, d->fwd, d->seq[d->map[j]] );
	d->resr[j] = (int)pairwise_local_score( d->pw[tid], d->sc, d->rev, d->seq[d->map[j]] );
}

static void dir_self_score( void *vctx, int tid, int j )
{
	dir_par *d = vctx;
	const char *s = d->seq[d->istart+j];
	char *rev = xcalloc( strlen( s ) + 1, 1 );
	sreverse( rev, s );
	d->res[j] = pairwise_local_score( d->pw[tid], d->sc, s, s );
	d->res[j] -= pairwise_local_score( d->pw[tid], d->sc, s, rev );
	free( rev );
}

/* ---- makedirectionlist ---------------------------------------------------- */

char *direction_list( const char *text, size_t len, int nadd, int accurate, int nthreads )
{
	seqset in;
	char seqtype = 0, *dir, **seq, *tmpseq, *revseq;
	int njob, nlenmax = 0, i, j, ic, istart, iend, maxl = 0;
	int reflim = accurate ? 100 : 5000;
	int **pointt = NULL, **pointt_rev = NULL, **spointt = NULL;
	int *grpseq, *resf, *resr, *map, *contrastorder, *memo = NULL, *ct = NULL;
	scoring_opts so;
	scoring sc;
	pairwise_ws **pw = NULL;
	int nth = par_nthreads( nthreads ) > 1 ? par_nthreads( nthreads ) : 1;
	dir_par dp;

	memset( &in, 0, sizeof in );
	if( seqset_parse_input( &in, text, len, &seqtype ) ) return NULL;
	njob = in.n;
	seq = in.seq;
	dir = xcalloc( njob + 1, 1 );
	memset( dir, 'F', njob );

	if( seqtype != 'd' )   /* "Not necessary!" */
	{
		seqset_free( &in );
		return dir;
	}

	/* constants() with makedirectionlist's defaults (no model options) */
	scoring_opts_default( &so );
	so.seqtype = 'd';
	so.nblosum = 0;
	so.pamN = 200;
	so.kimuraR = 2;
	so.ppenalty = so.ppenalty_ex = so.poffset = SCORING_NOTSPECIFIED;
	so.ppenalty_dist = 0;
	so.fftscore = 0;
	if( scoring_init( &sc, &so, njob, seq ) ) exit( 1 );
	if( scoring_check_alphabet( &sc, njob, seq ) ) { seqset_free( &in ); free( dir ); return NULL; }

	for( i=0; i<njob; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	tmpseq = xcalloc( ( nlenmax > 256 ? nlenmax : 256 ) + 1, 1 );
	revseq = xcalloc( nlenmax + 1, 1 );
	grpseq = xcalloc( nlenmax + 1, sizeof( int ) );
	resf = xcalloc( njob, sizeof( int ) );
	resr = xcalloc( njob, sizeof( int ) );
	map = xcalloc( njob, sizeof( int ) );
	contrastorder = xcalloc( njob, sizeof( int ) );

	for( i=0; i<njob; i++ )
	{
		int l;
		gappick0( tmpseq, seq[i] );
		l = (int)strlen( tmpseq );
		if( l > maxl ) maxl = l;
	}

	memset( &dp, 0, sizeof dp );
	if( accurate )
	{
		pw = xcalloc( nth, sizeof( pairwise_ws * ) );
		for( i=0; i<nth; i++ ) pw[i] = pairwise_ws_new( &sc );
		dp.sc = &sc;
		dp.pw = pw;
		dp.seq = seq;
		dp.map = map;
		dp.resf = resf;
		dp.resr = resr;
	}
	else
	{
		spointt = xcalloc( njob, sizeof( int * ) );
		pointt = xcalloc( njob, sizeof( int * ) );
		pointt_rev = xcalloc( njob, sizeof( int * ) );
		for( i=0; i<njob; i++ )
		{
			pointt[i] = xcalloc( nlenmax + 1, sizeof( int ) );
			pointt_rev[i] = xcalloc( nlenmax + 1, sizeof( int ) );
		}
		memo = xcalloc( TSIZE, sizeof( int ) );
		ct = xcalloc( ( maxl < TSIZE ? maxl : TSIZE ) + 1, sizeof( int ) );

		/* Step 1: point tables (the existing sequences forward only) */
		iend = nadd ? njob - nadd : 0;
		for( i=0; i<iend; i++ )
		{
			gappick0( tmpseq, seq[i] );
			strcpy( seq[i], tmpseq );
			seq_grp_nuc( &sc, grpseq, tmpseq );
			makepointtable_nuc( pointt[i], grpseq );
			spointt[i] = pointt[i];
		}
		istart = nadd ? njob - nadd : 0;
		for( i=istart; i<njob; i++ )
		{
			gappick0( tmpseq, seq[i] );
			strcpy( seq[i], tmpseq );
			sreverse( revseq, tmpseq );
			seq_grp_nuc( &sc, grpseq, tmpseq );
			makepointtable_nuc( pointt[i], grpseq );
			seq_grp_nuc( &sc, grpseq, revseq );
			makepointtable_nuc( pointt_rev[i], grpseq );
			spointt[i] = pointt[i];
		}
	}

	/* contrast order: how much better a sequence matches itself than its
	 * reverse complement */
	if( nadd )
	{
		for( i=0; i<njob-nadd; i++ ) contrastorder[i] = i;
		istart = njob - nadd;
		iend = nadd;
	}
	else
	{
		istart = 0;
		iend = njob;
	}
	{
		double *res = xcalloc( iend, sizeof( double ) );
		if( accurate )
		{
			/* selfdpthread: on the sequences as read (gaps included) */
			dp.istart = istart;
			dp.res = res;
			par_for( nth, iend, dir_self_score, &dp );
		}
		else
		{
			for( j=0; j<iend; j++ )
			{
				int *table1 = xcalloc( TSIZE, sizeof( int ) );
				makecompositiontable_p( table1, pointt[istart+j] );
				res[j] = localcommonsextet_p2( table1, pointt[istart+j], memo, ct );
				memset( table1, 0, TSIZE * sizeof( int ) );
				makecompositiontable_p( table1, pointt_rev[istart+j] );
				res[j] -= localcommonsextet_p2( table1, pointt[istart+j], memo, ct );
				free( table1 );
			}
		}
		sort_contrast( contrastorder + istart, res, iend, istart );
		free( res );
	}

	/* the references: existing sequences (--add*) or the first in contrast order */
	iend = nadd ? njob - nadd : 1;
	for( i=0; i<iend; i++ )
	{
		ic = contrastorder[i];
		gappick0( tmpseq, seq[ic] );
		strcpy( seq[ic], tmpseq );
		dir[ic] = 'F';
	}

	/* Step 2 */
	istart = nadd ? njob - nadd : 1;
	for( i=istart; i<njob; i++ )
	{
		int *table1 = NULL, *table1_rev = NULL;
		double res_forward, res_reverse;

		ic = contrastorder[i];
		gappick0( tmpseq, seq[ic] );
		strcpy( seq[ic], tmpseq );
		sreverse( revseq, tmpseq );

		if( !accurate )
		{
			table1 = xcalloc( TSIZE, sizeof( int ) );
			table1_rev = xcalloc( TSIZE, sizeof( int ) );
			makecompositiontable_p( table1, pointt[ic] );
			makecompositiontable_p( table1_rev, pointt_rev[ic] );
		}

		iend = nadd ? njob - nadd : i;   /* makedirectionlist always gets -F */
		for( j=0; j<iend; j++ ) map[j] = contrastorder[j];
		if( iend > reflim ) iend = reflim;   /* approximation */

		if( accurate )
		{
			dp.fwd = tmpseq;
			dp.rev = revseq;
			par_for( nth, iend, dir_step_score, &dp );
		}
		else
			for( j=0; j<iend; j++ )
			{
				resf[j] = localcommonsextet_p2( table1, spointt[map[j]], memo, ct );
				resr[j] = localcommonsextet_p2( table1_rev, spointt[map[j]], memo, ct );
			}

		/* mode 'a': averages */
		res_reverse = 0.0;
		for( j=0; j<iend; j++ ) res_reverse += (double)resr[j];
		res_reverse /= (double)iend;
		res_forward = 0.0;
		for( j=0; j<iend; j++ ) res_forward += (double)resf[j];
		res_forward /= (double)iend;

		if( res_reverse > res_forward )
		{
			strcpy( seq[ic], revseq );
			dir[ic] = 'R';
			if( !accurate ) spointt[ic] = pointt_rev[ic];
		}
		else
		{
			dir[ic] = 'F';
			if( !accurate ) spointt[ic] = pointt[ic];
		}
		free( table1 );
		free( table1_rev );
	}

	/* the first sequence keeps its direction */
	if( dir[0] == 'R' )
		for( j=0; j<njob; j++ ) dir[j] = ( dir[j] == 'R' ) ? 'F' : 'R';

	free( tmpseq ); free( revseq ); free( grpseq );
	free( resf ); free( resr ); free( map ); free( contrastorder );
	free( memo ); free( ct );
	if( pointt )
	{
		for( i=0; i<njob; i++ ) { free( pointt[i] ); free( pointt_rev[i] ); }
		free( pointt ); free( pointt_rev ); free( spointt );
	}
	if( pw ) { for( i=0; i<nth; i++ ) pairwise_ws_free( pw[i] ); free( pw ); }
	seqset_free( &in );
	return dir;
}

/* ---- setdirection --------------------------------------------------------- */

void direction_apply( seqset *s, const char *dir, int show_R )
{
	int i;
	for( i=0; i<s->n; i++ )
	{
		char *r, *name;
		size_t l;
		if( dir[i] != 'R' ) continue;
		r = xcalloc( strlen( s->seq[i] ) + 1, 1 );
		sreverse( r, s->seq[i] );
		free( s->seq[i] );
		s->seq[i] = r;
		if( show_R )
		{
			l = strlen( s->name[i] );
			if( l > 253 ) l = 253;   /* strncpy( tmpseq, name+1, B-3 ) */
			name = xcalloc( l + 4, 1 );
			memcpy( name, "_R_", 3 );
			memcpy( name + 3, s->name[i], l );
			free( s->name[i] );
			s->name[i] = name;
		}
		else if( strlen( s->name[i] ) > 253 )
			s->name[i][253] = 0;
	}
}

char *seqset_to_fasta( const seqset *s, size_t *len )
{
	size_t cap = 1, n = 0;
	char *out;
	int i;
	for( i=0; i<s->n; i++ ) cap += strlen( s->name[i] ) + strlen( s->seq[i] ) + 3;
	out = xcalloc( cap, 1 );
	for( i=0; i<s->n; i++ ) n += sprintf( out + n, ">%s\n%s\n", s->name[i], s->seq[i] );
	*len = n;
	return out;
}
