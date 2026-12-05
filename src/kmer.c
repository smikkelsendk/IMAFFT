/* kmer: k-mer based distances between unaligned sequences.
 *
 * Port of the 6-mer distance calculation in MAFFT's disttbfast.c
 * (seq_grp, makepointtable, makecompositiontable_p, commonsextet_p).
 * Residues are first reduced to a 6-letter (protein) or 4-letter
 * (nucleotide) alphabet; the distance is derived from the number of shared
 * 6-tuples, normalised by sequence lengths.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "kmer.h"
#include "parallel.h"
#include "halfmtx.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define END_OF_VEC -1

#define PLENFACA 0.01
#define PLENFACB 10000
#define PLENFACC 10000
#define PLENFACD 0.1
#define D6LENFACA 0.01
#define D6LENFACB 2500
#define D6LENFACC 2500
#define D6LENFACD 0.1

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* Residues -> reduced alphabet codes, terminated by END_OF_VEC.  A sequence
 * shorter than one tuple gets code -1 at its start (no tuples). */
static void seq_grp( const scoring *sc, int *grp, const char *seq, int *nunknown )
{
	int *grpbk = grp;
	if( sc->seqtype == 'd' )
	{
		while( *seq )
		{
			int tmp = sc->amino_grp[(unsigned char)*seq++];
			if( tmp < 4 ) *grp++ = tmp;
			else ( *nunknown )++;
		}
	}
	else
	{
		while( *seq )
		{
			int tmp = sc->amino_grp[(unsigned char)*seq++];
			if( tmp < 6 ) *grp++ = tmp;
			else ( *nunknown )++;
		}
	}
	*grp = END_OF_VEC;
	if( grp - grpbk < 6 ) *grpbk = -1;
}

/* Codes -> rolling 6-tuple indices (base 4 or 6). */
static void makepointtable( int *pointt, const int *n, int base )
{
	int point, b5 = base*base*base*base*base;
	const int *p;

	if( *n == -1 )
	{
		*pointt = -1;
		return;
	}
	p = n;
	point  = *n++ * b5;
	point += *n++ * base*base*base*base;
	point += *n++ * base*base*base;
	point += *n++ * base*base;
	point += *n++ * base;
	point += *n++;
	*pointt++ = point;
	while( *n != END_OF_VEC )
	{
		point -= *p++ * b5;
		point *= base;
		point += *n++;
		*pointt++ = point;
	}
	*pointt = END_OF_VEC;
}

/* Number of tuples of pointt that also occur in the composition table,
 * counting multiplicities up to the table's count. memo/ct are scratch. */
static int common_tuples( const int *table, const int *pointt, int *memo, int *ct )
{
	int value = 0, point, *cp;
	unsigned int tmp;

	if( *pointt == -1 ) return 0;
	cp = ct;
	while( ( point = *pointt++ ) != END_OF_VEC )
	{
		tmp = memo[point]++;
		if( tmp < (unsigned int)table[point] ) value++;
		if( tmp == 0 ) *cp++ = point;
	}
	*cp = END_OF_VEC;
	cp = ct;
	while( *cp != END_OF_VEC ) memo[*cp++] = 0;
	return value;
}

/* one row of shared-tuple counts: mtx[i][j-i] for j >= i */
typedef struct {
	int nseq, tsize, nthreads;
	int **pointt, **memo, **ct, **table;
	hdist **mtx;
} kmer_rows;

#ifdef CMAFFT_KMER_PAIRWISE   /* the pairwise loop, for comparison */
static void kmer_row( void *ctx, int tid, int i )
{
	kmer_rows *r = ctx;
	int j, *table = r->table[tid];
	const int *p;
	if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i+1, r->nseq );
	for( p=r->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	for( j=i; j<r->nseq; j++ )
		r->mtx[i][j-i] = (double)common_tuples( table, r->pointt[j], r->memo[tid], r->ct[tid] );
	for( p=r->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
}
#endif

/* ---- inverted index ------------------------------------------------------
 *
 * common_tuples( table of i, tuples of j ) is the size of the multiset
 * intersection, the sum over tuples t of min( count_i[t], count_j[t] ).
 * The all-pairs matrix gets the same integers row by row from an index:
 * for every distinct tuple of i, the sequences j >= i that contain it
 * (ascending) and their counts.  Work per row is the summed length of
 * those lists instead of a pass over every other sequence's tuples. */
typedef struct {
	int nseq, tsize;
	int *off;              /* off[t]..off[t+1]-1: postings of tuple t */
	int *pseq, *pcnt;      /* sequence, count (sequences ascending) */
	int *uoff;             /* uoff[i]..uoff[i+1]-1: distinct tuples of i */
	int *utup, *ucnt;
	int nthreads;
	int **acc;             /* per thread: acc[j] for the current row */
	hdist **mtx;
} kmer_index;

static void index_build( kmer_index *x, int nseq, int tsize, int **pointt )
{
	int i, t, *cnt = xcalloc( tsize, sizeof( int ) ), *fill;
	long total = 0;
	const int *p;

	x->nseq = nseq;
	x->tsize = tsize;
	x->uoff = xcalloc( (size_t)nseq + 1, sizeof( int ) );
	x->off = xcalloc( (size_t)tsize + 1, sizeof( int ) );
	/* distinct tuples per sequence, and postings per tuple */
	for( i=0; i<nseq; i++ )
	{
		int nu = 0;
		for( p=pointt[i]; *p != END_OF_VEC; p++ ) if( cnt[*p]++ == 0 ) { nu++; x->off[*p]++; }
		for( p=pointt[i]; *p != END_OF_VEC; p++ ) cnt[*p] = 0;
		x->uoff[i+1] = x->uoff[i] + nu;
	}
	total = x->uoff[nseq];
	for( t=0, i=0; t<=tsize; t++ ) { int c = x->off[t]; x->off[t] = i; i += t < tsize ? c : 0; }
	x->utup = xcalloc( (size_t)total + 1, sizeof( int ) );
	x->ucnt = xcalloc( (size_t)total + 1, sizeof( int ) );
	x->pseq = xcalloc( (size_t)total + 1, sizeof( int ) );
	x->pcnt = xcalloc( (size_t)total + 1, sizeof( int ) );
	fill = xcalloc( tsize, sizeof( int ) );
	for( t=0; t<tsize; t++ ) fill[t] = x->off[t];
	for( i=0; i<nseq; i++ )
	{
		int u = x->uoff[i];
		for( p=pointt[i]; *p != END_OF_VEC; p++ ) cnt[*p]++;
		for( p=pointt[i]; *p != END_OF_VEC; p++ )
			if( cnt[*p] )
			{
				x->utup[u] = *p;
				x->ucnt[u++] = cnt[*p];
				x->pseq[fill[*p]] = i;
				x->pcnt[fill[*p]++] = cnt[*p];
				cnt[*p] = 0;
			}
	}
	free( fill );
	free( cnt );
}

static void index_free( kmer_index *x )
{
	int t;
	free( x->off ); free( x->pseq ); free( x->pcnt );
	free( x->uoff ); free( x->utup ); free( x->ucnt );
	for( t=0; t<x->nthreads; t++ ) free( x->acc[t] );
	free( x->acc );
}

static void index_row( void *ctx, int tid, int i )
{
	kmer_index *x = ctx;
	int *acc = x->acc[tid], u, j;
	if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i+1, x->nseq );
	for( u=x->uoff[i]; u<x->uoff[i+1]; u++ )
	{
		int t = x->utup[u], ci = x->ucnt[u], lo = x->off[t], hi = x->off[t+1], k;
		/* first posting with sequence >= i */
		while( lo < hi )
		{
			int mid = lo + ( hi - lo ) / 2;
			if( x->pseq[mid] < i ) lo = mid + 1; else hi = mid;
		}
		for( k=lo; k<x->off[t+1]; k++ )
		{
			int cj = x->pcnt[k];
			acc[x->pseq[k]] += cj < ci ? cj : ci;
		}
	}
	for( j=i; j<x->nseq; j++ )
	{
		x->mtx[i][j-i] = (double)acc[j];
		acc[j] = 0;
	}
}

/* Point tables and ungapped lengths of all sequences (shared set-up of
 * both distance calculations). */
typedef struct {
	int tsize, maxl, nseq_;
	double lenfaca, lenfacb, lenfacc, lenfacd;
	int *nogaplen, **pointt;
} kmer_prep;

static void prep_tables( const scoring *sc, int nseq, char **seq, int *nunknown, kmer_prep *k )
{
	int i, nlenmax = 0, *grpseq;
	char *tmpseq;

	for( i=0; i<nseq; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	if( sc->seqtype == 'd' )
	{
		k->tsize = 4*4*4*4*4*4;
		k->lenfaca = D6LENFACA; k->lenfacb = D6LENFACB; k->lenfacc = D6LENFACC; k->lenfacd = D6LENFACD;
	}
	else
	{
		k->tsize = 6*6*6*6*6*6;
		k->lenfaca = PLENFACA; k->lenfacb = PLENFACB; k->lenfacc = PLENFACC; k->lenfacd = PLENFACD;
	}
	tmpseq = xcalloc( nlenmax + 1, 1 );
	grpseq = xcalloc( nlenmax + 1, sizeof( int ) );
	k->nogaplen = xcalloc( nseq, sizeof( int ) );
	k->pointt = xcalloc( nseq, sizeof( int * ) );
	*nunknown = 0;
	k->maxl = 0;
	for( i=0; i<nseq; i++ )
	{
		const char *s;
		char *t = tmpseq;
		for( s=seq[i]; *s; s++ ) if( *s != '-' ) *t++ = *s;
		*t = 0;
		k->nogaplen[i] = (int)( t - tmpseq );
		if( k->nogaplen[i] > k->maxl ) k->maxl = k->nogaplen[i];
		k->pointt[i] = xcalloc( k->nogaplen[i] + 1 > 1 ? (size_t)k->nogaplen[i] + 1 : 2, sizeof( int ) );
		seq_grp( sc, grpseq, tmpseq, nunknown );
		makepointtable( k->pointt[i], grpseq, sc->seqtype == 'd' ? 4 : 6 );
	}
	free( grpseq );
	free( tmpseq );
}

static void prep_free( int nseq, kmer_prep *k )
{
	int i;
	for( i=0; i<nseq; i++ ) free( k->pointt[i] );
	free( k->pointt );
	free( k->nogaplen );
}

/* per-thread scratch for common_tuples */
typedef struct {
	int nthreads;
	int **memo, **ct, **table;
} kmer_scratch;

static void scratch_alloc( kmer_scratch *w, int nthreads, int tsize, int maxl )
{
	int t;
	w->nthreads = nthreads;
	w->memo = xcalloc( nthreads, sizeof( int * ) );
	w->ct = xcalloc( nthreads, sizeof( int * ) );
	w->table = xcalloc( nthreads, sizeof( int * ) );
	for( t=0; t<nthreads; t++ )
	{
		w->memo[t] = xcalloc( tsize, sizeof( int ) );
		w->ct[t] = xcalloc( ( maxl < tsize ? maxl : tsize ) + 1, sizeof( int ) );
		w->table[t] = xcalloc( tsize, sizeof( int ) );
	}
}

static void scratch_free( kmer_scratch *w )
{
	int t;
	for( t=0; t<w->nthreads; t++ ) { free( w->memo[t] ); free( w->ct[t] ); free( w->table[t] ); }
	free( w->memo ); free( w->ct ); free( w->table );
}

typedef struct {
	const kmer_prep *k;
	hdist **mtx;
	int nseq;
} norm_ctx;

static void norm_row( void *vctx, int tid, int i )
{
	norm_ctx *c = vctx;
	const kmer_prep *k = c->k;
	hdist **mtx = c->mtx;
	int j;
	(void)tid;
	for( j=i+1; j<c->nseq; j++ )
	{
		double longer, shorter, lenfac, bunbo;
		if( k->nogaplen[i] > k->nogaplen[j] )
		{
			longer = (double)k->nogaplen[i];
			shorter = (double)k->nogaplen[j];
		}
		else
		{
			longer = (double)k->nogaplen[j];
			shorter = (double)k->nogaplen[i];
		}
		lenfac = 1.0 / ( shorter / longer * k->lenfacd + k->lenfacb / ( longer + k->lenfacc ) + k->lenfaca );
		bunbo = mtx[i][0] < mtx[j][0] ? mtx[i][0] : mtx[j][0];
		if( bunbo == 0.0 )
			mtx[i][j-i] = 2.0;
		else
			mtx[i][j-i] = ( 1.0 - mtx[i][j-i] / bunbo ) * lenfac * 2.0;
	}
}

hdist **kmer_distance_matrix( const scoring *sc, int nseq, char **seq, int *nunknown, int nthreads )
{
	hdist **mtx;
	kmer_prep k;
	kmer_scratch w;
	kmer_rows r;

	prep_tables( sc, nseq, seq, nunknown, &k );
	mtx = halfmtx_alloc( nseq );
#ifdef CMAFFT_KMER_PAIRWISE
	scratch_alloc( &w, par_nthreads( nthreads ), k.tsize, k.maxl );
	r.nseq = nseq;
	r.tsize = k.tsize;
	r.pointt = k.pointt;
	r.mtx = mtx;
	r.nthreads = w.nthreads;
	r.memo = w.memo;
	r.ct = w.ct;
	r.table = w.table;
	par_for( r.nthreads, nseq, kmer_row, &r );
	scratch_free( &w );
#else
	{
		kmer_index x;
		int t;
		(void)r; (void)w;
		index_build( &x, nseq, k.tsize, k.pointt );
		x.mtx = mtx;
		x.nthreads = par_nthreads( nthreads );
		x.acc = xcalloc( x.nthreads, sizeof( int * ) );
		for( t=0; t<x.nthreads; t++ ) x.acc[t] = xcalloc( (size_t)nseq, sizeof( int ) );
		par_for( x.nthreads, nseq, index_row, &x );
		index_free( &x );
	}
#endif
	fprintf( stderr, "\ndone.\n\n" );

	{
		/* counts -> distances, row by row (rows i < nseq-1; the diagonal,
		 * the self counts, is read by every row and changed by none) */
		norm_ctx nc;
		nc.k = &k;
		nc.mtx = mtx;
		nc.nseq = nseq;
		par_for( par_nthreads( nthreads ), nseq-1, norm_row, &nc );
	}
	prep_free( nseq, &k );
	return mtx;
}

/* ---- existing x all (addsingle's ktupledistancematrix) ---------------- */

typedef struct {
	const kmer_prep *k;
	kmer_scratch *w;
	int nseq, norg;
	double *selfscore;
	hdist **imtx;
	double **nmtx;
} add_ctx;

static void add_self_row( void *vctx, int tid, int i )
{
	add_ctx *c = vctx;
	int *table = c->w->table[tid];
	const int *p;
	for( p=c->k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	c->selfscore[i] = (double)common_tuples( table, c->k->pointt[i], c->w->memo[tid], c->w->ct[tid] );
	for( p=c->k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
}

static void add_row( void *vctx, int tid, int i )
{
	add_ctx *c = vctx;
	const kmer_prep *k = c->k;
	int j, *table = c->w->table[tid];
	const int *p;
	if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i+1, c->norg );
	for( p=k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	for( j=i+1; j<c->nseq; j++ )
	{
		double mtxv = (double)common_tuples( table, k->pointt[j], c->w->memo[tid], c->w->ct[tid] );
		double longer, shorter, lenfac, bunbo, d;
		if( k->nogaplen[i] > k->nogaplen[j] )
		{
			longer = (double)k->nogaplen[i];
			shorter = (double)k->nogaplen[j];
		}
		else
		{
			longer = (double)k->nogaplen[j];
			shorter = (double)k->nogaplen[i];
		}
		lenfac = 1.0 / ( shorter / longer * k->lenfacd + k->lenfacb / ( longer + k->lenfacc ) + k->lenfaca );
		bunbo = c->selfscore[i] < c->selfscore[j] ? c->selfscore[i] : c->selfscore[j];
		/* maxdist ( = 2 ) * ( 1.0 - mtxv / bunbo ) * lenfac */
		d = bunbo == 0.0 ? 2.0 : 2.0 * ( 1.0 - mtxv / bunbo ) * lenfac;
		if( j < c->norg ) c->imtx[i][j-i] = d;
		else c->nmtx[i][j-c->norg] = d;
	}
	for( p=k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
}

void kmer_distance_add( const scoring *sc, int nseq, int norg, char **seq, hdist **imtx, double **nmtx,
                        int *nunknown, int nthreads )
{
	kmer_prep k;
	kmer_scratch w;
	add_ctx c;

	fprintf( stderr, "\n\nMaking a distance matrix ..\n" );
	prep_tables( sc, nseq, seq, nunknown, &k );
	if( *nunknown ) fprintf( stderr, "\nThere are %d ambiguous characters\n", *nunknown );
	scratch_alloc( &w, par_nthreads( nthreads ), k.tsize, k.maxl );
	memset( &c, 0, sizeof c );
	c.k = &k;
	c.w = &w;
	c.nseq = nseq;
	c.norg = norg;
	c.imtx = imtx;
	c.nmtx = nmtx;
	c.selfscore = xcalloc( nseq, sizeof( double ) );
	par_for( w.nthreads, nseq, add_self_row, &c );
	par_for( w.nthreads, norg, add_row, &c );
	free( c.selfscore );
	scratch_free( &w );
	prep_free( nseq, &k );
	fprintf( stderr, "\ndone.\n\n" );
}

/* ---- nearest earlier sequence (disttbfast's compact tree, step 1) ------ */

double kmer_preferenceval( int ori, int pos, int max )
{
	pos -= ori;
	if( pos < 0 ) pos += max;
	return 0.00000000000001 * pos;
}

typedef struct {
	kmer_prep *k;
	kmer_scratch *w;
	const int *selfscore;
	double *mindist;
	int *nearest;
} nearest_ctx;

/* Row i of compactdisthalfmtxthread: j from i-1 down to 0, distcompact()
 * plus the tie-breaking preference, strictly smaller wins. */
static void nearest_row( void *vctx, int tid, int i )
{
	nearest_ctx *c = vctx;
	kmer_prep *k = c->k;
	int j, *table = c->w->table[tid], nearest = -1, nogaplen_i = k->nogaplen[i];
	double mindist = 999.9;
	const int *p;

	for( p=k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	for( j=i-1; j>-1; j-- )
	{
		double longer, shorter, lenfac, tmpdist, tmpdistx;
		if( nogaplen_i > k->nogaplen[j] )
		{
			longer = (double)nogaplen_i;
			shorter = (double)k->nogaplen[j];
		}
		else
		{
			longer = (double)k->nogaplen[j];
			shorter = (double)nogaplen_i;
		}
		lenfac = 1.0 / ( shorter / longer * k->lenfacd + k->lenfacb / ( longer + k->lenfacc ) + k->lenfaca );
		if( c->selfscore[i] == 0 || c->selfscore[j] == 0 )
			tmpdist = 2.0;
		else
		{
			int ss = c->selfscore[i] < c->selfscore[j] ? c->selfscore[i] : c->selfscore[j];
			tmpdist = ( 1.0 - (double)common_tuples( table, k->pointt[j], c->w->memo[tid], c->w->ct[tid] ) / ss ) * lenfac * 2.0;
		}
		tmpdistx = tmpdist + kmer_preferenceval( i, j, k->nseq_ );
		if( tmpdistx < mindist )
		{
			mindist = tmpdistx;
			nearest = j;
		}
	}
	for( p=k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
	c->mindist[i] = mindist;
	c->nearest[i] = nearest;
}

static void selfscore_row( void *vctx, int tid, int i )
{
	nearest_ctx *c = vctx;
	int *table = c->w->table[tid];
	const int *p;
	if( *c->k->pointt[i] == -1 ) { ((int *)c->selfscore)[i] = 0; return; }
	for( p=c->k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p]++;
	((int *)c->selfscore)[i] = common_tuples( table, c->k->pointt[i], c->w->memo[tid], c->w->ct[tid] );
	for( p=c->k->pointt[i]; *p != END_OF_VEC; p++ ) table[*p] = 0;
}

void kmer_nearest( const scoring *sc, int nseq, char **seq, double *mindist, int *nearest,
                   int *nunknown, int nthreads )
{
	int i;
	kmer_prep k;
	kmer_scratch w;
	nearest_ctx c;

	prep_tables( sc, nseq, seq, nunknown, &k );
	k.nseq_ = nseq;
	scratch_alloc( &w, par_nthreads( nthreads ), k.tsize, k.maxl );
	c.k = &k;
	c.w = &w;
	c.selfscore = xcalloc( nseq, sizeof( int ) );
	c.mindist = mindist;
	c.nearest = nearest;
	par_for( w.nthreads, nseq, selfscore_row, &c );
	par_for( w.nthreads, nseq, nearest_row, &c );
	/* as upstream: the preference is taken off again (not exact in FP) */
	for( i=0; i<nseq; i++ ) mindist[i] -= kmer_preferenceval( i, nearest[i], nseq );
	free( (int *)c.selfscore );
	scratch_free( &w );
	prep_free( nseq, &k );
}
