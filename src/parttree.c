/* parttree: --parttree / --dpparttree (port of MAFFT's splittbfast.c).
 *
 * Ports main(), splitseq_mq(), pairalign() and alignparaphiles() of
 * splittbfast.c for the paths the mafft script uses: 6-tuple distances, DP
 * distances (-U), distances from an existing alignment (-Z), groups (-s),
 * no FFT, no fasta (-S), no tree output (-t).  Upstream's statics
 * (orderpos, groupid, the sextet memo, the memsave switch, the aligners'
 * buffers) live in one context per run, and rand() is replaced by a copy
 * of glibc's generator in its initial state, which is what a fresh
 * splittbfast process draws from.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "sort.h"
#include "parttree.h"
#include "dpalign.h"
#include "pairwise.h"
#include "spscore.h"
#include "tree.h"
#include "parallel.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PICKSIZE 50
#define TOKYORIPARA_A 0.70   /* TOKYORIPARA and TOKYORIPARA_A are equal */
#define MAX6DIST 10.0
#define END_OF_VEC -1
#define B 256

#define PLENFACA 0.01
#define PLENFACB 10000
#define PLENFACC 10000
#define PLENFACD 0.1
#define DLENFACA 0.01
#define DLENFACB 2500
#define DLENFACC 2500
#define DLENFACD 0.1

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void *xrealloc( void *p, size_t sz )
{
	p = realloc( p, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void parttree_opts_default( parttree_opts *o )
{
	memset( o, 0, sizeof *o );
	o->picksize = -1;
	o->classsize = -1;
	o->reorder = 1;
	o->sueff = 0.1;
}

/* ---- glibc rand() -------------------------------------------------------- */

/* random_r's TYPE_3 generator (x**31 + x**3 + 1) after srand( 1 ). */
typedef struct {
	uint32_t state[31];
	int f, r;
} glibc_rand;

static int32_t grand_next( glibc_rand *g )
{
	uint32_t val = g->state[g->f] += g->state[g->r];
	if( ++g->f >= 31 )
	{
		g->f = 0;
		++g->r;
	}
	else if( ++g->r >= 31 )
		g->r = 0;
	return (int32_t)( val >> 1 );
}

static void grand_init( glibc_rand *g, uint32_t seed )
{
	int i;
	int32_t word;
	if( seed == 0 ) seed = 1;
	g->state[0] = seed;
	word = (int32_t)seed;
	for( i=1; i<31; i++ )
	{
		long hi = word / 127773, lo = word % 127773;
		word = (int32_t)( 16807 * lo - 2836 * hi );
		if( word < 0 ) word += 2147483647;
		g->state[i] = (uint32_t)word;
	}
	g->f = 3;
	g->r = 0;
	for( i=0; i<310; i++ ) grand_next( g );
}

/* mltaln.h: #define rnd() ( ( 1.0 / ( RAND_MAX + 1.0 ) ) * rand() ) */
static double rnd( glibc_rand *g )
{
	return ( 1.0 / ( 2147483647 + 1.0 ) ) * grand_next( g );
}

/* ---- context ------------------------------------------------------------- */

typedef struct {
	double score;
	int selfscore;
	int orilen;
	int *pointt;
	int numinseq;
	char *name;
	int shimon;
} pt_scores;

typedef struct {
	const parttree_opts *o;
	const scoring *sc;
	int njob;
	char **seq;          /* gap-free input, aligned in place */
	char **orialn;       /* -Z: the input alignment */
	int *nlen;
	int alloclen;
	double tokyoripara;
	int classsize, picksize;
	int tsize, maxl;
	double lenfaca, lenfacb, lenfacc, lenfacd;
	glibc_rand rand;
	/* splitseq_mq statics */
	int *order, norder;
	int *whichgroup;
	int groupid, branchid;
	int *mem1, *mem2;
	char *mseq1, *mseq2;  /* gap-free copies for the DP distances */
	pairwise_ws *pw;      /* G__align11_noalign with n_disLN */
	/* localcommonsextet_p statics */
	int *memo, *ct;
	/* pairalign statics */
	int memsave;          /* alg 'M', switched on for good once a group is long */
	/* the pairaligns, recorded in upstream's order and run afterwards */
	int ntask, taskcap;
	int **task;           /* task[t]: mem1 list, -1, mem2 list, -1 */
} pt_ctx;

/* per-thread buffers of pairalign */
typedef struct {
	dp_workspace *ws;
	double *effarr1, *effarr2;
	char **pseq1, **pseq2;
} pt_scratch;

static void gappick0( char *aseq, const char *seq )
{
	for( ; *seq != 0; seq++ )
		if( *seq != '-' ) *aseq++ = *seq;
	*aseq = 0;
}

/* ---- 6-tuples ------------------------------------------------------------ */

static int seq_grp( const scoring *sc, int *grp, const char *seq, int maxcode, int *nunknown )
{
	int tmp, *grpbk = grp;
	while( *seq )
	{
		tmp = sc->amino_grp[(unsigned char)*seq++];
		if( tmp < maxcode )
			*grp++ = tmp;
		else
			( *nunknown )++;
	}
	*grp = END_OF_VEC;
	return (int)( grp - grpbk );
}

static void makepointtable( int *pointt, const int *n, int base )
{
	int point;
	const int *p = n;
	int b2 = base*base, b3 = b2*base, b4 = b3*base, b5 = b4*base;

	point  = *n++ * b5;
	point += *n++ * b4;
	point += *n++ * b3;
	point += *n++ * b2;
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

static void makecompositiontable_p( int *table, const int *pointt )
{
	int point;
	while( ( point = *pointt++ ) != END_OF_VEC )
		table[point]++;
}

static int localcommonsextet_p( pt_ctx *c, const int *table, const int *pointt )
{
	int value = 0, point, *cp;
	unsigned int tmp;

	if( !c->memo )
	{
		c->memo = xcalloc( c->tsize, sizeof( int ) );
		c->ct = xcalloc( ( c->maxl < c->tsize ? c->maxl : c->tsize ) + 1, sizeof( int ) );
	}

	cp = c->ct;
	while( ( point = *pointt++ ) != END_OF_VEC )
	{
		tmp = c->memo[point]++;
		if( tmp < (unsigned int)table[point] )
			value++;
		if( tmp == 0 ) *cp++ = point;
	}
	*cp = END_OF_VEC;

	cp = c->ct;
	while( *cp != END_OF_VEC )
		c->memo[*cp++] = 0;

	return value;
}

/* ---- comparators (glibc qsort, as upstream) ------------------------------ */

static int intcompare( const void *a, const void *b )
{
	return *(const int *)a - *(const int *)b;
}

static int dcompare( const void *pa, const void *pb )
{
	const pt_scores *a = pa, *b = pb;
	if( a->score > b->score ) return 1;
	else if( a->score < b->score ) return -1;
	else
	{
		if( a->selfscore < b->selfscore ) return 1;
		else if( a->selfscore > b->selfscore ) return -1;
		else
		{
			if( a->orilen < b->orilen ) return 1;
			else if( a->orilen > b->orilen ) return -1;
			else return 0;
		}
	}
}

/* ---- alignment of two groups (pairalign) --------------------------------- */

static int conjuction_noweight( const int *memlist, char **seq, char **aseq, double *peff )
{
	int k;
	double total = 0.0;
	for( k=0; *memlist!=-1; memlist++, k++ )
	{
		aseq[k] = seq[*memlist];
		peff[k] = 1.0;
		total += peff[k];
	}
	for( int m=0; m<k; m++ )
		peff[m] /= total;
	return k;
}

/* Upstream aligns each pair of groups as soon as splitseq gets to it.
 * Here the pairs are recorded (pairalign) and aligned afterwards
 * (run_tasks): nothing in splitseq reads what the alignments change (the
 * sequences it compares are those of the part being split, which is only
 * aligned after that; nlen is not read), so only the order of alignments
 * on the same rows matters, and that is kept. */
static void pairalign( pt_ctx *c, const int *mem1, const int *mem2 )
{
	int n1, n2, *t;
	for( n1=0; mem1[n1] != -1; n1++ ) ;
	for( n2=0; mem2[n2] != -1; n2++ ) ;
	if( c->ntask == c->taskcap )
	{
		c->taskcap = c->taskcap ? 2 * c->taskcap : 64;
		c->task = xrealloc( c->task, c->taskcap * sizeof( int * ) );
	}
	t = c->task[c->ntask++] = xcalloc( n1 + n2 + 2, sizeof( int ) );
	memcpy( t, mem1, ( n1 + 1 ) * sizeof( int ) );
	memcpy( t + n1 + 1, mem2, ( n2 + 1 ) * sizeof( int ) );
}

/* pairalign of splittbfast.c.  In parallel (par != 0), a pair that would
 * reallocate the rows or switch to the memsave aligner (both global and
 * depending on the order of the alignments) returns 1 instead. */
static int pairalign_run( pt_ctx *c, pt_scratch *w, const int *mem1, const int *mem2, int par )
{
	const scoring *sc = c->sc;
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	int i, len1, len2, clus1, clus2, m1 = mem1[0], m2 = mem2[0];
	dp_profile_args pa;

	len1 = (int)strlen( c->seq[m1] );
	len2 = (int)strlen( c->seq[m2] );
	if( c->alloclen < len1 + len2 )
	{
		if( par ) return 1;
		fprintf( stderr, "\nReallocating.." );
		c->alloclen = ( len1 + len2 ) + 1000;
		for( i=0; i<c->njob; i++ ) c->seq[i] = xrealloc( c->seq[i], c->alloclen + 10 + 1 );
		fprintf( stderr, "done. *alloclen = %d\n", c->alloclen );
	}

	clus1 = conjuction_noweight( mem1, c->seq, w->pseq1, w->effarr1 );
	clus2 = conjuction_noweight( mem2, c->seq, w->pseq2, w->effarr2 );

	if( !c->o->nevermemsave && !c->memsave && ( len1 > 10000 || len2 > 10000 ) )
	{
		if( par ) return 1;
		fprintf( stderr, "\nlen1=%d, len2=%d, Switching to the memsave mode\n", len1, len2 );
		c->memsave = 1;
	}

	dp_profile_args_default( &pa, sc, dyn );
	pa.headgp = pa.tailgp = 1;          /* outgap */
	pa.firstmem = -1;
	pa.calledbyfulltreebase = -1;       /* no profile reuse */
	pa.legacygapcost = c->o->legacygapcost;

	/* no FFT: splittbfast is never given -F/-G by the script */
	if( c->memsave )
		dp_align_profile_memsave( sc, &pa, w->pseq1, w->pseq2, w->effarr1, w->effarr2, clus1, clus2, c->alloclen );
	else if( clus1 == 1 && clus2 == 1 )
		dp_align11( w->ws, sc, dyn, w->pseq1[0], w->pseq2[0], c->alloclen, 1, 1, '-' );
	else
		dp_align_profile( w->ws, sc, &pa, w->pseq1, w->pseq2, w->effarr1, w->effarr2, clus1, clus2, c->alloclen );

	c->nlen[m1] = 0.5 * ( c->nlen[m1] + c->nlen[m2] );
	return 0;
}

typedef struct {
	pt_ctx *c;
	pt_scratch *w;
	int par;
} run_ctx;

static int run_task( void *vctx, int tid, int l )
{
	run_ctx *r = vctx;
	const int *mem1 = r->c->task[l], *mem2;
	for( mem2=mem1; *mem2 != -1; mem2++ ) ;
	return pairalign_run( r->c, r->w + tid, mem1, mem2 + 1, r->par );
}

/* Align the recorded pairs: on nthreads threads, each pair after the
 * last earlier pair that touched any of its rows; if a pair needs one of
 * the global switches, everything is redone in order on one thread. */
static void run_tasks( pt_ctx *c, int nthreads )
{
	int i, l, k, n = c->ntask, *last, *dep_start, *dep, ndep = 0, depcap = 0;
	pt_scratch *w;
	run_ctx r;

	if( nthreads > n ) nthreads = n > 1 ? n : 1;
	w = xcalloc( nthreads > 1 ? nthreads : 1, sizeof( pt_scratch ) );
	for( i=0; i<( nthreads > 1 ? nthreads : 1 ); i++ )
	{
		w[i].ws = dp_workspace_new();
		w[i].effarr1 = xcalloc( c->njob, sizeof( double ) );
		w[i].effarr2 = xcalloc( c->njob, sizeof( double ) );
		w[i].pseq1 = xcalloc( c->njob, sizeof( char * ) );
		w[i].pseq2 = xcalloc( c->njob, sizeof( char * ) );
	}
	r.c = c;
	r.w = w;
	r.par = 0;

	if( nthreads > 1 )
	{
		char **save = xcalloc( c->njob, sizeof( char * ) );
		last = xcalloc( c->njob, sizeof( int ) );
		dep_start = xcalloc( n+1, sizeof( int ) );
		dep = NULL;
		for( i=0; i<c->njob; i++ ) last[i] = -1;
		for( l=0; l<n; l++ )
		{
			const int *p;
			int sep;
			dep_start[l] = ndep;
			for( p=c->task[l], sep=0; sep<2; p++ )   /* both lists */
			{
				if( *p == -1 ) { sep++; continue; }
				if( last[*p] >= 0 )
				{
					for( k=dep_start[l]; k<ndep; k++ ) if( dep[k] == last[*p] ) break;
					if( k == ndep )
					{
						if( ndep == depcap ) { depcap = depcap ? 2 * depcap : 256; dep = xrealloc( dep, depcap * sizeof( int ) ); }
						dep[ndep++] = last[*p];
					}
				}
			}
			for( p=c->task[l], sep=0; sep<2; p++ )
			{
				if( *p == -1 ) { sep++; continue; }
				last[*p] = l;
			}
		}
		dep_start[n] = ndep;
		for( i=0; i<c->njob; i++ ) save[i] = strdup( c->seq[i] );
		r.par = 1;
		if( par_dag( nthreads, n, dep_start, dep, run_task, &r ) )
		{
			for( i=0; i<c->njob; i++ ) strcpy( c->seq[i], save[i] );
			r.par = 0;
		}
		else
			n = 0;   /* done */
		for( i=0; i<c->njob; i++ ) free( save[i] );
		free( save ); free( last ); free( dep_start ); free( dep );
	}
	for( l=0; l<n; l++ ) run_task( &r, 0, l );

	for( i=0; i<( nthreads > 1 ? nthreads : 1 ); i++ )
	{
		dp_workspace_free( w[i].ws );
		free( w[i].effarr1 ); free( w[i].effarr2 ); free( w[i].pseq1 ); free( w[i].pseq2 );
	}
	free( w );
}

static void alignparaphiles( pt_ctx *c, int nmem, const int *members )
{
	int i, ilim = nmem - 1;
	int *mem1 = xcalloc( nmem, sizeof( int ) );
	int mem2[2];

	mem2[1] = -1;
	for( i=0; i<ilim; i++ )
	{
		mem1[i] = members[i];
		mem1[i+1] = -1;
		mem2[0] = members[i+1];
		pairalign( c, mem1, mem2 );
	}
	free( mem1 );
}

/* ---- distances ----------------------------------------------------------- */

static int identical( const pt_ctx *c, const pt_scores *a, const pt_scores *b )
{
	return a->shimon == b->shimon && !strcmp( c->seq[a->numinseq], c->seq[b->numinseq] );
}

static double lenfactor( const pt_ctx *c, int len1, int len2 )
{
	double longer, shorter;
	if( len1 > len2 )
	{
		longer = (double)len1;
		shorter = (double)len2;
	}
	else
	{
		longer = (double)len2;
		shorter = (double)len1;
	}
	return 1.0 / ( shorter / longer * c->lenfacd + c->lenfacb / ( longer + c->lenfacc ) + c->lenfaca );
}

/* Distance from the reference r (whose composition table or gap-free copy
 * was prepared by begin_ref) to s.  naive_s_first: argument order of the
 * sum-of-pairs score (it differs between the three places upstream). */
static int *begin_ref( pt_ctx *c, const pt_scores *r )
{
	int *table1 = NULL;
	if( c->o->doalign )
		gappick0( c->mseq1, c->seq[r->numinseq] );
	else
	{
		table1 = xcalloc( c->tsize, sizeof( int ) );
		makecompositiontable_p( table1, r->pointt );
	}
	return table1;
}

static double distance( pt_ctx *c, const int *table1, const pt_scores *r, const pt_scores *s, int selfscore0 )
{
	int mins = selfscore0 < s->selfscore ? selfscore0 : s->selfscore;
	double d;
	if( c->o->doalign )
	{
		if( c->o->fromaln )
			d = ( 1.0 - sp_pairscore( c->sc, c->orialn[s->numinseq], c->orialn[r->numinseq], c->sc->penalty ) / mins ) * 1;
		else
		{
			gappick0( c->mseq2, c->seq[s->numinseq] );
			d = ( 1.0 - pairwise_global_score( c->pw, -1200, -60, c->mseq1, c->mseq2 ) / mins ) * 1;
		}
	}
	else
	{
		double lenfac = lenfactor( c, r->orilen, s->orilen );
		d = ( 1.0 - (double)localcommonsextet_p( c, table1, s->pointt ) / mins ) * lenfac;
		if( d > MAX6DIST ) d = MAX6DIST;
	}
	return d;
}

/* ---- recursive split (splitseq_mq) --------------------------------------- */

static void free_rows( double **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

/* returns 1 if the part is aligned, 0 if not (groups), -1 on error */
static int splitseq( pt_ctx *c, pt_scores *scores, int nin, int uniform, int qinoya )
{
	int i, j, ii, jj, val, aligned, belongto, selfscore0, npick, nyuko, nkouho, picktmp, rn, first;
	int *picks, *s_p_map, *s_y_map, *pickkouho, *tsukau, *yukos, *y_o_map, *numin, *treeorder;
	int *table1;
	hdist **pickmtx;
	double **dfromcp, **dfromc, maxdist, minscore;
	pt_scores **outs;
	guide_step *steps = NULL;
	int **members = NULL;

	if( nin == 0 ) return 1;

	if( nin < 2 || uniform == -1 )
	{
		++c->branchid;
		for( j=0; j<nin; j++ ) c->order[c->norder++] = scores[j].numinseq;
		return 1;
	}

	/* uselongest: the sequence with the highest self score goes first */
	selfscore0 = scores->selfscore;
	belongto = 0;
	for( i=0; i<nin; i++ )
	{
		if( scores[i].selfscore > selfscore0 )
		{
			selfscore0 = scores[i].selfscore;
			belongto = i;
		}
	}
	if( belongto != 0 )
	{
		pt_scores tmp = scores[belongto];
		scores[belongto] = *scores;
		*scores = tmp;
	}

	/* distances to it (kept from the parent if it was the parent's too) */
	if( qinoya != scores->numinseq )
	{
		table1 = begin_ref( c, scores );
		selfscore0 = scores[0].selfscore;
		for( i=0; i<nin; i++ )
			scores[i].score = distance( c, table1, scores, scores + i, selfscore0 );
		free( table1 );
	}

	glibc_qsort( scores, nin, sizeof( pt_scores ), dcompare );

	maxdist = scores[nin-1].score;
	if( c->o->fromaln && identical( c, scores, scores + nin - 1 ) )
		maxdist = 0.0;

	picks = xcalloc( nin+1, sizeof( int ) );
	s_p_map = xcalloc( nin+1, sizeof( int ) );
	s_y_map = xcalloc( nin+1, sizeof( int ) );
	pickkouho = xcalloc( nin+1, sizeof( int ) );

	/* representatives: the first, the most distant, the middle one, then
	 * random ones; identical sequences are skipped */
	for( i=0; i<nin; i++ ) pickkouho[i] = i+1;
	nkouho = nin-1;
	picks[0] = 0;
	npick = 1;
	if( nkouho > 0 )
	{
		picktmp = pickkouho[nkouho-1];
		nkouho--;
		if( !identical( c, scores + picktmp, scores ) )
			picks[npick++] = picktmp;
	}
	first = 1;
	while( npick < c->picksize && nkouho > 0 )
	{
		if( first )
		{
			first = 0;
			rn = nkouho * 0.5;
		}
		else
			rn = rnd( &c->rand ) * ( nkouho );
		picktmp = pickkouho[rn];
		nkouho--;
		pickkouho[rn] = pickkouho[nkouho];
		for( j=0; j<npick; j++ )
			if( identical( c, scores + picktmp, scores + picks[j] ) ) break;
		if( j == npick )
			picks[npick++] = picktmp;
	}

	glibc_qsort( picks, npick, sizeof( int ), intcompare );

	numin = xcalloc( npick, sizeof( int ) );
	tsukau = xcalloc( npick, sizeof( int ) );
	outs = xcalloc( npick, sizeof( pt_scores * ) );
	treeorder = xcalloc( npick + 1, sizeof( int ) );
	yukos = xcalloc( npick, sizeof( int ) );
	y_o_map = xcalloc( npick+1, sizeof( int ) );
	pickmtx = xcalloc( npick, sizeof( hdist * ) );
	for( i=0; i<npick; i++ ) pickmtx[i] = xcalloc( npick - i, sizeof( hdist ) );

	for( i=0; i<nin; i++ ) s_p_map[i] = -1;
	for( i=0; i<npick; i++ ) s_p_map[picks[i]] = i;

	for( j=0; j<nin; j++ )
		if( s_p_map[j] != -1 )
			pickmtx[0][s_p_map[j]] = (double)scores[j].score;

	for( j=1; j<npick; j++ )
	{
		const pt_scores *r = scores + picks[j];
		table1 = begin_ref( c, r );
		selfscore0 = r->selfscore;
		pickmtx[j][0] = 0.0;
		for( i=j+1; i<npick; i++ )
			pickmtx[j][i-j] = distance( c, table1, r, scores + picks[i], selfscore0 );
		free( table1 );
	}

	dfromcp = xcalloc( npick, sizeof( double * ) );
	dfromc = xcalloc( npick + 1, sizeof( double * ) );
	for( i=0; i<npick; i++ )
	{
		dfromcp[i] = xcalloc( nin, sizeof( double ) );
		for( j=0; j<nin; j++ ) dfromcp[i][j] = -0.5;
	}
	for( j=0; j<nin; j++ ) dfromcp[0][j] = scores[j].score;
	for( i=0; i<npick; i++ ) for( j=i; j<npick; j++ )
		dfromcp[i][picks[j]] = dfromcp[j][picks[i]] = pickmtx[i][j-i];

	/* drop representatives close to an earlier one */
	for( i=0; i<npick; i++ ) tsukau[i] = 1;
	if( npick > 2 )
	{
		for( i=0; i<npick-1; i++ )
		{
			if( tsukau[i] == 0 ) continue;
			for( j=i+1; j<npick; j++ )
			{
				double kijun = maxdist * c->tokyoripara;
				if( tsukau[j] == 0 ) continue;
				if( pickmtx[i][j-i] < kijun )
					tsukau[j] = 0;
			}
		}
	}
	for( ii=0,i=0; i<npick; i++ )
	{
		if( tsukau[i] )
			dfromc[ii++] = dfromcp[i];
		else
		{
			free( dfromcp[i] );
			dfromcp[i] = NULL;
		}
	}
	dfromc[ii] = NULL;

	for( ii=0,i=0; i<npick; i++ )
	{
		if( tsukau[i] )
		{
			for( jj=ii,j=i; j<npick; j++ )
			{
				if( tsukau[j] )
				{
					pickmtx[ii][jj-ii] = pickmtx[i][j-i];
					jj++;
				}
			}
			ii++;
		}
	}
	for( ii=0,i=0; i<npick; i++ )
		if( tsukau[i] ) yukos[ii++] = picks[i];
	nyuko = ii;

	for( i=0; i<nin; i++ ) s_y_map[i] = -1;
	for( i=0; i<nyuko; i++ )
	{
		s_y_map[yukos[i]] = i;
		y_o_map[i] = scores[yukos[i]].numinseq;
	}

	if( nyuko == 1 )
	{
		if( npick != 1 )
		{
			fprintf( stderr, "okashii, nyuko = 1, shikashi npick = %d\n", npick );
			exit( 1 );
		}
		uniform = -1;
		outs[0] = xcalloc( nin, sizeof( pt_scores ) );
		for( j=0; j<nin; j++ ) outs[0][numin[0]++] = scores[j];
	}
	else
	{
		/* distances of every sequence to the remaining representatives */
		for( i=1; i<nyuko; i++ )
		{
			const pt_scores *r = scores + yukos[i];
			table1 = begin_ref( c, r );
			selfscore0 = r->selfscore;
			for( j=0; j<nin; j++ )
				if( dfromc[i][j] == -0.5 )
					dfromc[i][j] = distance( c, table1, r, scores + j, selfscore0 );
			free( table1 );
		}

		for( i=0; i<nyuko; i++ ) numin[i] = 0;
		for( j=0; j<nin; j++ )
		{
			belongto = s_y_map[j];
			if( belongto == -1 )
			{
				belongto = 0;
				minscore = dfromc[0][j];
				for( i=0; i<nyuko; i++ )
				{
					if( scores[j].shimon == scores[yukos[i]].shimon && !strcmp( c->seq[scores[j].numinseq], c->seq[y_o_map[i]] ) )
					{
						belongto = i;
						break;
					}
					if( dfromc[i][j] < minscore )
					{
						minscore = dfromc[i][j];
						belongto = i;
					}
				}
			}
			outs[belongto] = xrealloc( outs[belongto], sizeof( pt_scores ) * ( numin[belongto] + 1 ) );
			outs[belongto][numin[belongto]] = scores[j];
			numin[belongto]++;
		}

		/* tree of the representatives (fixed_musclesupg_double_realloc_nobk_halfmtx) */
		steps = xcalloc( nyuko - 1, sizeof( guide_step ) );
		if( nyuko > 2 )
			{
				if( guide_tree_cluster( nyuko, pickmtx, c->o->sueff, 1, 0, steps ) ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
			}
		else
		{
			steps[0].member[0] = 0; steps[0].child[0] = -1;
			steps[0].member[1] = 1; steps[0].child[1] = -1;
		}
		members = guide_tree_members( nyuko, steps );
		for( j=0; members[nyuko-2][j] != -1; j++ ) treeorder[j] = members[nyuko-2][j];
		treeorder[j] = -1;
	}
	free_rows( dfromcp, npick );   /* the rows dfromc points to */
	free( dfromc );
	halfmtx_free( pickmtx, npick );

	aligned = 1;
	for( i=0; i<nyuko; i++ )
	{
		int r;
		ii = treeorder[i];
		r = splitseq( c, outs[ii], numin[ii], uniform, scores->numinseq );
		if( r < 0 ) { aligned = -1; break; }
		aligned *= r;
	}

	if( aligned >= 0 )
	{
		for( i=0; i<nyuko; i++ )
		{
			if( !numin[i] )
			{
				fprintf( stderr, "i=%d/%d, ERROR!\n", i, nyuko );
				aligned = -1;
				break;
			}
		}
	}

	if( aligned < 0 )
		val = -1;
	else
	{
		val = ( nin >= c->classsize || !aligned ) ? 0 : 1;

		if( nyuko > 1 )
		{
			int l, k, s, n[2];
			for( l=0; l<nyuko-1; l++ )
			{
				int *mem[2] = { c->mem1, c->mem2 };
				for( s=0; s<2; s++ )
				{
					int leaf[2] = { steps[l].member[s], -1 };
					const int *side = steps[l].child[s] == -1 ? leaf : members[steps[l].child[s]];
					int *mptr = mem[s];
					for( ; *side != -1; side++ )
						for( k=0; k<numin[*side]; k++ )
							*mptr++ = outs[*side][k].numinseq;
					*mptr = -1;
					n[s] = (int)( mptr - mem[s] );
				}
				glibc_qsort( c->mem1, n[0], sizeof( int ), intcompare );
				glibc_qsort( c->mem2, n[1], sizeof( int ), intcompare );

				if( val )
				{
					if( *c->mem1 < *c->mem2 )
						pairalign( c, c->mem1, c->mem2 );
					else
						pairalign( c, c->mem2, c->mem1 );
				}
			}
			if( val )
			{
				int *mptr;
				c->groupid++;
				for( mptr=c->mem1; *mptr!=-1; mptr++ ) c->whichgroup[*mptr] = c->groupid;
				for( mptr=c->mem2; *mptr!=-1; mptr++ ) c->whichgroup[*mptr] = c->groupid;
			}
		}
	}

	if( members ) guide_tree_members_free( nyuko, members );
	free( steps );
	for( i=0; i<npick; i++ ) free( outs[i] );
	free( outs );
	free( numin );
	free( treeorder );
	free( picks );
	free( yukos );
	free( s_p_map );
	free( s_y_map );
	free( y_o_map );
	free( pickkouho );
	free( tsukau );
	return val;
}

/* ---- main ---------------------------------------------------------------- */

int parttree_run( const parttree_opts *o, const scoring *sc, int njob, char **name, char **seq )
{
	pt_ctx c;
	parttree_opts oo = *o;
	pt_scores *scores;
	int **pointt, *grpseq, i, nlenmax = 0, rc = 0, nunknown = 0;
	int groupnum, groupid, pos, *paramem, npara;
	int maxcode = sc->seqtype == 'd' ? 4 : 6, base = sc->seqtype == 'd' ? 4 : 6;
	char **outname, **outseq, tmpname[B+100];

	if( njob < 2 )
	{
		fprintf( stderr, "At least 2 sequences should be input!\n"
		                 "Only %d sequence found.\n", njob );
		return -1;
	}

	if( oo.fromaln ) oo.doalign = 1;
	o = &oo;
	memset( &c, 0, sizeof c );
	c.o = o;
	c.sc = sc;
	c.njob = njob;
	c.seq = seq;
	c.picksize = ( o->picksize < 2 ) ? PICKSIZE : o->picksize;
	c.classsize = ( o->classsize < 0 ) ? njob + 1 : o->classsize;
	c.tokyoripara = TOKYORIPARA_A;
	if( c.picksize > njob ) c.tokyoripara = 0.0;
	grand_init( &c.rand, 1 );

	for( i=0; i<njob; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	c.alloclen = nlenmax * 2;
	for( i=0; i<njob; i++ ) seq[i] = xrealloc( seq[i], c.alloclen + 1 );

	if( o->fromaln )
	{
		c.orialn = xcalloc( njob, sizeof( char * ) );
		for( i=0; i<njob; i++ )
		{
			if( (int)strlen( seq[i] ) != nlenmax )
			{
				fprintf( stderr, "Input sequences must be aligned\n" );
				while( i-- ) free( c.orialn[i] );
				free( c.orialn );
				return -1;
			}
			c.orialn[i] = strdup( seq[i] );
		}
	}

	if( sc->seqtype == 'd' )
	{
		c.tsize = 4*4*4*4*4*4;
		c.lenfaca = DLENFACA; c.lenfacb = DLENFACB; c.lenfacc = DLENFACC; c.lenfacd = DLENFACD;
	}
	else
	{
		c.tsize = 6*6*6*6*6*6;
		c.lenfaca = PLENFACA; c.lenfacb = PLENFACB; c.lenfacc = PLENFACC; c.lenfacd = PLENFACD;
	}

	c.nlen = xcalloc( njob, sizeof( int ) );
	pointt = xcalloc( njob, sizeof( int * ) );
	grpseq = xcalloc( nlenmax + 1, sizeof( int ) );
	for( i=0; i<njob && rc == 0; i++ )
	{
		gappick0( seq[i], seq[i] );
		c.nlen[i] = (int)strlen( seq[i] );
		pointt[i] = xcalloc( c.nlen[i] + 1, sizeof( int ) );
		if( c.nlen[i] < 6 )
		{
			fprintf( stderr, "Seq %d, too short, %d characters\n", i+1, c.nlen[i] );
			fprintf( stderr, "name = %s\n", name[i] );
			fprintf( stderr, "seq = %s\n", seq[i] );
			rc = -1;
			break;
		}
		if( c.nlen[i] > c.maxl ) c.maxl = c.nlen[i];
		if( seq_grp( sc, grpseq, seq[i], maxcode, &nunknown ) < 6 )
		{
			fprintf( stderr, "Seq %d, too short.\n", i+1 );
			fprintf( stderr, "name = %s\n", name[i] );
			fprintf( stderr, "seq = %s\n", seq[i] );
			rc = -1;
			break;
		}
		makepointtable( pointt[i], grpseq, base );
	}
	free( grpseq );
	if( rc == 0 && nunknown ) fprintf( stderr, "\nThere are %d ambiguous characters\n", nunknown );
	if( rc == 0 && scoring_check_alphabet( sc, njob, seq ) ) rc = -1;

	scores = xcalloc( njob, sizeof( pt_scores ) );
	if( rc == 0 )
	{
		for( i=0; i<njob; i++ )
		{
			scores[i].numinseq = i;
			scores[i].orilen = (int)strlen( seq[i] );
		}

		c.mseq1 = xcalloc( c.alloclen * 2 + 1, 1 );
		c.mseq2 = xcalloc( c.alloclen * 2 + 1, 1 );
		if( o->doalign && !o->fromaln )
			c.pw = pairwise_ws_new_matrix( sc, (double (*)[26])sc->n_disLN );

		for( i=0; i<njob; i++ )
		{
			scores[i].pointt = pointt[i];
			scores[i].shimon = pointt[i][0] + pointt[i][1] + pointt[i][scores[i].orilen-6];
			scores[i].name = name[i];
			if( o->doalign )
			{
				int pscore = 0;
				const char *pt;
				for( pt=seq[i]; *pt; pt++ )
					pscore += sc->amino_dis[(int)*pt][(int)*pt];
				scores[i].selfscore = pscore;
			}
			else
			{
				int *table1 = xcalloc( c.tsize, sizeof( int ) );
				makecompositiontable_p( table1, pointt[i] );
				scores[i].selfscore = localcommonsextet_p( &c, table1, pointt[i] );
				free( table1 );
			}
		}

		c.order = xcalloc( njob + 1, sizeof( int ) );
		for( i=0; i<njob; i++ ) c.order[i] = -1;
		c.whichgroup = xcalloc( njob, sizeof( int ) );
		c.mem1 = xcalloc( njob + 1, sizeof( int ) );
		c.mem2 = xcalloc( njob + 1, sizeof( int ) );

		if( splitseq( &c, scores, njob, 0, -1 ) < 0 ) rc = -1;
		fprintf( stderr, "\nDone.\n\n" );
	}

	if( rc == 0 )
	{
		/* group titles; sequences outside every group (only identical
		 * ones) are aligned one by one */
		groupnum = 0;
		groupid = -1;
		paramem = NULL;
		npara = 0;
		outname = xcalloc( njob, sizeof( char * ) );
		for( i=0; i<njob; i++ ) outname[i] = name[i];
		for( i=0; i<=njob; i++ )
		{
			int flush = ( i == njob );
			if( !flush )
			{
				pos = c.order[i];
				if( c.whichgroup[pos] != groupid )
				{
					groupnum++;
					groupid = c.whichgroup[pos];
				}
				flush = c.whichgroup[pos] != 0;
			}
			if( flush && paramem )
			{
				paramem[npara] = -1;
				if( npara > 1 && c.classsize > 2 )
				{
					glibc_qsort( paramem, npara, sizeof( int ), intcompare );
					alignparaphiles( &c, npara, paramem );
				}
				free( paramem ); paramem = NULL; npara = 0;
			}
			if( i == njob ) break;
			if( c.whichgroup[pos] )
				snprintf( tmpname, sizeof tmpname, "Group-%d %s", groupnum, name[pos] );
			else
			{
				paramem = xrealloc( paramem, sizeof( int ) * ( npara + 2 ) );
				paramem[npara++] = pos;
				snprintf( tmpname, sizeof tmpname, "Group-para %s", name[pos] );
			}
			tmpname[B-1] = 0;
			if( c.classsize > 1 && c.classsize <= njob )
			{
				outname[pos] = strdup( tmpname );
				free( name[pos] );
				name[pos] = outname[pos];
			}
		}

		run_tasks( &c, par_nthreads( o->nthreads ) );

		/* writeData_reorder_pointer / writeData_pointer */
		outseq = xcalloc( njob, sizeof( char * ) );
		for( i=0; i<njob; i++ )
		{
			int k = o->reorder ? c.order[i] : i;
			outname[i] = name[k];
			outseq[i] = c.seq[k];
		}
		for( i=0; i<njob; i++ )
		{
			name[i] = outname[i];
			seq[i] = outseq[i];
		}
		free( outname );
		free( outseq );
	}
	else
	{
		/* the caller still owns name/seq; seq rows may have moved */
		for( i=0; i<njob; i++ ) seq[i] = c.seq[i];
	}

	for( i=0; i<njob; i++ ) free( pointt[i] );
	free( pointt );
	free( scores );
	free( c.nlen );
	if( c.orialn ) { for( i=0; i<njob; i++ ) free( c.orialn[i] ); free( c.orialn ); }
	free( c.order );
	free( c.whichgroup );
	free( c.mem1 );
	free( c.mem2 );
	free( c.mseq1 );
	free( c.mseq2 );
	pairwise_ws_free( c.pw );
	free( c.memo );
	free( c.ct );
	for( i=0; i<c.ntask; i++ ) free( c.task[i] );
	free( c.task );
	return rc;
}
