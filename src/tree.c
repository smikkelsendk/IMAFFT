/* tree: guide trees and sequence weights.
 *
 * Ports of fixed_musclesupg_double_realloc_nobk_halfmtx_memsave(),
 * compacttreegivendist() + reformattree(),
 * topolorderz() and counteff_simple_double_nostatic_memsave() from MAFFT's
 * mltaln9.c.  Tie-breaking and floating point order follow upstream.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "tree.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <sched.h>

#include "parallel.h"

#define GETA3 0.001

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* the linked list of active clusters (upstream's form) */
typedef struct bchain {
	struct bchain *next, *prev;
	int pos;
} bchain;

/* nearest active cluster to pos.  freed (or NULL) marks the rows upstream has
   freed (efffree): reading one is a NULL dereference there, reported as -1. */
static int setnearest_list( bchain *acpt, hdist **eff, const char *freed, double *mindisfrompt, int *nearestpt, int pos )
{
	int j, nearest = -1;
	double tmp, mindisfrom = 999.9;
	bchain *a;

	for( a=( acpt+pos )->next; a!=NULL; a=a->next )
	{
		j = a->pos;
		if( freed && freed[pos] ) return -1;
		if( ( tmp = eff[pos][j-pos] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	for( a=acpt; a && a->pos!=pos; a=a->next )
	{
		j = a->pos;
		if( freed && freed[j] ) return -1;
		if( ( tmp = eff[j][pos-j] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	*mindisfrompt = mindisfrom;
	*nearestpt = nearest;
	return 0;
}


/* Upstream's merge loop on the linked list, from step kstart with the
 * previous step's im.  cluster_main hands over to it when a step leaves
 * the well-defined path (no distance below 999.9, or a nearest neighbour
 * that was merged away): upstream then works on stale clusters and relinks
 * removed list nodes, which only the list itself reproduces. */
static int list_steps( int nseq, hdist **eff, double sueff, int treestr, guide_step *steps, bchain *ac,
                       char *freed, char *gone, double *mindisfrom, int *nearest, int *hist, double *tmptmplen,
                       int kstart, int im )
{
	int rc = 0, i, k, jm = -1, prevnode;
	int miniim, maxiim, minijm, maxijm;
	double sueff1 = 1 - sueff, sueff05 = sueff * 0.5;
	bchain *a;

	for( k=kstart; k<nseq-1; k++ )
	{
		double minscore = 999.9, eff0, eff1, tmp;
		guide_step *st = steps + k;
		int found = 0;

		if( k % 10 == 0 ) fprintf( stderr, "\r% 5d / %d", k, nseq );

		for( a=ac; a->next!=NULL; a=a->next )
		{
			i = a->pos;
			if( mindisfrom[i] < minscore )
			{
				im = i;
				minscore = mindisfrom[i];
				found = 1;
			}
		}
		if( !found && im == -1 ) { rc = -1; break; }
		jm = nearest[im];
		if( jm == -1 ) { rc = -1; break; }
		if( jm < im )
		{
			i = jm; jm = im; im = i;
		}
		if( treestr && ( gone[im] || gone[jm] ) ) { rc = -1; break; }

		prevnode = hist[im];
		st->child[0] = prevnode;
		if( prevnode == -1 )
			st->member[0] = im;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[0] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}
		prevnode = hist[jm];
		st->child[1] = prevnode;
		if( prevnode == -1 )
			st->member[1] = jm;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[1] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}

		minscore *= 0.5;
		st->len[0] = ( minscore - tmptmplen[im] );
		st->len[1] = ( minscore - tmptmplen[jm] );
		st->distfromtip = minscore;
		tmptmplen[im] = minscore;
		hist[im] = k;

		mindisfrom[im] = 999.9;
		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( i == im || i == jm ) continue;
			if( i < im )
			{
				miniim = i; maxiim = im;
				minijm = i; maxijm = jm;
			}
			else if( i < jm )
			{
				miniim = im; maxiim = i;
				minijm = i; maxijm = jm;
			}
			else
			{
				miniim = im; maxiim = i;
				minijm = jm; maxijm = i;
			}
			if( freed && ( freed[miniim] || freed[minijm] ) ) return -1;
			eff0 = eff[miniim][maxiim-miniim];
			eff1 = eff[minijm][maxijm-minijm];
			tmp = eff[miniim][maxiim-miniim] = ( eff0 < eff1 ? eff0 : eff1 ) * sueff1 + ( eff0 + eff1 ) * sueff05;
			if( tmp < mindisfrom[i] )
			{
				mindisfrom[i] = tmp;
				nearest[i] = im;
			}
			if( tmp < mindisfrom[im] )
			{
				mindisfrom[im] = tmp;
				nearest[im] = i;
			}
			if( nearest[i] == jm ) nearest[i] = im;
		}

		if( ac[jm].prev == ac-1 ) { rc = -1; break; }
		ac[jm].prev->next = ac[jm].next;
		if( ac[jm].next != NULL ) ac[jm].next->prev = ac[jm].prev;
		if( freed ) freed[jm] = 1;
		gone[jm] = 1;

		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( nearest[i] == im )
			{
				if( i < im ) { miniim = i; maxiim = im; }
				else         { miniim = im; maxiim = i; }
				if( freed && freed[miniim] ) return -1;
				if( eff[miniim][maxiim-miniim] > mindisfrom[i] )
					if( setnearest_list( ac, eff, freed, mindisfrom+i, nearest+i, i ) ) return -1;
			}
		}
	}
	return rc;
}

/* ---- guide_tree_cluster ---------------------------------------------------
 *
 * The active clusters are kept as an ascending array (upstream: a linked
 * list in index order; cluster 0 is never merged away, so it stays first).
 * With threads, the initial nearest-neighbour scan is split by rows, and
 * in each merge step the distance update (phase UPDATE) and the rescans of
 * clusters whose nearest neighbour was merged (phase RESCAN) are split
 * between workers that wait at a barrier between steps.  Every write of a
 * phase belongs to one cluster; the one shared result (the new cluster's
 * nearest neighbour) is a strict minimum taken in list order, combined
 * chunk by chunk in that order, so the tree equals the serial one. */

static int find_active( const int *act, int na, int pos )
{
	int lo = 0, hi = na;
	while( lo < hi )
	{
		int mid = lo + ( hi - lo ) / 2;
		if( act[mid] < pos ) lo = mid + 1; else hi = mid;
	}
	return lo;
}

/* nearest active cluster to pos (active).  freed (or NULL) marks the rows
   upstream has freed (efffree): reading one is a NULL dereference there,
   reported as -1. */
static int setnearest( const int *act, int na, hdist **eff, const char *freed, double *mindisfrompt, int *nearestpt, int pos )
{
	int j, x, p = find_active( act, na, pos ), nearest = -1;
	double tmp, mindisfrom = 999.9;

	for( x=p+1; x<na; x++ )
	{
		j = act[x];
		if( freed && freed[pos] ) return -1;
		if( ( tmp = eff[pos][j-pos] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	for( x=0; x<p; x++ )
	{
		j = act[x];
		if( freed && freed[j] ) return -1;
		if( ( tmp = eff[j][pos-j] ) < mindisfrom )
		{
			mindisfrom = tmp;
			nearest = j;
		}
	}
	*mindisfrompt = mindisfrom;
	*nearestpt = nearest;
	return 0;
}

/* spinning barrier (phases are short and frequent; pthread_barrier is
 * missing on macOS) */
typedef struct { int n, count, gen; } spinbar;

static void bar_wait( spinbar *b )
{
	int g = __atomic_load_n( &b->gen, __ATOMIC_ACQUIRE );
	if( __atomic_add_fetch( &b->count, 1, __ATOMIC_ACQ_REL ) == b->n )
	{
		__atomic_store_n( &b->count, 0, __ATOMIC_RELAXED );
		__atomic_store_n( &b->gen, g + 1, __ATOMIC_RELEASE );
	}
	else
	{
		int spins = 0;
		while( __atomic_load_n( &b->gen, __ATOMIC_ACQUIRE ) == g )
			if( ++spins > 4000 ) { spins = 0; sched_yield(); }
	}
}

enum { PH_QUIT, PH_INIT, PH_UPDATE, PH_RESCAN };
#define PAR_MIN_ACTIVE 2048   /* smaller steps run in the calling thread */

typedef struct {
	int nseq, nthreads, phase, rc;
	hdist **eff;
	const char *freed;
	double sueff, *mindisfrom;
	int *nearest, *act, na, im, jm;
	int *cand, ncand, nextcand;        /* RESCAN: clusters to look at */
	double *cmin;                      /* UPDATE: per thread best for im */
	int *carg, *cerr;
	spinbar bar;
	int efffree, treestr;
	guide_step *steps;
} tc_ctx;

/* UPDATE on act[lo..hi): the merged cluster im replaces im and jm */
static void update_range( tc_ctx *c, int lo, int hi, double *best, int *bestarg, int *err )
{
	double sueff1 = 1 - c->sueff, sueff05 = c->sueff * 0.5;
	int x, im = c->im, jm = c->jm;
	hdist **eff = c->eff;
	*best = 1e300;
	*bestarg = -1;
	*err = 0;
	for( x=lo; x<hi; x++ )
	{
		int i = c->act[x], miniim, maxiim, minijm, maxijm;
		double eff0, eff1, tmp;
		if( i == im || i == jm ) continue;
		if( i < im )
		{
			miniim = i; maxiim = im;
			minijm = i; maxijm = jm;
		}
		else if( i < jm )
		{
			miniim = im; maxiim = i;
			minijm = i; maxijm = jm;
		}
		else
		{
			miniim = im; maxiim = i;
			minijm = jm; maxijm = i;
		}
		if( c->freed && ( c->freed[miniim] || c->freed[minijm] ) ) { *err = 1; return; }
		eff0 = eff[miniim][maxiim-miniim];
		eff1 = eff[minijm][maxijm-minijm];
		tmp = eff[miniim][maxiim-miniim] = ( eff0 < eff1 ? eff0 : eff1 ) * sueff1 + ( eff0 + eff1 ) * sueff05;
		if( tmp < c->mindisfrom[i] )
		{
			c->mindisfrom[i] = tmp;
			c->nearest[i] = im;
		}
		if( tmp < *best )
		{
			*best = tmp;
			*bestarg = i;
		}
		if( c->nearest[i] == jm ) c->nearest[i] = im;
	}
}

/* RESCAN of one cluster i whose nearest neighbour is im */
static int rescan_one( tc_ctx *c, int i )
{
	int im = c->im, miniim, maxiim;
	if( i < im ) { miniim = i; maxiim = im; }
	else         { miniim = im; maxiim = i; }
	if( c->freed && c->freed[miniim] ) return -1;
	if( c->eff[miniim][maxiim-miniim] > c->mindisfrom[i] )
		if( setnearest( c->act, c->na, c->eff, c->freed, c->mindisfrom+i, c->nearest+i, i ) ) return -1;
	return 0;
}

/* one thread's share of the current phase */
static void run_phase( tc_ctx *c, int tid )
{
	int n = c->nthreads;
	if( c->phase == PH_INIT )
	{
		int i;
		for( i=tid; i<c->nseq; i+=n )
			setnearest( c->act, c->na, c->eff, NULL, c->mindisfrom+i, c->nearest+i, i );
	}
	else if( c->phase == PH_UPDATE )
	{
		int lo = (int)( (long)c->na * tid / n ), hi = (int)( (long)c->na * ( tid + 1 ) / n );
		update_range( c, lo, hi, c->cmin+tid, c->carg+tid, c->cerr+tid );
	}
	else if( c->phase == PH_RESCAN )
	{
		int k;
		c->cerr[tid] = 0;
		while( ( k = __atomic_fetch_add( &c->nextcand, 1, __ATOMIC_RELAXED ) ) < c->ncand )
			if( rescan_one( c, c->cand[k] ) ) c->cerr[tid] = 1;
	}
}

/* the calling thread runs a phase with the others (nthreads > 1) */
static void parallel_phase( tc_ctx *c, int phase )
{
	c->phase = phase;
	bar_wait( &c->bar );   /* start */
	run_phase( c, 0 );
	bar_wait( &c->bar );   /* end */
}

static int cluster_main( tc_ctx *c )
{
	int nseq = c->nseq, rc = 0, i, k, x, im = -1, jm = -1, prevnode, t;
	double *tmptmplen = xcalloc( nseq, sizeof( double ) );
	int *hist = xcalloc( nseq, sizeof( int ) );
	char *gone = xcalloc( nseq, 1 );   /* merged away (tree[jm] = NULL upstream) */
	char *freedrows = c->efffree ? xcalloc( nseq, 1 ) : NULL;
	guide_step *steps = c->steps;
	bchain *ac = xcalloc( nseq, sizeof( bchain ) );   /* the list, kept in step with act */

	for( i=0; i<nseq; i++ )
	{
		ac[i].next = ac+i+1;
		ac[i].prev = ac+i-1;
		ac[i].pos = i;
	}
	ac[nseq-1].next = NULL;

	c->freed = NULL;
	if( c->nthreads > 1 ) parallel_phase( c, PH_INIT );
	else for( i=0; i<nseq; i++ ) setnearest( c->act, c->na, c->eff, NULL, c->mindisfrom+i, c->nearest+i, i );
	c->freed = freedrows;
	for( i=0; i<nseq; i++ ) hist[i] = -1;

	fprintf( stderr, "\n" );
	for( k=0; k<nseq-1; k++ )
	{
		double minscore = 999.9;
		guide_step *st = steps + k;
		int found = 0, imprev = im;

		if( k % 10 == 0 ) fprintf( stderr, "\r% 5d / %d", k, nseq );

		/* every active cluster but the last (upstream's loop condition) */
		for( x=0; x<c->na-1; x++ )
		{
			i = c->act[x];
			if( c->mindisfrom[i] < minscore )
			{
				im = i;
				minscore = c->mindisfrom[i];
				found = 1;
			}
		}
		/* No distance below upstream's 999.9 sentinel: at the first merge im is
		   still -1 and upstream reads nearest[-1]; later im is the previous
		   merge's (stale) cluster.  Out-of-range reads are crashes upstream. */
		if( !found && im == -1 ) { rc = -1; break; }
		jm = c->nearest[im];
		if( jm == -1 ) { rc = -1; break; }
		if( !found || gone[jm] )
		{
			/* stale clusters from here on: upstream's list does the rest */
			rc = list_steps( nseq, c->eff, c->sueff, c->treestr, steps, ac, freedrows, gone, c->mindisfrom,
			                 c->nearest, hist, tmptmplen, k, imprev );
			goto out;
		}
		if( jm < im )
		{
			i = jm; jm = im; im = i;
		}
		if( c->treestr && ( gone[im] || gone[jm] ) ) { rc = -1; break; }

		/* side 0 */
		prevnode = hist[im];
		st->child[0] = prevnode;
		if( prevnode == -1 )
			st->member[0] = im;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[0] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}
		/* side 1 */
		prevnode = hist[jm];
		st->child[1] = prevnode;
		if( prevnode == -1 )
			st->member[1] = jm;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[1] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}

		minscore *= 0.5;
		st->len[0] = ( minscore - tmptmplen[im] );
		st->len[1] = ( minscore - tmptmplen[jm] );
		st->distfromtip = minscore;
		tmptmplen[im] = minscore;
		hist[im] = k;

		/* distances to the merged cluster */
		c->im = im;
		c->jm = jm;
		c->mindisfrom[im] = 999.9;
		{
			int nchunk = ( c->nthreads > 1 && c->na >= PAR_MIN_ACTIVE ) ? c->nthreads : 1, err = 0;
			if( nchunk > 1 ) parallel_phase( c, PH_UPDATE );
			else update_range( c, 0, c->na, c->cmin, c->carg, c->cerr );
			for( t=0; t<nchunk; t++ )
			{
				if( c->cerr[t] ) err = 1;
				if( c->cmin[t] < c->mindisfrom[im] )
				{
					c->mindisfrom[im] = c->cmin[t];
					c->nearest[im] = c->carg[t];
				}
			}
			if( err ) { rc = -1; goto out; }
		}

		/* remove jm from the active list (cluster 0, the head, cannot be jm) */
		x = find_active( c->act, c->na, jm );
		if( x == 0 ) { rc = -1; break; }
		ac[jm].prev->next = ac[jm].next;
		if( ac[jm].next != NULL ) ac[jm].next->prev = ac[jm].prev;
		memmove( c->act + x, c->act + x + 1, (size_t)( c->na - x - 1 ) * sizeof( int ) );
		c->na--;
		if( freedrows ) freedrows[jm] = 1;   /* free( eff[jm] ); eff[jm] = NULL; */
		gone[jm] = 1;

		/* clusters whose nearest neighbour was im (or jm) */
		c->ncand = 0;
		for( x=0; x<c->na; x++ )
			if( c->nearest[c->act[x]] == im ) c->cand[c->ncand++] = c->act[x];
		if( c->nthreads > 1 && (long)c->ncand * c->na >= 4L * PAR_MIN_ACTIVE )
		{
			c->nextcand = 0;
			parallel_phase( c, PH_RESCAN );
			for( t=0; t<c->nthreads; t++ ) if( c->cerr[t] ) { rc = -1; goto out; }
		}
		else
			for( x=0; x<c->ncand; x++ )
				if( rescan_one( c, c->cand[x] ) ) { rc = -1; goto out; }
	}

out:
	free( tmptmplen );
	free( hist );
	free( gone );
	free( freedrows );
	free( ac );
	return rc;
}

static void cluster_thread( void *vctx, int tid )
{
	tc_ctx *c = vctx;
	if( tid == 0 )
	{
		c->rc = cluster_main( c );
		c->phase = PH_QUIT;
		bar_wait( &c->bar );
		return;
	}
	for( ;; )
	{
		bar_wait( &c->bar );
		if( c->phase == PH_QUIT ) return;
		run_phase( c, tid );
		bar_wait( &c->bar );
	}
}

int guide_tree_cluster_mt( int nseq, hdist **eff, double sueff, int efffree, int treestr, guide_step *steps, int nthreads )
{
	tc_ctx c;
	int i;

	memset( &c, 0, sizeof c );
	c.nseq = nseq;
	c.nthreads = nthreads > 1 && nseq >= PAR_MIN_ACTIVE ? nthreads : 1;
	c.eff = eff;
	c.sueff = sueff;
	c.efffree = efffree;
	c.treestr = treestr;
	c.steps = steps;
	c.mindisfrom = xcalloc( nseq, sizeof( double ) );
	c.nearest = xcalloc( nseq, sizeof( int ) );
	c.act = xcalloc( nseq, sizeof( int ) );
	c.cand = xcalloc( nseq, sizeof( int ) );
	c.cmin = xcalloc( c.nthreads, sizeof( double ) );
	c.carg = xcalloc( c.nthreads, sizeof( int ) );
	c.cerr = xcalloc( c.nthreads, sizeof( int ) );
	c.bar.n = c.nthreads;
	for( i=0; i<nseq; i++ ) c.act[i] = i;
	c.na = nseq;

	if( c.nthreads > 1 ) par_run( c.nthreads, cluster_thread, &c );
	else c.rc = cluster_main( &c );

	free( c.mindisfrom );
	free( c.nearest );
	free( c.act );
	free( c.cand );
	free( c.cmin );
	free( c.carg );
	free( c.cerr );
	return c.rc;
}

int guide_tree_cluster( int nseq, hdist **eff, double sueff, int efffree, int treestr, guide_step *steps )
{
	return guide_tree_cluster_mt( nseq, eff, sueff, efffree, treestr, steps, 1 );
}

/* increaseintergroupdistanceshalfmtx */
static void raise_intergroup_distances( hdist **eff, int ngroup, int *const *groups, int nseq )
{
	int nwarned = 0, i, k, m, s1, s2, sl, ss;
	int *tft = xcalloc( nseq, sizeof( int ) ), *others = xcalloc( nseq + 1, sizeof( int ) );
	double maxdist, dtmp;
	hdist *dptr;

	fprintf( stderr, "\n" );
	for( i=0; i<ngroup; i++ )
	{
		if( groups[i][1] == -1 ) continue;
		for( m=0; m<nseq; m++ ) tft[m] = 0;
		for( m=0; (s1=groups[i][m])>-1; m++ ) tft[s1] = 1;
		for( m=0,k=0; m<nseq; m++ ) if( tft[m] == 0 ) others[k++] = m;
		others[k] = -1;

		maxdist = 0.0;
		for( m=1; (s2=groups[i][m])>-1; m++ ) for( k=0; (s1=groups[i][k])>-1 && k<m; k++ )
		{
			if( s2 > s1 ) { sl = s2; ss = s1; } else { sl = s1; ss = s2; }
			dtmp = eff[ss][sl-ss];
			if( dtmp > maxdist ) maxdist = dtmp;
		}
		for( m=0; (s2=groups[i][m])>-1; m++ ) for( k=0; (s1=others[k])>-1; k++ )
		{
			if( s2 > s1 ) { sl = s2; ss = s1; } else { sl = s1; ss = s2; }
			dptr = eff[ss] + sl-ss;
			if( *dptr < maxdist )
			{
				if( *dptr < 0.5 && nwarned++ < 100 )
					fprintf( stderr, "# Sequences %d and %d seem to be closely related, but are not in the same sub MSA (%d) in your setting.\n", s2+1, s1+1, i+1 );
				*dptr = maxdist;
			}
		}
	}
	if( nwarned > 100 ) fprintf( stderr, "# Sequenc.... (more pairs)\n" );
	free( tft );
	free( others );
}

/* the refused pairs of one step (MAFFT: an nseq x nseq matrix) */
typedef struct { long long *key; int cap, n; } pairset;

static int ps_slot( const pairset *p, long long key )
{
	unsigned long long h = (unsigned long long)key * 0x9E3779B97F4A7C15ULL;
	int i = (int)( h >> 40 ) & ( p->cap - 1 );
	while( p->key[i] != -1 && p->key[i] != key ) i = ( i + 1 ) & ( p->cap - 1 );
	return i;
}
static int ps_has( const pairset *p, int i, int j )
{
	return p->n && p->key[ps_slot( p, (long long)i << 32 | (unsigned)j )] != -1;
}
static void ps_add( pairset *p, int i, int j )
{
	if( 2 * ( p->n + 1 ) > p->cap )
	{
		long long *old = p->key;
		int oldcap = p->cap, k;
		p->cap = p->cap ? p->cap * 2 : 64;
		p->key = xcalloc( p->cap, sizeof( long long ) );
		for( k=0; k<p->cap; k++ ) p->key[k] = -1;
		for( k=0; k<oldcap; k++ ) if( old[k] != -1 ) p->key[ps_slot( p, old[k] )] = old[k];
		free( old );
	}
	p->key[ps_slot( p, (long long)i << 32 | (unsigned)j )] = (long long)i << 32 | (unsigned)j;
	p->n++;
}
static void ps_clear( pairset *p )
{
	int k;
	if( !p->n ) return;
	for( k=0; k<p->cap; k++ ) p->key[k] = -1;
	p->n = 0;
}

int guide_tree_cluster_constrained( int nseq, hdist **eff, double sueff, int ngroup, int *const *groups,
                                    guide_step *steps )
{
	int i, j, k, im = -1, jm = -1, prevnode, rc = 0;
	int miniim, maxiim, minijm, maxijm;
	double sueff1 = 1 - sueff, sueff05 = sueff * 0.5;
	double *tmptmplen = xcalloc( nseq, sizeof( double ) );
	double *mindisfrom = xcalloc( nseq, sizeof( double ) );
	int *hist = xcalloc( nseq, sizeof( int ) );
	int *nearest = xcalloc( nseq, sizeof( int ) );
	bchain *ac = xcalloc( nseq, sizeof( bchain ) );
	/* members of each cluster as a linked list of leaves (MAFFT's topol) */
	int *head = xcalloc( nseq, sizeof( int ) ), *tail = xcalloc( nseq, sizeof( int ) );
	int *nextleaf = xcalloc( nseq, sizeof( int ) );
	/* group of each sequence, group sizes, per-group counts for a test */
	int *gid = xcalloc( nseq, sizeof( int ) ), *gsize = xcalloc( ngroup + 1, sizeof( int ) );
	int *gcnt = xcalloc( ngroup + 1, sizeof( int ) ), *touched = xcalloc( nseq, sizeof( int ) );
	int *warned = xcalloc( ngroup + 1, sizeof( int ) );
	pairset refused = { NULL, 0, 0 };
	bchain *a, *b;

	raise_intergroup_distances( eff, ngroup, groups, nseq );

	for( i=0; i<nseq; i++ ) gid[i] = -1;
	for( i=0; i<ngroup; i++ )
		for( j=0; groups[i][j]>-1; j++ ) { gid[groups[i][j]] = i; gsize[i]++; }

	for( i=0; i<nseq; i++ )
	{
		ac[i].next = ac+i+1;
		ac[i].prev = ac+i-1;
		ac[i].pos = i;
		head[i] = tail[i] = i;
		nextleaf[i] = -1;
	}
	ac[nseq-1].next = NULL;

	for( i=0; i<nseq; i++ ) setnearest_list( ac, eff, NULL, mindisfrom+i, nearest+i, i );
	for( i=0; i<nseq; i++ ) hist[i] = -1;

	fprintf( stderr, "\n" );
	for( k=0; k<nseq-1; k++ )
	{
		double minscore = 999.9, eff0, eff1, tmp;
		guide_step *st = steps + k;
		int firsttime = 1;

		if( k % 10 == 0 ) fprintf( stderr, "\r% 5d / %d", k, nseq );

		ps_clear( &refused );
		while( 1 )
		{
			int allrefused, ntouched, ungrouped, bad, c, s;

			if( firsttime )
			{
				firsttime = 0;
				minscore = 999.9;
				for( a=ac; a->next!=NULL; a=a->next )
				{
					i = a->pos;
					if( mindisfrom[i] < minscore )
					{
						im = i;
						minscore = mindisfrom[i];
					}
				}
				jm = nearest[im];
				if( jm < im ) { j = jm; jm = im; im = j; }
			}
			else
			{
				minscore = 999.9;
				for( a=ac; a->next!=NULL; a=a->next )
				{
					i = a->pos;
					for( b=a->next; b!=NULL; b=b->next )
					{
						j = b->pos;
						if( !ps_has( &refused, i, j ) && ( tmp = eff[i][j-i] ) < minscore )
						{
							minscore = tmp;
							im = i; jm = j;
						}
					}
					for( b=ac; b && b->pos!=i; b=b->next )
					{
						j = b->pos;
						if( !ps_has( &refused, j, i ) && ( tmp = eff[j][i-j] ) < minscore )
						{
							minscore = tmp;
							im = j; jm = i;
						}
					}
				}
			}

			allrefused = 1;
			for( a=ac; a->next!=NULL && allrefused; a=a->next )
				for( b=a->next; b!=NULL; b=b->next )
					if( !ps_has( &refused, a->pos, b->pos ) ) { allrefused = 0; break; }
			if( allrefused )
			{
				fprintf( stderr, "\n\n\nPlease check whether the grouping is possible.\n\n\n" );
				rc = -1;
				goto done;
			}

			/* would joining im and jm split a group?  The first such
			 * group (in table order) is reported, as upstream. */
			ntouched = 0;
			ungrouped = 0;
			for( c=0; c<2; c++ )
				for( s=head[c ? jm : im]; s!=-1; s=nextleaf[s] )
				{
					int g = gid[s];
					if( g < 0 ) { ungrouped = 1; continue; }
					if( gcnt[g]++ == 0 ) touched[ntouched++] = g;
				}
			bad = -1;
			for( c=0; c<ntouched; c++ )
			{
				int g = touched[c];
				int tsubg = ( ntouched == 1 && !ungrouped );   /* testtopol within g */
				int gsubt = ( gcnt[g] == gsize[g] );           /* g within testtopol */
				if( !tsubg && !gsubt && ( bad == -1 || g < bad ) ) bad = g;
			}
			for( c=0; c<ntouched; c++ ) gcnt[touched[c]] = 0;
			if( bad == -1 ) break;

			if( !warned[bad] )
			{
				warned[bad] = 1;
				fprintf( stderr, "\n###################################################################\n" );
				fprintf( stderr, "# WARNING: Group %d is forced to be a monophyletic cluster.\n", bad+1 );
				fprintf( stderr, "###################################################################\n" );
			}
			ps_add( &refused, im, jm );
		}

		/* side 0 */
		prevnode = hist[im];
		st->child[0] = prevnode;
		if( prevnode == -1 )
			st->member[0] = im;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[0] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}
		/* side 1 */
		prevnode = hist[jm];
		st->child[1] = prevnode;
		if( prevnode == -1 )
			st->member[1] = jm;
		else
		{
			const guide_step *p = steps + prevnode;
			st->member[1] = p->member[0] > p->member[1] ? p->member[1] : p->member[0];
		}

		minscore *= 0.5;
		st->len[0] = ( minscore - tmptmplen[im] );
		st->len[1] = ( minscore - tmptmplen[jm] );
		if( st->len[0] < 0.0 ) st->len[0] = 0.0;
		if( st->len[1] < 0.0 ) st->len[1] = 0.0;
		st->distfromtip = minscore;
		tmptmplen[im] = minscore;
		hist[im] = k;

		/* members of jm join im */
		nextleaf[tail[im]] = head[jm];
		tail[im] = tail[jm];

		mindisfrom[im] = 999.9;
		eff[im][jm-im] = 999.9;
		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( i == im || i == jm ) continue;
			if( i < im )
			{
				miniim = i; maxiim = im;
				minijm = i; maxijm = jm;
			}
			else if( i < jm )
			{
				miniim = im; maxiim = i;
				minijm = i; maxijm = jm;
			}
			else
			{
				miniim = im; maxiim = i;
				minijm = jm; maxijm = i;
			}
			eff0 = eff[miniim][maxiim-miniim];
			eff1 = eff[minijm][maxijm-minijm];
			tmp = eff[miniim][maxiim-miniim] = ( eff0 < eff1 ? eff0 : eff1 ) * sueff1 + ( eff0 + eff1 ) * sueff05;
			if( tmp < mindisfrom[i] )
			{
				mindisfrom[i] = tmp;
				nearest[i] = im;
			}
			if( tmp < mindisfrom[im] )
			{
				mindisfrom[im] = tmp;
				nearest[im] = i;
			}
			if( nearest[i] == jm ) nearest[i] = im;
		}

		ac[jm].prev->next = ac[jm].next;
		if( ac[jm].next != NULL ) ac[jm].next->prev = ac[jm].prev;

		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( nearest[i] == im )
			{
				if( i < im ) { miniim = i; maxiim = im; }
				else         { miniim = im; maxiim = i; }
				if( eff[miniim][maxiim-miniim] > mindisfrom[i] )
					setnearest_list( ac, eff, NULL, mindisfrom+i, nearest+i, i );
			}
		}
	}

done:
	free( refused.key );
	free( tmptmplen );
	free( mindisfrom );
	free( hist );
	free( nearest );
	free( ac );
	free( head );
	free( tail );
	free( nextleaf );
	free( gid );
	free( gsize );
	free( gcnt );
	free( touched );
	free( warned );
	return rc;
}

/* A tree built from a stale cluster (see guide_tree_cluster) can name a leaf
   twice; upstream's topolorderz then writes past its order array.  Stop there. */
static int *leaf_order( const guide_step *steps, int pos, int *order, const int *end )
{
	int k;
	for( k=0; k<2; k++ )
	{
		if( steps[pos].child[k] == -1 )
		{
			if( order == end ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
			*order++ = steps[pos].member[k];
		}
		else
			order = leaf_order( steps, steps[pos].child[k], order, end );
	}
	return order;
}

void guide_tree_leaf_order( int n, const guide_step *steps, int *order )
{
	if( n < 2 ) { if( n == 1 ) order[0] = 0; return; }
	leaf_order( steps, n-2, order, order + n );
}

int *guide_step_members( const guide_step *st, int **mem )
{
	int s, len[2], *side[2], leaf[2][2], *r;
	for( s=0; s<2; s++ )
	{
		if( st->child[s] == -1 )
		{
			leaf[s][0] = st->member[s];
			leaf[s][1] = -1;
			side[s] = leaf[s];
			len[s] = 1;
		}
		else
		{
			side[s] = mem[st->child[s]];
			for( len[s]=0; side[s][len[s]] != -1; len[s]++ ) ;
		}
	}
	r = xcalloc( len[0] + len[1] + 1, sizeof( int ) );
	memcpy( r, side[0], len[0] * sizeof( int ) );
	memcpy( r + len[0], side[1], len[1] * sizeof( int ) );
	r[len[0]+len[1]] = -1;
	return r;
}

int **guide_tree_members( int n, const guide_step *steps )
{
	int k, **mem = xcalloc( n > 1 ? n-1 : 1, sizeof( int * ) );
	for( k=0; k<n-1; k++ ) mem[k] = guide_step_members( steps + k, mem );
	return mem;
}

void guide_tree_members_free( int n, int **members )
{
	int k;
	if( !members ) return;
	for( k=0; k<n-1; k++ ) free( members[k] );
	free( members );
}

void guide_tree_weights( int nseq, guide_step *steps, double *node )
{
	int i, j, s;
	double total, *rootnode, *eff;

	rootnode = xcalloc( nseq, sizeof( double ) );
	eff = xcalloc( nseq, sizeof( double ) );

	for( i=0; i<nseq-1; i++ )
	{
		for( s=0; s<2; s++ )
			if( steps[i].len[s] < 0.0 )
			{
				fprintf( stderr, "WARNING: negative branch length %f, step %d-%d\n", steps[i].len[s], i, s );
				steps[i].len[s] = 0.0;
			}
	}
	for( i=0; i<nseq; i++ )
	{
		rootnode[i] = 0.0;
		eff[i] = 1.0;
	}

	/* Upstream walks the member list of every step (side 0, then side 1)
	 * and updates rootnode[s] and eff[s] of each member s.  The updates
	 * of one sequence do not involve any other, so the same operations
	 * in the same order are: from the step where s joins as a leaf, up
	 * the parents (parents have higher indices).  O(nseq) memory instead
	 * of the member lists of all steps. */
	if( nseq > 1 )
	{
		int *parent = xcalloc( nseq-1, sizeof( int ) ), *pside = xcalloc( nseq-1, sizeof( int ) );
		int *leafstep = xcalloc( nseq, sizeof( int ) ), *leafside = xcalloc( nseq, sizeof( int ) );
		for( i=0; i<nseq-1; i++ ) parent[i] = -1;
		for( i=0; i<nseq; i++ ) leafstep[i] = -1;
		for( i=0; i<nseq-1; i++ )
			for( j=0; j<2; j++ )
			{
				if( steps[i].child[j] == -1 ) { leafstep[steps[i].member[j]] = i; leafside[steps[i].member[j]] = j; }
				else { parent[steps[i].child[j]] = i; pside[steps[i].child[j]] = j; }
			}
		for( s=0; s<nseq; s++ )
		{
			int k = leafstep[s], side = leafside[s];
			while( k != -1 )
			{
				rootnode[s] += (double)steps[k].len[side] * eff[s];
				eff[s] *= 0.5;
				side = pside[k];
				k = parent[k];
			}
		}
		free( parent ); free( pside ); free( leafstep ); free( leafside );
	}

	for( i=0; i<nseq; i++ ) rootnode[i] += GETA3;
	total = 0.0;
	for( i=0; i<nseq; i++ ) total += rootnode[i];
	for( i=0; i<nseq; i++ ) node[i] = rootnode[i] / total;

	free( rootnode );
	free( eff );
}

/* ---- compact tree (compacttreegivendist, reformat_younger0_rec) -------- */

typedef struct ctnode {
	struct ctnode *parent, *child0, *child1;
	double height, len0, len1;
	int rep0, rep1;
} ctnode;

void guide_tree_compact( int njob, const double *mindists, const int *neighbors, guide_step *steps )
{
	ctnode *treept = xcalloc( (size_t)njob*2, sizeof( ctnode ) );
	ctnode *p, *b, *root, **stack;
	int i, n, pos, sp, *lastappear;
	double tmpdist;

	for( i=0; i<njob; i++ )
	{
		treept[i].rep0 = i;
		treept[i].rep1 = -1;
	}
	n = njob;
	tmpdist = mindists[1];
	treept[0].parent = treept+n;
	treept[1].parent = treept+n;
	treept[n].child0 = treept+0;
	treept[n].child1 = treept+1;
	treept[n].height = tmpdist * 0.5;
	treept[n].len0 = tmpdist * 0.5;
	treept[n].len1 = tmpdist * 0.5;
	treept[n].parent = NULL;
	treept[n].rep0 = 0;
	treept[n].rep1 = 1;
	root = treept+n;
	for( i=2; i<njob; i++ )
	{
		double mindist = mindists[i];
		n++;
		for( b=treept+neighbors[i], p=b->parent; p!=NULL; b=p, p=p->parent )
			if( p->height > mindist * 0.5 ) break;

		if( p == NULL )
		{
			treept[n].parent = NULL;
			root = treept+n;
		}
		else if( p->child0 == b )
		{
			p->child0 = treept+n;
			p->len0 = p->height-mindist*0.5;
			treept[n].parent = p;
		}
		else
		{
			p->child1 = treept+n;
			p->len1 = p->height-mindist*0.5;
			treept[n].parent = p;
		}
		treept[i].parent = treept+n;
		b->parent = treept+n;
		treept[n].child0 = b;
		treept[n].child1 = treept+i;
		treept[n].height = mindist * 0.5;
		treept[n].rep0 = b->rep0;
		treept[n].rep1 = treept[i].rep0;
		treept[n].len0 = mindist*0.5-b->height;
		treept[n].len1 = mindist*0.5;
	}

	/* reformat_younger0_rec as a post-order walk (child0, child1, node);
	 * iterative, the tree can be a chain of njob nodes */
	lastappear = xcalloc( njob, sizeof( int ) );
	for( i=0; i<njob; i++ ) lastappear[i] = -1;
	stack = xcalloc( (size_t)njob*2, sizeof( ctnode * ) );
	pos = 0;
	sp = 0;
	{
		ctnode *cur = root, *last = NULL;
		while( cur || sp )
		{
			if( cur && cur->rep1 != -1 )
			{
				stack[sp++] = cur;
				cur = cur->child0;
				continue;
			}
			cur = NULL;   /* leaf (or empty): nothing to emit */
			p = stack[sp-1];
			if( p->child1 && p->child1->rep1 != -1 && last != p->child1 )
			{
				cur = p->child1;
				continue;
			}
			sp--;
			{
				guide_step *st = steps + pos;
				int r0 = p->rep0, r1 = p->rep1;
				if( r0 < r1 )
				{
					st->member[0] = r0; st->member[1] = r1;
					st->len[0] = p->len0; st->len[1] = p->len1;
				}
				else
				{
					st->member[0] = r1; st->member[1] = r0;
					st->len[0] = p->len1; st->len[1] = p->len0;
				}
				st->child[0] = lastappear[st->member[0]];
				st->child[1] = lastappear[st->member[1]];
				lastappear[r0] = pos;
				lastappear[r1] = pos;
				st->distfromtip = p->height;
				pos++;
			}
			last = p;
		}
	}
	free( stack );
	free( lastappear );
	free( treept );
}

/* ---- Newick (infile.tree) ---------------------------------------------- */

typedef struct { char *s; size_t n, cap; } strbuf;

static void sb_add( strbuf *b, const char *t, size_t len )
{
	if( b->n + len + 1 > b->cap )
	{
		while( b->n + len + 1 > b->cap ) b->cap = b->cap ? b->cap * 2 : 4096;
		b->s = realloc( b->s, b->cap );
		if( !b->s ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	}
	memcpy( b->s + b->n, t, len );
	b->n += len;
	b->s[b->n] = 0;
}

/* "\n<i+1>_<name>\n" as in fixed_musclesupg_*_treeout: the name MAFFT reads
 * is '=' + at most 254 characters of the title (myfgets( name+1, B-2 )) */
static void add_label( strbuf *b, int i, const char *title )
{
	char nametmp[260], *nameptr, *tmpptr, buf[300];
	int j;
	nametmp[0] = '=';
	for( j=1; j<255 && title[j-1]; j++ )
	{
		char c = title[j-1];
		nametmp[j] = ( isalnum( (unsigned char)c ) || c == '/' || c == '=' || c == '-' || c == '{' || c == '}' ) ? c : '_';
	}
	nametmp[j] = 0;
	nameptr = nametmp + 1;
	if( ( tmpptr = strstr( nameptr, "_oe_" ) ) ) nameptr = tmpptr + 4;
	j = snprintf( buf, sizeof buf, "\n%d_%.900s\n", i+1, nameptr );
	sb_add( b, buf, (size_t)j );
}

char *guide_tree_newick( int n, const guide_step *steps, char *const *titles )
{
	/* sprintf( "(%s:%7.5f,%s:%7.5f)", sub0, len0, sub1, len1 ) at every
	 * step, built in one walk from the root (no repeated copying) */
	strbuf b = { NULL, 0, 0 };
	int *stack, *phase, sp = 0;
	char num[64];

	if( n < 2 ) return NULL;
	stack = xcalloc( n, sizeof( int ) );
	phase = xcalloc( n, sizeof( int ) );
	stack[sp] = n-2;
	phase[sp++] = 0;
	while( sp )
	{
		int k = stack[sp-1], side;
		const guide_step *st = steps + k;
		switch( phase[sp-1]++ )
		{
		case 0:
		case 2:
			side = phase[sp-1] == 1 ? 0 : 1;
			sb_add( &b, side == 0 ? "(" : ",", 1 );
			if( st->child[side] == -1 )
				add_label( &b, st->member[side], titles[st->member[side]] );
			else
			{
				stack[sp] = st->child[side];
				phase[sp++] = 0;
			}
			break;
		case 1:
		case 3:
			side = phase[sp-1] == 2 ? 0 : 1;
			sb_add( &b, num, (size_t)snprintf( num, sizeof num, ":%7.5f", st->len[side] ) );
			if( side == 1 )
			{
				sb_add( &b, ")", 1 );
				sp--;
			}
			break;
		}
	}
	sb_add( &b, ";\n", 2 );
	free( stack );
	free( phase );
	return b.s;
}
