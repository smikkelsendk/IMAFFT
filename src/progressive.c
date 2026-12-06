/* progressive: FFT-NS / NW-NS progressive alignment.
 *
 * Port of the FFT-NS path of MAFFT's disttbfast.c (disttbfast() and
 * treebase()): 6-mer distances, guide tree, sequence weights, progressive
 * merging along the tree, and (for FFT-NS-2) a second round with distances
 * taken from the first alignment.
 *
 * Group-to-group alignment uses the global-free ports in dpalign.c,
 * fftalign.c and msalign.c.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "progressive.h"
#include "kmer.h"
#include "tree.h"
#include "halfmtx.h"
#include "dpalign.h"
#include "spscore.h"
#include "parallel.h"

/* The linear-memory aligner (msalign.c) for a merge whose DP matrix would
 * be large.  Upstream switches on when either side is longer than 30000
 * and stays switched on for the rest of the tree, so a 31000 x 500 merge
 * (60 MB) uses it, and so do all later merges; cmafft decides per merge
 * by the matrix size: at most upstream's largest, 30000 x 30000 cells. */
#ifndef MEMSAVE_CELLS
#define MEMSAVE_CELLS ( 30000.0 * 30000.0 )
#endif
static int needs_memsave( int len1, int len2 )
{
#ifdef CMAFFT_UPSTREAM_QUIRKS
	return len1 > 30000 || len2 > 30000;
#else
	return (double)len1 * len2 > MEMSAVE_CELLS;
#endif
}

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void progressive_opts_default( progressive_opts *o )
{
	o->nguidetree = 2;
	o->use_fft = 1;
	o->force_fft = 0;
	o->sueff = 0.1;
	o->nevermemsave = 0;
	o->outgap = 0;
	o->unweighted = 0;
	o->legacygapcost = 0;
	o->nadd = 0;
	o->keeplength = 0;
	o->addprofile = 1;   /* upstream's default; -K (--add) clears it */
	o->nthreads = 0;
	o->nthreadstb = 0;
	o->compact = 0;
	o->merge = NULL;
	o->noalign = 0;
	o->treenames = NULL;
	o->newick = NULL;
}

static void strip_gaps( char *out, const char *in )
{
	for( ; *in; in++ ) if( *in != '-' ) *out++ = *in;
	*out = 0;
}

/* ---- distances from an alignment (msadistmtxthread) --------------------- */

typedef struct {
	const scoring *sc;
	int nseq;
	char **aln;
	const int *selfscore;
	hdist **mtx;
	const sp_compact *rows;   /* compact rows of aln, or NULL */
} msadist_ctx;

static void msa_distance_row( void *vctx, int tid, int i )
{
	msadist_ctx *c = vctx;
	double ssi = c->selfscore[i];
	int j;
	(void)tid;
	if( i % 100 == 0 ) fprintf( stderr, "\r% 5d / %d", i, c->nseq );
	for( j=i+1; j<c->nseq; j++ )
	{
		double ssj = c->selfscore[j], bunbo = ssi < ssj ? ssi : ssj, d;
		if( bunbo == 0.0 )
			d = 2.0;
		else
		{
			double ps = c->rows
				? sp_pairscore_compact( c->sc, c->rows, i, j, c->sc->penalty_dist )
				: sp_pairscore( c->sc, c->aln[i], c->aln[j], c->sc->penalty_dist );
			d = ( 1.0 - ps / bunbo ) * 2.0;
			if( d > 10 ) d = 10.0;
		}
		if( d < 0.0 )
		{
			fprintf( stderr, "WARNING: negative distance, iscoretmp = %f\n", d );
			d = 0.0;
		}
		c->mtx[i][j-i] = d;
	}
}

static void msa_distances( const scoring *sc, int nseq, char **aln, const int *selfscore, hdist **mtx, int nthreads )
{
	msadist_ctx c;
	c.sc = sc;
	c.nseq = nseq;
	c.aln = aln;
	c.selfscore = selfscore;
	c.mtx = mtx;
	c.rows = sp_compact_new( nseq, aln );
	par_for( par_nthreads( nthreads ), nseq-1, msa_distance_row, &c );
	sp_compact_free( (sp_compact *)c.rows );
}

/* nearest earlier sequence from the alignment (msacompactdisthalfmtxthread
 * with distcompact_msa: no clamp of negative distances, as upstream) */
typedef struct {
	const scoring *sc;
	int nseq;
	char **aln;
	const int *selfscore;
	double *mindist;
	int *nearest;
	const sp_compact *rows;   /* compact rows of aln, or NULL */
} msanear_ctx;

static void msa_nearest_row( void *vctx, int tid, int i )
{
	msanear_ctx *c = vctx;
	int j, nearest = -1;
	double mindist = 999.9;
	(void)tid;
	for( j=i-1; j>-1; j-- )
	{
		int bunbo = c->selfscore[i] < c->selfscore[j] ? c->selfscore[i] : c->selfscore[j];
		double d, dx;
		if( bunbo == 0 )
			d = 2.0;
		else
		{
			double ps = c->rows
				? sp_pairscore_compact( c->sc, c->rows, i, j, c->sc->penalty_dist )
				: sp_pairscore( c->sc, c->aln[i], c->aln[j], c->sc->penalty_dist );
			d = ( 1.0 - ps / bunbo ) * 2.0;
			if( d > 10 ) d = 10.0;
		}
		dx = d + kmer_preferenceval( i, j, c->nseq );
		if( dx < mindist )
		{
			mindist = dx;
			nearest = j;
		}
	}
	c->mindist[i] = mindist;
	c->nearest[i] = nearest;
}

static void msa_nearest( const scoring *sc, int nseq, char **aln, const int *selfscore,
                         double *mindist, int *nearest, int nthreads )
{
	msanear_ctx c;
	int i;
	c.sc = sc;
	c.nseq = nseq;
	c.aln = aln;
	c.selfscore = selfscore;
	c.mindist = mindist;
	c.nearest = nearest;
	c.rows = sp_compact_new( nseq, aln );
	par_for( par_nthreads( nthreads ), nseq, msa_nearest_row, &c );
	sp_compact_free( (sp_compact *)c.rows );
	for( i=0; i<nseq; i++ ) mindist[i] -= kmer_preferenceval( i, nearest[i], nseq );
}

/* ---- merging along the tree (treebase) --------------------------------- */

/* Group of sequences for one side of a merge: pointers into aseq and
 * normalised weights (fastconjuction_noname). */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff, double *oritotal )
{
	int k, m;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		mseq[k] = aseq[members[k]];
		peff[k] = eff[members[k]];
		total += peff[k];
	}
	*oritotal = total;
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

/* Scratch memory of one thread of merge_along_tree. */
typedef struct {
	dp_workspace *ws;
	double *effarr1, *effarr2;
	char **mseq1, **mseq2;
} merge_thread;

typedef struct {
	const progressive_opts *o;
	const scoring *sc;
	int nseq, parallel;
	int *nlen, *fftlog, **members;
	char **aseq;
	int *alloclen;           /* serial: grows for all rows, as upstream */
	int *rowcap;             /* parallel: capacity of each row (alloclen + 10) */
	const guide_step *steps;
	const double *eff;
	const char *mergeoralign;
	double ***cpmxhist;
	int memsave;             /* serial: switched on for the rest of this tree once a group gets very long */
	dp_fft_args fa;
	int *gaplen, *gapmap, *alreadyaligned;   /* --add (serial only) */
	merge_thread *th;
} merge_ctx;

static void oom( void )
{
	fprintf( stderr, "imafft: out of memory\n" );
	exit( 1 );
}

/* One merge.  In parallel mode, steps run concurrently on disjoint rows;
 * a step that would switch to the memsave aligner returns 1 instead
 * (upstream's switch depends on the order of the steps). */
static int merge_step( void *vctx, int tid, int l )
{
	merge_ctx *c = vctx;
	const progressive_opts *o = c->o;
	const scoring *sc = c->sc;
	merge_thread *t = c->th + tid;
	char **aseq = c->aseq;
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	const guide_step *st = c->steps + l;
	int m1 = st->member[0], m2 = st->member[1];
	int leaf0[2] = { m1, -1 }, leaf1[2] = { m2, -1 };
	const int *mem0 = st->child[0] == -1 ? leaf0 : c->members[st->child[0]];
	const int *mem1 = st->child[1] == -1 ? leaf1 : c->members[st->child[1]];
	double ***cpmxchild0 = st->child[0] == -1 ? NULL : c->cpmxhist + st->child[0];
	double ***cpmxchild1 = st->child[1] == -1 ? NULL : c->cpmxhist + st->child[1];
	int len1, len2, len1nocommongap, alloclen;
	int clus1, clus2, ffttry, i, memsave;
	double orieff1, orieff2;
	dp_profile_args pa;
	dp_fft_args fa = c->fa;
	char moa = c->mergeoralign ? c->mergeoralign[l] : 'a';
	char gapchar = ( moa == '1' || moa == '2' ) ? '=' : '-';   /* newgapstr */

	if( moa == 'n' ) return 0;

	len1 = (int)strlen( aseq[m1] );
	len2 = (int)strlen( aseq[m2] );
	if( c->parallel )
	{
		const int *mem[2];
		int side, k;
		if( !o->nevermemsave && needs_memsave( len1, len2 ) ) return 1;
		/* only buffer sizes depend on alloclen */
		alloclen = *c->alloclen < len1 + len2 ? len1 + len2 + 1000 : *c->alloclen;
		mem[0] = mem0; mem[1] = mem1;
		for( side=0; side<2; side++ )
			for( k=0; mem[side][k]>-1; k++ )
			{
				int m = mem[side][k];
				if( c->rowcap[m] < alloclen + 10 )
				{
					aseq[m] = realloc( aseq[m], alloclen + 10 );
					if( !aseq[m] ) oom();
					c->rowcap[m] = alloclen + 10;
				}
			}
		memsave = 0;
	}
	else
	{
		if( *c->alloclen < len1 + len2 )
		{
			fprintf( stderr, "\nReallocating.." );
			*c->alloclen = ( len1 + len2 ) + 1000;
			for( i=0; i<c->nseq; i++ )
			{
				aseq[i] = realloc( aseq[i], *c->alloclen + 10 );
				if( !aseq[i] ) oom();
			}
			c->gaplen = realloc( c->gaplen, ( *c->alloclen + 10 ) * sizeof( int ) );
			c->gapmap = realloc( c->gapmap, ( *c->alloclen + 10 ) * sizeof( int ) );
			if( !c->gaplen || !c->gapmap ) oom();
			fprintf( stderr, "done. *alloclen = %d\n", *c->alloclen );
		}
		alloclen = *c->alloclen;
#ifdef CMAFFT_UPSTREAM_QUIRKS
		if( !o->nevermemsave && !c->memsave && needs_memsave( len1, len2 ) )
		{
			fprintf( stderr, "\nlen1=%d, len2=%d, Switching to the memsave mode.\n", len1, len2 );
			c->memsave = 1;
		}
		memsave = c->memsave;
#else
		/* per merge: a child's cached profile may come from the other
		 * aligner.  Both build it alike (nalphabets+3 rows of alen+1,
		 * gap rows stored as 1 - frequency), as upstream's A__align and
		 * MSalignmm do; tests/unit/diff_profile (kern 2) mixes them. */
		memsave = !o->nevermemsave && needs_memsave( len1, len2 );
#endif
	}

	clus1 = gather( mem0, aseq, t->mseq1, t->effarr1, c->eff, &orieff1 );
	clus2 = gather( mem1, aseq, t->mseq2, t->effarr2, c->eff, &orieff2 );

	/* --add: the existing alignment loses its all-gap columns for the
	 * merge; they are put back afterwards */
	len1nocommongap = len1;
	if( moa == '1' )
	{
		add_findcommongaps( clus2, t->mseq2, c->gapmap );
		add_commongappick( clus2, t->mseq2 );
	}
	else if( moa == '2' )
	{
		add_findcommongaps( clus1, t->mseq1, c->gapmap );
		add_commongappick( clus1, t->mseq1 );
		len1nocommongap = (int)strlen( t->mseq1[0] );
	}

	if( l < 500 || l % 100 == 0 ) fprintf( stderr, "\rSTEP % 5d / %d ", l+1, c->nseq-1 );

	dp_profile_args_default( &pa, sc, dyn );
	pa.headgp = pa.tailgp = o->outgap;
	pa.firstmem = mem0[0];
	pa.calledbyfulltreebase = 1;
	pa.cpmxchild0 = cpmxchild0;
	pa.cpmxchild1 = cpmxchild1;
	pa.cpmxresult = c->cpmxhist + l;
	pa.orieff1 = orieff1;
	pa.orieff2 = orieff2;
	pa.legacygapcost = o->legacygapcost;
	pa.gapchar = gapchar;
	fa.gapchar = gapchar;

	ffttry = ( c->nlen[m1] > clus1 && c->nlen[m2] > clus2 );
	if( o->force_fft || ( o->use_fft && ffttry ) )
	{
		if( l < 500 || l % 100 == 0 ) fprintf( stderr, " f\b\b" );
		if( memsave )
			dp_falign_long( t->ws, sc, &fa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, alloclen, c->fftlog+m1 );
		else
			dp_falign( t->ws, sc, &fa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, alloclen, c->fftlog+m1 );
	}
	else
	{
		if( l < 500 || l % 100 == 0 ) fprintf( stderr, " d\b\b" );
		c->fftlog[m1] = 0;
		if( memsave )
			dp_align_profile_memsave( sc, &pa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, alloclen );
		else if( clus1 == 1 && clus2 == 1 )
			dp_align11( t->ws, sc, dyn, t->mseq1[0], t->mseq2[0], alloclen, o->outgap, o->outgap, gapchar );
		else
			dp_align_profile( t->ws, sc, &pa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, alloclen );
	}
	c->nlen[m1] = 0.5 * ( c->nlen[m1] + c->nlen[m2] );

	if( moa == '1' )
	{
		fprintf( stderr, "Check source!!!\n" );
		exit( 1 );
	}
	if( moa == '2' )
	{
		int gapmaplen = (int)strlen( t->mseq1[0] ) - len1nocommongap + len1, m;
		add_adjustgapmap( gapmaplen, c->gapmap, t->mseq1[0] );
		add_restorecommongaps( c->nseq, c->nseq-(clus1+clus2), aseq, mem0, mem1, c->gapmap, alloclen, '-' );
		add_findnewgaps( clus1, 0, t->mseq1, c->gaplen );
		add_insertnewgaps( t->ws, sc, c->nseq, c->alreadyaligned, aseq, mem0, mem1, c->gaplen, c->gapmap, alloclen,
		                   memsave ? 'M' : 'A', '-', o->legacygapcost );
		add_eq2dash( t->mseq1, clus1 );
		add_eq2dash( t->mseq2, clus2 );
		for( i=0; (m=mem1[i])>-1; i++ ) c->alreadyaligned[m] = 1;
	}
	if( c->parallel ) dp_workspace_trim( t->ws, (size_t)16 << 20 );   /* 16 MiB */
	return 0;
}

/* merge_step with the member list of step l built from its children's
 * lists, which are freed once the step has run (only the parent reads a
 * list, and the parent runs after its children) */
static int merge_node( void *vctx, int tid, int l )
{
	merge_ctx *c = vctx;
	const guide_step *st = c->steps + l;
	int r, s;
	c->members[l] = guide_step_members( st, c->members );
	r = merge_step( vctx, tid, l );
	if( r == 0 )
		for( s=0; s<2; s++ )
			if( st->child[s] != -1 ) { free( c->members[st->child[s]] ); c->members[st->child[s]] = NULL; }
	return r;
}

static void merge_along_tree( const progressive_opts *o, const scoring *sc, int nseq, int *nlen,
                              char **aseq, int *alloclen, const guide_step *steps, const double *eff,
                              const char *mergeoralign )
{
	merge_ctx c;
	int nthreads = par_nthreads( o->nthreadstb ), nsteps = nseq - 1, l, i, t;
	int *child0, *child1;

	/* --add merges change rows outside the merged groups; very long
	 * sequences would switch to the memsave aligner (see merge_step) */
	if( o->nadd ) nthreads = 1;
	else if( nthreads > nseq / 2 ) nthreads = nseq / 2 > 1 ? nseq / 2 : 1;

	memset( &c, 0, sizeof c );
	c.o = o;
	c.sc = sc;
	c.nseq = nseq;
	c.nlen = nlen;
	c.aseq = aseq;
	c.alloclen = alloclen;
	c.steps = steps;
	c.eff = eff;
	c.mergeoralign = mergeoralign;
	c.fftlog = xcalloc( nseq, sizeof( int ) );
	c.cpmxhist = xcalloc( nseq, sizeof( double ** ) );
	/* member lists are built per step and freed once the parent has run
	 * (merge_node): with deep trees, the lists of all steps would be
	 * O(nseq * depth) */
	c.members = xcalloc( nseq, sizeof( int * ) );
	c.gaplen = xcalloc( *alloclen+10, sizeof( int ) );
	c.gapmap = xcalloc( *alloclen+10, sizeof( int ) );
	c.alreadyaligned = xcalloc( nseq, sizeof( int ) );
	c.th = xcalloc( nthreads, sizeof( merge_thread ) );
	for( t=0; t<nthreads; t++ )
	{
		c.th[t].ws = dp_workspace_new();
		c.th[t].effarr1 = xcalloc( nseq, sizeof( double ) );
		c.th[t].effarr2 = xcalloc( nseq, sizeof( double ) );
		c.th[t].mseq1 = xcalloc( nseq, sizeof( char * ) );
		c.th[t].mseq2 = xcalloc( nseq, sizeof( char * ) );
	}

	for( i=0; i<nseq; i++ ) c.alreadyaligned[i] = ( i < nseq - o->nadd );

	c.fa.dyn = (double (*)[26])sc->n_dis_consweight_multi;
	c.fa.outgap = o->outgap;
	c.fa.fftscore = 1;
	c.fa.legacygapcost = o->legacygapcost;

	for( l=0; l<nseq; l++ ) c.fftlog[l] = 1;

	child0 = xcalloc( nsteps, sizeof( int ) );
	child1 = xcalloc( nsteps, sizeof( int ) );
	for( l=0; l<nsteps; l++ )
	{
		child0[l] = steps[l].child[0];
		child1[l] = steps[l].child[1];
	}
	if( nthreads > 1 )
	{
		/* keep the input to redo the whole tree serially if needed */
		char **save = xcalloc( nseq, sizeof( char * ) );
		int *savenlen = xcalloc( nseq, sizeof( int ) );
		c.rowcap = xcalloc( nseq, sizeof( int ) );
		for( i=0; i<nseq; i++ )
		{
			save[i] = xcalloc( strlen( aseq[i] ) + 1, 1 );
			strcpy( save[i], aseq[i] );
			savenlen[i] = nlen[i];
			c.rowcap[i] = *alloclen + 10;
		}
		c.parallel = 1;
		if( par_tree( nthreads, nsteps, child0, child1, merge_node, &c ) )
		{
			/* a group got very long: redo serially, as upstream */
			c.parallel = 0;
			for( l=0; l<nsteps; l++ ) { free( c.members[l] ); c.members[l] = NULL; }
			for( i=0; i<nseq; i++ )
			{
				strcpy( aseq[i], save[i] );
				nlen[i] = savenlen[i];
				c.fftlog[i] = 1;
			}
			for( l=0; l<nsteps; l++ ) { dp_profile_cache_free( c.cpmxhist[l] ); c.cpmxhist[l] = NULL; }
			/* rows have different capacities now; give them all *alloclen */
			for( i=0; i<nseq; i++ )
				if( c.rowcap[i] < *alloclen + 10 )
				{
					aseq[i] = realloc( aseq[i], *alloclen + 10 );
					if( !aseq[i] ) oom();
				}
		}
		for( i=0; i<nseq; i++ ) free( save[i] );
		free( save );
		free( savenlen );
		free( c.rowcap );
		c.rowcap = NULL;
	}
	/* serial steps never fail */
	if( !c.parallel && par_tree( 1, nsteps, child0, child1, merge_node, &c ) ) abort();
	free( child0 );
	free( child1 );

	for( t=0; t<nthreads; t++ )
	{
		dp_workspace_free( c.th[t].ws );
		free( c.th[t].effarr1 );
		free( c.th[t].effarr2 );
		free( c.th[t].mseq1 );
		free( c.th[t].mseq2 );
	}
	free( c.th );
	free( c.gaplen );
	free( c.gapmap );
	free( c.alreadyaligned );
	for( l=0; l<nseq-1; l++ ) dp_profile_cache_free( c.cpmxhist[l] );
	free( c.cpmxhist );
	guide_tree_members_free( nseq, c.members );
	free( c.fftlog );
}

/* ---- driver ------------------------------------------------------------- */

int progressive_align( const progressive_opts *o, const scoring *sc, int nseq, char **seq,
                       char ***alnout, int **orderout, add_gappos ***deletelist )
{
	int i, iguidetree, maxlen = 0, alloclen, nunknown, nadd = o->nadd, norg = nseq - o->nadd;
	int *nlen, *order, *selfscore = NULL;
	hdist **mtx = NULL;
	double *eff, *mindist = NULL;
	int *nearest = NULL;
	char **bseq = NULL, *mergeoralign = NULL, *originalgaps = NULL;
	guide_step *steps;

	if( deletelist ) *deletelist = NULL;
	*alnout = NULL;
	*orderout = NULL;
	for( i=0; i<nseq; i++ )
	{
		int l = (int)strlen( seq[i] );
		if( l > maxlen ) maxlen = l;
	}

	if( nseq < 2 )
	{
		char **aln = xcalloc( nseq > 0 ? (size_t)nseq : 1, sizeof( char * ) );
		for( i=0; i<nseq; i++ )
		{
			aln[i] = xcalloc( strlen( seq[i] ) + 1, 1 );
			strip_gaps( aln[i], seq[i] );
		}
		fprintf( stderr, "Warning: Only %d sequence found.\n", nseq );
		*alnout = aln;
		return 0;
	}

	if( scoring_check_alphabet( sc, nseq, seq ) ) return -1;


	nlen = xcalloc( nseq, sizeof( int ) );
	for( i=0; i<nseq; i++ ) nlen[i] = (int)strlen( seq[i] );

	fprintf( stderr, "\n\nMaking a distance matrix ..\n" );
	if( o->compact )
	{
		mindist = xcalloc( nseq, sizeof( double ) );
		nearest = xcalloc( nseq, sizeof( int ) );
		kmer_nearest( sc, nseq, seq, mindist, nearest, &nunknown, o->nthreads );
	}
	else
		mtx = kmer_distance_matrix( sc, nseq, seq, &nunknown, o->nthreads );
	if( nunknown ) fprintf( stderr, "\nThere are %d ambiguous characters.\n", nunknown );

	if( nadd )
	{
		for( i=0; i<norg; i++ )
			if( strlen( seq[i] ) != strlen( seq[0] ) )
			{
				fprintf( stderr, "#################################################################################\n" );
				fprintf( stderr, "# ERROR!\n" );
				fprintf( stderr, "# The original %d sequences must be aligned\n", norg );
				fprintf( stderr, "# alignmentlength = %d, but strlen(seq[%d])=%d\n", (int)strlen( seq[0] ), i, (int)strlen( seq[i] ) );
				fprintf( stderr, "#################################################################################\n" );
				if( mtx ) halfmtx_free( mtx, nseq );
				free( mindist );
				free( nearest );
				free( nlen );
				return -1;
			}
		if( o->keeplength )
		{
			originalgaps = xcalloc( maxlen+1, 1 );
			add_recordoriginalgaps( originalgaps, norg, seq );
		}
		mergeoralign = xcalloc( nseq, 1 );
	}

	steps = xcalloc( (size_t)nseq - 1, sizeof( guide_step ) );
	order = xcalloc( nseq, sizeof( int ) );
	eff = xcalloc( nseq, sizeof( double ) );

	for( iguidetree=0; iguidetree<o->nguidetree; iguidetree++ )
	{
		int calcpairdists = ( iguidetree != o->nguidetree - 1 );

		if( o->compact )
		{
			fprintf( stderr, "Constructing a tree ... " );
			guide_tree_compact( nseq, mindist, nearest, steps );
		}
		else if( o->merge )
		{
			fprintf( stderr, "Constructing a UPGMA tree ... " );
			if( guide_tree_cluster_constrained( nseq, mtx, o->sueff, o->merge->n, o->merge->groups, steps ) )
			{
				halfmtx_free( mtx, nseq );
				free( steps );
				free( order );
				free( eff );
				free( nlen );
				return -1;
			}
			if( !calcpairdists ) { halfmtx_free( mtx, nseq ); mtx = NULL; }
		}
		else
		{
			fprintf( stderr, "Constructing a UPGMA tree (efffree=%d) ... ", !calcpairdists );
			if( guide_tree_cluster_mt( nseq, mtx, o->sueff, !calcpairdists, o->newick || o->noalign, steps, par_nthreads( o->nthreads ) ) ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
			if( !calcpairdists ) { halfmtx_free( mtx, nseq ); mtx = NULL; }
		}
		fprintf( stderr, "\ndone.\n\n" );

		if( o->newick )
		{
			free( *o->newick );
			*o->newick = guide_tree_newick( nseq, steps, o->treenames );
		}
		guide_tree_leaf_order( nseq, steps, order );
		if( o->noalign )
		{
			if( mtx ) halfmtx_free( mtx, nseq );
			free( mindist );
			free( nearest );
			free( originalgaps );
			free( mergeoralign );
			free( steps );
			free( eff );
			free( nlen );
			*orderout = order;
			return 0;
		}
		if( o->unweighted )
			for( i=0; i<nseq; i++ ) eff[i] = 1.0;
		else
			guide_tree_weights( nseq, steps, eff );

		if( o->merge )
		{
			/* "Checking subalignment": stop without output (goto chudan) */
			if( !mergeoralign ) mergeoralign = xcalloc( nseq, 1 );
			if( merge_plan( o->merge, nseq, seq, steps, mergeoralign ) )
			{
				if( mtx ) halfmtx_free( mtx, nseq );
				free( mergeoralign );
				free( steps );
				free( order );
				free( eff );
				free( nlen );
				return 1;
			}
		}

		alloclen = maxlen*2+1;
		bseq = xcalloc( nseq, sizeof( char * ) );
		for( i=0; i<nseq; i++ ) bseq[i] = xcalloc( alloclen + 10, 1 );
		if( o->merge )
			merge_rows( o->merge, nseq, seq, bseq, 1 );
		else if( nadd )
		{
			int **members = guide_tree_members( nseq, steps );
			if( o->addprofile )
			{
				int found;
				for( i=norg; i<nseq; i++ )
					if( strlen( seq[i] ) != strlen( seq[norg] ) )
					{
						fprintf( stderr, "###############################################################################\n" );
						fprintf( stderr, "# ERROR!\n" );
						fprintf( stderr, "# The %d additional sequences must be aligned\n", nadd );
						fprintf( stderr, "# Otherwise, try the '--add' option, instead of '--addprofile' option.\n" );
						fprintf( stderr, "###############################################################################\n" );
						exit( 1 );
					}
				found = add_profile_plan( nseq, nadd, steps, members, mergeoralign );
				guide_tree_members_free( nseq, members );
				if( !found )
				{
					fprintf( stderr, "###############################################################################\n" );
					fprintf( stderr, "# ERROR!\n" );
					fprintf( stderr, "# There is no appropriate position to add the %d sequences in the guide tree.\n", nadd );
					fprintf( stderr, "# Check whether the %d sequences form a monophyletic cluster.\n", nadd );
					fprintf( stderr, "# If not, try the '--add' option, instead of the '--addprofile' option.\n" );
					fprintf( stderr, "############################################################################### \n" );
					exit( 1 );
				}
				add_commongappick( nadd, seq+norg );   /* in place, as upstream */
				for( i=norg; i<nseq; i++ ) strcpy( bseq[i], seq[i] );
			}
			else
			{
				add_merge_plan( nseq, nadd, steps, members, mergeoralign );
				guide_tree_members_free( nseq, members );
				for( i=norg; i<nseq; i++ ) strip_gaps( bseq[i], seq[i] );
			}
			add_commongappick( norg, seq );   /* in place, as upstream */
			for( i=0; i<norg; i++ ) strcpy( bseq[i], seq[i] );
		}
		else
			for( i=0; i<nseq; i++ ) strip_gaps( bseq[i], seq[i] );
		if( calcpairdists )
		{
			selfscore = xcalloc( nseq, sizeof( int ) );
			for( i=0; i<nseq; i++ ) selfscore[i] = (int)sp_pairscore( sc, seq[i], seq[i], sc->penalty_dist );
		}

		fprintf( stderr, "Progressive alignment %d/%d... \n", iguidetree+1, o->nguidetree );
		merge_along_tree( o, sc, nseq, nlen, bseq, &alloclen, steps, eff, mergeoralign );
		fprintf( stderr, "\ndone.\n\n" );

		if( calcpairdists )
		{
			fprintf( stderr, "Making a distance matrix from msa.. \n" );
			if( o->compact )
				msa_nearest( sc, nseq, bseq, selfscore, mindist, nearest, o->nthreads );
			else
				msa_distances( sc, nseq, bseq, selfscore, mtx, o->nthreads );
			fprintf( stderr, "\ndone.\n\n" );
			free( selfscore ); selfscore = NULL;
			for( i=0; i<nseq; i++ ) free( bseq[i] );
			free( bseq ); bseq = NULL;
		}
	}

	if( o->keeplength && nadd )
	{
		/* deletenewinsertions_whole, then restoreoriginalgaps */
		add_gappos **dl = xcalloc( nadd+1, sizeof( add_gappos * ) );
		int ndeleted;
		for( i=0; i<nadd; i++ )
		{
			dl[i] = xcalloc( 1, sizeof( add_gappos ) );
			dl[i][0].pos = -1;
		}
		ndeleted = add_deletenewinsertions_whole( norg, nadd, bseq, bseq+norg, dl );
		add_restoreoriginalgaps( nseq, bseq, originalgaps );
		if( ndeleted > 0 )
		{
			fprintf( stderr, "\nTo keep the alignment length, %d letters were DELETED.\n", ndeleted );
			fprintf( stderr, "To know the positions of deleted letters, rerun the same command with the --mapout option.\n" );
		}
		if( deletelist ) *deletelist = dl;
		else
		{
			for( i=0; i<nadd; i++ ) free( dl[i] );
			free( dl );
		}
	}

	free( mindist );
	free( nearest );
	free( originalgaps );
	free( mergeoralign );
	free( steps );
	free( eff );
	free( nlen );
	*alnout = bseq;
	*orderout = order;
	return 0;
}
