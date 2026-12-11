/* tbfast: progressive alignment with pairwise constraints.
 *
 * Port of the L/G/E-INS path of MAFFT's tbfast.c (main() and treebase()):
 * all-pairs alignment (pairwise.c), UPGMA-like guide tree from the
 * pairwise distances, sequence weights, constraint importances
 * (calcimportance_half), and merging along the tree with the constrained
 * profile aligner (A__align with impmtx).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "tbfast.h"
#include "parallel.h"
#include "tree.h"
#include "halfmtx.h"
#include "dpalign.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void tbfast_opts_default( tbfast_opts *o )
{
	pairwise_opts_default( &o->pair );
	o->outgap = 1;
	o->unweighted = 0;
	o->sueff = 0.1;
	o->minimumweight = 0.00001;
	o->fastathreshold = 2.7;
	o->legacygapcost = 0;
	o->outputhat23 = 0;
	o->nthreads = 0;
	o->noalign = 0;
	o->treenames = NULL;
	o->newick = NULL;
	o->nadd = 0;
	o->keeplength = 0;
	o->addprofile = 1;   /* upstream's default; -K (--add) clears it */
	o->merge = NULL;
	o->specificity = 0.0;
}

/* fastconjuction_noname */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff, double mineff,
                   double *oritotal )
{
	int k, m;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		m = members[k];
		mseq[k] = aseq[m];
		peff[k] = eff[m] < mineff ? mineff : eff[m];
		total += peff[k];
	}
	*oritotal = total;
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

/* scratch memory of one thread of merge_along_tree */
typedef struct {
	dp_workspace *ws;
	double *effarr1, *effarr2;
	char **mseq1, **mseq2;
	localhom ***shrink;      /* rows allocated when first used */
	lh_impmtx imp;           /* Salignmm.c's impmtx */
	double dynmtx[26][26];   /* --unalignlevel: this merge's matrix */
} tb_thread;

typedef struct {
	const tbfast_opts *o;
	const scoring *sc;
	int nseq, parallel;
	char **aseq;
	int *alloclen, *rowcap;
	const guide_step *steps;
	const double *eff;
	double *zeros;
	localhom **lh;
	int **members;
	double ***cpmxhist;
	const char *mergeoralign;                /* --add (serial only) */
	int *gaplen, *gapmap, *alreadyaligned;
	tb_thread *th;
} tb_ctx;

static int tb_step( void *vctx, int tid, int l )
{
	tb_ctx *c = vctx;
	const tbfast_opts *o = c->o;
	const scoring *sc = c->sc;
	tb_thread *t = c->th + tid;
	char **aseq = c->aseq;
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	const guide_step *st = c->steps + l;
	int m1 = st->member[0], m2 = st->member[1];
	int leaf0[2] = { m1, -1 }, leaf1[2] = { m2, -1 };
	const int *mem0 = st->child[0] == -1 ? leaf0 : c->members[st->child[0]];
	const int *mem1 = st->child[1] == -1 ? leaf1 : c->members[st->child[1]];
	int len1 = (int)strlen( aseq[m1] ), len2 = (int)strlen( aseq[m2] );
	int clus1, clus2, alloclen, i, len1nocommongap;
	double orieff1, orieff2, dumdb = 0.0;
	dp_profile_args pa;
	char moa = c->mergeoralign ? c->mergeoralign[l] : 'a';
	char gapchar = ( moa == '1' || moa == '2' ) ? '=' : '-';   /* newgapstr */

	if( moa == 'n' ) return 0;

	if( c->parallel )
	{
		const int *mem[2];
		int side, k;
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
					if( !aseq[m] ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
					c->rowcap[m] = alloclen + 10;
				}
			}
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
				if( !aseq[i] ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
			}
			if( c->gaplen )
			{
				c->gaplen = realloc( c->gaplen, ( *c->alloclen + 10 ) * sizeof( int ) );
				c->gapmap = realloc( c->gapmap, ( *c->alloclen + 10 ) * sizeof( int ) );
				if( !c->gaplen || !c->gapmap ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
			}
			fprintf( stderr, "done. *alloclen = %d\n", *c->alloclen );
		}
		alloclen = *c->alloclen;
	}

	clus1 = gather( mem0, aseq, t->mseq1, t->effarr1, c->eff, o->minimumweight, &orieff1 );
	clus2 = gather( mem1, aseq, t->mseq2, t->effarr2, c->eff, o->minimumweight, &orieff2 );

	/* --add: the existing alignment loses its all-gap columns for the
	 * merge (before the constraints are mapped to columns); they are put
	 * back afterwards */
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

	if( l < 1000 || l % 100 == 0 ) fprintf( stderr, "\rSTEP % 5d /%d ", l+1, c->nseq-1 );

	/* makedynamicmtx( dynamicmtx, n_dis_consweight_multi, dep[l].distfromtip ), called
	 * on every merge even without --unalignlevel: the offset min(0, distfromtip - spec)
	 * is then non-zero only for a negative height, which a negative pair score
	 * (e.g. a large --gep) can produce.  Without it the matrix is the plain one. */
	if( scoring_dist2offset( o->specificity, st->distfromtip * 2.0 ) != 0.0 )
	{
		scoring_dynamic_matrix( sc, o->specificity, st->distfromtip, t->dynmtx );
		dyn = t->dynmtx;
	}
	dp_profile_args_default( &pa, sc, dyn );
	/* Salignmm.c: the profile cache is off whenever specificityconsideration != 0 */
	if( o->specificity != 0.0 ) pa.cache_ok = 0;
	pa.headgp = pa.tailgp = o->outgap;
	pa.firstmem = mem0[0];
	pa.calledbyfulltreebase = 1;
	pa.cpmxchild0 = st->child[0] == -1 ? NULL : c->cpmxhist + st->child[0];
	pa.cpmxchild1 = st->child[1] == -1 ? NULL : c->cpmxhist + st->child[1];
	pa.cpmxresult = c->cpmxhist + l;
	pa.orieff1 = orieff1;
	pa.orieff2 = orieff2;
	pa.legacygapcost = o->legacygapcost;
	pa.gapchar = gapchar;

	if( c->lh )
	{
		int lgth1 = (int)strlen( t->mseq1[0] ), lgth2 = (int)strlen( t->mseq2[0] );
		for( i=0; i<clus1; i++ )
			if( !t->shrink[i] ) t->shrink[i] = xcalloc( c->nseq, sizeof( localhom * ) );
		lh_shrink( mem0, mem1, c->lh, t->shrink );
		lh_imp_reserve( &t->imp, lgth1, lgth2 );
		lh_fill_imp( t->imp.m, clus1, clus2, lgth1, lgth2, t->mseq1, t->mseq2, t->effarr1, t->effarr2, c->zeros, c->zeros,
		             t->shrink, mem0, mem1, o->fastathreshold );
		pa.imp = t->imp.m;
		pa.impmatch = &dumdb;
	}
	dp_align_profile( t->ws, sc, &pa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, alloclen );

	if( moa == '1' )   /* cannot happen: the added sequences have the highest numbers */
	{
		fprintf( stderr, "Check source!!\n" );
		exit( 1 );
	}
	if( moa == '2' )
	{
		int gapmaplen = (int)strlen( t->mseq1[0] ) - len1nocommongap + len1, m;
		add_adjustgapmap( gapmaplen, c->gapmap, t->mseq1[0] );
		add_restorecommongaps( c->nseq, c->nseq-(clus1+clus2), aseq, mem0, mem1, c->gapmap, alloclen, '-' );
		add_findnewgaps( clus1, 0, t->mseq1, c->gaplen );
		add_insertnewgaps( t->ws, sc, c->nseq, c->alreadyaligned, aseq, mem0, mem1, c->gaplen, c->gapmap, alloclen,
		                   'A', '-', o->legacygapcost );
		add_eq2dash( t->mseq1, clus1 );
		add_eq2dash( t->mseq2, clus2 );
		for( i=0; (m=mem1[i])>-1; i++ ) c->alreadyaligned[m] = 1;
	}
	if( c->parallel ) dp_workspace_trim( t->ws, (size_t)16 << 20 );   /* 16 MiB */
	return 0;
}

/* Each thread of the all-pairs stage and of the merges holds full DP
 * matrices for the pair it aligns: about TB_PAIR_BYTES and TB_MERGE_BYTES
 * per cell of the longest sequence squared (25 mitochondrial genomes of
 * ~17,000 bases, G-INS-i: 1.6 GiB and 4 GiB per thread).  The thread
 * counts are capped to fit in half the memory (par_cap_memory); the
 * thread count never changes the output. */
#define TB_PAIR_BYTES  6.5
#define TB_MERGE_BYTES 14.0

static double sq_len( int nseq, char **seq )
{
	double m = 0;
	int i;
	for( i=0; i<nseq; i++ ) { double l = (double)strlen( seq[i] ); if( l > m ) m = l; }
	return m * m;
}

/* treebase() with constraint == 2, alg 'A' */
static void merge_along_tree( const tbfast_opts *o, const scoring *sc, int nseq, char **aseq, int *alloclen,
                              const guide_step *steps, const double *eff, localhom **lh, const char *mergeoralign )
{
	tb_ctx c;
	int nthreads = par_nthreads( o->nthreads ), nsteps = nseq - 1, l, i, t;
	int *child0, *child1;

	if( nthreads > nseq / 2 ) nthreads = nseq / 2 > 1 ? nseq / 2 : 1;
	if( o->nadd ) nthreads = 1;   /* upstream: nthreadtb > 0 && nadd == 0 */
	nthreads = par_cap_memory( nthreads, TB_MERGE_BYTES * sq_len( nseq, aseq ) );

	memset( &c, 0, sizeof c );
	c.o = o;
	c.sc = sc;
	c.nseq = nseq;
	c.aseq = aseq;
	c.alloclen = alloclen;
	c.steps = steps;
	c.eff = eff;
	c.lh = lh;
	c.zeros = xcalloc( nseq, sizeof( double ) );
	c.cpmxhist = xcalloc( nseq, sizeof( double ** ) );
	c.members = guide_tree_members( nseq, steps );
	c.parallel = nthreads > 1;
	c.mergeoralign = mergeoralign;
	if( o->nadd )
	{
		c.gaplen = xcalloc( *alloclen+10, sizeof( int ) );
		c.gapmap = xcalloc( *alloclen+10, sizeof( int ) );
		c.alreadyaligned = xcalloc( nseq, sizeof( int ) );
		for( i=0; i<nseq; i++ ) c.alreadyaligned[i] = ( i < nseq - o->nadd );
	}
	c.th = xcalloc( nthreads, sizeof( tb_thread ) );
	for( t=0; t<nthreads; t++ )
	{
		c.th[t].ws = dp_workspace_new();
		c.th[t].effarr1 = xcalloc( nseq, sizeof( double ) );
		c.th[t].effarr2 = xcalloc( nseq, sizeof( double ) );
		c.th[t].mseq1 = xcalloc( nseq, sizeof( char * ) );
		c.th[t].mseq2 = xcalloc( nseq, sizeof( char * ) );
		if( lh ) c.th[t].shrink = xcalloc( nseq, sizeof( localhom ** ) );
	}
	if( c.parallel )
	{
		c.rowcap = xcalloc( nseq, sizeof( int ) );
		for( i=0; i<nseq; i++ ) c.rowcap[i] = *alloclen + 10;
	}

	if( lh ) lh_calc_importance( nseq, eff, aseq, lh, *alloclen );

	child0 = xcalloc( nsteps, sizeof( int ) );
	child1 = xcalloc( nsteps, sizeof( int ) );
	for( l=0; l<nsteps; l++ )
	{
		child0[l] = steps[l].child[0];
		child1[l] = steps[l].child[1];
	}
	par_tree( nthreads, nsteps, child0, child1, tb_step, &c );
	free( child0 );
	free( child1 );
	fprintf( stderr, "\ndone.\n" );

	for( t=0; t<nthreads; t++ )
	{
		dp_workspace_free( c.th[t].ws );
		free( c.th[t].effarr1 );
		free( c.th[t].effarr2 );
		free( c.th[t].mseq1 );
		free( c.th[t].mseq2 );
		if( c.th[t].shrink )
		{
			for( i=0; i<nseq; i++ ) free( c.th[t].shrink[i] );
			free( c.th[t].shrink );
		}
		lh_imp_free( &c.th[t].imp );
	}
	free( c.th );
	free( c.rowcap );
	free( c.gaplen );
	free( c.gapmap );
	free( c.alreadyaligned );
	for( l=0; l<nsteps; l++ ) dp_profile_cache_free( c.cpmxhist[l] );
	free( c.cpmxhist );
	guide_tree_members_free( nseq, c.members );
	free( c.zeros );
}

static int check_alphabet( const scoring *sc, int nseq, char **seq )
{
	int i;
	for( i=0; i<nseq; i++ )
	{
		const unsigned char *p;
		for( p=(const unsigned char *)seq[i]; *p; p++ )
		{
			if( *p >= 0x80 || sc->amino_n[*p] == -1 )
			{
				fprintf( stderr, "Illegal character %c\n", *p );
				return -1;
			}
		}
	}
	return 0;
}

int tbfast_align( const tbfast_opts *o, const scoring *scpair, const scoring *sc, int nseq, char **seq,
                  char ***alnout, int **orderout, hdist ***hat2, localhom ***hat3, add_gappos ***deletelist )
{
	int i, maxlen = 0, alloclen, constraint = o->fastathreshold >= 0.0001;
	int nadd = o->nadd, norg = nseq - o->nadd;
	char *mergeoralign = NULL, *originalgaps = NULL;
	hdist **dist;
	double *eff;
	localhom **lh = NULL;
	guide_step *steps;
	char **bseq;
	int *order;

	*alnout = NULL;
	*orderout = NULL;
	*hat2 = NULL;
	*hat3 = NULL;
	if( deletelist ) *deletelist = NULL;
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
			const char *p;
			char *q;
			aln[i] = xcalloc( strlen( seq[i] ) + 1, 1 );
			for( p=seq[i], q=aln[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;
			*q = 0;
		}
		fprintf( stderr, "Warning: Only %d sequence found.\n", nseq );
		*alnout = aln;
		return 0;
	}
	if( check_alphabet( scpair, nseq, seq ) ) return -1;
	if( nadd )   /* pairlocalalign() checks first */
	{
		for( i=norg-1; i>0; i-- )
			if( strlen( seq[i] ) != strlen( seq[0] ) )
			{
				fprintf( stderr, "#################################################################################\n" );
				fprintf( stderr, "# ERROR!                                                                       \n" );
				fprintf( stderr, "# For the --add option, the original%4d sequences must be aligned              \n", norg );
				fprintf( stderr, "#################################################################################\n" );
				return -1;
			}
	}

	dist = halfmtx_alloc( nseq );
	if( constraint ) lh = lh_table_new( nseq );
	{
		pairwise_opts po = o->pair;
		po.store_localhom = constraint && po.store_localhom;
		po.nthreads = par_cap_memory( par_nthreads( po.nthreads ), TB_PAIR_BYTES * (double)maxlen * maxlen );
		pairwise_all( &po, scpair, nseq, seq, dist, lh );
	}
	if( lh )
	{
		lh_table_scale( lh, nseq, 600, 5.8 );
		if( o->outputhat23 )
		{
			fprintf( stderr, "Writing hat3 for iterative refinement\n" );
			*hat3 = lh_table_hat3_roundtrip( lh, nseq );
			*hat2 = halfmtx_hat2_roundtrip( dist, nseq );
		}
	}

	if( nadd && o->keeplength )
	{
		originalgaps = xcalloc( maxlen+1, 1 );
		add_recordoriginalgaps( originalgaps, norg, seq );
	}

	steps = xcalloc( (size_t)nseq - 1, sizeof( guide_step ) );
	order = xcalloc( nseq, sizeof( int ) );
	eff = xcalloc( nseq, sizeof( double ) );

	fprintf( stderr, "Constructing a UPGMA tree ... " );
	if( o->merge )
	{
		if( guide_tree_cluster_constrained( nseq, dist, o->sueff, o->merge->n, o->merge->groups, steps ) )
		{
			halfmtx_free( dist, nseq );
			free( originalgaps );
			lh_table_free( lh, nseq );
			free( steps );
			free( order );
			free( eff );
			return -1;
		}
	}
	else
	{
		if( guide_tree_cluster( nseq, dist, o->sueff, 1, o->newick || o->noalign, steps ) ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
	}
	fprintf( stderr, "\ndone.\n\n" );
	halfmtx_free( dist, nseq );
	if( o->newick )
	{
		free( *o->newick );
		*o->newick = guide_tree_newick( nseq, steps, o->treenames );
	}

	guide_tree_leaf_order( nseq, steps, order );
	if( o->noalign )
	{
		free( originalgaps );
		lh_table_free( lh, nseq );
		free( steps );
		free( eff );
		*orderout = order;
		return 0;
	}
	if( o->unweighted )
		for( i=0; i<nseq; i++ ) eff[i] = 1.0;
	else
	{
		guide_tree_weights( nseq, steps, eff );
		for( i=norg; i<nseq; i++ ) eff[i] /= (double)100;
	}

	if( o->merge )
	{
		mergeoralign = xcalloc( nseq, 1 );
		if( merge_plan( o->merge, nseq, seq, steps, mergeoralign ) )
		{
			free( mergeoralign );
			lh_table_free( lh, nseq );
			free( steps );
			free( order );
			free( eff );
			return -1;
		}
	}

	alloclen = maxlen*2+1;
	bseq = xcalloc( nseq, sizeof( char * ) );
	for( i=0; i<nseq; i++ )
	{
		const char *p;
		char *q;
		bseq[i] = xcalloc( alloclen + 10, 1 );
		if( ( nadd && i < norg ) || o->merge ) continue;
		for( p=seq[i], q=bseq[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;
		*q = 0;
	}
	if( o->merge )
		merge_rows( o->merge, nseq, seq, bseq, 1 );
	else if( nadd )
	{
		int **members = guide_tree_members( nseq, steps );
		mergeoralign = xcalloc( nseq, 1 );
		if( o->addprofile )
		{
			int found;
			for( i=norg; i<nseq; i++ )
				if( strlen( seq[i] ) != strlen( seq[norg] ) )
				{
					fprintf( stderr, "###############################################################################\n" );
					fprintf( stderr, "# ERROR!                                                                      #\n" );
					fprintf( stderr, "# The%4d additional sequences must be aligned                                #\n", nadd );
					fprintf( stderr, "# Otherwise, try the '--add' option, instead of '--addprofile' option.        #\n" );
					fprintf( stderr, "###############################################################################\n" );
					exit( 1 );
				}
			found = add_profile_plan( nseq, nadd, steps, members, mergeoralign );
			guide_tree_members_free( nseq, members );
			if( !found )
			{
				fprintf( stderr, "###############################################################################\n" );
				fprintf( stderr, "# ERROR!                                                                      #\n" );
				fprintf( stderr, "# There is no appropriate position to add the%4d sequences in the guide tree.#\n", nadd );
				fprintf( stderr, "# Check whether the%4d sequences form a monophyletic cluster.                #\n", nadd );
				fprintf( stderr, "# If not, try the '--add' option, instead of the '--addprofile' option.       #\n" );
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
		}
		add_commongappick( norg, seq );   /* in place, as upstream */
		for( i=0; i<norg; i++ ) strcpy( bseq[i], seq[i] );
	}

	fprintf( stderr, "Progressive alignment ... \n" );
	merge_along_tree( o, sc, nseq, bseq, &alloclen, steps, eff, lh, mergeoralign );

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
	free( originalgaps );
	free( mergeoralign );

	lh_table_free( lh, nseq );
	free( steps );
	free( eff );
	*alnout = bseq;
	*orderout = order;
	return 0;
}
