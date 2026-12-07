/* refine: iterative refinement (FFT-NS-i, NW-NS-i).
 *
 * Ports of
 *   - dndpre.c main(): distances from the alignment, through the 3-decimal
 *     text format of the hat2 file;
 *   - dvtditr.c main(): guide tree, conserved-block anchors, segments;
 *   - tditeration.c TreeDependentIteration(): every branch of the guide tree
 *     in turn splits the alignment in two groups, which are realigned with
 *     the FFT aligner; the result is kept if the weighted sum-of-pairs score
 *     improves;
 *   - treeOperation.c: branch weights of the unrooted tree (weight 4) and
 *     sequence weights for a branch.
 * With pairwise constraints (L/G/E-INS-i) the branch realignment uses
 * Falign_localhom / partA__align and the scores include the constraint
 * bonus (part_imp_match_*).  Only the paths cmafft uses are ported (no
 * subalignments, single thread, utree, score_check 1).  Floating point
 * order and traversal orders follow upstream.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "refine.h"
#include "parallel.h"
#include "dpalign.h"
#include "halfmtx.h"
#include "spscore.h"
#include "tree.h"

#define MINLEN 0.001        /* treeOperation.c */
#define MAXBW 1.0
#define MINBW 0.01
#define EF_THREEWAY 1.0
#define DIVWINSIZE 20       /* dvtditr defaults (divWinSize, divThreshold) */
#define DIVTHRESHOLD 65
#define SEGMENTSIZE 150     /* mltaln9.c */
#define MAXSEG 100000

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void fatal( const char *msg )
{
	fprintf( stderr, "%s\n", msg );
	exit( 1 );
}

void refine_opts_default( refine_opts *o )
{
	o->niter = 100;
	o->sueff = 0.1;
	o->minimumweight = 0.00001;
	o->unweighted = 0;
	o->legacygapcost = 0;
	o->nevermemsave = 0;
	o->constraint = 0;
	o->fastathreshold = 0.0;
	o->nadd = 0;
	o->bunkatsu = 1;
	o->nthreads = 0;
	o->treenames = NULL;
	o->newick = NULL;
	o->merge = NULL;
	o->specificity = 0.0;
}

/* ---- dndpre ------------------------------------------------------------ */

/* value as written with "%#6.3f" and read back by input_new() */
static double hat2_round( double v )
{
	char buf[64];
	snprintf( buf, sizeof buf, "%#6.3f", v );
	buf[6] = 0;   /* input_new reads six characters */
	return atof( buf );
}

hdist **refine_distance_matrix( const scoring *sc, int nseq, char **aln, int maxdist, int nthreads )
{
	return refine_distance_matrix_ex( sc, nseq, aln, maxdist, 0, nthreads );
}

typedef struct {
	const scoring *sc;
	int nseq, maxdist, naive;
	char **aln;
	const double *selfscore;
	hdist **mtx;
	const sp_compact *rows;   /* compact rows of aln, or NULL */
} dndpre_ctx;

static void dndpre_row( void *vctx, int tid, int i )
{
	dndpre_ctx *c = vctx;
	double ssi = c->selfscore[i];
	int j;
	(void)tid;
	fprintf( stderr, "%4d/%4d\r", i+1, c->nseq );
	for( j=i+1; j<c->nseq; j++ )
	{
		double ssj = c->selfscore[j], bunbo = ssi < ssj ? ssi : ssj, mtxv;
		if( bunbo == 0.0 )
			mtxv = c->maxdist;
		else
		{
			int pen = c->naive ? 0 : c->sc->penalty;
			double ps = c->rows
				? sp_pairscore_compact( c->sc, c->rows, i, j, pen )
				: sp_pairscore( c->sc, c->aln[i], c->aln[j], pen );
			mtxv = c->maxdist * ( 1.0 - ps / bunbo );
		}
		if( mtxv < 0.0 )
		{
			fprintf( stderr, "WARNING: negative distance, mtxv = %f\n", mtxv );
			mtxv = 0.0;
		}
		if( mtxv > 9.0 )
		{
			fprintf( stderr, "WARNING: Distance %d-%d is strange, %f.\n", i, j, mtxv );
			mtxv = 9.9;
		}
		c->mtx[i][j-i] = hat2_round( mtxv );
	}
}

hdist **refine_distance_matrix_ex( const scoring *sc, int nseq, char **aln, int maxdist, int naive, int nthreads )
{
	hdist **mtx = halfmtx_alloc( nseq );
	double *selfscore = xcalloc( nseq, sizeof( double ) );
	dndpre_ctx c;
	int i;

	for( i=0; i<nseq; i++ )
		selfscore[i] = sp_pairscore( sc, aln[i], aln[i], sc->penalty );

	c.sc = sc;
	c.nseq = nseq;
	c.maxdist = maxdist;
	c.naive = naive;
	c.aln = aln;
	c.selfscore = selfscore;
	c.mtx = mtx;
	c.rows = sp_compact_new( nseq, aln );
	par_for( par_nthreads( nthreads ), nseq-1, dndpre_row, &c );
	sp_compact_free( (sp_compact *)c.rows );
	free( selfscore );
	return mtx;
}

/* ---- guide tree in upstream's topol/len form --------------------------- */

typedef struct {
	int n;
	int ***topol;          /* topol[k][s]: members of side s of step k, -1 terminated */
	double **len;          /* len[k][s] */
	int (*leafparent)[2];  /* step/side where leaf i joins */
	int (*stepparent)[2];  /* step/side where step k is merged (k < n-2) */
} rtree;

static void rtree_build( rtree *t, int n, const guide_step *steps )
{
	int k, s;
	t->n = n;
	t->topol = xcalloc( n, sizeof( int ** ) );
	t->len = xcalloc( n, sizeof( double * ) );
	t->leafparent = xcalloc( n, sizeof *t->leafparent );
	t->stepparent = xcalloc( n, sizeof *t->stepparent );
	for( k=0; k<n-1; k++ )
	{
		t->topol[k] = xcalloc( 2, sizeof( int * ) );
		t->len[k] = xcalloc( 2, sizeof( double ) );
		for( s=0; s<2; s++ )
		{
			int *p = t->topol[k][s] = xcalloc( n+1, sizeof( int ) ), prev = steps[k].child[s];
			t->len[k][s] = steps[k].len[s];
			if( prev == -1 )
			{
				*p++ = steps[k].member[s];
				t->leafparent[steps[k].member[s]][0] = k;
				t->leafparent[steps[k].member[s]][1] = s;
			}
			else
			{
				/* fixed_musclesupg_double_treeout: smaller first member first */
				int *pt1 = t->topol[prev][0], *pt2 = t->topol[prev][1], *q;
				if( *pt1 > *pt2 ) { q = pt1; pt1 = pt2; pt2 = q; }
				for( q=pt1; *q!=-1; ) *p++ = *q++;
				for( q=pt2; *q!=-1; ) *p++ = *q++;
				t->stepparent[prev][0] = k;
				t->stepparent[prev][1] = s;
			}
			*p = -1;
		}
	}
}

static void rtree_free( rtree *t )
{
	int k;
	for( k=0; k<t->n-1; k++ )
	{
		free( t->topol[k][0] );
		free( t->topol[k][1] );
		free( t->topol[k] );
		free( t->len[k] );
	}
	free( t->topol );
	free( t->len );
	free( t->leafparent );
	free( t->stepparent );
}

/* ---- unrooted tree and branch weights (treeOperation.c) ---------------- */

typedef struct tnode {
	struct tnode *children[3];
	double length[3];
	double *weightptr[3];
	int *members[3];
} tnode;

typedef struct {
	tnode *node;           /* 2n: steps 0..n-2, then leaves n..2n-1 */
	double **bw;           /* branch weights, bw[k][s] */
	int **complement;      /* member lists made for internal nodes */
	int ncomplement;
} wtree;

static int is_leaf( const tnode *nd ) { return nd->children[1] == NULL; }

static void link_nodes( tnode *a, int *count, int ia, tnode *b, double length, double *wp, int *members )
{
	int c = count[ia]++;
	a->length[c] = length;
	a->weightptr[c] = wp;
	a->children[c] = b;
	a->members[c] = members;
}

/* treeCnv: rooted topol -> unrooted node graph (the root step is dissolved) */
static void wtree_build( wtree *w, const rtree *t )
{
	int n = t->n, i, ps, pl, j;
	tnode *st;
	int *count = xcalloc( 2 * n, sizeof( int ) );

	w->node = st = xcalloc( 2 * n, sizeof( tnode ) );
	w->bw = xcalloc( n, sizeof( double * ) );
	for( i=0; i<n; i++ ) w->bw[i] = xcalloc( 2, sizeof( double ) );
	w->complement = xcalloc( n, sizeof( int * ) );
	w->ncomplement = 0;

	for( i=0; i<n-1; i++ ) for( j=0; j<2; j++ )
		if( t->len[i][j] < MINLEN ) t->len[i][j] = MINLEN;   /* checkMinusLength, in place */

	for( i=n; i<n*2; i++ )
	{
		ps = t->leafparent[i-n][0]; pl = t->leafparent[i-n][1];
		link_nodes( st+ps, count, ps, st+i, t->len[ps][pl], &w->bw[ps][pl], t->topol[ps][pl] );
		link_nodes( st+i, count, i, st+ps, t->len[ps][pl], &w->bw[ps][pl], t->topol[ps][pl] );
	}
	for( i=0; i<n-2; i++ )
	{
		int *neg = w->complement[w->ncomplement++] = xcalloc( n+1, sizeof( int ) ), *q = neg, m;
		char *in = xcalloc( n, 1 );
		ps = t->stepparent[i][0]; pl = t->stepparent[i][1];
		link_nodes( st+ps, count, ps, st+i, t->len[ps][pl], &w->bw[ps][pl], t->topol[ps][pl] );
		/* negativeMember2 */
		for( q=t->topol[ps][pl]; *q!=-1; q++ ) in[*q] = 1;
		for( m=0, q=neg; m<n; m++ ) if( !in[m] ) *q++ = m;
		*q = -1;
		free( in );
		link_nodes( st+i, count, i, st+ps, t->len[ps][pl], &w->bw[ps][pl], neg );
	}

	/* unrooted: connect step n-3 with the other child of the root */
	if( st[n-2].children[0] == &st[n-3] ) i = 1;
	else if( st[n-2].children[1] == &st[n-3] ) i = 0;
	else fatal( "Error in treeCnv" );
	st[n-3].length[2] = t->len[n-2][0] + t->len[n-2][1];
	st[n-3].weightptr[2] = &w->bw[n-2][0];
	st[n-3].children[2] = st[n-2].children[i];
	{
		tnode *other = st[n-2].children[i];
		other->children[2] = &st[n-3];
		other->length[2] = t->len[n-2][0] + t->len[n-2][1];
		other->weightptr[2] = &w->bw[n-2][0];
	}
	free( count );
}

static void wtree_free( wtree *w, int n )
{
	int i;
	for( i=0; i<w->ncomplement; i++ ) free( w->complement[i] );
	free( w->complement );
	for( i=0; i<n; i++ ) free( w->bw[i] );
	free( w->bw );
	free( w->node );
}

/* the two neighbours of ob other than op, and the slot of op */
static void other_two( const tnode *ob, const tnode *op, int dir_ch[2], int *dir_pa )
{
	int i, count = 0;
	*dir_pa = -10;
	for( i=0; i<3; i++ )
	{
		if( ob->children[i] != op )
		{
			if( count == 2 ) fatal( "Invalid call" );
			dir_ch[count++] = i;
		}
		else *dir_pa = i;
	}
	if( count != 2 ) fatal( "Invalid call" );
}

static double synthetic_length( const tnode *ob, const tnode *op )
{
	int dir_ch[2], dir_pa, nanflag = 0;
	double value, t0, t1;

	if( is_leaf( ob ) ) return ob->length[0];
	other_two( ob, op, dir_ch, &dir_pa );
	t0 = synthetic_length( ob->children[dir_ch[0]], ob );
	t1 = synthetic_length( ob->children[dir_ch[1]], ob );
	if( t0 ) t0 = 1.0 / t0; else nanflag = 1;
	if( t1 ) t1 = 1.0 / t1; else nanflag = 1;
	if( nanflag ) value = 0.0;
	else
	{
		value = t0 + t1;
		value = 1.0 / value;
	}
	value += ob->length[dir_pa];
	return value;
}

static double calc_w( const tnode *ob, const tnode *op )
{
	int dir_ch[2], dir_pa;
	double a, b, c, f, s, value;

	if( is_leaf( ob ) ) return 1.0;
	other_two( ob, op, dir_ch, &dir_pa );
	a = synthetic_length( ob->children[dir_ch[0]], ob );
	b = synthetic_length( ob->children[dir_ch[1]], ob );
	c = synthetic_length( ob->children[dir_pa], ob );
	if( !c ) return MAXBW;
	if( !a || !b ) return MINBW;
	f = EF_THREEWAY;
	s = ( b*c + c*a + a*b );
	value = a*b*(c+a)*(c+b) / ( c*(a+b) * f * s );
	return sqrt( value );
}

/* calcBranchWeight */
static void wtree_branch_weights( wtree *w, const rtree *t )
{
	int n = t->n, i, ps, pl;
	tnode *st = w->node, *top, *btm;

	for( i=n; i<n*2; i++ )
	{
		ps = t->leafparent[i-n][0]; pl = t->leafparent[i-n][1];
		if( ps == n-2 ) continue;
		top = st + ps; btm = st + i;
		w->bw[ps][pl] = calc_w( top, btm ) * calc_w( btm, top );
	}
	for( i=0; i<n-3; i++ )
	{
		ps = t->stepparent[i][0]; pl = t->stepparent[i][1];
		if( ps == n-2 ) continue;
		top = st + ps; btm = st + i;
		w->bw[ps][pl] = calc_w( top, btm ) * calc_w( btm, top );
	}
	top = st[n-3].children[2];
	btm = st + i;
	w->bw[n-2][0] = calc_w( top, btm ) * calc_w( btm, top );
	w->bw[n-2][1] = 1.0;
}

static void weight_rec( double *result, const tnode *ob, const tnode *op )
{
	int dir_ch[2], dir_pa, i, m;
	if( is_leaf( ob ) ) return;
	other_two( ob, op, dir_ch, &dir_pa );
	for( i=0; ( m = ob->members[dir_ch[0]][i] ) != -1; i++ ) result[m] *= *ob->weightptr[dir_ch[0]];
	weight_rec( result, ob->children[dir_ch[0]], ob );
	for( i=0; ( m = ob->members[dir_ch[1]][i] ) != -1; i++ ) result[m] *= *ob->weightptr[dir_ch[1]];
	weight_rec( result, ob->children[dir_ch[1]], ob );
}

/* weightFromABranch: sequence weights seen from branch (step, side) */
static void weight_from_branch( const wtree *w, const rtree *t, double *result, int step, int lorr )
{
	int n = t->n, i;
	const tnode *st = w->node, *top, *btm;

	if( step == n-2 )
	{
		top = st[n-2].children[0];
		btm = st + n-3;
	}
	else
	{
		for( i=0; i<3; i++ )
			if( st[step].members[i][0] == t->topol[step][lorr][0] ) break;
		if( i == 3 ) fatal( "Incorrect call of weightFromABranch." );
		btm = st[step].children[i];
		top = st + step;
	}
	for( i=0; i<n; i++ ) result[i] = 1.0;
	weight_rec( result, btm, top );
	weight_rec( result, top, btm );
}

/* distFromABranch: the length of the path from branch (step, side) to
 * every leaf (for --unalignlevel's distance classes) */
static void dist_rec( double *result, const tnode *ob, const tnode *op )
{
	int dir_ch[2], dir_pa, i, m;
	if( is_leaf( ob ) ) return;
	other_two( ob, op, dir_ch, &dir_pa );
	for( i=0; ( m = ob->members[dir_ch[0]][i] ) != -1; i++ ) result[m] += ob->length[dir_ch[0]];
	dist_rec( result, ob->children[dir_ch[0]], ob );
	for( i=0; ( m = ob->members[dir_ch[1]][i] ) != -1; i++ ) result[m] += ob->length[dir_ch[1]];
	dist_rec( result, ob->children[dir_ch[1]], ob );
}

static void dist_from_branch( const wtree *w, const rtree *t, double *result, int step, int lorr )
{
	int n = t->n, i;
	const tnode *st, *top, *btm;

	if( n == 2 )
	{
		result[0] = t->len[0][0];
		result[1] = t->len[0][1];
		return;
	}
	st = w->node;
	if( step == n-2 )
	{
		top = st[n-2].children[0];
		btm = st + n-3;
	}
	else
	{
		for( i=0; i<3; i++ )
			if( st[step].members[i][0] == t->topol[step][lorr][0] ) break;
		if( i == 3 ) fatal( "Incorrect call of distFromABranch." );
		btm = st[step].children[i];
		top = st + step;
	}
	for( i=0; i<n; i++ ) result[i] = 0.0;
	dist_rec( result, btm, top );
	dist_rec( result, top, btm );
}

/* ---- conserved blocks (searchAnchors) ---------------------------------- */

static int search_anchors( const scoring *sc, int nseq, char **seq, int *centers )
{
	int i, j, k, status = 0, value = 0, length = 0, start = 0;
	int len = (int)strlen( seq[0] );
	double score = 0.0, threshold;
	double *stra = xcalloc( len + DIVWINSIZE, sizeof( double ) );   /* sic: upstream reads past len */

	threshold = (int)DIVTHRESHOLD / 100.0 * 600.0 * DIVWINSIZE;
	for( i=0; i<len; i++ )
	{
		stra[i] = 0.0;
		for( k=0; k<nseq-1; k++ ) for( j=k+1; j<nseq; j++ )
			stra[i] += sc->n_dis[sc->amino_n[(unsigned char)seq[k][i]]][sc->amino_n[(unsigned char)seq[j][i]]];
		stra[i] /= (double)nseq * ( nseq-1 ) / 2;
	}

	for( j=0; j<DIVWINSIZE; j++ ) score += stra[j];
	for( i=1; i<len-DIVWINSIZE; i++ )
	{
		score = score - stra[i-1] + stra[i+DIVWINSIZE-1];
		if( score > threshold )
		{
			if( !status )
			{
				status = 1;
				start = i;
				length = 0;
			}
			length++;
		}
		if( score <= threshold || length > SEGMENTSIZE )
		{
			if( status )
			{
				centers[value] = ( start + i + DIVWINSIZE ) / 2;
				length = 0;
				status = 0;
				value++;
				if( value > MAXSEG - 3 ) fatal( "TOO MANY SEGMENTS!" );
			}
		}
	}
	if( status )
		centers[value++] = ( start + i + DIVWINSIZE ) / 2;
	free( stra );
	return value;
}

/* ---- TreeDependentIteration -------------------------------------------- */

typedef struct {
	const refine_opts *o;
	const scoring *sc;
	const rtree *t;
	const wtree *w;        /* NULL without branch weights */
	const wtree *dw;       /* the unrooted tree for distFromABranch (--unalignlevel) */
	/* --unalignlevel: distance classes (maxdistclass) and their matrices */
	int nclass;
	double (*classmats)[26][26];
	int weight;            /* 4: branch weights, 0: unweighted */
	int niter;
	int alloclen;
	dp_fft_args fa;
	/* constraints */
	localhom **lh;
	double *zeros;         /* kozo weights (unused, all 0) */
	char (*skip)[2];       /* skipthisbranch, NULL if none */
	/* trials run speculatively in parallel, see tree_dependent_iteration */
	int nworkers;          /* worker threads besides the committing one */
	int nslots;
	struct trial_slot *slots;
} refine_ctx;

/* fastconjuction_noname */
static int gather( const int *memlist, char **seq, char **aseq, double *peff, const double *eff, double mineff )
{
	int k, m;
	double total = 0.0;
	for( k=0; *memlist!=-1; memlist++, k++ )
	{
		m = *memlist;
		aseq[k] = seq[m];
		peff[k] = eff[m] < mineff ? mineff : eff[m];
		total += peff[k];
	}
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

/* One trial of TreeDependentIteration: split the alignment at branch
 * (l, k), realign the two groups, score.  A trial reads the current
 * alignment and writes only its own slot, so several trials can run at
 * once on the same alignment. */
typedef struct trial_slot {
	/* scratch memory */
	dp_workspace *ws;
	lh_impmtx imp;         /* partSalignmm.c's impmtx (persistent, as upstream) */
	localhom ***shrink;    /* rows allocated when first used */
	char **aseq;           /* the realigned copy of the alignment */
	double *effarr, *effarr1, *effarr2;
	char **mseq1, **mseq2;
	int *memlist1, *memlist2;
	char *pair;
	/* --unalignlevel: distances from the branch, classes of the pairs */
	double *distarr;
	dp_various various;
	/* the trial and its result */
	int state;             /* SLOT_FREE, SLOT_QUEUED, SLOT_RUNNING, SLOT_DONE */
	long seq;              /* position in the sequence of trials */
	int version;           /* version of the alignment it started from */
	int l, k;
	int identity;
	double mscore, tscore;
} trial_slot;

enum { SLOT_FREE, SLOT_QUEUED, SLOT_RUNNING, SLOT_DONE };

static void slot_init( trial_slot *t, int nseq, int alloclen, int constraint, int nclass )
{
	int i;
	memset( t, 0, sizeof *t );
	t->ws = dp_workspace_new();
	if( constraint ) t->shrink = xcalloc( nseq, sizeof( localhom ** ) );
	t->aseq = xcalloc( nseq, sizeof( char * ) );
	for( i=0; i<nseq; i++ ) t->aseq[i] = xcalloc( alloclen + 1, 1 );
	t->effarr = xcalloc( nseq, sizeof( double ) );
	t->effarr1 = xcalloc( nseq, sizeof( double ) );
	t->effarr2 = xcalloc( nseq, sizeof( double ) );
	t->mseq1 = xcalloc( nseq, sizeof( char * ) );
	t->mseq2 = xcalloc( nseq, sizeof( char * ) );
	t->memlist1 = xcalloc( nseq + 1, sizeof( int ) );
	t->memlist2 = xcalloc( nseq + 1, sizeof( int ) );
	t->pair = xcalloc( nseq, 1 );
	if( nclass )
	{
		t->distarr = xcalloc( nseq, sizeof( double ) );
		t->various.nclass = nclass;
		t->various.eff1s = xcalloc( nclass, sizeof( double * ) );
		t->various.eff2s = xcalloc( nclass, sizeof( double * ) );
		for( i=0; i<nclass; i++ )
		{
			t->various.eff1s[i] = xcalloc( nseq, sizeof( double ) );
			t->various.eff2s[i] = xcalloc( nseq, sizeof( double ) );
		}
		t->various.which = xcalloc( nseq, sizeof( int * ) );
		for( i=0; i<nseq; i++ ) t->various.which[i] = xcalloc( nseq, sizeof( int ) );
	}
}

static void slot_free( trial_slot *t, int nseq )
{
	int i;
	dp_workspace_free( t->ws );
	lh_imp_free( &t->imp );
	if( t->shrink )
	{
		for( i=0; i<nseq; i++ ) free( t->shrink[i] );
		free( t->shrink );
	}
	for( i=0; i<nseq; i++ ) free( t->aseq[i] );
	free( t->aseq );
	free( t->effarr ); free( t->effarr1 ); free( t->effarr2 );
	free( t->mseq1 ); free( t->mseq2 );
	free( t->memlist1 ); free( t->memlist2 );
	free( t->pair );
	if( t->distarr )
	{
		for( i=0; i<t->various.nclass; i++ ) { free( t->various.eff1s[i] ); free( t->various.eff2s[i] ); }
		free( t->various.eff1s ); free( t->various.eff2s );
		for( i=0; i<nseq; i++ ) free( t->various.which[i] );
		free( t->various.which );
		free( t->distarr );
	}
}

/* one segment being refined */
typedef struct {
	refine_ctx *c;
	int locnjob;
	char **bseq;           /* the current alignment; changes only while no trial runs */
	int version;           /* bumped when bseq changes: running trials are stale */
	int quit;
	par_sync *sy;
} seg_run;

static int stale( seg_run *r, const trial_slot *t )
{
	return __atomic_load_n( &r->version, __ATOMIC_RELAXED ) != t->version;
}

static void run_trial( seg_run *r, trial_slot *t )
{
	refine_ctx *c = r->c;
	const rtree *tr = c->t;
	int locnjob = r->locnjob, l = t->l, k = t->k;
	char **aseq = t->aseq, **bseq = r->bseq;
	int i, ii, length, clus1, clus2, s1, s2, intdum;
	double impmatch = 0.0;
	const int *rp;
	dp_fft_args fa = c->fa;

	if( stale( r, t ) ) return;
	fa.cancel = &r->version;   /* Falign stops between segments once stale */
	fa.cancel_ver = t->version;

	/* OneClusterAndTheOther_fast */
	memset( t->pair, 0, locnjob );
	for( i=0, rp=tr->topol[l][k]; *rp>-1; rp++ ) { t->pair[*rp] = 1; t->memlist1[i++] = *rp; }
	t->memlist1[i] = -1;
	for( i=0, ii=0; i<locnjob; i++ ) if( !t->pair[i] ) t->memlist2[ii++] = i;
	t->memlist2[ii] = -1;
	s1 = t->memlist1[0];
	s2 = t->memlist2[0];

	if( c->nclass ) dist_from_branch( c->dw, tr, t->distarr, l, k );
	if( c->weight == 0 )
		for( i=0; i<locnjob; i++ ) t->effarr[i] = 1.0;
	else
		weight_from_branch( c->w, tr, t->effarr, l, k );

	for( i=0; i<locnjob; i++ ) strcpy( aseq[i], bseq[i] );
	length = (int)strlen( aseq[0] );

	clus1 = gather( t->memlist1, aseq, t->mseq1, t->effarr1, t->effarr, c->o->minimumweight );
	clus2 = gather( t->memlist2, aseq, t->mseq2, t->effarr2, t->effarr, c->o->minimumweight );

	if( c->nclass )
	{
		/* classifypairs (smalldistmtx from distontree, USEDISTONTREE) */
		dp_various *v = &t->various;
		int cl, jj, im, jm;
		v->mats = c->classmats;
		for( cl=0; cl<c->nclass; cl++ )
		{
			for( i=0; i<clus1; i++ ) v->eff1s[cl][i] = 0.0;
			for( jj=0; jj<clus2; jj++ ) v->eff2s[cl][jj] = 0.0;
		}
		for( i=0; ( im = t->memlist1[i] ) != -1; i++ )
			for( jj=0; ( jm = t->memlist2[jj] ) != -1; jj++ )
			{
				double sd = t->distarr[im] + t->distarr[jm];
				cl = (int)( sd / 2.0 * 10 );   /* ndistclass */
				if( cl >= c->nclass ) cl = c->nclass - 1;
				v->eff1s[cl][i] = t->effarr1[i];
				v->eff2s[cl][jj] = t->effarr2[jj];
				v->which[i][jj] = cl;
			}
		fa.various = v;
	}

	t->mscore = sp_intergroup_score( c->sc, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, length );
	if( stale( r, t ) ) return;

	if( c->lh )
	{
		double oimpmatch = 0.0;
		for( i=0; i<clus1; i++ )
			if( !t->shrink[i] ) t->shrink[i] = xcalloc( locnjob, sizeof( localhom * ) );
		lh_shrink( t->memlist1, t->memlist2, c->lh, t->shrink );
		lh_imp_reserve( &t->imp, length, length );
		lh_fill_imp_tracked( &t->imp, clus1, clus2, t->mseq1, t->mseq2, t->effarr1, t->effarr2,
		                     c->zeros, c->zeros, t->shrink, t->memlist1, t->memlist2, c->o->fastathreshold );
		for( i=length-1; i>=0; i-- ) oimpmatch += t->imp.m[i][i];
		t->mscore = oimpmatch + t->mscore;
		fa.implo = t->imp.lo;
		fa.imphi = t->imp.hi;
		dp_falign_localhom( t->ws, c->sc, &fa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2,
		                    c->alloclen, t->imp.m, &impmatch );
	}
	else
		dp_falign( t->ws, c->sc, &fa, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, c->alloclen, &intdum );
	if( stale( r, t ) ) return;

	t->identity = !strcmp( aseq[s1], bseq[s1] );
	t->identity *= !strcmp( aseq[s2], bseq[s2] );

	if( !t->identity )
	{
		length = (int)strlen( t->mseq1[0] );
		t->tscore = sp_intergroup_score( c->sc, t->mseq1, t->mseq2, t->effarr1, t->effarr2, clus1, clus2, length );
		if( c->lh ) t->tscore = impmatch + t->tscore;
	}
}

/* worker thread: run queued trials, lowest position first */
static void trial_worker( seg_run *r )
{
	refine_ctx *c = r->c;
	par_lock( r->sy );
	for( ;; )
	{
		trial_slot *t = NULL;
		int i;
		if( r->quit ) break;
		for( i=0; i<c->nslots; i++ )
			if( c->slots[i].state == SLOT_QUEUED && ( !t || c->slots[i].seq < t->seq ) ) t = c->slots + i;
		if( !t ) { par_wait( r->sy ); continue; }
		t->state = SLOT_RUNNING;
		par_unlock( r->sy );
		run_trial( r, t );
		par_lock( r->sy );
		t->state = SLOT_DONE;
		par_broadcast( r->sy );
	}
	par_unlock( r->sy );
}

/* Drop all queued and finished trials and wait for the running ones
 * (stale after a version bump, so they stop early).  Lock held. */
static void drain_trials( seg_run *r )
{
	refine_ctx *c = r->c;
	int i, running;
	for( ;; )
	{
		running = 0;
		for( i=0; i<c->nslots; i++ )
		{
			if( c->slots[i].state == SLOT_RUNNING ) running = 1;
			else c->slots[i].state = SLOT_FREE;
		}
		if( !running ) break;
		par_wait( r->sy );
	}
}

/* Trial g of the sequence: iteration *it, branch (*l, *k).  Even
 * iterations go l = 0 .. locnjob-2, odd ones back; k = 0, 1, except only
 * k = 1 at l = locnjob-2. */
static void trial_at( long g, int locnjob, int *it, int *l, int *k )
{
	int nl = 2 * locnjob - 3;
	long p = g % nl;
	*it = (int)( g / nl );
	if( *it % 2 == 0 )
	{
		*l = (int)( p / 2 );
		*k = *l == locnjob-2 ? 1 : (int)( p % 2 );
	}
	else if( p == 0 )
	{
		*l = locnjob-2;
		*k = 1;
	}
	else
	{
		*l = locnjob-3 - (int)( ( p - 1 ) / 2 );
		*k = (int)( ( p - 1 ) % 2 );
	}
}

/* Commits the trials in order, as the serial loop of TreeDependentIteration
 * would, and keeps up to nslots trials queued or running ahead of it. */
static void trial_committer( seg_run *r )
{
	refine_ctx *c = r->c;
	int locnjob = r->locnjob;
	char **bseq = r->bseq;
	int nl = 2 * locnjob - 3;     /* branches per iteration: k = 0, 1, except only k = 1 at l = locnjob-2 */
	long total = (long)c->niter * nl, gissue = 0, gcommit;
	int i, j, l, k, iterate = -1, converged = 0, oscillating;
	double tscore = 0.0, cut = 0.0;
	double *history = xcalloc( (size_t)c->niter * locnjob * 2, sizeof( double ) );
	const int cooling = 1;
	/* memo: the outcome of branch (l, k) when it was last committed
	 * without a change, valid while the alignment version is the same */
	int *memo_ver = xcalloc( (size_t)locnjob * 2, sizeof( int ) );
	double *memo_score = xcalloc( (size_t)locnjob * 2, sizeof( double ) );
	char *memo_id = xcalloc( (size_t)locnjob * 2, 1 );
	char *memo_ok = xcalloc( (size_t)locnjob * 2, 1 );
	static int memo_mode = -1;   /* 0 off, 1 on, 2 check */
	static long memo_hits;
	if( memo_mode < 0 )
	{
		const char *e = getenv( "CMAFFT_MEMO" );
		memo_mode = e ? atoi( e ) : 1;
	}
#define MEMO_HIT( ll, kk ) ( memo_mode && memo_ok[(ll)*2+(kk)] && memo_ver[(ll)*2+(kk)] == r->version )

#define HISTORY( it, ll, kk ) history[ ( (size_t)(it) * locnjob + (ll) ) * 2 + (kk) ]

	if( cooling ) cut *= 2.0;
	par_lock( r->sy );
	for( gcommit=0; gcommit<total; gcommit++ )
	{
		trial_slot *t = NULL;
		int it;

		/* queue trials ahead */
		for( ; gissue < total && gissue - gcommit < c->nslots; gissue++ )
		{
			trial_slot *f = NULL;
			trial_at( gissue, locnjob, &it, &l, &k );
			if( c->skip && c->skip[l][k] ) continue;
			if( memo_mode == 1 && MEMO_HIT( l, k ) ) continue;
			for( i=0; i<c->nslots; i++ ) if( c->slots[i].state == SLOT_FREE ) { f = c->slots + i; break; }
			if( !f ) break;
			f->l = l;
			f->k = k;
			f->seq = gissue;
			f->version = r->version;
			f->state = SLOT_QUEUED;
		}
		par_broadcast( r->sy );

		trial_at( gcommit, locnjob, &it, &l, &k );
		if( it != iterate )
		{
			iterate = it;
			if( cooling ) cut *= 0.5;
		}
		fprintf( stderr, "STEP %03d-%03d-%d ", iterate+1, l+1, k );
		if( c->skip && c->skip[l][k] )
		{
			fprintf( stderr, " skip.      \r" );
			continue;
		}
		for( i=0; i<c->nslots; i++ )
			if( c->slots[i].state != SLOT_FREE && c->slots[i].seq == gcommit ) t = c->slots + i;
		if( memo_mode == 1 && MEMO_HIT( l, k ) )
		{
			if( t )
			{
				/* queued before the memo was stored (the same branch ends one
				 * iteration and starts the next): drop it, waiting if it runs */
				while( t->state == SLOT_RUNNING ) par_wait( r->sy );
				t->state = SLOT_FREE;
			}
			memo_hits++;
			tscore = memo_score[l*2+k];
			fprintf( stderr, memo_id[l*2+k] ? " identical.   " : " rejected." );
			converged++;
			goto committed;
		}
		if( !t ) fatal( "refine: trial not queued" );
		if( c->nworkers == 0 )
		{
			t->state = SLOT_RUNNING;
			par_unlock( r->sy );
			run_trial( r, t );
			par_lock( r->sy );
			t->state = SLOT_DONE;
		}
		while( t->state != SLOT_DONE ) par_wait( r->sy );
		if( memo_mode == 2 && MEMO_HIT( l, k ) )
		{
			double want = t->identity ? t->mscore : t->mscore;
			memo_hits++;
			if( memo_id[l*2+k] != (char)t->identity || memo_score[l*2+k] != want
			    || ( !t->identity && t->tscore > t->mscore ) )
				fatal( "refine: memo check failed" );
		}

		if( t->identity )
		{
			tscore = t->mscore;
			fprintf( stderr, " identical.   " );
			converged++;
			t->state = SLOT_FREE;
		}
		else
		{
			double mscore = t->mscore;
			tscore = t->tscore;
			if( isnan( mscore ) ) fatal( "\n\nmscore became NaN" );
			if( isnan( tscore ) ) fatal( "\n\ntscore became NaN" );
			if( tscore > mscore - cut/100.0*mscore )
			{
				/* the trials after this one started from the old alignment:
				 * drop them, and wait for the running ones (they stop early) */
				__atomic_store_n( &r->version, r->version + 1, __ATOMIC_RELAXED );
				for( ;; )
				{
					int running = 0;
					for( i=0; i<c->nslots; i++ )
					{
						if( c->slots + i == t ) continue;
						if( c->slots[i].state == SLOT_RUNNING ) running = 1;
						else c->slots[i].state = SLOT_FREE;
					}
					if( !running ) break;
					par_wait( r->sy );
				}
				for( i=0; i<locnjob; i++ ) strcpy( bseq[i], t->aseq[i] );
				for( i=0; i<c->nslots; i++ ) c->slots[i].state = SLOT_FREE;
				gissue = gcommit + 1;
				fprintf( stderr, " accepted." );
				converged = 0;
			}
			else
			{
				fprintf( stderr, " rejected." );
				tscore = mscore;
				converged++;
				t->state = SLOT_FREE;
			}
		}
		if( tscore == ( t->identity ? t->mscore : t->mscore ) && r->version == t->version )
		{
			/* not accepted: the alignment is unchanged */
			memo_ok[l*2+k] = 1;
			memo_ver[l*2+k] = r->version;
			memo_score[l*2+k] = tscore;
			memo_id[l*2+k] = (char)t->identity;
		}
	committed:
		fprintf( stderr, "\r" );

		HISTORY( iterate, l, k ) = tscore;

		if( converged >= locnjob * 2 )
		{
			fprintf( stderr, "\nConverged.\n\n" );
			break;
		}
		if( iterate >= 1 )
		{
			oscillating = 0;
			for( j=iterate-2; j>=0; j-=2 )
			{
				if( tscore == HISTORY( j, l, k ) )
				{
					oscillating = 1;
					break;
				}
			}
			if( ( oscillating && !cooling ) || ( oscillating && cut < 0.001 && cooling ) )
			{
				fprintf( stderr, "\nOscillating.\n\n" );
				break;
			}
		}
	}
	/* stop the workers; trials still running are stale */
	__atomic_store_n( &r->version, r->version + 1, __ATOMIC_RELAXED );
	r->quit = 1;
	drain_trials( r );
	par_broadcast( r->sy );
	par_unlock( r->sy );
#undef HISTORY
#undef MEMO_HIT
	free( history );
	free( memo_ver ); free( memo_score ); free( memo_id ); free( memo_ok );
	if( getenv( "CMAFFT_MEMO_STATS" ) ) fprintf( stderr, "MEMO hits=%ld\n", memo_hits );
}

static void segment_thread( void *vctx, int tid )
{
	if( tid == 0 ) trial_committer( vctx );
	else trial_worker( vctx );
}

/* Refine one segment: aseq (input) -> bseq.
 *
 * The trials (iterate, l, k) form a fixed sequence, and the alignment
 * changes only when a trial is accepted.  Worker threads run the next
 * trials on the current alignment while this thread commits them in
 * order, exactly as the serial loop would; an accepted trial makes the
 * ones after it stale (they are dropped and rerun).  The result is the
 * same for every number of threads. */
static void tree_dependent_iteration( refine_ctx *c, int locnjob, char **aseq, char **bseq )
{
	seg_run r;
	int i;
	for( i=0; i<locnjob; i++ ) strcpy( bseq[i], aseq[i] );
	memset( &r, 0, sizeof r );
	r.c = c;
	r.locnjob = locnjob;
	r.bseq = bseq;
	r.sy = par_sync_new();
	for( i=0; i<c->nslots; i++ ) c->slots[i].state = SLOT_FREE;
	par_run( c->nworkers + 1, segment_thread, &r );
	par_sync_free( r.sy );
}

/* ---- dvtditr ----------------------------------------------------------- */

/* commongappick: remove columns that are gaps in every sequence */
static void remove_common_gaps( int nseq, char **seq )
{
	int i, j, count, len = (int)strlen( seq[0] );
	int *map = xcalloc( len + 1, sizeof( int ) );
	for( i=0, count=0; i<=len; i++ )
	{
		for( j=0; j<nseq; j++ ) if( seq[j][i] != '-' ) break;
		if( j != nseq ) map[count++] = i;
	}
	for( j=0; j<nseq; j++ ) for( i=0; i<count; i++ ) seq[j][i] = seq[j][map[i]];
	free( map );
}

/* counteff_simple (sequence weights for the constraints; negative branch
 * lengths are used as they are) */
static void counteff_simple( int nseq, const rtree *t, double *node )
{
	int i, j, s1, s2;
	double total, *rootnode = xcalloc( nseq, sizeof( double ) ), *eff = xcalloc( nseq, sizeof( double ) );
	for( i=0; i<nseq; i++ )
	{
		rootnode[i] = 0.0;
		eff[i] = 1.0;
	}
	for( i=0; i<nseq-1; i++ )
	{
		for( j=0; ( s1 = t->topol[i][0][j] ) > -1; j++ )
		{
			rootnode[s1] += t->len[i][0] * eff[s1];
			eff[s1] *= 0.5;
		}
		for( j=0; ( s2 = t->topol[i][1][j] ) > -1; j++ )
		{
			rootnode[s2] += t->len[i][1] * eff[s2];
			eff[s2] *= 0.5;
		}
	}
	for( i=0; i<nseq; i++ ) rootnode[i] += 0.001;   /* GETA3 */
	total = 0.0;
	for( i=0; i<nseq; i++ ) total += rootnode[i];
	for( i=0; i<nseq; i++ ) node[i] = rootnode[i] / total;
	free( rootnode );
	free( eff );
}

void refine_alignment( const refine_opts *o, const scoring *sc, int nseq, char **aln, hdist **dist,
                       localhom **lh, char ***out, int **orderout )
{
	refine_ctx c;
	rtree t;
	wtree w;
	guide_step *steps;
	int i, j, k, iseg, nseg, nlenmax, *anchors, *order;
	char **seq_g, **seq, **bseq, **res_g;

	memset( &c, 0, sizeof c );
	c.o = o;
	c.sc = sc;
	c.niter = o->niter;
	c.weight = o->unweighted ? 0 : 4;
	if( nseq == 2 )
	{
		c.weight = 0;
		c.niter = 1;
	}

	nlenmax = (int)strlen( aln[0] );
	c.alloclen = nlenmax * 9;
	memset( &c.fa, 0, sizeof c.fa );
	c.fa.dyn = (double (*)[26])sc->n_dis_consweight_multi;
	c.fa.outgap = 1;
	c.fa.fftscore = 1;
	c.fa.legacygapcost = o->legacygapcost;
	c.fa.kobetsubunkatsu = 1;
	c.fa.fftkeika = 1;
	if( o->constraint ) c.lh = lh;
	if( o->specificity != 0.0 )
	{
		/* calcmaxdistclass, makescoringmatrices (ndistclass 10) */
		int cl;
		double rep;
		if( !c.lh ) { fprintf( stderr, "imafft: --unalignlevel needs the constraints (G-INS-i)\n" ); exit( 1 ); }
		for( cl=0; cl<10; cl++ )
		{
			rep = (double) 2 * cl / 10;
			if( scoring_dist2offset( o->specificity, rep ) == 0.0 ) break;
		}
		c.nclass = cl + 1;   /* 11 when no class has offset 0 (--unalignlevel > 0.9) */
		c.classmats = xcalloc( c.nclass, sizeof *c.classmats );
		for( cl=0; cl<c.nclass; cl++ )
		{
			rep = (double) 2 * cl / 10;
			scoring_dynamic_matrix( sc, o->specificity, rep * 0.5, c.classmats[cl] );
		}
	}
	if( nlenmax > 50000 && !o->nevermemsave && !c.lh )
	{
		fprintf( stderr, "\nnlenmax=%d, Switching to the memsave mode\n", nlenmax );
		c.fa.memsave = 1;
	}

	seq_g = xcalloc( nseq, sizeof( char * ) );
	seq = xcalloc( nseq, sizeof( char * ) );
	bseq = xcalloc( nseq, sizeof( char * ) );
	res_g = xcalloc( nseq, sizeof( char * ) );
	for( i=0; i<nseq; i++ )
	{
		seq_g[i] = xcalloc( c.alloclen + 1, 1 );
		seq[i] = xcalloc( c.alloclen + 1, 1 );
		bseq[i] = xcalloc( c.alloclen + 1, 1 );
		res_g[i] = xcalloc( c.alloclen + 1, 1 );
		strcpy( seq_g[i], aln[i] );
	}
	remove_common_gaps( nseq, seq_g );

	/* guide tree from the distances (fixed_musclesupg_double_treeout) */
	steps = xcalloc( nseq, sizeof( guide_step ) );
	/* fixed_supg_double_treeout_constrained with --merge */
	if( o->merge )
	{
		if( guide_tree_cluster_constrained( nseq, dist, o->sueff, o->merge->n, o->merge->groups, steps ) )
			exit( 1 );
	}
	else
	{
		/* fixed_musclesupg_double_treeout: full matrix, nothing freed */
		if( guide_tree_cluster( nseq, dist, o->sueff, 0, 1, steps ) ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
	}
	halfmtx_free( dist, nseq );
	if( o->newick )
	{
		free( *o->newick );
		*o->newick = guide_tree_newick( nseq, steps, o->treenames );
	}
	rtree_build( &t, nseq, steps );
	c.t = &t;

	order = xcalloc( nseq, sizeof( int ) );
	{
		const int *r;
		j = 0;
		for( r=t.topol[nseq-2][0]; *r!=-1; r++ ) order[j++] = *r;
		for( r=t.topol[nseq-2][1]; *r!=-1; r++ ) order[j++] = *r;
	}

	if( c.lh )
	{
		/* TreeDependentIteration: weights for the constraints before
		 * treeCnv clamps the branch lengths */
		double *effarrforlocalhom = xcalloc( nseq, sizeof( double ) );
		counteff_simple( nseq, &t, effarrforlocalhom );
		lh_calc_importance( nseq, effarrforlocalhom, seq_g, c.lh, c.alloclen );
		free( effarrforlocalhom );
		c.zeros = xcalloc( nseq, sizeof( double ) );
	}

	if( ( c.weight == 4 || o->specificity != 0.0 ) && nseq > 2 )
	{
		wtree_build( &w, &t );
		wtree_branch_weights( &w, &t );
		if( c.weight == 4 ) c.w = &w;
		c.dw = &w;
	}

	if( o->merge )
	{
		/* "Checking subalignment": every sub-MSA is one branch (the
		 * constrained tree makes sure of it); branches inside one are
		 * skipped.  dvtditr's commongappick on bseq is dead (bseq is
		 * overwritten per segment). */
		guide_step *gs = steps;
		char *moa = xcalloc( nseq, 1 );
		if( merge_plan( o->merge, nseq, seq_g, gs, moa ) ) exit( 1 );
		free( moa );
		c.skip = xcalloc( nseq, sizeof *c.skip );
		merge_skip_branches( o->merge, nseq, t.topol, c.skip );
	}
	else if( o->nadd > 0 )
	{
		/* a branch is skipped if it would split the existing alignment
		 * (overlapmember && !samemember with the first nseq-nadd) */
		int norg = nseq - o->nadd;
		c.skip = xcalloc( nseq, sizeof *c.skip );
		for( j=0; j<nseq-1; j++ )
			for( k=0; k<2; k++ )
			{
				const int *r;
				int nref = 0, nmem = 0;
				for( r=t.topol[j][k]; *r>-1; r++ ) { nmem++; if( *r < norg ) nref++; }
				if( nref > 0 && !( nref == norg && nmem == norg ) ) c.skip[j][k] = 1;
			}
	}

	fprintf( stderr, "\n" );
	anchors = xcalloc( strlen( seq_g[0] ) + 3, sizeof( int ) );
	/* constraint or -B: one segment */
	nseg = ( c.lh || !o->bunkatsu ) ? 0 : search_anchors( sc, nseq, seq_g, anchors + 1 );
	anchors[0] = 0;
	anchors[nseg+1] = (int)strlen( seq_g[0] );
	nseg += 2;

	/* trial slots: one per thread, within a memory budget */
	{
		int nthreads = par_nthreads( o->nthreads );
		double slotmem = (double)nseq * ( c.alloclen + 1 ) + ( c.lh ? 8.0 * nlenmax * nlenmax : 0.0 );
		c.nslots = nthreads;
		if( c.nslots > 1 && c.nslots * slotmem > 2e9 ) c.nslots = (int)( 2e9 / slotmem );
		if( c.nslots < 1 ) c.nslots = 1;
		c.slots = xcalloc( c.nslots, sizeof( trial_slot ) );
		for( i=0; i<c.nslots; i++ ) slot_init( c.slots + i, nseq, c.alloclen, c.lh != NULL, c.nclass );
		c.nworkers = c.nslots > 1 ? c.nslots : 0;
	}
	{
		int pos = 0;
		for( iseg=0; iseg<nseg-1; iseg++ )
		{
			int tmplen = anchors[iseg+1] - anchors[iseg];
			for( j=0; j<nseq; j++ )
			{
				memcpy( seq[j], seq_g[j] + anchors[iseg], tmplen );
				seq[j][tmplen] = 0;
			}
			fprintf( stderr, "Segment %3d/%3d %4d-%4d\n", iseg+1, nseg-1, pos+1, pos+1+tmplen );
			tree_dependent_iteration( &c, nseq, seq, bseq );
			for( i=0; i<nseq; i++ ) strcat( res_g[i], bseq[i] );
			pos = (int)strlen( res_g[0] );
		}
	}
	fprintf( stderr, "done\n" );
	for( i=0; i<c.nslots; i++ ) slot_free( c.slots + i, nseq );
	free( c.slots );
	free( c.zeros );

	free( c.skip );
	if( c.dw ) wtree_free( &w, nseq );
	free( c.classmats );
	rtree_free( &t );
	free( steps );
	free( anchors );
	for( i=0; i<nseq; i++ ) { free( seq_g[i] ); free( seq[i] ); free( bseq[i] ); }
	free( seq_g ); free( seq ); free( bseq );
	*out = res_g;
	*orderout = order;
}
