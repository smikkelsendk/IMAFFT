/* addsingle: --addfragments / --addlong / --addfull.
 *
 * Port of addsingle.c (main, addsinglethread, treebase, the gap-list
 * functions, smoothing1/2, dorealignment_tree) and of addonetip,
 * counteff_simple_double_nostatic, dontcalcimportance_firstone and
 * fastshrinklocalhom_one (mltaln9.c, tddis.c), single-threaded, for
 * multidist (-d) and for internally given distances.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "sort.h"
#include "addsingle.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "dpalign.h"
#include "parallel.h"
#include "halfmtx.h"
#include "tree.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void *xrealloc( void *p, size_t n )
{
	p = realloc( p, n ? n : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void addsingle_opts_default( addsingle_opts *o )
{
	memset( o, 0, sizeof *o );
	o->outgap = 1;
	o->sueff = 0.1;
}

static int intlen( const int *p ) { int n = 0; while( p[n] != -1 ) n++; return n; }
static void intcpy( int *d, const int *s ) { while( *s != -1 ) *d++ = *s++; *d = -1; }
static void intcat( int *d, const int *s ) { while( *d != -1 ) d++; intcpy( d, s ); }

static void gappick0( char *aseq, const char *seq )
{
	for( ; *seq; seq++ ) if( *seq != '-' ) *aseq++ = *seq;
	*aseq = 0;
}

static void eq2dash1( char *s )
{
	for( ; *s; s++ ) if( *s == '=' ) *s = '-';
}

/* ---- the guide tree of the existing sequences -------------------------- */

typedef struct {
	int n;                 /* leaves */
	int ***topol;          /* n-1 steps, full member lists */
	double **len;
	double *distfromtip;
} otree;

/* fixed_musclesupg_double_realloc_nobk_halfmtx: the side made of an earlier
 * step lists the members of its side with the smaller first member first */
static void otree_build( otree *t, int n, hdist **dist, double sueff )
{
	guide_step *steps;
	int k, s;
	t->n = n;
	t->topol = xcalloc( n, sizeof( int ** ) );
	t->len = xcalloc( n, sizeof( double * ) );
	t->distfromtip = xcalloc( n, sizeof( double ) );
	if( n < 2 ) return;
	steps = xcalloc( n, sizeof( guide_step ) );
	if( guide_tree_cluster( n, dist, sueff, 1, 1, steps ) ) { fprintf( stderr, GUIDE_TREE_CRASH ); exit( 1 ); }
	for( k=0; k<n-1; k++ )
	{
		t->topol[k] = xcalloc( 2, sizeof( int * ) );
		t->len[k] = xcalloc( 2, sizeof( double ) );
		t->distfromtip[k] = steps[k].distfromtip;
		for( s=0; s<2; s++ )
		{
			int *p = t->topol[k][s] = xcalloc( n+1, sizeof( int ) ), prev = steps[k].child[s];
			t->len[k][s] = steps[k].len[s];
			if( prev == -1 )
				*p++ = steps[k].member[s];
			else
			{
				int *pt1 = t->topol[prev][0], *pt2 = t->topol[prev][1], *q;
				if( *pt1 > *pt2 ) { q = pt1; pt1 = pt2; pt2 = q; }
				for( q=pt1; *q!=-1; ) *p++ = *q++;
				for( q=pt2; *q!=-1; ) *p++ = *q++;
			}
			*p = -1;
		}
	}
	free( steps );
}

static void otree_free( otree *t )
{
	int k;
	for( k=0; k<t->n-1; k++ )
	{
		free( t->topol[k][0] ); free( t->topol[k][1] ); free( t->topol[k] );
		free( t->len[k] );
	}
	free( t->topol ); free( t->len ); free( t->distfromtip );
}

/* addonetip(): the tree with the added sequence (number norg) attached.
 * topolc/lenc have njobc-1 steps; member lists are (re)allocated here.
 * iscorec (upper half, njobc) is modified.  Returns the neighbour. */
typedef struct bchain { struct bchain *next, *prev; int pos; } bchain;

static int addonetip( int njobc, int ***topolc, double **lenc, hdist **iscorec, const otree *t,
                      const int *alnleninnode, const int *nogaplen, double sueff )
{
	int i, j, mem0, mem1, posinnew, m, nstep, norg, nearest, repnorg, neighbor = -1;
	int reflen, nearestnode, nogaplentoadd, seqlengthcondition;
	int *leaf2node, additionaltopol[2], topoldum0[2] = { 0, -1 }, topoldum1[1] = { -1 };
	const int *topolo0, *topolo1;
	double minscore, eff0, eff1, addedlen = 0.0, tmpmin;
	double sueff1 = 1.0 - sueff, sueff05 = sueff * 0.5;
	bchain *ac, *acpt, *acori, *acnext, *acprev;

	norg = njobc-1;
	nstep = njobc-2;
	additionaltopol[0] = norg;
	additionaltopol[1] = -1;
	leaf2node = xcalloc( norg, sizeof( int ) );

	ac = xcalloc( norg, sizeof( bchain ) );
	acori = xcalloc( 1, sizeof( bchain ) );
	for( i=0; i<norg; i++ )
	{
		ac[i].next = ac+i+1;
		ac[i].prev = i ? ac+i-1 : acori;
		ac[i].pos = i;
	}
	ac[norg-1].next = NULL;
	acori->next = ac;
	acori->pos = -1;

	minscore = 9999.9;
	nearest = -1;
	for( i=0; i<norg; i++ )
	{
		tmpmin = iscorec[i][norg-i];
		if( minscore > tmpmin )
		{
			minscore = tmpmin;
			nearest = i;
		}
	}

	posinnew = 0;
	repnorg = -1;
	nogaplentoadd = nogaplen[norg];

	for( i=0; i<norg; i++ ) leaf2node[i] = -1;
	for( i=0; i<nstep; i++ )
	{
		mem0 = t->topol[i][0][0];
		mem1 = t->topol[i][1][0];
		nearestnode = leaf2node[nearest];
		reflen = ( nearestnode == -1 ) ? nogaplen[nearest] : alnleninnode[nearestnode];
		seqlengthcondition = ( nogaplentoadd <= reflen );

		if( repnorg == -1 && t->distfromtip[i] * 2 > minscore && seqlengthcondition )
		{
			if( nearestnode == -1 )
			{
				topolc[posinnew][0] = xrealloc( topolc[posinnew][0], 2 * sizeof( int ) );
				topolc[posinnew][0][0] = nearest;
				topolc[posinnew][0][1] = -1;
				addedlen = lenc[posinnew][0] = minscore / 2;
			}
			else
			{
				topolc[posinnew][0] = xrealloc( topolc[posinnew][0],
				        ( intlen( t->topol[nearestnode][0] ) + intlen( t->topol[nearestnode][1] ) + 1 ) * sizeof( int ) );
				intcpy( topolc[posinnew][0], t->topol[nearestnode][0] );
				intcat( topolc[posinnew][0], t->topol[nearestnode][1] );
				addedlen = lenc[posinnew][0] = t->distfromtip[i] - minscore / 2;
			}
			neighbor = topolc[posinnew][0][intlen( topolc[posinnew][0] ) - 1];   /* lastmem */

			topolc[posinnew][1] = xrealloc( topolc[posinnew][1], 2 * sizeof( int ) );
			topolc[posinnew][1][0] = norg;
			topolc[posinnew][1][1] = -1;
			lenc[posinnew][1] = minscore / 2;

			repnorg = nearest;
			posinnew++;
		}

		eff0 = iscorec[mem0][norg-mem0];
		eff1 = iscorec[mem1][norg-mem1];
		iscorec[mem0][norg-mem0] = ( eff0 < eff1 ? eff0 : eff1 ) * sueff1 + ( eff0 + eff1 ) * sueff05;
		iscorec[mem1][norg-mem1] = 9999.9;

		acprev = ac[mem1].prev;
		acnext = ac[mem1].next;
		acprev->next = acnext;
		if( acnext != NULL ) acnext->prev = acprev;

		if( nearest == mem1 || nearest == mem0 )
		{
			minscore = 9999.9;
			for( acpt=acori->next; acpt!=NULL; acpt=acpt->next )
			{
				j = acpt->pos;
				tmpmin = iscorec[j][norg-j];
				if( minscore > tmpmin )
				{
					minscore = tmpmin;
					nearest = j;
				}
			}
		}

		if( t->topol[i][0][0] == repnorg )
		{
			topolc[posinnew][0] = xrealloc( topolc[posinnew][0], ( intlen( t->topol[i][0] ) + 2 ) * sizeof( int ) );
			intcpy( topolc[posinnew][0], t->topol[i][0] );
			intcat( topolc[posinnew][0], additionaltopol );
			lenc[posinnew][0] = t->len[i][0] - addedlen;
			addedlen = 0.0;
		}
		else
		{
			topolc[posinnew][0] = xrealloc( topolc[posinnew][0], ( intlen( t->topol[i][0] ) + 1 ) * sizeof( int ) );
			intcpy( topolc[posinnew][0], t->topol[i][0] );
			lenc[posinnew][0] = t->len[i][0];
		}

		if( t->topol[i][1][0] == repnorg )
		{
			topolc[posinnew][1] = xrealloc( topolc[posinnew][1], ( intlen( t->topol[i][1] ) + 2 ) * sizeof( int ) );
			intcpy( topolc[posinnew][1], t->topol[i][1] );
			intcat( topolc[posinnew][1], additionaltopol );
			lenc[posinnew][1] = t->len[i][1] - addedlen;
			addedlen = 0.0;
			repnorg = topolc[posinnew][0][0];
		}
		else
		{
			topolc[posinnew][1] = xrealloc( topolc[posinnew][1], ( intlen( t->topol[i][1] ) + 1 ) * sizeof( int ) );
			intcpy( topolc[posinnew][1], t->topol[i][1] );
			lenc[posinnew][1] = t->len[i][1];
		}

		for( j=0; (m=t->topol[i][0][j])!=-1; j++ ) leaf2node[m] = i;
		for( j=0; (m=t->topol[i][1][j])!=-1; j++ ) leaf2node[m] = i;
		posinnew++;
	}

	if( nstep )
	{
		topolo0 = t->topol[nstep-1][0];
		topolo1 = t->topol[nstep-1][1];
	}
	else
	{
		topolo0 = topoldum0;
		topolo1 = topoldum1;
	}
	if( repnorg == -1 )
	{
		topolc[posinnew][0] = xrealloc( topolc[posinnew][0], ( intlen( topolo0 ) + intlen( topolo1 ) + 1 ) * sizeof( int ) );
		intcpy( topolc[posinnew][0], topolo0 );
		intcat( topolc[posinnew][0], topolo1 );
		if( nstep )
			lenc[posinnew][0] = minscore / 2 - t->distfromtip[nstep-1];
		else
			lenc[posinnew][0] = minscore / 2;
		topolc[posinnew][1] = xrealloc( topolc[posinnew][1], 2 * sizeof( int ) );
		intcpy( topolc[posinnew][1], additionaltopol );
		lenc[posinnew][1] = minscore / 2;
		neighbor = norg-1;
	}

	free( leaf2node );
	free( ac );
	free( acori );
	return neighbor;
}

/* counteff_simple_double_nostatic (negative branch lengths become 0; the
 * loop runs over nseq rows of len, as upstream) */
static void counteff_nostatic( int nseq, int ***topol, double **len, double *node )
{
	int i, j, s1, s2;
	double total, *rootnode = xcalloc( nseq, sizeof( double ) ), *eff = xcalloc( nseq, sizeof( double ) );
	for( i=0; i<nseq; i++ )
	{
		if( len[i][0] < 0.0 )
		{
			fprintf( stderr, "WARNING: negative branch length %f, step %d-0\n", len[i][0], i );
			len[i][0] = 0.0;
		}
		if( len[i][1] < 0.0 )
		{
			fprintf( stderr, "WARNING: negative branch length %f, step %d-1\n", len[i][1], i );
			len[i][1] = 0.0;
		}
	}
	for( i=0; i<nseq; i++ )
	{
		rootnode[i] = 0.0;
		eff[i] = 1.0;
	}
	for( i=0; i<nseq-1; i++ )
	{
		for( j=0; (s1=topol[i][0][j]) > -1; j++ )
		{
			rootnode[s1] += (double)len[i][0] * eff[s1];
			eff[s1] *= 0.5;
		}
		for( j=0; (s2=topol[i][1][j]) > -1; j++ )
		{
			rootnode[s2] += (double)len[i][1] * eff[s2];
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

/* ---- merging one added sequence (treebase) ------------------------------ */

typedef struct {
	const addsingle_opts *o;
	const scoring *sc;
	dp_workspace *ws;
	lh_impmtx imp;          /* Salignmm.c's impmtx, kept across calls */
	char alg;               /* 'A', or 'M' once a group is very long */
	char quiet;             /* no message at the switch (a trial run, see add_one) */
	int full;               /* constraint table is full (njobc x njobc), not "_one" */
	int nlenmax;            /* longest input row (calcimportance's buffer) */
} ctx;

/* fastconjuction_noname */
static int gather( const int *members, char **aseq, char **mseq, double *peff, const double *eff )
{
	int k, m;
	double total = 0.0;
	for( k=0; members[k] != -1; k++ )
	{
		mseq[k] = aseq[members[k]];
		peff[k] = eff[members[k]];
		total += peff[k];
	}
	for( m=0; m<k; m++ ) peff[m] /= total;
	return k;
}

static void treebase( ctx *c, int nseq, int *nlen, char **aseq, const char *mergeoralign, char **mseq1, char **mseq2,
                      int ***topol, const double *effarr, int alloclen, localhom **lhc )
{
	const addsingle_opts *o = c->o;
	const scoring *sc = c->sc;
	double (*dyn)[26] = (double (*)[26])sc->n_dis_consweight_multi;
	int i, l, m, m1, m2, len1, len2, len1nocommongap, len2nocommongap, clus1, clus2, ffttry;
	int *fftlog = xcalloc( nseq, sizeof( int ) );
	double *effarr1 = xcalloc( nseq, sizeof( double ) ), *effarr2 = xcalloc( nseq, sizeof( double ) );
	double *zeros = xcalloc( nseq, sizeof( double ) ), dumdb = 0.0;
	int *alreadyaligned = xcalloc( nseq, sizeof( int ) );
	int *gaplen = xcalloc( alloclen+10, sizeof( int ) ), *gapmap = xcalloc( alloclen+10, sizeof( int ) );
	localhom ***shrink = NULL;

	if( o->constraint )
	{
		shrink = xcalloc( nseq, sizeof( localhom ** ) );
		for( i=0; i<nseq; i++ ) shrink[i] = xcalloc( c->full ? nseq : 1, sizeof( localhom * ) );
		if( c->full )
			lh_full_calc_importance( nseq, effarr, aseq, lhc, c->nlenmax );
		else   /* dontcalcimportance_firstone */
			for( i=0; i<nseq-1; i++ )
			{
				localhom *p;
				for( p=lhc[i]; p; p=p->next ) p->importance = p->opt * 0.5;
			}
	}
	for( i=0; i<nseq-1; i++ ) alreadyaligned[i] = 1;
	alreadyaligned[nseq-1] = 0;
	for( l=0; l<nseq; l++ ) fftlog[l] = 1;

	for( l=0; l<nseq-1; l++ )
	{
		dp_profile_args pa;
		char gapchar;

		if( mergeoralign[l] == 'n' ) continue;

		m1 = topol[l][0][0];
		m2 = topol[l][1][0];
		len1 = (int)strlen( aseq[m1] );
		len2 = (int)strlen( aseq[m2] );
		if( alloclen < len1 + len2 )
		{
			fprintf( stderr, "Not enough memory (addsingle treebase).\n" );
			exit( 1 );
		}

		clus1 = gather( topol[l][0], aseq, mseq1, effarr1, effarr );
		clus2 = gather( topol[l][1], aseq, mseq2, effarr2, effarr );

		gapchar = ( mergeoralign[l] == '1' || mergeoralign[l] == '2' ) ? '=' : '-';

		len1nocommongap = len1;
		len2nocommongap = len2;
		if( mergeoralign[l] == '1' )
		{
			add_findcommongaps( clus2, mseq2, gapmap );
			add_commongappick( clus2, mseq2 );
			len2nocommongap = (int)strlen( mseq2[0] );
		}
		else if( mergeoralign[l] == '2' )
		{
			add_findcommongaps( clus1, mseq1, gapmap );
			add_commongappick( clus1, mseq1 );
			len1nocommongap = (int)strlen( mseq1[0] );
		}

		if( !o->nevermemsave && ( !o->constraint && c->alg != 'M' && ( len1 > 50000 || len2 > 50000 ) ) )
		{
			if( !c->quiet ) fprintf( stderr, "\nlen1=%d, len2=%d, Switching to the memsave mode.\n", len1, len2 );
			c->alg = 'M';
		}

		ffttry = ( fftlog[m1] && fftlog[m2] ) ? ( nlen[m1] > clus1 && nlen[m2] > clus2 ) : 0;

		dp_profile_args_default( &pa, sc, dyn );
		pa.headgp = pa.tailgp = o->outgap;
		pa.gapchar = gapchar;
		pa.firstmem = -1;
		pa.calledbyfulltreebase = -1;
		pa.legacygapcost = o->legacygapcost;

		if( o->constraint )
		{
			int lgth1 = (int)strlen( mseq1[0] ), lgth2 = (int)strlen( mseq2[0] );
			const int *ip1, *ip2;
			int k1, k2;
			if( c->alg == 'M' )
			{
				fprintf( stderr, "alg = M is not supported with constraint\n" );
				exit( 1 );
			}
			if( c->full )
				lh_full_shrink( topol[l][0], topol[l][1], lhc, shrink );
			else   /* fastshrinklocalhom_one */
			for( ip1=topol[l][0], k1=0; *ip1!=-1; ip1++, k1++ )
				for( ip2=topol[l][1], k2=0; *ip2!=-1; ip2++, k2++ )
				{
					if( *ip2 != nseq-1 )
					{
						fprintf( stderr, "ERROR! *intpt2 = %d\n", *ip2 );
						exit( 1 );
					}
					shrink[k1][k2] = ( lhc[*ip1][0].opt == -1 ) ? NULL : lhc[*ip1];
				}
			lh_imp_reserve( &c->imp, lgth1, lgth2 );
			lh_fill_imp( c->imp.m, clus1, clus2, lgth1, lgth2, mseq1, mseq2, effarr1, effarr2, zeros, zeros,
			             shrink, topol[l][0], topol[l][1], o->fastathreshold );
			pa.imp = c->imp.m;
			pa.impmatch = &dumdb;
			dp_align_profile( c->ws, sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, alloclen );
		}
		else if( o->force_fft || ( o->use_fft && ffttry ) )
		{
			dp_fft_args fa;
			memset( &fa, 0, sizeof fa );
			fa.dyn = dyn;
			fa.outgap = o->outgap;
			fa.fftscore = 1;
			fa.legacygapcost = o->legacygapcost;
			fa.gapchar = gapchar;
			if( c->alg == 'M' )
				dp_falign_long( c->ws, sc, &fa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, alloclen, fftlog+m1 );
			else
				dp_falign( c->ws, sc, &fa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, alloclen, fftlog+m1 );
		}
		else
		{
			fftlog[m1] = 0;
			if( c->alg == 'M' )
				dp_align_profile_memsave( sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, alloclen );
			else
				dp_align_profile( c->ws, sc, &pa, mseq1, mseq2, effarr1, effarr2, clus1, clus2, alloclen );
		}

		nlen[m1] = 0.5 * ( nlen[m1] + nlen[m2] );

		if( mergeoralign[l] == '1' )
		{
			add_adjustgapmap( (int)strlen( mseq2[0] ) - len2nocommongap + len2, gapmap, mseq2[0] );
			add_restorecommongaps( nseq, nseq-(clus1+clus2), aseq, topol[l][0], topol[l][1], gapmap, alloclen, '-' );
			add_findnewgaps( clus2, 0, mseq2, gaplen );
			add_insertnewgaps( c->ws, sc, nseq, alreadyaligned, aseq, topol[l][1], topol[l][0], gaplen, gapmap,
			                   alloclen, c->alg, '-', o->legacygapcost );
			for( i=0; (m=topol[l][0][i])>-1; i++ ) alreadyaligned[m] = 1;
		}
		if( mergeoralign[l] == '2' )
		{
			add_adjustgapmap( (int)strlen( mseq1[0] ) - len1nocommongap + len1, gapmap, mseq1[0] );
			add_restorecommongaps( nseq, nseq-(clus1+clus2), aseq, topol[l][0], topol[l][1], gapmap, alloclen, '-' );
			add_findnewgaps( clus1, 0, mseq1, gaplen );
			add_insertnewgaps( c->ws, sc, nseq, alreadyaligned, aseq, topol[l][0], topol[l][1], gaplen, gapmap,
			                   alloclen, c->alg, '-', o->legacygapcost );
			for( i=0; (m=topol[l][1][i])>-1; i++ ) alreadyaligned[m] = 1;
		}
	}

	free( gaplen ); free( gapmap );
	free( fftlog ); free( effarr1 ); free( effarr2 ); free( zeros );
	free( alreadyaligned );
	if( shrink )
	{
		for( i=0; i<nseq; i++ ) free( shrink[i] );
		free( shrink );
	}
}

/* ---- gap lists ------------------------------------------------------------ */

typedef struct { int nnewres, start, end; } blocktorealign;

/* makenewgaplist(): l[p] = number of new ('=') columns before column p */
static void makenewgaplist( int *l, const char *a )
{
	while( 1 )
	{
		while( *a == '=' ) { a++; (*l)++; }
		*++l = 0;
		if( *a == 0 ) break;
		a++;
	}
	*l = -1;
}

static void makegaplistcompact( int len, const int *p, int *c, const int *l )
{
	int i, pg, prep = -1;
	for( i=0; i<len+2; i++ )
	{
		if( ( pg = p[i]-prep-1 ) > 0 && l[i] > 0 )
			c[i] = ( pg < l[i] ) ? l[i] - pg : 0;
		else
			c[i] = l[i];
		prep = p[i];
	}
}

static void gaplist2alnx( int len, char *a, const char *s, const int *l, const int *p, int lenlimit )
{
	int gaplen, pos, pi, posl, prevp = -1, reslen = 0;
	const char *sp;
	while( len-- )
	{
		gaplen = *l++;
		pi = *p++;
		if( ( reslen += gaplen ) > lenlimit ) { fprintf( stderr, "gaplist2alnx: too long\n" ); exit( 1 ); }
		while( gaplen-- ) *a++ = '-';
		pos = prevp + 1;
		sp = s + pos;
		if( ( posl = pi - pos ) )
		{
			if( ( reslen += posl ) > lenlimit ) { fprintf( stderr, "gaplist2alnx: too long\n" ); exit( 1 ); }
			while( posl-- ) *a++ = *sp++;
		}
		if( reslen++ > lenlimit ) { fprintf( stderr, "gaplist2alnx: too long\n" ); exit( 1 ); }
		*a++ = *sp;
		prevp = pi;
	}
	gaplen = *l;
	pi = *p;
	if( ( reslen += gaplen ) > lenlimit ) { fprintf( stderr, "gaplist2alnx: too long\n" ); exit( 1 ); }
	while( gaplen-- ) *a++ = '-';
	pos = prevp + 1;
	sp = s + pos;
	if( ( posl = pi - pos ) )
	{
		if( ( reslen += posl ) > lenlimit ) { fprintf( stderr, "gaplist2alnx: too long\n" ); exit( 1 ); }
		while( posl-- ) *a++ = *sp++;
	}
	*a = 0;
}

static void insertgapsbyotherfragments_compact( int len, char *a, const char *s, const int *l, const int *p )
{
	int gaplen, i, pos, pi, prevp = -1;
	for( i=0; i<len; i++ )
	{
		gaplen = l[i];
		pi = p[i];
		pos = prevp + 1;
		while( gaplen-- ) { pos++; *a++ = *s++; }
		while( pos++ < pi ) *a++ = '=';
		*a++ = *s++;
		prevp = pi;
	}
	gaplen = l[i];
	pi = p[i];
	pos = prevp + 1;
	while( gaplen-- ) { pos++; *a++ = *s++; }
	while( pos++ < pi ) *a++ = '=';
	*a = 0;
}

static void adjustposmap( int len, int *posmap, const int *gaplist )
{
	int *newposmap = xcalloc( len+2, sizeof( int ) ), *mpt1 = newposmap, *mpt2 = posmap;
	int lenbk = len, zure = 0;
	while( len-- )
	{
		zure += *gaplist++;
		*mpt1++ = *mpt2++ + zure;
	}
	zure += *gaplist++;
	*mpt1 = *mpt2 + zure;
	mpt1 = newposmap;
	mpt2 = posmap;
	len = lenbk;
	while( len-- ) *mpt2++ = *mpt1++;
	*mpt2 = *mpt1;
	free( newposmap );
}

static void countnewres( int len, blocktorealign *realign, const int *posmap, const int *gaplist )
{
	int i, regstart = 0;
	for( i=0; i<len+1; i++ )
	{
		if( realign[i].nnewres || gaplist[i] )
		{
			realign[i].start = regstart;
			realign[i].end = posmap[i]-1;
		}
		if( gaplist[i] ) realign[i].nnewres++;
		regstart = posmap[i]+1;
	}
}

/* ---- --addlong smoothing --------------------------------------------------- */

static int searchlet( const char *p1, const char *p2 )
{
	const char *p;
	for( p=p1; p<=p2; p++ ) if( *p != '-' ) return (int)( p - p1 );
	return -1;
}

static void smoothing_fail( void )
{
	fprintf( stderr, "Smoothing failed.\n" );
	exit( 1 );
}

static void smoothing2( int njob, int nadd, int lenfull, char **seq, blocktorealign *realign )
{
	int i, j, norg = njob-nadd, postoshiftfrom, shiftonadd, postoshiftto;
	for( i=2; i<lenfull+1; i++ )
	{
		if( !( realign[i-2].nnewres && realign[i-1].nnewres == 0 && realign[i].nnewres ) ) continue;
		postoshiftto = realign[i-2].start;
		postoshiftfrom = realign[i-2].end + 1;
		if( postoshiftfrom != realign[i].start - 2 ) smoothing_fail();
		realign[i].nnewres += realign[i-2].nnewres;
		realign[i].start = realign[i-2].start+2;
		realign[i-2].nnewres = 0;
		realign[i-2].start = realign[i-2].end = 0;
		for( j=0; j<norg; j++ )
		{
			if( seq[j][postoshiftto] != '-' ) smoothing_fail();
			seq[j][postoshiftto] = seq[j][postoshiftfrom];
			seq[j][postoshiftfrom] = '-';
			if( seq[j][postoshiftto+1] != '-' ) smoothing_fail();
			seq[j][postoshiftto+1] = seq[j][postoshiftfrom+1];
			seq[j][postoshiftfrom+1] = '-';
		}
		for( j=norg; j<njob; j++ )
		{
			if( seq[j][postoshiftto] == '-' )
			{
				shiftonadd = searchlet( seq[j]+postoshiftto, seq[j]+postoshiftfrom );
				if( shiftonadd != -1 )
				{
					seq[j][postoshiftto] = seq[j][postoshiftto+shiftonadd];
					seq[j][postoshiftto+shiftonadd] = '-';
				}
			}
			if( seq[j][postoshiftto+1] == '-' )
			{
				shiftonadd = searchlet( seq[j]+postoshiftto+1, seq[j]+postoshiftfrom+1 );
				if( shiftonadd != -1 )
				{
					seq[j][postoshiftto+1] = seq[j][postoshiftto+1+shiftonadd];
					seq[j][postoshiftto+1+shiftonadd] = '-';
				}
			}
		}
	}
}

static void smoothing1( int njob, int nadd, int lenfull, char **seq, blocktorealign *realign )
{
	int i, j, norg = njob-nadd, postoshiftfrom, shiftonadd, postoshiftto;
	for( i=1; i<lenfull+1; i++ )
	{
		if( !( realign[i-1].nnewres && realign[i].nnewres ) ) continue;
		postoshiftto = realign[i-1].start;
		postoshiftfrom = realign[i-1].end + 1;
		if( postoshiftfrom != realign[i].start - 1 ) smoothing_fail();
		realign[i].nnewres += realign[i-1].nnewres;
		realign[i].start = realign[i-1].start+1;
		realign[i-1].nnewres = 0;
		realign[i-1].start = realign[i-1].end = 0;
		for( j=0; j<norg; j++ )
		{
			if( seq[j][postoshiftto] != '-' ) smoothing_fail();
			seq[j][postoshiftto] = seq[j][postoshiftfrom];
			seq[j][postoshiftfrom] = '-';
		}
		for( j=norg; j<njob; j++ )
		{
			if( seq[j][postoshiftto] == '-' )
			{
				shiftonadd = searchlet( seq[j]+postoshiftto, seq[j]+postoshiftfrom );
				if( shiftonadd != -1 )
				{
					seq[j][postoshiftto] = seq[j][postoshiftto+shiftonadd];
					seq[j][postoshiftto+shiftonadd] = '-';
				}
			}
		}
	}
}

/* ---- realignment of residues that several added sequences insert at the
 *      same place (dorealignment_tree) ------------------------------------- */

/* profilealignment2(): align group aln2 to group aln0 (outgap = 1) */
static void profilealignment2( dp_workspace *ws, const scoring *sc, int n0, int n2, char **aln0, char **aln2,
                               int alloclen, char alg, int legacygapcost )
{
	int i, alcount0 = 0, alcount2 = 0;
	double *effarr0, *effarr2;
	dp_profile_args pa;

	if( aln0[0][1] == 0 && aln2[0][1] == 0 ) return;
	add_commongappick( n0, aln0 );
	add_commongappick( n2, aln2 );

	effarr0 = xcalloc( n0, sizeof( double ) );
	effarr2 = xcalloc( n2, sizeof( double ) );
	for( i=0; i<n0; i++ ) if( strspn( aln0[i], "-" ) != strlen( aln0[i] ) ) alcount0++;
	for( i=0; i<n2; i++ ) if( strspn( aln2[i], "-" ) != strlen( aln2[i] ) ) alcount2++;
	for( i=0; i<n0; i++ ) if( strspn( aln0[i], "-" ) != strlen( aln0[i] ) ) effarr0[i] = 1.0 / (double)alcount0;
	for( i=0; i<n2; i++ ) if( strspn( aln2[i], "-" ) != strlen( aln2[i] ) ) effarr2[i] = 1.0 / (double)alcount2;

	dp_profile_args_default( &pa, sc, (double (*)[26])sc->n_dis_consweight_multi );
	pa.headgp = pa.tailgp = 1;
	pa.gapchar = '-';
	pa.firstmem = -1;
	pa.calledbyfulltreebase = -1;
	pa.legacygapcost = legacygapcost;
	if( alg == 'M' )
		dp_align_profile_memsave( sc, &pa, aln0, aln2, effarr0, effarr2, n0, n2, alloclen );
	else
		dp_align_profile( ws, sc, &pa, aln0, aln2, effarr0, effarr2, n0, n2, alloclen );
	free( effarr0 );
	free( effarr2 );
}

static int lencomp( const void *a, const void *b )
{
	int lena = (int)strlen( *(char * const *)a ), lenb = (int)strlen( *(char * const *)b );
	if( lena > lenb ) return -1;
	else if( lena < lenb ) return 1;
	else return 0;
}

static int dorealignment_tree( dp_workspace *ws, const scoring *sc, char alg, int legacygapcost, int njob, blocktorealign *block,
                               char **fullseq, int *fullseqlenpt, int norg, int ***topol, const int *follows )
{
	int i, j, k, newlen, *nmem, n0, n1, localloclen, nhit, hit1 = 0, hit2 = 0, nprof1, nprof2, pos, zure;
	int *pickhistory, *iinf0, *iinf1, *group, *nearest, *g2n, ngroup;
	char ***mem, **tmpaln0, **tmpaln1, **prof1, **prof2, *tmpseq, *tmpseq0, *cptr, **cptrptr;
	int ***topolpick;
	const int *intptr;
	int blen = block->end - block->start + 1;

	localloclen = 4 * blen;
	tmpaln0 = xcalloc( njob+1, sizeof( char * ) );
	tmpaln1 = xcalloc( njob+1, sizeof( char * ) );
	for( i=0; i<njob; i++ )
	{
		tmpaln0[i] = xcalloc( localloclen, 1 );
		tmpaln1[i] = xcalloc( localloclen, 1 );
	}
	tmpseq = xcalloc( *fullseqlenpt * 4 + (size_t)blen + 2, 1 );
	iinf0 = xcalloc( njob, sizeof( int ) );
	iinf1 = xcalloc( njob, sizeof( int ) );
	nearest = xcalloc( njob, sizeof( int ) );

	n0 = n1 = 0;
	for( i=0; i<njob; i++ )
	{
		char *one[1] = { tmpseq };
		strncpy( tmpseq, fullseq[i] + block->start, blen );
		tmpseq[blen] = 0;
		add_commongappick( 1, one );
		if( tmpseq[0] != 0 )
		{
			if( i < norg )
			{
				fprintf( stderr, "BUG!!!!\n" );
				exit( 1 );
			}
			strcpy( tmpaln0[n0], tmpseq );
			iinf0[n0] = i;
			nearest[n0] = follows[i-norg];
			n0++;
		}
		else
		{
			strcpy( tmpaln1[n0], "" );   /* sic: n0, as upstream (the rows are empty anyway) */
			iinf1[n1] = i;
			n1++;
		}
	}
	mem = xcalloc( n0, sizeof( char ** ) );
	for( i=0; i<n0; i++ ) mem[i] = xcalloc( n0+1, sizeof( char * ) );
	nmem = xcalloc( n0, sizeof( int ) );
	g2n = xcalloc( n0, sizeof( int ) );
	group = xcalloc( n0, sizeof( int ) );
	ngroup = 0;
	for( i=0; i<n0; i++ )
	{
		for( j=0; j<i; j++ ) if( nearest[j] == nearest[i] ) break;
		if( j == i ) group[i] = ngroup++;
		else group[i] = group[j];
		for( j=0; mem[group[i]][j]; j++ ) ;
		mem[group[i]][j] = tmpaln0[i];
		mem[group[i]][j+1] = NULL;
		nmem[group[i]]++;
		g2n[group[i]] = nearest[i];
	}
	for( i=0; i<ngroup; i++ ) glibc_qsort( mem[i], nmem[i], sizeof( char * ), lencomp );

	for( i=0; i<ngroup; i++ )
		for( j=1; j<nmem[i]; j++ )
			profilealignment2( ws, sc, 1, j, mem[i]+j, mem[i], localloclen, alg, legacygapcost );

	topolpick = xcalloc( ngroup+1, sizeof( int ** ) );
	for( i=0; i<ngroup; i++ )
	{
		topolpick[i] = xcalloc( 2, sizeof( int * ) );
		topolpick[i][0] = xcalloc( ngroup+1, sizeof( int ) );
		topolpick[i][1] = xcalloc( ngroup+1, sizeof( int ) );
		topolpick[i][0][0] = topolpick[i][1][0] = -1;
	}
	pickhistory = xcalloc( ngroup+1, sizeof( int ) );
	for( i=0; i<ngroup; i++ ) pickhistory[i] = -1;
	prof1 = xcalloc( n0+1, sizeof( char * ) );
	prof2 = xcalloc( n0+1, sizeof( char * ) );

	nhit = 0;
	for( i=0; i<norg-1; i++ )
	{
		int found = 0;
		for( intptr=topol[i][0]; *intptr>-1 && !found; intptr++ )
			for( k=0; k<ngroup; k++ ) if( *intptr == g2n[k] ) { hit1 = k; found = 1; break; }
		if( !found ) continue;
		found = 0;
		for( intptr=topol[i][1]; *intptr>-1 && !found; intptr++ )
			for( k=0; k<ngroup; k++ ) if( *intptr == g2n[k] ) { hit2 = k; found = 1; break; }
		if( !found ) continue;

		if( pickhistory[hit1] == -1 )
		{
			topolpick[nhit][0][0] = hit1;
			topolpick[nhit][0][1] = -1;
		}
		else
		{
			intcpy( topolpick[nhit][0], topolpick[pickhistory[hit1]][0] );
			intcat( topolpick[nhit][0], topolpick[pickhistory[hit1]][1] );
		}
		if( pickhistory[hit2] == -1 )
		{
			topolpick[nhit][1][0] = hit2;
			topolpick[nhit][1][1] = -1;
		}
		else
		{
			intcpy( topolpick[nhit][1], topolpick[pickhistory[hit2]][0] );
			intcat( topolpick[nhit][1], topolpick[pickhistory[hit2]][1] );
		}
		pickhistory[hit1] = nhit;
		pickhistory[hit2] = nhit;
		nhit++;
	}

	for( i=0; i<ngroup-1; i++ )
	{
		pos = 0;
		for( intptr=topolpick[i][0]; *intptr>-1; intptr++ )
			for( cptrptr=mem[*intptr]; (cptr=*cptrptr); cptrptr++ ) prof1[pos++] = cptr;
		nprof1 = pos;
		pos = 0;
		for( intptr=topolpick[i][1]; *intptr>-1; intptr++ )
			for( cptrptr=mem[*intptr]; (cptr=*cptrptr); cptrptr++ ) prof2[pos++] = cptr;
		nprof2 = pos;
		profilealignment2( ws, sc, nprof1, nprof2, prof1, prof2, localloclen, alg, legacygapcost );
	}
	newlen = (int)strlen( tmpaln0[0] );
	for( j=0; j<n1; j++ )
	{
		/* fillgap */
		int ol = (int)strlen( tmpaln1[j] );
		memset( tmpaln1[j] + ol, '-', newlen - ol );
		tmpaln1[j][newlen] = 0;
	}

	zure = blen - newlen;

	if( *fullseqlenpt < (int)strlen( fullseq[0] ) - blen + newlen + 1 )
	{
		*fullseqlenpt = (int)strlen( fullseq[0] ) * 2;
		for( i=0; i<njob; i++ ) fullseq[i] = xrealloc( fullseq[i], *fullseqlenpt );
		tmpseq = xrealloc( tmpseq, *fullseqlenpt * 4 );
	}

	tmpseq0 = tmpseq;
	{
		int posinold = block->end+1;
		for( i=0; i<n0; i++ )
		{
			strncpy( tmpseq0, tmpaln0[i], newlen );
			strcpy( tmpseq0+newlen, fullseq[iinf0[i]] + posinold );
			strcpy( fullseq[iinf0[i]]+block->start, tmpseq0 );
		}
		for( i=0; i<n1; i++ )
		{
			strncpy( tmpseq0, tmpaln1[i], newlen );
			strcpy( tmpseq0+newlen, fullseq[iinf1[i]] + posinold );
			strcpy( fullseq[iinf1[i]]+block->start, tmpseq0 );
		}
	}

	for( i=0; i<njob; i++ ) { free( tmpaln0[i] ); free( tmpaln1[i] ); }
	free( tmpaln0 ); free( tmpaln1 ); free( tmpseq );
	for( i=0; i<n0; i++ ) free( mem[i] );
	free( mem ); free( nmem ); free( iinf0 ); free( iinf1 ); free( group ); free( g2n );
	free( prof1 ); free( prof2 ); free( nearest );
	for( i=0; i<ngroup; i++ ) { free( topolpick[i][0] ); free( topolpick[i][1] ); free( topolpick[i] ); }
	free( topolpick ); free( pickhistory );
	return zure;
}

/* deletenewinsertions_whole_eq (one added sequence) */
static int deletenewinsertions_eq( int on, char **oseq, char *aseq, add_gappos **deletelist )
{
	int i, j, p, q, ndel, qstart, len = (int)strlen( oseq[0] );
	char *eqseq = xcalloc( len+1, 1 ), tmpc;

	for( i=0; i<len; i++ )
	{
		for( j=0; j<on; j++ )
		{
			tmpc = oseq[j][i];
			if( tmpc != '-' && tmpc != '=' ) break;
		}
		eqseq[i] = ( j == on ) ? '=' : 'o';
	}
	eqseq[len] = 0;

	ndel = 0;
	for( i=0, q=0; i<len; i++ )
	{
		tmpc = aseq[i];
		qstart = q;
		while( ( tmpc != '-' && tmpc != '=' ) && eqseq[i] == '=' )
		{
			i++;
			q++;
			tmpc = aseq[i];
		}
		if( qstart != q )
		{
			*deletelist = xrealloc( *deletelist, sizeof( add_gappos ) * ( ndel+2 ) );
			(*deletelist)[ndel].pos = qstart;
			(*deletelist)[ndel].len = q - qstart;
			ndel++;
		}
		if( tmpc != '-' && tmpc != '=' ) q++;
	}
	(*deletelist)[ndel].pos = -1;
	(*deletelist)[ndel].len = 0;

	for( i=0, p=0; i<len; i++ )
	{
		if( eqseq[i] != '=' )
		{
			if( p != i )
			{
				for( j=0; j<on; j++ ) oseq[j][p] = oseq[j][i];
				aseq[p] = aseq[i];
			}
			p++;
		}
	}
	for( j=0; j<on; j++ ) oseq[j][p] = 0;
	aseq[p] = 0;
	free( eqseq );
	return i - p;
}

/* ---- driver --------------------------------------------------------------- */

/* ---- the loop over the added sequences (addsinglethread) ---- */

typedef struct {
	ctx c;                  /* workspace, imp, alg */
	char **bseq, **mseq1, **mseq2, *mergeoralign;
	int *nlenc, *nogaplen;
	int ***topolc;
	double **lenc, *effc;
	localhom **lhc;
} add_thread;

typedef struct {
	const addsingle_opts *o;
	const scoring *sc;
	const otree *t;
	int norg, njobc, nadd, alloclen, nlenmax, progress;
	char **seq;
	const int *nlen, *alnleninnode, *nogaplen;
	hdist **iscore;
	double **nscore;
	localhom **lh;
	add_gappos **deletelist;
	int *istherenewgap, **newgaplist, *follows;
	int *ndel;              /* deletions per added sequence (--keeplength) */
	char *switched;         /* the sequence switched to memsave (parallel pass) */
	int parallel;           /* each sequence starts from alg 'A' */
	add_thread *th;
} add_loop;

static void add_thread_init( const add_loop *L, add_thread *a )
{
	int i, j, njobc = L->njobc, norg = L->norg;
	a->c.o = L->o;
	a->c.sc = L->sc;
	a->c.ws = dp_workspace_new();
	a->c.alg = 'A';
	a->c.full = ( L->nscore == NULL );
	a->c.nlenmax = L->nlenmax;
	a->bseq = xcalloc( njobc+1, sizeof( char * ) );
	for( i=0; i<njobc; i++ ) a->bseq[i] = xcalloc( L->alloclen, 1 );
	a->mseq1 = xcalloc( njobc+1, sizeof( char * ) );
	a->mseq2 = xcalloc( njobc+1, sizeof( char * ) );
	a->nlenc = xcalloc( njobc, sizeof( int ) );
	for( i=0; i<norg; i++ ) a->nlenc[i] = L->nlen[i];
	a->nogaplen = xcalloc( njobc, sizeof( int ) );
	for( i=0; i<norg; i++ ) a->nogaplen[i] = L->nogaplen[i];
	a->mergeoralign = xcalloc( njobc, 1 );
	if( L->o->constraint )
	{
		a->lhc = xcalloc( njobc, sizeof( localhom * ) );
		for( i=0; i<njobc; i++ ) a->lhc[i] = xcalloc( a->c.full ? njobc : 1, sizeof( localhom ) );
		/* struct copies: the heads are copied, the rest of each list is shared (as upstream) */
		if( a->c.full ) for( i=0; i<norg; i++ ) for( j=0; j<norg; j++ ) a->lhc[i][j] = L->lh[i][j];
	}
	a->topolc = xcalloc( njobc, sizeof( int ** ) );
	a->lenc = xcalloc( njobc, sizeof( double * ) );
	for( i=0; i<njobc; i++ )
	{
		a->topolc[i] = xcalloc( 2, sizeof( int * ) );
		a->lenc[i] = xcalloc( 2, sizeof( double ) );
	}
	a->effc = xcalloc( njobc, sizeof( double ) );
}

static void add_thread_free( const add_loop *L, add_thread *a )
{
	int i, njobc = L->njobc;
	dp_workspace_free( a->c.ws );
	lh_imp_free( &a->c.imp );
	if( a->lhc ) { for( i=0; i<njobc; i++ ) free( a->lhc[i] ); free( a->lhc ); }
	for( i=0; i<njobc; i++ )
	{
		free( a->topolc[i][0] ); free( a->topolc[i][1] ); free( a->topolc[i] );
		free( a->lenc[i] );
	}
	free( a->topolc ); free( a->lenc ); free( a->effc );
	for( i=0; i<njobc; i++ ) free( a->bseq[i] );
	free( a->bseq ); free( a->mseq1 ); free( a->mseq2 ); free( a->nlenc ); free( a->nogaplen );
	free( a->mergeoralign );
}

/* Added sequence iadd: attach it to the tree of the existing sequences
 * and align it along the tree.  It reads only shared input and writes
 * only its own entries (seq[norg+iadd], deletelist, newgaplist, ...), so
 * the sequences can run in any order and on any thread (see the caller
 * for the memsave switch, the one state carried between sequences). */
static void add_one( void *vctx, int tid, int iadd )
{
	add_loop *L = vctx;
	add_thread *a = L->th + tid;
	const addsingle_opts *o = L->o;
	int i, j, norg = L->norg, njobc = L->njobc, neighbor, rep;
	char *targetseq = L->seq[norg+iadd], **bseq = a->bseq;
	hdist **iscorec;

	if( L->progress && iadd < 500 ) fprintf( stderr, "\rnadd = %d, %d / %d", L->nadd, iadd, L->nadd );
	if( L->parallel ) a->c.alg = 'A';
	a->c.quiet = (char)L->parallel;

	for( i=0; i<norg; i++ ) strcpy( bseq[i], L->seq[i] );
	gappick0( bseq[norg], targetseq );
	a->nogaplen[norg] = o->allowlongadds ? 0 : (int)strlen( bseq[norg] );

	/* mtxcpy + the distances to the added sequence */
	iscorec = halfmtx_alloc( njobc );
	for( i=0; i<norg-1; i++ ) for( j=i+1; j<norg; j++ ) iscorec[i][j-i] = L->iscore[i][j-i];
	for( i=0; i<norg; i++ ) iscorec[i][norg-i] = L->nscore ? L->nscore[i][iadd] : L->iscore[i][norg+iadd-i];

	a->nlenc[norg] = L->nlen[norg+iadd];
	if( o->constraint && a->c.full )
		for( i=0; i<norg; i++ )
		{
			a->lhc[i][norg] = L->lh[i][norg+iadd];
			a->lhc[norg][i] = L->lh[norg+iadd][i];
		}
	else if( o->constraint )
		for( i=0; i<norg; i++ ) a->lhc[i][0] = L->lh[i][iadd];

	neighbor = addonetip( njobc, a->topolc, a->lenc, iscorec, L->t, L->alnleninnode, a->nogaplen, o->sueff );
	halfmtx_free( iscorec, njobc );

	if( !o->unweighted )
		counteff_nostatic( njobc, a->topolc, a->lenc, a->effc );
	else
		for( i=0; i<njobc; i++ ) a->effc[i] = 1.0;

	L->follows[iadd] = neighbor;

	for( i=0; i<njobc-1; i++ ) a->mergeoralign[i] = 'n';
	for( i=0; i<njobc-1; i++ )
	{
		int c0 = intlen( a->topolc[i][0] ), c1 = intlen( a->topolc[i][1] );
		if( c0 == 1 && a->topolc[i][0][0] == njobc-1 )
			a->mergeoralign[i] = a->mergeoralign[i] != 'n' ? 'w' : '1';
		else if( c1 == 1 && a->topolc[i][1][0] == njobc-1 )
			a->mergeoralign[i] = a->mergeoralign[i] != 'n' ? 'w' : '2';
	}
	for( i=0; i<njobc-1; i++ )
	{
		int inc0 = 1, inc1 = 1;
		for( j=0; a->topolc[i][0][j]>-1; j++ ) if( a->topolc[i][0][j] != njobc-1 ) inc0 = 0;
		for( j=0; a->topolc[i][1][j]>-1; j++ ) if( a->topolc[i][1][j] != njobc-1 ) inc1 = 0;
		if( inc0 && inc1 ) a->mergeoralign[i] = 'w';
		else if( inc0 ) a->mergeoralign[i] = '1';
		else if( inc1 ) a->mergeoralign[i] = '2';
	}

	treebase( &a->c, njobc, a->nlenc, bseq, a->mergeoralign, a->mseq1, a->mseq2, a->topolc, a->effc, L->alloclen, a->lhc );

	if( o->keeplength )
	{
		L->ndel[iadd] = deletenewinsertions_eq( norg, bseq, bseq[norg], L->deletelist+iadd );
		strcpy( targetseq, bseq[norg] );
		i = norg;   /* no new gap */
	}
	else
	{
		strcpy( targetseq, bseq[norg] );
		for( i=0; i<norg; i++ ) if( strchr( bseq[i], '=' ) ) break;
	}
	if( i == norg )
		L->istherenewgap[iadd] = 0;
	else
	{
		rep = i;
		L->istherenewgap[iadd] = 1;
		makenewgaplist( L->newgaplist[iadd], bseq[rep] );
	}
	eq2dash1( targetseq );
	if( L->parallel ) L->switched[iadd] = a->c.alg == 'M';
}

int addsingle_align( const addsingle_opts *o, const scoring *sc, int njob, char **seqin,
                     hdist **iscore, double **nscore, localhom **lh,
                     char ***alnout, int **orderout, add_gappos ***deletelistout )
{
	int nadd = o->nadd, norg = njob - nadd, njobc = norg + 1;
	int i, j, k, m, iadd, nlenmax = 0, alloclen, fullseqlen, lenfull, ndeleted = 0, tmpseqlen;
	int *nlen, *ordertable, *follows, *istherenewgap, **newgaplist, *newgaplist_compact, *posmap, **follower;
	int *alnleninnode, *nogaplen, *order, *effdum;
	char **seq, *originalgaps = NULL, *tmpseq, c_alg;
	hdist **iscoreo;
	add_gappos **deletelist = NULL;
	blocktorealign *realign;
	otree t;

	(void)effdum;
	if( njob < 2 )
	{
		fprintf( stderr, "At least 2 sequences should be input!\nOnly %d sequence found.\n", njob );
		return -1;
	}

	for( i=0; i<njob; i++ )
	{
		int l = (int)strlen( seqin[i] );
		if( l > nlenmax ) nlenmax = l;
	}
	fullseqlen = alloclen = nlenmax*4+1;
	seq = xcalloc( njob+1, sizeof( char * ) );
	nlen = xcalloc( njob, sizeof( int ) );
	for( i=0; i<njob; i++ )
	{
		seq[i] = xcalloc( alloclen, 1 );
		strcpy( seq[i], seqin[i] );
		nlen[i] = (int)strlen( seq[i] );
	}

	if( scoring_check_alphabet( sc, njob, seq ) ) return -1;
	for( i=0; i<norg; i++ )
		if( strlen( seq[i] ) != strlen( seq[0] ) )
		{
			fprintf( stderr, "#################################################################################\n" );
			fprintf( stderr, "# ERROR!                                                                        #\n" );
			fprintf( stderr, "# The original%4d sequences must be aligned                                    #\n", norg );
			fprintf( stderr, "#################################################################################\n" );
			return -1;
		}

	if( o->keeplength )
	{
		originalgaps = xcalloc( strlen( seq[0] )+1, 1 );
		add_recordoriginalgaps( originalgaps, norg, seq );
		deletelist = xcalloc( nadd+1, sizeof( add_gappos * ) );
		for( i=0; i<nadd; i++ )
		{
			deletelist[i] = xcalloc( 1, sizeof( add_gappos ) );
			deletelist[i][0].pos = -1;
		}
	}

	add_commongappick( norg, seq );
	lenfull = (int)strlen( seq[0] );

	newgaplist = xcalloc( nadd, sizeof( int * ) );
	for( i=0; i<nadd; i++ ) newgaplist[i] = xcalloc( (size_t)lenfull*2+4, sizeof( int ) );
	newgaplist_compact = xcalloc( (size_t)lenfull*2+4, sizeof( int ) );
	istherenewgap = xcalloc( nadd, sizeof( int ) );
	follower = xcalloc( norg, sizeof( int * ) );
	for( i=0; i<norg; i++ ) { follower[i] = xcalloc( 1, sizeof( int ) ); follower[i][0] = -1; }
	follows = xcalloc( nadd, sizeof( int ) );

	/* guide tree of the existing sequences (on a copy of the distances) */
	iscoreo = halfmtx_alloc( norg );
	for( i=0; i<norg-1; i++ ) for( j=i+1; j<norg; j++ ) iscoreo[i][j-i] = iscore[i][j-i];
	otree_build( &t, norg, iscoreo, o->sueff );
	halfmtx_free( iscoreo, norg );

	ordertable = xcalloc( norg+1, sizeof( int ) );
	if( norg > 1 )
	{
		int *p = ordertable;
		const int *q;
		for( q=t.topol[norg-2][0]; *q!=-1; ) *p++ = *q++;
		for( q=t.topol[norg-2][1]; *q!=-1; ) *p++ = *q++;
		*p = -1;
	}
	else
	{
		ordertable[0] = 0;
		ordertable[1] = -1;
	}

	/* ---- addsinglethread: each added sequence on its own ---- */
	alnleninnode = xcalloc( norg, sizeof( int ) );
	nogaplen = xcalloc( njobc, sizeof( int ) );
	tmpseq = xcalloc( alloclen, 1 );
	if( !o->allowlongadds )
		for( i=0; i<norg; i++ )
		{
			gappick0( tmpseq, seq[i] );
			nogaplen[i] = (int)strlen( tmpseq );
		}
	{
		char **b = xcalloc( norg+1, sizeof( char * ) ), **ms = xcalloc( norg+1, sizeof( char * ) );
		for( i=0; i<norg; i++ ) b[i] = xcalloc( alloclen, 1 );
		for( i=0; i<norg; i++ ) strcpy( b[i], seq[i] );
		if( norg == 1 )
			alnleninnode[0] = (int)strlen( b[0] );
		else
			for( i=norg-2; i>=0; i-- )
			{
				k = 0;
				for( j=0; (m=t.topol[i][0][j])!=-1; j++ ) ms[k++] = b[m];
				for( j=0; (m=t.topol[i][1][j])!=-1; j++ ) ms[k++] = b[m];
				add_commongappick( k, ms );
				alnleninnode[i] = (int)strlen( ms[0] );
			}
		for( i=0; i<norg; i++ ) free( b[i] );
		free( b ); free( ms );
	}
	free( tmpseq );

	{
		/* Upstream's one state carried between the added sequences: once a
		 * group is longer than 50000, the memsave aligner for the rest of
		 * the sequences, in order.  With threads, every sequence first runs
		 * from alg 'A' (in any order) and records whether it switched; the
		 * results before the first one that did are those of the serial
		 * loop, and from that one on the loop runs again serially, from the
		 * original sequences.  Most inputs never switch (a group would have
		 * to be 50000 columns long). */
		add_loop L;
		int nth = par_nthreads( o->nthreads ), first = nadd;
		char **orig = NULL;
		if( o->constraint ) nth = 1;
		if( nth > nadd ) nth = nadd > 0 ? nadd : 1;
		memset( &L, 0, sizeof L );
		L.o = o; L.sc = sc; L.t = &t;
		L.norg = norg; L.njobc = njobc; L.nadd = nadd; L.alloclen = alloclen; L.nlenmax = nlenmax;
		L.seq = seq; L.nlen = nlen; L.iscore = iscore; L.nscore = nscore; L.lh = lh;
		L.alnleninnode = alnleninnode; L.nogaplen = nogaplen;
		L.deletelist = deletelist; L.istherenewgap = istherenewgap; L.newgaplist = newgaplist; L.follows = follows;
		L.ndel = xcalloc( nadd > 0 ? nadd : 1, sizeof( int ) );
		L.progress = nth <= 1;
		L.th = xcalloc( nth, sizeof( add_thread ) );
		for( i=0; i<nth; i++ ) add_thread_init( &L, L.th + i );
		if( nth > 1 && !o->nevermemsave )
		{
			orig = xcalloc( nadd, sizeof( char * ) );
			for( iadd=0; iadd<nadd; iadd++ )
			{
				orig[iadd] = xcalloc( strlen( seq[norg+iadd] ) + 1, 1 );
				strcpy( orig[iadd], seq[norg+iadd] );
			}
			L.switched = xcalloc( nadd, 1 );
			L.parallel = 1;
		}
		par_for( nth, nadd, add_one, &L );
		if( L.parallel )
		{
			for( first=0; first<nadd && !L.switched[first]; first++ ) ;
			L.parallel = 0;
			L.th[0].c.alg = 'A';
			for( iadd=first; iadd<nadd; iadd++ )
			{
				strcpy( seq[norg+iadd], orig[iadd] );
				add_one( &L, 0, iadd );
			}
			for( iadd=0; iadd<nadd; iadd++ ) free( orig[iadd] );
			free( orig ); free( L.switched );
		}
		fprintf( stderr, "\n" );
		/* the serial loop's final state (nth 1, or after the rerun) */
		c_alg = L.th[0].c.alg;
		for( iadd=0; iadd<nadd; iadd++ ) ndeleted += L.ndel[iadd];
		for( i=0; i<nth; i++ ) add_thread_free( &L, L.th + i );
		free( L.th ); free( L.ndel );
	}
	free( alnleninnode ); free( nogaplen );

	/* ---- output order: the existing sequences in tree order, each followed
	 *      by the added sequences attached next to it ---- */
	for( iadd=0; iadd<nadd; iadd++ )
	{
		int f = follows[iadd];
		for( i=0; follower[f][i]!=-1; i++ ) ;
		follower[f] = xrealloc( follower[f], (i+2) * sizeof( int ) );
		follower[f][i] = iadd;
		follower[f][i+1] = -1;
	}
	order = xcalloc( njob, sizeof( int ) );
	k = 0;
	for( i=0; ordertable[i]!=-1; i++ )
	{
		order[k++] = ordertable[i];
		for( j=0; follower[ordertable[i]][j]!=-1; j++ ) order[k++] = follower[ordertable[i]][j] + norg;
	}

	/* ---- combine the new columns of all added sequences ---- */
	posmap = xcalloc( lenfull+2, sizeof( int ) );
	realign = xcalloc( lenfull+2, sizeof( blocktorealign ) );
	for( i=0; i<lenfull+1; i++ ) posmap[i] = i;
	tmpseqlen = alloclen * 100;
	tmpseq = xcalloc( tmpseqlen, 1 );

	for( iadd=0; iadd<nadd; iadd++ )
	{
		makegaplistcompact( lenfull, posmap, newgaplist_compact, newgaplist[iadd] );
		if( iadd == 0 || istherenewgap[iadd] )
		{
			int tmplen;
			gaplist2alnx( lenfull, tmpseq, seq[0], newgaplist_compact, posmap, tmpseqlen );
			if( ( tmplen = (int)strlen( tmpseq ) ) >= fullseqlen )
			{
				fullseqlen = tmplen * 2 + 1;
				for( i=0; i<njob; i++ ) seq[i] = xrealloc( seq[i], fullseqlen );
			}
			strcpy( seq[0], tmpseq );
			for( i=1; i<norg+iadd; i++ )
			{
				gaplist2alnx( lenfull, tmpseq, seq[i], newgaplist_compact, posmap, tmpseqlen );
				strcpy( seq[i], tmpseq );
			}
		}
		insertgapsbyotherfragments_compact( lenfull, tmpseq, seq[norg+iadd], newgaplist[iadd], posmap );
		eq2dash1( tmpseq );
		if( (int)strlen( tmpseq ) >= fullseqlen )
		{
			fullseqlen = (int)strlen( tmpseq ) * 2 + 1;
			for( i=0; i<njob; i++ ) seq[i] = xrealloc( seq[i], fullseqlen );
		}
		strcpy( seq[norg+iadd], tmpseq );
		adjustposmap( lenfull, posmap, newgaplist_compact );
		countnewres( lenfull, realign, posmap, newgaplist[iadd] );
	}
	free( tmpseq );

	if( o->smoothing )
	{
		smoothing1( njob, nadd, lenfull, seq, realign );
		smoothing2( njob, nadd, lenfull, seq, realign );
	}

	{
		dp_workspace *ws = dp_workspace_new();   /* A__align's buffers were freed */
		for( i=0; i<lenfull+1; i++ )
		{
			if( realign[i].nnewres > 1 )
			{
				int zure = dorealignment_tree( ws, sc, c_alg, o->legacygapcost, njob, realign+i, seq, &fullseqlen, norg, t.topol, follows );
				for( j=i+1; j<lenfull+1; j++ )
					if( realign[j].nnewres )
					{
						realign[j].start -= zure;
						realign[j].end -= zure;
					}
			}
		}
		dp_workspace_free( ws );
	}

	if( o->keeplength )
	{
		add_restoreoriginalgaps( njob, seq, originalgaps );
		if( ndeleted > 0 )
		{
			fprintf( stderr, "\nTo keep the alignment length, %d letters were DELETED.\n", ndeleted );
			fprintf( stderr, "To know the positions of deleted letters, rerun the same command with the --mapout option.\n" );
		}
	}

	otree_free( &t );
	free( originalgaps );
	for( i=0; i<nadd; i++ ) free( newgaplist[i] );
	free( newgaplist ); free( newgaplist_compact ); free( posmap ); free( realign ); free( istherenewgap );
	for( i=0; i<norg; i++ ) free( follower[i] );
	free( follower ); free( follows ); free( ordertable ); free( nlen );

	if( deletelistout ) *deletelistout = deletelist;
	else if( deletelist )
	{
		for( i=0; i<nadd; i++ ) free( deletelist[i] );
		free( deletelist );
	}
	*alnout = seq;
	*orderout = order;
	return 0;
}
