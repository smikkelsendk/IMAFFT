/* self_tree: guide_tree_cluster_mt (array form, parallel phases) against
 * the linked-list clustering it replaced (copied below from the previous
 * tree.c), on random distance matrices with many ties, for 1 and 4
 * threads.  The steps (members, children, branch lengths) must match. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "tree.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "out of memory\n" ); exit( 1 ); }
	return p;
}

typedef struct ref_bchain {
	struct ref_bchain *next, *prev;
	int pos;
} ref_bchain;

/* nearest active cluster to pos.  freed (or NULL) marks the rows upstream has
   freed (efffree): reading one is a NULL dereference there, reported as -1. */
static int ref_setnearest( ref_bchain *acpt, hdist **eff, const char *freed, double *mindisfrompt, int *nearestpt, int pos )
{
	int j, nearest = -1;
	double tmp, mindisfrom = 999.9;
	ref_bchain *a;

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

static int ref_cluster( int nseq, hdist **eff, double sueff, int efffree, int treestr, guide_step *steps )
{
	int rc = 0, i, k, im = -1, jm = -1, prevnode;
	int miniim, maxiim, minijm, maxijm;
	double sueff1 = 1 - sueff, sueff05 = sueff * 0.5;
	double *tmptmplen = xcalloc( nseq, sizeof( double ) );
	double *mindisfrom = xcalloc( nseq, sizeof( double ) );
	int *hist = xcalloc( nseq, sizeof( int ) );
	int *nearest = xcalloc( nseq, sizeof( int ) );
	ref_bchain *ac = xcalloc( nseq, sizeof( ref_bchain ) );
	char *freed = efffree ? xcalloc( nseq, 1 ) : NULL;
	char *gone = xcalloc( nseq, 1 );   /* merged away (tree[jm] = NULL upstream) */
	ref_bchain *a;

	for( i=0; i<nseq; i++ )
	{
		ac[i].next = ac+i+1;
		ac[i].prev = ac+i-1;
		ac[i].pos = i;
	}
	ac[nseq-1].next = NULL;

	for( i=0; i<nseq; i++ ) ref_setnearest( ac, eff, NULL, mindisfrom+i, nearest+i, i );
	for( i=0; i<nseq; i++ ) hist[i] = -1;

	fprintf( stderr, "\n" );
	for( k=0; k<nseq-1; k++ )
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
		/* No distance below upstream's 999.9 sentinel: at the first merge im is
		   still -1 and upstream reads nearest[-1]; later im is the previous
		   merge's (stale) cluster.  Out-of-range reads are crashes upstream. */
		if( !found && im == -1 ) { rc = -1; break; }
		jm = nearest[im];
		if( jm == -1 ) { rc = -1; break; }
		if( jm < im )
		{
			i = jm; jm = im; im = i;
		}
		if( treestr && ( gone[im] || gone[jm] ) ) { rc = -1; break; }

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
			if( freed && ( freed[miniim] || freed[minijm] ) ) { rc = -1; goto out; }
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

		/* remove jm from the active list (ac[0].prev points before the array) */
		if( ac[jm].prev == ac-1 ) { rc = -1; break; }
		ac[jm].prev->next = ac[jm].next;
		if( ac[jm].next != NULL ) ac[jm].next->prev = ac[jm].prev;
		if( freed ) freed[jm] = 1;   /* free( eff[jm] ); eff[jm] = NULL; */
		gone[jm] = 1;

		for( a=ac; a!=NULL; a=a->next )
		{
			i = a->pos;
			if( nearest[i] == im )
			{
				if( i < im ) { miniim = i; maxiim = im; }
				else         { miniim = im; maxiim = i; }
				if( freed && freed[miniim] ) { rc = -1; goto out; }
				if( eff[miniim][maxiim-miniim] > mindisfrom[i] )
					if( ref_setnearest( ac, eff, freed, mindisfrom+i, nearest+i, i ) ) { rc = -1; goto out; }
			}
		}
	}

out:
	free( tmptmplen );
	free( mindisfrom );
	free( hist );
	free( nearest );
	free( ac );
	free( freed );
	free( gone );
	return rc;
}

/* ---- constrained UPGMA (--merge) --------------------------------------- */


static unsigned long long rng = 0x9E3779B97F4A7C15ULL;
static unsigned rnd( unsigned n )
{
	rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
	return (unsigned)( rng % n );
}

static hdist **randmtx( int n, int kind )
{
	hdist **m = halfmtx_alloc( n );
	int i, j;
	for( i=0; i<n; i++ )
		for( j=i; j<n; j++ )
		{
			if( kind == 0 ) m[i][j-i] = (hdist)rnd( 6 );                       /* many ties */
			else if( kind == 1 ) m[i][j-i] = (hdist)( rnd( 100000 ) / 1000.0 );
			else m[i][j-i] = rnd( 50 ) ? (hdist)rnd( 4 ) : (hdist)1000.0;     /* some above 999.9 */
		}
	return m;
}

static hdist **copymtx( hdist **m, int n )
{
	hdist **c = halfmtx_alloc( n );
	int i;
	for( i=0; i<n; i++ ) memcpy( c[i], m[i], (size_t)( n - i ) * sizeof( hdist ) );
	return c;
}

int main( void )
{
	static const int sizes[] = { 2, 3, 5, 17, 100, 700, 2047, 2048, 2600, 4100 };
	int si, kind, ef, ts, th, bad = 0, cases = 0;
	for( si=0; si<(int)( sizeof sizes / sizeof *sizes ); si++ )
		for( kind=0; kind<3; kind++ )
			for( ef=0; ef<2; ef++ )
				for( ts=0; ts<2; ts++ )
				{
					int n = sizes[si];
					double sueff = rnd( 2 ) ? 0.1 : 0.5;
					hdist **m = randmtx( n, kind ), **m0 = copymtx( m, n );
					guide_step *ref = xcalloc( n, sizeof( guide_step ) );
					int rcr = ref_cluster( n, m0, sueff, ef, ts, ref );
					for( th=1; th<=4; th+=3 )
					{
						hdist **m1 = copymtx( m, n );
						guide_step *got = xcalloc( n, sizeof( guide_step ) );
						int rcg = guide_tree_cluster_mt( n, m1, sueff, ef, ts, got, th ), k;
						cases++;
						if( rcg != rcr ) { if( bad++ < 5 ) printf( "n %d kind %d ef %d ts %d th %d: rc %d != %d\n", n, kind, ef, ts, th, rcg, rcr ); }
						else if( rcr == 0 )
							for( k=0; k<n-1; k++ )
								if( memcmp( got + k, ref + k, sizeof( guide_step ) ) )
								{
									if( bad++ < 5 ) printf( "n %d kind %d ef %d ts %d th %d: step %d differs\n", n, kind, ef, ts, th, k );
									break;
								}
						halfmtx_free( m1, n );
						free( got );
					}
					halfmtx_free( m, n );
					halfmtx_free( m0, n );
					free( ref );
				}
	printf( "self_tree: %d cases, %d mismatches\n", cases, bad );
	return bad != 0;
}
