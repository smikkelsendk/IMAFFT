/* localhom: pairwise alignment constraints.
 *
 * Ports of putlocalhom2 (io.c), readlocalhomtable2_half and the hat3 text
 * format (io.c / tbfast.c), calcimportance_half, fillimp, movereg and
 * movereg_swap (mltaln9.c), fastshrinklocalhom_half and
 * msshrinklocalhom_fast_half (tddis.c).  Summation orders follow upstream.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "localhom.h"

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void lh_init( localhom *e )
{
	e->start1 = e->end1 = e->start2 = e->end2 = -1;
	e->overlapaa = -1;
	e->opt = -1.0;
	e->importance = -1.0;
	e->rimportance = 0.0;
	e->next = NULL;
	e->nokori = 0;
	e->extended = -1;
	e->last = e;
	e->korh = 'h';
}

localhom **lh_rect_new( int n, int m )
{
	localhom **t = xcalloc( n, sizeof( localhom * ) );
	int i, j;
	for( i=0; i<n; i++ )
	{
		t[i] = xcalloc( m, sizeof( localhom ) );
		for( j=0; j<m; j++ ) lh_init( t[i]+j );
	}
	return t;
}

void lh_rect_free( localhom **t, int n, int m )
{
	int i, j;
	if( !t ) return;
	for( i=0; i<n; i++ )
	{
		for( j=0; j<m; j++ )
		{
			localhom *p = t[i][j].next, *q;
			for( ; p; p=q ) { q = p->next; free( p ); }
		}
		free( t[i] );
	}
	free( t );
}

localhom **lh_rect_hat3_roundtrip( localhom **t, int norg, int nadd )
{
	localhom **r = lh_rect_new( norg, nadd );
	int i, j;
	char buf[512];

	for( i=0; i<norg; i++ ) for( j=0; j<nadd; j++ )
	{
		localhom *p, *last = NULL;
		int n = 0;
		for( p=t[i]+j; p; p=p->next )
		{
			int ii, jj, overlapaa, start1, end1, start2, end2;
			double opt;
			char infor[100];
			localhom *q;
			if( p->opt == -1.0 ) continue;
			/* pairlocalalign: "%d %d %d %7.5f %d %d %d %d h" (j absolute) */
			snprintf( buf, sizeof buf, "%d %d %d %7.5f %d %d %d %d h\n", i, j+norg, p->overlapaa, p->opt,
			          p->start1, p->end1, p->start2, p->end2 );
			/* addsingle: readlocalhomtable_one */
			sscanf( buf, "%d %d %d %lf %d %d %d %d %s", &ii, &jj, &overlapaa, &opt, &start1, &end1, &start2, &end2, infor );
			jj -= norg;
			if( n++ > 0 )
			{
				q = last->next = xcalloc( 1, sizeof( localhom ) );
				q->next = NULL;
			}
			else
				q = r[ii]+jj;
			q->start1 = start1;
			q->start2 = start2;
			q->end1 = end1;
			q->end2 = end2;
			q->opt = ( opt + 0.00 ) / 5.8 * 600;
			q->overlapaa = overlapaa;
			q->korh = *infor;
			last = q;
		}
	}
	return r;
}

localhom **lh_table_new( int n )
{
	localhom **t = xcalloc( n, sizeof( localhom * ) );
	int i, j;
	for( i=0; i<n; i++ )
	{
		t[i] = xcalloc( n-i, sizeof( localhom ) );
		for( j=0; j<n-i; j++ ) lh_init( t[i]+j );
	}
	return t;
}

void lh_table_free( localhom **t, int n )
{
	int i, j;
	if( !t ) return;
	for( i=0; i<n; i++ )
	{
		for( j=0; j<n-i; j++ )
		{
			localhom *p = t[i][j].next, *q;
			for( ; p; p=q ) { q = p->next; free( p ); }
		}
		free( t[i] );
	}
	free( t );
}

/* putlocalhom2 with divpairscore == 0 (all blocks of a pair share the
 * pair's mean score) */
void lh_put( const scoring *sc, const char *al1, const char *al2, localhom *localhompt, int off1, int off2, char korh )
{
	int pos1 = off1, pos2 = off2, start1 = 0, start2 = 0, end1, end2;
	const char *pt1 = al1, *pt2 = al2;
	int iscore = 0, isumscore = 0, sumoverlap = 0, nlocalhom = 0, st = 0;
	localhom *tmppt = localhompt;

	while( *pt1 != 0 )
	{
		if( st == 1 && ( *pt1 == '-' || *pt2 == '-' ) )
		{
			end1 = pos1 - 1;
			end2 = pos2 - 1;
			if( nlocalhom++ > 0 )
			{
				tmppt->next = xcalloc( 1, sizeof( localhom ) );
				tmppt = tmppt->next;
				tmppt->next = NULL;
			}
			tmppt->start1 = start1;
			tmppt->start2 = start2;
			tmppt->end1 = end1;
			tmppt->end2 = end2;
			tmppt->korh = korh;
			tmppt->nokori += 1;
			localhompt->last = tmppt;
			isumscore += iscore;
			sumoverlap += end2-start2+1;
			iscore = 0;
			st = 0;
		}
		else if( *pt1 != '-' && *pt2 != '-' )
		{
			if( st == 0 )
			{
				start1 = pos1; start2 = pos2;
				st = 1;
			}
			iscore += sc->n_dis[sc->amino_n[(unsigned char)*pt1]][sc->amino_n[(unsigned char)*pt2]];
		}
		if( *pt1++ != '-' ) pos1++;
		if( *pt2++ != '-' ) pos2++;
	}
	if( *(pt1-1) != '-' && *(pt2-1) != '-' )
	{
		if( nlocalhom++ > 0 )
		{
			tmppt->next = xcalloc( 1, sizeof( localhom ) );
			tmppt = tmppt->next;
			tmppt->next = NULL;
		}
		end1 = pos1 - 1;
		end2 = pos2 - 1;
		tmppt->start1 = start1;
		tmppt->start2 = start2;
		tmppt->end1 = end1;
		tmppt->end2 = end2;
		tmppt->korh = korh;
		tmppt->nokori += 1;
		localhompt->last = tmppt;
		isumscore += iscore;
		sumoverlap += end2-start2+1;
	}

	for( tmppt=localhompt; tmppt; tmppt=tmppt->next )
	{
		tmppt->overlapaa = sumoverlap;
		if( tmppt->overlapaa > 0 )
			tmppt->opt = (double)isumscore * 5.8 / ( 600 * sumoverlap );
		else
			tmppt->opt = -1.0;
	}
}

void lh_table_scale( localhom **t, int n, double num, double den )
{
	int i, j;
	localhom *p;
	for( i=0; i<n; i++ ) for( j=0; j<n-i; j++ )
		for( p=t[i]+j; p; p=p->next )
		{
			if( p->opt == -1.0 ) continue;
			p->opt = ( p->opt ) / den * num;
		}
}

localhom **lh_table_hat3_roundtrip( localhom **t, int n )
{
	localhom **r = lh_table_new( n );
	int i, j;
	char buf[512];

	for( i=0; i<n-1; i++ ) for( j=i; j<n; j++ )
	{
		localhom *p;
		for( p=t[i]+(j-i); p; p=p->next )
		{
			int ii, jj, overlapaa, start1, end1, start2, end2;
			double opt;
			char infor[100];
			localhom *q;
			if( p->opt == -1.0 ) continue;
			/* tbfast: fprintf( prep, "%d %d %d %7.5f %d %d %d %d %c\n", ... ) */
			snprintf( buf, sizeof buf, "%d %d %d %7.5f %d %d %d %d %c\n", i, j, p->overlapaa, p->opt/600*5.8,
			          p->start1, p->end1, p->start2, p->end2, p->korh );
			/* dvtditr: readlocalhomtable2_half */
			sscanf( buf, "%d %d %d %lf %d %d %d %d %s", &ii, &jj, &overlapaa, &opt, &start1, &end1, &start2, &end2, infor );
			if( jj <= ii || ii >= n )
			{
				fprintf( stderr, "Check hat3.  The first sequence must be younger than the second one.\n" );
				exit( 1 );
			}
			if( r[ii][jj-ii].nokori++ > 0 )
			{
				q = r[ii][jj-ii].last;
				q->next = xcalloc( 1, sizeof( localhom ) );
				q = q->next;
				q->extended = -1;
				q->next = NULL;
				r[ii][jj-ii].last = q;
			}
			else
				q = r[ii]+jj-ii;
			q->start1 = start1;
			q->start2 = start2;
			q->end1 = end1;
			q->end2 = end2;
			q->opt = ( opt + 0.00 ) / 5.8 * 600;
			q->overlapaa = overlapaa;
			q->korh = *infor;
		}
	}
	return r;
}

static int seqlen( const char *s )
{
	int v = 0;
	while( *s ) if( *s++ != '-' ) v++;
	return v;
}

void lh_calc_importance( int nseq, const double *eff, char **seq, localhom **localhom_t, int alloclen )
{
	int i, j, pos, len;
	double *importance = xcalloc( alloclen, sizeof( double ) );
	double *ieff = xcalloc( nseq, sizeof( double ) ), totaleff = 0.0, tmpdouble;
	localhom *tmpptr;

	for( i=0; i<nseq; i++ )
	{
		if( seqlen( seq[i] ) == 0 ) ieff[i] = 0.0;
		else ieff[i] = eff[i];
		totaleff += ieff[i];
	}
	for( i=0; i<nseq; i++ ) ieff[i] /= totaleff;

	for( i=0; i<nseq; i++ )
	{
		for( pos=0; pos<alloclen; pos++ ) importance[pos] = 0.0;
		for( j=0; j<nseq; j++ )
		{
			if( i == j ) continue;
			else if( i < j )
			{
				for( tmpptr = localhom_t[i]+j-i; tmpptr; tmpptr=tmpptr->next )
				{
					if( tmpptr->opt == -1 ) continue;
					for( pos=tmpptr->start1; pos<=tmpptr->end1; pos++ ) importance[pos] += ieff[j];
				}
			}
			else
			{
				for( tmpptr = localhom_t[j]+i-j; tmpptr; tmpptr=tmpptr->next )
				{
					if( tmpptr->opt == -1 ) continue;
					for( pos=tmpptr->start2; pos<=tmpptr->end2; pos++ ) importance[pos] += ieff[j];
				}
			}
		}
		for( j=0; j<nseq; j++ )
		{
			if( i == j ) continue;
			else if( i < j )
			{
				if( localhom_t[i][j-i].opt == -1.0 ) continue;
				for( tmpptr = localhom_t[i]+j-i; tmpptr; tmpptr=tmpptr->next )
				{
					if( tmpptr->opt == -1.0 ) continue;
					tmpdouble = 0.0;
					len = 0;
					for( pos=tmpptr->start1; pos<=tmpptr->end1; pos++ )
					{
						tmpdouble += importance[pos];
						len++;
					}
					tmpdouble /= (double)len;
					tmpptr->importance = tmpdouble * tmpptr->opt;
				}
			}
			else
			{
				if( localhom_t[j][i-j].opt == -1.0 ) continue;
				for( tmpptr = localhom_t[j]+i-j; tmpptr; tmpptr=tmpptr->next )
				{
					if( tmpptr->opt == -1.0 ) continue;
					tmpdouble = 0.0;
					len = 0;
					for( pos=tmpptr->start2; pos<=tmpptr->end2; pos++ )
					{
						tmpdouble += importance[pos];
						len++;
					}
					tmpdouble /= (double)len;
					tmpptr->rimportance = tmpdouble * tmpptr->opt;
				}
			}
		}
	}

	for( i=0; i<nseq-1; i++ ) for( j=i+1; j<nseq; j++ )
	{
		for( tmpptr=localhom_t[i]+j-i; tmpptr; tmpptr=tmpptr->next )
		{
			double imp;
			if( tmpptr->opt == -1.0 ) continue;
			imp = 0.5 * ( tmpptr->importance + tmpptr->rimportance );
			tmpptr->importance = tmpptr->rimportance = imp;
		}
	}
	free( importance );
	free( ieff );
}

void lh_shrink( const int *mem1, const int *mem2, localhom **t, localhom ***shrink )
{
	int k1, k2, m1, m2;
	for( k1=0; ( m1 = mem1[k1] ) != -1; k1++ )
		for( k2=0; ( m2 = mem2[k2] ) != -1; k2++ )
		{
			if( m1 < m2 )
				shrink[k1][k2] = ( t[m1][m2-m1].opt == -1 ) ? NULL : t[m1]+m2-m1;
			else
				shrink[k1][k2] = ( t[m2][m1-m2].opt == -1 ) ? NULL : t[m2]+m1-m2;
		}
}

/* aligned positions of block p in seq1/seq2; swap: the block is stored
 * with its sequences the other way round */
static void movereg( const char *seq1, const char *seq2, const localhom *p, int swap,
                     int *start1pt, int *start2pt, int *end1pt, int *end2pt )
{
	const char *pt;
	int tmpint;
	int s1 = swap ? p->start2 : p->start1, e1 = swap ? p->end2 : p->end1;
	int s2 = swap ? p->start1 : p->start2, e2 = swap ? p->end1 : p->end2;

	pt = seq1;
	tmpint = -1;
	while( *pt != 0 )
	{
		if( *pt++ != '-' ) tmpint++;
		if( tmpint == s1 ) break;
	}
	*start1pt = (int)( pt - seq1 ) - 1;
	if( s1 == e1 ) *end1pt = *start1pt;
	else
	{
		while( *pt != 0 )
		{
			if( *pt++ != '-' ) tmpint++;
			if( tmpint == e1 ) break;
		}
		*end1pt = (int)( pt - seq1 ) - 1;
	}

	pt = seq2;
	tmpint = -1;
	while( *pt != 0 )
	{
		if( *pt++ != '-' ) tmpint++;
		if( tmpint == s2 ) break;
	}
	*start2pt = (int)( pt - seq2 ) - 1;
	if( s2 == e2 ) *end2pt = *start2pt;
	else
	{
		while( *pt != 0 )
		{
			if( *pt++ != '-' ) tmpint++;
			if( tmpint == e2 ) break;
		}
		*end2pt = (int)( pt - seq2 ) - 1;
	}
}

/* Column of every residue of each row of seq (resmap[i][r], r < nres[i]),
 * and the row lengths: movereg's scans, done once per row. */
typedef struct { int **col, *nres, *len; } resmap;

static void resmap_build( resmap *rm, char **seq, int n )
{
	int i, c, r;
	rm->col = xcalloc( n, sizeof( int * ) );
	rm->nres = xcalloc( n, sizeof( int ) );
	rm->len = xcalloc( n, sizeof( int ) );
	for( i=0; i<n; i++ )
	{
		int len = (int)strlen( seq[i] );
		rm->col[i] = xcalloc( len + 1, sizeof( int ) );
		for( c=0, r=0; c<len; c++ ) if( seq[i][c] != '-' ) rm->col[i][r++] = c;
		rm->nres[i] = r;
		rm->len[i] = len;
	}
}

static void resmap_free( resmap *rm, int n )
{
	int i;
	for( i=0; i<n; i++ ) free( rm->col[i] );
	free( rm->col ); free( rm->nres ); free( rm->len );
}

/* movereg's start/end column of the block [s, e] of row i: for
 * 0 <= s <= e < nres its scan stops at the s-th and e-th residue; other
 * coordinates take movereg's own scan */
static int movereg_fast( const resmap *rm, int i, int s, int e, int *startpt, int *endpt )
{
	if( s < 0 || e < s || e >= rm->nres[i] ) return 0;
	*startpt = rm->col[i][s];
	*endpt = rm->col[i][e];
	return 1;
}

/* The bonus of every segment of shrink[i][j] added to imp, upstream's
 * fillimp walk.  A segment whose ends are residues of both rows pairs
 * residue s1+n of row i with residue s2+n of row j, n = 0, 1, ... until
 * either end, the cells upstream's column walk visits, in the same order;
 * other segments take that walk.  If lo/hi are given, each row's range of
 * written columns is widened to cover the cells written. */
static void fill_imp( double **imp, int *lo, int *hi, int clus1, int clus2, char **seq1, char **seq2,
                      const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                      localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold )
{
	int i, j, k1, k2, start1, start2, end1, end2, swap;
	double effij, effij_kozo, effijx = 1.0 * fastathreshold;
	const char *pt1, *pt2;
	const localhom *tmpptr;
	resmap rm1, rm2;

#define IMP_ADD( a, b, v ) do { imp[a][b] += ( v ); \
	if( lo ) { if( (b) < lo[a] ) lo[a] = (b); if( (b) > hi[a] ) hi[a] = (b); } } while( 0 )
	resmap_build( &rm1, seq1, clus1 );
	resmap_build( &rm2, seq2, clus2 );
	for( i=0; i<clus1; i++ )
	{
		swap = 0;
		for( j=0; j<clus2; j++ )
		{
			if( orinum1 && orinum2 ) swap = orinum1[i] > orinum2[j];
			effij = eff1[i] * eff2[j] * effijx;
			effij_kozo = eff1_kozo[i] * eff2_kozo[j] * effijx;
			for( tmpptr = shrink[i][j]; tmpptr; tmpptr = tmpptr->next )
			{
				int s1 = swap ? tmpptr->start2 : tmpptr->start1, e1 = swap ? tmpptr->end2 : tmpptr->end1;
				int s2 = swap ? tmpptr->start1 : tmpptr->start2, e2 = swap ? tmpptr->end1 : tmpptr->end2;
				const double v = tmpptr->importance * ( tmpptr->korh == 'k' ? effij_kozo : effij );
				if( movereg_fast( &rm1, i, s1, e1, &start1, &end1 ) && movereg_fast( &rm2, j, s2, e2, &start2, &end2 ) )
				{
					const int *c1 = rm1.col[i] + s1, *c2 = rm2.col[j] + s2;
					int n, cnt = ( e1 - s1 < e2 - s2 ? e1 - s1 : e2 - s2 ) + 1;
					if( lo )
						for( n=0; n<cnt; n++ )
						{
							k1 = c1[n]; k2 = c2[n];
							imp[k1][k2] += v;
							if( k2 < lo[k1] ) lo[k1] = k2;
							if( k2 > hi[k1] ) hi[k1] = k2;
						}
					else
						for( n=0; n<cnt; n++ ) imp[c1[n]][c2[n]] += v;
					continue;
				}
				movereg( seq1[i], seq2[j], tmpptr, swap, &start1, &start2, &end1, &end2 );
				k1 = start1; k2 = start2;
				pt1 = seq1[i] + k1;
				pt2 = seq2[j] + k2;
				while( *pt1 && *pt2 )
				{
					if( *pt1 != '-' && *pt2 != '-' )
					{
						IMP_ADD( k1, k2, v );
						k1++; k2++;
						pt1++; pt2++;
					}
					else if( *pt1 != '-' && *pt2 == '-' )
					{
						k2++; pt2++;
					}
					else if( *pt1 == '-' && *pt2 != '-' )
					{
						k1++; pt1++;
					}
					else
					{
						k1++; pt1++;
						k2++; pt2++;
					}
					if( k1 > end1 || k2 > end2 ) break;
				}
			}
		}
	}
#undef IMP_ADD
	resmap_free( &rm1, clus1 );
	resmap_free( &rm2, clus2 );
}

void lh_fill_imp( double **imp, int clus1, int clus2, int lgth1, int lgth2, char **seq1, char **seq2,
                  const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                  localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold )
{
	int i, j;
	for( i=0; i<lgth1; i++ ) for( j=0; j<lgth2; j++ ) imp[i][j] = 0.0;
	fill_imp( imp, NULL, NULL, clus1, clus2, seq1, seq2, eff1, eff2, eff1_kozo, eff2_kozo,
	          shrink, orinum1, orinum2, fastathreshold );
}

void lh_fill_imp_tracked( lh_impmtx *im, int clus1, int clus2, char **seq1, char **seq2,
                          const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                          localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold )
{
	int i;
	for( i=0; i<im->alloclen; i++ )
	{
		if( im->lo[i] <= im->hi[i] )
			memset( im->m[i] + im->lo[i], 0, (size_t)( im->hi[i] - im->lo[i] + 1 ) * sizeof( double ) );
		im->lo[i] = im->alloclen;
		im->hi[i] = -1;
	}
	fill_imp( im->m, im->lo, im->hi, clus1, clus2, seq1, seq2, eff1, eff2, eff1_kozo, eff2_kozo,
	          shrink, orinum1, orinum2, fastathreshold );
}

void lh_imp_reserve( lh_impmtx *im, int lgth1, int lgth2 )
{
	int i;
	if( im->alloclen < lgth1 + 2 || im->alloclen < lgth2 + 2 )
	{
		lh_imp_free( im );
		im->alloclen = ( lgth1 > lgth2 ? lgth1 : lgth2 ) + 2;
		im->m = xcalloc( im->alloclen + 1, sizeof( double * ) );
		for( i=0; i<im->alloclen; i++ ) im->m[i] = xcalloc( im->alloclen, sizeof( double ) );
		im->lo = xcalloc( im->alloclen, sizeof( int ) );
		im->hi = xcalloc( im->alloclen, sizeof( int ) );
		for( i=0; i<im->alloclen; i++ ) { im->lo[i] = im->alloclen; im->hi[i] = -1; }
	}
}

void lh_imp_free( lh_impmtx *im )
{
	int i;
	if( im->m )
	{
		for( i=0; i<im->alloclen; i++ ) free( im->m[i] );
		free( im->m );
	}
	free( im->lo ); free( im->hi );
	im->m = NULL;
	im->lo = im->hi = NULL;
	im->alloclen = 0;
}

/* ---- full tables (addsingle without -d) -------------------------------- */

localhom **lh_full_hat3_roundtrip( localhom **t, int n )
{
	localhom **r = lh_rect_new( n, n );
	int i, j, **cnt = xcalloc( n, sizeof( int * ) );
	localhom *tmpptr1 = NULL, *tmpptr2 = NULL;
	char buf[512];

	for( i=0; i<n; i++ ) cnt[i] = xcalloc( n, sizeof( int ) );
	for( i=0; i<n-1; i++ ) for( j=i; j<n; j++ )
	{
		localhom *p;
		for( p=t[i]+(j-i); p; p=p->next )
		{
			int ii, jj, overlapaa, start1, end1, start2, end2;
			double opt;
			char infor[100];
			if( p->opt == -1.0 ) continue;
			/* pairlocalalign: "%d %d %d %7.5f %d %d %d %d h" */
			snprintf( buf, sizeof buf, "%d %d %d %7.5f %d %d %d %d h\n", i, j, p->overlapaa, p->opt,
			          p->start1, p->end1, p->start2, p->end2 );
			/* addsingle: readlocalhomtable */
			sscanf( buf, "%d %d %d %lf %d %d %d %d %s", &ii, &jj, &overlapaa, &opt, &start1, &end1, &start2, &end2, infor );
			if( jj <= ii )
			{
				fprintf( stderr, "Check hat3.  The first sequence must be younger than the second one.\n" );
				exit( 1 );
			}
			if( cnt[ii][jj]++ > 0 )
			{
				tmpptr1->next = xcalloc( 1, sizeof( localhom ) );
				tmpptr1 = tmpptr1->next;
				tmpptr1->next = NULL;
			}
			else
				tmpptr1 = r[ii]+jj;
			tmpptr1->start1 = start1;
			tmpptr1->start2 = start2;
			tmpptr1->end1 = end1;
			tmpptr1->end2 = end2;
			tmpptr1->opt = ( opt + 0.00 ) / 5.8 * 600;
			tmpptr1->overlapaa = overlapaa;
			tmpptr1->korh = *infor;

			if( cnt[jj][ii]++ > 0 )
			{
				tmpptr2->next = xcalloc( 1, sizeof( localhom ) );
				tmpptr2 = tmpptr2->next;
				tmpptr2->next = NULL;
			}
			else
				tmpptr2 = r[jj]+ii;
			tmpptr2->start2 = start1;
			tmpptr2->start1 = start2;
			tmpptr2->end2 = end1;
			tmpptr2->end1 = end2;
			tmpptr2->opt = ( opt + 0.00 ) / 5.8 * 600;
			tmpptr2->overlapaa = overlapaa;
			tmpptr2->korh = *infor;
		}
	}
	for( i=0; i<n; i++ ) free( cnt[i] );
	free( cnt );
	return r;
}

void lh_full_calc_importance( int nseq, const double *eff, char **seq, localhom **t, int nlenmax )
{
	int i, j, pos, len;
	double *importance = xcalloc( nlenmax > 0 ? nlenmax : 1, sizeof( double ) );
	double *ieff = xcalloc( nseq, sizeof( double ) ), totaleff = 0.0, tmpdouble;
	localhom *tmpptr;

	for( i=0; i<nseq; i++ )
	{
		if( seqlen( seq[i] ) == 0 ) ieff[i] = 0.0;
		else ieff[i] = eff[i];
		totaleff += ieff[i];
	}
	for( i=0; i<nseq; i++ ) ieff[i] /= totaleff;

	for( i=0; i<nseq; i++ )
	{
		for( pos=0; pos<nlenmax; pos++ ) importance[pos] = 0.0;
		for( j=0; j<nseq; j++ )
		{
			if( i == j ) continue;
			for( tmpptr = t[i]+j; tmpptr; tmpptr=tmpptr->next )
			{
				if( tmpptr->opt == -1 ) continue;
				for( pos=tmpptr->start1; pos<=tmpptr->end1; pos++ ) importance[pos] += ieff[j];
			}
		}
		for( j=0; j<nseq; j++ )
		{
			if( i == j ) continue;
			if( t[i][j].opt == -1.0 ) continue;
			for( tmpptr = t[i]+j; tmpptr; tmpptr=tmpptr->next )
			{
				if( tmpptr->opt == -1.0 ) continue;
				tmpdouble = 0.0;
				len = 0;
				for( pos=tmpptr->start1; pos<=tmpptr->end1; pos++ )
				{
					tmpdouble += importance[pos];
					len++;
				}
				tmpdouble /= (double)len;
				tmpptr->importance = tmpdouble * tmpptr->opt;
			}
		}
	}

	for( i=0; i<nseq-1; i++ ) for( j=i+1; j<nseq; j++ )
	{
		localhom *tmpptr1 = t[i]+j, *tmpptr2 = t[j]+i;
		for( ; tmpptr1 && tmpptr2; tmpptr1 = tmpptr1->next, tmpptr2 = tmpptr2->next )
		{
			double imp;
			if( tmpptr1->opt == -1.0 || tmpptr2->opt == -1.0 ) continue;
			imp = 0.5 * ( tmpptr1->importance + tmpptr2->importance );
			tmpptr1->importance = tmpptr2->importance = imp;
		}
	}
	free( importance );
	free( ieff );
}

void lh_full_shrink( const int *mem1, const int *mem2, localhom **t, localhom ***shrink )
{
	int k1, k2, m1, m2;
	for( k1=0; ( m1 = mem1[k1] ) != -1; k1++ )
		for( k2=0; ( m2 = mem2[k2] ) != -1; k2++ )
			shrink[k1][k2] = ( t[m1][m2].opt == -1 ) ? NULL : t[m1]+m2;
}
