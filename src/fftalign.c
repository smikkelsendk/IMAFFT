/* fftalign: FFT-anchored group-to-group alignment (MAFFT's Falign).
 *
 * The two groups are turned into numeric signals (amino acid polarity and
 * volume, or base composition), cross-correlated by FFT to find the most
 * likely relative offsets, and short well-scoring segments at those offsets
 * are chained into anchors (blockAlign2).  The pieces between anchors are
 * aligned with the DP aligners of dpalign.c.
 *
 * Ports of Falign(), fft() and the helpers in fftFunctions.c.  Floating
 * point order is kept exactly, including upstream quirks:
 *  - for nucleotides only residue code 0 ('a') enters the FFT signal
 *    (cmafft: a nucleotide signal, upstream's under CMAFFT_UPSTREAM_QUIRKS);
 *  - blockAlign2 compares against the previous iteration's maxj.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license);
 * fft() after H. Okumura, "C gengo niyoru saishin algorithm jiten".
 */
#include "dpalign.h"
#include "dpalign_ws.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define NKOUHO 20
#define NKOUHO_LONG 500
#define MAXSEG 100000
#define SEGMENTSIZE 150

typedef struct { double R, I; } cplx;

typedef struct segment {
	int start, end, center;
	double score;
	int skipForeward, skipBackward;
	struct segment *pair;
	int number;
} segment;

struct fft_state {
	int n20or4or2;            /* signal channels, decided on first use */
	int localalloclen;        /* nlen the signal buffers are sized for */
	cplx **seqVector1, **seqVector2, **naiseki, *naisekiNoWa;
	double *soukan;
	int *kouho, *kouho_long, *cut1, *cut2;
	segment *seg, *seg1, *seg2, **sorted1, **sorted2;
	double **crossscore;
	int crossscoresize;
	/* fft() tables */
	int last_n, *bitrev;
	double *sintbl;
	/* alignable_region() */
	double *stra, threshold, *prf1, *prf2;
	int stralloc, *hat1, *hat2;
	/* block_align() */
	int bcrosssize, *result1, *result2, *ocut1, *ocut2, **track;
	double **bcross;
	/* merge sort */
	segment **work;
	int workalloc;
	/* the drivers' string rows, kept between calls (rowpool) */
	struct rowpool { char **row; int nrows, cap; } pres1, pres2, ptmp1, ptmp2, pseq1, pseq2;
};

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static void free_cmtx( cplx **m )
{
	int i;
	if( !m ) return;
	for( i=0; m[i]; i++ ) free( m[i] );
	free( m );
}

static cplx **alloc_cmtx( int n, int len )
{
	int i;
	cplx **m = xcalloc( n + 1, sizeof( cplx * ) );
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, sizeof( cplx ) );
	return m;
}

static void free_dmtx( double **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

static double **alloc_dmtx( int n, int len )
{
	int i;
	double **m = xcalloc( n + 1, sizeof( double * ) );
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, sizeof( double ) );
	return m;
}

/* n rows of at least len+1 bytes.  The drivers use them as strings only
 * (written by strcpy/strncpy/the aligners and terminated before they are
 * read), so rows kept from an earlier call need no clearing. */
static char **pool_rows( struct rowpool *p, int n, int len )
{
	int i;
	if( len + 1 > p->cap )
	{
		for( i=0; i<p->nrows; i++ ) free( p->row[i] );
		p->nrows = 0;
		p->cap = len + 1;
	}
	if( n > p->nrows )
	{
		char **r = realloc( p->row, (size_t)n * sizeof( char * ) );
		if( !r ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		p->row = r;
		for( i=p->nrows; i<n; i++ ) p->row[i] = xcalloc( (size_t)p->cap, 1 );
		p->nrows = n;
	}
	return p->row;
}

static void pool_free( struct rowpool *p )
{
	int i;
	for( i=0; i<p->nrows; i++ ) free( p->row[i] );
	free( p->row );
}

/* After a call: keep the pools for the next merge only while they are
 * small.  Each thread has its own; without a cap every worker would keep
 * the rows of the largest merge it has seen until the end of the run. */
#define POOL_KEEP_BYTES ( (size_t)64 << 20 )
static void pool_trim( struct fft_state *f )
{
	struct rowpool *p[6];
	size_t total = 0;
	int i;
	p[0] = &f->pres1; p[1] = &f->pres2; p[2] = &f->ptmp1;
	p[3] = &f->ptmp2; p[4] = &f->pseq1; p[5] = &f->pseq2;
	for( i=0; i<6; i++ ) total += (size_t)p[i]->nrows * (size_t)p[i]->cap;
	if( total <= POOL_KEEP_BYTES ) return;
	for( i=0; i<6; i++ )
	{
		pool_free( p[i] );
		p[i]->row = NULL; p[i]->nrows = 0; p[i]->cap = 0;
	}
}

/* row = src, and zeros up to row[nlen] (the calloc'd buffer upstream) */
static void copy_signal_row( char *row, const char *src, int nlen )
{
	size_t l = strlen( src );
	memcpy( row, src, l + 1 );
	if( (int)l < nlen ) memset( row + l + 1, 0, (size_t)nlen - l );
}

void fft_state_free( struct fft_state *f )
{
	int i;
	if( !f ) return;
	pool_free( &f->pres1 ); pool_free( &f->pres2 ); pool_free( &f->ptmp1 );
	pool_free( &f->ptmp2 ); pool_free( &f->pseq1 ); pool_free( &f->pseq2 );
	free_cmtx( f->seqVector1 );
	free_cmtx( f->seqVector2 );
	free_cmtx( f->naiseki );
	free( f->naisekiNoWa );
	free( f->soukan );
	free( f->kouho ); free( f->kouho_long ); free( f->cut1 ); free( f->cut2 );
	free( f->seg ); free( f->seg1 ); free( f->seg2 );
	free( f->sorted1 ); free( f->sorted2 );
	free_dmtx( f->crossscore, f->crossscoresize );
	free( f->bitrev ); free( f->sintbl );
	free( f->stra ); free( f->prf1 ); free( f->prf2 ); free( f->hat1 ); free( f->hat2 );
	free( f->result1 ); free( f->result2 ); free( f->ocut1 ); free( f->ocut2 );
	if( f->track ) for( i=0; i<f->bcrosssize; i++ ) free( f->track[i] );
	free( f->track );
	free_dmtx( f->bcross, f->bcrosssize );
	free( f->work );
	free( f );
}

/* ---- FFT (Okumura) ------------------------------------------------------ */

static void make_sintbl( int n, double sintbl[] )
{
	int i, n2, n4, n8;
	double c, s, dc, ds, t;

	n2 = n / 2;  n4 = n / 4;  n8 = n / 8;
	t = sin( PI / n );
	dc = 2 * t * t;  ds = sqrt( dc * ( 2 - dc ) );
	t = 2 * dc;  c = sintbl[n4] = 1;  s = sintbl[0] = 0;
	for( i = 1; i < n8; i++ )
	{
		c -= dc;  dc += t * c;
		s += ds;  ds -= t * s;
		sintbl[i] = s;  sintbl[n4 - i] = c;
	}
	if( n8 != 0 ) sintbl[n8] = sqrt( 0.5 );
	for( i = 0; i < n4; i++ ) sintbl[n2 - i] = sintbl[i];
	for( i = 0; i < n2 + n4; i++ ) sintbl[i + n2] = - sintbl[i];
}

static void make_bitrev( int n, int bitrev[] )
{
	int i, j, k, n2;
	n2 = n / 2;  i = j = 0;
	for( ; ; )
	{
		bitrev[i] = j;
		if( ++i >= n ) break;
		k = n2;
		while( k <= j ) { j -= k; k /= 2; }
		j += k;
	}
}

/* in-place FFT of length |n|; n < 0 gives the (unnormalised) inverse */
static void fft( struct fft_state *f, int n, cplx *x )
{
	int i, j, k, ik, h, d, k2, n4, inverse;
	double t, s, c, dR, dI;

	if( n < 0 ) { n = -n; inverse = 1; }
	else inverse = 0;
	n4 = n / 4;
	if( n != f->last_n || n == 0 )
	{
		f->last_n = n;
		f->sintbl = realloc( f->sintbl, ( n + n4 ) * sizeof( double ) );
		f->bitrev = realloc( f->bitrev, n * sizeof( int ) );
		if( !f->sintbl || !f->bitrev ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		make_sintbl( n, f->sintbl );
		make_bitrev( n, f->bitrev );
	}
	for( i = 0; i < n; i++ )
	{
		j = f->bitrev[i];
		if( i < j )
		{
			t = x[i].R;  x[i].R = x[j].R;  x[j].R = t;
			t = x[i].I;  x[i].I = x[j].I;  x[j].I = t;
		}
	}
	for( k = 1; k < n; k = k2 )
	{
		h = 0;  k2 = k + k;  d = n / k2;
		for( j = 0; j < k; j++ )
		{
			c = f->sintbl[h + n4];
			if( inverse ) s = - f->sintbl[h];
			else          s =   f->sintbl[h];
			for( i = j; i < n; i += k2 )
			{
				ik = i + k;
				dR = s * x[ik].I + c * x[ik].R;
				dI = c * x[ik].I - s * x[ik].R;
				x[ik].R = x[i].R - dR;  x[i].R += dR;
				x[ik].I = x[i].I - dI;  x[i].I += dI;
			}
			h += d;
		}
	}
	if( !inverse )
		for( i = 0; i < n; i++ ) { x[i].R /= n;  x[i].I /= n; }
}

/* ---- signals ------------------------------------------------------------ */

static void seq_vec_3( const scoring *sc, cplx **result, int nchan, double incr, const char *seq )
{
	int i, n;
	for( i=0; *seq; i++ )
	{
		n = sc->amino_n[(unsigned char)*seq++];
		if( n < nchan && n >= 0 ) result[n][i].R += incr;
	}
}

static void seq_vec_5( const scoring *sc, cplx *result, double incr, const char *seq )
{
	int n;
	for( ; *seq; result++ )
	{
		n = sc->amino_n[(unsigned char)*seq++];
		if( n > 20 ) continue;
		/* code 20 ('B') reads upstream's zero-filled polarity[20]/volume[20] */
		result->R += incr * ( n < 20 ? sc->polarity[n] : 0.0 );
		result->I += incr * ( n < 20 ? sc->volume[n] : 0.0 );
	}
}

/* nucleotide signal of the long-sequence mode: a/t on the real axis,
 * g/c on the imaginary axis */
static void seq_vec_4( cplx *result, double incr, const char *seq )
{
	char c;
	for( ; *seq; result++ )
	{
		c = *seq++;
		if( c == 'a' ) result->R += incr;
#ifdef CMAFFT_UPSTREAM_QUIRKS
		else if( c == 't' ) result->R -= incr;
#else
		else if( c == 't' || c == 'u' ) result->R -= incr;
#endif
		else if( c == 'g' ) result->I += incr;
		else if( c == 'c' ) result->I -= incr;
	}
}

#ifndef CMAFFT_UPSTREAM_QUIRKS
/* DNA signal of the normal mode.  Upstream's Falign() gives nucleotides
 * one channel and fills it through seq_vec_3, so only code 0 ('a') enters
 * the FFT; cmafft uses the nucleotide signal (CMAFFT_DNA_SIGNAL 4: one
 * channel per base, as in Katoh et al. 2002; 2: seq_vec_4's a/t, g/c
 * complex signal of the long-sequence mode).  'u' counts as 't'. */
#ifndef CMAFFT_DNA_SIGNAL
#define CMAFFT_DNA_SIGNAL 2
#endif
static void seq_vec_dna( cplx **result, double incr, const char *seq )
{
#if CMAFFT_DNA_SIGNAL == 4
	int i;
	for( i=0; *seq; i++ )
	{
		switch( *seq++ )
		{
			case 'a': result[0][i].R += incr; break;
			case 'g': result[1][i].R += incr; break;
			case 'c': result[2][i].R += incr; break;
			case 't': case 'u': result[3][i].R += incr; break;
		}
	}
#else
	seq_vec_4( result[0], incr, seq );
#endif
}
#endif

static int get_kouho( int *kouho, int nkouho, double *soukan, int nlen2 )
{
	int i, j, nlen4 = nlen2 / 2, ikouho = 0;
	double max, tmp;
	for( j=0; j<nkouho; j++ )
	{
		max = -9999.9;
		for( i=0; i<nlen2; i++ )
		{
			if( ( tmp = soukan[i] ) > max )
			{
				ikouho = i;
				max = tmp;
			}
		}
		soukan[ikouho] = -9999.9;
		kouho[j] = ( ikouho - nlen4 );
	}
	return j;
}

/* ---- anchor segments ------------------------------------------------------ */

/* sum of eff1[i] * eff2[j] in alignable_region's order; the same for every
 * candidate of one merge, so the drivers compute it once */
static double total_eff( int clus1, int clus2, const double *eff1, const double *eff2 )
{
	int i, j;
	double totaleff = 0.0;
	for( i=0; i<clus1; i++ ) for( j=0; j<clus2; j++ ) totaleff += eff1[i] * eff2[j];
	return totaleff;
}

static int alignable_region( struct fft_state *f, const scoring *sc, int clus1, int clus2,
                             char **seq1, char **seq2, const double *eff1, const double *eff2, double totaleff, segment *seg )
{
	int i, j, k, status, starttmp = 0, value = 0, len, maxlen, length = 0, pre1, pre2;
	int nalphabets = sc->nalphabets, l1 = (int)strlen( seq1[0] ), l2 = (int)strlen( seq2[0] );
	double score, cumscore, *stra;

	if( !f->prf1 )
	{
		f->prf1 = xcalloc( 4 * nalphabets, sizeof( double ) );   /* four columns */
		f->prf2 = xcalloc( 4 * nalphabets, sizeof( double ) );
		f->hat1 = xcalloc( nalphabets+1, sizeof( int ) );
		f->hat2 = xcalloc( nalphabets+1, sizeof( int ) );
	}
	len = l1 < l2 ? l1 : l2;
	maxlen = ( l1 > l2 ? l1 : l2 ) + sc->fftWinSize;
	if( f->stralloc < maxlen )
	{
		if( !f->stralloc )
			f->threshold = (int)sc->fftThreshold / 100.0 * 600.0 * sc->fftWinSize;
		free( f->stra );
		f->stra = xcalloc( maxlen, sizeof( double ) );
		f->stralloc = maxlen;
	}
	stra = f->stra;

	for( i=0; i<len; i++ )
	{
		/* the column profiles, four columns at a time: four independent
		 * chains of additions, each in the order j = 0, 1, ... as before */
		if( ( i & 3 ) == 0 )
		{
			int c, w = len - i < 4 ? len - i : 4;
			for( c=0; c<4; c++ )
				for( j=0; j<nalphabets; j++ )
				{
					f->prf1[c*nalphabets+j] = 0.0;
					f->prf2[c*nalphabets+j] = 0.0;
				}
			if( w == 4 )
			{
				for( j=0; j<clus1; j++ )
				{
					const unsigned char *p = (const unsigned char *)seq1[j] + i;
					double e = eff1[j];
					f->prf1[sc->amino_n[p[0]]] += e;
					f->prf1[nalphabets+sc->amino_n[p[1]]] += e;
					f->prf1[2*nalphabets+sc->amino_n[p[2]]] += e;
					f->prf1[3*nalphabets+sc->amino_n[p[3]]] += e;
				}
				for( j=0; j<clus2; j++ )
				{
					const unsigned char *p = (const unsigned char *)seq2[j] + i;
					double e = eff2[j];
					f->prf2[sc->amino_n[p[0]]] += e;
					f->prf2[nalphabets+sc->amino_n[p[1]]] += e;
					f->prf2[2*nalphabets+sc->amino_n[p[2]]] += e;
					f->prf2[3*nalphabets+sc->amino_n[p[3]]] += e;
				}
			}
			else
				for( c=0; c<w; c++ )
				{
					for( j=0; j<clus1; j++ ) f->prf1[c*nalphabets+sc->amino_n[(unsigned char)seq1[j][i+c]]] += eff1[j];
					for( j=0; j<clus2; j++ ) f->prf2[c*nalphabets+sc->amino_n[(unsigned char)seq2[j][i+c]]] += eff2[j];
				}
		}
		const double *prf1 = f->prf1 + ( i & 3 ) * nalphabets, *prf2 = f->prf2 + ( i & 3 ) * nalphabets;

		pre1 = pre2 = nalphabets;
		for( j=25; j>=0; j-- )
		{
			if( prf1[j] ) { f->hat1[pre1] = j; pre1 = j; }
			if( prf2[j] ) { f->hat2[pre2] = j; pre2 = j; }
		}
		f->hat1[pre1] = -1;
		f->hat2[pre2] = -1;

		stra[i] = 0.0;
		for( k=f->hat1[nalphabets]; k!=-1; k=f->hat1[k] )
			for( j=f->hat2[nalphabets]; j!=-1; j=f->hat2[j] )
				stra[i] += sc->n_disFFT[k][j] * prf1[k] * prf2[j];
		stra[i] /= totaleff;
	}

	( seg+0 )->skipForeward = 0;
	( seg+1 )->skipBackward = 0;
	status = 0;
	cumscore = 0.0;
	score = 0.0;
	for( j=0; j<sc->fftWinSize; j++ ) score += stra[j];

	for( i=1; i<len-sc->fftWinSize; i++ )
	{
		score = score - stra[i-1] + stra[i+sc->fftWinSize-1];
		if( score > f->threshold )
		{
			if( !status )
			{
				status = 1;
				starttmp = i;
				length = 0;
				cumscore = 0.0;
			}
			length++;
			cumscore += score;
		}
		if( score <= f->threshold || length > SEGMENTSIZE )
		{
			if( status )
			{
				if( length > sc->fftWinSize )
				{
					seg->start = starttmp;
					seg->end = i;
					seg->center = ( seg->start + seg->end + sc->fftWinSize ) / 2;
					seg->score = cumscore;
					if( length > SEGMENTSIZE )
					{
						( seg+0 )->skipForeward = 1;
						( seg+1 )->skipBackward = 1;
					}
					else
					{
						( seg+0 )->skipForeward = 0;
						( seg+1 )->skipBackward = 0;
					}
					value++;
					seg++;
				}
				length = 0;
				cumscore = 0.0;
				status = 0;
				starttmp = i;
				if( value > MAXSEG - 3 ) { fprintf( stderr, "TOO MANY SEGMENTS!\n" ); exit( 1 ); }
			}
		}
	}
	if( status && length > sc->fftWinSize )
	{
		seg->end = i;
		seg->start = starttmp;
		seg->center = ( starttmp + i + sc->fftWinSize ) / 2;
		seg->score = cumscore;
		value++;
	}
	return value;
}

static void merge_sort( struct fft_state *f, int first, int last, segment **seg )
{
	int middle, i, j, k, p;
	if( last > f->workalloc )
	{
		f->workalloc = last;
		free( f->work );
		f->work = xcalloc( f->workalloc / 2 + 1, sizeof( segment * ) );
	}
	if( first < last )
	{
		middle = ( first + last ) / 2;
		merge_sort( f, first, middle, seg );
		merge_sort( f, middle+1, last, seg );
		p = 0;
		for( i=first; i<=middle; i++ ) f->work[p++] = seg[i];
		i = middle + 1; j = 0; k = first;
		while( i <= last && j < p )
		{
			if( f->work[j]->center <= seg[i]->center )
				seg[k++] = f->work[j++];
			else
				seg[k++] = seg[i++];
		}
		while( j < p ) seg[k++] = f->work[j++];
	}
}

/* Chain anchors: DP over the crossscore matrix of sorted segments
 * (blockAlign2; upstream's permit() always returns 0). */
static void block_align( struct fft_state *f, int penalty, int *cut1, int *cut2, double **ocrossscore, int *ncut )
{
	int i, j, k, shift, cur1, cur2, count, klim, pointi, pointj;
	double maximum, maxi, maxj = 0.0;
	double **crossscore;
	int **track;

	if( !f->result1 )
	{
		f->result1 = xcalloc( MAXSEG, sizeof( int ) );
		f->result2 = xcalloc( MAXSEG, sizeof( int ) );
		f->ocut1 = xcalloc( MAXSEG, sizeof( int ) );
		f->ocut2 = xcalloc( MAXSEG, sizeof( int ) );
	}
	if( f->bcrosssize < *ncut+2 )
	{
		if( f->track ) for( i=0; i<f->bcrosssize; i++ ) free( f->track[i] );
		free( f->track );
		free_dmtx( f->bcross, f->bcrosssize );
		f->bcrosssize = *ncut+2;
		f->track = xcalloc( f->bcrosssize, sizeof( int * ) );
		for( i=0; i<f->bcrosssize; i++ ) f->track[i] = xcalloc( f->bcrosssize, sizeof( int ) );
		f->bcross = alloc_dmtx( f->bcrosssize, f->bcrosssize );
	}
	crossscore = f->bcross;
	track = f->track;

	for( i=0; i<*ncut; i++ ) for( j=0; j<*ncut; j++ ) crossscore[i][j] = ocrossscore[i][j];
	for( i=0; i<*ncut; i++ )
	{
		f->ocut1[i] = cut1[i];
		f->ocut2[i] = cut2[i];
	}

	for( i=1; i<*ncut; i++ )
	{
		for( j=1; j<*ncut; j++ )
		{
			pointi = 0; maxi = 0.0;
			klim = j-2;
			for( k=0; k<klim; k++ )
			{
				if( k && k<*ncut-1 && j<*ncut-1 ) continue;
#ifdef CMAFFT_UPSTREAM_QUIRKS
				if( crossscore[i-1][k] > maxj )   /* upstream compares with the other loop's maximum */
#else
				if( crossscore[i-1][k] > maxi )
#endif
				{
					pointi = k;
					maxi = crossscore[i-1][k];
				}
			}

			pointj = 0; maxj = 0.0;
			klim = i-2;
			for( k=0; k<klim; k++ )
			{
				if( k && k<*ncut-1 && i<*ncut-1 ) continue;
				if( crossscore[k][j-1] > maxj )
				{
					pointj = k;
					maxj = crossscore[k][j-1];
				}
			}

			maxi += penalty;
			maxj += penalty;

			maximum = crossscore[i-1][j-1];
			track[i][j] = 0;
			if( maximum < maxi )
			{
				maximum = maxi;
				track[i][j] = j - pointi;
			}
			if( maximum < maxj )
			{
				maximum = maxj;
				track[i][j] = pointj - i;
			}
			crossscore[i][j] += maximum;
		}
	}

	f->result1[MAXSEG-1] = *ncut-1;
	f->result2[MAXSEG-1] = *ncut-1;
	for( i=MAXSEG-1; i>=1; i-- )
	{
		cur1 = f->result1[i];
		cur2 = f->result2[i];
		if( cur1 == 0 || cur2 == 0 ) break;
		shift = track[cur1][cur2];
		if( shift == 0 )
		{
			f->result1[i-1] = cur1 - 1;
			f->result2[i-1] = cur2 - 1;
			continue;
		}
		else if( shift > 0 )
		{
			f->result1[i-1] = cur1 - 1;
			f->result2[i-1] = cur2 - shift;
		}
		else if( shift < 0 )
		{
			f->result1[i-1] = cur1 + shift;
			f->result2[i-1] = cur2 - 1;
		}
	}

	count = 0;
	for( j=i; j<MAXSEG; j++ )
	{
		if( ocrossscore[f->result1[j]][f->result2[j]] == 0.0 ) continue;
		if( f->result1[j] == f->result1[j-1] || f->result2[j] == f->result2[j-1] )
			if( ocrossscore[f->result1[j]][f->result2[j]] > ocrossscore[f->result1[j-1]][f->result2[j-1]] )
				count--;
		cut1[count] = f->ocut1[f->result1[j]];
		cut2[count] = f->ocut2[f->result2[j]];
		count++;
	}
	*ncut = count;
}

/* drop columns that are gaps in every sequence (column len, the first
 * string's terminator, is kept and copied as upstream's loop copies it).
 * Row by row: mark the columns with a residue, stop marking once every
 * column has one (then nothing moves), else compact each row. */
static void commongappick( int nseq, char **seq )
{
	int i, j, count, len = (int)strlen( seq[0] );
	unsigned char *keep = xcalloc( (size_t)len + 1, 1 );
	keep[len] = 1;
	for( j=0; j<nseq; j++ )
	{
		const char *r = seq[j];
		for( i=0; i<len; i++ ) keep[i] |= r[i] != '-';
		if( ( j & 7 ) == 7 && !memchr( keep, 0, (size_t)len ) ) break;
	}
	if( memchr( keep, 0, (size_t)len ) )
	{
		int *cols = xcalloc( (size_t)len + 1, sizeof( int ) );
		for( i=0, count=0; i<=len; i++ ) if( keep[i] ) cols[count++] = i;
		for( j=0; j<nseq; j++ )
		{
			char *r = seq[j];
			for( i=0; i<count; i++ ) r[i] = r[cols[i]];
		}
		free( cols );
	}
	free( keep );
}

/* ---- driver ------------------------------------------------------------- */

static struct fft_state *get_state( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa )
{
	struct fft_state *f;
	if( ws->fft ) return ws->fft;
	ws->fft = f = xcalloc( 1, sizeof( struct fft_state ) );
	f->kouho = xcalloc( NKOUHO, sizeof( int ) );
	f->kouho_long = xcalloc( NKOUHO_LONG, sizeof( int ) );
	f->cut1 = xcalloc( MAXSEG, sizeof( int ) );
	f->cut2 = xcalloc( MAXSEG, sizeof( int ) );
	f->seg = xcalloc( MAXSEG, sizeof( segment ) );
	f->seg1 = xcalloc( MAXSEG, sizeof( segment ) );
	f->seg2 = xcalloc( MAXSEG, sizeof( segment ) );
	f->sorted1 = xcalloc( MAXSEG, sizeof( segment * ) );
	f->sorted2 = xcalloc( MAXSEG, sizeof( segment * ) );
#if !defined( CMAFFT_UPSTREAM_QUIRKS ) && CMAFFT_DNA_SIGNAL == 4
	if( sc->scoremtx == -1 ) f->n20or4or2 = 4;
#else
	if( sc->scoremtx == -1 ) f->n20or4or2 = 1;
#endif
	else if( fa->fftscore ) f->n20or4or2 = 1;
	else f->n20or4or2 = 20;
	return f;
}

/* signal buffers for transforms of length nlen */
static void grow_signal( struct fft_state *f, int nlen )
{
	if( f->localalloclen >= nlen ) return;
	free_cmtx( f->seqVector1 );
	free_cmtx( f->seqVector2 );
	free_cmtx( f->naiseki );
	free( f->naisekiNoWa );
	free( f->soukan );
	f->naisekiNoWa = xcalloc( nlen, sizeof( cplx ) );
	f->naiseki = alloc_cmtx( f->n20or4or2, nlen );
	f->seqVector1 = alloc_cmtx( f->n20or4or2+1, nlen+1 );
	f->seqVector2 = alloc_cmtx( f->n20or4or2+1, nlen+1 );
	f->soukan = xcalloc( nlen+1, sizeof( double ) );
	f->localalloclen = nlen;
}

static int cancelled( const dp_fft_args *fa )
{
	return fa->cancel && __atomic_load_n( fa->cancel, __ATOMIC_RELAXED ) != fa->cancel_ver;
}

double dp_falign( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                  char **seq1, char **seq2, double *eff1, double *eff2,
                  int clus1, int clus2, int alloclen, int *fftlog )
{
	struct fft_state *f;
	int i, j, k, l, m, maxk, nlen, nlen2, nlentmp, len1, len2, lag, tmpint, count, totallen, headgp, tailgp;
	char **result1, **result2, **tmpres1, **tmpres2, **tmpptr1, **tmpptr2, **tmpseq1, **tmpseq2;
	char *sgap1, *egap1, *sgap2, *egap2;
	double totalscore, totaleff;
	dp_profile_args pa;

	f = get_state( ws, sc, fa );

	len1 = (int)strlen( seq1[0] );
	len2 = (int)strlen( seq2[0] );
	nlentmp = len1 > len2 ? len1 : len2;
	nlen = 1;
	while( nlentmp >= nlen ) nlen <<= 1;
	nlen2 = nlen/2;

	result1 = pool_rows( &f->pres1, clus1, alloclen );
	result2 = pool_rows( &f->pres2, clus2, alloclen );
	tmpres1 = pool_rows( &f->ptmp1, clus1, alloclen );
	tmpres2 = pool_rows( &f->ptmp2, clus2, alloclen );
	tmpseq1 = pool_rows( &f->pseq1, clus1, nlen );
	tmpseq2 = pool_rows( &f->pseq2, clus2, nlen );
	sgap1 = xcalloc( clus1+1, 1 );
	egap1 = xcalloc( clus1+1, 1 );
	sgap2 = xcalloc( clus2+1, 1 );
	egap2 = xcalloc( clus2+1, 1 );
	tmpptr1 = xcalloc( clus1, sizeof( char * ) );
	tmpptr2 = xcalloc( clus2, sizeof( char * ) );

	if( !fa->kobetsubunkatsu ) grow_signal( f, nlen );

	for( j=0; j<clus1; j++ ) copy_signal_row( tmpseq1[j], seq1[j], nlen );
	for( j=0; j<clus2; j++ ) copy_signal_row( tmpseq2[j], seq2[j], nlen );

	if( !fa->kobetsubunkatsu )
	{
		int nch = f->n20or4or2, protein_signal = ( fa->fftscore && sc->scoremtx != -1 );

		for( j=0; j<nch; j++ ) memset( f->seqVector1[j], 0, nlen * sizeof( cplx ) );
		if( protein_signal )
			for( i=0; i<clus1; i++ ) seq_vec_5( sc, f->seqVector1[0], eff1[i], tmpseq1[i] );
#ifndef CMAFFT_UPSTREAM_QUIRKS
		else if( sc->scoremtx == -1 )
			for( i=0; i<clus1; i++ ) seq_vec_dna( f->seqVector1, eff1[i], tmpseq1[i] );
#endif
		else
			for( i=0; i<clus1; i++ ) seq_vec_3( sc, f->seqVector1, nch, eff1[i], tmpseq1[i] );

		for( j=0; j<nch; j++ ) memset( f->seqVector2[j], 0, nlen * sizeof( cplx ) );
		if( protein_signal )
			for( i=0; i<clus2; i++ ) seq_vec_5( sc, f->seqVector2[0], eff2[i], tmpseq2[i] );
#ifndef CMAFFT_UPSTREAM_QUIRKS
		else if( sc->scoremtx == -1 )
			for( i=0; i<clus2; i++ ) seq_vec_dna( f->seqVector2, eff2[i], tmpseq2[i] );
#endif
		else
			for( i=0; i<clus2; i++ ) seq_vec_3( sc, f->seqVector2, nch, eff2[i], tmpseq2[i] );

		for( j=0; j<nch; j++ )
		{
			fft( f, nlen, f->seqVector2[j] );
			fft( f, nlen, f->seqVector1[j] );
		}
		for( k=0; k<nch; k++ )
			for( l=0; l<nlen; l++ )
			{
				cplx *x = f->seqVector1[k]+l, *y = f->seqVector2[k]+l, *v = f->naiseki[k]+l;
				v->R =  x->R * y->R + x->I * y->I;
				v->I = -x->R * y->I + x->I * y->R;
			}
		for( l=0; l<nlen; l++ )
		{
			f->naisekiNoWa[l].R = 0.0;
			f->naisekiNoWa[l].I = 0.0;
			for( k=0; k<nch; k++ )
			{
				f->naisekiNoWa[l].R += f->naiseki[k][l].R;
				f->naisekiNoWa[l].I += f->naiseki[k][l].I;
			}
		}
		fft( f, -nlen, f->naisekiNoWa );
		for( m=0; m<=nlen2; m++ ) f->soukan[m] = f->naisekiNoWa[nlen2-m].R;
		for( m=nlen2+1; m<nlen; m++ ) f->soukan[m] = f->naisekiNoWa[nlen+nlen2-m].R;
		get_kouho( f->kouho, NKOUHO, f->soukan, nlen );
	}

	count = 0;
	if( fa->kobetsubunkatsu )
	{
		maxk = 1;
		f->kouho[0] = 0;
	}
	else
		maxk = NKOUHO;

	totaleff = total_eff( clus1, clus2, eff1, eff2 );
	for( k=0; k<maxk; k++ )
	{
		lag = f->kouho[k];
		if( lag <= -len1 || len2 <= lag ) continue;
		for( i=0; i<clus1; i++ ) tmpptr1[i] = lag > 0 ? seq1[i] : seq1[i] - lag;
		for( i=0; i<clus2; i++ ) tmpptr2[i] = lag > 0 ? seq2[i] + lag : seq2[i];
		tmpint = alignable_region( f, sc, clus1, clus2, tmpptr1, tmpptr2, eff1, eff2, totaleff, f->seg+count );
		if( count+tmpint > MAXSEG-3 ) { fprintf( stderr, "TOO MANY SEGMENTS.\n" ); exit( 1 ); }
		if( tmpint == 0 ) break;
		while( tmpint-- > 0 )
		{
			segment *s0 = f->seg + count, *s1 = f->seg1 + count, *s2 = f->seg2 + count;
			if( lag > 0 )
			{
				s1->start = s0->start; s1->end = s0->end; s1->center = s0->center; s1->score = s0->score;
				s2->start = s0->start + lag; s2->end = s0->end + lag; s2->center = s0->center + lag; s2->score = s0->score;
			}
			else
			{
				s1->start = s0->start - lag; s1->end = s0->end - lag; s1->center = s0->center - lag; s1->score = s0->score;
				s2->start = s0->start; s2->end = s0->end; s2->center = s0->center; s2->score = s0->score;
			}
			s1->pair = s2;
			s2->pair = s1;
			count++;
		}
	}

	for( i=0; i<count; i++ )
	{
		f->sorted1[i] = &f->seg1[i];
		f->sorted2[i] = &f->seg2[i];
	}
	merge_sort( f, 0, count-1, f->sorted1 );
	merge_sort( f, 0, count-1, f->sorted2 );
	for( i=0; i<count; i++ ) f->sorted1[i]->number = i;
	for( i=0; i<count; i++ ) f->sorted2[i]->number = i;

	if( fa->kobetsubunkatsu )
	{
		for( i=0; i<count; i++ )
		{
			f->cut1[i+1] = f->sorted1[i]->center;
			f->cut2[i+1] = f->sorted2[i]->center;
		}
		f->cut1[0] = 0;
		f->cut2[0] = 0;
		f->cut1[count+1] = len1;
		f->cut2[count+1] = len2;
		count += 2;
	}
	else
	{
		if( f->crossscoresize < count+2 )
		{
			free_dmtx( f->crossscore, f->crossscoresize );
			f->crossscoresize = count+2;
			f->crossscore = alloc_dmtx( f->crossscoresize, f->crossscoresize );
		}
		for( i=0; i<count+2; i++ ) for( j=0; j<count+2; j++ ) f->crossscore[i][j] = 0.0;
		for( i=0; i<count; i++ )
		{
			f->crossscore[f->seg1[i].number+1][f->seg1[i].pair->number+1] = f->seg1[i].score;
			f->cut1[i+1] = f->sorted1[i]->center;
			f->cut2[i+1] = f->sorted2[i]->center;
		}
		f->crossscore[0][0] = 10000000.0;
		f->cut1[0] = 0;
		f->cut2[0] = 0;
		f->crossscore[count+1][count+1] = 10000000.0;
		f->cut1[count+1] = len1;
		f->cut2[count+1] = len2;
		count += 2;
		block_align( f, sc->penalty, f->cut1, f->cut2, f->crossscore, &count );
	}

	totallen = 0;
	for( j=0; j<clus1; j++ ) result1[j][0] = 0;
	for( j=0; j<clus2; j++ ) result2[j][0] = 0;
	totalscore = 0.0;
	*fftlog = -1;

	dp_profile_args_default( &pa, sc, fa->dyn );
	pa.sgap1 = sgap1; pa.sgap2 = sgap2; pa.egap1 = egap1; pa.egap2 = egap2;
	pa.firstmem = -1;
	pa.calledbyfulltreebase = -1;
	pa.legacygapcost = fa->legacygapcost;
	pa.gapchar = fa->gapchar ? fa->gapchar : '-';
	pa.cancel = fa->cancel;
	pa.cancel_ver = fa->cancel_ver;

	for( i=0; i<count-1; i++ )
	{
		if( cancelled( fa ) ) break;
		int *cut1 = f->cut1, *cut2 = f->cut2;
		*fftlog += 1;
		headgp = ( i == 0 ) ? fa->outgap : 1;
		tailgp = ( i == count-2 ) ? fa->outgap : 1;

		if( cut1[i] ) for( j=0; j<clus1; j++ ) sgap1[j] = seq1[j][cut1[i]-1];
		else          for( j=0; j<clus1; j++ ) sgap1[j] = 'o';
		if( cut2[i] ) for( j=0; j<clus2; j++ ) sgap2[j] = seq2[j][cut2[i]-1];
		else          for( j=0; j<clus2; j++ ) sgap2[j] = 'o';
		if( cut1[i+1] != len1 ) for( j=0; j<clus1; j++ ) egap1[j] = seq1[j][cut1[i+1]];
		else                    for( j=0; j<clus1; j++ ) egap1[j] = 'o';
		if( cut2[i+1] != len2 ) for( j=0; j<clus2; j++ ) egap2[j] = seq2[j][cut2[i+1]];
		else                    for( j=0; j<clus2; j++ ) egap2[j] = 'o';

		for( j=0; j<clus1; j++ )
		{
			strncpy( tmpres1[j], seq1[j]+cut1[i], cut1[i+1]-cut1[i] );
			tmpres1[j][cut1[i+1]-cut1[i]] = 0;
		}
		if( fa->kobetsubunkatsu && fa->fftkeika ) commongappick( clus1, tmpres1 );
		for( j=0; j<clus2; j++ )
		{
			strncpy( tmpres2[j], seq2[j]+cut2[i], cut2[i+1]-cut2[i] );
			tmpres2[j][cut2[i+1]-cut2[i]] = 0;
		}
		if( fa->kobetsubunkatsu && fa->fftkeika ) commongappick( clus2, tmpres2 );

		pa.headgp = headgp;
		pa.tailgp = tailgp;
		if( fa->memsave )   /* alg 'M': even for two single sequences */
			totalscore += dp_align_profile_memsave( sc, &pa, tmpres1, tmpres2, eff1, eff2, clus1, clus2, alloclen );
		else if( clus1 == 1 && clus2 == 1 )
			totalscore += dp_align11( ws, sc, fa->dyn, tmpres1[0], tmpres2[0], alloclen, headgp, tailgp, pa.gapchar );
		else
			totalscore += dp_align_profile( ws, sc, &pa, tmpres1, tmpres2, eff1, eff2, clus1, clus2, alloclen );

		if( cancelled( fa ) ) break;   /* the segment may be unaligned */
		nlen = (int)strlen( tmpres1[0] );
		if( totallen + nlen > alloclen )
		{
			fprintf( stderr, "totallen=%d +  nlen=%d > alloclen = %d\n", totallen, nlen, alloclen );
			fprintf( stderr, "LENGTH OVER in Falign\n " );
			exit( 1 );
		}
		for( j=0; j<clus1; j++ ) strcat( result1[j], tmpres1[j] );
		for( j=0; j<clus2; j++ ) strcat( result2[j], tmpres2[j] );
		totallen += nlen;
	}

	for( j=0; j<clus1; j++ ) strcpy( seq1[j], result1[j] );
	for( j=0; j<clus2; j++ ) strcpy( seq2[j], result2[j] );

	free( sgap1 ); free( egap1 ); free( sgap2 ); free( egap2 );
	free( tmpptr1 ); free( tmpptr2 );
	pool_trim( f );
	return totalscore;
}

double dp_falign_long( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                       char **seq1, char **seq2, double *eff1, double *eff2,
                       int clus1, int clus2, int alloclen, int *fftlog )
{
	struct fft_state *f = get_state( ws, sc, fa );
	int i, j, k, l, m, maxk, nlen, nlen2, nlentmp, len1, len2, lag, tmpint, count, count0, totallen, headgp, tailgp;
	int nkouho = 0;
	char **result1, **result2, **tmpres1, **tmpres2, **tmpptr1, **tmpptr2, **tmpseq1, **tmpseq2;
	char *sgap1, *egap1, *sgap2, *egap2;
	int *cut1 = f->cut1, *cut2 = f->cut2;
	double totalscore, totaleff;
	dp_profile_args pa;

	len1 = (int)strlen( seq1[0] );
	len2 = (int)strlen( seq2[0] );
	nlentmp = len1 > len2 ? len1 : len2;
	nlen = 1;
	while( nlentmp >= nlen ) nlen <<= 1;
	nlen2 = nlen/2;

	result1 = pool_rows( &f->pres1, clus1, alloclen );
	result2 = pool_rows( &f->pres2, clus2, alloclen );
	tmpres1 = pool_rows( &f->ptmp1, clus1, alloclen );
	tmpres2 = pool_rows( &f->ptmp2, clus2, alloclen );
	tmpseq1 = pool_rows( &f->pseq1, clus1, nlen );
	tmpseq2 = pool_rows( &f->pseq2, clus2, nlen );
	sgap1 = xcalloc( clus1+1, 1 );
	egap1 = xcalloc( clus1+1, 1 );
	sgap2 = xcalloc( clus2+1, 1 );
	egap2 = xcalloc( clus2+1, 1 );
	tmpptr1 = xcalloc( clus1, sizeof( char * ) );
	tmpptr2 = xcalloc( clus2, sizeof( char * ) );

	if( !fa->kobetsubunkatsu ) grow_signal( f, nlen );

	for( j=0; j<clus1; j++ ) copy_signal_row( tmpseq1[j], seq1[j], nlen );
	for( j=0; j<clus2; j++ ) copy_signal_row( tmpseq2[j], seq2[j], nlen );

	if( !fa->kobetsubunkatsu )
	{
		int nch = f->n20or4or2;
		for( j=0; j<nch; j++ ) memset( f->seqVector1[j], 0, nlen * sizeof( cplx ) );
		if( sc->scoremtx == -1 )
			for( i=0; i<clus1; i++ ) seq_vec_4( f->seqVector1[0], eff1[i], tmpseq1[i] );
		else if( fa->fftscore )
			for( i=0; i<clus1; i++ ) seq_vec_5( sc, f->seqVector1[0], eff1[i], tmpseq1[i] );
		else
			for( i=0; i<clus1; i++ ) seq_vec_3( sc, f->seqVector1, nch, eff1[i], tmpseq1[i] );

		for( j=0; j<nch; j++ ) memset( f->seqVector2[j], 0, nlen * sizeof( cplx ) );
		if( sc->scoremtx == -1 )
			for( i=0; i<clus2; i++ ) seq_vec_4( f->seqVector2[0], eff2[i], tmpseq2[i] );
		else if( fa->fftscore )
			for( i=0; i<clus2; i++ ) seq_vec_5( sc, f->seqVector2[0], eff2[i], tmpseq2[i] );
		else
			for( i=0; i<clus2; i++ ) seq_vec_3( sc, f->seqVector2, nch, eff2[i], tmpseq2[i] );

		for( j=0; j<nch; j++ )
		{
			fft( f, nlen, f->seqVector2[j] );
			fft( f, nlen, f->seqVector1[j] );
		}
		for( k=0; k<nch; k++ )
			for( l=0; l<nlen; l++ )
			{
				cplx *x = f->seqVector1[k]+l, *y = f->seqVector2[k]+l, *v = f->naiseki[k]+l;
				v->R =  x->R * y->R + x->I * y->I;
				v->I = -x->R * y->I + x->I * y->R;
			}
		for( l=0; l<nlen; l++ )
		{
			f->naisekiNoWa[l].R = 0.0;
			f->naisekiNoWa[l].I = 0.0;
			for( k=0; k<nch; k++ )
			{
				f->naisekiNoWa[l].R += f->naiseki[k][l].R;
				f->naisekiNoWa[l].I += f->naiseki[k][l].I;
			}
		}
		fft( f, -nlen, f->naisekiNoWa );
		for( m=0; m<=nlen2; m++ ) f->soukan[m] = f->naisekiNoWa[nlen2-m].R;
		for( m=nlen2+1; m<nlen; m++ ) f->soukan[m] = f->naisekiNoWa[nlen+nlen2-m].R;
		nkouho = get_kouho( f->kouho_long, NKOUHO_LONG, f->soukan, nlen );
	}

	count = 0;
	if( fa->kobetsubunkatsu )
	{
		maxk = 1;
		f->kouho_long[0] = 0;
	}
	else
		maxk = nkouho;

	totaleff = total_eff( clus1, clus2, eff1, eff2 );
	for( k=0; k<maxk; k++ )
	{
		lag = f->kouho_long[k];
		if( lag <= -len1 || len2 <= lag ) continue;
		for( i=0; i<clus1; i++ ) tmpptr1[i] = lag > 0 ? seq1[i] : seq1[i] - lag;
		for( i=0; i<clus2; i++ ) tmpptr2[i] = lag > 0 ? seq2[i] + lag : seq2[i];
		tmpint = alignable_region( f, sc, clus1, clus2, tmpptr1, tmpptr2, eff1, eff2, totaleff, f->seg+count );
		if( count+tmpint > MAXSEG-3 ) { fprintf( stderr, "TOO MANY SEGMENTS.\n" ); exit( 1 ); }
		while( tmpint-- > 0 )
		{
			segment *s0 = f->seg + count, *s1 = f->seg1 + count, *s2 = f->seg2 + count;
			if( lag > 0 )
			{
				s1->start = s0->start; s1->end = s0->end; s1->center = s0->center; s1->score = s0->score;
				s2->start = s0->start + lag; s2->end = s0->end + lag; s2->center = s0->center + lag; s2->score = s0->score;
			}
			else
			{
				s1->start = s0->start - lag; s1->end = s0->end - lag; s1->center = s0->center - lag; s1->score = s0->score;
				s2->start = s0->start; s2->end = s0->end; s2->center = s0->center; s2->score = s0->score;
			}
			s1->pair = s2;
			s2->pair = s1;
			count++;
		}
	}

	for( i=0; i<count; i++ )
	{
		f->sorted1[i] = &f->seg1[i];
		f->sorted2[i] = &f->seg2[i];
	}
	merge_sort( f, 0, count-1, f->sorted1 );
	merge_sort( f, 0, count-1, f->sorted2 );
	for( i=0; i<count; i++ ) f->sorted1[i]->number = i;
	for( i=0; i<count; i++ ) f->sorted2[i]->number = i;

	if( fa->kobetsubunkatsu )
	{
		for( i=0; i<count; i++ )
		{
			cut1[i+1] = f->sorted1[i]->center;
			cut2[i+1] = f->sorted2[i]->center;
		}
		cut1[0] = 0;
		cut2[0] = 0;
		cut1[count+1] = len1;
		cut2[count+1] = len2;
		count += 2;
	}
	else if( count < 5000 )
	{
		if( f->crossscoresize < count+2 )
		{
			free_dmtx( f->crossscore, f->crossscoresize );
			f->crossscoresize = count+2;
			f->crossscore = alloc_dmtx( f->crossscoresize, f->crossscoresize );
		}
		for( i=0; i<count+2; i++ ) for( j=0; j<count+2; j++ ) f->crossscore[i][j] = 0.0;
		for( i=0; i<count; i++ )
		{
			f->crossscore[f->seg1[i].number+1][f->seg1[i].pair->number+1] = f->seg1[i].score;
			cut1[i+1] = f->sorted1[i]->center;
			cut2[i+1] = f->sorted2[i]->center;
		}
		f->crossscore[0][0] = 10000000.0;
		cut1[0] = 0;
		cut2[0] = 0;
		f->crossscore[count+1][count+1] = 10000000.0;
		cut1[count+1] = len1;
		cut2[count+1] = len2;
		count += 2;
		block_align( f, sc->penalty, cut1, cut2, f->crossscore, &count );
	}
	else
	{
		/* too many anchors for the DP: greedy chaining */
		fprintf( stderr, "\nMany anchors were found. The upper-level DP is skipped.\n\n" );
		cut1[0] = 0;
		cut2[0] = 0;
		count0 = 0;
		for( i=0; i<count; i++ )
		{
			segment *sg = f->sorted1[i];
			if( sg->center > cut1[count0] && sg->pair->center > cut2[count0] )
			{
				count0++;
				cut1[count0] = sg->center;
				cut2[count0] = sg->pair->center;
			}
			else if( i && sg->score > f->sorted1[i-1]->score )
			{
				if( sg->center > cut1[count0-1] && sg->pair->center > cut2[count0-1] )
				{
					cut1[count0] = sg->center;
					cut2[count0] = sg->pair->center;
				}
			}
		}
		cut1[count0+1] = len1;
		cut2[count0+1] = len2;
		count = count0 + 2;
	}

	totallen = 0;
	for( j=0; j<clus1; j++ ) result1[j][0] = 0;
	for( j=0; j<clus2; j++ ) result2[j][0] = 0;
	totalscore = 0.0;
	*fftlog = -1;

	dp_profile_args_default( &pa, sc, fa->dyn );
	pa.sgap1 = sgap1; pa.sgap2 = sgap2; pa.egap1 = egap1; pa.egap2 = egap2;
	pa.legacygapcost = fa->legacygapcost;
	pa.gapchar = fa->gapchar ? fa->gapchar : '-';

	for( i=0; i<count-1; i++ )
	{
		*fftlog += 1;
		headgp = ( i == 0 ) ? fa->outgap : 1;
		tailgp = ( i == count-2 ) ? fa->outgap : 1;

		if( cut1[i] ) for( j=0; j<clus1; j++ ) sgap1[j] = seq1[j][cut1[i]-1];
		else          for( j=0; j<clus1; j++ ) sgap1[j] = 'o';
		if( cut2[i] ) for( j=0; j<clus2; j++ ) sgap2[j] = seq2[j][cut2[i]-1];
		else          for( j=0; j<clus2; j++ ) sgap2[j] = 'o';
		if( cut1[i+1] != len1 ) for( j=0; j<clus1; j++ ) egap1[j] = seq1[j][cut1[i+1]];
		else                    for( j=0; j<clus1; j++ ) egap1[j] = 'o';
		if( cut2[i+1] != len2 ) for( j=0; j<clus2; j++ ) egap2[j] = seq2[j][cut2[i+1]];
		else                    for( j=0; j<clus2; j++ ) egap2[j] = 'o';

		for( j=0; j<clus1; j++ )
		{
			strncpy( tmpres1[j], seq1[j]+cut1[i], cut1[i+1]-cut1[i] );
			tmpres1[j][cut1[i+1]-cut1[i]] = 0;
		}
		if( fa->kobetsubunkatsu && fa->fftkeika ) commongappick( clus1, tmpres1 );
		for( j=0; j<clus2; j++ )
		{
			if( cut2[i+1]-cut2[i] <= 0 )
				fprintf( stderr, "### cut2[i+1]=%d, cut2[i]=%d\n", cut2[i+1], cut2[i] );
			strncpy( tmpres2[j], seq2[j]+cut2[i], cut2[i+1]-cut2[i] );
			tmpres2[j][cut2[i+1]-cut2[i]] = 0;
		}
		if( fa->kobetsubunkatsu && fa->fftkeika ) commongappick( clus2, tmpres2 );

		pa.headgp = headgp;
		pa.tailgp = tailgp;
		totalscore += dp_align_profile_memsave( sc, &pa, tmpres1, tmpres2, eff1, eff2, clus1, clus2, alloclen );

		nlen = (int)strlen( tmpres1[0] );
		if( totallen + nlen > alloclen )
		{
			fprintf( stderr, "LENGTH OVER in Falign\n " );
			exit( 1 );
		}
		for( j=0; j<clus1; j++ ) strcat( result1[j], tmpres1[j] );
		for( j=0; j<clus2; j++ ) strcat( result2[j], tmpres2[j] );
		totallen += nlen;
	}

	for( j=0; j<clus1; j++ ) strcpy( seq1[j], result1[j] );
	for( j=0; j<clus2; j++ ) strcpy( seq2[j], result2[j] );

	free( sgap1 ); free( egap1 ); free( sgap2 ); free( egap2 );
	free( tmpptr1 ); free( tmpptr2 );
	pool_trim( f );
	return totalscore;
}

/* commongappick_record: as commongappick, and map[new] = old column */
static void commongappick_record( int nseq, char **seq, int *map )
{
	int i, j, count, len = (int)strlen( seq[0] );
	for( i=0, count=0; i<=len; i++ )
	{
		for( j=0; j<nseq; j++ ) if( seq[j][i] != '-' ) break;
		if( j != nseq )
		{
			for( j=0; j<nseq; j++ ) seq[j][count] = seq[j][i];
			map[count] = i;
			count++;
		}
	}
}

double dp_falign_localhom( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                           char **seq1, char **seq2, double *eff1, double *eff2,
                           int clus1, int clus2, int alloclen, double **imp, double *totalimpmatch )
{
	struct fft_state *f;
	int i, j, len1, len2, tmpint, count, totallen, nlen;
	int *gapmap1, *gapmap2;
	char **result1, **result2, **tmpres1, **tmpres2;
	char *sgap1, *egap1, *sgap2, *egap2;
	double totalscore, impmatch;
	dp_profile_args pa;

	if( !fa->kobetsubunkatsu ) { fprintf( stderr, "cmafft: constrained FFT alignment needs segments\n" ); exit( 1 ); }
	f = get_state( ws, sc, fa );

	len1 = (int)strlen( seq1[0] );
	len2 = (int)strlen( seq2[0] );

	result1 = xcalloc( clus1, sizeof( char * ) );
	result2 = xcalloc( clus2, sizeof( char * ) );
	tmpres1 = xcalloc( clus1, sizeof( char * ) );
	tmpres2 = xcalloc( clus2, sizeof( char * ) );
	for( j=0; j<clus1; j++ )
	{
		result1[j] = xcalloc( alloclen+1, 1 );
		tmpres1[j] = xcalloc( alloclen+1, 1 );
	}
	for( j=0; j<clus2; j++ )
	{
		result2[j] = xcalloc( alloclen+1, 1 );
		tmpres2[j] = xcalloc( alloclen+1, 1 );
	}
	sgap1 = xcalloc( clus1+1, 1 );
	egap1 = xcalloc( clus1+1, 1 );
	sgap2 = xcalloc( clus2+1, 1 );
	egap2 = xcalloc( clus2+1, 1 );
	gapmap1 = xcalloc( len1+2, sizeof( int ) );
	gapmap2 = xcalloc( len2+2, sizeof( int ) );

	/* kobetsubunkatsu: one candidate, lag 0 */
	count = 0;
	tmpint = alignable_region( f, sc, clus1, clus2, seq1, seq2, eff1, eff2, total_eff( clus1, clus2, eff1, eff2 ), f->seg );
	if( tmpint > MAXSEG-3 ) { fprintf( stderr, "TOO MANY SEGMENTS.\n" ); exit( 1 ); }
	while( tmpint-- > 0 )
	{
		segment *s0 = f->seg + count, *s1 = f->seg1 + count, *s2 = f->seg2 + count;
		s1->start = s0->start; s1->end = s0->end; s1->center = s0->center; s1->score = s0->score;
		s2->start = s0->start; s2->end = s0->end; s2->center = s0->center; s2->score = s0->score;
		s1->pair = s2;
		s2->pair = s1;
		count++;
	}
	for( i=0; i<count; i++ )
	{
		f->sorted1[i] = &f->seg1[i];
		f->sorted2[i] = &f->seg2[i];
	}
	merge_sort( f, 0, count-1, f->sorted1 );
	merge_sort( f, 0, count-1, f->sorted2 );
	for( i=0; i<count; i++ ) f->sorted1[i]->number = i;
	for( i=0; i<count; i++ ) f->sorted2[i]->number = i;
	for( i=0; i<count; i++ )
	{
		f->cut1[i+1] = f->sorted1[i]->center;
		f->cut2[i+1] = f->sorted2[i]->center;
	}
	f->cut1[0] = 0;
	f->cut2[0] = 0;
	f->cut1[count+1] = len1;
	f->cut2[count+1] = len2;
	count += 2;

	totallen = 0;
	totalscore = 0.0;
	*totalimpmatch = 0.0;

	dp_profile_args_default( &pa, sc, fa->dyn );
	pa.sgap1 = sgap1; pa.sgap2 = sgap2; pa.egap1 = egap1; pa.egap2 = egap2;
	pa.legacygapcost = fa->legacygapcost;
	pa.gapchar = '-';
	pa.cancel = fa->cancel;
	pa.cancel_ver = fa->cancel_ver;
	pa.various = fa->various;

	for( i=0; i<count-1; i++ )
	{
		if( cancelled( fa ) ) break;
		int *cut1 = f->cut1, *cut2 = f->cut2;
		if( cut1[i] )
		{
			for( j=0; j<clus1; j++ ) sgap1[j] = seq1[j][cut1[i]-1];
			for( j=0; j<clus2; j++ ) sgap2[j] = seq2[j][cut2[i]-1];
		}
		else
		{
			for( j=0; j<clus1; j++ ) sgap1[j] = 'o';
			for( j=0; j<clus2; j++ ) sgap2[j] = 'o';
		}
		if( cut1[i+1] != len1 )
		{
			for( j=0; j<clus1; j++ ) egap1[j] = seq1[j][cut1[i+1]];
			for( j=0; j<clus2; j++ ) egap2[j] = seq2[j][cut2[i+1]];
		}
		else
		{
			for( j=0; j<clus1; j++ ) egap1[j] = 'o';
			for( j=0; j<clus2; j++ ) egap2[j] = 'o';
		}

		for( j=0; j<clus1; j++ )
		{
			strncpy( tmpres1[j], seq1[j]+cut1[i], cut1[i+1]-cut1[i] );
			tmpres1[j][cut1[i+1]-cut1[i]] = 0;
		}
		commongappick_record( clus1, tmpres1, gapmap1 );
		for( j=0; j<clus2; j++ )
		{
			strncpy( tmpres2[j], seq2[j]+cut2[i], cut2[i+1]-cut2[i] );
			tmpres2[j][cut2[i+1]-cut2[i]] = 0;
		}
		commongappick_record( clus2, tmpres2, gapmap2 );

		impmatch = 0.0;
		totalscore += dp_align_profile_part( ws, sc, &pa, tmpres1, tmpres2, eff1, eff2, clus1, clus2, alloclen,
		                                     imp, &impmatch, cut1[i], cut2[i], gapmap1, gapmap2 );
		*totalimpmatch += impmatch;

		if( cancelled( fa ) ) break;   /* the segment may be unaligned */
		nlen = (int)strlen( tmpres1[0] );
		if( totallen + nlen > alloclen )
		{
			fprintf( stderr, "totallen=%d +  nlen=%d > alloclen = %d\n", totallen, nlen, alloclen );
			fprintf( stderr, "LENGTH OVER in Falign\n " );
			exit( 1 );
		}
		for( j=0; j<clus1; j++ ) strcat( result1[j], tmpres1[j] );
		for( j=0; j<clus2; j++ ) strcat( result2[j], tmpres2[j] );
		totallen += nlen;
	}

	for( j=0; j<clus1; j++ ) strcpy( seq1[j], result1[j] );
	for( j=0; j<clus2; j++ ) strcpy( seq2[j], result2[j] );

	for( j=0; j<clus1; j++ ) { free( result1[j] ); free( tmpres1[j] ); }
	for( j=0; j<clus2; j++ ) { free( result2[j] ); free( tmpres2[j] ); }
	free( result1 ); free( result2 ); free( tmpres1 ); free( tmpres2 );
	free( sgap1 ); free( egap1 ); free( sgap2 ); free( egap2 );
	free( gapmap1 ); free( gapmap2 );
	return totalscore;
}
