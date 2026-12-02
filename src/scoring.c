/* scoring: substitution matrices and gap penalties.
 *
 * A port of MAFFT's constants() (constants.c) for the nucleotide (Kimura),
 * BLOSUM and JTT/TM models.  The arithmetic, including the order of
 * floating point operations, follows upstream exactly.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "scoring.h"
#include "matrices.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define NOTSPECIFIED SCORING_NOTSPECIFIED

#define DEFAULTGOP_N -1530
#define DEFAULTGEP_N 0
#define DEFAULTOFS_N -369
#define DEFAULTRNAGOP_N -1530
#define DEFAULTRNAGEP_N 0
#define DEFAULTRNATHR_N 0
#define DEFAULTGOP_B -1530
#define DEFAULTGEP_B 0
#define DEFAULTOFS_B -123
#define DEFAULTGOP_J -1530
#define DEFAULTGEP_J 0
#define DEFAULTOFS_J -123
#define DEFAULTPAMN 200

#define FFT_THRESHOLD 80
#define FFT_WINSIZE_P 20
#define FFT_WINSIZE_D 100

/* code order of the residue tables */
static const char aminon[] = "agctuAGCTUnNbdhkmnrsvwyx-O";   /* nucleotides */
static const char grpn[26] = {
	0, 1, 2, 3, 3, 0, 1, 2, 3, 3,
	4, 4, 5, 5, 5, 5, 5, 5, 5, 5,
	5, 5, 5, 5, 5, 5
};
static const char aminod[] = "ARNDCQEGHILKMFPSTWYVBZX.-J";   /* amino acids */
static const char grpd[26] = {
	0, 3, 2, 2, 5, 2, 2, 0, 3, 1, 1, 3, 1, 4, 0, 0, 0, 4, 4, 1, 2, 2,
	6, 6, 6, 1,
};
/* Miyata et al. polarity and volume, order ARNDCQEGHILKMFPSTWYV */
static const double polarity_[20] = {
	8.1, 10.5, 11.6, 13.0, 5.5, 10.5, 12.3, 9.0, 10.4, 5.2,
	4.9, 11.3, 5.7, 5.2, 8.0, 9.2, 8.6, 5.4, 6.2, 5.9,
};
static const double volume_[20] = {
	31.0, 124.0, 56.0, 54.0, 55.0, 85.0, 83.0, 3.0, 96.0, 111.0,
	111.0, 119.0, 105.0, 132.0, 32.5, 32.0, 61.0, 170.0, 136.0, 84.0,
};
/* nucleotide matrix used with --kappa 9999 (only the 4x4 part is read) */
static const int locn_disn4[4][4] = {
	{ 1000, 600, 0, 0 },
	{ 600, 1000, 0, 0 },
	{ 0, 0, 1000, 600 },
	{ 0, 0, 600, 1000 },
};

void scoring_opts_default( scoring_opts *o )
{
	memset( o, 0, sizeof *o );
	o->seqtype = 'p';
	o->model = SCORING_BLOSUM;
	o->nblosum = 62;
	o->pamN = NOTSPECIFIED;
	o->kimuraR = NOTSPECIFIED;
	o->ppenalty = -1530;
	o->ppenalty_dist = NOTSPECIFIED;
	o->ppenalty_ex = NOTSPECIFIED;
	o->poffset = -123;
	o->penalty_shift_factor = 100.0;
	o->consweight_multi = 1.0;
	o->fftscore = 1;
	o->fftThreshold = NOTSPECIFIED;
	o->fftWinSize = NOTSPECIFIED;
}

static int shishagonyuu( double in )
{
	int out;
	if     ( in >  0.0 ) out = ( (int)( in + 0.5 ) );
	else if( in == 0.0 ) out = ( 0 );
	else if( in <  0.0 ) out = ( (int)( in - 0.5 ) );
	else                 out = 0;
	return( out );
}

/* in place: mtx1 = mtx1 * mtx2 (n x n) */
static void mtxmlt( double *mtx1, const double *mtx2, int n )
{
	int i, j, k;
	double s, tmp[20];
	for( i=0; i<n; i++ )
	{
		for( k=0; k<n; k++ ) tmp[k] = mtx1[i*n+k];
		for( j=0; j<n; j++ )
		{
			s = 0.0;
			for( k=0; k<n; k++ ) s += tmp[k] * mtx2[k*n+j];
			mtx1[i*n+j] = s;
		}
	}
}

static void nscore( const int *amino_n, int n_dis[26][26] )
{
	int i, n = amino_n['n'];
	for( i=0; i<26; i++ )
	{
		n_dis[i][n] = shishagonyuu( (double)0.25 * n_dis[i][i] );
		n_dis[n][i] = n_dis[i][n];
	}
	n_dis[n][n] = shishagonyuu( (double)0.25 * ( n_dis[0][0] + n_dis[1][1] + n_dis[2][2] + n_dis[3][3] ) );
}

static void ambiguousscore( const int *amino_n, int n_dis[26][26] )
{
	int i;
#define N(c) amino_n[(int)(c)]
#define AVG2(x, y, i) shishagonyuu( (double)1/2 * ( n_dis[N(x)][i] + n_dis[N(y)][i] ) )
#define AVG3(x, y, z, i) shishagonyuu( (double)1/3 * ( n_dis[N(x)][i] + n_dis[N(y)][i] + n_dis[N(z)][i] ) )
	for( i=0; i<26; i++ )
	{
		n_dis[i][N('r')] = AVG2( 'a', 'g', i );
		n_dis[i][N('y')] = AVG2( 'c', 't', i );
		n_dis[i][N('k')] = AVG2( 'g', 't', i );
		n_dis[i][N('m')] = AVG2( 'a', 'c', i );
		n_dis[i][N('s')] = AVG2( 'g', 'c', i );
		n_dis[i][N('w')] = AVG2( 'a', 't', i );
		n_dis[i][N('b')] = AVG3( 'c', 'g', 't', i );
		n_dis[i][N('d')] = AVG3( 'a', 'g', 't', i );
		n_dis[i][N('h')] = AVG3( 'a', 'c', 't', i );
		n_dis[i][N('v')] = AVG3( 'a', 'c', 'g', i );
		n_dis[N('r')][i] = n_dis[i][N('r')];
		n_dis[N('y')][i] = n_dis[i][N('y')];
		n_dis[N('k')][i] = n_dis[i][N('k')];
		n_dis[N('m')][i] = n_dis[i][N('m')];
		n_dis[N('s')][i] = n_dis[i][N('s')];
		n_dis[N('w')][i] = n_dis[i][N('w')];
		n_dis[N('b')][i] = n_dis[i][N('b')];
		n_dis[N('d')][i] = n_dis[i][N('d')];
		n_dis[N('h')][i] = n_dis[i][N('h')];
		n_dis[N('v')][i] = n_dis[i][N('v')];
	}
#define DIAG2(c, x, y) i = N(c); n_dis[i][i] = shishagonyuu( (double)1/2 * ( n_dis[N(x)][N(x)] + n_dis[N(y)][N(y)] ) )
#define DIAG3(c, x, y, z) i = N(c); n_dis[i][i] = shishagonyuu( (double)1/3 * ( n_dis[N(x)][N(x)] + n_dis[N(y)][N(y)] + n_dis[N(z)][N(z)] ) )
	DIAG2( 'r', 'a', 'g' );
	DIAG2( 'y', 'c', 't' );
	DIAG2( 'k', 'g', 't' );
	DIAG2( 'm', 'a', 'c' );
	DIAG2( 's', 'g', 'c' );
	DIAG2( 'w', 'a', 't' );
	DIAG3( 'b', 'c', 'g', 't' );
	DIAG3( 'd', 'a', 'g', 't' );
	DIAG3( 'h', 'a', 'c', 't' );
	DIAG3( 'v', 'a', 'c', 'g' );
#undef N
#undef AVG2
#undef AVG3
#undef DIAG2
#undef DIAG3
}

static void calcfreq_nuc( const int *amino_n, int nseq, char **seq, double *datafreq )
{
	int i, j, l, aan;
	double total;
	for( i=0; i<4; i++ ) datafreq[i] = 0.0;
	for( i=0; i<nseq; i++ )
	{
		l = (int)strlen( seq[i] );
		for( j=0; j<l; j++ )
		{
			aan = amino_n[(int)seq[i][j]];
			if( aan == 4 ) aan = 3;
			if( aan >= 0 && aan < 4 ) datafreq[aan] += 1.0;
		}
	}
	total = 0.0; for( i=0; i<4; i++ ) total += datafreq[i];
	for( i=0; i<4; i++ ) datafreq[i] /= (double)total;
	for( i=0; i<4; i++ ) if( datafreq[i] < 0.0001 ) datafreq[i] = 0.0001;
	total = 0.0; for( i=0; i<4; i++ ) total += datafreq[i];
	for( i=0; i<4; i++ ) datafreq[i] /= (double)total;
}

static void calcfreq( const int *amino_n, int nscored, int nseq, char **seq, double *datafreq )
{
	int i, j, l, aan;
	double total;
	for( i=0; i<nscored; i++ ) datafreq[i] = 0.0;
	for( i=0; i<nseq; i++ )
	{
		l = (int)strlen( seq[i] );
		for( j=0; j<l; j++ )
		{
			aan = amino_n[(int)seq[i][j]];
			if( aan >= 0 && aan < nscored && seq[i][j] != '-' ) datafreq[aan] += 1.0;
		}
	}
	total = 0.0; for( i=0; i<nscored; i++ ) total += datafreq[i];
	for( i=0; i<nscored; i++ ) datafreq[i] /= (double)total;
	for( i=0; i<nscored; i++ ) if( datafreq[i] < 0.0001 ) datafreq[i] = 0.0001;
	total = 0.0; for( i=0; i<nscored; i++ ) total += datafreq[i];
	for( i=0; i<nscored; i++ ) datafreq[i] /= (double)total;
}

static void generatenuc1pam( double pam1[4][4], int kimuraR, const double *freq )
{
	int i, j;
	double R[4][4], mut[4], total, tmp;

	R[0][0] = 0.0;     R[0][1] = kimuraR; R[0][2] = 1.0;     R[0][3] = 1.0;
	R[1][0] = kimuraR; R[1][1] = 0.0;     R[1][2] = 1.0;     R[1][3] = 1.0;
	R[2][0] = 1.0;     R[2][1] = 1.0;     R[2][2] = 0.0;     R[2][3] = kimuraR;
	R[3][0] = 1.0;     R[3][1] = 1.0;     R[3][2] = kimuraR; R[3][3] = 0.0;

	total = 0.0;
	for( i=0; i<4; i++ )
	{
		tmp = 0.0;
		for( j=0; j<4; j++ ) tmp += R[i][j] * freq[j];
		mut[i] = tmp;
		total += tmp * freq[i];
	}
	for( i=0; i<4; i++ ) for( j=0; j<4; j++ )
	{
		if( i != j ) pam1[i][j] = 0.01 / total * R[i][j] * freq[j];
		else pam1[i][j] = 1.0 - 0.01 / total * mut[i];
	}
}

static void set_alphabet( scoring *s, const char *letters, const char *grp )
{
	int i;
	for( i=0; i<26; i++ ) s->amino[i] = (unsigned char)letters[i];
	for( i=0; i<26; i++ ) s->amino_grp[(int)s->amino[i]] = grp[i];
	for( i=0; i<0x80; i++ ) s->amino_n[i] = -1;
	for( i=0; i<26; i++ ) s->amino_n[(int)s->amino[i]] = i;
}

/* Upstream evaluates "3 * 600.0 / 1000.0 * x" (nucleotides) but
 * "600.0 / 1000.0 * x" (amino acids); both orders are kept literally. */
static void penalties_nuc( scoring *s, double penalty_shift_factor )
{
	s->RNApenalty = (int)( 3 * 600.0 / 1000.0 * s->RNAppenalty + 0.5 );
	s->RNApenalty_ex = (int)( 3 * 600.0 / 1000.0 * s->RNAppenalty_ex + 0.5 );
	s->RNAthr = (int)( 3 * 600.0 / 1000.0 * s->RNApthr + 0.5 );
	s->penalty = (int)( 3 * 600.0 / 1000.0 * s->ppenalty + 0.5 );
	s->penalty_dist = (int)( 3 * 600.0 / 1000.0 * s->ppenalty_dist + 0.5 );
	s->penalty_shift = (int)( penalty_shift_factor * s->penalty );
	s->penalty_OP = (int)( 3 * 600.0 / 1000.0 * s->ppenalty_OP + 0.5 );
	s->penalty_ex = (int)( 3 * 600.0 / 1000.0 * s->ppenalty_ex + 0.5 );
	s->penalty_EX = (int)( 3 * 600.0 / 1000.0 * s->ppenalty_EX + 0.5 );
	s->offset = (int)( 1 * 600.0 / 1000.0 * s->poffset + 0.5 );
	s->offsetFFT = (int)( 1 * 600.0 / 1000.0 * ( -0 ) + 0.5 );
	s->offsetLN = (int)( 1 * 600.0 / 1000.0 * 100 + 0.5 );
	s->penaltyLN = (int)( 3 * 600.0 / 1000.0 * -2000 + 0.5 );
	s->penalty_exLN = (int)( 3 * 600.0 / 1000.0 * -100 + 0.5 );
}

static void penalties_aa( scoring *s, double penalty_shift_factor )
{
	s->penalty = (int)( 600.0 / 1000.0 * s->ppenalty + 0.5 );
	s->penalty_dist = (int)( 600.0 / 1000.0 * s->ppenalty_dist + 0.5 );
	s->penalty_shift = (int)( penalty_shift_factor * s->penalty );
	s->penalty_OP = (int)( 600.0 / 1000.0 * s->ppenalty_OP + 0.5 );
	s->penalty_ex = (int)( 600.0 / 1000.0 * s->ppenalty_ex + 0.5 );
	s->penalty_EX = (int)( 600.0 / 1000.0 * s->ppenalty_EX + 0.5 );
	s->offset = (int)( 600.0 / 1000.0 * s->poffset + 0.5 );
	s->offsetFFT = (int)( 600.0 / 1000.0 * ( -0 ) + 0.5 );
	s->offsetLN = (int)( 600.0 / 1000.0 * 100 + 0.5 );
	s->penaltyLN = (int)( 600.0 / 1000.0 * -2000 + 0.5 );
	s->penalty_exLN = (int)( 600.0 / 1000.0 * -100 + 0.5 );
}

static void defaults( scoring *s, const scoring_opts *o, int gop, int gep, int ofs, int pamdefault, int kimuradefault )
{
	s->ppenalty = o->ppenalty == NOTSPECIFIED ? gop : o->ppenalty;
	s->ppenalty_dist = o->ppenalty_dist == NOTSPECIFIED ? s->ppenalty : o->ppenalty_dist;
	s->ppenalty_OP = o->ppenalty_OP == NOTSPECIFIED ? gop : o->ppenalty_OP;
	s->ppenalty_ex = o->ppenalty_ex == NOTSPECIFIED ? gep : o->ppenalty_ex;
	s->ppenalty_EX = o->ppenalty_EX == NOTSPECIFIED ? gep : o->ppenalty_EX;
	s->poffset = o->poffset == NOTSPECIFIED ? ofs : o->poffset;
	s->pamN = o->pamN == NOTSPECIFIED ? pamdefault : o->pamN;
	s->kimuraR = o->kimuraR == NOTSPECIFIED ? kimuradefault : o->kimuraR;
}

static void shiftmodel( char *buf, size_t n, const scoring *s, int nuc )
{
	if( !s->trywarp ) snprintf( buf, n, "noshift" );
	else if( nuc ) snprintf( buf, n, "%4.2f (%4.2f)", -(double)s->penalty_shift/1800, -(double)s->penalty_shift/600 );
	else snprintf( buf, n, "%4.2f", -(double)s->penalty_shift/600 );
}

static int init_nuc( scoring *s, const scoring_opts *o, int nseq, char **seq )
{
	double pamx[11][11], pam1[4][4], freq[4], average;
	char shift[100];
	int i, j, x;

	memset( pamx, 0, sizeof pamx );  /* upstream allocates it zero-filled */

	s->nalphabets = 26;
	s->nscoredalphabets = 10;
	s->scoremtx = -1;

	defaults( s, o, DEFAULTGOP_N, DEFAULTGEP_N, DEFAULTOFS_N, DEFAULTPAMN, 2 );
	s->RNAppenalty = o->RNAppenalty == NOTSPECIFIED ? DEFAULTRNAGOP_N : o->RNAppenalty;
	s->RNAppenalty_ex = o->RNAppenalty_ex == NOTSPECIFIED ? DEFAULTRNAGEP_N : o->RNAppenalty_ex;
	s->RNApthr = o->RNApthr == NOTSPECIFIED ? DEFAULTRNATHR_N : o->RNApthr;
	penalties_nuc( s, o->penalty_shift_factor );

	shiftmodel( shift, sizeof shift, s, 1 );
	snprintf( s->modelname, sizeof s->modelname, "%s%d (%d), %4.2f (%4.2f), %4.2f (%4.2f), %s", "DNA",
		s->pamN, s->kimuraR, -(double)s->ppenalty*0.001, -(double)s->ppenalty*0.003,
		-(double)s->poffset*0.001, -(double)s->poffset*0.003, shift );

	for( i=0; i<26; i++ ) s->amino[i] = (unsigned char)aminon[i];
	for( i=0; i<0x80; i++ ) s->amino_n[i] = -1;
	for( i=0; i<26; i++ ) s->amino_n[(int)s->amino[i]] = i;

	if( o->fmodel == 1 )
		calcfreq_nuc( s->amino_n, nseq, seq, freq );
	else
		freq[0] = freq[1] = freq[2] = freq[3] = 0.25;

	if( s->kimuraR == 9999 )
	{
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] = (double)locn_disn4[i][j];
		average = 0.0;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) average += pamx[i][j];
		average /= 16.0;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] -= average;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] *= 600.0 / average;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] -= s->offset;
	}
	else
	{
		double m[16], p1[16];
		generatenuc1pam( pam1, s->kimuraR, freq );
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) { m[i*4+j] = ( i == j ) ? 1.0 : 0.0; p1[i*4+j] = pam1[i][j]; }
		for( x=0; x < s->pamN; x++ ) mtxmlt( m, p1, 4 );
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] = m[i*4+j];

		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] /= freq[j];
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ )
		{
			if( pamx[i][j] == 0.0 )
			{
				fprintf( stderr, "WARNING: pamx[i][j] = 0.0 ?\n" );
				pamx[i][j] = 0.00001; /* by J. Thompson */
			}
			pamx[i][j] = log10( pamx[i][j] ) * 1000.0;
		}

		average = 0.0;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) average += pamx[i][j] * freq[i] * freq[j];
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] -= average;

		average = 0.0;
		for( i=0; i<4; i++ ) average += pamx[i][i] * 1.0 / 4.0;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] *= 600.0 / average;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] -= s->offset;
		for( i=0; i<4; i++ ) for( j=0; j<4; j++ ) pamx[i][j] = shishagonyuu( pamx[i][j] );
	}

	for( i=0; i<5; i++ )
	{
		pamx[4][i] = pamx[3][i];
		pamx[i][4] = pamx[i][3];
	}
	for( i=5; i<10; i++ ) for( j=5; j<10; j++ ) pamx[i][j] = pamx[i-5][j-5];

	for( i=0; i<26; i++ ) s->amino_grp[(int)s->amino[i]] = grpn[i];
	for( i=0; i<26; i++ ) for( j=0; j<26; j++ ) s->n_dis[i][j] = 0;
	for( i=0; i<10; i++ ) for( j=0; j<10; j++ ) s->n_dis[i][j] = shishagonyuu( pamx[i][j] );

	ambiguousscore( s->amino_n, s->n_dis );
	if( o->nwildcard ) nscore( s->amino_n, s->n_dis );
	return 0;
}

static int init_blosum( scoring *s, const scoring_opts *o, int nseq, char **seq )
{
	double m[20][20], freq[20], datafreq[20], *freq1, average;
	char shift[100];
	int i, j, rescale = 1;

	if( o->nblosum == 0 )
	{
		fprintf( stderr, "nblosum=%d is not supported.\n", o->nblosum );
		return -1;
	}
	s->nalphabets = 26;
	s->nscoredalphabets = 20;
	s->scoremtx = 1;
	s->nblosum = o->nblosum;

	defaults( s, o, DEFAULTGOP_B, DEFAULTGEP_B, DEFAULTOFS_B, 0, 1 );
	penalties_aa( s, o->penalty_shift_factor );

	if( o->nblosum == -1 )
	{
		if( !o->aamtx ) { fprintf( stderr, "Cannot open the _aamtx file\n" ); return -1; }
		if( matrix_user( o->aamtx, m, freq, &rescale ) ) return -1;
	}
	else if( matrix_blosum( o->nblosum, m, freq ) )
	{
		fprintf( stderr, "blosum %d ?\n", o->nblosum );
		return -1;
	}
	shiftmodel( shift, sizeof shift, s, 0 );
	if( o->nblosum == -1 )
		snprintf( s->modelname, sizeof s->modelname, "User-defined, %4.2f, %+4.2f, %+4.2f, %s",
			-(double)s->ppenalty/1000, -(double)s->poffset/1000, -(double)s->ppenalty_ex/1000, shift );
	else
		snprintf( s->modelname, sizeof s->modelname, "BLOSUM%d, %4.2f, %+4.2f, %+4.2f, %s", o->nblosum,
			-(double)s->ppenalty/1000, -(double)s->poffset/1000, -(double)s->ppenalty_ex/1000, shift );

	set_alphabet( s, aminod, grpd );
	if( o->fmodel == 1 )
	{
		calcfreq( s->amino_n, 20, nseq, seq, datafreq );
		freq1 = datafreq;
	}
	else
		freq1 = freq;

	average = 0.0;
	if( o->fmodel != -1 )
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) average += m[i][j] * freq1[i] * freq1[j];
	if( rescale )
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) m[i][j] -= average;

	average = 0.0;
	for( i=0; i<20; i++ ) average += m[i][i] * freq1[i];
	if( rescale )
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) m[i][j] *= 600.0 / average;
	else
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) m[i][j] *= 600.0;   /* "norescale" */
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) m[i][j] -= s->offset;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) m[i][j] = shishagonyuu( m[i][j] );

	for( i=0; i<26; i++ ) for( j=0; j<26; j++ ) s->n_dis[i][j] = 0;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) s->n_dis[i][j] = (int)m[i][j];
	return 0;
}

static int init_jtt( scoring *s, const scoring_opts *o, int nseq, char **seq )
{
	double rsr[20][20], pam1[400], pamx[400], freq[20], datafreq[20], mutab[20], *freq1;
	double average, tmp, delta;
	char shift[100];
	int i, j, x, makeaverage0, isTM = ( o->model == SCORING_TM );

	s->nalphabets = 26;
	s->nscoredalphabets = 20;
	s->scoremtx = 0;

	defaults( s, o, DEFAULTGOP_J, DEFAULTGEP_J, DEFAULTOFS_J, DEFAULTPAMN, 1 );
	if( s->pamN == 0 )
	{
		fprintf( stderr, "pamN=0\n" );
		return -1;
	}
	if( s->pamN < 0 )
	{
		s->pamN *= -1;
		makeaverage0 = 0;
	}
	else
		makeaverage0 = 1;
	penalties_aa( s, o->penalty_shift_factor );

	shiftmodel( shift, sizeof shift, s, 0 );
	snprintf( s->modelname, sizeof s->modelname, "%s %dPAM, %4.2f, %4.2f, %s", isTM ? "Transmembrane" : "JTT",
		s->pamN, -(double)s->ppenalty/1000, -(double)s->poffset/1000, shift );

	matrix_jtt( rsr, freq, isTM );
	set_alphabet( s, aminod, grpd );
	if( o->fmodel == 1 )
	{
		calcfreq( s->amino_n, 20, nseq, seq, datafreq );
		freq1 = datafreq;
	}
	else
		freq1 = freq;

	tmp = 0.0;
	for( i=0; i<20; i++ )
	{
		mutab[i] = 0.0;
		for( j=0; j<20; j++ ) mutab[i] += rsr[i][j] * freq1[j];
		tmp += mutab[i] * freq1[i];
	}
	delta = 0.01 / tmp;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ )
	{
		if( i != j ) pam1[i*20+j] = delta * rsr[i][j] * freq1[j];
		else pam1[i*20+j] = 1.0 - delta * mutab[i];
	}

	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] = ( i == j ) ? 1.0 : 0.0;
	for( x=0; x < s->pamN; x++ ) mtxmlt( pamx, pam1, 20 );

	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] /= freq1[j];
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ )
	{
		if( pamx[i*20+j] == 0.0 )
		{
			fprintf( stderr, "WARNING: pamx[%d][%d] = 0.0?\n", i, j );
			pamx[i*20+j] = 0.00001; /* by J. Thompson */
		}
		pamx[i*20+j] = log10( pamx[i*20+j] ) * 1000.0;
	}

	average = 0.0;
	if( o->fmodel != -1 )
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) average += pamx[i*20+j] * freq1[i] * freq1[j];
	if( makeaverage0 )
		for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] -= average;

	average = 0.0;
	for( i=0; i<20; i++ ) average += pamx[i*20+i] * freq1[i];
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] *= 600.0 / average;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] -= s->offset;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) pamx[i*20+j] = shishagonyuu( pamx[i*20+j] );

	for( i=0; i<26; i++ ) for( j=0; j<26; j++ ) s->n_dis[i][j] = 0;
	for( i=0; i<20; i++ ) for( j=0; j<20; j++ ) s->n_dis[i][j] = (int)pamx[i*20+j];
	return 0;
}

int scoring_init( scoring *s, const scoring_opts *o, int nseq, char **seq )
{
	int i, j, rc;

	memset( s, 0, sizeof *s );
	s->seqtype = o->seqtype;
	if( o->model == SCORING_BLOSUM && o->nblosum < 0 ) s->seqtype = 'p';   /* constants(): dorp = 'p' */
	s->trywarp = o->penalty_shift_factor >= 10 ? 0 : 1;

	if( s->seqtype == 'd' )
		rc = init_nuc( s, o, nseq, seq );
	else if( o->model == SCORING_BLOSUM )
		rc = init_blosum( s, o, nseq, seq );
	else
		rc = init_jtt( s, o, nseq, seq );
	if( rc ) return rc;

	/* common part: tables indexed by letter, LN and FFT variants */
	for( i=0; i<0x80; i++ ) s->amino_n[i] = -1;
	for( i=0; i<s->nalphabets; i++ ) s->amino_n[(int)s->amino[i]] = i;
	for( i=0; i<s->nalphabets; i++ ) for( j=0; j<s->nalphabets; j++ )
	{
		s->amino_dis[(int)s->amino[i]][(int)s->amino[j]] = s->n_dis[i][j];
		s->n_dis_consweight_multi[i][j] = (double)s->n_dis[i][j] * o->consweight_multi;
		s->amino_dis_consweight_multi[(int)s->amino[i]][(int)s->amino[j]] = (double)s->n_dis[i][j] * o->consweight_multi;
	}

	/* Selenocysteine (U) and pyrrolysine (O) are IUPAC protein codes that
	 * MAFFT's alphabet lacks, so upstream refuses them.  They are scored as
	 * cysteine and lysine, the residues they derive from. */
	s->nalias = 0;
#ifndef CMAFFT_UPSTREAM_QUIRKS
	if( s->seqtype == 'p' )
	{
		static const char from[] = "UO", to[] = "CK";
		int a;
		for( a=0; from[a]; a++ )
		{
			int f = (unsigned char)from[a], t = (unsigned char)to[a];
			if( s->amino_n[f] != -1 || s->amino_n[t] == -1 ) continue;   /* user alphabet */
			s->alias_from[s->nalias] = (unsigned char)f;
			s->alias_to[s->nalias++] = (unsigned char)t;
			s->amino_n[f] = s->amino_n[t];
			s->amino_grp[f] = s->amino_grp[t];
		}
		for( a=0; a<s->nalias; a++ )
		{
			int f = s->alias_from[a], t = s->alias_to[a];
			for( i=0; i<128; i++ )
			{
				s->amino_dis[f][i] = s->amino_dis[t][i];
				s->amino_dis_consweight_multi[f][i] = s->amino_dis_consweight_multi[t][i];
			}
			for( i=0; i<128; i++ )
			{
				s->amino_dis[i][f] = s->amino_dis[i][t];
				s->amino_dis_consweight_multi[i][f] = s->amino_dis_consweight_multi[i][t];
			}
		}
	}
#endif
	s->dis_integral = 1;
	for( i=0; i<128; i++ ) for( j=0; j<128; j++ )
	{
		double v = s->amino_dis_consweight_multi[i][j];
		if( v != (double)(int)v || v > 1e6 || v < -1e6 ) s->dis_integral = 0;
		else s->amino_dis_cw_int[i][j] = (int)v;
	}
	{
		int n = ( o->seqtype == 'd' ) ? 10 : 20;
		for( i=0; i<n; i++ ) for( j=0; j<n; j++ )
			s->n_disLN[i][j] = (double)s->n_dis[i][j] + s->offset - s->offsetLN;
		for( i=0; i<n; i++ ) for( j=0; j<n; j++ )
			s->n_disFFT[i][j] = s->n_dis[i][j] + s->offset - s->offsetFFT;
	}

	s->fftThreshold = o->fftThreshold == NOTSPECIFIED ? FFT_THRESHOLD : o->fftThreshold;
	s->fftWinSize = o->fftWinSize != NOTSPECIFIED ? o->fftWinSize :
	                o->seqtype == 'd' ? FFT_WINSIZE_D : FFT_WINSIZE_P;

	if( o->fftscore )
	{
		double av, sd;
		for( i=0; i<20; i++ ) s->polarity[i] = polarity_[i];
		for( av=0.0, i=0; i<20; i++ ) av += s->polarity[i];
		av /= 20.0;
		for( sd=0.0, i=0; i<20; i++ ) sd += ( s->polarity[i]-av ) * ( s->polarity[i]-av );
		sd /= 20.0; sd = sqrt( sd );
		for( i=0; i<20; i++ ) s->polarity[i] -= av;
		for( i=0; i<20; i++ ) s->polarity[i] /= sd;

		for( i=0; i<20; i++ ) s->volume[i] = volume_[i];
		for( av=0.0, i=0; i<20; i++ ) av += s->volume[i];
		av /= 20.0;
		for( sd=0.0, i=0; i<20; i++ ) sd += ( s->volume[i]-av ) * ( s->volume[i]-av );
		sd /= 20.0; sd = sqrt( sd );
		for( i=0; i<20; i++ ) s->volume[i] -= av;
		for( i=0; i<20; i++ ) s->volume[i] /= sd;
	}
	return 0;
}

/* seqcheck(): every residue must be in the alphabet (message as upstream) */
int scoring_check_alphabet( const scoring *sc, int nseq, char **seq )
{
	int i;
	for( i=0; i<nseq; i++ )
	{
		const unsigned char *p;
		for( p=(const unsigned char *)seq[i]; *p; p++ )
		{
			if( *p >= 0x80 || sc->amino_n[*p] == -1 )
			{
				fprintf( stderr, "========================================================================= \n" );
				fprintf( stderr, "=== Alphabet '%c' is unknown.\n", *p );
				fprintf( stderr, "=== Please check site %d in sequence %d.\n", (int)( p - (const unsigned char *)seq[i] ) + 1, i+1 );
				fprintf( stderr, "=== To make an alignment that has unusual characters (U, @, #, etc), try\n" );
				fprintf( stderr, "=== %% mafft --anysymbol input > output\n" );
				fprintf( stderr, "========================================================================= \n" );
				fprintf( stderr, "Illegal character %c\n", *p );
				return -1;
			}
		}
	}
	return 0;
}

void scoring_alias_matrix( const scoring *sc, double (*tab)[256] )
{
	int a, i;
	for( a=0; a<sc->nalias; a++ )
	{
		int f = sc->alias_from[a], t = sc->alias_to[a];
		for( i=0; i<256; i++ ) tab[f][i] = tab[t][i];
		for( i=0; i<256; i++ ) tab[i][f] = tab[i][t];
	}
}

double scoring_dist2offset( double specificity, double dist )
{
	double val = dist * 0.5 - specificity;   /* dist is 0..2 */
	if( val > 0.0 ) val = 0.0;
	return val;
}

void scoring_dynamic_matrix( const scoring *sc, double specificity, double offset, double out[26][26] )
{
	int i, j;
	offset = scoring_dist2offset( specificity, offset * 2.0 );   /* 0..1 -> 0..2 */
	for( i=0; i<sc->nalphabets; i++ ) for( j=0; j<sc->nalphabets; j++ )
		out[i][j] = sc->n_dis_consweight_multi[i][j];
	if( offset == 0.0 ) return;
	for( i=0; i<sc->nalphabets; i++ )
	{
		if( sc->amino[i] == '-' ) continue;   /* possible with --text */
		for( j=0; j<sc->nalphabets; j++ )
		{
			if( sc->amino[j] == '-' ) continue;
			out[i][j] = sc->n_dis_consweight_multi[i][j] + offset * 600;
		}
	}
}
