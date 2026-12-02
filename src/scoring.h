/* scoring: substitution matrices and gap penalties.
 *
 * Replaces MAFFT's constants() (constants.c), which filled ~40 globals.
 * Here the result is one immutable struct.  Values are byte-for-byte the
 * ones upstream computes.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_SCORING_H
#define CMAFFT_SCORING_H

#define SCORING_NOTSPECIFIED 100009  /* same sentinel as upstream */

enum scoring_model {
	SCORING_BLOSUM,   /* protein, BLOSUM n (default 62) */
	SCORING_JTT,      /* protein, JTT PAM n; for nucleotides: Kimura PAM n */
	SCORING_TM        /* protein, transmembrane PAM n */
};

typedef struct {
	char seqtype;            /* 'd' nucleotide, 'p' protein */
	enum scoring_model model;
	int nblosum;             /* BLOSUM number; -1: user-defined (aamtx) */
	const char *aamtx;       /* --aamatrix file contents (nblosum -1) */
	int pamN;                /* PAM distance, or SCORING_NOTSPECIFIED */
	int kimuraR;             /* transition/transversion ratio (--kappa), or NOTSPECIFIED */
	int fmodel;              /* 1: residue frequencies from the data (--fmodel) */
	int nwildcard;           /* --nwildcard: 'n' scores like a wildcard */
	/* gap penalties in 1/1000 units as given to the stages (-f, -V, -g, -h) */
	int ppenalty;            /* opening (negative), or NOTSPECIFIED */
	int ppenalty_dist;       /* opening, for distance calculation */
	int ppenalty_ex;         /* extension */
	int poffset;             /* offset ("--ep") */
	int ppenalty_OP, ppenalty_EX;              /* 0 in disttbfast */
	int RNAppenalty, RNAppenalty_ex, RNApthr;  /* 0 in disttbfast */
	double penalty_shift_factor;
	double consweight_multi;
	int fftscore;            /* compute polarity/volume for FFT (1) */
	int fftThreshold, fftWinSize;  /* or NOTSPECIFIED */
} scoring_opts;

typedef struct {
	char seqtype;            /* 'd' or 'p' */
	int nalphabets;          /* 26 */
	int nscoredalphabets;    /* 10 (nuc) or 20 (protein) */
	unsigned char amino[26]; /* code -> residue letter */
	int amino_n[256];        /* residue letter -> code, -1 if unknown */
	char amino_grp[256];     /* residue letter -> 6-letter group (k-mers) */

	int n_dis[26][26];                     /* integer score by code */
	int n_disFFT[26][26];
	double n_disLN[26][26];
	double n_dis_consweight_multi[26][26];
	int amino_dis[128][128];               /* integer score by letter */
	double amino_dis_consweight_multi[128][128];
	/* amino_dis_consweight_multi as integers, when every entry is one
	 * (dis_integral): sums of them are then exact in any order */
	int dis_integral;
	int amino_dis_cw_int[128][128];

	/* letters scored as another one (protein: U as C, O as K); the
	 * sequences keep the letter, only the letter-indexed tables alias it */
	int nalias;
	unsigned char alias_from[4], alias_to[4];

	double polarity[20], volume[20];       /* normalised, for FFT */

	/* resolved penalty inputs (after defaults) */
	int ppenalty, ppenalty_dist, ppenalty_OP, ppenalty_ex, ppenalty_EX, poffset;
	int pamN, kimuraR;
	/* scaled penalties used by the aligners */
	int penalty, penalty_dist, penalty_shift, penalty_OP, penalty_ex, penalty_EX;
	int offset, offsetFFT, offsetLN, penaltyLN, penalty_exLN;
	int RNAppenalty, RNAppenalty_ex, RNApthr, RNApenalty, RNApenalty_ex, RNAthr;
	int trywarp;
	int scoremtx;            /* upstream's scoremtx after setup (-1 for nuc) */
	int nblosum;             /* the BLOSUM number used (-1: --aamatrix), 0 otherwise */

	int fftThreshold, fftWinSize;
	char modelname[500];
} scoring;

void scoring_opts_default( scoring_opts *o );

/* Build the scoring tables.  seq/nseq are only used with fmodel == 1.
 * Returns 0 on success, -1 on an invalid setting (message on stderr). */
int scoring_init( scoring *s, const scoring_opts *o, int nseq, char **seq );

/* --unalignlevel (specificityconsideration): makedynamicmtx().  out is
 * n_dis_consweight_multi, lowered by 600 * min( 0, dist - specificity )
 * for every pair of letters (gap rows excepted); dist is a tree height
 * (0..1).  out == n_dis_consweight_multi when the offset is 0. */
void scoring_dynamic_matrix( const scoring *sc, double specificity, double dist, double out[26][26] );

/* dist2offset(): min( 0, dist * 0.5 - specificity ), dist in 0..2 */
double scoring_dist2offset( double specificity, double dist );

/* seqcheck(): 0 if every residue is known, else -1 (message on stderr). */
int scoring_check_alphabet( const scoring *sc, int nseq, char **seq );

/* Fill the alias rows and columns of a letter-indexed matrix (built by the
 * caller from the 26 letters of amino[]) from the letters they stand for. */
void scoring_alias_matrix( const scoring *sc, double (*tab)[256] );

#endif
