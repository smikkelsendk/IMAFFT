/* localhom: pairwise alignment constraints (L-INS-i, G-INS-i, E-INS-i).
 *
 * The all-pairs stage records, for every pair of sequences i < j, the
 * gap-free blocks of their pairwise alignment (MAFFT's LocalHom lists).
 * The progressive and refinement stages turn the blocks of the two groups
 * being aligned into a position-by-position bonus matrix ("impmtx") that is
 * added to the profile match scores.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_LOCALHOM_H
#define CMAFFT_LOCALHOM_H

#include "scoring.h"

typedef struct localhom {
	struct localhom *next, *last;
	int start1, end1, start2, end2;   /* ungapped positions, inclusive */
	double opt;                       /* block score; -1 if the pair has none */
	int overlapaa;
	int extended;
	double importance, rimportance;
	char korh;
	int nokori;
} localhom;

/* Upper-half table: t[i][j-i] for 0 <= i <= j < n (t[i][0] is unused). */
localhom **lh_table_new( int n );
void lh_table_free( localhom **t, int n );

/* Rectangular table t[i][j] (n x m), for the existing x added sequences
 * of --addfragments (pairlocalalign -Y). */
localhom **lh_rect_new( int n, int m );
void lh_rect_free( localhom **t, int n, int m );

/* The rectangular table as addsingle sees it after pairlocalalign wrote
 * hat3 ("%7.5f" of opt) and readlocalhomtable_one read it back
 * (opt / 5.8 * 600; only the block fields are kept). */
localhom **lh_rect_hat3_roundtrip( localhom **t, int norg, int nadd );

/* putlocalhom2: record the gap-free blocks of the aligned pair al1/al2
 * (off1/off2: position of the first aligned residue in the ungapped
 * sequences) in the list starting at pt.  Block scores use sc->n_dis. */
void lh_put( const scoring *sc, const char *al1, const char *al2, localhom *pt, int off1, int off2, char korh );

/* Scale every opt (!= -1) by factor (tbfast: opt / 5.8 * 600). */
void lh_table_scale( localhom **t, int n, double num, double den );

/* The table as dvtditr sees it after tbfast wrote it to the hat3 file
 * ("%7.5f" of opt / 600 * 5.8) and dvtditr read it back
 * (readlocalhomtable2_half).  Returns a new table. */
localhom **lh_table_hat3_roundtrip( localhom **t, int n );

/* calcimportance_half: importance of every block, from the sequence
 * weights eff and the number of blocks covering each residue. */
void lh_calc_importance( int nseq, const double *eff, char **seq, localhom **t, int alloclen );

/* fastshrinklocalhom_half / msshrinklocalhom_fast_half: shrink[k1][k2]
 * points to the block list of members mem1[k1], mem2[k2] (NULL without). */
void lh_shrink( const int *mem1, const int *mem2, localhom **t, localhom ***shrink );

/* fillimp: bonus matrix imp[i][j] (lgth1 x lgth2) for the groups seq1/seq2
 * (aligned, with gaps) whose members are orinum1/orinum2.  fastathreshold
 * scales the bonus (-l, 2.7 by default). */
void lh_fill_imp( double **imp, int clus1, int clus2, int lgth1, int lgth2, char **seq1, char **seq2,
                  const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                  localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold );

/* A square bonus matrix that grows like upstream's impmtx. */
typedef struct {
	double **m;
	int alloclen;
	/* lh_fill_imp_tracked: m[i][j] is +0.0 outside lo[i] <= j <= hi[i] */
	int *lo, *hi;
} lh_impmtx;

void lh_imp_reserve( lh_impmtx *im, int lgth1, int lgth2 );
/* lh_fill_imp into im->m, which it keeps zero outside the cells it wrote
 * (an idea of the MAFFT fork by Walker and Rockefeller): instead of
 * zeroing lgth1 x lgth2 it clears the last call's cells, and records each
 * row's written columns in im->lo/im->hi.  The same values as lh_fill_imp
 * in every cell it would have zeroed or written.  Only for a matrix that
 * nothing else writes. */
void lh_fill_imp_tracked( lh_impmtx *im, int clus1, int clus2, char **seq1, char **seq2,
                          const double *eff1, const double *eff2, const double *eff1_kozo, const double *eff2_kozo,
                          localhom ***shrink, const int *orinum1, const int *orinum2, double fastathreshold );
void lh_imp_free( lh_impmtx *im );

/* Full tables t[i][j] (n x n, lh_rect_new/lh_rect_free) of addsingle
 * without -d (--addfragments --localpair).  lh_full_hat3_roundtrip: the
 * upper-half table t (pairwise_all) as addsingle sees it after
 * pairlocalalign wrote hat3 and readlocalhomtable read it back into both
 * [i][j] and [j][i] (opt / 5.8 * 600). */
localhom **lh_full_hat3_roundtrip( localhom **t, int n );

/* calcimportance (full table): as lh_calc_importance; positions < nlenmax */
void lh_full_calc_importance( int nseq, const double *eff, char **seq, localhom **t, int nlenmax );

/* fastshrinklocalhom: shrink[k1][k2] = t[mem1[k1]]+mem2[k2] (NULL without
 * blocks).  The block is stored for mem1[k1] first, but lh_fill_imp still
 * swaps it when mem1[k1] > mem2[k2], as upstream. */
void lh_full_shrink( const int *mem1, const int *mem2, localhom **t, localhom ***shrink );

#endif
