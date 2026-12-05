/* pairwise: all-pairs alignment for L-INS-i, G-INS-i and E-INS-i.
 *
 * Replaces the pairlocalalign() stage that tbfast runs in-process: every
 * pair of sequences is aligned (local, global or "generalized affine"),
 * which gives the pairwise distance matrix for the guide tree and the
 * gap-free blocks used as constraints (localhom.h).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_PAIRWISE_H
#define CMAFFT_PAIRWISE_H

#include "halfmtx.h"

#include "scoring.h"
#include "localhom.h"

enum pairwise_alg {
	PAIRWISE_LOCAL = 'L',    /* L__align11 (--localpair) */
	PAIRWISE_GLOBAL = 'A',   /* G__align11 (--globalpair) */
	PAIRWISE_GENAF = 'N'     /* genL__align11 (--genafpair) */
};

typedef struct {
	enum pairwise_alg alg;
	int naivescore;          /* -Z: distances from the sum-of-pairs score of the alignment */
	int store_localhom;      /* 0 if -l < 0.00001 */
	int outgap;              /* terminal gaps scored (G__align11), 1 unless -O */
	int nthreads;            /* -C: worker threads (parallel.h); output does not depend on it */
	double specificity;      /* -u (--unalignlevel): distant pairs are realigned with a
	                            lowered matrix for the constraints (global only) */
} pairwise_opts;

void pairwise_opts_default( pairwise_opts *o );

/* Align all pairs of the (ungapped) sequences seq.  dist (halfmtx.h,
 * nseq x nseq) receives the distances; lh (localhom.h) the blocks.
 * sc is the scoring of the pairwise stage. */
void pairwise_all( const pairwise_opts *o, const scoring *sc, int nseq, char **seq, hdist **dist, localhom **lh );

/* pairlocalalign -Y (--addfragments etc.): only the pairs of an existing
 * sequence i < nseq-nadd and an added one j; dist[i][j-norg] and
 * lh[i][j-norg] are rectangular (norg x nadd, see lh_rect_new). */
void pairwise_add( const pairwise_opts *o, const scoring *sc, int nseq, int nadd, char **seq,
                   double **dist, localhom **lh );

/* Scratch memory for single pairwise scores (substitution matrix:
 * n_dis_consweight_multi of sc). */
typedef struct pw_ws pairwise_ws;
pairwise_ws *pairwise_ws_new( const scoring *sc );
void pairwise_ws_free( pairwise_ws *w );

/* Same, with substitution matrix dyn (by residue code) instead. */
pairwise_ws *pairwise_ws_new_matrix( const scoring *sc, double dyn[26][26] );

/* G__align11_noalign: global alignment score of seq1 and seq2 with gap
 * opening penal and extension penal_ex (terminal gaps scored). */
double pairwise_global_score( pairwise_ws *w, int penal, int penal_ex, const char *seq1, const char *seq2 );

/* L__align11_noalign: best local alignment score of seq1 and seq2. */
double pairwise_local_score( pairwise_ws *w, const scoring *sc, const char *seq1, const char *seq2 );

#endif
