/* addsingle: --addfragments / --addlong / --addfull (MAFFT's addsingle).
 *
 * Each added sequence is aligned on its own to the existing alignment:
 * it is attached to the guide tree of the existing sequences next to its
 * nearest neighbour (addonetip) and merged along that tree, the existing
 * alignment only receiving new columns ('=').  The new columns of all
 * added sequences are then combined, and where several added sequences
 * put residues between the same two existing columns those residues are
 * realigned with each other.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_ADDSINGLE_H
#define CMAFFT_ADDSINGLE_H

#include "halfmtx.h"

#include "scoring.h"
#include "localhom.h"
#include "add.h"

typedef struct {
	int nadd;               /* -I */
	int keeplength;         /* -Y */
	int smoothing;          /* -p (--addlong) */
	int allowlongadds;      /* -V (--addfull, --addlong) */
	int outgap;             /* 0 with -O */
	int constraint;         /* -l given and >= 0.0001: use the pairwise blocks */
	double fastathreshold;  /* -l value */
	double sueff;           /* -X */
	int unweighted;         /* -u */
	int use_fft, force_fft; /* -F, -G (only without constraints) */
	int nevermemsave;       /* -N */
	int legacygapcost;      /* -L */
	int nthreads;           /* -C: added sequences in parallel */
} addsingle_opts;

void addsingle_opts_default( addsingle_opts *o );

/* njob sequences: the first njob-nadd form an alignment, the others are
 * added.  Two forms of input (addsingle with and without -d):
 *  - nscore != NULL: iscore holds the distances among the existing
 *    sequences (upper half, halfmtx.h, as read from hat2i or computed with
 *    -W); nscore[i][j]: existing i to added j (hat2n); lh[i][j]: blocks of
 *    existing i and added j (lh_rect_hat3_roundtrip), or NULL;
 *  - nscore == NULL: iscore holds all njob x njob distances (hat2), and lh
 *    is the full table (lh_full_hat3_roundtrip), or NULL.
 * On success *aln receives njob aligned rows, *order the output order (--reorder) and, with keeplength,
 * *deletelist the residues deleted from each added sequence. */
int addsingle_align( const addsingle_opts *o, const scoring *sc, int njob, char **seq,
                     hdist **iscore, double **nscore, localhom **lh,
                     char ***aln, int **order, add_gappos ***deletelist );

#endif
