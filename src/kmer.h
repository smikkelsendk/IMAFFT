/* kmer: k-mer (6-tuple) distances between unaligned sequences. */
#ifndef CMAFFT_KMER_H
#define CMAFFT_KMER_H

#include "halfmtx.h"

#include "scoring.h"

/* Upper-triangular distance matrix (see halfmtx.h) from shared 6-tuples.
 * Gaps in seq are ignored.  *nunknown counts residues outside the reduced
 * alphabet.  Progress goes to stderr, as upstream.  Rows are computed by
 * nthreads threads (parallel.h). */
hdist **kmer_distance_matrix( const scoring *sc, int nseq, char **seq, int *nunknown, int nthreads );

/* addsingle -W 6 (--addfragments --6merpair): distances of the existing
 * sequences i < norg to every other sequence: imtx (halfmtx.h, norg x
 * norg) for j < norg, nmtx[i][j-norg] for the added ones. */
void kmer_distance_add( const scoring *sc, int nseq, int norg, char **seq, hdist **imtx, double **nmtx,
                        int *nunknown, int nthreads );

/* Compact guide tree, step 1 (disttbfast with "very compact" / --large):
 * for each sequence i the nearest earlier sequence nearest[i] < i by 6-mer
 * distance and that distance mindist[i] (nearest[0] = -1).  Ties go to the
 * larger j (kmer_preferenceval).  O(nseq) memory. */
void kmer_nearest( const scoring *sc, int nseq, char **seq, double *mindist, int *nearest,
                   int *nunknown, int nthreads );

/* disttbfast's preferenceval(): a tiny tie-breaking offset, added to a
 * distance while searching and subtracted again afterwards. */
double kmer_preferenceval( int ori, int pos, int max );

#endif
