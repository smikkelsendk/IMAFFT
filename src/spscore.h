/* spscore: sum-of-pairs scores of aligned sequences.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_SPSCORE_H
#define CMAFFT_SPSCORE_H

#include <stdint.h>

#include "scoring.h"

/* Score of two aligned sequences of equal length (MAFFT's naivepairscore11
 * and naivepairscorefast): columns that are gaps in both are dropped, each
 * gap run costs penal once, residue pairs score amino_dis. */
double sp_pairscore( const scoring *sc, const char *seq1, const char *seq2, int penal );

/* The same with residue masks (one bit per column, 1: not '-'), for many
 * pairs of one alignment: sp_masks_new() gives n masks of
 * sp_mask_words(len) words each, to free().  sp_pair_masked() is the
 * integer score on any 128 x 128 table whose entries with '-' are never
 * read (residue pairs only). */
int sp_mask_words( int len );
void sp_mask_build( uint64_t *m, const char *seq, int len );
uint64_t *sp_masks_new( int n, char **seq, int len );
/* masks of the rows of an alignment; NULL if their lengths differ */
uint64_t *sp_masks_aligned( int n, char **seq, int *nw );
long long sp_pair_masked( const int (*dis)[128], const char *a, const char *b, const uint64_t *ma, const uint64_t *mb, int nw, long long penal );
double sp_pairscore_masked( const scoring *sc, const char *seq1, const char *seq2, const uint64_t *m1, const uint64_t *m2, int nw, int penal );

/* Compact rows of an alignment for the all-pairs scores (residue masks,
 * residues only, residues before each word): sp_pairscore( seq[i], seq[j] )
 * with a fifth of the memory traffic.  NULL if the rows' lengths differ. */
typedef struct sp_compact sp_compact;
sp_compact *sp_compact_new( int n, char **seq );
void sp_compact_free( sp_compact *c );
double sp_pairscore_compact( const scoring *sc, const sp_compact *c, int i, int j, int penal );

/* Weighted score between two groups of aligned sequences, the first len
 * columns (MAFFT's intergroup_score, with its quirks: a gap run adds the
 * gap-row matrix entries of every gap column, and a run that reaches the
 * last column ends the pair's scan). */
double sp_intergroup_score( const scoring *sc, char **seq1, char **seq2, const double *eff1, const double *eff2,
                            int clus1, int clus2, int len );

#endif
