/* refine: iterative refinement of an alignment (FFT-NS-i, NW-NS-i).
 *
 * Replaces MAFFT's dndpre (distances from the alignment) and dvtditr /
 * TreeDependentIteration (tree-dependent restricted partitioning).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_REFINE_H
#define CMAFFT_REFINE_H

#include "halfmtx.h"

#include "scoring.h"
#include "localhom.h"
#include "merge.h"

typedef struct {
	int niter;              /* -I: maximum number of iterations */
	double sueff;           /* -X: linkage mix of the guide tree */
	double minimumweight;   /* -W: lower bound of a sequence weight */
	int unweighted;         /* -u: all weights 1 */
	int legacygapcost;      /* -L */
	int nevermemsave;       /* -N */
	int constraint;         /* -l: pairwise constraints (L/G/E-INS-i) */
	double fastathreshold;  /* -l value, weight of the constraints */
	int nadd;               /* -K: the last nadd sequences were added (--add);
	                           branches that would split the others are skipped */
	int bunkatsu;           /* 0 (-B): no conserved-block segments */
	int nthreads;           /* trials run speculatively in parallel (parallel.h);
	                           output does not depend on it */
	char *const *treenames; /* titles; with newick != NULL, *newick receives */
	char **newick;          /* dvtditr's guide tree (it always writes infile.tree) */
	const merge_table *merge; /* -H (--merge): the tree keeps each sub-MSA together
	                           and branches inside one are skipped; or NULL */
	double specificity;     /* -s (--unalignlevel): pairs across the split are scored
	                           with matrices by distance class (constraints only) */
} refine_opts;

void refine_opts_default( refine_opts *o );

/* dndpre: distances between the aligned sequences,
 *   maxdist * ( 1 - score(i,j) / min( score(i,i), score(j,j) ) ),
 * rounded to three decimals as upstream's hat2 file does.  Returns an
 * upper-triangular matrix (halfmtx.h).  Rows are computed by nthreads
 * threads (parallel.h). */
hdist **refine_distance_matrix( const scoring *sc, int nseq, char **aln, int maxdist, int nthreads );

/* The same with dndpre -Z (naive): pair scores without gap penalties. */
hdist **refine_distance_matrix_ex( const scoring *sc, int nseq, char **aln, int maxdist, int naive, int nthreads );

/* dvtditr: refine the alignment aln (nseq rows of equal length) along a
 * guide tree built from dist (consumed).  With o->constraint, lh holds the
 * pairwise blocks as dvtditr reads them from hat3 (its importances are
 * recomputed here).  On return *out holds nseq malloc'd rows and *order
 * the leaf order of the guide tree. */
void refine_alignment( const refine_opts *o, const scoring *sc, int nseq, char **aln, hdist **dist,
                       localhom **lh, char ***out, int **order );

#endif
