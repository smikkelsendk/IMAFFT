/* tbfast: progressive alignment with pairwise constraints
 * (L-INS-1/i, G-INS-1/i, E-INS-1/i).
 *
 * Replaces MAFFT's tbfast with its in-process pairlocalalign stage.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_TBFAST_H
#define CMAFFT_TBFAST_H

#include "halfmtx.h"

#include "scoring.h"
#include "pairwise.h"
#include "localhom.h"
#include "add.h"
#include "merge.h"

typedef struct {
	pairwise_opts pair;     /* the pairwise stage (between the '_' markers) */
	int outgap;             /* score terminal gaps (0 with -O) */
	int unweighted;         /* -u */
	double sueff;           /* -X */
	double minimumweight;   /* -W */
	double fastathreshold;  /* -l (constraint weight); constraints off below 0.0001 */
	int legacygapcost;      /* -L */
	int outputhat23;        /* -+ N: N > 0 if dvtditr follows (keep its inputs) */
	int nthreads;           /* -C: threads for the tree (parallel.h); output does not depend on it */
	char *const *treenames; /* --treeout (-t): titles of the sequences; */
	char **newick;          /* then *newick receives the last guide tree (infile.tree) */
	int noalign;            /* -T (--retree 0): stop after the guide tree; *aln = NULL */
	int nadd;               /* -I (--add): the last nadd sequences are added to the
	                           existing alignment of the others (serial merge) */
	int keeplength;         /* -Y (--keeplength): drop the columns only the added
	                           sequences have */
	int addprofile;         /* with nadd: the added sequences are an alignment
	                           merged as one group (--addprofile; -K clears it) */
	const merge_table *merge; /* -H (--merge): sub-MSAs kept intact, or NULL */
	double specificity;     /* -s (--unalignlevel): each merge scores with a matrix
	                           lowered by its height in the tree (no profile cache) */
} tbfast_opts;

void tbfast_opts_default( tbfast_opts *o );

/* Align the nseq (ungapped) sequences.  scpair is the scoring of the
 * pairwise stage, sc that of the progressive stage.  On success returns 0
 * and sets *aln (nseq malloc'd rows) and *order (leaf order of the guide
 * tree).  With outputhat23, *hat2 receives the distances and *hat3 the
 * constraint table as dvtditr would read them from the hat2/hat3 files;
 * otherwise both are set to NULL.  With nadd and keeplength, *deletelist
 * (if deletelist is not NULL) receives the residues deleted from each added
 * sequence (add.h); otherwise it is set to NULL.  With nadd, seq[0..nseq-nadd)
 * must be aligned; their all-gap columns are removed in place (as upstream). */
int tbfast_align( const tbfast_opts *o, const scoring *scpair, const scoring *sc, int nseq, char **seq,
                  char ***aln, int **order, hdist ***hat2, localhom ***hat3, add_gappos ***deletelist );

#endif
