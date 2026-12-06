/* merge: --merge, aligning prealigned sub-MSAs with each other.
 *
 * The table lists the sequences of each sub-MSA (1-based input numbers,
 * one sub-MSA per line).  The guide tree keeps every sub-MSA together
 * (guide_tree_cluster_constrained), merges inside a sub-MSA are skipped,
 * and refinement never splits one.  Ported from MAFFT's io.c
 * (readsubalignmentstable) and the subalignment parts of disttbfast,
 * tbfast, dvtditr and setdirection.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_MERGE_H
#define CMAFFT_MERGE_H

#include "tree.h"

typedef struct {
	int n;               /* number of sub-MSAs */
	int **groups;        /* 0-based members, -1 terminated */
	int *preservegaps;   /* a negative number in the line: keep all-gap columns
	                        (FFT-NS / L-INS stages only, as upstream) */
} merge_table;

/* Read the table as the script and readsubalignmentstable do: '\r' is a
 * line end, empty lines, lines starting with '#' and lines whose first
 * number is 0 (or not a number) are skipped, '#' ends a line, tabs are
 * spaces.  Each sequence number must be in 1..nseq and appear once.
 * text is the whole table as read once by validate_merge_table (so a
 * pipe works).  Returns 0, or -1 after printing MAFFT's message. */
int merge_table_read( const char *text, int nseq, merge_table *t );
void merge_table_free( merge_table *t );

/* After the guide tree: each sub-MSA must be aligned (equal row lengths)
 * and form one branch.  Sets mergeoralign[step] to 'n' where both sides
 * lie in one sub-MSA, else 'a'.  Returns 0, or -1 after MAFFT's message
 * (upstream's disttbfast then writes nothing and exits 0; tbfast and
 * dvtditr exit 1). */
int merge_plan( const merge_table *t, int nseq, char **seq, const guide_step *steps, char *mergeoralign );

/* The rows the progressive stage starts from: sub-MSA members keep their
 * gaps, others are ungapped; then each sub-MSA loses its all-gap columns
 * unless preservegaps (or always, with honour_preserve 0). */
void merge_rows( const merge_table *t, int nseq, char **seq, char **bseq, int honour_preserve );

/* dvtditr: skip[j][k] = 1 where side k of step j lies strictly inside a
 * sub-MSA.  topol[j][k]: the members of side k of step j, -1 terminated. */
void merge_skip_branches( const merge_table *t, int nseq, int ***topol, char (*skip)[2] );

#endif
