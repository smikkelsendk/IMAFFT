/* tree: guide trees and sequence weights. */
#ifndef CMAFFT_TREE_H
#define CMAFFT_TREE_H

#include "halfmtx.h"

/* One merge step of a guide tree with n leaves (n-1 steps, the last is the
 * root).  Side k (0 or 1) is either a leaf (child[k] == -1) or the result of
 * an earlier step child[k]; member[k] is the smallest sequence index in it. */
typedef struct {
	int member[2];
	int child[2];
	double len[2];          /* branch lengths */
	double distfromtip;
} guide_step;

/* Cluster the upper-triangular distance matrix dist (modified in place)
 * with MAFFT's mixed linkage:
 *   d(new, x) = min(d0, d1) * (1 - sueff) + (d0 + d1) * sueff / 2
 * (sueff 0 = single linkage, 1 = average of the two).  steps has n-1 entries. */
int guide_tree_cluster( int n, hdist **dist, double sueff, int efffree, int treestr, guide_step *steps );
/* The same with nthreads threads (same tree for every thread count). */
int guide_tree_cluster_mt( int n, hdist **dist, double sueff, int efffree, int treestr, guide_step *steps, int nthreads );
/* Returns -1 where upstream reads out of range (no distance below its 999.9
 * sentinel at the first merge) or, with efffree (rows freed as clusters are
 * merged, as tbfast, addsingle, splittbfast and some disttbfast calls do),
 * dereferences a freed row: upstream crashes there, so callers exit 1.
 * With treestr (the *_treeout variants, which build a Newick string per
 * cluster: dvtditr and addsingle always, tbfast/disttbfast with -t) it is
 * also -1 when a stale merge names a cluster already merged away, whose
 * string upstream has set to NULL (strlen crash). */
#define GUIDE_TREE_CRASH "\nThe guide tree cannot be built from these distances (upstream MAFFT crashes here).\n"


/* guide_tree_cluster() with groups that must stay monophyletic (--merge;
 * fixed_supg_double_realloc_nobk_halfmtx_treeout_constrained and its
 * full-matrix twin in MAFFT).  Distances between a group member and a
 * non-member below the group's largest internal distance are raised to it;
 * a join that would split a group is refused and the next closest pair
 * tried.  groups: ngroup disjoint, -1 terminated lists.  Branch lengths
 * are clamped at 0.  Returns -1 (with MAFFT's message) if no join is
 * possible. */
int guide_tree_cluster_constrained( int n, hdist **dist, double sueff, int ngroup, int *const *groups,
                                    guide_step *steps );

/* Guide tree from nearest earlier neighbours (compacttreegivendist +
 * reformattree with YOUNGER0TREE in MAFFT): leaf i (i >= 2) joins the
 * subtree around nearest[i] at height mindist[i]/2.  O(n) memory. */
void guide_tree_compact( int n, const double *mindist, const int *nearest, guide_step *steps );

/* The tree in Newick format as MAFFT writes it to infile.tree (--treeout):
 * labels "\n<i+1>_<title>\n" with the title filtered like MAFFT's
 * (at most 254 characters, [A-Za-z0-9/=-{}] kept, others '_', up to a
 * "_oe_" marker dropped), branch lengths "%7.5f", ";\n" at the end.
 * titles are the title lines without '>'.  NULL for n < 2.  Call before
 * guide_tree_weights(), which changes negative branch lengths. */
char *guide_tree_newick( int n, const guide_step *steps, char *const *titles );

/* Leaves in tree order (left subtree first), as written to MAFFT's 'order'. */
void guide_tree_leaf_order( int n, const guide_step *steps, int *order );

/* Sequence weights from branch lengths (counteff_simple in MAFFT): each leaf
 * collects the length of every branch above it, halved per level, plus
 * 0.001; normalised to sum 1.  Negative branch lengths are set to 0. */
void guide_tree_weights( int n, guide_step *steps, double *weight );

/* Members of every step: members[k] is a -1 terminated list (side 0 first,
 * then side 1).  Free with guide_tree_members_free(). */
int **guide_tree_members( int n, const guide_step *steps );
/* The list of one step from the lists of its children (mem[child]). */
int *guide_step_members( const guide_step *st, int **mem );
void guide_tree_members_free( int n, int **members );

#endif
