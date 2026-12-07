/* dpalign: dynamic-programming aligners.
 *
 * Global-state-free ports of MAFFT's group-to-group aligners.  All scratch
 * memory lives in a dp_workspace (one per thread); scoring parameters come
 * from a scoring struct and an explicit 26x26 substitution matrix (the
 * "dynamic matrix", n_dis_consweight_multi unless position-specific).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#ifndef CMAFFT_DPALIGN_H
#define CMAFFT_DPALIGN_H

#include <stddef.h>
#include "scoring.h"

typedef struct dp_workspace dp_workspace;

dp_workspace *dp_workspace_new( void );
void dp_workspace_free( dp_workspace *ws );
/* Free the traceback matrix if it is larger than limit bytes (it only
 * caches an allocation; its contents are not used across calls).  For
 * per-thread workspaces in parallel trees, so that memory follows the
 * steps that run rather than the largest step each thread has seen. */
void dp_workspace_trim( dp_workspace *ws, size_t limit );

/* Global alignment of two single sequences (MAFFT's G__align11).
 * seq1/seq2 are overwritten with the aligned strings; both buffers must hold
 * alloclen characters.  headgp/tailgp: score terminal gaps (1) or not (0).
 * Returns the alignment score. */
double dp_align11( dp_workspace *ws, const scoring *sc, double dyn[26][26],
                   char *seq1, char *seq2, int alloclen, int headgp, int tailgp, char gapchar );

/* --unalignlevel in the refinement (partA__align_variousdist): every pair
 * of sequences across the two groups belongs to a distance class with its
 * own matrix.  The match score of two columns is the sum over the classes
 * of the class profiles (weights eff1s/eff2s) through the class matrix,
 * minus the pairs counted in a class that is not theirs. */
typedef struct {
	int nclass;                 /* maxdistclass */
	double (*mats)[26][26];     /* the matrix of each class */
	double **eff1s, **eff2s;    /* [class][member]: the member's weight if it has a
	                               pair in that class, else 0 */
	int **which;                /* [i][j]: class of the pair */
} dp_various;

/* Arguments of the profile aligner beyond the two groups. */
typedef struct {
	double (*dyn)[26];      /* substitution matrix by residue code */
	int penalty, penalty_ex;/* gap open / extension (scaled, as sc->penalty) */
	int headgp, tailgp;     /* score terminal gaps */
	char gapchar;
	int legacygapcost;      /* --leavegappyregion */
	/* terminal gap patterns of the groups (FFT segments); NULL if unused */
	char *sgap1, *sgap2, *egap1, *egap2;
	/* profile cache along a guide tree: profiles of the two children and
	 * the slot for the merged profile (MAFFT's cpmxhist); NULL if unused */
	double ***cpmxchild0, ***cpmxchild1, ***cpmxresult;
	double orieff1, orieff2;
	/* profile reuse between consecutive calls that add one sequence to the
	 * same first group (progressive steps along a chain) */
	int firstmem, calledbyfulltreebase, allow_reuse;
	int cache_ok;           /* 0 if the matrix varies per merge */
	/* pairwise constraints (A__align with constraint != 0): bonus matrix
	 * added to the match scores, imp[i][j] for column i of group 1 and
	 * column j of group 2 (rows up to lgth1 are read, as upstream); the
	 * bonus along the chosen path is returned through impmatch */
	double **imp;
	double *impmatch;
	/* dp_align_profile_part only, optional: imp[r][c] is +0.0 for c outside
	 * [implo[r], imphi[r]] (lh_fill_imp_tracked), so those are not read */
	const int *implo, *imphi;
	/* if set: give up (return 0.0, sequences unchanged) once *cancel !=
	 * cancel_ver, checked every 32 rows; for speculative refinement trials
	 * that became stale.  Only without warp. */
	const int *cancel;
	int cancel_ver;
	/* dp_align_profile_part only: class matrices (NULL: dyn for all pairs) */
	const dp_various *various;
} dp_profile_args;

void dp_profile_args_default( dp_profile_args *a, const scoring *sc, double dyn[26][26] );

/* Profile-profile alignment of groups seq1[0..icyc) and seq2[0..jcyc) with
 * weights eff1/eff2 (each summing to 1); MAFFT's A__align without
 * constraints.  Sequences are rewritten in place (alloclen per buffer).
 * Returns the score. */
double dp_align_profile( dp_workspace *ws, const scoring *sc, const dp_profile_args *a,
                         char **seq1, char **seq2, double *eff1, double *eff2,
                         int icyc, int jcyc, int alloclen );

/* Arguments of the FFT-anchored aligner. */
typedef struct {
	double (*dyn)[26];
	int outgap;             /* score terminal gaps at the group ends */
	int fftscore;           /* protein signal from polarity/volume (1) */
	int legacygapcost;
	int kobetsubunkatsu;    /* no FFT: cut at the given segment centres (dvtditr) */
	int fftkeika;
	int memsave;            /* segments with the linear-memory aligner (alg 'M') */
	char gapchar;           /* gap written by the aligner ('=' for --add); 0 = '-' */
	/* optional: stop early (leaving the groups half aligned) once
	 * *cancel != cancel_ver; for speculative work that became useless */
	const int *cancel;
	int cancel_ver;
	const dp_various *various;   /* dp_falign_localhom: see dp_various */
	const int *implo, *imphi;    /* dp_falign_localhom: see dp_profile_args */
} dp_fft_args;

/* FFT-anchored group alignment (MAFFT's Falign, algorithm 'A').  *fftlog
 * receives the number of anchors used.  Returns the summed score. */
double dp_falign( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                  char **seq1, char **seq2, double *eff1, double *eff2,
                  int clus1, int clus2, int alloclen, int *fftlog );

/* FFT-anchored alignment with constraints (MAFFT's Falign_localhom, segment
 * mode only): the groups are cut at conserved blocks and every segment is
 * aligned with dp_align_profile_part; imp is the bonus matrix of the whole
 * groups and *totalimpmatch receives the bonus along the result.  ws must
 * not be shared with the other aligners (upstream keeps separate buffers). */
double dp_falign_localhom( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                           char **seq1, char **seq2, double *eff1, double *eff2,
                           int clus1, int clus2, int alloclen, double **imp, double *totalimpmatch );

/* Linear-memory profile alignment (MAFFT's MSalignmm), used for very long
 * sequences.  Same arguments as dp_align_profile (reuse is not used). */
double dp_align_profile_memsave( const scoring *sc, const dp_profile_args *a, char **seq1, char **seq2,
                                 double *eff1, double *eff2, int icyc, int jcyc, int alloclen );

/* FFT-anchored alignment for very long sequences (Falign_udpari_long):
 * more candidate offsets, a 4-channel nucleotide signal, and segments
 * aligned with dp_align_profile_memsave. */
double dp_falign_long( dp_workspace *ws, const scoring *sc, const dp_fft_args *fa,
                       char **seq1, char **seq2, double *eff1, double *eff2,
                       int clus1, int clus2, int alloclen, int *fftlog );

/* Segment aligner of the constrained refinement (MAFFT's partA__align):
 * profile alignment with terminal gaps scored, no extension penalty, and
 * the bonus imp[start1+gapmap1[i]][start2+gapmap2[j]] (coordinates of the
 * whole alignment) added to every cell.  Uses a->dyn, penalty, gapchar,
 * legacygapcost and the terminal gap patterns.  The bonus along the path
 * is returned through *impmatch. */
double dp_align_profile_part( dp_workspace *ws, const scoring *sc, const dp_profile_args *a,
                              char **seq1, char **seq2, double *eff1, double *eff2, int icyc, int jcyc, int alloclen,
                              double **imp, double *impmatch, int start1, int start2,
                              const int *gapmap1, const int *gapmap2 );

/* Free a profile-cache entry produced through cpmxresult. */
void dp_profile_cache_free( double **entry );

#endif
