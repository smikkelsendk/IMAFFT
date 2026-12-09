/* Private: layout of dp_workspace, shared by dpalign.c and fftalign.c. */
#ifndef CMAFFT_DPALIGN_WS_H
#define CMAFFT_DPALIGN_WS_H

struct fft_state;
void fft_state_free( struct fft_state *f );

struct dp_workspace {
	/* pairwise (dp_align11) buffers, sized for lengths up to len1 x len2 */
	int len1, len2;
	double *w1, *w2, *match, *initverticalw, *lastverticalw, *m;
	int *mp;
	char *mseq1, *mseq2;
	int **ijp;          /* traceback, (len1+10) x (len2+10) */
	int ijp1, ijp2;
	double (*amino_dyn)[256];   /* letter-indexed copy of the dynamic matrix */

	/* profile (dp_align_profile) buffers; orlgth1/2 follow A__align's
	 * growth rule because profile reuse is disabled on every regrowth */
	struct {
		int orlgth1, orlgth2, nalpha;
		double *w1, *w2, *initverticalw, *lastverticalw, *m;
		int *mp;
		double *ogcp1, *ogcp1o, *ogcp2, *ogcp2o, *fgcp1, *fgcp1o, *fgcp2, *fgcp2o;
		double **cpmx1, **cpmx2;
		double *gapfreq1, *gapfreq2;
		double *scarr;
		int previousfirstlen, previousicyc, previousfirstmem, previouscall;
	} pf;

	/* match_reuse: repeated profile columns (see dpalign.c) */
	struct {
		int *rep, *slot, *hash;
		double *rows;
		size_t caprep, caphash, caprows;
	} mr;

	/* the vector fill of the profile DPs: every row's values and the kind
	 * of each cell, for the traceback's replay (see pf_begin) */
	struct {
		double *W, *minit;
		unsigned char *K;
		size_t capW, capK, capM;
	} pfv;

	struct fft_state *fft;   /* FFT aligner state (fftalign.c), lazily created */
};

/* helpers shared by the profile aligners (dpalign.c) */
#include "scoring.h"
void dpu_cpmx_calc_new( const scoring *sc, char **seq, double **cpmx, const double *eff, int lgth, int clus );
void dpu_gapcountf( double *freq, char **seq, int nseq, const double *eff, int lgth );
void dpu_outgapcount( double *freq, int nseq, const char *gappat, const double *eff );
void dpu_st_OpeningGapCount( double *ogcp, int clus, char **seq, const double *eff, int len );
void dpu_st_FinalGapCount( double *fgcp, int clus, char **seq, const double *eff, int len );
void dpu_new_OpeningGapCount( double *ogcp, int clus, char **seq, const double *eff, int len, const char *sgappat );
void dpu_new_FinalGapCount( double *fgcp, int clus, char **seq, const double *eff, int len, const char *egappat );
void dpu_gapireru( char *res, const char *ori, const char *gt, char gapchar );

#endif
