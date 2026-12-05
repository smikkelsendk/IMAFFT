/* Upper-triangular distance matrix: m[i][j-i] holds d(i,j) for j >= i. */
#ifndef CMAFFT_HALFMTX_H
#define CMAFFT_HALFMTX_H

/* Element type of the distance half-matrices.  Upstream keeps doubles
 * (8 bytes x n^2/2: 31 GB for 88000 sequences); cmafft stores floats and
 * computes in double.  The upstream-compatible build keeps doubles. */
#ifdef CMAFFT_UPSTREAM_QUIRKS
typedef double hdist;
#else
typedef float hdist;
#endif

hdist **halfmtx_alloc( int n );
void halfmtx_free( hdist **m, int n );

/* The matrix as read back from MAFFT's hat2 file (3 decimals). */
hdist **halfmtx_hat2_roundtrip( hdist **m, int n );

/* WriteHat2_part_pointer + readhat2_doublehalf_part_pointer: the
 * rectangular matrix m[i][j] (norg x nadd) written with "%#6.3f", a line
 * break after every 12th value and after each row, read back six
 * characters at a time.  Returns a new norg x nadd matrix (rows malloc'd). */
double **rectmtx_hat2_roundtrip( double **m, int norg, int nadd );

#endif
