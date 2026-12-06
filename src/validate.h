/* validate: cmafft's own input checks (not in upstream MAFFT).
 *
 * Upstream accepts some malformed input without a word: text before the
 * first title, digits and punctuation inside sequences (dropped), empty
 * records, junk lines in a --merge table, short or garbled --aamatrix
 * files.  cmafft refuses these up front.  Input that passes is handed to
 * the unchanged, upstream-identical code paths.
 *
 * Every refusal prints "imafft: <file>: <reason>" and exits with status
 * VALIDATE_EXIT (2), so tests can tell a deliberate refusal from an
 * upstream-compatible failure (status 1).
 */
#ifndef CMAFFT_VALIDATE_H
#define CMAFFT_VALIDATE_H

#include <stddef.h>
#include <stdio.h>

#define VALIDATE_EXIT 2

/* flags for validate_fasta */
#define VF_ANYSYMBOL   1   /* --anysymbol: any symbol but NUL is a residue */
#define VF_ALIGNED     2   /* rows of an existing alignment: all-gap rows are fine */

/* Where fatal messages go (default stderr).  --quiet points it at the
 * real stderr while progress output goes to a temporary file. */
extern FILE *error_stream;

/* Print "imafft: <message>" and exit with VALIDATE_EXIT. */
void reject( const char *fmt, ... )
#ifdef __GNUC__
	__attribute__(( format( printf, 1, 2 ), noreturn ))
#endif
	;

/* FASTA text as cmafft reads it (CR already turned into LF).  Refuses
 * (exits) on: no record; non-blank text before the first '>' line; a NUL
 * byte; a record without any sequence character; a record without a
 * residue (unless VF_ALIGNED); a character that is not a letter, '-', '.',
 * '*' or blank (unless VF_ANYSYMBOL).  Warns about duplicate names.
 * Returns the number of records. */
int validate_fasta( const char *buf, size_t len, const char *what, int flags );

/* --merge table: blank lines and lines starting with '#' are skipped;
 * every other line holds sequence numbers (non-zero integers, a negative
 * one keeps all-gap columns), optionally followed by a '#' comment.
 * Returns the table's text (CR turned into LF), for merge_table_read: the
 * file is read only once, so it can be a pipe. */
char *validate_merge_table( const char *path );

/* --aamatrix text (after read_aamtx: CR -> LF, no empty lines): a header
 * whose first 20 letters are the 20 amino acids, 20 rows of numbers
 * (lower triangle or square; a square matrix must be symmetric), then
 * optional extra rows, "norescale" or "frequency" with 20 numbers. */
void validate_aamatrix( const char *text, const char *path );

/* Strict number for an option value: [+-]digits[.digits][e[+-]digits],
 * within [min, max]; integer = 1 refuses a fraction or exponent.
 * Returns s unchanged (the option keeps its text, as upstream). */
const char *validate_number( const char *opt, const char *s, double min, double max, int integer );

#endif
