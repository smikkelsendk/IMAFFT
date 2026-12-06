/* validate: cmafft's own input checks (see validate.h). */
#include "validate.h"

#include <ctype.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

FILE *error_stream;

void reject( const char *fmt, ... )
{
	va_list ap;
	FILE *err = error_stream ? error_stream : stderr;
	fputs( "cmafft: ", err );
	va_start( ap, fmt );
	vfprintf( err, fmt, ap );
	va_end( ap );
	fputc( '\n', err );
	fflush( err );
	exit( VALIDATE_EXIT );
}

static void *vmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	return p;
}

static const char *shown( const char *what )
{
	return strcmp( what, "-" ) ? what : "standard input";
}

/* a character for a message: itself if printable, else \xHH */
static const char *showchar( unsigned char c, char buf[8] )
{
	if( c > 0x20 && c < 0x7f ) snprintf( buf, 8, "'%c'", c );
	else snprintf( buf, 8, "\\x%02X", c );
	return buf;
}

/* at most 40 characters of a line, for a message */
static void showline( const char *p, size_t n, char out[64] )
{
	size_t i, k = 0;
	for( i=0; i<n && k<40; i++ ) out[k++] = isprint( (unsigned char)p[i] ) ? p[i] : '?';
	if( i < n ) { out[k++] = '.'; out[k++] = '.'; out[k++] = '.'; }
	out[k] = 0;
}

/* ---- FASTA ---------------------------------------------------------- */

typedef struct { const char *p; size_t n; int rec; } name_ref;

static int name_cmp( const void *a, const void *b )
{
	const name_ref *x = a, *y = b;
	size_t n = x->n < y->n ? x->n : y->n;
	int c = memcmp( x->p, y->p, n );
	if( c ) return c;
	if( x->n != y->n ) return x->n < y->n ? -1 : 1;
	return x->rec - y->rec;
}

static void end_record( const char *what, int flags, int rec, const name_ref *nm, long nchar, long nres )
{
	char name[64];
	if( rec == 0 ) return;
	showline( nm->p, nm->n, name );
	if( nchar == 0 )
		reject( "%s: sequence %d (\"%s\") is empty", shown( what ), rec, name );
	if( nres == 0 && !( flags & VF_ALIGNED ) )
		reject( "%s: sequence %d (\"%s\") has no residues, only gaps", shown( what ), rec, name );
}

int validate_fasta( const char *buf, size_t len, const char *what, int flags )
{
	size_t i = 0, cap = 64;
	int rec = 0, ndup = 0, firstdup = -1;
	long nchar = 0, nres = 0;
	name_ref *names = vmalloc( cap * sizeof *names );

	while( i < len )
	{
		size_t start = i, e = i;
		while( e < len && buf[e] != '\n' ) e++;
		if( buf[start] == '>' )
		{
			end_record( what, flags, rec, &names[rec > 0 ? rec-1 : 0], nchar, nres );
			if( (size_t)rec == cap ) { cap *= 2; names = realloc( names, cap * sizeof *names ); if( !names ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); } }
			names[rec].p = buf + start + 1;
			names[rec].n = e - start - 1;
			names[rec].rec = rec + 1;
			if( memchr( names[rec].p, 0, names[rec].n ) )
				reject( "%s: title of sequence %d contains a NUL byte", shown( what ), rec + 1 );
			rec++;
			nchar = nres = 0;
		}
		else
		{
			size_t k;
			for( k=start; k<e; k++ )
			{
				unsigned char c = (unsigned char)buf[k];
				char cb[8], name[64];
				if( c == ' ' || c == '\t' ) continue;
				if( rec == 0 )
				{
					showline( buf + start, e - start, name );
					reject( "%s: text before the first '>' title line: \"%s\"", shown( what ), name );
				}
				if( c == 0 )
				{
					showline( names[rec-1].p, names[rec-1].n, name );
					reject( "%s: sequence %d (\"%s\") contains a NUL byte", shown( what ), rec, name );
				}
				if( !( flags & VF_ANYSYMBOL ) && !isalpha( c ) && c != '-' && c != '.' && c != '*' )
				{
					showline( names[rec-1].p, names[rec-1].n, name );
					reject( "%s: sequence %d (\"%s\"), position %ld: %s is not a residue or gap "
					        "(letters, '-', '.' and '*' are allowed; see --anysymbol)",
					        shown( what ), rec, name, nchar + 1, showchar( c, cb ) );
				}
				nchar++;
				if( c != '-' && !( c == '*' && !( flags & VF_ANYSYMBOL ) ) ) nres++;
			}
		}
		i = e + 1;
	}
	end_record( what, flags, rec, &names[rec > 0 ? rec-1 : 0], nchar, nres );
	if( rec == 0 ) reject( "%s: no sequences (FASTA title lines start with '>')", shown( what ) );

	/* duplicate names: a warning only (the output keeps the input's order) */
	{
		int k;
		qsort( names, rec, sizeof *names, name_cmp );
		for( k=1; k<rec; k++ )
			if( names[k].n == names[k-1].n && !memcmp( names[k].p, names[k-1].p, names[k].n ) )
			{
				if( !ndup++ ) firstdup = k;
			}
		if( ndup )
		{
			char name[64];
			showline( names[firstdup].p, names[firstdup].n, name );
			fprintf( stderr, "cmafft: warning: %s: %d duplicate sequence name%s (e.g. \"%s\", sequences %d and %d)\n",
			         shown( what ), ndup, ndup > 1 ? "s" : "", name, names[firstdup-1].rec, names[firstdup].rec );
		}
	}
	free( names );
	return rec;
}

/* ---- numbers -------------------------------------------------------- */

/* [+-]digits[.digits][(e|E)[+-]digits] or [+-].digits[...]; *isint = no
 * fraction or exponent.  Returns 1 if s is such a number and nothing else. */
static int is_number( const char *s, int *isint )
{
	int digits = 0;
	*isint = 1;
	if( *s == '+' || *s == '-' ) s++;
	while( isdigit( (unsigned char)*s ) ) { s++; digits++; }
	if( *s == '.' )
	{
		*isint = 0;
		s++;
		while( isdigit( (unsigned char)*s ) ) { s++; digits++; }
	}
	if( !digits ) return 0;
	if( *s == 'e' || *s == 'E' )
	{
		*isint = 0;
		s++;
		if( *s == '+' || *s == '-' ) s++;
		if( !isdigit( (unsigned char)*s ) ) return 0;
		while( isdigit( (unsigned char)*s ) ) s++;
	}
	return *s == 0;
}

const char *validate_number( const char *opt, const char *s, double min, double max, int integer )
{
	int isint;
	double v;
	char range[96];

	if( min == -HUGE_VAL && max == HUGE_VAL ) range[0] = 0;
	else if( max == HUGE_VAL ) snprintf( range, sizeof range, " >= %g", min );
	else if( min == -HUGE_VAL ) snprintf( range, sizeof range, " <= %g", max );
	else snprintf( range, sizeof range, " from %g to %g", min, max );

	if( !is_number( s, &isint ) || ( integer && !isint ) )
		reject( "invalid value for %s: \"%s\" (expected %s%s)", opt, s, integer ? "an integer" : "a number", range );
	v = strtod( s, NULL );
	if( !isfinite( v ) || v < min || v > max )
		reject( "invalid value for %s: \"%s\" (expected %s%s)", opt, s, integer ? "an integer" : "a number", range );
	return s;
}

/* ---- whole files ---------------------------------------------------- */

/* the file with CR LF and CR turned into LF */
static char *slurp( const char *path, size_t *len )
{
	FILE *fp = fopen( path, "rb" );
	size_t cap = 1 << 16, n = 0, r, i, j;
	char *buf;
	if( !fp ) reject( "cannot open %s", path );
	buf = vmalloc( cap + 1 );
	while( ( r = fread( buf + n, 1, cap - n, fp ) ) > 0 )
	{
		n += r;
		if( n == cap )
		{
			cap *= 2;
			buf = realloc( buf, cap + 1 );
			if( !buf ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		}
	}
	fclose( fp );
	for( i=j=0; i<n; i++ )
	{
		if( buf[i] == '\r' )
		{
			buf[j++] = '\n';
			if( i + 1 < n && buf[i+1] == '\n' ) i++;
		}
		else buf[j++] = buf[i];
	}
	buf[j] = 0;
	*len = j;
	return buf;
}

char *validate_merge_table( const char *path )
{
	size_t len, i = 0;
	char *buf = slurp( path, &len );
	int lineno = 0, ngroups = 0;

	while( i < len )
	{
		size_t e = i, k, p;
		int nnum = 0;
		while( e < len && buf[e] != '\n' ) e++;
		lineno++;
		if( memchr( buf + i, 0, e - i ) ) reject( "%s, line %d: NUL byte", path, lineno );
		for( k=i; k<e; )
		{
			size_t t = k, m;
			char tok[64];
			if( buf[k] == ' ' || buf[k] == '\t' ) { k++; continue; }
			if( buf[k] == '#' ) break;
			while( t < e && buf[t] != ' ' && buf[t] != '\t' && buf[t] != '#' ) t++;
			showline( buf + k, t - k, tok );
			/* leading zeros are fine ("01" is 1, as atoi reads it);
			 * the value must be non-zero and fit an int */
			m = k + ( buf[k] == '-' );
			if( m == t )
				reject( "%s, line %d: \"%s\" is not a sequence number (1, 2, 3, ...; negative keeps all-gap columns)", path, lineno, tok );
			for( p=m; p<t; p++ )
				if( !isdigit( (unsigned char)buf[p] ) )
					reject( "%s, line %d: \"%s\" is not a sequence number (1, 2, 3, ...; negative keeps all-gap columns)", path, lineno, tok );
			while( m < t && buf[m] == '0' ) m++;
			if( m == t || t - m > 9 )
				reject( "%s, line %d: \"%s\" is not a sequence number (1, 2, 3, ...; negative keeps all-gap columns)", path, lineno, tok );
			nnum++;
			k = t;
		}
		if( nnum ) ngroups++;
		i = e + 1;
	}
	if( !ngroups ) reject( "%s: no groups (one line of sequence numbers per sub-alignment)", path );
	return buf;
}

/* ---- --aamatrix ------------------------------------------------------ */

/* split a line into blank-separated tokens (in place) */
static int tokens( char *line, char **tok, int max )
{
	int n = 0;
	char *p = line;
	while( *p && n < max )
	{
		while( *p == ' ' || *p == '\t' ) p++;
		if( !*p ) break;
		tok[n++] = p;
		while( *p && *p != ' ' && *p != '\t' ) p++;
		if( *p ) *p++ = 0;
	}
	return n;
}

static int is_label( const char *s )
{
	for( ; *s; s++ ) if( !isalpha( (unsigned char)*s ) && *s != '*' ) return 0;
	return 1;
}

/* numbers of a matrix-like row (an optional letter label first); -1 if a
 * token is neither */
static int row_numbers( char **tok, int n, double *val, int max )
{
	int k, cnt = 0, isint;
	for( k=0; k<n; k++ )
	{
		if( k == 0 && is_label( tok[k] ) ) continue;
		if( !is_number( tok[k], &isint ) ) return -1;
		if( cnt < max ) val[cnt] = strtod( tok[k], NULL );
		cnt++;
	}
	return cnt;
}

void validate_aamatrix( const char *text, const char *path )
{
	static const char aa[] = "ARNDCQEGHILKMFPSTWYV";
	char *copy = vmalloc( strlen( text ) + 1 ), *line, *next, *tok[1000];
	double m[20][20], val[20];
	int lineno = 0, nrow = 0, square = 1, seen[26] = { 0 }, header = 0, i, j;

	strcpy( copy, text );
	for( line=copy; *line; line=next )
	{
		int n, cnt;
		next = strchr( line, '\n' );
		if( next ) *next++ = 0; else next = line + strlen( line );
		lineno++;
		if( strlen( line ) > 998 ) reject( "%s, line %d: longer than 998 characters", path, lineno );
		if( line[0] == '#' ) continue;

		if( !header )
		{
			int nl = 0;
			char *p;
			for( p=line; *p && nl<20; p++ )
			{
				const char *q;
				if( !isalpha( (unsigned char)*p ) ) continue;
				q = strchr( aa, toupper( (unsigned char)*p ) );
				if( !q ) reject( "%s, line %d: '%c' among the first 20 letters of the header (expected the 20 amino acids %s)", path, lineno, *p, aa );
				if( seen[q-aa]++ ) reject( "%s, line %d: '%c' appears twice in the header", path, lineno, toupper( (unsigned char)*p ) );
				nl++;
			}
			if( nl < 20 ) reject( "%s, line %d: the header names %d of the 20 amino acids", path, lineno, nl );
			header = 1;
			continue;
		}

		n = tokens( line, tok, 1000 );
		if( nrow < 20 )
		{
			cnt = row_numbers( tok, n, val, 20 );
			if( cnt < 0 ) reject( "%s, line %d: not a row of numbers", path, lineno );
			if( cnt < nrow + 1 ) reject( "%s, line %d: row %d has %d number%s, needs at least %d", path, lineno, nrow + 1, cnt, cnt == 1 ? "" : "s", nrow + 1 );
			if( cnt < 20 ) square = 0;
			for( j=0; j<20 && j<cnt; j++ ) m[nrow][j] = val[j];
			nrow++;
			continue;
		}
		if( n == 1 && !strcmp( tok[0], "norescale" ) ) continue;
		if( n > 0 && !strcmp( tok[0], "frequency" ) )
		{
			double sum = 0.0;
			cnt = row_numbers( tok + 1, n - 1, val, 20 );
			if( cnt < 20 ) reject( "%s, line %d: \"frequency\" needs 20 numbers", path, lineno );
			for( j=0; j<20; j++ )
			{
				if( val[j] < 0.0 ) reject( "%s, line %d: negative frequency", path, lineno );
				sum += val[j];
			}
			if( sum <= 0.0 ) reject( "%s, line %d: the frequencies sum to 0", path, lineno );
			continue;
		}
		if( row_numbers( tok, n, val, 20 ) < 0 )
			reject( "%s, line %d: unexpected line (after the matrix only extra rows, \"norescale\" or \"frequency\" are allowed)", path, lineno );
	}
	free( copy );
	if( !header ) reject( "%s: empty matrix file", path );
	if( nrow < 20 ) reject( "%s: %d of the 20 matrix rows", path, nrow );
	if( square )
		for( i=0; i<20; i++ ) for( j=0; j<i; j++ )
			if( fabs( m[i][j] - m[j][i] ) > 1e-9 )
				reject( "%s: the matrix is not symmetric (row %d, column %d: %g; row %d, column %d: %g)", path, i+1, j+1, m[i][j], j+1, i+1, m[j][i] );
}
