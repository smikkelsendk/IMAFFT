/* seqio: FASTA parsing and alignment output formats for cmafft.
 *
 * Derived from MAFFT's f2cl.c and io.c (Copyright (c) 2009 Kazutaka Katoh,
 * BSD license).  The output is byte-identical to `f2cl`.
 */
#include "seqio.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

#define NAMEMAX 254   /* f2cl keeps at most B-2 characters of a title line */
#define MAFFT_VERSION "7.526"

static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

int seqset_parse_raw( seqset *s, const char *text, size_t len )
{
	size_t i, cap = 16;
	int prev = '\n';

	s->n = 0;
	s->name = xmalloc( cap * sizeof( char * ) );
	s->seq = xmalloc( cap * sizeof( char * ) );

	/* Records start at a '>' at the beginning of a line. */
	for( i=0; i<len; )
	{
		if( !( text[i] == '>' && prev == '\n' ) )
		{
			prev = (unsigned char)text[i++];
			continue;
		}
		if( (size_t)s->n == cap )
		{
			cap *= 2;
			s->name = realloc( s->name, cap * sizeof( char * ) );
			s->seq = realloc( s->seq, cap * sizeof( char * ) );
			if( !s->name || !s->seq ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
		}
		i++; /* '>' */

		/* title: up to NAMEMAX characters, rest of the line discarded */
		{
			size_t start = i, n;
			while( i < len && text[i] != '\n' ) i++;
			n = i - start;
			if( n > NAMEMAX ) n = NAMEMAX;
			s->name[s->n] = xmalloc( n + 1 );
			memcpy( s->name[s->n], text + start, n );
			s->name[s->n][n] = 0;
			if( i < len ) i++; /* '\n' */
		}

		/* sequence: until the next '>' at a line start */
		{
			size_t start = i, n = 0;
			char *q;
			int b = '\n';
			while( i < len && !( text[i] == '>' && b == '\n' ) ) b = (unsigned char)text[i++];
			q = s->seq[s->n] = xmalloc( i - start + 1 );
			for( ; start < i; start++ )
			{
				unsigned char c = (unsigned char)text[start];
				if( c != 0x0a ) q[n++] = (char)c;
			}
			q[n] = 0;
		}
		s->n++;
		prev = '\n';
	}
	return 0;
}

/* charfilter() in io.c */
static int charfilter( char *s )
{
	char *r = s;
	for( ; *s; s++ )
	{
		if( *s == '=' || *s == '<' || *s == '>' )
		{
			fprintf( stderr, "\nCharacters '= < >' can be used only in the title lines in the --anysymbol or --text mode.\n\n" );
			return -1;
		}
		if( *s != 0x0a && *s != 0x20 && *s != 0x0d ) *r++ = *s;
	}
	*r = 0;
	return 0;
}

int seqset_parse_casepreserve( seqset *orig, const char *text, size_t len )
{
	int i;
	if( seqset_parse_raw( orig, text, len ) ) return -1;
	for( i=0; i<orig->n; i++ )
		if( charfilter( orig->seq[i] ) ) return -1;
	return 0;
}

static void count_atgc( const char *s, int *natgc, int *nchar )
{
	*natgc = *nchar = 0;
	for( ; *s; s++ )
	{
		int c = tolower( (unsigned char)*s );
		if( isalpha( c ) )
		{
			(*nchar)++;
			if( c == 'a' || c == 't' || c == 'g' || c == 'c' || c == 'u' || c == 'n' ) (*natgc)++;
		}
	}
}

char seqset_guess_type( const seqset *s )
{
	int i, atgc = 0, total = 0, a, t;
	for( i=0; i<s->n; i++ )
	{
		if( total >= 1000000 ) continue;
		count_atgc( s->seq[i], &a, &t );
		atgc += a;
		total += t;
	}
	return ( (double)atgc / total > 0.75 ) ? 'd' : 'p';
}

int seqset_parse_input( seqset *s, const char *text, size_t len, char *seqtype )
{
	int i;
	size_t k, n;

	if( seqset_parse_raw( s, text, len ) ) return -1;

	/* alphabet filter (onlyAlpha_upper/lower), before case conversion */
	for( i=0; i<s->n; i++ )
	{
		char *q = s->seq[i];
		for( k=n=0; q[k]; k++ )
		{
			unsigned char c = (unsigned char)q[k];
			if( isalpha( c ) || c == '-' || c == '*' || c == '.' ) q[n++] = (char)c;
		}
		q[n] = 0;
	}

	if( *seqtype == 0 ) *seqtype = seqset_guess_type( s );

	for( i=0; i<s->n; i++ )
	{
		char *q;
		for( q=s->seq[i]; *q; q++ )
		{
			*q = (char)( *seqtype == 'd' ? tolower( (unsigned char)*q ) : toupper( (unsigned char)*q ) );
			if( *q == '*' ) *q = '-';
		}
	}
	return 0;
}

void seqset_free( seqset *s )
{
	int i;
	for( i=0; i<s->n; i++ )
	{
		free( s->name[i] );
		free( s->seq[i] );
	}
	free( s->name );
	free( s->seq );
	s->n = 0;
	s->name = s->seq = NULL;
}


/* f2cl decides nucleotide vs. protein from the aligned output itself. */
static int looks_like_nucleotide( const seqset *s )
{
	int i, atgc = 0, total = 0;
	for( i=0; i<s->n; i++ )
	{
		int natgc = 0, nchar = 0;
		const char *p;
		if( total >= 1000000 ) continue;
		for( p=s->seq[i]; *p; p++ )
		{
			int c = tolower( (unsigned char)*p );
			if( isalpha( c ) )
			{
				nchar++;
				if( c == 'a' || c == 't' || c == 'g' || c == 'c' || c == 'u' || c == 'n' ) natgc++;
			}
		}
		atgc += natgc;
		total += nchar;
	}
	return (double)atgc / total > 0.75;
}

/* Conservation line of the clustal format (setmark_clustal in f2cl.c). */
static void clustal_marks( char *mark, char **seq, int nseq, int nlen, int nuc, int extendedalphabet )
{
	static const char *strong_p[] = { "STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW" };
	static const char *weaker_p[] = { "CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY" };
	static const char *strong_n[] = { "TU" };
	static const char *weaker_n[] = { "AG", "CT" };  /* f2cl lists "CU" but only checks two */
	const char **strong = nuc ? strong_n : strong_p;
	const char **weaker = nuc ? weaker_n : weaker_p;
	int nstrong = nuc ? 1 : 9, nweaker = nuc ? 2 : 11;
	/* residues that count as "scored" letters in f2cl's amino_n table */
	const char *scored = nuc ? "AGCTU" : "ARNDCQEGHILKMFPSTWYV";
	int i, j, k;

	for( i=0; i<nlen; i++ )
	{
		char first;
		mark[i] = ' ';
		for( j=0; j<nseq; j++ )
			if( seq[j][i] == '-' || seq[j][i] == ' ' ) break;
		if( j != nseq ) continue;

		if( extendedalphabet )
		{
			first = seq[0][i];
			for( j=0; j<nseq; j++ ) if( seq[j][i] != first ) break;
			if( j == nseq ) mark[i] = '*';
			continue;
		}

		first = (char)toupper( (unsigned char)seq[0][i] );
		if( !first || !strchr( scored, first ) ) continue;
		for( j=0; j<nseq; j++ )
			if( toupper( (unsigned char)seq[j][i] ) != first ) break;
		if( j == nseq ) { mark[i] = '*'; continue; }

		for( k=0; k<nstrong; k++ )
		{
			for( j=0; j<nseq; j++ )
				if( !strchr( strong[k], toupper( (unsigned char)seq[j][i] ) ) ) break;
			if( j == nseq ) break;
		}
		if( k < nstrong ) { mark[i] = ':'; continue; }

		for( k=0; k<nweaker; k++ )
		{
			for( j=0; j<nseq; j++ )
				if( !strchr( weaker[k], toupper( (unsigned char)seq[j][i] ) ) ) break;
			if( j == nseq ) break;
		}
		if( k < nweaker ) mark[i] = '.';
	}
	mark[nlen] = 0;
}

/* First blank-separated word of a title (tabs count as blanks). */
static const char *first_word( const char *name, char *buf, size_t bufsize )
{
	size_t n = 0;
	while( *name == ' ' || *name == '\t' ) name++;
	while( *name && *name != ' ' && *name != '\t' && n + 1 < bufsize ) buf[n++] = *name++;
	buf[n] = 0;
	return buf;
}

void write_alignment( FILE *fp, const seqset *s, const out_options *o )
{
	int i, nlenmax = 0;
	char **seq = s->seq;
	char **padded = NULL;
	char word[NAMEMAX + 1];
	int *order = NULL;

	order = xmalloc( ( s->n ? s->n : 1 ) * sizeof( int ) );
	for( i=0; i<s->n; i++ ) order[i] = o->order ? o->order[i] : i;
	for( i=0; i<s->n; i++ )
	{
		int l = (int)strlen( s->seq[i] );
		if( l > nlenmax ) nlenmax = l;
	}

	if( o->format == OUT_FASTA )
	{
		for( i=0; i<s->n; i++ )
		{
			const char *q = seq[order[i]];
			int j, l = (int)strlen( q );
			fprintf( fp, ">%s\n", s->name[order[i]] );
			if( o->linelength < 0 )
				fprintf( fp, "%s\n", q );
			else
				for( j=0; j<l; j+=o->linelength ) fprintf( fp, "%.*s\n", o->linelength, q+j );
		}
		free( order );
		return;
	}

	/* clustal and phylip: pad sequences with blanks to equal length */
	padded = xmalloc( ( s->n ? s->n : 1 ) * sizeof( char * ) );
	for( i=0; i<s->n; i++ )
	{
		int l = (int)strlen( s->seq[i] );
		padded[i] = xmalloc( nlenmax + 1 );
		memcpy( padded[i], s->seq[i], l );
		memset( padded[i] + l, ' ', nlenmax - l );
		padded[i][nlenmax] = 0;
	}

	if( o->format == OUT_CLUSTAL )
	{
		int pos, namelen = o->namelength == -1 ? 15 : o->namelength;
		char *mark = xmalloc( nlenmax + 1 );
		clustal_marks( mark, padded, s->n, nlenmax, looks_like_nucleotide( s ), o->extendedalphabet );
		if( o->comment == NULL )
			fprintf( fp, "CLUSTAL format alignment by MAFFT (v%s)\n\n", MAFFT_VERSION );
		else
			fprintf( fp, "CLUSTAL format alignment by MAFFT %s (v%s)\n\n", o->comment, MAFFT_VERSION );
		for( pos=0; pos<nlenmax; pos+=60 )
		{
			fprintf( fp, "\n" );
			for( i=0; i<s->n; i++ )
			{
				fprintf( fp, "%-*.*s ", namelen, namelen, first_word( s->name[order[i]], word, sizeof word ) );
				fprintf( fp, "%.60s\n", padded[order[i]] + pos );
			}
			fprintf( fp, "%-*.*s ", namelen, namelen, "" );
			fprintf( fp, "%.60s\n", mark + pos );
		}
		free( mark );
	}
	else /* OUT_PHYLIP */
	{
		int pos, pos2, namelen = o->namelength == -1 ? 10 : o->namelength;
		fprintf( fp, " %d %d\n", s->n, nlenmax );
		for( pos=0; pos<nlenmax; pos+=50 )
		{
			for( i=0; i<s->n; i++ )
			{
				if( pos == 0 )
					fprintf( fp, "%-*.*s", namelen, namelen, first_word( s->name[order[i]], word, sizeof word ) );
				else
					fprintf( fp, "%-*.*s", namelen, namelen, "" );
				for( pos2=pos; pos2<pos+41 && pos2<nlenmax; pos2+=10 )
					fprintf( fp, " %.10s", padded[order[i]] + pos2 );
				fprintf( fp, "\n" );
			}
			fprintf( fp, "\n" );
		}
	}

	for( i=0; i<s->n; i++ ) free( padded[i] );
	free( padded );
	free( order );
}
