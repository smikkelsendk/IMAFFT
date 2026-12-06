/* alphabet: --anysymbol / --preservecase (upstream replaceu.c, restoreu.c).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "alphabet.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* countATGC() over the first ~1e6 letters, as getnumlen_casepreserve */
static char detect_seqtype( const seqset *s )
{
	int i, atgc = 0, total = 0;
	for( i=0; i<s->n; i++ )
	{
		const char *p;
		int nchar = 0;
		if( total >= 1000000 ) continue;
		for( p=s->seq[i]; *p; p++ )
		{
			int c = tolower( (unsigned char)*p );
			if( isalpha( c ) )
			{
				nchar++;
				if( c == 'a' || c == 't' || c == 'g' || c == 'c' || c == 'u' || c == 'n' ) atgc++;
			}
		}
		total += nchar;
	}
	return (double)atgc / total > 0.75 ? 'd' : 'p';
}

char *anysymbol_replace( const seqset *orig, char seqtype, size_t *outlen )
{
	const char *usual;
	char unknown, *out, *q;
	size_t cap = 0;
	int i;

	if( seqtype != 'd' && seqtype != 'p' ) seqtype = detect_seqtype( orig );
	if( seqtype == 'p' ) { usual = "ARNDCQEGHILKMFPSTWYVarndcqeghilkmfpstwyv-."; unknown = 'X'; }
	else                 { usual = "ATGCUatgcuBDHKMNRSVWYXbdhkmnrsvwyx-"; unknown = 'n'; }

	for( i=0; i<orig->n; i++ ) cap += strlen( orig->name[i] ) + strlen( orig->seq[i] ) + 32;
	q = out = xmalloc( cap + 1 );
	for( i=0; i<orig->n; i++ )
	{
		const char *p;
		q += sprintf( q, ">_os_%d_oe_%s\n", i, orig->name[i] );
		for( p=orig->seq[i]; *p; p++ )
		{
			if( !strchr( usual, *p ) ) *q++ = unknown;
			else *q++ = (char)( seqtype == 'p' ? toupper( (unsigned char)*p ) : tolower( (unsigned char)*p ) );
		}
		*q++ = '\n';
	}
	*q = 0;
	*outlen = q - out;
	return out;
}

int anysymbol_restore( seqset *aln, const seqset *orig, add_gappos **deletelist )
{
	int i, ndl = 0;
	if( aln->n != orig->n ) return -1;
	if( deletelist ) while( deletelist[ndl] ) ndl++;
	for( i=0; i<aln->n; i++ )
	{
		char *a, *e, *o, *kept = NULL;
		char *name = aln->name[i], *os, *oe;
		int dli = i - ( aln->n - ndl ), oripos;

		/* the original record is the one numbered in "_os_<i>_oe_" (the
		 * alignment may be reordered, e.g. by splittbfast) */
		os = strstr( name, "_os_" );
		oe = strstr( name, "_oe_" );
		if( !os || !oe ) return -1;
		oripos = atoi( os + 4 );
		if( oripos < 0 || oripos >= orig->n ) return -1;
		o = orig->seq[oripos];

		if( dli >= 0 && deletelist[dli][0].pos != -1 )
		{
			/* gappick_samestring, '-' over the deleted residues, gappick again */
			char *p, *q;
			int k, pos, l;
			kept = malloc( strlen( o ) + 1 );
			if( !kept ) return -1;
			for( p=o, q=kept; *p; p++ ) if( *p != '-' ) *q++ = *p;
			*q = 0;
			for( k=0; deletelist[dli][k].pos != -1; k++ )
				for( pos=deletelist[dli][k].pos, l=deletelist[dli][k].len; l--; pos++ ) kept[pos] = '-';
			o = kept;
		}
		/* fillorichar(), with gappick_samestring() on the original */
		for( a=aln->seq[i]; *a; a++ )
		{
			if( *a == '-' ) continue;
			while( *o == '-' ) o++;
			if( !*o ) { free( kept ); return -1; }
			*a = *o++;
		}
		while( *o == '-' ) o++;
		if( *o ) { free( kept ); return -1; }   /* o may point into kept */
		free( kept );

		/* title: drop "_os_<i>_oe_"; the rest must start like the original */
		e = oe + 4;
		memmove( os, e, strlen( e ) + 1 );
		if( strncmp( os, orig->name[oripos], 10 ) ) return -1;
	}
	return 0;
}
