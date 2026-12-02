#include "halfmtx.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

double **halfmtx_alloc( int n )
{
	int i;
	double **m = calloc( (size_t)n + 1, sizeof( double * ) );
	if( !m ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
	{
		m[i] = calloc( (size_t)( n - i ), sizeof( double ) );
		if( !m[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	}
	return m;
}

void halfmtx_free( double **m, int n )
{
	int i;
	if( !m ) return;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

/* WriteFloatHat2_pointer_halfmtx + readhat2_pointer: values are written
 * with "%#6.3f", twelve per line and a line break after each row, and read
 * back six characters at a time (input_new), so a value wider than six
 * characters shifts the ones after it, as upstream. */
double **halfmtx_hat2_roundtrip( double **m, int n )
{
#ifndef CMAFFT_UPSTREAM_QUIRKS
	{
		/* the values themselves: upstream's text has 3 decimals, and a
		 * value of 100 or more shifts every value read after it */
		double **c = halfmtx_alloc( n );
		int i, j;
		for( i=0; i<n; i++ ) for( j=0; j<n-i; j++ ) c[i][j] = m[i][j];
		return c;
	}
#endif
	double **r = halfmtx_alloc( n );
	size_t cap = 1024, len = 0, pos = 0;
	char *text = malloc( cap ), buf[64];
	int i, j, k;

	if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<n; i++ )
		for( j=i+1; j<n; j++ )
		{
			int w = snprintf( buf, sizeof buf, "%#6.3f", m[i][j-i] ), ijsa = j-i;
			if( ijsa % 12 == 0 || ijsa == n-i-1 ) buf[w++] = '\n';
			if( len + w + 1 > cap )
			{
				cap = 2 * ( len + w + 1 );
				text = realloc( text, cap );
				if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			memcpy( text + len, buf, w );
			len += w;
		}
	for( i=0; i<n-1; i++ )
		for( j=i+1; j<n; j++ )
		{
			if( pos < len && text[pos] == '\n' ) pos++;
			for( k=0; k<6; k++ ) buf[k] = pos < len ? text[pos++] : 0;
			buf[6] = 0;
			r[i][j-i] = atof( buf );
		}
	free( text );
	return r;
}

double **rectmtx_hat2_roundtrip( double **m, int norg, int nadd )
{
#ifndef CMAFFT_UPSTREAM_QUIRKS
	{
		/* the values themselves (see halfmtx_hat2_roundtrip) */
		double **c = malloc( ( norg > 0 ? norg : 1 ) * sizeof( double * ) );
		int i, j;
		if( !c ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		for( i=0; i<norg; i++ )
		{
			c[i] = calloc( nadd > 0 ? nadd : 1, sizeof( double ) );
			if( !c[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			for( j=0; j<nadd; j++ ) c[i][j] = m[i][j];
		}
		return c;
	}
#endif
	double **r = malloc( ( norg > 0 ? norg : 1 ) * sizeof( double * ) );
	size_t cap = 1024, len = 0, pos = 0;
	char *text = malloc( cap ), buf[64];
	int i, j, k;

	if( !text || !r ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
	for( i=0; i<norg; i++ )
		for( j=0; j<nadd; j++ )
		{
			int w = snprintf( buf, sizeof buf, "%#6.3f", m[i][j] );
			if( (j+1) % 12 == 0 || j == nadd-1 ) buf[w++] = '\n';
			if( len + w + 1 > cap )
			{
				cap = 2 * ( len + w + 1 );
				text = realloc( text, cap );
				if( !text ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
			}
			memcpy( text + len, buf, w );
			len += w;
		}
	for( i=0; i<norg; i++ )
	{
		r[i] = calloc( nadd > 0 ? nadd : 1, sizeof( double ) );
		if( !r[i] ) { fprintf( stderr, "cmafft: out of memory\n" ); exit( 1 ); }
		for( j=0; j<nadd; j++ )
		{
			if( pos < len && text[pos] == '\n' ) pos++;
			for( k=0; k<6; k++ ) buf[k] = pos < len ? text[pos++] : 0;
			buf[6] = 0;
			r[i][j] = atof( buf );
		}
	}
	free( text );
	return r;
}
