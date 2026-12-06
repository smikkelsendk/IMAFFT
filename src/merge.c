/* merge: --merge (see merge.h).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "merge.h"
#include "add.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

/* the numbers of one line, as countspace/readasubalignment read them:
 * a token starts after a space; '\n' or '#' at a token start ends the
 * line; atoi() of the token (so "3,4" is 3).  Returns the count, or -1
 * on a 0 (format error). */
static int parse_line( char *s, int *out )
{
	int v = 0;
	char status = 's', *pt;
	for( pt=s; *pt; pt++ ) if( *pt == '\t' ) *pt = ' ';
	for( pt=s; *pt; pt++ )
	{
		if( *pt == ' ' ) { status = 's'; continue; }
		if( status == 's' )
		{
			if( *pt == '\n' || *pt == '#' ) break;
			status = 'n';
			if( atoi( pt ) == 0 ) return -1;
			if( out ) out[v] = atoi( pt );
			v++;
		}
	}
	return v;
}

int merge_table_read( const char *text, int nseq, merge_table *t )
{
	size_t n = strlen( text ), r;
	char *buf = xcalloc( n + 2, 1 ), *line, *end;
	int *seen, ng = 0;

	memset( t, 0, sizeof *t );
	memcpy( buf, text, n );
	/* tr "\r" "\n" | grep -v "^$": every line ends with '\n' */
	for( r=0; r<n; r++ ) if( buf[r] == '\r' ) buf[r] = '\n';
	buf[n++] = '\n';
	buf[n] = 0;

	t->groups = xcalloc( 1, sizeof( int * ) );
	t->preservegaps = xcalloc( 1, sizeof( int ) );
	seen = xcalloc( nseq, sizeof( int ) );
	for( line=buf; *line; line=end+1 )
	{
		int cnt, *g, j;
		end = strchr( line, '\n' );
		*end = 0;
		if( line[0] == 0 || line[0] == '#' || atoi( line ) == 0 ) continue;
		cnt = parse_line( line, NULL );
		if( cnt < 0 )
		{
			fprintf( stderr, "Format error? Sequences should be specified as 1, 2, 3...\n" );
			goto fail;
		}
		g = xcalloc( cnt + 1, sizeof( int ) );
		parse_line( line, g );
		t->groups = realloc( t->groups, ( ng + 1 ) * sizeof( int * ) );
		t->preservegaps = realloc( t->preservegaps, ( ng + 1 ) * sizeof( int ) );
		if( !t->groups || !t->preservegaps ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
		t->groups[ng] = g;
		t->preservegaps[ng] = 0;
		ng++;
		t->n = ng;
		for( j=0; j<cnt; j++ )
		{
			if( g[j] < 0 ) { t->preservegaps[ng-1] = 1; g[j] = -g[j]; }
			g[j] -= 1;
			if( g[j] >= nseq )
			{
				fprintf( stderr, "Sequence %d does not exist in the input sequence file.\n", g[j]+1 );
				goto fail;
			}
			if( seen[g[j]] )
			{
				fprintf( stderr, "\nSequence %d appears in different groups.\n", g[j]+1 );
				fprintf( stderr, "Hierarchical grouping is not supported.\n\n" );
				goto fail;
			}
			seen[g[j]] = 1;
		}
		g[cnt] = -1;
	}
	free( seen );
	free( buf );
	fprintf( stderr, "nsubalignments = %d\n", ng );
	return 0;

fail:
	free( seen );
	free( buf );
	merge_table_free( t );
	return -1;
}

void merge_table_free( merge_table *t )
{
	int i;
	if( t->groups ) for( i=0; i<t->n; i++ ) free( t->groups[i] );
	free( t->groups );
	free( t->preservegaps );
	memset( t, 0, sizeof *t );
}

/* samemember(): the same set */
static int same_set( const int *mem, const int *cand, const int *ingroup, int gsize )
{
	int n = 0;
	for( ; *mem>-1; mem++ ) { if( !ingroup[*mem] ) return 0; n++; }
	(void)cand;
	return n == gsize;
}

int merge_plan( const merge_table *t, int nseq, char **seq, const guide_step *steps, char *mergeoralign )
{
	int **members = guide_tree_members( nseq, steps );
	int *ingroup = xcalloc( nseq, sizeof( int ) );
	int i, j, rc = 0;

	for( j=0; j<nseq-1; j++ ) mergeoralign[j] = 'a';
	for( i=0; i<t->n && rc == 0; i++ )
	{
		const int *g = t->groups[i];
		size_t alignmentlength = strlen( seq[g[0]] );
		int gsize = 0, found = 0;

		fprintf( stderr, "Checking subalignment %d:\n", i+1 );
		for( j=0; g[j]!=-1; j++ )
		{
			if( strlen( seq[g[j]] ) != alignmentlength )
			{
				fprintf( stderr, "\n" );
				fprintf( stderr, "###############################################################################\n" );
				fprintf( stderr, "# ERROR!\n" );
				fprintf( stderr, "# Subalignment %d must be aligned.\n", i+1 );
				fprintf( stderr, "# Please check the alignment lengths of following sequences.\n" );
				fprintf( stderr, "###############################################################################\n" );
				rc = -1;
				break;
			}
			ingroup[g[j]] = 1;
			gsize++;
		}
		if( rc ) break;

		/* both sides inside the group: no merge (includemember) */
		for( j=0; j<nseq-1; j++ )
		{
			const int *m;
			int in0 = 1, in1 = 1;
			int child0 = steps[j].child[0], child1 = steps[j].child[1];
			int leaf0[2] = { steps[j].member[0], -1 }, leaf1[2] = { steps[j].member[1], -1 };
			const int *m0 = child0 == -1 ? leaf0 : members[child0];
			const int *m1 = child1 == -1 ? leaf1 : members[child1];
			for( m=m0; *m>-1; m++ ) if( !ingroup[*m] ) { in0 = 0; break; }
			for( m=m1; *m>-1; m++ ) if( !ingroup[*m] ) { in1 = 0; break; }
			if( in0 && in1 ) mergeoralign[j] = 'n';
			if( !found && ( same_set( m0, g, ingroup, gsize ) || same_set( m1, g, ingroup, gsize ) ) ) found = 1;
		}
		if( !found )
		{
			fprintf( stderr, "\n" );
			fprintf( stderr, "###############################################################################\n" );
			fprintf( stderr, "# ERROR!\n" );
			fprintf( stderr, "# Subalignment %d does not seem to form a monophyletic cluster\n", i+1 );
			fprintf( stderr, "# in the guide tree internally computed.\n" );
			fprintf( stderr, "############################################################################### \n" );
			rc = -1;
		}
		else
			fprintf( stderr, " -> OK\n" );
		for( j=0; g[j]!=-1; j++ ) ingroup[g[j]] = 0;
	}
	free( ingroup );
	guide_tree_members_free( nseq, members );
	return rc;
}

void merge_rows( const merge_table *t, int nseq, char **seq, char **bseq, int honour_preserve )
{
	int *insub = xcalloc( nseq, sizeof( int ) );
	char **rows;
	int i, j, maxmem = 1;

	for( i=0; i<t->n; i++ )
	{
		for( j=0; t->groups[i][j]!=-1; j++ ) insub[t->groups[i][j]] = 1;
		if( j > maxmem ) maxmem = j;
	}
	for( i=0; i<nseq; i++ )
	{
		if( insub[i] ) strcpy( bseq[i], seq[i] );
		else
		{
			const char *p;
			char *q;
			for( p=seq[i], q=bseq[i]; *p; p++ ) if( *p != '-' ) *q++ = *p;   /* gappick0 */
			*q = 0;
		}
	}
	rows = xcalloc( maxmem, sizeof( char * ) );
	for( i=0; i<t->n; i++ )
	{
		for( j=0; t->groups[i][j]!=-1; j++ ) rows[j] = bseq[t->groups[i][j]];
		if( !( honour_preserve && t->preservegaps[i] ) ) add_commongappick( j, rows );
	}
	free( rows );
	free( insub );
}

void merge_skip_branches( const merge_table *t, int nseq, int ***topol, char (*skip)[2] )
{
	int *ingroup = xcalloc( nseq, sizeof( int ) );
	int i, j, k;
	for( i=0; i<t->n; i++ )
	{
		int gsize = 0;
		for( j=0; t->groups[i][j]!=-1; j++ ) { ingroup[t->groups[i][j]] = 1; gsize++; }
		for( j=0; j<nseq-1; j++ )
			for( k=0; k<2; k++ )
			{
				/* includemember( topol, group ) && !samemember( topol, group ) */
				const int *m;
				int n = 0, inside = 1;
				for( m=topol[j][k]; *m>-1; m++ ) { if( !ingroup[*m] ) { inside = 0; break; } n++; }
				if( inside && n != gsize ) skip[j][k] = 1;
			}
		for( j=0; t->groups[i][j]!=-1; j++ ) ingroup[t->groups[i][j]] = 0;
	}
	free( ingroup );
}
