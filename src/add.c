/* add: helpers for adding sequences to an existing alignment.
 *
 * Ports of findcommongaps, adjustgapmap, restorecommongaps, findnewgaps,
 * insertnewgaps (with profilealignment), eq2dashmatometehayaku,
 * recordoriginalgaps, restoreoriginalgaps and deletenewinsertions_whole
 * (addfunctions.c), and commongappick (io.c).
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#include "add.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *xcalloc( size_t n, size_t sz )
{
	void *p = calloc( n ? n : 1, sz ? sz : 1 );
	if( !p ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
	return p;
}

void add_commongappick( int n, char **seq )
{
	int i, j, count, len = (int)strlen( seq[0] );
	for( i=0, count=0; i<=len; i++ )
	{
		for( j=0; j<n; j++ ) if( seq[j][i] != '-' ) break;
		if( j != n )
		{
			for( j=0; j<n; j++ ) seq[j][count] = seq[j][i];
			count++;
		}
	}
}

void add_findcommongaps( int n, char **seq, int *gapmap )
{
	int i, j, pos, len = (int)strlen( seq[0] );
	for( i=0; i<len+1; i++ ) gapmap[i] = 0;
	pos = 0;
	for( i=0; i<len; i++ )
	{
		for( j=0; j<n; j++ ) if( seq[j][i] != '-' ) break;
		if( j == n ) gapmap[pos]++;
		else pos++;
	}
}

void add_adjustgapmap( int newlen, int *gapmap, const char *seq )
{
	int j = 0, pos = 0;
	int *tmpmap = xcalloc( newlen+2, sizeof( int ) );
	while( *seq )
	{
		if( *seq++ == '=' ) tmpmap[j++] = 0;
		else tmpmap[j++] = gapmap[pos++];
	}
	tmpmap[j++] = gapmap[pos];
	for( j=0; j<newlen+1; j++ ) gapmap[j] = tmpmap[j];
	free( tmpmap );
}

void add_restorecommongaps( int njob, int n0, char **seq, const int *ex1, const int *ex2,
                            int *gapmap, int alloclen, char gapchar )
{
	int *mem, *tmpgapmap, *iptr;
	char *tmpseq, *cptr;
	int i, j, k, len, len1, klim, nm = 0;

	if( n0 == 0 ) return;

	mem = xcalloc( njob+1, sizeof( int ) );
	for( i=0; ex1[i]>-1; i++ ) mem[nm++] = ex1[i];
	for( i=0; ex2[i]>-1; i++ ) mem[nm++] = ex2[i];
	mem[nm] = -1;

	len = (int)strlen( seq[mem[0]] );
	len1 = len+1;
	/* upstream allocates alloclen; the result plus its terminator can be
	 * one longer (a heap overflow there).  Same contents, enough room. */
	{
		int need = len1 + 1;
		for( j=0; j<len1; j++ ) need += gapmap[j];
		if( need < alloclen ) need = alloclen;
		tmpseq = xcalloc( need, sizeof( char ) );
		tmpgapmap = xcalloc( need, sizeof( int ) );
	}

	for( k=0; (i=mem[k])!=-1; k++ )
	{
		cptr = tmpseq;
		for( j=0; j<len1; j++ )
		{
			klim = gapmap[j];
			while( klim-- ) *(cptr++) = gapchar;
			*(cptr++) = seq[i][j];
		}
		*cptr = 0;
		strcpy( seq[i], tmpseq );
	}

	iptr = tmpgapmap;
	for( j=0; j<len1; j++ )
	{
		*(iptr++) = gapmap[j];
		for( k=0; k<gapmap[j]; k++ ) *(iptr++) = 0;
	}
	*iptr = -1;
	iptr = tmpgapmap;
	while( *iptr != -1 ) *gapmap++ = *iptr++;

	free( mem );
	free( tmpseq );
	free( tmpgapmap );
}

void add_findnewgaps( int n, int rep, char **seq, int *gaplen )
{
	int i, pos, len = (int)strlen( seq[0] );
	(void)n;
	for( i=0; i<len+1; i++ ) gaplen[i] = 0;
	pos = 0;
	for( i=0; i<len; i++ )
	{
		if( seq[rep][i] == '=' ) gaplen[pos]++;
		else pos++;
	}
}

static int isallgap( const char *s )
{
	for( ; *s; s++ ) if( *s != '-' ) return 0;
	return 1;
}

/* profilealignment(): align the stretches of group 0 (the other aligned
 * sequences) and group 2 that face a new column; group 1 gets '-', or '='
 * where group 0 and group 1 are both gaps */
static void profilealignment( dp_workspace *ws, const scoring *sc, int n0, int n1, int n2,
                              char **aln0, char **aln1, char **aln2, int alloclen, char alg, int legacygapcost )
{
	int i, j, newlen, alcount0, alcount2;
	double *effarr0, *effarr2;
	int *allgap0, *allgap2;
	dp_profile_args pa;

	if( aln0[0][1] == 0 && aln2[0][1] == 0 ) return;

	add_commongappick( n0, aln0 );
	add_commongappick( n2, aln2 );

	if( aln2[0][0] == 0 )
	{
		char *cptr = aln2[0];
		j = (int)strlen( aln0[0] );
		while( j-- ) *cptr++ = '-';
		*cptr = 0;
		for( i=1; i<n2; i++ ) strcpy( aln2[i], aln2[0] );
		return;
	}

	effarr0 = xcalloc( n0, sizeof( double ) );
	effarr2 = xcalloc( n2, sizeof( double ) );
	allgap0 = xcalloc( n0, sizeof( int ) );
	allgap2 = xcalloc( n2, sizeof( int ) );

	alcount0 = 0;
	for( i=0; i<n0; i++ )
	{
		if( isallgap( aln0[i] ) ) allgap0[i] = 1;
		else { alcount0++; allgap0[i] = 0; }
	}
	alcount2 = 0;
	for( i=0; i<n2; i++ )
	{
		if( isallgap( aln2[i] ) ) allgap2[i] = 1;
		else { alcount2++; allgap2[i] = 0; }
	}
	for( i=0; i<n0; i++ ) effarr0[i] = allgap0[i] ? 0.0 : 1.0 / (double)alcount0;
	for( i=0; i<n2; i++ ) effarr2[i] = allgap2[i] ? 0.0 : 1.0 / (double)alcount2;

	/* newgapstr = "-"; outgap = 1; no profile cache, firstmem = -1 */
	dp_profile_args_default( &pa, sc, (double (*)[26])sc->n_dis_consweight_multi );
	pa.headgp = pa.tailgp = 1;
	pa.gapchar = '-';
	pa.firstmem = -1;
	pa.calledbyfulltreebase = -1;
	pa.legacygapcost = legacygapcost;
	if( alg == 'M' )
		dp_align_profile_memsave( sc, &pa, aln0, aln2, effarr0, effarr2, n0, n2, alloclen );
	else
		dp_align_profile( ws, sc, &pa, aln0, aln2, effarr0, effarr2, n0, n2, alloclen );

	newlen = (int)strlen( aln0[0] );
	for( i=0; i<newlen; i++ ) aln1[0][i] = '-';
	aln1[0][i] = 0;
	for( i=1; i<n1; i++ ) strcpy( aln1[i], aln1[0] );

	for( j=0; j<newlen; j++ )
	{
		for( i=0; i<n0; i++ ) if( aln0[i][j] != '-' ) break;
		if( i == n0 )
		{
			for( i=0; i<n1; i++ ) if( aln1[i][j] != '-' ) break;
		}
		else i = -1;
		if( i == n1 )
			for( i=0; i<n1; i++ ) aln1[i][j] = '=';
	}

	free( effarr0 );
	free( effarr2 );
	free( allgap0 );
	free( allgap2 );
}

static void strncpy0( char *s1, const char *s2, int n )
{
	while( n-- ) *s1++ = *s2++;
	*s1 = 0;
}

static int countnogaplen( const int *gaplen, const int *term )
{
	int v = 0;
	while( gaplen < term )
	{
		if( *gaplen++ == 0 ) v++;
		else break;
	}
	return v;
}

static char **alloc_rows( int n, int len )
{
	char **m = xcalloc( n+1, sizeof( char * ) );
	int i;
	for( i=0; i<n; i++ ) m[i] = xcalloc( len, 1 );
	return m;
}

static void free_rows( char **m, int n )
{
	int i;
	for( i=0; i<n; i++ ) free( m[i] );
	free( m );
}

void add_insertnewgaps( dp_workspace *ws, const scoring *sc, int njob, const int *alreadyaligned, char **seq,
                        const int *ex1, const int *ex2, const int *gaplen, const int *gapmap,
                        int alloclen, char alg, char gapchar, int legacygapcost )
{
	int *mar, *list0, *list1, *list2;
	int i, j, k, rep, len0, lp, blocklen, ngroup0, ngroup1, ngroup2;
	int posin12, gapshift, newpos, mlen0, mlen1, mlen2;
	char *gaps, *cptr, **mseq0, **mseq1, **mseq2, **aseq;

	mar = xcalloc( njob, sizeof( int ) );
	list0 = xcalloc( njob+1, sizeof( int ) );
	list1 = xcalloc( njob+1, sizeof( int ) );
	list2 = xcalloc( njob+1, sizeof( int ) );

	for( i=0; i<njob; i++ ) mar[i] = alreadyaligned[i] == 0 ? 3 : 0;
	for( i=0; (k=ex1[i])>-1; i++ ) mar[k] = 1;
	for( i=0; (k=ex2[i])>-1; i++ ) mar[k] = 2;

	ngroup2 = ngroup1 = ngroup0 = 0;
	for( i=0; i<njob; i++ )
	{
		if( mar[i] == 2 ) list2[ngroup2++] = i;
		if( mar[i] == 1 ) list1[ngroup1++] = i;
		if( mar[i] == 0 ) list0[ngroup0++] = i;
	}
	list0[ngroup0] = list1[ngroup1] = list2[ngroup2] = -1;
	if( ngroup0 == 0 )
	{
		free( mar ); free( list0 ); free( list1 ); free( list2 );
		return;
	}

	rep = list0[0];
	len0 = (int)strlen( seq[rep] ) + 1;

	mseq2 = alloc_rows( ngroup2, alloclen );
	mseq1 = alloc_rows( ngroup1, alloclen );
	mseq0 = alloc_rows( ngroup0, alloclen );
	aseq = alloc_rows( njob, alloclen );
	gaps = xcalloc( alloclen, 1 );

	posin12 = 0;
	for( j=0; j<len0; j++ )
	{
		if( gaplen[j] )
		{
			for( i=0; i<ngroup0; i++ ) mseq0[i][0] = 0;
			for( i=0; i<ngroup1; i++ ) mseq1[i][0] = 0;
			for( i=0; i<ngroup2; i++ ) mseq2[i][0] = 0;
			mlen0 = mlen1 = mlen2 = 0;

			gapshift = gaplen[j];
			cptr = gaps;
			while( gapshift-- ) *cptr++ = gapchar;
			*cptr = 0;
			gapshift = gaplen[j];

			for( i=0; i<ngroup0; i++ ) strncpy0( mseq0[i]+mlen0, gaps, gapshift );
			for( i=0; i<ngroup1; i++ ) strncpy0( mseq1[i]+mlen1, seq[list1[i]]+posin12, gapshift );
			for( i=0; i<ngroup2; i++ ) strncpy0( mseq2[i]+mlen2, seq[list2[i]]+posin12, gapshift );
			posin12 += gapshift;
			mlen0 += gapshift;
			mlen1 += gapshift;
			mlen2 += gapshift;

			gapshift = gapmap[posin12];

			for( i=0; i<ngroup0; i++ ) strncpy0( mseq0[i]+mlen0, seq[list0[i]]+j, gapshift );
			for( i=0; i<ngroup1; i++ ) strncpy0( mseq1[i]+mlen1, seq[list1[i]]+posin12, gapshift );
			for( i=0; i<ngroup2; i++ ) strncpy0( mseq2[i]+mlen2, seq[list2[i]]+posin12, gapshift );

			if( gapshift )
				profilealignment( ws, sc, ngroup0, ngroup1, ngroup2, mseq0, mseq1, mseq2, alloclen, alg, legacygapcost );

			j += gapshift;
			posin12 += gapshift;

			newpos = (int)strlen( aseq[rep] );
			for( i=0; i<ngroup0; i++ ) strcpy( aseq[list0[i]]+newpos, mseq0[i] );
			for( i=0; i<ngroup1; i++ ) strcpy( aseq[list1[i]]+newpos, mseq1[i] );
			for( i=0; i<ngroup2; i++ ) strcpy( aseq[list2[i]]+newpos, mseq2[i] );
		}
		blocklen = 1 + countnogaplen( gaplen+j+1, gaplen+len0 );
		newpos = (int)strlen( aseq[rep] );

		for( i=0; i<ngroup0; i++ )
		{
			lp = list0[i];
			strncpy0( aseq[lp] + newpos, seq[lp]+j, blocklen );
		}
		for( i=0; i<ngroup1; i++ )
		{
			lp = list1[i];
			strncpy0( aseq[lp] + newpos, seq[lp]+posin12, blocklen );
		}
		for( i=0; i<ngroup2; i++ )
		{
			lp = list2[i];
			strncpy0( aseq[lp] + newpos, seq[lp]+posin12, blocklen );
		}
		j += blocklen-1;
		posin12 += blocklen-1;
		posin12++;
	}

	for( i=0; i<ngroup0; i++ ) strcpy( seq[list0[i]], aseq[list0[i]] );
	for( i=0; i<ngroup1; i++ ) strcpy( seq[list1[i]], aseq[list1[i]] );
	for( i=0; i<ngroup2; i++ ) strcpy( seq[list2[i]], aseq[list2[i]] );

	free( mar ); free( gaps ); free( list0 ); free( list1 ); free( list2 );
	free_rows( mseq2, ngroup2 );
	free_rows( mseq1, ngroup1 );
	free_rows( mseq0, ngroup0 );
	free_rows( aseq, njob );
}

void add_eq2dash( char **s, int n )
{
	int i, j, c, len = (int)strlen( s[0] );
	int *tobechanged = xcalloc( len+1, sizeof( int ) );
	c = 0;
	for( j=0; j<len; j++ ) if( s[0][j] == '=' ) tobechanged[c++] = j;
	tobechanged[c] = -1;
	for( i=0; i<n; i++ )
		for( c=0; (j=tobechanged[c])!=-1; c++ ) s[i][j] = '-';
	free( tobechanged );
}

void add_recordoriginalgaps( char *out, int n, char **s )
{
	int i, j, len = (int)strlen( s[0] );
	for( i=0; i<len; i++ )
	{
		for( j=0; j<n; j++ ) if( s[j][i] != '-' ) break;
		out[i] = ( j == n ) ? '-' : 'o';
	}
	out[i] = 0;
}

void add_restoreoriginalgaps( int n, char **seq, const char *originalgaps )
{
	int i, j, p, lenf = (int)strlen( originalgaps );
	char *tmpseq = xcalloc( lenf+1, 1 );
	for( i=0; i<n; i++ )
	{
		for( j=0, p=0; j<lenf; j++ )
			tmpseq[j] = originalgaps[j] == '-' ? '-' : seq[i][p++];
		tmpseq[lenf] = 0;
		strcpy( seq[i], tmpseq );
	}
	free( tmpseq );
}

int add_deletenewinsertions_whole( int on, int an, char **oseq, char **aseq, add_gappos **deletelist )
{
	int i, j, p, q, ndel, qstart, len = (int)strlen( oseq[0] );
	char *eqseq = xcalloc( len+1, 1 ), tmpc;

	for( i=0; i<len; i++ )
	{
		for( j=0; j<on; j++ ) if( oseq[j][i] != '-' ) break;
		eqseq[i] = ( j == on ) ? '=' : 'o';
	}
	eqseq[len] = 0;

	if( deletelist )
	{
		for( j=0; j<an; j++ )
		{
			ndel = 0;
			for( i=0, q=0; i<len; i++ )
			{
				tmpc = aseq[j][i];
				qstart = q;
				while( tmpc != '-' && eqseq[i] == '=' )
				{
					i++;
					q++;
					tmpc = aseq[j][i];
				}
				if( qstart != q )
				{
					deletelist[j] = realloc( deletelist[j], sizeof( add_gappos ) * ( ndel+2 ) );
					if( !deletelist[j] ) { fprintf( stderr, "imafft: out of memory\n" ); exit( 1 ); }
					deletelist[j][ndel].pos = qstart;
					deletelist[j][ndel].len = q - qstart;
					ndel++;
				}
				if( tmpc != '-' ) q++;
			}
			deletelist[j][ndel].pos = -1;
			deletelist[j][ndel].len = 0;
		}
	}
	for( i=0, p=0; i<len; i++ )
	{
		if( eqseq[i] != '=' )
		{
			if( p != i )
			{
				for( j=0; j<on; j++ ) oseq[j][p] = oseq[j][i];
				for( j=0; j<an; j++ ) aseq[j][p] = aseq[j][i];
			}
			p++;
		}
	}
	for( j=0; j<on; j++ ) oseq[j][p] = 0;
	for( j=0; j<an; j++ ) aseq[j][p] = 0;
	free( eqseq );
	return i - p;
}

/* --add: which merges to do (disttbfast's mergeoralign).  'n': both sides
 * are already aligned, skip; '2': side 1 consists of added sequences only,
 * insert it into the alignment of side 0; 'w': both sides consist of added
 * sequences, an ordinary merge.  ('1' cannot occur: added sequences have
 * the highest numbers.) */
int add_profile_plan( int nseq, int nadd, const guide_step *steps, int **members, char *mergeoralign )
{
	int l, k, side, found = 0;
	for( l=0; l<nseq-1; l++ )
	{
		mergeoralign[l] = 'n';
		for( side=0; side<2; side++ )
		{
			int leaf[2];
			const int *mem;
			leaf[0] = steps[l].member[side]; leaf[1] = -1;
			mem = steps[l].child[side] == -1 ? leaf : members[steps[l].child[side]];
			/* samemember( mem, addmem ): the same set (members are distinct) */
			for( k=0; mem[k]>-1; k++ ) if( mem[k] < nseq-nadd ) break;
			if( mem[k] == -1 && k == nadd )
			{
				mergeoralign[l] = side == 0 ? '1' : '2';
				found = 1;
				break;
			}
		}
	}
	return found;
}

void add_merge_plan( int nseq, int nadd, const guide_step *steps, int **members, char *mergeoralign )
{
	int l, k, j, side;
	for( l=0; l<nseq-1; l++ ) mergeoralign[l] = 'n';
	for( l=0; l<nseq-1; l++ )
	{
		const int *mem[2];
		int leaf[2][2], single[2], onlyadd[2];
		for( side=0; side<2; side++ )
		{
			leaf[side][0] = steps[l].member[side]; leaf[side][1] = -1;
			mem[side] = steps[l].child[side] == -1 ? leaf[side] : members[steps[l].child[side]];
			for( k=0; mem[side][k]>-1; k++ ) ;
			single[side] = ( k == 1 ) ? mem[side][0] : -1;
			for( k=0; mem[side][k]>-1; k++ ) if( mem[side][k] < nseq-nadd ) break;
			onlyadd[side] = ( mem[side][k] == -1 );   /* includemember( mem, addmem ) */
		}
		/* samemembern( mem, {j}, 1 ) for each added sequence j */
		for( j=nseq-nadd; j<nseq; j++ )
		{
			if( single[0] == j ) mergeoralign[l] = mergeoralign[l] != 'n' ? 'w' : '1';
			else if( single[1] == j ) mergeoralign[l] = mergeoralign[l] != 'n' ? 'w' : '2';
		}
		if( onlyadd[0] && onlyadd[1] ) mergeoralign[l] = 'w';
		else if( onlyadd[0] ) mergeoralign[l] = '1';
		else if( onlyadd[1] ) mergeoralign[l] = '2';
	}
}
