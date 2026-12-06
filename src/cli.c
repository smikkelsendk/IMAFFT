/* cmafft command line driver.
 *
 * Replaces MAFFT's `mafft` shell script (core/mafft.tmpl): parses the same
 * options, chooses the strategy, and runs the alignment stages in-process.
 *
 * Derived from MAFFT (Copyright (c) 2009 Kazutaka Katoh, BSD license).
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#define NULL_DEVICE "NUL"
#else
#include <unistd.h>
#define NULL_DEVICE "/dev/null"
#endif

#include "seqio.h"
#include "scoring.h"
#include "progressive.h"
#include "merge.h"
#include "refine.h"
#include "tbfast.h"
#include "halfmtx.h"
#include "alphabet.h"
#include "direction.h"
#include "addsingle.h"
#include "pairwise.h"
#include "parttree.h"
#include "parallel.h"
#include "kmer.h"
#include "validate.h"

#define IMAFFT_VERSION "v1.0.0 (based on MAFFT 7.526)"

/* ------------------------------------------------------------------------ */
/* small helpers                                                             */

static int fatal_shown;   /* --quiet: the message already went to the real stderr */

static void die( const char *fmt, ... )
{
	va_list ap;
	FILE *err = error_stream ? error_stream : stderr;
	va_start( ap, fmt );
	vfprintf( err, fmt, ap );
	va_end( ap );
	fputc( '\n', err );
	fflush( err );
	if( error_stream ) fatal_shown = 1;
	exit( 1 );
}

static void *xmalloc( size_t n )
{
	void *p = malloc( n ? n : 1 );
	if( !p ) die( "imafft: out of memory" );
	return p;
}

static char *xstrdup( const char *s )
{
	char *p = xmalloc( strlen( s ) + 1 );
	strcpy( p, s );
	return p;
}

/* awk's default number output ("%.6g"), which the script relies on when it
 * does arithmetic on option values. */
static char *awknum( double v )
{
	char buf[64];
	if( v == (double)(long long)v && v > -1e15 && v < 1e15 )
		snprintf( buf, sizeof buf, "%lld", (long long)v );
	else
		snprintf( buf, sizeof buf, "%.6g", v );
	return xstrdup( buf );
}

/* `expr "$1" - 0`: integer value of an option argument. */
static int expr_int( const char *opt, const char *s )
{
	char *end;
	long v;
	errno = 0;
	v = strtol( s, &end, 10 );
	if( errno || end == s || *end ) die( "imafft: %s expects an integer, got '%s'", opt, s );
	return (int)v;
}

static int starts_with_digit( const char *s )
{
	return isdigit( (unsigned char)s[0] );
}

/* Argument vector for a stage, built like the script's command lines:
 * whitespace-separated words, each pushed as one argv entry. */
typedef struct { int n, cap; char **v; } argvec;

static void av_push( argvec *a, const char *s )
{
	if( a->n + 2 > a->cap )
	{
		a->cap = a->cap ? a->cap * 2 : 32;
		a->v = realloc( a->v, a->cap * sizeof( char * ) );
		if( !a->v ) die( "imafft: out of memory" );
	}
	a->v[a->n++] = xstrdup( s );
	a->v[a->n] = NULL;
}

/* Push every whitespace-separated word of s. */
static void av_words( argvec *a, const char *s )
{
	char *copy = xstrdup( s ), *tok, *save = NULL;
	for( tok = strtok_r( copy, " \t", &save ); tok; tok = strtok_r( NULL, " \t", &save ) )
		av_push( a, tok );
	free( copy );
}

static void av_free( argvec *a )
{
	int i;
	for( i=0; i<a->n; i++ ) free( a->v[i] );
	free( a->v );
	a->n = a->cap = 0;
	a->v = NULL;
}

/* ------------------------------------------------------------------------ */
/* options (variable names follow mafft.tmpl)                                */

typedef struct {
	/* strategy */
	const char *distance;   /* ktuples, local, global, localgenaf, parttree */
	char partdist;          /* parttree: 'k' ktuples (--parttree), 'l' localalign (--dpparttree) */
	int groupsize, partsize;
	int partreorder;        /* --reorder given: splittbfast without -x */
	int cycle;
	int iterate;
	int fft, forcefft;
	int tuplesize;
	int auto_;
	int noalign;            /* --retree 0: treeoutopt "-t -T", decided before
	                           cycle is reset for 2 sequences / fragments */
	int treeout;            /* --treeout: write <infile>.tree */
	char *aamtx;            /* --aamatrix: the file as _aamtx (tr '\r' '\n' | grep -v '^$') */
	char *const *treenames; /* titles of the running stage's input (for -t) */
	char **newick;          /* the last guide tree written (infile.tree) */
	int memsavetree;        /* --large / --memsavetree, or --auto on >= 20000
	                           sequences: disttbfast -U with "very compact" */
	int anysymbol;
	int adjustdirection;   /* 1: --adjustdirection, 2: ...accurately */
	int nadd;
	const char *addfile;    /* --add* */
	const char *mergetable; /* --merge FILE (-H 0 for disttbfast, tbfast, dvtditr, setdirection) */
	char *mergetext;        /* its text, read once while checking it */
	merge_table merge;      /* the table, read once the input is known */
	int fragment;           /* 0 --add, 1 --addfragments, -1 --addfull, -2 --addlong */
	int addprofile;         /* --addprofile: addarg0="-I" (no -K) */
	int keeplength;         /* --keeplength (add2ndhalfarg -Y) */
	int mapout;             /* --mapout / --mapoutfile (-Z -Y): write the deletion map */
	const char *mapoutfile; /* --mapoutfile FILE; otherwise <addfile>.map */
	int pairspecified;

	/* scoring */
	const char *gop, *gopdist;
	int opdistspecified;
	char *aof, *gexp;
	char *sbstmodel, *kappa, *fmodel, *nmodel;
	const char *seqtype;
	const char *spfactor;
	const char *unalignlevel;
	int unalignspecified, allowshift, shiftpenaltyspecified;
	const char *treealg;
	const char *weightopt;
	const char *legacygapopt;
	const char *termgapopt;
	int terminalmargin;
	/* pairwise stage of L/G/E-INS (lgop.. as in mafft.tmpl) */
	char *lgop, *lexp, *laof, *LGOP, *LEXP, *pggop, *pgexp, *pgaof;
	const char *weighti;
	const char *usenaivepairscore;

	/* threads */
	int numthreads, numthreadstb, numthreadsit;

	/* output */
	enum out_format outputformat;
	int outorder_aligned;
	int linelength;
	int namelength;
	const char *f2clext;
	const char *outputfile;
	int quiet;

	const char *infile;
} options;

static void usage( void )
{
	fprintf( stderr,
		"imafft " IMAFFT_VERSION "\n"
		"\n"
		"Usage: imafft [options] input.fasta > output\n"
		"\n"
		"Strategy:\n"
		"  --auto            choose the strategy from the input size\n"
		"  --maxiterate N    iterative refinement (FFT-NS-i, L/G/E-INS-i)\n"
		"  --localpair | --globalpair | --genafpair   L-INS, G-INS, E-INS\n"
		"  --retree N        number of guide tree rebuilds (FFT-NS-1: 1, FFT-NS-2: 2)\n"
		"  --nofft / --fft   disable / force FFT anchoring\n"
		"  --6merpair        k-mer distances (default)\n"
		"  --parttree | --dpparttree [--partsize N] [--groupsize N]\n"
		"  --large | --memsavetree  nearest-neighbour guide tree (FFT-NS-1/2)\n"
		"Scoring:\n"
		"  --op X --ep X --exp X --opdist X\n"
		"  --bl N | --jtt N | --tm N | --kimura N\n"
		"  --amino | --nuc\n"
		"Adding sequences:\n"
		"  --add FILE | --addfragments FILE | --addlong FILE | --addfull FILE\n"
		"  --keeplength | --mapout | --mapoutfile FILE\n"
		"Input:\n"
		"  --anysymbol | --preservecase\n"
		"  --adjustdirection | --adjustdirectionaccurately\n"
		"Output:\n"
		"  --clustalout --phylipout --reorder --inputorder\n"
		"  --linelength N --namelength N --out FILE --quiet\n" );
}

static void unsupported( const char *opt )
{
	die( "imafft: option %s is not supported (yet)", opt );
}

/* --aamatrix FILE: the script checks the file while parsing ("Cannot
 * open", then a bare exit: status 0, no output) and later copies it to
 * _aamtx with tr "\r" "\n" | grep -v "^$" */
static char *read_aamtx( const char *path )
{
	FILE *fp = fopen( path, "rb" );
	size_t cap = 4096, n = 0, linelen = 0;
	char *out;
	int c;

	/* upstream: "Cannot open", then a bare exit (status 0, no output) */
	if( !fp ) reject( "cannot open %s", path );
	out = xmalloc( cap );
	while( ( c = getc( fp ) ) != EOF )
	{
		if( c == '\r' ) c = '\n';
		/* tabs between numbers make upstream's parser fail (it looks for
		 * ' '); as spaces, a file upstream accepts reads the same */
		if( c == '\t' ) c = ' ';
		if( c == '\n' && linelen == 0 ) continue;   /* empty line */
		if( n + 2 >= cap ) { cap *= 2; out = realloc( out, cap ); if( !out ) die( "imafft: out of memory" ); }
		out[n++] = (char)c;
		linelen = c == '\n' ? 0 : linelen + 1;
	}
	if( linelen ) out[n++] = '\n';   /* grep ends the last line */
	out[n] = 0;
	fclose( fp );
	validate_aamatrix( out, path );
	return out;
}

static void parse_options( options *o, int argc, char **argv )
{
	int i;

	memset( o, 0, sizeof *o );
	o->distance = "ktuples";
	o->cycle = 2;
	o->iterate = 0;
	o->groupsize = -1;
#ifdef CMAFFT_UPSTREAM_QUIRKS
	o->partsize = 50;
#else
	/* PartTree groups of up to 200 sequences (upstream 50): HomFam SP
	 * 0.723 -> 0.741 (54 better, 37 worse), BAliBASE 0.828 -> 0.829
	 * (47 / 26), at about 1.2x PartTree's time */
	o->partsize = 200;
#endif
	o->fft = 1;
	o->tuplesize = 6;
	o->gop = "1.53";
	o->gopdist = "1.53";
	o->aof = xstrdup( "0.000" );
	o->gexp = xstrdup( "0" );
	o->sbstmodel = xstrdup( " -b 62 " );
	o->kappa = xstrdup( " " );
	o->fmodel = xstrdup( " " );
	o->nmodel = xstrdup( " " );
	o->seqtype = "  ";
	o->spfactor = "100.0";
	o->unalignlevel = "0.0";
	o->treealg = " -X 0.1 ";
	o->weightopt = " ";
	o->legacygapopt = " ";
	o->termgapopt = " -O ";
	o->terminalmargin = 100;
	o->lgop = xstrdup( "-2.00" );
	o->lexp = xstrdup( "-0.100" );
	o->laof = xstrdup( "0.100" );
	o->LGOP = xstrdup( "-6.00" );
	o->LEXP = xstrdup( "-0.000" );
	o->pggop = xstrdup( "-2.00" );
	o->pgexp = xstrdup( "-0.10" );
	o->pgaof = xstrdup( "0.10" );
	o->weighti = "2.7";
	o->usenaivepairscore = " ";
	o->numthreads = 0;
	o->numthreadstb = -1;
	o->numthreadsit = -1;
	o->outputformat = OUT_FASTA;
	o->linelength = 60;
	o->namelength = -1;
	o->f2clext = "-N";

	if( argc < 2 ) { usage(); exit( 1 ); }
	if( !strcmp( argv[1], "--version" ) ) { fprintf( stderr, "%s\n", IMAFFT_VERSION ); exit( 0 ); }
	if( !strcmp( argv[1], "--help" ) || !strcmp( argv[1], "-h" ) ) { usage(); exit( 0 ); }

#define NEXTARG ( ++i < argc - 1 ? argv[i] : ( die( "imafft: %s needs an argument", a ), "" ) )
	for( i=1; i<argc-1; i++ )
	{
		const char *a = argv[i];
		if( !strcmp( a, "--clustalout" ) ) o->outputformat = OUT_CLUSTAL;
		else if( !strcmp( a, "--phylipout" ) ) o->outputformat = OUT_PHYLIP;
		else if( !strcmp( a, "--reorder" ) ) o->outorder_aligned = 1;
		else if( !strcmp( a, "--inputorder" ) ) o->outorder_aligned = 0;
		else if( !strcmp( a, "--unweight" ) ) o->weightopt = " -u ";
		else if( !strcmp( a, "--linelength" ) )
		{
			o->linelength = expr_int( a, NEXTARG );
			if( o->linelength == 0 ) die( "Line length = 0 ?" );
			if( o->linelength < -1 ) reject( "invalid value for --linelength: %d (expected -1 for no line breaks, or a positive length)", o->linelength );
		}
		else if( !strcmp( a, "--namelength" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the length of name in clustal format output!" );
			o->namelength = expr_int( a, validate_number( a, v, 1, 1e9, 1 ) );
		}
		else if( !strcmp( a, "--averagelinkage" ) ) o->treealg = " -X 1.0 ";
		else if( !strcmp( a, "--minimumlinkage" ) ) o->treealg = " -X 0.0 ";
		else if( !strcmp( a, "--mixedlinkage" ) )
		{
			char buf[256];
			snprintf( buf, sizeof buf, " -X %s", validate_number( a, NEXTARG, 0.0, 1.0, 0 ) );
			o->treealg = xstrdup( buf );
		}
		else if( !strcmp( a, "--6merpair" ) ) { o->distance = "ktuples"; o->tuplesize = 6; o->pairspecified = 1; }
		else if( !strcmp( a, "--localpair" ) ) { o->distance = "local"; o->pairspecified = 1; }
		else if( !strcmp( a, "--globalpair" ) ) { o->distance = "global"; o->pairspecified = 1; }
		else if( !strcmp( a, "--genafpair" ) || !strcmp( a, "--localgenafpair" ) ) { o->distance = "localgenaf"; o->pairspecified = 1; }
		else if( !strcmp( a, "--multipair" ) ) { o->distance = "multi"; o->pairspecified = 1; }
		else if( !strcmp( a, "--lop" ) ) { free( o->lgop ); o->lgop = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--LOP" ) ) { free( o->LGOP ); o->LGOP = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--lep" ) ) { free( o->laof ); o->laof = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--lexp" ) ) { free( o->lexp ); o->lexp = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--LEXP" ) ) { free( o->LEXP ); o->LEXP = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--gop" ) ) { free( o->pggop ); o->pggop = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--gep" ) ) { free( o->pgaof ); o->pgaof = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--gexp" ) ) { free( o->pgexp ); o->pgexp = xstrdup( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ); }
		else if( !strcmp( a, "--10merpair" ) ) { o->distance = "ktuples"; o->tuplesize = 10; o->pairspecified = 1; }
		else if( !strcmp( a, "--nuc" ) ) o->seqtype = "-D";
		else if( !strcmp( a, "--amino" ) ) o->seqtype = "-P";
		else if( !strcmp( a, "--fft" ) ) { o->fft = 1; o->forcefft = 1; }
		else if( !strcmp( a, "--nofft" ) ) o->fft = 0;
		else if( !strcmp( a, "--quiet" ) ) o->quiet = 1;
		else if( !strcmp( a, "--out" ) ) o->outputfile = NEXTARG;
		else if( !strcmp( a, "--terminalmargin" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "set --terminalmargin (int)." );
			o->terminalmargin = expr_int( a, validate_number( a, v, 0, 1e9, 1 ) );
		}
		else if( !strcmp( a, "--thread" ) )
		{
			const char *v = NEXTARG;
			o->numthreads = expr_int( a, v );
			if( o->numthreads < 0 ) o->numthreads = par_nthreads( -1 );   /* the script counts the cores */
		}
		else if( !strcmp( a, "--threadtb" ) ) o->numthreadstb = expr_int( a, NEXTARG );
		else if( !strcmp( a, "--threadit" ) ) o->numthreadsit = expr_int( a, NEXTARG );
		else if( !strcmp( a, "--leavegappyregion" ) || !strcmp( a, "--legacygappenalty" ) ) o->legacygapopt = "-L";
		else if( !strcmp( a, "--maxiterate" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the number of iterations!" );
			o->iterate = expr_int( a, v );
		}
		else if( !strcmp( a, "--retree" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify the number of tree rebuilding!" );
			o->cycle = expr_int( a, v );
		}
		else if( !strcmp( a, "--kappa" ) )
		{
			char buf[256];
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify kappa value!" );
			validate_number( a, v, 1, 1e9, 1 );   /* -k: atoi upstream */
			snprintf( buf, sizeof buf, " -k %s ", v );
			free( o->kappa ); o->kappa = xstrdup( buf );
		}
		else if( !strcmp( a, "--fmodel" ) ) { free( o->fmodel ); o->fmodel = xstrdup( " -a " ); }
		else if( !strcmp( a, "--nwildcard" ) ) { free( o->nmodel ); o->nmodel = xstrdup( " -: " ); }
		else if( !strcmp( a, "--nzero" ) ) { free( o->nmodel ); o->nmodel = xstrdup( "  " ); }
		else if( !strcmp( a, "--jtt" ) || !strcmp( a, "--kimura" ) || !strcmp( a, "--tm" ) || !strcmp( a, "--bl" ) )
		{
			char buf[256];
			const char *v = NEXTARG;
			if( !strcmp( a, "--bl" ) && !starts_with_digit( v ) ) die( "blosum %s?", v );
			validate_number( a, v, 1, 1e9, 1 );   /* -b/-j/-m: atoi upstream */
			snprintf( buf, sizeof buf, " -%c %s", !strcmp( a, "--tm" ) ? 'm' : !strcmp( a, "--bl" ) ? 'b' : 'j', v );
			free( o->sbstmodel ); o->sbstmodel = xstrdup( buf );
			o->f2clext = "-N";
		}
		else if( !strcmp( a, "--op" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify op!" );
			o->gop = validate_number( a, v, 0.0, HUGE_VAL, 0 );
		}
		else if( !strcmp( a, "--opdist" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify opdist!" );
			o->gopdist = validate_number( a, v, 0.0, HUGE_VAL, 0 );
			o->opdistspecified = 1;
		}
		else if( !strcmp( a, "--ep" ) )
		{
			free( o->aof ); o->aof = awknum( -1.0 * atof( validate_number( a, NEXTARG, 0.0, HUGE_VAL, 0 ) ) );
		}
		else if( !strcmp( a, "--exp" ) )
		{
			free( o->gexp ); o->gexp = awknum( -1.0 * atof( validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 ) ) );
		}
		else if( !strcmp( a, "--parttree" ) ) { o->distance = "parttree"; o->partdist = 'k'; }
		else if( !strcmp( a, "--large" ) || !strcmp( a, "--memsavetree" ) ) o->memsavetree = 1;
		else if( !strcmp( a, "--treeout" ) ) o->treeout = 1;
		else if( !strcmp( a, "--aamatrix" ) )
		{
			const char *path = NEXTARG;
			free( o->sbstmodel ); o->sbstmodel = xstrdup( " -b -1 " );
			o->f2clext = "-N";
			free( o->aamtx );
			o->aamtx = read_aamtx( path );
		}
		else if( !strcmp( a, "--dpparttree" ) ) { o->distance = "parttree"; o->partdist = 'l'; }
		else if( !strcmp( a, "--fastaparttree" ) ) unsupported( a );
		else if( !strcmp( a, "--groupsize" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify groupsize!" );
			o->groupsize = expr_int( a, validate_number( a, v, 1, 1e9, 1 ) );
		}
		else if( !strcmp( a, "--partsize" ) )
		{
			const char *v = NEXTARG;
			if( !starts_with_digit( v ) ) die( "Specify partsize!" );
			o->partsize = expr_int( a, validate_number( a, v, 1, 1e9, 1 ) );
		}
		else if( !strcmp( a, "--auto" ) ) o->auto_ = 1;
		else if( !strcmp( a, "--anysymbol" ) || !strcmp( a, "--preservecase" ) ) o->anysymbol = 1;
		else if( !strcmp( a, "--add" ) ) { o->addfile = NEXTARG; o->fragment = 0; o->addprofile = 0; }
		else if( !strcmp( a, "--addprofile" ) ) { o->addfile = NEXTARG; o->fragment = 0; o->addprofile = 1; }
		else if( !strcmp( a, "--addfragments" ) ) { o->addfile = NEXTARG; o->fragment = 1; o->addprofile = 0; }
		else if( !strcmp( a, "--addfull" ) ) { o->addfile = NEXTARG; o->fragment = -1; o->addprofile = 0; }
		else if( !strcmp( a, "--addlong" ) ) { o->addfile = NEXTARG; o->fragment = -2; o->addprofile = 0; }
		else if( !strcmp( a, "--merge" ) )
		{
			o->mergetable = NEXTARG;
			free( o->mergetext );
			o->mergetext = validate_merge_table( o->mergetable );
		}
		else if( !strcmp( a, "--unalignlevel" ) ) { o->unalignlevel = validate_number( a, NEXTARG, -HUGE_VAL, HUGE_VAL, 0 );   /* range checked below */ o->unalignspecified = 1; }
		else if( !strcmp( a, "--allowshift" ) ) o->allowshift = 1;
		else if( !strcmp( a, "--shiftpenalty" ) )
		{
			o->spfactor = NEXTARG;
			/* upstream: echo "Specify sf!"; exit (status 0, no output) */
			validate_number( a, o->spfactor, -HUGE_VAL, HUGE_VAL, 0 );   /* range: "must be >1" below */
			o->shiftpenaltyspecified = 1;
		}
		else if( !strcmp( a, "--keeplength" ) ) o->keeplength = 1;
		else if( !strcmp( a, "--mapout" ) ) o->mapout = o->keeplength = 1;
		else if( !strcmp( a, "--mapoutfile" ) ) { o->mapoutfile = NEXTARG; o->mapout = o->keeplength = 1; }
		else if( !strcmp( a, "--adjustdirection" ) ) o->adjustdirection = 1;
		else if( !strcmp( a, "--adjustdirectionaccurately" ) ) o->adjustdirection = 2;
		else
		{
			/* Options of upstream MAFFT that cmafft does not handle yet. */
			fprintf( stderr, "imafft: unknown or unsupported option: %s\n", a );
			exit( 1 );
		}
	}
#undef NEXTARG
	if( i != argc - 1 ) { usage(); exit( 1 ); }
	o->infile = argv[argc-1];

	if( !o->opdistspecified ) o->gopdist = o->gop;
	/* More threads than cores only cost memory (per-thread work space is
	 * allocated up front); the output does not depend on the count. */
	{
		int ncores = par_nthreads( -1 );
		if( o->numthreads > ncores ) o->numthreads = ncores;
		if( o->numthreadstb > ncores ) o->numthreadstb = ncores;
		if( o->numthreadsit > ncores ) o->numthreadsit = ncores;
	}
	if( o->numthreadstb < 0 ) o->numthreadstb = o->numthreads < 16 ? o->numthreads : 16;
	/* refinement threads (--threadit): chosen in iterative_refinement(),
	 * once --auto has picked the strategy */

	/* aof=`awk "BEGIN{print 0.0 + \"$similarityoffset\" + $aof}"`, same for laof, pgaof */
	{
		char *t;
		t = awknum( 0.0 + atof( o->aof ) ); free( o->aof ); o->aof = t;
		t = awknum( 0.0 + atof( o->laof ) ); free( o->laof ); o->laof = t;
		t = awknum( 0.0 + atof( o->pgaof ) ); free( o->pgaof ); o->pgaof = t;
	}
}

/* countlen: number of sequences and the longest ungapped length, with the
 * sequences filtered as the stages read them. */
static void countlen( const char *input, size_t len, int *nseq, int *nlen )
{
	seqset s;
	char seqtype = 'p';
	int i;
	memset( &s, 0, sizeof s );
	if( seqset_parse_input( &s, input, len, &seqtype ) ) exit( 1 );
	*nseq = s.n;
	*nlen = 0;
	for( i=0; i<s.n; i++ )
	{
		const char *p;
		int l = 0;
		for( p=s.seq[i]; *p; p++ ) if( *p != '-' ) l++;
		if( l > *nlen ) *nlen = l;
	}
	seqset_free( &s );
}

/* The part of mafft.tmpl between option parsing and the first stage that
 * depends on the input: --auto, then the limits on cycle/iterate, then the
 * settings implied by the pair strategy (in the script's order). */
/* --auto: from this many sequences the memory-saving guide tree (--large).
 * Upstream: 20000.  cmafft's float distance matrix needs 2 n^2 bytes (5 GB
 * at 50000), and on HomFam's families of 20000+ sequences the full tree
 * is better (SP 0.703 against 0.667, 5 of 7 families). */
#ifdef CMAFFT_UPSTREAM_QUIRKS
#define AUTO_LARGE 20000
#else
#define AUTO_LARGE 50000
#endif

static void settle_options( options *o, const char *input, size_t len, int nseq )
{
	if( o->auto_ )
	{
		int n, nlen;
		countlen( input, len, &n, &nlen );
		/* treeext="none" below AUTO_LARGE sequences (cancels --large) */
		if( n < AUTO_LARGE ) o->memsavetree = 0;
		if( nlen < 3000 && n < 100 ) { o->distance = "local"; o->iterate = 1000; o->cycle = 1; }
		else if( nlen < 1000 && n < 200 ) { o->distance = "local"; o->iterate = 2; o->cycle = 1; }
		else if( nlen < 10000 && n < 500 ) { o->distance = "ktuples"; o->iterate = 2; o->cycle = 2; }
		else if( n < AUTO_LARGE ) { o->distance = "ktuples"; o->iterate = 0; o->cycle = 2; }
		else if( n < 200000 )
		{
			o->distance = "ktuples";
			o->iterate = 0;
			o->cycle = n < 100000 ? 2 : 1;
			if( o->fragment == 0 && !o->mergetable ) o->memsavetree = 1;
		}
		else
		{
			/* distance="parttree"; partdist localalign below 3000 residues,
			 * else ktuples; algopt=" " (cmafft's only one); cycle=1.  The
			 * iteration count and --large stay as given. */
			o->distance = "parttree";
			o->partdist = nlen < 3000 ? 'l' : 'k';
			o->cycle = 1;
		}

		if( o->fragment != 0 )
		{
			int norg = n - o->nadd;
			long long npair = (long long)norg * o->nadd;
			if( norg == 0 )
				die( "\nThe reference sequence was removed because of ambiguous letters?\n" );
			if( npair > 10000000 || nlen > 5000 || o->nadd > 500000 )
				o->distance = "ktuples";
			else if( npair > 3000000 || nlen > 5000 )
			{
				o->distance = "multi";
				o->weighti = "0.0";
			}
			else
				o->distance = "multi";
			o->pairspecified = 1;
		}
	}

	/* --allowshift / --unalignlevel / --shiftpenalty */
	if( o->allowshift )
	{
		if( !o->unalignspecified ) o->unalignlevel = "0.8";
		if( !o->shiftpenaltyspecified ) o->spfactor = "2.00";
	}
	if( strcmp( o->unalignlevel, "0.0" ) || atof( o->spfactor ) < 100.0 )
	{
		free( o->nmodel ); o->nmodel = xstrdup( " -: " );
		o->termgapopt = " ";
		if( !strcmp( o->distance, "localgenaf" ) )
			die( "\nThe combination of --allowshift and --genafpair (E-INS-i/-1) is not supported.\n"
			     "Instead, please try --allowshift --globalpair (G-INS-i/-1 in the web version),\n"
			     "which covers the situation for --genafpair (E-INS-i/-1), too.\n" );
		if( strcmp( o->distance, "global" ) || atof( o->weighti ) < 1.0 )
			die( "\nAt present, --unalignlevel # or --allowshift is supported only with the --globalpair option.\n" );
		if( o->fragment != 0 )
			die( "\nAt present, --unalignlevel # or --allowshift is not supported with the --addfragments option.\n" );
	}
	if( atof( o->spfactor ) < 1.0 ) die( "\nshiftpenalty must be >1.\n" );
	if( atof( o->unalignlevel ) < 0.0 || atof( o->unalignlevel ) > 1.0 )
		die( "\nThe 'unalignlevel' parameter must be between 0.0 and 1.0\n" );
	if( atof( o->unalignlevel ) > 0.0 )
	{
		free( o->laof ); o->laof = xstrdup( "0" );
		free( o->lexp ); o->lexp = xstrdup( "0" );
		free( o->pgaof ); o->pgaof = xstrdup( "0" );
		free( o->pgexp ); o->pgexp = xstrdup( "0" );
		free( o->LEXP ); o->LEXP = xstrdup( "0" );
		o->termgapopt = " ";
		/* the fragment, parttree and genafpair cases exited above */
	}

#ifdef CMAFFT_UPSTREAM_QUIRKS
	if( o->iterate > 16 ) o->iterate = 16;   /* iteratelimit for BAATARI2 */
#endif

	if( o->cycle == 0 )   /* tree output mode: treeoutopt="-t -T" */
	{
		o->noalign = 1;
		o->iterate = 0;
		o->weighti = "0.0";
	}
	if( nseq == 2 ) o->cycle = 1;
	if( o->cycle > 3 ) o->cycle = 3;
	if( nseq > 60000 && o->iterate > 1 )
		die( "Too many sequences to perform iterative refinement!\nPlease use a progressive method." );

	if( !strcmp( o->distance, "parttree" ) )   /* also when --auto picked it */
	{
		if( o->mergetable ) die( "The combination of (dp)parttree and merge is Impossible.  " );
		if( o->addfile ) die( "The combination of (dp)parttree and add(fragments) is Impossible.  " );
#ifdef CMAFFT_UPSTREAM_QUIRKS
		if( o->iterate > 1 ) die( "Impossible" );
		/* --maxiterate 1: the script runs dvtditr on splittbfast's output
		 * without a hat2 file, which fails */
		if( o->iterate == 1 ) die( "imafft: --maxiterate 1 with --(dp)parttree fails (as upstream)" );
#else
		/* otherwise: the PartTree alignment is refined as in FFT-NS-i
		 * (distances from the alignment).  That needs all pairs of the
		 * aligned rows (2 n^2 bytes), which PartTree exists to avoid; the
		 * limit above stops --maxiterate > 1, this stops 1 (and --auto,
		 * which picks PartTree from 200000 sequences). */
		if( nseq > 60000 && o->iterate > 0 )
			die( "Too many sequences to perform iterative refinement!\nPlease use a progressive method." );
#endif
		/* outorder="input"; splittbfast writes the order itself ($partorderopt) */
		o->partreorder = o->outorder_aligned;
		o->outorder_aligned = 0;
		if( o->partdist == 'l' ) o->cycle = 1;
		if( o->groupsize > -1 ) o->cycle = 1;
	}

	if( o->fragment != 0 )
	{
		if( !o->pairspecified ) o->distance = "multi";
		if( strcmp( o->distance, "multi" ) && strcmp( o->distance, "local" ) && strcmp( o->distance, "ktuples" ) )
			die( "Specify --multipair, --lastmultipair, --lastpair, --localpair, --6merpair, --6mermultipair or --hybridpair" );
		if( !strcmp( o->distance, "ktuples" ) && o->tuplesize != 6 )
			unsupported( "--addfragments/--addlong/--addfull with --10merpair" );
	}

	if( strcmp( o->distance, "ktuples" ) && strcmp( o->distance, "parttree" ) )
	{
		/* localparam="-l "$weighti; cycle is at most 1 */
		if( o->cycle > 1 ) o->cycle = 1;
	}
	if( !strcmp( o->distance, "localgenaf" ) )
	{
		free( o->aof ); o->aof = xstrdup( "0.000" );
		free( o->laof ); o->laof = xstrdup( "0.0" );
		free( o->lexp ); o->lexp = xstrdup( "0.0" );
		o->usenaivepairscore = "-Z";
	}

	/* the script checks --large (treeext) before --keeplength/--mapout and
	 * the fragment options zero iterate */
	if( o->memsavetree )   /* treeext="memsavetree" */
	{
		if( strcmp( o->distance, "ktuples" ) )
			unsupported( "--large/--memsavetree with --localpair/--globalpair/--genafpair/--parttree" );
		if( o->iterate > 0 )
			die( "Iterative refinment is not supported for --large or --memsavetree\n" );
		if( o->fragment != 0 )
			die( "--addfragments, --addfull or --addlong is not yet supported for --large or --memsavetree\n"
			     "Use --add newsequences --memsavetree\n"
			     "Or, --addfragments (long, full) newsequences, without --memsavetree\n" );
		if( o->mergetable )
			die( "--merge is not yet supported for --large or --memsavetree\n"
			     "Use --merge without --memsavetree\n" );
	}

	if( o->nadd > 0 && o->fragment != 0 )
	{
		/* addarg="-K -I $nadd" (+ " -g -0.01" for --addfragments); cycle=1; iterate=0 */
		o->cycle = 1;
		o->iterate = 0;
		if( o->fragment == -2 )
		{
			/* --addlong: smoothing, naive pair scores, no pairwise extension/offset */
			o->usenaivepairscore = "-Z";
			free( o->laof ); o->laof = xstrdup( "0.0" );
			free( o->lexp ); o->lexp = xstrdup( "0.0" );
		}
	}
	else if( o->nadd > 0 )
	{
		/* fragment == 0: addarg="-K -I $nadd"; bunkatsuopt=" -B " */
		if( o->keeplength && ( o->auto_ || o->iterate > 0 ) ) o->iterate = 0;
	}
	else if( o->keeplength )
		die( "\nThe --keeplength and --mapout options are supported\nonly with --add, --addfragments or --addlong.\n" );

	if( o->treeout && !strcmp( o->distance, "parttree" ) ) unsupported( "--treeout with --parttree" );
	if( o->treeout && o->fragment != 0 ) unsupported( "--treeout with --addfragments/--addlong/--addfull" );

}

/* ------------------------------------------------------------------------ */
/* input                                                                     */

static char *read_input( const char *path, size_t *len )
{
	FILE *fp = strcmp( path, "-" ) ? fopen( path, "rb" ) : stdin;
	size_t cap = 1 << 16, n = 0, r;
	char *buf;

	if( !fp ) die( "mafft: Cannot open %s.\n", path );
	buf = xmalloc( cap + 2 );
	while( ( r = fread( buf + n, 1, cap - n, fp ) ) > 0 )
	{
		n += r;
		if( n == cap )
		{
			cap *= 2;
			buf = realloc( buf, cap + 2 );
			if( !buf ) die( "imafft: out of memory" );
		}
	}
	if( fp != stdin ) fclose( fp );

	/* cat "$1" | tr "\r" "\n" > infile; echo "" >> infile */
	for( r=0; r<n; r++ ) if( buf[r] == '\r' ) buf[r] = '\n';
	buf[n++] = '\n';
	buf[n] = 0;
	*len = n;
	return buf;
}

/* cat "$addfile" | tr "\r" "\n" | grep -v "^$", appended to the input.
 * Takes the text read_input gave (and frees it): the file is read only
 * once, so a pipe (--add <(...)) works. */
static void append_addfile( char *add, size_t alen, char **input, size_t *len, int *nadd )
{
	size_t i, j, start;
	char *buf;
	int bol = 1;

	buf = xmalloc( *len + alen + 2 );
	memcpy( buf, *input, *len );
	j = *len;
	for( i=0; i<alen; i = start )
	{
		/* copy non-empty lines */
		start = i;
		while( start < alen && add[start] != '\n' ) start++;
		if( start > i )
		{
			memcpy( buf + j, add + i, start - i );
			j += start - i;
			buf[j++] = '\n';
		}
		start++;
	}
	buf[j] = 0;

	/* countlen < _addfile: number of sequences */
	*nadd = 0;
	for( i=*len; i<j; i++ )
	{
		if( bol && buf[i] == '>' ) (*nadd)++;
		bol = ( buf[i] == '\n' );
	}
	free( add );
	free( *input );
	*input = buf;
	*len = j;
}

/* grep -c '^[>|=]' */
static int count_titles( const char *buf, size_t len )
{
	size_t i;
	int n = 0, bol = 1;
	for( i=0; i<len; i++ )
	{
		if( bol && ( buf[i] == '>' || buf[i] == '|' || buf[i] == '=' ) ) n++;
		bol = ( buf[i] == '\n' );
	}
	return n;
}

/* grep -c '^[[:blank:]]\+>' must be 0 */
static void check_format( const char *buf, size_t len )
{
	size_t i = 0;
	while( i < len )
	{
		size_t j = i;
		while( j < len && ( buf[j] == ' ' || buf[j] == '\t' ) ) j++;
		if( j > i && j < len && buf[j] == '>' )
			die( "The first character of a description line must be \n"
			     "the greater-than (>) symbol, not a blank." );
		while( j < len && buf[j] != '\n' ) j++;
		i = j + 1;
	}
}

/* ------------------------------------------------------------------------ */
/* stage arguments -> module options                                         */

/* disttbfast converts penalties with (int)( atof( s ) * 1000 - 0.5 ) */
static int milli( const char *s )
{
	return (int)( atof( s ) * 1000 - 0.5 );
}

/* Interpret the disttbfast-style argument vector the way disttbfast's
 * option parser does, filling the module option structs. */
static void stage_args_to_opts( const argvec *av, scoring_opts *so, progressive_opts *po, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	progressive_opts_default( po );
	po->use_fft = 0;
	po->outgap = 1;
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		switch( a[1] )
		{
			case 'b': so->model = SCORING_BLOSUM; so->nblosum = atoi( v ); i++; break;
			case 'j': so->model = SCORING_JTT; so->pamN = atoi( v ); i++; break;
			case 'm': so->model = SCORING_TM; so->pamN = atoi( v ); i++; break;
			case 'k': so->kimuraR = atoi( v ); i++; break;
			case 'a': so->fmodel = 1; break;
			case ':': so->nwildcard = 1; break;
			case 'D': *seqtype = 'd'; break;
			case 'P': *seqtype = 'p'; break;
			case 'f': so->ppenalty = milli( v ); i++; break;
			case 'V': so->ppenalty_dist = milli( v ); i++; break;
			case 'g': so->ppenalty_ex = milli( v ); i++; break;
			case 'h': so->poffset = milli( v ); i++; break;
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'E': po->nguidetree = atoi( v ); i++; break;
			case 'F': po->use_fft = 1; break;
			case 'G': po->force_fft = 1; break;
			case 'X': po->sueff = atof( v ); i++; break;
			case 'O': po->outgap = 0; break;
			case 'u': po->unweighted = 1; break;
			case 'L': po->legacygapcost = 1; break;
			case 'I': po->nadd = atoi( v ); i++; break;
			case 'Y': po->keeplength = 1; break;
			case 'K': po->addprofile = 0; break;
			case 'C':   /* -C N or -C N-M: N for the distances, M for the tree */
				po->nthreads = po->nthreadstb = atoi( v );
				if( strchr( v, '-' ) ) po->nthreadstb = atoi( strchr( v, '-' ) + 1 );
				i++;
				break;
			case 'q': case 's': case 'W': case 'x': i++; break;
			default: break;
		}
	}
}

/* Substitution model and gap penalty options shared by the stages. */
static int model_arg( char c, const char *v, scoring_opts *so, char *seqtype )
{
	switch( c )
	{
		case 'b': so->model = SCORING_BLOSUM; so->nblosum = atoi( v ); return 1;
		case 'j': so->model = SCORING_JTT; so->pamN = atoi( v ); return 1;
		case 'm': so->model = SCORING_TM; so->pamN = atoi( v ); return 1;
		case 'k': so->kimuraR = atoi( v ); return 1;
		case 'f': so->ppenalty = milli( v ); return 1;
		case 'g': so->ppenalty_ex = milli( v ); return 1;
		case 'h': so->poffset = milli( v ); return 1;
		case 'a': so->fmodel = 1; return 0;
		case ':': so->nwildcard = 1; return 0;
		case 'D': *seqtype = 'd'; return 0;
		case 'P': *seqtype = 'p'; return 0;
		default: return -1;
	}
}

/* dndpre's option parser (only what affects the distances) */
static void dndpre_args_to_opts( const argvec *av, scoring_opts *so, int *maxdist, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	*maxdist = 1;
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'M': *maxdist = atoi( v ); i++; break;
			case 'K': break;   /* no argument in dndpre */
			case 'y': case 'I': case 'i': case 'C': i++; break;
			default: break;
		}
	}
}

/* dvtditr's option parser */
static void dvtditr_args_to_opts( const argvec *av, scoring_opts *so, refine_opts *ro, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	so->RNAppenalty = so->RNAppenalty_ex = so->RNApthr = SCORING_NOTSPECIFIED;
	refine_opts_default( ro );
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'Q':
				so->penalty_shift_factor = atof( v );
				if( so->penalty_shift_factor < 100.0 && so->penalty_shift_factor != 2.0 )
					so->penalty_shift_factor = 2.0;
				i++; break;
			case 'c': so->consweight_multi = atof( v ); i++; break;
			case 'z': so->fftThreshold = atoi( v ); i++; break;
			case 'w': so->fftWinSize = atoi( v ); i++; break;
			case 'I': ro->niter = atoi( v ); i++; break;
			case 'X': ro->sueff = atof( v ); i++; break;
			case 'W': ro->minimumweight = atof( v ); i++; break;
			case 'u': ro->unweighted = 1; break;
			case 't': i++; break;   /* random seed (0) */
			case 'L': ro->legacygapcost = 1; break;
			case 'N': ro->nevermemsave = 1; break;
			case 'l': ro->constraint = 1; ro->fastathreshold = atof( v ); i++; break;
			case 'K': ro->nadd = atoi( v ); i++; break;
			case 'B': ro->bunkatsu = 0; break;
			case 'C': ro->nthreads = atoi( v ); i++; break;   /* numthreadsit */
			case 's': ro->specificity = atof( v ); i++; break;
			case 'E': case 'p': i++; break;
			default: break;
		}
	}
}

/* --threadit default: upstream's script uses min(N, 8).  Each refinement
 * thread holds an alignment copy plus L x L DP matrices.  With the pair
 * strategies (L/G/E-INS-i) threads past 4 are mostly cancelled speculative
 * trials (BB30013 L-INS-i: refinement 3.5 s / 191 MiB peak at 4, 3.4 s /
 * 346 MiB at 8): cap 4.  FFT-NS-i / NW-NS-i gain ~28% from 8 on alignments
 * up to ~2000 columns for 40-150 MiB more (BB30003, BB30013); longer ones
 * gain 8-25% but nearly double the peak (BB40049, 5789 columns: 23.0 s /
 * 1045 MiB -> 17.7 s / 1932 MiB): cap 8 only up to 2000 columns.  The
 * thread count never changes the output. */
static int refine_threads( const options *o, int alnlen )
{
	int cap = !strcmp( o->distance, "ktuples" ) && alnlen <= 2000 ? 8 : 4;
	if( o->numthreadsit >= 0 ) return o->numthreadsit;
	return o->numthreads < cap ? o->numthreads : cap;
}

/* dndpre -y $distformat $seqtype $model -M 2 -C $numthreads
 * dvtditr -W $minimumweight $bunkatsuopt -E $fixthreshold -s $unalignlevel
 *   $legacygapopt $mergearg $outnum -C $numthreadsit -t $randomseed $rnaoptit
 *   $memopt $scorecalcopt $localparam -z 50 $seqtype $model -f "-"$gop
 *   -Q $spfactor -h $aof -I $iterate $weightopt $treeinopt $algoptit $treealg
 *   -p $parallelizationstrategy $scoreoutarg -K $nadd
 * Replaces *aln (and *order) with the refined alignment. */
static void iterative_refinement( const options *o, char seqtype, int nseq, char ***aln, int **order,
                                  hdist **hat2, localhom **hat3 )
{
	argvec av = { 0, 0, NULL };
	scoring_opts so;
	refine_opts ro;
	scoring sc;
	char buf[512], **refined;
	hdist **dist;
	int maxdist, i;
	/* FFT-NS-i: distances from the alignment (dndpre); also after PartTree */
	int ktuples = !strcmp( o->distance, "ktuples" ) || !strcmp( o->distance, "parttree" );

	if( nseq < 2 )
	{
		/* dndpre refuses a single sequence; dvtditr writes it unchanged */
		if( ktuples ) die( "At least 2 sequences should be input!\nOnly %d sequence found.", nseq );
		fprintf( stderr, "Warning: Only %d sequence found.\n", nseq );
		if( hat2 ) halfmtx_free( hat2, nseq );
		return;
	}

	/* dvtditr refuses rows of unequal length, which tbfast leaves when a gap
	 * extension so large that nothing is worth aligning (--gep 1.0 on DNA)
	 * makes it merge without gaps.  Checked before the distances, which
	 * assume equal lengths; upstream's dndpre runs first but the result is
	 * the same exit 1. */
	for( i=1; i<nseq; i++ )
		if( strlen( (*aln)[i] ) != strlen( (*aln)[0] ) )
			die( "Input pre-aligned data" );

	if( ktuples )
	{
		av_push( &av, "dndpre" );
		av_words( &av, "-y hat2" );
		av_words( &av, o->seqtype );
		av_words( &av, o->sbstmodel );
		av_words( &av, o->kappa );
		av_words( &av, o->fmodel );
		av_words( &av, o->nmodel );
		snprintf( buf, sizeof buf, "-M 2 -C %d", o->numthreads );
		av_words( &av, buf );
		dndpre_args_to_opts( &av, &so, &maxdist, &seqtype );
		so.seqtype = seqtype;
		so.aamtx = o->aamtx;
		if( scoring_init( &sc, &so, nseq, *aln ) ) exit( 1 );
		dist = refine_distance_matrix( &sc, nseq, *aln, maxdist, o->numthreads );
		av_free( &av );
	}
	else
	{
		if( !hat2 ) die( "Make hat2." );
		dist = hat2;
	}

	av_push( &av, "dvtditr" );
	av_words( &av, "-W 0.00001" );
	if( o->nadd > 0 ) av_words( &av, "-B" );   /* $bunkatsuopt */
	snprintf( buf, sizeof buf, "-E 0.0 -s %s", o->unalignlevel );
	av_words( &av, buf );
	av_words( &av, o->legacygapopt );
	snprintf( buf, sizeof buf, "-C %d -t 0 -F", refine_threads( o, (int)strlen( (*aln)[0] ) ) );
	av_words( &av, buf );
	if( !ktuples )
	{
		snprintf( buf, sizeof buf, "-l %s", o->weighti );   /* $localparam */
		av_words( &av, buf );
	}
	av_words( &av, "-z 50" );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel );
	av_words( &av, o->kappa );
	av_words( &av, o->fmodel );
	av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-f -%s -Q %s -h %s -I %d", o->gop, o->spfactor, o->aof, o->iterate );
	av_words( &av, buf );
	av_words( &av, o->weightopt );
	av_words( &av, o->treealg );
	snprintf( buf, sizeof buf, "-p BAATARI2 -K %d", o->nadd );
	av_words( &av, buf );
	dvtditr_args_to_opts( &av, &so, &ro, &seqtype );
	if( ro.fastathreshold < 0.0001 ) ro.constraint = 0;
	so.seqtype = seqtype;
	so.aamtx = o->aamtx;
	if( scoring_init( &sc, &so, nseq, *aln ) ) exit( 1 );
	if( ro.constraint && !hat3 ) die( "Make hat3." );
	free( *order );
	if( o->treeout )
	{
		ro.treenames = o->treenames;
		ro.newick = o->newick;
	}
	if( o->mergetable ) ro.merge = &o->merge;
	refine_alignment( &ro, &sc, nseq, *aln, dist, ro.constraint ? hat3 : NULL, &refined, order );
	av_free( &av );

	for( i=0; i<nseq; i++ ) free( (*aln)[i] );
	free( *aln );
	*aln = refined;
}

/* pairlocalalign's option parser (the part of tbfast's argv between '_') */
static void pair_args_to_opts( const argvec *av, int from, int to, scoring_opts *so, pairwise_opts *po, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_OP = so->ppenalty_ex = so->ppenalty_EX = so->poffset = SCORING_NOTSPECIFIED;
	so->RNAppenalty = so->RNApthr = SCORING_NOTSPECIFIED;
	so->penalty_shift_factor = 1000.0;
	pairwise_opts_default( po );
	for( i=from; i<to; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < to ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'O': so->ppenalty_OP = milli( v ); i++; break;
			case 'E': so->ppenalty_EX = milli( v ); i++; break;
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'l': if( atof( v ) < 0.00001 ) po->store_localhom = 0; i++; break;
			case 'u': po->specificity = atof( v ); i++; break;
			case 'C': po->nthreads = atoi( v ); i++; break;
			case 'L': po->alg = PAIRWISE_LOCAL; break;
			case 'A': po->alg = PAIRWISE_GLOBAL; break;
			case 'N': po->alg = PAIRWISE_GENAF; break;
			case 'Z': po->naivescore = 1; break;
			default: break;
		}
	}
}

/* tbfast's own options (after the second '_') */
static void tbfast_args_to_opts( const argvec *av, int from, scoring_opts *so, tbfast_opts *to, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_dist = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	so->RNAppenalty = so->RNAppenalty_ex = so->RNApthr = SCORING_NOTSPECIFIED;
	so->penalty_shift_factor = 1000.0;
	for( i=from; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'V': so->ppenalty_dist = milli( v ); i++; break;
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'W': to->minimumweight = atof( v ); i++; break;
			case 'X': to->sueff = atof( v ); i++; break;
			case 'l': to->fastathreshold = atof( v ); i++; break;
			case 's': to->specificity = atof( v ); i++; break;
			case '+': to->outputhat23 = atoi( v ); i++; break;
			case 'C': to->nthreads = atoi( v ); i++; break;
			case 'O': to->outgap = 0; break;
			case 'u': to->unweighted = 1; break;
			case 'L': to->legacygapcost = 1; break;
			case 'I': to->nadd = atoi( v ); i++; break;
			case 'Y': to->keeplength = 1; break;
			case 'K': to->addprofile = 0; break;
			default: break;
		}
	}
}

/* tbfast _ <pairlocalalign options> _ -+ $iterate <tbfast options>
 * (mafft.tmpl, distance = local / global / localgenaf).  Replaces *aln. */
/* --retree 0: the output is the input itself (disttbfast/tbfast -T write
 * the sequences they read); drop whatever the aligner returned */
static void keep_input( int n, char ***alnseq, char ***inseq )
{
	int i;
	if( *alnseq )
	{
		for( i=0; i<n; i++ ) free( (*alnseq)[i] );
		free( *alnseq );
	}
	*alnseq = *inseq;
	*inseq = NULL;
}

static int run_tbfast( const options *o, char *seqtype, int nseq, char **seq, char ***aln, int **order,
                       hdist ***hat2, localhom ***hat3, add_gappos ***deletelist )
{
	argvec av = { 0, 0, NULL };
	scoring_opts sop, so;
	scoring scpair, sc;
	tbfast_opts to;
	char buf[1024];
	int i, us[2] = { -1, -1 }, nus = 0, rc;
	char pseqtype = *seqtype, tseqtype = *seqtype;

	av_push( &av, "tbfast" );
	av_push( &av, "_" );
	snprintf( buf, sizeof buf, "-u %s -l %s -C %d", o->unalignlevel, o->weighti, o->numthreads );
	av_words( &av, buf );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel );
	av_words( &av, o->kappa );
	av_words( &av, o->fmodel );
	av_words( &av, o->nmodel );
	if( !strcmp( o->distance, "global" ) )
		snprintf( buf, sizeof buf, "-g %s -f %s -Q %s -h %s -A %s", o->pgexp, o->pggop, o->spfactor, o->pgaof, o->usenaivepairscore );
	else if( !strcmp( o->distance, "local" ) )
		snprintf( buf, sizeof buf, "-g %s -f %s -Q %s -h %s -L %s", o->lexp, o->lgop, o->spfactor, o->laof, o->usenaivepairscore );
	else
		snprintf( buf, sizeof buf, "-g %s -f %s -Q %s -h %s -O %s -E %s -N %s", o->lexp, o->lgop, o->spfactor, o->laof,
		          o->LGOP, o->LEXP, o->usenaivepairscore );
	av_words( &av, buf );
	av_push( &av, "_" );
	snprintf( buf, sizeof buf, "-+ %d -W 0.00001 -V -%s -s %s", o->iterate, o->gopdist, o->unalignlevel );
	av_words( &av, buf );
	av_words( &av, o->legacygapopt );
	if( strcmp( o->distance, "global" ) ) av_words( &av, o->termgapopt );
	if( o->nadd > 0 )
	{
		snprintf( buf, sizeof buf, "%s %d", o->addprofile ? "-I" : "-K -I", o->nadd );   /* $addarg */
		av_words( &av, buf );
		if( o->keeplength ) av_words( &av, "-Y" );        /* $add2ndhalfarg */
	}
	snprintf( buf, sizeof buf, "-C %d", o->numthreadstb );
	av_words( &av, buf );
	av_words( &av, o->weightopt );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel );
	av_words( &av, o->kappa );
	av_words( &av, o->fmodel );
	av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-f -%s -Q %s -h %s", o->gop, o->spfactor, o->aof );
	av_words( &av, buf );
	av_words( &av, o->forcefft ? " -G " : o->fft ? " -F " : " " );
	snprintf( buf, sizeof buf, "-l %s", o->weighti );
	av_words( &av, buf );
	av_words( &av, o->treealg );

	for( i=1; i<av.n && nus<2; i++ ) if( av.v[i][0] == '_' ) us[nus++] = i;

	tbfast_opts_default( &to );
	pair_args_to_opts( &av, us[0]+1, us[1], &sop, &to.pair, &pseqtype );
	tbfast_args_to_opts( &av, us[1]+1, &so, &to, &tseqtype );
	to.noalign = o->noalign;
	if( o->treeout )
	{
		to.treenames = o->treenames;
		to.newick = o->newick;
	}
	if( to.fastathreshold < 0.0001 && !to.noalign ) unsupported( "--weighti 0" );
	av_free( &av );

	sop.seqtype = pseqtype;
	so.seqtype = tseqtype;
	sop.aamtx = o->aamtx;
	if( scoring_init( &scpair, &sop, nseq, seq ) ) exit( 1 );
	so.aamtx = o->aamtx;
	if( scoring_init( &sc, &so, nseq, seq ) ) exit( 1 );
	*seqtype = tseqtype;
	if( o->mergetable ) to.merge = &o->merge;
	rc = tbfast_align( &to, &scpair, &sc, nseq, seq, aln, order, hat2, hat3, deletelist );
	return rc;
}

/* addsingle's option parser */
static void addsingle_args_to_opts( const argvec *av, scoring_opts *so, addsingle_opts *ao, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty = so->ppenalty_ex = so->poffset = SCORING_NOTSPECIFIED;
	so->ppenalty_dist = 0;   /* not set by addsingle (global default) */
	so->RNAppenalty = so->RNAppenalty_ex = so->RNApthr = SCORING_NOTSPECIFIED;
	so->penalty_shift_factor = 1000.0;
	addsingle_opts_default( ao );
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'I': ao->nadd = atoi( v ); i++; break;
			case 'l': ao->fastathreshold = atof( v ); ao->constraint = 1; i++; break;
			case 'X': ao->sueff = atof( v ); i++; break;
			case 'O': ao->outgap = 0; break;
			case 'V': ao->allowlongadds = 1; break;
			case 'p': ao->smoothing = 1; break;
			case 'Y': ao->keeplength = 1; break;
			case 'u': ao->unweighted = 1; break;
			case 'F': ao->use_fft = 1; break;
			case 'G': ao->force_fft = ao->use_fft = 1; break;
			case 'N': ao->nevermemsave = 1; break;
			case 'L': ao->legacygapcost = 1; break;
			case 'd': case 'K': break;   /* multidist, addprofile = 0 */
			case 'C': ao->nthreads = atoi( v ); i++; break;
			case 'W': i++; break;
			default: break;
		}
	}
	if( ao->fastathreshold < 0.0001 ) ao->constraint = 0;
}

/* A growing string written with printf formats (open_memstream is not
 * available on Windows). */
typedef struct { char *s; size_t len, cap; } strbuf;

static void sb_printf( strbuf *b, const char *fmt, ... )
{
	va_list ap;
	int n;
	va_start( ap, fmt );
	n = vsnprintf( NULL, 0, fmt, ap );
	va_end( ap );
	if( n < 0 ) die( "imafft: output formatting failed" );
	if( b->len + (size_t)n + 1 > b->cap )
	{
		b->cap = ( b->len + (size_t)n + 1 ) * 2;
		b->s = realloc( b->s, b->cap );
		if( !b->s ) die( "imafft: out of memory" );
	}
	va_start( ap, fmt );
	vsnprintf( b->s + b->len, (size_t)n + 1, fmt, ap );
	va_end( ap );
	b->len += (size_t)n;
}

/* reconstructdeletemap (--mapout): for each added sequence, every residue
 * of the sequence as the aligner read it (addbk: seq without gaps), its
 * position, and its column in the result, or '-' if --keeplength deleted
 * it.  names/seq/aln: all n sequences as the aligner read and wrote them
 * (input order); deletelist: per added sequence.  Returns a malloc'd text. */
static char *deletemap_text( int n, int nadd, char **names, char **seq, char **aln, add_gappos **deletelist )
{
	strbuf sb = { NULL, 0, 0 };
	int i, j, p, len, gaplen;

	for( i=0; i<nadd; i++ )
	{
		const char *s, *nameptr = names[n-nadd+i], *tmpptr;
		const char *realn = aln[n-nadd+i];
		char *addbk = xmalloc( strlen( seq[n-nadd+i] ) + 1 ), *gapped, *q;

		for( s=seq[n-nadd+i], q=addbk; *s; s++ ) if( *s != '-' ) *q++ = *s;   /* gappick0 */
		*q = 0;
		len = (int)strlen( addbk );
		gapped = xmalloc( len + 1 );
		memset( gapped, 0, len + 1 );

		if( ( tmpptr = strstr( nameptr, "_oe_" ) ) ) nameptr = tmpptr + 4;
		sb_printf( &sb, ">%s\n", nameptr );
		sb_printf( &sb, "# letter, position in the original sequence, position in the reference alignment\n" );
		for( j=0; ( p = deletelist[i][j].pos ) != -1; j++ )
		{
			gaplen = deletelist[i][j].len;
			while( gaplen-- ) gapped[p++] = '-';
		}
		for( j=0, p=0; j<len; j++ )
		{
			while( realn[p] == '-' ) p++;
			if( gapped[j] == '-' )
				sb_printf( &sb, "%c, %d, -\n", addbk[j], j+1 );
			else
			{
				sb_printf( &sb, "%c, %d, %d\n", addbk[j], j+1, p+1 );
				p++;
			}
		}
		free( gapped );
		free( addbk );
	}
	if( !sb.s ) { sb.s = xmalloc( 1 ); sb.s[0] = 0; }
	return sb.s;
}

/* --add*: the existing sequences must form an alignment (pairlocalalign()) */
static int add_check_aligned( int nseq, int nadd, char **seq )
{
	int i;
	for( i=nseq-nadd-1; i>0; i-- )
		if( strlen( seq[i] ) != strlen( seq[0] ) )
		{
			fprintf( stderr, "#################################################################################\n" );
			fprintf( stderr, "# ERROR!                                                                       \n" );
			fprintf( stderr, "# For the --add option, the original%4d sequences must be aligned              \n", nseq-nadd );
			fprintf( stderr, "#################################################################################\n" );
			return -1;
		}
	return 0;
}

/* --addfragments / --addlong / --addfull.  With the default "multi" pair mode:
 *   dndpre -y hat2 $model -M 2 $addarg -C $numthreads $seqtype $model -g $lexp -f $lgop -h $laof $usenaivepairscore
 *   pairlocalalign $localparam $addarg -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -Y $usenaivepairscore
 *   addsingle -Q 100 $legacygapopt -d -O $addsinglearg $addarg $add2ndhalfarg -C $numthreads $weightopt
 *     $seqtype $model -f -$gop -h $aof $param_fft $localparam $treealg
 * --localpair: all pairs, and addsingle without -d:
 *   pairlocalalign $localparam $addarg -C $numthreads $seqtype $model -g $lexp -f $lgop -Q $spfactor -h $laof -L $usenaivepairscore
 *   addsingle -Q 100 $legacygapopt -O ... (as above)
 * --6merpair: addsingle computes 6-mer distances itself ($localparam is empty):
 *   addsingle -Q 100 $legacygapopt -W $tuplesize -O ... (as above) */
static int run_addsingle( const options *o, char *seqtype, int nseq, char **seq, char ***aln, int **order,
                          add_gappos ***deletelist )
{
	argvec av = { 0, 0, NULL };
	char buf[1024], addarg[256], localparam[64];
	scoring_opts so;
	scoring sc;
	int maxdist, naive = 0, i, rc, nadd = o->nadd, norg = nseq - o->nadd;
	int multi = !strcmp( o->distance, "multi" ), ktuples = !strcmp( o->distance, "ktuples" );
	hdist **iscore = NULL, **dist;
	double **nscore = NULL;
	localhom **lh, **lhr = NULL;
	pairwise_opts po;
	addsingle_opts ao;
	char st;

	/* An existing alignment with no residue at all makes upstream's addsingle
	   crash (segmentation fault, exit 1) on every route; stop the same way. */
	for( i = 0; i < norg; i++ ) if( seq[i][strspn( seq[i], "-" )] ) break;
	if( i == norg ) die( "\naddsingle: the existing alignment has no residue (upstream crashes here).\n" );

	snprintf( addarg, sizeof addarg, "-K -I %d%s", nadd, o->fragment == 1 ? " -g -0.01" : "" );
	if( ktuples ) localparam[0] = 0;
	else snprintf( localparam, sizeof localparam, "-l %s", o->weighti );

	if( multi )
	{
	/* dndpre (the added sequences are ignored) */
	av_push( &av, "dndpre" );
	av_words( &av, "-y hat2" );
	av_words( &av, o->sbstmodel ); av_words( &av, o->kappa ); av_words( &av, o->fmodel ); av_words( &av, o->nmodel );
	av_words( &av, "-M 2" );
	av_words( &av, addarg );
	snprintf( buf, sizeof buf, "-C %d", o->numthreads );
	av_words( &av, buf );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel ); av_words( &av, o->kappa ); av_words( &av, o->fmodel ); av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-g %s -f %s -h %s %s", o->lexp, o->lgop, o->laof, o->usenaivepairscore );
	av_words( &av, buf );
	st = *seqtype;
	dndpre_args_to_opts( &av, &so, &maxdist, &st );
	for( i=1; i<av.n; i++ ) if( !strcmp( av.v[i], "-Z" ) ) naive = 1;
	av_free( &av );
	so.seqtype = st;
	so.aamtx = o->aamtx;
	if( scoring_init( &sc, &so, norg, seq ) ) exit( 1 );
	if( scoring_check_alphabet( &sc, norg, seq ) ) exit( 1 );
	for( i=1; i<norg; i++ )
		if( strlen( seq[i] ) != strlen( seq[0] ) )
		{
			fprintf( stderr, "Not aligned!\n" );
			exit( 1 );
		}
	iscore = refine_distance_matrix_ex( &sc, norg, seq, maxdist, naive, o->numthreads );
	}

	if( !ktuples )
	{
	/* pairlocalalign -Y (multi) or -L (local) */
	av_push( &av, "pairlocalalign" );
	av_words( &av, localparam );
	av_words( &av, addarg );
	snprintf( buf, sizeof buf, "-C %d", o->numthreads );
	av_words( &av, buf );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel ); av_words( &av, o->kappa ); av_words( &av, o->fmodel ); av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-g %s -f %s -Q %s -h %s %s %s", o->lexp, o->lgop, o->spfactor, o->laof, multi ? "-Y" : "-L",
	          o->usenaivepairscore );
	av_words( &av, buf );
	st = *seqtype;
	pair_args_to_opts( &av, 1, av.n, &so, &po, &st );
	av_free( &av );
	so.seqtype = st;
	so.aamtx = o->aamtx;
	if( scoring_init( &sc, &so, nseq, seq ) ) exit( 1 );
	if( scoring_check_alphabet( &sc, nseq, seq ) ) exit( 1 );
	po.alg = PAIRWISE_LOCAL;
	if( multi )
	{
		double **rdist = xmalloc( ( norg > 0 ? norg : 1 ) * sizeof( double * ) );
		for( i=0; i<norg; i++ ) rdist[i] = xmalloc( ( nadd > 0 ? nadd : 1 ) * sizeof( double ) );
		lh = lh_rect_new( norg, nadd );
		pairwise_add( &po, &sc, nseq, nadd, seq, rdist, lh );
		nscore = rectmtx_hat2_roundtrip( rdist, norg, nadd );
		lhr = po.store_localhom ? lh_rect_hat3_roundtrip( lh, norg, nadd ) : lh_rect_new( norg, nadd );
		lh_rect_free( lh, norg, nadd );
		for( i=0; i<norg; i++ ) free( rdist[i] );
		free( rdist );
	}
	else
	{
		if( add_check_aligned( nseq, nadd, seq ) ) exit( 1 );   /* pairlocalalign() */
		dist = halfmtx_alloc( nseq );
		lh = lh_table_new( nseq );
		pairwise_all( &po, &sc, nseq, seq, dist, lh );
		iscore = halfmtx_hat2_roundtrip( dist, nseq );
		lhr = po.store_localhom ? lh_full_hat3_roundtrip( lh, nseq ) : lh_rect_new( nseq, nseq );
		lh_table_free( lh, nseq );
		halfmtx_free( dist, nseq );
	}
	}

	/* addsingle -d */
	av_push( &av, "addsingle" );
	av_words( &av, "-Q 100" );
	av_words( &av, o->legacygapopt );
	if( multi ) av_words( &av, "-d" );
	if( ktuples )
	{
		snprintf( buf, sizeof buf, "-W %d", o->tuplesize );
		av_words( &av, buf );
	}
	av_words( &av, "-O" );
	if( o->fragment == -1 || o->fragment == -2 ) av_words( &av, "-V" );   /* $addsinglearg */
	av_words( &av, addarg );
	if( o->keeplength ) av_words( &av, "-Y" );
	if( o->fragment == -2 ) av_words( &av, "-p" );
	snprintf( buf, sizeof buf, "-C %d", o->numthreads );
	av_words( &av, buf );
	av_words( &av, o->weightopt );
	av_words( &av, o->seqtype );
	av_words( &av, o->sbstmodel ); av_words( &av, o->kappa ); av_words( &av, o->fmodel ); av_words( &av, o->nmodel );
	snprintf( buf, sizeof buf, "-f -%s -h %s", o->gop, o->aof );
	av_words( &av, buf );
	av_words( &av, o->forcefft ? " -G " : o->fft ? " -F " : " " );
	av_words( &av, localparam );
	av_words( &av, o->treealg );
	st = *seqtype;
	addsingle_args_to_opts( &av, &so, &ao, &st );
	av_free( &av );
	so.seqtype = st;
	*seqtype = st;
	so.aamtx = o->aamtx;
	if( scoring_init( &sc, &so, nseq, seq ) ) exit( 1 );
	if( ktuples )   /* ktupledistancematrix, inside addsingle */
	{
		int nunknown;
		if( scoring_check_alphabet( &sc, nseq, seq ) ) exit( 1 );
		if( add_check_aligned( nseq, nadd, seq ) ) exit( 1 );
		iscore = halfmtx_alloc( norg );
		nscore = xmalloc( ( norg > 0 ? norg : 1 ) * sizeof( double * ) );
		for( i=0; i<norg; i++ ) nscore[i] = xmalloc( ( nadd > 0 ? nadd : 1 ) * sizeof( double ) );
		kmer_distance_add( &sc, nseq, norg, seq, iscore, nscore, &nunknown, o->numthreads );
	}
	rc = addsingle_align( &ao, &sc, nseq, seq, iscore, nscore, ao.constraint ? lhr : NULL, aln, order, deletelist );

	if( nscore )
	{
		halfmtx_free( iscore, norg );
		for( i=0; i<norg; i++ ) free( nscore[i] );
		free( nscore );
	}
	else
		halfmtx_free( iscore, nseq );
	if( multi ) lh_rect_free( lhr, norg, nadd );
	else if( lhr ) lh_rect_free( lhr, nseq, nseq );
	return rc;
}

/* ------------------------------------------------------------------------ */
/* main                                                                      */

/* splittbfast's option parser */
static void splittbfast_args_to_opts( const argvec *av, scoring_opts *so, parttree_opts *po, char *seqtype )
{
	int i;
	scoring_opts_default( so );
	so->ppenalty_dist = 0;   /* not set by splittbfast (global, 0); unused there */
	parttree_opts_default( po );
	for( i=1; i<av->n; i++ )
	{
		const char *a = av->v[i], *v = ( i + 1 < av->n ) ? av->v[i+1] : "0";
		int r;
		if( a[0] != '-' || !a[1] || a[2] ) continue;
		if( ( r = model_arg( a[1], v, so, seqtype ) ) >= 0 ) { i += r; continue; }
		switch( a[1] )
		{
			case 'Q': so->penalty_shift_factor = atof( v ); i++; break;
			case 'p': po->picksize = atoi( v ); i++; break;
			case 's': po->classsize = atoi( v ); i++; break;
			case 'X': po->sueff = atof( v ); i++; break;
			case 'U': po->doalign = 1; break;
			case 'Z': po->fromaln = 1; break;
			case 'x': po->reorder = 0; break;
			case 'N': po->nevermemsave = 1; break;
			case 'L': po->legacygapcost = 1; break;
			case 'i': i++; break;
			default: break;
		}
	}
}

/* --parttree / --dpparttree: splittbfast, then (cycle > 1) splittbfast -Z
 * on its own output:
 *   splittbfast $legacygapopt [-Z] $algopt $splitopt $partorderopt
 *     $parttreeoutopt $memopt $seqtype $model -f "-"$gop -Q $spfactor
 *     -h $aof -p $partsize -s $groupsize $treealg $outnum -i infile */
static int run_parttree( const options *o, const char *input, size_t inlen, seqset *out )
{
	seqset in;
	char *text = NULL;
	size_t textlen = inlen;
	int pass, i, npass = o->cycle > 1 ? o->cycle : 1;

	memset( &in, 0, sizeof in );
	for( pass=0; pass<npass; pass++ )
	{
		argvec av = { 0, 0, NULL };
		char buf[512], seqtype = 0;
		scoring_opts so;
		parttree_opts po;
		scoring sc;

		av_push( &av, "splittbfast" );
		av_words( &av, o->legacygapopt );
		if( pass > 0 ) av_words( &av, "-Z" );
		if( o->partdist == 'l' ) av_words( &av, "-U" );
		if( !o->partreorder ) av_words( &av, "-x" );
		av_words( &av, o->seqtype );
		av_words( &av, o->sbstmodel );
		av_words( &av, o->kappa );
		av_words( &av, o->fmodel );
		av_words( &av, o->nmodel );
		snprintf( buf, sizeof buf, "-f -%s -Q %s -h %s -p %d -s %d", o->gop, o->spfactor, o->aof, o->partsize, o->groupsize );
		av_words( &av, buf );
		av_words( &av, o->treealg );
		av_words( &av, "-i infile" );
		splittbfast_args_to_opts( &av, &so, &po, &seqtype );
		po.nthreads = o->numthreads;
		av_free( &av );
	
		/* each pass reads its input (the previous pass's output) afresh */
		seqset_free( &in );
		if( seqset_parse_input( &in, pass ? text : input, textlen, &seqtype ) ) return -1;
		free( text );
		text = NULL;
		so.seqtype = seqtype;
		so.aamtx = o->aamtx;
		if( scoring_init( &sc, &so, in.n, in.seq ) ) return -1;
		if( parttree_run( &po, &sc, in.n, in.name, in.seq ) ) return -1;
		if( pass + 1 < npass ) text = seqset_to_fasta( &in, &textlen );
	}
	/* Group titles can have 255 characters; f2cl reads them back with at
	 * most 254, but the script skips f2cl for "-f -l -1" (cat pre). */
	if( !( o->outputformat == OUT_FASTA && o->linelength == -1 ) )
		for( i=0; i<in.n; i++ )
			if( strlen( in.name[i] ) > 254 ) in.name[i][254] = 0;
	*out = in;
	return 0;
}

/* --merge: the rows of each sub-MSA must have equal lengths (upstream:
 * FFT-NS-1/2 writes nothing and exits 0, the other strategies exit 1) */
static void check_merge_groups( const merge_table *t, const char *input, size_t inlen, const char *path )
{
	seqset s;
	int g, k;
	memset( &s, 0, sizeof s );
	seqset_parse_raw( &s, input, inlen );
	for( g=0; g<t->n; g++ )
	{
		long len0 = -1;
		for( k=0; t->groups[g][k]>-1; k++ )
		{
			const char *p;
			long l = 0;
			if( t->groups[g][k] >= s.n ) continue;
			for( p=s.seq[t->groups[g][k]]; *p; p++ ) if( !isspace( (unsigned char)*p ) ) l++;
			if( len0 < 0 ) len0 = l;
			else if( l != len0 )
				reject( "%s, group %d: sequences %d and %d have different lengths (%ld and %ld); "
				        "the rows of a sub-alignment must be aligned", path, g+1,
				        t->groups[g][0]+1, t->groups[g][k]+1, len0, l );
		}
	}
	seqset_free( &s );
}

/* --quiet: upstream sends all of stderr to /dev/null, fatal errors
 * included.  cmafft keeps stderr in a temporary file instead and, if the
 * run fails, prints the end of it (where the error is). */
static FILE *quiet_log;
static int run_ok;

static void quiet_flush( void )
{
	char tail[4096];
	long size, from;
	size_t n, k = 0;
	if( !quiet_log || run_ok || fatal_shown ) return;
	fflush( stderr );
	fseek( quiet_log, 0, SEEK_END );
	size = ftell( quiet_log );
	from = size > (long)sizeof tail ? size - (long)sizeof tail : 0;
	fseek( quiet_log, from, SEEK_SET );
	n = fread( tail, 1, sizeof tail, quiet_log );
	if( from > 0 ) { while( k < n && tail[k] != '\n' ) k++; if( k < n ) k++; }   /* whole lines */
	{
		/* the last 12 lines: the error, not the progress before it */
		size_t e = n, lines = 0;
		if( e > k && tail[e-1] == '\n' ) e--;
		while( e > k && lines < 12 ) { e--; if( tail[e] == '\n' ) lines++; }
		if( lines == 12 ) k = e + 1;
	}
	fwrite( tail + k, 1, n - k, error_stream );
	fflush( error_stream );
}

static void quiet_start( void )
{
	int fd;
	fflush( stderr );
	fd = dup( fileno( stderr ) );
	quiet_log = tmpfile();
	if( fd >= 0 && quiet_log && ( error_stream = fdopen( fd, "w" ) ) && dup2( fileno( quiet_log ), fileno( stderr ) ) >= 0 )
	{
		atexit( quiet_flush );
		return;
	}
	/* no temporary file: progress and errors both silenced, as upstream */
	if( quiet_log ) fclose( quiet_log );
	quiet_log = NULL;
	error_stream = NULL;
	if( !freopen( NULL_DEVICE, "w", stderr ) ) die( "imafft: cannot silence stderr" );
}

/* a write error (disk full, closed pipe, ...) must not end in status 0 */
static void close_output( FILE *fp, const char *what )
{
	if( fflush( fp ) || ferror( fp ) ) die( "imafft: error writing %s", what );
	if( fp != stdout && fclose( fp ) ) die( "imafft: error writing %s", what );
}

/* The .tree and .map files are extras next to the alignment, which is
 * already written: upstream copies them with cp and still exits 0 when
 * that fails, so a failure here is a warning, not an error. */
static void write_extra( const char *path, const char *text )
{
	FILE *fp = fopen( path, "wb" );
	int bad = !fp;
	if( fp )
	{
		fputs( text, fp );
		bad = fflush( fp ) || ferror( fp );
		bad = fclose( fp ) || bad;
	}
	if( bad ) fprintf( error_stream ? error_stream : stderr, "imafft: warning: cannot write %s\n", path );
}

int main( int argc, char **argv )
{
	options o;
	char *input, *strategy, **alnseq = NULL;
	size_t inlen;
	scoring sc;
	int nseq, cycledisttbfast, rc, *order = NULL;
	argvec av = { 0, 0, NULL };
	char buf[512];
	FILE *outfp;
	seqset aln, orig;
	out_options oo;
	add_gappos **deletelist = NULL;   /* _deletelist (--keeplength), for restoreu -Y */
	char *deletemap = NULL;           /* _deletemap (--mapout) */

#ifdef _WIN32
	/* LF line ends, as upstream writes them; no CR LF translation */
	_setmode( _fileno( stdin ), _O_BINARY );
	_setmode( _fileno( stdout ), _O_BINARY );
#endif
	char *newick = NULL;              /* infile.tree (--treeout) */

	parse_options( &o, argc, argv );
	o.newick = &newick;

	if( o.quiet ) quiet_start();

	if( o.addfile )
	{
		FILE *fp = fopen( o.addfile, "r" );
		if( !fp ) die( "mafft: Cannot open %s.\n", o.addfile );
		fclose( fp );
	}
	input = read_input( o.infile, &inlen );
	check_format( input, inlen );
	/* rows of an existing alignment (--add*, --merge) may be all gaps */
	validate_fasta( input, inlen, o.infile, ( o.anysymbol ? VF_ANYSYMBOL : 0 ) | ( o.addfile || o.mergetable ? VF_ALIGNED : 0 ) );
	if( o.addfile )
	{
		size_t alen;
		char *add = read_input( o.addfile, &alen );
		check_format( add, alen );
		validate_fasta( add, alen, o.addfile, ( o.anysymbol ? VF_ANYSYMBOL : 0 ) | ( o.addprofile ? VF_ALIGNED : 0 ) );
		append_addfile( add, alen, &input, &inlen, &o.nadd );
		if( o.nadd == 0 ) die( "Check %s", o.addfile );
	}
	nseq = count_titles( input, inlen );
	settle_options( &o, input, inlen, nseq );
	if( o.mergetable )
	{
		/* mergearg="-H $seedoffset"; "Impossible" with --add* */
		if( o.nadd > 0 ) die( "Impossible" );
		/* the stages stop at "Only 1 sequence found" before reading the
		 * table; setdirection (--adjustdirection) reads it regardless */
		if( ( nseq >= 2 || o.adjustdirection ) && merge_table_read( o.mergetext, nseq, &o.merge ) ) exit( 1 );
		if( nseq >= 2 || o.adjustdirection ) check_merge_groups( &o.merge, input, inlen, o.mergetable );
	}

	memset( &orig, 0, sizeof orig );
	if( o.anysymbol )
	{
		/* mv infile orig; replaceu $seqtype -i orig > infile */
		char *replaced;
		if( seqset_parse_casepreserve( &orig, input, inlen ) ) exit( 1 );
		replaced = anysymbol_replace( &orig, !strcmp( o.seqtype, "-D" ) ? 'd' : !strcmp( o.seqtype, "-P" ) ? 'p' : 0, &inlen );
		free( input );
		input = replaced;
	}

	if( o.adjustdirection )
	{
		/* makedirectionlist -F -C $numthreads -m -I $nadd -i infile -t 0.00 -r (5000 | 100 -d) -o a
		 * setdirection -d _direction -i infile; with anysymbol also -r on orig */
		seqset s;
		char *dir = direction_list( input, inlen, o.nadd, o.adjustdirection == 2, o.numthreads );
		if( !dir ) exit( 1 );
		if( o.mergetable )
		{
			/* setdirection -H: the sequences of a sub-MSA must share a direction */
			int g, k;
			for( g=0; g<o.merge.n; g++ )
				for( k=0; o.merge.groups[g][k]>-1; k++ )
					if( dir[o.merge.groups[g][k]] != dir[o.merge.groups[g][0]] )
						die( "\nDirection of nucleotide sequences seems to be inconsistent.\n"
						     "Sequences %d and %d are in sub alignment no.%d in your setting of --merge,\n"
						     "but their directions seem to be different.\n",
						     o.merge.groups[g][0]+1, o.merge.groups[g][k]+1, g+1 );
		}
		memset( &s, 0, sizeof s );
		if( seqset_parse_casepreserve( &s, input, inlen ) ) exit( 1 );
		direction_apply( &s, dir, 1 );
		free( input );
		input = seqset_to_fasta( &s, &inlen );
		seqset_free( &s );
		if( o.anysymbol ) direction_apply( &orig, dir, 0 );
		free( dir );
	}


	cycledisttbfast = o.cycle == 0 ? 1 : o.cycle;

	/* strategy name, as printed in the clustal header */
	{
		const char *prefix = !strcmp( o.distance, "global" ) ? "G-" : !strcmp( o.distance, "local" ) ? "L-"
		                   : !strcmp( o.distance, "multi" ) ? "Multi-"
		                   : !strcmp( o.distance, "localgenaf" ) ? "E-" : o.fft ? "FFT-" : "NW-";
		/* "large-" between the pair prefix and "I" (memsavetree=1) */
		char pre[32];
		const char *ins = strcmp( o.distance, "ktuples" ) && atof( o.weighti ) > 0.0 ? "I" : "";
		snprintf( pre, sizeof pre, "%s%s", prefix, o.memsavetree ? "large-" : "" );
		prefix = pre;
		if( o.iterate > 0 && !strcmp( o.distance, "parttree" ) )
			snprintf( buf, sizeof buf, "%sNS-%sPartTree-i", prefix, o.partdist == 'l' ? "DP" : "" );
		else if( o.iterate > 0 )
			snprintf( buf, sizeof buf, "%s%sNS-i", prefix, ins );
		else if( !strcmp( o.distance, "parttree" ) )
			snprintf( buf, sizeof buf, "%sNS-%sPartTree-%d", prefix, o.partdist == 'l' ? "DP" : "", o.cycle );
		else if( o.fragment == 1 || o.fragment == -1 || o.fragment == -2 )
			snprintf( buf, sizeof buf, "%s%sNS-%s", prefix, ins, o.fragment == 1 ? "fragment" : o.fragment == -1 ? "full" : "long" );
		else
			snprintf( buf, sizeof buf, "%s%sNS-%d", prefix, ins, o.cycle );
	}
	strategy = xstrdup( buf );

	if( !strcmp( o.distance, "parttree" ) )
	{
		rc = run_parttree( &o, input, inlen, &aln );
		if( rc != 0 ) exit( 1 );
		if( o.iterate > 0 && aln.n > 1 )
		{
			/* refine in the rows' current order: PartTree already wrote
			 * them in the requested output order */
			int *ord = NULL;
			iterative_refinement( &o, seqset_guess_type( &aln ), aln.n, &aln.seq, &ord, NULL, NULL );
			free( ord );
		}
		goto output;
	}

	if( o.fragment != 0 && o.nadd > 0 )
	{
		seqset in;
		char seqtype = !strcmp( o.seqtype, "-D" ) ? 'd' : !strcmp( o.seqtype, "-P" ) ? 'p' : 0;
		int i;

		memset( &in, 0, sizeof in );
		if( seqset_parse_input( &in, input, inlen, &seqtype ) ) exit( 1 );
		rc = run_addsingle( &o, &seqtype, in.n, in.seq, &alnseq, &order, ( o.anysymbol || o.mapout ) ? &deletelist : NULL );
		if( rc != 0 ) exit( 1 );
		if( o.mapout && deletelist && alnseq )
			deletemap = deletemap_text( in.n, o.nadd, in.name, in.seq, alnseq, deletelist );
		if( o.noalign ) keep_input( in.n, &alnseq, &in.seq );   /* addsingle -T */
		aln.n = in.n;
		aln.name = in.name;
		aln.seq = alnseq;
		if( in.seq ) for( i=0; i<in.n; i++ ) free( in.seq[i] );
		free( in.seq );
		goto output;
	}

	if( strcmp( o.distance, "ktuples" ) )
	{
		/* L-INS, G-INS, E-INS: tbfast (with pairlocalalign), then dvtditr */
		seqset in;
		char seqtype = !strcmp( o.seqtype, "-D" ) ? 'd' : !strcmp( o.seqtype, "-P" ) ? 'p' : 0;
		hdist **hat2 = NULL;
		localhom **hat3 = NULL;
		int i;

		memset( &in, 0, sizeof in );
		if( seqset_parse_input( &in, input, inlen, &seqtype ) ) exit( 1 );
		o.treenames = in.name;
		rc = run_tbfast( &o, &seqtype, in.n, in.seq, &alnseq, &order, &hat2, &hat3, ( o.anysymbol || o.mapout ) ? &deletelist : NULL );
		if( rc != 0 ) exit( 1 );
		if( o.mapout && deletelist && alnseq )
			deletemap = deletemap_text( in.n, o.nadd, in.name, in.seq, alnseq, deletelist );
		if( o.iterate > 0 )
			iterative_refinement( &o, seqtype, in.n, &alnseq, &order, hat2, hat3 );   /* consumes hat2 */
		else if( hat2 )
			halfmtx_free( hat2, in.n );
		lh_table_free( hat3, in.n );
		if( o.noalign ) keep_input( in.n, &alnseq, &in.seq );
		aln.n = in.n;
		aln.name = in.name;
		aln.seq = alnseq;
		if( in.seq ) for( i=0; i<in.n; i++ ) free( in.seq[i] );
		free( in.seq );
		goto output;
	}

	/* disttbfast -q $npickup -E $cycledisttbfast -V "-"$gopdist -s $unalignlevel
	 *   $legacygapopt $mergearg -W $tuplesize $termgapopt $outnum $addarg
	 *   $add2ndhalfarg -C $numthreads-$numthreadstb $memopt $weightopt
	 *   $treeinopt $treeoutopt $distoutopt $seqtype $model -g $gexp
	 *   -f "-"$gop -Q $spfactor -h $aof $param_fft $algopt $treealg
	 *   $scoreoutarg $anchoropt -x $terminalmargin $oneiterationopt */
	av_push( &av, "disttbfast" );
	av_words( &av, "-q 0" );
	snprintf( buf, sizeof buf, "-E %d -V -%s -s %s", cycledisttbfast, o.gopdist, o.unalignlevel );
	av_words( &av, buf );
	av_words( &av, o.legacygapopt );
	snprintf( buf, sizeof buf, "-W %d", o.tuplesize );
	av_words( &av, buf );
	av_words( &av, o.termgapopt );
	if( o.nadd > 0 )
	{
		snprintf( buf, sizeof buf, "%s %d", o.addprofile ? "-I" : "-K -I", o.nadd );   /* $addarg */
		av_words( &av, buf );
		if( o.keeplength ) av_words( &av, "-Y" );        /* $add2ndhalfarg */
	}
	snprintf( buf, sizeof buf, "-C %d-%d", o.numthreads, o.numthreadstb );
	av_words( &av, buf );
	av_words( &av, o.weightopt );
	av_words( &av, o.seqtype );
	av_words( &av, o.sbstmodel );
	av_words( &av, o.kappa );
	av_words( &av, o.fmodel );
	av_words( &av, o.nmodel );
	snprintf( buf, sizeof buf, "-g %s -f -%s -Q %s -h %s", o.gexp, o.gop, o.spfactor, o.aof );
	av_words( &av, buf );
	av_words( &av, o.forcefft ? " -G " : o.fft ? " -F " : " " );
	av_words( &av, o.treealg );
	snprintf( buf, sizeof buf, "-x %d", o.terminalmargin );
	av_words( &av, buf );

	{
		scoring_opts so;
		progressive_opts po;
		seqset in;
		char seqtype = 0;

		stage_args_to_opts( &av, &so, &po, &seqtype );
		po.compact = o.memsavetree;   /* -U with _guidetree "very compact" */
		if( o.mergetable ) po.merge = &o.merge;
		po.noalign = o.noalign;        /* -T */
			memset( &in, 0, sizeof in );
		if( seqset_parse_input( &in, input, inlen, &seqtype ) ) exit( 1 );
		so.seqtype = seqtype;
		if( o.treeout )
		{
			o.treenames = in.name;
			po.treenames = in.name;
			po.newick = &newick;
		}
		so.aamtx = o.aamtx;
		if( scoring_init( &sc, &so, in.n, in.seq ) ) exit( 1 );

		rc = progressive_align( &po, &sc, in.n, in.seq, &alnseq, &order, ( o.anysymbol || o.mapout ) ? &deletelist : NULL );
		/* rc 1: --merge with a sub-MSA that is not one branch of the guide
		 * tree (e.g. one group holding every sequence).  Upstream writes
		 * nothing and exits 0 (dvtditr then fails with --maxiterate). */
		if( rc == 1 )
			reject( "%s: a sub-alignment is not one branch of the guide tree (see above), so it cannot be kept", o.mergetable );
		if( rc != 0 ) exit( 1 );
		if( o.mapout && deletelist && alnseq )
			deletemap = deletemap_text( in.n, o.nadd, in.name, in.seq, alnseq, deletelist );

		if( o.iterate > 0 )
			iterative_refinement( &o, seqtype, in.n, &alnseq, &order, NULL, NULL );
		if( po.noalign ) keep_input( in.n, &alnseq, &in.seq );
		aln.n = in.n;
		aln.name = in.name;
		aln.seq = alnseq;
		if( in.seq ) for( int i=0; i<in.n; i++ ) free( in.seq[i] );
		free( in.seq );
	}

output:
	/* restoreu -a pre -i orig */
	if( o.anysymbol )
	{
		/* restoreu -Y reads _deletelist, which -T (--retree 0) never writes */
		if( o.keeplength && o.nadd > 0 && o.noalign ) die( "Cannot open _deletefile" );
		if( anysymbol_restore( &aln, &orig, deletelist ) )
			die( "ERROR!!\nalignment is inconsistent with the original sequences" );
		seqset_free( &orig );
	}

	/* output (f2cl) */
	if( o.outorder_aligned && !order && aln.n < 2 )
		die( "imafft: no guide tree order for --reorder (one sequence; f2cl -r fails, as upstream)" );
	memset( &oo, 0, sizeof oo );
	oo.format = o.outputformat;
	oo.linelength = o.linelength;
	oo.namelength = o.namelength;
	oo.comment = strategy;
	oo.extendedalphabet = !strcmp( o.f2clext, "-E" );
	oo.order = ( o.outorder_aligned && order ) ? order : NULL;

	outfp = stdout;
	if( o.outputfile && !( outfp = fopen( o.outputfile, "wb" ) ) ) die( "imafft: cannot write %s", o.outputfile );
	write_alignment( outfp, &aln, &oo );
	close_output( outfp, o.outputfile ? o.outputfile : "the output" );

	/* cp "$TMPFILE/infile.tree" "$infilename.tree" (fails silently for a
	 * name starting with '-', e.g. stdin: cp takes it for an option) */
	if( o.treeout && newick && o.infile[0] != '-' )
	{
		char *path = xmalloc( strlen( o.infile ) + 6 );
		sprintf( path, "%s.tree", o.infile );
		write_extra( path, newick );
		free( path );
	}
	free( newick );

	/* [ -s _deletemap ] && cp _deletemap "$addfile.map" (or "$mapoutfile");
	 * cp fails silently for a name starting with '-' */
	if( deletemap && *deletemap )
	{
		const char *dest = o.mapoutfile;
		char *path = NULL;
		if( !dest )
		{
			path = xmalloc( strlen( o.addfile ) + 5 );
			sprintf( path, "%s.map", o.addfile );
			dest = path;
		}
		if( dest[0] != '-' ) write_extra( dest, deletemap );
		free( path );
	}
	free( deletemap );

	seqset_free( &aln );
	av_free( &av );
	free( input );
	free( order );
	free( strategy );
	run_ok = 1;
	return 0;
}
