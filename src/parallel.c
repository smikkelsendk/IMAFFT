/* parallel: minimal pthread helpers (see parallel.h). */
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <unistd.h>
#endif

#include "parallel.h"

int par_nthreads( int nthreads )
{
	if( nthreads < 0 )
	{
#ifdef _WIN32
		DWORD n = GetActiveProcessorCount( ALL_PROCESSOR_GROUPS );
#else
		long n = sysconf( _SC_NPROCESSORS_ONLN );
#endif
		return n > 1 ? (int)n : 1;
	}
	return nthreads > 1 ? nthreads : 1;
}

int par_cap_memory( int nthreads, double bytes_per_thread )
{
	double mem = 0;
	int fit;
#ifdef _WIN32
	MEMORYSTATUSEX st;
	st.dwLength = sizeof st;
	if( GlobalMemoryStatusEx( &st ) ) mem = (double)st.ullTotalPhys;
#else
	long pages = sysconf( _SC_PHYS_PAGES ), size = sysconf( _SC_PAGESIZE );
	if( pages > 0 && size > 0 ) mem = (double)pages * size;
#endif
	if( nthreads <= 1 || mem <= 0 || bytes_per_thread <= 0 ) return nthreads;
	fit = mem / 2 / bytes_per_thread < nthreads ? (int)( mem / 2 / bytes_per_thread ) : nthreads;
	return fit > 1 ? fit : 1;
}

static void fatal_oom( void )
{
	fprintf( stderr, "imafft: cannot start threads\n" );
	exit( 1 );
}

/* ---- par_run ------------------------------------------------------------- */

typedef struct {
	void (*fn)( void *, int );
	void *ctx;
	int tid;
} run_arg;

static void *run_main( void *p )
{
	run_arg *a = p;
	a->fn( a->ctx, a->tid );
	return NULL;
}

void par_run( int nthreads, void (*fn)( void *ctx, int tid ), void *ctx )
{
	int t;
	pthread_t *th;
	run_arg *args;

	if( nthreads <= 1 ) { fn( ctx, 0 ); return; }
	th = calloc( nthreads, sizeof *th );
	args = calloc( nthreads, sizeof *args );
	if( !th || !args ) fatal_oom();
	for( t=0; t<nthreads; t++ )
	{
		args[t].fn = fn;
		args[t].ctx = ctx;
		args[t].tid = t;
	}
	/* the calling thread works as thread 0.  Workers get Linux's default
	 * 8 MiB stack on every platform (macOS gives secondary threads 512 KiB,
	 * Windows 1 MiB), so deep recursion behaves the same everywhere. */
	{
		pthread_attr_t attr;
		if( pthread_attr_init( &attr ) || pthread_attr_setstacksize( &attr, (size_t)8 << 20 ) ) fatal_oom();
		for( t=1; t<nthreads; t++ )
			if( pthread_create( th+t, &attr, run_main, args+t ) ) fatal_oom();
		pthread_attr_destroy( &attr );
	}
	run_main( args );
	for( t=1; t<nthreads; t++ ) pthread_join( th[t], NULL );
	free( th );
	free( args );
}

/* ---- par_for ------------------------------------------------------------- */

typedef struct {
	void (*fn)( void *, int, int );
	void *ctx;
	int n, next;
	pthread_mutex_t mu;
} for_ctx;

static void for_worker( void *p, int tid )
{
	for_ctx *f = p;
	for( ;; )
	{
		int i;
		pthread_mutex_lock( &f->mu );
		i = f->next++;
		pthread_mutex_unlock( &f->mu );
		if( i >= f->n ) return;
		f->fn( f->ctx, tid, i );
	}
}

void par_for( int nthreads, int n, void (*fn)( void *ctx, int tid, int i ), void *ctx )
{
	for_ctx f;
	int i;
	if( nthreads <= 1 || n <= 1 )
	{
		for( i=0; i<n; i++ ) fn( ctx, 0, i );
		return;
	}
	f.fn = fn;
	f.ctx = ctx;
	f.n = n;
	f.next = 0;
	pthread_mutex_init( &f.mu, NULL );
	par_run( nthreads < n ? nthreads : n, for_worker, &f );
	pthread_mutex_destroy( &f.mu );
}

/* ---- par_sync ------------------------------------------------------------ */

struct par_sync {
	pthread_mutex_t mu;
	pthread_cond_t cv;
};

par_sync *par_sync_new( void )
{
	par_sync *s = calloc( 1, sizeof *s );
	if( !s ) fatal_oom();
	pthread_mutex_init( &s->mu, NULL );
	pthread_cond_init( &s->cv, NULL );
	return s;
}

void par_sync_free( par_sync *s )
{
	if( !s ) return;
	pthread_mutex_destroy( &s->mu );
	pthread_cond_destroy( &s->cv );
	free( s );
}

void par_lock( par_sync *s ) { pthread_mutex_lock( &s->mu ); }
void par_unlock( par_sync *s ) { pthread_mutex_unlock( &s->mu ); }
void par_wait( par_sync *s ) { pthread_cond_wait( &s->cv, &s->mu ); }
void par_broadcast( par_sync *s ) { pthread_cond_broadcast( &s->cv ); }

/* ---- par_tree ------------------------------------------------------------ */

typedef struct {
	int n, nthreads;
	const int *child0, *child1;
	int (*fn)( void *, int, int );
	void *ctx;
	int *parent, *pending;   /* pending: children not yet done */
	int *succ_start, *succ;  /* par_dag: successors of l are succ[succ_start[l] ..] */
	int *heap, nheap;        /* ready steps, lowest index first */
	int ndone, nrunning, aborted;
	pthread_mutex_t mu;
	pthread_cond_t cv;
} tree_ctx;

static void heap_push( tree_ctx *t, int v )
{
	int i = t->nheap++;
	while( i > 0 && t->heap[(i-1)/2] > v )
	{
		t->heap[i] = t->heap[(i-1)/2];
		i = (i-1)/2;
	}
	t->heap[i] = v;
}

static int heap_pop( tree_ctx *t )
{
	int top = t->heap[0], v = t->heap[--t->nheap], i = 0;
	for( ;; )
	{
		int c = 2*i+1;
		if( c >= t->nheap ) break;
		if( c+1 < t->nheap && t->heap[c+1] < t->heap[c] ) c++;
		if( t->heap[c] >= v ) break;
		t->heap[i] = t->heap[c];
		i = c;
	}
	if( t->nheap ) t->heap[i] = v;
	return top;
}

static void tree_worker( void *p, int tid )
{
	tree_ctx *t = p;
	pthread_mutex_lock( &t->mu );
	for( ;; )
	{
		int l, r;
		while( !t->aborted && t->ndone + t->nrunning < t->n && t->nheap == 0 )
			pthread_cond_wait( &t->cv, &t->mu );
		if( t->aborted || t->nheap == 0 ) break;
		l = heap_pop( t );
		t->nrunning++;
		pthread_mutex_unlock( &t->mu );

		r = t->fn( t->ctx, tid, l );

		pthread_mutex_lock( &t->mu );
		t->nrunning--;
		t->ndone++;
		if( r ) t->aborted = 1;
		else if( t->succ )
		{
			int k;
			for( k=t->succ_start[l]; k<t->succ_start[l+1]; k++ )
				if( --t->pending[t->succ[k]] == 0 ) heap_push( t, t->succ[k] );
		}
		else if( t->parent[l] >= 0 && --t->pending[t->parent[l]] == 0 )
			heap_push( t, t->parent[l] );
		pthread_cond_broadcast( &t->cv );
	}
	pthread_mutex_unlock( &t->mu );
}

int par_tree( int nthreads, int n, const int *child0, const int *child1,
              int (*fn)( void *ctx, int tid, int l ), void *ctx )
{
	tree_ctx t;
	int l, aborted;

	if( nthreads <= 1 || n <= 1 )
	{
		for( l=0; l<n; l++ ) if( fn( ctx, 0, l ) ) return 1;
		return 0;
	}
	t.n = n;
	t.nthreads = nthreads;
	t.child0 = child0;
	t.child1 = child1;
	t.fn = fn;
	t.ctx = ctx;
	t.succ_start = t.succ = NULL;
	t.parent = malloc( n * sizeof( int ) );
	t.pending = calloc( n, sizeof( int ) );
	t.heap = malloc( n * sizeof( int ) );
	if( !t.parent || !t.pending || !t.heap ) fatal_oom();
	t.nheap = t.ndone = t.nrunning = t.aborted = 0;
	for( l=0; l<n; l++ ) t.parent[l] = -1;
	for( l=0; l<n; l++ )
	{
		if( child0[l] >= 0 ) { t.parent[child0[l]] = l; t.pending[l]++; }
		if( child1[l] >= 0 ) { t.parent[child1[l]] = l; t.pending[l]++; }
	}
	for( l=0; l<n; l++ ) if( t.pending[l] == 0 ) heap_push( &t, l );
	pthread_mutex_init( &t.mu, NULL );
	pthread_cond_init( &t.cv, NULL );
	par_run( nthreads, tree_worker, &t );
	pthread_mutex_destroy( &t.mu );
	pthread_cond_destroy( &t.cv );
	aborted = t.aborted;
	free( t.parent );
	free( t.pending );
	free( t.heap );
	return aborted;
}

/* ---- par_dag ------------------------------------------------------------- */

int par_dag( int nthreads, int n, const int *dep_start, const int *dep,
             int (*fn)( void *ctx, int tid, int l ), void *ctx )
{
	tree_ctx t;
	int l, k, aborted, *fill;

	if( nthreads <= 1 || n <= 1 )
	{
		for( l=0; l<n; l++ ) if( fn( ctx, 0, l ) ) return 1;
		return 0;
	}
	memset( &t, 0, sizeof t );
	t.n = n;
	t.nthreads = nthreads;
	t.fn = fn;
	t.ctx = ctx;
	t.pending = calloc( n, sizeof( int ) );
	t.heap = malloc( n * sizeof( int ) );
	t.succ_start = calloc( n+1, sizeof( int ) );
	t.succ = malloc( ( dep_start[n] > 0 ? dep_start[n] : 1 ) * sizeof( int ) );
	fill = calloc( n+1, sizeof( int ) );
	if( !t.pending || !t.heap || !t.succ_start || !t.succ || !fill ) fatal_oom();
	for( l=0; l<n; l++ )
		for( k=dep_start[l]; k<dep_start[l+1]; k++ )
		{
			t.succ_start[dep[k]+1]++;
			t.pending[l]++;
		}
	for( l=0; l<n; l++ ) t.succ_start[l+1] += t.succ_start[l];
	for( l=0; l<n; l++ )
		for( k=dep_start[l]; k<dep_start[l+1]; k++ )
			t.succ[t.succ_start[dep[k]] + fill[dep[k]]++] = l;
	free( fill );
	for( l=0; l<n; l++ ) if( t.pending[l] == 0 ) heap_push( &t, l );
	pthread_mutex_init( &t.mu, NULL );
	pthread_cond_init( &t.cv, NULL );
	par_run( nthreads, tree_worker, &t );
	pthread_mutex_destroy( &t.mu );
	pthread_cond_destroy( &t.cv );
	aborted = t.aborted;
	free( t.pending );
	free( t.heap );
	free( t.succ_start );
	free( t.succ );
	return aborted;
}
