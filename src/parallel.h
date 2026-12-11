/* parallel: minimal pthread helpers.
 *
 * Threads only ever split work whose results do not depend on the split
 * (independent matrix rows, independent subtrees), so output is identical
 * to a single-threaded run for every thread count.
 */
#ifndef CMAFFT_PARALLEL_H
#define CMAFFT_PARALLEL_H

/* Number of worker threads to use for nthreads as given on the command
 * line: 0 or 1 = run in the calling thread, < 0 = one per online CPU. */
int par_nthreads( int nthreads );

/* nthreads (as par_nthreads returns it), lowered so that nthreads threads
 * needing bytes_per_thread each fit in half of the physical memory (at
 * least 1).  Unchanged where the memory size is unknown. */
int par_cap_memory( int nthreads, double bytes_per_thread );

/* Calls fn( ctx, tid, i ) for i = 0 .. n-1.  Items are handed out one at a
 * time in increasing order to nthreads workers (tid = 0 .. nthreads-1), so
 * per-thread scratch memory can be indexed by tid.  With nthreads <= 1 it
 * is a plain loop in the calling thread (tid 0). */
void par_for( int nthreads, int n, void (*fn)( void *ctx, int tid, int i ), void *ctx );

/* Calls fn( ctx, tid ) once in each of nthreads threads and waits for all
 * of them.  For workers that schedule their own work (par_lock/par_wait). */
void par_run( int nthreads, void (*fn)( void *ctx, int tid ), void *ctx );

/* Runs the n steps of a tree, step l after its children child0[l] and
 * child1[l] (-1: none; children have lower indices).  Ready steps run
 * lowest index first.  If fn returns nonzero no further steps are started
 * and par_tree returns 1 (steps already running finish first); otherwise
 * 0.  With nthreads <= 1 the steps run in order 0 .. n-1. */
int par_tree( int nthreads, int n, const int *child0, const int *child1,
              int (*fn)( void *ctx, int tid, int l ), void *ctx );

/* Like par_tree for any dependency graph: node l runs after the nodes
 * dep[dep_start[l]] .. dep[dep_start[l+1]-1] (all lower than l; no
 * duplicates).  Ready nodes run lowest index first; with nthreads <= 1
 * the nodes run in order 0 .. n-1.  Returns 1 if fn returned nonzero. */
int par_dag( int nthreads, int n, const int *dep_start, const int *dep,
             int (*fn)( void *ctx, int tid, int l ), void *ctx );

/* One lock + condition variable for workers started with par_run. */
typedef struct par_sync par_sync;
par_sync *par_sync_new( void );
void par_sync_free( par_sync *s );
void par_lock( par_sync *s );
void par_unlock( par_sync *s );
void par_wait( par_sync *s );         /* releases the lock while waiting */
void par_broadcast( par_sync *s );

#endif
