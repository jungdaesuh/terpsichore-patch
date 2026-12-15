/* Test-only GNU ld wrappers for the gfortran -fdefault-real-8 build.
 * Inject once on the last worker, with the other workers solving normally.
 * The host arms a fault before VEQREC and reads the hit after the join. */
#include <omp.h>
#include <stddef.h>

enum { NONE, PIVOTS, WORK, FACTOR, ZERO_PIVOT, SOLVE };
static int fault, threads, hit;
static _Thread_local int pending;
static _Thread_local size_t fail_bytes;

void arm_fault(int which, int team_size)
{
    fault = which;
    threads = team_size;
    hit = NONE;
}

int fault_hit(void) { return hit; }

void *__real_malloc(size_t);
void *__wrap_malloc(size_t bytes)
{
    if (fail_bytes && bytes == fail_bytes) {
        fail_bytes = 0;
        hit = pending;
        pending = NONE;
        return NULL;
    }
    return __real_malloc(bytes);
}

void __real_tpr_dpotrf_(char *, int *, double *, int *, int *, size_t);
void __wrap_tpr_dpotrf_(char *u, int *n, double *a, int *lda, int *info, size_t len)
{
    __real_tpr_dpotrf_(u, n, a, lda, info, len);
    if (fault == NONE || omp_get_num_threads() != threads ||
        omp_get_thread_num() != threads - 1 || hit != NONE)
        return;
    /* Force LAMNEW to reassemble for the indefinite fallback. */
    *info = 1;
    pending = fault;
    if (fault == PIVOTS)
        fail_bytes = sizeof(int) * *n;
    if (fault == WORK)
        fail_bytes = sizeof(double) * 64 * *n;
}

void __real_tpr_dsytrf_inertia_(char *, int *, double *, int *, int *, double *,
                                int *, int *, int *, int *, size_t);
void __wrap_tpr_dsytrf_inertia_(char *u, int *n, double *a, int *lda, int *ipiv,
                                double *work, int *lwork, int *neg, int *zero,
                                int *info, size_t len)
{
    __real_tpr_dsytrf_inertia_(u, n, a, lda, ipiv, work, lwork, neg, zero, info, len);
    if (pending == FACTOR || pending == ZERO_PIVOT) {
        *info = pending == FACTOR;
        *zero = pending == ZERO_PIVOT;
        hit = pending;
        pending = NONE;
    }
}

void __real_tpr_dsytrs_(char *, int *, int *, double *, int *, int *, double *,
                        int *, int *, size_t);
void __wrap_tpr_dsytrs_(char *u, int *n, int *nrhs, double *a, int *lda, int *ipiv,
                        double *b, int *ldb, int *info, size_t len)
{
    __real_tpr_dsytrs_(u, n, nrhs, a, lda, ipiv, b, ldb, info, len);
    if (pending == SOLVE) {
        *info = 1;
        hit = SOLVE;
        pending = NONE;
    }
}
