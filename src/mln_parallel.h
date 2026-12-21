/* Private synchronous workers for the multinomial logistic-normal family.
   Only the calling thread may touch the R API. Each iteration owns its
   output and scratch space even if OpenMP supplies a smaller team. */
#ifndef INLAWS_MLN_PARALLEL_H
#define INLAWS_MLN_PARALLEL_H

#if defined(_OPENMP) && !defined(MLN_SERIAL)
# include <omp.h>
# define MLN_BACKEND "OpenMP"
#else
# define MLN_BACKEND "serial"
#endif

static inline int mln_threads(SEXP threads)
{
    /* A family saved before the addition of nthreads has no such field. */
    if (Rf_isNull(threads)) return 1;
    if (TYPEOF(threads) != INTSXP || XLENGTH(threads) != 1 || INTEGER(threads)[0] < 1)
        Rf_error("Invalid multinomial logistic-normal thread count");
    return INTEGER(threads)[0];
}

static inline int mln_workers(int requested, int tasks)
{
#if defined(_OPENMP) && !defined(MLN_SERIAL)
    if (requested <= 1 || tasks <= 1 || omp_in_parallel()) return 1;
    int count = requested < tasks ? requested : tasks;
    int cpus = omp_get_num_procs();
    return count < cpus ? count : cpus;
#else
    return 1;
#endif
}

static inline void mln_run(int workers, void (*fn)(void *, size_t), void *context)
{
    if (workers == 1) {
        fn(context, 0);
        return;
    }
#if defined(_OPENMP) && !defined(MLN_SERIAL)
# pragma omp parallel for num_threads(workers) schedule(static) default(none) shared(workers,fn,context)
#endif
    for (int i = 0; i < workers; ++i) fn(context, (size_t) i);
}
#endif
