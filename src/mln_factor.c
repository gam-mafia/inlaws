/* Integrate conditional derivatives over a posterior factor grid.
   For a loading, the corresponding conditional mean partial gains a
   multiplier u. The Hessian and third partials gain one such multiplier
   for every loading index. Use lexicographically packed upper triangles,
   as in .dirmult_tri(), without allocating index arrays of order p^3. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include "mln_parallel.h"

#define MLN_MAX_RANK 5

static R_xlen_t pairs(R_xlen_t p)
{
    return p * (p + 1) / 2;
}

static R_xlen_t triples(R_xlen_t p)
{
    return p * (p + 1) * (p + 2) / 6;
}

static R_xlen_t pair_id(int p, int i, int j)
{
    if (i > j) { int tmp = i; i = j; j = tmp; }
    return pairs(p) - pairs(p - i) + (j - i);
}

static R_xlen_t triple_id(int p, int i, int j, int k)
{
    if (i > j) { int tmp = i; i = j; j = tmp; }
    if (j > k) { int tmp = j; j = k; k = tmp; }
    if (i > j) { int tmp = i; i = j; j = tmp; }
    return triples(p) - triples(p - i) + pairs(p - i) - pairs(p - j) + (k - j);
}

static void check_matrix(SEXP x, int type)
{
    if (TYPEOF(x) != type || !Rf_isMatrix(x) ||
        Rf_nrows(x) < 1 || Rf_ncols(x) < 1 ||
        XLENGTH(x) != (R_xlen_t) Rf_nrows(x) * Rf_ncols(x))
        Rf_error("Invalid factor moment matrix");
}

static double *result_matrix(SEXP ans, int which, int n, int p)
{
    if ((double)n * p > R_XLEN_T_MAX) Rf_error("Factor moment matrix too large");
    SEXP mat = PROTECT(Rf_allocMatrix(REALSXP, n, p));
    SET_VECTOR_ELT(ans, which, mat);
    UNPROTECT(1);
    return REAL(mat);
}

/* Exact conditional multinomial on the factor grid. Each row of counts
   contains the reference count, the remaining counts in predictor order,
   the total and the log multinomial coefficient. Row indices cycle once
   per node. Work on one shifted composition at a time. */
SEXP mln_factor_counts(SEXP counts, SEXP eta, SEXP loading, SEXP rows,
                       SEXP nodes, SEXP ord)
{
    check_matrix(counts, REALSXP);
    check_matrix(eta, REALSXP);
    check_matrix(nodes, REALSXP);
    const int n = Rf_nrows(eta), q = Rf_ncols(eta);
    const int nm = Rf_nrows(nodes), rank = Rf_ncols(nodes);
    if (TYPEOF(loading) != VECSXP || XLENGTH(loading) != rank || rank > MLN_MAX_RANK ||
        Rf_nrows(counts) != n || Rf_ncols(counts) - 3 != q ||
        TYPEOF(rows) != INTSXP || XLENGTH(rows) < 1 || nm % XLENGTH(rows) ||
        TYPEOF(ord) != INTSXP || XLENGTH(ord) != 1)
        Rf_error("Invalid multinomial factor grid");
    const int d = INTEGER(ord)[0], len = LENGTH(rows);
    if (d < 0 || d > 2) Rf_error("Invalid factor count derivative order");
    const int *ix = INTEGER(rows);
    for (int i = 0; i < len; ++i)
        if (ix[i] < 1 || ix[i] > n) Rf_error("Invalid factor row");
    const double *B[MLN_MAX_RANK];
    for (int k = 0; k < rank; ++k) {
        SEXP v = VECTOR_ELT(loading, k);
        check_matrix(v, REALSXP);
        if (Rf_nrows(v) != n || Rf_ncols(v) != q) Rf_error("Invalid factor loadings");
        B[k] = REAL(v);
    }

    SEXP ans = PROTECT(Rf_allocVector(VECSXP, d + 1));
    SET_VECTOR_ELT(ans, 0, Rf_allocVector(REALSXP, nm));
    double *mass = REAL(VECTOR_ELT(ans, 0));
    double *score = d ? result_matrix(ans, 1, nm, q) : NULL;
    double *p = NULL, *comp = NULL, *total = NULL;
    if (d == 2) {
        /* Supply the diagonal and rank-one factors of the conditional
           Hessian. Expand them only for the current 64-node block. */
        SEXP parts = PROTECT(Rf_allocVector(VECSXP, 3));
        SET_VECTOR_ELT(ans, 2, parts);
        p = result_matrix(parts, 0, nm, q);
        comp = result_matrix(parts, 1, nm, q);
        total = result_matrix(parts, 2, len, 1);
        UNPROTECT(1);
    }
    const double *y = REAL(counts), *mu = REAL(eta), *u = REAL(nodes);
    double *z = (double *) R_alloc(q + 1, sizeof(double));
    for (int i = 0; i < nm; ++i) {
        if ((i & 4095) == 0) R_CheckUserInterrupt();
        const int row = ix[i % len] - 1;
        const double N = y[row + (R_xlen_t)(q + 1) * n];
        if (total && i < len) total[i] = N;
        z[0] = 0;
        int top = 0, finite = 1;
        for (int j = 0; j < q; ++j) {
            const R_xlen_t a = row + (R_xlen_t)j * n;
            double v = mu[a];
            for (int k = 0; k < rank; ++k) {
                double offset = B[k][a] * u[i + (R_xlen_t)k * nm];
                v += offset;
            }
            if (!R_FINITE(v)) finite = 0;
            z[j + 1] = v;
            if (v > z[top]) top = j + 1;
        }
        /* Overflow in a trial shift puts zero mass on this node. */
        if (!finite) {
            mass[i] = R_NegInf;
            if (d) for (int j = 0; j < q; ++j) {
                const R_xlen_t a = i + (R_xlen_t)j * nm;
                score[a] = 0;
                if (p) { p[a] = 0; comp[a] = 1; }
            }
            continue;
        }
        /* Exclude one maximum so log1p and expm1 retain rare tails. */
        long double tail = 0, lp = 0;
        for (int j = 0; j <= q; ++j)
            if (j != top) tail += exp(z[j] - z[top]);
        const double norm = log1p((double)tail);
        for (int j = 0; j <= q; ++j) {
            const double logp = (z[j] - z[top]) - norm;
            const double count = y[row + (R_xlen_t)j * n];
            if (count > 0) {
                double value = count * logp;
                lp += value;
            }
            if (!j || !d) continue;
            const R_xlen_t a = i + (R_xlen_t)(j - 1) * nm;
            const double prob = exp(logp), complement = -expm1(logp);
            const double yes = count * complement, no = (N - count) * prob;
            score[a] = yes - no;
            if (p) { p[a] = prob; comp[a] = complement; }
        }
        mass[i] = y[row + (R_xlen_t)(q + 2) * n] + (double)lp;
    }
    UNPROTECT(1);
    return ans;
}

static void loading_map(SEXP map, int q, int rank, int *base, int *axis)
{
    const int count = Rf_isNull(map) ? 0 : Rf_nrows(map);
    /* The axis indexed by zero is the constant 1. */
    for (int j = 0; j < q; ++j) { base[j] = j; axis[j] = 0; }
    for (int j = 0; j < count; ++j) {
        const int a = INTEGER(map)[j], b = INTEGER(map)[(R_xlen_t)count + j];
        if (a < 1 || a > q || b < 1 || b > rank)
            Rf_error("Invalid loading index for factor moments");
        base[q + j] = a - 1;
        axis[q + j] = b;
    }
}

/* The sparse map B takes a conditional score to the full score. Return
   B' A B at each node, using ordinary upper triangular entries for both
   metrics. Two different loadings can map to the same conditional index.
   In that case both symmetric entries contribute to the diagonal. */
SEXP mln_factor_metric(SEXP metric, SEXP u, SEXP map, SEXP nq)
{
    check_matrix(metric, REALSXP);
    check_matrix(u, REALSXP);
    check_matrix(map, INTSXP);
    if (TYPEOF(nq) != INTSXP || XLENGTH(nq) != 1)
        Rf_error("Invalid conditional factor dimension");
    const int q = INTEGER(nq)[0], count = Rf_nrows(map);
    const int n = Rf_nrows(metric), nm = Rf_nrows(u), rank = Rf_ncols(u);
    if (q < 1 || q > INT_MAX - count || rank > MLN_MAX_RANK || Rf_ncols(map) != 2 ||
        nm % n != 0 || (double)(q + count) * (q + count + 1.0) / 2 > INT_MAX ||
        Rf_ncols(metric) != pairs(q + count) || (double)nm * pairs(q) > R_XLEN_T_MAX)
        Rf_error("Invalid dimensions for factor metric");
    const int p = q + count;
    int *base = (int *) R_alloc(p, sizeof(int));
    int *axis = (int *) R_alloc(p, sizeof(int));
    loading_map(map, q, rank, base, axis);

    SEXP ans = PROTECT(Rf_allocMatrix(REALSXP, nm, (int)pairs(q)));
    double *out = REAL(ans);
    const double *A = REAL(metric), *nodes = REAL(u);
    memset(out, 0, (size_t)XLENGTH(ans) * sizeof(double));
    R_xlen_t pair = 0;
    for (int a = 0; a < p; ++a) {
        R_CheckUserInterrupt();
        const double *ua = axis[a] ? nodes + (R_xlen_t)nm * (axis[a] - 1) : NULL;
        for (int b = a; b < p; ++b, ++pair) {
            const double *ub = axis[b] ? nodes + (R_xlen_t)nm * (axis[b] - 1) : NULL;
            const double *ab = A + n * pair;
            const double scale = a != b && base[a] == base[b] ? 2. : 1.;
            double *target = out + nm * pair_id(q, base[a], base[b]);
            for (int first = 0; first < nm; first += n) {
                for (int i = 0; i < n; ++i) {
                    const int at = first + i;
                    target[at] += scale * ab[i] * (ua ? ua[at] : 1.) * (ub ? ub[at] : 1.);
                }
            }
        }
    }
    UNPROTECT(1);
    return ans;
}

/* A single posterior grid block. Workers share the conditional moments
   and own disjoint packed columns. Interleave first indices to balance
   the decreasing lengths of the triangular slices. Each sum uses a
   fixed order independent of the number of workers. */
typedef struct {
    int n, nm, p, q, rank, block, len, row, first, workers, from, to;
    int compact;
    double weight;
    const int *base, *axis;
    const double *w, *g, *H, *T;
    double (*mult)[64], (*monomial)[64];
    double *h, *d2, *d3;
} FactorBlock;

/* The exact multinomial Hessian for one observation and one block.
   Its packed columns are contiguous even when several observations
   are interleaved at successive nodes in the input. */
static void count_hessian(double *out, const double *p, const double *comp,
                          double total, int n, int nm, int q, int len, int block)
{
    for (int a = 0; a < q; ++a) {
        const double *pa = p + (R_xlen_t)a * nm;
        for (int b = a; b < q; ++b, out += block) {
            const double *pb = (a == b ? comp : p) + (R_xlen_t)b * nm;
            for (int t = 0; t < len; ++t)
                out[t] = total * pa[t * n] * (a == b ? -pb[t * n] : pb[t * n]);
        }
    }
}

/* Marginal Hessian = E[H] + E[g g'], g centred. */
static void factor_hessian(void *context, size_t worker)
{
    const FactorBlock *x = context;
    const int p = x->p, block = x->block;
    for (int a = (int)worker; a < p; a += x->workers) {
        R_xlen_t pair = pairs(p) - pairs(p - a);
        const double *ga = x->g + (R_xlen_t)a * block;
        const double *ua = x->mult[x->axis[a]];
        for (int b = a; b < p; ++b, ++pair) {
            const double *gb = x->g + (R_xlen_t)b * block;
            const double *ub = x->mult[x->axis[b]];
            const R_xlen_t col = pair_id(x->q, x->base[a], x->base[b]);
            const double *partial = x->H + (x->compact ? col * block : x->first + x->nm * col);
            double sum = 0;
            int t = 0;
            if (x->compact) {
                /* Independent lanes shorten the dependency chain. Keep
                   the reduction tree fixed across worker counts. */
                double lane[8] = {0};
                for (; t + 8 <= x->len; t += 8) {
                    for (int k = 0; k < 8; ++k) {
                        const int j = t + k;
                        double hab = partial[j] * (ua[j] * ub[j]);
                        lane[k] += x->w[j] * (ga[j] * gb[j] + hab);
                    }
                }
                for (int k = 0; k < 4; ++k) lane[k] += lane[k + 4];
                sum = (lane[0] + lane[1]) + (lane[2] + lane[3]);
            }
            for (; t < x->len; ++t) {
                double hab = partial[x->compact ? t : t * x->n] * (ua[t] * ub[t]);
                if (x->h) x->h[pair * block + t] = hab;
                sum += x->w[t] * (ga[t] * gb[t] + hab);
            }
            const R_xlen_t at = x->row + x->n * pair;
            x->d2[at] = (x->first == x->row ? 0. : x->d2[at]) + x->weight * sum;
        }
    }
}

/* Third derivative = E[T + g_a H_bc + g_b H_ac + g_c H_ab
   + g_a g_b g_c]. Fuse these products into one pass over the
   nodes. Only two vectors of node weights are private to a worker. */
static void factor_third(void *context, size_t worker)
{
    const FactorBlock *x = context;
    const int p = x->p, block = x->block, len = x->len, n = x->n;
    const int *base = x->base, *axis = x->axis;
    double wg[64], wh[64];
    for (int a = x->from + (int)worker; a < x->to; a += x->workers) {
        R_xlen_t triple = triples(p) - triples(p - a), pair = pairs(p) - pairs(p - a);
        const double *ga = x->g + (R_xlen_t)a * block;
        for (int t = 0; t < len; ++t) wg[t] = x->w[t] * ga[t];
        for (int b = a; b < p; ++b, ++pair) {
            const double *gb = x->g + (R_xlen_t)b * block;
            const double *hab = x->h + pair * block;
            for (int t = 0; t < len; ++t)
                wh[t] = x->w[t] * (hab[t] + ga[t] * gb[t]);
            const double *hac = hab;
            const double *hbc = x->h + pair_id(p, b, b) * block;
            for (int c = b; c < p; ++c, ++triple, hac += block, hbc += block) {
                const double *gc = x->g + (R_xlen_t)c * block;
                const double *power =
                    x->monomial[triple_id(x->rank + 1, axis[a], axis[b], axis[c])];
                const double *partial = x->T + x->first +
                    x->nm * triple_id(x->q, base[a], base[b], base[c]);
                double sum = 0;
                for (int t = 0; t < len; ++t)
                    sum += power[t] * partial[t * n] + wh[t] * gc[t] +
                        wg[t] * hbc[t] + x->w[t] * gb[t] * hac[t];
                const R_xlen_t at = x->row + n * triple;
                x->d3[at] = (x->first == x->row ? 0. : x->d3[at]) + x->weight * sum;
            }
        }
    }
}

/* Small grids cost less to integrate serially than to start a team.
   Limit the team by both the number of slices and the node work. */
static int factor_workers(int requested, int slices, R_xlen_t columns, int nodes)
{
    if (requested == 1) return 1;
    int tasks = (int)((double)columns * nodes / 32768.);
    if (tasks < 2) return 1;
    return mln_workers(requested, tasks < slices ? tasks : slices);
}

static SEXP factor_moments(SEXP post, SEXP u, SEXP l1, SEXP l2, SEXP l3,
                           SEXP map, SEXP wt, int order, SEXP metric, int threads)
{
    const int trace = metric != R_NilValue;
    check_matrix(post, REALSXP);
    check_matrix(l1, REALSXP);
    /* Partial integrals already have derivatives in the full predictor
       coordinates. A NULL grid and map combine them without new axes. */
    const int combine = Rf_isNull(u) && Rf_isNull(map);
    if (!combine) {
        check_matrix(u, REALSXP);
        check_matrix(map, INTSXP);
        if (Rf_ncols(map) != 2 || XLENGTH(post) != Rf_nrows(u))
            Rf_error("Invalid grid for factor moments");
    }
    const int n = Rf_nrows(post), m = Rf_ncols(post), rank = combine ? 0 : Rf_ncols(u);
    const int q = Rf_ncols(l1), count = combine ? 0 : Rf_nrows(map);
    if (order < 1 || order > 3 || rank > MLN_MAX_RANK || TYPEOF(wt) != REALSXP ||
        XLENGTH(wt) != n || XLENGTH(post) != Rf_nrows(l1) || q > INT_MAX - count)
        Rf_error("Invalid dimensions for factor moments");
    const int p = q + count, nm = Rf_nrows(l1);
    const int compact = order == 2 && !combine && TYPEOF(l2) == VECSXP;
    const double *cp = NULL, *cc = NULL, *total = NULL;
    if (order >= 2 && pairs(p) > INT_MAX) Rf_error("Too many factor derivatives");
    if (compact) {
        if (XLENGTH(l2) != 3) Rf_error("Invalid multinomial Hessian factors");
        for (int j = 0; j < 3; ++j) {
            SEXP v = VECTOR_ELT(l2, j);
            check_matrix(v, REALSXP);
            if (Rf_nrows(v) != (j == 2 ? n : nm) || Rf_ncols(v) != (j == 2 ? 1 : q))
                Rf_error("Invalid multinomial Hessian dimensions");
        }
        cp = REAL(VECTOR_ELT(l2, 0));
        cc = REAL(VECTOR_ELT(l2, 1));
        total = REAL(VECTOR_ELT(l2, 2));
    } else if (order >= 2) {
        check_matrix(l2, REALSXP);
        if (Rf_nrows(l2) != nm || Rf_ncols(l2) != pairs(q))
            Rf_error("Invalid conditional factor Hessian");
    }
    if (trace) {
        check_matrix(l3, REALSXP);
        check_matrix(metric, REALSXP);
        if (Rf_nrows(l3) != nm || Rf_ncols(l3) != q ||
            Rf_nrows(metric) != n || Rf_ncols(metric) != pairs(p))
            Rf_error("Invalid conditional factor contraction");
    } else if (order >= 3) {
        check_matrix(l3, REALSXP);
        if ((double)p * (p + 1.0) * (p + 2.0) / 6 > INT_MAX ||
            Rf_nrows(l3) != nm || Rf_ncols(l3) != triples(q))
            Rf_error("Invalid conditional third derivatives");
    }

    int *base = (int *) R_alloc(p, sizeof(int));
    int *axis = (int *) R_alloc(p, sizeof(int));
    loading_map(map, q, rank, base, axis);

    SEXP ans = PROTECT(Rf_allocVector(VECSXP, order));
    double *d1 = result_matrix(ans, 0, n, p);
    double *d2 = order >= 2 ? result_matrix(ans, 1, n, (int)pairs(p)) : NULL;
    double *d3 = order >= 3 ? result_matrix(ans, 2, n, trace ? p : (int)triples(p)) : NULL;
    const double *prob = REAL(post), *nodes = combine ? NULL : REAL(u), *weight = REAL(wt);
    const double *G = REAL(l1), *H = order >= 2 && !compact ? REAL(l2) : NULL;
    const double *T = order >= 3 ? REAL(l3) : NULL;

    /* For the third derivative all pairs are reused. Limit the workspace
       to 64 nodes per pair, even for fine product rules. */
    const int block = m < 64 ? m : 64;
    double *curvature = compact ? (double *) R_alloc((size_t)pairs(q) * block, sizeof(double)) : NULL;
    double *mean = (double *) R_alloc(p, sizeof(double));
    double *g = order >= 2 ? (double *) R_alloc((size_t)p * block, sizeof(double)) : NULL;
    double *h = order >= 3 ? (double *) R_alloc((size_t)pairs(p) * block, sizeof(double)) : NULL;
    const double *A = trace ? REAL(metric) : NULL;
    double *ag = trace ? (double *) R_alloc((size_t)p * block, sizeof(double)) : NULL;
    double *hag = trace ? (double *) R_alloc((size_t)p * block, sizeof(double)) : NULL;
    double w[64];
    /* Include the constant axis. A sorted triple of axes indexes each
       distinct monomial of degree at most three (56 for rank five). */
    double (*mult)[64] = (double (*)[64]) R_alloc(rank + 1, sizeof(double[64]));
    double (*monomial)[64] = order == 3 && !trace ?
        (double (*)[64]) R_alloc(triples(rank + 1), sizeof(double[64])) : NULL;
    const int h_workers = order >= 2 ? factor_workers(threads, p, pairs(p), block) : 1;
    const int span = p <= 256 ? p : 16;
    const int t_workers = order >= 3 && !trace ?
        factor_workers(threads, span, triples(p), block) : 1;
    FactorBlock job = {
        .n = n, .nm = nm, .p = p, .q = q, .rank = rank, .block = block,
        .base = base, .axis = axis, .w = w, .g = g, .H = compact ? curvature : H, .T = T,
        .compact = compact,
        .mult = mult, .monomial = monomial, .h = h, .d2 = d2, .d3 = d3
    };
    for (int i = 0; i < n; ++i) {
        R_CheckUserInterrupt();
        for (int j = 0; j < p; ++j) {
            double sum = 0;
            const double *partial = G + (R_xlen_t)nm * base[j];
            const double *z = axis[j] ? nodes + (R_xlen_t)nm * (axis[j] - 1) : NULL;
            for (int k = 0; k < m; ++k) {
                const int at = i + k * n;
                sum += prob[at] * (partial[at] * (z ? z[at] : 1.0));
            }
            mean[j] = sum;
            d1[i + (R_xlen_t)n * j] = weight[i] * sum;
        }
        if (order == 1) continue;
        for (int start = 0; start < m; ) {
            const int len = m - start < block ? m - start : block;
            const int first = i + n * start;
            for (int t = 0; t < len; ++t) {
                const int at = first + t * n;
                w[t] = prob[at];
                mult[0][t] = 1;
                for (int j = 1; j <= rank; ++j)
                    mult[j][t] = nodes[at + (R_xlen_t)nm * (j - 1)];
            }
            for (int j = 0; j < p; ++j) {
                const double *partial = G + (R_xlen_t)nm * base[j] + first;
                double *gj = g + (R_xlen_t)j * block;
                for (int t = 0; t < len; ++t)
                    gj[t] = partial[t * n] * mult[axis[j]][t] - mean[j];
            }
            if (compact)
                count_hessian(curvature, cp + first, cc + first, total[i], n, nm, q, len, block);
            job.len = len;
            job.row = i;
            job.first = first;
            job.weight = weight[i];
            job.workers = h_workers;
            mln_run(h_workers, factor_hessian, &job);
            if (order < 3) { start += len; continue; }

            if (trace) {
                /* Contract the centred posterior moments with A. The
                   conditional third derivatives already use B' A B. */
                double scalar[64] = {0};
                memset(ag, 0, (size_t)p * block * sizeof(double));
                memset(hag, 0, (size_t)p * block * sizeof(double));
                R_xlen_t pair = 0;
                for (int a = 0; a < p; ++a) {
                    const int ia = a * block;
                    for (int b = a; b < p; ++b, ++pair) {
                        const int ib = b * block;
                        const double ab = A[i + n * pair];
                        const double *hab = h + pair * block;
                        const double scale = a == b ? ab : 2 * ab;
                        for (int t = 0; t < len; ++t) {
                            ag[ia + t] += ab * g[ib + t];
                            if (a != b) ag[ib + t] += ab * g[ia + t];
                            scalar[t] += scale * hab[t];
                        }
                    }
                }
                /* scalar = tr(A H) + g' A g. */
                pair = 0;
                for (int a = 0; a < p; ++a) {
                    const int ia = a * block;
                    for (int t = 0; t < len; ++t)
                        scalar[t] += g[ia + t] * ag[ia + t];
                    for (int b = a; b < p; ++b, ++pair) {
                        const int ib = b * block;
                        const double *hab = h + pair * block;
                        for (int t = 0; t < len; ++t) {
                            hag[ia + t] += hab[t] * ag[ib + t];
                            if (a != b) hag[ib + t] += hab[t] * ag[ia + t];
                        }
                    }
                }
                for (int a = 0; a < p; ++a) {
                    const double *partial = T + (R_xlen_t)nm * base[a] + first;
                    const int ia = a * block;
                    double sum = 0;
                    for (int t = 0; t < len; ++t)
                        sum += w[t] * (mult[axis[a]][t] * partial[t * n] +
                                       g[ia + t] * scalar[t] + 2 * hag[ia + t]);
                    const R_xlen_t at = i + (R_xlen_t)n * a;
                    d3[at] = (start ? d3[at] : 0.) + weight[i] * sum;
                }
                start += len;
                continue;
            }

            /* Match triple_id() in factor_third(). */
            int index = 0;
            for (int a = 0; a <= rank; ++a)
                for (int b = a; b <= rank; ++b)
                    for (int c = b; c <= rank; ++c, ++index)
                        for (int t = 0; t < len; ++t)
                            monomial[index][t] = w[t] * mult[a][t] * mult[b][t] * mult[c][t];

            /* Check interrupts on the R thread between large slices. */
            job.workers = t_workers;
            for (job.from = 0; job.from < p; job.from += span) {
                R_CheckUserInterrupt();
                job.to = job.from + span < p ? job.from + span : p;
                mln_run(t_workers, factor_third, &job);
            }
            start += len;
        }
    }
    UNPROTECT(1);
    return ans;
}

SEXP mln_factor(SEXP post, SEXP u, SEXP l1, SEXP l2, SEXP l3, SEXP map,
                SEXP wt, SEXP ord, SEXP threads)
{
    if (TYPEOF(ord) != INTSXP || XLENGTH(ord) != 1)
        Rf_error("Invalid factor derivative order");
    return factor_moments(post, u, l1, l2, l3, map, wt, INTEGER(ord)[0],
                          R_NilValue, mln_threads(threads));
}

SEXP mln_factor_trace(SEXP post, SEXP u, SEXP l1, SEXP l2, SEXP contracted,
                      SEXP map, SEXP wt, SEXP metric, SEXP threads)
{
    if (metric == R_NilValue) Rf_error("Missing factor metric");
    return factor_moments(post, u, l1, l2, contracted, map, wt, 3, metric,
                          mln_threads(threads));
}
