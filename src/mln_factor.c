/* Integrate conditional derivatives over a posterior factor grid.
   For a loading, the corresponding conditional mean partial gains a
   multiplier u. The Hessian and third partials gain one such multiplier
   for every loading index. Use lexicographically packed upper triangles,
   as in .dirmult_tri(), without allocating index arrays of order p^3. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <limits.h>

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

SEXP mln_factor(SEXP post, SEXP u, SEXP l1, SEXP l2, SEXP l3, SEXP map,
                SEXP wt, SEXP ord)
{
    check_matrix(post, REALSXP);
    check_matrix(u, REALSXP);
    check_matrix(l1, REALSXP);
    check_matrix(map, INTSXP);
    if (TYPEOF(ord) != INTSXP || XLENGTH(ord) != 1)
        Rf_error("Invalid factor derivative order");
    const int n = Rf_nrows(post), m = Rf_ncols(post), rank = Rf_ncols(u);
    const int order = INTEGER(ord)[0], q = Rf_ncols(l1), count = Rf_nrows(map);
    if (order < 1 || order > 3 || rank > 2 || TYPEOF(wt) != REALSXP ||
        XLENGTH(wt) != n || Rf_ncols(map) != 2 || XLENGTH(post) != Rf_nrows(u) ||
        XLENGTH(post) != Rf_nrows(l1) || q > INT_MAX - count)
        Rf_error("Invalid dimensions for factor moments");
    const int p = q + count, nm = Rf_nrows(l1);
    if (order >= 2) {
        check_matrix(l2, REALSXP);
        if ((double)p * (p + 1.0) / 2 > INT_MAX ||
            Rf_nrows(l2) != nm || Rf_ncols(l2) != pairs(q))
            Rf_error("Invalid conditional factor Hessian");
    }
    if (order >= 3) {
        check_matrix(l3, REALSXP);
        if ((double)p * (p + 1.0) * (p + 2.0) / 6 > INT_MAX ||
            Rf_nrows(l3) != nm || Rf_ncols(l3) != triples(q))
            Rf_error("Invalid conditional third derivatives");
    }

    /* The axis indexed by zero is the constant 1. */
    int *base = (int *) R_alloc(p, sizeof(int));
    int *axis = (int *) R_alloc(p, sizeof(int));
    for (int j = 0; j < q; ++j) { base[j] = j; axis[j] = 0; }
    for (int j = 0; j < count; ++j) {
        const int a = INTEGER(map)[j], b = INTEGER(map)[(R_xlen_t)count + j];
        if (a < 1 || a > q || b < 1 || b > rank)
            Rf_error("Invalid loading index for factor moments");
        base[q + j] = a - 1;
        axis[q + j] = b;
    }

    SEXP ans = PROTECT(Rf_allocVector(VECSXP, order));
    double *d1 = result_matrix(ans, 0, n, p);
    double *d2 = order >= 2 ? result_matrix(ans, 1, n, (int)pairs(p)) : NULL;
    double *d3 = order >= 3 ? result_matrix(ans, 2, n, (int)triples(p)) : NULL;
    const double *prob = REAL(post), *nodes = REAL(u), *weight = REAL(wt);
    const double *G = REAL(l1), *H = order >= 2 ? REAL(l2) : NULL;
    const double *T = order >= 3 ? REAL(l3) : NULL;

    /* For the third derivative all pairs are reused. Limit the workspace
       to 64 nodes per pair, even for fine two-dimensional rules. */
    const int block = m < 64 ? m : 64;
    double *mean = (double *) R_alloc(p, sizeof(double));
    double *g = order >= 2 ? (double *) R_alloc((size_t)p * block, sizeof(double)) : NULL;
    double *h = order >= 3 ? (double *) R_alloc((size_t)pairs(p) * block, sizeof(double)) : NULL;
    double w[64], mult[3][64], monomial[10][64], wg[64], wh[64];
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
            /* Marginal Hessian = E[H] + E[g g'], g centred. */
            R_xlen_t pair = 0;
            for (int a = 0; a < p; ++a) {
                const double *ga = g + (R_xlen_t)a * block;
                for (int b = a; b < p; ++b, ++pair) {
                    const double *gb = g + (R_xlen_t)b * block;
                    const double *partial = H + nm * pair_id(q, base[a], base[b]) + first;
                    double sum = 0;
                    for (int t = 0; t < len; ++t) {
                        double hab = partial[t * n] * (mult[axis[a]][t] * mult[axis[b]][t]);
                        if (order == 3) h[pair * block + t] = hab;
                        sum += w[t] * (ga[t] * gb[t] + hab);
                    }
                    const R_xlen_t at = i + n * pair;
                    d2[at] = (start ? d2[at] : 0.) + weight[i] * sum;
                }
            }
            if (order < 3) { start += len; continue; }

            /* At most ten distinct weighted monomials through degree 3
               for two factors. The derivatives themselves remain packed. */
            int index = 0;
            for (int a = 0; a <= rank; ++a)
                for (int b = a; b <= rank; ++b)
                    for (int c = b; c <= rank; ++c, ++index)
                        for (int t = 0; t < len; ++t)
                            monomial[index][t] = w[t] * mult[a][t] * mult[b][t] * mult[c][t];

            /* Third derivative = E[T + g_a H_bc + g_b H_ac + g_c H_ab
               + g_a g_b g_c]. Fuse these products into one pass over the
               nodes. No predictor-by-pair intermediate is required. */
            R_xlen_t triple = 0;
            pair = 0;
            for (int a = 0; a < p; ++a) {
                if ((a & 15) == 0) R_CheckUserInterrupt();
                const double *ga = g + (R_xlen_t)a * block;
                for (int t = 0; t < len; ++t) wg[t] = w[t] * ga[t];
                for (int b = a; b < p; ++b, ++pair) {
                    const double *gb = g + (R_xlen_t)b * block;
                    const double *hab = h + pair * block;
                    for (int t = 0; t < len; ++t)
                        wh[t] = w[t] * (hab[t] + ga[t] * gb[t]);
                    const double *hac = hab;
                    const double *hbc = h + pair_id(p, b, b) * block;
                    for (int c = b; c < p; ++c, ++triple, hac += block, hbc += block) {
                        const double *gc = g + (R_xlen_t)c * block;
                        const double *power = monomial[triple_id(rank + 1, axis[a], axis[b], axis[c])];
                        const double *partial = T + nm * triple_id(q, base[a], base[b], base[c]) + first;
                        double sum = 0;
                        for (int t = 0; t < len; ++t)
                            sum += power[t] * partial[t * n] + wh[t] * gc[t] +
                                wg[t] * hbc[t] + w[t] * gb[t] * hac[t];
                        const R_xlen_t at = i + n * triple;
                        d3[at] = (start ? d3[at] : 0.) + weight[i] * sum;
                    }
                }
            }
            start += len;
        }
    }
    UNPROTECT(1);
    return ans;
}
