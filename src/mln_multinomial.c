/* For zero independent dispersion the conditional model is exactly
   multinomial. Keep the stable log probabilities and tail complements
   from R, and fill the packed curvature arrays without a function call
   per triple at every factor node block. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <limits.h>

SEXP mln_multinomial(SEXP prob, SEXP comp, SEXP total, SEXP order)
{
    if (TYPEOF(prob) != REALSXP || TYPEOF(comp) != REALSXP ||
        !Rf_isMatrix(prob) || !Rf_isMatrix(comp) || TYPEOF(total) != REALSXP ||
        TYPEOF(order) != INTSXP || XLENGTH(order) != 1)
        Rf_error("Invalid conditional multinomial derivatives");
    const int n = Rf_nrows(prob), p = Rf_ncols(prob), d = INTEGER(order)[0];
    const double pairs = (double) p * (p + 1.0) / 2.0;
    const double triples = pairs * (p + 2.0) / 3.0;
    if (n < 1 || p < 1 || (d != 2 && d != 3) || XLENGTH(total) != n ||
        Rf_nrows(comp) != n || Rf_ncols(comp) != p || pairs > INT_MAX ||
        (d == 3 && triples > INT_MAX))
        Rf_error("Invalid dimensions for conditional multinomial derivatives");

    const double *a = REAL(prob), *q = REAL(comp), *w = REAL(total);
    SEXP ans = PROTECT(Rf_allocVector(VECSXP, d - 1));
    SET_VECTOR_ELT(ans, 0, Rf_allocMatrix(REALSXP, n, (int) pairs));
    if (d == 3) SET_VECTOR_ELT(ans, 1, Rf_allocMatrix(REALSXP, n, (int) triples));
    double *h = REAL(VECTOR_ELT(ans, 0));
    double *t = d == 3 ? REAL(VECTOR_ELT(ans, 1)) : NULL;
    for (int i = 0; i < p; ++i) {
        R_CheckUserInterrupt();
        const double *ai = a + (R_xlen_t)i * n, *qi = q + (R_xlen_t)i * n;
        for (int j = i; j < p; ++j, h += n) {
            const double *aj = a + (R_xlen_t)j * n, *qj = q + (R_xlen_t)j * n;
            for (int r = 0; r < n; ++r)
                h[r] = w[r] * ai[r] * (i == j ? -qi[r] : aj[r]);
            if (d == 2) continue;
            for (int k = j; k < p; ++k, t += n) {
                const double *ak = a + (R_xlen_t)k * n;
                for (int r = 0; r < n; ++r) {
                    double v;
                    if (i == k) v = -ai[r] * qi[r] * (qi[r] - ai[r]);
                    else if (i == j) v = ai[r] * ak[r] * (qi[r] - ai[r]);
                    else if (j == k) v = aj[r] * ai[r] * (qj[r] - aj[r]);
                    else v = -2 * ai[r] * aj[r] * ak[r];
                    t[r] = w[r] * v;
                }
            }
        }
    }
    UNPROTECT(1);
    return ans;
}

/* For the exact multinomial limit the contracted third derivative is
   -N (diag(p) - p p') (diag(A) - 2 A p). Evaluate the diagonal with
   the tail complement so a nearly certain category retains curvature. */
SEXP mln_multinomial_trace(SEXP prob, SEXP comp, SEXP total, SEXP metric)
{
    if (TYPEOF(prob) != REALSXP || !Rf_isMatrix(prob) ||
        TYPEOF(comp) != REALSXP || !Rf_isMatrix(comp) ||
        TYPEOF(metric) != REALSXP || !Rf_isMatrix(metric) || TYPEOF(total) != REALSXP)
        Rf_error("Invalid conditional multinomial trace arguments");
    const int n = Rf_nrows(prob), p = Rf_ncols(prob);
    if (n < 1 || p < 1 || XLENGTH(total) != n ||
        Rf_nrows(comp) != n || Rf_ncols(comp) != p || Rf_nrows(metric) != n ||
        Rf_ncols(metric) != (double) p * (p + 1.0) / 2.0)
        Rf_error("Invalid conditional multinomial trace dimensions");
    SEXP ans = PROTECT(Rf_allocMatrix(REALSXP, n, p));
    const double *a = REAL(prob), *q = REAL(comp), *w = REAL(total);
    const double *A = REAL(metric);
    double *out = REAL(ans), *v = (double *) R_alloc(p, sizeof(double));
    for (int r = 0; r < n; ++r) {
        if ((r & 255) == 0) R_CheckUserInterrupt();
        for (int i = 0; i < p; ++i) v[i] = 0;
        R_xlen_t pos = r;
        for (int i = 0; i < p; ++i) {
            R_xlen_t ii = r + (R_xlen_t) i * n;
            v[i] += A[pos] * (q[ii] - a[ii]);
            pos += n;
            for (int j = i + 1; j < p; ++j, pos += n) {
                v[i] -= 2 * A[pos] * a[r + (R_xlen_t) j * n];
                v[j] -= 2 * A[pos] * a[ii];
            }
        }
        for (int i = 0; i < p; ++i) {
            R_xlen_t ii = r + (R_xlen_t) i * n;
            double sum = q[ii] * v[i];
            for (int j = 0; j < p; ++j)
                if (i != j) sum -= a[r + (R_xlen_t) j * n] * v[j];
            out[ii] = -w[r] * a[ii] * sum;
        }
    }
    UNPROTECT(1);
    return ans;
}
