#define R_NO_REMAP
#include <R.h>
#include <R_ext/Utils.h>
#include <Rinternals.h>
#include <limits.h>

/* Compute H delta or T[.,delta,delta] directly from the packed
   symmetric partials. Repeated predictions of one
   observation can have different deletion shifts. */
static SEXP contract(SEXP packed, SEXP delta, SEXP rows, int third)
{
    if (!Rf_isReal(packed) || !Rf_isMatrix(packed) || !Rf_isReal(delta) || !Rf_isMatrix(delta) ||
        TYPEOF(rows) != INTSXP || XLENGTH(rows) != Rf_nrows(delta))
        Rf_error("Invalid QNCV derivative inputs");
    const int p = Rf_ncols(delta), n = Rf_nrows(packed), m = Rf_nrows(delta);
    double width = (double) p * (p + 1.0) / 2.0;
    if (third) width = width * (p + 2.0) / 3.0;
    if (p < 1 || width > INT_MAX || width != Rf_ncols(packed))
        Rf_error("Inconsistent QNCV derivative dimensions");
    const int *index = INTEGER(rows);
    for (int i = 0; i < m; ++i)
        if (index[i] < 1 || index[i] > n) Rf_error("Invalid QNCV prediction row");

    SEXP result = PROTECT(Rf_allocMatrix(REALSXP, m, p));
    const double *v = REAL(delta), *t = REAL(packed);
    double *out = REAL(result);
    for (R_xlen_t i = 0; i < XLENGTH(result); ++i) out[i] = 0.0;
    R_xlen_t col = 0;
    for (int j = 0; j < p; ++j) {
        R_CheckUserInterrupt();
        for (int k = j; k < p; ++k) {
            if (!third) {
                for (int i = 0; i < m; ++i) {
                    const R_xlen_t a = i + (R_xlen_t) m * j;
                    const R_xlen_t b = i + (R_xlen_t) m * k;
                    const double x = t[col + index[i] - 1];
                    out[a] += x * v[b];
                    if (k != j) out[b] += x * v[a];
                }
                col += n;
                continue;
            }
            for (int l = k; l < p; ++l, col += n) {
                for (int i = 0; i < m; ++i) {
                    const R_xlen_t a = i + (R_xlen_t) m * j;
                    const R_xlen_t b = i + (R_xlen_t) m * k;
                    const R_xlen_t c = i + (R_xlen_t) m * l;
                    const double x = t[col + index[i] - 1];
                    out[a] += (k == l ? x : 2 * x) * v[b] * v[c];
                    if (k != j) out[b] += 2 * x * v[a] * v[c];
                    if (l != k) out[c] += (j == k ? x : 2 * x) * v[a] * v[b];
                }
            }
        }
    }
    UNPROTECT(1);
    return result;
}

SEXP mln_hdelta(SEXP l2, SEXP delta, SEXP rows)
{
    return contract(l2, delta, rows, 0);
}

SEXP mln_qcv(SEXP packed, SEXP delta, SEXP rows)
{
    return contract(packed, delta, rows, 1);
}
