/* Push row derivatives through a dense multiple-predictor design.
   Each predictor has its own list of columns in X. Columns shared by
   predictors accumulate contributions from every occurrence. */

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

static void check_matrix(SEXP x, int n, int p, const char *label)
{
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) ||
        Rf_nrows(x) != n || Rf_ncols(x) != p)
        Rf_error("Invalid %s in multinomial logistic-normal derivatives", label);
}

static double *workspace(size_t n, size_t p)
{
    if (n && p > SIZE_MAX / sizeof(double) / n)
        Rf_error("Requested derivative workspace is too large");
    return (double *) R_alloc(n * p, sizeof(double));
}

/* The packed (i,j,k) columns are ordered by i, then j, then k. For
   fixed i <= j the last index starts at j. Store the base offset for
   each first index to avoid any cubic array of packed column indices. */
static inline size_t third_index(size_t i, size_t j, size_t k, size_t K,
                                 const size_t *base)
{
    if (k < i) {
        size_t t = k;
        k = j;
        j = i;
        i = t;
    } else if (k < j) {
        size_t t = k;
        k = j;
        j = t;
    }
    return base[i] + (j - i) * (2 * K - i - j + 1) / 2 + k - j;
}

/* Multiply one predictor's smoothing derivatives by a vector of row
   weights. Keeping the smoothing parameter index contiguous allows
   simultaneous accumulation for all smoothing parameters. */
static void add_weighted(double *restrict out, const double *restrict d,
                         const double *restrict w, size_t n, size_t m)
{
    if (m == 1) {
        for (size_t r = 0; r < n; r++) out[r] += d[r] * w[r];
    } else {
        for (size_t r = 0; r < n; r++) {
            for (size_t l = 0; l < m; l++) out[l] += d[l] * w[r];
            out += m;
            d += m;
        }
    }
}

SEXP mln_gh(SEXP X, SEXP jj, SEXP l1, SEXP l2, SEXP l3, SEXP d1b,
            SEXP deriv, SEXP fh)
{
    if (TYPEOF(X) != REALSXP || !Rf_isMatrix(X) ||
        TYPEOF(jj) != VECSXP || XLENGTH(jj) < 1 ||
        TYPEOF(deriv) != INTSXP || XLENGTH(deriv) != 1)
        Rf_error("Expected a design matrix, predictor column lists and derivative order");
    const int order = INTEGER(deriv)[0];
    const int n = Rf_nrows(X), p = Rf_ncols(X);
    const size_t K = XLENGTH(jj);
    if (order < 0 || order > 2 || n < 1 || p < 1 ||
        (double) K * (K + 1) / 2 > INT_MAX ||
        (order && (double) K * (K + 1) * (K + 2) / 6 > INT_MAX))
        Rf_error("Invalid dimensions or derivative order");
    check_matrix(l1, n, (int) K, "first derivative matrix");
    check_matrix(l2, n, (int) (K * (K + 1) / 2), "second derivative matrix");
    int m = 0;
    if (order) {
        check_matrix(l3, n, (int) ((double) K * (K + 1) * (K + 2) / 6),
                     "third derivative matrix");
        if (!Rf_isMatrix(d1b)) Rf_error("Expected a coefficient derivative matrix");
        m = Rf_ncols(d1b);
        check_matrix(d1b, p, m, "coefficient derivative matrix");
        if (order == 1) check_matrix(fh, p, p, "inverse Hessian");
    }

    /* Convert mgcv's mixture of integer and double indices to zero-based
       column numbers. A predictor with no estimable columns is allowed. */
    int **col = (int **) R_alloc(K, sizeof(int *));
    int *len = (int *) R_alloc(K, sizeof(int));
    for (size_t i = 0; i < K; i++) {
        SEXP v = VECTOR_ELT(jj, i);
        if ((TYPEOF(v) != INTSXP && TYPEOF(v) != REALSXP && !Rf_isNull(v)) ||
            XLENGTH(v) > p)
            Rf_error("Invalid predictor column list");
        len[i] = LENGTH(v);
        col[i] = (int *) R_alloc(len[i], sizeof(int));
        for (int a = 0; a < len[i]; a++) {
            double c = TYPEOF(v) == INTSXP ? INTEGER(v)[a] : REAL(v)[a];
            if (!(c >= 1 && c <= p) || c != (int) c)
                Rf_error("Invalid predictor column index");
            col[i][a] = (int) c - 1;
        }
    }

    const char *names[] = {"lb", "lbb", "d1H", "d2H", "trHid2H", ""};
    SEXP ans = PROTECT(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(ans, 0, Rf_allocVector(REALSXP, p));
    SET_VECTOR_ELT(ans, 1, Rf_allocMatrix(REALSXP, p, p));
    double *lb = REAL(VECTOR_ELT(ans, 0)), *lbb = REAL(VECTOR_ELT(ans, 1));
    memset(lb, 0, sizeof(double) * p);
    memset(lbb, 0, sizeof(double) * p * p);
    double *trace = NULL, **dH = NULL;
    if (order == 1) {
        SET_VECTOR_ELT(ans, 2, Rf_allocVector(REALSXP, m));
        trace = REAL(VECTOR_ELT(ans, 2));
        memset(trace, 0, sizeof(double) * m);
    } else if (order == 2) {
        SET_VECTOR_ELT(ans, 2, Rf_allocVector(VECSXP, m));
        SEXP dst = VECTOR_ELT(ans, 2);
        dH = (double **) R_alloc(m, sizeof(double *));
        for (int l = 0; l < m; l++) {
            SET_VECTOR_ELT(dst, l, Rf_allocMatrix(REALSXP, p, p));
            dH[l] = REAL(VECTOR_ELT(dst, l));
            memset(dH[l], 0, sizeof(double) * p * p);
        }
    }

    const double *x = REAL(X), *g = REAL(l1), *h = REAL(l2);
    const double *t = m ? REAL(l3) : NULL, *db = m ? REAL(d1b) : NULL;
    const double *V = trace ? REAL(fh) : NULL;
    size_t *base = (size_t *) R_alloc(K, sizeof(size_t));
    double *deta = NULL, *tV = NULL, *weight = NULL, *v = NULL, *sums = NULL;
    if (m) {
        deta = workspace(K * n, m);
        memset(deta, 0, sizeof(double) * n * K * m);
        if (trace) {
            tV = workspace(K, n);
            memset(tV, 0, sizeof(double) * K * n);
            weight = workspace(n, 1);
        } else {
            v = workspace(n, m);
            sums = workspace(m, 1);
        }
    }

    /* Score and d eta / d log(lambda). */
    size_t start = 0;
    for (size_t i = 0; i < K; i++) {
        base[i] = start;
        start += (K - i) * (K - i + 1) / 2;
        for (int a = 0; a < len[i]; a++) {
            int ia = col[i][a];
            const double *xi = x + (size_t) ia * n;
            double sum = 0;
            for (int r = 0; r < n; r++) {
                sum += xi[r] * g[i * n + r];
                for (int l = 0; l < m; l++)
                    deta[(i * n + r) * m + l] += xi[r] * db[(size_t) l * p + ia];
            }
            lb[ia] += sum;
        }
    }

    /* NCV needs a full dH per smoothing parameter. Contract one predictor
       pair at a time, keeping just n by m values in v. For REML/BFGS,
       first contract with the inverse Hessian, leaving only K by n
       weights in tV for the final multiplication by deta. */
    size_t pair = 0;
    for (size_t i = 0; i < K; i++) for (size_t j = i; j < K; j++, pair++) {
        if ((pair & 255) == 0) R_CheckUserInterrupt();
        if (m && trace) memset(weight, 0, sizeof(double) * n);
        if (m && dH) {
            memset(v, 0, sizeof(double) * n * m);
            for (size_t k = 0; k < K; k++)
                add_weighted(v, deta + k * n * m,
                             t + third_index(i, j, k, K, base) * n, n, m);
        }
        for (int a = 0; a < len[i]; a++) for (int b = 0; b < len[j]; b++) {
            size_t ia = col[i][a], jb = col[j][b];
            const double *xi = x + ia * n, *xj = x + jb * n;
            size_t ij = ia + jb * p, ji = jb + ia * p;
            double sum = 0;
            if (m && dH) memset(sums, 0, sizeof(double) * m);
            for (int r = 0; r < n; r++) {
                sum += xi[r] * (h[pair * n + r] * xj[r]);
                if (m && trace) weight[r] += xi[r] * V[ij] * xj[r];
                if (m && dH) for (int l = 0; l < m; l++)
                    sums[l] += xi[r] * (v[(size_t) r * m + l] * xj[r]);
            }
            lbb[ij] += sum;
            if (j != i) lbb[ji] += sum;
            if (m && dH) for (int l = 0; l < m; l++) {
                dH[l][ij] += sums[l];
                if (j != i) dH[l][ji] += sums[l];
            }
        }
        if (m && trace) {
            if (j != i) for (int r = 0; r < n; r++) weight[r] *= 2;
            for (size_t k = 0; k < K; k++) {
                const double *tk = t + third_index(i, j, k, K, base) * n;
                for (int r = 0; r < n; r++) tV[k * n + r] += tk[r] * weight[r];
            }
        }
    }
    if (m && trace) {
        for (size_t a = 0; a < K * n; a++)
            for (int l = 0; l < m; l++) trace[l] += tV[a] * deta[a * m + l];
    }
    UNPROTECT(1);
    return ans;
}
