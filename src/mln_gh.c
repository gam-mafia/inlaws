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

/* The first slot of store holds the running dH. If a column is shared,
   a second set of matrices is needed to sum its contributions within
   each block before adding them to the running total. Reuse this space
   on subsequent calls. Disjoint designs write directly into the total. */
static double **derivative_matrices(SEXP dst, int m, int p, int clear)
{
    if (TYPEOF(dst) != VECSXP || XLENGTH(dst) != m)
        Rf_error("Inconsistent smoothing directions in derivative accumulator");
    double **dH = (double **) R_alloc(m, sizeof(double *));
    for (int l = 0; l < m; l++) {
        if (Rf_isNull(VECTOR_ELT(dst, l)))
            SET_VECTOR_ELT(dst, l, Rf_allocMatrix(REALSXP, p, p));
        SEXP mat = VECTOR_ELT(dst, l);
        check_matrix(mat, p, p, "accumulated Hessian derivative");
        dH[l] = REAL(mat);
        if (clear) memset(dH[l], 0, sizeof(double) * p * p);
    }
    return dH;
}

/* Convert mgcv's mixture of integer and double indices to zero-based
   column numbers. A predictor with no estimable columns is allowed.
   Optionally detect columns shared between predictors. */
static int **design_columns(SEXP jj, int p, int *len, int *shared)
{
    size_t K = XLENGTH(jj);
    int *used = shared ? (int *) R_alloc(p, sizeof(int)) : NULL;
    if (shared) memset(used, 0, sizeof(int) * p);
    int **col = (int **) R_alloc(K, sizeof(int *));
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
            if (shared) {
                if (used[col[i][a]]) *shared = 1;
                used[col[i][a]] = 1;
            }
        }
    }
    return col;
}

/* Pack D V D' for each row, where D maps coefficients to predictors.
   Store ordinary upper triangular entries. Quadrature handles symmetry. */
SEXP mln_trace_metric(SEXP X, SEXP jj, SEXP fh)
{
    if (TYPEOF(X) != REALSXP || !Rf_isMatrix(X) ||
        TYPEOF(jj) != VECSXP || XLENGTH(jj) < 1)
        Rf_error("Expected a design matrix and predictor column lists");
    const int n = Rf_nrows(X), p = Rf_ncols(X);
    const size_t K = XLENGTH(jj);
    if (n < 1 || p < 1 || (double) K * (K + 1) / 2 > INT_MAX)
        Rf_error("Invalid trace dimensions");
    check_matrix(fh, p, p, "inverse Hessian");
    int *len = (int *) R_alloc(K, sizeof(int));
    int **col = design_columns(jj, p, len, NULL);
    SEXP ans = PROTECT(Rf_allocMatrix(REALSXP, n, (int) (K * (K + 1) / 2)));
    const double *x = REAL(X), *V = REAL(fh);
    double *out = REAL(ans);
    for (size_t i = 0; i < K; i++) {
        R_CheckUserInterrupt();
        for (size_t j = i; j < K; j++, out += n) {
            memset(out, 0, sizeof(double) * n);
            for (int a = 0; a < len[i]; a++) for (int b = 0; b < len[j]; b++) {
                size_t ia = col[i][a], jb = col[j][b];
                const double *xi = x + ia * n, *xj = x + jb * n;
                double v = V[ia + jb * p];
                for (int r = 0; r < n; r++) out[r] += xi[r] * v * xj[r];
            }
        }
    }
    UNPROTECT(1);
    return ans;
}

static SEXP coefficient_derivatives(SEXP X, SEXP jj, SEXP l1, SEXP l2, SEXP l3,
                                    SEXP d1b, int order, SEXP fh, SEXP store, int direct)
{
    if (TYPEOF(X) != REALSXP || !Rf_isMatrix(X) ||
        TYPEOF(jj) != VECSXP || XLENGTH(jj) < 1)
        Rf_error("Expected a design matrix, predictor column lists and derivative order");
    const int n = Rf_nrows(X), p = Rf_ncols(X);
    const size_t K = XLENGTH(jj);
    if (order < 0 || order > 2 || n < 1 || p < 1 ||
        (double) K * (K + 1) / 2 > INT_MAX ||
        (order && !direct && (double) K * (K + 1) * (K + 2) / 6 > INT_MAX))
        Rf_error("Invalid dimensions or derivative order");
    check_matrix(l1, n, (int) K, "first derivative matrix");
    check_matrix(l2, n, (int) (K * (K + 1) / 2), "second derivative matrix");
    int m = 0;
    if (order) {
        if (direct) check_matrix(l3, n, (int) K, "contracted third derivatives");
        else check_matrix(l3, n, (int) ((double) K * (K + 1) * (K + 2) / 6),
                     "third derivative matrix");
        if (!Rf_isMatrix(d1b)) Rf_error("Expected a coefficient derivative matrix");
        m = Rf_ncols(d1b);
        check_matrix(d1b, p, m, "coefficient derivative matrix");
        if (order == 1 && !direct) check_matrix(fh, p, p, "inverse Hessian");
    }

    int append = !Rf_isNull(store) && !Rf_isNull(VECTOR_ELT(store, 0));
    int shared = 0;
    int *len = (int *) R_alloc(K, sizeof(int));
    int **col = design_columns(jj, p, len, append ? &shared : NULL);

    const char *names[] = {"lb", "lbb", "d1H", "d2H", "trHid2H", ""};
    SEXP ans = PROTECT(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(ans, 0, Rf_allocVector(REALSXP, p));
    SET_VECTOR_ELT(ans, 1, Rf_allocMatrix(REALSXP, p, p));
    double *lb = REAL(VECTOR_ELT(ans, 0)), *lbb = REAL(VECTOR_ELT(ans, 1));
    memset(lb, 0, sizeof(double) * p);
    memset(lbb, 0, sizeof(double) * p * p);
    double *trace = NULL, **dH = NULL, **total = NULL;
    if (order == 1) {
        SET_VECTOR_ELT(ans, 2, Rf_allocVector(REALSXP, m));
        trace = REAL(VECTOR_ELT(ans, 2));
        memset(trace, 0, sizeof(double) * m);
    } else if (order == 2) {
        SET_VECTOR_ELT(ans, 2, append ? VECTOR_ELT(store, 0) : Rf_allocVector(VECSXP, m));
        SEXP dst = VECTOR_ELT(ans, 2);
        if (!Rf_isNull(store) && !append) SET_VECTOR_ELT(store, 0, dst);
        dH = derivative_matrices(dst, m, p, !append);
        if (shared) {
            total = dH;
            if (Rf_isNull(VECTOR_ELT(store, 1)))
                SET_VECTOR_ELT(store, 1, Rf_allocVector(VECSXP, m));
            dH = derivative_matrices(VECTOR_ELT(store, 1), m, p, 1);
        }
    }

    const double *x = REAL(X), *g = REAL(l1), *h = REAL(l2);
    const double *t = m ? REAL(l3) : NULL, *db = m ? REAL(d1b) : NULL;
    const double *V = trace && !direct ? REAL(fh) : NULL;
    size_t *base = (size_t *) R_alloc(K, sizeof(size_t));
    double *deta = NULL, *tV = NULL, *weight = NULL, *v = NULL, *sums = NULL;
    if (m) {
        deta = workspace(K * n, m);
        memset(deta, 0, sizeof(double) * n * K * m);
        if (direct) {
            tV = REAL(l3);
        } else if (trace) {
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
        if (weight) memset(weight, 0, sizeof(double) * n);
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
                if (weight) weight[r] += xi[r] * V[ij] * xj[r];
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
        if (weight) {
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
    if (total) {
        for (int l = 0; l < m; l++)
            for (size_t j = 0; j < (size_t) p * p; j++)
                total[l][j] += dH[l][j];
    }
    UNPROTECT(1);
    return ans;
}

SEXP mln_gh(SEXP X, SEXP jj, SEXP l1, SEXP l2, SEXP l3, SEXP d1b,
            SEXP deriv, SEXP fh)
{
    if (TYPEOF(deriv) != INTSXP || XLENGTH(deriv) != 1)
        Rf_error("Expected a derivative order");
    return coefficient_derivatives(X, jj, l1, l2, l3, d1b, INTEGER(deriv)[0], fh,
                                   R_NilValue, 0);
}

/* The integration already produced the row weights T : (D V D'). */
SEXP mln_gh_trace(SEXP X, SEXP jj, SEXP l1, SEXP l2, SEXP contracted, SEXP d1b)
{
    return coefficient_derivatives(X, jj, l1, l2, contracted, d1b, 1,
                                   R_NilValue, R_NilValue, 1);
}

/* Never modify matrices exposed to R. Each private handle transfers its
   R-managed storage exactly once, even if an interrupt aborts the next
   block. Only the final call returns the matrices themselves. The address
   is a validity token, not a pointer to allocated memory. */
SEXP mln_gh_accumulate(SEXP X, SEXP jj, SEXP l1, SEXP l2, SEXP l3, SEXP d1b,
                       SEXP state, SEXP last)
{
    static char token;
    SEXP store;
    if (TYPEOF(last) != LGLSXP || XLENGTH(last) != 1 || LOGICAL(last)[0] == NA_LOGICAL)
        Rf_error("Expected a final block flag");
    if (Rf_isNull(state)) {
        store = PROTECT(Rf_allocVector(VECSXP, 2));
    } else {
        if (TYPEOF(state) != EXTPTRSXP || R_ExternalPtrAddr(state) != &token)
            Rf_error("Invalid or expired derivative accumulator");
        store = PROTECT(R_ExternalPtrProtected(state));
        R_ClearExternalPtr(state);
        R_SetExternalPtrProtected(state, R_NilValue);
    }
    SEXP ans = PROTECT(coefficient_derivatives(X, jj, l1, l2, l3, d1b, 2,
                                               R_NilValue, store, 0));
    if (!LOGICAL(last)[0])
        SET_VECTOR_ELT(ans, 2, R_MakeExternalPtr(&token, R_NilValue, store));
    UNPROTECT(2);
    return ans;
}
