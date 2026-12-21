/* One-step neighbourhood deletion for a dense multi-predictor design.
   The weighted row derivatives are those of the log likelihood. H is the
   negative penalised Hessian, but mgcv supplies dH for the positive log
   likelihood convention. Keep the signs of the individual row Hessians. */
#define R_NO_REMAP
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>

typedef struct {
    int n, p, k;
    const double *x;
    int *width, **col;
} Design;

static const double *matrix_data(SEXP x, int n, int p, const char *what)
{
    if (TYPEOF(x) != REALSXP || !Rf_isMatrix(x) ||
        Rf_nrows(x) != n || Rf_ncols(x) != p)
        Rf_error("Invalid %s in NCV deletion", what);
    return REAL(x);
}

static double *buffer(size_t n, size_t m)
{
    if (n && m > SIZE_MAX / sizeof(double) / n)
        Rf_error("NCV deletion workspace too large");
    return (double *) R_alloc(n * m, sizeof(double));
}

/* A consecutive range in the concatenated row vector per neighbourhood.
   Each prediction belongs to exactly one range, even for repeated rows. */
static void check_groups(SEXP rows, SEXP ends, int n, int groups)
{
    if (TYPEOF(rows) != INTSXP || TYPEOF(ends) != INTSXP ||
        XLENGTH(ends) != groups || XLENGTH(rows) > INT_MAX)
        Rf_error("Invalid NCV neighbourhood dimensions");
    int last = 0;
    for (int i = 0; i < groups; ++i) {
        int end = INTEGER(ends)[i];
        if (end < last || end > LENGTH(rows))
            Rf_error("Invalid NCV neighbourhood boundary");
        last = end;
    }
    if (last != LENGTH(rows)) Rf_error("Invalid NCV neighbourhood length");
    for (int i = 0; i < last; ++i)
        if (INTEGER(rows)[i] < 1 || INTEGER(rows)[i] > n)
            Rf_error("Invalid NCV neighbourhood row");
}

static void matvec(const double *a, const double *x, double *out, int p,
                   double scale, double add)
{
    const int stride = 1;
    F77_CALL(dgemv)("N", &p, &p, &scale, a, &p, x, &stride, &add,
                    out, &stride FCONE);
}

static double dot(const double *x, const double *y, int n)
{
    double v = 0;
    for (int i = 0; i < n; ++i) v += x[i] * y[i];
    return v;
}

static double max_abs(const double *v, int p)
{
    double result = 0;
    for (int j = 0; j < p; ++j) {
        double a = fabs(v[j]);
        if (!R_FINITE(a)) Rf_error("Non-finite NCV deletion residual");
        if (a > result) result = a;
    }
    return result;
}

/* Preconditioned conjugate gradients. Use the full fit inverse for the
   initial guess and preconditioner, matching mgcv's tolerance, iteration
   limit and zero-based iteration diagnostics. A signed update can make
   the deleted system indefinite. Do not assume a Cholesky factor exists. */
static int solve_change(int p, const double *a, const double *inv,
                        const double *b, double *x, double *work)
{
    double *r = work, *v = r + p, *av = v + p, *z = av + p;
    double tol = 1e-13 * max_abs(b, p);
    matvec(inv, b, x, p, 1, 0);
    memcpy(r, b, p * sizeof(double));
    matvec(a, x, r, p, -1, 1);
    matvec(inv, r, v, p, 1, 0);
    double rz = dot(r, v, p);
    for (int it = 0; it < 200; ++it) {
        matvec(a, v, av, p, 1, 0);
        double curvature = dot(v, av, p);
        if (curvature == 0 || rz == 0)
            return max_abs(r, p) <= tol ? it : 200;
        double alpha = rz / curvature;
        for (int j = 0; j < p; ++j) {
            x[j] += alpha * v[j];
            r[j] -= alpha * av[j];
        }
        if (max_abs(r, p) < tol) return it;
        matvec(inv, r, z, p, 1, 0);
        double next = dot(r, z, p);
        double ratio = next / rz;
        for (int j = 0; j < p; ++j) v[j] = z[j] + ratio * v[j];
        rz = next;
    }
    return 200;
}

/* D is the row's predictor-by-coefficient design. Accumulate D' l1
   and D' l2 D into the deletion score and system. A coefficient can
   belong to several predictors. */
static void add_row(const Design *d, int row, const double *l1,
                    const double *l2, double *score, double *system)
{
    const size_t n = d->n, p = d->p;
    size_t pair = 0;
    for (int j = 0; j < d->k; ++j) {
        for (int u = 0; u < d->width[j]; ++u) {
            int a = d->col[j][u];
            score[a] += d->x[row + n * a] * l1[row + n * j];
        }
        for (int h = j; h < d->k; ++h, ++pair) {
            double w = l2[row + n * pair];
            for (int v = 0; v < d->width[h]; ++v) {
                int b = d->col[h][v];
                for (int u = 0; u < d->width[j]; ++u) {
                    int a = d->col[j][u];
                    double inc = d->x[row + n * a] * d->x[row + n * b] * w;
                    system[a + p * b] += inc;
                    if (h != j) system[b + p * a] += inc;
                }
            }
        }
    }
}

/* Evaluate a single predictor slice of T[D db] for all log smoothing
   parameters. In a given predictor pair, contributions to every direction
   arrive in increasing third-index order. This preserves the summation
   order of the reference gradient through sensitive BFGS line searches.
   Only k by s storage is needed for the slice. */
static void add_ordered(const Design *d, int row, const double *l2,
                        const double *l3, int s, const double *z,
                        const double *dir, const int *base,
                        double *ans, double *rhs)
{
    const size_t n = d->n, p = d->p, k = d->k;
    for (size_t j = 0; j < k; ++j) {
        memset(ans, 0, k * s * sizeof(double));
        /* h <= r. Insert j into the sorted pair to locate a packed
           entry. Use both symmetric entries in the current slice. */
        for (size_t h = 0; h < k; ++h) {
            for (size_t r = h; r < k; ++r) {
                size_t col = j <= h ? base[j*k + h] + r :
                             j <= r ? base[h*k + j] + r : base[h*k + r] + j;
                double t = l3[row + n * col];
                double *restrict a = ans + h * s;
                const double *restrict x = dir + r * s;
                for (int l = 0; l < s; ++l) a[l] += t * x[l];
                if (r != h) {
                    double *restrict b = ans + r * s;
                    const double *restrict y = dir + h * s;
                    for (int l = 0; l < s; ++l) b[l] += t * y[l];
                }
            }
        }
        /* Keep separate third- and second-order updates for each
           predictor pair, including any shared design columns. */
        for (size_t h = 0; h < k; ++h) {
            size_t lo = j < h ? j : h, hi = j < h ? h : j;
            size_t pair = lo * (2*k - lo + 1) / 2 + hi - lo;
            double w = l2[row + n * pair];
            for (int l = 0; l < s; ++l) {
                double dt = ans[h*s + l] * z[h];
                double dw = w * dir[h*s + l];
                for (int u = 0; u < d->width[j]; ++u) {
                    int a = d->col[j][u];
                    rhs[a + p*l] -= d->x[row + n*a] * dt;
                }
                for (int u = 0; u < d->width[j]; ++u) {
                    int a = d->col[j][u];
                    rhs[a + p*l] += d->x[row + n*a] * dw;
                }
            }
        }
    }
}

/* For deletion shift delta and all smoothing directions db, add
      D' (l2 - l3[.,.,D delta]) D db
   to the right hand sides. The reordered version contracts the tensor
   once per deleted row per neighbourhood. Each distinct predictor
   pair of a sorted triple contributes exactly once to the upper
   triangle, including triples with repeated indices. */
static void add_directions(const Design *d, int row, const double *l2,
                           const double *l3, const double *delta,
                           const double *db, int s, double *rhs,
                           double *z, double *mat, double *dir, double *ans,
                           const int *base)
{
    const size_t n = d->n, p = d->p;
    const int k = d->k;
    size_t pair = 0, triple = 0;
    for (int j = 0; j < k; ++j) {
        z[j] = 0;
        for (int u = 0; u < d->width[j]; ++u) {
            int a = d->col[j][u];
            z[j] += d->x[row + n * a] * delta[a];
        }
        if (!base) for (int h = j; h < k; ++h)
            mat[j + k * h] = l2[row + n * pair++];
    }
    for (int l = 0; l < s; ++l) {
        for (int j = 0; j < k; ++j) {
            double v = 0;
            for (int u = 0; u < d->width[j]; ++u) {
                int a = d->col[j][u];
                v += d->x[row + n * a] * db[a + p * l];
            }
            dir[base ? l + (size_t) s * j : j + (size_t) k * l] = v;
        }
    }
    if (base) {
        add_ordered(d, row, l2, l3, s, z, dir, base, ans, rhs);
        return;
    }
    for (int j = 0; j < k; ++j) {
        for (int h = j; h < k; ++h) {
            double value = mat[j + k * h];
            for (int r = h; r < k; ++r) {
                double t = l3[row + n * triple++];
                value -= t * z[r];
                if (r != h) mat[j + k * r] -= t * z[h];
                if (j != h) mat[h + k * r] -= t * z[j];
            }
            mat[j + k * h] = value;
            mat[h + k * j] = value;
        }
    }
    const double one = 1, zero = 0;
    F77_CALL(dgemm)("N", "N", &k, &s, &k, &one, mat, &k, dir, &k,
                    &zero, ans, &k FCONE FCONE);
    for (int l = 0; l < s; ++l) {
        for (int j = 0; j < k; ++j) {
            double v = ans[j + (size_t) k * l];
            for (int u = 0; u < d->width[j]; ++u) {
                int a = d->col[j][u];
                rhs[a + p * l] += d->x[row + n * a] * v;
            }
        }
    }
}

static void predict_rows(const Design *d, const int *rows, int start, int end,
                         int m, const double *beta, const double *change,
                         double *out)
{
    for (int j = 0; j < d->k; ++j) {
        for (int i = start; i < end; ++i) {
            double v = 0;
            for (int u = 0; u < d->width[j]; ++u) {
                int a = d->col[j][u];
                v += d->x[rows[i] - 1 + (size_t) d->n * a] * (beta[a] - change[a]);
            }
            out[i + (size_t) m * j] = v;
        }
    }
}

SEXP mln_deletion(SEXP X, SEXP jj, SEXP beta, SEXP H, SEXP Hi,
                  SEXP dH, SEXP db, SEXP l1, SEXP l2, SEXP l3,
                  SEXP drop, SEXP ma, SEXP pred, SEXP md, SEXP ordered)
{
    if (TYPEOF(X) != REALSXP || !Rf_isMatrix(X) || TYPEOF(jj) != VECSXP ||
        TYPEOF(db) != REALSXP || !Rf_isMatrix(db) || TYPEOF(dH) != VECSXP)
        Rf_error("Invalid design or derivatives in NCV deletion");
    const int n = Rf_nrows(X), p = Rf_ncols(X), k = LENGTH(jj), s = Rf_ncols(db);
    const int groups = LENGTH(ma), m = LENGTH(pred);
    const double triples = (double) k * (k + 1.0) * (k + 2.0) / 6;
    if (n < 1 || p < 1 || k < 1 || s < 1 || triples > INT_MAX ||
        (double) m * k > INT_MAX || TYPEOF(beta) != REALSXP ||
        XLENGTH(beta) != p || XLENGTH(dH) != s)
        Rf_error("Invalid dimensions in NCV deletion");
    check_groups(drop, ma, n, groups);
    check_groups(pred, md, n, groups);
    const double *h = matrix_data(H, p, p, "penalised Hessian");
    const double *inv = matrix_data(Hi, p, p, "inverse Hessian");
    const double *b = matrix_data(db, p, s, "coefficient derivatives");
    const double *g = matrix_data(l1, n, k, "first partials");
    const double *w = matrix_data(l2, n, k * (k + 1) / 2, "second partials");
    const double *t = matrix_data(l3, n, (int) triples, "third partials");
    const double **dh = (const double **) R_alloc(s, sizeof(double *));
    for (int l = 0; l < s; ++l)
        dh[l] = matrix_data(VECTOR_ELT(dH, l), p, p, "Hessian derivative");
    Design d = {n, p, k, REAL(X), (int *) R_alloc(k, sizeof(int)),
                (int **) R_alloc(k, sizeof(int *))};
    for (int j = 0; j < k; ++j) {
        SEXP index = VECTOR_ELT(jj, j);
        if ((TYPEOF(index) != INTSXP && TYPEOF(index) != REALSXP &&
             !Rf_isNull(index)) || XLENGTH(index) > p)
            Rf_error("Invalid NCV predictor column list");
        d.width[j] = LENGTH(index);
        d.col[j] = (int *) R_alloc(d.width[j], sizeof(int));
        for (int u = 0; u < d.width[j]; ++u) {
            double a = TYPEOF(index) == INTSXP ? INTEGER(index)[u] : REAL(index)[u];
            if (!(a >= 1 && a <= p) || a != (int) a)
                Rf_error("Invalid NCV predictor column");
            d.col[j][u] = (int) a - 1;
        }
    }

    const char *names[] = {"eta", "deta", "iterations", ""};
    SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(result, 0, Rf_allocMatrix(REALSXP, m, k));
    SET_VECTOR_ELT(result, 1, Rf_allocMatrix(REALSXP, m * k, s));
    SET_VECTOR_ELT(result, 2, Rf_allocVector(INTSXP, 2));
    double *eta = REAL(VECTOR_ELT(result, 0)), *deta = REAL(VECTOR_ELT(result, 1));
    int *iterations = INTEGER(VECTOR_ELT(result, 2));
    iterations[0] = iterations[1] = 0;
    double *system = buffer(p, p), *score = buffer(p, 1), *change = buffer(p, 1);
    double *work = buffer(p, 4), *rhs = buffer(p, s), *derivative = buffer(p, 1);
    double *z = buffer(k, 1), *mat = NULL;
    int *base = NULL;
    if (Rf_asLogical(ordered)) {
        base = (int *) R_alloc((size_t) k * k, sizeof(int));
        int offset = 0;
        for (int j = 0; j < k; ++j)
            for (int h = j; h < k; ++h) {
                base[j*k + h] = offset - h;
                offset += k - h;
            }
    } else {
        mat = buffer(k, k);
    }
    double *dir = buffer(k, s), *ans = buffer(k, s);

    int first = 0, from = 0;
    for (int i = 0; i < groups; ++i) {
        R_CheckUserInterrupt();
        int last = INTEGER(ma)[i], to = INTEGER(md)[i];
        memcpy(system, h, (size_t) p * p * sizeof(double));
        memset(score, 0, p * sizeof(double));
        for (int a = first; a < last; ++a)
            add_row(&d, INTEGER(drop)[a] - 1, g, w, score, system);
        int it = solve_change(p, system, inv, score, change, work);
        if (it > iterations[0]) iterations[0] = it;
        predict_rows(&d, INTEGER(pred), from, to, m, REAL(beta), change, eta);

        for (int l = 0; l < s; ++l)
            matvec(dh[l], change, rhs + (size_t) p * l, p, 1, 0);
        for (int a = first; a < last; ++a)
            add_directions(&d, INTEGER(drop)[a] - 1, w, t, change, b, s, rhs,
                           z, mat, dir, ans, base);
        for (int l = 0; l < s; ++l) {
            it = solve_change(p, system, inv, rhs + (size_t) p * l, derivative, work);
            if (it > iterations[1]) iterations[1] = it;
            predict_rows(&d, INTEGER(pred), from, to, m, b + (size_t) p * l,
                         derivative, deta + (size_t) m * k * l);
        }
        first = last;
        from = to;
    }
    UNPROTECT(1);
    return result;
}
