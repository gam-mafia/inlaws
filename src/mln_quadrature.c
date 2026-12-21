/* Adaptive quadrature for the independent-logit multinomial mixture.
 * The R implementations in multinomial-logistic-normal-numerics.R
 * supply the reference formulas and the validation path. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <string.h>
#include "mln_parallel.h"

SEXP mln_parallel(void)
{
    return Rf_mkString(MLN_BACKEND);
}

#define MAX_NODES 60

typedef struct {
    int nodes, order, estimate, large;
    const double *x, *logw;
} Rule;

/* Partial derivatives with respect to the mean and log SD. */
enum { MASS, M, S, MM, MS, SS, MMM, MMS, MSS, SSS, TERMS };

static Rule make_rule(SEXP x, SEXP lw, SEXP order, int estimate, SEXP y)
{
    int d = Rf_asInteger(order);
    if (TYPEOF(x) != REALSXP || TYPEOF(lw) != REALSXP ||
        XLENGTH(x) < 1 || XLENGTH(x) > MAX_NODES || XLENGTH(x) != XLENGTH(lw) ||
        d < 0 || d > 3 || estimate == NA_LOGICAL)
        Rf_error("Invalid multinomial logistic-normal quadrature rule");
    Rule r = {LENGTH(x), d, estimate, 0, REAL(x), REAL(lw)};
    const double *count = REAL(y);
    for (R_xlen_t i = 0; i < XLENGTH(y); i++) {
        if (count[i] > 1e5) {
            r.large = 1;
            break;
        }
    }
    return r;
}

/* Mode of the conditional log rate. */
static inline double mode(double base, double y, double v)
{
    if (v == 0) return base;
    double t = base + v * y;
    double logv = log(v);
    double x = fmin(t, log1p(fmax(t + logv, 0.0)) - logv);
    for (int it = 0; it < 15; it++) {
        double rate = exp(x);
        double step = (x - base + v * (rate - y)) / (1 + v * rate);
        x -= step;
        if (fabs(step) < 1e-10) break;
    }
    return x;
}

/* Keep only one quadrature rule's nodes and weights in memory. */
static void inner(const Rule *r, double base, double y, double sd,
                  double log_factorial, double *out)
{
    const int nodes = r->nodes, order = r->order, estimate = r->estimate;
    double lograte = mode(base, y, sd * sd);
    double rate = exp(lograte);
    double b = 1 / (1 + sd * sd * rate);
    double width = sqrt(b), skew = (1 - b) * sd * width / 6;
    double a = sd * rate * b, shift = sd * (y - rate);
    double w[MAX_NODES], z[MAX_NODES], lambda[MAX_NODES];
    /* Preserve the original log weights for very large counts or
       when even the joint mass at the mode would underflow. Moving a
       small term across a very large log mass can affect derivatives. */
    const int logged = r->large ||
        y * lograte - rate - log_factorial - 0.5 * shift * shift < log(DBL_MIN);
    double peak = -INFINITY;
    for (int j = 0; j < nodes; j++) {
        double cz = skew * r->x[j];
        double delta = r->x[j] * (1 - cz + cz * cz);
        z[j] = shift + width * delta;
        double lr = lograte + sd * width * delta;
        lambda[j] = exp(lr);
        double lp = r->large && lambda[j] > DBL_MIN ?
            dpois(y, lambda[j], 1) : y * lr - lambda[j] - log_factorial;
        const double lw = logged ?
            r->logw[j] + log1p(cz * (3 * cz - 2)) : r->logw[j];
        w[j] = lw + lp - 0.5 * z[j] * z[j];
        if (w[j] > peak) peak = w[j];
    }
    double sum = 0, m = 0, s = 0;
    for (int j = 0; j < nodes; j++) {
        /* The cubic map has Jacobian 3*(cz - 1/3)^2 + 2/3.
           It is positive and bounded for the allowed SDs and nodes.
           Multiply after centring the log weights to save one log1p
           per node. The same normaliser applies to every partial. */
        const double cz = skew * r->x[j];
        w[j] = exp(w[j] - peak) * (logged ? 1 : 1 + cz * (3 * cz - 2));
        sum += w[j];
        if (order && w[j] > 0) {
            m += w[j] * (b * (y - lambda[j]) + a * z[j]);
            if (estimate) s += w[j] * (z[j] * z[j] - 1);
        }
    }
    out[MASS] = peak + log(sum) + log(width);
    if (!order) return;
    out[M] = m /= sum;
    if (estimate) out[S] = s /= sum;
    if (order < 2) return;

    /* Centring before forming powers avoids cancellation for large counts.
     * Skip nodes with zero posterior mass before cubing far-tail rates. */
    double mm = 0, ms = 0, ss = 0, mmm = 0, mms = 0, mss = 0, sss = 0;
    for (int j = 0; j < nodes; j++) {
        if (w[j] == 0) continue;
        double p = w[j] / sum;
        double g = b * (y - lambda[j]) + a * z[j] - m;
        double gg = -b * b * lambda[j] - a * a;
        mm += p * (gg + g * g);
        if (order == 3)
            mmm += p * (-b * b * b * lambda[j] + g * (3 * gg + g * g));
        if (estimate) {
            double h = z[j] * z[j] - 1 - s;
            double gh = -2 * a * z[j], hh = -2 * z[j] * z[j];
            ms += p * (gh + g * h);
            ss += p * (hh + h * h);
            if (order == 3) {
                mms += p * (2 * g * gh + h * (gg + g * g));
                mss += p * (-2 * gh + 2 * h * gh + g * (hh + h * h));
                sss += p * (-2 * hh + h * (3 * hh + h * h));
            }
        }
    }
    out[MM] = mm;
    if (estimate) {
        out[MS] = ms;
        out[SS] = ss;
    }
    if (order == 3) {
        out[MMM] = mmm;
        if (estimate) {
            out[MMS] = 2 * a * a + mms;
            out[MSS] = mss;
            out[SSS] = sss;
        }
    }
}

/* Inner-only entry point for validation and benchmarking. */
SEXP mln_inner(SEXP base, SEXP y, SEXP sd, SEXP x, SEXP lw, SEXP order, SEXP estimate)
{
    R_xlen_t n = XLENGTH(base);
    if (TYPEOF(base) != REALSXP || TYPEOF(y) != REALSXP || TYPEOF(sd) != REALSXP ||
        XLENGTH(y) != n || XLENGTH(sd) != n)
        Rf_error("Invalid inputs to multinomial logistic-normal inner quadrature");
    Rule r = make_rule(x, lw, order, Rf_asLogical(estimate), y);
    const int fixed[] = {MASS, M, MM, MMM};
    int p = r.estimate ? (r.order + 1) * (r.order + 2) / 2 : r.order + 1;
    SEXP ans = PROTECT(Rf_allocVector(VECSXP, p));
    double *out[TERMS], z[TERMS];
    for (int j = 0; j < p; j++) {
        SET_VECTOR_ELT(ans, j, Rf_allocVector(REALSXP, n));
        out[j] = REAL(VECTOR_ELT(ans, j));
    }
    const double *mu = REAL(base), *count = REAL(y), *scale = REAL(sd);
    for (R_xlen_t i = 0; i < n; i++) {
        if ((i & 4095) == 0) R_CheckUserInterrupt();
        inner(&r, mu[i], count[i], scale[i], lgammafn(count[i] + 1), z);
        for (int j = 0; j < p; j++)
            out[j][i] = z[r.estimate ? j : fixed[j]];
    }
    UNPROTECT(1);
    return ans;
}

/* Number of packed upper-triangular entries including the diagonal.
 * Use doubles for dimension checks before converting to matrix indices. */
static double triples(int p)
{
    return (double) p * (p + 1) * (p + 2) / 6;
}

static int pair_index(int p, int a, int b)
{
    return (int) ((double) a * p - 0.5 * a * (a + 1) + b);
}

/* a <= b. Insert c into the ordered triple. */
static int triple_index(int p, int a, int b, int c)
{
    if (c < b) {
        int swap = b;
        b = c;
        c = swap;
    }
    if (b < a) {
        int swap = a;
        a = b;
        b = swap;
    }
    return (int) (triples(p) - triples(p - a)) + pair_index(p - a, b - a, c - a);
}

static inline double dot(const double *x, const double *y, int n)
{
    double s = 0;
    for (int i = 0; i < n; i++) s += x[i] * y[i];
    return s;
}

/* Contract the marginal third derivatives with symmetric A directly.
 * For centred conditional score g, conditional Hessian H and third
 * derivatives T, average T:A + g (tr(A H) + g' A g) + 2 H A g.
 * Rows of A are packed like the Hessian, with unscaled off-diagonals.
 * Only A g is dense in the predictor and quadrature indices. */
static void contract(const Rule *r, int K, int p, const int *group,
                     const double *w, const double *g, const double *h,
                     const double *t, const double *A, double *ag,
                     double *out, R_xlen_t n)
{
    const int nodes = r->nodes, mixed = r->estimate ? K : 0;
    double moment[MAX_NODES] = {0};
    R_xlen_t ix = 0;
    memset(ag, 0, (size_t) p * nodes * sizeof(double));
    for (int a = 0; a < p; a++) {
        const int u = a * nodes;
        const double aa = A[ix];
        ix += n;
        for (int j = 0; j < nodes; j++) ag[u + j] += aa * g[u + j];
        for (int b = a + 1; b < p; b++, ix += n) {
            const int v = b * nodes;
            const double ab = A[ix];
            for (int j = 0; j < nodes; j++) {
                ag[u + j] += ab * g[v + j];
                ag[v + j] += ab * g[u + j];
            }
        }
        /* All contributions to (A g)[a] are now available. */
        for (int j = 0; j < nodes; j++)
            moment[j] += g[u + j] * ag[u + j] + aa * h[u + j];
    }
    for (int a = 0; a < mixed; a++) {
        const int b = K + group[a] - 1;
        const double ab = A[n * pair_index(p, a, b)];
        for (int j = 0; j < nodes; j++)
            moment[j] += 2 * ab * h[(p + a) * nodes + j];
    }
    for (int a = 0; a < p; a++) {
        const double aa = A[n * pair_index(p, a, a)];
        double sum = 0;
        for (int j = 0; j < nodes; j++) {
            const int k = a * nodes + j;
            sum += w[j] * (aa * t[k] + g[k] * moment[j] + 2 * h[k] * ag[k]);
        }
        out[n * a] = sum;
    }
    /* A log SD may be shared by several means. */
    for (int a = 0; a < mixed; a++) {
        const int b = K + group[a] - 1;
        const double aa = A[n * pair_index(p, a, a)];
        const double ab = A[n * pair_index(p, a, b)];
        const double bb = A[n * pair_index(p, b, b)];
        double ma = 0, mb = 0;
        for (int j = 0; j < nodes; j++) {
            const int k = (p + a) * nodes + j;
            const double mms = t[k], mss = t[k + K * nodes];
            ma += w[j] * (2 * ab * mms + bb * mss + 2 * h[k] * ag[b * nodes + j]);
            mb += w[j] * (aa * mms + 2 * ab * mss + 2 * h[k] * ag[a * nodes + j]);
        }
        out[n * a] += ma;
        out[n * b] += mb;
    }
}

/* Log derivatives of an integrated probability, one observation at a
 * time. Store only nonzero conditional Hessian and third-order terms.
 * The first p columns of h and t hold pure derivatives. For estimated
 * log SDs the next K columns are mixed mean/SD entries, with a second
 * set of K mixed entries at order three. */
static void accumulate(const Rule *r, int K, int p, const int *group,
                       double *w, double *g, double *h, double *t,
                       double **out, int row, int n,
                       const double *metric, double *ag)
{
    int nodes = r->nodes;
    double peak = -INFINITY, sum = 0;
    for (int j = 0; j < nodes; j++)
        if (w[j] > peak) peak = w[j];
    for (int j = 0; j < nodes; j++) {
        w[j] = exp(w[j] - peak);
        sum += w[j];
    }
    out[0][row] = peak + log(sum);
    if (!r->order) return;

    for (int j = 0; j < nodes; j++) w[j] /= sum;
    for (int a = 0; a < p; a++) {
        double *ga = g + a * nodes;
        double mean = dot(w, ga, nodes);
        out[1][row + (R_xlen_t) n * a] = mean;
        for (int j = 0; j < nodes; j++) ga[j] -= mean;
    }
    if (r->order < 2) return;

    if (metric)
        contract(r, K, p, group, w, g, h, t, metric + row, ag, out[3] + row, n);

    /* Dense central moments in mgcv's packed order. */
    R_xlen_t i2 = row, i3 = row;
    for (int a = 0; a < p; a++) {
        double wg[MAX_NODES], wgg[MAX_NODES];
        for (int j = 0; j < nodes; j++) wg[j] = w[j] * g[a * nodes + j];
        for (int b = a; b < p; b++) {
            const double *gb = g + b * nodes;
            out[2][i2] = dot(wg, gb, nodes);
            i2 += n;
            if (r->order == 3 && !metric) {
                for (int j = 0; j < nodes; j++) wgg[j] = wg[j] * gb[j];
                for (int c = b; c < p; c++) {
                    out[3][i3] = dot(wgg, g + c * nodes, nodes);
                    i3 += n;
                }
            }
        }
    }

    /* Conditional curvature, plus all three permutations of the
     * covariance between the score and the conditional Hessian. */
    int count = p + (r->estimate ? K : 0);
    for (int i = 0; i < count; i++) {
        int a = i < p ? i : i - p;
        int b = i < p ? i : K + group[a] - 1;
        double *hi = h + i * nodes;
        out[2][row + (R_xlen_t) n * pair_index(p, a, b)] += dot(w, hi, nodes);
        if (r->order == 3 && !metric) {
            for (int j = 0; j < nodes; j++) hi[j] *= w[j];
            for (int c = 0; c < p; c++) {
                int mult = 1 + (a == c) + (b == c);
                int ix = triple_index(p, a, b, c);
                out[3][row + (R_xlen_t) n * ix] += mult * dot(hi, g + c * nodes, nodes);
            }
            int ix = triple_index(p, a, a, b);
            out[3][row + (R_xlen_t) n * ix] += dot(w, t + i * nodes, nodes);
            if (i >= p) {
                ix = triple_index(p, a, b, b);
                out[3][row + (R_xlen_t) n * ix] += dot(w, t + (i + K) * nodes, nodes);
            }
        }
    }
}

/* Find the common log-rate mode by profiling out the independent errors.
 * Newton's approximation affects only the location and scale of the rule.
 * Use the same block stopping criterion as .mln_log_rate_mode(). Stopping
 * separately at each observation can perturb higher derivatives for short
 * quadrature rules. Only four scalars per row need to survive iterations. */
typedef struct {
    double center, total, info, skew;
} Grid;

static void outer_modes(int n, int J, int rows, const double *mu,
                        const double *y, const double *sd, Grid *grid)
{
    for (int i = 0; i < rows; i++) {
        double top = -INFINITY, total = 0;
        for (int j = 0; j < J; j++) {
            R_xlen_t k = i + (R_xlen_t) j * n;
            total += y[k];
            if (mu[k] > top) top = mu[k];
        }
        long double sum = 0;
        for (int j = 0; j < J; j++) sum += exp(mu[i + (R_xlen_t) j * n] - top);
        grid[i].center = log(total) - top - log((double) sum);
        grid[i].total = total;
    }
    for (int it = 0; it < 12; it++) {
        double max_step = 0;
        for (int i = 0; i < rows; i++) {
            long double gradient = 0, info = 0, skew = 0;
            double center = grid[i].center;
            for (int j = 0; j < J; j++) {
                R_xlen_t k = i + (R_xlen_t) j * n;
                double v = sd[k] * sd[k];
                double rate = exp(mode(mu[k] + center, y[k], v));
                double b = 1 / (1 + v * rate);
                info += rate * b;
                skew += rate * b * b * b;
                gradient += y[k] - rate - 0.5 * (1 - b) * b;
            }
            double step = (double) gradient / (double) info;
            grid[i].center += step;
            grid[i].info = (double) info;
            grid[i].skew = (double) skew;
            if (fabs(step) > max_step) max_step = fabs(step);
        }
        if (max_step < 1e-6) break;
    }
}

static void outer_grid(const Rule *r, const Grid *mode, double *h, double *w)
{
    double width = 1 / sqrt(mode->info);
    double skew = mode->skew * width * width * width / 6;
    double constant = log(mode->total * width * sqrt(2 * M_PI));
    for (int j = 0; j < r->nodes; j++) {
        double cz = skew * r->x[j];
        h[j] = mode->center + width * (r->x[j] * (1 - cz + cz * cz));
        w[j] = r->logw[j] + log1p(cz * (3 * cz - 2)) + constant;
    }
}

typedef struct {
    const Rule *rule;
    int n, J, p;
    const int *groups;
    const double *location, *count, *scale, *metric;
    double **out;
    const Grid *modes;
    const double *factorial;
    double *scratch;
    size_t ng, nh, nt, stride;
    int start, rows, workers;
} RowJob;

/* A row includes every node and category for one conditional observation.
 * Only independent rows run concurrently. Within a row all reductions
 * retain the serial summation order. */
static void integrate_rows(void *context, size_t worker)
{
    const RowJob *job = context;
    const Rule *r = job->rule;
    const int n = job->n, J = job->J, K = J - 1, p = job->p, nodes = r->nodes;
    const int *groups = job->groups;
    double *m = job->scratch + worker * job->stride;
    double *obs = m + J, *s = obs + J;
    double *g = s + J, *h = g + job->ng, *t = h + job->nh;
    double *ag = job->metric ? t + job->nt : NULL;
    int begin = (int) (worker * job->rows / job->workers);
    int end = (int) ((worker + 1) * job->rows / job->workers);
    for (int row = begin; row < end; row++) {
        int i = job->start + row;
        const double *lf = job->factorial + (size_t) row * J;
        for (int j = 0; j < J; j++) {
            R_xlen_t idx = i + (R_xlen_t) j * n;
            m[j] = job->location[idx];
            obs[j] = job->count[idx];
            s[j] = job->scale[idx];
        }
        double grid[MAX_NODES], w[MAX_NODES];
        outer_grid(r, job->modes + row, grid, w);
        memset(g, 0, (job->ng + job->nh + job->nt) * sizeof(double));
        for (int a = 0; a < nodes; a++) {
            double logmass = 0;
            for (int j = 0; j < J; j++) {
                double d[TERMS];
                inner(r, m[j] + grid[a], obs[j], s[j], lf[j], d);
                logmass += d[MASS];
                if (!r->order) continue;
                if (j < K) {
                    int mean = j * nodes + a;
                    g[mean] = d[M];
                    if (r->order >= 2) h[mean] = d[MM];
                    if (r->order == 3) t[mean] = d[MMM];
                }
                if (groups) {
                    int group_col = (K + groups[j] - 1) * nodes + a;
                    g[group_col] += d[S];
                    if (r->order >= 2) h[group_col] += d[SS];
                    if (r->order == 3) t[group_col] += d[SSS];
                    if (j < K && r->order >= 2) {
                        int mix = (p + j) * nodes + a;
                        h[mix] = d[MS];
                        if (r->order == 3) {
                            t[mix] = d[MMS];
                            t[mix + K * nodes] = d[MSS];
                        }
                    }
                }
            }
            w[a] += logmass;
        }
        accumulate(r, K, p, groups, w, g, h, t, job->out, i, n, job->metric, ag);
    }
}

static int same_shape(SEXP x, int n, int J)
{
    return TYPEOF(x) == REALSXP && Rf_isMatrix(x) &&
        Rf_nrows(x) == n && Rf_ncols(x) == J && XLENGTH(x) == (R_xlen_t)n * J;
}

static SEXP block(SEXP mu, SEXP y, SEXP sd, SEXP x, SEXP lw, SEXP order,
                  SEXP group, SEXP metric, SEXP threads)
{
    if (!Rf_isMatrix(mu))
        Rf_error("Expected a matrix of multinomial logistic-normal predictors");
    const int n = Rf_nrows(mu), J = Rf_ncols(mu), K = J - 1;
    if (n < 1 || J < 2 || J > INT_MAX / (4 * MAX_NODES) ||
        !same_shape(mu, n, J) || !same_shape(y, n, J) || !same_shape(sd, n, J))
        Rf_error("Invalid matrix inputs to multinomial logistic-normal quadrature");
    if (group != R_NilValue && (TYPEOF(group) != INTSXP || XLENGTH(group) != J))
        Rf_error("Invalid dispersion mapping");
    const int *groups = group == R_NilValue ? NULL : INTEGER(group);
    int G = 0;
    if (groups) {
        for (int j = 0; j < J; j++) {
            if (groups[j] < 1 || groups[j] > J)
                Rf_error("Invalid dispersion group");
            if (groups[j] > G) G = groups[j];
        }
    }
    Rule r = make_rule(x, lw, order, G > 0, y);
    const int p = K + G, nodes = r.nodes;
    double cols[] = {1, p, (double) p * (p + 1) / 2, triples(p)};
    const double *A = NULL;
    if (metric != R_NilValue) {
        if (cols[2] > INT_MAX || !same_shape(metric, n, (int) cols[2]))
            Rf_error("Invalid multinomial logistic-normal trace metric");
        A = REAL(metric);
        cols[3] = p;
    }
    double *out[4];
    SEXP ans = PROTECT(Rf_allocVector(VECSXP, r.order + 1));
    for (int d = 0; d <= r.order; d++) {
        if (cols[d] > INT_MAX) Rf_error("Too many packed derivative columns");
        SEXP v = PROTECT(d == 0 ? Rf_allocVector(REALSXP, n) :
                         Rf_allocMatrix(REALSXP, n, (int) cols[d]));
        SET_VECTOR_ELT(ans, d, v);
        out[d] = REAL(v);
        UNPROTECT(1);
    }

    const double *location = REAL(mu), *count = REAL(y), *scale = REAL(sd);
    /* Keep the Newton stopping groups independent of the worker count.
     * Batch several small groups to amortise scheduling. */
    int size = 200000 / J / nodes / nodes;
    if (size < 1) size = 1;
    if (size > n) size = n;
    int batch = size >= 64 ? size : (64 / size) * size;
    if (batch > n) batch = n;

    /* For very large counts inner() uses R's dpois for accuracy. That
     * path must stay on the main thread. Avoid scheduling tiny calls. */
    int requested = mln_threads(threads);
    if (r.large || (double) n * J * nodes * nodes < 4096) requested = 1;
    int workers = mln_workers(requested, batch);
    int mixed = G ? K : 0;
    size_t ng = r.order >= 1 ? p * nodes : 0;
    size_t nh = r.order >= 2 ? (p + mixed) * nodes : 0;
    size_t nt = r.order >= 3 ? (p + 2 * mixed) * nodes : 0;
    size_t stride = (size_t) 3 * J + ng + nh + nt + (A ? ng : 0);
    Grid *modes = (Grid *) R_alloc(batch, sizeof(Grid));
    double *lf = (double *) R_alloc((size_t) batch * J, sizeof(double));
    double *scratch = (double *) R_alloc(stride * workers, sizeof(double));
    RowJob job = {&r, n, J, p, groups, location, count, scale, A, out, modes,
                  lf, scratch, ng, nh, nt, stride, 0, 0, 0};
    for (int start = 0; start < n; ) {
        R_CheckUserInterrupt();
        int rows = batch < n - start ? batch : n - start;
        for (int i = 0; i < rows; i += size) {
            int len = size < rows - i ? size : rows - i;
            int first = start + i;
            outer_modes(n, J, len, location + first, count + first, scale + first, modes + i);
        }
        /* Evaluate R math functions before launching any workers. */
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < J; j++)
                lf[(size_t) i * J + j] = lgammafn(count[start + i + (R_xlen_t) j * n] + 1);
        job.start = start;
        job.rows = rows;
        job.workers = workers < rows ? workers : rows;
        mln_run(job.workers, integrate_rows, &job);
        start += rows;
    }
    UNPROTECT(1);
    return ans;
}

SEXP mln_block(SEXP mu, SEXP y, SEXP sd, SEXP x, SEXP lw, SEXP order,
               SEXP group, SEXP threads)
{
    return block(mu, y, sd, x, lw, order, group, R_NilValue, threads);
}

SEXP mln_block_trace(SEXP mu, SEXP y, SEXP sd, SEXP x, SEXP lw, SEXP group,
                     SEXP metric, SEXP threads)
{
    if (metric == R_NilValue)
        Rf_error("Invalid multinomial logistic-normal trace metric");
    SEXP order = PROTECT(Rf_ScalarInteger(3));
    SEXP ans = block(mu, y, sd, x, lw, order, group, metric, threads);
    UNPROTECT(1);
    return ans;
}
