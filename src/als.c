/* Weighted ridge alternation for a matrix with per-entry weights. */
#define R_NO_REMAP
/* R 4.5's Boolean.h references a diagnostic Apple clang 21 has removed.
   Limit the compatibility guard to the external R header. */
#if defined(__APPLE__) && defined(__clang__)
#  if !__has_warning("-Wfixed-enum-extension")
#    pragma clang diagnostic push
#    pragma clang diagnostic ignored "-Wunknown-warning-option"
#    define LITWPCA_RESTORE_DIAGNOSTICS
#  endif
#endif
#include <R.h>
#ifdef LITWPCA_RESTORE_DIAGNOSTICS
#  pragma clang diagnostic pop
#  undef LITWPCA_RESTORE_DIAGNOSTICS
#endif
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <math.h>
#include <string.h>

/* A single workspace serves all row and column regressions. */
typedef struct {
    double *gram, *rhs, *x;
} Equation;

static void reset(Equation e, int d) {
    memset(e.gram, 0, (size_t)d * d * sizeof(double));
    memset(e.rhs, 0, (size_t)d * sizeof(double));
}

static void add(Equation e, int d, double y, double w) {
    for (int a = 0; a < d; ++a) {
        double t = w * e.x[a];
        e.rhs[a] += t * y;
        for (int b = 0; b <= a; ++b)
            e.gram[(size_t)a*d + b] += t * e.x[b];
    }
}

/* Cholesky, then forward/back substitution. The last column in a
   study regression is the intercept, which carries no ridge penalty. */
static void solve(Equation e, int d, int rank, double ridge) {
    double *g = e.gram, *v = e.rhs;
    for (int i = 0; i < d; ++i) {
        size_t ii = (size_t)i*d;
        if (i < rank) g[ii+i] += ridge;
        for (int j = 0; j <= i; ++j) {
            size_t jj = (size_t)j*d;
            double s = g[ii+j];
            for (int k = 0; k < j; ++k) s -= g[ii+k] * g[jj+k];
            if (i == j && !(s > 0.0))
                Rf_error("Singular normal equations. Check input scales or increase penalty.");
            g[ii+j] = i == j ? sqrt(s) : s / g[jj+j];
        }
        for (int h = 0; h < i; ++h) v[i] -= g[ii+h] * v[h];
        v[i] /= g[ii+i];
    }
    for (int i = d-1; i >= 0; --i) {
        for (int h = i+1; h < d; ++h) v[i] -= g[(size_t)h*d+i] * v[h];
        v[i] /= g[(size_t)i*d+i];
    }
}

/* Positive cells indexed in both row and column order. */
typedef struct { int *offset, *index; } Pattern;

static Pattern pattern(int n, int p, const double *w, int transpose) {
    int outer = transpose ? n : p, inner = transpose ? p : n;
    int *offset = (int *)R_alloc((size_t)outer+1, sizeof(int));
    int count = 0;
    for (int i = 0; i < n*p; ++i) count += w[i] > 0.0;
    int *index = (int *)R_alloc(count, sizeof(int));
    int next = 0;
    for (int i = 0; i < outer; ++i) {
        offset[i] = next;
        for (int j = 0; j < inner; ++j)
            if (w[transpose ? i+j*n : j+i*n] > 0.0) index[next++] = j;
    }
    offset[outer] = next;
    Pattern ans = {offset, index};
    return ans;
}

static SEXP fit_als(SEXP X, SEXP W, SEXP starts, SEXP centres, SEXP K,
                    SEXP gamma, SEXP maxit, SEXP tol) {
    int n = Rf_nrows(X), p = Rf_ncols(X), k = Rf_asInteger(K);
    int limit = Rf_asInteger(maxit);
    double ridge = Rf_asReal(gamma), eps = Rf_asReal(tol);
    if (!Rf_isMatrix(X) || !Rf_isMatrix(W) || !Rf_isMatrix(starts) ||
        TYPEOF(X) != REALSXP || TYPEOF(W) != REALSXP ||
        TYPEOF(starts) != REALSXP || TYPEOF(centres) != REALSXP ||
        XLENGTH(X) > INT_MAX || XLENGTH(starts) > INT_MAX ||
        Rf_nrows(W) != n || Rf_ncols(W) != p || Rf_nrows(starts) != p ||
        XLENGTH(centres) != p || k < 1 || k > n || k > p ||
        Rf_ncols(starts) < k || Rf_ncols(starts) % k ||
        !(ridge > 0) || !(eps > 0) || limit < 1 || limit == INT_MAX)
        Rf_error("Invalid weighted PCA kernel inputs.");

    const double *y = REAL(X), *w = REAL(W), *init = REAL(starts);
    int ns = Rf_ncols(starts) / k;
    Pattern rows = pattern(n, p, w, 1), cols = pattern(n, p, w, 0);
    Equation e;
    e.gram = (double *)R_alloc((size_t)(k+1)*(k+1), sizeof(double));
    e.rhs = (double *)R_alloc(k+1, sizeof(double));
    e.x = (double *)R_alloc(k+1, sizeof(double));
    double *U = (double *)R_alloc(n*k, sizeof(double));
    double *V = (double *)R_alloc(p*k, sizeof(double));
    double *mu = (double *)R_alloc(p, sizeof(double));

    const char *names[] = {"U", "V", "mu", "loss", "iterations",
                           "converged", "winner", ""};
    SEXP result = PROTECT(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(result, 0, Rf_allocMatrix(REALSXP, n, k));
    SET_VECTOR_ELT(result, 1, Rf_allocMatrix(REALSXP, p, k));
    SET_VECTOR_ELT(result, 2, Rf_allocVector(REALSXP, p));
    SET_VECTOR_ELT(result, 3, Rf_allocVector(REALSXP, ns));
    SET_VECTOR_ELT(result, 4, Rf_allocVector(INTSXP, ns));
    SET_VECTOR_ELT(result, 5, Rf_allocVector(LGLSXP, ns));

    double best = R_PosInf;
    int winner = 0;
    for (int start = 0; start < ns; ++start) {
        R_CheckUserInterrupt();
        memcpy(V, init + start*p*k, (size_t)p*k*sizeof(double));
        memcpy(mu, REAL(centres), (size_t)p*sizeof(double));
        double prev = R_PosInf, loss = R_PosInf;
        int converged = 0;
        for (int it = 1; it <= limit; ++it) {
            if (it % 10 == 0) R_CheckUserInterrupt();
            double penalty = 0, rss = 0;
            for (int i = 0; i < n; ++i) {
                reset(e, k);
                for (int u = rows.offset[i]; u < rows.offset[i+1]; ++u) {
                    int j = rows.index[u], pos = i+j*n;
                    for (int h = 0; h < k; ++h) e.x[h] = V[j+h*p];
                    add(e, k, y[pos] - mu[j], w[pos]);
                }
                solve(e, k, k, ridge);
                for (int h = 0; h < k; ++h) {
                    U[i+h*n] = e.rhs[h];
                    penalty += e.rhs[h] * e.rhs[h];
                }
            }
            for (int j = 0; j < p; ++j) {
                if (cols.offset[j] == cols.offset[j+1]) {
                    mu[j] = 0;
                    for (int h = 0; h < k; ++h) V[j+h*p] = 0;
                    continue;
                }
                reset(e, k+1);
                e.x[k] = 1;
                for (int u = cols.offset[j]; u < cols.offset[j+1]; ++u) {
                    int i = cols.index[u], pos = i+j*n;
                    for (int h = 0; h < k; ++h) e.x[h] = U[i+h*n];
                    add(e, k+1, y[pos], w[pos]);
                }
                solve(e, k+1, k, ridge);
                mu[j] = e.rhs[k];
                for (int h = 0; h < k; ++h) {
                    V[j+h*p] = e.rhs[h];
                    penalty += e.rhs[h] * e.rhs[h];
                }
                for (int u = cols.offset[j]; u < cols.offset[j+1]; ++u) {
                    int i = cols.index[u], pos = i+j*n;
                    double r = y[pos] - mu[j];
                    for (int h = 0; h < k; ++h) r -= U[i+h*n] * V[j+h*p];
                    rss += w[pos] * r * r;
                }
            }
            loss = rss + ridge * penalty;
            if (!R_FINITE(loss) || loss > prev * (1+1e-9))
                Rf_error("Weighted PCA loss increased or became non-finite.");
            INTEGER(VECTOR_ELT(result, 4))[start] = it;
            if (fabs(prev - loss) <= eps * fmax(1e-20, loss)) {
                converged = 1;
                break;
            }
            prev = loss;
        }
        REAL(VECTOR_ELT(result, 3))[start] = loss;
        LOGICAL(VECTOR_ELT(result, 5))[start] = converged;
        if (converged && loss < best) {
            best = loss;
            winner = start + 1;
            memcpy(REAL(VECTOR_ELT(result, 0)), U, (size_t)n*k*sizeof(double));
            memcpy(REAL(VECTOR_ELT(result, 1)), V, (size_t)p*k*sizeof(double));
            memcpy(REAL(VECTOR_ELT(result, 2)), mu, (size_t)p*sizeof(double));
        }
    }
    SET_VECTOR_ELT(result, 6, Rf_ScalarInteger(winner));
    UNPROTECT(1);
    return result;
}

static const R_CallMethodDef calls[] = {
    {"fit_als", (DL_FUNC) &fit_als, 8},
    {NULL, NULL, 0}
};

void attribute_visible R_init_litWPCA(DllInfo *dll) {
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
