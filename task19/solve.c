#include "solve.h"

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <time.h>

static double compute_matrix_norm(int n, const double *a) {
    int i, j;
    double nm = 0.0;

    for (i = 0; i < n; i++) {
        double row_sum = 0.0;
        const double *row = a + (size_t)i * (size_t)n;
        for (j = 0; j < n; j++) {
            row_sum += fabs(row[j]);
        }
        if (row_sum > nm) {
            nm = row_sum;
        }
    }
    return nm;
}

/*
 * Stage 1: Orthogonal similarity reduction of symmetric matrix A
 * to symmetric tridiagonal form R = Q * A * Q^T via Givens rotations
 * (Lemma 1 of Section 14.2: exploiting symmetry for 4/3 * n^3 muls).
 */
void reduce_to_tridiagonal(int n, double *a, double norm_a, double *d, double *e) {
    int k, i, j, l;
    double zero_tol = DBL_EPSILON * norm_a;

    if (fabs(norm_a) <= DBL_MIN) {
        for (i = 0; i < n; i++) {
            d[i] = 0.0;
        }
        for (i = 0; i < n - 1; i++) {
            e[i] = 0.0;
        }
        return;
    }

    for (k = 0; k < n - 2; k++) {
        i = k + 1;
        double *row_i = a + (size_t)i * (size_t)n;

        for (j = k + 2; j < n; j++) {
            double *row_j = a + (size_t)j * (size_t)n;
            double x = row_i[k];
            double y = row_j[k];
            double ax = fabs(x);
            double ay = fabs(y);
            double maxv = (ax > ay) ? ax : ay;
            double sx, sy, sr, c, s, r;
            double bt_ii, bt_ij, bt_ji, bt_jj;
            double b_ii, b_ij, b_jj;

            if (ay <= zero_tol || maxv <= zero_tol) {
                row_j[k] = 0.0;
                a[(size_t)k * (size_t)n + (size_t)j] = 0.0;
                continue;
            }

            sx = x / maxv;
            sy = y / maxv;
            sr = sqrt(sx * sx + sy * sy);
            c = sx / sr;
            s = sy / sr;
            r = maxv * sr;

            /* Exact result in k-th column and k-th row */
            row_i[k] = r;
            a[(size_t)k * (size_t)n + (size_t)i] = r;
            row_j[k] = 0.0;
            a[(size_t)k * (size_t)n + (size_t)j] = 0.0;

            /* Left multiplication T_{ij} * A on active submatrix l = k+1 .. n-1 */
            for (l = k + 1; l < n; l++) {
                double ai = row_i[l];
                double aj = row_j[l];
                row_i[l] = c * ai + s * aj;
                row_j[l] = -s * ai + c * aj;
            }

            /* Right multiplication by T_{ij}^T on the 2x2 intersection {i, j} */
            bt_ii = row_i[i];
            bt_ij = row_i[j];
            bt_ji = row_j[i];
            bt_jj = row_j[j];

            b_ii = c * bt_ii + s * bt_ij;
            b_ij = -s * bt_ii + c * bt_ij;
            b_jj = -s * bt_ji + c * bt_jj;

            row_i[i] = b_ii;
            row_i[j] = b_ij;
            row_j[i] = b_ij;
            row_j[j] = b_jj;

            /* Restore symmetry in columns i and j (Lemma 1) */
            for (l = k + 1; l < n; l++) {
                a[(size_t)l * (size_t)n + (size_t)i] = row_i[l];
                a[(size_t)l * (size_t)n + (size_t)j] = row_j[l];
            }
        }
    }

    for (i = 0; i < n; i++) {
        d[i] = a[(size_t)i * (size_t)n + (size_t)i];
    }
    for (i = 0; i < n - 1; i++) {
        e[i] = a[(size_t)(i + 1) * (size_t)n + (size_t)i];
    }
}

/*
 * Attempt Cholesky factorization (A[p..m] - shift * I) = L * L^T
 * for symmetric tridiagonal submatrix [p..m].
 * Simultaneously computes ||L^{-1}||_F^2 = tr((A[p..m] - shift*I)^{-1}).
 * Returns 1 on success, 0 if not strictly positive definite.
 */
static int try_cholesky(int p, int m, const double *d, const double *e,
                        double shift, double norm_a, double *ld, double *le,
                        double *inv_trace) {
    int i;
    double v_min = DBL_EPSILON * DBL_EPSILON * norm_a;
    double v = d[p] - shift;
    double s_row, sum_s;

    if (v_min < DBL_MIN) {
        v_min = DBL_MIN;
    }

    if (!(v > v_min)) {
        return 0;
    }

    ld[p] = sqrt(v);
    s_row = 1.0 / v;
    sum_s = s_row;

    for (i = p; i < m; i++) {
        double lei = e[i] / ld[i];
        le[i] = lei;
        v = (d[i + 1] - shift) - lei * lei;
        if (!(v > v_min)) {
            return 0;
        }
        ld[i + 1] = sqrt(v);
        s_row = (1.0 + lei * lei * s_row) / v;
        sum_s += s_row;
    }

    *inv_trace = sum_s;
    return 1;
}

/* Compute A_{k+1} = L^T * L + shift * I on active block [p..m] */
static void apply_cholesky_step(int p, int m, double *d, double *e,
                                double shift, const double *ld, const double *le) {
    int i;
    for (i = p; i < m; i++) {
        d[i] = ld[i] * ld[i] + le[i] * le[i] + shift;
        e[i] = le[i] * ld[i + 1];
    }
    d[m] = ld[m] * ld[m] + shift;
}

/* Gershgorin lower bound on lambda_min(A[p..m]) */
static double gershgorin_min(int p, int m, const double *d, const double *e) {
    int i;
    double gmin = d[p] - fabs(e[p]);
    double glast;

    for (i = p + 1; i < m; i++) {
        double g = d[i] - fabs(e[i - 1]) - fabs(e[i]);
        if (g < gmin) {
            gmin = g;
        }
    }
    glast = d[m] - fabs(e[m - 1]);
    if (glast < gmin) {
        gmin = glast;
    }
    return gmin;
}

/* Smaller eigenvalue of symmetric 2x2 matrix [[a, c], [c, b]] */
static double eig2x2_min(double a, double b, double c) {
    double tr = a + b;
    double diff = a - b;
    double disc = sqrt(diff * diff + 4.0 * c * c);
    return 0.5 * (tr - disc);
}

/*
 * Stage 2: Shifted Cholesky algorithm with deflation and splitting
 * for symmetric tridiagonal matrix (d, e).
 */
int cholesky_eigenvalues(int n, double *d, double *e, double *x,
                         double eps, double norm_a,
                         double *ld, double *le, int *its_out) {
    int m = n - 1;
    int total_its = 0;
    int prev_p = -1;
    double s_low = 0.0;
    int has_s_low = 0;
    int block_its = 0;
    const int max_its_per_eig = 1000;
    double eps_scale, tol;

    if (fabs(norm_a) <= DBL_MIN) {
        int i;
        for (i = 0; i < n; i++) {
            x[i] = 0.0;
        }
        *its_out = 0;
        return 0;
    }

    eps_scale = DBL_EPSILON * norm_a;
    tol = eps * norm_a;
    if (tol < 2.0 * eps_scale) {
        tol = 2.0 * eps_scale;
    }

    while (m >= 0) {
        int p, bsize, i, ok, retries;
        double gmin, mu2, s_up, cand, inv_trace, backoff;

        if (m == 0) {
            x[0] = d[0];
            break;
        }

        /* Deflation at the bottom of the active submatrix */
        if (fabs(e[m - 1]) <= tol) {
            x[m] = d[m];
            m--;
            block_its = 0;
            continue;
        }

        /* Splitting: locate bottom-most unreduced block [p..m] */
        p = m - 1;
        while (p > 0 && fabs(e[p - 1]) > tol) {
            p--;
        }

        bsize = m - p + 1;
        if (bsize == 2) {
            double tr = d[p] + d[m];
            double diff = d[p] - d[m];
            double disc = sqrt(diff * diff + 4.0 * e[p] * e[p]);
            x[p] = 0.5 * (tr + disc);
            x[m] = 0.5 * (tr - disc);
            m = p - 1;
            block_its = 0;
            has_s_low = 0;
            continue;
        }

        if (p != prev_p) {
            has_s_low = 0;
            prev_p = p;
        }

        if (block_its > max_its_per_eig) {
            *its_out = total_its;
            return -1;
        }

        gmin = gershgorin_min(p, m, d, e);
        mu2 = eig2x2_min(d[m - 1], d[m], e[m - 1]);
        s_up = mu2;
        for (i = p; i <= m; i++) {
            if (d[i] < s_up) {
                s_up = d[i];
            }
        }

        if (!has_s_low || (gmin - s_low > eps_scale)) {
            s_low = gmin;
            has_s_low = 1;
        }
        if (s_low - s_up > eps_scale) {
            s_low = gmin;
        }

        /* Select candidate shift strictly below lambda_min */
        cand = s_low;
        if (s_up - s_low > eps_scale) {
            double gap = s_up - s_low;
            double e_tail = fabs(e[m - 1]);
            if (e_tail < 0.25 * gap) {
                double try_s = s_up - 0.5 * e_tail;
                if ((try_s - s_low > eps_scale) && (s_up - try_s > eps_scale)) {
                    cand = try_s;
                }
            }
        }

        inv_trace = 0.0;
        ok = try_cholesky(p, m, d, e, cand, norm_a, ld, le, &inv_trace);
        if (!ok && (cand - s_low > eps_scale)) {
            cand = s_low;
            ok = try_cholesky(p, m, d, e, cand, norm_a, ld, le, &inv_trace);
        }

        backoff = 16.0 * eps_scale;
        if (backoff < DBL_MIN) {
            backoff = DBL_MIN;
        }
        retries = 0;
        while (!ok && retries < 60) {
            cand = gmin - backoff;
            backoff *= 4.0;
            ok = try_cholesky(p, m, d, e, cand, norm_a, ld, le, &inv_trace);
            retries++;
        }
        if (!ok) {
            *its_out = total_its;
            return -2;
        }

        apply_cholesky_step(p, m, d, e, cand, ld, le);
        total_its++;
        block_its++;

        /* Tighten lower bound: shift + 1 / tr((A - shift*I)^{-1}) < lambda_min */
        if (isfinite(inv_trace) && inv_trace > DBL_MIN) {
            double next_lb = cand + 1.0 / inv_trace;
            if (next_lb - s_low > eps_scale) {
                s_low = next_lb;
            }
        }
    }

    *its_out = total_its;
    return 0;
}

int solve(int n, double *a, double *x, double eps,
          double *d, double *e, double *ld, double *le,
          int *its_out, double *t1_out, double *t2_out) {
    clock_t c0, c1, c2;
    double norm_a;
    int rc;

    if (n < 1 || !a || !x || !d || !e || !ld || !le || !its_out || !t1_out || !t2_out) {
        return -1;
    }

    norm_a = compute_matrix_norm(n, a);

    c0 = clock();
    reduce_to_tridiagonal(n, a, norm_a, d, e);
    c1 = clock();

    rc = cholesky_eigenvalues(n, d, e, x, eps, norm_a, ld, le, its_out);
    c2 = clock();

    *t1_out = (double)(c1 - c0) / (double)CLOCKS_PER_SEC;
    *t2_out = (double)(c2 - c1) / (double)CLOCKS_PER_SEC;

    return rc;
}
