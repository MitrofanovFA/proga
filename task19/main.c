#include <errno.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "io.h"
#include "residual.h"
#include "solve.h"

static int parse_int(const char *str, int *out) {
    char *endptr = NULL;
    long val;

    if (!str || *str == '\0') {
        return -1;
    }
    errno = 0;
    val = strtol(str, &endptr, 10);
    if (errno != 0 || *endptr != '\0' || val < INT_MIN || val > INT_MAX) {
        return -1;
    }
    *out = (int)val;
    return 0;
}

static int parse_double(const char *str, double *out) {
    char *endptr = NULL;
    double val;

    if (!str || *str == '\0') {
        return -1;
    }
    errno = 0;
    val = strtod(str, &endptr);
    if (errno != 0 || *endptr != '\0' || !isfinite(val)) {
        return -1;
    }
    *out = val;
    return 0;
}

int main(int argc, char *argv[]) {
    int n = 0;
    int m = 0;
    int k = 0;
    double eps = 0.0;
    const char *filename = NULL;

    double *a = NULL;
    double *x = NULL;
    double *d = NULL;
    double *e = NULL;
    double *ld = NULL;
    double *le = NULL;

    double trace_a = 0.0;
    double frob_a = 0.0;
    double norm_a = 0.0;
    double res1 = 0.0;
    double res2 = 0.0;
    double t1 = 0.0;
    double t2 = 0.0;
    int its = 0;
    int rc = 0;

    if (argc < 5 || argc > 6) {
        fprintf(stderr, "Usage: %s n m eps k [filename]\n", argv[0]);
        return -1;
    }

    if (parse_int(argv[1], &n) != 0 || n < 1) {
        fprintf(stderr, "Error: invalid matrix dimension n\n");
        return -1;
    }
    if (parse_int(argv[2], &m) != 0 || m < 0) {
        fprintf(stderr, "Error: invalid print parameter m\n");
        return -1;
    }
    if (parse_double(argv[3], &eps) != 0 || !(eps > DBL_MIN)) {
        fprintf(stderr, "Error: invalid precision eps\n");
        return -1;
    }
    if (parse_int(argv[4], &k) != 0 || k < 0 || k > 4) {
        fprintf(stderr, "Error: invalid formula number k (expected 0..4)\n");
        return -1;
    }

    if (k == 0) {
        if (argc != 6) {
            fprintf(stderr, "Error: filename is required when k = 0\n");
            return -1;
        }
        filename = argv[5];
    } else {
        if (argc != 5) {
            fprintf(stderr, "Error: unexpected extra argument when k != 0\n");
            return -1;
        }
    }

    a = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    x = (double *)malloc((size_t)n * sizeof(double));
    d = (double *)malloc((size_t)n * sizeof(double));
    e = (double *)malloc((size_t)n * sizeof(double));
    ld = (double *)malloc((size_t)n * sizeof(double));
    le = (double *)malloc((size_t)n * sizeof(double));

    if (!a || !x || !d || !e || !ld || !le) {
        fprintf(stderr, "Error: memory allocation failed\n");
        free(a);
        free(x);
        free(d);
        free(e);
        free(ld);
        free(le);
        return -2;
    }

    if (init_matrix(k, n, filename, a) != 0) {
        free(a);
        free(x);
        free(d);
        free(e);
        free(ld);
        free(le);
        return -3;
    }

    compute_invariants(n, a, &trace_a, &frob_a, &norm_a);

    if (k == 0 && check_symmetry(n, a, norm_a) != 0) {
        fprintf(stderr, "Error: input matrix is not symmetric\n");
        free(a);
        free(x);
        free(d);
        free(e);
        free(ld);
        free(le);
        return -4;
    }

    if (m > 0) {
        printf("Matrix A:\n");
        print_matrix(n, n, a, m);
    }

    rc = solve(n, a, x, eps, d, e, ld, le, &its, &t1, &t2);
    if (rc != 0) {
        fprintf(stderr, "Error: eigenvalue solver failed (code %d)\n", rc);
        free(a);
        free(x);
        free(d);
        free(e);
        free(ld);
        free(le);
        return -5;
    }

    compute_residuals(n, x, trace_a, frob_a, norm_a, &res1, &res2);

    if (m > 0) {
        printf("Eigenvalues:\n");
        print_matrix(1, n, x, m);
    }

    printf("%s : Residual1 = %e Residual2 = %e Iterations = %d "
           "Iterations1 = %d Elapsed1 = %.2f Elapsed2 = %.2f\n",
           argv[0], res1, res2, its, its / n, t1, t2);

    free(a);
    free(x);
    free(d);
    free(e);
    free(ld);
    free(le);
    return 0;
}
