#include "io.h"

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double f(int k, int n, int i, int j) {
    switch (k) {
        case 1:
            return (double)(n - (i > j ? i : j) + 1);
        case 2:
            if (i == j) {
                return 2.0;
            }
            if (abs(i - j) == 1) {
                return -1.0;
            }
            return 0.0;
        case 3:
            if (i == j && i < n) {
                return 1.0;
            }
            if (j == n) {
                return (double)i;
            }
            if (i == n) {
                return (double)j;
            }
            return 0.0;
        case 4:
            return 1.0 / (double)(i + j - 1);
        default:
            return 0.0;
    }
}

int read_matrix_from_file(const char *filename, int n, double *a) {
    FILE *fp;
    int i, j;

    if (!filename || !a || n < 1) {
        return -1;
    }

    fp = fopen(filename, "r");
    if (!fp) {
        fprintf(stderr, "Error: cannot open file '%s'\n", filename);
        return -1;
    }

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            double val;
            int next_ch;
            if (fscanf(fp, "%lf", &val) != 1) {
                fprintf(stderr, "Error: invalid format or insufficient data in file '%s'\n", filename);
                fclose(fp);
                return -2;
            }
            next_ch = fgetc(fp);
            if (next_ch != EOF && !isspace((unsigned char)next_ch)) {
                fprintf(stderr, "Error: invalid numeric token in file '%s'\n", filename);
                fclose(fp);
                return -2;
            }
            if (!isfinite(val)) {
                fprintf(stderr, "Error: non-finite value in file '%s'\n", filename);
                fclose(fp);
                return -2;
            }
            a[(size_t)i * (size_t)n + (size_t)j] = val;
        }
    }

    fclose(fp);
    return 0;
}

int init_matrix(int k, int n, const char *filename, double *a) {
    int i, j;

    if (!a || n < 1) {
        return -1;
    }

    if (k == 0) {
        return read_matrix_from_file(filename, n, a);
    }

    if (k < 1 || k > 4) {
        fprintf(stderr, "Error: invalid formula number k = %d (expected 0..4)\n", k);
        return -1;
    }

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            a[(size_t)i * (size_t)n + (size_t)j] = f(k, n, i + 1, j + 1);
        }
    }

    return 0;
}

int check_symmetry(int n, const double *a, double norm_a) {
    int i, j;
    double scale = (fabs(norm_a) > DBL_MIN) ? fabs(norm_a) : 1.0;
    double tol = 1e3 * DBL_EPSILON * scale;

    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            double aij = a[(size_t)i * (size_t)n + (size_t)j];
            double aji = a[(size_t)j * (size_t)n + (size_t)i];
            if (fabs(aij - aji) > tol) {
                return -1;
            }
        }
    }
    return 0;
}

void print_matrix(int l, int n, const double *a, int m) {
    int rows = (l < m) ? l : m;
    int cols = (n < m) ? n : m;
    int i, j;

    for (i = 0; i < rows; i++) {
        for (j = 0; j < cols; j++) {
            printf(" %10.3e", a[(size_t)i * (size_t)n + (size_t)j]);
        }
        printf("\n");
    }
}
