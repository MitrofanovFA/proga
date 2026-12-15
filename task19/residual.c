#include "residual.h"

#include <float.h>
#include <math.h>
#include <stddef.h>

void compute_invariants(int n, const double *a,
                        double *trace_a, double *frob_a, double *norm_a) {
    int i, j;
    double tr = 0.0;
    double fr = 0.0;
    double nm = 0.0;

    for (i = 0; i < n; i++) {
        double row_sum = 0.0;
        tr += a[(size_t)i * (size_t)n + (size_t)i];
        for (j = 0; j < n; j++) {
            double aij = a[(size_t)i * (size_t)n + (size_t)j];
            double aji = a[(size_t)j * (size_t)n + (size_t)i];
            fr += aij * aji;
            row_sum += fabs(aij);
        }
        if (row_sum > nm) {
            nm = row_sum;
        }
    }

    *trace_a = tr;
    *frob_a = (fr > DBL_MIN) ? sqrt(fr) : 0.0;
    *norm_a = nm;
}

void compute_residuals(int n, const double *x,
                       double trace_a, double frob_a, double norm_a,
                       double *res1, double *res2) {
    int i;
    double sum_x = 0.0;
    double sum_x2 = 0.0;

    for (i = 0; i < n; i++) {
        sum_x += x[i];
        sum_x2 += x[i] * x[i];
    }

    if (fabs(norm_a) > DBL_MIN) {
        *res1 = fabs(trace_a - sum_x) / norm_a;
        *res2 = fabs(frob_a - sqrt(sum_x2)) / norm_a;
    } else {
        *res1 = fabs(trace_a - sum_x);
        *res2 = fabs(frob_a - sqrt(sum_x2));
    }
}
