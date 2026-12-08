#include <stddef.h>
#include <math.h>
#include <float.h>

#include "funcs.h"

void compute_residuals(int n, const double *a, const double *b,
                       const double *x, double *r1, double *r2)
{
    int i, j;
    double norm_ax_b = 0.0;
    double norm_b = 0.0;
    double norm_a = 0.0;
    double norm_diff = 0.0;
    double norm_xhat = 0.0;
    double eps_b;

    for (i = 0; i < n; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        double ax_i = 0.0;
        double row_sum = 0.0;
        double xhat_i = (i % 2 == 0) ? 1.0 : 0.0;

        for (j = 0; j < n; j++)
        {
            ax_i += row[j] * x[j];
            row_sum += fabs(row[j]);
        }

        if (row_sum > norm_a)
        {
            norm_a = row_sum;
        }

        norm_ax_b += fabs(ax_i - b[i]);
        norm_b += fabs(b[i]);

        norm_diff += fabs(x[i] - xhat_i);
        norm_xhat += xhat_i;
    }

    eps_b = DBL_EPSILON * norm_a;
    if (eps_b < DBL_MIN)
    {
        eps_b = DBL_MIN;
    }

    *r1 = (norm_b > eps_b) ? (norm_ax_b / norm_b) : norm_ax_b;
    *r2 = (norm_xhat > DBL_EPSILON) ? (norm_diff / norm_xhat) : norm_diff;
}
