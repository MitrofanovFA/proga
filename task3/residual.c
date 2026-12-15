#include <stddef.h>
#include <math.h>
#include <float.h>

#include "funcs.h"
#include "synchronize.h"

void compute_residuals_parallel(int n, const double *a, const double *b,
                                const double *x, ThreadReduction *reduction,
                                double *r1, double *r2,
                                int thread_num, int total_threads)
{
    int first_row = (int)(((size_t)n * (size_t)thread_num) / (size_t)total_threads);
    int last_row = (int)(((size_t)n * (size_t)(thread_num + 1)) / (size_t)total_threads);
    int i, j, t;
    double local_norm_ax_b = 0.0;
    double local_norm_b = 0.0;
    double local_norm_a = 0.0;
    double local_norm_diff = 0.0;
    double local_norm_xhat = 0.0;

    for (i = first_row; i < last_row; i++)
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

        if (row_sum > local_norm_a)
        {
            local_norm_a = row_sum;
        }

        local_norm_ax_b += fabs(ax_i - b[i]);
        local_norm_b += fabs(b[i]);

        local_norm_diff += fabs(x[i] - xhat_i);
        local_norm_xhat += xhat_i;
    }

    reduction[thread_num].norm_ax_b = local_norm_ax_b;
    reduction[thread_num].norm_b = local_norm_b;
    reduction[thread_num].norm_a = local_norm_a;
    reduction[thread_num].norm_diff = local_norm_diff;
    reduction[thread_num].norm_xhat = local_norm_xhat;

    synchronize(total_threads);

    if (thread_num == 0)
    {
        double total_norm_ax_b = 0.0;
        double total_norm_b = 0.0;
        double total_norm_a = 0.0;
        double total_norm_diff = 0.0;
        double total_norm_xhat = 0.0;
        double eps_b;

        for (t = 0; t < total_threads; t++)
        {
            total_norm_ax_b += reduction[t].norm_ax_b;
            total_norm_b += reduction[t].norm_b;
            if (reduction[t].norm_a > total_norm_a)
            {
                total_norm_a = reduction[t].norm_a;
            }
            total_norm_diff += reduction[t].norm_diff;
            total_norm_xhat += reduction[t].norm_xhat;
        }

        eps_b = DBL_EPSILON * total_norm_a;
        if (eps_b < DBL_MIN)
        {
            eps_b = DBL_MIN;
        }

        *r1 = (fabs(total_norm_b) > eps_b) ? (total_norm_ax_b / total_norm_b) : total_norm_ax_b;
        *r2 = (fabs(total_norm_xhat) > DBL_EPSILON) ? (total_norm_diff / total_norm_xhat) : total_norm_diff;
    }

    synchronize(total_threads);
}
