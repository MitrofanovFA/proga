#include <stddef.h>
#include <math.h>
#include <float.h>

#include "funcs.h"
#include "synchronize.h"

int solve_parallel(int n, double *a, double *b, double *x,
                   double *cos_arr, double *sin_arr,
                   ThreadReduction *reduction, int *shared_err,
                   int thread_num, int total_threads)
{
    int i, j, k, t;
    int first_row, last_row;
    double local_norm = 0.0;
    int local_ok = 1;
    double norm_a = 0.0;
    double eps;

    if (n <= 0 || !a || !b || !x || !cos_arr || !sin_arr ||
        !reduction || !shared_err || total_threads <= 0 ||
        thread_num < 0 || thread_num >= total_threads)
    {
        return -1;
    }

    /* 1. Параллельное вычисление максимальной строчной нормы ||A||_inf */
    first_row = (int)(((size_t)n * (size_t)thread_num) / (size_t)total_threads);
    last_row = (int)(((size_t)n * (size_t)(thread_num + 1)) / (size_t)total_threads);

    for (i = first_row; i < last_row; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        double row_sum = 0.0;

        for (j = 0; j < n; j++)
        {
            row_sum += fabs(row[j]);
        }

        if (!isfinite(row_sum))
        {
            local_ok = 0;
            break;
        }

        if (row_sum > local_norm)
        {
            local_norm = row_sum;
        }
    }

    reduction[thread_num].norm_a = local_norm;
    reduction[thread_num].ok = local_ok;
    synchronize(total_threads);

    for (t = 0; t < total_threads; t++)
    {
        if (!reduction[t].ok)
        {
            return -1;
        }
        if (reduction[t].norm_a > norm_a)
        {
            norm_a = reduction[t].norm_a;
        }
    }

    if (!(fabs(norm_a) > DBL_MIN))
    {
        return -1;
    }

    eps = 10.0 * DBL_EPSILON * norm_a;
    if (eps < DBL_MIN)
    {
        eps = DBL_MIN;
    }

    /* 2. Прямой ход метода вращений: приведение A к верхнетреугольному виду R */
    for (k = 0; k < n - 1; k++)
    {
        double *row_k = a + (size_t)k * (size_t)n;

        /* Поток 0 вычисляет коэффициенты вращений столбца k и обновляет столбец k и вектор b */
        if (thread_num == 0)
        {
            *shared_err = 0;

            for (j = k + 1; j < n; j++)
            {
                double *row_j = a + (size_t)j * (size_t)n;
                double x_val = row_k[k];
                double y_val = row_j[k];
                double ax = fabs(x_val);
                double ay = fabs(y_val);
                double m = (ax > ay) ? ax : ay;
                double tx, ty, tr, c, s, rho;
                double bk, bj;

                /* Пропуск вращения через сравнение с машинным эпсилон по модулю */
                if (!(fabs(m) > DBL_MIN) || ay <= DBL_EPSILON * ax)
                {
                    row_j[k] = 0.0;
                    cos_arr[j] = 1.0;
                    sin_arr[j] = 0.0;
                    continue;
                }

                /* Масштабированное вычисление cos, sin и rho (защита от overflow/underflow) */
                tx = x_val / m;
                ty = y_val / m;
                tr = sqrt(tx * tx + ty * ty);

                c = tx / tr;
                s = -ty / tr;
                rho = m * tr;

                row_k[k] = rho;
                row_j[k] = 0.0;
                cos_arr[j] = c;
                sin_arr[j] = s;

                bk = b[k];
                bj = b[j];
                b[k] = c * bk - s * bj;
                b[j] = s * bk + c * bj;
            }

            if (!(fabs(row_k[k]) > eps) || !isfinite(row_k[k]))
            {
                *shared_err = -1;
            }
        }

        synchronize(total_threads);

        if (*shared_err != 0)
        {
            return -1;
        }

        /* Все потоки параллельно обновляют свои непересекающиеся диапазоны столбцов l > k */
        {
            size_t rem = (size_t)(n - (k + 1));
            size_t chunks = (rem + 7U) / 8U;
            size_t c_start = (chunks * (size_t)thread_num) / (size_t)total_threads;
            size_t c_end = (chunks * (size_t)(thread_num + 1)) / (size_t)total_threads;
            int l_start = (k + 1) + (int)(c_start * 8U);
            int l_end = (k + 1) + (int)(c_end * 8U);

            if (l_start > n)
            {
                l_start = n;
            }
            if (l_end > n)
            {
                l_end = n;
            }

            if (l_start < l_end)
            {
                for (j = k + 1; j < n; j++)
                {
                    double c = cos_arr[j];
                    double s = sin_arr[j];
                    double *row_j;
                    int l;

                    /* Пропуск тождественного вращения без точного сравнения с 0.0 */
                    if (fabs(s) <= 0.5 * DBL_EPSILON)
                    {
                        continue;
                    }

                    row_j = a + (size_t)j * (size_t)n;
                    for (l = l_start; l < l_end; l++)
                    {
                        double ak = row_k[l];
                        double aj = row_j[l];
                        row_k[l] = c * ak - s * aj;
                        row_j[l] = s * ak + c * aj;
                    }
                }
            }
        }

        synchronize(total_threads);
    }

    /* 3. Проверка последнего диагонального элемента и обратный ход (Rx = y) */
    if (thread_num == 0)
    {
        double last_diag = a[(size_t)(n - 1) * (size_t)n + (size_t)(n - 1)];
        *shared_err = 0;

        if (!(fabs(last_diag) > eps) || !isfinite(last_diag))
        {
            *shared_err = -1;
        }
        else
        {
            for (i = n - 1; i >= 0; i--)
            {
                const double *row_i = a + (size_t)i * (size_t)n;
                double sum = b[i];

                if (!(fabs(row_i[i]) > eps) || !isfinite(row_i[i]))
                {
                    *shared_err = -1;
                    break;
                }

                for (j = i + 1; j < n; j++)
                {
                    sum -= row_i[j] * x[j];
                }

                x[i] = sum / row_i[i];
                if (!isfinite(x[i]))
                {
                    *shared_err = -1;
                    break;
                }
            }
        }
    }

    synchronize(total_threads);
    return *shared_err;
}
