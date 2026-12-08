#include <stddef.h>
#include <math.h>
#include <float.h>

#include "funcs.h"

int solve(int n, double *a, double *b, double *x)
{
    int i, j, k, l;
    double norm_a = 0.0;
    double eps;
    double last_diag;

    if (n <= 0 || !a || !b || !x)
    {
        return -1;
    }

    /* Максимальная строчная норма ||A||_inf для масштабно-инвариантного порога */
    for (i = 0; i < n; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        double row_sum = 0.0;

        for (j = 0; j < n; j++)
        {
            row_sum += fabs(row[j]);
        }
        if (!isfinite(row_sum))
        {
            return -1;
        }
        if (row_sum > norm_a)
        {
            norm_a = row_sum;
        }
    }

    if (!(norm_a > DBL_MIN))
    {
        return -1;
    }

    eps = 10.0 * DBL_EPSILON * norm_a;
    if (eps < DBL_MIN)
    {
        eps = DBL_MIN;
    }

    /* Прямой ход метода вращений: приведение A к верхнетреугольному виду R */
    for (k = 0; k < n - 1; k++)
    {
        double *row_k = a + (size_t)k * (size_t)n;

        for (j = k + 1; j < n; j++)
        {
            double *row_j = a + (size_t)j * (size_t)n;
            double x_val = row_k[k];
            double y_val = row_j[k];
            double ax, ay, m, tx, ty, tr, c, s, rho;
            double bk, bj;

            ax = fabs(x_val);
            ay = fabs(y_val);
            m = (ax > ay) ? ax : ay;

            /* Пропуск вращения без точного сравнения с 0.0 */
            if (m <= DBL_MIN || ay <= DBL_EPSILON * ax)
            {
                row_j[k] = 0.0;
                continue;
            }

            /* Масштабированное вычисление cos, sin и rho (защита от overflow/underflow) */
            tx = x_val / m;
            ty = y_val / m;
            tr = sqrt(tx * tx + ty * ty);

            c = tx / tr;
            s = -ty / tr;
            rho = m * tr;

            /* k-й столбец обновляется аналитически */
            row_k[k] = rho;
            row_j[k] = 0.0;

            /* Умножение оставшихся столбцов (k + 1 .. n - 1) строк k и j на T_{kj} */
            for (l = k + 1; l < n; l++)
            {
                double ak = row_k[l];
                double aj = row_j[l];
                row_k[l] = c * ak - s * aj;
                row_j[l] = s * ak + c * aj;
            }

            /* Применение того же вращения T_{kj} к правой части b */
            bk = b[k];
            bj = b[j];
            b[k] = c * bk - s * bj;
            b[j] = s * bk + c * bj;
        }

        if (!(fabs(row_k[k]) > eps) || !isfinite(row_k[k]))
        {
            return -1;
        }
    }

    last_diag = a[(size_t)(n - 1) * (size_t)n + (size_t)(n - 1)];
    if (!(fabs(last_diag) > eps) || !isfinite(last_diag))
    {
        return -1;
    }

    /* Обратный ход: решение верхнетреугольной системы Rx = y */
    for (i = n - 1; i >= 0; i--)
    {
        const double *row_i = a + (size_t)i * (size_t)n;
        double sum = b[i];

        for (j = i + 1; j < n; j++)
        {
            sum -= row_i[j] * x[j];
        }

        x[i] = sum / row_i[i];
        if (!isfinite(x[i]))
        {
            return -1;
        }
    }

    return 0;
}
