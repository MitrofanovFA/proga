#include <stdio.h>
#include <stddef.h>

#include "funcs.h"
#include "synchronize.h"

double f(int s, int n, int i, int j)
{
    int max_ij = (i > j) ? i : j;

    switch (s)
    {
        case 1:
            return (double)(n - max_ij + 1);
        case 2:
            return (double)max_ij;
        case 3:
            return (double)((i > j) ? (i - j) : (j - i));
        case 4:
            return 1.0 / (double)(i + j - 1);
        default:
            return 0.0;
    }
}

int init_matrix_parallel(int n, double *a, int s, const char *filename,
                         int thread_num, int total_threads, int *shared_err)
{
    int i, j;

    if (thread_num == 0)
    {
        *shared_err = 0;
    }

    if (s == 0)
    {
        if (thread_num == 0)
        {
            FILE *fp = NULL;

            if (!filename)
            {
                fprintf(stderr, "Error: filename is required when s = 0.\n");
                *shared_err = -1;
            }
            else
            {
                fp = fopen(filename, "r");
                if (!fp)
                {
                    fprintf(stderr, "Error: cannot open file '%s'.\n", filename);
                    *shared_err = -1;
                }
                else
                {
                    for (i = 0; i < n && *shared_err == 0; i++)
                    {
                        double *row = a + (size_t)i * (size_t)n;
                        for (j = 0; j < n; j++)
                        {
                            if (fscanf(fp, "%lf", &row[j]) != 1)
                            {
                                fprintf(stderr,
                                        "Error: invalid data format or insufficient data in file '%s'.\n",
                                        filename);
                                *shared_err = -2;
                                break;
                            }
                        }
                    }
                    fclose(fp);
                }
            }
        }

        synchronize(total_threads);
        return *shared_err;
    }

    if (s < 1 || s > 4)
    {
        if (thread_num == 0)
        {
            fprintf(stderr, "Error: unsupported formula number s = %d.\n", s);
            *shared_err = -3;
        }
        synchronize(total_threads);
        return *shared_err;
    }

    {
        int first_row = (int)(((size_t)n * (size_t)thread_num) / (size_t)total_threads);
        int last_row = (int)(((size_t)n * (size_t)(thread_num + 1)) / (size_t)total_threads);

        for (i = first_row; i < last_row; i++)
        {
            double *row = a + (size_t)i * (size_t)n;
            for (j = 0; j < n; j++)
            {
                row[j] = f(s, n, i + 1, j + 1);
            }
        }
    }

    synchronize(total_threads);
    return *shared_err;
}

void init_rhs_parallel(int n, const double *a, double *b,
                       int thread_num, int total_threads)
{
    int first_row = (int)(((size_t)n * (size_t)thread_num) / (size_t)total_threads);
    int last_row = (int)(((size_t)n * (size_t)(thread_num + 1)) / (size_t)total_threads);
    int i, j;

    for (i = first_row; i < last_row; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        double sum = 0.0;

        for (j = 0; j < n; j += 2)
        {
            sum += row[j];
        }
        b[i] = sum;
    }

    synchronize(total_threads);
}

void print_matrix(int l, int n, const double *a, int r)
{
    int rows = (l < r) ? l : r;
    int cols = (n < r) ? n : r;
    int i, j;

    for (i = 0; i < rows; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        for (j = 0; j < cols; j++)
        {
            printf(" %10.3e", row[j]);
        }
        printf("\n");
    }
}
