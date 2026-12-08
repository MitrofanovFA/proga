#include <stdio.h>
#include <stddef.h>

#include "funcs.h"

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

int init_matrix(int n, double *a, int s, const char *filename)
{
    int i, j;

    if (s == 0)
    {
        FILE *fp = NULL;

        if (!filename)
        {
            fprintf(stderr, "Error: filename is required when s = 0.\n");
            return -1;
        }

        fp = fopen(filename, "r");
        if (!fp)
        {
            fprintf(stderr, "Error: cannot open file '%s'.\n", filename);
            return -1;
        }

        for (i = 0; i < n; i++)
        {
            double *row = a + (size_t)i * (size_t)n;
            for (j = 0; j < n; j++)
            {
                if (fscanf(fp, "%lf", &row[j]) != 1)
                {
                    fprintf(stderr,
                            "Error: invalid data format or insufficient data in file '%s'.\n",
                            filename);
                    fclose(fp);
                    return -2;
                }
            }
        }

        fclose(fp);
        return 0;
    }

    if (s < 1 || s > 4)
    {
        fprintf(stderr, "Error: unsupported formula number s = %d.\n", s);
        return -3;
    }

    for (i = 0; i < n; i++)
    {
        double *row = a + (size_t)i * (size_t)n;
        for (j = 0; j < n; j++)
        {
            row[j] = f(s, n, i + 1, j + 1);
        }
    }

    return 0;
}

void init_rhs(int n, const double *a, double *b)
{
    int i, j;

    for (i = 0; i < n; i++)
    {
        const double *row = a + (size_t)i * (size_t)n;
        double sum = 0.0;

        for (j = 0; j < n; j += 2)
        {
            sum += row[j];
        }
        b[i] = sum;
    }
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
