#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <errno.h>
#include <limits.h>

#include "funcs.h"

static int parse_int(const char *str, int *val)
{
    char *endptr = NULL;
    long tmp;

    if (!str || *str == '\0')
    {
        return -1;
    }

    errno = 0;
    tmp = strtol(str, &endptr, 10);
    if (errno != 0 || *endptr != '\0' || tmp < INT_MIN || tmp > INT_MAX)
    {
        return -1;
    }

    *val = (int)tmp;
    return 0;
}

int main(int argc, char *argv[])
{
    const int task = 21;
    int n = 0, r = 0, s = 0;
    const char *filename = NULL;
    double *a = NULL;
    double *b = NULL;
    double *x = NULL;
    int res = 0;
    double r1 = -1.0, r2 = -1.0;
    double t1 = 0.0, t2 = 0.0;
    clock_t start_time, end_time;

    if (argc < 4 || argc > 5)
    {
        fprintf(stderr, "Usage: %s n r s [filename]\n", argv[0]);
        return -1;
    }

    if (parse_int(argv[1], &n) != 0 ||
        parse_int(argv[2], &r) != 0 ||
        parse_int(argv[3], &s) != 0)
    {
        fprintf(stderr, "Error: arguments n, r, s must be valid integers.\n");
        return -1;
    }

    if (n < 1 || r < 0 || s < 0 || s > 4)
    {
        fprintf(stderr,
                "Error: invalid argument values (require n >= 1, r >= 0, 0 <= s <= 4).\n");
        return -1;
    }

    if (s == 0)
    {
        if (argc != 5)
        {
            fprintf(stderr, "Error: filename must be provided when s = 0.\n");
            return -1;
        }
        filename = argv[4];
    }
    else
    {
        if (argc != 4)
        {
            fprintf(stderr, "Error: filename must not be provided when s != 0.\n");
            return -1;
        }
    }

    a = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    b = (double *)malloc((size_t)n * sizeof(double));
    x = (double *)malloc((size_t)n * sizeof(double));
    if (!a || !b || !x)
    {
        fprintf(stderr, "Error: memory allocation failed.\n");
        free(a);
        free(b);
        free(x);
        return -2;
    }

    if (init_matrix(n, a, s, filename) != 0)
    {
        free(a);
        free(b);
        free(x);
        return -3;
    }
    init_rhs(n, a, b);

    print_matrix(n, n, a, r);

    start_time = clock();
    res = solve(n, a, b, x);
    end_time = clock();
    t1 = (double)(end_time - start_time) / (double)CLOCKS_PER_SEC;

    if (res == 0)
    {
        print_matrix(1, n, x, r);

        if (init_matrix(n, a, s, filename) != 0)
        {
            free(a);
            free(b);
            free(x);
            return -4;
        }
        init_rhs(n, a, b);

        start_time = clock();
        compute_residuals(n, a, b, x, &r1, &r2);
        end_time = clock();
        t2 = (double)(end_time - start_time) / (double)CLOCKS_PER_SEC;
    }
    else
    {
        r1 = -1.0;
        r2 = -1.0;
        t2 = 0.0;
    }

    printf("%s : Task = %d Res1 = %e Res2 = %e T1 = %.2f T2 = %.2f S = %d N = %d\n",
           argv[0], task, r1, r2, t1, t2, s, n);

    free(a);
    free(b);
    free(x);
    return 0;
}
