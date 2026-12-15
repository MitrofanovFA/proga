#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <errno.h>
#include <limits.h>
#include <pthread.h>

#include "funcs.h"
#include "get_time.h"
#include "synchronize.h"

typedef struct
{
    int n;
    int p;
    int r;
    int s;
    const char *filename;
    double *a;
    double *b;
    double *x;
    double *cos_arr;
    double *sin_arr;
    ThreadReduction *reduction;
    int shared_err;
    int init_status;
    int solve_status;
    int reinit_status;
    double r1;
    double r2;
    double t1;
    double t2;
} SharedContext;

typedef struct
{
    SharedContext *ctx;
    int thread_num;
} ThreadArgs;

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

static void *thread_worker(void *pa)
{
    ThreadArgs *targs = (ThreadArgs *)pa;
    SharedContext *ctx = targs->ctx;
    int t = targs->thread_num;
    int p = ctx->p;
    int init_err;
    int solve_res;
    long int t_start = 0;
    long int t_end = 0;

    /* 1. Инициализация матрицы A */
    init_err = init_matrix_parallel(ctx->n, ctx->a, ctx->s, ctx->filename,
                                    t, p, &ctx->shared_err);
    if (init_err != 0)
    {
        if (t == 0)
        {
            ctx->init_status = init_err;
        }
        return NULL;
    }

    /* 2. Инициализация правой части b */
    init_rhs_parallel(ctx->n, ctx->a, ctx->b, t, p);

    /* 3. Печать исходной матрицы и старт таймера решения T1 */
    if (t == 0)
    {
        print_matrix(ctx->n, ctx->n, ctx->a, ctx->r);
        t_start = get_full_time();
    }
    synchronize(p);

    /* 4. Параллельное решение системы методом вращений */
    solve_res = solve_parallel(ctx->n, ctx->a, ctx->b, ctx->x,
                               ctx->cos_arr, ctx->sin_arr,
                               ctx->reduction, &ctx->shared_err,
                               t, p);
    synchronize(p);

    if (t == 0)
    {
        t_end = get_full_time();
        ctx->t1 = (double)(t_end - t_start) / 100.0;
        ctx->solve_status = solve_res;
    }

    /* 5. Вывод решения, переинициализация и параллельное вычисление невязок */
    if (solve_res == 0)
    {
        int reinit_err;

        if (t == 0)
        {
            print_matrix(1, ctx->n, ctx->x, ctx->r);
        }
        synchronize(p);

        reinit_err = init_matrix_parallel(ctx->n, ctx->a, ctx->s, ctx->filename,
                                          t, p, &ctx->shared_err);
        if (reinit_err != 0)
        {
            if (t == 0)
            {
                ctx->reinit_status = reinit_err;
            }
            return NULL;
        }

        init_rhs_parallel(ctx->n, ctx->a, ctx->b, t, p);

        if (t == 0)
        {
            t_start = get_full_time();
        }
        synchronize(p);

        compute_residuals_parallel(ctx->n, ctx->a, ctx->b, ctx->x,
                                   ctx->reduction, &ctx->r1, &ctx->r2,
                                   t, p);

        if (t == 0)
        {
            t_end = get_full_time();
            ctx->t2 = (double)(t_end - t_start) / 100.0;
        }
    }
    else
    {
        if (t == 0)
        {
            ctx->r1 = -1.0;
            ctx->r2 = -1.0;
            ctx->t2 = 0.0;
        }
    }

    return NULL;
}

int main(int argc, char *argv[])
{
    const int task = 21;
    int n = 0, p = 0, r = 0, s = 0;
    const char *filename = NULL;
    pthread_t *threads = NULL;
    ThreadArgs *targs = NULL;
    SharedContext ctx;
    int i;

    if (argc < 5 || argc > 6)
    {
        fprintf(stderr, "Usage: %s n p r s [filename]\n", argv[0]);
        return -1;
    }

    if (parse_int(argv[1], &n) != 0 ||
        parse_int(argv[2], &p) != 0 ||
        parse_int(argv[3], &r) != 0 ||
        parse_int(argv[4], &s) != 0)
    {
        fprintf(stderr, "Error: arguments n, p, r, s must be valid integers.\n");
        return -1;
    }

    if (n < 1 || p < 1 || r < 0 || s < 0 || s > 4)
    {
        fprintf(stderr,
                "Error: invalid argument values (require n >= 1, p >= 1, r >= 0, 0 <= s <= 4).\n");
        return -1;
    }

    if (s == 0)
    {
        if (argc != 6)
        {
            fprintf(stderr, "Error: filename must be provided when s = 0.\n");
            return -1;
        }
        filename = argv[5];
    }
    else
    {
        if (argc != 5)
        {
            fprintf(stderr, "Error: filename must not be provided when s != 0.\n");
            return -1;
        }
    }

    if ((size_t)n > SIZE_MAX / (size_t)n / sizeof(double))
    {
        fprintf(stderr, "Error: matrix size is too large.\n");
        return -2;
    }

    ctx.n = n;
    ctx.p = p;
    ctx.r = r;
    ctx.s = s;
    ctx.filename = filename;
    ctx.a = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    ctx.b = (double *)malloc((size_t)n * sizeof(double));
    ctx.x = (double *)malloc((size_t)n * sizeof(double));
    ctx.cos_arr = (double *)malloc((size_t)n * sizeof(double));
    ctx.sin_arr = (double *)malloc((size_t)n * sizeof(double));
    ctx.reduction = (ThreadReduction *)malloc((size_t)p * sizeof(ThreadReduction));
    ctx.shared_err = 0;
    ctx.init_status = 0;
    ctx.solve_status = 0;
    ctx.reinit_status = 0;
    ctx.r1 = -1.0;
    ctx.r2 = -1.0;
    ctx.t1 = 0.0;
    ctx.t2 = 0.0;

    threads = (pthread_t *)malloc((size_t)p * sizeof(pthread_t));
    targs = (ThreadArgs *)malloc((size_t)p * sizeof(ThreadArgs));

    if (!ctx.a || !ctx.b || !ctx.x || !ctx.cos_arr || !ctx.sin_arr ||
        !ctx.reduction || !threads || !targs)
    {
        fprintf(stderr, "Error: memory allocation failed.\n");
        free(ctx.a);
        free(ctx.b);
        free(ctx.x);
        free(ctx.cos_arr);
        free(ctx.sin_arr);
        free(ctx.reduction);
        free(threads);
        free(targs);
        return -2;
    }

    for (i = 0; i < p; i++)
    {
        targs[i].ctx = &ctx;
        targs[i].thread_num = i;
    }

    for (i = 0; i < p; i++)
    {
        if (pthread_create(&threads[i], NULL, thread_worker, &targs[i]) != 0)
        {
            fprintf(stderr, "Error: cannot create thread #%d.\n", i);
            return -5;
        }
    }

    for (i = 0; i < p; i++)
    {
        if (pthread_join(threads[i], NULL) != 0)
        {
            fprintf(stderr, "Error: cannot join thread #%d.\n", i);
            return -6;
        }
    }

    if (ctx.init_status != 0)
    {
        free(ctx.a);
        free(ctx.b);
        free(ctx.x);
        free(ctx.cos_arr);
        free(ctx.sin_arr);
        free(ctx.reduction);
        free(threads);
        free(targs);
        return -3;
    }

    if (ctx.reinit_status != 0)
    {
        free(ctx.a);
        free(ctx.b);
        free(ctx.x);
        free(ctx.cos_arr);
        free(ctx.sin_arr);
        free(ctx.reduction);
        free(threads);
        free(targs);
        return -4;
    }

    printf("%s : Task = %d Res1 = %e Res2 = %e T1 = %.2f T2 = %.2f S = %d N = %d P = %d\n",
           argv[0], task, ctx.r1, ctx.r2, ctx.t1, ctx.t2, s, n, p);

    free(ctx.a);
    free(ctx.b);
    free(ctx.x);
    free(ctx.cos_arr);
    free(ctx.sin_arr);
    free(ctx.reduction);
    free(threads);
    free(targs);
    return 0;
}
