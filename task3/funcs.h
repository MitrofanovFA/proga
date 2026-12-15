#ifndef FUNCS_H
#define FUNCS_H

/* Локальные результаты одного потока для редукции норм и невязок */
typedef struct
{
    double norm_ax_b;
    double norm_b;
    double norm_a;
    double norm_diff;
    double norm_xhat;
    int ok;
} ThreadReduction;

double f(int s, int n, int i, int j);

int init_matrix_parallel(int n, double *a, int s, const char *filename,
                         int thread_num, int total_threads, int *shared_err);
void init_rhs_parallel(int n, const double *a, double *b,
                       int thread_num, int total_threads);
void print_matrix(int l, int n, const double *a, int r);

int solve_parallel(int n, double *a, double *b, double *x,
                   double *cos_arr, double *sin_arr,
                   ThreadReduction *reduction, int *shared_err,
                   int thread_num, int total_threads);

void compute_residuals_parallel(int n, const double *a, const double *b,
                                const double *x, ThreadReduction *reduction,
                                double *r1, double *r2,
                                int thread_num, int total_threads);

#endif
