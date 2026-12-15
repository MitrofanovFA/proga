#ifndef SOLVE_H
#define SOLVE_H

void reduce_to_tridiagonal(int n, double *a, double norm_a, double *d, double *e);

int cholesky_eigenvalues(int n, double *d, double *e, double *x,
                         double eps, double norm_a,
                         double *ld, double *le, int *its_out);

int solve(int n, double *a, double *x, double eps,
          double *d, double *e, double *ld, double *le,
          int *its_out, double *t1_out, double *t2_out);

#endif
