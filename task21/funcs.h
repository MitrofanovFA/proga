#ifndef FUNCS_H
#define FUNCS_H

double f(int s, int n, int i, int j);

int init_matrix(int n, double *a, int s, const char *filename);
void init_rhs(int n, const double *a, double *b);
void print_matrix(int l, int n, const double *a, int r);

int solve(int n, double *a, double *b, double *x);

void compute_residuals(int n, const double *a, const double *b,
                       const double *x, double *r1, double *r2);

#endif
