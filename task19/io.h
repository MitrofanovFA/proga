#ifndef IO_H
#define IO_H

double f(int k, int n, int i, int j);
int read_matrix_from_file(const char *filename, int n, double *a);
int init_matrix(int k, int n, const char *filename, double *a);
int check_symmetry(int n, const double *a, double norm_a);
void print_matrix(int l, int n, const double *a, int m);

#endif
