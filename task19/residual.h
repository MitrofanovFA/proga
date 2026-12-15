#ifndef RESIDUAL_H
#define RESIDUAL_H

void compute_invariants(int n, const double *a,
                        double *trace_a, double *frob_a, double *norm_a);

void compute_residuals(int n, const double *x,
                       double trace_a, double frob_a, double norm_a,
                       double *res1, double *res2);

#endif
