#include "../../../src/cvp_fp.h"
#include <fftw3.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
  int m = atoi(argv[1]); unsigned fl[3] = {FFTW_ESTIMATE, FFTW_MEASURE, FFTW_PATIENT}; const char *nm[3] = {"ESTIMATE","MEASURE","PATIENT"};
  double *x = fftw_alloc_real(m); fftw_complex *X = fftw_alloc_complex(m);
  for (int i = 0; i < 3; ++i) { fftw_plan p = fftw_plan_dft_r2c_1d(m, x, X, fl[i]); printf("--- r2c %d %s\n", m, nm[i]); fftw_print_plan(p); printf("\n"); fftw_destroy_plan(p);
    p = fftw_plan_dft_c2r_1d(m, X, x, fl[i]); printf("--- c2r %d %s\n", m, nm[i]); fftw_print_plan(p); printf("\n"); fftw_destroy_plan(p); }
}
