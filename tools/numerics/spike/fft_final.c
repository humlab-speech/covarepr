// FFTW 3.3.8 (no FMA, ESTIMATE) + fdlibm hypot: reproduce lpc.m's r bit for bit?  usage: final F.bin r.bin L ncols nr
#include "../../../src/cvp_fp.h"
#include <fftw3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
double __ieee754_hypot(double, double);
static double *rd(const char *f, size_t n) { FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); } double *p = malloc(n * 8); if (fread(p, 8, n, fp) != n) exit(2); fclose(fp); return p; }
int main(int argc, char **argv) {
  int L = atoi(argv[3]), nc = atoi(argv[4]), nr = atoi(argv[5]), m = 1; while (m < 2 * L - 1) m *= 2;
  double *F = rd(argv[1], (size_t)L * nc), *R = rd(argv[2], (size_t)nr * nc);
  double *x = fftw_alloc_real(m), *y = fftw_alloc_real(m); fftw_complex *X = fftw_alloc_complex(m / 2 + 1), *H = fftw_alloc_complex(m / 2 + 1);
  fftw_plan pf = fftw_plan_dft_r2c_1d(m, x, X, FFTW_ESTIMATE | FFTW_PRESERVE_INPUT), pi_ = fftw_plan_dft_c2r_1d(m, H, y, FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
  long same = 0, cols = 0, tot = 0;
  for (int c = 0; c < nc; ++c) {
    memset(x, 0, m * 8); memcpy(x, F + (size_t)c * L, L * 8); fftw_execute(pf);
    for (int k = 0; k <= m / 2; ++k) { double h = __ieee754_hypot(X[k][0], X[k][1]); H[k][0] = h * h; H[k][1] = 0; }
    fftw_execute(pi_); int ok = 1;
    for (int j = 0; j < nr; ++j) { double v = (y[j] / m) / L; ++tot; if (v == R[(size_t)c * nr + j]) ++same; else ok = 0; }
    cols += ok;
  }
  printf("L=%d m=%d: r values exact %ld/%ld, columns exact %ld/%d\n", L, m, same, tot, cols, nc);
  return 0;
}
