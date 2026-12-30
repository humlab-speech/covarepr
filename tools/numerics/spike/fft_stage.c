// Stage-by-stage bit comparison of lpc.m's FFT chain against FFTW.  usage: stage dir L ncols [flag]
#include "../../../src/cvp_fp.h"
#include <fftw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double *rd(const char *d, const char *n, size_t cnt) {
  char f[1024]; snprintf(f, sizeof f, "%s/%s.bin", d, n);
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  double *p = malloc(cnt * 8); if (fread(p, 8, cnt, fp) != cnt) { fprintf(stderr, "short %s\n", f); exit(1); } fclose(fp); return p;
}

int main(int argc, char **argv) {
  const char *d = argv[1]; const int L = atoi(argv[2]), nc = atoi(argv[3]);
  unsigned flag = argc > 4 && !strcmp(argv[4], "measure") ? FFTW_MEASURE : FFTW_ESTIMATE;
  int m = 1; while (m < 2 * L - 1) m *= 2;
  double *F = rd(d, "F", (size_t)L * nc), *Xre = rd(d, "mX_re", (size_t)m * nc), *Xim = rd(d, "mX_im", (size_t)m * nc),
         *A = rd(d, "mA", (size_t)m * nc), *P = rd(d, "mP", (size_t)m * nc), *R = rd(d, "mR_re", (size_t)m * nc);
  double *x = fftw_alloc_real(m), *y = fftw_alloc_real(m);
  fftw_complex *X = fftw_alloc_complex(m / 2 + 1), *H = fftw_alloc_complex(m / 2 + 1);
  fftw_plan pf = fftw_plan_dft_r2c_1d(m, x, X, flag | FFTW_PRESERVE_INPUT);
  fftw_plan pi_ = fftw_plan_dft_c2r_1d(m, H, y, flag | FFTW_DESTROY_INPUT);
  // stage A: forward
  long a_same = 0, a_tot = 0, a_cols = 0, symm = 0;
  for (int c = 0; c < nc; ++c) {
    memset(x, 0, m * 8); memcpy(x, F + (size_t)c * L, L * 8); fftw_execute(pf);
    int ok = 1;
    for (int k = 0; k <= m / 2; ++k) {
      size_t i = (size_t)c * m + k;
      a_tot += 2; a_same += (X[k][0] == Xre[i]) + (X[k][1] == Xim[i]);
      if (X[k][0] != Xre[i] || X[k][1] != Xim[i]) ok = 0;
      if (k > 0 && k < m / 2) symm += (Xre[(size_t)c * m + m - k] == Xre[i] && Xim[(size_t)c * m + m - k] == -Xim[i]);
    }
    a_cols += ok;
  }
  printf("A forward r2c  : %5.1f%% of re/im values exact, %ld/%d columns exact ; MATLAB conj-symmetric bins %ld/%ld\n", 100.0 * a_same / a_tot, a_cols, nc, symm, (long)nc * (m / 2 - 1));
  // stage B: abs and square from MATLAB's own X
  long b[6] = {0}; size_t nb = (size_t)m * nc;
  for (size_t i = 0; i < nb; ++i) {
    double re = Xre[i], im = Xim[i];
    double h = hypot(re, im), s = sqrt(re * re + im * im);
    b[0] += (h == A[i]); b[1] += (s == A[i]);
    b[2] += (h * h == P[i]); b[3] += (re * re + im * im == P[i]); b[4] += (A[i] * A[i] == P[i]);
  }
  printf("B abs from MATLAB X: hypot %5.2f%%  sqrt(re2+im2) %5.2f%% ;  P: hypot^2 %5.2f%%  re2+im2 %5.2f%%  (MATLAB A)^2 %5.2f%%\n",
         100.0 * b[0] / nb, 100.0 * b[1] / nb, 100.0 * b[2] / nb, 100.0 * b[3] / nb, 100.0 * b[4] / nb);
  // stage C: inverse of MATLAB's P
  long c_same = 0, c_cols = 0;
  for (int c = 0; c < nc; ++c) {
    for (int k = 0; k <= m / 2; ++k) { H[k][0] = P[(size_t)c * m + k]; H[k][1] = 0; }
    fftw_execute(pi_);
    int ok = 1;
    for (int j = 0; j < m; ++j) { double v = y[j] / m; if (v == R[(size_t)c * m + j]) ++c_same; else ok = 0; }
    c_cols += ok;
  }
  printf("C inverse c2r  : %5.1f%% of values exact, %ld/%d columns exact\n", 100.0 * c_same / ((size_t)m * nc), c_cols, nc);
  return 0;
}
