// Does FFTW reproduce MATLAB's lpc autocorrelation  R = ifft(abs(fft(F, m)).^2) ./ L  bit for bit?
// usage: probe F.bin r.bin L ncols nr
#include "../../../src/cvp_fp.h"
#include <fftw3.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double *rd(const char *f, size_t n) {
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  double *p = malloc(n * sizeof(double));
  if (fread(p, sizeof(double), n, fp) != n) { fprintf(stderr, "short %s\n", f); exit(1); }
  fclose(fp); return p;
}

int main(int argc, char **argv) {
  const int L = atoi(argv[3]), nc = atoi(argv[4]), nr = atoi(argv[5]);
  int m = 1; while (m < 2 * L - 1) m *= 2;
  double *F = rd(argv[1], (size_t)L * nc), *R = rd(argv[2], (size_t)nr * nc);
  const unsigned flags[3] = {FFTW_ESTIMATE, FFTW_MEASURE, FFTW_PATIENT};
  const char *fname[3] = {"ESTIMATE", "MEASURE", "PATIENT"};
  for (int fl = 0; fl < 3; ++fl) {
    // forward: 0 = c2c, 1 = r2c ; abs: 0 = hypot^2, 1 = re*re+im*im ; inverse: 0 = c2c(P,0) real part, 1 = c2r
    for (int fw = 0; fw < 2; ++fw) for (int ab = 0; ab < 2; ++ab) for (int iv = 0; iv < 2; ++iv) for (int sc = 0; sc < 2; ++sc) {
      fftw_complex *a = fftw_alloc_complex(m), *b = fftw_alloc_complex(m);
      double *x = fftw_alloc_real(2 * m), *y = fftw_alloc_real(2 * m);
      fftw_plan pf = fw ? fftw_plan_dft_r2c_1d(m, x, b, flags[fl]) : fftw_plan_dft_1d(m, a, b, FFTW_FORWARD, flags[fl]);
      fftw_plan pi_ = iv ? fftw_plan_dft_c2r_1d(m, a, y, flags[fl]) : fftw_plan_dft_1d(m, a, b, FFTW_BACKWARD, flags[fl]);
      long same = 0, tot = 0, colsame = 0; double worst = 0;
      for (int c = 0; c < nc; ++c) {
        // forward
        fftw_complex *X = fftw_alloc_complex(m);
        if (fw) {
          memset(x, 0, m * sizeof(double)); memcpy(x, F + (size_t)c * L, L * sizeof(double));
          fftw_execute_dft_r2c(pf, x, X);
          for (int k = m / 2 + 1; k < m; ++k) { X[k][0] = X[m - k][0]; X[k][1] = -X[m - k][1]; }
        } else {
          for (int k = 0; k < m; ++k) { b[k][0] = k < L ? F[(size_t)c * L + k] : 0; b[k][1] = 0; }
          memcpy(a, b, m * sizeof(fftw_complex));
          fftw_execute_dft(pf, a, X);
        }
        // power
        for (int k = 0; k < m; ++k) {
          double p;
          if (ab == 0) { double h = hypot(X[k][0], X[k][1]); p = h * h; }
          else p = X[k][0] * X[k][0] + X[k][1] * X[k][1];
          a[k][0] = p; a[k][1] = 0;
        }
        double *r = malloc(m * sizeof(double));
        if (iv) {
          // c2r destroys its input; pass the half spectrum
          fftw_complex *h = fftw_alloc_complex(m / 2 + 1);
          for (int k = 0; k <= m / 2; ++k) { h[k][0] = a[k][0]; h[k][1] = 0; }
          fftw_execute_dft_c2r(pi_, h, y);
          for (int k = 0; k < m; ++k) r[k] = y[k];
          fftw_free(h);
        } else {
          fftw_execute_dft(pi_, a, b);
          for (int k = 0; k < m; ++k) r[k] = b[k][0];
        }
        int ok = 1;
        for (int j = 0; j < nr; ++j) {
          double v = sc ? (r[j] * (1.0 / m)) / L : (r[j] / m) / L;
          double e = R[(size_t)c * nr + j];
          ++tot; if (v == e) ++same; else ok = 0;
          double d = fabs(v - e) / fabs(R[(size_t)c * nr]); if (d > worst) worst = d;
        }
        colsame += ok;
        free(r); fftw_free(X);
      }
      printf("%-8s fwd=%s abs=%s inv=%s scale=%s : values %5.1f%%  columns %3ld/%d  worst %.2e of r0\n", fname[fl],
             fw ? "r2c" : "c2c", ab ? "re2+im2" : "hypot", iv ? "c2r" : "c2c", sc ? "recip" : "div", 100.0 * same / tot, colsame, nc, worst);
      fftw_destroy_plan(pf); fftw_destroy_plan(pi_);
      fftw_free(a); fftw_free(b); fftw_free(x); fftw_free(y);
    }
  }
  return 0;
}
