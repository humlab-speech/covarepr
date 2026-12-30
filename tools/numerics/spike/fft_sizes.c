#include "../../../src/cvp_fp.h"
#include <fftw3.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main() {
  FILE *fp = fopen("sizes/sizes.bin", "rb"); double nn;
  printf("%7s %9s %9s %9s   (values exact; r2c real fft / c2c fwd / c2c bwd*1/n)\n", "n", "fft(x)", "fft(z)", "ifft(z)");
  while (fread(&nn, 8, 1, fp) == 1) {
    int n = (int)nn; double *b[9]; for (int i = 0; i < 9; ++i) { b[i] = malloc(n * 8); if (fread(b[i], 8, n, fp) != (size_t)n) return 1; }
    double *x = fftw_alloc_real(n); fftw_complex *X = fftw_alloc_complex(n), *Z = fftw_alloc_complex(n), *Y = fftw_alloc_complex(n);
    memcpy(x, b[0], n * 8);
    fftw_plan p1 = fftw_plan_dft_r2c_1d(n, x, X, FFTW_ESTIMATE | FFTW_PRESERVE_INPUT);
    for (int i = 0; i < n; ++i) { Z[i][0] = b[1][i]; Z[i][1] = b[2][i]; }
    fftw_plan p2 = fftw_plan_dft_1d(n, Z, Y, FFTW_FORWARD, FFTW_ESTIMATE | FFTW_PRESERVE_INPUT);
    fftw_plan p3 = fftw_plan_dft_1d(n, Z, Y, FFTW_BACKWARD, FFTW_ESTIMATE | FFTW_PRESERVE_INPUT);
    // 1
    memcpy(x, b[0], n * 8); fftw_execute(p1); long s1 = 0, t1 = 0;
    for (int k = 0; k < n; ++k) { double re, im; if (k <= n / 2) { re = X[k][0]; im = X[k][1]; } else { re = X[n - k][0]; im = -X[n - k][1]; } s1 += (re == b[3][k]) + (im == b[4][k]); t1 += 2; }
    // 2
    for (int i = 0; i < n; ++i) { Z[i][0] = b[1][i]; Z[i][1] = b[2][i]; } fftw_execute_dft(p2, Z, Y); long s2 = 0;
    for (int k = 0; k < n; ++k) s2 += (Y[k][0] == b[5][k]) + (Y[k][1] == b[6][k]);
    // 3
    for (int i = 0; i < n; ++i) { Z[i][0] = b[1][i]; Z[i][1] = b[2][i]; } fftw_execute_dft(p3, Z, Y); long s3 = 0, s3b = 0;
    for (int k = 0; k < n; ++k) { s3 += (Y[k][0] / n == b[7][k]) + (Y[k][1] / n == b[8][k]); s3b += (Y[k][0] * (1.0 / n) == b[7][k]) + (Y[k][1] * (1.0 / n) == b[8][k]); }
    printf("%7d %8.1f%% %8.1f%% %8.1f%% (recip %5.1f%%)\n", n, 100.0 * s1 / t1, 100.0 * s2 / t1, 100.0 * s3 / t1, 100.0 * s3b / t1);
  }
}
