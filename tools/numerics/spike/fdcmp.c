// Does MATLAB (R2025b, arm64) use fdlibm for its elementary functions?  usage: fdcmp elemdir fftdir
#include "../../../src/cvp_fp.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
double fd_cos(double), fd_sin(double), fd_tan(double), fd_atan(double), fd_tanh(double);
double __ieee754_exp(double), __ieee754_log(double), __ieee754_log10(double), __ieee754_hypot(double, double), __ieee754_pow(double, double);

static double *rd(const char *dir, const char *name, size_t *n) {
  char f[1024]; snprintf(f, sizeof f, "%s/%s.bin", dir, name);
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
  *n = sz / 8; double *p = malloc(sz); if (fread(p, 8, *n, fp) != *n) exit(2); fclose(fp); return p;
}
static void rep(const char *nm, size_t m, double *y, double *z) {
  long d = 0; double worst = 0; for (size_t i = 0; i < m; ++i) { if (y[i] != z[i]) { ++d; double u = fabs(y[i] - z[i]) / (nextafter(fabs(y[i]), INFINITY) - fabs(y[i])); if (u > worst) worst = u; } }
  printf("%-14s MATLAB != fdlibm in %9.5f%% (%ld of %zu), max %.0f ulp\n", nm, 100.0 * d / m, d, m, worst);
}
int main(int argc, char **argv) {
  size_t n, m; double *x = rd(argv[1], "x", &n), *xp = rd(argv[1], "xp", &n);
  struct { const char *nm; int xp; double (*f)(double); } T[] = {
    {"cos", 0, fd_cos}, {"sin", 0, fd_sin}, {"tan", 0, fd_tan}, {"atan", 0, fd_atan}, {"tanh", 0, fd_tanh},
    {"exp", 0, __ieee754_exp}, {"log", 1, __ieee754_log}, {"log10", 1, __ieee754_log10}};
  for (size_t t = 0; t < sizeof T / sizeof T[0]; ++t) {
    double *y = rd(argv[1], T[t].nm, &m), *z = malloc(m * 8); const double *in = T[t].xp ? xp : x;
    for (size_t i = 0; i < m; ++i) z[i] = T[t].f(in[i]);
    rep(T[t].nm, m, y, z); free(y); free(z);
  }
  { double *y = rd(argv[1], "pow", &m), *z = malloc(m * 8); for (size_t i = 0; i < m; ++i) z[i] = __ieee754_pow(xp[i], 0.37); rep("pow(.,0.37)", m, y, z); }
  { double *y = rd(argv[1], "hypot", &m), *z = malloc(m * 8); for (size_t i = 0; i < m; ++i) z[i] = __ieee754_hypot(x[i], x[m - 1 - i]); rep("hypot(x,flip)", m, y, z); }
  // complex abs from the FFT stage dump
  const char *tags[2] = {"o12", "o46"};
  for (int t = 0; t < 2; ++t) {
    char d[1024]; snprintf(d, sizeof d, "%s/%s", argv[2], tags[t]);
    double *re = rd(d, "mX_re", &m), *im = rd(d, "mX_im", &m), *A = rd(d, "mA", &m), *z = malloc(m * 8);
    for (size_t i = 0; i < m; ++i) z[i] = __ieee754_hypot(re[i], im[i]);
    char nm[64]; snprintf(nm, sizeof nm, "abs(X) %s", tags[t]); rep(nm, m, A, z);
  }
  return 0;
}
