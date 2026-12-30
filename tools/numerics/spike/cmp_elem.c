// MATLAB vs Apple libm vs correctly rounded (MPFR) for elementary functions.  usage: cmp_elem dir
#include "../../../src/cvp_fp.h"
#include <math.h>
#include <mpfr.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double *rd(const char *dir, const char *name, size_t *n) {
  char f[1024]; snprintf(f, sizeof f, "%s/%s.bin", dir, name);
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
  *n = sz / 8; double *p = malloc(sz);
  if (fread(p, 8, *n, fp) != *n) exit(2);
  fclose(fp); return p;
}

typedef int (*mpf1)(mpfr_t, const mpfr_t, mpfr_rnd_t);
static double cr1(mpf1 f, double x) {
  mpfr_t a, b; mpfr_init2(a, 53); mpfr_init2(b, 53);
  mpfr_set_d(a, x, MPFR_RNDN); f(b, a, MPFR_RNDN);
  double r = mpfr_get_d(b, MPFR_RNDN); mpfr_clear(a); mpfr_clear(b); return r;
}
static double crpow(double x, double y) {
  mpfr_t a, b, c; mpfr_init2(a, 53); mpfr_init2(b, 53); mpfr_init2(c, 53);
  mpfr_set_d(a, x, MPFR_RNDN); mpfr_set_d(b, y, MPFR_RNDN); mpfr_pow(c, a, b, MPFR_RNDN);
  double r = mpfr_get_d(c, MPFR_RNDN); mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); return r;
}
static double crhyp(double x, double y) {
  mpfr_t a, b, c; mpfr_init2(a, 53); mpfr_init2(b, 53); mpfr_init2(c, 53);
  mpfr_set_d(a, x, MPFR_RNDN); mpfr_set_d(b, y, MPFR_RNDN); mpfr_hypot(c, a, b, MPFR_RNDN);
  double r = mpfr_get_d(c, MPFR_RNDN); mpfr_clear(a); mpfr_clear(b); mpfr_clear(c); return r;
}

int main(int argc, char **argv) {
  const char *dir = argv[1]; size_t n, n2;
  double *x = rd(dir, "x", &n), *xp = rd(dir, "xp", &n2);
  struct { const char *name; int usexp; double (*lib)(double); mpf1 cr; } T[] = {
    {"cos", 0, cos, mpfr_cos}, {"sin", 0, sin, mpfr_sin}, {"exp", 0, exp, mpfr_exp}, {"log", 1, log, mpfr_log},
    {"log10", 1, log10, mpfr_log10}, {"tan", 0, tan, mpfr_tan}, {"tanh", 0, tanh, mpfr_tanh}, {"sqrt", 1, sqrt, mpfr_sqrt},
    {"atan", 0, atan, mpfr_atan}};
  for (size_t t = 0; t < sizeof T / sizeof T[0]; ++t) {
    size_t m; double *y = rd(dir, T[t].name, &m); const double *in = T[t].usexp ? xp : x;
    long ml = 0, mc = 0, lc = 0; double worst = 0;
    for (size_t i = 0; i < m; ++i) {
      double l = T[t].lib(in[i]), c = cr1(T[t].cr, in[i]);
      ml += (y[i] != l); mc += (y[i] != c); lc += (l != c);
      double u = fabs(y[i] - c) / (nextafter(fabs(c), INFINITY) - fabs(c)); if (u > worst) worst = u;
    }
    printf("%-6s n=%zu  MATLAB!=libm %7.4f%%   MATLAB!=correctly-rounded %7.4f%% (max %.0f ulp)   libm!=correctly-rounded %7.4f%%\n",
           T[t].name, m, 100.0 * ml / m, 100.0 * mc / m, worst, 100.0 * lc / m);
    free(y);
  }
  { size_t m; double *y = rd(dir, "pow", &m); long ml = 0, mc = 0;
    for (size_t i = 0; i < m; ++i) { double l = pow(xp[i], 0.37), c = crpow(xp[i], 0.37); ml += (y[i] != l); mc += (y[i] != c); }
    printf("pow0.37 MATLAB!=libm %7.4f%%  MATLAB!=CR %7.4f%%\n", 100.0 * ml / m, 100.0 * mc / m); }
  { size_t m; double *y = rd(dir, "pow2", &m); long ml = 0, mc = 0;
    for (size_t i = 0; i < m; ++i) { double l = xp[i] * xp[i], c = crpow(xp[i], 2); ml += (y[i] != l); mc += (y[i] != c); }
    printf("pow2    MATLAB!=x*x  %7.4f%%  MATLAB!=CR %7.4f%%\n", 100.0 * ml / m, 100.0 * mc / m); }
  { size_t m; double *y = rd(dir, "hypot", &m); long ml = 0, mc = 0, lc = 0;
    for (size_t i = 0; i < m; ++i) { double l = hypot(x[i], x[m - 1 - i]), c = crhyp(x[i], x[m - 1 - i]); ml += (y[i] != l); mc += (y[i] != c); lc += (l != c); }
    printf("hypot   MATLAB!=libm %7.4f%%  MATLAB!=CR %7.4f%%  libm!=CR %7.4f%%\n", 100.0 * ml / m, 100.0 * mc / m, 100.0 * lc / m); }
  { size_t m; double *y = rd(dir, "cos_scalar", &m); double *yv = rd(dir, "cos", &n2); long d = 0;
    for (size_t i = 0; i < m; ++i) d += (y[i] != yv[i]);
    printf("cos: scalar-loop result != vectorised result in %ld of %zu\n", d, m); }
  return 0;
}
