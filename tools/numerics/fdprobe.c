#include "../../src/cvp_fp.h"
// Compare MATLAB's numerics_elem fixtures with fdlibm 5.3 (and the host libm) bit for bit.
// usage: fdprobe <tests/fixtures-local/numerics>   (needs gzip on PATH; fixtures from tools/matlab/fx_numerics.m)
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
double fd_cos(double), fd_sin(double), fd_tan(double), fd_atan(double), fd_tanh(double), fd_expm1(double), fd_log1p(double), fd_cbrt(double);
double __ieee754_exp(double), __ieee754_log(double), __ieee754_log10(double), __ieee754_hypot(double, double), __ieee754_pow(double, double);
double __ieee754_asin(double), __ieee754_acos(double), __ieee754_atan2(double, double), __ieee754_sinh(double), __ieee754_cosh(double);

static double *rd(const char *root, const char *fn, const char *field, size_t *n) {
  char cmd[2048]; snprintf(cmd, sizeof cmd, "gzip -dc '%s/numerics_elem/%s/%s.bin.gz' 2>/dev/null", root, fn, field);
  FILE *fp = popen(cmd, "r"); if (!fp) return NULL;
  size_t cap = 1 << 16, len = 0; double *p = malloc(cap * 8); size_t k;
  while ((k = fread(p + len, 8, cap - len, fp)) > 0) { len += k; if (len == cap) { cap *= 2; p = realloc(p, cap * 8); } }
  pclose(fp); if (!len) { free(p); return NULL; } *n = len; return p;
}
static double ulps(double a, double b) { double d = fabs(a - b), u = nextafter(fabs(a), INFINITY) - fabs(a); return u > 0 ? d / u : d; }
static double libm_abs(double x, double y) { return hypot(x, y); }
int main(int argc, char **argv) {
  struct { const char *fn; double (*f1)(double); double (*f2)(double, double); double (*l1)(double); double (*l2)(double, double); } T[] = {
    {"cos", fd_cos, 0, cos, 0}, {"sin", fd_sin, 0, sin, 0}, {"tan", fd_tan, 0, tan, 0}, {"atan", fd_atan, 0, atan, 0},
    {"atan2", 0, __ieee754_atan2, 0, atan2}, {"asin", __ieee754_asin, 0, asin, 0}, {"acos", __ieee754_acos, 0, acos, 0},
    {"tanh", fd_tanh, 0, tanh, 0}, {"exp", __ieee754_exp, 0, exp, 0}, {"log", __ieee754_log, 0, log, 0}, {"log10", __ieee754_log10, 0, log10, 0},
    {"pow", 0, __ieee754_pow, 0, pow}, {"pow_scalar", 0, __ieee754_pow, 0, pow}, {"hypot", 0, __ieee754_hypot, 0, hypot},
    {"cabs", 0, __ieee754_hypot, 0, libm_abs}, {"sinh", __ieee754_sinh, 0, sinh, 0}, {"cosh", __ieee754_cosh, 0, cosh, 0},
    {"expm1", fd_expm1, 0, expm1, 0}, {"log1p", fd_log1p, 0, log1p, 0}, {"cbrt", fd_cbrt, 0, cbrt, 0}};
  printf("%-11s %8s  %-22s %-22s\n", "function", "n", "MATLAB!=fdlibm (max ulp)", "MATLAB!=host libm");
  for (size_t t = 0; t < sizeof T / sizeof T[0]; ++t) {
    size_t n, n2 = 0, m; double *x = rd(argv[1], T[t].fn, "x", &n), *y = rd(argv[1], T[t].fn, "y", &m), *x2 = T[t].f2 ? rd(argv[1], T[t].fn, "x2", &n2) : NULL;
    if (!x || !y) { printf("%-11s missing\n", T[t].fn); continue; }
    long df = 0, dl = 0; double worst = 0;
    for (size_t i = 0; i < n; ++i) {
      double f = T[t].f1 ? T[t].f1(x[i]) : T[t].f2(x[i], x2[i]), l = T[t].l1 ? T[t].l1(x[i]) : T[t].l2(x[i], x2[i]);
      if (f != y[i]) { ++df; double u = ulps(y[i], f); if (u > worst) worst = u; }
      dl += (l != y[i]);
    }
    printf("%-11s %8zu  %9ld (%.0f ulp)%*s %9ld (%.3f%%)\n", T[t].fn, n, df, worst, 4, "", dl, 100.0 * dl / n);
    free(x); free(y); free(x2);
  }
  return 0;
}
