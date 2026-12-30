// How does MATLAB sum()? compare against accumulation patterns.   usage: red dir
#include "../../../src/cvp_fp.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
static double *rd(const char *dir, const char *name, size_t *n) {
  char f[1024]; snprintf(f, sizeof f, "%s/%s.bin", dir, name);
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
  *n = sz / 8; double *p = malloc(sz); if (fread(p, 8, *n, fp) != *n) exit(2); fclose(fp); return p;
}
static double naive(const double *x, size_t n) { double s = 0; for (size_t i = 0; i < n; ++i) s += x[i]; return s; }
static double lanes(const double *x, size_t n, int w) {  // w interleaved accumulators, combined pairwise at the end, tail added in order
  double a[64] = {0}; size_t i = 0;
  for (; i + w <= n; i += w) for (int j = 0; j < w; ++j) a[j] += x[i + j];
  double s = 0;
  // combine: ((a0+a1)+(a2+a3))... tree
  for (int stride = w / 2; stride >= 1; stride /= 2) for (int j = 0; j < stride; ++j) a[j] += a[j + stride];
  s = a[0]; for (; i < n; ++i) s += x[i]; return s;
}
static double lanes_seq(const double *x, size_t n, int w) {  // combine sequentially a0+a1+a2...
  double a[64] = {0}; size_t i = 0;
  for (; i + w <= n; i += w) for (int j = 0; j < w; ++j) a[j] += x[i + j];
  double s = 0; for (int j = 0; j < w; ++j) s += a[j]; for (; i < n; ++i) s += x[i]; return s;
}
static double pairwise(const double *x, size_t n) {
  if (n <= 8) return naive(x, n);
  size_t h = n / 2; return pairwise(x, h) + pairwise(x + h, n - h);
}
int main(int argc, char **argv) {
  size_t n, nb; double *x = rd(argv[1], "x", &n), *sb = rd(argv[1], "sum_blocks", &nb);
  size_t ks[] = {1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65, 100, 127, 128, 129, 255, 256, 257, 1000, 4097, 100000, 2000000};
  struct { const char *nm; double (*f)(const double *, size_t); int w; int seq; } M[] = {
    {"naive", 0, 0, 0}, {"pairwise8", 0, 0, 0}};
  printf("%-9s", "k"); const char *nm[] = {"naive", "lanes2", "lanes4", "lanes8", "lanes16", "seq2", "seq4", "seq8", "seq16", "pairwise"};
  for (int j = 0; j < 10; ++j) printf("%9s", nm[j]); printf("\n");
  int tot[10] = {0};
  for (size_t t = 0; t < nb; ++t) {
    size_t k = ks[t]; double r[10]; int w[4] = {2, 4, 8, 16};
    r[0] = naive(x, k); for (int j = 0; j < 4; ++j) r[1 + j] = lanes(x, k, w[j]); for (int j = 0; j < 4; ++j) r[5 + j] = lanes_seq(x, k, w[j]); r[9] = pairwise(x, k);
    printf("%-9zu", k); for (int j = 0; j < 10; ++j) { int ok = r[j] == sb[t]; tot[j] += ok; printf("%9s", ok ? "=" : "."); } printf("\n");
  }
  printf("%-9s", "total"); for (int j = 0; j < 10; ++j) printf("%9d", tot[j]); printf("  of %zu\n", nb);
  return 0;
}
