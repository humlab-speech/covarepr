// Compares MATLAB's sum (tools/numerics/sum_order.m output) with candidate accumulation orders.
// Build: cc -O2 -o sum_order tools/numerics/sum_order.c   Run: ./sum_order <SUM_OUT dir>
// The "matlab" candidate is the order in src/prim_stats.cpp (cvp::sum).
#include "../../src/cvp_fp.h"
#include <stdio.h>
#include <stdlib.h>
static double *rd(const char *dir, const char *name, size_t *n) {
  char f[1024]; snprintf(f, sizeof f, "%s/%s.bin", dir, name);
  FILE *fp = fopen(f, "rb"); if (!fp) { perror(f); exit(1); }
  fseek(fp, 0, SEEK_END); long sz = ftell(fp); fseek(fp, 0, SEEK_SET);
  *n = sz / 8; double *p = malloc(sz); if (fread(p, 8, *n, fp) != *n) exit(2); fclose(fp); return p;
}
static double naive(const double *x, size_t n) { double s = 0; for (size_t i = 0; i < n; ++i) s += x[i]; return s; }
static double sum4(const double *x, size_t n) {  // lane i mod 4, then ((a0 + a1) + a2) + a3; in order below 44
  if (n < 44) return naive(x, n);
  double a[4] = {0}; for (size_t i = 0; i < n; ++i) a[i % 4] += x[i];
  return ((a[0] + a[1]) + a[2]) + a[3];
}
static double msum(const double *x, size_t n) {  // MATLAB R2025b arm64, one computational thread
  if (n < 89000) return sum4(x, n);
  double s = sum4(x, 4096);
  for (size_t o = 4096; o < n; o += 4096) s += sum4(x + o, n - o < 4096 ? n - o : 4096);
  return s;
}
static double lanes4_tree(const double *x, size_t n) {
  double a[4] = {0}; for (size_t i = 0; i < n; ++i) a[i % 4] += x[i]; return (a[0] + a[1]) + (a[2] + a[3]);
}
static double pairwise(const double *x, size_t n) { if (n <= 8) return naive(x, n); size_t h = n / 2; return pairwise(x, h) + pairwise(x + h, n - h); }
int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: sum_order <dir>\n"); return 1; }
  size_t N, nn, nr;
  double *x = rd(argv[1], "x", &N), *ns = rd(argv[1], "ns", &nn);
  const char *files[] = {"sum", "sum1t", "sumrow", "mean", "sumsq"};
  double (*cand[])(const double *, size_t) = {msum, naive, lanes4_tree, pairwise};
  const char *cname[] = {"matlab", "naive", "lanes4_tree", "pairwise"};
  double *tmp = malloc(N * 8);
  for (int f = 0; f < 5; ++f) {
    double *r = rd(argv[1], files[f], &nr); int K = nr / nn; size_t Nmax = N / K;
    for (int c = 0; c < 4; ++c) {
      int ok = 0, tot = 0; long bad = -1;
      for (size_t i = 0; i < nn; ++i) {
        size_t n = ns[i]; if (f != 1 && n >= 89000) continue;  // multithreaded MATLAB above 89000
        int all = 1;
        for (int k = 0; k < K; ++k) {
          const double *v = x + k * Nmax; double s;
          if (f == 4) { for (size_t j = 0; j < n; ++j) tmp[j] = v[j] * v[j]; s = cand[c](tmp, n); }
          else s = cand[c](v, n);
          if (f == 3) s /= (double)n;
          if (s != r[i + k * nn]) all = 0;
        }
        ok += all; ++tot; if (!all && bad < 0) bad = (long)n;
      }
      printf("%-7s %-12s %4d of %4d lengths x %d vectors   first mismatch n=%ld\n", files[f], cname[c], ok, tot, K, bad);
    }
  }
  return 0;
}
