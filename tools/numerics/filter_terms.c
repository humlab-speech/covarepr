/* Checks filter_terms.bin (filter_terms.m) against the plain/fused rule of src/prim_filter.cpp fir_plain.
   cc -O1 -ffp-contract=off filter_terms.c -o filter_terms && ./filter_terms <dir>/filter_terms.bin */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static double *V; static long P = 0, NV;
static double *rec(long *n) { *n = (long)V[P]; double *r = V + P + 1; P += *n + 1; return r; }
static int fir_plain(long L, long n, long i, long k) {
  const long s = n < 1024 ? 0 : i / 512 * 512, e = n < 1024 ? n : (s + 512 < n ? s + 512 : n);
  if (e - s <= 16) return 1;
  const long t = i - k, v = i - s, v0 = 8 * ((e - s) / 8);
  if (k > 0 && L - 1 - k < L % 8 && t >= s) return 1;
  if (k >= v0) { if (v >= v0) return 1; }
  else if (k < 16 ? t >= e - 16 : t >= e - 8 * (k / 8) - 7) return 1;
  return s > 0 && (t <= s - L + 16 || (v >= 16 && t < s && k >= L - 7 + (v - 16) % 8));
}
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "rb"); if (!f) return 1;
  fseek(f, 0, SEEK_END); NV = ftell(f) / 8; rewind(f); V = malloc(NV * 8); fread(V, 8, NV, f); fclose(f);
  while (P < NV) {
    long q, nT; long L = (long)rec(&q)[0], n = (long)rec(&q)[0]; double *b = rec(&q), *T = rec(&nT);
    double *R0 = rec(&q), *R1 = rec(&q), *Y = rec(&q); long bad = 0, tot = 0, und = 0;
    for (long ti = 0; ti < nT; ++ti) for (long k = 0; k <= L - 2; ++k) {
      const double y = Y[k + (L - 1) * ti]; if (isnan(y)) continue;
      const long t = (long)T[ti] - 1; const double acc = b[k + 1] * R0[k + (L - 1) * ti], r1 = R1[k + (L - 1) * ti];
      const int isF = fma(b[k], r1, acc) == y, isP = b[k] * r1 + acc == y;
      if (isF == isP) { ++und; continue; }
      ++tot; if (fir_plain(L, n, t + k, k) != isP) { if (bad < 5) printf("  L=%ld n=%ld i=%ld k=%ld: MATLAB %s\n", L, n, t + k, k, isP ? "plain" : "fused"); ++bad; }
    }
    printf("L=%ld n=%ld: %ld of %ld terms disagree (%ld undecided)\n", L, n, bad, tot, und);
  }
  return 0;
}
