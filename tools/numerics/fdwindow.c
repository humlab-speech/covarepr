#include "../../src/cvp_fp.h"
// MATLAB hanning/hamming/blackman vs the formulas in src/prim_windows.cpp evaluated with fdlibm cos.
// usage: fdwindow <tests/fixtures-local/numerics>   (link with the fd_ objects from fdbuild.sh)
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
double fd_cos(double);
static double *rd(const char *root, const char *c, size_t *n) {
  char cmd[2048]; snprintf(cmd, sizeof cmd, "gzip -dc '%s/numerics_window/%s/w.bin.gz'", root, c);
  FILE *fp = popen(cmd, "r"); double *p = malloc(8 * 4096); *n = fread(p, 8, 4096, fp); pclose(fp); return p;
}
int main(int argc, char **argv) {
  const double twopi = 2 * 3.14159265358979323846;
  const int ns[] = {401, 801, 1024}; const char *nm[] = {"hanning", "hamming", "blackman"};
  for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
    int n = ns[b]; char c[64]; snprintf(c, sizeof c, "%s_%d", nm[a], n); size_t m; double *w = rd(argv[1], c, &m);
    double *v = malloc(8 * n);
    for (int k = 0; k < (n + 1) / 2; ++k) {
      double x = (double)k / (n - 1), val;
      if (a == 0) val = 0.5 * (1 - fd_cos(twopi * (k + 1) / (n + 1)));   // prim_windows hanning (symmetric lambda indexes k)
      else if (a == 1) val = 0.54 - 0.46 * fd_cos(twopi * x);
      else val = 0.42 - 0.5 * fd_cos(twopi * x) + 0.08 * fd_cos(2 * twopi * x);   // src/prim_windows.cpp today
      if (a == 1 && getenv("GENCOS")) { val = 0.54 - 0.46 * fd_cos(twopi * k / (n - 1)); }   // hamming in gencoswin order
      if (a == 2 && getenv("GENCOS")) { double t = twopi * k / (n - 1); val = 0.42 - 0.5 * fd_cos(t) + 0.08 * fd_cos(2 * t); }  // gencoswin.m: 2*pi*k/(L-1)
      v[k] = v[n - 1 - k] = val;
    }
    int mism = 0, first = -1; for (int k = 0; k < n; ++k) if (v[k] != w[k]) { ++mism; if (first < 0) first = k; }
    int zeroed = 0; double e0 = v[0], e1 = v[n - 1];
    if (a == 2) { v[0] = v[n - 1] = 0; for (int k = 0; k < n; ++k) zeroed += (v[k] != w[k]); }
    printf("%-9s n=%-5d len=%zu mismatches=%d%s", nm[a], n, m, mism, a == 2 ? "" : "\n");
    if (a == 2) printf(" (first at %d; MATLAB w[0]=%.3e w[n-1]=%.3e formula end=%.3e/%.3e; with prim_windows zeroing: %d)\n", first, w[0], w[n - 1], e0, e1, zeroed);
    free(w); free(v);
  }
  return 0;
}
