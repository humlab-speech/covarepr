#include "../../src/cvp_fp.h"
// Compares the vendored FFTW 3.3.8 (src/numerics/fftw) with MATLAB's fft/ifft fixtures bit for bit.
// Build and run with tools/numerics/fftw_check.sh. usage: fftw_check <fixture root> [<fixture root> ...]
// (roots such as tests/fixtures/numerics; reads <root>/numerics_fft/<case>/*.bin.gz through gzip).
// Cases: rfft_n (r2c, upper half by conjugate symmetry), cfft_n (c2c forward), cifft_n (c2c backward, then / n),
// ifftsym_n (c2r of the first n/2+1 values, then / n). Plans: FFTW_ESTIMATE | FFTW_UNALIGNED on scratch arrays, executed
// with the new-array functions on arrays offset by one double (misaligned on purpose), as src/prim_fft.cpp does.
// Also reported: plans without FFTW_UNALIGNED on aligned arrays, and c2r with FFTW_PRESERVE_INPUT.
// Exit status 1 if any value of the primary variant differs.
#include "covarepr_fftw.h"
#include <dirent.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double *rd(const char *root, const char *cs, const char *field, size_t *n) {
  char cmd[4096];
  snprintf(cmd, sizeof cmd, "gzip -dc '%s/numerics_fft/%s/%s.bin.gz' 2>/dev/null", root, cs, field);
  FILE *fp = popen(cmd, "r");
  if (!fp) return NULL;
  size_t cap = 1 << 12, len = 0, k;
  double *p = malloc(cap * 8);
  while ((k = fread(p + len, 8, cap - len, fp)) > 0) {
    len += k;
    if (len == cap) { cap *= 2; p = realloc(p, cap * 8); }
  }
  pclose(fp);
  if (!len) { free(p); return NULL; }
  *n = len;
  return p;
}

enum { V_MAIN, V_ALIGNED, V_PRESERVE, NV };
static const char *vname[NV] = {"estimate|unaligned", "estimate (aligned)", "c2r preserve_input"};

// returns number of differing doubles (re and im counted separately), or -1 if the variant does not apply
static long run(int variant, const char *kind, int n, const double *xr, const double *xi, const double *yr, const double *yi) {
  unsigned flags = FFTW_ESTIMATE | (variant == V_ALIGNED ? 0 : FFTW_UNALIGNED) | (variant == V_PRESERVE ? FFTW_PRESERVE_INPUT : 0);
  int off = variant == V_ALIGNED ? 0 : 1;
  int nh = n / 2 + 1;
  // scratch arrays for planning, then separate (offset) arrays for execution
  double *pr = fftw_alloc_real(2 * n + 2), *er = fftw_alloc_real(2 * n + 4);
  fftw_complex *pc = fftw_alloc_complex(n + 1), *pc2 = fftw_alloc_complex(n + 1);
  double *ec = fftw_alloc_real(2 * n + 4), *ec2 = fftw_alloc_real(2 * n + 4);
  fftw_complex *in = (fftw_complex *)(ec + off), *out = (fftw_complex *)(ec2 + off);
  double *rin = er + off;
  long diff = 0;
  fftw_plan p = NULL;
  if (variant == V_PRESERVE && strcmp(kind, "ifftsym")) { diff = -1; goto done; }
  if (!strcmp(kind, "rfft")) {
    p = fftw_plan_dft_r2c_1d(n, pr, pc, flags);
    memcpy(rin, xr, n * sizeof(double));
    fftw_execute_dft_r2c(p, rin, out);
    for (int k = 0; k < n; ++k) {
      double re, im;
      if (k < nh) { re = out[k][0]; im = out[k][1]; } else { re = out[n - k][0]; im = -out[n - k][1]; }
      diff += (re != yr[k]) + (im != yi[k]);
    }
  } else if (!strcmp(kind, "cfft") || !strcmp(kind, "cifft")) {
    int fwd = !strcmp(kind, "cfft");
    p = fftw_plan_dft_1d(n, pc, pc2, fwd ? FFTW_FORWARD : FFTW_BACKWARD, flags);
    for (int k = 0; k < n; ++k) { in[k][0] = xr[k]; in[k][1] = xi[k]; }
    fftw_execute_dft(p, in, out);
    for (int k = 0; k < n; ++k) {
      double re = out[k][0], im = out[k][1];
      if (!fwd) { re /= n; im /= n; }
      diff += (re != yr[k]) + (im != yi[k]);
    }
  } else if (!strcmp(kind, "ifftsym")) {
    p = fftw_plan_dft_c2r_1d(n, pc, pr, flags);
    for (int k = 0; k < nh; ++k) { in[k][0] = xr[k]; in[k][1] = xi[k]; }
    fftw_execute_dft_c2r(p, in, rin);
    for (int k = 0; k < n; ++k) diff += (rin[k] / n != yr[k]) + (0.0 != yi[k]);
  } else {
    diff = -1;
  }
done:
  if (p) fftw_destroy_plan(p);
  fftw_free(pr); fftw_free(er); fftw_free(pc); fftw_free(pc2); fftw_free(ec); fftw_free(ec2);
  return diff;
}

static int cmpstr(const void *a, const void *b) { return strcmp(*(char *const *)a, *(char *const *)b); }

int main(int argc, char **argv) {
  long bad_main = 0, ncase = 0;
  long tot[NV] = {0}, totv[NV] = {0};
  printf("%-14s %6s  %-20s %-20s %-20s\n", "case", "n", vname[0], vname[1], vname[2]);
  for (int a = 1; a < argc; ++a) {
    char dir[4096];
    snprintf(dir, sizeof dir, "%s/numerics_fft", argv[a]);
    DIR *d = opendir(dir);
    if (!d) { printf("%s: no numerics_fft\n", argv[a]); continue; }
    char *names[1024]; int nn = 0;
    struct dirent *e;
    while ((e = readdir(d)) && nn < 1024) if (e->d_name[0] != '.') names[nn++] = strdup(e->d_name);
    closedir(d);
    qsort(names, nn, sizeof *names, cmpstr);
    printf("-- %s\n", argv[a]);
    for (int c = 0; c < nn; ++c) {
      char kind[64]; snprintf(kind, sizeof kind, "%s", names[c]);
      char *us = strrchr(kind, '_'); if (!us) continue; *us = 0;
      size_t m1, m2, m3, m4, m5;
      double *nv = rd(argv[a], names[c], "n", &m1), *xr = rd(argv[a], names[c], "x_re", &m2), *xi = rd(argv[a], names[c], "x_im", &m3),
             *yr = rd(argv[a], names[c], "y_re", &m4), *yi = rd(argv[a], names[c], "y_im", &m5);
      if (!nv || !xr || !xi || !yr || !yi) { printf("%-14s missing fields\n", names[c]); continue; }
      int n = (int)nv[0];
      // fx_save stores an all-zero imaginary part as a single 0 (see manifest sizes): expand
      double *xi2 = xi, *yi2 = yi;
      if (m3 < (size_t)n) { xi2 = calloc(n, 8); }
      if (m5 < (size_t)n) { yi2 = calloc(n, 8); }
      printf("%-14s %6d ", names[c], n);
      for (int v = 0; v < NV; ++v) {
        long r = run(v, kind, n, xr, xi2, yr, yi2);
        if (r < 0) { printf(" %-20s", "-"); continue; }
        tot[v] += r; totv[v] += 2L * n;
        char buf[64]; snprintf(buf, sizeof buf, "%ld/%d differ", r, 2 * n);
        printf(" %-20s", buf);
        if (v == V_MAIN) bad_main += r;
      }
      printf("\n");
      ++ncase;
      if (xi2 != xi) free(xi2);
      if (yi2 != yi) free(yi2);
      free(nv); free(xr); free(xi); free(yr); free(yi); free(names[c]);
    }
  }
  printf("%ld cases. differing values:", ncase);
  for (int v = 0; v < NV; ++v) printf(" %s %ld of %ld;", vname[v], tot[v], totv[v]);
  printf("\n%s\n", bad_main ? "FAIL: not bit-identical" : "OK: bit-identical to MATLAB");
  return bad_main ? 1 : 0;
}
