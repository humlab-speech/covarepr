#include "alg_vq.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace cvp {

// daless_MW.m: the n-th (1-based) of the octave-band wavelets 2^i; 2001 taps
arma::vec daless_mw(const arma::vec& i, int n, double fs) {
  if (n < 1 || n > static_cast<int>(i.n_elem)) throw std::invalid_argument("daless_MW: scale index out of range");
  const double s = std::pow(2.0, i(n - 1));
  const double f_o = fs / 2;
  const double tau = 1 / (2 * f_o);
  arma::vec h(2001);
  for (int k = 0; k < 2001; ++k) {
    const double t = (k - 1000) / fs;
    const double u = t / s;
    h(k) = -std::cos(2 * arma::datum::pi * f_o * u) * std::exp(-(u * u) / (2 * (tau * tau)));
  }
  return h;
}

namespace {
// V consecutive outputs of the convolution, kept in registers. Each output adds its terms in the order conv() does
// (signal index ascending, i.e. tap index descending) without fused multiply-add, so the result is bit-identical;
// SIMD runs across the V independent outputs, never across one sum.
template <int V>
void conv_block(const double* x, const double* h, long jlo, long jhi, long n0, double* out) {
  double acc[V] = {0};
#if defined(__clang__)
#pragma clang loop vectorize(disable) interleave(disable)  // else clang emits a slow in-order reduction over taps
#endif
  for (long j = jhi; j >= jlo; --j) {
    const double hj = h[j];
    const double* xj = x + n0 - j;
    for (int l = 0; l < V; ++l) acc[l] += xj[l] * hj;
  }
  for (int l = 0; l < V; ++l) out[l] = acc[l];
}
}

// do_daless_filt.m: zero-phase filtering by the symmetric wavelet, i.e. the middle length(s) samples of conv(s, h).
// Bit-identical to slicing conv(s, h): taps that are exactly 0 (the Gaussian underflows) and the zero padding only
// add +-0 to a sum that starts at +0 and so never is -0. With a non-finite signal all taps are kept (Inf * 0 = NaN).
// Outputs are independent, so the result does not depend on the number of threads.
arma::vec do_daless_filt(const arma::vec& s, const arma::vec& h, int threads) {
  if (s.is_empty()) return arma::vec();
  const long ns = s.n_elem, nh = h.n_elem;
  const long off = static_cast<long>(std::ceil(nh / 2.0)) - 1;   // first kept index of the full convolution
  long jlo = 0, jhi = nh - 1;
  if (s.is_finite()) {
    while (jlo < nh && h(jlo) == 0) ++jlo;
    while (jhi >= jlo && h(jhi) == 0) --jhi;
  }
  arma::vec y(ns, arma::fill::zeros);
  if (jlo > jhi) return y;
  std::vector<double> xp(ns + 2 * nh, 0.0);
  std::copy(s.begin(), s.end(), xp.begin() + nh);
  const double* x = xp.data() + nh;   // x[-nh .. ns + nh - 1] readable
  const double* hp = h.memptr();
  double* yp = y.memptr();
  constexpr int V = 16;
  const long nblk = ns / V;
  const bool par = threads > 1 && double(nblk) * double(jhi - jlo + 1) > 1e6;
  (void)par;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (par)
#endif
  for (long b = 0; b < nblk; ++b) conv_block<V>(x, hp, jlo, jhi, b * V + off, yp + b * V);
  for (long m = nblk * V; m < ns; ++m) conv_block<1>(x, hp, jlo, jhi, m + off, yp + m);
  return y;
}

Daless do_daless_decomp(const arma::vec& s, double fs, const arma::vec& i, int threads) {
  Daless r;
  r.y.zeros(i.n_elem, s.n_elem);
  r.y_norm.zeros(i.n_elem, s.n_elem);
  for (arma::uword n = 0; n < i.n_elem; ++n) {
    const arma::vec yi = do_daless_filt(s, daless_mw(i, static_cast<int>(n) + 1, fs), threads);
    if (yi.is_empty()) continue;
    r.y.row(n) = yi.t();
    r.y_norm.row(n) = yi.t() / max_abs(yi);   // 0/0 gives NaN, as MATLAB
  }
  return r;
}

}
