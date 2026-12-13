#include "alg_vq.h"
#include "prim_math.h"
#include <cmath>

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

// do_daless_filt.m: zero-phase filtering by the symmetric wavelet
arma::vec do_daless_filt(const arma::vec& s, const arma::vec& h) {
  if (s.is_empty()) return arma::vec();
  const arma::vec full = conv(s, h);
  const arma::uword half = static_cast<arma::uword>(std::ceil(h.n_elem / 2.0));  // 1-based start
  return full.subvec(half - 1, half - 1 + s.n_elem - 1);
}

Daless do_daless_decomp(const arma::vec& s, double fs, const arma::vec& i) {
  Daless r;
  r.y.zeros(i.n_elem, s.n_elem);
  r.y_norm.zeros(i.n_elem, s.n_elem);
  for (arma::uword n = 0; n < i.n_elem; ++n) {
    const arma::vec yi = do_daless_filt(s, daless_mw(i, static_cast<int>(n) + 1, fs));
    if (yi.is_empty()) continue;
    r.y.row(n) = yi.t();
    r.y_norm.row(n) = yi.t() / max_abs(yi);   // 0/0 gives NaN, as MATLAB
  }
  return r;
}

}
