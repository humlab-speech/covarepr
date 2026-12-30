#include "prim.h"

namespace cvp {
namespace {
// MATLAB computes the first half of a symmetric window and mirrors it
template <class F> arma::vec symmetric(int n, F value) {
  if (n < 0) throw std::invalid_argument("window: negative length");
  arma::vec w(n);
  for (int k = 0; k < (n + 1) / 2; ++k) w(k) = w(n - 1 - k) = value(k);
  return w;
}
const double twopi = 2 * arma::datum::pi;
}

// Formulas and evaluation order as in MATLAB's gencoswin.m and hanning.m, so values are bit-exact
arma::vec blackman(int n) {
  if (n == 1) return arma::vec{1.0};
  arma::vec w = symmetric(n, [n](int k) {
    const double t = twopi * k / (n - 1);   // gencoswin: 2*pi*k/(L-1), multiply first
    return 0.42 - 0.5 * cvp::cos(t) + 0.08 * cvp::cos(2 * t);
  });
  if (n > 1) w(0) = w(n - 1) = 0;
  return w;
}

arma::vec hamming(int n) {
  if (n == 1) return arma::vec{1.0};
  return symmetric(n, [n](int k) { return 0.54 - 0.46 * cvp::cos(twopi * (double(k) / (n - 1))); });
}

arma::vec hann(int n) {
  if (n == 1) return arma::vec{1.0};
  return symmetric(n, [n](int k) { return 0.5 - 0.5 * cvp::cos(twopi * (double(k) / (n - 1))); });
}

arma::vec hanning(int n) {
  return symmetric(n, [n](int k) { return 0.5 * (1 - cvp::cos(twopi * (k + 1) / (n + 1))); });
}

arma::mat buffer_delay(const arma::vec& x, int p) {
  if (p < 0) throw std::invalid_argument("buffer_delay: negative order");
  const arma::uword n = x.n_elem + p;
  arma::mat out(p + 1, n, arma::fill::zeros);
  for (arma::uword j = 0; j < n; ++j)
    for (int i = 0; i <= p; ++i) {
      const long k = long(j) - p + i;
      if (k >= 0 && k < long(x.n_elem)) out(i, j) = x(k);
    }
  return out;
}

Frames enframe(const arma::vec& x, const arma::vec& win, int inc) {
  const long lw = win.n_elem;
  if (lw < 2 || inc < 1) throw std::invalid_argument("enframe: need a window vector and inc >= 1");
  const long nf = std::max(0L, (long(x.n_elem) - lw + inc) / inc);
  Frames out{arma::mat(nf, lw), arma::vec(nf)};
  for (long i = 0; i < nf; ++i) {
    out.f.row(i) = (x.subvec(i * inc, i * inc + lw - 1) % win).t();
    out.t(i) = (1 + lw) / 2.0 + double(inc) * i;
  }
  return out;
}

namespace {
// Orthonormal DCT-II basis, one basis function per row.
// ponytail: O(n^2) matrix product; switch to an FFT-based DCT if profiling shows it
arma::mat dct_basis(arma::uword n) {
  arma::mat C(n, n);
  for (arma::uword k = 0; k < n; ++k) {
    const double scale = std::sqrt((k == 0 ? 1.0 : 2.0) / n);
    for (arma::uword i = 0; i < n; ++i)
      C(k, i) = scale * cvp::cos(arma::datum::pi * double(((2 * i + 1) * k) % (4 * n)) / (2.0 * n));
  }
  return C;
}
}

arma::mat dct(const arma::mat& x) {
  if (is_row(x)) return dct(arma::mat(x.t())).t();
  return dct_basis(x.n_rows) * x;
}

arma::mat idct(const arma::mat& y, int n) {
  if (n < 1) throw std::invalid_argument("idct: n must be positive");
  if (is_row(y)) return idct(arma::mat(y.t()), n).t();
  arma::mat p(n, y.n_cols, arma::fill::zeros);
  const arma::uword keep = std::min<arma::uword>(n, y.n_rows);
  if (keep) p.rows(0, keep - 1) = y.rows(0, keep - 1);
  return dct_basis(n).t() * p;
}

}
