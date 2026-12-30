#include "prim_math.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace cvp {

arma::vec conv(const arma::vec& a, const arma::vec& b) {
  if (a.is_empty() || b.is_empty()) return arma::vec();
  arma::vec y(a.n_elem + b.n_elem - 1, arma::fill::zeros);
  double* yp = y.memptr();
  const double* bp = b.memptr();
  const arma::uword nb = b.n_elem;
  for (arma::uword i = 0; i < a.n_elem; ++i) {   // raw pointers: no bounds checks, vectorisable
    const double ai = a[i];
    double* out = yp + i;
    for (arma::uword j = 0; j < nb; ++j) out[j] += ai * bp[j];
  }
  return y;
}

Unique unique(const arma::vec& x) {
  std::vector<arma::uword> idx;
  std::vector<arma::uword> nans;
  for (arma::uword i = 0; i < x.n_elem; ++i) (std::isnan(x(i)) ? nans : idx).push_back(i);
  std::stable_sort(idx.begin(), idx.end(), [&](arma::uword a, arma::uword b) { return x(a) < x(b); });
  std::vector<double> c;
  std::vector<arma::uword> ia;
  for (arma::uword k : idx)
    if (c.empty() || x(k) != c.back()) { c.push_back(x(k)); ia.push_back(k); }
  for (arma::uword k : nans) { c.push_back(x(k)); ia.push_back(k); }
  return {arma::vec(c), arma::uvec(ia)};
}

int nextpow2(double n) {
  n = std::abs(n);
  if (n == 0) return 0;
  if (!std::isfinite(n)) return static_cast<int>(n);  // Inf; NaN handled by caller
  int e;
  const double f = std::frexp(n, &e);
  return f == 0.5 ? e - 1 : e;
}

arma::mat toeplitz(const arma::vec& r) {
  const arma::uword n = r.n_elem;
  arma::mat T(n, n);
  for (arma::uword i = 0; i < n; ++i)
    for (arma::uword j = 0; j < n; ++j) T(i, j) = r(i > j ? i - j : j - i);
  return T;
}

// MATLAB poly for a vector of roots: repeated convolution with [1 -r]
arma::cx_vec poly(const arma::cx_vec& roots) {
  arma::cx_vec y(1);
  y(0) = 1.0;
  for (arma::uword j = 0; j < roots.n_elem; ++j) {
    arma::cx_vec next(j + 2, arma::fill::zeros);
    for (arma::uword i = 0; i <= j; ++i) {
      next(i) += y(i);
      next(i + 1) -= roots(j) * y(i);
    }
    y = next;
  }
  return y;
}

arma::cx_vec fft_real(const arma::vec& x, int n) {
  arma::cx_vec X = fft(x, n);
  if (n > 0) {
    X(0) = X(0).real();
    if (n % 2 == 0) X(n / 2) = X(n / 2).real();
    for (int k = 1; k < (n + 1) / 2; ++k) X(n - k) = std::conj(X(k));
  }
  return X;
}

double corrcoef2(const arma::vec& x, const arma::vec& y) {
  if (x.n_elem != y.n_elem) throw std::invalid_argument("corrcoef: vectors must have the same length");
  if (x.n_elem < 2) return arma::datum::nan;
  const arma::vec dx = x - cvp::mean(x), dy = y - cvp::mean(y);   // cov.m: x - sum(x,1)./m
  // The products (cov.m: xc'*xc, BLAS) and the final scaling (correl: r./d./d', then (r+r')/2) are not MATLAB's order.
  const double n1 = double(x.n_elem - 1);
  const double c11 = arma::dot(dx, dx) / n1, c22 = arma::dot(dy, dy) / n1, c12 = arma::dot(dx, dy) / n1;
  return c12 / std::sqrt(c11 * c22);
}

}
