#include "prim.h"

namespace cvp {

Lpc levinson(const arma::vec& r, int p) {
  if (p < 0 || r.n_elem < arma::uword(p) + 1)
    throw std::invalid_argument("levinson: need at least p+1 autocorrelation lags");
  arma::rowvec a(p + 1, arma::fill::zeros);
  a(0) = 1;
  double e = r(0);
  for (int m = 1; m <= p; ++m) {
    // MATLAB's order of operations, which makes the recursion bit-exact: sum first, then add r(m)
    double acc = 0;
    for (int j = 1; j < m; ++j) acc += a(j) * r(m - j);
    const double k = -(r(m) + acc) / e;
    const arma::rowvec prev = a;
    for (int j = 1; j < m; ++j) a(j) = prev(j) + k * prev(m - j);
    a(m) = k;
    e *= 1 - k * k;
  }
  return Lpc{a, arma::rowvec{e}};
}

// Autocorrelation method with the biased estimate computed through the FFT, as MATLAB does
Lpc lpc(const arma::mat& x, int p) {
  if (is_row(x)) return lpc(arma::mat(x.t()), p);
  const arma::uword n = x.n_rows;
  if (p < 0 || !n || arma::uword(p) > n)
    throw std::invalid_argument("lpc: order must not exceed the signal length");
  int m = 1;
  while (arma::uword(m) < 2 * n - 1) m *= 2;
  Lpc out{arma::mat(x.n_cols, p + 1), arma::rowvec(x.n_cols)};
  for (arma::uword c = 0; c < x.n_cols; ++c) {
    const arma::cx_vec X = fft(arma::vec(x.col(c)), m);
    arma::vec p2(m);  // abs(X).^2
    for (int i = 0; i < m; ++i) { const double a = cvp::cabs(X(i)); p2(i) = a * a; }
    const arma::cx_vec power(p2, arma::zeros<arma::vec>(m));
    const arma::vec r = arma::real(ifft(power)) / double(n);
    const Lpc one = levinson(r.head(p + 1), p);
    out.a.row(c) = one.a;
    out.e(c) = one.e(0);
  }
  return out;
}

}
