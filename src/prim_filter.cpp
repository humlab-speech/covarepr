#include "prim.h"
#include <algorithm>
#include <vector>

// MATLAB's filter() evaluates the recursion without fused multiply-add; see Makevars.

namespace cvp {
namespace {
// b and a padded to a common length and normalised by a(0)
struct Coef { arma::vec b, a; };
Coef normalise(const arma::vec& b, const arma::vec& a, const char* fn) {
  if (a.is_empty() || b.is_empty() || a(0) == 0)
    throw std::invalid_argument(std::string(fn) + ": need b and a with a(1) non-zero");
  const arma::uword n = std::max(a.n_elem, b.n_elem);
  Coef c{arma::vec(n, arma::fill::zeros), arma::vec(n, arma::fill::zeros)};
  c.b.head(b.n_elem) = b / a(0);
  c.a.head(a.n_elem) = a / a(0);
  return c;
}

// Direct form II transposed; z holds the initial state
void df2t(const Coef& c, const double* x, double* y, arma::uword len, arma::vec z) {
  const arma::uword order = c.b.n_elem - 1;
  // raw pointers: element access through operator() is bounds-checked and keeps the state loop scalar
  const double* b = c.b.memptr();
  const double* a = c.a.memptr();
  double* s = z.memptr();
  for (arma::uword i = 0; i < len; ++i) {
    const double in = x[i];
    const double out = b[0] * in + (order ? s[0] : 0.0);
    for (arma::uword k = 1; k < order; ++k) s[k - 1] = b[k] * in + s[k] - a[k] * out;
    if (order) s[order - 1] = b[order] * in - a[order] * out;
    y[i] = out;
  }
}
}

arma::mat filter(const arma::vec& b, const arma::vec& a, const arma::mat& x) {
  if (is_row(x)) return filter(b, a, arma::mat(x.t())).t();
  const Coef c = normalise(b, a, "filter");
  arma::mat y(x.n_rows, x.n_cols);
  const arma::vec z(c.b.n_elem - 1, arma::fill::zeros);
  for (arma::uword j = 0; j < x.n_cols; ++j) df2t(c, x.colptr(j), y.colptr(j), x.n_rows, z);
  return y;
}

arma::mat filtfilt(const arma::vec& b, const arma::vec& a, const arma::mat& x) {
  if (is_row(x)) return filtfilt(b, a, arma::mat(x.t())).t();
  const Coef c = normalise(b, a, "filtfilt");
  const arma::uword nfilt = c.b.n_elem, order = nfilt - 1;
  const arma::uword nfact = std::max<arma::uword>(1, 3 * order);
  if (x.n_rows <= nfact)
    throw std::invalid_argument("filtfilt: data length must exceed " + std::to_string(nfact));

  // MATLAB's own initial state for tabulated designs: its sparse solve is not reproducible otherwise
  arma::vec zi = tabulated_zi(b, a);
  if (zi.is_empty() && order) {
    arma::mat M(order, order, arma::fill::eye);
    M.col(0) += c.a.tail(order);
    for (arma::uword k = 0; k + 1 < order; ++k) M(k, k + 1) -= 1.0;
    // like MATLAB, keep the solution of an ill-conditioned system
    if (!arma::solve(zi, M, arma::vec(c.b.tail(order) - c.b(0) * c.a.tail(order)),
                     arma::solve_opts::allow_ugly + arma::solve_opts::no_approx))
      throw std::runtime_error("filtfilt: singular initial-state system");
  }

  const arma::uword n = x.n_rows, len = n + 2 * nfact;
  arma::mat y(n, x.n_cols);
  arma::vec ext(len), out(len);
  for (arma::uword j = 0; j < x.n_cols; ++j) {
    const arma::vec col = x.col(j);
    for (arma::uword i = 0; i < nfact; ++i) {
      ext(i) = 2 * col(0) - col(nfact - i);
      ext(nfact + n + i) = 2 * col(n - 1) - col(n - 2 - i);
    }
    ext.subvec(nfact, nfact + n - 1) = col;
    for (int pass = 0; pass < 2; ++pass) {
      df2t(c, ext.memptr(), out.memptr(), len, zi * ext(0));
      ext = arma::reverse(out);
    }
    y.col(j) = ext.subvec(nfact, nfact + n - 1);
  }
  return y;
}

// Zero-padded ends, NaN in the window gives NaN
arma::mat medfilt1(const arma::mat& x, int n) {
  if (is_row(x)) return medfilt1(arma::mat(x.t()), n).t();
  if (n < 1) throw std::invalid_argument("medfilt1: window must be positive");
  arma::mat y(x.n_rows, x.n_cols);
  std::vector<double> w(n);
  const long len = x.n_rows;
  for (arma::uword j = 0; j < x.n_cols; ++j)
    for (long i = 0; i < len; ++i) {
      bool nan = false;
      for (int k = 0; k < n; ++k) {
        const long at = i - n / 2 + k;
        w[k] = at >= 0 && at < len ? x(at, j) : 0.0;
        nan = nan || std::isnan(w[k]);
      }
      if (nan) { y(i, j) = arma::datum::nan; continue; }
      std::sort(w.begin(), w.end());
      y(i, j) = n % 2 ? w[n / 2] : 0.5 * (w[n / 2 - 1] + w[n / 2]);
    }
  return y;
}

namespace {
// Local linear regression with tricube weights over the span nearest non-NaN samples.
// MATLAB's smooth() switches from 'moving' to this as soon as the data contain NaN.
arma::vec lowess_gaps(const arma::vec& y, long span) {
  const long n = y.n_elem;
  if (span == 1) return y;
  std::vector<long> valid;
  for (long k = 0; k < n; ++k)
    if (!std::isnan(y(k))) valid.push_back(k);
  arma::vec out(n);
  for (long i = 0; i < n; ++i) {
    if (valid.empty()) { out(i) = arma::datum::nan; continue; }
    long reach = n;
    if (long(valid.size()) > span) {
      std::vector<long> d;
      for (long k : valid) d.push_back(std::abs(k - i));
      std::nth_element(d.begin(), d.begin() + span - 1, d.end());
      reach = d[span - 1];
    }
    std::vector<long> idx;
    long farthest = 0;
    for (long k : valid)
      if (std::abs(k - i) <= reach) { idx.push_back(k); farthest = std::max(farthest, std::abs(k - i)); }
    const arma::uword m = idx.size();
    arma::vec w(m), u(m), r(m);
    for (arma::uword j = 0; j < m; ++j) {
      const double d = farthest > 0 ? double(std::abs(idx[j] - i)) / farthest : 0.0;
      w(j) = cvp::pow(1 - d * d * d, 1.5);  // square root of the tricube weight
    }
    if (arma::all(w < std::sqrt(arma::datum::eps))) w.ones();
    for (arma::uword j = 0; j < m; ++j) { u(j) = w(j) * (idx[j] - i); r(j) = w(j) * y(idx[j]); }
    // Pivoted two-column least squares: a dependent column gets coefficient 0, as with MATLAB's backslash
    const bool swap = arma::norm(u) > arma::norm(w);
    const arma::vec& p = swap ? u : w;
    const arma::vec& q = swap ? w : u;
    const double pp = arma::dot(p, p);
    const arma::vec q_perp = q - p * (arma::dot(p, q) / pp);
    const bool full = arma::norm(q_perp) > 1e-12 * arma::norm(p);
    const double cq = full ? arma::dot(q_perp, r) / arma::dot(q_perp, q_perp) : 0.0;
    const double cp = arma::dot(p, r - cq * q) / pp;
    out(i) = swap ? cq : cp;
  }
  return out;
}
}

// smooth(x, span): moving average with shrinking ends; lowess if x contains NaN
arma::vec smooth(const arma::vec& x, int span) {
  if (span < 1) throw std::invalid_argument("smooth: span must be positive");
  const long n = x.n_elem;
  if (x.has_nan()) return lowess_gaps(x, std::min<long>(span, n));
  const long width = std::min<long>(span, n);
  const long half = std::max<long>(0, (width - 1) / 2);
  arma::vec y(n);
  for (long i = 0; i < n; ++i) {
    const long h = std::min({half, i, n - 1 - i});
    y(i) = cvp::mean(arma::vec(x.subvec(i - h, i + h)));   // MATLAB smooth (Curve Fitting) uses a filter moving average: a different order
  }
  return y;
}

}
