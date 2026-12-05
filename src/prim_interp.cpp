#include "prim.h"
#include <algorithm>
#include <complex>

namespace cvp {
namespace {

// Not-a-knot cubic spline slopes, as MATLAB's spline()
template <class V> V spline_slopes(const arma::vec& x, const V& y) {
  const arma::uword n = x.n_elem;
  const arma::vec h = arma::diff(x);
  V d(n - 1), s(n);
  for (arma::uword i = 0; i + 1 < n; ++i) d(i) = (y(i + 1) - y(i)) / h(i);
  if (n == 2) { s.fill(d(0)); return s; }
  if (n == 3) {  // parabola through the three points
    const auto c = (d(1) - d(0)) / (h(0) + h(1));
    s(0) = d(0) - c * h(0);
    s(1) = d(0) + c * h(0);
    s(2) = d(1) + c * h(1);
    return s;
  }
  arma::vec lo(n, arma::fill::zeros), di(n), up(n, arma::fill::zeros);
  V r(n);
  const double a = h(0) + h(1), b = h(n - 3) + h(n - 2);
  di(0) = h(1); up(0) = a;
  r(0) = ((h(0) + 2 * a) * h(1) * d(0) + h(0) * h(0) * d(1)) / a;
  for (arma::uword i = 1; i + 1 < n; ++i) {
    lo(i) = h(i); di(i) = 2 * (h(i - 1) + h(i)); up(i) = h(i - 1);
    r(i) = 3.0 * (h(i) * d(i - 1) + h(i - 1) * d(i));
  }
  lo(n - 1) = b; di(n - 1) = h(n - 3);
  r(n - 1) = (h(n - 2) * h(n - 2) * d(n - 3) + (2 * b + h(n - 2)) * h(n - 3) * d(n - 2)) / b;
  for (arma::uword i = 1; i < n; ++i) {  // Thomas algorithm
    const double w = lo(i) / di(i - 1);
    di(i) -= w * up(i - 1);
    r(i) -= w * r(i - 1);
  }
  s(n - 1) = r(n - 1) / di(n - 1);
  for (arma::uword i = n - 1; i-- > 0;) s(i) = (r(i) - up(i) * s(i + 1)) / di(i);
  return s;
}

template <class V>
V interpolate(const arma::vec& x_in, const V& y_in, const arma::vec& xi, Interp method,
              bool extrap, double fill) {
  if (x_in.n_elem != y_in.n_elem || x_in.n_elem < 2)
    throw std::invalid_argument("interp1: need at least two knots and as many values");
  arma::uvec order = arma::stable_sort_index(x_in);
  if (method == Interp::spline) {  // MATLAB drops knots whose value is NaN, for spline only
    const V sorted = y_in.elem(order);
    order = order.elem(arma::find(sorted == sorted));
    if (order.n_elem < 2) throw std::invalid_argument("interp1: need at least two non-NaN values");
  }
  const arma::vec x = x_in.elem(order);
  const V y = y_in.elem(order);
  if (!arma::all(arma::diff(x) > 0)) throw std::invalid_argument("interp1: knots must be distinct numbers");
  const arma::uword n = x.n_elem;
  V s;
  if (method == Interp::spline) s = spline_slopes(x, y);
  V out(xi.n_elem);
  for (arma::uword j = 0; j < xi.n_elem; ++j) {
    const double q = xi(j);
    if (std::isnan(q)) { out(j) = arma::datum::nan; continue; }
    if (!extrap && (q < x(0) || q > x(n - 1))) { out(j) = fill; continue; }
    arma::uword i = std::upper_bound(x.begin(), x.end(), q) - x.begin();
    i = i == 0 ? 0 : std::min(i - 1, n - 2);
    const double h = x(i + 1) - x(i), dx = q - x(i);
    if (method == Interp::nearest) {
      out(j) = dx >= x(i + 1) - q ? y(i + 1) : y(i);
    } else if (method == Interp::linear) {
      const double t = dx / h;
      out(j) = t == 0 ? y(i) : t == 1 ? y(i + 1) : y(i) + t * (y(i + 1) - y(i));
    } else {
      const auto d = (y(i + 1) - y(i)) / h;
      const auto c2 = (3.0 * d - 2.0 * s(i) - s(i + 1)) / h;
      const auto c1 = (s(i) + s(i + 1) - 2.0 * d) / (h * h);
      out(j) = dx == 0 ? y(i) : ((c1 * dx + c2) * dx + s(i)) * dx + y(i);
    }
  }
  return out;
}
}

arma::vec interp1(const arma::vec& x, const arma::vec& y, const arma::vec& xi, Interp m,
                  bool extrap, double fill) {
  return interpolate(x, y, xi, m, extrap, fill);
}

arma::cx_vec interp1(const arma::vec& x, const arma::cx_vec& y, const arma::vec& xi, Interp m,
                     bool extrap, double fill) {
  return interpolate(x, y, xi, m, extrap, fill);
}

arma::vec interp1q(const arma::vec& x, const arma::vec& y, const arma::vec& xi) {
  return interpolate(x, y, xi, Interp::linear, false, arma::datum::nan);
}

}
