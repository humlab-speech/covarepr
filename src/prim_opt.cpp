#include "prim.h"

namespace cvp {

arma::cx_vec roots(const arma::vec& c) {
  const arma::uvec nz = arma::find(c != 0);
  if (nz.is_empty()) return arma::cx_vec();
  const arma::vec p = c.subvec(nz.front(), nz.back());
  const arma::uword zeros = c.n_elem - 1 - nz.back(), order = p.n_elem - 1;
  arma::cx_vec r(zeros, arma::fill::zeros);
  if (!order) return r;
  arma::mat A(order, order, arma::fill::zeros);
  A.row(0) = -p.tail(order).t() / p(0);
  for (arma::uword i = 1; i < order; ++i) A(i, i - 1) = 1;
  arma::cx_vec ev;
  if (!arma::eig_gen(ev, A, "balance")) throw std::runtime_error("roots: eigenvalue solver failed");
  return arma::join_cols(r, ev);
}

// MATLAB's fminbnd: golden section search with parabolic interpolation
Min fminbnd(const std::function<double(double)>& f, double lo, double hi, double tolx,
            int maxiter, int maxfun) {
  if (!(lo <= hi)) throw std::invalid_argument("fminbnd: lower bound exceeds upper bound");
  const double seps = std::sqrt(arma::datum::eps), c = 0.5 * (3.0 - std::sqrt(5.0));
  auto sign = [](double v) { return double((v > 0) - (v < 0)); };
  double a = lo, b = hi, v = a + c * (b - a), w = v, xf = v, d = 0, e = 0;
  double fx = f(xf), fv = fx, fw = fx;
  int funcs = 1, iter = 0, flag = 1;
  double xm = 0.5 * (a + b), tol1 = seps * std::abs(xf) + tolx / 3.0, tol2 = 2.0 * tol1;
  while (std::abs(xf - xm) > tol2 - 0.5 * (b - a)) {
    bool golden = true;
    if (std::abs(e) > tol1) {
      golden = false;
      double r = (xf - w) * (fx - fv), q = (xf - v) * (fx - fw);
      double p = (xf - v) * q - (xf - w) * r;
      q = 2.0 * (q - r);
      if (q > 0.0) p = -p;
      q = std::abs(q);
      r = e;
      e = d;
      if (std::abs(p) < std::abs(0.5 * q * r) && p > q * (a - xf) && p < q * (b - xf)) {
        d = p / q;
        const double x = xf + d;
        if (x - a < tol2 || b - x < tol2) d = tol1 * (sign(xm - xf) + double(xm - xf == 0));
      } else {
        golden = true;
      }
    }
    if (golden) {
      e = xf >= xm ? a - xf : b - xf;
      d = c * e;
    }
    const double x = xf + (sign(d) + double(d == 0)) * std::max(std::abs(d), tol1);
    const double fu = f(x);
    ++funcs;
    ++iter;
    if (fu <= fx) {
      (x >= xf ? a : b) = xf;
      v = w; fv = fw;
      w = xf; fw = fx;
      xf = x; fx = fu;
    } else {
      (x < xf ? a : b) = x;
      if (fu <= fw || w == xf) {
        v = w; fv = fw;
        w = x; fw = fu;
      } else if (fu <= fv || v == xf || v == w) {
        v = x; fv = fu;
      }
    }
    xm = 0.5 * (a + b);
    tol1 = seps * std::abs(xf) + tolx / 3.0;
    tol2 = 2.0 * tol1;
    if (funcs >= maxfun || iter >= maxiter) { flag = 0; break; }
  }
  return Min{xf, fx, flag};
}

// Batch (Lloyd) k-means from given centroids, squared Euclidean, emptyaction 'singleton'
arma::mat kmeans_start(const arma::mat& X, const arma::mat& start) {
  const arma::uword n = X.n_rows, k = start.n_rows;
  if (!k || start.n_cols != X.n_cols || n < k)
    throw std::invalid_argument("kmeans_start: need start centroids matching the data");
  auto distances = [&](const arma::mat& C) {
    arma::mat D(n, k);
    for (arma::uword j = 0; j < k; ++j) D.col(j) = arma::sum(arma::square(X.each_row() - C.row(j)), 1);
    return D;
  };
  arma::mat C = start;
  arma::uvec idx = arma::index_min(distances(C), 1);
  double previous = arma::datum::inf;
  arma::uvec before = idx;
  for (int iter = 0; iter < 100; ++iter) {
    auto update = [&]() {
      for (arma::uword j = 0; j < k; ++j) {
        const arma::uvec members = arma::find(idx == j);
        if (members.n_elem) C.row(j) = arma::mean(X.rows(members), 0);
        else C.row(j).fill(arma::datum::nan);
      }
    };
    update();
    for (arma::uword j = 0; j < k; ++j) {
      if (arma::any(idx == j)) continue;
      const arma::mat D = distances(C);  // singleton: take the point farthest from its centroid
      arma::vec own(n);
      for (arma::uword i = 0; i < n; ++i) own(i) = D(i, idx(i));
      const arma::uword far = own.index_max(), from = idx(far);
      idx(far) = j;
      C.row(j) = X.row(far);
      const arma::uvec rest = arma::find(idx == from);
      if (rest.n_elem) C.row(from) = arma::mean(X.rows(rest), 0);
    }
    const arma::mat D = distances(C);
    double total = 0;
    for (arma::uword i = 0; i < n; ++i) total += D(i, idx(i));
    if (previous <= total) { idx = before; update(); break; }
    previous = total;
    before = idx;
    const arma::uvec nearest = arma::index_min(D, 1);
    bool moved = false;
    for (arma::uword i = 0; i < n; ++i)
      if (nearest(i) != idx(i) && D(i, idx(i)) > D(i, nearest(i))) { idx(i) = nearest(i); moved = true; }
    if (!moved) break;
  }
  return C;
}

}
