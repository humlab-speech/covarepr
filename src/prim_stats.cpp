#include "prim.h"
#include <algorithm>
#include <vector>

namespace cvp {

double median(const arma::vec& x) {
  if (x.is_empty() || x.has_nan()) return arma::datum::nan;
  std::vector<double> v(x.begin(), x.end());
  std::sort(v.begin(), v.end());
  const std::size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

double stddev(const arma::vec& x) {
  if (x.is_empty() || x.has_nan()) return arma::datum::nan;
  if (x.n_elem == 1) return 0.0;
  const arma::vec d = x - arma::mean(x);
  return std::sqrt(arma::dot(d, d) / (x.n_elem - 1));
}

// NaNs are ignored, as in MATLAB's skewness
double skewness(const arma::vec& x) {
  const arma::vec v = x.elem(arma::find(x == x));
  if (v.is_empty()) return arma::datum::nan;
  const arma::vec d = v - arma::mean(v);
  const double m2 = arma::mean(arma::square(d));
  const double m3 = arma::mean(d % d % d);
  return m3 / std::pow(m2, 1.5);
}

// MATLAB unwrap with jump tolerance pi; NaNs are skipped over
arma::vec unwrap(const arma::vec& x) {
  const double pi = arma::datum::pi;
  arma::vec y = x;
  double correction = 0.0, previous = 0.0;
  bool started = false;
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    if (!std::isfinite(x(i))) continue;
    if (started) {
      const double dp = x(i) - previous;
      double dps = dp + pi - std::floor((dp + pi) / (2 * pi)) * (2 * pi) - pi;
      if (dps == -pi && dp > 0) dps = pi;
      if (std::abs(dp) >= pi) correction += dps - dp;
      y(i) = x(i) + correction;
    }
    previous = x(i);
    started = true;
  }
  return y;
}

arma::vec wrap(const arma::vec& x) {
  const double pi = arma::datum::pi;
  arma::vec y = x;
  for (double& v : y) v -= std::round(v / 2 / pi) * 2 * pi;
  // The .m uses `if phase>pi`, which for a vector means "all elements"
  if (!y.is_empty()) {
    if (arma::all(y > pi)) y -= 2 * pi;
    else if (arma::all(y < -pi)) y += 2 * pi;
  }
  return y;
}

arma::vec polyfit(const arma::vec& x, const arma::vec& y, int n) {
  if (x.n_elem != y.n_elem || x.is_empty() || n < 0)
    throw std::invalid_argument("polyfit: x and y must be non-empty and of equal length");
  arma::mat V(x.n_elem, n + 1);
  V.col(n).ones();
  for (int j = n - 1; j >= 0; --j) V.col(j) = V.col(j + 1) % x;
  arma::vec p;
  if (!arma::solve(p, V, y)) throw std::runtime_error("polyfit: solve failed");
  return p;
}

arma::vec mag2db(const arma::vec& x) {
  arma::vec y(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i)
    y(i) = x(i) < 0 ? arma::datum::nan : 20.0 * std::log10(x(i));
  return y;
}

arma::vec frq2mel(const arma::vec& x) {
  const double k = 1000.0 / std::log(1.0 + 1000.0 / 700.0);
  arma::vec y(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i)
    y(i) = (x(i) > 0 ? 1.0 : x(i) < 0 ? -1.0 : 0.0) * std::log(1.0 + std::abs(x(i)) / 700.0) * k;
  return y;
}

arma::vec zerocros_b(const arma::vec& x) {
  std::vector<double> t;
  for (arma::uword f = 0; f + 1 < x.n_elem; ++f)
    if ((x(f) >= 0) != (x(f + 1) >= 0)) t.push_back((f + 1) - x(f) / (x(f + 1) - x(f)));
  return arma::vec(t);
}

}
