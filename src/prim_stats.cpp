#include "prim.h"
#include <algorithm>
#include <vector>

namespace cvp {

// MATLAB R2025b (macOS arm64) sum of a double vector, measured with tools/numerics/sum_order.m/.c:
// n < 44 in order; n < 89000 four accumulators (element i into lane i mod 4) combined ((a0 + a1) + a2) + a3;
// n >= 89000 blocks of 4096 summed that way, block sums added in order. The last case is MATLAB with one
// computational thread; with more threads MATLAB splits the vector across threads and the result depends on
// the thread count (see tools/numerics/README.md).
namespace {
double sum4(const double* x, arma::uword n) {
  if (n < 44) {
    double s = 0;
    for (arma::uword i = 0; i < n; ++i) s += x[i];
    return s;
  }
  double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
  arma::uword i = 0;
  for (; i + 4 <= n; i += 4) { a0 += x[i]; a1 += x[i + 1]; a2 += x[i + 2]; a3 += x[i + 3]; }
  if (i < n) a0 += x[i++];
  if (i < n) a1 += x[i++];
  if (i < n) a2 += x[i];
  return ((a0 + a1) + a2) + a3;
}
}

double sum(const double* x, arma::uword n) {
  if (n < 89000) return sum4(x, n);
  double s = sum4(x, 4096);
  for (arma::uword o = 4096; o < n; o += 4096) s += sum4(x + o, std::min<arma::uword>(4096, n - o));
  return s;
}

double sum(const arma::vec& x) { return cvp::sum(x.memptr(), x.n_elem); }

double mean(const arma::vec& x) { return cvp::sum(x) / double(x.n_elem); }

double sumsq(const arma::vec& x) {
  const arma::vec sq = x % x;
  return cvp::sum(sq);
}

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
  const arma::vec d = x - cvp::mean(x);               // var.m: sum(abs(x - sum(x)/n).^2)/(n-1)
  return std::sqrt(sumsq(d) / double(x.n_elem - 1));
}

// NaNs are ignored, as in MATLAB's skewness
double skewness(const arma::vec& x) {
  const arma::vec v = x.elem(arma::find(x == x));
  if (v.is_empty()) return arma::datum::nan;
  const arma::vec d = v - cvp::mean(v);
  const double m2 = cvp::mean(arma::vec(arma::square(d)));
  arma::vec d3(d.n_elem);
  for (arma::uword i = 0; i < d.n_elem; ++i) d3(i) = cvp::pow(d(i), 3.0);   // MATLAB .^3 is pow, not d*d*d
  const double m3 = cvp::mean(d3);
  return m3 / cvp::pow(m2, 1.5);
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
    y(i) = x(i) < 0 ? arma::datum::nan : 20.0 * cvp::log10(x(i));
  return y;
}

arma::vec frq2mel(const arma::vec& x) {
  const double k = 1000.0 / cvp::log(1.0 + 1000.0 / 700.0);
  arma::vec y(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i)
    y(i) = (x(i) > 0 ? 1.0 : x(i) < 0 ? -1.0 : 0.0) * cvp::log(1.0 + std::abs(x(i)) / 700.0) * k;
  return y;
}

arma::vec zerocros_b(const arma::vec& x) {
  std::vector<double> t;
  for (arma::uword f = 0; f + 1 < x.n_elem; ++f)
    if ((x(f) >= 0) != (x(f + 1) >= 0)) t.push_back((f + 1) - x(f) / (x(f + 1) - x(f)));
  return arma::vec(t);
}

}
