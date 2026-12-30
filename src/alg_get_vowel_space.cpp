#include "alg_formant.h"
#include <algorithm>
#include <cmath>

namespace cvp {
namespace {
inline double sq(double v) { return v * v; }
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("getVowelSpace: " + why); }

arma::mat bark(const arma::mat& x) {
  arma::mat y(x.n_rows, x.n_cols);
  for (arma::uword i = 0; i < x.n_elem; ++i) y(i) = 13 * cvp::atan(0.00076 * x(i)) + 3.5 * cvp::atan((x(i) / 7500) * (x(i) / 7500));
  return y;
}

// convhull(P) area: error on fewer than three distinct points or collinear points, as qhull does
double hull_area(const arma::mat& P) {
  std::vector<std::pair<double, double>> p;
  for (arma::uword i = 0; i < P.n_rows; ++i) p.emplace_back(P(i, 0), P(i, 1));
  std::sort(p.begin(), p.end());
  p.erase(std::unique(p.begin(), p.end()), p.end());
  if (p.size() < 3) fail("convex hull: not enough unique points");
  auto cross = [](const std::pair<double, double>& o, const std::pair<double, double>& a, const std::pair<double, double>& b) {
    return (a.first - o.first) * (b.second - o.second) - (a.second - o.second) * (b.first - o.first);
  };
  std::vector<std::pair<double, double>> h(2 * p.size());
  size_t k = 0;
  for (size_t i = 0; i < p.size(); ++i) {
    while (k >= 2 && cross(h[k - 2], h[k - 1], p[i]) <= 0) --k;
    h[k++] = p[i];
  }
  for (size_t i = p.size() - 1, t = k + 1; i > 0; --i) {
    while (k >= t && cross(h[k - 2], h[k - 1], p[i - 1]) <= 0) --k;
    h[k++] = p[i - 1];
  }
  h.resize(k - 1);
  if (h.size() < 3) fail("convex hull: the points may be collinear");
  double a = 0;
  for (size_t i = 0; i < h.size(); ++i) {
    const auto& u = h[i]; const auto& v = h[(i + 1) % h.size()];
    a += u.first * v.second - v.first * u.second;
  }
  return std::abs(a) / 2;
}
}

VowelSpace get_vowel_space(const arma::mat& formant_data, int gender, bool polygon, bool scaling) {
  if (formant_data.n_cols < 2) fail("wrong use of getVowelSpace. you must provide at least the first two formants!");
  static const double m1[] = {342, 427, 476, 580, 588, 768, 652, 497, 469, 378, 623, 474};
  static const double m2[] = {2322, 2034, 2089, 1799, 1952, 1333, 997, 910, 1122, 997, 1200, 1379};
  static const double f1[] = {437, 483, 536, 731, 669, 936, 781, 555, 519, 459, 753, 523};
  static const double f2[] = {2761, 2365, 2530, 2058, 2349, 1551, 1136, 1035, 1225, 1105, 1426, 1588};
  static const double c1[] = {452, 511, 564, 749, 717, 1002, 803, 597, 568, 494, 794, 586};
  static const double c2[] = {3081, 2552, 2656, 2267, 2501, 1688, 1210, 1137, 1490, 1345, 1546, 1719};
  const double *a, *b;
  double lo1, hi1, lo2, hi2;
  if (gender == 1) { a = m1; b = m2; hi1 = 900; lo2 = 800; lo1 = 250; hi2 = 2450; }
  else if (gender == 0 || gender == 2) {
    a = gender == 0 ? f1 : c1; b = gender == 0 ? f2 : c2; hi1 = 1000; lo2 = 1000; lo1 = 350; hi2 = 2800;
  } else fail("wrong use of gender variable; permitted values: 1 .. male; 0 .. female; 2 .. child");
  arma::mat init(12, 2);
  for (int i = 0; i < 12; ++i) { init(i, 0) = a[i]; init(i, 1) = b[i]; }

  std::vector<arma::uword> keep;
  for (arma::uword i = 0; i < formant_data.n_rows; ++i) {
    const double x = formant_data(i, 0), y = formant_data(i, 1);
    if (x < hi1 && y > lo2 && x > lo1 && y < hi2) keep.push_back(i);   // NaN fails every comparison
  }
  VowelSpace out{0, arma::mat(), false};
  if (keep.size() < 1000) { out.too_few = true; return out; }
  arma::mat X(keep.size(), 2);
  for (size_t i = 0; i < keep.size(); ++i) { X(i, 0) = formant_data(keep[i], 0); X(i, 1) = formant_data(keep[i], 1); }
  if (scaling) { X = bark(X); init = bark(init); }
  out.centroids = kmeans_start(X, init);

  const double s0 = stddev(init.col(0)), s1 = stddev(init.col(1));   // pdist2 'seuclidean' scales by std of the first input
  const std::vector<int> target = polygon ? std::vector<int>{0, 4, 5, 9} : std::vector<int>{0, 5, 9};
  arma::mat hullPts(target.size(), 2), vowelPts(target.size(), 2);
  for (size_t t = 0; t < target.size(); ++t) {
    double best = arma::datum::inf; arma::uword bj = 0;
    for (arma::uword j = 0; j < out.centroids.n_rows; ++j) {
      const double d = std::sqrt(sq((init(target[t], 0) - out.centroids(j, 0)) / s0) +
                                 sq((init(target[t], 1) - out.centroids(j, 1)) / s1));
      if (d < best) { best = d; bj = j; }
    }
    hullPts.row(t) = out.centroids.row(bj);
    vowelPts.row(t) = init.row(target[t]);
  }
  out.ratio = hull_area(hullPts) / hull_area(vowelPts);
  return out;
}

}
