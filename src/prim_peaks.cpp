#include "prim.h"
#include <vector>

namespace cvp {

// Signal Toolbox findpeaks with default options: first sample of each peak plateau.
// Both neighbouring distinct values must be lower; NaN neighbours disqualify.
arma::uvec findpeaks(const arma::vec& x) {
  if (x.n_elem < 3) throw std::invalid_argument("findpeaks: need at least 3 samples");
  std::vector<arma::uword> run;  // first index of each run of equal values (NaNs form runs too)
  for (arma::uword i = 0; i < x.n_elem; ++i)
    if (i == 0 || (x(i) != x(i - 1) && !(std::isnan(x(i)) && std::isnan(x(i - 1))))) run.push_back(i);
  std::vector<arma::uword> k;
  for (std::size_t r = 1; r + 1 < run.size(); ++r)
    if (x(run[r]) > x(run[r - 1]) && x(run[r]) > x(run[r + 1])) k.push_back(run[r]);
  return arma::uvec(k);
}

// Port of voicebox v_findpeaks.m
Peaks v_findpeaks(const arma::vec& input, bool quadratic, bool valleys, double w) {
  const arma::vec x = valleys ? arma::vec(-input) : input;
  const long nx = x.n_elem;
  std::vector<long> rise, fall;  // 0-based i with x(i+1) above / below x(i)
  for (long i = 0; i + 1 < nx; ++i) {
    if (x(i + 1) > x(i)) rise.push_back(i);
    if (x(i + 1) < x(i)) fall.push_back(i);
  }
  if (rise.empty() || fall.empty()) return Peaks{arma::vec(), arma::vec()};

  // samples since the last event (rise or fall) and until the next one
  auto since = [nx](const std::vector<long>& ev) {
    std::vector<long> c(nx, 1);
    for (std::size_t j = 0; j < ev.size(); ++j) c[ev[j] + 1] = 1 - (j ? ev[j] - ev[j - 1] : ev[0] + 1);
    c[0] = 0;
    for (long i = 1; i < nx; ++i) c[i] += c[i - 1];
    return c;
  };
  auto until = [nx](const std::vector<long>& ev) {
    std::vector<long> c(nx, -1);
    c[0] = ev[0];
    for (std::size_t j = 0; j < ev.size(); ++j)
      c[ev[j] + 1] = j + 1 < ev.size() ? ev[j + 1] - ev[j] - 1 : nx - (ev[j] + 1) - 1;
    for (long i = 1; i < nx; ++i) c[i] += c[i - 1];
    return c;
  };
  const std::vector<long> rs = since(rise), fs = since(fall), rq = until(rise), fq = until(fall);

  std::vector<double> k, v;
  for (long i = 0; i < nx; ++i) {
    const long width = fq[i] - rs[i];
    if (!(rs[i] < fs[i] && fq[i] < rq[i] && (width == 0 || width == 1))) continue;  // floor(width/2)==0
    double pos = i, val = x(i);
    if (quadratic) {
      const double b = 0.5 * (x(i + 1) - x(i - 1));
      const double a = x(i) - b - x(i - 1);
      if (a > 0) {
        val = x(i) + 0.25 * b * b / a;
        pos += 0.5 * b / a;
      } else {
        pos += width / 2.0;  // plateau of even width
      }
    }
    k.push_back(pos);
    v.push_back(val);
  }
  if (w >= 0) {
    for (;;) {
      std::vector<char> drop(k.size(), 0);
      bool any = false;
      for (std::size_t j = 0; j + 1 < k.size(); ++j)
        if (k[j + 1] - k[j] <= w) { drop[j + (v[j] >= v[j + 1] ? 1 : 0)] = 1; any = true; }
      if (!any) break;
      std::size_t out = 0;
      for (std::size_t j = 0; j < k.size(); ++j)
        if (!drop[j]) { k[out] = k[j]; v[out] = v[j]; ++out; }
      k.resize(out);
      v.resize(out);
    }
  }
  arma::vec values(v);
  if (valleys) values = -values;
  return Peaks{arma::vec(k), values};
}

}
