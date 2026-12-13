#include "alg_sevq.h"
#include "prim_math.h"
#include <algorithm>
#include <cmath>
#include <numeric>

namespace cvp {
namespace {

[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("se_vq: " + why); }

// get_MBS.m (scalar T0mean)
arma::vec get_mbs(const arma::vec& x, double fs, double T0mean, bool& tabulated) {
  const long N = x.n_elem;
  arma::vec mbs(N, arma::fill::zeros);
  long halfL = std::lround((1.6 * T0mean) / 2);
  const long step = 8;
  const long last = N - halfL;
  for (long m = halfL + 1; m <= last; m += step) {
    halfL = std::lround((1.7 * T0mean) / 2);
    const arma::vec win = blackman(static_cast<int>(2 * halfL + 1));
    const long start = m - halfL, stop = m + halfL;
    if (stop > N) break;
    if (start > 0) {
      double sum = 0;
      for (long i = 0; i < stop - start + 1; ++i) sum += x(start - 1 + i) * win(i);
      mbs(m - 1) = sum / double(stop - start + 1);
    }
  }
  std::vector<double> tv, yv;
  for (long i = 0; i < N; ++i) if (mbs(i) != 0) { tv.push_back(double(i + 1)); yv.push_back(mbs(i)); }
  if (tv.size() < 2) fail("fewer than two nonzero mean-based samples (MATLAB: interp1 needs two points)");
  arma::vec y = interp1(arma::vec(tv), arma::vec(yv), arma::regspace(1, N), Interp::linear, false, arma::datum::nan);
  y.replace(arma::datum::nan, 0);
  const Ord o = buttord(arma::vec{70 / (fs / 2)}, arma::vec{10 / (fs / 2)}, 0.5, 40);
  const Ba h = butter(o.n, o.Wn, true);
  tabulated = is_tabulated(h);
  if (N <= 3 * long(h.a.n_elem - 1)) fail("signal too short for the high-pass filter");
  y = arma::vec(filtfilt(h.b, h.a, y));
  double mx = arma::datum::nan;
  for (double v : y) if (!std::isnan(v) && (std::isnan(mx) || v > mx)) mx = v;
  y /= mx;
  return smooth(y, 7);
}

// get_MBS_GCI_intervals.m (scalar T0mean, F0max = 500)
arma::mat get_intervals(const arma::vec& mbs, double fs, double T0mean) {
  const double T0max = std::round(fs / (500.0 * 2));
  const Peaks pk = v_findpeaks(arma::vec(mbs * -1), false, false, T0max);
  const arma::uword N = pk.k.n_elem;
  arma::mat interval(N, 2, arma::fill::zeros);
  const double len = mbs.n_elem;
  for (arma::uword n = 0; n < N; ++n) {
    const double idx = pk.k(n) + 1;
    double start = idx - std::round(T0mean * 0.01);
    double stop = idx + std::round(T0mean * 0.28);
    if (start < 1) start = 1;
    if (stop > len && start < len) stop = len;
    else if (stop > len && start >= len) break;
    interval(n, 0) = start;
    interval(n, 1) = stop;
  }
  return interval;
}

}  // namespace

SeVq se_vq(const arma::vec& x, double fs, double F0mean, const arma::vec& creak) {
  if (!(fs > 0) || !(F0mean > 0) || !std::isfinite(F0mean)) fail("fs and F0mean must be positive");
  const double T0mean = fs / F0mean;
  const int Ncand = 5;
  const double trans_wgt = 1, relAmp_wgt = 0.3, removeThresh = 0.4;
  const int repNum = 2;
  const double search_reg = 1.3 / 1000 * fs;
  const double order = std::lround(fs / 1000) + 2;
  const arma::vec res = lpcresidual(x, 25.0 / 1000 * fs, 5.0 / 1000 * fs, order).res;
  // RCVD_reson_GCI
  const double Phi = 2 * arma::datum::pi * 1 * F0mean / fs, Rho = 0.9;
  if (res.n_elem <= 6) fail("residual too short for the resonator");
  if (!res.is_finite()) fail("the residual is not finite (filtfilt: expected input signal to be finite)");
  arma::vec rep = arma::vec(filtfilt(arma::vec{1, 0, 0}, arma::vec{1, -2 * Rho * std::cos(Phi), Rho * Rho}, res));
  rep /= max_abs(rep);
  bool tabulated = false;
  const arma::vec mbs = get_mbs(x, fs, T0mean, tabulated);
  const arma::mat interval = get_intervals(mbs, fs, T0mean);

  // search_res_interval_peaks.m
  const arma::uword N = interval.n_rows;
  arma::mat cand(N, Ncand), rel(N, Ncand, arma::fill::zeros);
  for (arma::uword n = 0; n < N; ++n) {
    const long start = std::lround(interval(n, 0)), stop = std::lround(interval(n, 1));
    if (stop <= start) { cand.row(n).fill(arma::datum::nan); continue; }
    if (stop - start < Ncand) fail("search_res_interval_peaks.m uses an undefined variable (GCI_cur) for intervals under 5 samples");
    std::vector<long> ord(stop - start + 1);
    std::iota(ord.begin(), ord.end(), start);
    auto v = [&](long i) { return res(i - 1); };
    std::stable_sort(ord.begin(), ord.end(), [&](long a, long b) {   // 'descend': NaN first, ties keep order
      const bool na = std::isnan(v(a)), nb = std::isnan(v(b));
      if (na || nb) return na && !nb;
      return v(a) > v(b);
    });
    double mx = arma::datum::nan;
    for (int c = 0; c < Ncand; ++c) { const double a = v(ord[c]); if (!std::isnan(a) && (std::isnan(mx) || a > mx)) mx = a; }
    for (int c = 0; c < Ncand; ++c) { cand(n, c) = double(ord[c]); rel(n, c) = 1 - (v(ord[c]) / mx); }
  }

  // RESON_dyProg_mat.m
  const double pulseLen = std::round(fs / F0mean);
  const long len = x.n_elem;
  if (N >= 2 && cand.has_nan()) fail("a candidate list is empty (MATLAB: array indices must be positive integers)");
  if (N == 0) fail("no search intervals found in the mean-based signal");
  arma::mat cost = rel * relAmp_wgt;
  arma::umat prev(N, Ncand, arma::fill::zeros);
  auto pulse = [&](double c, long& a, long& b) {
    a = static_cast<long>(c - std::round(pulseLen / 2));
    b = static_cast<long>(c + std::round(pulseLen / 2));
    if (b > len) b = len;
    if (a < 1) a = 1;
  };
  for (arma::uword n = 1; n < N; ++n) {
    arma::mat costm(Ncand, Ncand, arma::fill::zeros);
    for (int c = 0; c < Ncand; ++c) {
      long cs, ce;
      pulse(cand(n, c), cs, ce);
      for (int p = 0; p < Ncand; ++p) {
        long ps, pe;
        pulse(cand(n - 1, p), ps, pe);
        if (ce < cs || std::isnan(x(cs - 1)) || std::isnan(x(ps - 1))) { costm(p, c) = 0; continue; }
        double cor = 0;
        if ((ce - cs) == (pe - ps)) cor = corrcoef2(x.subvec(cs - 1, ce - 1), x.subvec(ps - 1, pe - 1));
        costm(p, c) = (1 - std::abs(cor)) * trans_wgt;
      }
    }
    for (int c = 0; c < Ncand; ++c) {
      double best = arma::datum::nan;
      arma::uword bi = 0;
      for (int p = 0; p < Ncand; ++p) {
        const double v = costm(p, c) + cost(n - 1, p);
        if (!std::isnan(v) && (std::isnan(best) || v < best)) { best = v; bi = p; }
      }
      cost(n, c) += best;
      prev(n, c) = bi;
    }
  }
  std::vector<arma::uword> bestc(N);
  { double b = arma::datum::nan; arma::uword bi = 0;
    for (int c = 0; c < Ncand; ++c) { const double v = cost(N - 1, c); if (!std::isnan(v) && (std::isnan(b) || v < b)) { b = v; bi = c; } }
    bestc[N - 1] = bi; }
  for (arma::uword i = N - 1; i >= 1; --i) bestc[i - 1] = prev(i, bestc[i]);
  std::vector<double> gci;
  for (arma::uword n = 0; n < N; ++n) { const double g = cand(n, bestc[n]); if (!(g > len)) gci.push_back(g); }

  if (!creak.is_empty()) {
    if (creak.n_elem != x.n_elem) fail("creak must be as long as x");
    auto at = [&](double i) -> long { if (!(i >= 1) || i > len) fail("closure instant outside the signal in the creak post-processing"); return long(i); };
    std::vector<double> keep, cg;
    for (double g : gci) (creak(at(g) - 1) == 1 ? cg : keep).push_back(g);
    for (int m = 0; m < repNum; ++m) {
      std::size_t n = 2;   // 1-based
      while (n < cg.size()) {
        const long s = long(cg[n - 1]) - std::lround(search_reg), e = long(cg[n - 1]) + std::lround(search_reg);
        if (s < 1 || e > long(rep.n_elem)) fail("closure instant too close to the signal end in the creak post-processing");
        double mn = arma::datum::inf;
        for (long i = s; i <= e; ++i) mn = std::min(mn, rep(i - 1));
        const double cur_rep_max = std::abs(mn);
        const double mean2 = (std::abs(rep(long(cg[n - 2]) - 1)) + std::abs(rep(long(cg[n]) - 1))) / 2;
        if (mean2 * removeThresh > cur_rep_max) { cg[n - 1] = arma::datum::nan; n += 2; } else n += 1;
      }
      cg.erase(std::remove_if(cg.begin(), cg.end(), [](double v) { return std::isnan(v); }), cg.end());
    }
    keep.insert(keep.end(), cg.begin(), cg.end());
    std::sort(keep.begin(), keep.end());
    keep.erase(std::unique(keep.begin(), keep.end()), keep.end());
    gci = keep;
  }
  arma::vec out(gci.size());
  for (std::size_t i = 0; i < gci.size(); ++i) out(i) = (gci[i] - 1) / fs;
  return {out, tabulated};
}

}
