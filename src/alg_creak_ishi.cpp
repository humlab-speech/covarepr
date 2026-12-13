#include "alg_creak.h"
#include <cmath>

namespace cvp {
namespace {

[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("creak: " + why); }

// MATLAB x(a:b) with non-integer operands (only a warning there): the indices are round(a) + (0:n-1), n being the
// number of elements of a:b. Index 0 or less is an error.
void colon_idx(double a, double b, long& s, long& f) {
  const double tol = 3 * 2.220446049250313e-16 * std::max(std::abs(a), std::abs(b));
  const long n = b < a ? 0 : static_cast<long>(std::floor((b - a) + tol)) + 1;
  s = std::lround(a);
  f = s + n - 1;
  if (s < 1) fail("index below 1 (MATLAB: index in position 1 is invalid)");
}

// [m, i] = max(v) over v(a..b), 1-based; NaN ignored, i = 1 (relative) when all NaN
void maxi(const arma::vec& v, long a, long b, double& m, long& i) {
  m = arma::datum::nan; i = 1;
  for (long k = a; k <= b; ++k)
    if (!std::isnan(v(k - 1)) && (std::isnan(m) || v(k - 1) > m)) { m = v(k - 1); i = k - a + 1; }
}

}  // namespace

Ifp get_ifp(const arma::vec& x_filt, double fs, double IFPthresh, const arma::vec& t_pow, const arma::vec& peak_idx,
            bool with_peaks) {
  const double N = std::round(32 * (fs / 1000)), shift = std::round(10 * (fs / 1000)), maxLag = std::round(15 * (fs / 1000));
  const double peak_tol = 1.0 / 1000 * fs;
  const long len = x_filt.n_elem;
  std::vector<double> t_ifp, ifp;
  double start = 1, finish = start + N - 1;
  while (finish <= len) {
    long s, f;
    colon_idx(start, finish, s, f);
    const arma::vec frame = x_filt.subvec(s - 1, f - 1);
    t_ifp.push_back(std::round((start + finish) / 2));
    const arma::vec full = xcorr(frame, frame, static_cast<int>(maxLag), true);
    arma::vec ACF = full.subvec(static_cast<arma::uword>(maxLag), full.n_elem - 1);   // lags 0..maxLag
    const long L = ACF.n_elem;
    for (long k = 1; k <= std::min<long>(L, static_cast<long>(std::floor(peak_tol))); ++k) ACF(k - 1) = 0;
    for (long j = 1; j <= L; ++j) ACF(j - 1) = (N / (N - j)) * ACF(j - 1);
    double mx; long mi;
    maxi(ACF, 1, L, mx, mi);
    std::vector<double> amax{mx};
    for (long m = 2; mi * m < L; ++m) {
      double b = static_cast<double>(mi * m) - peak_tol;
      if (b < 1) b = 1;
      double e = static_cast<double>(mi * m) + peak_tol;
      if (e > L) e = L;
      long bi, ei;
      colon_idx(b, e, bi, ei);
      double v; long vi;
      maxi(ACF, bi, ei, v, vi);
      amax.push_back(v);
    }
    double mn = arma::datum::nan;
    for (double a : amax) if (!std::isnan(a) && (std::isnan(mn) || a < mn)) mn = a;
    ifp.push_back(mn);
    start += shift;
    finish = start + N - 1;
  }
  const long n = ifp.size();
  for (long k = 0; k + 3 < n; ++k)
    if (ifp[k + 1] < IFPthresh || ifp[k + 2] < IFPthresh) ifp[k] = 0;
  Ifp r{arma::vec(ifp), arma::vec(t_ifp), arma::vec()};
  if (with_peaks) {
    r.IFP_peaks.set_size(peak_idx.n_elem);
    if (!peak_idx.is_empty() && r.t_IFP.is_empty()) fail("no intra-frame periodicity frames for the power peaks (MATLAB: assignment error)");
    for (arma::uword k = 0; k < peak_idx.n_elem; ++k) {
      const double samp = std::round(t_pow(static_cast<arma::uword>(peak_idx(k)) - 1));
      double best = arma::datum::nan; arma::uword bi = 0;
      for (arma::uword j = 0; j < r.t_IFP.n_elem; ++j) {
        const double d = std::abs(r.t_IFP(j) - samp);
        if (!std::isnan(d) && (std::isnan(best) || d < best)) { best = d; bi = j; }
      }
      r.IFP_peaks(k) = r.IFP(bi);
    }
  }
  return r;
}

Ishi ishi_creak_detection(const arma::vec& x, double fs) {
  const double localpeak_thresh = 2, PwPthresh = 7, IFPthresh = 0.5, IPSthresh = 0.5;
  const double Tmax = 100 * (fs / 1000);
  const Ord o = buttord(arma::vec{100 / (fs / 2), 1500 / (fs / 2)}, arma::vec{50 / (fs / 2), 3000 / (fs / 2)}, 3, 40);
  const Ba h = butter(o.n, o.Wn, false);
  Ishi r;
  r.tabulated = is_tabulated(h);
  if (!x.is_finite()) fail("filtfilt: expected input signal to be finite");
  if (!x.is_empty() && x.n_elem <= 3 * (std::max(h.a.n_elem, h.b.n_elem) - 1))
    fail("filtfilt: data length must be greater than 3 times the filter order");
  const arma::vec x_filt = x.is_empty() ? arma::vec() : arma::vec(filtfilt(h.b, h.a, x));
  const double vlen = 4 * (fs / 1000), vshift = 2 * (fs / 1000);
  const long N = x_filt.n_elem;
  std::vector<double> p, t;
  double start = 1, finish = start + vlen - 1;
  while (finish <= N) {
    long s, f;
    colon_idx(start, finish, s, f);
    double sum = 0;
    for (long i = s; i <= f; ++i) sum += x_filt(i - 1) * x_filt(i - 1);
    p.push_back(sum / double(f - s + 1));
    t.push_back((start + finish) / 2);
    start += vshift;
    finish = start + vlen - 1;
  }
  r.t_pow = arma::vec(t);
  r.power_db.set_size(p.size());
  for (std::size_t i = 0; i < p.size(); ++i) r.power_db(i) = 20 * std::log10(p[i]);
  const Peaks pk = v_findpeaks(r.power_db, false, false, -1);
  const long np = r.power_db.n_elem;
  std::vector<double> pidx, ppow;
  for (arma::uword n = 0; n < pk.k.n_elem; ++n) {
    const long idx = static_cast<long>(pk.k(n)) + 1;
    const long s = idx - 3 > 0 ? idx - 3 : 1, f = idx + 3 <= np ? idx + 3 : np;
    if (pk.v(n) - localpeak_thresh < r.power_db(s - 1) || pk.v(n) - localpeak_thresh < r.power_db(f - 1)) continue;
    pidx.push_back(double(idx));
    ppow.push_back(pk.v(n));
  }
  double maxPow = arma::datum::nan;
  for (double v : ppow) if (!std::isnan(v) && (std::isnan(maxPow) || v > maxPow)) maxPow = v;
  std::vector<double> kidx, kpow;
  for (std::size_t i = 0; i < ppow.size(); ++i)
    if (!(ppow[i] < maxPow - 30)) { kidx.push_back(pidx[i]); kpow.push_back(ppow[i]); }
  r.peak_idx = arma::vec(kidx);
  r.peak_pow = arma::vec(kpow);
  const arma::uword P = r.peak_idx.n_elem;
  r.rise.zeros(P);
  r.fall.zeros(P);
  for (arma::uword n = 0; n < P; ++n) {
    const long idx = static_cast<long>(r.peak_idx(n));
    const long s = idx - 5 > 0 ? idx - 5 : 1, f = idx + 5 <= np ? idx + 5 : np;
    double rise = arma::datum::nan, fall = arma::datum::nan;
    for (long i = s; i <= idx - 1; ++i) { const double d = r.peak_pow(n) - r.power_db(i - 1); if (!std::isnan(d) && (std::isnan(rise) || d > rise)) rise = d; }
    for (long i = idx + 1; i <= f; ++i) { const double d = r.peak_pow(n) - r.power_db(i - 1); if (!std::isnan(d) && (std::isnan(fall) || d > fall)) fall = d; }
    if (s > idx - 1 || idx + 1 > f) fail("power peak at the end of the contour (MATLAB: empty assignment)");
    r.rise(n) = rise;
    r.fall(n) = fall;
  }
  arma::vec samp(P);
  for (arma::uword n = 0; n < P; ++n) samp(n) = std::round(r.t_pow(static_cast<arma::uword>(r.peak_idx(n)) - 1));
  const Ifp ifp = get_ifp(x_filt, fs, IFPthresh, r.t_pow, r.peak_idx, true);
  r.IFP = ifp.IFP;
  r.t_IFP = ifp.t_IFP;
  r.IPS.zeros(P);
  const double Nw = 15 * (fs / 1000), maxLags = 15 * (fs / 1000);
  const long half = static_cast<long>(std::round(Nw / 2));
  for (arma::uword n = 1; n < P; ++n) {
    if (samp(n) - samp(n - 1) > Tmax) { r.IPS(n) = 0; continue; }
    if (samp(n) + half > static_cast<double>(x.n_elem)) break;
    if (samp(n - 1) - half < 1 || samp(n) + half > static_cast<double>(N)) { r.IPS(n) = 0; continue; }
    const arma::vec cur = x_filt.subvec(long(samp(n)) - half - 1, long(samp(n)) + half - 1);
    const arma::vec prev = x_filt.subvec(long(samp(n - 1)) - half - 1, long(samp(n - 1)) + half - 1);
    const arma::vec rxx = xcorr(cur, prev, static_cast<int>(maxLags), true);
    double m = arma::datum::nan;
    for (double v : rxx) if (!std::isnan(v) && (std::isnan(m) || v > m)) m = v;
    r.IPS(n) = m;
  }
  (void)PwPthresh; (void)IPSthresh;
  for (double& v : r.IFP) { if (v < 0) v = 0; if (v > 1) v = 1; }
  return r;
}

IshiInter get_ishi_params_inter(const arma::vec& x, double fs) {
  const double maxLen = 35.0 / 1000 * fs;
  const arma::uword N = x.n_elem;
  IshiInter r{arma::vec(N, arma::fill::zeros), arma::vec(N, arma::fill::zeros), arma::vec(N, arma::fill::zeros),
              arma::vec(N, arma::fill::zeros), false};
  const Ishi d = ishi_creak_detection(x, fs);
  r.tabulated = d.tabulated;
  if (d.IFP.n_elem >= 3) {
    r.IFP = interp1(d.t_IFP, d.IFP, arma::regspace(1, N), Interp::linear, false, arma::datum::nan);
    r.IFP.replace(arma::datum::nan, 0);
  }
  if (d.rise.n_elem > 2) {
    arma::vec time(d.peak_idx.n_elem);
    for (arma::uword k = 0; k < time.n_elem; ++k) time(k) = std::round(d.t_pow(static_cast<arma::uword>(d.peak_idx(k)) - 1));
    for (arma::uword n = 1; n <= N; ++n) {
      double best = arma::datum::nan; arma::uword bi = 0;
      for (arma::uword k = 0; k < time.n_elem; ++k) {
        const double tc = time(k) < double(n) ? 0 : time(k);
        const double dist = std::abs(tc - double(n));
        if (!std::isnan(dist) && (std::isnan(best) || dist < best)) { best = dist; bi = k; }
      }
      if (best < maxLen) { r.rise(n - 1) = d.rise(bi); r.fall(n - 1) = d.fall(bi); r.IPS(n - 1) = d.IPS(bi); }
    }
  }
  return r;
}

}
