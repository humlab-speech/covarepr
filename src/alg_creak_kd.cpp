#include "alg_creak.h"
#include "prim_math.h"
#include <cmath>
#include <numeric>

namespace cvp {
namespace {

[[noreturn]] void fail(const std::string& why) { creak_fail(why); }
// double rnd(double v) { return std::round(v); }

// first maximum of v(a..b) (1-based), NaN ignored; value NaN and relative index 1 when all NaN
void maxi(const arma::vec& v, long a, long b, double& m, long& i) {
  m = arma::datum::nan; i = 1;
  for (long k = a; k <= b; ++k)
    if (!std::isnan(v(k - 1)) && (std::isnan(m) || v(k - 1) > m)) { m = v(k - 1); i = k - a + 1; }
}

// get_zero_x_rate.m (zerocros 'b' inlined): rate per frame and the (quirk: next frame's) centre positions
void get_zero_x_rate(const arma::vec& x, double winLen, double shift, arma::vec& rate, arma::vec& pos) {
  std::vector<double> r, p;
  double start = 1, finish = start + winLen - 1;
  const long N = x.n_elem;
  while (finish <= N) {
    const long s = std::lround(start), f = std::lround(finish);
    if (s < 1) fail("index below 1 in the zero-crossing frames");
    long count = 0;
    for (long i = s; i < f; ++i) if ((x(i) >= 0) != (x(i - 1) >= 0)) ++count;
    r.push_back(double(count) / double(f - s + 1));
    start += shift;
    finish = start + winLen - 1;
    p.push_back((start + finish) / 2);
  }
  if (r.empty()) fail("signal shorter than the zero-crossing frame (MATLAB: output argument not assigned)");
  rate = arma::vec(r);
  pos = arma::vec(p);
}

struct Sil { arma::vec Es, ZC_ms, Xpos; };
// sil_unv_features.m with frame_len_ms = 32: log energy and zero-crossing rate
Sil sil_unv_features(const arma::vec& x, double fs) {
  const double frame_len = 32.0 / 1000 * fs, Shift = 5.0 / 1000 * fs;
  double Start = 1, Stop = Start + frame_len - 1;
  arma::vec zcs, xpos;
  get_zero_x_rate(x, frame_len, Shift, zcs, xpos);
  Sil r;
  r.Xpos = xpos;
  r.ZC_ms = zcs / 1000 * fs;
  const double N = x.n_elem;
  const double prealloc = std::floor((N - Stop + 1) / Shift) + 1;
  arma::vec Es(prealloc > 0 ? static_cast<arma::uword>(prealloc) : 0, arma::fill::zeros);
  const arma::vec win = hanning(static_cast<int>(std::lround(Stop - Start + 1)));   // MATLAB rounds a fractional length
  arma::uword ind = 0;
  while (Stop < N) {
    long s, f;
    colon_idx(Start, Stop, s, f);
    if (f - s + 1 != static_cast<long>(win.n_elem)) fail("frame and window lengths differ");
    double sum = 0;
    for (long i = s; i <= f; ++i) { const double v = x(i - 1) * win(i - s); sum += v * v; }
    if (ind >= Es.n_elem) fail("more energy frames than allocated");
    Es(ind++) = sum / double(win.n_elem);
    Start += Shift;
    Stop += Shift;
  }
  for (double& v : Es) v = std::log(v);
  r.Es = Es;
  return r;
}

// get_short_pow.m: third output, the smoothed power deviation contour interpolated to samples
arma::vec get_short_pow_inter(const arma::vec& x, double fs) {
  const double len = 4 * (fs / 1000), shift = 2 * (fs / 1000);
  const long N = x.n_elem;
  std::vector<double> p;
  double start = 1, finish = start + len - 1;
  while (finish <= N) {
    long s, f;
    colon_idx(start, finish, s, f);
    double sum = 0;
    for (long i = s; i <= f; ++i) sum += x(i - 1) * x(i - 1);
    p.push_back(sum / double(f - s + 1));
    start += shift;
    finish = start + len - 1;
  }
  arma::vec pow(p.size());
  for (std::size_t i = 0; i < p.size(); ++i) pow(i) = 20 * std::log10(p[i]);
  double mn = arma::datum::nan;
  bool any_inf = false;
  for (double v : pow) { if (std::isinf(v)) any_inf = true; else if (!std::isnan(v) && (std::isnan(mn) || v < mn)) mn = v; }
  if (any_inf) {
    bool any_finite = false;
    for (double v : pow) if (!std::isinf(v)) any_finite = true;
    if (!any_finite) fail("power contour is all zero or infinite (MATLAB: assignment error in get_short_pow)");
    for (double& v : pow) if (std::isinf(v)) v = mn;
  }
  arma::vec pstd(pow.n_elem, arma::fill::zeros);
  const long std_len = 16, L = pow.n_elem;
  for (long n = std_len + 1; n <= L - std_len; ++n) pstd(n - 1) = stddev(pow.subvec(n - std_len - 1, n + std_len - 1));
  pstd = arma::vec(medfilt1(pstd, 13));
  if (pstd.n_elem < 2) fail("fewer than two power frames (MATLAB: interp1 needs two points)");
  return interp1(linspace(1, double(N), static_cast<int>(pstd.n_elem)), pstd, arma::regspace(1, N), Interp::linear, false,
                 arma::datum::nan);
}

arma::vec resonate(const arma::vec& res, double Phi, double Rho) {
  return arma::vec(filter(arma::vec{1, 0, 0}, arma::vec{1, -2 * Rho * std::cos(Phi), Rho * Rho}, res));
}

// get_creak_h2h1.m
void get_creak_h2h1(const arma::vec& res, double fs, double F0mean, arma::vec& H2H1, arma::vec& f0out) {
  const double Stop0 = 50.0 / 1000 * fs, Hop = 10.0 / 1000 * fs;
  if (fs != std::floor(fs)) fail("fs must be a whole number of Hz (fft length)");
  const long L = std::lround(Stop0), N = res.n_elem;
  const arma::vec Win = hanning(static_cast<int>(L));
  const double mavg = (100.0 / 1000 * fs) / Hop;
  const double Phi = 2 * arma::datum::pi * 1 * F0mean / fs;
  arma::vec rep = resonate(res, Phi, 0.97);
  rep /= max_abs(rep);
  const arma::vec rep2 = resonate(res, Phi, 0.8);
  std::vector<double> f0v, delta;
  double Start = 1, Stop = Stop0;
  while (Stop < double(N)) {
    long s, f;
    colon_idx(Start, Stop, s, f);
    if (f - s + 1 != L) fail("frame and window lengths differ");
    arma::vec sig = rep2.subvec(s - 1, f - 1) % Win;
    arma::vec c = xcorr(sig, sig, -1, false);
    arma::vec corrs = c.subvec(L, c.n_elem - 1);                 // lags 1..L-1
    const double len = double(corrs.n_elem);
    for (arma::uword k = 0; k < corrs.n_elem; ++k) corrs(k) = corrs(k) * (len / (len - double(k)));
    arma::vec corrs2 = corrs;
    arma::uword k = 0;
    while (corrs2(k) > 0) { corrs2(k) = 0; ++k; if (k + 1 == corrs2.n_elem) break; }
    double mx; long posi;
    maxi(corrs2, 1, corrs2.n_elem, mx, posi);
    if (posi < 5) posi = 5;
    const double F0 = std::round(fs / double(posi));
    f0v.push_back(F0);
    sig = (rep.subvec(s - 1, f - 1) % Win) % Win;
    c = xcorr(sig, sig, -1, false);
    corrs = c.subvec(L, c.n_elem - 1);
    const arma::cx_vec spec = fft(corrs, static_cast<int>(fs));
    const long half = static_cast<long>(std::floor(fs / 2));
    arma::vec sp(half);
    double ss = 0;
    for (long i = 0; i < half; ++i) { sp(i) = std::abs(spec(i)); ss += sp(i) * sp(i); }
    sp /= std::sqrt(ss);
    for (double& v : sp) v = 20 * std::log10(v);
    const long i1 = static_cast<long>(F0), i2 = 2 * i1;
    if (i1 < 1 || i2 > half) fail("harmonic index outside the spectrum");
    delta.push_back(sp(i2 - 1) - sp(i1 - 1));
    Start += Hop;
    Stop += Hop;
  }
  if (delta.empty()) { H2H1.zeros(N); f0out.zeros(N); return; }
  const int span = static_cast<int>(mavg);
  arma::vec D = smooth(arma::vec(delta), span);
  arma::vec F = medfilt1(arma::vec(f0v), 7);
  F = smooth(F, span);
  if (D.n_elem < 2) fail("one frame only (MATLAB: interp1 needs two points)");
  H2H1 = interp1(linspace(1, double(N), static_cast<int>(D.n_elem)), D, arma::regspace(1, N), Interp::linear, false, arma::datum::nan);
  f0out = interp1(linspace(1, double(N), static_cast<int>(F.n_elem)), F, arma::regspace(1, N), Interp::linear, false, arma::datum::nan);
}

// get_res_peak_prom.m: returns peak_prom and peak_t
void get_res_peak_prom(const arma::vec& rep, double fs, double winLen, const arma::vec& x, const arma::vec& Es_in,
                       arma::vec& prom, arma::vec& tt) {
  const long N = x.n_elem, R = rep.n_elem;
  if (Es_in.n_elem < 2) fail("fewer than two energy frames (MATLAB: interp1 needs two points)");
  const arma::vec Es = interp1(linspace(1, double(N), static_cast<int>(Es_in.n_elem)), Es_in, arma::regspace(1, N),
                               Interp::linear, false, arma::datum::nan);
  const double ener_tol = 400.0 / 1000 * fs, ener_thresh = 4, winLenRem = winLen * 0.2, shift = 20.0 / 1000 * fs;
  std::vector<double> pp, pt;
  double start = 1, stop = start + winLen - 1;
  while (stop <= R) {
    long s, f;
    colon_idx(start, stop, s, f);
    pt.push_back(std::round((start + stop) / 2));
    double m; long maxIdx;
    {
      m = arma::datum::nan; maxIdx = 1;
      for (long k = s; k <= f; ++k) { const double a = std::abs(rep(k - 1)); if (!std::isnan(a) && (std::isnan(m) || a > m)) { m = a; maxIdx = k - s + 1; } }
    }
    const double half = std::round(winLen / 2);
    if (maxIdx + start - half < 1 || start + maxIdx + half > R) {
      pp.push_back(0);
    } else {
      const double start2 = maxIdx + start - half, stop2 = start + maxIdx + half;
      long s2, f2;
      colon_idx(start2, stop2, s2, f2);
      arma::vec frame2 = rep.subvec(s2 - 1, f2 - 1);
      m = arma::datum::nan; long mi = 1;
      for (arma::uword k = 0; k < frame2.n_elem; ++k) { const double a = std::abs(frame2(k)); if (!std::isnan(a) && (std::isnan(m) || a > m)) { m = a; mi = long(k) + 1; } }
      maxIdx = mi;
      if (frame2(maxIdx - 1) < 0) frame2 *= -1;
      const double midpoint = std::round(winLen / 2);
      double fm = arma::datum::nan;
      for (double v : frame2) if (!std::isnan(v) && (std::isnan(fm) || v > fm)) fm = v;
      frame2 /= fm;
      long za, zb;
      colon_idx(std::round(midpoint - winLenRem), std::round(midpoint + winLenRem), za, zb);
      if (zb > long(frame2.n_elem)) fail("zeroed region outside the frame (MATLAB: index out of bounds)");
      for (long k = za; k <= zb; ++k) frame2(k - 1) = 0;
      for (double& v : frame2) if (v < 0) v = 0;
      double fm2 = arma::datum::nan;
      for (double v : frame2) if (!std::isnan(v) && (std::isnan(fm2) || v > fm2)) fm2 = v;
      double prom_n = 1 - fm2;
      const double se = maxIdx + start - ener_tol < 1 ? 1 : maxIdx + start - ener_tol;
      const double ee = maxIdx + start + ener_tol > N ? double(N) : maxIdx + start + ener_tol;
      long a, b;
      colon_idx(se, ee, a, b);
      double max_ener = arma::datum::nan;
      for (long k = a; k <= b; ++k) if (!std::isnan(Es(k - 1)) && (std::isnan(max_ener) || Es(k - 1) > max_ener)) max_ener = Es(k - 1);
      const long at = scalar_idx(maxIdx + start, N);
      if (Es(at - 1) < max_ener - ener_thresh) prom_n = 0;
      pp.push_back(prom_n);
    }
    start += shift;
    stop = start + winLen - 1;
  }
  prom = medfilt1(arma::vec(pp), 5);
  tt = arma::vec(pt);
}

}  // namespace

KdFeatures get_kd_creak_features_impl(const arma::vec& x, double fs);

KdFeatures get_kd_creak_features(const arma::vec& x, double fs) {
  try {
    return get_kd_creak_features_impl(x, fs);
  } catch (const std::runtime_error&) {
    throw;                                       // already "creak: ..."
  } catch (const std::exception& e) {            // a primitive refused: MATLAB fails at the same point
    creak_fail(e.what());
  }
}

KdFeatures get_kd_creak_features_impl(const arma::vec& x, double fs) {
  const double F0min = 20, F0max = 500;
  const long N = x.n_elem;
  const double winShift = std::round(10.0 / 1000 * fs);
  const arma::vec res = lpcresidual(x, std::round(25.0 / 1000 * fs), std::round(5.0 / 1000 * fs), std::round(fs / 1000) + 2).res;
  const Srh srh = pitch_srh(x, fs, F0min, F0max, 10);
  std::vector<double> sel;
  for (arma::uword i = 0; i < srh.f0.n_elem; ++i)
    if (srh.vuv(i) == 1 && srh.f0(i) > F0min && srh.f0(i) < F0max) sel.push_back(srh.f0(i));
  const double F0mean = median(arma::vec(sel));
  std::vector<long> time;
  for (double t = winShift; t <= double(N); t += winShift) time.push_back(static_cast<long>(t));
  const Sil sil = sil_unv_features(x, fs);
  arma::vec ZC_inter = interp1(sil.Xpos, sil.ZC_ms, arma::regspace(1, N), Interp::linear, false, arma::datum::nan);
  double emax = arma::datum::nan;
  for (double v : sil.Es) if (!std::isnan(v) && (std::isnan(emax) || v > emax)) emax = v;
  const arma::vec ener_norm = sil.Es - emax;
  if (ener_norm.n_elem < 2) fail("fewer than two energy frames (MATLAB: interp1 needs two points)");
  const arma::vec Es_inter = interp1(linspace(1, double(N), static_cast<int>(ener_norm.n_elem)), ener_norm, arma::regspace(1, N),
                                     Interp::linear, false, arma::datum::nan);
  const arma::vec pow_std_inter = get_short_pow_inter(x, fs);
  arma::vec H2H1, F0_creak;
  get_creak_h2h1(res, fs, F0mean, H2H1, F0_creak);
  // res_peak.m
  double maxCreakF0 = 80;
  if (F0mean > 100) maxCreakF0 = 90;
  else if (F0mean < 100 && F0mean >= 85) maxCreakF0 = 65;
  else if (F0mean < 85) maxCreakF0 = 55;
  const double winLen = std::round(fs / maxCreakF0) * 2;
  const arma::vec rep = resonate(res, 2 * arma::datum::pi * 1 * F0mean / fs, 0.8);
  arma::vec prom, tt;
  get_res_peak_prom(rep, fs, winLen, x, sil.Es, prom, tt);
  arma::vec peak_inter(N, arma::fill::zeros);
  if (prom.n_elem > 1) peak_inter = interp1(tt, prom, arma::regspace(1, N), Interp::linear, false, arma::datum::nan);

  KdFeatures r;
  const arma::uword T = time.size();
  r.enerN.set_size(T); r.pow_std.set_size(T); r.H2H1.set_size(T); r.res_p.set_size(T); r.ZCR.set_size(T); r.creakF0.set_size(T);
  for (arma::uword i = 0; i < T; ++i) {
    const long t = time[i] - 1;
    r.enerN(i) = Es_inter(t);
    r.pow_std(i) = pow_std_inter(t);
    r.H2H1(i) = H2H1(t);
    r.res_p(i) = std::isnan(peak_inter(t)) ? 0 : peak_inter(t);
    r.ZCR(i) = std::isnan(ZC_inter(t)) ? 0 : ZC_inter(t);
    r.creakF0(i) = F0_creak(t);
  }
  r.F0mean = arma::vec(T, arma::fill::zeros) + F0mean;
  r.F0 = T < 2 ? arma::vec() : interp1(linspace(1, double(T), static_cast<int>(srh.f0.n_elem)), srh.f0, arma::regspace(1, T), Interp::linear, false, arma::datum::nan);
  return r;
}

}
