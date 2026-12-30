#include "alg_formant.h"
#include "prim_math.h"
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("complex_cepstrum: " + why); }
double mround(double v) { return std::round(v); }
// MATLAB max: NaN ignored unless all NaN
double nanmax(const arma::vec& x) {
  double m = arma::datum::nan;
  for (double v : x) if (!std::isnan(v) && !(v <= m)) m = v;
  return m;
}

arma::vec inverse_cc(const arma::vec& xhat) {
  const int n = int(xhat.n_elem);
  const arma::cx_vec half = fft_real(xhat, n);   // lower half kept
  arma::cx_vec h(n);
  for (int k = 0; k < n; ++k) {
    const std::complex<double> v = k < int(half.n_elem) ? half(k) : std::conj(half(n - k));
    h(k) = cvp::exp(v);
  }
  const arma::cx_vec x = ifft(h);
  arma::vec r(n);
  for (int k = 0; k < n; ++k) r(k) = x(k).real();
  return r;
}

arma::vec complex_cepstrum_of(const arma::vec& x) {
  const int n = 2048;
  const arma::cx_vec half = fft_real(x, n);
  arma::vec ang(n), mag(n);
  for (int k = 0; k < n; ++k) {
    const std::complex<double> v = k < int(half.n_elem) ? half(k) : std::conj(half(n - k));
    ang(k) = cvp::arg(v);
    mag(k) = cvp::cabs(v);
  }
  arma::vec y = unwrap(ang);
  const int nh = (n + 1) / 2;                      // fix((n+1)/2)
  const double slope = y(nh);                      // y(nh+1) in MATLAB
  for (int k = 0; k < n; ++k) y(k) = y(k) - slope * double(k) / double(nh);
  arma::cx_vec logh(n);
  for (int k = 0; k < n; ++k) logh(k) = std::complex<double>(cvp::log(mag(k)), y(k));
  const arma::cx_vec c = ifft(logh);
  arma::vec xhat(n);
  for (int k = 0; k < n; ++k) xhat(k) = c(k).real();
  return xhat;
}
}

GlottalSourceEst complex_cepstrum(const arma::vec& wave, double fs, const arma::vec& gci_s, const arma::vec& f0,
                                  const arma::vec& vuv) {
  const long N = wave.n_elem;
  const long hop = long(mround(10.0 / 1000 * fs));
  const long K = vuv.n_elem;
  if (f0.n_elem < size_t(K)) fail("f0 must have one value per voicing decision");
  const long len = std::max(N, K * hop);
  arma::vec vuv2(len, arma::fill::zeros), f02(len, arma::fill::zeros);
  for (long k = 0; k < K; ++k)
    for (long i = k * hop; i < (k + 1) * hop; ++i) { vuv2(i) = vuv(k); f02(i) = f0(k); }

  std::vector<long> gcis;
  for (arma::uword i = 0; i < gci_s.n_elem; ++i) {
    const double g = mround(gci_s(i) * fs + 1);
    if (!(g >= 1 && g <= double(len))) fail("gci outside the signal");
    if (vuv2(long(g) - 1) != 0) gcis.push_back(long(g));
  }

  arma::vec source(N, arma::fill::zeros);
  const double Wp = 4000 / (fs / 2), Ws = 4100 / (fs / 2);
  Ord o;
  try { o = ellipord(arma::vec{Wp}, arma::vec{Ws}, 3, 60); } catch (const std::exception& e) { fail(e.what()); }
  const Ba f = ellip(o.n, 3, 60, o.Wn, false);
  const bool tab = is_tabulated(f);

  for (long g : gcis) {
    const double T0 = mround(fs / f02(g - 1));
    const double r = mround(0.9 * T0);
    if (!std::isfinite(r) || g - r < 1 || g + r > N) fail("analysis segment outside the signal");
    const long a = g - long(r), b = g + long(r), L = b - a + 1;
    arma::vec Seg = wave.subvec(a - 1, b - 1) % blackman(int(L));

    const arma::vec xhat = complex_cepstrum_of(Seg);
    const long M = long(xhat.n_elem);
    const long hl = long(mround(double(L) / 2));
    arma::vec anti = xhat, causal = xhat;
    for (long k = 1; k < long(mround(double(M) / 2)); ++k) anti(k) = 0;
    anti(0) /= 2;
    for (long k = long(mround(double(M) / 2)); k < M; ++k) causal(k) = 0;
    causal(0) /= 2;
    arma::vec minP = inverse_cc(causal), maxP = inverse_cc(anti);
    maxP = maxP.subvec(1, M - 1) - maxP.subvec(0, M - 2);   // diff
    minP = arma::cumsum(minP);                               // filter([1 0],[1 -1],.)
    maxP = maxP.subvec(maxP.n_elem - hl, maxP.n_elem - 1);
    if (nanmax(maxP) > nanmax(-maxP)) maxP = -maxP;
    if (L - long(maxP.n_elem) < 0) fail("analysis segment too short");
    maxP /= max_abs(maxP);

    arma::vec sig;
    try { sig = arma::vec(filtfilt(f.b, f.a, maxP)); } catch (const std::exception& e) { fail(e.what()); }
    const double m1 = nanmax(sig), m2 = std::abs(-nanmax(-sig));
    double msig;
    if (m1 > m2) { sig = -sig; msig = m1; } else msig = m2;
    sig /= msig;

    sig *= std::sqrt(arma::accu(arma::square(Seg)) / arma::accu(arma::square(sig)));
    const long first = g - long(sig.n_elem) + 1;
    if (first < 1) fail("analysis segment outside the signal");
    for (arma::uword k = 0; k < sig.n_elem; ++k) source(first - 1 + k) += sig(k);
  }
  return {source, tab};
}

}
