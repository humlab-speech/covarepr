#include "alg_formant.h"
#include <cmath>
#include <complex>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("maximum_voiced_frequency: " + why); }
double mround(double v) { return std::round(v); }
const double pi = 3.14159265358979323846;

// 1-based indexing with MATLAB's bounds check
double at(const arma::vec& v, double i) {
  if (!(i >= 1 && i <= double(v.n_elem))) fail("index exceeds array bounds");
  return v(long(i) - 1);
}
// mean of v(a:b), a and b 1-based; empty range: NaN
double mean_range(const arma::vec& v, double a, double b, double* sum_out = nullptr) {
  double s = 0, n = 0;
  for (double i = a; i <= b; ++i) { s += at(v, i); n += 1; }
  if (sum_out) *sum_out = s;
  return n ? s / n : arma::datum::nan;
}
// first maximum, NaN ignored; all NaN: first
long argmax_real(const std::vector<double>& v) {
  long best = -1;
  for (long i = 0; i < long(v.size()); ++i) {
    if (std::isnan(v[i])) continue;
    if (best < 0 || v[i] > v[best]) best = i;
  }
  return best < 0 ? 0 : best;
}
// complex max: by magnitude, ties by angle
long argmax_cplx(const std::vector<std::complex<double>>& v) {
  long best = -1;
  for (long i = 0; i < long(v.size()); ++i) {
    if (std::isnan(v[i].real()) || std::isnan(v[i].imag())) continue;
    if (best < 0 || cvp::cabs(v[i]) > cvp::cabs(v[best]) || (cvp::cabs(v[i]) == cvp::cabs(v[best]) && std::arg(v[i]) > std::arg(v[best]))) best = i;
  }
  return best < 0 ? 0 : best;
}
std::complex<double> log10c(double x) {   // MATLAB log10: complex for negative input
  if (x >= 0 || std::isnan(x)) return cvp::log10(x);
  return std::complex<double>(cvp::log10(-x), pi / cvp::log(10.0));
}
double gaussmf(double x, double sigma, double c) {
  const double d = x - c;
  return (1 / (std::sqrt(2 * pi) * sigma)) * cvp::exp(-(d * d) / (2 * sigma * sigma));
}
double wrap_scalar(double p) {
  p = p - mround(p / 2 / pi) * 2 * pi;
  if (p > pi) p = p - 2 * pi; else if (p < -pi) p = p + 2 * pi;
  return p;
}
// TotProba(k) = prod_{k2<=k} P(k2) * prod_{k2>k} (1-P(k2)), multiplied in the order of the .m; returns Harm index
long decide(const std::vector<double>& P) {
  const long K = P.size();
  std::vector<double> tot(K);
  for (long k = 0; k < K; ++k) {
    double t = 1;
    for (long k2 = 0; k2 <= k; ++k2) t = t * P[k2];
    for (long k2 = k + 1; k2 < K; ++k2) t = t * (1 - P[k2]);
    tot[k] = t;
  }
  return argmax_real(tot);
}

std::vector<double> post_process(std::vector<double> fm) {
  const long n = fm.size();
  std::vector<char> zero(n);
  for (long i = 0; i < n; ++i) { zero[i] = fm[i] == 0; if (fm[i] > 0 && fm[i] < 1000) fm[i] = 1000; }
  std::vector<long> starts, stops;   // 1-based
  if (fm[0] > 0) starts.push_back(1);
  for (long k = 2; k <= n; ++k) {
    if (fm[k - 2] == 0 && fm[k - 1] > 0) starts.push_back(k);
    else if (fm[k - 2] > 0 && fm[k - 1] == 0) stops.push_back(k - 1);
  }
  if (starts.size() > stops.size()) stops.push_back(n);
  auto meanrun = [&](long a, long b) { double s = 0; for (long i = a; i <= b; ++i) s += fm[i - 1]; return s / double(b - a + 1); };
  for (size_t k = 0; k < starts.size(); ++k) {
    long a = std::max(1L, stops[k] - 6), b = std::min(n, stops[k] + 3);
    double m = meanrun(starts[k], stops[k]);
    for (long i = a; i <= b; ++i) fm[i - 1] = m;
    a = std::max(1L, starts[k] - 3); b = std::min(n, starts[k] + 6);
    m = meanrun(starts[k], stops[k]);
    for (long i = a; i <= b; ++i) fm[i - 1] = m;
  }
  arma::vec s = smooth(arma::vec(fm), 15);
  std::vector<double> out(n);
  for (long i = 0; i < n; ++i) {
    out[i] = s(i);
    if (out[i] > 0 && out[i] < 1000) out[i] = 1000;
    if (zero[i]) out[i] = 0;
  }
  return out;
}
}

Mvf maximum_voiced_frequency(const arma::vec& wave, double Fs, const arma::vec& f0, const arma::vec& t_s) {
  if (!(Fs >= 2) || Fs != std::floor(Fs)) fail("Fs must be a whole number of at least 2");
  const long N = wave.n_elem, H = long(Fs / 2), nfft = long(Fs);
  const long nt = t_s.n_elem;
  if (nt < 1) fail("no analysis instants");
  if (f0.n_elem < size_t(nt)) fail("f0 must have one value per analysis instant");
  std::vector<double> AS(nt, 0), IHPC(nt, 0), ICPC(nt, 0), ASIH(nt, 0), ASIHIC(nt, 0);

  auto spectrum = [&](double start, double stop, arma::vec& angle_unwrapped, arma::vec* mag_db) {
    if (start < 1) start = 1;
    if (stop > double(N)) stop = double(N);
    if (start > double(N) || stop < start) fail("analysis segment outside the signal");
    arma::vec seg = wave.subvec(long(start) - 1, long(stop) - 1);
    seg %= hanning(int(seg.n_elem));
    const arma::cx_vec S = fft(seg, int(nfft));
    arma::vec ang(H);
    for (long k = 0; k < H; ++k) ang(k) = std::arg(S(k));
    angle_unwrapped = unwrap(ang);
    if (mag_db) { mag_db->set_size(H); for (long k = 0; k < H; ++k) (*mag_db)(k) = 20 * cvp::log10(cvp::cabs(S(k))); }
  };

  for (long n = 0; n < nt; ++n) {
    if (!(f0(n) > 0)) continue;
    const double t = mround(t_s(n) * Fs) + 1;
    const double T0 = mround(Fs / f0(n));
    arma::vec Phi1, Phi2, Spec1_a;
    spectrum(t - 2 * T0, t + 2 * T0, Phi1, &Spec1_a);
    arma::vec GD1(H - 1);
    for (long k = 0; k + 1 < H; ++k) GD1(k) = -(Phi1(k + 1) - Phi1(k));
    spectrum(t - 1 * T0, t + 3 * T0, Phi2, nullptr);
    arma::vec DPhi(H);
    for (long k = 0; k < H; ++k) DPhi(k) = (Phi1(k) - Phi2(k)) + 2 * pi * double(k + 1) * T0 / Fs;

    double F0 = f0(n);
    std::vector<double> Harm, C1, C2, C3;
    double k = 1, MidF0 = mround(k * F0);
    while (MidF0 < (Fs / 2 - 2 * F0)) {
      MidF0 = mround(k * F0);
      long posi = 0;
      {
        std::vector<double> vec;
        for (double i = MidF0 - 10; i <= MidF0 + 10; ++i) vec.push_back(at(Spec1_a, i));
        posi = argmax_real(vec) + 1;
      }
      MidF0 = MidF0 - 10 + posi - 1;
      Harm.push_back(MidF0);
      F0 = MidF0 / k;
      std::vector<double> vecN;   // [Spec1_a(a:b)' Spec1_a(c:d)'], mean over the concatenation
      for (double i = MidF0 - mround(0.5 * F0); i <= MidF0 - mround(0.2 * F0); ++i) vecN.push_back(at(Spec1_a, i));
      for (double i = MidF0 + mround(0.2 * F0); i <= MidF0 + mround(0.5 * F0); ++i) vecN.push_back(at(Spec1_a, i));
      double sN = 0;
      for (double v : vecN) sN += v;
      const double LevelN = vecN.empty() ? arma::datum::nan : sN / double(vecN.size());
      const double LevelS = mean_range(Spec1_a, MidF0 - mround(0.2 * F0), MidF0 + mround(0.2 * F0));
      C1.push_back(LevelS - LevelN);
      if (k > 1) {
        const double h = Harm[size_t(k) - 1], hp = Harm[size_t(k) - 2];
        C2.push_back((at(GD1, h) - at(GD1, hp)) * (h - hp));
        C3.push_back(wrap_scalar(at(DPhi, h) - at(DPhi, hp)) * (h - hp));
      } else { C2.push_back(0); C3.push_back(0); }
      k = k + 1;
    }
    if (Harm.empty()) fail("no harmonics below fs/2");
    const long K = Harm.size();

    auto probs = [&](const std::vector<double>& C, double s1, double m1, double s2, double m2, bool alpha) {
      double A = 1;
      if (alpha) A = gaussmf(0, s1, m1) / (gaussmf(0, s1, m1) + gaussmf(0, s2, m2));
      std::vector<double> P(C.size());
      for (size_t i = 0; i < C.size(); ++i) {
        double p1 = gaussmf(C[i], s1, m1);
        const double p2 = gaussmf(C[i], s2, m2);
        p1 = alpha ? (1 / A) * p1 / (p1 + p2) : p1 / (p1 + p2);
        P[i] = p1;
      }
      return P;
    };
    const std::vector<double> P1 = probs(C1, 4, 9.61, 4.35, 1.75, false);
    const std::vector<double> P2 = probs(C2, 0.9, 0, 3.66, 0, true);
    const std::vector<double> P3 = probs(C3, 48.9, 0.72, 179.75, -1.54, true);

    AS[n] = Harm[decide(P1)];
    IHPC[n] = Harm[decide(P2)];
    {   // ICPC: sums of log10, complex when a probability exceeds 1
      std::vector<std::complex<double>> tot(K);
      for (long a = 0; a < K; ++a) {
        std::complex<double> t0 = 0.0;
        for (long b = 0; b <= a; ++b) t0 = t0 + log10c(P3[b]);
        for (long b = a + 1; b < K; ++b) t0 = t0 + log10c(1 - P3[b]);
        tot[a] = t0;
      }
      bool cplx = false;   // a real array is compared by value, a complex one by magnitude
      std::vector<double> re(K);
      for (long a = 0; a < K; ++a) { re[a] = tot[a].real(); cplx = cplx || tot[a].imag() != 0; }
      ICPC[n] = Harm[cplx ? argmax_cplx(tot) : argmax_real(re)];
    }
    std::vector<double> P12(K), P123(K);
    for (long i = 0; i < K; ++i) {
      P12[i] = (P1[i] * P2[i]) / ((P1[i] * P2[i]) + ((1 - P1[i]) * (1 - P2[i])));
      P123[i] = (P1[i] * P2[i] * P3[i]) / ((P1[i] * P2[i] * P3[i]) + ((1 - P1[i]) * (1 - P2[i]) * (1 - P3[i])));
    }
    ASIH[n] = Harm[decide(P12)];
    ASIHIC[n] = Harm[decide(P123)];
  }
  return {arma::vec(post_process(ASIH)), arma::vec(post_process(ASIHIC)), arma::vec(post_process(AS)),
          arma::vec(post_process(IHPC)), arma::vec(post_process(ICPC))};
}

}
