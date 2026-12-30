#include "alg_vq.h"
#include "prim_math.h"
#include <cmath>

namespace cvp {
namespace {

void need(long i, arma::uword len) {
  if (i < 1 || i > static_cast<long>(len)) throw std::out_of_range("get_vq_params: glottal closure instant outside the signal");
}

// MATLAB's  v(PSP_fft_size) = 0  on a vector: pads with zeros, but only zeroes element 2048 of a longer one
arma::vec pad2048(arma::vec v) {
  if (v.n_elem < 2048) v.resize(2048); else v(2047) = 0;
  return v;
}

// psp_get_a: slope of the quadratic fit to the low-frequency spectrum, N grown until the fit error is 1 %
double psp_get_a(const arma::vec& X) {
  const double NE_min = 0.01;
  arma::vec X2 = X % X;
  auto k2 = [](long n) { return static_cast<double>((n - 1) * (n - 1)); };   // k2(n) = ((0:100).^2)(n), 1-based
  long N = 3;
  double k2_sum = 0, k4_sum = 0, X_k1_sum = 0, X_k1_k2_sum = 0, X2_k1_sum = 0;
  for (long n = 1; n <= N - 1; ++n) {
    k2_sum += k2(n); k4_sum += k2(n) * k2(n);
    X_k1_sum += X(n - 1); X_k1_k2_sum += X(n - 1) * k2(n); X2_k1_sum += X2(n - 1);
  }
  double a = 0;
  for (;;) {
    if (N > static_cast<long>(X.n_elem)) throw std::out_of_range("get_vq_params: PSP fit ran past the spectrum");
    k2_sum += k2(N);
    k4_sum += k2(N) * k2(N);
    X_k1_sum += X(N - 1);
    X_k1_k2_sum += X(N - 1) * k2(N);
    X2_k1_sum += X2(N - 1);
    a = (N * X_k1_k2_sum - X_k1_sum * k2_sum) / (N * k4_sum - k2_sum * k2_sum);
    arma::vec r(N);
    double sum = 0;
    for (long n = 1; n <= N; ++n) { r(n - 1) = X(n - 1) - a * k2(n); sum += r(n - 1); }
    const double b = (1.0 / N) * sum;
    double sq = 0;
    for (long n = 0; n < N; ++n) sq += (r(n) - b) * (r(n) - b);
    const double NE = sq / X2_k1_sum;
    if (NE < NE_min) ++N; else break;
  }
  return a;
}

// X = mag2db(abs(fft(seg))); keep bins with linspace(1, fs, length(X)) <= fs/2
arma::vec half_spectrum_db(const arma::vec& seg, double fs) {
  const arma::cx_vec F = fft(seg, static_cast<int>(seg.n_elem));
  arma::vec m(F.n_elem);
  for (arma::uword i = 0; i < m.n_elem; ++i) m(i) = cvp::cabs(F(i));
  const arma::vec X = mag2db(m);
  const arma::vec lin = linspace(1, fs, static_cast<int>(X.n_elem));
  std::vector<double> keep;
  for (arma::uword i = 0; i < X.n_elem; ++i) if (lin(i) <= fs / 2) keep.push_back(X(i));
  return arma::vec(keep);
}

}  // namespace

VqParams get_vq_params(const arma::vec& gf, const arma::vec& gfd, double fs, const arma::vec& gci_s) {
  if (!gci_s.is_finite()) throw std::invalid_argument("get_vq_params: GCI must be finite");
  if (fs != std::floor(fs) || fs < 1) throw std::invalid_argument("get_vq_params: fs must be a whole number of Hz");
  const arma::uword ng = gci_s.n_elem;
  if (ng == 1) throw std::invalid_argument("get_vq_params: at least two GCIs are needed (MATLAB: index exceeds array)");
  arma::vec G(ng);
  for (arma::uword k = 0; k < ng; ++k) G(k) = std::round(gci_s(k) * fs) + 1;
  const double F0min = 20, F0max = 500;
  const double glot_shift = std::round((0.5 / 1000) * fs);
  const double qoq_level = 0.5;
  const double T0_num = 3;
  const arma::uword min_harm_num = 5;
  const double HRF_freq_max = 5000;
  arma::vec NAQ(ng, arma::fill::zeros), QOQ(ng, arma::fill::zeros), H1H2(ng, arma::fill::zeros),
      HRF(ng, arma::fill::zeros), PSP(ng, arma::fill::zeros);
  for (arma::uword n = 0; n < ng; ++n) {
    double start, stop, T0;
    if (n == 0) { start = 1; stop = G(0); T0 = G(1) - G(0); }
    else { start = G(n - 1); stop = G(n); T0 = G(n) - G(n - 1); }
    const double F0 = fs / T0;
    if (!(std::isinf(F0) == 0 && T0 != 0 && F0 > F0min && F0 < F0max)) continue;
    need(static_cast<long>(start), gf.n_elem);
    need(static_cast<long>(stop), gf.n_elem);
    const long a = static_cast<long>(start), b = static_cast<long>(stop);
    arma::vec line(b - a + 1, arma::fill::zeros);
    if (a != b) {
      const arma::vec comb = {gf(a - 1), gf(b - 1)};
      line = interp1(linspace(1, static_cast<double>(b - a + 1), 2), comb, arma::regspace(1, b - a + 1),
                     Interp::linear, false, arma::datum::nan);
    }
    const arma::vec gf_seg = gf.subvec(a - 1, b - 1);
    const arma::vec comp = gf_seg - line;
    const double stop2 = stop + glot_shift <= static_cast<double>(gfd.n_elem) ? stop + glot_shift : stop;
    need(static_cast<long>(stop2), gfd.n_elem);
    double d_peak = 0;
    for (long i = a; i <= static_cast<long>(stop2); ++i) d_peak = std::max(d_peak, std::abs(gfd(i - 1)));
    // [f_ac, max_idx] = max(comp): first maximum, NaN ignored
    double f_ac = arma::datum::nan;
    long max_idx = 1;
    for (arma::uword i = 0; i < comp.n_elem; ++i)
      if (!std::isnan(comp(i)) && (std::isnan(f_ac) || comp(i) > f_ac)) { f_ac = comp(i); max_idx = static_cast<long>(i) + 1; }
    const double Amid = f_ac * qoq_level;
    long T1 = 0, T2 = 0;                                    // findAmid_t
    if (max_idx != 0) {
      long m = max_idx;
      while (comp(m - 1) > Amid && m > 3) --m;
      T1 = m;
      m = max_idx;
      while (comp(m - 1) > Amid && m < static_cast<long>(comp.n_elem) - 2) ++m;
      T2 = m;
    }
    NAQ(n) = (f_ac / d_peak) / T0;
    QOQ(n) = (T2 - T1) / (fs / F0);
    double f_start = G(n) - std::round((T0 * T0_num) / 2);
    if (!(f_start > 0)) f_start = 1;
    double f_stop = G(n) + std::round((T0 * T0_num) / 2);
    if (!(f_stop <= static_cast<double>(gfd.n_elem))) f_stop = static_cast<double>(gfd.n_elem);
    need(static_cast<long>(f_start), gfd.n_elem);
    need(static_cast<long>(f_stop), gfd.n_elem);
    arma::vec f_frame = gfd.subvec(static_cast<arma::uword>(f_start) - 1, static_cast<arma::uword>(f_stop) - 1);
    f_frame *= 32768.0;   // 2^15
    const arma::vec f_win = f_frame % hamming(static_cast<int>(f_frame.n_elem));
    const arma::cx_vec Fs = fft_real(f_win, static_cast<int>(fs));   // exact mirror symmetry: ties as MATLAB
    arma::vec mag(Fs.n_elem);
    for (arma::uword i = 0; i < mag.n_elem; ++i) mag(i) = cvp::cabs(Fs(i));
    const arma::vec f_spec = mag2db(mag);
    const Peaks pk = v_findpeaks(f_spec, false, false, F0 / 2);
    const double HRF_harm_num = std::floor(HRF_freq_max / F0);
    if (pk.k.n_elem >= min_harm_num) {
      std::vector<arma::uword> f0_idx;
      for (long h = 1; h <= static_cast<long>(HRF_harm_num); ++h) {
        double best = arma::datum::inf;
        arma::uword bi = 0;
        for (arma::uword j = 0; j < pk.k.n_elem; ++j) {
          const double d = std::abs((pk.k(j) + 1) - h * F0);
          if (d < best || (std::isnan(best) && !std::isnan(d))) { best = d; bi = j; }
        }
        f0_idx.push_back(bi);
      }
      H1H2(n) = pk.v(f0_idx[0]) - pk.v(f0_idx[1]);
      double sum = 0;
      for (std::size_t j = 1; j < f0_idx.size(); ++j) sum += pk.v(f0_idx[j]);
      HRF(n) = sum / pk.v(f0_idx[0]);
    }
    if (n > 0) {
      arma::vec seg = gf.subvec(a - 1, b - 1);
      seg -= seg.min();
      seg /= seg.max();
      const arma::vec X = half_spectrum_db(pad2048(seg), fs);
      const double pa = psp_get_a(X);
      const long len = static_cast<long>(std::round(fs / F0));
      arma::vec amax(len > 0 ? len : 0);
      amax.fill(1.0 / len);
      const arma::vec Xa = half_spectrum_db(pad2048(amax), fs);
      PSP(n) = pa / psp_get_a(Xa);
    }
  }
  auto pack = [&](const arma::vec& v) {
    arma::mat m(ng, 2);
    for (arma::uword i = 0; i < ng; ++i) { m(i, 0) = G(i) / fs; m(i, 1) = v(i); }
    return m;
  };
  return {pack(NAQ), pack(QOQ), pack(H1H2), pack(HRF), pack(PSP)};
}

}
