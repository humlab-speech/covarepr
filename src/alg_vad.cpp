#include "alg_vad.h"
#include "pocketfft_hdronly.h"
#include <cmath>
#include <string>
#include <vector>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("vad: " + why); }
}

arma::cx_mat hspec2spec(const arma::cx_mat& hS, bool has_nyquist) {
  const arma::uword n = hS.n_cols;
  const arma::uword tail = has_nyquist ? (n >= 2 ? n - 2 : 0) : (n >= 1 ? n - 1 : 0);   // conj(hS(:, end-1:-1:2)) or (end:-1:2)
  arma::cx_mat S(hS.n_rows, n + tail);
  S.cols(0, n - 1) = hS;
  for (arma::uword k = 0; k < tail; ++k) S.col(n + k) = arma::conj(hS.col((has_nyquist ? n - 2 : n - 1) - k));
  return S;
}

namespace {
arma::vec mel_grid(double fs, long dftlen, arma::vec& freqlin) {
  freqlin.set_size(dftlen / 2 + 1);
  for (long k = 0; k <= dftlen / 2; ++k) freqlin(k) = (double(k) * fs) / double(dftlen);
  const arma::vec w = frq2mel(freqlin);
  const double w_half = frq2mel(arma::vec{0.5 * fs})(0);
  arma::vec freqmel(freqlin.n_elem);
  for (arma::uword k = 0; k < freqmel.n_elem; ++k) freqmel(k) = ((0.5 * fs) * w(k)) / w_half;
  return freqmel;
}
}

// One spectrum per column. The mel grid and the FFT plan are shared; the transform is the complex one
// ifft_symmetric uses (same plan, same scaling), so each column matches the single-spectrum result exactly.
arma::mat hspec2fwcep(const arma::cx_mat& C, double fs, long order, int threads) {
  const long n = C.n_rows;
  if (n < 3) fail("spectrum too short");
  const long dftlen = (n - 1) * 2;
  if (order < 0) order = dftlen / 2;
  if (order + 1 > dftlen) fail("order exceeds the cepstrum length");
  arma::vec freqlin;
  const arma::vec freqmel = mel_grid(fs, dftlen, freqlin);
  const pocketfft::detail::pocketfft_c<double> plan(dftlen);
  arma::mat out(order + 1, C.n_cols);
  bool failed = false;
  std::string error;
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (threads > 1 && C.n_cols > 1)
#endif
  for (arma::uword j = 0; j < C.n_cols; ++j) {
    try {
      arma::vec mag(n);
      for (long k = 0; k < n; ++k) mag(k) = cvp::cabs(C(k, j));
      arma::vec env = interp1q(freqmel, mag, freqlin);
      if (std::isnan(env(n - 1))) env(n - 1) = env(n - 2);
      // ifft(wrap, 'symmetric') of the real, even log spectrum
      std::vector<pocketfft::detail::cmplx<double>> h(dftlen);
      for (long k = 0; k < n; ++k) h[k] = {cvp::log(std::abs(env(k))), 0.0};
      for (long k = 1; k < n - 1; ++k) h[dftlen - k] = h[k];
      plan.exec(h.data(), 1.0 / double(dftlen), false);
      out(0, j) = h[0].r;
      for (long k = 1; k <= order; ++k) out(k, j) = 2 * h[k].r;
    } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical
#endif
      if (!failed) { failed = true; error = e.what(); }
    }
  }
  if (failed) throw std::runtime_error(error);
  return out;
}

arma::vec hspec2fwcep(const arma::cx_vec& C, double fs, long order) {
  return hspec2fwcep(arma::cx_mat(C), fs, order, 1).col(0);
}

arma::vec fwcep2hspec(const arma::vec& fwcep, double fs, long dftlen) {
  if (dftlen < 2 || dftlen % 2) fail("dftlen must be even");
  arma::vec freqlin;
  const arma::vec freqmel = mel_grid(fs, dftlen, freqlin);
  const arma::cx_vec F = fft(fwcep, static_cast<int>(dftlen));
  arma::vec mag(dftlen / 2 + 1);
  for (long k = 0; k <= dftlen / 2; ++k) mag(k) = cvp::cabs(cvp::exp(F(k)));
  return interp1q(freqlin, mag, freqmel);
}

VadSrh vad_srh(const arma::vec& res_in, double Fs, double F0min_hz, double F0max_hz) {
  arma::vec sig = res_in;
  if (Fs > 16000) {
    if (Fs != std::floor(Fs)) fail("fs must be a whole number of Hz to resample");
    sig = resample(sig, 16000, static_cast<std::int64_t>(Fs));
    Fs = 16000;
  }
  const double Nfft = 4096;
  const long F0min = std::lround(F0min_hz / Fs * Nfft), F0max = std::lround(F0max_hz / Fs * Nfft);
  if (F0max < 1) fail("F0max too low");
  long start = 1, stop = std::lround(100.0 / 1000 * Fs);
  const long shift = std::lround(10.0 / 1000 * Fs);
  if (stop < 1 || shift < 1) fail("sampling rate too low");
  const long N = sig.n_elem;
  const arma::vec win = blackman(static_cast<int>(stop - start + 1));
  std::vector<double> v1, v2;
  while (stop <= N) {
    arma::vec seg = sig.subvec(start - 1, stop - 1) % win;
    seg -= arma::mean(seg);
    const arma::cx_vec F = fft(seg, 4096);
    arma::vec spec(2048), spec2(2048);
    double ss = 0;
    for (int k = 0; k < 2048; ++k) { spec(k) = cvp::cabs(F(k)); ss += spec(k) * spec(k); }
    spec2 = spec / std::sqrt(ss);
    auto S = [](const arma::vec& s, long i) {   // 1-based, errors like MATLAB indexing
      if (i < 1 || i > static_cast<long>(s.n_elem)) fail("harmonic index outside the spectrum");
      return s(i - 1);
    };
    arma::vec srh(F0max, arma::fill::zeros), srh2(F0max, arma::fill::zeros);
    for (long f = F0min; f <= F0max; ++f) {
      if (f < 1) fail("F0min bin below 1");
      auto sh = [&](const arma::vec& s) {
        return (S(s, f) + S(s, 2 * f) + S(s, 3 * f) + S(s, 4 * f) + S(s, 5 * f)) -
               (S(s, std::lround(1.5 * f)) + S(s, std::lround(2.5 * f)) + S(s, std::lround(3.5 * f)) + S(s, std::lround(4.5 * f)));
      };
      srh(f - 1) = sh(spec);
      srh2(f - 1) = sh(spec2);
    }
    auto mx = [](const arma::vec& s) { double m = arma::datum::nan; for (double v : s) if (!std::isnan(v) && (std::isnan(m) || v > m)) m = v; return m; };
    v2.push_back(mx(srh));
    v1.push_back(mx(srh2));
    start += shift;
    stop += shift;
  }
  auto pad = [](const std::vector<double>& v) {
    arma::vec o(v.size() + 10, arma::fill::zeros);
    for (std::size_t i = 0; i < v.size(); ++i) o(5 + i) = v[i];
    return o;
  };
  return {pad(v1), pad(v2)};
}

arma::mat vad_mfcc(const arma::vec& wave_in, double Fs) {
  const double Nfft = 1024;
  long Start = 1, Stop = std::lround(30.0 / 1000 * Fs);
  const long Shift = std::lround(10.0 / 1000 * Fs);
  if (Stop < 1 || Shift < 1) fail("sampling rate too low");
  const arma::vec win = blackman(static_cast<int>(Stop));
  const arma::vec wave = arma::vec(filter(arma::vec{1, -0.97}, arma::vec{1.0}, wave_in));
  std::vector<arma::vec> rows;
  while (Stop < static_cast<long>(wave.n_elem)) {
    const arma::vec seg = wave.subvec(Start - 1, Stop - 1) % win;
    const arma::cx_vec F = fft(seg, static_cast<int>(Nfft));
    rows.push_back(hspec2fwcep(F.head(513), Fs, 12));
    Start += Shift;
    Stop += Shift;
  }
  if (rows.empty()) fail("signal shorter than one 30 ms frame (MATLAB: undefined variable MFCC)");
  arma::mat M(13, rows.size());
  for (std::size_t i = 0; i < rows.size(); ++i) M.col(i) = rows[i];
  for (arma::uword k = 0; k < 13; ++k) M.row(k) -= arma::mean(M.row(k));
  return M;
}

}
