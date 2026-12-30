#include "alg_core.h"
#include <vector>

namespace cvp {
namespace {
// Summation of residual harmonics: rows 1..f0max, those below f0min stay zero and can win
void srh(const arma::mat& spec, long f0min, long f0max, arma::vec& f0, arma::vec& value) {
  const long bins = spec.n_rows, harmonics = 5;
  if (f0max < 1 || (f0min <= f0max && f0min < 1))
    throw std::invalid_argument("pitch_srh: the F0 range must be positive");
  auto wrap_index = [bins](long i) { return ((i - 1) % bins + bins) % bins; };
  f0.set_size(spec.n_cols);
  value.set_size(spec.n_cols);
  arma::vec column(f0max);
  for (arma::uword n = 0; n < spec.n_cols; ++n) {
    column.zeros();
    const double* s = spec.colptr(n);
    for (long f = f0min; f <= f0max; ++f) {
      double plus = 0, minus = 0;
      for (long h = 1; h <= harmonics; ++h) plus += s[wrap_index(h * f)];
      for (long h = 1; h < harmonics; ++h) minus += s[wrap_index(std::lround((h + 0.5) * f))];
      column(f - 1) = plus - minus;
    }
    long best = -1;  // MATLAB's max skips NaN and keeps the first of equals
    for (long i = 0; i < f0max; ++i)
      if (!std::isnan(column(i)) && (best < 0 || column(i) > column(best))) best = i;
    f0(n) = (best < 0 ? 0 : best) + 1;
    value(n) = column(best < 0 ? 0 : best);
  }
}
}

Srh pitch_srh(const arma::vec& input, double fs, double f0min_in, double f0max_in, double hopsize) {
  if (!(fs >= 1000) || std::floor(fs) != fs) throw std::invalid_argument("pitch_srh: fs must be a whole number >= 1000");
  // candidates above fs only repeat (the harmonic indices wrap), and f0max sizes an allocation
  if (!(std::abs(f0min_in) <= 1e6) || !(std::abs(f0max_in) <= 1e6))
    throw std::invalid_argument("pitch_srh: f0min and f0max must be finite and at most 1e6 Hz");
  arma::vec wave = input;
  if (fs > 16000) {
    wave = resample(wave, 16000, std::int64_t(fs));
    fs = 16000;
  }
  long f0min = std::lround(f0min_in), f0max = std::lround(f0max_in);
  const long order = std::lround(3.0 / 4 * fs / 1000);
  const arma::vec res = lpcresidual(wave, std::lround(25.0 / 1000 * fs), std::lround(5.0 / 1000 * fs), order).res;
  const long length = wave.n_elem;
  long duration = std::lround(100.0 / 1000 * fs) - 2;
  duration = std::lround(duration / 2.0) * 2;
  const long shift = std::lround(hopsize / 1000 * fs), half = std::lround(duration / 2.0);
  if (shift < 1) throw std::invalid_argument("pitch_srh: hopsize is shorter than one sample");
  std::vector<double> centres;  // 1-based, as in the .m
  for (long t = half + 1; t <= length - half; t += shift) centres.push_back(t);
  const arma::uword N = centres.size(), bins = arma::uword(fs) / 2;
  const arma::vec window = blackman(duration);
  arma::mat spec(bins, N);
  for (arma::uword n = 0; n < N; ++n) {
    const long first = long(centres[n]) - half - 1;
    arma::vec frame = res.subvec(first, first + duration - 1) % window;
    frame -= arma::accu(frame) / duration;
    const arma::cx_vec Fm = fft(frame, int(fs));
    arma::vec magnitude(Fm.n_elem);
    for (arma::uword i = 0; i < Fm.n_elem; ++i) magnitude(i) = cvp::cabs(Fm(i));
    spec.col(n) = magnitude.head(bins);
    spec.col(n) /= std::sqrt(arma::accu(arma::square(spec.col(n))));
  }
  Srh out;
  bool unchanged = true;
  for (int iteration = 0; iteration < 2; ++iteration) {
    srh(spec, f0min, f0max, out.f0, out.srh);
    const arma::uvec strong = arma::find(out.srh > 0.1);
    if (!strong.is_empty()) {
      const double estimate = median(out.f0.elem(strong));
      if (std::lround(0.5 * estimate) > f0min) { f0min = std::lround(0.5 * estimate); unchanged = false; }
      if (std::lround(2 * estimate) < f0max) { f0max = std::lround(2 * estimate); unchanged = false; }
    }
    if (unchanged) break;
  }
  const double threshold = stddev(out.srh) > 0.05 ? 0.085 : 0.07;
  out.vuv.zeros(N);
  for (arma::uword n = 0; n < N; ++n)
    if (out.srh(n) > threshold) out.vuv(n) = 1;
  out.time = arma::vec(centres) / fs;
  return out;
}

}
