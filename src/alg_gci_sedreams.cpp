#include "alg_core.h"
#include <vector>

namespace cvp {
namespace {
// MATLAB's [~, i] = max(v): first maximum, NaN skipped, 0 if every value is NaN
long argmax(const arma::vec& v, long first, long last) {
  long best = -1;
  for (long i = first; i <= last; ++i)
    if (!std::isnan(v(i)) && (best < 0 || v(i) > v(best))) best = i;
  return best < 0 ? first : best;
}
[[noreturn]] void fail(const char* why) { throw std::invalid_argument(std::string("gci_sedreams: ") + why); }
}

Gci gci_sedreams(const arma::vec& input, double fs, double f0mean, double polarity, bool use_maxlpresidual) {
  if (!(fs > 100)) fail("fs must exceed 100 Hz");
  const arma::vec wave = polarity * input;
  const double order = std::lround(fs / 1000) + 2;
  arma::vec res = use_maxlpresidual
      ? maxlpresidual(wave, fs, order)
      : lpcresidual(wave, std::lround(25.0 / 1000 * fs), std::lround(5.0 / 1000 * fs), order).res;
  res.replace(arma::datum::nan, 0);

  const double period = std::round(fs / f0mean);
  if (!std::isfinite(period) || period < 0 || period > 1e7) fail("f0mean does not give a finite window length");
  const long halfL = std::lround((1.7 * period) / 2), length = wave.n_elem, width = 2 * halfL + 1;
  if (length < halfL || halfL < 1 || !length) fail("signal shorter than half the mean-based window");
  const arma::vec window = blackman(width);
  const arma::vec filtered = filter(window, arma::vec{double(width)}, wave);
  arma::vec mbs = filtered;
  for (long i = halfL; i < length - halfL; ++i) mbs(i) = filtered(i + halfL);
  for (long i = 0; i < halfL; ++i) mbs(i) = mbs(length - 1 - i) = 0;

  const Ord o = ellipord(arma::vec{50 / (fs / 2)}, arma::vec{30 / (fs / 2)}, 3, 60);
  const Ba h = ellip(o.n, 3, 60, o.Wn, true);
  if (length <= 3 * long(h.a.n_elem - 1)) fail("signal too short for the high-pass filter");
  mbs = arma::vec(filtfilt(h.b, h.a, mbs));
  mbs /= max_abs(mbs);

  const arma::uvec tops = findpeaks(mbs), bottoms = findpeaks(arma::vec(-mbs));
  long top0 = 0, top1 = tops.n_elem, low0 = 0, low1 = bottoms.n_elem;
  while (true) {  // while PotMaxis(1)<PotMinis(1), PotMaxis(1)=[]
    if (top0 >= top1 || low0 >= low1) fail("no usable peaks in the mean-based signal");
    if (tops(top0) >= bottoms(low0)) break;
    ++top0;
  }
  while (true) {  // while PotMinis(end)>PotMaxis(end), PotMinis(end)=[]
    if (low0 >= low1) fail("no usable peaks in the mean-based signal");
    if (bottoms(low1 - 1) <= tops(top1 - 1)) break;
    --low1;
  }
  const long minima = low1 - low0, maxima = top1 - top0;
  auto Mini = [&](long k) { return long(bottoms(low0 + k)) + 1; };  // 1-based
  auto Maxi = [&](long k) {
    if (k >= maxima) fail("fewer maxima than minima in the mean-based signal");
    return long(tops(top0 + k)) + 1;
  };

  res /= max_abs(res);
  std::vector<double> relative;
  long nearest = 0;
  for (long i = 0; i < length; ++i) {
    if (!(res(i) > 0.4)) continue;
    const long at = i + 1;
    // the minima are sorted: advance to the first of the closest ones
    while (nearest + 1 < minima && std::abs(Mini(nearest + 1) - at) < std::abs(Mini(nearest) - at)) ++nearest;
    const double span = Maxi(nearest) - Mini(nearest);
    relative.push_back((at - Mini(nearest)) / span);
  }
  const double ratio = relative.empty() ? 0.0 : median(arma::vec(relative));

  arma::vec gci(minima, arma::fill::zeros);  // unfilled entries end up as -1/fs
  long found = 0;
  for (long k = 0; k < minima; ++k) {
    const double span = Maxi(k) - Mini(k);
    long start = Mini(k) + std::lround((ratio - 0.35) * span);
    long stop = Mini(k) + std::lround((ratio + 0.35) * span);
    if (start < 1) start = 1;
    else if (start > length) break;
    if (stop > length) stop = length;
    if (stop > 1) {
      if (start > stop) fail("empty search interval");
      gci(found++) = argmax(res, start - 1, stop - 1) + 1;
    }
  }
  return Gci{(gci - 1) / fs, mbs, res, is_tabulated(h)};
}

}
