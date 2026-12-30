#include "alg_formant.h"
#include <algorithm>
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("formant: " + why); }
double mround(double v) { return std::round(v); }   // halves away from zero, as MATLAB

// formantPeakPick(chirpGroupDelay, 1): 1-based indices. The merge loop of the .m never fires with
// minPeakDist = 1 because the indices strictly increase, so it is left out.
std::vector<double> peak_pick(const arma::vec& d) {
  std::vector<double> idx;
  const long n = d.n_elem;
  for (long kk = 6; kk <= n - 6; ++kk) {
    const double c = d(kk - 1);
    auto at = [&](long j) { return d(kk - 1 + j); };
    if (c >= at(-1) && c >= at(1) && c >= at(-2) && c >= at(2) && c > at(-3) && c > at(3) && c > at(-4) && c > at(4) &&
        c > at(-5) && c > at(5))
      idx.push_back(double(kk));
  }
  return idx;
}
}

FormantTrack formant_cgdzp(const arma::vec& wave, double fs, double frameSize_ms, double frameShift_ms) {
  const int numFormants = 5;
  const long frameSize = long(mround(fs / 1000 * frameSize_ms));
  const long frameShift = long(mround(fs / 1000 * frameShift_ms));
  if (frameSize < 2 || frameShift < 1) fail("frame size and shift must be at least 2 and 1 samples");
  const int fsLR = 2048;
  const long viewRange = long(mround(fsLR / 3.2));
  const double Rfix = 1.12;
  const double maxFormantDelta = 250;
  const long N = wave.n_elem;
  const long numFrames = long(std::floor(double(N - frameSize) / double(frameShift)));
  FormantTrack out;
  if (numFrames <= 0) return out;   // MATLAB: empty
  out.t.set_size(numFrames);
  arma::mat P(numFrames, numFormants, arma::fill::zeros);
  const arma::vec blackWin = blackman(int(frameSize));

  for (long kk = 0; kk < numFrames; ++kk) {
    const arma::vec windowed = wave.subvec(kk * frameShift, kk * frameShift + frameSize - 1) % blackWin;
    const arma::vec dw = windowed.subvec(1, frameSize - 1) - windowed.subvec(0, frameSize - 2);
    const arma::cx_vec F = fft(dw, int(dw.n_elem));
    arma::cx_vec A(F.n_elem);
    for (arma::uword i = 0; i < F.n_elem; ++i) A(i) = cvp::cabs(F(i));
    const arma::cx_vec zi = ifft(A);
    arma::vec zeroPhase(zi.n_elem);
    for (arma::uword i = 0; i < zi.n_elem; ++i) zeroPhase(i) = zi(i).real();

    long numPeaks = 0;
    double R = Rfix;
    std::vector<double> peakIndex;
    while (numPeaks != numFormants && R > 1.01 && R < 1.25) {
      arma::vec e(zeroPhase.n_elem);
      for (arma::uword i = 0; i < e.n_elem; ++i) e(i) = zeroPhase(i) * cvp::exp(cvp::log(1 / R) * double(i));
      const arma::cx_vec ft = fft(e, fsLR);
      arma::vec ang(viewRange);
      for (long i = 0; i < viewRange; ++i) ang(i) = std::arg(ft(i));
      arma::vec cgd(viewRange - 1);
      for (long i = 0; i + 1 < viewRange; ++i) cgd(i) = -(ang(i + 1) - ang(i));
      peakIndex = peak_pick(cgd);
      numPeaks = long(peakIndex.size());
      if (numPeaks > numFormants && R >= Rfix) {
        R = R + 0.01;
        peakIndex.resize(numFormants);
      } else if (numPeaks < numFormants && R <= Rfix) {
        R = R - 0.01;
        peakIndex.resize(numFormants, 0.0);
      } else break;
    }
    peakIndex.resize(numFormants, 0.0);   // too many: first five; too few: zero-padded
    for (int m = 0; m < numFormants; ++m) P(kk, m) = peakIndex[m];
    out.t(kk) = mround((double(kk * frameShift + 1) + double(kk * frameShift + frameSize)) / 2) / fs;
  }
  for (arma::uword i = 0; i < P.n_elem; ++i) P(i) = mround(P(i) * fs / fsLR);

  // Discontinuity filter: cost of a peak is its distance to the closest peak in the neighbouring frames
  arma::mat cost(numFrames, numFormants, arma::fill::zeros);
  auto closest = [&](long row, double v) {
    double d = arma::datum::inf;
    for (int m = 0; m < numFormants; ++m) d = std::min(d, std::abs(P(row, m) - v));
    return d;
  };
  for (long kk = 2; kk <= numFrames - 3; ++kk)   // MATLAB 3:numFrames-2
    for (int m = 0; m < numFormants; ++m) {
      const double cur = P(kk, m);
      if (cur == 0) { cost(kk, m) = fs / 2; continue; }
      const double dPre = closest(kk - 1, cur), dPost = closest(kk + 1, cur), dPrePre = closest(kk - 2, cur),
                   dPostPost = closest(kk + 2, cur);
      cost(kk, m) = std::min({(dPre + dPost) / 2, dPre, dPost, (dPrePre + dPostPost) / 2, dPrePre, dPostPost});
    }
  for (arma::uword i = 0; i < P.n_elem; ++i)
    if (cost(i) > maxFormantDelta) P(i) = 0;

  // Fill zeros from the neighbouring frames (the previous row is already filled)
  for (long kk = 1; kk <= numFrames - 2; ++kk) {   // MATLAB 2:numFrames-1
    std::vector<double> nz;
    for (int m = 0; m < numFormants; ++m)
      if (P(kk, m) != 0) nz.push_back(P(kk, m));
    const long numZero = numFormants - long(nz.size());
    if (numZero == 0 || nz.empty()) continue;
    std::vector<double> pv;
    for (int m = 0; m < numFormants; ++m) { pv.push_back(P(kk - 1, m)); pv.push_back(P(kk + 1, m)); }
    std::sort(pv.begin(), pv.end());
    pv.erase(pv.begin(), std::find_if(pv.begin(), pv.end(), [](double v) { return v != 0; }));
    std::vector<double> cand;
    for (double v : pv) {
      double d = arma::datum::inf;
      for (double z : nz) d = std::min(d, std::abs(z - v));
      if (d > maxFormantDelta) cand.push_back(v);
    }
    const long lc = long(cand.size());
    std::vector<double> cur = nz;
    if (lc <= numZero) {
      cur.insert(cur.end(), cand.begin(), cand.end());
      cur.insert(cur.end(), numZero - lc, 0.0);
    } else if (numZero == 1) {
      long best = 0;   // sort(diff(cand)): first smallest
      for (long j = 1; j + 1 < lc; ++j)
        if (cand[j + 1] - cand[j] < cand[best + 1] - cand[best]) best = j;
      cur.push_back(cand[best]);
    } else {
      cur.insert(cur.end(), cand.begin(), cand.begin() + numZero);
    }
    std::sort(cur.begin(), cur.end());
    for (int m = 0; m < numFormants; ++m) P(kk, m) = cur[m];
  }
  out.peaks = P;
  return out;
}

}
