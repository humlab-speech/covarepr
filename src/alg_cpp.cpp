#include "alg_vq.h"
#include <cmath>

namespace cvp {

arma::mat cpp(const arma::vec& x_in, double fs, bool smooth, const std::string& norm) {
  // MATLAB: HPfilt_b = [1 - 0.97] is the scalar 0.03, not the pre-emphasis [1 -0.97] (QUIRKS.md)
  const double hp = 1 - 0.97;
  const long frameLength = std::lround(0.04 * fs);
  const long frameShift = std::lround((smooth ? 0.002 : 0.01) * fs);
  if (frameLength < 2 || frameShift < 1) throw std::invalid_argument("cpp: sampling rate too low");
  const long halfLen = std::lround(frameLength / 2.0);
  const long xLen = static_cast<long>(x_in.n_elem);
  const long frameLen = halfLen * 2 + 1;
  const long qlo = std::lround(fs / 500), qhi = std::lround(fs / 50);
  if (qlo < 1 || qhi > frameLen) throw std::invalid_argument("cpp: sampling rate unsupported");
  const arma::vec x = hp * x_in;
  std::vector<long> centres;
  for (long t = frameLength + 1; t <= xLen - frameLength; t += frameShift) centres.push_back(t);
  const arma::uword N = centres.size();
  const arma::vec win = hanning(static_cast<int>(frameLen));
  arma::mat Ceps(frameLen, N);
  for (arma::uword n = 0; n < N; ++n) {
    arma::vec frame = x.subvec(centres[n] - halfLen - 1, centres[n] + halfLen - 1) % win;
    arma::vec spec_db(frameLen);
    const arma::cx_vec F = fft(frame, static_cast<int>(frameLen));
    for (long k = 0; k < frameLen; ++k) {
      const double a = cvp::cabs(F(k));
      spec_db(k) = 10 * cvp::log10(a * a);
    }
    const arma::cx_vec C = fft(spec_db, static_cast<int>(frameLen));
    for (long k = 0; k < frameLen; ++k) {
      const double a = cvp::cabs(C(k));
      Ceps(k, n) = cvp::log(a * a);
    }
  }
  if (smooth && N > 0) {
    const arma::vec b = arma::vec(10, arma::fill::ones) / 10.0, one = {1.0};
    Ceps = filter(b, one, Ceps.t()).t();
    Ceps = filter(b, one, Ceps);
  }
  arma::mat out(N, 2);
  const arma::uword nq = qhi - qlo + 1;
  for (arma::uword n = 0; n < N; ++n) {
    double best = arma::datum::nan;
    arma::uword idx = 0;
    for (arma::uword q = 0; q < nq; ++q) {
      const double v = Ceps(qlo - 1 + q, n);
      if (!std::isnan(v) && (std::isnan(best) || v > best)) { best = v; idx = q; }
    }
    double cn = 0;
    if (norm == "line") {
      arma::vec qs(nq), ys(nq);
      for (arma::uword q = 0; q < nq; ++q) { qs(q) = static_cast<double>(qlo + q); ys(q) = Ceps(qlo - 1 + q, n); }
      const arma::vec p = polyfit(qs, ys, 1);
      cn = p(0) * qs(idx) + p(1);
    } else if (norm != "nonorm") {
      cn = cvp::sum(Ceps.colptr(n) + (qlo - 1), nq) / nq;   // mean(CepsLim, 1)
    }
    out(n, 0) = best - cn;
    out(n, 1) = static_cast<double>(centres[n]);
  }
  return out;
}

}
