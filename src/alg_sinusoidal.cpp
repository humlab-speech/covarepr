#include "alg_sinusoidal.h"
#include <cmath>
#include <complex>

namespace cvp {

double mainlobebw(const arma::vec& win, double fs) {
  const long winlen = static_cast<long>(win.n_elem);
  if (winlen < 2) throw std::invalid_argument("mainlobebw: the window needs at least two samples");
  const long dftlen = 1L << (static_cast<long>(std::ceil(std::log2(static_cast<double>(winlen)))) + 2);
  arma::cx_vec W = arma::fft(arma::cx_vec(arma::join_cols(win, arma::zeros(dftlen - winlen)), arma::zeros(dftlen)));
  W %= delay2spec((winlen - 1) / 2.0, dftlen);
  long B1 = -1;   // first 1-based bin with a negative real part, minus 2 (MATLAB: empty -> fminbnd fails)
  for (long k = 0; k < dftlen; ++k)
    if (W(k).real() != std::abs(W(k).real())) { B1 = k + 1 - 2; break; }
  if (B1 == -1 && W(0).real() == std::abs(W(0).real())) {
    bool any = false;
    for (long k = 0; k < dftlen && !any; ++k) any = W(k).real() != std::abs(W(k).real());
    if (!any) throw std::runtime_error("mainlobebw: the window spectrum never goes negative");
  }
  const arma::vec mag = -arma::abs(W.head(dftlen / 2));
  const Peaks pk = v_findpeaks(mag, false, false, -1);
  if (pk.k.n_elem == 0) throw std::runtime_error("mainlobebw: no peak in the window spectrum");
  const double B2 = pk.k(0);                               // 0-based index = MATLAB's B2(1) - 1
  const double B0 = std::min(static_cast<double>(B1), B2);
  const arma::vec n = arma::regspace(-(winlen - 1) / 2.0, (winlen - 1) / 2.0);
  auto fourierconv = [&](double k) {
    std::complex<double> e = 0;
    for (long i = 0; i < winlen; ++i)
      e += win(i) * std::exp(std::complex<double>(0, -2 * M_PI * k / dftlen * n(i)));
    return std::abs(e.real());
  };
  const Min m = fminbnd(fourierconv, B0 - 1, B0 + 1, 0.01 / fs, 500);
  if (m.exitflag < 0) throw std::runtime_error("mainlobebw: cannot find the bandwidth of this window");
  return 2 * fs * m.x / dftlen;
}

}
