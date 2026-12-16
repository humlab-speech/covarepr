#include "alg_vq.h"
#include <array>
#include <cmath>
#include <vector>

namespace cvp {

arma::mat peakslope(const arma::vec& s, double fs, int threads) {
  const long frameLen = std::lround((40.0 / 1000.0) * fs);
  const long frameShift = std::lround((10.0 / 1000.0) * fs);
  if (frameLen < 1 || frameShift < 1) throw std::invalid_argument("peakslope: sampling rate too low");
  const arma::vec scales = arma::regspace(0, 6);
  arma::mat y(scales.n_elem, s.n_elem, arma::fill::zeros);
  for (arma::uword n = 0; n < scales.n_elem; ++n) {
    const arma::vec yi = do_daless_filt(s, daless_mw(scales, static_cast<int>(n) + 1, fs), threads);
    if (!yi.is_empty()) y.row(n) = yi.t();
  }
  const long N = static_cast<long>(s.n_elem);
  std::vector<std::array<double, 2>> rows;
  arma::vec t = arma::regspace(1, scales.n_elem);
  for (long start = 1, finish = frameLen; finish <= N; start += frameShift, finish = start + frameLen - 1) {
    arma::vec maxima(scales.n_elem);
    for (arma::uword k = 0; k < scales.n_elem; ++k) {
      double m = 0;
      for (long c = start - 1; c < finish; ++c) m = std::max(m, std::abs(y(k, c)));
      maxima(scales.n_elem - 1 - k) = std::log10(m);   // reversed to follow frequency order
    }
    double slope = arma::datum::nan;
    if (maxima.is_finite()) slope = polyfit(t, maxima, 1)(0);
    if (std::isnan(slope)) slope = 0;
    rows.push_back({(std::round((start + finish) / 2.0) - 1) / fs, slope});
  }
  arma::mat PS(rows.size(), 2);
  for (std::size_t r = 0; r < rows.size(); ++r) { PS(r, 0) = rows[r][0]; PS(r, 1) = rows[r][1]; }
  return PS;
}

}
