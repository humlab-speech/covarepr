#include "alg_core.h"

namespace cvp {

Polarity polarity_reskew(const arma::vec& s, double fs, bool use_maxlpresidual) {
  if (!(fs > 1000)) throw std::invalid_argument("polarity_reskew: fs must exceed 1000 Hz");
  const Ord o = ellipord(arma::vec{480 / (fs / 2)}, arma::vec{500 / (fs / 2)}, 3, 60);
  const Ba h = ellip(o.n, 3, 60, o.Wn, true);
  const arma::vec s_h = s.is_empty() ? s : arma::vec(filtfilt(h.b, h.a, s));
  const double L = 25.0 / 1000 * fs, shift = 5.0 / 1000 * fs, order = std::lround(fs / 1000) + 2;
  const double L_r = std::lround(L), shift_r = std::lround(shift);
  arma::vec res = lpc_residual_from(s, s_h, L_r, shift_r, order).res;
  arma::vec res2 = use_maxlpresidual ? maxlpresidual(s, fs, order) : lpcresidual(s, L_r, shift_r, order).res;
  res.replace(arma::datum::nan, 0);
  res2.replace(arma::datum::nan, 0);
  const double difference = skewness(res2) - skewness(res);
  const double polarity = std::isnan(difference) ? difference : double((difference > 0) - (difference < 0));
  return Polarity{polarity, is_tabulated(h)};
}

}
