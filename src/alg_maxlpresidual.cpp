#include "alg_core.h"

namespace cvp {
namespace {
double gini(const arma::vec& v) {
  const arma::vec x = arma::sort(arma::vec(arma::abs(v)));
  const double total = arma::accu(x), N = x.n_elem;
  double S = 0;
  for (arma::uword k = 0; k < x.n_elem; ++k) S += x(k) / total * ((N - (k + 1) + 0.5) / N);
  return 1 - 2 * S;
}
}

arma::vec maxlpresidual(const arma::vec& s, double fs, double order_in) {
  const long L = std::lround(25.0 / 1000 * fs), shift = std::lround(10.0 / 1000 * fs);
  const long order = std::lround(order_in), len = s.n_elem;
  if (L < 1 || shift < 1 || order < 2 || order - 2 > L + 1)
    throw std::invalid_argument("maxlpresidual: need fs > 0 and 2 <= order <= L+3");
  const arma::vec win = hanning(L + 1), one{1.0};
  const double alphas[] = {-1.0, -0.7};
  arma::vec res(len, arma::fill::zeros);
  for (long start = 0; start + L < len; start += shift) {  // while stop <= length(s)
    const arma::vec frame = s.subvec(start, start + L);
    const arma::vec original = frame % win;
    arma::vec candidate[2];
    double value[2];
    for (int k = 0; k < 2; ++k) {
      const arma::vec shaped = filter(arma::vec{1.0, alphas[k]}, one, frame) % win;
      const arma::vec A = lpc(shaped, order - 2).a.row(0).t();
      const arma::vec anticausal = arma::reverse(arma::vec(filter(A, one, original)));
      const arma::vec A2 = lpc(anticausal, 2).a.row(0).t();
      arma::vec final_res = arma::reverse(arma::vec(filter(A2, one, anticausal)));
      final_res *= std::sqrt(arma::accu(arma::square(original)) / arma::accu(arma::square(final_res)));
      value[k] = gini(final_res);
      candidate[k] = final_res;
    }
    // MATLAB's max ignores NaN and picks the first of equal values
    const int best = value[1] > value[0] || (std::isnan(value[0]) && !std::isnan(value[1])) ? 1 : 0;
    res.subvec(start, start + L) += alphas[best] < -0.7 ? arma::vec(-candidate[best]) : candidate[best];
  }
  if (len) res /= max_abs(res);
  else res = arma::vec{0.0};  // as lpcresidual: 1-by-0 matrix division gives 0
  return res;
}

}
