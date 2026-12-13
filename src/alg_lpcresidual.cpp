#include "alg_core.h"
#include <algorithm>
#include <vector>

namespace cvp {

// Frames of x are inverse filtered with coefficients estimated on `analysis` (polarity_reskew.m
// does this with a high-passed copy; lpcresidual.m uses x for both)
LpcResidual lpc_residual_from(const arma::vec& x, const arma::vec& analysis, double L_in, double shift_in,
                              double order_in) {
  const long L = std::lround(L_in), shift = std::lround(shift_in), order = std::lround(order_in);
  const long len = x.n_elem;
  if (L < 1 || shift < 1 || order < 0 || order > L + 1)
    throw std::invalid_argument("lpcresidual: need L >= 1, shift >= 1 and 0 <= order <= L+1");
  arma::vec res(len, arma::fill::zeros);
  std::vector<arma::vec> coeff;
  const arma::vec win = hanning(L + 1);
  for (long start = 0; start + L + 1 < len; start += shift) {  // while stop < length(x)
    const arma::vec segment = x.subvec(start, start + L) % win;
    const arma::rowvec A = lpc(arma::vec(analysis.subvec(start, start + L) % win), order).a.row(0);
    coeff.push_back(A.t());
    arma::vec inv = filter(A.t(), arma::vec{1.0}, segment);
    inv *= std::sqrt(arma::accu(arma::square(segment)) / arma::accu(arma::square(inv)));
    res.subvec(start, start + L) += inv;
  }
  // empty input: MATLAB's res/max(abs(res)) is a matrix division of two 1-by-0 arrays, giving 0
  if (len) res /= max_abs(res);
  else res = arma::vec{0.0};
  const long columns = std::max<long>(std::lround(double(len) / shift), coeff.size());
  arma::mat all(order + 1, columns, arma::fill::zeros);
  for (std::size_t i = 0; i < coeff.size(); ++i) all.col(i) = coeff[i];
  return LpcResidual{res, all};
}

LpcResidual lpcresidual(const arma::vec& x, double L, double shift, double order) {
  return lpc_residual_from(x, x, L, shift, order);
}

}
