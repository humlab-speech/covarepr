// COVAREP algorithms, one per alg_<matlab_name>.cpp. Argument names follow the .m files.
#pragma once
#include "prim.h"

namespace cvp {

// MATLAB's max(abs(x)): NaN is ignored unless every value is NaN
inline double max_abs(const arma::vec& x) {
  double best = arma::datum::nan;
  for (double v : x)
    if (!std::isnan(v) && !(std::abs(v) <= best)) best = std::abs(v);
  return best;
}

// alg_lpcresidual
struct LpcResidual { arma::vec res; arma::mat coeff; };
LpcResidual lpcresidual(const arma::vec& x, double L, double shift, double order);

LpcResidual lpc_residual_from(const arma::vec& x, const arma::vec& analysis, double L, double shift, double order);

// alg_maxlpresidual
arma::vec maxlpresidual(const arma::vec& s, double fs, double order);

// alg_polarity_reskew
struct Polarity { double polarity; bool tabulated; };  // polarity: -1, 0, 1 or NaN
Polarity polarity_reskew(const arma::vec& s, double fs, bool use_maxlpresidual = false);

}
