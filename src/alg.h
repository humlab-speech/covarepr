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

}
