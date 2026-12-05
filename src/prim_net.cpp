#include "prim.h"

namespace cvp {

arma::rowvec net_sim(const Net& net, const arma::mat& X) {
  if (X.n_rows != net.IW.n_cols)
    throw std::invalid_argument("net_sim: X has " + std::to_string(X.n_rows) +
                                " rows, expected " + std::to_string(net.IW.n_cols));
  arma::mat h = net.IW * X;
  h.each_col() += net.b1;
  h = 2.0 / (1.0 + arma::exp(-2.0 * h)) - 1.0;
  arma::rowvec y = net.LW * h + net.b2;
  return 1.0 / (1.0 + arma::exp(-y));
}

}
