// Rcpp bindings for the primitives. R functions return MATLAB (1-based) values.
// [[Rcpp::depends(RcppArmadillo)]]
#include "prim.h"

// [[Rcpp::export(cvp_net_sim_arrays)]]
arma::rowvec cvp_net_sim_arrays(const arma::mat& IW, const arma::mat& LW, const arma::vec& b1,
                                double b2, const arma::mat& X) {
  return cvp::net_sim(cvp::Net{IW, LW, b1, b2}, X);
}
