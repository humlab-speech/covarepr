// Rcpp bindings for the algorithms
// [[Rcpp::depends(RcppArmadillo)]]
#include "alg.h"

// [[Rcpp::export]]
Rcpp::List cvp_lpcresidual(const arma::vec& x, double L, double shift, double order) {
  const cvp::LpcResidual r = cvp::lpcresidual(x, L, shift, order);
  return Rcpp::List::create(Rcpp::Named("res") = r.res, Rcpp::Named("LPCcoeff") = r.coeff);
}
