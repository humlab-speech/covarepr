// Rcpp bindings for prim_math. Index results are 1-based, as MATLAB's.
// [[Rcpp::depends(RcppArmadillo)]]
#include "prim_math.h"

// [[Rcpp::export]]
arma::vec cvp_conv(const arma::vec& a, const arma::vec& b) { return cvp::conv(a, b); }
// [[Rcpp::export]]
Rcpp::List cvp_unique(const arma::vec& x) {
  const cvp::Unique u = cvp::unique(x);
  return Rcpp::List::create(Rcpp::Named("c") = u.c, Rcpp::Named("ia") = arma::conv_to<arma::vec>::from(u.ia + 1));
}
// [[Rcpp::export]]
int cvp_nextpow2(double n) { return cvp::nextpow2(n); }
// [[Rcpp::export]]
arma::mat cvp_toeplitz(const arma::vec& r) { return cvp::toeplitz(r); }
// [[Rcpp::export]]
arma::cx_vec cvp_poly(const arma::cx_vec& roots) { return cvp::poly(roots); }
// [[Rcpp::export]]
double cvp_corrcoef2(const arma::vec& x, const arma::vec& y) { return cvp::corrcoef2(x, y); }
