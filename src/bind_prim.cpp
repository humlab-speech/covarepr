// Rcpp bindings for the primitives. R functions return MATLAB (1-based) values.
// [[Rcpp::depends(RcppArmadillo)]]
#include "prim.h"

// [[Rcpp::export(cvp_net_sim_arrays)]]
arma::rowvec cvp_net_sim_arrays(const arma::mat& IW, const arma::mat& LW, const arma::vec& b1,
                                double b2, const arma::mat& X) {
  return cvp::net_sim(cvp::Net{IW, LW, b1, b2}, X);
}

// [[Rcpp::export]]
double cvp_median(const arma::vec& x) { return cvp::median(x); }
// [[Rcpp::export]]
double cvp_std(const arma::vec& x) { return cvp::stddev(x); }
// [[Rcpp::export]]
double cvp_skewness(const arma::vec& x) { return cvp::skewness(x); }
// [[Rcpp::export]]
arma::vec cvp_unwrap(const arma::vec& x) { return cvp::unwrap(x); }
// [[Rcpp::export]]
arma::vec cvp_wrap(const arma::vec& x) { return cvp::wrap(x); }
// [[Rcpp::export]]
arma::vec cvp_polyfit(const arma::vec& x, const arma::vec& y, int n) { return cvp::polyfit(x, y, n); }
// [[Rcpp::export]]
arma::vec cvp_mag2db(const arma::vec& x) { return cvp::mag2db(x); }
// [[Rcpp::export]]
arma::vec cvp_frq2mel(const arma::vec& x) { return cvp::frq2mel(x); }
// [[Rcpp::export]]
arma::vec cvp_zerocros_b(const arma::vec& x) { return cvp::zerocros_b(x); }
