// Rcpp bindings for the algorithms
// [[Rcpp::depends(RcppArmadillo)]]
#include "alg.h"

// [[Rcpp::export]]
Rcpp::List cvp_lpcresidual(const arma::vec& x, double L, double shift, double order) {
  const cvp::LpcResidual r = cvp::lpcresidual(x, L, shift, order);
  return Rcpp::List::create(Rcpp::Named("res") = r.res, Rcpp::Named("LPCcoeff") = r.coeff);
}

// [[Rcpp::export]]
arma::vec cvp_maxlpresidual(const arma::vec& s, double fs, double order) { return cvp::maxlpresidual(s, fs, order); }
// [[Rcpp::export]]
Rcpp::List cvp_polarity_reskew_raw(const arma::vec& s, double fs, bool use_maxlpresidual) {
  const cvp::Polarity r = cvp::polarity_reskew(s, fs, use_maxlpresidual);
  return Rcpp::List::create(Rcpp::Named("polarity") = r.polarity, Rcpp::Named("tabulated") = r.tabulated);
}
