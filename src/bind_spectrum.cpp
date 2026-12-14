// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_spectrum.h"

// [[Rcpp::export]]
arma::cx_vec cvp_fcht_raw(const arma::vec& x, double ahat, double N, const arma::vec& ks) {
  return cvp::fcht(x, ahat, static_cast<long>(N), ks);
}
// [[Rcpp::export]]
Rcpp::List cvp_fchtgram_raw(const arma::vec& x, const arma::vec& win, double noverlap, double dftlen, double fs, const arma::mat& f0s) {
  const cvp::Fchtgram r = cvp::fchtgram(x, win, static_cast<long>(noverlap), static_cast<long>(dftlen), fs, f0s);
  return Rcpp::List::create(Rcpp::Named("X") = r.X, Rcpp::Named("F") = r.F, Rcpp::Named("T") = r.T, Rcpp::Named("as") = r.as);
}
