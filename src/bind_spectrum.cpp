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

// [[Rcpp::export]]
arma::cx_vec cvp_gba2hspec_frame_raw(double g, const arma::vec& b, const arma::vec& a, double dftlen) {
  return cvp::gba2hspec_frame(g, b, a, static_cast<long>(dftlen));
}
// [[Rcpp::export]]
arma::cx_mat cvp_gba2hspec_frames_raw(const arma::vec& g, const arma::mat& b, const arma::mat& a, double dftlen) {
  return cvp::gba2hspec_frames(g, b, a, static_cast<long>(dftlen));
}
