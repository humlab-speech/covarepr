// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_vad.h"

// [[Rcpp::export]]
arma::cx_mat cvp_hspec2spec_raw(const arma::cx_mat& hS, bool has_nyquist) { return cvp::hspec2spec(hS, has_nyquist); }
// [[Rcpp::export]]
arma::vec cvp_hspec2fwcep_raw(const arma::cx_vec& C, double fs, double order) { return cvp::hspec2fwcep(C, fs, static_cast<long>(order)); }
// [[Rcpp::export]]
arma::vec cvp_fwcep2hspec_raw(const arma::vec& fwcep, double fs, double dftlen) { return cvp::fwcep2hspec(fwcep, fs, static_cast<long>(dftlen)); }
// [[Rcpp::export]]
Rcpp::List cvp_vad_srh_raw(const arma::vec& res, double fs, double F0min, double F0max) {
  const cvp::VadSrh r = cvp::vad_srh(res, fs, F0min, F0max);
  return Rcpp::List::create(Rcpp::Named("SRHVal1") = r.SRHVal1, Rcpp::Named("SRHVal2") = r.SRHVal2);
}
// [[Rcpp::export]]
arma::mat cvp_vad_mfcc_raw(const arma::vec& wave, double fs) { return cvp::vad_mfcc(wave, fs); }
