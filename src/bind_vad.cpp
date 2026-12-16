// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_vad.h"

// [[Rcpp::export]]
arma::cx_mat cvp_hspec2spec_raw(const arma::cx_mat& hS, bool has_nyquist) { return cvp::hspec2spec(hS, has_nyquist); }
// [[Rcpp::export]]
arma::mat cvp_hspec2fwcep_raw(const arma::cx_mat& C, double fs, double order, int threads = 1) {
  return cvp::hspec2fwcep(C, fs, static_cast<long>(order), threads);
}
// [[Rcpp::export]]
arma::vec cvp_fwcep2hspec_raw(const arma::vec& fwcep, double fs, double dftlen) { return cvp::fwcep2hspec(fwcep, fs, static_cast<long>(dftlen)); }
// [[Rcpp::export]]
Rcpp::List cvp_vad_srh_raw(const arma::vec& res, double fs, double F0min, double F0max) {
  const cvp::VadSrh r = cvp::vad_srh(res, fs, F0min, F0max);
  return Rcpp::List::create(Rcpp::Named("SRHVal1") = r.SRHVal1, Rcpp::Named("SRHVal2") = r.SRHVal2);
}
// [[Rcpp::export]]
arma::mat cvp_vad_mfcc_raw(const arma::vec& wave, double fs) { return cvp::vad_mfcc(wave, fs); }
// [[Rcpp::export]]
Rcpp::List cvp_vad_drugman_features_raw(const arma::vec& wave, double fs) {
  const cvp::VadFeatures f = cvp::vad_drugman_features(wave, fs);
  return Rcpp::List::create(Rcpp::Named("MatFeat") = f.MatFeat, Rcpp::Named("t") = f.t);
}
static cvp::VadNet vad_net(const Rcpp::List& l) {
  return cvp::VadNet{cvp::Net{Rcpp::as<arma::mat>(l["IW"]), Rcpp::as<arma::mat>(l["LW"]), Rcpp::as<arma::vec>(l["b1"]),
                              Rcpp::as<double>(l["b2"])},
                     Rcpp::as<arma::vec>(l["minis"]), Rcpp::as<arma::vec>(l["maxis"])};
}
// [[Rcpp::export]]
Rcpp::List cvp_vad_drugman_raw(const arma::vec& wave, double fs, const Rcpp::List& mfcc, const Rcpp::List& sadjadi,
                               const Rcpp::List& novel) {
  const cvp::VadDrugman r = cvp::vad_drugman(wave, fs, vad_net(mfcc), vad_net(sadjadi), vad_net(novel));
  return Rcpp::List::create(Rcpp::Named("Outs_Final") = r.Final, Rcpp::Named("Outs_MFCC") = r.MFCC,
                            Rcpp::Named("Outs_Sadjadi") = r.Sadjadi, Rcpp::Named("Outs_New") = r.New, Rcpp::Named("t") = r.t);
}
