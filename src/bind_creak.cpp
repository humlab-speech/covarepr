// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_creak.h"

// [[Rcpp::export]]
Rcpp::List cvp_ishi_creak_detection_raw(const arma::vec& x, double fs) {
  const cvp::Ishi r = cvp::ishi_creak_detection(x, fs);
  return Rcpp::List::create(Rcpp::Named("t_IFP") = r.t_IFP, Rcpp::Named("IFP") = r.IFP, Rcpp::Named("rise") = r.rise,
                            Rcpp::Named("fall") = r.fall, Rcpp::Named("peak_idx") = r.peak_idx, Rcpp::Named("IPS") = r.IPS,
                            Rcpp::Named("t_pow") = r.t_pow, Rcpp::Named("tabulated") = r.tabulated);
}
// [[Rcpp::export]]
Rcpp::List cvp_get_ishi_params_inter_raw(const arma::vec& x, double fs) {
  const cvp::IshiInter r = cvp::get_ishi_params_inter(x, fs);
  return Rcpp::List::create(Rcpp::Named("rise") = r.rise, Rcpp::Named("fall") = r.fall, Rcpp::Named("IFP") = r.IFP,
                            Rcpp::Named("IPS") = r.IPS, Rcpp::Named("tabulated") = r.tabulated);
}
// [[Rcpp::export]]
Rcpp::List cvp_get_kd_creak_features_raw(const arma::vec& x, double fs) {
  const cvp::KdFeatures r = cvp::get_kd_creak_features(x, fs);
  return Rcpp::List::create(Rcpp::Named("H2H1") = r.H2H1, Rcpp::Named("res_p") = r.res_p, Rcpp::Named("ZCR") = r.ZCR,
                            Rcpp::Named("F0") = r.F0, Rcpp::Named("F0mean") = r.F0mean, Rcpp::Named("enerN") = r.enerN,
                            Rcpp::Named("pow_std") = r.pow_std, Rcpp::Named("creakF0") = r.creakF0);
}
// [[Rcpp::export]]
Rcpp::List cvp_detect_creaky_voice_raw(const arma::vec& x, double fs, const arma::mat& IW, const arma::mat& LW,
                                       const arma::vec& b1, double b2, const arma::vec& minis, const arma::vec& maxis) {
  const cvp::Creak r = cvp::detect_creaky_voice(x, fs, cvp::Net{IW, LW, b1, b2}, minis, maxis);
  return Rcpp::List::create(Rcpp::Named("pp") = r.pp, Rcpp::Named("bin") = r.bin, Rcpp::Named("sample") = r.sample,
                            Rcpp::Named("tabulated") = r.tabulated);
}
