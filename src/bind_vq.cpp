// Rcpp bindings for the voice quality family.
// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_vq.h"

// [[Rcpp::export]]
arma::mat cvp_peakslope_raw(const arma::vec& s, double fs) { return cvp::peakslope(s, fs); }
// [[Rcpp::export]]
arma::mat cvp_mdq_raw(const arma::vec& res, double fs, const arma::vec& GCI) { return cvp::mdq(res, fs, GCI); }
// [[Rcpp::export]]
Rcpp::List cvp_do_daless_decomp_raw(const arma::vec& s, double fs, const arma::vec& i) {
  const cvp::Daless d = cvp::do_daless_decomp(s, fs, i);
  return Rcpp::List::create(Rcpp::Named("y") = d.y, Rcpp::Named("y_norm") = d.y_norm);
}
// [[Rcpp::export]]
arma::mat cvp_cpp_raw(const arma::vec& x, double fs, bool smooth, const std::string& norm) {
  return cvp::cpp(x, fs, smooth, norm);
}
// [[Rcpp::export]]
Rcpp::List cvp_get_vq_params_raw(const arma::vec& gf, const arma::vec& gfd, double fs, const arma::vec& GCI) {
  const cvp::VqParams r = cvp::get_vq_params(gf, gfd, fs, GCI);
  return Rcpp::List::create(Rcpp::Named("NAQ") = r.NAQ, Rcpp::Named("QOQ") = r.QOQ, Rcpp::Named("H1H2") = r.H1H2,
                            Rcpp::Named("HRF") = r.HRF, Rcpp::Named("PSP") = r.PSP);
}
