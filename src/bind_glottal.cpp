// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_glottal.h"

// [[Rcpp::export]]
Rcpp::List cvp_Rd2tetpta_raw(const arma::vec& Rd) {
  const cvp::Rd2 r = cvp::Rd2tetpta(Rd);
  return Rcpp::List::create(Rcpp::Named("te") = r.te, Rcpp::Named("tp") = r.tp, Rcpp::Named("ta") = r.ta);
}
// [[Rcpp::export]]
arma::cx_vec cvp_gfm_spec_lf_raw(const arma::vec& f, double fs, double T0, double Ee, double te, double tp, double ta) {
  return cvp::gfm_spec_lf(f, fs, T0, Ee, te, tp, ta);
}
