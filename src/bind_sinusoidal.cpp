// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_sinusoidal.h"

// [[Rcpp::export]]
double cvp_mainlobebw_raw(const arma::vec& win, double fs) { return cvp::mainlobebw(win, fs); }
// [[Rcpp::export]]
Rcpp::NumericVector cvp_rd_msp_frame_raw(const arma::cx_vec& M, double fs, double f0, int method) {
  const cvp::RdFit r = cvp::rd_msp_frame(M, fs, f0, method);
  return Rcpp::NumericVector::create(r.Rd, r.err);
}
