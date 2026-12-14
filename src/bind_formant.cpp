// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_formant.h"

// [[Rcpp::export]]
Rcpp::List cvp_formant_cgdzp_raw(const arma::vec& wave, double fs, double frameSize, double frameShift) {
  const cvp::FormantTrack r = cvp::formant_cgdzp(wave, fs, frameSize, frameShift);
  return Rcpp::List::create(Rcpp::Named("formantPeaks") = r.peaks, Rcpp::Named("t_analysis") = r.t);
}
