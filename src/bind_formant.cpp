// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_formant.h"

// [[Rcpp::export]]
Rcpp::List cvp_formant_cgdzp_raw(const arma::vec& wave, double fs, double frameSize, double frameShift) {
  const cvp::FormantTrack r = cvp::formant_cgdzp(wave, fs, frameSize, frameShift);
  return Rcpp::List::create(Rcpp::Named("formantPeaks") = r.peaks, Rcpp::Named("t_analysis") = r.t);
}

// [[Rcpp::export]]
Rcpp::List cvp_get_vowel_space_raw(const arma::mat& formant_data, double gender, bool polygon, bool scaling) {
  const cvp::VowelSpace r = cvp::get_vowel_space(formant_data, static_cast<int>(gender), polygon, scaling);
  return Rcpp::List::create(Rcpp::Named("ratio") = r.ratio, Rcpp::Named("centroids") = r.centroids,
                            Rcpp::Named("too_few") = r.too_few);
}
