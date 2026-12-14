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

// [[Rcpp::export]]
Rcpp::List cvp_complex_cepstrum_raw(const arma::vec& wave, double fs, const arma::vec& gci, const arma::vec& f0,
                                    const arma::vec& vuv) {
  const cvp::GlottalSourceEst r = cvp::complex_cepstrum(wave, fs, gci, f0, vuv);
  return Rcpp::List::create(Rcpp::Named("GlottalSource") = r.source, Rcpp::Named("tabulated") = r.tabulated);
}

// [[Rcpp::export]]
Rcpp::List cvp_modified_group_delay_raw(const arma::vec& speech, double fs, double rho, double gamma, double num_coeff,
                                        double frame_shift) {
  const cvp::Mgd r = cvp::modified_group_delay_feature(speech, fs, rho, gamma, static_cast<int>(num_coeff), frame_shift);
  return Rcpp::List::create(Rcpp::Named("grp_phase") = r.grp_phase, Rcpp::Named("cep") = r.cep, Rcpp::Named("ts") = r.ts);
}

// [[Rcpp::export]]
Rcpp::List cvp_maximum_voiced_frequency_raw(const arma::vec& wave, double Fs, const arma::vec& f0, const arma::vec& t) {
  const cvp::Mvf r = cvp::maximum_voiced_frequency(wave, Fs, f0, t);
  return Rcpp::List::create(Rcpp::Named("AS_IHPC") = r.AS_IHPC, Rcpp::Named("AS_IHPC_ICPC") = r.AS_IHPC_ICPC,
                            Rcpp::Named("AS") = r.AS, Rcpp::Named("IHPC") = r.IHPC, Rcpp::Named("ICPC") = r.ICPC);
}
