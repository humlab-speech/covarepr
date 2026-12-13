// Rcpp bindings for the algorithms
// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_core.h"

// [[Rcpp::export]]
Rcpp::List cvp_lpcresidual_raw(const arma::vec& x, double L, double shift, double order) {
  const cvp::LpcResidual r = cvp::lpcresidual(x, L, shift, order);
  return Rcpp::List::create(Rcpp::Named("res") = r.res, Rcpp::Named("LPCcoeff") = r.coeff);
}

// [[Rcpp::export]]
arma::vec cvp_maxlpresidual_raw(const arma::vec& s, double fs, double order) { return cvp::maxlpresidual(s, fs, order); }
// [[Rcpp::export]]
Rcpp::List cvp_polarity_reskew_raw(const arma::vec& s, double fs, bool use_maxlpresidual) {
  const cvp::Polarity r = cvp::polarity_reskew(s, fs, use_maxlpresidual);
  return Rcpp::List::create(Rcpp::Named("polarity") = r.polarity, Rcpp::Named("tabulated") = r.tabulated);
}

// [[Rcpp::export]]
Rcpp::List cvp_pitch_srh_raw(const arma::vec& wave, double fs, double f0min, double f0max, double hopsize) {
  const cvp::Srh r = cvp::pitch_srh(wave, fs, f0min, f0max, hopsize);
  return Rcpp::List::create(Rcpp::Named("F0s") = r.f0, Rcpp::Named("VUVDecisions") = r.vuv,
                            Rcpp::Named("SRHVal") = r.srh, Rcpp::Named("time") = r.time);
}
// [[Rcpp::export]]
Rcpp::List cvp_gci_sedreams_raw(const arma::vec& wave, double fs, double f0mean, double polarity,
                                bool use_maxlpresidual) {
  const cvp::Gci r = cvp::gci_sedreams(wave, fs, f0mean, polarity, use_maxlpresidual);
  return Rcpp::List::create(Rcpp::Named("gci") = r.gci, Rcpp::Named("MeanBasedSignal") = r.mbs,
                            Rcpp::Named("res") = r.res, Rcpp::Named("tabulated") = r.tabulated);
}

// [[Rcpp::export]]
Rcpp::List cvp_iaif_raw(const arma::vec& x, double fs, int p_vt, int p_gl, double d, int hpfilt,
                        const arma::vec& hpfilter_in) {
  const cvp::Iaif r = cvp::iaif(x, fs, p_vt, p_gl, d, hpfilt, hpfilter_in);
  return Rcpp::List::create(Rcpp::Named("g") = r.g, Rcpp::Named("dg") = r.dg, Rcpp::Named("a") = r.a,
                            Rcpp::Named("ag") = r.ag, Rcpp::Named("hpfilter_out") = r.hpfilter);
}
static Rcpp::List track_list(const cvp::IaifTrack& r) {
  return Rcpp::List::create(Rcpp::Named("g") = r.g, Rcpp::Named("gd") = r.gd, Rcpp::Named("a") = r.a,
                            Rcpp::Named("ag") = r.ag);
}
// [[Rcpp::export]]
Rcpp::List cvp_iaif_gci_raw(const arma::vec& x, double fs, const arma::vec& GCI, int p_vt, int p_gl, double d,
                            int hpfilt) {
  return track_list(cvp::iaif_gci(x, fs, GCI, p_vt, p_gl, d, hpfilt));
}
// [[Rcpp::export]]
Rcpp::List cvp_iaif_ola_raw(const arma::vec& x, double fs, int winLen, int winShift, int p_vt, int p_gl,
                            double d, int hpfilt) {
  return track_list(cvp::iaif_ola(x, fs, winLen, winShift, p_vt, p_gl, d, hpfilt));
}
