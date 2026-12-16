// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_spectrum.h"

// [[Rcpp::export]]
arma::cx_vec cvp_fcht_raw(const arma::vec& x, double ahat, double N, const arma::vec& ks) {
  return cvp::fcht(x, ahat, static_cast<long>(N), ks);
}
// [[Rcpp::export]]
Rcpp::List cvp_fchtgram_raw(const arma::vec& x, const arma::vec& win, double noverlap, double dftlen, double fs, const arma::mat& f0s) {
  const cvp::Fchtgram r = cvp::fchtgram(x, win, static_cast<long>(noverlap), static_cast<long>(dftlen), fs, f0s);
  return Rcpp::List::create(Rcpp::Named("X") = r.X, Rcpp::Named("F") = r.F, Rcpp::Named("T") = r.T, Rcpp::Named("as") = r.as);
}

// [[Rcpp::export]]
arma::cx_vec cvp_gba2hspec_frame_raw(double g, const arma::vec& b, const arma::vec& a, double dftlen) {
  return cvp::gba2hspec_frame(g, b, a, static_cast<long>(dftlen));
}
// [[Rcpp::export]]
arma::cx_mat cvp_gba2hspec_frames_raw(const arma::vec& g, const arma::mat& b, const arma::mat& a, double dftlen) {
  return cvp::gba2hspec_frames(g, b, a, static_cast<long>(dftlen));
}
// [[Rcpp::export]]
Rcpp::List cvp_env_te_iterate_raw(const arma::mat& A, int order, const arma::vec& win, int maxit, double dblim, int threads) {
  const cvp::EnvTeIter r = cvp::env_te_iterate(A, order, win, maxit, dblim, threads);
  return Rcpp::List::create(Rcpp::Named("lV") = r.lV, Rcpp::Named("cc") = r.cc, Rcpp::Named("n") = r.n);
}

#include "rng_r.h"
// [[Rcpp::export]]
Rcpp::List cvp_drugman_unwrapping_raw(const arma::vec& x, double Nfft, const std::vector<double>& u) {
  cvp::RRng r_rng;
  cvp::SeqRng seq(u, {});
  cvp::Rng& rng = u.empty() ? static_cast<cvp::Rng&>(r_rng) : static_cast<cvp::Rng&>(seq);
  const cvp::Unwrapped r = cvp::drugman_unwrapping(x, static_cast<long>(Nfft), rng);
  return Rcpp::List::create(Rcpp::Named("ph") = r.ph, Rcpp::Named("corrected") = r.nfft_corrected,
                            Rcpp::Named("not_converged") = r.not_converged);
}
