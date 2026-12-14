// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_misc.h"
#include "rng_r.h"

namespace {
// R's generator unless draws recorded from MATLAB are given (parity tests)
struct RngChoice {
  cvp::RRng r;
  cvp::SeqRng seq;
  bool replay;
  explicit RngChoice(const std::vector<double>& u) : seq(u, {}), replay(!u.empty()) {}
  cvp::Rng& get() { return replay ? static_cast<cvp::Rng&>(seq) : static_cast<cvp::Rng&>(r); }
};
}

// [[Rcpp::export]]
arma::mat cvp_circmap_raw() { return cvp::circmap(); }
// [[Rcpp::export]]
arma::mat cvp_wrappednormpdf_raw(const arma::mat& x, double m, double s, double N) { return cvp::wrappednormpdf(x, m, s, static_cast<long>(N)); }
// [[Rcpp::export]]
arma::mat cvp_wrappednormcdf_raw(const arma::mat& x, double m, double s, double N) { return cvp::wrappednormcdf(x, m, s, static_cast<long>(N)); }
// [[Rcpp::export]]
Rcpp::List cvp_wrappednormestim_raw(const arma::mat& a, int dim) {
  const cvp::WrappedNorm r = cvp::wrappednormestim(a, dim);
  return Rcpp::List::create(Rcpp::Named("m") = r.m, Rcpp::Named("s") = r.s);
}
// [[Rcpp::export]]
arma::vec cvp_wrappednormrnd_raw(double mu, double sigma, double n, bool pregen, const std::vector<double>& u) {
  RngChoice c(u);
  return cvp::wrappednormrnd(mu, sigma, static_cast<long>(n), pregen, c.get());
}
// [[Rcpp::export]]
arma::cx_vec cvp_delay2spec_raw(double delay, double dftlen) { return cvp::delay2spec(delay, static_cast<long>(dftlen)); }
// [[Rcpp::export]]
arma::cx_vec cvp_spec2hspec_raw(const arma::cx_vec& S) { return cvp::spec2hspec(S); }
// [[Rcpp::export]]
arma::vec cvp_replacezeros_raw(const arma::vec& x, const std::vector<double>& u) {
  RngChoice c(u);
  return cvp::replacezeros(x, c.get());
}
// [[Rcpp::export]]
arma::cx_vec cvp_spec_derivative_raw(double dftlen, double fs) { return cvp::spec_derivative(static_cast<long>(dftlen), fs); }
// [[Rcpp::export]]
arma::cx_vec cvp_hspec2minphaseloghspec_raw(const arma::cx_vec& X) { return cvp::hspec2minphaseloghspec(X); }
// [[Rcpp::export]]
arma::cx_vec cvp_hspec2minphasehspec_raw(const arma::cx_vec& X) { return cvp::hspec2minphasehspec(X); }
// [[Rcpp::export]]
Rcpp::List cvp_spec2minphasespec_raw(const arma::cx_vec& X) {
  const cvp::MinPhase r = cvp::spec2minphasespec(X);
  return Rcpp::List::create(Rcpp::Named("M") = r.M, Rcpp::Named("lM") = r.lM);
}
// [[Rcpp::export]]
arma::vec cvp_interp1ordered_raw(const arma::vec& x, const arma::vec& y, const arma::vec& xi, double yid) {
  return cvp::interp1ordered(x, y, xi, yid);
}
