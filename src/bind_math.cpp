// Rcpp bindings for prim_math. Index results are 1-based, as MATLAB's.
// [[Rcpp::depends(RcppArmadillo)]]
#include "prim_math.h"

// [[Rcpp::export]]
arma::vec cvp_conv(const arma::vec& a, const arma::vec& b) { return cvp::conv(a, b); }
// [[Rcpp::export]]
Rcpp::List cvp_unique(const arma::vec& x) {
  const cvp::Unique u = cvp::unique(x);
  return Rcpp::List::create(Rcpp::Named("c") = u.c, Rcpp::Named("ia") = arma::conv_to<arma::vec>::from(u.ia + 1));
}
// [[Rcpp::export]]
int cvp_nextpow2(double n) { return cvp::nextpow2(n); }
// [[Rcpp::export]]
arma::mat cvp_toeplitz(const arma::vec& r) { return cvp::toeplitz(r); }
// [[Rcpp::export]]
arma::cx_vec cvp_poly(const arma::cx_vec& roots) { return cvp::poly(roots); }
// [[Rcpp::export]]
double cvp_corrcoef2(const arma::vec& x, const arma::vec& y) { return cvp::corrcoef2(x, y); }

// Test objectives for fzero (named, since R functions cannot cross into the core).
// [[Rcpp::export]]
Rcpp::List cvp_fzero_test(const std::string& name, const arma::vec& x0, const arma::vec& par) {
  std::function<double(double)> f;
  if (name == "cubic") f = [](double x) { return x * x * x - 2 * x - 5; };
  else if (name == "cos") f = [](double x) { return std::cos(x); };
  else if (name == "lfb") {  // gfm_spec_lf: 1 - exp(-e (T0 - Te)) - e Ta
    const double T0 = par(0), Te = par(1), Ta = par(2);
    f = [=](double e) { return 1 - std::exp(-e * (T0 - Te)) - e * Ta; };
  } else if (name == "step") f = [](double x) { return x < 0.3 ? -1.0 : 1.0; };
  else if (name == "nanf") f = [](double x) { return x < -5 ? -arma::datum::inf : x + 10; };
  else throw std::invalid_argument("fzero: unknown test objective");
  const cvp::Zero z = cvp::fzero(f, x0);
  return Rcpp::List::create(Rcpp::Named("x") = z.x, Rcpp::Named("fval") = z.fval, Rcpp::Named("flag") = z.exitflag);
}

// [[Rcpp::export]]
Rcpp::List cvp_spectrogram(const arma::vec& x, const arma::vec& window, int noverlap, int nfft, double fs) {
  const cvp::Spectrogram r = cvp::spectrogram(x, window, noverlap, nfft, fs);
  return Rcpp::List::create(Rcpp::Named("S") = r.S, Rcpp::Named("f") = r.f, Rcpp::Named("t") = r.t);
}

// [[Rcpp::export]]
arma::cx_vec cvp_fft_real(const arma::vec& x, int n) { return cvp::fft_real(x, n); }
