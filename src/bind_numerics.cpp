// Numerics backend probes (internal). Stub: pocketfft + system libm until Tasks 4/7.
// [[Rcpp::depends(RcppArmadillo)]]
#include "cvp_arma.h"
#include <cmath>

// [[Rcpp::export]]
Rcpp::List cvp_numerics_info() {
  return Rcpp::List::create(Rcpp::Named("fft") = "pocketfft", Rcpp::Named("libm") = "libm");
}

// [[Rcpp::export]]
arma::vec cvp_elem_raw(std::string fn, arma::vec x, arma::vec y) {
  arma::vec r(x.n_elem);
  const bool two = (fn == "pow" || fn == "hypot" || fn == "atan2");
  if (two && y.n_elem != x.n_elem) throw std::invalid_argument("y length must match x");
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    const double a = x[i];
    if (fn == "cos") r[i] = std::cos(a);
    else if (fn == "sin") r[i] = std::sin(a);
    else if (fn == "tan") r[i] = std::tan(a);
    else if (fn == "atan") r[i] = std::atan(a);
    else if (fn == "asin") r[i] = std::asin(a);
    else if (fn == "acos") r[i] = std::acos(a);
    else if (fn == "tanh") r[i] = std::tanh(a);
    else if (fn == "exp") r[i] = std::exp(a);
    else if (fn == "log") r[i] = std::log(a);
    else if (fn == "log10") r[i] = std::log10(a);
    else if (fn == "pow") r[i] = std::pow(a, y[i]);
    else if (fn == "hypot") r[i] = std::hypot(a, y[i]);
    else if (fn == "atan2") r[i] = std::atan2(a, y[i]);
    else throw std::invalid_argument("unknown fn: " + fn);
  }
  return r;
}

// [[Rcpp::export]]
arma::cx_vec cvp_fft_raw(arma::cx_vec x, std::string kind, int n) {
  if (kind == "fft") return arma::fft(x, n);
  if (kind == "ifft") return arma::ifft(x, n);
  if (kind == "rfft") return arma::fft(arma::cx_vec(arma::real(x), arma::vec(x.n_elem, arma::fill::zeros)), n);
  if (kind == "ifft_sym") return arma::cx_vec(arma::real(arma::ifft(x, n)), arma::vec(n, arma::fill::zeros));
  throw std::invalid_argument("unknown kind: " + kind);
}
