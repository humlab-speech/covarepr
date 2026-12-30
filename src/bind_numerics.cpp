// Numerics backend probes (internal). pocketfft until the FFTW swap; elementary functions are vendored fdlibm.
// [[Rcpp::depends(RcppArmadillo)]]
#include "cvp_arma.h"
#include "prim_libm.h"

// [[Rcpp::export]]
Rcpp::List cvp_numerics_info() {
  return Rcpp::List::create(Rcpp::Named("fft") = "pocketfft", Rcpp::Named("libm") = "fdlibm-5.3");
}

// [[Rcpp::export]]
arma::vec cvp_elem_raw(std::string fn, arma::vec x, arma::vec y) {
  arma::vec r(x.n_elem);
  const bool two = (fn == "pow" || fn == "hypot" || fn == "atan2");
  if (two && y.n_elem != x.n_elem) throw std::invalid_argument("y length must match x");
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    const double a = x[i];
    if (fn == "cos") r[i] = cvp::cos(a);
    else if (fn == "sin") r[i] = cvp::sin(a);
    else if (fn == "tan") r[i] = cvp::tan(a);
    else if (fn == "atan") r[i] = cvp::atan(a);
    else if (fn == "asin") r[i] = cvp::asin(a);
    else if (fn == "acos") r[i] = cvp::acos(a);
    else if (fn == "tanh") r[i] = cvp::tanh(a);
    else if (fn == "exp") r[i] = cvp::exp(a);
    else if (fn == "log") r[i] = cvp::log(a);
    else if (fn == "log10") r[i] = cvp::log10(a);
    else if (fn == "pow") r[i] = cvp::pow(a, y[i]);
    else if (fn == "hypot") r[i] = cvp::hypot(a, y[i]);
    else if (fn == "atan2") r[i] = cvp::atan2(a, y[i]);
    else if (fn == "sinh") r[i] = cvp::sinh(a);
    else if (fn == "cosh") r[i] = cvp::cosh(a);
    else if (fn == "expm1") r[i] = cvp::expm1(a);
    else if (fn == "erfc") r[i] = cvp::erfc(a);
    else if (fn == "log1p") r[i] = cvp::log1p(a);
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

// [[Rcpp::export]]
Rcpp::List cvp_cx_raw(std::string fn, arma::vec re, arma::vec im) {
  if (re.n_elem != im.n_elem) throw std::invalid_argument("re and im length must match");
  arma::vec outr(re.n_elem), outi(re.n_elem, arma::fill::zeros);
  for (arma::uword i = 0; i < re.n_elem; ++i) {
    if (fn == "arg") outr[i] = cvp::arg({re[i], im[i]});
    else if (fn == "polar") { const std::complex<double> p = cvp::polar(re[i], im[i]); outr[i] = p.real(); outi[i] = p.imag(); }
    else if (fn == "csqrt") { const std::complex<double> p = cvp::csqrt({re[i], im[i]}); outr[i] = p.real(); outi[i] = p.imag(); }
    else throw std::invalid_argument("unknown fn: " + fn);
  }
  return Rcpp::List::create(Rcpp::Named("re") = outr, Rcpp::Named("im") = outi);
}
