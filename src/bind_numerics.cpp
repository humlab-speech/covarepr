// Numerics backend probes (internal): FFT through prim_fft (vendored FFTW 3.3.8), elementary functions vendored fdlibm.
// [[Rcpp::depends(RcppArmadillo)]]
#include "cvp_arma.h"
#include "prim.h"

// [[Rcpp::export]]
Rcpp::List cvp_numerics_info() {
  return Rcpp::List::create(Rcpp::Named("fft") = "fftw-3.3.8", Rcpp::Named("libm") = "fdlibm-5.3");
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

// kind: "fft" (complex input, c2c), "rfft" (real part of x, r2c), "ifft" (MATLAB ifft), "ifft_sym"
// (ifft(x, 'symmetric')); x is truncated or zero-padded to n first, as MATLAB's fft(x, n)/ifft(x, n)
// [[Rcpp::export]]
arma::cx_vec cvp_fft_raw(arma::cx_vec x, std::string kind, int n) {
  if (n < 0) throw std::invalid_argument("negative length n");
  if (kind != "fft" && kind != "rfft" && kind != "ifft" && kind != "ifft_sym")
    throw std::invalid_argument("unknown kind: " + kind);
  if (kind == "fft") return cvp::fft(x, n);
  if (kind == "rfft") return cvp::fft(arma::vec(arma::real(x)), n);
  arma::cx_vec p(n, arma::fill::zeros);
  const arma::uword keep = std::min<arma::uword>(n, x.n_elem);
  if (keep) p.head(keep) = x.head(keep);
  if (kind == "ifft") return cvp::ifft(p);
  return arma::cx_vec(cvp::ifft_symmetric(p), arma::zeros<arma::vec>(n));
}

// [[Rcpp::export]]
Rcpp::List cvp_fft_cache_stats_raw() {
  long long size = 0, hits = 0, misses = 0, evictions = 0;
  cvp::fft_cache_stats(&size, &hits, &misses, &evictions);
  return Rcpp::List::create(Rcpp::Named("size") = size, Rcpp::Named("hits") = hits,
                            Rcpp::Named("misses") = misses, Rcpp::Named("evictions") = evictions);
}

// [[Rcpp::export]]
void cvp_fft_cache_reset_stats_raw(bool clear = false) {
  cvp::fft_cache_reset_stats(clear);
}

// Test-only: run cvp::fft on several inputs at once so OpenMP workers race to create plans of
// different lengths (the planner mutex must serialize them and results must equal the serial ones).
// [[Rcpp::export]]
Rcpp::List cvp_fft_batch_raw(Rcpp::List xs, Rcpp::IntegerVector ns, int threads) {
  const int m = xs.size();
  if (ns.size() != m) throw std::invalid_argument("lengths must match inputs");
  if (threads < 1) throw std::invalid_argument("threads must be positive");
  std::vector<arma::cx_vec> in(m), out(m);
  for (int i = 0; i < m; ++i) in[i] = Rcpp::as<arma::cx_vec>(xs[i]);
  bool failed = false;
  std::string msg;
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(threads)
#endif
  for (int i = 0; i < m; ++i) {
    try {
      out[i] = cvp::fft(in[i], ns[i]);
    } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical
#endif
      {
        if (!failed) {
          failed = true;
          msg = e.what();
        }
      }
    }
  }
  if (failed) throw std::runtime_error("fft batch: " + msg);
  Rcpp::List res(m);
  for (int i = 0; i < m; ++i) res[i] = out[i];
  return res;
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

// MATLAB-order sum (cvp::sum) for R code that reproduces a MATLAB sum
// [[Rcpp::export]]
double cvp_sum_raw(arma::vec x) { return cvp::sum(x); }
