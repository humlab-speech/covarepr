// Rcpp bindings for the primitives. R functions return MATLAB (1-based) values.
// [[Rcpp::depends(RcppArmadillo)]]
#include "prim.h"

// [[Rcpp::export(cvp_net_sim_arrays)]]
arma::rowvec cvp_net_sim_arrays(const arma::mat& IW, const arma::mat& LW, const arma::vec& b1,
                                double b2, const arma::mat& X) {
  return cvp::net_sim(cvp::Net{IW, LW, b1, b2}, X);
}

// [[Rcpp::export]]
double cvp_median(const arma::vec& x) { return cvp::median(x); }
// [[Rcpp::export]]
double cvp_std(const arma::vec& x) { return cvp::stddev(x); }
// [[Rcpp::export]]
double cvp_skewness(const arma::vec& x) { return cvp::skewness(x); }
// [[Rcpp::export]]
arma::vec cvp_unwrap(const arma::vec& x) { return cvp::unwrap(x); }
// [[Rcpp::export]]
arma::vec cvp_wrap(const arma::vec& x) { return cvp::wrap(x); }
// [[Rcpp::export]]
arma::vec cvp_polyfit(const arma::vec& x, const arma::vec& y, int n) { return cvp::polyfit(x, y, n); }
// [[Rcpp::export]]
arma::vec cvp_mag2db(const arma::vec& x) { return cvp::mag2db(x); }
// [[Rcpp::export]]
arma::vec cvp_frq2mel(const arma::vec& x) { return cvp::frq2mel(x); }
// [[Rcpp::export]]
arma::vec cvp_zerocros_b(const arma::vec& x) { return cvp::zerocros_b(x); }

// [[Rcpp::export]]
arma::vec cvp_blackman(int n) { return cvp::blackman(n); }
// [[Rcpp::export]]
arma::vec cvp_hamming(int n) { return cvp::hamming(n); }
// [[Rcpp::export]]
arma::vec cvp_hann(int n) { return cvp::hann(n); }
// [[Rcpp::export]]
arma::vec cvp_hanning(int n) { return cvp::hanning(n); }
// [[Rcpp::export]]
arma::mat cvp_buffer_delay(const arma::vec& x, int p) { return cvp::buffer_delay(x, p); }
// [[Rcpp::export]]
Rcpp::List cvp_enframe(const arma::vec& x, const arma::vec& win, int inc) {
  const cvp::Frames r = cvp::enframe(x, win, inc);
  return Rcpp::List::create(Rcpp::Named("f") = r.f, Rcpp::Named("t") = r.t);
}
// [[Rcpp::export]]
arma::mat cvp_dct(const arma::mat& x) { return cvp::dct(x); }
// [[Rcpp::export]]
arma::mat cvp_idct(const arma::mat& y, int n) { return cvp::idct(y, n); }

// [[Rcpp::export]]
arma::cx_vec cvp_fft(const arma::vec& x, int n) { return cvp::fft(x, n); }
// [[Rcpp::export]]
arma::cx_vec cvp_cfft(const arma::cx_vec& x, int n) { return cvp::fft(x, n); }
// [[Rcpp::export]]
arma::cx_vec cvp_ifft(const arma::cx_vec& x) { return cvp::ifft(x); }
// [[Rcpp::export]]
arma::vec cvp_ifft_symmetric(const arma::cx_vec& x) { return cvp::ifft_symmetric(x); }
// [[Rcpp::export]]
arma::vec cvp_xcorr(const arma::vec& x, const arma::vec& y, int maxlag, bool coeff) {
  return cvp::xcorr(x, y, maxlag, coeff);
}

// [[Rcpp::export]]
arma::mat cvp_filter_mat(const arma::vec& b, const arma::vec& a, const arma::mat& x) { return cvp::filter(b, a, x); }
// [[Rcpp::export]]
arma::mat cvp_filtfilt_mat(const arma::vec& b, const arma::vec& a, const arma::mat& x) { return cvp::filtfilt(b, a, x); }
// [[Rcpp::export]]
arma::mat cvp_medfilt1_mat(const arma::mat& x, int n) { return cvp::medfilt1(x, n); }
// [[Rcpp::export]]
arma::vec cvp_smooth(const arma::vec& x, int span) { return cvp::smooth(x, span); }

static Rcpp::List lpc_list(const cvp::Lpc& r) {
  return Rcpp::List::create(Rcpp::Named("a") = r.a, Rcpp::Named("e") = r.e);
}
// [[Rcpp::export]]
Rcpp::List cvp_lpc_mat(const arma::mat& x, int p) { return lpc_list(cvp::lpc(x, p)); }
// [[Rcpp::export]]
Rcpp::List cvp_levinson(const arma::vec& r, int p) { return lpc_list(cvp::levinson(r, p)); }

static cvp::Interp interp_method(const std::string& m) {
  if (m == "linear") return cvp::Interp::linear;
  if (m == "nearest") return cvp::Interp::nearest;
  if (m == "spline") return cvp::Interp::spline;
  throw std::invalid_argument("interp1: unknown method " + m);
}
// [[Rcpp::export]]
arma::vec cvp_interp1_real(const arma::vec& x, const arma::vec& y, const arma::vec& xi,
                           const std::string& method, bool extrap, double fill) {
  return cvp::interp1(x, y, xi, interp_method(method), extrap, fill);
}
// [[Rcpp::export]]
arma::cx_vec cvp_interp1_cplx(const arma::vec& x, const arma::cx_vec& y, const arma::vec& xi,
                              const std::string& method, bool extrap, double fill) {
  return cvp::interp1(x, y, xi, interp_method(method), extrap, fill);
}
// [[Rcpp::export]]
arma::vec cvp_interp1q(const arma::vec& x, const arma::vec& y, const arma::vec& xi) {
  return cvp::interp1q(x, y, xi);
}

// [[Rcpp::export]]
Rcpp::NumericVector cvp_findpeaks(const arma::vec& x) {
  const arma::uvec k = cvp::findpeaks(x);
  Rcpp::NumericVector out(k.n_elem);
  for (arma::uword i = 0; i < k.n_elem; ++i) out[i] = k(i) + 1.0;
  return out;
}
// [[Rcpp::export]]
Rcpp::List cvp_v_findpeaks(const arma::vec& x, bool quadratic = false, bool valleys = false, double w = -1) {
  const cvp::Peaks r = cvp::v_findpeaks(x, quadratic, valleys, w);
  return Rcpp::List::create(Rcpp::Named("k") = arma::vec(r.k + 1.0), Rcpp::Named("v") = r.v);
}

// [[Rcpp::export]]
arma::cx_vec cvp_roots(const arma::vec& c) { return cvp::roots(c); }
// Fixed objectives matching tools/matlab/fx_opt.m
// [[Rcpp::export]]
Rcpp::List cvp_fminbnd_test(const std::string& name, double lo, double hi, double tolx, int maxiter) {
  std::function<double(double)> f;
  if (name == "quad") f = [](double x) { return (x - 1.3) * (x - 1.3); };
  else if (name == "cos") f = [](double x) { return std::cos(x); };
  else if (name == "abs") f = [](double x) { return std::abs(x - 0.2); };
  else if (name == "edge") f = [](double x) { return x; };
  else throw std::invalid_argument("fminbnd: unknown test objective");
  const cvp::Min r = cvp::fminbnd(f, lo, hi, tolx, maxiter);
  return Rcpp::List::create(Rcpp::Named("x") = r.x, Rcpp::Named("fval") = r.fval,
                            Rcpp::Named("exitflag") = r.exitflag);
}
// [[Rcpp::export]]
arma::mat cvp_kmeans_start(const arma::mat& X, const arma::mat& start) { return cvp::kmeans_start(X, start); }

static Rcpp::List ba_list(const cvp::Ba& r) { return Rcpp::List::create(Rcpp::Named("b") = r.b, Rcpp::Named("a") = r.a); }
static Rcpp::List ord_list(const cvp::Ord& r) { return Rcpp::List::create(Rcpp::Named("n") = r.n, Rcpp::Named("Wn") = r.Wn); }
// [[Rcpp::export]]
Rcpp::List cvp_butter(int n, const arma::vec& Wn, bool high = false, bool tabulated = true) {
  return ba_list(cvp::butter(n, Wn, high, tabulated));
}
// [[Rcpp::export]]
Rcpp::List cvp_ellip(int n, double Rp, double Rs, const arma::vec& Wn, bool high = false,
                     bool tabulated = true) {
  return ba_list(cvp::ellip(n, Rp, Rs, Wn, high, tabulated));
}
// [[Rcpp::export]]
Rcpp::List cvp_ellipord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs) {
  return ord_list(cvp::ellipord(Wp, Ws, Rp, Rs));
}
// [[Rcpp::export]]
Rcpp::List cvp_buttord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs) {
  return ord_list(cvp::buttord(Wp, Ws, Rp, Rs));
}

// [[Rcpp::export]]
arma::vec cvp_kaiser(int n, double beta) { return cvp::kaiser(n, beta); }
// [[Rcpp::export]]
arma::vec cvp_firls(int N, const arma::vec& F, const arma::vec& A, const arma::vec& W) { return cvp::firls(N, F, A, W); }
// [[Rcpp::export]]
arma::vec cvp_resample_filter(double p, double q) { return cvp::resample_filter(std::int64_t(p), std::int64_t(q)); }
// [[Rcpp::export]]
arma::vec cvp_resample(const arma::vec& x, double p, double q) { return cvp::resample(x, std::int64_t(p), std::int64_t(q)); }

// [[Rcpp::export]]
arma::vec cvp_linspace(double a, double b, int n) { return cvp::linspace(a, b, n); }
