// Elementary functions bit-identical to MATLAB (netlib fdlibm 5.3), not the platform libm.
// Policy: src/ calls these, never std::cos / ::sin / arma::exp etc. (tests/testthat/test-numerics-policy.R).
#pragma once
#include <complex>

extern "C" {
double fd_cos(double);
double fd_sin(double);
double fd_tan(double);
double fd_atan(double);
double fd_asin(double);
double fd_acos(double);
double fd_atan2(double, double);
double fd_tanh(double);
double fd_sinh(double);
double fd_cosh(double);
double fd_exp(double);
double fd_expm1(double);
double fd_log(double);
double fd_log1p(double);
double fd_log10(double);
double fd_pow(double, double);
double fd_hypot(double, double);
}

namespace cvp {
inline double cos(double x) { return fd_cos(x); }
inline double sin(double x) { return fd_sin(x); }
inline double tan(double x) { return fd_tan(x); }
inline double atan(double x) { return fd_atan(x); }
inline double asin(double x) { return fd_asin(x); }
inline double acos(double x) { return fd_acos(x); }
inline double atan2(double y, double x) { return fd_atan2(y, x); }
inline double tanh(double x) { return fd_tanh(x); }
inline double sinh(double x) { return fd_sinh(x); }
inline double cosh(double x) { return fd_cosh(x); }
inline double exp(double x) { return fd_exp(x); }
inline double expm1(double x) { return fd_expm1(x); }
inline double log(double x) { return fd_log(x); }
inline double log1p(double x) { return fd_log1p(x); }
inline double log10(double x) { return fd_log10(x); }
inline double pow(double x, double y) { return fd_pow(x, y); }
inline double hypot(double x, double y) { return fd_hypot(x, y); }
// exp(complex) as MATLAB computes it: exp(re) * (cos(im) + i sin(im))
inline std::complex<double> exp(std::complex<double> z) {
  const double m = fd_exp(z.real());
  return {m * fd_cos(z.imag()), m * fd_sin(z.imag())};
}
// abs(complex) as MATLAB computes it
inline double cabs(std::complex<double> z) { return fd_hypot(z.real(), z.imag()); }
}  // namespace cvp
