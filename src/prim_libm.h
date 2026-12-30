// Elementary functions bit-identical to MATLAB (netlib fdlibm 5.3), not the platform libm.
// Policy: src/ calls these, never std::cos / ::sin / arma::exp etc. (tests/testthat/test-numerics-policy.R).
#pragma once
#include <cmath>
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
double fd_erfc(double);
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
inline double erfc(double x) { return fd_erfc(x); }
// angle(z) = atan2(imag, real)
inline double arg(std::complex<double> z) { return fd_atan2(z.imag(), z.real()); }
// exp(complex) as MATLAB computes it: exp(re) * (cos(im) + i sin(im))
inline std::complex<double> exp(std::complex<double> z) {
  const double m = fd_exp(z.real());
  return {m * fd_cos(z.imag()), m * fd_sin(z.imag())};
}
// r*exp(i*theta) as MATLAB evaluates it: r*cos(theta), r*sin(theta)
inline std::complex<double> polar(double r, double theta) { return {r * fd_cos(theta), r * fd_sin(theta)}; }
// sqrt(complex) as MATLAB: t = sqrt((|x|+hypot(x,y))/2), x == 0 -> sqrt(|y|/2). Bit-exact on random inputs of ordinary
// magnitude and on 4271 of 4271 inputs with max(|x|,|y|) > 1e300 (scaled by 2^-512 so |x|+hypot does not overflow). Below
// DBL_MIN the inputs are scaled by 2^512; MATLAB differs there on about 0.3% of the probed subnormal-range inputs.
// Branches and the sign use the unscaled x and y.
inline std::complex<double> csqrt(std::complex<double> z) {
  const double x = z.real(), y = z.imag();
  if (!std::isfinite(x) || !std::isfinite(y)) return std::sqrt(z);
  const double m = std::fmax(std::fabs(x), std::fabs(y));
  const int k = m > 1e300 ? -512 : (m > 0 && m < 2.2250738585072014e-308 ? 512 : 0);
  const double xs = std::ldexp(x, k), ys = std::ldexp(y, k), back = std::ldexp(1.0, -k / 2);
  if (x == 0 && y == 0) return {0.0, y};
  if (x == 0) { const double t = std::sqrt(std::fabs(ys) / 2) * back; return {t, (y < 0) ? -t : t}; }
  const double t = std::sqrt((std::fabs(xs) + fd_hypot(xs, ys)) / 2);
  if (x >= 0) return {t * back, (ys / (2 * t)) * back};
  return {(std::fabs(ys) / (2 * t)) * back, (y < 0) ? -t * back : t * back};
}
// abs(complex) as MATLAB computes it
inline double cabs(std::complex<double> z) { return fd_hypot(z.real(), z.imag()); }
}  // namespace cvp
