#include "prim_math.h"
#include <cmath>

namespace cvp {

// Port of fzero.m (MATLAB R2025b) without output/plot functions and tracing.
Zero fzero(const std::function<double(double)>& f, const arma::vec& x0, double tol) {
  const double nan = arma::datum::nan;
  if (!x0.is_finite()) throw std::invalid_argument("fzero: initial value must be finite");
  double a, b, fa, fb;
  if (x0.n_elem == 2) {
    a = x0(0); b = x0(1);
    fa = f(a); fb = f(b);
    if (!std::isfinite(fa) || !std::isfinite(fb))
      throw std::invalid_argument("fzero: function values at the interval endpoints must be finite and real");
    if (fa == 0.0) return {a, fa, 1};
    if (fb == 0.0) return {b, fb, 1};
    if ((fa > 0.0) == (fb > 0.0)) throw std::invalid_argument("fzero: function values at the interval endpoints must differ in sign");
  } else if (x0.n_elem == 1) {
    const double x = x0(0);
    const double fx = f(x);
    if (fx == 0) return {x, fx, 1};
    if (!std::isfinite(fx)) throw std::invalid_argument("fzero: function value at the initial guess must be finite and real");
    double dx = x != 0 ? x / 50 : 1.0 / 50;
    a = x; b = x; fa = fx; fb = fx;
    while ((fa > 0) == (fb > 0)) {
      dx = std::sqrt(2.0) * dx;
      a = x - dx;
      fa = f(a);
      if (!std::isfinite(fa) || !std::isfinite(a)) return {nan, nan, std::isfinite(fa) ? -6 : -3};
      if ((fa > 0) != (fb > 0)) break;
      b = x + dx;
      fb = f(b);
      if (!std::isfinite(fb) || !std::isfinite(b)) return {nan, nan, std::isfinite(fb) ? -6 : -3};
    }
  } else {
    throw std::invalid_argument("fzero: second argument must be a scalar or a vector of length 2");
  }
  const double savefa = fa, savefb = fb;
  double c = a, fc = fb, d = 0, e = 0;
  while (fb != 0 && a != b) {
    if ((fb > 0) == (fc > 0)) { c = a; fc = fa; d = b - a; e = d; }
    if (std::abs(fc) < std::abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
    const double m = 0.5 * (c - b);
    const double toler = 2.0 * tol * std::max(std::abs(b), 1.0);
    if (std::abs(m) <= toler || fb == 0.0) break;
    if (std::abs(e) < toler || std::abs(fa) <= std::abs(fb)) {
      d = m; e = m;
    } else {
      const double s = fb / fa;
      double p, q;
      if (a == c) { p = 2.0 * m * s; q = 1.0 - s; }
      else {
        q = fa / fc;
        const double r = fb / fc;
        p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0));
        q = (q - 1.0) * (r - 1.0) * (s - 1.0);
      }
      if (p > 0) q = -q; else p = -p;
      if ((2.0 * p < 3.0 * m * q - std::abs(toler * q)) && (p < std::abs(0.5 * e * q))) { e = d; d = p / q; }
      else { d = m; e = m; }
    }
    a = b; fa = fb;
    if (std::abs(d) > toler) b = b + d;
    else if (b > c) b = b - toler;
    else b = b + toler;
    fb = f(b);
  }
  int flag = 1;
  if (std::abs(fb) > std::max(std::abs(savefa), std::abs(savefb))) flag = -5;
  return {b, fb, flag};
}

}
