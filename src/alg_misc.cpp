#include "alg_misc.h"
#include "alg_vad.h"
#include <cmath>
#include <complex>

namespace cvp {
namespace {
[[noreturn]] void fail(const char* who, const std::string& why) { throw std::runtime_error(std::string(who) + ": " + why); }
const double pi = 3.14159265358979323846;
using cd = std::complex<double>;

double normcdf1(double x, double m, double s) {
  if (std::isnan(x) || std::isnan(m) || !(s >= 0)) return arma::datum::nan;
  if (s == 0) return x >= m ? 1.0 : 0.0;   // step function
  const double z = (x - m) / s;
  return 0.5 * cvp::erfc(-z / std::sqrt(2.0));
}
double normpdf1(double x, double m, double s) {
  if (!(s > 0)) return arma::datum::nan;
  const double z = (x - m) / s;
  return cvp::exp(-0.5 * (z * z)) / (std::sqrt(2 * pi) * s);
}
// MATLAB ifft: exactly conjugate-symmetric input gives a real result
arma::cx_vec ifft_m(const arma::cx_vec& x) {
  const long n = x.n_elem;
  bool sym = true;
  for (long k = 1; k < n && sym; ++k) sym = x(k) == std::conj(x(n - k));
  if (n > 0 && x(0).imag() != 0) sym = false;
  if (n % 2 == 0 && n > 0 && x(n / 2).imag() != 0) sym = false;
  arma::cx_vec r = ifft(x);
  if (sym) for (auto& v : r) v = v.real();
  return r;
}
}

arma::mat circmap() {
  const arma::vec xk{-pi, -2 * pi / 3, 0, 2 * pi / 3, pi};
  const arma::vec r{1, 0, 0, 1, 1}, g{1, 1, 0, 0, 1}, b{0, 0, 1, 0, 0};
  const long n = long(std::floor((pi - 2 * pi / 64 - (-pi)) / (2 * pi / 64) + 1e-10)) + 1;   // colon count
  arma::vec xi(n);
  for (long i = 0; i < n; ++i) xi(i) = -pi + double(i) * (2 * pi / 64);
  arma::mat m(n, 3);
  m.col(0) = interp1(xk, r, xi, Interp::linear, false, arma::datum::nan);
  m.col(1) = interp1(xk, g, xi, Interp::linear, false, arma::datum::nan);
  m.col(2) = interp1(xk, b, xi, Interp::linear, false, arma::datum::nan);
  return m;
}

arma::mat wrappednormpdf(const arma::mat& x, double m, double s, long N) {
  arma::mat p(x.n_rows, x.n_cols, arma::fill::zeros);
  for (long k = -N; k <= N; ++k)
    for (arma::uword i = 0; i < x.n_elem; ++i) p(i) = p(i) + normpdf1(x(i) + 2 * pi * double(k), m, s);
  return p;
}
arma::mat wrappednormcdf(const arma::mat& x, double m, double s, long N) {
  arma::mat p(x.n_rows, x.n_cols, arma::fill::zeros);
  for (long k = -N; k <= N; ++k)
    for (arma::uword i = 0; i < x.n_elem; ++i) p(i) = p(i) + normcdf1(x(i) + 2 * pi * double(k), m, s);
  return p - double(N);
}

WrappedNorm wrappednormestim(const arma::mat& a, int dim) {
  if (dim != 1 && dim != 2) fail("wrappednormestim", "dim must be 1 or 2");
  const arma::uword n = dim == 1 ? a.n_cols : a.n_rows, len = dim == 1 ? a.n_rows : a.n_cols;
  WrappedNorm out{arma::vec(n), arma::vec(n)};
  for (arma::uword j = 0; j < n; ++j) {
    cd sum = 0.0;
    for (arma::uword i = 0; i < len; ++i) {
      const double v = dim == 1 ? a(i, j) : a(j, i);
      sum += cd(cvp::cos(v), cvp::sin(v));
    }
    const cd z = sum / double(len);
    out.m(j) = cvp::arg(z);
    out.s(j) = std::sqrt(-2 * cvp::log(cvp::cabs(z)));
  }
  return out;
}

arma::vec wrappednormrnd(double mu, double sigma, long n, bool pregen, Rng& rng) {
  if (n < 0) fail("wrappednormrnd", "n must be non-negative");
  const long NS = 1000000;
  static arma::vec xs_cache, icdf_cache;
  auto grid = [&]() {
    arma::vec xs(NS);
    for (long i = 0; i < NS; ++i) xs(i) = -pi + double(i) * ((2 * pi) / 1e6);
    return xs;
  };
  arma::vec w(n);
  if (pregen) {
    if (icdf_cache.is_empty()) {
      const arma::vec xs = grid();
      const arma::vec cdf = arma::vec(wrappednormcdf(xs, 0, 1));
      arma::vec ys(10001);
      for (long i = 0; i < 10001; ++i) ys(i) = double(i) * 1e-4;
      icdf_cache = interp1(cdf, xs, ys, Interp::linear, true, arma::datum::nan);
    }
    for (long i = 0; i < n; ++i) {
      const double ri = double(icdf_cache.n_elem - 1) * rng.uniform() + 1;
      const double rf = std::floor(ri), rc = std::ceil(ri);
      double v = icdf_cache(long(rf) - 1);
      v = v + (ri - rf) * (icdf_cache(long(rc) - 1) - v);
      w(i) = v;
    }
  } else {
    const arma::vec xs = grid();
    const arma::vec cdf = arma::vec(wrappednormcdf(xs, 0, 1));
    arma::vec u(n);
    for (long i = 0; i < n; ++i) u(i) = rng.uniform();
    w = interp1(cdf, xs, u, Interp::linear, true, arma::datum::nan);
  }
  return wrap(sigma * w + mu);
}

arma::cx_vec delay2spec(double delay, long dftlen) {
  if (dftlen < 1) fail("delay2spec", "dftlen must be positive");
  arma::cx_vec out(dftlen);
  if (delay == 0) { out.fill(1.0); return out; }
  const double cim = ((delay * 2) * pi) / double(dftlen);   // imaginary part of delay*2i*pi./dftlen
  auto e = [&](long k) { const double y = cim * double(k); return cd(cvp::cos(y), cvp::sin(y)); };
  out(0) = 1.0;
  if (dftlen % 2 == 1) {
    const long K = (dftlen - 1) / 2;
    for (long k = 1; k <= K; ++k) { out(k) = e(k); out(dftlen - k) = std::conj(e(k)); }
  } else {
    const long K = dftlen / 2;
    for (long k = 1; k < K; ++k) { out(k) = e(k); out(dftlen - k) = std::conj(e(k)); }
    const double r = e(K).real();
    out(K) = (r > 0) - (r < 0);
  }
  return out;
}

arma::cx_vec spec2hspec(const arma::cx_vec& S) {
  if (S.n_elem % 2 != 0) fail("spec2hspec", "odd length: the .m assigns fhS instead of hS and errors");
  return S.subvec(0, S.n_elem / 2);
}

arma::vec replacezeros(const arma::vec& x, Rng& rng) {
  arma::vec y = x;
  for (arma::uword i = 0; i < y.n_elem; ++i)
    if (x(i) == 0) y(i) = 2.220446049250313e-16 * rng.uniform();
  return y;
}

arma::cx_vec spec_derivative(long dftlen, double fs) {
  if (dftlen < 1) fail("spec_derivative", "dftlen must be positive");
  const long n = dftlen / 2 + 1;
  const double cim = fs * ((2 * pi) / double(dftlen));
  arma::cx_vec hS(n);
  for (long k = 0; k < n; ++k) hS(k) = cd(0.0, cim * double(k));
  if (dftlen % 2 == 1) {
    arma::cx_vec S(2 * n - 1);
    S.subvec(0, n - 1) = hS;
    for (long k = 1; k < n; ++k) S(n - 1 + k) = hS(n - k);   // hS(end:-1:2), not conjugated, as the .m
    return S;
  }
  hS(n - 1) = 0.0;
  // hspec2spec transposes a column with ' (conjugating) before mirroring
  arma::cx_mat row(1, n);
  for (long k = 0; k < n; ++k) row(0, k) = std::conj(hS(k));
  return arma::cx_vec(hspec2spec(row, true).row(0).st());
}

arma::cx_vec hspec2minphaseloghspec(const arma::cx_vec& X) {
  const long n = X.n_elem;
  if (n < 2) fail("hspec2minphaseloghspec", "spectrum too short");
  arma::cx_mat h(1, n);
  for (long k = 0; k < n; ++k) h(0, k) = cvp::log(cvp::cabs(X(k)));
  const arma::cx_mat full = hspec2spec(h, true);
  const arma::cx_vec rcc = ifft_m(arma::cx_vec(full.row(0).st()));
  const long L = rcc.n_elem;
  arma::cx_vec v;
  if (L % 2 == 0) {
    v.set_size(L / 2 + 1);
    v(0) = rcc(0);
    for (long k = 1; k < L / 2; ++k) v(k) = 2.0 * rcc(k);
    v(L / 2) = rcc(L / 2);
  } else {
    v.set_size((L - 1) / 2 + 1);
    v(0) = rcc(0);
    for (long k = 1; k <= (L - 1) / 2; ++k) v(k) = 2.0 * rcc(k);
  }
  const arma::cx_vec lM = fft(v, int(L));
  return lM.subvec(0, L / 2);
}
arma::cx_vec hspec2minphasehspec(const arma::cx_vec& X) {
  arma::cx_vec M = hspec2minphaseloghspec(X);
  for (auto& v : M) v = cvp::exp(v);
  return M;
}

MinPhase spec2minphasespec(const arma::cx_vec& X) {
  const long L = X.n_elem;
  if (L < 2) fail("spec2minphasespec", "spectrum too short");
  arma::cx_vec lg(L);
  for (long k = 0; k < L; ++k) lg(k) = cvp::log(cvp::cabs(X(k)));
  const arma::cx_vec rcc = ifft_m(lg);
  arma::cx_vec v;
  if (L % 2 == 0) {
    v.set_size(L / 2 + 1);
    v(0) = rcc(0);
    for (long k = 1; k < L / 2; ++k) v(k) = 2.0 * rcc(k);
    v(L / 2) = rcc(L / 2);
  } else {
    v.set_size((L - 1) / 2 + 1);
    v(0) = rcc(0);
    for (long k = 1; k <= (L - 1) / 2; ++k) v(k) = 2.0 * rcc(k);
  }
  MinPhase out;
  out.lM = fft(v, int(L));
  out.M = out.lM;
  for (auto& e : out.M) e = cvp::exp(e);
  return out;
}

arma::vec interp1ordered(const arma::vec& x, const arma::vec& y, const arma::vec& xi, double yid) {
  const arma::uword m = x.n_elem, mi = xi.n_elem;
  if (m == 0 || y.n_elem != m) throw std::invalid_argument("interp1ordered: x and y must have the same, non-zero length");
  arma::vec yi(mi);
  arma::uword i = 0, j = 0;
  while (i < mi && xi(i) < x(0)) yi(i++) = yid;
  for (; i < mi; ++i) {
    while (j + 1 < m && x(j + 1) < xi(i)) ++j;
    if (j + 1 == m) break;
    const double g = (xi(i) - x(j)) / (x(j + 1) - x(j));
    yi(i) = y(j) * (1 - g) + y(j + 1) * g;
  }
  for (; i < mi; ++i) yi(i) = yid;
  return yi;
}

}
