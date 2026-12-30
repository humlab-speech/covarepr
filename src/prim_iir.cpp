// IIR design: analog prototype in zero/pole/gain form, frequency transform, bilinear transform.
// The elliptic prototype follows Orfanidis, "Lecture Notes on Elliptic Filter Design".
#include "prim.h"
#include <algorithm>
#include <complex>
#include <vector>

namespace cvp {
namespace {
#include "iir_tables.h"
using cd = std::complex<double>;
const double pi = arma::datum::pi;

struct Zpk { std::vector<cd> z, p; double k; };

double agm(double a, double b) {
  for (int i = 0; i < 60 && std::abs(a - b) > 1e-16 * a; ++i) {
    const double m = 0.5 * (a + b);
    b = std::sqrt(a * b);
    a = m;
  }
  return a;
}
double ellipk(double m) { return pi / (2 * agm(1, std::sqrt(1 - m))); }
double ellipkm1(double p) { return pi / (2 * agm(1, std::sqrt(p))); }  // K(1 - p)

// Jacobi sn, cn, dn by the arithmetic-geometric mean (Abramowitz & Stegun 16.4)
void ellipj(double u, double m, double& sn, double& cn, double& dn) {
  std::vector<double> a{1.0}, c{std::sqrt(m)};
  double b = std::sqrt(1 - m), twon = 1;
  while (std::abs(c.back() / a.back()) > arma::datum::eps && a.size() < 20) {
    const double an = a.back();
    c.push_back(0.5 * (an - b));
    a.push_back(0.5 * (an + b));
    b = std::sqrt(an * b);
    twon *= 2;
  }
  double phi = twon * a.back() * u, previous = phi;
  for (std::size_t i = a.size() - 1; i > 0; --i) {
    previous = phi;
    phi = 0.5 * (cvp::asin(c[i] * cvp::sin(phi) / a[i]) + phi);
  }
  sn = cvp::sin(phi);
  cn = cvp::cos(phi);
  dn = a.size() > 1 ? cn / cvp::cos(phi - previous) : 1.0;
  if (a.size() > 1 && std::abs(cvp::cos(phi - previous)) < 0.1) dn = std::sqrt(1 - m * sn * sn);
}

// Modulus solving the degree equation
double ellipdeg(int n, double m1) {
  const double q = cvp::exp(-pi * ellipkm1(m1) / ellipk(m1) / n);
  double num = 0, den = 1;
  for (int k = 0; k <= 7; ++k) num += cvp::pow(q, k * (k + 1));
  for (int k = 1; k <= 8; ++k) den += 2 * cvp::pow(q, k * k);
  return 16 * q * cvp::pow(num / den, 4);
}

// u with sc(u, 1 - m) = w, by descending Landen transformations
double arc_jac_sc1(double w, double m) {
  auto complement = [](cd k) { return cvp::csqrt((1.0 - k) * (1.0 + k)); };
  std::vector<double> ks{std::sqrt(m)};
  while (ks.back() != 0 && ks.size() < 12) {
    const double kp = std::sqrt((1 - ks.back()) * (1 + ks.back()));
    ks.push_back((1 - kp) / (1 + kp));
  }
  double K = pi / 2;
  for (std::size_t i = 1; i < ks.size(); ++i) K *= 1 + ks[i];
  cd wn(0, w);
  for (std::size_t i = 0; i + 1 < ks.size(); ++i)
    wn = 2.0 * wn / ((1 + ks[i + 1]) * (1.0 + complement(ks[i] * wn)));
  // wn stays purely imaginary (k real), so imag(asin(wn)) = asinh(imag(wn)); written with cvp::log/log1p in the
  // fdlibm s_asinh shape, not fdlibm itself (1487 of 60000 probed inputs differ from MATLAB's complex asin; see tools/numerics/README.md)
  const double y = wn.imag(), ay = std::fabs(y);
  const double t = y * y;
  const double ash = ay > 2 ? cvp::log(2 * ay + 1 / (std::sqrt(t + 1) + ay)) : cvp::log1p(ay + t / (1 + std::sqrt(1 + t)));
  return K * (2 / pi * (y < 0 ? -ash : ash));
}

cd product_negated(const std::vector<cd>& v) {
  cd out = 1;
  for (const cd& x : v) out *= -x;
  return out;
}

Zpk butter_prototype(int n) {
  Zpk f{{}, {}, 1.0};
  for (int k = 1; k <= n; ++k) {
    if (2 * k - 1 == n) f.p.push_back(-1.0);
    else f.p.push_back(cvp::polar(1.0, pi * (2 * k + n - 1) / (2.0 * n)));
  }
  return f;
}

Zpk ellip_prototype(int n, double Rp, double Rs) {
  const double eps = std::sqrt(cvp::pow(10, 0.1 * Rp) - 1), tiny = 2e-16;
  if (n == 1) return Zpk{{}, {cd(-1 / eps)}, 1 / eps};
  const double m1 = eps * eps / (cvp::pow(10, 0.1 * Rs) - 1);
  const double m = ellipdeg(n, m1), capk = ellipk(m);
  const double v0 = capk * arc_jac_sc1(1 / eps, m1) / (n * ellipk(m1));
  double sv, cv, dv;
  ellipj(v0, 1 - m, sv, cv, dv);
  Zpk f{{}, {}, 1.0};
  std::vector<cd> zeros, poles;
  for (int j = 1 - n % 2; j < n; j += 2) {
    double s, c, d;
    ellipj(j * capk / n, m, s, c, d);
    if (std::abs(s) > tiny) zeros.push_back(cd(0, 1 / (std::sqrt(m) * s)));
    poles.push_back(-cd(c * d * sv * cv, s * dv) / (1 - (d * sv) * (d * sv)));
  }
  f.z = zeros;
  for (const cd& z : zeros) f.z.push_back(std::conj(z));
  f.p = poles;
  for (const cd& p : poles)
    if (n % 2 == 0 || std::abs(p.imag()) > tiny * cvp::cabs(p)) f.p.push_back(std::conj(p));
  f.k = (product_negated(f.p) / product_negated(f.z)).real();
  if (n % 2 == 0) f.k /= std::sqrt(1 + eps * eps);
  return f;
}

// low-pass prototype -> low, high or band pass at pre-warped edge(s) u
Zpk transform(const Zpk& f, const arma::vec& u, bool high) {
  const std::size_t degree = f.p.size() - f.z.size();
  Zpk g{{}, {}, f.k};
  if (u.n_elem == 1 && !high) {
    for (const cd& z : f.z) g.z.push_back(z * u(0));
    for (const cd& p : f.p) g.p.push_back(p * u(0));
    g.k *= cvp::pow(u(0), double(degree));
  } else if (u.n_elem == 1) {
    for (const cd& z : f.z) g.z.push_back(u(0) / z);
    for (const cd& p : f.p) g.p.push_back(u(0) / p);
    g.z.insert(g.z.end(), degree, cd(0));
    g.k *= (product_negated(f.z) / product_negated(f.p)).real();
  } else {
    const double bw = u(1) - u(0), wo2 = u(0) * u(1);
    auto split = [&](const std::vector<cd>& in, std::vector<cd>& out) {
      for (const cd& r : in) {
        const cd h = r * bw / 2.0, d = cvp::csqrt(h * h - wo2);
        out.push_back(h + d);
        out.push_back(h - d);
      }
    };
    split(f.z, g.z);
    split(f.p, g.p);
    g.z.insert(g.z.end(), degree, cd(0));
    g.k *= cvp::pow(bw, double(degree));
  }
  return g;
}

Zpk bilinear(const Zpk& f) {  // sampling frequency 2, as in MATLAB's designs
  const double fs2 = 4;
  Zpk g{{}, {}, f.k};
  cd num = 1, den = 1;
  for (const cd& z : f.z) { g.z.push_back((fs2 + z) / (fs2 - z)); num *= fs2 - z; }
  for (const cd& p : f.p) { g.p.push_back((fs2 + p) / (fs2 - p)); den *= fs2 - p; }
  g.z.insert(g.z.end(), f.p.size() - f.z.size(), cd(-1));
  g.k *= (num / den).real();
  return g;
}

arma::vec poly(const std::vector<cd>& r) {
  std::vector<cd> c{1.0};
  for (const cd& root : r) {
    c.push_back(0.0);
    for (std::size_t i = c.size() - 1; i > 0; --i) c[i] -= root * c[i - 1];
  }
  arma::vec out(c.size());
  for (std::size_t i = 0; i < c.size(); ++i) out(i) = c[i].real();
  return out;
}

arma::vec prewarp(const arma::vec& Wn, const char* fn) {
  if (Wn.is_empty() || Wn.n_elem > 2 || !arma::all(Wn > 0) || !arma::all(Wn < 1) ||
      (Wn.n_elem == 2 && Wn(0) >= Wn(1)))
    throw std::invalid_argument(std::string(fn) + ": cut-off frequencies must be increasing and inside (0, 1)");
  return 4 * arma::vec(arma::vec(pi * Wn / 2).transform([](double v) { return cvp::tan(v); }));
}

Ba design(const Zpk& prototype, const arma::vec& Wn, bool high, const char* fn) {
  const Zpk d = bilinear(transform(prototype, prewarp(Wn, fn), high));
  return Ba{d.k * poly(d.z), poly(d.p)};
}

// Order estimates: pre-warped stop-band edge of the equivalent low-pass prototype
double selectivity(const arma::vec& Wp, const arma::vec& Ws, arma::vec& P, const char* fn) {
  if (Wp.n_elem != Ws.n_elem) throw std::invalid_argument(std::string(fn) + ": Wp and Ws differ in length");
  P = arma::vec(pi * Wp / 2).transform([](double v) { return cvp::tan(v); });
  const arma::vec S = arma::vec(pi * Ws / 2).transform([](double v) { return cvp::tan(v); });
  if (!arma::all(Wp > 0) || !arma::all(Wp < 1) || !arma::all(Ws > 0) || !arma::all(Ws < 1))
    throw std::invalid_argument(std::string(fn) + ": edges must be inside (0, 1)");
  if (Wp.n_elem == 1) return Wp(0) < Ws(0) ? S(0) / P(0) : P(0) / S(0);
  if (!(Ws(0) < Wp(0) && Ws(1) > Wp(1)))
    throw std::invalid_argument(std::string(fn) + ": only band-pass edge pairs are supported");
  return arma::min(arma::abs((arma::square(S) - P(0) * P(1)) / (S * (P(0) - P(1)))));
}
}

namespace {
const IirEntry* find_design(bool elliptic, int n, double Rp, double Rs, const arma::vec& Wn, bool high) {
  for (const IirEntry& e : iir_table) {
    if (e.elliptic != elliptic || e.n != n || e.high != high || e.nw != int(Wn.n_elem)) continue;
    if (elliptic && (e.Rp != Rp || e.Rs != Rs)) continue;
    bool same = true;
    for (int i = 0; i < e.nw; ++i) same = same && std::abs(Wn(i) - e.Wn[i]) <= 1e-12 * e.Wn[i];
    if (same) return &e;
  }
  return nullptr;
}
Ba entry_ba(const IirEntry& e) { return Ba{arma::vec(e.b, e.nc), arma::vec(e.a, e.nc)}; }
}

arma::vec tabulated_zi(const arma::vec& b, const arma::vec& a) {
  for (const IirEntry& e : iir_table)
    if (e.zi && int(b.n_elem) == e.nc && int(a.n_elem) == e.nc &&
        std::equal(b.begin(), b.end(), e.b) && std::equal(a.begin(), a.end(), e.a))
      return arma::vec(e.zi, e.nc - 1);
  return arma::vec();
}

Ba butter(int n, const arma::vec& Wn, bool high, bool tabulated) {
  if (n < 1) throw std::invalid_argument("butter: order must be positive");
  if (high && Wn.n_elem != 1) throw std::invalid_argument("butter: band-stop is not supported");
  const arma::vec u = prewarp(Wn, "butter");
  if (tabulated)
    if (const IirEntry* e = find_design(false, n, 0, 0, Wn, high)) return entry_ba(*e);
  const Zpk d = bilinear(transform(butter_prototype(n), u, high));
  Ba out{poly(d.z), poly(d.p)};
  // MATLAB scales b for unit gain at DC, Nyquist or the band centre
  const double w = Wn.n_elem == 2 ? 2 * cvp::atan(std::sqrt(u(0) * u(1)) / 4) : high ? pi : 0.0;
  cd num = 0, den = 0;
  for (arma::uword i = 0; i < out.a.n_elem; ++i) {
    const cd e = cvp::polar(1.0, -w * double(i));
    num += out.b(i) * e;
    den += out.a(i) * e;
  }
  out.b *= std::abs(den / num);
  return out;
}

Ba ellip(int n, double Rp, double Rs, const arma::vec& Wn, bool high, bool tabulated) {
  if (n < 1 || Rp <= 0 || Rs <= Rp) throw std::invalid_argument("ellip: need n >= 1 and 0 < Rp < Rs");
  if (high && Wn.n_elem != 1) throw std::invalid_argument("ellip: band-stop is not supported");
  if (tabulated)
    if (const IirEntry* e = find_design(true, n, Rp, Rs, Wn, high)) return entry_ba(*e);
  return design(ellip_prototype(n, Rp, Rs), Wn, high, "ellip");
}

Ord ellipord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs) {
  arma::vec P;
  const double k = 1 / selectivity(Wp, Ws, P, "ellipord");
  const double m1 = (cvp::pow(10, 0.1 * Rp) - 1) / (cvp::pow(10, 0.1 * Rs) - 1);
  const double n = ellipk(k * k) * ellipkm1(m1) / (ellipkm1(k * k) * ellipk(m1));
  return Ord{int(std::ceil(n)), Wp};
}

Ord buttord(const arma::vec& Wp, const arma::vec& Ws, double Rp, double Rs) {
  arma::vec P;
  const double WA = selectivity(Wp, Ws, P, "buttord");
  const double stop = cvp::pow(10, 0.1 * Rs) - 1, pass = cvp::pow(10, 0.1 * Rp) - 1;
  const int n = int(std::ceil(cvp::log10(stop / pass) / (2 * cvp::log10(WA))));
  const double W0 = WA / cvp::pow(stop, 1.0 / (2 * n));  // meets the stop band exactly
  arma::vec WN;
  if (Wp.n_elem == 1) {
    WN = arma::vec{Wp(0) < Ws(0) ? W0 * P(0) : P(0) / W0};
  } else {
    const double bw = P(1) - P(0), centre = P(0) * P(1);
    const double root = std::sqrt(W0 * W0 / 4 * bw * bw + centre);
    WN = arma::sort(arma::vec{std::abs(W0 * bw / 2 + root), std::abs(-W0 * bw / 2 + root)});
  }
  return Ord{n, arma::vec(2 / pi * arma::vec(WN).transform([](double v) { return cvp::atan(v); }))};
}

}
