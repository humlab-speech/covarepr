#include "alg_glottal.h"
#include <cmath>
#include <complex>

namespace cvp {

Rd2 Rd2tetpta(const arma::vec& Rd) {
  const arma::vec Rap = (-1 + 4.8 * Rd) / 100;
  const arma::vec Rkp = (22.4 + 11.8 * Rd) / 100;
  const arma::vec Rgp = 1 / (4 * ((0.11 * Rd / (0.5 + 1.2 * Rkp)) - Rap) / Rkp);
  Rd2 r;
  r.tp = 1 / (2 * Rgp);
  r.te = r.tp % (Rkp + 1);
  r.ta = Rap;
  return r;
}

arma::cx_vec gfm_spec_lf(const arma::vec& f, double fs, double T0, double Ee, double te, double tp, double ta) {
  using cd = std::complex<double>;
  const double Te = te * T0, Tp = tp * T0, Ta = ta * T0, wg = M_PI / Tp;
  const double eps = std::numeric_limits<double>::epsilon();
  auto fb = [&](double e) { return 1 - std::exp(-e * (T0 - Te)) - e * Ta; };
  const double e = fzero(fb, arma::vec{1 / (Ta + eps)}).x;
  const double A = (1 - std::exp(-e * (T0 - Te))) / (e * e * Ta) - (T0 - Te) * std::exp(-e * (T0 - Te)) / (e * Ta);
  auto fa = [&](double a) {
    return (a * a + wg * wg) * std::sin(wg * Te) * A + wg * std::exp(-a * Te) + a * std::sin(wg * Te) - wg * std::cos(wg * Te);
  };
  const double x[] = {0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9};
  auto sgn = [](double v) { return v > 0 ? 1.0 : v < 0 ? -1.0 : v == 0 ? 0.0 : arma::datum::nan; };
  int idx = -1;
  for (int i = 0; i < 9; ++i)
    if (sgn(fa(x[i + 1])) - sgn(fa(x[i])) != 0) { idx = i; break; }   // NaN counts as nonzero, as find()
  if (idx < 0) throw std::invalid_argument("gfm_spec_lf: no sign change in the search for a");
  const double a = fzero(fa, arma::vec{x[idx], x[idx + 1]}).x;
  const double E0 = -Ee / (std::exp(a * Te) * std::sin(wg * Te));
  arma::cx_vec G(f.n_elem);
  for (arma::uword k = 0; k < f.n_elem; ++k) {
    const cd jw = cd(0, 1) * 2.0 * M_PI * f(k);
    const cd P1 = E0 * (1.0 / ((a - jw) * (a - jw) + wg * wg));
    const cd P2 = wg + std::exp((a - jw) * Te) * ((a - jw) * std::sin(wg * Te) - wg * std::cos(wg * Te));
    const cd P3 = Ee * (std::exp(-jw * Te) / ((e * Ta * jw) * (e + jw)));
    const cd P4 = e * (1 - e * Ta) * (1.0 - std::exp(-jw * (T0 - Te))) - e * Ta * jw;
    G(k) = fs * (P1 * P2 + P3 * P4);
  }
  return G;
}

}
