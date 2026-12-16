#include "alg_vq.h"
#include "prim_math.h"
#include <cmath>

namespace cvp {

arma::mat mdq(const arma::vec& res, double fs, const arma::vec& gci_s, int threads) {
  if (!gci_s.is_finite()) throw std::invalid_argument("mdq: GCI must be finite");
  arma::vec rounded(gci_s.n_elem);
  for (arma::uword k = 0; k < gci_s.n_elem; ++k) rounded(k) = std::round(gci_s(k) * fs) + 1;
  const arma::vec G = unique(rounded).c;
  const arma::uword ng = G.n_elem;
  if (ng == 1) throw std::invalid_argument("mdq: at least two distinct GCIs are needed (MATLAB: index exceeds array)");
  const arma::vec scales = arma::regspace(2, 6);   // 2000, 1000, 500, 250, 125 Hz
  const double searchRate = 0.2;
  arma::vec m(ng, arma::fill::zeros);
  const arma::mat yn = do_daless_decomp(res, fs, scales, threads).y_norm;
  const double N = static_cast<double>(res.n_elem);
  for (arma::uword n = 0; n < ng; ++n) {
    const double T0 = n == 0 ? G(1) - G(0) : G(n) - G(n - 1);
    const double searchLen = std::round(searchRate * T0);
    if (G(n) - T0 > 0 && G(n) + T0 <= N) {
      const long start = static_cast<long>(G(n) - searchLen), finish = static_cast<long>(G(n) + searchLen);
      const double midpoint = searchLen;
      double sum = 0;
      for (arma::uword k = 0; k < scales.n_elem; ++k) {
        long idx = 1;                        // MATLAB max: first maximum, 1 if all NaN
        double best = arma::datum::nan;
        for (long c = start; c <= finish; ++c) {
          const double v = yn(k, c - 1);
          if (!std::isnan(v) && (std::isnan(best) || v > best)) { best = v; idx = c - start + 1; }
        }
        sum += std::abs(midpoint - idx);
      }
      m(n) = sum / scales.n_elem / T0;
    }
  }
  arma::mat out(ng, 2);
  for (arma::uword n = 0; n < ng; ++n) { out(n, 0) = (G(n) - 1) / fs; out(n, 1) = m(n); }
  return out;
}

}
