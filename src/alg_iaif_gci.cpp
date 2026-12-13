#include "alg_core.h"
#include <algorithm>

namespace cvp {

IaifTrack iaif_gci(const arma::vec& x, double fs, const arma::vec& times, int p_vt, int p_gl, double d, int hpfilt) {
  const long N = times.n_elem, length = x.n_elem;
  if (p_vt < 0 || p_gl < 0) throw std::invalid_argument("iaif_gci: orders must be >= 0");
  if (N == 1) throw std::invalid_argument("iaif_gci: a single GCI gives no period");
  arma::vec GCI(N);
  for (long n = 0; n < N; ++n) {
    GCI(n) = std::round(times(n) * fs);
    if (!std::isfinite(GCI(n)) || std::abs(GCI(n)) > 1e12) throw std::invalid_argument("iaif_gci: GCIs must be finite");
  }
  IaifTrack out{arma::vec(length, arma::fill::zeros), arma::vec(length, arma::fill::zeros),
                arma::mat(p_vt + 1, N, arma::fill::zeros), arma::mat(p_gl + 1, N, arma::fill::zeros)};
  arma::vec hpfilter;
  for (long n = 0; n < N; ++n) {
    const long period = n == 0 ? long(GCI(1) - GCI(0)) : long(GCI(n) - GCI(n - 1));
    long start = long(GCI(n)) - period, stop = long(GCI(n)) + period;  // 1-based
    start = std::max(start, 1L);
    stop = std::min(stop, length);
    arma::vec frame;
    if (stop >= start) {
      frame = x.subvec(start - 1, stop - 1);
      frame %= hanning(frame.n_elem);
    }
    const Iaif r = iaif(frame, fs, p_vt, p_gl, d, hpfilt, hpfilter);
    hpfilter = r.hpfilter;
    if (r.g.is_empty()) continue;
    out.a.col(n) = r.a.t();
    out.ag.col(n) = r.ag.t();
    out.g.subvec(start - 1, stop - 1) += r.g;
    out.gd.subvec(start - 1, stop - 1) += r.dg;
  }
  return out;
}

}
