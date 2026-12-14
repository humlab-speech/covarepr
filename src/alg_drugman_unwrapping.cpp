#include "alg_spectrum.h"
#include "prim_math.h"
#include <algorithm>
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("drugmanunwrapping: " + why); }
using V = std::vector<double>;

V polyder(const V& p) {
  const long nd = p.size();
  if (nd <= 1) return V{0.0};
  V d(nd - 1);
  for (long i = 0; i < nd - 1; ++i) d[i] = p[i] * double(nd - 1 - i);
  size_t first = 0;
  while (first + 1 < d.size() && d[first] == 0) ++first;   // strip leading zeros, keep one
  return V(d.begin() + first, d.end());
}
bool all_zero(const V& q) {   // MATLAB `if Q==0` (empty is false)
  if (q.empty()) return false;
  for (double v : q) if (v != 0) return false;
  return true;
}

// ModifiedSchurCohn: number of reflection coefficients of magnitude above one
long schur_cohn(V P, Rng& rng) {
  while (!P.empty() && P[0] == 0) P.erase(P.begin());
  if (P.empty()) fail("the signal is all zeros");
  const long n = long(P.size()) - 1;
  V Pj = P;
  long outside = 0;
  for (long j = n; j >= 1; --j) {
    bool success = false;
    int ntry = 0;
    double kj = 0;
    long guard = 0;
    while (!success) {
      if (++guard > 100000) fail("the Schur-Cohn recursion did not terminate");
      if (j % 50 == 0) {
        double m = 0;
        for (double v : Pj) m = std::max(m, std::abs(v));
        for (double& v : Pj) v /= m;
      }
      V Pj_(Pj.rbegin(), Pj.rend());
      kj = -Pj.back() / Pj_.back();
      V Q(Pj.size());
      for (size_t i = 0; i < Q.size(); ++i) Q[i] = Pj[i] + kj * Pj_[i];
      Q.pop_back();
      long itmp = 0;
      if (Q.size() > 1) {
        while (Q.back() == 0) {
          if (Q.size() > 1) { Q.pop_back(); ++itmp; }
          else { Q = V{0.0}; break; }
        }
      }
      success = true;
      if (std::abs(kj) < 1) Pj = Q;
      else if (std::abs(kj) > 1) Pj = V(Q.rbegin(), Q.rend());
      else {
        if (all_zero(Q)) Pj = polyder(Pj);
        else if (ntry == 0) {
          const double Ctmp = rng.uniform();
          Q.insert(Q.begin(), size_t(itmp + 1), 0.0);
          V next(Pj.size());
          for (size_t i = 0; i < next.size(); ++i) next[i] = Q[i] + (1 / Ctmp * Pj[i] + kj * Ctmp * Pj_[i]);
          Pj = next;
          success = false;
          ++ntry;
        } else { Pj = polyder(Pj); success = false; }
      }
    }
    if (std::abs(kj) > 1) ++outside;
    if (Pj.size() == 1) break;
  }
  return outside;
}
}

Unwrapped drugman_unwrapping(const arma::vec& x, long Nfft, Rng& rng) {
  if (x.n_elem < 1) fail("empty signal");
  if (Nfft <= 0) Nfft = long(std::pow(2.0, nextpow2(double(x.n_elem))));
  Unwrapped out{arma::vec(), false, false};
  const long Nref = schur_cohn(V(x.begin(), x.end()), rng);
  if (Nfft % 2 != 0) { ++Nfft; out.nfft_corrected = true; }
  long N_OUC = -1000, ind = 1;
  const long Nfft_init = Nfft;
  arma::vec ph;
  while (std::abs(N_OUC - Nref) > 1) {
    const int n = int(Nfft);
    const arma::cx_vec half = fft_real(x, n);   // lower half, exactly conjugate-symmetric spectrum
    arma::vec ang(n);
    for (int k = 0; k < n; ++k) ang(k) = std::arg(k < int(half.n_elem) ? half(k) : std::conj(half(n - k)));
    ph = unwrap(ang);
    N_OUC = -long(std::round(ph(n / 2) / 3.14159265358979323846));
    Nfft = 2 * Nfft;
    ++ind;
    if (ind == 12) { out.not_converged = true; break; }
  }
  const long Nfft_final = Nfft / 2;
  ph -= ph(0);
  const long step = Nfft_final / Nfft_init;
  const long m = (ph.n_elem + step - 1) / step;
  out.ph.set_size(m);
  for (long i = 0; i < m; ++i) out.ph(i) = ph(i * step);
  return out;
}

}
