#include "alg_spectrum.h"

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("gba2hspec: " + why); }
}

arma::cx_vec gba2hspec_frame(double g, const arma::vec& b, const arma::vec& a, long dftlen) {
  if (dftlen < 1) fail("dftlen must be positive");
  if (b.n_elem < 1 || a.n_elem < 1) fail("empty coefficient vector");
  const long half = dftlen % 2 == 0 ? dftlen / 2 + 1 : (dftlen - 1) / 2 + 1;
  arma::cx_vec S(half);
  if (b.n_elem == 1 && a.n_elem == 1) {
    S.fill(g * (b(0) / a(0)));
  } else if (b.n_elem == 1) {
    const arma::cx_vec A = fft(a, int(dftlen));
    for (long k = 0; k < half; ++k) S(k) = (g * b(0)) / A(k);
  } else if (a.n_elem == 1) {
    const arma::cx_vec B = fft(b, int(dftlen));
    for (long k = 0; k < half; ++k) S(k) = (g * B(k)) / a(0);
  } else {
    const arma::cx_vec B = fft(b, int(dftlen)), A = fft(a, int(dftlen));
    for (long k = 0; k < half; ++k) S(k) = (g * B(k)) / A(k);
  }
  return S;
}

arma::cx_mat gba2hspec_frames(const arma::vec& g, const arma::mat& b, const arma::mat& a, long dftlen) {
  if (dftlen < 1) fail("dftlen must be positive");
  const long F = std::max<long>({long(g.n_elem), long(b.n_rows), long(a.n_rows)});
  const long half = dftlen % 2 == 0 ? dftlen / 2 + 1 : (dftlen - 1) / 2 + 1;
  arma::cx_mat S(F, half);
  for (long k = 0; k < F; ++k) {
    if (k >= long(g.n_elem)) fail("index exceeds array bounds (g has fewer entries than frames)");
    if (!b.is_empty() && k >= long(b.n_rows)) fail("index exceeds array bounds (b has fewer rows than frames)");
    if (!a.is_empty() && k >= long(a.n_rows)) fail("index exceeds array bounds (a has fewer rows than frames)");
    const arma::vec bk = b.is_empty() ? arma::vec{1.0} : arma::vec(b.row(k).t());
    const arma::vec ak = a.is_empty() ? arma::vec{1.0} : arma::vec(a.row(k).t());
    if (b.is_empty() && a.is_empty()) S.row(k).fill(g(k));
    else S.row(k) = gba2hspec_frame(g(k), bk, ak, dftlen).st();
  }
  return S;
}

}
