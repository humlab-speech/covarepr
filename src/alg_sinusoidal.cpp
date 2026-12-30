#include "alg_sinusoidal.h"
#include <algorithm>
#include <cmath>
#include <complex>

namespace cvp {

double mainlobebw(const arma::vec& win, double fs) {
  const long winlen = static_cast<long>(win.n_elem);
  if (winlen < 2) throw std::invalid_argument("mainlobebw: the window needs at least two samples");
  const long dftlen = 1L << (static_cast<long>(std::ceil(std::log2(static_cast<double>(winlen)))) + 2);
  arma::cx_vec W = arma::fft(arma::cx_vec(arma::join_cols(win, arma::zeros(dftlen - winlen)), arma::zeros(dftlen)));
  W %= delay2spec((winlen - 1) / 2.0, dftlen);
  long B1 = -1;   // first 1-based bin with a negative real part, minus 2 (MATLAB: empty -> fminbnd fails)
  for (long k = 0; k < dftlen; ++k)
    if (W(k).real() != std::abs(W(k).real())) { B1 = k + 1 - 2; break; }
  if (B1 == -1 && W(0).real() == std::abs(W(0).real())) {
    bool any = false;
    for (long k = 0; k < dftlen && !any; ++k) any = W(k).real() != std::abs(W(k).real());
    if (!any) throw std::runtime_error("mainlobebw: the window spectrum never goes negative");
  }
  arma::vec mag(dftlen / 2);
  for (long k = 0; k < dftlen / 2; ++k) mag(k) = -cvp::cabs(W(k));
  const Peaks pk = v_findpeaks(mag, false, false, -1);
  if (pk.k.n_elem == 0) throw std::runtime_error("mainlobebw: no peak in the window spectrum");
  const double B2 = pk.k(0);                               // 0-based index = MATLAB's B2(1) - 1
  const double B0 = std::min(static_cast<double>(B1), B2);
  const arma::vec n = arma::regspace(-(winlen - 1) / 2.0, (winlen - 1) / 2.0);
  auto fourierconv = [&](double k) {
    std::complex<double> e = 0;
    for (long i = 0; i < winlen; ++i)
      e += win(i) * cvp::exp(std::complex<double>(0, -2 * M_PI * k / dftlen * n(i)));
    return std::abs(e.real());
  };
  const Min m = fminbnd(fourierconv, B0 - 1, B0 + 1, 0.01 / fs, 500);
  if (m.exitflag < 0) throw std::runtime_error("mainlobebw: cannot find the bandwidth of this window");
  return 2 * fs * m.x / dftlen;
}


namespace {
double optimfn_rd(double Rd, double fs, double f0, const arma::cx_vec& M) {
  const arma::uword K = M.n_elem;
  const Rd2 t = Rd2tetpta(arma::vec{Rd});
  arma::vec fk(K - 1);
  for (arma::uword k = 0; k + 1 < K; ++k) fk(k) = f0 * (k + 1.0);
  const arma::cx_vec G = gfm_spec_lf(fk, fs, 1 / f0, 1, t.te(0), t.tp(0), t.ta(0));
  arma::cx_vec N(K);
  N(0) = M(0) / std::complex<double>(std::numeric_limits<double>::epsilon(), 0);
  for (arma::uword k = 1; k < K; ++k) N(k) = M(k) / G(k - 1);
  N(K - 1) = std::abs(N(K - 2));
  N(0) = std::abs(N(1));
  arma::cx_mat row(1, K);                        // hspec2spec of a column conjugates it
  for (arma::uword k = 0; k < K; ++k) row(0, k) = std::conj(N(k));
  const arma::cx_vec full = arma::cx_vec(hspec2spec(row, true).row(0).st());
  const arma::cx_vec R = full / spec2minphasespec(full).M;
  const arma::uword o = std::min<arma::uword>(R.n_elem - 1, 8);
  arma::vec P(o + 1);
  for (arma::uword i = 0; i <= o; ++i) P(i) = cvp::arg(R(i));
  arma::vec d(o);
  for (arma::uword i = 0; i < o; ++i) d(i) = P(i + 1) - P(i) - P(1);
  const arma::vec w = wrap(d);
  if (o < 3) return arma::datum::nan;            // mean of an empty range
  return arma::mean(arma::square(w.subvec(1, o - 1)));
}
}

RdFit rd_msp_frame(const arma::cx_vec& M, double fs, double f0, int search_method) {
  if (M.n_elem < 3) throw std::invalid_argument("rd_msp: the harmonic model needs at least three components");
  const double lo = 0.3, hi = 2.5;
  auto f = [&](double Rd) { return optimfn_rd(Rd, fs, f0, M); };
  RdFit r;
  if (search_method == 1) {
    double best = arma::datum::inf; r.Rd = arma::datum::nan; r.err = arma::datum::nan;
    for (int k = 0; k <= 22; ++k) {
      const double Rd = k == 22 ? hi : lo + k * 0.1;
      const double e = f(Rd);
      if (k == 0 || e < best) { best = e; r.Rd = Rd; r.err = e; }   // min(): first of equal, NaN never wins
    }
  } else if (search_method == 2) {
    const Min m = fminbnd(f, lo, hi, 0.01, 32);
    r.Rd = m.x; r.err = m.fval;
  } else throw std::invalid_argument("rd_msp: search_method must be 1 or 2");
  return r;
}


arma::ivec nearest_first(const arma::vec& k, const arma::vec& t) {
  const long P = k.n_elem;
  arma::ivec out(t.n_elem);
  bool sorted = !k.has_nan();
  for (long j = 1; sorted && j < P; ++j) sorted = k(j - 1) <= k(j);
  for (arma::uword q = 0; q < t.n_elem; ++q) {
    const double tq = t(q);
    long best = -1;
    double bd = arma::datum::nan;
    if (sorted && !std::isnan(tq)) {
      // |k - t| is non-increasing below t and non-decreasing from t on (rounding is monotone): the first
      // minimum is the leftmost of the equal values below t, or the first k >= t
      const long pos = std::lower_bound(k.begin(), k.end(), tq) - k.begin();
      if (pos > 0) {
        long j = pos - 1;
        const double dl = std::abs(k(j) - tq);
        while (j > 0 && std::abs(k(j - 1) - tq) == dl) --j;
        best = j; bd = dl;
      }
      if (pos < P) {
        const double dr = std::abs(k(pos) - tq);
        if (best < 0 || dr < bd) { best = pos; bd = dr; }
      }
    } else {
      for (long j = 0; j < P; ++j) {
        const double d = std::abs(k(j) - tq);
        if (!std::isnan(d) && (best < 0 || d < bd)) { best = j; bd = d; }
      }
    }
    out(q) = best;
  }
  return out;
}

}
