#include "alg_spectrum.h"
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const char* who, const std::string& why) { throw std::runtime_error(std::string(who) + ": " + why); }
const double pi = 3.14159265358979323846;
}

arma::cx_vec fcht(const arma::vec& x, double ahat, long N, const arma::vec& ks_in) {
  const long M = x.n_elem;
  if (N <= 0) N = M;
  if (N < M) fail("fcht", "the requested spectrum size is smaller than the signal (MATLAB: array size mismatch)");
  if (M < 1) fail("fcht", "empty signal");
  if (!ks_in.is_empty() && long(ks_in.n_elem) != N) fail("fcht", "ks must have N elements (MATLAB: incompatible sizes)");
  arma::vec ks = ks_in;
  if (ks.is_empty()) {   // FFT order: 0, 1, .., then the negative frequencies
    ks.set_size(N);
    if (N % 2 == 0) { for (long k = 0; k < N; ++k) ks(k) = k <= N / 2 ? double(k) : double(k - N); }
    else { for (long k = 0; k < N; ++k) ks(k) = k <= (N - 1) / 2 ? double(k) : double(k - N); }
  }
  arma::vec w(M), r(M);
  for (long i = 0; i < M; ++i) {
    const double n = -(double(M) - 1) / 2 + double(i);
    w(i) = (1 + 0.5 * ahat * n) * n;
    r(i) = x(i) * std::sqrt(std::abs(1 + ahat * n));
  }
  arma::cx_vec X(ks.n_elem);
  for (arma::uword k = 0; k < ks.n_elem; ++k) {
    const double c = (-2 * pi / double(N)) * ks(k);
    std::complex<double> s = 0.0;
    for (long i = 0; i < M; ++i) {
      const double E = c * w(i);
      s += r(i) * std::complex<double>(std::cos(E), std::sin(E));
    }
    X(k) = s;
  }
  return X;
}

Fchtgram fchtgram(const arma::vec& x, const arma::vec& win, long noverlap, long dftlen, double fs, const arma::mat& f0s) {
  const long winlen = win.n_elem, len = x.n_elem;
  if (dftlen < 2 || dftlen % 2) fail("fchtgram", "dftlen must be even");
  if (winlen < 1 || winlen - noverlap < 1) fail("fchtgram", "noverlap must be smaller than the window");
  if (f0s.n_cols != 2 || f0s.n_rows < 2) fail("fchtgram", "f0s must be an N-by-2 matrix with at least two rows");
  Fchtgram out;
  out.F.set_size(dftlen / 2 + 1);
  for (long k = 0; k <= dftlen / 2; ++k) out.F(k) = fs * double(k) / double(dftlen);
  std::vector<double> T;
  for (long ind = 1;; ++ind) {
    const long last = (ind - 1) * (winlen - noverlap) + winlen;
    if (last > len) break;
    if (winlen % 2 == 0) fail("fchtgram", "the window length must be odd (MATLAB: non-integer subscript)");
    const long first = (ind - 1) * (winlen - noverlap) + 1;
    T.push_back((double(first + (winlen - 1) / 2) - 1) / fs);
  }
  out.T = arma::vec(T);
  const long nt = T.size();
  if (nt > 0 && dftlen < winlen) fail("fchtgram", "dftlen smaller than the window (MATLAB: array size mismatch)");
  out.as.ones(nt);
  out.X.zeros(dftlen / 2 + 1, nt);
  if (nt == 0) return out;
  const arma::vec f0 = interp1(arma::vec(f0s.col(0)), arma::vec(f0s.col(1)), out.T, Interp::linear, true, arma::datum::nan);
  for (long ind = 0; ind < nt; ++ind) {
    double a = 0;
    if (ind != 0 && ind != nt - 1) a = (1 / f0(ind)) * (f0(ind + 1) - f0(ind - 1)) / (out.T(ind + 1) - out.T(ind - 1));
    a = a / fs;
    out.as(ind) = a;
    const arma::vec seg = x.subvec(ind * (winlen - noverlap), ind * (winlen - noverlap) + winlen - 1) % win;
    const arma::cx_vec Xs = fcht(seg, a, dftlen);
    out.X.col(ind) = Xs.subvec(0, dftlen / 2);
  }
  return out;
}

}
