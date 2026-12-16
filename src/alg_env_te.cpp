#include "alg_spectrum.h"
#include "pocketfft_hdronly.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <string>
#include <vector>

namespace cvp {

// The iteration of envelope/env_te.m, one spectrum per column of A (full length N, log amplitude). MATLAB's
// ifft(A, 'symmetric') reads the bins 0..N/2 only and its fft of the real cepstrum is exactly conjugate-symmetric;
// the real transforms here do the same. Spectra are independent, so the result does not depend on the threads.
EnvTeIter env_te_iterate(const arma::mat& A_in, int order, const arma::vec& win, int maxit, double dblim, int threads) {
  const arma::uword N = A_in.n_rows, nc = A_in.n_cols, half = N / 2 + 1;
  if (N < 4 || order < 1 || 2 * static_cast<arma::uword>(order) + 2 > N + 1)
    throw std::invalid_argument("env_te: order must be between 1 and dftlen/2 - 1");
  if (maxit < 1) throw std::invalid_argument("env_te: maxit must be at least 1");
  const bool smooth = !win.is_empty();
  const pocketfft::detail::pocketfft_r<double> plan(N);
  EnvTeIter r;
  r.lV.set_size(half, nc);
  arma::mat ccs(order + 1, nc);
  std::vector<int> iters(nc);
  bool failed = false;
  std::string error;
  (void)threads;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads) if (threads > 1 && nc > 1)
#endif
  for (arma::uword c = 0; c < nc; ++c) {
    try {
      std::vector<double> A(A_in.colptr(c), A_in.colptr(c) + N), A0 = A, buf(N), cc(order + 1, 0.0), ccp(order + 1);
      int n = 0;
      bool conv = false;
      while (n < maxit) {
        // cca = ifft(A, 'symmetric'): packed half spectrum A_0, (A_k, 0)..., A_{N/2}
        buf[0] = A[0];
        for (arma::uword k = 1; 2 * k < N + 1 && 2 * k - 1 < N; ++k) {
          buf[2 * k - 1] = A[k];
          if (2 * k < N) buf[2 * k] = 0.0;
        }
        plan.exec(buf.data(), 1.0 / double(N), false);
        ccp[0] = buf[0];
        for (int k = 1; k <= order; ++k) ccp[k] = 2 * buf[k];
        if (smooth) {
          double eo = 0, ei = 0;
          for (arma::uword k = order + 1; k + 1 <= N / 2; ++k) { const double v = 2 * buf[k]; eo += v * v; }
          for (int k = 0; k <= order; ++k) ei += ccp[k] * ccp[k];
          eo = std::sqrt(eo); ei = std::sqrt(ei);
          const double lambda = (ei + eo) / ei;
          for (int k = 0; k <= order; ++k) cc[k] = (lambda * win(k)) * (ccp[k] - cc[k]) + cc[k];  // Eq. (5)
        } else cc = ccp;
        // lV = fft(cc, N): packed r0, (r_k, i_k)..., [r_{N/2}]
        std::fill(buf.begin(), buf.end(), 0.0);
        std::copy(cc.begin(), cc.end(), buf.begin());
        plan.exec(buf.data(), 1.0, true);
        // A = max(A, real(lV)); max_diff = max(A0 - real(lV)): MATLAB's max skips NaN
        double maxdiff = -arma::datum::inf;
        bool any = false;
        for (arma::uword k = 0; k < N; ++k) {
          const arma::uword m = k < half ? k : N - k;   // Re(lV) is symmetric
          const double re = m == 0 ? buf[0] : buf[2 * m - 1];
          if (std::isnan(A[k]) || re > A[k]) A[k] = re;
          const double d = A0[k] - re;
          if (!std::isnan(d)) { any = true; if (d > maxdiff) maxdiff = d; }
        }
        ++n;
        conv = any && maxdiff <= dblim;
        if (conv || n == maxit) {
          std::complex<double>* out = r.lV.colptr(c);
          out[0] = {buf[0], 0.0};
          for (arma::uword k = 1; k < half; ++k)
            out[k] = {buf[2 * k - 1], 2 * k < N ? buf[2 * k] : 0.0};
        }
        if (conv) break;
      }
      iters[c] = conv ? n : -1;
      for (int k = 0; k <= order; ++k) ccs(k, c) = cc[k];
    } catch (const std::exception& e) {
#ifdef _OPENMP
#pragma omp critical
#endif
      { failed = true; error = e.what(); }
    }
  }
  if (failed) throw std::runtime_error(error);
  // MATLAB loops until every spectrum has converged; spectra converging in the last pass while others never do
  // make its final assignment fail
  int n = 0;
  bool never = false, last = false;
  for (int it : iters) { if (it < 0) never = true; else { n = std::max(n, it); last = last || it == maxit; } }
  if (never && last) throw std::invalid_argument("env_te: rows converged in the last iteration while others did not (COVAREP's assignment fails)");
  if (never) n = maxit;
  r.n = n;
  std::vector<arma::uword> keep;
  for (arma::uword c = 0; c < nc; ++c) if (iters[c] < 0) keep.push_back(c);
  r.cc = ccs.cols(arma::uvec(keep));
  return r;
}

}
