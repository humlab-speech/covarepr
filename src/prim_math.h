// Small MATLAB numerical primitives added for phases 3-8 (plan F3). See prim.h for the rest.
#pragma once
#include "prim.h"

namespace cvp {

arma::vec conv(const arma::vec& a, const arma::vec& b);          // full convolution
struct Unique { arma::vec c; arma::uvec ia; };                     // ia: 0-based first occurrences
Unique unique(const arma::vec& x);                                 // sorted; every NaN kept (as MATLAB)
int nextpow2(double n);
arma::mat toeplitz(const arma::vec& r);                            // symmetric
arma::cx_vec poly(const arma::cx_vec& roots);
double corrcoef2(const arma::vec& x, const arma::vec& y);          // corrcoef(x,y)(1,2)

// FFT of a real signal (zero-padded or truncated to n) whose output is exactly conjugate-symmetric, as MATLAB's:
// equal-magnitude mirror bins compare equal, which decides peak picking (plan: get_vq_params). Lower half kept.
arma::cx_vec fft_real(const arma::vec& x, int n);

struct Spectrogram { arma::cx_mat S; arma::vec f, t; };
// MATLAB spectrogram(x, window, noverlap, nfft, fs) for real x: one-sided STFT, no scaling.
// Frames start at 0, 1*(nwin-noverlap), ...; t = frame centres in s.
Spectrogram spectrogram(const arma::vec& x, const arma::vec& window, int noverlap, int nfft, double fs);

struct Zero { double x, fval; int exitflag; };                     // exitflag as MATLAB: 1, -3 (NaN/Inf), -5, -6
// MATLAB fzero (R2025b, default options, TolX = eps). x0: one starting guess (bracket search) or [a b].
// A bracket without a sign change throws "fzero: ...".
Zero fzero(const std::function<double(double)>& f, const arma::vec& x0, double tol = 2.220446049250313e-16);

}
