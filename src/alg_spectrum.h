// Fan-chirp transform (plan M2). Errors start "fcht: " or "fchtgram: ".
#pragma once
#include "alg_core.h"

namespace cvp {

// spectrum/fcht.m. N <= 0: N = length(x). ks empty: all FFT-ordered bins. N < length(x) errors (the .m truncates x but not M)
arma::cx_vec fcht(const arma::vec& x, double ahat, long N, const arma::vec& ks = arma::vec());

struct Fchtgram { arma::cx_mat X; arma::vec F, T, as; };
// spectrum/fchtgram.m; f0s is N-by-2 [s, Hz]
Fchtgram fchtgram(const arma::vec& x, const arma::vec& win, long noverlap, long dftlen, double fs, const arma::mat& f0s);

}

namespace cvp {

// envelope/gba2hspec.m for one frame: gain g, MA coefficients b, AR coefficients a (a vector of length 1 is a gain);
// half spectrum of dftlen/2+1 (even) or (dftlen-1)/2+1 (odd) bins. Errors start "gba2hspec: "
arma::cx_vec gba2hspec_frame(double g, const arma::vec& b, const arma::vec& a, long dftlen);
// Multi-frame form (one frame per row of b and a; either may be empty). g has one value per frame.
arma::cx_mat gba2hspec_frames(const arma::vec& g, const arma::mat& b, const arma::mat& a, long dftlen);

// The iteration of envelope/env_te.m on one full log-amplitude spectrum per column of A. win: the half smoothing
// window of length order + 1 (empty: no window). lV: half spectra (one column each) of the final cepstra; cc: final
// cepstra of the columns that never converged; n: iterations. Errors start "env_te: "
struct EnvTeIter { arma::cx_mat lV; arma::mat cc; int n; };
EnvTeIter env_te_iterate(const arma::mat& A, int order, const arma::vec& win, int maxit, double dblim, int threads = 1);

}

#include "rng.h"
namespace cvp {

struct Unwrapped { arma::vec ph; bool nfft_corrected, not_converged; };
// spectrum/drugmanunwrapping.m. Nfft <= 0: next power of two of length(x). rng supplies rand(1) of the Schur-Cohn
// degenerate branch (|k| == 1). Errors start "drugmanunwrapping: "
Unwrapped drugman_unwrapping(const arma::vec& x, long Nfft, Rng& rng);

}
