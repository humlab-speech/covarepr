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

}
