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
