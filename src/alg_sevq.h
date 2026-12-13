// SE-VQ glottal closure instant detection (plan M1). se_vq_varf0 is not ported: it calls
// create_continuous_smooth_f0, which does not exist in COVAREP.
#pragma once
#include "alg_core.h"

namespace cvp {

struct SeVq { arma::vec gci; bool tabulated; };      // gci in seconds
// creak: empty, or a vector as long as x (1 where creaky voice was detected) enabling the post-processing.
SeVq se_vq(const arma::vec& x, double fs, double F0mean, const arma::vec& creak = arma::vec());

}
