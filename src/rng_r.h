// R's generator behind cvp::Rng, for the Rcpp bindings (Rcpp::export wraps calls in RNGScope).
 #pragma once
 #include "cvp_fp.h"
 #include "rng.h"
#include <Rcpp.h>

namespace cvp {
class RRng : public Rng {
 public:
  double uniform() override { return R::unif_rand(); }
  double normal() override { return R::norm_rand(); }
};
}
