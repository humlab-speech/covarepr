// R's generator behind cvp::Rng, plus a test hook. Rcpp::export wraps calls in RNGScope.
// [[Rcpp::depends(RcppArmadillo)]]
#include "rng.h"
#include <Rcpp.h>

namespace cvp {
class RRng : public Rng {
 public:
  double uniform() override { return R::unif_rand(); }
  double normal() override { return R::norm_rand(); }
};
}

// n draws of each kind through cvp::Rng: replayed from `u`/`nrm` when either is given, else from R's generator.
// [[Rcpp::export]]
Rcpp::List cvp_rng_test(int n, const std::vector<double>& u, const std::vector<double>& nrm) {
  cvp::RRng r_rng;
  cvp::SeqRng seq(u, nrm);
  cvp::Rng& rng = (u.empty() && nrm.empty()) ? static_cast<cvp::Rng&>(r_rng) : static_cast<cvp::Rng&>(seq);
  std::vector<double> a, b;
  try {
    for (int i = 0; i < n; ++i) { a.push_back(rng.uniform()); b.push_back(rng.normal()); }
  } catch (const std::exception& e) { Rcpp::stop(e.what()); }
  return Rcpp::List::create(Rcpp::Named("u") = a, Rcpp::Named("n") = b);
}
