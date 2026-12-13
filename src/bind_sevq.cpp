// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_sevq.h"

// [[Rcpp::export]]
Rcpp::List cvp_se_vq_raw(const arma::vec& x, double fs, double F0mean, const arma::vec& creak) {
  const cvp::SeVq r = cvp::se_vq(x, fs, F0mean, creak);
  return Rcpp::List::create(Rcpp::Named("GCI") = r.gci, Rcpp::Named("tabulated") = r.tabulated);
}
