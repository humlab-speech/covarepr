// [[Rcpp::depends(RcppArmadillo)]]
#include "alg_sinusoidal.h"

// [[Rcpp::export]]
double cvp_mainlobebw_raw(const arma::vec& win, double fs) { return cvp::mainlobebw(win, fs); }
