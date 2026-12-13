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

}
