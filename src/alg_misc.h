// Small helpers of COVAREP's misc/ folder (plan M3). Errors start "<matlab_name>: ".
#pragma once
#include "alg_core.h"
#include "rng.h"

namespace cvp {

arma::mat circmap();                                                         // 64 x 3
arma::mat wrappednormpdf(const arma::mat& x, double m, double s, long N = 10);
arma::mat wrappednormcdf(const arma::mat& x, double m, double s, long N = 10);
// Mean direction and spread of angles along dim (1: columns, 2: rows)
struct WrappedNorm { arma::vec m, s; };
WrappedNorm wrappednormestim(const arma::mat& angles, int dim = 1);
// n draws; pregen: interpolate a once-computed inverse cdf (cached in the process)
arma::vec wrappednormrnd(double mu, double sigma, long n, bool pregen, Rng& rng);
arma::cx_vec delay2spec(double delay, long dftlen);
arma::cx_vec spec2hspec(const arma::cx_vec& S);                              // even length only, as the .m
arma::vec replacezeros(const arma::vec& x, Rng& rng);
arma::cx_vec spec_derivative(long dftlen, double fs);
arma::cx_vec hspec2minphaseloghspec(const arma::cx_vec& X);
arma::cx_vec hspec2minphasehspec(const arma::cx_vec& X);
struct MinPhase { arma::cx_vec M, lM; };
MinPhase spec2minphasespec(const arma::cx_vec& X);
// Linear interpolation of increasing x at increasing xi; yid outside [x(0), x(end)]
arma::vec interp1ordered(const arma::vec& x, const arma::vec& y, const arma::vec& xi, double yid);

}
