// Primitives reproducing MATLAB behaviour. Indices are 0-based here.
#pragma once
#include "cvp_arma.h"

namespace cvp {

// prim_net: one tansig hidden layer into one logsig output
struct Net { arma::mat IW, LW; arma::vec b1; double b2; };
arma::rowvec net_sim(const Net& net, const arma::mat& X);  // X: features x frames

// prim_stats
double median(const arma::vec& x);
double stddev(const arma::vec& x);                 // N-1
double skewness(const arma::vec& x);
arma::vec unwrap(const arma::vec& x);
arma::vec wrap(const arma::vec& x);                // misc/wrap.m
arma::vec polyfit(const arma::vec& x, const arma::vec& y, int n);  // descending powers
arma::vec mag2db(const arma::vec& x);
arma::vec frq2mel(const arma::vec& x);             // voicebox
arma::vec zerocros_b(const arma::vec& x);          // 1-based fractional crossing times

}
