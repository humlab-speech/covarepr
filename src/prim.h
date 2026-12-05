// Primitives reproducing MATLAB behaviour. Indices are 0-based here.
#pragma once
#include "cvp_arma.h"

namespace cvp {

// prim_net: one tansig hidden layer into one logsig output
struct Net { arma::mat IW, LW; arma::vec b1; double b2; };
arma::rowvec net_sim(const Net& net, const arma::mat& X);  // X: features x frames

}
