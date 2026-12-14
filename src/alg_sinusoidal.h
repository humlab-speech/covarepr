// Helpers of COVAREP's sinusoidal/ folder (plan M4). Errors start "<matlab_name>: ".
#pragma once
#include "alg_misc.h"

namespace cvp {

// Bandwidth in Hz of the main lobe of a window (private/mainlobebw)
double mainlobebw(const arma::vec& win, double fs);

}
