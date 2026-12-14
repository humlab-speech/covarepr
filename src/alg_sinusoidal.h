// Helpers of COVAREP's sinusoidal/ folder (plan M4). Errors start "<matlab_name>: ".
#pragma once
#include "alg_misc.h"
#include "alg_glottal.h"
#include "alg_vad.h"

namespace cvp {

// Bandwidth in Hz of the main lobe of a window (private/mainlobebw)
double mainlobebw(const arma::vec& win, double fs);


struct RdFit { double Rd, err; };
// Rd of one frame (rd_msp): M is the half harmonic spectrum (DC first); method 1 grid search, 2 Brent
RdFit rd_msp_frame(const arma::cx_vec& M, double fs, double f0, int search_method);

}
