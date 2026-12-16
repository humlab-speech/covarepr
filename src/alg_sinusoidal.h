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

// For each target t, the 0-based index of the first minimum of |k - t| over k, as R's which.min (NaN skipped;
// -1 if every |k - t| is NaN). Binary search when k is non-decreasing without NaN, else a full scan.
arma::ivec nearest_first(const arma::vec& k, const arma::vec& t);

}
