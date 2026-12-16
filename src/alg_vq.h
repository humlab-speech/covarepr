// Voice quality family (plan M1): daless wavelet decomposition, peakslope, mdq.
#pragma once
#include "alg_core.h"

namespace cvp {

arma::vec daless_mw(const arma::vec& i, int n, double fs);          // n: 1-based scale index into i
// threads: OpenMP threads for the filtering (ignored without OpenMP); results do not depend on it
arma::vec do_daless_filt(const arma::vec& s, const arma::vec& h, int threads = 1);
struct Daless { arma::mat y, y_norm; };                            // one row per scale
Daless do_daless_decomp(const arma::vec& s, double fs, const arma::vec& i, int threads = 1);
arma::mat peakslope(const arma::vec& s, double fs, int threads = 1);                // [time, slope] per 10 ms frame
arma::mat mdq(const arma::vec& res, double fs, const arma::vec& gci, int threads = 1);  // [time, mdq] per unique GCI

// cpp.m: cepstral peak prominence per frame; columns [CPP, centre sample (1-based)]. norm: "mean" (also any
// unrecognised string), "line" or "nonorm".
arma::mat cpp(const arma::vec& x, double fs, bool smooth, const std::string& norm);


struct VqParams { arma::mat NAQ, QOQ, H1H2, HRF, PSP; };           // each [GCI sample / fs, value]
VqParams get_vq_params(const arma::vec& gf, const arma::vec& gfd, double fs, const arma::vec& gci);

}
