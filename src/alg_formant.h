// Formant tracking (plan M2). Errors start "formant: ".
#pragma once
#include "alg_core.h"

namespace cvp {

struct FormantTrack { arma::mat peaks; arma::vec t; };   // frames x 5 in Hz (0: none); t in seconds
// formant/formant_CGDZP.m, frame size and shift in ms. wave is a column, as in MATLAB's intended use
FormantTrack formant_cgdzp(const arma::vec& wave, double fs, double frameSize, double frameShift);

}
