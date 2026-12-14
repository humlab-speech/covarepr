// Formant tracking (plan M2). Errors start "formant: ".
#pragma once
#include "alg_core.h"

namespace cvp {

struct FormantTrack { arma::mat peaks; arma::vec t; };   // frames x 5 in Hz (0: none); t in seconds
// formant/formant_CGDZP.m, frame size and shift in ms. wave is a column, as in MATLAB's intended use
FormantTrack formant_cgdzp(const arma::vec& wave, double fs, double frameSize, double frameShift);

}

namespace cvp {

struct VowelSpace { double ratio; arma::mat centroids; bool too_few; };   // too_few: < 1000 observations, ratio 0
// formant/getVowelSpace.m without plotting. gender: 1 male, 0 female, 2 child; polygon: 4 target vowels, else 3.
VowelSpace get_vowel_space(const arma::mat& formant_data, int gender, bool polygon, bool scaling);

}
