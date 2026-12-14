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

namespace cvp {

struct GlottalSourceEst { arma::vec source; bool tabulated; };
// glottalsource/complex_cepstrum.m. gci in seconds; f0 and vuv one per 10 ms frame. Errors start "complex_cepstrum: "
GlottalSourceEst complex_cepstrum(const arma::vec& wave, double fs, const arma::vec& gci, const arma::vec& f0,
                                  const arma::vec& vuv);

}

namespace cvp {

struct Mgd { arma::mat grp_phase, cep; arma::vec ts; };   // 257 x frames, frames x num_coeff, seconds
// feature_extraction/modified_group_delay_feature.m on a signal (the .m reads a file with the removed wavread)
Mgd modified_group_delay_feature(const arma::vec& speech, double fs, double rho, double gamma, int num_coeff, double frame_shift);

}

namespace cvp {

struct Mvf { arma::vec AS_IHPC, AS_IHPC_ICPC, AS, IHPC, ICPC; };   // Hz, one per analysis instant
// glottalsource/maximum_voiced_frequency.m. t in seconds. Errors start "maximum_voiced_frequency: "; they cover every
// place MATLAB indexes out of range (frames near the signal ends, f0 below 11 Hz or above fs/6, non-integer fs).
Mvf maximum_voiced_frequency(const arma::vec& wave, double Fs, const arma::vec& f0, const arma::vec& t);

}
