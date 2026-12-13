// Creaky voice detection (plan M1): COVAREP glottalsource/creaky_voice_detection. Errors start "creak: ".
// MATLAB indexes with doubles such as 4*(fs/1000); a non-integer start index is an error there and here, so
// only rates where the frame lengths are whole samples (8, 16, 32, 48, 96 kHz, ...) work.
#pragma once
#include "alg_core.h"

namespace cvp {

struct Ifp { arma::vec IFP, t_IFP, IFP_peaks; };
// get_ifp.m; peak_idx (1-based, may be empty) and t_pow only when with_peaks.
Ifp get_ifp(const arma::vec& x_filt, double fs, double IFPthresh, const arma::vec& t_pow, const arma::vec& peak_idx,
            bool with_peaks);

struct Ishi {
  arma::vec t_IFP, IFP, rise, fall, peak_idx, IPS, t_pow, peak_pow;  // peak_idx 1-based into the power contour
  arma::vec power_db;
  bool tabulated;
};
Ishi ishi_creak_detection(const arma::vec& x, double fs);   // the binary decision `creak` is not computed

struct IshiInter { arma::vec rise, fall, IFP, IPS; bool tabulated; };   // one value per sample
IshiInter get_ishi_params_inter(const arma::vec& x, double fs);

}
