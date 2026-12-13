// Creaky voice detection (plan M1): COVAREP glottalsource/creaky_voice_detection. Errors start "creak: ".
// MATLAB indexes with doubles such as 4*(fs/1000); a non-integer start index is an error there and here, so
// only rates where the frame lengths are whole samples (8, 16, 32, 48, 96 kHz, ...) work.
#pragma once
#include "alg_core.h"
#include <algorithm>
#include <cmath>

namespace cvp {

[[noreturn]] inline void creak_fail(const std::string& why) { throw std::runtime_error("creak: " + why); }
// MATLAB x(a:b) with non-integer operands (only a warning there): the indices are round(a) + (0:n-1), n being the
// number of elements of a:b. Index 0 or less is an error.
inline void colon_idx(double a, double b, long& s, long& f) {
  const double tol = 3 * 2.220446049250313e-16 * std::max(std::abs(a), std::abs(b));
  const long n = b < a ? 0 : static_cast<long>(std::floor((b - a) + tol)) + 1;
  s = std::lround(a);
  f = s + n - 1;
  if (s < 1) creak_fail("index below 1 (MATLAB: index in position 1 is invalid)");
}
// x(i) with a double index: must be a whole number inside 1..len
inline long scalar_idx(double i, long len) {
  if (!(i >= 1) || i != std::floor(i) || i > len) creak_fail("invalid index (MATLAB: array indices must be positive integers inside the array)");
  return static_cast<long>(i);
}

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

struct KdFeatures { arma::vec H2H1, res_p, ZCR, F0, F0mean, enerN, pow_std, creakF0; };   // one value per 10 ms
KdFeatures get_kd_creak_features(const arma::vec& x, double fs);

struct Creak { arma::vec pp, bin, sample; bool tabulated; };    // per 10 ms: network output, decision, sample number
// detect_creaky_voice.m. The network is given (inst/extdata/nets/creak): the 36-column feature scaling minis/maxis too.
Creak detect_creaky_voice(const arma::vec& x, double fs, const Net& net, const arma::vec& minis, const arma::vec& maxis);

struct IshiInter { arma::vec rise, fall, IFP, IPS; bool tabulated; };   // one value per sample
IshiInter get_ishi_params_inter(const arma::vec& x, double fs);

}
