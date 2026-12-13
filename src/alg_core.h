// COVAREP algorithms, one per alg_<matlab_name>.cpp. Argument names follow the .m files.
#pragma once
#include "prim.h"

namespace cvp {

// MATLAB's max(abs(x)): NaN is ignored unless every value is NaN
inline double max_abs(const arma::vec& x) {
  double best = arma::datum::nan;
  for (double v : x)
    if (!std::isnan(v) && !(std::abs(v) <= best)) best = std::abs(v);
  return best;
}

// alg_lpcresidual
struct LpcResidual { arma::vec res; arma::mat coeff; };
LpcResidual lpcresidual(const arma::vec& x, double L, double shift, double order);

LpcResidual lpc_residual_from(const arma::vec& x, const arma::vec& analysis, double L, double shift, double order);

// alg_maxlpresidual
arma::vec maxlpresidual(const arma::vec& s, double fs, double order);

// alg_polarity_reskew
struct Polarity { double polarity; bool tabulated; };  // polarity: -1, 0, 1 or NaN
Polarity polarity_reskew(const arma::vec& s, double fs, bool use_maxlpresidual = false);

// alg_pitch_srh
struct Srh { arma::vec f0, vuv, srh, time; };
Srh pitch_srh(const arma::vec& wave, double fs, double f0min, double f0max, double hopsize = 10);

// alg_gci_sedreams
struct Gci { arma::vec gci, mbs, res; bool tabulated; };  // gci in seconds
Gci gci_sedreams(const arma::vec& wave, double fs, double f0mean, double polarity, bool use_maxlpresidual = false);

// alg_iaif: every output but hpfilter is empty when length(x) <= p_vt
struct Iaif { arma::vec g, dg; arma::rowvec a, ag; arma::vec hpfilter; };
Iaif iaif(const arma::vec& x, double fs, int p_vt, int p_gl, double d, int hpfilt,
          const arma::vec& hpfilter_in = arma::vec());

// alg_iaif_gci, alg_iaif_ola
struct IaifTrack { arma::vec g, gd; arma::mat a, ag; };
IaifTrack iaif_gci(const arma::vec& x, double fs, const arma::vec& GCI, int p_vt, int p_gl, double d, int hpfilt);
IaifTrack iaif_ola(const arma::vec& x, double fs, int winLen, int winShift, int p_vt, int p_gl, double d, int hpfilt);

}
