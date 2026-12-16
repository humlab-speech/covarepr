// Voice activity detection and the spectral-envelope helpers it needs (plan M2). Errors start "vad: ".
#pragma once
#include "alg_core.h"

namespace cvp {

// misc/hspec2spec.m: half spectra (one frame per row) to full spectra
arma::cx_mat hspec2spec(const arma::cx_mat& hS, bool has_nyquist = true);
// envelope/hspec2fwcep.m: frequency-warped (mel) cepstrum of a half spectrum; order < 0: default dftlen/2
arma::vec hspec2fwcep(const arma::cx_vec& C, double fs, long order = -1);
arma::mat hspec2fwcep(const arma::cx_mat& C, double fs, long order, int threads);   // one spectrum per column
// envelope/fwcep2hspec.m
arma::vec fwcep2hspec(const arma::vec& fwcep, double fs, long dftlen);

struct VadSrh { arma::vec SRHVal1, SRHVal2; };
VadSrh vad_srh(const arma::vec& res, double fs, double F0min, double F0max);
arma::mat vad_mfcc(const arma::vec& wave, double fs);   // 13 x frames


struct VadFeatures { arma::mat MatFeat; arma::vec t; };            // 20 x frames; rows: 13 MFCC, 4 Sadjadi, CPP, SRH1, SRH2
VadFeatures vad_drugman_features(const arma::vec& wave, double fs);

struct VadNet { Net net; arma::vec minis, maxis; };
struct VadDrugman { arma::vec Final, MFCC, Sadjadi, New, t; };
VadDrugman vad_drugman(const arma::vec& wave, double fs, const VadNet& mfcc, const VadNet& sadjadi, const VadNet& novel);

}
