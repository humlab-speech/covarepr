// Glottal source models of COVAREP's glottalsource/ folder (plan M4). Errors start "<matlab_name>: ".
#pragma once
#include "alg_core.h"
#include "prim_math.h"

namespace cvp {

struct Rd2 { arma::vec te, tp, ta; };
Rd2 Rd2tetpta(const arma::vec& Rd);
// Spectrum of the Liljencrants-Fant model at frequencies f (Hz); te, tp, ta relative to T0
arma::cx_vec gfm_spec_lf(const arma::vec& f, double fs, double T0, double Ee, double te, double tp, double ta);

}
