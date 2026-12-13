#include "alg_creak.h"
#include <cmath>

namespace cvp {
namespace {

arma::mat delta_mat(const arma::mat& m) {   // get_delta_mat.m: first difference per column, first row 0
  arma::mat d(m.n_rows, m.n_cols, arma::fill::zeros);
  for (arma::uword c = 0; c < m.n_cols; ++c)
    for (arma::uword r = 1; r < m.n_rows; ++r) d(r, c) = m(r, c) - m(r - 1, c);
  return d;
}

Creak detect_impl(const arma::vec& x, double fs, const Net& net, const arma::vec& minis, const arma::vec& maxis) {
  const KdFeatures kd = get_kd_creak_features(x, fs);
  const IshiInter ishi = get_ishi_params_inter(x, fs);
  const arma::uword T = kd.H2H1.n_elem;
  if (T < 2 || kd.F0.n_elem != T) creak_fail("fewer than two 10 ms frames (MATLAB: interp1 needs two points)");
  const arma::vec lin = linspace(1, double(x.n_elem), static_cast<int>(T));
  arma::mat stat(T, 12);
  for (arma::uword i = 0; i < T; ++i) {
    const long t = std::lround(lin(i)) - 1;
    stat(i, 0) = kd.H2H1(i);
    stat(i, 1) = kd.res_p(i);
    stat(i, 2) = kd.ZCR(i);
    stat(i, 3) = ishi.IFP(t);
    stat(i, 4) = ishi.IPS(t);
    stat(i, 5) = ishi.fall(t);
    stat(i, 6) = ishi.rise(t);
    stat(i, 7) = kd.F0(i);
    stat(i, 8) = kd.F0mean(i);
    stat(i, 9) = kd.enerN(i);
    stat(i, 10) = kd.pow_std(i);
    stat(i, 11) = kd.creakF0(i);
  }
  const arma::mat d = delta_mat(stat), dd = delta_mat(d);
  arma::mat X = arma::join_rows(arma::join_rows(stat, d), dd).t();   // 36 x T
  if (X.n_rows != minis.n_elem || X.n_rows != maxis.n_elem) creak_fail("feature scaling has the wrong length");
  for (arma::uword k = 0; k < X.n_rows; ++k)
    for (arma::uword i = 0; i < T; ++i) {
      double v = X(k, i);
      if (std::isnan(v)) v = minis(k);
      X(k, i) = -1 + ((v - minis(k)) / (maxis(k) - minis(k))) * 2;
    }
  const arma::rowvec pp = net_sim(net, X);
  const arma::mat pp2 = medfilt1(arma::vec(pp.t()), 3);
  Creak r;
  r.pp = pp.t();
  r.bin.zeros(T);
  r.sample.set_size(T);
  for (arma::uword i = 0; i < T; ++i) {
    if (pp2(i) > 0.3) r.bin(i) = 1;
    r.sample(i) = std::round(((double(i + 1) * 10) / 1000) * fs);
  }
  r.tabulated = ishi.tabulated;
  return r;
}

}  // namespace

Creak detect_creaky_voice(const arma::vec& x, double fs, const Net& net, const arma::vec& minis, const arma::vec& maxis) {
  try {
    return detect_impl(x, fs, net, minis, maxis);
  } catch (const std::runtime_error&) {
    throw;
  } catch (const std::exception& e) {
    creak_fail(e.what());
  }
}

}
