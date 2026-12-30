#include "alg_vad.h"
#include "alg_vq.h"
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("vad: " + why); }

double nanmax(const arma::vec& v) { double m = arma::datum::nan; for (double x : v) if (!std::isnan(x) && (std::isnan(m) || x > m)) m = x; return m; }
double nanmin(const arma::vec& v) { double m = arma::datum::nan; for (double x : v) if (!std::isnan(x) && (std::isnan(m) || x < m)) m = x; return m; }

VadFeatures features_impl(const arma::vec& wave_in, double Fs) {
  arma::vec wave = wave_in;
  if (Fs != 16000) {
    if (Fs != std::floor(Fs)) fail("fs must be a whole number of Hz to resample");
    wave = resample(wave, 16000, static_cast<std::int64_t>(Fs));
    Fs = 16000;
  }
  const long WinL = std::lround(30.0 / 1000 * Fs), Hop = std::lround(10.0 / 1000 * Fs);
  const arma::vec Win = hanning(static_cast<int>(WinL));
  const arma::vec CorrWin = xcorr(Win, Win, -1, false);
  const long Lmin = std::lround(2.0 / 1000 * Fs), Lmax = std::lround(16.0 / 1000 * Fs);
  const long K0 = std::lround(62.5 / Fs * 2048), K1 = std::lround(500.0 / Fs * 2048);
  const long N = wave.n_elem;
  std::vector<double> harm, clarity, lperr, hps, tt;
  long Start = 1, Stop = WinL;
  while (Stop < N) {
    const arma::vec seg = wave.subvec(Start - 1, Stop - 1) % Win;
    const arma::vec full = xcorr(seg, seg, -1, false) / CorrWin;
    const arma::vec Rxx = full.subvec(WinL - 1, full.n_elem - 1);        // lags 0..L-1
    const arma::vec v1 = Rxx.subvec(Lmin - 1, Lmax - 1);
    const double mx = nanmax(v1);
    harm.push_back(cvp::log10(std::abs(mx / (Rxx(0) - mx))));
    arma::vec D(Lmax - Lmin + 1);
    for (long k = Lmin; k <= Lmax; ++k) D(k - Lmin) = 0.8 * std::sqrt(2 * std::abs(Rxx(0) - Rxx(k - 1)));
    clarity.push_back(1 - nanmin(D) / nanmax(D));
    const Lpc lp = lpc(arma::mat(seg), 12);
    lperr.push_back(cvp::log(Rxx(0) / lp.e(0)));
    const arma::cx_vec X = fft(seg, 2048);
    arma::vec xs(1024);
    for (int k = 0; k < 1024; ++k) xs(k) = 20 * cvp::log10(cvp::cabs(X(k)));
    arma::vec vt(K1 - K0 + 1);
    for (long kk = K0; kk <= K1; ++kk) {
      double S = 0;
      for (long h = 1; h <= 8; ++h) S = S + xs(h * kk - 1);
      vt(kk - K0) = S;
    }
    hps.push_back(nanmax(vt));
    tt.push_back(std::round((Start + Stop) / 2.0) / Fs);
    Start += Hop;
    Stop += Hop;
  }
  const arma::uword F = harm.size();
  const arma::mat mfcc = vad_mfcc(wave, Fs);
  const arma::vec wave2 = resample(wave, 8000, 16000);
  const arma::mat cp = cpp(wave2, 8000, false, "mean");
  if (cp.n_rows < 1) fail("CPP empty (MATLAB: index exceeds array)");
  std::vector<double> CPP{cp(0, 0), cp(0, 0), cp(0, 0)};
  for (arma::uword i = 0; i < cp.n_rows; ++i) CPP.push_back(cp(i, 0));
  for (int i = 0; i < 3; ++i) CPP.push_back(cp(cp.n_rows - 1, 0));
  const long delta = static_cast<long>(CPP.size()) - static_cast<long>(F);
  if (delta > 0) CPP.resize(CPP.size() - delta);
  const arma::vec res = lpcresidual(wave, 25.0 / 1000 * Fs, 5.0 / 1000 * Fs, 12).res;
  VadSrh sr = vad_srh(res, Fs, 80, 350);
  arma::vec s1 = sr.SRHVal1, s2 = sr.SRHVal2;
  if (s1.n_elem >= 2) { s1.resize(s1.n_elem - 2); s2.resize(s2.n_elem - 2); }
  const long d2 = static_cast<long>(s1.n_elem) - static_cast<long>(F);
  if (d2 > 0) { s1 = s1.subvec(d2, s1.n_elem - 1); s2 = s2.subvec(d2, s2.n_elem - 1); }
  if (mfcc.n_cols != F || CPP.size() != F || s1.n_elem != F)
    fail("feature sets have different numbers of frames (MATLAB: horzcat dimensions are not consistent)");
  VadFeatures r;
  r.MatFeat.set_size(20, F);
  r.MatFeat.rows(0, 12) = mfcc;
  for (arma::uword i = 0; i < F; ++i) {
    r.MatFeat(13, i) = harm[i]; r.MatFeat(14, i) = clarity[i]; r.MatFeat(15, i) = lperr[i]; r.MatFeat(16, i) = hps[i];
    r.MatFeat(17, i) = CPP[i]; r.MatFeat(18, i) = s1(i); r.MatFeat(19, i) = s2(i);
  }
  r.t = arma::vec(tt);
  return r;
}

// Feature_FilteringAndDerivatives: rows = features. Returns (3*Nfeats) x frames
arma::mat filtering_and_derivatives(const arma::mat& Feat_in) {
  const arma::uword Nf = Feat_in.n_rows, T = Feat_in.n_cols;
  arma::mat Feat(Nf, T);
  for (arma::uword k = 0; k < Nf; ++k) Feat.row(k) = arma::mat(medfilt1(arma::vec(Feat_in.row(k).t()), 11)).t();
  arma::mat M(T, 3 * Nf, arma::fill::zeros);
  M.cols(0, Nf - 1) = Feat.t();
  const long Naround = 10;
  for (arma::uword k = 0; k < Nf; ++k)
    for (long l = Naround + 1; l <= static_cast<long>(T); ++l) {
      double val = 0;
      for (long p = 0; p < Naround; ++p) val = val + (Feat(k, l - 1) - Feat(k, l - Naround - 1 + p));
      M(l - 1, k + Nf) = val;
    }
  for (arma::uword k = 0; k < Nf; ++k)
    for (long l = Naround + 1; l <= static_cast<long>(T); ++l) {
      double val = 0;
      for (long p = 0; p < Naround; ++p) val = val + (M(l - 1, k + Nf) - M(l - Naround - 1 + p, k + Nf));
      M(l - 1, k + 2 * Nf) = val;
    }
  return M.t();
}

arma::vec posterior(const arma::mat& rows, const VadNet& n) {
  arma::mat X = filtering_and_derivatives(rows);
  if (X.n_rows != n.minis.n_elem) fail("network input has the wrong number of features");
  for (arma::uword k = 0; k < X.n_rows; ++k)
    for (arma::uword i = 0; i < X.n_cols; ++i) X(k, i) = -1 + ((X(k, i) - n.minis(k)) / (n.maxis(k) - n.minis(k))) * 2;
  const arma::rowvec y = net_sim(n.net, X);
  return arma::vec(medfilt1(arma::vec(y.t()), 11));
}

}  // namespace

VadFeatures vad_drugman_features(const arma::vec& wave, double fs) {
  try { return features_impl(wave, fs); }
  catch (const std::runtime_error&) { throw; }
  catch (const std::exception& e) { fail(e.what()); }
}

VadDrugman vad_drugman(const arma::vec& wave_in, double fs, const VadNet& mfcc, const VadNet& sadjadi, const VadNet& novel) {
  try {
    arma::vec wave = wave_in;
    const double mx = max_abs(wave);
    if (mx > 1) wave /= mx;
    const VadFeatures f = vad_drugman_features(wave, fs);
    VadDrugman r;
    r.t = f.t;
    r.MFCC = posterior(f.MatFeat.rows(0, 12), mfcc);
    r.Sadjadi = posterior(f.MatFeat.rows(13, 16), sadjadi);
    r.New = posterior(f.MatFeat.rows(17, 19), novel);
    r.Final.set_size(r.MFCC.n_elem);
    for (arma::uword i = 0; i < r.Final.n_elem; ++i) r.Final(i) = cvp::pow(r.MFCC(i) * r.Sadjadi(i) * r.New(i), 1.0 / 3);
    return r;
  } catch (const std::runtime_error&) { throw; }
  catch (const std::exception& e) { fail(e.what()); }
}

}
