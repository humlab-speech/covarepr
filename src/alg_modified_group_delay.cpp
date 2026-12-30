#include "alg_formant.h"
#include <cmath>

namespace cvp {
namespace {
[[noreturn]] void fail(const std::string& why) { throw std::runtime_error("modified_group_delay_feature: " + why); }
}

Mgd modified_group_delay_feature(const arma::vec& speech_in, double fs, double rho, double gamma, int num_coeff, double frame_shift_s) {
  const int NFFT = 512, half = NFFT / 2 + 1;
  if (num_coeff < 0 || num_coeff + 1 > half) fail("num_coeff out of range");
  const arma::vec speech = arma::vec(filter(arma::vec{1, -0.97}, arma::vec{1.0}, speech_in));
  const int frame_length = int(std::round(0.025 * fs)), frame_shift = int(std::round(frame_shift_s * fs));
  if (frame_length < 2 || frame_shift < 1) fail("frame length or shift too short for fs");
  const Frames fr = enframe(speech, hamming(frame_length), frame_shift);
  const long F = fr.f.n_rows;
  if (F < 1) fail("signal shorter than one frame");
  Mgd out;
  out.ts = (fr.t - 1) / fs;

  arma::mat logmag(half, F), X_re(half, F), X_im(half, F), Y_re(half, F), Y_im(half, F);
  for (long f = 0; f < F; ++f) {
    arma::vec x = fr.f.row(f).t(), y(x.n_elem);
    for (arma::uword i = 0; i < y.n_elem; ++i) y(i) = x(i) * double(i + 1);
    const arma::cx_vec xs = fft(x, NFFT), ys = fft(y, NFFT);
    for (int k = 0; k < half; ++k) {
      X_re(k, f) = xs(k).real(); X_im(k, f) = xs(k).imag();
      Y_re(k, f) = ys(k).real(); Y_im(k, f) = ys(k).imag();
      logmag(k, f) = cvp::log(cvp::cabs(xs(k)));
    }
  }
  const arma::mat dct_spec = dct(medfilt1(logmag, 5));
  const arma::mat smooth = idct(dct_spec.rows(0, 29), half);

  arma::mat gp(half, F);
  for (arma::uword i = 0; i < gp.n_elem; ++i) {
    const double g1 = (X_re(i) * Y_re(i) + Y_im(i) * X_im(i)) / cvp::pow(cvp::exp(smooth(i)), 2 * rho);
    gp(i) = (g1 / std::abs(g1)) * cvp::pow(std::abs(g1), gamma);
  }
  double mx = arma::datum::nan;   // max(max(abs())), NaN ignored
  for (double v : gp) if (!std::isnan(v) && !(std::abs(v) <= mx)) mx = std::abs(v);
  gp /= mx;
  for (double& v : gp) if (std::isnan(v)) v = 0.0;
  out.grp_phase = gp;
  const arma::mat c = dct(gp);
  out.cep = c.rows(1, num_coeff).t();
  return out;
}

}
