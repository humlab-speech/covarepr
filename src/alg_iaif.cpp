#include "alg_core.h"
#include "iaif_hpf_tables.h"
#include <algorithm>

namespace cvp {
namespace {
// The high-pass FIR is a firls design that depends only on fs. At the tabulated rates the
// MATLAB taps are recorded (src/iaif_hpf_tables.h); elsewhere compute them.
arma::vec iaif_hpf_filter(double fs, long order) {
  const long key = std::lround(fs);
  if (double(key) == fs)
    for (const auto& e : iaif_hpf_table)
      if (e.fs == key && e.n == static_cast<int>(order + 1)) return arma::vec(e.h, e.n);
  return firls(order, arma::vec{0, 40, 70, fs / 2} / (fs / 2), arma::vec{0, 0, 1, 1}, arma::vec{1, 1});
}
}

Iaif iaif(const arma::vec& input, double fs, int p_vt, int p_gl, double d, int hpfilt,
          const arma::vec& hpfilter_in) {
  if (!(fs > 200) || p_vt < 0 || p_gl < 0) throw std::invalid_argument("iaif: need fs > 200 and orders >= 0");
  const int preflt = p_vt + 1;
  const arma::vec one{1.0};
  arma::vec x = input;
  Iaif out;
  if (hpfilt > 0) {
    long order = std::lround(300.0 / 16000 * fs);
    if (order % 2) ++order;
    out.hpfilter = !hpfilter_in.is_empty() ? hpfilter_in : iaif_hpf_filter(fs, order);
    const arma::uword half = std::lround(out.hpfilter.n_elem / 2.0);
    if (!half) throw std::invalid_argument("iaif: empty high-pass filter");
    for (int i = 0; i < hpfilt; ++i) {
      const arma::vec padded = arma::join_cols(x, arma::zeros<arma::vec>(half - 1));
      const arma::vec filtered = filter(out.hpfilter, one, padded);
      x = filtered.n_elem >= half ? arma::vec(filtered.tail(filtered.n_elem - half + 1)) : arma::vec();
    }
  }
  if (x.n_elem <= arma::uword(p_vt) || x.is_empty()) return out;
  if (arma::uword(std::max(p_vt, p_gl)) > x.n_elem || x.n_elem < 1)
    throw std::invalid_argument("iaif: LPC order exceeds the frame length");

  const arma::vec window = hanning(x.n_elem);
  const arma::vec signal = arma::join_cols(linspace(-x(0), x(0), preflt), x);
  const arma::vec leaky{1.0, -d};
  auto tail = [&](const arma::vec& v) { return arma::vec(v.tail(v.n_elem - preflt)); };
  auto predictor = [&](const arma::vec& v, int order) { return arma::vec(lpc(arma::vec(v % window), order).a.row(0).t()); };

  const arma::vec Hg1 = predictor(x, 1);
  arma::vec y = tail(filter(Hg1, one, signal));
  const arma::vec Hvt1 = predictor(y, p_vt);
  arma::vec g1 = filter(Hvt1, one, signal);
  g1 = tail(filter(one, leaky, g1));
  const arma::vec Hg2 = predictor(g1, p_gl);
  y = filter(Hg2, one, signal);
  y = tail(filter(one, leaky, y));
  const arma::vec Hvt2 = predictor(y, p_vt);
  const arma::vec dg = filter(Hvt2, one, signal);
  out.g = tail(filter(one, leaky, dg));
  out.dg = tail(dg);
  out.a = Hvt2.t();
  out.ag = Hg2.t();
  return out;
}

}
