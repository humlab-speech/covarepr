#include "alg_core.h"
#include <algorithm>
#include <vector>

namespace cvp {

IaifTrack iaif_ola(const arma::vec& x, double fs, int winLen, int winShift, int p_vt, int p_gl, double d, int hpfilt) {
  if (winLen < 1 || winShift < 2 || p_vt < 0 || p_gl < 0)
    throw std::invalid_argument("iaif_ola: need winLen >= 1, winShift >= 2 and orders >= 0");
  const long length = x.n_elem;
  arma::vec g(length, arma::fill::zeros), gd(length, arma::fill::zeros), weight(length, arma::fill::zeros);
  const arma::vec window = hanning(winLen);
  std::vector<arma::vec> a, ag;
  arma::vec highpass;  // depends on fs only: designed by the first frame, reused by the rest
  for (long start = 0; start + winLen <= length; start += winShift - 1) {  // sic: winShift - 1
    const long stop = start + winLen - 1;
    const Iaif r = iaif(arma::vec(x.subvec(start, stop)), fs, p_vt, p_gl, d, hpfilt, highpass);
    highpass = r.hpfilter;
    if (r.g.is_empty()) throw std::invalid_argument("iaif_ola: frames shorter than the vocal tract order");
    a.push_back(r.a.t());
    ag.push_back(r.ag.t());
    g.subvec(start, stop) += r.g % window;
    gd.subvec(start, stop) += r.dg % window;
    weight.subvec(start, stop) += window;
  }
  const arma::uvec covered = arma::find(weight > 0);
  g.elem(covered) /= weight.elem(covered);
  gd.elem(covered) /= weight.elem(covered);
  const long preallocated = std::max(0L, std::lround(double(length - winLen) / winShift));
  const long columns = std::max<long>(preallocated, a.size());
  IaifTrack out{g, gd, arma::mat(p_vt + 1, columns, arma::fill::zeros), arma::mat(p_gl + 1, columns, arma::fill::zeros)};
  for (std::size_t i = 0; i < a.size(); ++i) { out.a.col(i) = a[i]; out.ag.col(i) = ag[i]; }
  return out;
}

}
