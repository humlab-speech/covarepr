#include "prim_math.h"
#include <cmath>

namespace cvp {

Spectrogram spectrogram(const arma::vec& x, const arma::vec& window, int noverlap, int nfft, double fs) {
  const int nwin = static_cast<int>(window.n_elem);
  if (nwin < 1 || nfft < 1) throw std::invalid_argument("spectrogram: window and nfft must be non-empty");
  if (noverlap < 0 || noverlap >= nwin) throw std::invalid_argument("spectrogram: noverlap must be in [0, window length)");
  if (static_cast<int>(x.n_elem) < nwin) throw std::invalid_argument("spectrogram: signal shorter than the window");
  const int step = nwin - noverlap;
  const int nseg = static_cast<int>((x.n_elem - noverlap) / step);   // fix((n - noverlap) / (nwin - noverlap))
  const int nrow = nfft % 2 ? (nfft + 1) / 2 : nfft / 2 + 1;
  Spectrogram r;
  r.S.set_size(nrow, nseg);
  r.t.set_size(nseg);
  for (int k = 0; k < nseg; ++k) {
    arma::vec seg = x.subvec(k * step, k * step + nwin - 1) % window;
    if (nwin > nfft) {  // wrap-around sum, as MATLAB
      arma::vec w(nfft, arma::fill::zeros);
      for (int i = 0; i < nwin; ++i) w(i % nfft) += seg(i);
      seg = w;
    }
    const arma::cx_vec X = fft(seg, nfft);
    r.S.col(k) = X.head(nrow);
    r.t(k) = (k * step + nwin / 2.0) / fs;
  }
  r.f = arma::regspace(0, nrow - 1) * fs / nfft;
  return r;
}

}
