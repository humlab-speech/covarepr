#include "prim.h"
#include "pocketfft_hdronly.h"

namespace cvp {
namespace {
arma::cx_vec transform(const arma::cx_vec& x, bool forward) {
  arma::cx_vec y(x.n_elem);
  if (x.is_empty()) return y;
  const pocketfft::shape_t shape{x.n_elem}, axes{0};
  const pocketfft::stride_t stride{sizeof(std::complex<double>)};
  pocketfft::c2c(shape, stride, stride, axes, forward, x.memptr(), y.memptr(),
                 forward ? 1.0 : 1.0 / double(x.n_elem));
  return y;
}
}

arma::cx_vec fft(const arma::cx_vec& x, int n) {
  if (n < 0) throw std::invalid_argument("fft: negative length");
  arma::cx_vec p(n, arma::fill::zeros);
  const arma::uword keep = std::min<arma::uword>(n, x.n_elem);
  if (keep) p.head(keep) = x.head(keep);
  return transform(p, true);
}

arma::cx_vec fft(const arma::vec& x, int n) {
  return fft(arma::cx_vec(x, arma::zeros<arma::vec>(x.n_elem)), n);
}

arma::cx_vec ifft(const arma::cx_vec& x) { return transform(x, false); }

// ifft(x, 'symmetric'): only bins 0..floor(n/2) are used
arma::vec ifft_symmetric(const arma::cx_vec& x) {
  const arma::uword n = x.n_elem;
  if (!n) return arma::vec();
  arma::cx_vec h = x;
  h(0) = h(0).real();
  if (n % 2 == 0) h(n / 2) = h(n / 2).real();
  for (arma::uword k = 1; k < (n + 1) / 2; ++k) h(n - k) = std::conj(h(k));
  return arma::real(transform(h, false));
}

arma::vec xcorr(const arma::vec& x, const arma::vec& y, int maxlag, bool coeff) {
  if (coeff && x.n_elem != y.n_elem)
    throw std::invalid_argument("xcorr: 'coeff' needs vectors of equal length");
  const long n = std::max(x.n_elem, y.n_elem);
  if (!n) return arma::vec();
  if (maxlag < 0) maxlag = n - 1;
  int m = 1;
  while (m < 2 * n - 1) m *= 2;
  const arma::cx_vec c = ifft(arma::cx_vec(fft(x, m) % arma::conj(fft(y, m))));
  arma::vec r(2 * maxlag + 1, arma::fill::zeros);
  for (long lag = -std::min<long>(maxlag, n - 1); lag <= std::min<long>(maxlag, n - 1); ++lag)
    r(lag + maxlag) = c((lag + m) % m).real();
  if (coeff) r /= std::sqrt(arma::dot(x, x) * arma::dot(y, y));
  return r;
}

}
