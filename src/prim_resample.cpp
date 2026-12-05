#include "prim.h"
#include <cstdint>
#include <numeric>
#include <vector>

namespace cvp {
namespace {
const double pi = arma::datum::pi;
double bessel_i0(double x) {
  double term = 1, sum = 1;
  for (int k = 1; k < 200 && term > sum * 1e-18; ++k) {
    term *= (x / (2 * k)) * (x / (2 * k));
    sum += term;
  }
  return sum;
}
}

arma::vec kaiser(int n, double beta) {
  if (n < 0) throw std::invalid_argument("kaiser: negative length");
  if (n == 1) return arma::vec{1.0};
  arma::vec w(n);
  for (int k = 0; k < (n + 1) / 2; ++k) {
    const double r = 2.0 * k / (n - 1) - 1;
    w(k) = w(n - 1 - k) = bessel_i0(beta * std::sqrt(std::max(0.0, 1 - r * r))) / bessel_i0(beta);
  }
  return w;
}

// Least-squares linear-phase FIR with even symmetry. F in units of the Nyquist frequency,
// in pairs; A the desired gain at each edge; W one weight per band.
arma::vec firls(int N, const arma::vec& F, const arma::vec& A, const arma::vec& W) {
  if (N < 1 || F.n_elem % 2 || F.n_elem != A.n_elem || W.n_elem != F.n_elem / 2)
    throw std::invalid_argument("firls: need band edge pairs with matching gains and weights");
  if (N % 2 && A(A.n_elem - 1) != 0) ++N;  // odd orders force zero gain at Nyquist
  const bool odd = N % 2;
  const int L = odd ? (N + 1) / 2 : N / 2 + 1;
  arma::vec k(L);
  for (int i = 0; i < L; ++i) k(i) = i + (odd ? 0.5 : 0.0);

  bool full = F(0) == 0 && F(F.n_elem - 1) == 1 && arma::all(W == W(0));
  for (arma::uword i = 2; i < F.n_elem; i += 2) full = full && F(i) == F(i - 1);

  arma::vec b(L, arma::fill::zeros);
  arma::mat Q(L, L, arma::fill::zeros);
  // integral of cos(2 pi m f) over [f1, f2]
  auto cosint = [](double m, double f1, double f2) {
    return m == 0 ? f2 - f1 : (std::sin(2 * pi * m * f2) - std::sin(2 * pi * m * f1)) / (2 * pi * m);
  };
  for (arma::uword band = 0; band < W.n_elem; ++band) {
    const double f1 = F(2 * band) / 2, f2 = F(2 * band + 1) / 2;
    if (f2 < f1) throw std::invalid_argument("firls: band edges must not decrease");
    if (f2 == f1) continue;
    const double slope = (A(2 * band + 1) - A(2 * band)) / (f2 - f1), offset = A(2 * band) - slope * f1;
    const double w = full ? 1.0 : W(band);
    for (int i = 0; i < L; ++i) {
      if (k(i) == 0) {
        b(i) += w * (slope / 2 * (f2 * f2 - f1 * f1) + offset * (f2 - f1));
      } else {
        const double o = 2 * pi * k(i);
        b(i) += w * (((slope * f2 + offset) * std::sin(o * f2) - (slope * f1 + offset) * std::sin(o * f1)) / o +
                     slope * (std::cos(o * f2) - std::cos(o * f1)) / (o * o));
      }
      if (!full)
        for (int j = 0; j < L; ++j)
          Q(i, j) += w * 0.5 * (cosint(k(i) - k(j), f1, f2) + cosint(k(i) + k(j), f1, f2));
    }
  }
  arma::vec c;
  if (full) {  // the cosines are orthogonal over the whole band
    c = b * 4.0;
    if (!odd) c(0) = b(0) * 2.0;
  } else if (!arma::solve(c, Q, b, arma::solve_opts::allow_ugly + arma::solve_opts::no_approx)) {
    throw std::runtime_error("firls: singular system");
  }
  if (odd) return 0.5 * arma::join_cols(arma::vec(arma::reverse(c)), c);
  const arma::vec side = 0.5 * c.tail(L - 1);
  return arma::join_cols(arma::vec(arma::reverse(side)), arma::vec{c(0)}, side);
}

namespace {
void reduce(std::int64_t& p, std::int64_t& q) {
  if (p < 1 || q < 1) throw std::invalid_argument("resample: p and q must be positive integers");
  const std::int64_t g = std::gcd(p, q);
  p /= g;
  q /= g;
}
}

arma::vec resample_filter(std::int64_t p, std::int64_t q) {
  reduce(p, q);
  if (p == 1 && q == 1) return arma::vec{1.0};
  const std::int64_t pqmax = std::max(p, q), L = 2 * 10 * pqmax + 1;
  const double fc = 0.5 / pqmax;
  arma::vec h = firls(L - 1, arma::vec{0, 2 * fc, 2 * fc, 1}, arma::vec{1, 1, 0, 0}, arma::vec{1, 1}) % kaiser(L, 5);
  return double(p) * h / arma::accu(h);
}

// MATLAB's uniform resample(x, p, q) with n = 10, beta = 5
arma::vec resample(const arma::vec& x, std::int64_t p, std::int64_t q) {
  reduce(p, q);
  if (x.is_empty()) throw std::invalid_argument("resample: x must not be empty");
  if (p == 1 && q == 1) return x;
  const arma::vec design = resample_filter(p, q);
  const std::int64_t Lx = x.n_elem, half = (std::int64_t(design.n_elem) - 1) / 2;
  const std::int64_t lead = q - half % q;  // floor(q - mod(half, q))
  const std::int64_t delay = (half + lead) / q;
  const std::int64_t Ly = (Lx * p + q - 1) / q;
  const std::int64_t taps = lead + design.n_elem;  // trailing zeros contribute nothing
  arma::vec y(Ly);
  for (std::int64_t n = 0; n < Ly; ++n) {
    const std::int64_t t = (n + delay) * q;  // position in the upsampled stream
    const std::int64_t first = t - taps + 1 > 0 ? (t - taps + 1 + p - 1) / p : 0;
    const std::int64_t last = std::min<std::int64_t>(t / p, Lx - 1);
    double sum = 0;
    for (std::int64_t i = first; i <= last; ++i) {
      const std::int64_t j = t - i * p - lead;
      if (j >= 0) sum += design(j) * x(i);
    }
    y(n) = sum;
  }
  return y;
}

}
