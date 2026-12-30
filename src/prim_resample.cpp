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
// in pairs; A the desired gain at each edge; W one weight per band. Follows firls.m operation by
// operation (its local sinc, the band loop adding two terms to b, then (wt^2)*4*b for contiguous full
// bands or the Gram matrix G and G\b through solve_spd). Bit-identical to MATLAB for the resample
// designs and the iaif high-pass up to 151 unknowns (fs <= 16 kHz); see prim_linalg.cpp beyond.
arma::vec firls(int N, const arma::vec& F, const arma::vec& A, const arma::vec& W) {
  if (N < 1 || F.n_elem % 2 || F.n_elem != A.n_elem || W.n_elem != F.n_elem / 2)
    throw std::invalid_argument("firls: need band edge pairs with matching gains and weights");
  if (N % 2 && A(A.n_elem - 1) != 0) ++N;  // odd orders force zero gain at Nyquist
  const bool odd = N % 2;
  const int L = odd ? (N + 1) / 2 : N / 2 + 1;
  arma::vec k(L);
  for (int i = 0; i < L; ++i) k(i) = i + (odd ? 0.5 : 0.0);
  arma::vec wt2(W.n_elem);  // wt = abs(sqrt(complex(W))), used as wt^2
  for (arma::uword i = 0; i < W.n_elem; ++i) {
    const double w = std::sqrt(std::abs(W(i)));
    wt2(i) = w * w;
  }

  bool full = F(0) == 0 && F(F.n_elem - 1) == 1;
  for (arma::uword i = 2; i < F.n_elem; i += 2) full = full && F(i) == F(i - 1);
  bool constant = true;
  for (arma::uword i = 0; i < W.n_elem; ++i) constant = constant && std::sqrt(std::abs(W(i))) == std::sqrt(std::abs(W(0)));
  const bool need_matrix = !full || !constant;

  auto msinc = [](double x) { return x == 0 ? 1.0 : cvp::sin(pi * x) / (pi * x); };  // firls.m's sinc
  arma::vec b(L, arma::fill::zeros);
  arma::mat Q(L, L, arma::fill::zeros);
  double b0 = 0;
  for (arma::uword band = 0; band < W.n_elem; ++band) {
    const double f1 = F(2 * band) / 2, f2 = F(2 * band + 1) / 2;
    if (f2 < f1) throw std::invalid_argument("firls: band edges must not decrease");
    const double w2 = wt2(band);
    if (f2 == f1) continue;
    const double m_s = (A(2 * band + 1) - A(2 * band)) / (f2 - f1), b1 = A(2 * band) - m_s * f1;
    if (!odd) b0 = b0 + (b1 * (f2 - f1) + m_s / 2 * (f2 * f2 - f1 * f1)) * w2;
    const double c = m_s / (4 * pi * pi), g2 = f2 * (m_s * f2 + b1), g1 = f1 * (m_s * f1 + b1);
    for (int i = odd ? 0 : 1; i < L; ++i) {
      const double kk = k(i);
      b(i) = b(i) + c * (cvp::cos(2 * pi * kk * f2) - cvp::cos(2 * pi * kk * f1)) / (kk * kk) * w2;
      b(i) = b(i) + (g2 * msinc(2 * kk * f2) - g1 * msinc(2 * kk * f1)) * w2;
    }
    if (need_matrix)  // G = G + (.5*F2*(sinc(2*I1*F2)+sinc(2*I2*F2)) - .5*F1*(sinc(2*I1*F1)+sinc(2*I2*F1))) * wt^2
      for (int j = 0; j < L; ++j)
        for (int i = 0; i < L; ++i) {
          const double i1 = k(i) + k(j), i2 = k(i) - k(j);
          const double g = (0.5 * f2 * (msinc(2 * i1 * f2) + msinc(2 * i2 * f2)) -
                            0.5 * f1 * (msinc(2 * i1 * f1) + msinc(2 * i2 * f1))) * w2;
          Q(i, j) = Q(i, j) + g;
        }
  }
  if (!odd) b(0) = b0;
  arma::vec c;
  if (!need_matrix) {  // the cosines are orthogonal over the whole band
    c = wt2(0) * 4 * b;
    if (!odd) c(0) = c(0) / 2;
  } else if (!solve_spd(Q, b, c) &&  // MATLAB's G\b: Cholesky, else LU
             !arma::solve(c, Q, b, arma::solve_opts::allow_ugly + arma::solve_opts::no_approx)) {
    throw std::runtime_error("firls: singular system");
  }
  if (odd) return 0.5 * arma::join_cols(arma::vec(arma::reverse(c)), c);
  const arma::vec side = c.tail(L - 1) / 2;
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
  return double(p) * h / cvp::sum(h);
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
