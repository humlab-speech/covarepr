#include "prim.h"
#include <algorithm>
#include <vector>

// MATLAB's filter() evaluates the recursion without fused multiply-add; see Makevars.

namespace cvp {
namespace {
// b and a padded to a common length and normalised by a(0)
struct Coef { arma::vec b, a; };
Coef normalise(const arma::vec& b, const arma::vec& a, const char* fn) {
  if (a.is_empty() || b.is_empty() || a(0) == 0)
    throw std::invalid_argument(std::string(fn) + ": need b and a with a(1) non-zero");
  const arma::uword n = std::max(a.n_elem, b.n_elem);
  Coef c{arma::vec(n, arma::fill::zeros), arma::vec(n, arma::fill::zeros)};
  c.b.head(b.n_elem) = b / a(0);
  c.a.head(a.n_elem) = a / a(0);
  return c;
}

// Direct form II transposed; z holds the initial state
void df2t(const Coef& c, const double* x, double* y, arma::uword len, arma::vec z) {
  const arma::uword order = c.b.n_elem - 1;
  // raw pointers: element access through operator() is bounds-checked and keeps the state loop scalar
  const double* b = c.b.memptr();
  const double* a = c.a.memptr();
  double* s = z.memptr();
  for (arma::uword i = 0; i < len; ++i) {
    const double in = x[i];
    const double out = b[0] * in + (order ? s[0] : 0.0);
    for (arma::uword k = 1; k < order; ++k) s[k - 1] = b[k] * in + s[k] - a[k] * out;
    if (order) s[order - 1] = b[order] * in - a[order] * out;
    y[i] = out;
  }
}

// MATLAB R2025b (arm64) filter() from a zero state, measured against 330000 outputs of random filters
// (tools/numerics/README.md, "filter order"). With fewer than 17 numerator taps and fewer than 17 denominator
// coefficients after a(1) it is the plain direct form II transposed above. Otherwise every output is the
// transposed-form sum taken from the highest tap down, b(k)*x then a(k)*y at each tap. A part with 17 or more
// coefficients adds its terms with fused multiply-add, except its first (count mod 8) taps from the top and the
// terms that enter the state late in the signal: a b term b(k)*x(t) is added plainly once t >= n - 16 (taps
// k < 16) or t >= n - 8*floor(k/8) - 7, an a term a(k)*y(t) once t >= n - 17 (k <= 16) or
// t >= n - 8*floor((k-1)/8) - 8 (0-based k and t). A part with fewer coefficients adds its terms plainly.
// b(1)*x(i) is fused only for a long numerator and i < n - 16. Zero-padded taps do nothing.
// A pure FIR filter (a = 1) is also worked in 512-output chunks once n >= 1024 (fir_plain).

// Whether the FIR term b(k)*x(i-k) of output i is added plainly (0-based). Measured term by term against
// MATLAB (two-sample impulse probes at chunk edges, 1210 random filters with every last-chunk length to 40):
// output i lies in chunk [s, e) of 512 outputs (one chunk below n = 1024, the last one short); within it the
// end rules above hold with e for n, taps at or above 8*floor((e-s)/8) instead go plain only in the last
// (e-s) mod 8 outputs, and a chunk of 16 or fewer outputs is plain throughout. Terms from inputs before s are
// plain when t <= s - L + 16, and from output s + 16 on also in the top taps k >= L - 7 + (i - s - 16) mod 8;
// the top (L mod 8) taps are plain only for inputs t >= s.
bool fir_plain(long L, long n, long i, long k) {
  const long s = n < 1024 ? 0 : i / 512 * 512, e = n < 1024 ? n : std::min(s + 512, n);
  if (e - s <= 16) return true;
  const long t = i - k, v = i - s, v0 = 8 * ((e - s) / 8);
  if (k > 0 && L - 1 - k < L % 8 && t >= s) return true;
  if (k >= v0) {
    if (v >= v0) return true;
  } else if (k < 16 ? t >= e - 16 : t >= e - 8 * (k / 8) - 7) {
    return true;
  }
  return s > 0 && (t <= s - L + 16 || (v >= 16 && t < s && k >= L - 7 + (v - 16) % 8));
}

// Outputs away from a chunk's last 16 (and from its tail at or past v0) add plain terms only in the top 16 taps
// (rule C1 and the two before-s rules of fir_plain), so taps below L - 16 and b(1) are fused without the test.
// Such outputs are worked four at a time (independent sums, same order each) to hide the fma latency.
void filter_fir(const double* b, long L, const double* x0, double* y, long n) {
  std::vector<double> pad(size_t(L + n), 0.0);  // L zeros before x(1): x[t] = 0 for -L <= t < 0
  std::copy(x0, x0 + n, pad.begin() + L);
  const double* x = pad.data() + L;
  const auto inner = [n](long i) {
    const long s = n < 1024 ? 0 : i / 512 * 512, e = n < 1024 ? n : std::min(s + 512, n);
    return e - s > 16 && i - s < 8 * ((e - s) / 8) && i < e - 16;
  };
  const auto top = [&](long i, long K) {  // taps L-1 .. K through fir_plain
    double acc = 0;
    for (long k = L - 1; k >= K; --k) {
      const long t = i - k;
      const double xv = t >= 0 ? x[t] : 0.0, p = b[k] * xv;
      if (k == L - 1) acc = p;
      else acc = fir_plain(L, n, i, k) ? p + acc : std::fma(b[k], xv, acc);
    }
    return acc;
  };
  const long K = L - 16;
  long i = 0;
  while (i < n) {
    if (i + 3 < n && inner(i) && inner(i + 3) && (n < 1024 || i / 512 == (i + 3) / 512)) {
      double a0 = top(i, K), a1 = top(i + 1, K), a2 = top(i + 2, K), a3 = top(i + 3, K);
      for (long k = K - 1; k >= 1; --k) {
        const double bk = b[k], *xp = x + i - k;
        a0 = std::fma(bk, xp[0], a0);
        a1 = std::fma(bk, xp[1], a1);
        a2 = std::fma(bk, xp[2], a2);
        a3 = std::fma(bk, xp[3], a3);
      }
      y[i] = std::fma(b[0], x[i], a0);
      y[i + 1] = std::fma(b[0], x[i + 1], a1);
      y[i + 2] = std::fma(b[0], x[i + 2], a2);
      y[i + 3] = std::fma(b[0], x[i + 3], a3);
      i += 4;
    } else if (inner(i)) {
      double acc = top(i, K);
      for (long k = K - 1; k >= 1; --k) acc = std::fma(b[k], x[i - k], acc);
      y[i] = std::fma(b[0], x[i], acc);
      ++i;
    } else {
      const double acc = top(i, 1);
      y[i] = fir_plain(L, n, i, 0) ? b[0] * x[i] + acc : std::fma(b[0], x[i], acc);
      ++i;
    }
  }
}

void filter_long(const Coef& c, arma::uword nb, arma::uword na, const double* x, double* y, arma::uword n) {
  const arma::uword L = c.b.n_elem;
  const double* b = c.b.memptr();
  const double* a = c.a.memptr();
  const bool blong = nb >= 17, along = na >= 18;
  if (na == 1 && blong) return filter_fir(b, long(L), x, y, long(n));
  const arma::uword rb = nb % 8, ra = (na - 1) % 8;
  const long N = long(n);
  std::vector<long> tb(L), ta(L);  // first time t at which tap k is added plainly
  for (arma::uword k = 0; k < L; ++k) {
    const long jb = long(k / 8), ja = k ? long((k - 1) / 8) : 0;
    tb[k] = jb <= 1 ? N - 16 : N - 8 * jb - 7;
    ta[k] = ja <= 1 ? N - 17 : N - 8 * ja - 8;
  }
  for (arma::uword i = 0; i < n; ++i) {
    double acc = 0;
    bool started = false;
    for (arma::uword k = L - 1; k >= 1; --k) {
      const long t = long(i) - long(k);
      if (k < nb) {
        const double xv = t >= 0 ? x[t] : 0.0, p = b[k] * xv;
        if (!started) { acc = p; started = true; }
        else if (!blong || nb - 1 - k < rb || t >= tb[k]) acc = p + acc;
        else acc = std::fma(b[k], xv, acc);
      }
      if (k < na) {
        const double yv = t >= 0 ? y[t] : 0.0, p = a[k] * yv;
        if (!started) { acc = -p; started = true; }
        else if (!along || na - 1 - k < ra || t >= ta[k]) acc = acc - p;
        else acc = std::fma(-a[k], yv, acc);
      }
    }
    const double p0 = b[0] * x[i];
    if (!started) y[i] = p0;
    else if (!blong || long(i) >= tb[0]) y[i] = p0 + acc;
    else y[i] = std::fma(b[0], x[i], acc);
  }
}
}

arma::mat filter(const arma::vec& b, const arma::vec& a, const arma::mat& x) {
  if (is_row(x)) return filter(b, a, arma::mat(x.t())).t();
  const Coef c = normalise(b, a, "filter");
  arma::mat y(x.n_rows, x.n_cols);
  const bool longform = b.n_elem >= 17 || a.n_elem >= 18;
  const arma::vec z(c.b.n_elem - 1, arma::fill::zeros);
  for (arma::uword j = 0; j < x.n_cols; ++j) {
    if (longform) filter_long(c, b.n_elem, a.n_elem, x.colptr(j), y.colptr(j), x.n_rows);
    else df2t(c, x.colptr(j), y.colptr(j), x.n_rows, z);
  }
  return y;
}

arma::mat filtfilt(const arma::vec& b, const arma::vec& a, const arma::mat& x) {
  if (is_row(x)) return filtfilt(b, a, arma::mat(x.t())).t();
  const Coef c = normalise(b, a, "filtfilt");
  const arma::uword nfilt = c.b.n_elem, order = nfilt - 1;
  const arma::uword nfact = std::max<arma::uword>(1, 3 * order);
  if (x.n_rows <= nfact)
    throw std::invalid_argument("filtfilt: data length must exceed " + std::to_string(nfact));

  // MATLAB's own initial state for tabulated designs: its sparse solve is not reproducible otherwise
  arma::vec zi = tabulated_zi(b, a);
  if (zi.is_empty() && order) {
    arma::mat M(order, order, arma::fill::eye);
    M.col(0) += c.a.tail(order);
    for (arma::uword k = 0; k + 1 < order; ++k) M(k, k + 1) -= 1.0;
    // like MATLAB, keep the solution of an ill-conditioned system
    if (!arma::solve(zi, M, arma::vec(c.b.tail(order) - c.b(0) * c.a.tail(order)),
                     arma::solve_opts::allow_ugly + arma::solve_opts::no_approx))
      throw std::runtime_error("filtfilt: singular initial-state system");
  }

  const arma::uword n = x.n_rows, len = n + 2 * nfact;
  arma::mat y(n, x.n_cols);
  arma::vec ext(len), out(len);
  for (arma::uword j = 0; j < x.n_cols; ++j) {
    const arma::vec col = x.col(j);
    for (arma::uword i = 0; i < nfact; ++i) {
      ext(i) = 2 * col(0) - col(nfact - i);
      ext(nfact + n + i) = 2 * col(n - 1) - col(n - 2 - i);
    }
    ext.subvec(nfact, nfact + n - 1) = col;
    for (int pass = 0; pass < 2; ++pass) {
      df2t(c, ext.memptr(), out.memptr(), len, zi * ext(0));
      ext = arma::reverse(out);
    }
    y.col(j) = ext.subvec(nfact, nfact + n - 1);
  }
  return y;
}

// Zero-padded ends, NaN in the window gives NaN
arma::mat medfilt1(const arma::mat& x, int n) {
  if (is_row(x)) return medfilt1(arma::mat(x.t()), n).t();
  if (n < 1) throw std::invalid_argument("medfilt1: window must be positive");
  arma::mat y(x.n_rows, x.n_cols);
  std::vector<double> w(n);
  const long len = x.n_rows;
  for (arma::uword j = 0; j < x.n_cols; ++j)
    for (long i = 0; i < len; ++i) {
      bool nan = false;
      for (int k = 0; k < n; ++k) {
        const long at = i - n / 2 + k;
        w[k] = at >= 0 && at < len ? x(at, j) : 0.0;
        nan = nan || std::isnan(w[k]);
      }
      if (nan) { y(i, j) = arma::datum::nan; continue; }
      std::sort(w.begin(), w.end());
      y(i, j) = n % 2 ? w[n / 2] : 0.5 * (w[n / 2 - 1] + w[n / 2]);
    }
  return y;
}

namespace {
// Local linear regression with tricube weights over the span nearest non-NaN samples.
// MATLAB's smooth() switches from 'moving' to this as soon as the data contain NaN.
arma::vec lowess_gaps(const arma::vec& y, long span) {
  const long n = y.n_elem;
  if (span == 1) return y;
  std::vector<long> valid;
  for (long k = 0; k < n; ++k)
    if (!std::isnan(y(k))) valid.push_back(k);
  arma::vec out(n);
  for (long i = 0; i < n; ++i) {
    if (valid.empty()) { out(i) = arma::datum::nan; continue; }
    long reach = n;
    if (long(valid.size()) > span) {
      std::vector<long> d;
      for (long k : valid) d.push_back(std::abs(k - i));
      std::nth_element(d.begin(), d.begin() + span - 1, d.end());
      reach = d[span - 1];
    }
    std::vector<long> idx;
    long farthest = 0;
    for (long k : valid)
      if (std::abs(k - i) <= reach) { idx.push_back(k); farthest = std::max(farthest, std::abs(k - i)); }
    const arma::uword m = idx.size();
    arma::vec w(m), u(m), r(m);
    for (arma::uword j = 0; j < m; ++j) {
      const double d = farthest > 0 ? double(std::abs(idx[j] - i)) / farthest : 0.0;
      w(j) = cvp::pow(1 - d * d * d, 1.5);  // square root of the tricube weight
    }
    if (arma::all(w < std::sqrt(arma::datum::eps))) w.ones();
    for (arma::uword j = 0; j < m; ++j) { u(j) = w(j) * (idx[j] - i); r(j) = w(j) * y(idx[j]); }
    // Pivoted two-column least squares: a dependent column gets coefficient 0, as with MATLAB's backslash
    const bool swap = arma::norm(u) > arma::norm(w);
    const arma::vec& p = swap ? u : w;
    const arma::vec& q = swap ? w : u;
    const double pp = arma::dot(p, p);
    const arma::vec q_perp = q - p * (arma::dot(p, q) / pp);
    const bool full = arma::norm(q_perp) > 1e-12 * arma::norm(p);
    const double cq = full ? arma::dot(q_perp, r) / arma::dot(q_perp, q_perp) : 0.0;
    const double cp = arma::dot(p, r - cq * q) / pp;
    out(i) = swap ? cq : cp;
  }
  return out;
}
}

// smooth(x, span): moving average with shrinking ends; lowess if x contains NaN
arma::vec smooth(const arma::vec& x, int span) {
  if (span < 1) throw std::invalid_argument("smooth: span must be positive");
  const long n = x.n_elem;
  if (x.has_nan()) return lowess_gaps(x, std::min<long>(span, n));
  const long width = std::min<long>(span, n);
  const long half = std::max<long>(0, (width - 1) / 2);
  arma::vec y(n);
  for (long i = 0; i < n; ++i) {
    const long h = std::min({half, i, n - 1 - i});
    y(i) = cvp::mean(arma::vec(x.subvec(i - h, i + h)));   // MATLAB smooth (Curve Fitting) uses a filter moving average: a different order
  }
  return y;
}

}
