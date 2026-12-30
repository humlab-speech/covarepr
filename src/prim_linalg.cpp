#include "cvp_fp.h"
#include "prim.h"
#include <cmath>
#include <mutex>
#ifdef __APPLE__
#include <dlfcn.h>
#endif

// MATLAB's A\b for a symmetric positive definite A: LAPACK dpotrf ('U', block size 64, dpotrf2 on the diagonal
// blocks) then dpotrs, i.e. reference LAPACK 3.9 over Apple Accelerate BLAS (MATLAB R2025b arm64: NAG LAPACK,
// Accelerate BLAS). Measured bit-identical to MATLAB's chol and mldivide for n = 21..151 (firls Gram matrices,
// iaif high-pass at 8 to 16 kHz). Not identical: n <= 16 (the factor is, the triangular solves are not) and
// n >= 192, where MATLAB's factor first differs inside the third diagonal block (n = 415: R(129,130), 1-based;
// the dsyrk update agrees, MATLAB divides by R(129,129) where Accelerate's 1x1 dtrsm multiplies by the reciprocal,
// yet that dtrsm agrees in the first two blocks). Block sizes 16..512, unblocked dpotf2, Accelerate's dpotrf and
// reference trsm below a size threshold were tried; none matches both ranges.
// On Apple the three BLAS kernels are Accelerate's own, loaded at run time; elsewhere plain loops in a fixed order
// stand in (same algorithm, not bit-identical to MATLAB).

namespace cvp {
namespace {
// CBLAS enum values
constexpr int ColMajor = 102, Upper = 121, NoTrans = 111, Trans = 112, Left = 141, NonUnit = 131;

using syrk_t = void (*)(int, int, int, int, int, double, const double*, int, double, double*, int);
using gemm_t = void (*)(int, int, int, int, int, int, double, const double*, int, const double*, int, double, double*, int);
using trsm_t = void (*)(int, int, int, int, int, int, int, double, const double*, int, double*, int);

struct Blas { syrk_t syrk = nullptr; gemm_t gemm = nullptr; trsm_t trsm = nullptr; };

const Blas& accelerate() {
  static Blas blas;
  static std::once_flag once;
  std::call_once(once, [] {
#ifdef __APPLE__
    void* h = dlopen("/System/Library/Frameworks/Accelerate.framework/Accelerate", RTLD_LAZY | RTLD_LOCAL);
    if (!h) return;
    Blas b;
    b.syrk = reinterpret_cast<syrk_t>(dlsym(h, "cblas_dsyrk"));
    b.gemm = reinterpret_cast<gemm_t>(dlsym(h, "cblas_dgemm"));
    b.trsm = reinterpret_cast<trsm_t>(dlsym(h, "cblas_dtrsm"));
    if (b.syrk && b.gemm && b.trsm) blas = b;
#endif
  });
  return blas;
}

#define A_(i, j) A[(i) + (j) * lda]

// C (n x n, upper) -= A' A, A k x n
void syrk_ut(int n, int k, const double* A, int lda, double* C, int ldc) {
  if (!n || !k) return;
  if (const auto f = accelerate().syrk) return f(ColMajor, Upper, Trans, n, k, -1.0, A, lda, 1.0, C, ldc);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i <= j; ++i) {
      double s = 0;
      for (int l = 0; l < k; ++l) s += A[l + i * lda] * A[l + j * lda];
      C[i + j * ldc] -= s;
    }
}
// C (m x n) -= A' B, A k x m, B k x n
void gemm_tn(int m, int n, int k, const double* A, int lda, const double* B, int ldb, double* C, int ldc) {
  if (!m || !n || !k) return;
  if (const auto f = accelerate().gemm) return f(ColMajor, Trans, NoTrans, m, n, k, -1.0, A, lda, B, ldb, 1.0, C, ldc);
  for (int j = 0; j < n; ++j)
    for (int i = 0; i < m; ++i) {
      double s = 0;
      for (int l = 0; l < k; ++l) s += A[l + i * lda] * B[l + j * ldb];
      C[i + j * ldc] -= s;
    }
}
// B (m x n) := inv(op(U)) B, U m x m upper, op = transpose or not
void trsm_lu(bool trans, int m, int n, const double* U, int ldu, double* B, int ldb) {
  if (!m || !n) return;
  if (const auto f = accelerate().trsm) return f(ColMajor, Left, Upper, trans ? Trans : NoTrans, NonUnit, m, n, 1.0, U, ldu, B, ldb);
  for (int j = 0; j < n; ++j) {
    double* b = B + j * ldb;
    if (trans) {
      for (int i = 0; i < m; ++i) {
        double s = b[i];
        for (int l = 0; l < i; ++l) s -= U[l + i * ldu] * b[l];
        b[i] = s / U[i + i * ldu];
      }
    } else {
      for (int i = m - 1; i >= 0; --i) {
        double s = b[i];
        for (int l = i + 1; l < m; ++l) s -= U[i + l * ldu] * b[l];
        b[i] = s / U[i + i * ldu];
      }
    }
  }
}

bool potrf2(int n, double* A, int lda) {
  if (n == 1) {
    if (!(A[0] > 0)) return false;
    A[0] = std::sqrt(A[0]);
    return true;
  }
  const int n1 = n / 2, n2 = n - n1;
  if (!potrf2(n1, A, lda)) return false;
  trsm_lu(true, n1, n2, A, lda, &A_(0, n1), lda);
  syrk_ut(n2, n1, &A_(0, n1), lda, &A_(n1, n1), lda);
  return potrf2(n2, &A_(n1, n1), lda);
}

bool potrf(int n, double* A, int lda) {
  const int nb = 64;
  if (nb >= n) return potrf2(n, A, lda);
  for (int j = 0; j < n; j += nb) {
    const int jb = std::min(nb, n - j);
    syrk_ut(jb, j, &A_(0, j), lda, &A_(j, j), lda);
    if (!potrf2(jb, &A_(j, j), lda)) return false;
    if (j + jb < n) {
      gemm_tn(jb, n - j - jb, j, &A_(0, j), lda, &A_(0, j + jb), lda, &A_(j, j + jb), lda);
      trsm_lu(true, jb, n - j - jb, &A_(j, j), lda, &A_(j, j + jb), lda);
    }
  }
  return true;
}
#undef A_
}

bool solve_spd(const arma::mat& G, const arma::vec& b, arma::vec& x) {
  const int n = int(G.n_rows);
  if (G.n_cols != G.n_rows || b.n_elem != G.n_rows) throw std::invalid_argument("solve_spd: size mismatch");
  if (!n) { x.reset(); return true; }
  arma::mat R = G;
  if (!potrf(n, R.memptr(), n)) return false;
  x = b;
  trsm_lu(true, n, 1, R.memptr(), n, x.memptr(), n);
  trsm_lu(false, n, 1, R.memptr(), n, x.memptr(), n);
  return true;
}

}
