// fft/ifft as MATLAB R2025b computes them, through the vendored FFTW 3.3.8 (src/numerics/fftw; rules in
// covarepr_fftw.h): real input -> r2c, upper half filled by conjugate symmetry; complex input -> c2c forward;
// ifft -> c2c backward, each element divided by n; ifft of an exactly conjugate-symmetric vector (MATLAB detects it)
// and ifft(..., 'symmetric') -> c2r of the bins 0..n/2, each element divided by n.
#include "prim.h"
#include "covarepr_fftw.h"
#include <atomic>
#include <list>
#include <memory>
#include <mutex>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {
using cx = std::complex<double>;

// Set by the fatal hook. FFTW's state is undefined after a failed internal check (and the planner mutex may still
// be held), so every later call fails fast instead of touching FFTW again; plans are leaked, not destroyed.
std::atomic<bool> fftw_broken{false};

// Planner failure policy (see covarepr_fftw.h): FFTW calls this only after a failed internal check, in practice out of
// memory in X(malloc_plain) while planning or executing. It must not return and nothing may unwind through FFTW's C
// frames, so: mark FFTW unusable, then on R's main thread raise an R error (Rf_error longjmps over FFTW and the C++
// frames above it; their destructors do not run, which is why the mutex and plans are abandoned, not reused), and in
// an OpenMP worker thread, where R must not be called, trap. covarepr_fftw_cleanup() is not called: the planner is
// in an unknown state. omp_in_parallel() is false in an inactive region (threads = 1, "if" clause false), so there the
// hook longjmps out of the OpenMP construct on the main thread; libomp/libgomp keep no per-region state for an
// inactive region, and FFTW is abandoned either way.
extern "C" void cvp_fftw_fatal(const char* expr, int line, const char* file) {
  fftw_broken = true;
#ifdef _OPENMP
  if (omp_in_parallel()) __builtin_trap();
#endif
  Rf_error("FFTW internal failure (%s at %s:%d), most likely out of memory; FFT is unavailable until R restarts",
           expr, file, line);
}

std::mutex& planner_mutex() {   // serializes every fftw_plan_* and fftw_destroy_plan; never destroyed
  static std::mutex* m = new std::mutex;
  return *m;
}

struct Plan {
  fftw_plan p;
  explicit Plan(fftw_plan q) : p(q) {}
  Plan(const Plan&) = delete;
  Plan& operator=(const Plan&) = delete;
  ~Plan() {
    if (fftw_broken) return;
    std::lock_guard<std::mutex> g(planner_mutex());
    fftw_destroy_plan(p);
  }
};
using PlanPtr = std::shared_ptr<const Plan>;

enum class Kind { forward, backward, r2c, c2r };
struct Entry { Kind kind; int n; PlanPtr plan; };
constexpr std::size_t cache_capacity = 16;
struct CacheStats { long long hits = 0, misses = 0, evictions = 0; };
std::list<Entry>& plan_cache() { static std::list<Entry>* c = new std::list<Entry>; return *c; }
CacheStats& plan_stats() { static CacheStats* s = new CacheStats; return *s; }

// Plans by (kind, n), most recently used first. A caller keeps its shared_ptr while executing, so evicting a plan
// never frees it under a running transform; the last owner destroys it (taking the mutex). Never destroyed itself,
// so no plan outlives FFTW at unload.
PlanPtr get_plan(Kind kind, int n) {
  if (fftw_broken) throw std::runtime_error("fft: FFTW failed earlier in this session; restart R");
  // Both declared before the lock, so they are released (and a Plan possibly destroyed, which takes the mutex) only
  // after it is unlocked, also when push_front throws
  PlanPtr evicted, plan;
  std::lock_guard<std::mutex> g(planner_mutex());
  static bool hooked = false;
  if (!hooked) { covarepr_fftw_set_fatal_hook(cvp_fftw_fatal); hooked = true; }
  std::list<Entry>& cache = plan_cache();
  CacheStats& stats = plan_stats();
  for (auto it = cache.begin(); it != cache.end(); ++it)
    if (it->kind == kind && it->n == n) {
      cache.splice(cache.begin(), cache, it);
      ++stats.hits;
      return cache.front().plan;
    }
  ++stats.misses;
  // FFTW_ESTIMATE never reads or writes these; they only make the plan out of place, as every execution is
  const std::size_t nc = kind == Kind::r2c || kind == Kind::c2r ? std::size_t(n) / 2 + 1 : std::size_t(n);
  std::vector<cx> a(nc), b(nc);
  std::vector<double> r(n);
  fftw_complex* ca = reinterpret_cast<fftw_complex*>(a.data());
  fftw_complex* cb = reinterpret_cast<fftw_complex*>(b.data());
  const unsigned flags = FFTW_ESTIMATE | FFTW_UNALIGNED;
  fftw_plan p = nullptr;
  switch (kind) {
    case Kind::forward: p = fftw_plan_dft_1d(n, ca, cb, FFTW_FORWARD, flags); break;
    case Kind::backward: p = fftw_plan_dft_1d(n, ca, cb, FFTW_BACKWARD, flags); break;
    case Kind::r2c: p = fftw_plan_dft_r2c_1d(n, r.data(), ca, flags); break;
    case Kind::c2r: p = fftw_plan_dft_c2r_1d(n, ca, r.data(), flags); break;
  }
  if (!p) throw std::runtime_error("fft: FFTW could not plan a transform of length " + std::to_string(n));
  try {
    plan = std::make_shared<const Plan>(p);
  } catch (...) {
    fftw_destroy_plan(p);
    throw;
  }
  cache.push_front({kind, n, plan});
  if (cache.size() > cache_capacity) {
    evicted = std::move(cache.back().plan);
    cache.pop_back();
    ++stats.evictions;
  }
  return plan;
}

fftw_complex* fc(const cx* p) { return reinterpret_cast<fftw_complex*>(const_cast<cx*>(p)); }

// c2c out of place; FFTW leaves the input of an out-of-place c2c untouched
void c2c(const cx* x, int n, cx* y, bool forward) {
  const PlanPtr p = get_plan(forward ? Kind::forward : Kind::backward, n);
  fftw_execute_dft(p->p, fc(x), fc(y));
}

bool conj_symmetric(const arma::cx_vec& x) {
  const arma::uword n = x.n_elem;
  if (!n || x(0).imag() != 0) return false;
  for (arma::uword k = 1; k < n; ++k)
    if (x(k) != std::conj(x(n - k))) return false;
  return true;
}
}

namespace cvp {

void rfft(const double* x, int n, std::complex<double>* half) {
  if (n < 0) throw std::invalid_argument("fft: negative length");
  if (!n) return;
  const PlanPtr p = get_plan(Kind::r2c, n);
  fftw_execute_dft_r2c(p->p, const_cast<double*>(x), fc(half));
}

void irfft(const std::complex<double>* half, int n, double* x) {
  if (n < 0) throw std::invalid_argument("ifft: negative length");
  if (!n) return;
  std::vector<cx> h(half, half + n / 2 + 1);   // c2r overwrites its input
  const PlanPtr p = get_plan(Kind::c2r, n);
  fftw_execute_dft_c2r(p->p, fc(h.data()), x);
  for (int k = 0; k < n; ++k) x[k] /= n;
}

arma::cx_vec fft(const arma::cx_vec& x, int n) {
  if (n < 0) throw std::invalid_argument("fft: negative length");
  arma::cx_vec y(n);
  if (!n) return y;
  if (x.n_elem == arma::uword(n)) {
    c2c(x.memptr(), n, y.memptr(), true);
  } else {
    arma::cx_vec p(n, arma::fill::zeros);
    const arma::uword keep = std::min<arma::uword>(n, x.n_elem);
    if (keep) p.head(keep) = x.head(keep);
    c2c(p.memptr(), n, y.memptr(), true);
  }
  return y;
}

arma::cx_vec fft(const arma::vec& x, int n) {
  if (n < 0) throw std::invalid_argument("fft: negative length");
  arma::cx_vec y(n);
  if (!n) return y;
  if (x.n_elem == arma::uword(n)) {
    rfft(x.memptr(), n, y.memptr());
  } else {
    arma::vec p(n, arma::fill::zeros);
    const arma::uword keep = std::min<arma::uword>(n, x.n_elem);
    if (keep) p.head(keep) = x.head(keep);
    rfft(p.memptr(), n, y.memptr());
  }
  for (int k = n / 2 + 1; k < n; ++k) y(k) = std::conj(y(n - k));
  return y;
}

arma::cx_vec ifft(const arma::cx_vec& x) {
  const int n = int(x.n_elem);
  if (!n) return arma::cx_vec();
  if (conj_symmetric(x)) {
    arma::vec r(n);
    irfft(x.memptr(), n, r.memptr());
    return arma::cx_vec(r, arma::zeros<arma::vec>(n));
  }
  arma::cx_vec y(n);
  c2c(x.memptr(), n, y.memptr(), false);
  for (auto& v : y) v = cx(v.real() / n, v.imag() / n);   // MATLAB divides each part; complex/complex would not
  return y;
}

// ifft(x, 'symmetric'): only bins 0..floor(n/2) are used, DC and Nyquist taken as real
arma::vec ifft_symmetric(const arma::cx_vec& x) {
  const int n = int(x.n_elem);
  if (!n) return arma::vec();
  std::vector<cx> h(x.memptr(), x.memptr() + n / 2 + 1);
  h[0] = h[0].real();
  if (n % 2 == 0) h[n / 2] = h[n / 2].real();
  arma::vec r(n);
  irfft(h.data(), n, r.memptr());
  return r;
}

// After a fatal FFTW failure the mutex may be held by an abandoned frame: fail instead of locking it
void fft_cache_stats(long long* size, long long* hits, long long* misses, long long* evictions) {
  if (fftw_broken) throw std::runtime_error("fft: FFTW failed earlier in this session; restart R");
  std::lock_guard<std::mutex> g(planner_mutex());
  *size = static_cast<long long>(plan_cache().size());
  *hits = plan_stats().hits;
  *misses = plan_stats().misses;
  *evictions = plan_stats().evictions;
}

void fft_cache_reset_stats(bool clear) {
  if (fftw_broken) throw std::runtime_error("fft: FFTW failed earlier in this session; restart R");
  std::list<Entry> dropped;   // declared before the lock: plans are destroyed (taking the mutex) after unlock
  std::lock_guard<std::mutex> g(planner_mutex());
  plan_stats() = CacheStats();
  if (clear) dropped.swap(plan_cache());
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
  if (coeff) r /= std::sqrt(cvp::sumsq(x) * cvp::sumsq(y));  // xcorr.m: sum(abs(x).^2)
  return r;
}

}
