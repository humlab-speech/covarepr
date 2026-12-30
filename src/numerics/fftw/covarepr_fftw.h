/* covarepr interface to the vendored FFTW 3.3.8 (scalar double, see PATCHES). Usable from C and C++.
 *
 * Every FFTW symbol is renamed fftw_* -> covarepr_fftw_* by fftw_rename.h, so the usual names below resolve to the
 * vendored copy and cannot collide with a system FFTW loaded into the same R process. The names covarepr uses:
 *
 *   fftw_plan_dft_1d(n, in, out, FFTW_FORWARD or FFTW_BACKWARD, FFTW_ESTIMATE | FFTW_UNALIGNED)
 *   fftw_plan_dft_r2c_1d(n, in, out, FFTW_ESTIMATE | FFTW_UNALIGNED)
 *   fftw_plan_dft_c2r_1d(n, in, out, FFTW_ESTIMATE | FFTW_UNALIGNED)
 *   fftw_execute_dft(p, in, out), fftw_execute_dft_r2c(p, in, out), fftw_execute_dft_c2r(p, in, out)
 *   fftw_destroy_plan(p)
 *
 * Rules (MATLAB R2025b parity, see tools/numerics/README.md):
 * - Plan only with FFTW_ESTIMATE (machine-independent plans) and FFTW_UNALIGNED (the new-array execute functions then
 *   accept arrays of any alignment). Never FFTW_MEASURE/PATIENT or wisdom.
 * - Plan creation and destruction use one global planner and are NOT thread-safe: the caller must serialize every
 *   fftw_plan_* and fftw_destroy_plan call (one mutex, or plan before entering a parallel region). This header has no
 *   lock of its own. Executing an existing plan with fftw_execute_dft* on caller-owned arrays is thread-safe.
 * - fftw_plan_* returns NULL if no plan can be made; the caller turns that into an error.
 * - c2r overwrites its input array (FFTW's default for c2r): execute it on a scratch copy. (FFTW_PRESERVE_INPUT gives
 *   the same values on the MATLAB fixtures, see tools/numerics/fftw_check.c.)
 * - Unnormalized: a backward transform is n times the inverse; MATLAB's ifft divides each element by n.
 * - Fatal internal failures (out of memory inside the planner) call the hook set with covarepr_fftw_set_fatal_hook;
 *   the hook must not return. Without a hook the process traps (no abort/exit/stdio in the vendored objects).
 *
 * covarepr's policy (src/prim_fft.cpp, the only caller): one global plan cache keyed by (kind, n), 16 entries, one
 * std::mutex around every fftw_plan_* / fftw_destroy_plan; plans are shared_ptr-owned so eviction cannot destroy a
 * plan another thread is executing (the last owner destroys it, taking the mutex). The fatal hook, installed on first
 * use, marks FFTW unusable (later FFT calls throw without touching FFTW, the mutex or any plan, which are abandoned),
 * then raises an R error with Rf_error on R's main thread (a longjmp: no C++ exception may cross FFTW's C frames) or,
 * inside an OpenMP parallel region where R must not be called, traps. fftw_cleanup is not called after a failure:
 * the planner state is unknown. A NULL plan (no failure, just no plan) becomes a std::runtime_error.
 */
#ifndef COVAREPR_FFTW_H
#define COVAREPR_FFTW_H

#include "fftw_rename.h"
#include "api/fftw3.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef void (*covarepr_fftw_fatal_fn)(const char *expr, int line, const char *file);
/* Installs f (NULL removes it) and returns the previous hook. */
covarepr_fftw_fatal_fn covarepr_fftw_set_fatal_hook(covarepr_fftw_fatal_fn f);

#ifdef __cplusplus
}
#endif

#endif
