/* config.h for the FFTW 3.3.8 subset vendored in covarepr (hand-written, replaces the configure output).
 *
 * Reference: `./configure --disable-shared --enable-static --disable-fortran --disable-doc CFLAGS="-O3 -ffp-contract=off"`
 * on macOS arm64 (the build shown bit-identical to MATLAB R2025b fft/ifft). Everything that changes which plan FFTW picks
 * or how it computes is kept identical to that build; build-environment probes are replaced by portable choices.
 *
 * Must stay undefined (each one changes results):
 *   FFTW_SINGLE, FFTW_LDOUBLE, FFTW_QUAD   precision: double only
 *   HAVE_FMA                               planner cost model counts an fma as 2 flops without it (kernel/planner.c)
 *   ARCH_PREFERS_FMA                       codelets would use the fma-ordered operation sequence
 *   HAVE_SSE2 ... HAVE_NEON, HAVE_GENERIC_SIMD*   SIMD codelets (not vendored)
 *   HAVE_THREADS, HAVE_OPENMP              threads (not vendored)
 */
#ifndef COVAREPR_FFTW_CONFIG_H
#define COVAREPR_FFTW_CONFIG_H

#define PACKAGE "fftw"
#define VERSION "3.3.8"
#define PACKAGE_VERSION "3.3.8"
#define PACKAGE_NAME "fftw"
#define PACKAGE_STRING "fftw 3.3.8"
#define PACKAGE_TARNAME "fftw"
#define PACKAGE_BUGREPORT "fftw@fftw.org"
#define PACKAGE_URL ""
#define FFTW_CC "vendored in covarepr (R toolchain, no FMA)"   /* only the string fftw_cc */
#define CODELET_OPTIM ""

#define DISABLE_FORTRAN 1

/* Standard C99 headers and types (present on every R toolchain). */
#define STDC_HEADERS 1
#define HAVE_STDDEF_H 1
#define HAVE_STDLIB_H 1
#define HAVE_STRING_H 1
#define HAVE_LIMITS_H 1
#define HAVE_STDINT_H 1
#define HAVE_INTTYPES_H 1
#define HAVE_UINTPTR_T 1
#define HAVE_PTRDIFF_T 1
#define HAVE_MEMSET 1
#define HAVE_MEMMOVE 1
#define HAVE_SQRT 1
#define SIZEOF_DOUBLE 8
#define SIZEOF_FLOAT 4
#define SIZEOF_UNSIGNED_INT 4      /* md5 word type; 4 on every platform R supports */

/* alloca for small (< 64 KiB) scratch buffers, as in the reference build. gcc/clang use __builtin_alloca, so no
   <alloca.h> is needed. Without these two, FFTW uses malloc instead; results are the same. */
#if defined(__GNUC__)
#define HAVE_ALLOCA 1
#define FFTW_ENABLE_ALLOCA 1
#endif

/* Timing is only used by FFTW_MEASURE and planner time limits, never by FFTW_ESTIMATE. WITH_SLOW_TIMER uses clock()
   from <time.h> instead of cycle counters (kernel/cycle.h, not vendored) and gettimeofday/<sys/time.h>/<unistd.h>. */
#define WITH_SLOW_TIMER 1

#endif
