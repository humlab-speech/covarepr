# Numerics probes

Evidence that MATLAB R2025b (macOS arm64) computes `fft`/`ifft` with FFTW 3.3.8 and elementary functions with netlib
fdlibm 5.3, and the tools to re-verify it. Design: `docs/superpowers/specs/2026-12-30-bit-exact-matlab-numerics-design.md`.
Every C file includes `src/cvp_fp.h` first (no FMA). MATLAB runs only through `tools/matlab/run.sh`.

## Fixtures

`tools/matlab/fx_numerics.m` writes groups `numerics_fft` (rfft, cfft, cifft, ifftsym; 15 sizes 1..20000),
`numerics_elem` (20 functions, 20000 inputs each) and `numerics_window` (hanning, hamming, blackman at 401/801/1024).
Full set: `tests/fixtures-local/numerics` (untracked, about 11 MB). Committed subset: `tests/fixtures/numerics`
(FFT sizes <= 441, first 500 inputs per function, windows at 401; about 290 KB).
Regenerate: `tools/matlab/run.sh fx_numerics 600` (about 40 s).

## Probes (this directory)

- `fdbuild.sh`: compiles fdlibm 5.3 from netlib (`FDLIBM=<dir> OUT=<dir>`; sources and `fdlibm.h` in one directory;
  `-D__LITTLE_ENDIAN=1234 -fno-strict-aliasing -ffp-contract=off`, symbols renamed `fd_*`, `sqrt` forwarded to hardware)
  and builds `fdprobe`.
- `fdprobe.c`: compares the `numerics_elem` fixtures with fdlibm and with the host libm. Run `OUT/fdprobe tests/fixtures-local/numerics`.
- `fdwindow.c`: compares the window fixtures with the formulas in `src/prim_windows.cpp` using fdlibm `cos`
  (link with `s_cos k_cos k_sin e_rem_pio2 k_rem_pio2 s_fabs s_floor s_scalbn s_copysign sq` objects; env `GENCOS=1` switches to
  the `gencoswin` argument order).
- `spike/`: original 2026-12-29 spikes (set `NUMERICS_DIR` for the `spike_*.m` dump directories; the C files take paths as arguments).
  `fft_sizes.c` (r2c, c2c forward and backward vs MATLAB at 29 sizes), `fft_probe.c` (lpc autocorrelation across plan flags and
  r2c/c2c variants), `fft_final.c` (FFTW 3.3.8 + fdlibm hypot reproduces `lpc` r), `fft_stage.c`, `fft_plans.c` (prints plans),
  `cmp_elem.c` (MATLAB vs libm vs MPFR), `fdcmp.c`, `red.c` (an early probe of `sum` orders,
  superseded by `sum_order.c`; see "Task 7b" below for the order that matches).
  FFTW build: pristine fftw-3.3.8.tar.gz, `./configure CFLAGS="-O3 -ffp-contract=off" --disable-fortran --disable-doc`
  (no `--enable-neon`: scalar codelets); plan flag `FFTW_ESTIMATE`, r2c/c2r for real data, `ifft` divides by n.

## What was proven

- FFTW 3.3.8 scalar no-FMA ESTIMATE: 100 % bit-identical to MATLAB `fft`/`ifft` at 29 sizes. FFTW 3.3.10 or FMA builds 56-64 %; pocketfft (the backend before FFTW) about 50 %.
- fdlibm 5.3 reproduces `cos sin tan atan tanh exp log log10 pow hypot` and complex `abs`: 0 mismatches in 2e6 random inputs each; Apple libm differs 5-15 %.
- FFTW + fdlibm `hypot` reproduces `lpc` autocorrelation: 2600/2600 (order 12), 9400/9400 (order 46).
- `hanning(401)`, `hamming(1024)` exact with fdlibm `cos`.

## Functions the spec left open (20000 random inputs each, 2026-12-30, `fdprobe`)

| function | MATLAB vs fdlibm | host libm differs |
|---|---|---|
| asin, acos, atan2 | exact (0 of 20000) | 8.6 %, 17.6 %, 17.9 % |
| sinh, cosh | exact | 25.7 %, 22.4 % |
| expm1, log1p | exact | 11.2 %, 6.6 % |
| cbrt | not applicable: MATLAB has no `cbrt`; `nthroot(x,3)` differs from fdlibm `cbrt` in 2328 (max 1 ulp), equal to host `cbrt` mismatches | 11.6 % |

Re-confirmed on the same inputs: `cos sin tan atan tanh exp log log10 pow` (vector and scalar exponent) `hypot` `abs(complex)`: 0 mismatches.
Only `asin` is used in `src/` (`prim_iir.cpp`), so only it needs a `cvp::` forward.

## blackman

MATLAB R2025b `blackman` is `toolbox/signal/signal/blackman.m` (gencoswin). Its argument order is `twoPiX = 2*pi*k/(L-1)`
(multiply first, then divide), then `0.42 - 0.5*cos(twoPiX) + 0.08*cos(2*twoPiX)`, first sample forced to 0, second half mirrored.
`src/prim_windows.cpp` computes `twopi * (k/(n-1))` (divide first), which differs in the last bit for 118/401, 242/801, 276/1024
samples (with fdlibm `cos`). With `twopi * k / (n - 1)` and the endpoints zeroed there are 0 mismatches at all three lengths.
`hamming` and `hanning` keep their current formulas (the gencoswin order would break hamming: 90/401 mismatches). Fix is pending in `src/`.

## Task 5 additions: complex helpers and remaining non-exact sites

Measured against MATLAB R2025b on random inputs (20000 unless noted; probes were temporary scripts under tools/matlab):
- `angle(z)` = `atan2(imag, real)` with fd_atan2: 0 mismatches (`cvp::arg`). `exp(complex)` = exp(re)*cos(im), exp(re)*sin(im): 0 mismatches (`cvp::exp`). `exp(1i*t)`/polar = (cos t, sin t): 0 mismatches (`cvp::polar`).
- `erfc`: fdlibm s_erf.c (vendored, `cvp::erfc`) 0 mismatches; platform libm erfc 6588/20000 mismatches.
- `sqrt(complex)`: platform libm csqrt mismatches 10685 (re) / 8155 (im). `cvp::csqrt` (t = sqrt((|x|+hypot(x,y))/2); x>=0: (t, y/2t); x<0: (|y|/2t, y<0 ? -t : t); x == 0: t = sqrt(|y|/2)) has 0 mismatches. Non-finite input falls back to std::sqrt. Extremes (6500 inputs, temporary probe): 4271 inputs with max(|x|,|y|) > 1e300 (scaled by 2^-512 so |x|+hypot cannot overflow; branches and sign use the unscaled input): 0 mismatches. 2060 inputs below 1e-300 (scaled by 2^512 only below DBL_MIN): 7 mismatches, all with max(|x|,|y|) between DBL_MIN and 1e-300 where MATLAB's scaling rule is not reproduced; subnormal-range results are documented as not guaranteed. Pinned by tests/testthat/test-numerics-complex.R (fixture tests/fixtures/numerics/numerics_complex, tools/matlab/fx_numerics_complex.m).
- Remaining non-exact: `imag(asin(i*y))` in prim_iir.cpp (arc_jac_sc1) uses fdlibm-form asinh: 1487/60000 mismatches vs MATLAB (platform std::asin(complex) was 40948/60000). `std::ceil(std::log2(winlen))` in alg_sinusoidal.cpp (allowlisted in test-numerics-policy.R; only the integer ceiling is used).

## Task 6: vendored FFTW (src/numerics/fftw)

- `vendor_fftw.sh <fftw-3.3.8 dir>`: copies the scalar subset into `src/numerics/fftw`, prepends the `cvp_fp.h`/`fftw_prefix.h`
  includes, applies `fftw_trig.patch`. Then `gen_fftw_rename.sh` (regenerates `fftw_rename.h`, the `covarepr_` prefix) and
  `gen_fftw_objects.sh` (regenerates the `FFTW_OBJECTS` block in `src/Makevars`). Provenance and patches: `src/numerics/fftw/PATCHES`.
- `fftw_check.sh [roots]`: compiles the vendored sources with `R CMD config CC/CFLAGS` (override with `CC=`/`CFLAGS=`) and runs
  `fftw_check.c` on the `numerics_fft` fixtures (committed and, if present, local). 2026-12-30: 0 of 247688 values differ
  (clang -O2, -O0, gcc 15 -O2; ESTIMATE|UNALIGNED on misaligned arrays, aligned plans, c2r with and without PRESERVE_INPUT).
- Twiddles: MATLAB's equal Apple's `__sincos_stret`. Separate `cos()`/`sin()` calls (clang -O0 without the patch) differ in
  19257 values, fdlibm `cos`/`sin` in 61323 (63274 of 247688 counting every case, `fftw_check.sh` with `-U__APPLE__`). Since the final review wave,
  non-Apple platforms use the fdlibm twiddles (kernel/trig.c), so Linux and Windows agree with each other and differ from MATLAB at rounding level.

## Task 7b: `sum` accumulation order (2026-12-30)

`sum_order.m` (MATLAB, `SUM_OUT=<dir> tools/matlab/run.sh "run('tools/numerics/sum_order.m')"`, about 1 min) writes 4 random
vectors (randn times 2^[-12,12]) and MATLAB's `sum`, `sum` with `maxNumCompThreads(1)`, `sum` of the row, `mean`, `sum(x.^2)`,
`dot` and `norm` of every prefix x(1:n) for 834 lengths 1..4e6; `sum_order.c` compares them with candidate orders.

MATLAB R2025b (macOS arm64) `sum` of a double vector, reproduced for every tested length and vector (`cvp::sum`, `src/prim_stats.cpp`):
- n < 44: in order, `((x1 + x2) + x3) + ...`.
- 44 <= n < 89000: four accumulators, element i (0-based) into lane i mod 4 (the tail too), combined `((a0 + a1) + a2) + a3`.
- n >= 89000, one computational thread: blocks of 4096 elements, each summed as above, block sums added in order.
  A last block of fewer than 44 elements is summed in order (68/68 lengths: 90113..90172 and 8 more after 94208 and 131072,
  8 randn vectors each; four lanes there: 38/68). The fixture's 122901 (last block 21) separates the two on its LCG data.
  The threshold is exact (88999 four-lane, 89000 blocked; 1001 consecutive lengths probed).
- n >= 89000 with more threads: the vector is split across threads and the result depends on `maxNumCompThreads`
  (deterministic for a given count). Two threads are reproduced (m = n - n mod 2, halves at floor(t*m/2), each blocked as above,
  the odd last element added to the first half's sum before the second half); 3, 4 and 10 threads are not (no equal-split,
  granule or tail placement tried matched all lengths). `cvp::sum` uses the one-thread order, so long sums (over whole signals of
  89000 samples or more) can differ from a default MATLAB session in the last bits.
- Same order: column vectors, row vectors, each column of `sum(A)`, `sum(x, 'omitnan')` without NaN, `mean` (= sum/n), `var`/`std`
  (var.m: `sum(abs(x - sum(x)/n).^2)/(n-1)`). `sum(A, 2)` adds the columns in order (500 rows x 100 columns: in-order 500/500).
- Not cracked: `dot` and `norm` (Apple Accelerate BLAS, `version -blas`): no lane count 1..32, tail placement, combine tree, with or
  without FMA matches beyond a few lengths. Call sites that MATLAB writes as `dot`/`norm`/`x'*y` keep `arma::dot`/`arma::norm`.

Earlier candidates explain the old "not naive from 63" finding: R's (and red.c's) sequential sum agrees with MATLAB below 44
elements and by chance at some larger lengths; the four-lane order with the tree combine `(a0 + a1) + (a2 + a3)` matches about
a third of lengths only. Committed fixture: `tests/fixtures/numerics/numerics_sum` (`tools/matlab/fx_numerics_sum.m`, sums of
prefixes of two exactly representable LCG sequences up to 131073, regenerated by `test-numerics-sum.R`; about 2 KB).

## Task 9: filter order, firls, besseli and resample (2026-12-30)

### filter order

`filter(b, a, x)` (MATLAB R2025b arm64), reproduced by `src/prim_filter.cpp` and checked on 330000 outputs of random
filters (n <= 600) plus 1210 random FIR filters at n = 1024 + 1..512 and 13 shorter lengths (`tests/fixtures-local`,
`fx_numerics_dsp.m`, `test-numerics-dsp.R`):
- Fewer than 17 numerator taps and fewer than 17 denominator coefficients after a(1): plain direct form II transposed.
- Otherwise each output is the transposed-form sum from the highest tap down, b(k)*x then a(k)*y per tap. A part with 17
  or more coefficients is added with fused multiply-add except its top (count mod 8) taps and late terms: b(k)*x(t) is
  plain once t >= n - 16 (k < 16) or t >= n - 8*floor(k/8) - 7; a(k)*y(t) once t >= n - 17 (k <= 16) or
  t >= n - 8*floor((k-1)/8) - 8 (0-based). b(1)*x(i) is fused only for a long numerator and i < n - 16.
- Pure FIR (a = 1, 17+ taps) with n >= 1024 runs in chunks of 512 outputs, the last one short. Within chunk [s, e) the end
  rules hold with e for n, except that taps k >= 8*floor((e-s)/8) go plain only in the last (e-s) mod 8 outputs, and a
  chunk of at most 16 outputs is plain throughout. Inputs before s: plain when t <= s - L + 16, and from output s + 16 on
  also for taps k >= L - 7 + (i - s - 16) mod 8; the top (L mod 8) taps are plain only for t >= s. IIR filters with long
  parts are not chunked (n up to 5000 probed).
- Evidence: `filter_terms.m` (two-sample impulses whose two products nearly cancel, so y(i) shows whether one given term
  b(k)*x(t) was fused; `FILTER_OUT=<dir> tools/matlab/run.sh "run('tools/numerics/filter_terms.m')"`, about 30 s) and
  `filter_terms.c` (the same rule as `fir_plain`): 0 of 550000 terms disagree, 17 (L, n) configurations.

### firls, mldivide

`firls.m` builds b from its local sinc and, unless the bands cover [0, 1] contiguously with one weight, solves G\b with
G = sum over bands of (.5*F2*(sinc(2*I1*F2)+sinc(2*I2*F2)) - .5*F1*(...))*wt^2. MATLAB's `\` on that SPD G is
reference LAPACK dpotrf ('U', NB = 64, dpotrf2) + dpotrs over Accelerate BLAS (`src/prim_linalg.cpp`, Accelerate loaded
with dlopen on Apple, plain loops elsewhere): bit-identical for n = 21..151 (iaif high-pass at 8, 11.025, 12, 16 kHz).
Not identical: n <= 16 (triangular solve) and n >= 192 (iaif at 22.05 kHz and up: n = 208, 415, 451). At n = 415 the first
difference is R(129,130): the dsyrk update agrees with MATLAB, MATLAB divides by R(129,129) where Accelerate's 1x1 dtrsm
in dpotrf2 multiplies by the reciprocal (it agrees in blocks one and two). Tried without a match: NB 16..512, unblocked
dpotf2, Accelerate's dpotrf, split or dgemm-based updates, 16..4096-byte alignment, reference trsm below size thresholds.

### besseli, kaiser, resample

`besseli(0, z)` for real z is AMOS (libmwmathspec C++ translation: CSERI for z <= 2, CMLRI below RL = 21.78, CASYI
above) with fdlibm `exp`; the real-argument specialisation in `src/prim_resample.cpp` is bit-identical on 13667 z in
[0, 30] (netlib's double-precision zbesi.f is not: about 60 % of z in (2, 30] differ by up to 6 ulp, as it orders the
Miller step as (fkk+fnf)*(rz*p2)). `kaiser.m` mirrors the half window from xi = 4*(k + (1-odd)/2)^2. `upfirdn` (inside
`resample`) adds the products from the newest input sample back. With these, `resample` is bit-identical for p/q = 2/1,
4/3, 160/441, 1/2 and 80/147, and the VAD (which resamples to 16 and 8 kHz) matches the wrapper goldens to 1e-14.

### Task 9 notes and quirks (fix round 1)

- **filter, long IIR (verified).** `fx_numerics_dsp.m` adds `iir_<nb>_<na>_<n>` cases (local): a of length 18 and 26,
  b and a both 20, b of 41 and 17 with a of 20 and 3, b of 139, 41 and 25 with a = [1 -0.9], n = 600 to 2600. All 8 are
  bit-identical, so the single-chunk rules in `filter_long` stand for IIR filters with a long part.
- **filter speed.** Outputs away from a chunk's last 16 have plain terms only in the top 16 taps, so `filter_fir` tests
  only those (0 of 1.5e10 lower terms are plain, L = 17..900, n = 17..3100) and runs four outputs at once. Seconds
  (median, macOS arm64, d06ca84 -> now): 829-tap filter of 1 s at 44.1 kHz 0.063 -> 0.056; iaif_gci 1 s 0.375 -> 0.387;
  iaif_ola 2 s 1.64 -> 1.76; gci_sedreams 2 s 0.308 -> 0.375; resample 160/441 3 s 0.024 -> 0.024; firls(828) 0.053 -> 0.048.
  Long IIR stays scalar: b and a of 20 on 1 s, 0.001 -> 0.008 (no pipeline caller has a long a).
- **firls closed form (M1).** In firls.m `fullband` means two or more contiguous bands. [0, 1] need not be covered, and
  a single band goes to G\b. The weights count as constant when `sum(wt - wt(1)) == 0` with `wt = abs(sqrt(W))`, so
  W = [1 4 0] is "constant". The constant scale is wt^2 = W, applied once in b and once in `(wt(1)^2)*4*b`.
  `cvp_firls` follows this. Checked against MATLAB on 8 designs:
  - contiguous [.1 .5 .5 .9], W = [2 2] and [1 4 0]: bit-identical;
  - one band, W = 3: before the fix it was 9 times MATLAB's result; it now takes G\b and is within 1 ulp;
  - non-constant W with 16 or fewer unknowns: within 1 ulp, the small-n Cholesky limit noted above.
- **filtfilt (M5).** MATLAB's filtfilt calls filter, but `cvp::filtfilt` still runs `df2t` from its zi state for every
  length. For 17 or more taps it therefore does not follow MATLAB's fused order, and it is not bit-identical there.
  There are no fixtures and no measurement for it. Its callers (`src/alg_*.cpp`) use short filters, where both are
  plain df2t.
- **besseli(0, Inf) = Inf**, as in MATLAB (`kaiser(n, Inf)` is then NaN, `kaiser(4, 800)` = [0 NaN NaN 0], both as
  MATLAB).
- **Core-tier guard (M7).** Committed `tests/fixtures/numerics` is 297,431 B of the 300 KB (307,200 B) cap. That leaves
  9.8 KB, and a filter case with n >= 1024 takes about 16 KB. The core tier therefore checks inline instead
  (`test-numerics-dsp.R`, no fixture bytes):
  - inputs come from a Park-Miller LCG, written the same way in `fx_numerics_dsp.m`;
  - MATLAB outputs are stored as hex: 25 outputs of a 41-tap filter at the 512 and 1024 chunk edges and the n = 1040
    tail, and 7 outputs of resample(x, 160, 441);
  - two firls closed-form designs are checked the same way.
- **Residual row.** a1_win_44k_16 H1H2 is the one documented exception. Run `hp_substitution.R` with the MATLAB taps from
  `firls(828, ...)` and iaif_gci g becomes bit-identical, with QOQ, H1H2, HRF and PSP at 0. NAQ stays at 6.9e-18, which
  is get_vq_params' own residual and inside tolerance. The row is therefore caused only by the 415-unknown Cholesky.
