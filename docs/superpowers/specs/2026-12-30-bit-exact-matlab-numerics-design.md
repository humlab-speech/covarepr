# Bit-exact MATLAB numerics for covarepr

Date: 2026-12-30. Status: draft for approval.

## Intent

Downstream users (wrapper package `superassp-covarepr`) asked three things:

- (a) accept an H1H2 bound exception of about 2.5e-11 on `a1_win_44k_16`;
- (b) accept covarepr's VAD posterior bounds (16 of 36 outputs above default tolerance, worst 2.45e-9, held under a 3e-9 ceiling);
- (c) export `hspec2spec` and `hspec2fwcep` so `env_te` can match COVAREP fully.

The owner's direction: fix fidelity in covarepr itself rather than approve exceptions.

Measured root cause of (a) and (b): MATLAB R2025b arm64 computes `fft`/`ifft` with FFTW 3.3.8 and the elementary functions
with netlib fdlibm 5.3. covarepr uses pocketfft and Apple/glibc libm, which round differently. `lpc` (order 46-48 at 44.1 kHz) is
ill-conditioned and amplifies the rounding noise to about 1e-11 (IAIF glottal flow, H1H2) and about 1e-8 (VAD `lperr`/SRH rows,
posteriors up to 2.45e-9). The earlier QUIRKS.md statement "bit-exact FFTW matching is not attempted" is wrong: it is achievable.

## Evidence (spikes, 2026-12-29; scripts in the session scratchpad, to be moved into `tools/numerics/`)

- FFTW 3.3.8, scalar double, built with `-O3 -ffp-contract=off`, `FFTW_ESTIMATE` plan, r2c for real input, c2r for the real
  symmetric inverse, `ifft` dividing by n: 100 % bit-identical to MATLAB `fft`/`ifft` at 29 sizes (powers of two, composites 400, 441,
  1000, 1500, 4410, 20000, primes 3 to 1021; real fft, complex fft, complex ifft). FFTW 3.3.10 or FMA builds: 56-64 % match. pocketfft: about 50 %.
- fdlibm 5.3 reproduces MATLAB `cos sin tan atan tanh exp log log10 pow hypot` and complex `abs`: 0 mismatches in 2e6 random inputs each. Apple libm differs 5-15 %.
- FFTW 3.3.8 + fdlibm `hypot` reproduces `lpc`'s autocorrelation `r` bit-exactly: 2600/2600 (order 12) and 9400/9400 (order 46) values.
  `levinson` in covarepr was already exact given `r`.
- `hanning(401)` and `hamming(1024)` are exact with fdlibm `cos`.
- Not solved: MATLAB `sum`/`mean`/`dot`/`norm` accumulation order (naive left-to-right matches only for n < 63; simple lane and pairwise patterns fail).
  `blackman(801)` mismatched with a quick formula test (probably my formula, unresolved).
- Not shown: end-to-end exactness of IAIF, VAD, VQ after the swap. Only primitives are proven.

## Goals

1. Replace pocketfft with vendored FFTW 3.3.8 (scalar double, ESTIMATE plans) behind the existing `prim_fft` interface.
2. Replace libm `cos sin tan atan atan2? tanh exp log log10 pow hypot` (about 91 `std::` call sites, 35 files) with vendored fdlibm 5.3 in a private namespace.
   (`sqrt` is correctly rounded by IEEE, needs no replacement. `atan2`, `asin`, `acos`, `sinh`, `cosh` etc.: check whether MATLAB uses fdlibm for them; spike before swapping.)
3. Re-measure every parity bound against the MATLAB goldens after the swap. Where results become exact or near-exact, tighten bounds
   (toward `expect_identical`/1e-15 as the data allow) and delete the VAD and H1H2 exceptions.
4. If gaps remain, find the cause. First suspect: `sum` accumulation order (also `mean`, `dot`, `norm`, `std`, matrix products). Crack it from MATLAB experiments, replicate it in one primitive, and use it everywhere.
5. Export `hspec2spec`, `hspec2fwcep`, `fwcep2hspec` as `cvp_*`, with MATLAB fixtures and contract tests. Consider `VAD_Drugman_FeatureExtraction`, `wrap`, `daless_*` after (a)/(b) are settled; export only if there is a downstream user and a fixture.
6. Answer the wrapper in writing: (a) and (b) withdrawn once the new bounds hold; (c) done, plus the `cvp_mcep_te` pointer.
7. Correct QUIRKS.md; document the numerics policy; add the probes to `tools/numerics/` so the claim can be re-verified.

## Non-goals

- Bit-exactness on MATLAB for Intel/Windows/Linux. Target is MATLAB R2025b macOS arm64 (the source of all fixtures). Our results will be identical across our own platforms, which is the point; other MATLAB builds may differ and are out of scope.
- Matching MATLAB `svd`/`eig`/BLAS/LAPACK (already handled separately, see SVD divergence decisions).
- Speed work. FFTW scalar ESTIMATE must not be slower than a small factor than pocketfft on benchmark `tools/bench`; a large regression blocks release.
- Linking system FFTW or libm. Everything is vendored so results do not depend on the host.

## Anti-goals

- Tightening a bound without a measured, understood reason; loosening any bound.
- Silent fallback: if the exact backend is not compiled in, the package must say so (e.g. an internal `cvp_numerics()` string), not quietly return slightly different numbers.
- Changing outputs for users beyond rounding-level differences, except where a bound proves an earlier discrepancy.

## Constraints

- License: package is GPL (>= 3). FFTW is GPL-2+ (compatible); fdlibm has a permissive notice. Both go in `LICENSES.md` and `inst/COPYRIGHTS` with `Authors@R` `cph` entries, as CRAN requires for bundled code.
- CRAN: current tarball about 4.3 MB against the 5 MB soft limit. Vendored FFTW scalar subset is about 6.5 MB raw (about 1.2 MB compressed): kernel, api, dft scalar, rdft scalar, reodft. Fixtures in `tools/cran_fixtures.txt` may need trimming. Must build with R CMD check on macOS, Linux, Windows (win-builder) with no configure-time network access, no system FFTW.
- Floating point: `-ffp-contract=off` is needed for the FFTW and fdlibm objects and probably for all covarepr code (FMA contraction changes rounding; arm64 clang contracts by default). Must work with gcc, clang, and R's Windows toolchain. Prefer a Makevars flag; fall back to configure detection if a compiler rejects it.
- FFTW build: needs a hand-written `config.h` and the codelet subset; no autotools in the package. Planner must be ESTIMATE only (MEASURE would make results machine-dependent and was shown to give the same plans for the sizes tested, but is not guaranteed).
- Thread safety: FFTW plan creation is not thread-safe. covarepr uses OpenMP in `env_te`, `hspec2fwcep`, wavelet filters. Plans must be created under a lock or before the parallel region; execution with `fftw_execute_dft` style new-array calls is safe.
- Plan caching: plans per (size, kind) cached to keep speed; cache must be bounded and thread-safe.
- Symbol hygiene: prefix FFTW and fdlibm symbols (`covarepr_fftw_*`, `fd_*`); no collision with R's or other packages' libraries. R CMD check must not report `abort`, `exit`, `printf`, or `stdout` usage from vendored code; strip or stub those.
- MATLAB runs only through `tools/matlab/run.sh "<code>" <timeout>` (direct `matlab -batch` hangs).

## Approaches considered

- **A. Approve the exceptions.** No cost, but leaves permanent 1e-11 and 1e-9 holes, contradicts the owner's direction. Rejected.
- **B. Exact primitives, vendored in the package (chosen).** FFTW 3.3.8 plus fdlibm, always compiled. Fidelity is a property of the package, independent of platform and install route; the wrapper can rely on it. Cost: about +1.2 MB compressed, build-time, licensing book-keeping, fixture trimming for CRAN.
- **C. Exact backend as an optional build** (configure flag; GitHub/r-universe only; CRAN keeps pocketfft). Removes the CRAN size risk, but fidelity then depends on the install route, which the wrapper cannot control. Kept as fallback if B pushes the CRAN tarball past the limit after trimming.

Chosen by the owner: B ("B"). Fallback to C only if size cannot be brought under the limit; that decision comes back to the owner.

## Design

### Layers

1. `src/numerics/fdlibm/` : vendored fdlibm 5.3 sources (about 15 files), symbols renamed `fd_*`, little-endian macros defined locally, no libm dependency. Header `src/prim_math.h` exposes `cvp::cos`, `cvp::sin`, ... as inline forwards to `fd_*`. A single `#define`-free namespace function set, so call sites change from `std::cos` to `cvp::cos` mechanically. A check (test or CI grep) fails the build if `std::cos|sin|exp|...` reappear in `src/`.
2. `src/numerics/fftw/` : FFTW 3.3.8 subset, scalar double, hand-written `config.h`, codelets for the sizes FFTW needs, symbols prefixed. Built into the package shared library (or a static lib in `src/`, via `Makevars` `OBJECTS`/subdirectory rules; builder's call).
3. `src/prim_fft.cpp` keeps its current interface (`rfft`, `cfft`, `irfft`, `cifft`, etc.). Implementation moves from pocketfft to FFTW: r2c/c2r for real data (not c2c as now), `ifft` divides by n, plan cache with a mutex. pocketfft removed once nothing uses it (also saves 114 KB).
4. `prim_windows`, `prim_lpc`, `prim_filter` etc. use `cvp::` functions. MATLAB's formulas and evaluation order are preserved (already the case in `prim_windows.cpp`).
5. Sum order primitive (only if needed after step 1-4 measurement): `cvp::sum`, `cvp::dot`, used by every mean/std/norm/dot in the code base.

### Verification

- Unit probes (kept in `tools/numerics/`, run on demand through `tools/matlab/run.sh`): fft/ifft sizes, elementary functions, windows, lpc; their MATLAB dumps become small fixtures in `tests/fixtures-local/numerics/`. A tiny subset ships in the CRAN fixtures so CRAN checks still assert bit-exactness of the FFT and of fdlibm.
- After the swap, rerun the existing parity table (`tools/parity`) and the wrapper-side failing cases (`a1_win_44k_16`, VAD set). Record before/after in `tools/reports/`.
- Tighten bounds in `tests/testthat/helper-bounds*.R` to the new measured values with a stated margin (rule: measured max times a small factor, or exact equality when zero), file by file; remove the `lperr/srh 5e-8`, `posterior 5e-7` and the H1H2 allowance.
- Speed: run `tools/bench` before and after. Record in NEWS.
- Cross-platform: CI (GitHub Actions already in `.github/`) runs the exact-equality tests on macOS arm64, Linux x86_64, Windows. Results must be identical to the arm64 goldens. If x86_64 differs (it should not, since FMA off and fdlibm is portable), investigate before release.

### Release

- Bump to 0.3.0. NEWS: FFTW 3.3.8 and fdlibm vendored for MATLAB bit-parity; new exports; bounds tightened.
- QUIRKS.md: replace the "bit-exact FFTW matching is not attempted" passage with the numerics policy and the measured evidence; list what is still not bit-exact (sum order, if unresolved; MATLAB on other platforms).
- Reply note for the wrapper (`superassp-covarepr`): which exceptions to delete; which new functions exist.

## Staging (for the plan)

1. Spike carry-over into `tools/numerics/` (scripts and small fixtures). Add the numerics policy test.
2. fdlibm swap, all call sites. Measure. (Cheap, mechanical, independent of FFTW.)
3. FFTW vendoring and `prim_fft` swap. Measure. Check CRAN size, thread safety, symbol hygiene, Windows build.
4. Re-measure the end-to-end parity against goldens; cut `sum`-order work only if gaps remain above the target (exact or 1e-14 relative).
5. Tighten bounds, delete exceptions, new exports, docs, NEWS, release checks.

Each stage ends with a full test run and a recorded before/after table. Stage 2 can ship alone if stage 3 hits the CRAN size problem.

## Success criteria

- `a1_win_44k_16` H1H2 and all 36 VAD outputs pass the wrapper's default tolerance (rel 1e-10, abs 1e-12) with no exception, ideally exact.
- Every existing parity test still passes; none loosened.
- `fft`, `ifft`, `lpc` r, `hanning`, `hamming`, `blackman`, elementary functions are bit-identical to MATLAB in fixtures, on all CI platforms.
- Tarball under the CRAN limit (or the fallback decision is made explicitly).
- No new R CMD check warnings; the existing single NOTE (new submission) unchanged.

## Left to the builder

- Exact FFTW file subset and codelet list; how to compile it (subdirectory static lib vs flat `OBJECTS`).
- Plan cache design; the lock strategy.
- Which fixtures to trim for CRAN.
- Whether `atan2`, `asin`, `acos`, `sinh`, `cosh`, `expm1`, `log1p`, `cbrt` are used and match fdlibm in MATLAB (probe them like the others).
- The `blackman` discrepancy and the `sum` order investigation, if still needed.
- Which of the optional exports (`wrap`, `daless_*`, `VAD_Drugman_FeatureExtraction`) are worth exporting.

## Builder-check answers (calls marked "my call" are the author's, open to correction)

- No-FMA (corrected at plan time): CRAN rejects `-ffp-contract=off` in Makevars, so the package already uses `#pragma` in `src/cvp_fp.h`, included first by every C++ file. Vendored C files include the same pragma header first (clang `fp contract(off)`, gcc `optimize("fp-contract=off")`). A test compiles and runs the FFT fixtures so an FMA slip shows as a bit mismatch. The Makevars-flag wording earlier in this doc is superseded.
- Functions beyond the proven set (my call): probe each against MATLAB. Fdlibm-identical ones go behind `cvp::` and are covered by the grep ban. Others stay on libm, are listed in QUIRKS.md as not bit-exact, and are excluded from the ban.
- FFTW provenance (my call): pristine fftw-3.3.8.tar.gz, sha256 6113262f...ae303 (matches the official checksum; already downloaded in the spike). Vendor an unmodified subset plus a documented patch list (symbol prefix, stubbed abort/exit/printf, hand-written `config.h`) in `src/numerics/README`. fdlibm from netlib, same treatment.
- `prim_fft` semantics (my call): keep each caller's explicit knowledge of real/symmetric data; do not replicate MATLAB's symmetry auto-detection. Builder verifies per caller that MATLAB's own call takes the r2c/c2r path (`ifft(..., 'symmetric')` or detected symmetric) and matches it.
- Fixtures/MATLAB (answered): wrapper goldens are in `superassp-covarepr/tests/testthat/golden/covarep/`; MATLAB R2025b is available locally via `tools/matlab/run.sh`, so new fixtures can be generated.
- Threads (my call): add a test that results are identical for 1 and N threads.
- Optional exports (my call): only `hspec2spec`, `hspec2fwcep`, `fwcep2hspec` are in scope. `wrap`, `daless_*`, `VAD_Drugman_FeatureExtraction` are out of scope.

## Owner decisions (2026-12-30)

- Exactness is desirable, not mandatory. Release gate: wrapper default tolerance (rel 1e-10, abs 1e-12) with no exceptions; sufficiently good tolerances may be used where results are not bit-exact. The `sum`-order work is time-boxed to one stage; if not cracked, ship and record it in QUIRKS.md.
- CRAN tarball hard limit is 5 MB. Trim only fixtures of tests that are already skipped on CRAN; if the limit cannot be met, fall back to approach C and return the decision to the owner.
