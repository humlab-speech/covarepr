# Bit-exact MATLAB numerics Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make covarepr's FFT and elementary functions round exactly like MATLAB R2025b arm64, so the H1H2 and VAD parity exceptions disappear, and export `hspec2spec`/`hspec2fwcep`/`fwcep2hspec`.

**Architecture:** Vendor FFTW 3.3.8 (scalar double, ESTIMATE plans) behind `src/prim_fft.cpp`, and vendor fdlibm 5.3 behind a new `src/prim_math.h` (`cvp::cos`, ...). Both are C code compiled into the package with the no-FMA pragma header. Every swap is measured against MATLAB fixtures before and after.

**Tech Stack:** R package, C++17 + C (vendored), Rcpp/RcppArmadillo, testthat 3, MATLAB R2025b through `tools/matlab/run.sh`.

**Spec:** `docs/superpowers/specs/2026-12-30-bit-exact-matlab-numerics-design.md` (includes builder-check answers and owner decisions; read all of it).

## Global Constraints

- Target: MATLAB R2025b macOS arm64 is the reference; fixtures and wrapper goldens come from it.
- FFTW: 3.3.8 tarball sha256 `6113262f…ae303` (verified official), scalar double, `FFTW_ESTIMATE` only, built without FMA. `ifft` divides by n (not multiply by 1/n). Real input uses r2c, real symmetric inverse uses c2r.
- fdlibm: netlib 5.3, little-endian macros defined locally (`-D__LITTLE_ENDIAN=1234` equivalent in a local header), symbols prefixed `fd_`.
- No FMA: CRAN rejects `-ffp-contract=off` in Makevars; every C and C++ file includes `src/cvp_fp.h` (pragma) first.
- MATLAB is run only through `tools/matlab/run.sh "<code>" <timeout>`; direct `matlab -batch` hangs.
- CRAN tarball hard limit 5 MB (currently about 4.3 MB). Trim only fixtures of tests already skipped on CRAN. If 5 MB cannot be met, stop and return to the owner (approach C: optional exact backend).
- Release gate: wrapper default tolerance (rel 1e-10, abs 1e-12), no exceptions. Bit-exact is a stretch goal. `sum`-order work is time-boxed to one task.
- Never loosen a bound. Tighten only to a measured value with a stated margin.
- Licenses: GPL (>= 3) package; FFTW GPL-2+ and fdlibm notices go in `LICENSES.md`, `inst/COPYRIGHTS`, `Authors@R` (`cph`).
- Symbols from vendored code prefixed (`covarepr_fftw_`, `fd_`); no `abort`, `exit`, `printf`, `stdout`, `stderr` in the built objects (R CMD check).
- Tests: `Rscript -e 'devtools::test()'`; core fixtures by default, `CVP_PARITY=full` adds `tests/fixtures-local`.
- Terse commit messages, normal prose in code and docs.

## Review Focus

- Thread safety: FFTW plan creation inside OpenMP regions (`env_te`, `hspec2fwcep`, wavelet filters); results identical for 1 and N threads (Task 7).
- FFT sizes that are prime, 1, 2 or empty (MATLAB `fft` of length 0/1): no crash, same values as before (Task 7).
- Odd and even length `ifft_symmetric` (c2r drops the imaginary part of DC and Nyquist like MATLAB) (Task 7).
- A compiler or flag change that re-enables FMA: fixture bit-check must fail loudly (Task 6, 7).
- A libm call hidden behind Armadillo (`arma::cos`, `arma::abs` of complex, `arma::pow`, `arma::exp`) that the `std::` grep misses (Task 5).
- Tarball size and R CMD check notes from vendored C files (Task 8).

---

## File structure

- `tools/numerics/` (create): probe scripts and MATLAB dump scripts carried over from the spike (C probes, `fx_numerics.m`, `wrapper_cases.R`, `README.md`).
- `src/numerics/fdlibm/*.c`, `src/numerics/fdlibm/fdlibm.h`, `src/numerics/fdlibm/README`: vendored fdlibm.
- `src/numerics/fftw/**`: vendored FFTW subset; `src/numerics/fftw/config.h`; `src/numerics/fftw/PATCHES`.
- `src/prim_math.h`: `namespace cvp { double cos(double); ... }` forwarding to `fd_*`.
- `src/bind_numerics.cpp`: internal Rcpp exports `cvp_elem_raw`, `cvp_fft_raw`, `cvp_numerics_info`.
- `src/prim_fft.cpp`: FFTW backend, same public interface plus `rfft`.
- `src/Makevars`: `OBJECTS` including the C subdirectories.
- `tests/testthat/test-numerics-*.R`, `tests/fixtures/numerics/` (small, CRAN) and `tests/fixtures-local/numerics/` (large).
- `tools/reports/numerics_{before,after}.csv`.

---

### Task 1: Carry the spike into tools/numerics and generate fixtures

**Files:**
- Create: `tools/numerics/README.md`, `tools/numerics/*.c` (from the session scratchpad `fftspike/` and `elem/`), `tools/matlab/fx_numerics.m`
- Create: `tests/fixtures/numerics/` (committed, small), `tests/fixtures-local/numerics/` (large, untracked)

**Interfaces:**
- Produces fixture groups (written with `fx_save`, same layout as `levinson_frames`): `numerics_fft` (cases: real fft, complex fft, complex ifft, ifft symmetric; sizes 1,2,3,5,7,17,127,400,441,1000,1021,1024,1500,4410,20000; fields `x_re`, `x_im`, `y_re`, `y_im`), `numerics_elem` (functions `cos sin tan atan atan2 asin acos tanh exp log log10 pow hypot cabs`; 20000 random inputs each, committed subset 500), `numerics_window` (`hanning`, `hamming`, `blackman` at lengths 401, 801, 1024).

- [ ] **Step 1:** Copy the probe sources from `/private/tmp/claude-501/s/738850482226/scratchpad/{fftspike,elem}` that are still needed; write `tools/numerics/README.md` with how each probe is built and what it proved (numbers from the spec's Evidence section). If the scratchpad is gone, rebuild the probes from the spec.
- [ ] **Step 2:** Write `tools/matlab/fx_numerics.m` generating the three groups above; run `tools/matlab/run.sh fx_numerics 600`. Expected: files under `tests/fixtures/numerics` (subset, under 300 KB total) and `tests/fixtures-local/numerics` (full).
- [ ] **Step 3:** Probe the functions the spec leaves open (`asin`, `acos`, `atan2`, `sinh`, `cosh`, `expm1`, `log1p`, `cbrt`) in `fx_numerics.m`; record which are exactly fdlibm in `tools/numerics/README.md`. Only `asin` is used in `src/` today, so only it matters unless later grep finds more.
- [ ] **Step 4:** Resolve the `blackman` mismatch: compare MATLAB `blackman(801)` to `src/prim_windows.cpp`'s formula using fdlibm `cos` in the C probe; if the formula in `prim_windows.cpp` already gives zero mismatches, close the item; otherwise record the exact MATLAB expression (read `edit blackman` output via run.sh).
- [ ] **Step 5:** Commit: `git add tools/numerics tools/matlab/fx_numerics.m tests/fixtures/numerics && git commit -m "tools: carry numerics probes and MATLAB fixtures"`.

### Task 2: Baseline measurement and the wrapper cases

**Files:**
- Create: `tools/numerics/wrapper_cases.R`, `tools/reports/numerics_before.csv`

**Interfaces:**
- Produces: `Rscript tools/numerics/wrapper_cases.R <out.csv>` writing columns `case,output,max_abs_err,max_rel_err,ok_default_tol` for (i) wrapper case `a1_win_44k_16` (iaif_gci g, NAQ, QOQ, H1H2, HRF, PSP; MATLAB's own gci and polarity as inputs) using goldens in `../superassp-covarepr/tests/testthat/golden/covarep/a1_win_44k_16/`, (ii) the 36 VAD outputs from the wrapper's VAD goldens, (iii) every row of the existing core parity table (`tools/parity/report.R core`). `ok_default_tol` uses rel 1e-10, abs 1e-12.

- [ ] **Step 1:** Write `wrapper_cases.R` from the scratchpad `h1h2.R`; if a wrapper golden path is missing, fail with the path in the message.
- [ ] **Step 2:** Run on the current tree (0.2.1). Expected: H1H2 row `ok_default_tol = FALSE` (2.4e-11), 16 of 36 VAD rows FALSE. Save as `tools/reports/numerics_before.csv`.
- [ ] **Step 3:** Commit: `git commit -m "tools: numerics baseline before FFTW/fdlibm swap"`.

### Task 3: Numerics policy tests (red first)

**Files:**
- Create: `tests/testthat/test-numerics-policy.R`, `src/bind_numerics.cpp`

**Interfaces:**
- Produces (internal, `// [[Rcpp::export]]`): `cvp_numerics_info() -> Rcpp::List(fft = "fftw-3.3.8", libm = "fdlibm-5.3")`; `cvp_elem_raw(std::string fn, arma::vec x, arma::vec y) -> arma::vec` (`y` used by `pow`, `hypot`, `atan2`); `cvp_fft_raw(arma::cx_vec x, std::string kind, int n) -> arma::cx_vec` with `kind` in `"fft"`, `"rfft"`, `"ifft"`, `"ifft_sym"`.

- [ ] **Step 1:** Write tests: `test_that("numerics backend is the vendored one")` asserts `covarepr:::cvp_numerics_info()$fft == "fftw-3.3.8"` and `$libm == "fdlibm-5.3"`; `test_that("src/ has no direct libm calls for fdlibm-exact functions")` greps `src/*.cpp src/*.h` (excluding `src/numerics`) for `std::(cos|sin|tan|atan|tanh|exp|log|log10|pow|hypot)\b`, `arma::(cos|sin|exp|log|log10|pow)\b` and the unqualified C forms, and expects none; skips when the source tree is absent (installed check). Complex `std::abs`/`arma::abs` of complex is covered in Task 5's grep step instead (`abs` of reals is fine).
- [ ] **Step 2:** Add the stub `bind_numerics.cpp` returning the old values (`pocketfft`, `libm`) for info and calling libm for `cvp_elem_raw`; run `devtools::test(filter = "numerics-policy")`. Expected: FAIL on both tests.
- [ ] **Step 3:** Commit: `git commit -m "test: numerics policy (red)"`.

### Task 4: Vendor fdlibm and `prim_math.h`

**Files:**
- Create: `src/numerics/fdlibm/*.c`, `fdlibm.h`, `README` (source URL, sha256, patch list), `src/prim_math.h`, `tests/testthat/test-numerics-elem.R`
- Modify: `src/Makevars` (add the fdlibm objects to `OBJECTS`), `LICENSES.md`

**Interfaces:**
- Produces in `src/prim_math.h`: `namespace cvp { double cos(double); double sin(double); double tan(double); double atan(double); double tanh(double); double exp(double); double log(double); double log10(double); double pow(double,double); double hypot(double,double); double asin(double); inline double cabs(std::complex<double> z) { return hypot(z.real(), z.imag()); } }`, each forwarding to the prefixed `fd_` C function; plus `arma::vec`/element-wise helpers only if a call site needs them (Task 5 decides).
- Consumes: `cvp_elem_raw` from Task 3 (now calling `cvp::`).

- [ ] **Step 1:** Write `test-numerics-elem.R`: for each function in `numerics_elem`, `expect_identical(covarepr:::cvp_elem_raw(fn, x, y), expected)` using the committed subset; under `CVP_PARITY=full` also the 20000-input set. Run; expected FAIL (libm).
- [ ] **Step 2:** Download fdlibm 5.3 sources from netlib into a fresh directory, vendor the files needed by the functions above, rename symbols to `fd_*` (macro header, not edits to the algorithm), add the local endian definition, include `cvp_fp.h` first in every `.c`, strip `errno`/`stdio` paths. Record checksums and patches in `README`.
- [ ] **Step 3:** Write `prim_math.h`; point `cvp_elem_raw` and `cvp_numerics_info()$libm` at it; add the objects to `Makevars`.
- [ ] **Step 4:** Run `devtools::test(filter = "numerics-elem")`. Expected: PASS with zero mismatches. If an op differs, fix the vendoring (not the test).
- [ ] **Step 5:** Commit: `git commit -m "feat: vendor fdlibm 5.3 as cvp::cos etc."`.

### Task 5: Swap libm call sites to `cvp::`

**Files:**
- Modify: every file in `src/` the policy test flags (about 35 files; 91 `std::` sites: 29 cos, 21 sin, 20 exp, 14 log, 13 log10, 23 pow, 3 atan, 2 asin), including the 8 `arma::` elementwise sites and complex `abs`.
- Test: existing suite plus `test-numerics-policy.R`

**Interfaces:**
- Consumes: `cvp::*` from Task 4. Complex magnitudes in FFT-based code (lpc, spectra, `abs(X).^2`) use `cvp::cabs`, matching MATLAB's complex `abs` (verified via the `cabs` fixture).

- [ ] **Step 1:** List call sites: `rg 'std::(cos|sin|tan|atan|asin|tanh|exp|log|log10|pow|hypot)\b|arma::(cos|sin|exp|log|log10|pow)\b' src` and every `std::abs`/`arma::abs` applied to complex values (`rg 'abs\(' src | rg -v ' fabs'` and read the type). Write the list into the commit message body.
- [ ] **Step 2:** Replace mechanically, preserving MATLAB's evaluation order. Where an `arma::` elementwise call is used, replace with an explicit loop (or `.transform` with a `cvp::` lambda). `pow(x, 2)` stays `x*x` (MATLAB `.^2`).
- [ ] **Step 3:** Run `devtools::test(filter = "numerics-policy")` (the grep test should now pass) then the full core suite. Expected: all pass. Any parity test that fails with a better-than-bound value is fine; any worse value is a bug: bisect by file.
- [ ] **Step 4:** Run `Rscript tools/numerics/wrapper_cases.R tools/reports/numerics_after_fdlibm.csv`; compare to `numerics_before.csv`; write the three biggest changes into the commit message.
- [ ] **Step 5:** Commit: `git commit -m "feat: route libm calls through vendored fdlibm"`. Per-stage check: if the swap alone fixes nothing, still continue (FFT is the larger part).

### Task 6: Vendor FFTW 3.3.8

**Files:**
- Create: `src/numerics/fftw/**` (kernel, api, dft scalar, rdft scalar, reodft; scalar codelets only), `src/numerics/fftw/config.h`, `src/numerics/fftw/PATCHES`, `src/numerics/fftw/COPYING`
- Modify: `src/Makevars`, `.Rbuildignore` (not needed unless generator scripts live there), `LICENSES.md`, `DESCRIPTION` (`Authors@R` cph entries), `inst/COPYRIGHTS`

**Interfaces:**
- Produces: C API prefixed with `covarepr_` (via `#define FFTW_PREFIX`-style renaming header applied to every vendored `.c`), used only from `src/prim_fft.cpp`: `fftw_plan_dft_1d`, `fftw_plan_dft_r2c_1d`, `fftw_plan_dft_c2r_1d` with `FFTW_ESTIMATE | FFTW_UNALIGNED`, `fftw_execute_dft`, `fftw_execute_dft_r2c`, `fftw_execute_dft_c2r`, `fftw_destroy_plan` (new-array execute so plans are shareable).

- [ ] **Step 1:** Use the verified tarball in `/private/tmp/claude-501/s/738850482226/scratchpad/fftw-src` if present; otherwise download fftw-3.3.8 into a fresh directory and verify sha256 before use. Copy the scalar subset (about 6.5 MB raw) into `src/numerics/fftw`; drop SIMD, threads, MPI, and the `genfft` tree; write `config.h` (scalar double, no SIMD, no threads, `HAVE_*` set to match the build in `fftw-build/nofma/config.h`).
- [ ] **Step 2:** Add the prefix header and the pragma header to every vendored file; stub `abort`/`exit`/`printf`/`stderr` uses (use `R_ShowMessage`-free silent stubs; fatal planner failure returns a null plan that `prim_fft` converts into a thrown exception). Document everything in `PATCHES`.
- [ ] **Step 3:** Compile via `R CMD INSTALL .` (library or a temp lib). Expected: builds with no warnings from the vendored files on clang; then check `nm -u covarepr.so` for `abort|exit|printf|stdout|stderr` references. Expected: none.
- [ ] **Step 4:** Commit: `git commit -m "feat: vendor FFTW 3.3.8 scalar subset (not yet used)"`.

### Task 7: FFTW backend in `prim_fft`

**Files:**
- Modify: `src/prim_fft.cpp`, `src/bind_numerics.cpp`
- Delete: `src/pocketfft_hdronly.h`; remove `-DPOCKETFFT_*` from `src/Makevars`
- Test: `tests/testthat/test-numerics-fft.R`

**Interfaces:**
- Keeps: `arma::cx_vec fft(const arma::vec&, int n)`, `fft(const arma::cx_vec&, int n)`, `ifft(const arma::cx_vec&)`, `arma::vec ifft_symmetric(const arma::cx_vec&)`, `xcorr`.
- Behavior: `fft(vec)` uses r2c and fills bins n/2+1..n-1 by conjugate symmetry (as MATLAB); `fft(cx_vec)` c2c forward; `ifft` c2c backward then divides each element by n; `ifft_symmetric` conjugate-symmetrizes then c2r (real DC and Nyquist), divides by n. Plan cache keyed by (kind, n), bounded (16 entries), mutex-guarded creation; execution uses new-array calls and needs no lock. Lengths 0 return empty; length 1 returns the input.

- [ ] **Step 1:** Write `test-numerics-fft.R`: for each case in `numerics_fft`, `expect_identical` of `cvp_fft_raw` output against the MATLAB real/imag parts for kinds `fft` (real input), `fft` (complex input), `ifft`, `ifft_sym`; sizes include 1, 2 and primes 3,5,7,17,127,1021. Add `test_that("fft identical across thread counts")`: run `cvp_fft_raw` via an R-level loop with `options(covarepr.threads = 1)` and `4` on `cvp_env_te` input from the committed envelope fixture and `expect_identical`. Run; expected FAIL (pocketfft).
- [ ] **Step 2:** Implement the FFTW backend as described; update `cvp_numerics_info()$fft`.
- [ ] **Step 3:** Run `devtools::test(filter = "numerics")`; expected PASS (bit-identical). If the c2c/r2c choice for a case differs from MATLAB's, follow the spike result: real input → r2c; `ifft(x,'symmetric')` → c2r; complex ifft → c2c.
- [ ] **Step 4:** Remove `pocketfft_hdronly.h` and its Makevars defines; run the full core suite (`devtools::test()`), then `CVP_PARITY=full`.
- [ ] **Step 5:** `Rscript tools/bench.R` before/after; fail the task if any stage is more than 2x slower than the 0.2.1 number in `tools/reports/bench_stages.csv`; record the table in the commit message.
- [ ] **Step 6:** Commit: `git commit -m "feat: FFTW 3.3.8 backend for prim_fft"`.

### Task 8: Size, licences and R CMD check

**Files:**
- Modify: `LICENSES.md`, `inst/COPYRIGHTS`, `DESCRIPTION`, `.Rbuildignore`, `tools/cran_fixtures.txt` (only if needed)

- [ ] **Step 1:** `bash tools/build_cran.sh` and `ls -l cran-build/covarepr_*.tar.gz`. Expected: under 5,000,000 bytes with at least 200,000 bytes margin.
- [ ] **Step 2:** If over: trim fixtures only for tests that skip under `tests/fixtures/CRAN_SUBSET`; re-run. If still over, stop and report sizes to the owner (approach C).
- [ ] **Step 3:** `R CMD check --as-cran` on the built tarball. Expected: 0 errors, 0 warnings, same single NOTE as before; fix any note from vendored C files (flags, `nm` symbols, non-API calls).
- [ ] **Step 4:** Commit: `git commit -m "chore: licences and CRAN size check for vendored numerics"`.

### Task 9: Re-measure end to end and decide

**Files:**
- Create: `tools/reports/numerics_after.csv`, `tools/reports/numerics_after.md`

- [ ] **Step 1:** `Rscript tools/numerics/wrapper_cases.R tools/reports/numerics_after.csv`; summarize before/after per output family in `numerics_after.md` (counts of `ok_default_tol`, worst errors, number of exactly-zero rows).
- [ ] **Step 2:** Gate: every wrapper case and VAD output has `ok_default_tol = TRUE`. If yes, go to Task 11 (Task 10 optional). If not, identify the residual source for each failing output (stage-by-stage like the spike's `stage.c`); if it is `sum`/`mean`/`dot` order, do Task 10; otherwise fix the cause and re-measure.
- [ ] **Step 3:** Commit: `git commit -m "docs: numerics after-swap report"`.

### Task 10: `sum` accumulation order (time-boxed, stretch)

**Files:**
- Create: `tools/numerics/sum_order.m`, `tools/numerics/sum_order.c`; Modify: `src/prim_stats.cpp` and whichever primitives the residual list names

**Interfaces:**
- Produces: `cvp::sum(const arma::vec&)`, `cvp::dot(const arma::vec&, const arma::vec&)` replicating MATLAB's order, used by `mean`, `stddev`, `norm`, `dot` call sites.

- [ ] **Step 1:** Time box: one working session. Use MATLAB `sum` on vectors with values constructed so each addition order gives a distinct rounding (powers of two plus small tails) to read off the grouping for n = 1..256, then 1000, 4410; test blocked/SIMD patterns beyond the lanes already tried.
- [ ] **Step 2:** If an order reproduces all tested n: implement `cvp::sum`/`dot`, add `test-numerics-sum.R` with `expect_identical` against a MATLAB fixture, swap call sites, re-run Task 9's measurement. If not cracked at the time box end: write what was tried in `tools/numerics/README.md` and `QUIRKS.md`, and continue.
- [ ] **Step 3:** Commit: `git commit -m "feat: MATLAB sum order"` or `"docs: sum order not reproduced"`.

### Task 11: Tighten bounds and delete exceptions

**Files:**
- Modify: `tests/testthat/helper-bounds.R`, `helper-bounds-vad.R`, `helper-bounds-vq.R`, `helper-bounds-envelope.R`, `helper-bounds-features.R`, other `helper-bounds-*.R` that carry FFT/libm-caused bounds; `QUIRKS.md`

- [ ] **Step 1:** For each bound in `parity_bounds*` and each entry in `parity_exceptions*`: run `Rscript tools/parity/report.R full tools/reports/parity_after.csv`, read the new worst error; set the bound to the new worst times 2 (or `0` / identical when the measured error is exactly 0). Remove an exception when the default now passes. Edit the comments with the new measurements.
- [ ] **Step 2:** Remove `vad_post_bounds` looseness (`Sadjadi`, `New`, `Final` 5e-7) and the lperr/srh 5e-8 bounds to the measured values; remove the wrapper-facing note about the 3e-9 ceiling.
- [ ] **Step 3:** Run `CVP_PARITY=full devtools::test()`. Expected: all pass. Anything that fails after tightening was measured wrongly: re-measure, never loosen.
- [ ] **Step 4:** Rewrite the QUIRKS.md LPC/FFT passage: replace "bit-exact FFTW matching is not attempted" with the policy, evidence and the list of what is still not bit-exact (`sum` order if unresolved; other MATLAB platforms).
- [ ] **Step 5:** Commit: `git commit -m "test: tighten parity bounds after exact FFT and libm"`.

### Task 12: Export the HMPD spectral helpers

**Files:**
- Create: `R/hspec.R`, `tests/testthat/test-contract-hspec.R`, `tools/matlab/fx_hspec.m`, fixtures `tests/fixtures/hspec/`
- Modify: `NAMESPACE` via roxygen, `_pkgdown.yml`, `man/` generated

**Interfaces:**
- Produces (exported): `cvp_hspec2spec(hS, has_nyquist = TRUE)` (complex matrix, one spectrum per row, returns full-spectrum complex matrix, wraps `cvp_hspec2spec_raw`); `cvp_hspec2fwcep(C, fs, order)` (complex matrix, one spectrum per column; returns real matrix, columns are cepstra; wraps `cvp_hspec2fwcep_raw`, `threads` from `.threads()`); `cvp_fwcep2hspec(fwcep, fs, dftlen)` (numeric vector; returns numeric vector; wraps `cvp_fwcep2hspec_raw`). Argument validation through the existing `.rate`/`.whole`/`.fail` helpers, error messages naming the function like `cvp_mcep_te` does.

- [ ] **Step 1:** Write `fx_hspec.m` running COVAREP's `hspec2spec`, `hspec2fwcep`, `fwcep2hspec` on 3 cases each (one from the existing `chain`/`env_te` fixtures); run through `run.sh`.
- [ ] **Step 2:** Write `test-contract-hspec.R`: parity against the fixtures with `expect_bound` (new bounds named `hspec2spec`, `hspec2fwcep`, `fwcep2hspec` in a new `helper-bounds-hspec.R`, set to the measured worst times 2 or identical), argument errors (non-complex `hS`, `fs <= 0`, `order` non-whole), and `cvp_mcep_te` regression (outputs unchanged). Run; expected FAIL (functions missing).
- [ ] **Step 3:** Implement `R/hspec.R` with roxygen (`@export`, `@family`, MATLAB name, references via Rdpack like neighbours); `roxygen2::roxygenise()`; add the three functions to `_pkgdown.yml` and `tools/inventory.csv` (status exported).
- [ ] **Step 4:** Run `devtools::test(filter = "hspec|inventory|api")`. Expected: PASS.
- [ ] **Step 5:** Commit: `git commit -m "feat: export cvp_hspec2spec, cvp_hspec2fwcep, cvp_fwcep2hspec"`.

### Task 13: Release 0.3.0

**Files:**
- Modify: `DESCRIPTION` (Version 0.3.0), `NEWS.md`, `cran-comments.md`, `README.md` if it states numerics, `tools/reports/bench_stages.csv`
- Create: `docs/wrapper-reply-2026-12-30.md`

- [ ] **Step 1:** NEWS entry for 0.3.0: vendored FFTW 3.3.8 and fdlibm 5.3 (bit-parity with MATLAB R2025b arm64), tightened bounds, three new exports, platform note.
- [ ] **Step 2:** Write the reply for the wrapper maintainers: (a) and (b) withdrawn with the measured before/after numbers from `numerics_after.md`; (c) exports and the `cvp_mcep_te` pointer; which wrapper exceptions to delete (`helper-covarepr-vq.R` known miss, `test-vad-drugman.R` ceiling and skip).
- [ ] **Step 3:** Cross-platform CI: push a branch and run `.github/workflows/r.yml` on macOS arm64, Linux, Windows; the `test-numerics-*` tests must pass on all three with `expect_identical`. If x86_64 differs, investigate (FMA, compiler) before release. (Pushing is outward-facing: ask the owner first.)
- [ ] **Step 4:** `bash tools/build_cran.sh`, `R CMD check --as-cran`; confirm size under 5 MB.
- [ ] **Step 5:** Commit: `git commit -m "release: covarepr 0.3.0"`. Do not tag, push or submit without the owner's say.
