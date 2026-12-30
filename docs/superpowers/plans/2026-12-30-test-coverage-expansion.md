# Test coverage expansion plan

Date: 2026-12-30. Companion to the bit-exact MATLAB numerics spec
(`../specs/2026-12-30-bit-exact-matlab-numerics-design.md`) and its implementation plan
(`2026-12-30-bit-exact-matlab-numerics.md`). This plan closes the verification gaps the port
still has; it does not repeat Tasks 7-13 of the numerics plan, it adds what those tasks leave
unchecked and fixes two concrete holes found while auditing the test suite.

## 1. State of the package (measured 2026-12-30)

- Port complete: `tools/inventory.csv` has 436 rows, 140 done, 296 out, no public `todo`.
  106 exports; every export is named in at least one test; `test-api.R` pins the export set.
- Tests: 71 test files, 263 `test_that` blocks, 288 `expect_error` calls, 24 skips. Committed
  fixtures: 124 groups, 2,390 case manifests (all MATLAB 25.2.0.2998904 / R2025b), 94 MATLAB
  error fixtures in 24 groups. Committed fixture size is 47.39 MB against the 50 MB budget
  (`test-fixture-budget.R`); local fixtures are 181 MB and git-ignored.
- Numerics plan: Tasks 1-5 committed (fdlibm 5.3 swapped in, numerics fixtures committed,
  1.2 MB). Task 6 is in progress: FFTW 3.3.8 is vendored and all 409 FFTW objects compile, but
  `src/prim_fft.cpp` still calls pocketfft. Current known failures: `test-numerics-policy.R`
  `info$fft` expects `fftw-3.3.8` and gets `pocketfft`; three `test-alg-glottal.R` tests are
  deferred to Task 7. Tasks 7-13 remain.
- Coverage is deep in the ordinary parity layer: for_cases/fx_load/expect_parity tests cover
  all 106 exports, contract/property/invariant files cover shapes, errors and analytic
  invariants, and fixture groups are checked to be named by a test.

Targeted expansion is needed in the following areas, in priority order.

### 1.1 CRAN fixture subset is broken by the numerics fixtures

`tools/cran_fixtures.txt` has no entries under `numerics`, and `tools/build_cran.sh:9` prunes
every depth-2 directory under `tests/fixtures` that is not listed. The four directories
`tests/fixtures/numerics/{numerics_elem,numerics_complex,numerics_fft,numerics_window}` are at
depth 2, so the CRAN build deletes all of them. `test-numerics-elem.R`, `test-numerics-complex.R`
and `test-numerics-window.R` do not call `skip_if_cran_subset()`, so they fail with "no fixture
case" on the pruned package. `tools/select_cran_fixtures.R` also assumes `group/case` is depth 2
(`list.files(file.path(root, group))` with a manifest in each child) and misses the nested
`numerics/numerics_elem/<fn>` layout. This is a release blocker unless fixed.

### 1.2 `cvp_hann` is not bit-exact, and no fixture checks it

`fx_numerics.m:51` writes `hanning`, `hamming` and `blackman`, not `hann`. `test-prim-windows.R`
checks `cvp_hann` only with `expect_parity` (1e-10 / 1e-12). Probed against MATLAB R2025b
`hann(401)`: 94 of 401 samples differ by 1 ulp (max 2.220446e-16). MATLAB's
`signal.internal.spectralwindows.gencoswin` computes `twoPiX = 2*pi*(0:half-1)/(L-1)` (multiply
before divide); `src/prim_windows.cpp:33` computes `twopi * (k / (n - 1))` (divide before
multiply). With `twopi * k / (n - 1)` and fdlibm `cos`, all 401 values are bit-identical.

### 1.3 The wrapper release gate is a manual script, not a test

The motivating cases for the numerics plan, `a1_win_44k_16` H1H2 and the nine VAD goldens, are
only exercised by `tools/numerics/wrapper_cases.R`, which requires the external
`../superassp-covarepr` checkout and writes a CSV. No test in `tests/testthat` invokes it.
Current report (`tools/reports/numerics_after_fdlibm.csv`): 28 of 178 rows fail the wrapper
default tolerance (rel 1e-10, abs 1e-12), including `a1_win_44k_16` H1H2 (abs 2.78e-11, element
rel 6.74e-10), 16 VAD posterior rows and 11 core rate rows. Task 9/Task 11 of the numerics plan
will re-measure, but nothing in the test suite will fail if the numbers regress again.

### 1.4 FFT/cache/thread verification is only specified in prose

`tests/testthat/test-numerics-fft.R` does not exist yet (Task 7). There is no test of:
- `prim_fft`'s plan cache (16-entry bound, eviction, reuse) or concurrent plan creation for
  different uncached sizes under OpenMP (FFTW planning is not thread-safe);
- thread invariance for `cvp_mdq`, `cvp_mcep_te` / `cvp_hspec2fwcep`, or full
  `cvp_covarep_feature_extraction` (only `env_te`, `peakslope` and `daless` have thread tests);
- `.threads()` option validation (0, negative, NA, non-integer, non-numeric are untested);
- a source-level guard that every C/C++ translation unit reaches `cvp_fp.h` before any
  arithmetic (an FMA slip is only caught if a fixture runs on that compiler).

### 1.5 Error guards are not systematically tested

100 of 124 fixture groups have no error fixture, 24 of 106 exports have no direct
`expect_error`/`expect_warning` mention (some of those are covered by `for_cases` error fixtures,
some are not). Concrete untested guards found:
- `cvp_lpcresidual`: `src/alg_lpcresidual.cpp:14` throws for `L < 1`, `shift < 1` (`shift = 0`
  is never invoked) and `order` out of range; `cvp_maxlpresidual` (`src/alg_maxlpresidual.cpp:18`)
  throws for `fs <= 0`, `order < 2`, `order > L + 3`. Neither group has an error fixture or an R
  error test; `test-alg-lpcresidual.R` and `test-alg-maxlpresidual.R` only run the parity loop.
- `.number()` accepts `NA`, `NaN`, `Inf` and values that `std::lround` receives in C++ (undefined
  for non-finite values); non-finite parameter paths are largely untested.
- Exports with untested argument/guard paths include `cvp_delay2spec`,
  `cvp_spec_derivative`, `cvp_hmpd_phase_smooth`, `cvp_hmpd_phase_deviation`,
  `cvp_hspec2minphasehspec`, `cvp_hspec2minphaseloghspec`, `cvp_wrappednormpdf`,
  `cvp_wrappednormcdf`, `cvp_wrappednormrnd`, `cvp_ampos`, `cvp_detectmult`, `cvp_oq_egg_sig`,
  `cvp_interp1_extrapbounds`, and the `cvp_drugmanunwrapping` wrapper (the raw function has an
  error fixture).
- Several QUIRKS.md promises (empty `lpcresidual`/`maxlpresidual` returns 0, `mdq` single GCI,
  `cpp` scalar high-pass, `gci_sedreams` trailing `-1/fs`, `mvf` error mapping) are not each
  asserted by a test.

### 1.6 Branch/option parity is thin for a few groups

- `cvp_mcep_te` has only an order/permutation test (`test-mcep-te.R`); its MCEP columns are
  checked through the `COVAREP_feature_extraction` fixture, but `E`, `te_order` and multiple
  order groups have no direct MATLAB parity fixture.
- The private EGG helpers `cvp_cro`, `cvp_ampos`, `cvp_detectmult`, `cvp_simp` are covered only
  indirectly through the `peakdet` fixture plus contract/property tests; direct fixtures for
  `resampC > 1`, empty rims, method 0..4 and multiple-closing paths are absent.
- `cvp_hmpd_options()` defaults are only checked structurally (`is.list`, a few names/orders);
  the MATLAB `hmpd_options.m` values are not pinned.
- `env_dap` `minbw` is intentionally untestable against MATLAB (`fx_env_dap.m` notes COVAREP
  needs the missing `leja`); the synthetic property test is all there is. This should stay
  documented as a known fixture gap rather than silently counted as parity.
- Groups with 1-2 committed cases (`circmap`, `bandwidth2rootradius`, `Rd2tetpta`,
  `COVAREP_formant_extraction`, `decom_sig`, `oq_egg_sig`, `PicDetect`, `NombredePics`,
  `hmpd_phase_decompress`, `hmpd_phase_pdd_correction`, `replacezeros`, `rim`, `smoo`,
  `spec2hspec`, `wrappednormestim`, `wrappednormrnd`, `levinson_frames`) have at most one option
  variant each; audit each for untested branches before adding fixtures.

### 1.7 High-rate parity is local-only and untested in CI

`tests/fixtures-local/parity` holds 9 procedures x 12 cases (speech/vowel x 16, 22.05, 32, 44.1,
48, 96 kHz), included only with `CVP_PARITY=all`; committed rate cases cover only 8 and 11.025
kHz (36 cases). After FFTW replaces pocketfft these high-rate cases may become exact or near
exact. They are not run in CI (`fixtures-local` is git-ignored) and `CVP_PARITY=all` is currently
expected to fail. Either promote a compact high-rate subset after measurement or document the
local-only procedure explicitly and test that missing local cells are reported, not silently
skipped.

### 1.8 CI does not run the reference platform or the CRAN subset

`.github/workflows/r.yml` runs Ubuntu (devel/release/oldrel-1) and Windows, but the macOS arm64
job is commented out (`macos-latest`, line 22), which is the reference platform for all MATLAB
fixtures and bit-exactness claims. CI runs `R CMD check` on the unpruned source tarball, not on
the CRAN-pruned subset; `tools/` is `.Rbuildignore`d, so the fixture/matrix structural tests skip
there. Cross-platform bit-exact tests are only meaningful if the job matrix covers the target
platforms and the subset used for CRAN.

### 1.9 Fixture provenance and measurement tooling

- No test verifies that every committed group has a generator in `tools/matlab/` (literal
  `fx_save('group'` misses 26 groups generated dynamically by `fx_rate.m`), that manifests and
  binary files agree, or that `tools/cran_fixtures.txt` stays in sync with the fixture tree.
- `tools/parity/report.R` only handles `rate_` cases of the 9 rate-matrix procedures.
  `tools/parity/summary.R` globs only `test-(alg|prim)-*.R`, so the new `test-contract-hspec.R`
  and numerics tests will not be measured by it when Tasks 11/12 derive bounds. It also does not
  detect bound names that no test uses.
- There is no stored C++ coverage baseline (`tools/coverage.sh` exists; caveat: it ignores
  pocketfft only, so FFTW files will flood the report unless filtered) and no R coverage baseline
  (`covr` 3.6.5 is installed, but its macOS gcov behaviour is untested).
- Benchmarks cover 13 pipeline stages but not FFT itself: no microbenchmark of FFTW r2c/c2c
  sizes, plan-cache hit vs new size, or 1/2/4-thread scaling. There is no comparator script
  enforcing the plan's "no stage more than 2x slower than 0.2.1" gate; `tools/bench.R` is the
  older phase-2 script and writes `tools/matlab/reports/phase2.csv`.

## 2. Principles

- No bound is loosened. Tighten only to measured worst errors with a stated margin; remove an
  exception only when the default tolerance passes.
- New MATLAB fixtures are generated only through `tools/matlab/run.sh` and a script in
  `tools/matlab/`; add the generator call, manifest metadata and test together. Fixed seeds or
  recorded MATLAB random draws (as for `wrappednormrnd`, `replacezeros`, `philin2philog`).
- Committed fixture budget: 50 MB total, 2 MB per non-legacy group. Current total is 47.39 MB,
  so prefer the smallest cases that exercise the branch, move large cases to `fixtures-local`,
  and do not remove fixtures without owner approval.
- CRAN tarball hard limit: 5 MB (the numerics plan's fallback decision applies if trimming
  cannot get there).
- Core (`devtools::test()`) stays under 5 minutes and needs no MATLAB; full/diagnostic tiers are
  local-only and documented.
- Do not duplicate numerics plan Tasks 7-13; where a task extends one, name it (e.g. "extends
  T7").
- Tests assert behavior, not wiring: no tests that only grep source text except the existing
  numerics policy/hygiene guards, which must remain failures for real violations.

## 3. Tasks

### Task 1: Make the CRAN subset carry and test the numerics fixtures (before T8/T13)

**Files:** `tools/select_cran_fixtures.R`, `tools/cran_fixtures.txt`, `tools/build_cran.sh`,
`tests/testthat/helper-fixtures.R`, `tools/test_cran_subset.sh` (new), `.github/workflows/r.yml`
(or local command documented in `tools/README.md`).

- [ ] Fix `select_cran_fixtures.R` to support nested fixture groups: iterate real case
      directories (`manifest.json` at any depth under a group), compute size recursively, and
      include every case a non-skipped test requires. Re-run and commit the regenerated
      `tools/cran_fixtures.txt`.
- [ ] Pin the committed numerics subset explicitly: all 20 `numerics_elem` functions (500
      inputs each), all 36 `numerics_fft` cases (four kinds x sizes 1,2,3,5,7,17,127,400,441),
      `numerics_complex`, and the three `numerics_window/401` cases. If the 5 MB tarball limit
      cannot hold them, reduce `nsub` in `fx_numerics.m` (documented) rather than deleting a
      kind.
- [ ] Fix `build_cran.sh` pruning to preserve nested kept paths (or prune explicitly by
      keep-list) and assert that no kept directory is deleted.
- [ ] Add `tools/test_cran_subset.sh`: copy tracked files to a temp tree, apply the same
      pruning as `build_cran.sh`, run the test suite (`Rscript -e 'testthat::test_local()'` or
      `R CMD check --no-manual` on the pruned tarball), and fail on any test failure. Add it as a
      CI step (Task 10).
- [ ] Audit new and existing tests for missing `skip_if_cran_subset()` where they rely on the
      full corpus; the numerics bit-exact tests must NOT skip on the subset.
- [ ] Add a harness test that every fixture path required by non-skipped tests exists in the
      CRAN keep list (or run `test_cran_subset.sh` in CI and keep a lightweight structural check).

**Acceptance:** the pruned CRAN subset builds and all tests pass with bit-exact numerics; the
tarball contains all pinned numerics cases; `R CMD check --as-cran` remains error/warning-free.

### Task 2: Complete bit-exact FFT, cache and concurrency tests (extends T7)

**Files:** `tests/testthat/test-numerics-fft.R` (new), `tests/testthat/test-prim-fft.R`,
`tests/testthat/test-numerics-policy.R`, `src/bind_numerics.cpp` / `src/prim_fft.cpp` (only if
a read-only cache diagnostic is needed).

- [ ] Bit-exact fixture test: for every case in `numerics_fft` (committed 36; full tier
      1000,1021,1024,1500,4410,20000), `expect_identical` of real and imaginary parts for
      `rfft`, `cfft`, `cifft`, `ifftsym`; include lengths 0, 1, 2, primes and odd/even lengths.
- [ ] Contract edges: empty input, length 1, length 2, zero signal, `ifft_symmetric` with
      non-zero imaginary DC/Nyquist (MATLAB drops them), negative `n` error.
- [ ] Plan-cache test: assert the cache is bounded (16 entries), reuses plans, and evicts in a
      deterministic way. If no visible accessor exists, add a read-only diagnostic binding
      (not exported) returning cache size/hits for tests.
- [ ] Concurrent-plan stress test: create uncached plans for several distinct sizes inside
      OpenMP work (e.g. `cvp_env_te` / `cvp_hspec2fwcep` with `options(covarepr.threads = 4)`
      over a set of frame counts), repeat in a fresh process, and assert results are
      `expect_identical` to the 1-thread run and no crash/plan failure occurs.
- [ ] Thread invariance for `fft`/`ifft` at 1 vs 4 threads on envelope fixture input.
- [ ] Policy: remove the `pocketfft_hdronly.h` exemption, assert the header is gone and
      `cvp_numerics_info()` reports `fftw-3.3.8`/`fdlibm-5.3`; add a test that every
      `.c`/`.cpp` file in `src/` reaches `cvp_fp.h` before arithmetic; add the vendored-symbol /
      `abort|exit|printf|stdout|stderr` check (skip when `nm` is unavailable) or a source-level
      equivalent.
- [ ] Update `test-prim-fft.R` fixture comparisons to `expect_identical` once Task 7 lands
      (tighten only from measured values; see Task 8 and numerics T11).

**Acceptance:** tests fail against pocketfft and pass against FFTW; an FMA-enabled build
changes at least one bit and fails; 1 vs N threads and concurrent uncached sizes produce
identical output; policy grep has no pocketfft exception.

### Task 3: Add `hann` to the bit-exact window fixtures and audit the other windows

**Files:** `src/prim_windows.cpp:33`, `tools/matlab/fx_numerics.m`,
`tests/fixtures/numerics/numerics_window/hann_401` (+ local 801/1024),
`tests/testthat/test-numerics-window.R`, `tests/testthat/test-prim-windows.R`.

- [ ] Fix `hann` to `twopi * k / (n - 1)` (same multiply-before-divide order as MATLAB's
      `gencoswin`); verify `hann(401)`, `hann(801)`, `hann(1024)` are bit-identical with
      fdlibm `cos` (probe: 401/401 after the fix).
- [ ] Extend `fx_numerics.m` to save `hann` alongside `hanning`/`hamming`/`blackman` for
      401/801/1024; regenerate the committed 401 subset and local full set.
- [ ] Change `test-numerics-window.R` to cover all four windows and both odd/even lengths;
      make the window branches of `test-prim-windows.R` `expect_identical` (other window
      kinds stay bounded until probed).
- [ ] Probe `dct`, `idct`, `enframe`, `buffer_delay` against MATLAB on the existing `windows`
      fixture cases: add a small bit-exact fixture group only where fdlibm/FFTW makes them
      exact; otherwise record the measured error in a bound comment and QUIRKS.
- [ ] Add window edge tests: n = 0, 1, 2, negative (error), verifying MATLAB-compatible
      shapes/values (blackman endpoints zero, hann endpoints zero).

**Acceptance:** all four window functions are bit-identical to MATLAB at all committed/local
lengths; no window test relies solely on the default tolerance; QUIRKS/docs state the result.

### Task 4: Turn the wrapper release gate into a test

**Files:** `tests/testthat/test-wrapper-parity.R` (new), `tests/fixtures/wrapper/` or
`tests/fixtures-local/wrapper/` (new), `tools/numerics/wrapper_cases.R`,
`tools/reports/numerics_after.md` (final numbers).

- [ ] Extract compact wrapper goldens from `superassp-covarepr/tests/testthat/golden/covarep/`:
      the `a1_win_44k_16` input (or its reference to an audio fixture), `polarity`, `gci`,
      `iaif_gci_g`, the five VQ columns; the nine VAD cases' `Outs_Final`, `Outs_MFCC`,
      `Outs_Sadjadi`, `Outs_New`. Store as fixture case directories with a manifest and
      generator/derivation note; keep large data in `fixtures-local` if over the core budget.
- [ ] Write a test that reproduces the wrapper calls (`cvp_iaif_gci`, `cvp_get_vq_params`,
      `cvp_vad_drugman`) and asserts the wrapper default tolerance per element:
      `|a - e| <= 1e-10*|e| + 1e-12`, so the current 28 failures fail the test and the post-T7
      run passes with zero failures. Keep the test in the normal core suite if the fixtures fit
      (H1H2 + one VAD case) and the rest in `fixtures-local`.
- [ ] Keep `tools/numerics/wrapper_cases.R` as the report generator; add a check for the
      `system2` status and avoid hardcoded counts where possible.
- [ ] Add `tools/reports/numerics_after.md` with the before/after numbers for (a)/(b) and link
      it from the plan completion and release note.

**Acceptance:** a regression in H1H2 or any VAD posterior fails `devtools::test()` without
needing the external wrapper checkout; report still runs manually when the checkout exists;
after T9/T11 the gate is 0 failures.

### Task 5: Systematic error, guard and QUIRKS coverage

**Files:** `tests/testthat/test-error-paths.R`, `tests/testthat/test-api.R`, new
`tests/testthat/test-edge-inputs.R` (or additions to family contract files), `tools/audit_guards.R`
(new helper, not shipped).

- [ ] Add `tools/audit_guards.R`/a one-off audit script that lists every export's validation
      calls (`.signal`, `.rate`, `.number`, `.whole`, `.flag`, `.sins`, `.cplx_vec`) and every
      `throw std::invalid_argument` in `src/`. Use the list to ensure each guard has a test or
      is documented as unreachable from R.
- [ ] Add direct tests for currently untested guards:
      - `cvp_lpcresidual(x, L, shift, order)`: `L < 1`, `shift = 0`, `shift < 0`, `order < 0`,
        `order > L + 1`, non-finite values; non-integer rounding behavior; empty input returns
        `0` (QUIRKS); tiny input.
      - `cvp_maxlpresidual(s, fs, order)`: `fs <= 0`, `order < 2`, `order > L + 3`,
        non-finite; empty input returns `0`; `maxlpresidual` shift is 10 ms (QUIRKS).
      - `cvp_iaif` (`fs <= 200`, negative `p_vt`/`p_gl`), `cvp_iaif_gci` (empty/hostile GCIs),
        `cvp_iaif_ola` (`winLen`/`winShift` bounds), `cvp_pitch_srh` (`f0min`/`f0max`),
        `cvp_gci_sedreams` (no voiced frames), `cvp_mdq` (single GCI, NA), `cvp_get_vq_params`
        (non-finite GCI), `cvp_se_vq`, `cvp_cpp` (`normOpt`, low fs), `cvp_resample`.
      - Exports with no invalid-input test: `cvp_delay2spec`, `cvp_spec_derivative`,
        `cvp_hmpd_phase_smooth`, `cvp_hmpd_phase_deviation`, `cvp_hspec2minphasehspec`,
        `cvp_hspec2minphaseloghspec`, `cvp_wrappednormpdf`, `cvp_wrappednormcdf`,
        `cvp_wrappednormrnd`, `cvp_ampos`, `cvp_detectmult`, `cvp_oq_egg_sig`,
        `cvp_interp1_extrapbounds`, `cvp_drugmanunwrapping`; test every `.signal`/`.rate`/
        `.number`/`.whole`/`.flag` path and the documented MATLAB error/data behavior.
      - Non-finite parameters (`NA`/`NaN`/`Inf`) for all numeric arguments of the core
        procedures: assert a clear error or a documented NaN result, never a hang or crash.
- [ ] Add tests for every QUIRKS.md claim that can be asserted directly: empty residual
      returns 0; `mdq` single-GCI error; `cpp` scalar high-pass; trailing `-1/fs` in
      `gci_sedreams`; `maximum_voiced_frequency` error mapping for f0 < 11 Hz and no harmonic
      below fs/2; `env_te` odd `dftlen` modes; `interp1_extrapbounds` all-NaN; `polystab2`;
      `wrappednorm` `bad_s` semantics; `sin_analysis` RCN and phase bounds; `hmpd`
      `amp_enc_method`/`pdd_log` error cases. Mark intentionally untestable items
      (`env_dap` `minbw` needing COVAREP's missing `leja`) in QUIRKS with the analytic
      property test named.
- [ ] Review the 94 committed error fixtures: record the MATLAB `message`/failing stage and
      assert the specific R precondition (or a narrow message pattern) rather than only the
      group prefix, so an error raised by a preparing stage cannot satisfy another stage's
      test. Add `stage`/`error_id` metadata to new error fixtures where the group has multiple
      possible failure points.
- [ ] Add a source-level structural test that every `throw std::invalid_argument` in a
      binding/algorithm with a user-reachable path has a matching test label? If that is too
      brittle, require the audit report to show zero untested guards at completion.

**Acceptance:** every guard in the audit has a test (or a written reason it is unreachable);
no exported function with arguments lacks a malformed-input test; NaN/Inf inputs to core
procedures terminate with an error or documented value; QUIRKS claims are each covered by a test
or explicitly marked as MATLAB-only/untestable.

### Task 6: Add missing branch/option parity fixtures

**Files:** `tools/matlab/fx_*.m` (new cases), small fixtures under `tests/fixtures` or local,
new tests.

- [ ] `cvp_mcep_te`: add a MATLAB fixture generated by chaining COVAREP's `hspec2spec`,
      `env_te` (for each order group), `hspec2fwcep` on 2-3 frames/order groups; test
      `E`, `te_order` and `mcep` with `expect_parity` (or `expect_bound` if needed); keep the
      order test.
- [ ] EGG private helpers: add direct fixtures in `fx_egg_peakdet.m` (private `.m` files are
      already copied) for `CRO`, `AMPOS` (including `resampC > 1`, empty rims), `detectmult`
      (multiple close peaks) and `simp` methods 0..4; test each export directly. Keep the
      existing chain `peakdet` coverage.
- [ ] `cvp_hmpd_options`: pin the default list against MATLAB `hmpd_options.m` (small scalar
      fixture or explicit expected values) and test overriding nested `sin`/keys; keep
      `test-contract-hmpd.R` structural checks.
- [ ] `env_dap` `minbw`: record in QUIRKS that MATLAB cannot run it (missing `leja`) and that the
      analytic test covers the port path; do not claim fixture parity.
- [ ] `cvp_drugmanunwrapping`: add a recorded-draw fixture for the exported wrapper (same
      pattern as `wrappednormrnd`/`replacezeros`), or document why the wrapper can only be
      tested via the raw function; test `Nfft` correction and non-convergence warning.
- [ ] Audit the 1-2-case groups listed in 1.6 for real branches/options; add a variant only
      where one exists (e.g. `wrappednormpdf`/`cdf` `s`/`N`/narrow cases, `spec2hspec` odd/even
      errors, `hmpd_phase_decompress` PD options, `decom_sig`/`oq_egg_sig` f0 variants,
      `replacezeros` zero/nonzero inputs). Do not add redundant cases that only duplicate
      existing coverage.
- [ ] `hspec` exports Task 12: ensure `test-contract-hspec.R` covers exported wrappers (not
      only raw functions), matrix/vector orientation, `has_nyquist`, default `order`, threads,
      argument errors and `cvp_mcep_te` regression; add any missing fixture/matrix cases.
- [ ] Any new fixture: add generator call + manifest meta, run `CVP_PARITY=full`, update
      budget check and CRAN list (Task 1); stay within 50 MB total / 2 MB group.

**Acceptance:** every branch/option named above has a MATLAB comparison or an explicit
untestable note; new fixtures are reproducible and within budget; tests fail if the option is
broken.

### Task 7: Thread invariance for every OpenMP entry point

**Files:** new `tests/testthat/test-threads.R` (or extend family tests), `R/check.R`
validation test.

- [ ] Add a helper that runs a call with `options(covarepr.threads = 1/2/4)` and restores
      options with `on.exit`, asserting `expect_identical` for:
      `cvp_env_te`, `cvp_mcep_te` (multiple order groups), `cvp_hspec2fwcep` via `mcep_te`,
      `cvp_mdq`, `cvp_peakslope`, `cvp_do_daless_decomp_raw` (already partly), the HMPD
      feature compression path, and `cvp_covarep_feature_extraction` with recorded draws.
- [ ] Test `.threads()` invalid values: 0, negative, NA, non-integer, non-numeric, length > 1;
      test that the default (2) equals 1-thread output.
- [ ] Keep the tests fast: small synthetic or fixture inputs (e.g. 8-12 frames), no large
      high-rate signals.

**Acceptance:** every R entry point that calls `.threads()` has an invariance test; invalid
`covarepr.threads` values fail with the documented message; tests are deterministic.

### Task 8: Re-measure and expand the high-rate/diagnostic tier after FFTW

**Files:** `tools/parity/report.R`, `tools/parity/summary.R`, `tests/testthat/test-parity-coverage.R`,
`tools/reports/parity_*.csv`, `QUIRKS.md`.

- [ ] After Task 7/Task 11 of the numerics plan, run `CVP_PARITY=all` and
      `Rscript tools/parity/report.R full tools/reports/parity_after.csv`; classify every
      remaining high-rate failure (port bug, sum order, MATLAB ill-conditioning).
- [ ] Decide (owner) whether to promote a compact high-rate committed subset (e.g. one 0.1 s
      case per procedure at 16/48/96 kHz) within the fixture budget, or keep the diagnostic
      tier local-only. If promoted, generate via MATLAB, add bounds from measured errors, test
      in core; if not, make `CVP_PARITY=all` the documented pre-release run and add a test that
      missing local cells are reported as skips, not silently ignored.
- [ ] Extend `tools/parity/summary.R` to include `test-contract-*.R` and other parity tests
      (at least `test-contract-hspec.R`, numerics where relevant) and verify it records all
      `expect_parity` calls; add a check that every bound name in `helper-bounds*.R` is used by
      at least one test and every output in `parity` expectations has a bound/default.
- [ ] Re-run Task 11 of the numerics plan using the extended summary; delete `parity_exceptions`
      entries and bounds that exact FFT/libm no longer need (with measured evidence); update
      comments with new worst errors.

**Acceptance:** `CVP_PARITY=core/full/all` results are classified and recorded; no dead or
unmeasured bounds; the pre-release command is documented; high-rate decision is recorded.

### Task 9: Fixture provenance and manifest integrity tests

**Files:** new `tests/testthat/test-fixture-integrity.R`; `tools/matlab/fx_save.m`/README if
metadata is extended; `tools/cran_fixtures.txt` sync check.

- [ ] Validate every committed fixture case: valid JSON manifest, MATLAB version is R2025b
      (allow documented future versions only via an explicit list), every declared field has
      the expected binary file(s), size matches manifest dimensions (column-major elements),
      no orphan `.bin`/`.bin.gz` files, gzip readable; `fn` and `meta` fields have expected
      types; input/audio references exist.
- [ ] Provenance: map each committed group to a generator in `tools/matlab/` (including groups
      generated dynamically by `fx_rate.m`; maintain an explicit allowlist if needed). Skip
      when `tools/` or `tools/matlab` is absent (CRAN check), as existing structural tests do.
- [ ] Assert `tools/cran_fixtures.txt` is sorted, every entry exists, and every non-skipped
      test's fixture requirement is present; assert the CRAN subset size is within the
      tarball budget expectations.
- [ ] Optionally extend `fx_meta.m`/`fx_save.m` to record the generator script name and RNG
      seed in new manifests; do not require regenerating old fixtures for this.

**Acceptance:** deliberately corrupting a manifest, removing a binary, or dropping a CRAN
entry fails a test with a specific message; test runs quickly (no full-data reads beyond
manifests and sizes/headers).

### Task 10: CI matrix, macOS arm64 and CRAN-subset jobs

**Files:** `.github/workflows/r.yml`, `tools/README.md`, maybe `tools/test_cran_subset.sh`.

- [ ] Re-enable macOS arm64 (`macos-latest`) in the matrix or add a scheduled/release-triggered
      job if queue capacity is a problem; record the CI run that proves bit-exact numerics on
      macOS arm64 (the reference platform), Linux x86_64 and Windows.
- [ ] Add a CI job that runs `tools/test_cran_subset.sh` (pruned tree + tests) and a CRAN
      tarball size check (`bash tools/build_cran.sh` + `du`/5 MB assertion).
- [ ] Ensure `R CMD check --as-cran` still passes and bit-exact tests run wherever fixtures
      are shipped; keep `CVP_PARITY=core` as the check default.
- [ ] Document the local full/diagnostic commands (`CVP_PARITY=full`, `=all`, wrapper report)
      in `tools/README.md`.

**Acceptance:** CI covers macOS arm64 (or an explicit documented substitute), Linux and
Windows; the CRAN-subset job is green; a CI log records bit-identical numerics on all
platforms; tarball size is checked.

### Task 11: Coverage baseline (C++ and R)

**Files:** `tools/coverage.sh`, new `tools/reports/coverage_cpp.txt` / `coverage_r.txt`
(untracked or documented), `tools/README.md`.

- [ ] Run `tools/coverage.sh` after numerics T7; exclude vendored FFTW/fdlibm from the
      target report (or report them separately; they are validated by bit-exact fixtures) and
      record the C++ per-file table. Fix any gap in non-vendored code that a task above does
      not already cover.
- [ ] Try `covr::package_coverage` for R (`type = "tests"`/`"all"`); if macOS gcov support
      makes it unusable, document the limitation and use a per-file R wrapper/contract audit
      instead. Record the report or the reason.
- [ ] Rule: new or changed non-vendored code in this effort has a test for each new branch;
      review lowest-coverage files and add tests only where a real behavior branch is untested.
      Do not add a noisy global coverage threshold to CI.

**Acceptance:** coverage reports are reproducible and stored/documented; uncovered branches in
non-vendored code are either tested by tasks above or listed with a reason.

### Task 12: Performance verification gate

**Files:** `tools/bench/bench_numerics.R` (new), `tools/bench/bench_stages.R`,
`tools/reports/bench_numerics.csv`, `tools/reports/bench_stages.csv`, `tools/bench/compare.R`
(new) and `tools/README.md`.

- [ ] Record pre-FFTW (pocketfft) and post-FFTW numbers for FFT microbenchmarks: sizes
      256/512/1024/4096/44100, rfft/cfft/cifft/ifftsym, plan-cache hit vs uncached size, and
      1/2/4 threads. Save `tools/reports/bench_numerics.csv` (include commit/session context).
- [ ] Re-run `tools/bench/bench_stages.R` on an installed optimized build before/after T7;
      update `tools/reports/bench_stages.csv`; add `tools/bench/compare.R` that compares a new
      table to `bench_stages.csv` and exits non-zero if any stage is >2x slower (manual gate,
      not CI). Verify the plan's T7 speed condition.
- [ ] If a stage is near the gate, identify the cause (plan cache misses, thread lock, FFT
      size plans) and record rather than raising thresholds.
- [ ] Optionally use MATLAB's `bench_baseline.m`/`bench_svd.m` when the baseline changes; do
      not add a MATLAB dependency or runtime threshold to tests.

**Acceptance:** before/after benchmark tables exist and are reproducible; no stage exceeds the
2x gate; plan-cache and thread-scaling costs are measured; README documents the commands.

### Task 13: Final acceptance and docs

**Files:** `QUIRKS.md`, `tools/README.md`, `NEWS.md` (only if user-visible), plan progress.

- [ ] Run the acceptance matrix: `devtools::test()` core; `CVP_PARITY=full`; `CVP_PARITY=all`
      (or the decided pre-release tier); `bash tools/test_cran_subset.sh`; `R CMD check --as-cran`;
      `bash tools/build_cran.sh` + tarball size; coverage report; benchmark comparator.
- [ ] Confirm no bound was loosened without measurement, no new skip hides a required case,
      every new fixture has a generator and CRAN entry, and the 47.39 -> new fixture total is
      recorded.
- [ ] Update QUIRKS for any newly bit-exact primitives (`hann`, etc.) and for remaining
      documented limits (sum order if unresolved; `env_dap` minbw; MATLAB on other platforms).

**Acceptance:** all commands above pass; the release checklist for 0.3.0 in the numerics plan
is satisfied; the test suite now exercises the wrapper release gate, CRAN subset, thread
counts, guards, and missing branches named in this plan.

## 4. Ordering and budget

| When | Tasks |
|---|---|
| Now, alongside numerics T7/T8 | Task 1 (CRAN subset), Task 2 (FFT tests/cache), Task 3 (`hann`), Task 10 (CI) |
| After numerics T7 (FFTW backend) | Task 4 (wrapper gate), Task 5 (guards), Task 7 (threads), Task 11 (coverage), Task 12 (bench) |
| After numerics T9/T11 (re-measure/bounds) | Task 6 (branch fixtures), Task 8 (high-rate/bounds tooling), Task 9 (provenance), Task 13 (final) |

Fixture budget: current 47.39 MB + 2.6 MB headroom. All new committed fixtures together must
fit; prefer a few small cases and use `fixtures-local` for full-length/option sweeps. Removing
legacy fixtures needs owner approval. CRAN tarball limit stays 5 MB; if the numerics plan's
FFTW/fixtures cannot fit after Task 1's pinning, the owner's fallback decision (approach C)
applies.

Runtime: core suite under 5 minutes; no MATLAB calls in tests; new tests must not make
`devtools::test()` slow (use small signals, reuse fixtures, cache `alg_input`).

## 5. Open decisions

1. **Wrapper goldens:** commit compact extracted goldens (recommended; makes the release gate a
   normal test) or keep `../superassp-covarepr` external and skip the test when absent. If
   external, the test must still be wired so it cannot pass silently in a wrapper release run.
2. **High-rate promotion:** commit a compact 16-96 kHz subset after re-measuring, or keep the
   entire rate sweep local-only. Recommended: decide from the post-T7 report; promote only if
   the smallest case per procedure fits the fixture budget and passes tightly.
3. **Window scope:** fix and pin `hann` (no downside); probe `dct`/`idct`/`enframe`/`buffer`
   and tighten only where bit-exactness actually holds.
4. **EGG private helpers:** direct fixtures versus accepting `peakdet` chain coverage plus
   contract/property tests. Recommended: add direct fixtures only for branches not exercised by
   the chain.
5. **macOS CI capacity:** scheduled/release job versus relying on local verification; the plan's
   primary target is MATLAB R2025b macOS arm64, so at least one recorded macOS arm64 run is
   required before release.
6. **Coverage gate:** rule for new/changed code rather than a global percentage threshold;
   owner may choose a minimum if desired.

## 6. Acceptance criteria for the expansion

- `devtools::test()` (core), `CVP_PARITY=full`, and the agreed `CVP_PARITY=all` result pass;
  `tools/test_cran_subset.sh` passes on a pruned CRAN tree.
- `test-numerics-fft.R`, `test-numerics-window.R`, `test-numerics-elem.R`,
  `test-numerics-complex.R` are bit-identical to MATLAB on committed fixtures and on the
  full/local set; `cvp_numerics_info()` reports FFTW 3.3.8 + fdlibm 5.3; no pocketfft source
  remains.
- The wrapper gate test reports 0 failures at the wrapper default tolerance; the `a1_win_44k_16`
  H1H2 and all VAD posterior exceptions are gone (or the remaining gaps are measured and
  documented).
- Every export has an invalid/edge-input test unless it has no inputs; every C++ guard in the
  audit has a test; all QUIRKS.md assertions are tested or explicitly marked untestable.
- Thread invariance tests cover all `.threads()` entry points; plan-cache stress and FMA-source
  guard tests pass; concurrent plan creation is exercised.
- Missing branch fixtures are added where named; committed fixtures remain within 50 MB, CRAN
  tarball within 5 MB, and all fixtures are reproducible from `tools/matlab/`.
- CI is green on Ubuntu, Windows and macOS arm64 (or the documented substitute) with bit-exact
  numerics and the CRAN-subset job; benchmark gate and coverage baseline are recorded.
