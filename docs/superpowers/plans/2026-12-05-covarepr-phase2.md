# covarepr Phase 2: Residual, Polarity, Pitch, GCI, IAIF

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Port `lpcresidual`, `maxlpresidual`, `polarity_reskew`, `pitch_srh`, `gci_sedreams`, `iaif`, `iaif_gci` and `iaif_ola` with MATLAB parity.

**Architecture:** One `src/alg_<matlab_name>.cpp` per function in namespace `cvp`, declared in `src/alg.h`, bound in `src/bind_alg.cpp`, built only on the phase 1 primitives (`src/prim.h`). Each is compared with MATLAB fixtures including intermediates.

**Tech Stack:** C++17, Rcpp, RcppArmadillo, testthat 3, MATLAB R2025b (fixtures only).

**Spec:** `docs/superpowers/specs/2026-12-05-covarep-cpp-port-design.md`

## Global Constraints

- Repository `~/Documents/src/covarepr`, branch `phase2`. MATLAB sources in `../covarep` are read-only.
- Core files (`prim_*`, `alg_*`) use no Rcpp types. Errors are C++ exceptions whose message starts `"<matlab_name>: "`.
- No new dependencies (no FFTW, GSL, KFR) without the owner's approval.
- MATLAB behaviour is reproduced, bugs included; each goes in `QUIRKS.md`.
- Parity: lengths, indices, GCIs, F0, VUV and polarity exact; other values `|actual - expected| <= 1e-10 * |expected| + 1e-12`.
- Never loosen a bound or skip a comparison to get a pass. If a value cannot meet it, finish the task's other work, leave that test failing, note it in the ledger, report the measured error, and ask the owner.
- MATLAB: `tools/matlab/run.sh <script>`. Build and test: `Rscript -e 'Rcpp::compileAttributes(); devtools::test()'`.
- Committed fixtures stay under 50 MB. R functions take and return MATLAB's units and 1-based conventions; argument and output names follow the `.m` files.

## Review Focus

- Digital silence and DC-free zeros through the chain: MATLAB's NaN/values or a clear error, never a crash. (Tasks 2-6)
- Signals shorter than the analysis windows (empty, 10 ms, 50 ms): same. (Tasks 2, 5)
- No voiced frames, so `f0mean` is NaN or 0: `gci_sedreams` raises a clear error where MATLAB errors. (Task 6)
- A sampling rate with no tabulated filter design (12000, 24000 Hz): the result is returned with a warning that MATLAB parity is not established. (Tasks 4, 6)
- Hostile GCI lists (empty, one element, unsorted, outside the signal): MATLAB's result or a clear error, never out-of-bounds access. (Task 8)

## Conventions for algorithm tasks (2-8)

Files: `src/alg_<name>.cpp`, declarations in `src/alg.h`, bindings in `src/bind_alg.cpp`, R wrapper in `R/alg.R`, `tools/matlab/fx_<name>.m`, `tests/testthat/test-alg-<name>.R`, fixtures `tests/fixtures/<name>/`.

Steps:

- [ ] Write `fx_<name>.m` using `fx_each()` (Task 1) with the listed cases; run it; expect exit 0.
- [ ] Write the test with `for_cases("<name>", ...)` plus the task's extra tests.
- [ ] Run tests; expect FAIL (function not found).
- [ ] Implement.
- [ ] Run tests; expect PASS.
- [ ] Add quirks to `QUIRKS.md`; commit `feat: port <name>`.

---

### Task 1: Algorithm harness and input set

**Files:** Create `tools/matlab/fx_inputs.m`, `fx_each.m`, `fx_linspace.m`, `src/alg.h`, `src/bind_alg.cpp`, `src/prim_linspace.cpp`, `R/alg.R`, `tests/testthat/helper-alg.R`, `test-prim-linspace.R`; Modify `tools/matlab/run.sh`, `.gitignore`, `src/prim.h`, `src/bind_prim.cpp`.

**Interfaces (Produces):**
- `c = fx_inputs()`: struct array `id, x, fs`, built from the `audio` fixtures. Committed set: `arctic_a0007`, `addf8`, `glottalized` whole; first 0.5 s of `a1`, `cresc`, `arctic_bdl1`, `syn_pulse`, `syn_vowel`, `syn_noise`, `syn_silence`, `syn_dc`, `syn_clipped`; `syn_short`; `tiny` (first 160 samples of `syn_vowel`); `empty`. With env `CVP_FULL=1`: every audio fixture, whole.
- `fx_each(group, fun)`: for each input calls `s = fun(x, fs)` and saves `s` plus `id`; if `fun` errors, saves `fn='error'` and `message`. Output root is `tests/fixtures`, or `tests/fixtures-local` (git-ignored) under `CVP_FULL=1`.
- R: `for_cases(group, fun)`: loops committed and, if present, local cases; loads `x, fs` from the same input definition (`alg_input(id, local)`); for `fn == "error"` expects an error matching `"<group>: "`; otherwise calls `fun(x, fs, expected)`.
- `arma::vec cvp::linspace(double a, double b, int n)` reproducing MATLAB's formula (including the symmetric `a == -b` case); R `cvp_linspace`.

- [ ] **Step 1:** Branch `phase2`. In `run.sh`, after `run('startup.m')`, remove any `<COVAREP_DIR>/rpkg` entries from the MATLAB path (an older copy of the tools lives there on the `cpp-port` branch).
- [ ] **Step 2:** Test `linspace` bit-exactly (`expect_identical`) for `(-0.3, 0.3, 21)`, `(-x1, x1, 47)` with `x1 = pi/7`, `(0, 1, 101)`, `(5, -2, 8)`, `(1, 1, 5)`, `n` = 0 and 1, and `x1 = 0`. See it fail, implement, pass.
- [ ] **Step 3:** Write the harness files; verify with a throwaway group that an input and a deliberate error both round-trip.
- [ ] **Step 4:** Commit `test: algorithm fixture harness; linspace`.

### Task 2: LPC parity and `lpcresidual`

Phase 1 left `lpc` within about 4e-11 (order 20) and 6e-9 (order 46) of MATLAB; the residual at 44.1 kHz uses order 46.

**Interfaces (Produces):** `struct LpcResidual { arma::vec res; arma::mat coeff; }; LpcResidual cvp::lpcresidual(const arma::vec& x, double L, double shift, double order);` R `cvp_lpcresidual(x, L, shift, order)` returning `list(res, LPCcoeff)`.

- [ ] **Step 1 (investigation, at most one session):** With a fixture of MATLAB's `r`, `a`, `e` for 200 real frames at orders 12, 24, 36, 46, find whether `levinson` can be matched bit for bit by operation order given MATLAB's `r` (the `filter` case was solved this way), and how far `r` differs per FFT size. Record findings in `QUIRKS.md`. Adopt any change that makes more values identical while phase 1 tests stay green. If `r` can only be matched with another FFT library, report it; do not add one.
- [ ] **Step 2:** Fixtures, per input: `res` and `LPCcoeff` for `(round(0.025*fs), round(0.005*fs), round(fs/1000)+2)`, and additionally `res12` with the unrounded pipeline arguments `(0.025*fs, 0.005*fs, fs/1000+2)` where they differ.
- [ ] **Step 3:** Follow the algorithm steps. `LPCcoeff` has `round(length/shift)` columns, more if more frames occur. Extra test: `cvp_lpcresidual(numeric(0), 400, 80, 18)` returns what the `empty` fixture records.

### Task 3: `maxlpresidual`

**Interfaces (Produces):** `arma::vec cvp::maxlpresidual(const arma::vec& s, double fs, double order);` R `cvp_maxlpresidual(s, fs, order)`.

**Cases:** per input, `order = round(fs/1000)+2`. Note: the shift is 10 ms despite the comment; frames run while `stop <= length(s)`.

### Task 4: `polarity_reskew`

**Interfaces:** Consumes `lpcresidual`, `maxlpresidual`, `ellipord`, `ellip`, `filtfilt`, `skewness`. Produces `struct Polarity { double polarity; bool tabulated; }; Polarity cvp::polarity_reskew(const arma::vec& s, double fs, bool use_maxlpresidual = false);` R `cvp_polarity_reskew(s, fs, use_maxlpresidual = FALSE)` returning -1, 0, 1 or NaN, warning when `!tabulated`. Add `bool cvp::is_tabulated(const Ba&)` to `prim_iir`.

**Cases:** per input, both option values; also each input negated. Fixtures also save `res`, `res2`, `Val1`, `Val2` (recompute them in the script from the same calls).

**Test:** polarity exact. Extra: `expect_warning(cvp_polarity_reskew(x, 12000), "parity")`.

### Task 5: `pitch_srh`

**Interfaces:** Consumes `resample`, `lpcresidual`, `blackman`, `fft`, `median`, `stddev`. Produces `struct Srh { arma::vec f0, vuv, srh, time; }; Srh cvp::pitch_srh(const arma::vec& wave, double fs, double f0min, double f0max, double hopsize = 10);` R `cvp_pitch_srh(...)` returning `list(F0s, VUVDecisions, SRHVal, time)`.

**Cases:** per input `(50, 500, 10)`, `(20, 500, 10)`, `(50, 500, 5)`; plus `f0max < f0min` on `arctic_a0007`.

**Behaviour to keep:** the SRH matrix has rows from 1 to `f0max`, rows below `f0min` stay zero and can win the maximum; `max` ignores NaN and returns the first row if all are NaN; the under-100 ms branch prints and carries on (the `syn_short`, `tiny` and `empty` fixtures decide the outcome).

**Test:** `F0s`, `VUVDecisions`, `time` length exact; `SRHVal` default bound.

### Task 6: `gci_sedreams`

**Interfaces:** Consumes `lpcresidual`, `maxlpresidual`, `blackman`, `filter`, `ellipord`, `ellip`, `filtfilt`, `findpeaks`, `median`, `is_tabulated`. Produces `struct Gci { arma::vec gci, mbs, res; bool tabulated; }; Gci cvp::gci_sedreams(const arma::vec& wave, double fs, double f0mean, double polarity, bool use_maxlpresidual = false);` R returns `list(gci, MeanBasedSignal, res)`, warning when `!tabulated`.

**Cases:** per input with `f0mean` = the median voiced F0 from MATLAB's `pitch_srh` (saved in the fixture; may be NaN) and 120, `polarity` 1 and -1, both residual options.

**Behaviour to keep:** unfilled trailing entries of `gci` come out as `-1/fs`; the loop `break`s past the end; where MATLAB indexes an empty or shorter peak list it errors, and so do we.

**Test:** `gci` exact (`rel = 0, abs = 0`). Extra: `f0mean` of NaN and 0 raise `"gci_sedreams: "`.

### Task 7: `iaif`

**Interfaces:** Consumes `firls`, `filter`, `hanning`, `linspace`, `lpc`. Produces `struct Iaif { arma::vec g, dg; arma::rowvec a, ag; arma::vec hpfilter; }; Iaif cvp::iaif(const arma::vec& x, double fs, int p_vt, int p_gl, double d, int hpfilt, const arma::vec& hpfilter_in = arma::vec());` all outputs empty when `length(x) <= p_vt`. R `cvp_iaif(x, fs, p_vt, p_gl, d = 0.99, hpfilt = 1, hpfilter_in = numeric(0))` with `p_vt`, `p_gl` defaulting as in the `.m`.

**Cases:** per input, 40 ms frames starting at 0.1 s (whole signal when shorter) with defaults; `hpfilt` 0 and 2; `d = 0.95`; a supplied `hpfilter_in`; a frame of length `p_vt` and `p_vt+1`.

### Task 8: `iaif_gci` and `iaif_ola`

**Interfaces:** Consumes `iaif`, `hanning`. Produces `struct IaifTrack { arma::vec g, gd; arma::mat a, ag; }; IaifTrack cvp::iaif_gci(const arma::vec& x, double fs, const arma::vec& GCI, int p_vt, int p_gl, double d, int hpfilt); IaifTrack cvp::iaif_ola(const arma::vec& x, double fs, int winLen, int winShift, int p_vt, int p_gl, double d, int hpfilt);` R `cvp_iaif_gci`, `cvp_iaif_ola` with the `.m` defaults.

Fixture groups `iaif_gci` and `iaif_ola`, one test file each.

**Cases:** `iaif_gci`: per input, GCIs from MATLAB's `gci_sedreams` post-processed as in `COVAREP_feature_formant_extraction_perfile.m` (saved in the fixture); plus on `arctic_a0007` the lists `[]`, one GCI, two GCIs, reversed order, one beyond the end, one at 0. `iaif_ola`: per input defaults, and `winLen`/`winShift` of 32/8 ms.

**Behaviour to keep:** `iaif_ola` advances by `winShift - 1`; the `.m` defaults depend on how many arguments were given (R wrappers mirror that); frames `iaif` declines.

**Extra test:** every hostile list either matches its fixture or errors with `"iaif_gci: "`.

### Task 9: Chain parity, timing, phase close

**Files:** Create `tools/matlab/fx_chain.m`, `tests/testthat/test-alg-chain.R`, `tools/bench.R`; Modify `README.md`, `QUIRKS.md`, `docs/superpowers/specs/2026-12-05-covarep-cpp-port-design.md`.

- [ ] **Step 1:** `fx_chain.m` (group `chain`), per input: the sequence of the per-file pipeline: `polarity_reskew`, `pitch_srh` (50, 500, 10), F0 floor at 50, `F0med`, `gci_sedreams`, GCI post-processing, `iaif_gci`, `lpcresidual`. Save every stage.
- [ ] **Step 2:** Test runs the same chain using only `cvp_*` functions, comparing every stage in order so the first divergence is named.
- [ ] **Step 3:** `tools/bench.R`: median of 5 timings, after one warm-up, of the stages listed in `tools/matlab/reports/baseline.csv` that now exist, on `a1` and `arctic_a0007`; writes `tools/matlab/reports/phase2.csv` with `function,file,matlab_s,cpp_s,ratio`.
- [ ] **Step 4:** Run the full suite with committed fixtures, then once with `CVP_FULL=1` fixtures generated; `devtools::check()`. Record results in the spec. Commit `docs: phase 2 complete`.
