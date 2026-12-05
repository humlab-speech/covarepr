# COVAREP C++ Port, Phases 0 and 1 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** An R package `covarepr` with a MATLAB parity harness and a C++ primitive layer that reproduces the MATLAB behaviour COVAREP relies on.

**Architecture:** MATLAB scripts write reference arrays as raw binary plus JSON manifests. A C++ core (`cvp` namespace, no Rcpp types) is exposed through thin Rcpp bindings, and testthat compares the two. Phases 2-8 get their own plans once their predecessors pass.

**Tech Stack:** C++17, Rcpp, RcppArmadillo, vendored pocketfft, testthat 3, jsonlite, av, MATLAB R2025b (fixture generation only).

**Spec:** `docs/superpowers/specs/2026-12-05-covarep-cpp-port-design.md`

## Global Constraints

- Package `covarepr` in `rpkg/`; licence GPL (>= 3); `src/` is flat.
- Core files include `src/cvp_arma.h` and use no Rcpp types; Rcpp appears only in `bind_*.cpp`.
- No dependency on RcppGSL, KFR, pladdrr, GSL, FFTW, RcppParallel, R.matlab.
- Never edit the `.m` sources. Reproduce MATLAB bugs and record each in `rpkg/QUIRKS.md`.
- Default parity: same shape, same NaN/Inf positions, `|actual - expected| <= 1e-10 * |expected| + 1e-12`. Indices and lengths exact. Any looser bound is written in the test with its reason.
- C++ functions take and return 0-based indices only where the signature says so; the R `cvp_*` functions return MATLAB's 1-based values.
- Errors are C++ exceptions with a message naming the function.
- MATLAB: `/Volumes/Fredrik_Nylen_0705853304/Applications/MATLAB_R2025b.app/bin/matlab -nodesktop -nojvm -batch`, stdin from `/dev/null`, always under a timeout.
- Work on branch `cpp-port`. Build and test: `Rscript -e 'Rcpp::compileAttributes("rpkg"); devtools::test("rpkg")'`.

## Review Focus

- Signals too short for the operation (empty, one sample, `length <= 3*order` in `filtfilt`): a clear error or MATLAB's result, never a crash. (Task 8)
- Digital silence: `lpc` on zeros returns what MATLAB returns (NaN) without crashing. (Task 9)
- NaN inside data: `median`, `medfilt1`, `interp1`, peak finders match MATLAB. (Tasks 5, 8, 10, 11)
- Matrix versus vector input: column-wise behaviour, shape preserved. (Task 8)
- Sampling rates beyond the sample files (8000, 11025, 48000, 96000 Hz): filter design and `resample` still match. (Tasks 13, 14)

## Conventions for every primitive task (5-14)

Files per task: `rpkg/src/prim_<topic>.cpp`; declarations appended to `rpkg/src/prim.h`; bindings appended to `rpkg/src/bind_prim.cpp`; `rpkg/tools/matlab/fx_<topic>.m`; `rpkg/tests/testthat/test-prim-<topic>.R`; fixtures in `rpkg/tests/fixtures/<topic>/`.

Steps for every such task:

- [ ] Write `fx_<topic>.m` with the listed cases; run `rpkg/tools/matlab/run.sh fx_<topic>`; expect exit 0 and one directory per case.
- [ ] Write the test: loop over `fx_cases("<topic>")`, call the `cvp_*` function with the case inputs, `expect_parity()` each output; add the task's extra tests.
- [ ] Run the build and test command; expect FAIL (function not found).
- [ ] Implement the signatures and bindings.
- [ ] Run again; expect PASS.
- [ ] Commit `feat(covarepr): <topic> primitives`.

Standard inputs come from `fx_signals.m` (Task 2): `noise` (`rng(1); randn(2000,1)`), `speech` (samples 8001:12000 of `howtos/arctic_a0007.wav`), `mat` (`reshape(speech(1:3000),1000,3)`).

---

### Task 1: Package skeleton and fixture round trip

**Files:**
- Create: `rpkg/DESCRIPTION`, `rpkg/NAMESPACE`, `rpkg/.Rbuildignore`, `rpkg/src/Makevars`, `rpkg/src/cvp_arma.h`, `rpkg/src/prim.h`, `rpkg/src/bind_prim.cpp`, `rpkg/src/pocketfft_hdronly.h`, `rpkg/QUIRKS.md`
- Create: `rpkg/tools/matlab/run.sh`, `fx_save.m`, `fx_selftest.m`
- Test: `rpkg/tests/testthat.R`, `rpkg/tests/testthat/helper-fixtures.R`, `test-harness.R`

**Interfaces (Produces):**
- `run.sh <script> [timeout_s=900]`: cd to repo root, `run('startup.m')`, add `rpkg/tools/matlab`, run the script; non-zero exit on error or timeout (`perl -e 'alarm shift; exec @ARGV'`).
- `fx_save(group, caseid, s, root)`: `root` defaults to `rpkg/tests/fixtures`. For each field of struct `s`: numeric/logical to `<field>.bin` (float64, little-endian, column-major), complex to `<field>.re.bin` and `<field>.im.bin`, char kept in the manifest. `manifest.json` holds fields with `size` and `type`, plus MATLAB version.
- R: `fx_cases(group) -> character`, `fx_load(group, case) -> named list` (dims restored; vectors with one dimension of 1 become plain vectors; matrices stay matrices), `expect_parity(actual, expected, rel = 1e-10, abs = 1e-12)`.

- [ ] **Step 1:** Create branch `cpp-port`; commit the spec and this plan.
- [ ] **Step 2:** Write `fx_selftest.m` saving case `basic`: `v=[1;NaN;Inf;-Inf;pi]`, `m=magic(3)`, `z=[1+2i;3-4i]`, `s='high'`, `e=zeros(0,1)`.
- [ ] **Step 3:** Write the tests:

```r
test_that("MATLAB fixtures round-trip", {
  f <- fx_load("selftest", "basic")
  expect_identical(f$v, c(1, NaN, Inf, -Inf, pi))
  expect_identical(f$m, matrix(c(8,3,4, 1,5,9, 6,7,2), 3))
  expect_identical(f$z, c(1+2i, 3-4i))
  expect_identical(f$s, "high")
  expect_length(f$e, 0)
})
test_that("expect_parity rejects mismatches", {
  expect_failure(expect_parity(c(1, 2), c(1, 2 + 1e-6)))
  expect_failure(expect_parity(c(1, 0), c(1, NaN)))
  expect_failure(expect_parity(c(1, 2), c(1, 2, 3)))
  expect_success(expect_parity(c(1, NaN), c(1 + 1e-13, NaN)))
})
```

- [ ] **Step 4:** Run `rpkg/tools/matlab/run.sh fx_selftest`, then the test command; expect FAIL (helpers missing).
- [ ] **Step 5:** Implement skeleton and helpers. `NAMESPACE`: `useDynLib(covarepr, .registration = TRUE)`, `importFrom(Rcpp, evalCpp)`, `exportPattern("^cvp_")`. DESCRIPTION: `LinkingTo: Rcpp, RcppArmadillo`; `Suggests: testthat (>= 3.0.0), jsonlite, av, bench`. Copy pocketfft from `/Users/frkkan96/Documents/src/pladdrr/src/pocketfft/pocketfft_hdronly.h`, keeping its BSD notice.
- [ ] **Step 6:** Run the test command; expect PASS. Commit `feat(covarepr): skeleton and MATLAB fixture harness`.

### Task 2: Canonical audio and shared signals

**Files:** Create `rpkg/tools/matlab/fx_audio.m`, `fx_signals.m`, `rpkg/tools/convert_nsp.R`; Test `rpkg/tests/testthat/test-audio.R`.

**Interfaces (Produces):** fixture group `audio`, fields `x` (mono column), `fs`; cases `a1`, `a32b`, `a64b`, `addf8`, `arctic_a0007`, `arctic_bdl1`, `cresc`, `glottalized`, `syn_pulse`, `syn_vowel`, `syn_noise`, `syn_silence`, `syn_short`, `syn_dc`, `syn_clipped`. All later phases use these samples and never decode audio themselves. `s = fx_signals()` returns `s.noise`, `s.speech`, `s.mat`.

- [ ] **Step 1:** `convert_nsp.R`: `av::av_audio_convert()` of `addf8.nsp` (found via `system.file("samples", package = "superassp")`) to 16-bit WAV in a temp dir passed to MATLAB through env var `CVP_NSP_WAV`.
- [ ] **Step 2:** `fx_audio.m`: `audioread` each file. Synthetic at 16 kHz: `syn_pulse` 1 s, 120 Hz impulses; `syn_vowel` pulse train through `filter(1, poly([r r']))` with resonances 700/1200/2600 Hz, radius 0.97, peak 0.9; `syn_noise` `rng(2)`, 1 s, 0.1*randn; `syn_silence` 1 s zeros; `syn_short` 50 ms of `syn_vowel`; `syn_dc` `syn_vowel+0.3`; `syn_clipped` `max(min(3*syn_vowel,1),-1)`. Also print `isequal` of `a1.wav` against `a2.flac`, `a3.au`, `a4.aiff`; record the result in a comment in `fx_audio.m`.
- [ ] **Step 3:** Test: all 15 cases exist; `fs` of `a1` is 44100, of `addf8` 8000; `all(fx_load("audio","syn_silence")$x == 0)`; total fixture size under 50 MB.
- [ ] **Step 4:** Run generator and tests; expect PASS. Commit `test(covarepr): canonical audio fixtures`.

### Task 3: Dependency report, MATLAB baseline, pipeline quirk

**Files:** Create `rpkg/tools/matlab/report_deps.m`, `bench_baseline.m`, `check_quirks.m`; output `rpkg/tools/matlab/reports/{dependencies.txt,baseline.csv}`; Modify `rpkg/QUIRKS.md`.

- [ ] **Step 1:** `report_deps.m`: `matlab.codetools.requiredFilesAndProducts` on the three `feature_extraction/COVAREP_*.m` scripts and all public `.m` files; write products and file list.
- [ ] **Step 2:** `bench_baseline.m`: on `a1.wav` and `arctic_a0007.wav`, one warm-up then median of 5 `tic/toc` for `pitch_srh`, `gci_sedreams`, `iaif_gci`, `get_vq_params`, `mdq`, `peakslope`, `sin_analysis`, `rd_msp`, `env_te`, `hmpd_analysis_features`, `VAD_Drugman`, `formant_CGDZP`, `detect_creaky_voice`, with the arguments used in `COVAREP_feature_formant_extraction_perfile.m`. Columns: `function,file,seconds,error`. A function that errors gets its message, and the run continues.
- [ ] **Step 3:** `check_quirks.m`: call the per-file extraction on `arctic_a0007.wav` with `features={'f0'}`, `save_csv=false`, once without and once with `F0max=400`; print whether each returns a table. Record the observed behaviour in `QUIRKS.md`.
- [ ] **Step 4:** Run all three (`run.sh <name> 1800`); expect exit 0, 26 baseline rows. Commit `docs(covarepr): dependency, baseline and quirk reports`.

### Task 4: Network export and forward pass

**Files:** Create `rpkg/tools/matlab/export_nets.m`, `rpkg/R/nets.R`, `rpkg/src/prim_net.cpp`; output `rpkg/inst/extdata/nets/{vad_mfcc,vad_sadjadi,vad_new,creak}/`; plus the conventional primitive files with topic `net`.

All four networks are: one hidden layer of 32 (`tansig`), one output (`logsig`), `netsum`, no input or output processing. Inputs 39, 12, 9, 36.

**Interfaces (Produces):**
- `struct cvp::Net { arma::mat IW, LW; arma::vec b1; double b2; };`
- `arma::rowvec cvp::net_sim(const Net&, const arma::mat& X)` (X is features by frames)
- R: `cvp_net(name)` returning a list `IW, LW, b1, b2, minis, maxis`; `cvp_net_sim(net, X)`. Min/max scaling stays with the caller.

- [ ] **Step 1:** `export_nets.m`: assert the structure above, save `IW=net.IW{1,1}`, `LW=net.LW{2,1}`, `b1=net.b{1}`, `b2=net.b{2}`, `minis`, `maxis` via `fx_save(..., root)`. Map `vad_mfcc/sadjadi/new` to `voiceactivity/private/*_{MFCC,Sadjadi,New}.mat`, `creak` to the creak `private/` files.
- [ ] **Step 2:** `fx_net.m`: per network `rng(3); X = 2*rand(n,100)-1; Y = sim(net,X)`.
- [ ] **Step 3:** Extra test: `expect_error(cvp_net_sim(cvp_net("creak"), matrix(0, 35, 1)), "net_sim")`.
- [ ] **Step 4:** Follow the primitive steps.

### Task 5: Statistics and scalar helpers (topic `stats`)

**Interfaces:** in `cvp`: `double median(const arma::vec&)`, `double stddev(const arma::vec&)` (N-1), `double skewness(const arma::vec&)`, `arma::vec unwrap(const arma::vec&)`, `arma::vec wrap(const arma::vec&)` (as `misc/wrap.m`), `arma::vec polyfit(const arma::vec& x, const arma::vec& y, int n)` (descending powers), `arma::vec mag2db(const arma::vec&)`, `arma::vec frq2mel(const arma::vec&)` (voicebox), `arma::vec zerocros_b(const arma::vec&)` (times from the local `zerocros` in `get_zero_x_rate.m`, mode `'b'`). R names `cvp_<name>`, with `stddev` exposed as `cvp_std`.

**Cases:** each on `noise` and `speech`; odd and even lengths for `median`; `median`, `skewness` with one NaN; `unwrap` on `angle(fft(speech(1:512)))` and on `[0;pi;0;-pi;2*pi]`; `wrap` including `±pi`, `±3*pi`; `polyfit(1:7, ..., 1)`; `frq2mel([-100;0;700;8000])`.

### Task 6: Windows, framing, DCT (topic `windows`)

**Interfaces:** `arma::vec blackman(int n)`, `hamming(int)`, `hann(int)`, `hanning(int)` (all MATLAB symmetric defaults); `arma::mat buffer_delay(const arma::vec& x, int p)` equal to `buffer([x;zeros(p,1)],p+1,p)`; `struct Frames { arma::mat f; arma::vec t; }; Frames enframe(const arma::vec& x, const arma::vec& win, int inc)`; `arma::mat dct(const arma::mat&)`, `arma::mat idct(const arma::mat&, int n)` (columns, orthonormal DCT-II).

**Cases:** windows for n = 0, 1, 2, 3, 400, 401; `buffer` with p = 1, 12; `enframe(speech, hamming(400), 160)` and with a signal shorter than one frame; `dct(mat)`, `idct(dct(mat)(1:30,:), 513)`.

### Task 7: FFT and correlation (topic `fft`)

**Interfaces:** `arma::cx_vec fft(const arma::vec& x, int n)` and `fft(const arma::cx_vec&, int n)` (truncate or zero-pad), `arma::cx_vec ifft(const arma::cx_vec&)`, `arma::vec ifft_symmetric(const arma::cx_vec&)`, `arma::vec xcorr(const arma::vec& x, const arma::vec& y, int maxlag, bool coeff)` (`maxlag < 0` means full; unequal lengths pad the shorter). Backed by pocketfft; cache plans per length.

**Cases:** `fft` n = 512, 4096, 16000, 44100, 1021 (prime), shorter and longer than input; `ifft` and symmetric on non-Hermitian input of even and odd length; `xcorr` auto, cross with unequal lengths, `maxlag` 20, `'coeff'`, and `'coeff'` on zeros.

Tolerance: `abs = 1e-12 * max(Mod(expected))`, because FFT error scales with the largest bin.

### Task 8: Filtering and smoothing (topic `filter`)

**Interfaces:** `arma::mat filter(const arma::vec& b, const arma::vec& a, const arma::mat& x)`, `arma::mat filtfilt(const arma::vec& b, const arma::vec& a, const arma::mat& x)`, `arma::mat medfilt1(const arma::mat& x, int n)`, `arma::vec smooth(const arma::vec& x, int span)`. All column-wise.

**Cases:** `filter([1 -0.97],1,speech)`; `filter(1,[1 -0.99],speech)`; `filter(blackman(201),201,speech)`; `filter([1 0 0],[1 -1.8 0.9],mat)`; `filtfilt` with `butter(4,0.1)` coefficients on `speech` and `mat`, with `[b,a]=deal([1 0 0],[1 -1.8 0.9])`, and with `(hann(21),1,mat)`; `medfilt1` n = 5, 11, 12, 13 on `speech`, `mat`, and data with a NaN; `smooth` span 1, 5, 6, 15, longer than the signal. Coefficients are saved in each case.

**Extra tests:** `filtfilt` with `length(x) = 3*order` raises an error matching `"filtfilt"`; `medfilt1(numeric(0), 5)` returns length 0; a matrix input returns the same dimensions.

### Task 9: Linear prediction (topic `lpc`)

**Interfaces:** `struct Lpc { arma::mat a; arma::rowvec e; }; Lpc lpc(const arma::mat& x, int p)` (columns of x; rows of `a` are channels as in MATLAB); `Lpc levinson(const arma::vec& r, int p)`. R: `cvp_lpc(x, p)` returning `list(a, e)`.

**Cases:** `lpc` p = 1, 2, 12, 20, 46 on windowed `speech(1:400)`; on `mat`; on `zeros(400,1)`; on `ones(5,1)` with p = 10; `levinson` on `xcorr` lags of `speech`.

### Task 10: Interpolation (topic `interp`)

**Interfaces:** `enum class Interp { linear, nearest, spline }; arma::vec interp1(const arma::vec& x, const arma::vec& y, const arma::vec& xi, Interp m, bool extrap, double fill)`; `arma::cx_vec interp1(... const arma::cx_vec& y ...)`; `arma::vec interp1q(const arma::vec& x, const arma::vec& y, const arma::vec& xi)`. R: `cvp_interp1(x, y, xi, method = "linear", extrap = FALSE, fill = NaN)`. Match MATLAB's default extrapolation (`spline` extrapolates unless a fill value is given): the R wrapper uses `extrap = NA` as "method default".

**Cases:** each method inside range, outside with default, `'extrap'`, fill 0; query exactly at knots and at midpoints (nearest ties); spline with 2, 3, 4, 50 knots; unsorted knots; NaN in `y`; complex `y` spline; `interp1q` out of range.

### Task 11: Peak finding (topic `peaks`)

**Interfaces:** `arma::uvec findpeaks(const arma::vec&)` (0-based; Signal Toolbox defaults); `struct Peaks { arma::vec k, v; }; Peaks v_findpeaks(const arma::vec& x, bool quadratic, bool valleys, double w)` (`k` 0-based, fractional when quadratic; `w < 0` disables), ported from `external/voicebox/v_findpeaks.m`. R returns 1-based.

**Cases:** `noise`, `speech`; plateaus of odd and even width; equal neighbouring peaks with `w`; monotonic and constant input; NaN; modes as called in COVAREP: `(x)`, `(x,'q')`, `(x,[],w)` with fractional `w`, `(x,'minpeakdistance',T)` (that mode string contains neither `v` nor `q`, so it behaves as `(x,[],T)`).

### Task 12: Roots, bounded minimisation, k-means (topic `opt`)

**Interfaces:** `arma::cx_vec roots(const arma::vec&)` (strip leading zeros, append trailing zero roots, balanced companion eigenvalues); `struct Min { double x, fval; int exitflag; }; Min fminbnd(const std::function<double(double)>&, double lo, double hi, double tolx, int maxiter, int maxfun = 500)`; `arma::mat kmeans_start(const arma::mat& X, const arma::mat& start)` returning centroids (squared Euclidean, MATLAB defaults, `'emptyaction','singleton'`).

R test objectives are fixed names compiled in `bind_prim.cpp`: `cvp_fminbnd_test(name, lo, hi, tolx, maxiter)` with `name` in `"quad"` `(x-1.3)^2`, `"cos"` `cos(x)`, `"abs"` `abs(x-0.2)`, `"edge"` `x`.

**Cases:** `roots` of LPC polynomials of order 12 and 46, with leading and trailing zeros, constant; `fminbnd` each objective with `(TolX 0.01, MaxIter 32)` and `(1e-8, 500)`; `kmeans` with a `rng(4)` 200x2 set and a start that leaves one cluster empty.

Compare roots after sorting by `(Re, Im)`, `rel = 1e-8` (ill-conditioned; root order is irrelevant to `polystab2`, which multiplies the roots back). `fminbnd`: `x` and `exitflag` to 1e-12.

### Task 13: IIR design (topic `iir`)

**Interfaces:** `struct Ba { arma::vec b, a; }; Ba butter(int n, double Wn, bool high); Ba ellip(int n, double Rp, double Rs, double Wn, bool high); struct Ord { int n; double Wn; }; Ord ellipord(double Wp, double Ws, double Rp, double Rs)` (high-pass inferred from `Wp > Ws`).

**Cases:** exactly the designs in `gci_sedreams.m`, `polarity_reskew.m`, `complex_cepstrum.m`, `hmpd_analysis_harmonic.m`, `ishi_creak_detection.m`, `get_MBS.m`, for `fs` in 8000, 11025, 16000, 22050, 32000, 44100, 48000, 96000 (copy the parameter expressions from those files; for `highpass` and F0-dependent cutoffs use 20, 50, 100, 300 Hz). Save `n`, `Wn`, `b`, `a`, and `y = filtfilt(b,a,speech)`.

**Test:** `n` exact; `Wn` default parity; `b`, `a`, `y` default parity. If a design fails only through conditioning, report the achieved error to the owner before loosening or tabulating coefficients.

### Task 14: FIR least squares and resampling (topic `resample`)

**Interfaces:** `arma::vec firls(int N, const arma::vec& F, const arma::vec& A, const arma::vec& W)` (even-symmetric, odd and even order, including MATLAB's order adjustment); `arma::vec kaiser(int n, double beta)`; `arma::vec resample(const arma::vec& x, long p, long q)` (MATLAB defaults `n = 10`, `beta = 5`, reduced `p/q`, output length `ceil(length(x)*p/q)`).

**Cases:** the `firls` call in `iaif.m` for the eight rates of Task 13; `resample(speech, 16000, fs)` for those rates; `resample(speech, 8000, 16000)`; `p == q`; one-sample and empty input. Save the `resample` filter (`[~,h]=resample(...)`) so a mismatch can be located.

**Extra test:** for every `audio` fixture with `fs > 16000`, `cvp_resample(x, 16000, fs)` matches MATLAB (generate these in `fx_resample.m`; store outputs only).

### Task 15: Licence audit and phase close

**Files:** Create `rpkg/LICENSES.md`; Modify the spec (status, results).

- [ ] **Step 1:** Table of every `.m` file that will be ported (public and `private/`), plus `external/voicebox/{enframe,frq2mel,v_findpeaks,zerocros}.m`: stated licence, authors, "none stated" flagged. Add the pocketfft notice.
- [ ] **Step 2:** Run the full test command and `R CMD check` on `rpkg` (`devtools::check("rpkg")`); expect 0 failures, 0 errors; report warnings.
- [ ] **Step 3:** List files with no licence for the owner's decision; update spec status with phase 0-1 results. Commit `docs(covarepr): licence audit, phase 1 complete`.

Next: write the phase 2 plan (residual, pitch, GCI, IAIF) against the frozen `prim.h`.
