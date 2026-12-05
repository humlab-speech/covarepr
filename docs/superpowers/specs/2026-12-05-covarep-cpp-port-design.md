# COVAREP to C++/Rcpp: design and plan

Status: **approved** 2026-12-05: approach A, all phases (0-8), GPL (>= 3), reproduce MATLAB bugs by default. Package name `covarepr`.

## 1. Intent

Re-implement COVAREP's MATLAB algorithms in C++ with Rcpp bindings. Output must match MATLAB within stated tolerances, run efficiently, and be proven by a test suite.

**Goals:** numerical parity; no MATLAB needed at run time or for routine tests; usable from R.

**Non-goals:** improving the algorithms; plots, debug displays, progress bars; `distribution/`; general porting of `external/voicebox`.

**Anti-goals:** "similar" results accepted on correlation alone; a simplified algorithm under the original name; tolerances loosened to make tests pass.

## 2. Findings

- Core code is small: about 5.7k non-comment lines outside `external/`, plus about 1.8k in `feature_extraction/` (including the filterbank class library and its tests).
- Only four voicebox functions are referenced: `enframe`, `frq2mel`, `v_findpeaks`, `zerocros`.
- The difficulty is the MATLAB toolbox behaviour (section 5), not the amount of code.
- `superassp` already has related C++:
  - `vat_*.cpp` ports (SRH, SE-VQ, creak, NAQ/QOQ/H1H2, ANN). They follow the Voice Analysis Toolkit variants. The SRH golden test only requires correlation > 0.85 and median error < 5 Hz. The creak port describes itself as bit-faithful.
  - `trk_covarep_*` wrappers include self-declared simplifications (seen in comments on true envelope, MFCC, F0 fallback).
  - Use as starting code only. Nothing is adopted until it passes this harness against the `.m` files in this repo.
- Licences are mixed: mostly LGPL, 22 public files mention GPL, a few state none (`cpp.m`, `VAD_MFCC.m`, `modified_group_delay_feature.m`, the per-file extraction scripts). The combined package should be **GPL (>= 3)**, after checking each header; files with no licence need a decision. `egg/` private files need the same check.
- `COVAREP_feature_formant_extraction_perfile.m` appears to lack an `end` after the `F0max` default, which would skip the whole body when `F0max` is supplied. Verify in MATLAB.
- The two extraction scripts treat unvoiced F0 differently (`==0 -> 100` versus `<=F0min -> F0min`). The per-file script is the reference for the pipeline API.
- MATLAB R2025b runs (`-nodesktop -nojvm -batch`); `ver` lists Signal, Statistics, Deep Learning, Optimization and Coder. Earlier attempts hung; cause not established, so run it under a timeout. All four networks are 32 `tansig` units into one `logsig` output with no input or output processing.

## 3. Approaches

| | Approach | For | Against |
|---|---|---|---|
| **A (recommended)** | New standalone R package in this repo (`rpkg/`), C++ core free of Rcpp types, thin bindings | Clean parity target next to the `.m` sources; reusable from C++; `superassp` can depend on it later | Some temporary duplication with `superassp` |
| B | Port straight into `superassp` | One package; reuses `vat_*`, SIMD, FFT helpers | Mixes variants and simplified wrappers; large package, slow build and test cycle |
| C | MATLAB Coder generated C | Closest numerics for covered functions | Needs a Coder licence (unverified); network objects, `load`, dynamic structs need rewrites; generated code is hard to maintain |

## 4. Dependencies

| Library | Decision | Reason |
|---|---|---|
| Rcpp, RcppArmadillo | Use | Matrices, linear algebra, eigenvalues for `roots` |
| pocketfft (vendored header, BSD-3) | Use | Arbitrary FFT lengths (`pitch_srh` uses an `fs`-point FFT), double precision, no system library |
| RcppGSL | Skip | Adds a system dependency; its minimiser is not MATLAB's `fminbnd` |
| KFR | Skip | Its filter design and resampling would not reproduce MATLAB; port those directly. Revisit only if profiling shows FFT or filtering limits (check its GPL/commercial licence then) |
| pladdrr | Skip in the package | No COVAREP function needs Praat. Its guide is at `system.file("agents/AGENT_GUIDE.md", package = "pladdrr")`; only its headings were searched |
| GSL, FFTW, RcppParallel | Skip | Parallelise across files from R first |
| av | Suggests | Audio decoding |

## 5. MATLAB behaviour to reproduce (the primitive layer)

Each item gets its own fixture test before any algorithm uses it.

| Primitive | Trap |
|---|---|
| `filter`, `filtfilt` | `filtfilt` edge reflection length and initial conditions |
| `resample` | Kaiser-windowed `firls` design, delay compensation, output length |
| `ellipord`, `ellip`, `butter`, `firls` | Compare coefficients; orders depend on `fs`. Hardest numerical item |
| `lpc`, `levinson`, `xcorr` | Biased autocorrelation; NaN on silent frames |
| `hanning`, `hann`, `hamming`, `blackman` | `hanning` and `hann` differ in endpoints; symmetric forms |
| `interp1` (linear, spline, nearest) | NaN outside range unless extrapolating; not-a-knot spline |
| `findpeaks`, `v_findpeaks` | Plateaus, ties, `'q'` interpolation, minimum peak distance |
| `medfilt1`, `smooth` | Zero padding versus shrinking window at the ends |
| `unwrap`, `wrap`, `polyfit` | Column orientation; jumps of exactly pi |
| `roots` | Companion matrix balancing, root order |
| `fminbnd` | Port the same Brent variant, `TolX`, `MaxIter` |
| `buffer`, `dct`, `skewness`, `std`, `median`, `kmeans('start')` | Normalisation and empty-cluster rules |
| `sim(net, X)` | Export weights, biases, transfer functions and input/output processing from the `.mat` network objects (3 VAD, 1 creak) |
| `fft` | Sizes taken from the source; compare phase circularly |
| `rand`, `randn` | Functions take optional noise vectors; tests inject MATLAB's draws |

Also: 1-based to 0-based indexing, column-major layout, `std::round` matches MATLAB `round`, and preallocation quirks (e.g. trailing rows in `peakslope`) are reproduced. Suspected MATLAB bugs are reproduced and listed in `QUIRKS.md`; fixes are separate, opt-in changes.

## 6. Layout

```
rpkg/                      package name: covarepr (builder's call)
  DESCRIPTION
  R/                       cvp_<matlab_name>() and covarep_features()
  src/                     flat: prim_*.cpp, one <matlab_name>.cpp per algorithm,
                           bindings.cpp, pocketfft_hdronly.h, Makevars
  inst/extdata/            exported network weights
  tests/testthat/          parity tests
  tests/fixtures/          MATLAB reference outputs
  tools/matlab/            make_fixtures.m, export_nets.m
  tools/bench.R
```

- C++17. No global state. Errors as C++ exceptions.
- FFT plans and windows reused across frames.
- `covarep_features(path, features, ...)` returns the same columns as the MATLAB per-file table and computes only what the requested features need.

## 7. Phases

Each phase ends when its fixtures pass and a benchmark row is recorded.

| # | Content | Depends on |
|---|---|---|
| 0 | Make MATLAB run; verify toolbox licences and file dependencies; canonical audio; fixture generator; MATLAB timing baseline; export networks; package skeleton; licence audit | |
| 1 | Primitive layer (section 5) | 0 |
| 2 | `lpcresidual`, `maxlpresidual`, `polarity_reskew`, `pitch_srh`, `gci_sedreams`, `iaif`, `iaif_gci`, `iaif_ola` | 1 |
| 3 | `get_vq_params`, `daless_MW`, `do_daless_filt`, `do_daless_decomp`, `peakslope`, `mdq`, `se_vq`, `se_vq_varf0`, creak detection, `cpp`, `VAD_SRH`, `VAD_MFCC`, `VAD_Drugman` | 2 (`VAD_MFCC` also needs `hspec2fwcep`) |
| 4 | `misc/` spectrum helpers, all `env_*`, `polystab2`, `gba2hspec`, `hspec2fwcep`, `fwcep2hspec`, `sin_analysis`, `sin2sig`, `sin2shm`, `Rd2tetpta`, `gfm_spec_lf`, `rd_msp`, `ahm_air_analysis2` | 1, 2 |
| 5 | HMPD analysis, `phase_rpspd`, synthesis (`sin_synthesis_ola`, `hm_synthesis4`, `hmpd_synthesis`) | 4 |
| 6 | `formant_CGDZP`, `getVowelSpace`, `modified_group_delay_feature`, `complex_cepstrum`, `drugmanunwrapping`, `fcht`, `fchtgram`, `maximum_voiced_frequency`, EGG (`peakdet`, `decom`, `oq_egg`) | 1 |
| 7 | End-to-end pipeline, profiling, optimisation, documentation | 2-6 |
| 8 | `feature_extraction/filterbanks` | 1 |

Phase 6 can run alongside 3-5. Phases 3, 4 and 6 split well across parallel agents once phase 1 is frozen.

Per function: generate fixture with intermediates, write failing test, port, pass, benchmark, commit.

## 8. Testing

**Audio.** Source: `system.file("samples", package = "superassp")` and `howtos/*.wav`. Decode once to mono WAV; MATLAB and R read the identical file.
- The `sustained/a*` files look like one 4.04 s vowel in several formats (verify). Use `a1.wav` plus the 24 and 32 bit versions; lossy ones only after decoding to WAV.
- `sentences/addf8.nsp` (8 kHz) and the four howto files (16, 22.05, 32, 44.1 kHz) add rate and content variety.
- This is thin, so add synthetic cases: pulse train, LF-model vowel, white noise, silence, signal under 100 ms, DC offset, clipping.

**Fixtures.** `make_fixtures.m` writes raw little-endian arrays plus a JSON manifest (shape, type, MATLAB version, source hash). No `.mat` reader dependency, no JVM. Fixtures are committed if small (target under 50 MB); otherwise regenerated locally.

**Levels.** Primitive, then function (with intermediates so the first divergence is locatable), then pipeline (every feature column).

**Initial tolerances** (tighten or justify per case):

| Output | Criterion |
|---|---|
| Lengths, indices, GCIs, VUV, integer F0 | exact |
| Primitives, filter outputs | relative 1e-10 |
| Frame features, network posteriors | relative 1e-8 with absolute floor 1e-10 |
| Spectra, envelopes | 1e-6 dB, ignoring bins below -200 dB |
| Phases | circular difference 1e-8 where magnitude is significant |
| `Rd` (optimiser) | 1e-6 |
| Randomised paths | as above with injected noise |
| NaN/Inf | same positions |

Any exception is recorded in the test with the reason.

**Performance.** Same machine, same files, single thread, MATLAB `tic/toc` after warm-up versus `bench::mark`. Likely hot spots (to confirm by profiling): `sin_analysis`, `rd_msp`, true envelope, `se_vq`, VAD features. Parity first; optimise only measured hot spots while fixtures stay green.

## 9. Risks

| Risk | Response |
|---|---|
| MATLAB stays unusable | Blocks phase 0. Without it only the old `superassp` golden file exists |
| Missing toolbox licence (Signal, Statistics, Deep Learning) | Check in phase 0; use Octave only as a flagged weaker reference |
| Filter design or `resample` mismatch | Match coefficients first; last resort is tabulated coefficients for supported rates |
| Network objects will not load in R2025b | Convert in MATLAB, or recover weights from the struct form |
| Threshold decisions flip on tiny differences | Compare intermediates; document the individual frame |
| Unlicensed files | Ask maintainers or leave out |

## 10. Decisions for the owner

1. Approach A, B or C? (recommended: A)
2. Scope: phases 0-7, filterbanks optional. Drop anything, e.g. EGG or synthesis?
3. Package name and GPL (>= 3) acceptable?
4. Reproduce MATLAB bugs by default? (recommended: yes)

## Left to the builder

File-level C++ design, fixture manifest details, optimisation techniques.

After approval: break phase 0 and phase 1 into a task-level implementation plan; plan later phases as each predecessor lands.

## Results of phases 0 and 1

- Package `rpkg/` (`covarepr`): MATLAB fixture harness, canonical audio, networks, primitive layer.
- Baseline timings: `rpkg/tools/matlab/reports/baseline.csv`.
- Looser than default, with reason in the test: LPC coefficients at order 20 and above; roots.
- **Open decision:** high-order direct-form IIR designs match in coefficients (except the band-pass numerator of
  `ishi_creak_detection.m`: 2.8e-6 at 16 kHz, far worse above) but not in filtered
  output (table in `rpkg/QUIRKS.md`). Options: accept a per-design bound; tabulate MATLAB's
  `b`, `a` and initial states for supported rates (the recursion is already bit-exact); or both.
  Phase 2 uses two of these designs (`gci_sedreams`, `polarity_reskew`).
- Added beyond the plan: `buttord`, band-pass `butter`, the lowess path `smooth` takes on NaN data.
- 18 source files state no licence (`rpkg/LICENSES.md`).
- `R CMD check`: 0 errors, 3 warnings (fixture `.bin` files flagged as executables; no Rd files;
  `-ffp-contract=off` reported as a non-portable flag).

## Results of phase 2

- All eight functions ported. `polarity_reskew` meets parity; the others have continuous outputs
  above the 1e-10 bound.
- Full-length chain, 13 files: polarity, F0, voicing and GCIs exact. Largest differences
  (scaled to the signal): residual 4.2e-9, SRH value 1.6e-10, glottal flow 7e-11, except
  `syn_dc` 7e-5 (ill-conditioned: 1-ulp input noise moves it by a similar amount).
- Causes: MATLAB's FFT in `lpc`, its cosine and its FIR kernel cannot be reproduced bit for bit.
  `levinson` and the tabulated IIR filtering are bit-exact.
- Speed (`tools/matlab/reports/phase2.csv`): 1.0 to 2.3 times multithreaded MATLAB on pitch, GCI
  and IAIF, after dropping Armadillo's OpenMP, reusing `iaif_ola`'s high-pass and using raw
  pointers in the filter loop. All outputs bit-identical to the slower build.
- Owner approved (2026-12-05) per-output bounds just above the measured error for those values,
  listed exceptions for `syn_dc` and six forced-parameter GCI checks, discrete results otherwise
  exact (`tests/testthat/helper-bounds.R`).
- `R CMD check`: 1 error (the intentionally failing parity tests), 3 warnings (undocumented
  exports, including the `cvp_*_raw` internals; `-ffp-contract=off` flagged non-portable; fixture
  `.bin` files flagged as executables), 1 note (hidden files).
- Final review: no porting bug found behind the failing tests.
