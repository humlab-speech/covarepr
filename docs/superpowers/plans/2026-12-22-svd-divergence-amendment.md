# Amendment plan: decision divergences on the SVD corpus (E2 follow-up)

Date 2026-12-22. Repos: `covarepr` (package) and `algobench` (assessment; manuscript in
`writeups/covarepr_softwarex`).

## Context

E2 (algobench: 3,269 Saarbruecken Voice Database recordings at 50 kHz, covarepr given MATLAB's polarity,
pitch track and GCIs) found:

- GCI: 145 of the 160 differing files still differ. The 15 that drop out are the polarity flips.
- Creak: the same 173 files differ either way, and none of them has a polarity flip.
- VQ: files with unpaired events go from 38 to 0.

So the divergence sits inside three stages: `polarity_reskew` (15 files), `gci_sedreams` (145) and
`detect_creaky_voice` (173). The VQ event differences are fully inherited from the GCIs.

**Port review.** The tail of covarepr's `gci_sedreams` (extrema pairing, `RatioGCI` median, search windows,
argmax) matches `gci_sedreams.m` line by line. No logic bug shows. The candidate causes are numeric, and
QUIRKS.md already describes each of them:

| id | cause | stages | fixable |
|---|---|---|---|
| C1 | 50 kHz is not in `src/iir_tables.h`, so the 480/500 Hz (polarity) and 30/50 Hz (SEDREAMS) elliptic high-passes are computed. Coefficients and the `filtfilt` initial state differ from MATLAB's (computed-design error at 44.1 kHz: 2e-3 and 1e-5 of the peak). | polarity, GCI | yes: tabulate 50 kHz |
| C2 | MATLAB's `filtfilt` switches to a piecewise algorithm from 10000 samples. Its `filter` final state differs from DF2T in the last bits, and QUIRKS records it as not reproducible. SVD files are far above 10000 samples at 50 kHz (0.2 s), and most are above it at 16 kHz. | creak (Ishi band-pass), polarity, GCI | no; quantify |
| C3 | LPC order `fs/1000 + 2` = 52 amplifies the FFT autocorrelation gap | polarity, GCI, VQ values | no; documented |
| C4 | Mean-based signal: MATLAB's cosine and blocked SIMD FIR (9e-6 at 44.1 kHz) | GCI | no; documented |
| C5 | The 50 to 16 kHz resample for creak was not pinned in E2 (`cvp_resample` has a 1e-10 bound, and 50k to 16k has no fixture) | creak | test if needed |

**Amplifiers.** SEDREAMS's `RatioGCI` is a global median. When it moves, `round((ratio ± 0.35) * span)`
shifts every search window, so a whole file's GCIs can move. That would plausibly explain the minimum IDR of
69 %. In creak, the amplifiers are the `pp > 0.3` threshold after `medfilt1` and Ishi's IFP and power-peak
picks.

**Decisions (owner, 2026-12-22).**
1. Rerun the paper's main R run for polarity, GCI and VQ with the amended covarepr. The headline numbers
   describe the amended release.
2. Replace E3 (48 kHz resample of 290 files) with E3′: the same 50 kHz signals, all files, before and after
   tabulation. This removes the resampling confound and covers the files E3 never checked.
3. Run two MATLAB-vs-MATLAB controls on all files: E4 (`filtfilt` forced to its single-sequence path) and
   E5 (1-ulp input perturbation).

## Track A: covarepr

**A1. Tabulate the 50 kHz designs.**
- `tools/matlab/fx_iir.m`: add `50000` to the rate vector (line 3).
- `tools/matlab/run.sh fx_iir` writes `tests/fixtures/iir/{sedreams,polarity,ccep,ishi,mbs,hmpd20,hmpd50,hmpd100,hmpd300}_50000`.
- The script rewrites every rate. `git status tests/fixtures/iir` must show only the new `*_50000` directories.
  Revert rewritten older cases with `git checkout -- <paths>`: gzip headers may change, values must not.
- `Rscript tools/gen_iir_tables.R` regenerates `src/iir_tables.h`. Its `git diff` should only add `*_50000`
  arrays and rows.
- Lookup (`find_design`, `src/prim_iir.cpp`) matches `n`, `Rp`, `Rs` and `Wn` to 1e-12. The existing test
  "orders, cut-offs and denominators match MATLAB" confirms that ellipord and buttord give MATLAB's `n` and
  `Wn` at 50 kHz.

**A2. Tests.**
- Two existing tests in `tests/testthat/test-prim-iir.R` cover the new cases automatically: "tabulated
  designs return MATLAB's coefficients" and "designs with a recorded MATLAB initial state are bit-exact on
  two signals". Add each `*_50000` case that passes to `bit_exact`.
- Add one check that 50 kHz no longer warns, using a synthetic vowel:
  `expect_no_warning(cvp_polarity_reskew(x, 50000))` and `expect_no_warning(cvp_gci_sedreams(x, 50000, f0, 1))`
  (`test-alg-polarity_reskew.R`, `test-alg-gci_sedreams.R`).
- `test-fixture-budget.R` must still pass (about 0.7 MB added).

**A3. Docs** (after the Track B numbers exist).
- `NEWS.md` (0.2.1): the 50 kHz designs are tabulated, polarity and GCI at 50 kHz use MATLAB's coefficients
  and initial states, and 50 kHz gives no parity warning.
- `QUIRKS.md`: add 50 kHz to the rate list under "Parity approach". Add corpus counts to the section "`filtfilt`
  is a different algorithm from 10000 samples" (E4), and to "`gci_sedreams`: parity gap" (E3′, E5).
- Roxygen in `R/vq.R` (`cvp_detect_creaky_voice`) and `R/source.R` (`cvp_gci_sedreams`,
  `cvp_polarity_reskew`), only for the stages where E4 shows an effect. One sentence each: signals of 10000
  samples or more are filtered the way MATLAB filters shorter ones, so decisions can differ from MATLAB's on
  some recordings (QUIRKS.md).
- `vignettes/articles/fidelity-performance.Rmd`: one bullet under "Limits" with the corpus counts.
- `DESCRIPTION`: version 0.2.1.

## Track B: algobench

**B1. Runner modes.** These go in `matlab/covarep/process_all.m`. They are MATLAB only, need a separate
results root, and are added to the existing guard and to `run_mode`.
- `COVAREP_FILTFILT=cat`: before the file loop, copy MATLAB's own `filtfilt.m` (`which('filtfilt')`) into a
  temp directory. In the copy, replace the length test that selects the piecewise path so that the
  concatenated path is always taken (find the exact text with `type filtfilt`, and assert exactly one
  replacement). Call `addpath` on the copy and `rmpath` on cleanup. Nothing from MathWorks is committed; this
  is the same pattern as covarepr's `tools/matlab/fx_creak.m`. Self-check before the loop:
  (a) below 10000 samples the copy is `isequal` to the built-in for the five COVAREP designs at 50 and 16 kHz;
  (b) on 20000 samples through the 16 kHz Ishi band-pass the copy differs from the built-in, which shows the
  path switched. Error if either check fails.
- `COVAREP_PERTURB=ulp`: after `read_ch0`, run `rng(1,'twister'); x0 = x0 .* (1 + eps*sign(randn(size(x0))));`
  (relative change 2^-52, random sign, the same seed for every file).
- `R/covarep/run.R`: stop if either variable is set, the mirror of `process_all.m` stopping on `COVAREP_PIN`.
- `scripts/test_covarep_modes.sh`: add one-file cases for both modes (run succeeds, mode string recorded, the
  ulp output exists).

**B2. Runs**, in order. Never run MATLAB and R at once; use `COVAREP_NRUNS=1`.
1. Install the amended covarepr (`R CMD INSTALL`) and record its sha.
2. E3′ and the new main numbers: `ALGOBENCH_RESULTS=$PWD/results/Darwin-arm64_tab50 COVAREP_STAGES=polarity,gci,vq COVAREP_NRUNS=1 Rscript R/covarep/run.R`.
   This is normal mode into a new root, which keeps the runbook rule of never writing into
   `results/Darwin-arm64`. Timings stay from the original warm run, because the table lookup only replaces the
   design computation. Check that one file's polarity timing is unchanged before and after.
3. E2 on the amended build: `ALGOBENCH_RESULTS=$PWD/results/Darwin-arm64_pinned_tab50 COVAREP_PIN=$PWD/results/Darwin-arm64 COVAREP_STAGES=gci,vq,creak Rscript R/covarep/run.R`.
4. E4: `ALGOBENCH_RESULTS=$PWD/results/Darwin-arm64_cat COVAREP_FILTFILT=cat COVAREP_STAGES=polarity,gci,vq,creak COVAREP_NRUNS=1 bash matlab/covarep/run.sh`.
5. E5: the same as E4, with root `_ulp` and `COVAREP_PERTURB=ulp`.

**B3. Comparisons.** Use `scripts/fidelity_frames.R <ref> <cmp> <label> <stages>`, and first check that it
accepts a MATLAB root as `cmp`.

| label | ref | cmp | answers |
|---|---|---|---|
| tab50 | M | R amended | main numbers; against the old warm run = E3′ before/after |
| pinned_tab50 | M | R amended, pinned | E2 on the amended build |
| cat_self | M | M cat | how often MATLAB's two `filtfilt` paths disagree |
| cat_port | M cat | R amended | port against MATLAB's single-sequence path |
| ulp_self | M | M ulp | MATLAB's own sensitivity to 1 ulp |

Per stage, build the divergent-file sets D_port (tab50), D_cat, D_ulp and D_resid (cat_port). Report
|D_port|, |D_port ∩ D_cat|, |D_resid| and |D_resid ∖ D_ulp|, with one small function in `build_manuscript.R`.

**B4. Attribution**, only for files in D_resid ∖ D_ulp.
- Creak: pin x16. MATLAB writes its resampled x16 (float64) for these files, R runs `cvp_detect_creaky_voice`
  on it, and the result is compared with M cat. This isolates C5.
- GCI: MATLAB writes `gci_sedreams`'s `MeanBasedSignal` and `res` (2nd and 3rd outputs) under cat. An R
  tail of about 30 lines evaluates (M mbs, R res) and (R mbs, M res) and prints `RatioGCI` for each side. Its
  self-check: on covarepr's own mbs and res it must return `cvp_gci_sedreams`'s gci exactly. If res drives
  the change, the cause is C3; if mbs drives it, C4; both get documented. If neither, it is a real bug: run
  systematic debugging on that file, fix covarepr, and add a fixture.
- Polarity: compute the margin `skew(res2) - skew(res)` for the remaining flips.

**B5. Manuscript** (`writeups/covarepr_softwarex`).
- Take the main R numbers for polarity, GCI and VQ from tab50. The old warm run becomes the condition
  "computed 50 kHz designs (covarepr 0.2.0)".
- Replace the E3 paragraphs (`manuscript.tex`, `supplement.tex`) with E3′, and add E4 and E5 paragraphs.
  Fill the `\tbc` placeholders using the rules below. Add new macros to `tables/numbers.tex`, and rows to
  `tbl_s_gci` for tab50, pinned, cat_self and ulp_self.
- Fix now: E2 pinned polarity, pitch and GCIs, but not the 16 kHz resampled input. "Not inherited" for creak
  therefore holds only for those upstream stages, until E4 or B4 settles it.
- Report VQ values under pinning, not only events, against the VQ values of ulp_self.
- `OPERATOR_RUNS.md`: drop E3 and add the B2 steps. Update `test_build.R`.

## Interpretation rules

- Creak: if D_resid is (near) empty, the divergence is MATLAB's piecewise `filtfilt`. Write "MATLAB's own two
  `filtfilt` paths disagree on |D_cat| files". Otherwise go to B4 (creak).
- GCI and polarity: |D_port| after tabulation, against 160 and 15, is the effect of C1. If D_resid ⊆ D_ulp,
  the remaining divergence is within MATLAB's own last-bit sensitivity. Files in D_resid ∖ D_ulp go to B4.
- Make no claim without a count, and name no cause without a run that removes it.

## Verification

- covarepr: run the full test suite (`Rscript -e 'devtools::test()'`), including `test-prim-iir` and the
  fixture budget. `git diff --stat src/iir_tables.h` shows only additions. Run `R CMD check` before tagging
  0.2.1.
- algobench: the cat self-check passes, and `test_covarep_modes.sh` reports 0 failures. Each new root holds
  3,271 JSON files per stage, and `scripts/assess.R` runs on each root. `build_manuscript.R` and
  `test_build.R` pass, and the manuscript compiles with no `\tbc` left for E2 to E5.

## Order

A1 → A2 → B1 → B2 steps 1–3 (R) → B2 steps 4–5 (MATLAB) → B3 → B4 if needed → A3 and B5.
