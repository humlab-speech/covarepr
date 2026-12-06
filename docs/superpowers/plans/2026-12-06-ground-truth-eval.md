# Ground-truth evaluation and benchmarks Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans. Steps use checkbox syntax. After each task: summarize, then commit.

**Goal:** EGG-based ground-truth accuracy tables, MATLAB parity on SVD excerpts, `bench::mark` benchmarks and wider coverage for covarepr.

**Architecture:** `tools/eval/` harness is the source of truth; thin testthat files run it on git-ignored local excerpts and skip when absent. MATLAB-dependent artefacts are made first (Tasks 1-3) while the external volume is mounted.

**Tech Stack:** R, testthat 3, bench, covr, av, MATLAB R2025b (`tools/matlab/run.sh`).

**Spec:** `docs/superpowers/specs/2026-12-06-ground-truth-eval-design.md`

## Global Constraints
- SVD audio, EGG, and derived references stay under `tests/fixtures-local/` (git-ignored). Committed: scripts, tests, small CSV reports.
- Every C++ file reaches `src/cvp_fp.h` first (no FMA). No `src/` changes unless a test exposes a bug.
- Parity bounds only via `tests/testthat/helper-bounds.R`; do not raise one without asking.
- Tests skip (not fail) when `tests/fixtures-local/svd/` is absent.
- Excerpt bundle format = `fx_save.m` format (gz float64 + manifest.json), read by `covarepr:::.read_case`.

## Review Focus
- EGG channel clipped/flat/inverted in an excerpt: reference must report polarity of EGG and refuse a flat channel.
- Unvoiced/silent stretches: truth F0 = NA there; metrics must not count them as F0 errors.
- Speech/EGG delay (acoustic travel ~0.3-1 ms): metrics estimate and remove a constant lag, reported.
- 50 kHz (non-tabulated) emits the parity warning: tests must expect it, not fail on it.
- MATLAB errors on an excerpt: fixture records `fn = "error"`, R must also error.

---

### Task 1: SVD excerpt bundles (volume needed)
**Files:** Create `tools/eval/prep_svd.R`, `tools/eval/svd_excerpts.csv` (id,file,start_s,len_s,group,note); Output `tests/fixtures-local/svd/<id>/{x,egg,fs}` + manifest.
**Interfaces:** Produces bundles `x` (speech, ch1), `egg` (ch2), `fs` (50000) per id; `tools/eval/svd_excerpts.csv` read by later tasks.
- [ ] Decode candidate FLACs with `av`; print RMS, EGG range, fraction of EGG periods detectable, to pick one sustained vowel and one sentence (one healthy, one pathological: use `signals/manifest.json` condition names; a healthy control is the SVD "normal" class if present on the volume, else the mildest condition).
- [ ] Write the CSV, run `Rscript tools/eval/prep_svd.R`, check bundles round-trip with `.read_case`.
- [ ] Commit script + CSV.

### Task 2: MATLAB parity fixtures on the excerpts (volume needed)
**Files:** Create `tools/matlab/fx_svd.m`; Output `tests/fixtures-local/svd_parity/<group>/<id>__<rate>`.
**Interfaces:** Consumes Task 1 bundles; produces per id at 50 kHz and at 16 kHz (`resample(x,16000,50000)`, saved as input): polarity, pitch_srh, gci_sedreams, iaif_gci, iaif_ola, lpcresidual, maxlpresidual, chain, same field names as `fx_chain.m`/`fx_pitch_srh.m`.
- [ ] Write `fx_svd.m` reusing `fx_save` and the chain code of `fx_chain.m`; record errors as `fn="error"`.
- [ ] `tools/matlab/run.sh fx_svd 1800`; list the produced cases.
- [ ] Commit script.

### Task 3: MATLAB timing baseline (volume needed)
**Files:** Create `tools/matlab/bench_svd.m`; Output `tools/matlab/reports/baseline_svd.csv` (function,id,rate,seconds,error,matlab,cpu,threads).
- [ ] Time pitch_srh, gci_sedreams, iaif_gci, polarity_reskew, lpcresidual, maxlpresidual, iaif_ola: median of 5 after warm-up, lengths 1/2/5 s (cut from excerpt, looped if shorter), rates 8/16/44.1/50 kHz.
- [ ] Run, commit script + CSV.

### Task 4: SVD parity tests
**Files:** Create `tests/testthat/test-svd-parity.R`.
- [ ] Test: for each local `svd_parity` case, R output equals fixture under `expect_parity`/`expect_bound` (new bound names added to `helper-bounds.R` only with measured values, reported to the user); 50 kHz expects the parity warning.
- [ ] Run; any divergence beyond bounds is reported, not hidden. Commit.

### Task 5: EGG reference and metrics
**Files:** Create `tools/eval/egg_reference.R`, `tools/eval/metrics.R`, `tests/testthat/test-eval-metrics.R`.
**Interfaces:** `egg_reference(egg, fs, f0min = 50, f0max = 500) -> list(gci, f0, voiced, egg_polarity, lag)`; `gci_metrics(est, ref, f0_ref, tol = 0.00025) -> list(idr, miss, fa, ida_sd, ida_mean)`; `f0_errors(est_f0, est_t, ref_f0, ref_t) -> list(gross, fine_sd, n)`.
- [ ] Tests on synthetic truth: perfect estimate gives idr 1, miss 0, fa 0; one dropped GCI per 10 gives miss 0.1; an extra GCI per cycle gives fa; constant 0.5 ms shift is recovered as `lag`; flat EGG errors.
- [ ] Implement (band-pass EGG, differentiate, peaks of dEGG; Drugman et al. 2012 definitions). Commit.

### Task 6: Eval harness and truth tests
**Files:** Create `tools/eval/run_eval.R`, `tests/testthat/test-truth-svd.R`; Output `tools/reports/truth_svd.csv`.
- [ ] `run_eval.R`: per excerpt run polarity, pitch, GCI; write one row per metric.
- [ ] Test: loose thresholds set from the first measured run (record numbers in the commit message); skip when absent.
- [ ] Commit.

### Task 7: Benchmarks with `bench`
**Files:** Create `tools/bench/bench_svd.R`; Output `tools/reports/bench_svd.csv`.
- [ ] `bench::mark` per stage over length x rate grid, columns median, itr/sec, mem_alloc, plus MATLAB seconds and ratio from `baseline_svd.csv`; `check = FALSE`, iterations >= 10; install a release build first (not `load_all`).
- [ ] Commit script + CSV.

### Task 8: Coverage gaps
**Files:** Create tests as needed in `tests/testthat/`.
- [ ] `MAKEFLAGS=-j1`, `covr::package_coverage(type = "tests")` on a scratch copy; list files/lines below 100 %.
- [ ] Add tests for the R-level and C++ branches that are reachable (invariants: polarity flip, determinism, length/rate); note unreachable ones.
- [ ] Commit with before/after percentage.

### Task 9: Phase 7 hook and notes
**Files:** Modify `tools/README.md`, `QUIRKS.md` if findings.
- [ ] Document how each new port stage adds a truth metric and a benchmark row; record findings from Tasks 4-8. Commit.
