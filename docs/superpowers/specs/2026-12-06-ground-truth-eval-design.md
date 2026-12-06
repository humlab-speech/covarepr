# Ground-truth evaluation and benchmarks (design)

## Intent
Evidence for a paper that covarepr is correct and fast, beyond parity with MATLAB COVAREP. Channel 2 of the
Saarbruecken Voice Database (SVD) recordings is EGG, which gives true glottal closure instants (GCI) and F0.
Applies to every later port stage (phase 7 on): each new algorithm gets truth metrics and benchmarks.

## Goals
- Reproducible tables: GCI identification rate, miss rate, false-alarm rate, identification accuracy (ms);
  F0 gross and fine error; polarity accuracy. Written as CSV.
- `bench::mark` benchmarks over signal length and sampling rate (resampled from the 50 kHz source), with a
  MATLAB column where `tools/matlab/reports/baseline.csv` has one.
- Regression protection: thin testthat checks with loose thresholds on local excerpts.
- Wider unit coverage: measured with `covr` (R and C++), gaps filled, invariants added (polarity flip,
  determinism, length and rate behaviour).

## Stage 0: do first, while the external volume (MATLAB R2025b) is mounted
Everything that needs MATLAB or the volume is produced up front and cached locally, so later stages run offline.
1. Pick the excerpts and write `tests/fixtures-local/svd/manifest.json` (id, file, start, length), then decode
   FLAC to the local bundle format (speech + EGG).
2. MATLAB parity fixtures for the chosen excerpts at 50 kHz and at 16 kHz: `polarity_reskew`, `pitch_srh`,
   `gci_sedreams`, `iaif_gci`, `iaif_ola`, `lpcresidual`, `maxlpresidual`, the chain (new `tools/matlab/fx_svd.m`,
   run through `tools/matlab/run.sh`; full-length via `CVP_FULL=1`). Parity tests then run offline.
3. MATLAB timing baseline for the same excerpts: lengths 1/2/5 s, rates 8/16/44.1/50 kHz, per stage, median of 5
   after a warm-up (`tools/matlab/bench_svd.m`, appended to `tools/matlab/reports/baseline.csv`). Record the MATLAB
   version, CPU and `maxNumCompThreads` in the report.
4. Run `tools/matlab/check_quirks.m`-style probes on the SVD excerpts: log every MATLAB error or warning.
5. Optionally copy the 2 source FLAC/WAV files and the SVD licence text next to the fixtures for provenance.
6. Anything the later phase 7 port will need and that MATLAB must produce (fixtures for the next algorithms on the
   same excerpts) is listed in the plan as "generate now" if cheap.

## Non-goals
- Committing SVD audio (clinical database, licence unclear).
- Evaluating the whole 3271-file set. Start with 2 recordings, scale later by editing a manifest.

## Approach (chosen: hybrid)
`tools/eval/` holds the harness and is the source of truth. `tests/testthat/test-truth-*.R` run it on local
excerpts and skip when they are absent. Benchmarks live in `tools/bench/` and write CSV to `tools/reports/`.

## Parts
1. `tools/eval/egg_reference.R`: EGG to truth. Band-pass EGG, differentiate, pick dEGG peaks as GCI, derive F0
   from the period. Output cached next to the excerpts (git-ignored).
2. `tools/eval/metrics.R`: standard GCI metrics (Drugman et al. 2012 definitions) and F0 errors. Unit-tested on
   synthetic truth.
3. `tools/eval/run_eval.R`: per recording, runs polarity, pitch, GCI, writes CSV.
4. Excerpt prep: decode FLAC with `av`, keep ch1 and ch2, store under `tests/fixtures-local/svd/`.
5. Benchmarks: `bench::mark` per stage, lengths 1/2/5 s, rates 8/16/44.1/50 kHz; report median, `itr/sec`, memory.
6. Coverage: `covr` run (`MAKEFLAGS=-j1`), list of gaps, tests added.

## Calls made by me
- Excerpts: one sustained vowel, one sentence; one healthy, one pathological, picked after checking the EGG is clean.
- GCI match window follows the literature (identification within the larynx cycle, accuracy within +-0.25 ms).
- Stage 0 comes first because the volume may unmount; its outputs are git-ignored local caches, except the small
  baseline CSV and fixture scripts, which are committed.
- 50 kHz input also exercises the non-tabulated-rate warning path; noted in the results.

## Left to the builder
Exact thresholds, EGG filter settings, file naming.
