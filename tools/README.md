# Developing covarepr

- Test, no MATLAB needed: `Rscript -e 'devtools::test()'`
- Check: `R CMD build . && R CMD check --as-cran covarepr_*.tar.gz`
- Help pages and NAMESPACE are generated from `R/`: `Rscript -e 'roxygen2::roxygenise()'`
- Reference MATLAB sources: COVAREP commit `5a2be5d`, expected at `../covarep` (or `COVAREP_DIR`).
  Regenerate fixtures with `tools/matlab/run.sh <script>`; `CVP_FULL=1` writes full-length sets to
  `tests/fixtures-local` (not committed).
- Timing against MATLAB: `Rscript tools/bench.R`
- Parity bounds: `tests/testthat/helper-bounds.R`. Known MATLAB behaviour: `../QUIRKS.md`.
- Every C++ file must reach `src/cvp_fp.h` before other headers (no fused multiply-add).
- Design and plans: `../docs/superpowers/` (written when the package lived in `rpkg/` of a COVAREP
  checkout).

## Ground truth, parity on SVD excerpts, benchmarks
Excerpts come from the Saarbruecken Voice Database (50 kHz stereo FLAC: speech, EGG). They are clinical data
and stay out of git (`tests/fixtures-local/`); tests skip when they are absent.
- Prepare: `Rscript tools/eval/prep_svd.R` (list in `tools/eval/svd_excerpts.csv`, `SVD_SIGNALS` = FLAC root).
- MATLAB parity fixtures on them (needs MATLAB): `CVP_SVD=1 tools/matlab/run.sh fx_phase2 3000`; the usual
  `devtools::test()` then includes them. 50 kHz has no tabulated filters: its bounds are the entries (approved 2026-12-07)
  in `tests/testthat/helper-bounds.R`.
- Accuracy against the EGG: `Rscript tools/eval/run_eval.R` -> `tools/reports/truth_svd.csv`
  (GCI identification/miss/false alarm/accuracy, F0 gross and fine error, voicing error, speech-EGG lag).
  `tests/testthat/test-truth-svd.R` holds loose floors.
- Timing: `tools/matlab/run.sh bench_svd 3000` (MATLAB, `reports/baseline_svd.csv`), then
  `R CMD INSTALL --library=<lib> . && R_LIBS=<lib> Rscript tools/bench/bench_svd.R` -> `tools/reports/bench_svd.csv`.
- C++ coverage: `tools/coverage.sh`.
- A new port stage adds: a truth metric in `tools/eval/metrics.R` + a row in `run_eval.R`, a stage in both
  `bench_svd` scripts, and `fx_*` groups that run under `CVP_SVD=1`.

## Adding a family (parallel work)
No shared file is edited when a family is added:
- C++: `src/alg_<fn>.cpp`, a family header `src/alg_<family>.h` (include `alg_core.h` for `max_abs`), bindings in `src/bind_<family>.cpp`.
- R: `R/<family>.R`. Generated: `RcppExports.*`, `NAMESPACE`, `man/` (regenerate after merging, never hand-merge).
- Tests: `tests/testthat/helper-bounds-<family>.R` defining `parity_bounds_<family>` and `parity_exceptions_<family>`.
- `QUIRKS.md`: append a section per family.
