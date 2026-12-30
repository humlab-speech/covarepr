# Developing covarepr

- Test, no MATLAB needed: `Rscript -e 'devtools::test()'`
  - `CVP_PARITY=core` (default) runs the committed core fixtures. `CVP_PARITY=full` also runs
    `tests/fixtures-local` (full-length/SVD); `all` adds the diagnostic rate matrix under
    `tests/fixtures-local/parity` (expected to fail until its bounds are decided). Every manifest has a tier
    (`tools/matlab/fx_meta.m`); old manifests count as core.
  - Rate sweep: `tools/matlab/run.sh fx_rate` writes 0.1 s speech/vowel cases at all tabulated
    rates (chain uses 0.25 s). 8/11.025 kHz are core; 16 kHz and above are diagnostic under
    `tests/fixtures-local/parity` until their bounds are approved.
  - Failure report, no bounds changed: `Rscript tools/parity/report.R full tools/reports/parity_rate_full.csv`;
    after the FFTW backend and the recorded IAIF high-pass taps the full diagnostic report is
    `tools/reports/parity_after.csv` / `parity_after.md` (544 rows, 0 over bound, 1 raw-GCI sample
    exception at 96 kHz with the final GCI list identical; 16-96 kHz fixtures stay local-only because the
    5.37 MB corpus exceeds the remaining fixture budget).
- Check: `R CMD build . && R CMD check --as-cran covarepr_*.tar.gz`
- CRAN fixture subset: `Rscript tools/select_cran_fixtures.R` (default one smallest case per group plus literal tests and `tools/cran_pins.txt`), `bash tools/test_cran_subset.sh` (prunes a copy and runs the suite with `CRAN_SUBSET`), and `bash tools/build_cran.sh` (5 MB tarball check; CI also asserts the size).
- Numerics release gate: `Rscript tools/numerics/make_wrapper_fixtures.R` (rebuilds core/local wrapper goldens from `../superassp-covarepr`), `Rscript tools/numerics/wrapper_cases.R tools/reports/numerics_after.csv` (full 178-row report; core wrapper cases are also checked by `test-wrapper-parity.R`).
- FFT/OpenMP benchmarks: install an optimized build, run `Rscript tools/bench/bench_numerics.R [out.csv]` and `Rscript tools/bench/bench_stages.R`; gate two tables manually with `Rscript tools/bench/compare.R before.csv after.csv [2]` (fails if any matched benchmark is more than 2x slower).
- Fixture corpus checks: `test-fixture-integrity.R` validates manifests, gzip sizes, references, generator provenance and the CRAN list; `QUIRKS.md` records measured remaining gaps.
- IAIF high-pass taps at the tabulated rates are MATLAB fixtures: `tools/matlab/run.sh fx_iaif_hpf`, then `Rscript tools/gen_iaif_hpf_table.R` to regenerate `src/iaif_hpf_tables.h`.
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
- C++ coverage: `tools/coverage.sh` (report: `tools/reports/coverage_cpp.txt`; 94.4% line coverage over non-vendored C++). `covr` cannot read Apple gcov output; R coverage is enforced by the contract/property tests instead.
- A new port stage adds: a truth metric in `tools/eval/metrics.R` + a row in `run_eval.R`, a stage in both
  `bench_svd` scripts, and `fx_*` groups that run under `CVP_SVD=1`.

## Adding a family (parallel work)
No shared file is edited when a family is added:
- C++: `src/alg_<fn>.cpp`, a family header `src/alg_<family>.h` (include `alg_core.h` for `max_abs`), bindings in `src/bind_<family>.cpp`.
- R: `R/<family>.R`. Generated: `RcppExports.*`, `NAMESPACE`, `man/` (regenerate after merging, never hand-merge).
- Tests: `tests/testthat/helper-bounds-<family>.R` defining `parity_bounds_<family>` and `parity_exceptions_<family>`.
- `QUIRKS.md`: append a section per family.
