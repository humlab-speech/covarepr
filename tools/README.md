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
