# covarepr

C++/Rcpp port of [COVAREP](https://github.com/covarep/covarep), verified against its MATLAB code.
Goal: full numerical parity, including documented MATLAB behaviour (`QUIRKS.md`).

State: primitives, and phase 2 ported: `lpcresidual`, `maxlpresidual`, `polarity_reskew`,
`pitch_srh`, `gci_sedreams`, `iaif`, `iaif_gci`, `iaif_ola`. Discrete results of the pipeline
(polarity, F0, voicing, GCIs) match MATLAB exactly on the test files; continuous values that cannot
meet the 1e-10 bound are held to per-output bounds (`tests/testthat/helper-bounds.R`, `QUIRKS.md`).
Filtering with the tabulated IIR designs is bit-exact; other rates and cut-offs are computed and
are not exact where ill-conditioned (`QUIRKS.md`).

- Reference MATLAB sources: COVAREP commit `5a2be5d`, expected at `../covarep` (or `COVAREP_DIR`).
- Test (no MATLAB needed): `Rscript -e 'devtools::test()'`
- Regenerate fixtures: `tools/matlab/run.sh <script>`
- Design and plans: `docs/superpowers/` (written when the package lived in `rpkg/` of a COVAREP checkout).

Licence: GPL (>= 3). See `LICENSES.md` for the status of the ported sources.
