# covarepr

C++/Rcpp port of [COVAREP](https://github.com/covarep/covarep), verified against its MATLAB code.
Goal: full numerical parity, including documented MATLAB behaviour (`QUIRKS.md`).

State: MATLAB fixture harness and primitive layer. No COVAREP algorithm is ported yet.
Filtering with the tabulated IIR designs is bit-exact; other rates and cut-offs are computed and
are not exact where ill-conditioned (`QUIRKS.md`).

- Reference MATLAB sources: COVAREP commit `5a2be5d`, expected at `../covarep` (or `COVAREP_DIR`).
- Test (no MATLAB needed): `Rscript -e 'devtools::test()'`
- Regenerate fixtures: `tools/matlab/run.sh <script>`
- Design and plans: `docs/superpowers/` (written when the package lived in `rpkg/` of a COVAREP checkout).

Licence: GPL (>= 3). See `LICENSES.md` for the status of the ported sources.
