# High-rate parity after the FFTW backend and IAIF high-pass taps (2026-12-30)

Command: `Rscript tools/parity/report.R all tools/reports/parity_after.csv` (544 rows, 0 over bound,
1 exact-output difference, 0 R errors).

## Result

All previously over-bound rows at 16–96 kHz now meet their fixed bounds after recording the MATLAB
IAIF high-pass FIR taps at the tabulated rates (`tests/fixtures/iaif_hpf`,
`tools/gen_iaif_hpf_table.R`, `src/iaif_hpf_tables.h`). The remaining exact-output difference is one
sample of `chain` `rate_chain_speech_96000` `gci_raw` (1 of 35); it is listed as a GCI exception
because the final VUV-filtered GCI list is identical.

## Tier policy

- The full 16–96 kHz rate corpus remains local (`tests/fixtures-local/parity`, 5.37 MB) because the
  committed fixture budget is 50 MB and 47.65 MB is already used; the committed core 8/11.025 kHz
  cases continue to run in CI.
- The condition gate in `tests/testthat/helper-condition.R` remains for ill-conditioned frames and
  sampling rates outside the tabulated table.
- Pre-release command: `CVP_PARITY=all Rscript -e 'devtools::test()'` (or the report above).
