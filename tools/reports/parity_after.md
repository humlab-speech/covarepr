# High-rate parity after the FFTW backend (2026-12-30)

Command: `Rscript tools/parity/report.R all tools/reports/parity_after.csv` (544 rows, 90 over bound,
1 exact-output difference, 0 R errors).

## Classification

| group | over bound | rates (Hz) | interpretation |
|---|---:|---|---|
| iaif_gci | 34 | 16k, 32k, 48k, 96k | ill-conditioned LPC/filter chain (`gd`, `a`, `g`, `ag`); known QUIRKS "Linear prediction" gap |
| iaif_ola | 21 | 16k–96k | inherits the same IAIF/LPC noise |
| iaif | 20 | 16k–96k | inherits the same IAIF/LPC noise |
| chain | 13 | 16k–96k | inherits IAIF/glottal chain; one exact-output diff is `gci_raw` at 96 kHz (2 of the GCI samples; conditioning gate) |
| gci_sedreams | 2 | 16k, 22.05k | `MeanBasedSignal` (`mbs`) through the filter/FFT conditioning gap |

All 90 over-bound rows are in the local diagnostic tier (`tests/fixtures-local/parity`, rates 16–96 kHz).
All committed core rate cases (8 kHz and 11.025 kHz) pass their bounds. The failures are the
known ill-conditioned LPC/filter amplification described in `QUIRKS.md` (the condition gate accepts
ill-conditioned frames structurally), not new port bugs.

## Decision

- Keep 16–96 kHz as the local diagnostic tier (`CVP_PARITY=all`), not a committed core fixture subset:
  the smallest case per procedure does not remove the conditioning failure, and the committed
  fixture budget is reserved for reproducible core cases.
- Pre-release command: `CVP_PARITY=all Rscript -e 'devtools::test()'` (or the report above). Missing
  local fixtures skip with an explicit message; the committed suite never depends on them.
- Revisit after any future LPC/filter numerics work (Task 10 of the numerics plan); remove this
  report's classification only with a fresh measurement.
