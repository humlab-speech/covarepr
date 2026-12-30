# Numerics parity after the backend swap (2026-12-30)

`Rscript tools/numerics/wrapper_cases.R tools/reports/numerics_after.csv` on an isolated build of the branch
(MATLAB R2025b arm64 goldens). A row passes (`ok_default_tol`) when every entry satisfies |d| <= 1e-10*|e| + 1e-12
(core rows: the same bound against the output's peak, see the script header).
Re-run at fd6d5f8 (MATLAB's IAIF high-pass taps recorded at the tabulated rates): 178 of 178 rows pass and 141 are
exactly zero. The tables below, up to "Remaining FALSE row", are the run at cde0b2b (177 of 178, 137 exactly zero);
the only row that changed is a1_win_44k_16 (H1H2, HRF, NAQ, PSP, iaif_gci_g now 0 to 1.5e-16).

| run | rows | FALSE | exactly zero |
|---|---:|---:|---:|
| before (`numerics_before.csv`, platform FFT and libm) | 178 | 28 | 45 |
| vendored FFTW 3.3.8, fdlibm 5.3, MATLAB `sum` order (HEAD d06ca84) | 178 | 21 | 73 |
| + filter order, firls/mldivide, besseli/kaiser, upfirdn order (this report) | 178 | 1 | 137 |

## Per output family

| family | rows | FALSE before | FALSE HEAD | FALSE now | exactly zero | max abs err | max rel err |
|---|---:|---:|---:|---:|---:|---:|---:|
| core/chain | 40 | 1 | 0 | 0 | 40 | 0 | 0 |
| core/gci_sedreams | 12 | 5 | 4 | 0 | 12 | 0 | 0 |
| core/iaif | 20 | 0 | 0 | 0 | 20 | 0 | 0 |
| core/iaif_gci | 16 | 2 | 2 | 0 | 16 | 0 | 0 |
| core/iaif_ola | 16 | 1 | 1 | 0 | 16 | 0 | 0 |
| core/lpcresidual | 8 | 2 | 0 | 0 | 8 | 0 | 0 |
| core/maxlpresidual | 4 | 0 | 0 | 0 | 4 | 0 | 0 |
| core/pitch_srh | 16 | 0 | 0 | 0 | 16 | 0 | 0 |
| core/polarity_reskew | 4 | 0 | 0 | 0 | 4 | 0 | 0 |
| wrapper VAD (9 cases x 4 tracks) | 36 | 16 | 13 | 0 | 0 | 4.9e-14 | 2.2e-13 |
| wrapper a1_win_44k_16 (iaif_gci g, VQ) | 6 | 1 | 1 | 1 | 1 | 7.7e-11 | 8.0e-10 |

## What fixed the HEAD failures

| HEAD FALSE rows | HEAD max abs | now | cause |
|---|---:|---:|---|
| gci_sedreams mbs (speech/vowel at 8000 and 11025) | 6.3e-9 | 0 | `filter` order: FMA in long filters, 512-output chunks |
| iaif_gci vowel_11025 a, ag; iaif_ola vowel_11025 a | 1.2e-8 | 0 | `filter` order and the `firls` high-pass (Gram matrix, Cholesky) |
| VAD final/sadjadi/new at a1_8k, a32b, a64b, creak_8k, vowel_12k (13 rows) | 2.9e-9 | 4.9e-14 | `resample`: `besseli` (AMOS) in `kaiser`, `upfirdn` order |

Details and probes: `tools/numerics/README.md`, section "Task 9".

## Worst rows now

| case | output | max abs err | max rel err | ok |
|---|---|---:|---:|---|
| a1_win_44k_16 | H1H2 | 2.86e-11 | 8.0e-10 | FALSE |
| a1_win_44k_16 | HRF | 7.7e-11 | 2.7e-12 | TRUE |
| a1_win_44k_16 | NAQ | 2.0e-12 | 3.5e-11 | TRUE |
| a1_win_44k_16 | iaif_gci_g | 1.5e-12 | 3.7e-11 (peak) | TRUE |
| a32b_win_44k_32, a64b_win_44k_24 | vad_sadjadi | 4.9e-14 | 1.1e-13 | TRUE |

## Remaining FALSE row (at cde0b2b), closed at fd6d5f8

`a1_win_44k_16` H1H2 was 2.9e-11 abs (rel 8.0e-10). Its only source is the iaif high-pass at 44.1 kHz: `firls` order 828
solves a 415 x 415 Gram system, and MATLAB's Cholesky factor of it differs from reference LAPACK over Accelerate from
R(129,130) on (see `src/prim_linalg.cpp`). With MATLAB's own 829 high-pass taps substituted, `iaif_gci` g and all five VQ
outputs of this case are bit-identical. fd6d5f8 records MATLAB's taps at the tabulated rates (`src/iaif_hpf_tables.h`),
so the case is exact now (H1H2 0, HRF 0, NAQ 6.9e-18, PSP 0); the `firls` Cholesky difference itself remains and applies
to rates that are not tabulated.
