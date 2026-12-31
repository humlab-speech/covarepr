# covarepr 0.3.0: reply to the superassp-covarepr maintainers (2026-12-30)

Numbers below are from `tools/reports/numerics_before.csv`, `numerics_after.csv` and `numerics_after.md`: the 178-row release
gate (`tools/numerics/wrapper_cases.R`, MATLAB R2025b arm64 goldens, default tolerance |d| <= 1e-10*|e| + 1e-12) run before
and after the numerics backend change (vendored FFTW 3.3.8, fdlibm 5.3, MATLAB's `sum`/`filter`/`firls`/`resample` order).
covarepr 0.3.0 is committed locally (it includes the recorded-taps commit fd6d5f8); it is not tagged, pushed or submitted yet.

## Platform scope (read first)

Bit-identity to MATLAB is reached on Apple arm64 (macOS 27.3 measured) only. MATLAB's FFTW twiddles equal Apple's
`__sincos_stret`; Linux and Windows compute the twiddles with the vendored fdlibm `sin`/`cos` (the same on both). On the
fixtures, with the Apple branch switched off on macOS arm64, about a quarter of the FFT values then differ from MATLAB in
the last bits (not run on Linux or Windows), so FFTs there are close but not identical (before: pocketfft, about half). Everything below that says "now passes"
means Apple arm64. Linux and Windows are not measured against these goldens; keep your current exceptions there. Linux
aarch64 with gcc and Intel macOS are untested.

## (a) H1H2 exception: withdrawn on Apple arm64

Before: H1H2 on `a1_win_44k_16` was one of the 28 failing rows (you measured 2.39e-11, ceiling 2.5e-11).
At cde0b2b (after FFTW, fdlibm, `sum`, `filter`, `firls`, `resample` order) it was the only row of 178 outside the default
tolerance: 2.86e-11 absolute, 8.0e-10 relative. Root cause: the 44.1 kHz IAIF high-pass is `firls` of order 828, which
solves a 415 x 415 Gram system by Cholesky. MATLAB's factor differs from reference LAPACK over Accelerate (`dtrsm`
multiplies by the reciprocal where MATLAB divides by R(129,129)) from R(129,130) on; not cracked.

Fix in 0.3.0 (commit fd6d5f8): MATLAB's own IAIF high-pass taps are recorded at the tabulated sampling rates
(`src/iaif_hpf_tables.h`), so `firls(828)` is no longer evaluated for them. Re-run of the 178-row gate on this tree
(Apple arm64): 0 rows outside the default tolerance, 141 exactly zero.

| case | output | before 0.3.0 work | cde0b2b | now (Apple arm64) |
|---|---|---|---|---|
| a1_win_44k_16 | H1H2 | FALSE | 2.86e-11 abs, FALSE | 0 |
| a1_win_44k_16 | HRF | | 7.7e-11 abs, 2.7e-12 rel | 0 |
| a1_win_44k_16 | NAQ | | 2.0e-12 abs | 6.9e-18 |
| a1_win_44k_16 | PSP | | 7.4e-13 abs | 0 |
| a1_win_44k_16 | QOQ | | 0 | 0 |
| a1_win_44k_16 | iaif_gci_g | | 1.5e-12 abs | 0 |

So the H1H2 exception is withdrawn on Apple arm64: delete the "known miss" for it (see the table in (c)). On Linux and Windows
the tabulated taps are platform independent but the FFTs and filters that follow are not bit-exact. CI (2026-12-30) measured
H1H2 of this case at 1.14e-11 on Linux and 1e-11 on Windows, above the default tolerance, so covarepr's own tests keep a
2.5e-11 ceiling for this row off Apple; keep your exception (ceiling 2.5e-11) there. The firls limit stays for sampling rates that are not tabulated
(`firls` verified exact only for 21 to 151 unknowns).

## (b) VAD posteriors: all 16 outputs pass the default tolerance on Apple arm64

Before (`numerics_before.csv`, platform FFT and libm): the 9 VAD cases x 4 tracks had 16 outputs outside the default
tolerance, worst 2.4e-9 absolute. After vendored FFTW and fdlibm alone the 13 `resample`-driven rows were still up to
2.9e-9; they closed when `resample`'s `kaiser`/`besseli` (AMOS) and `upfirdn` order were reproduced.

| | VAD rows (9 cases x 4 tracks = 36) | outside default tol | worst abs | worst rel |
|---|---:|---:|---:|---:|
| before | 36 | 16 | 2.4e-9 | |
| after FFTW + fdlibm + sum order (HEAD d06ca84 ledger) | 36 | 13 | 2.9e-9 | |
| now | 36 | 0 | 4.9e-14 (`vad_sadjadi`, a32b_win_44k_32 and a64b_win_44k_24) | 2.2e-13 |

So on Apple arm64 the 3e-9 ceiling and the pending skip can be deleted and the default tolerance applies to all four tracks.
On Linux and Windows keep both: FFT is approximate there, covarepr's own tests keep 13 VAD gaps on those platforms and an H1H2 gap (see (a)) with bounds at twice the error measured after FFTW (up to 2.9e-9), and this was not re-measured against your goldens.

## (c) New exports, `cvp_mcep_te`, and what to delete

covarepr 0.3.0 exports (all documented, tested against MATLAB R2025b fixtures):

```r
cvp_hspec2spec(hS, has_nyquist = TRUE)  # complex half spectra (rows) -> complex full spectra (rows)
cvp_hspec2fwcep(C, fs, order)           # complex half spectra (columns) -> real (order + 1) x ncol cepstra
cvp_fwcep2hspec(fwcep, fs, dftlen)      # cepstrum vector -> dftlen/2 + 1 half-spectrum magnitudes
cvp_mcep_te(frames, fs, order = 24)     # already exported since 0.1.0: the whole COVAREP MCEP chain tail
```

`cvp_mcep_te()` takes `cvp_sin_analysis(..., frames_keepspec = TRUE)$frames` and returns `E`, `mcep` (one row of `order + 1`
coefficients per frame) and `te_order`: that is COVAREP's `sin_analysis -> hspec2spec -> env_te -> hspec2fwcep` chain, so
`trk_covarep_env_te` can call it instead of the per-frame Hamming-window substitute described in
`R/ssff_cpp_covarep_env_te.R` lines 43-55 ("covarepr does not export `hspec2spec` or `hspec2fwcep`"). That roxygen text and
the `PROVENANCE.md` line 72 note ("COVAREP's MCEP chain ... is not exported by covarepr, so no end-to-end `env_te` golden
exists") become stale; an end-to-end MCEP golden is now possible.

Non-finite input: the three helpers fail with an error on any non-finite (NaN/Inf/NA) input; do not rely on NaN passing
through them. `cvp_mcep_te()` is different: it still propagates NaN per frame, as the raw MATLAB function does.
`hspec2fwcep`/`fwcep2hspec` agree with MATLAB to about 1e-16, not bit for bit (use a relative bound, not
`expect_identical`).

### Wrapper exceptions to delete (read-only inspection of `../superassp-covarepr`)

| file | lines | action | scope |
|---|---|---|---|
| `tests/testthat/test-vad-drugman.R` | 60 and 63 (comment and `pending <- character()`), 74-79 (the `if (any(miss))` branch with the `3e-9` ceiling at line 77 and `pending <- c(...)` at 78), 84-87 (the `testthat::skip(... awaiting owner approval of posterior bounds)`) | delete; keep only `expect_parity(a, e, rel = 1e-10, abs = 1e-12, ...)` for every case and track | Apple arm64 only; keep on Linux/Windows |
| `tests/testthat/helper-covarepr-vq.R` | 48-53 (comment and `vq_known_miss`, with the 2.5e-11 ceiling at line 59), 55-61 (`vq_parity()` branch for `H1H2` / `a1_win_44k_16`) | delete; the default tolerance holds | Apple arm64 only; keep on Linux/Windows until measured |
| `tests/testthat/helper-covarepr-vq.R` | 66-69 (`vq_skip_pending`), callers `test-covarep-vq.R:47`, `test-vq-gci.R:52` and `:74` | nothing is pending once the H1H2 branch is gone: delete the helper and the three calls | Apple arm64 only |

## Gating advice for your tests

- Gate the tight expectations on the same condition covarepr uses (`tests/testthat/helper-0-platform.R`, `cvp_exact_platform()`):
  `Sys.info()[["sysname"]] == "Darwin"` and `R.version$arch == "aarch64"`, and then either `CVP_EXACT=1`, or (when
  `CVP_EXACT` is unset) interactive / `NOT_CRAN=true`. `CVP_EXACT=0` forces the loose set.
- On CRAN, and on macOS versions other than the one measured (27.3), use the default tolerance with the old exceptions;
  different `__sincos_stret` or Accelerate would break the tight values.
- Linux and Windows: no change. Their results move toward MATLAB (fdlibm, `sum` and `filter` order) but are not identical,
  and covarepr's own bounds there keep their earlier values.
- Use `covarepr:::cvp_numerics_info()` (internal; `$fft` reports `fftw-3.3.8`) to confirm the 0.3.0 backend before tightening anything.
