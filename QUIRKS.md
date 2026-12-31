# MATLAB behaviour reproduced on purpose

## COVAREP_feature_formant_extraction_perfile: supplying F0max skips the whole body

Verified with `tools/matlab/check_quirks.m` (R2025b): without `F0max` a
303-row table is returned for `arctic_a0007.wav`; with
`options.F0max = 400` MATLAB errors with
`Output argument "results" ... not assigned`. Cause: no `end` after the
`F0max` default. Port (phase 7): reproduce as an error when `F0max` is
supplied, with an opt-in fix.

## High-order direct-form IIR filters are ill-conditioned

COVAREP designs `ellip`/`butter` filters in `b, a` form with cut-offs
near z = 1. - `ishi_creak_detection.m`: the 100-1500 Hz Butterworth
band-pass is unstable in MATLAB itself from 22050 Hz (outputs from 1e52
to 1e289). `detect_creaky_voice` runs it at the input rate. - Filtered
output depends on every rounding step. `filter` is compiled without
fused multiply-add, which makes `filtfilt` bit-exact with MATLAB for
many designs when given MATLAB’s coefficients. - Denominators match to
1e-10 relative; so do numerators except `ccep_22050` (1.1e-10) and the
band-pass of `ishi_creak_detection.m`, whose gain MATLAB scales by a
cancelling sum: it differs by 1.2e-10 at 8 kHz, 2.8e-6 at 16 kHz, 6e-4
at 22.05 kHz and by orders of magnitude above that. - MATLAB also
computes `filtfilt`’s initial state with a sparse solver we do not
replicate; output then differs (relative to the output peak):

**Parity approach:** `ellip`/`butter` return MATLAB’s own coefficients
for the designs in `src/iir_tables.h` (the rates 8, 11.025, 16, 22.05,
32, 44.1, 48, 50 and 96 kHz), and `filtfilt` uses MATLAB’s recorded
initial states for them. Output is bit-exact with MATLAB R2025b (arm64
macOS) for all 80 designs on two signals. Regenerate:
`tools/matlab/run.sh fx_iir`, then `Rscript tools/gen_iir_tables.R`.
Other rates and cut-offs are computed (`tabulated = FALSE` behaviour),
with the errors below.

Computed (not tabulated) designs, error relative to the output peak:

| design (file) | 8 kHz | 16 kHz | 44.1 kHz | 96 kHz |
|----|----|----|----|----|
| 30/50 Hz high-pass (`gci_sedreams.m`) | 4e-9 | 7e-8 | 1e-5 | 4e-4 |
| 480/500 Hz high-pass (`polarity_reskew.m`) | 7e-9 | 9e-6 | 2e-3 | diverges |
| 4000/4100 Hz low-pass (`complex_cepstrum.m`) | n/a | 3e-12 | 3e-8 | 6e-5 |
| 10/70 Hz high-pass (`get_MBS.m`) | 3e-12 | 1e-11 | 2e-10 | 2e-9 |
| 20 Hz high-pass (`hmpd_analysis_harmonic.m` form) | 1e-4 | 5e-3 | 2 | 1 |
| 100-1500 Hz band-pass (`ishi_creak_detection.m`) | 9e-7 | 2e-2 | unstable | unstable |

## Linear prediction: parity gap at the FFT

- `levinson` is bit-exact given MATLAB’s autocorrelation (sum the
  products first, then add `r(m)`).
- `lpc.m` computes the autocorrelation with MATLAB’s FFTW 3.3.8. The
  port now uses the same vendored FFTW 3.3.8 (bit-identical to MATLAB on
  macOS arm64; see “Numerics backend”). On platforms where FFTW’s
  twiddles differ (Linux/Windows), the old FFT gap applies.
- Ill-conditioned frames amplify that: `lpcresidual` differs from MATLAB
  by up to 4.8e-9 (residual normalised to peak 1) and coefficients by up
  to 2.6e-7 relative per element (2e-8 of the largest coefficient).
- High sampling rates make this severe because the pipeline order scales
  as `fs/1000+2`. At 96 kHz the vowel frame order is 98; a 3e-16
  relative difference in `r` moves the coefficients by more than the
  reference peak. After the IAIF high-pass taps were recorded from
  MATLAB (see below), the committed rate matrix has 0 rows over its
  fixed bounds; the condition gate below remains for ill-conditioned
  frames and arbitrary sampling rates. `lpcresidual`, `maxlpresidual`,
  `iaif`, `iaif_gci`, `iaif_ola`, `gci_sedreams` and `chain` inherit the
  conditioning limit.
- **Condition gate (owner decision 2026-12-14).** Fixed bounds stay
  unchanged for well-conditioned frames. Diagnostic rate fixtures carry
  per-frame autocorrelation sensitivity `sens` (the largest relative
  coefficient change from a 1-ulp change in any `r(j)`, computed by
  `tools/matlab/gate/lpc.m` during `fx_rate.m`). The gate accepts a
  frame numerically when `100 * sens <= 1e-2`, with bound
  `peak * (tol + 100 * sens)`; when `100 * sens > 1e-2` the frame is
  ill-conditioned and only shape, NaN/Inf positions and finiteness are
  asserted, not numeric parity. `gci_sedreams`’s mean-based signal at 96
  kHz also exceeds its bound (elliptic filter conditioning) and uses the
  same procedure sensitivity gate. Core 8/11.025 kHz stays the tight
  tier; 16–96 kHz remain `CVP_PARITY=all` diagnostics.

## Empty input to `lpcresidual` and `maxlpresidual` returns 0, not empty

`res = res/max(abs(res))` divides two 1-by-0 arrays as matrices, which
yields a scalar zero.

## `maxlpresidual`

The frame shift is 10 ms although the comment says 5 ms.

## `gci_sedreams`: parity gap in the mean-based signal

- `MeanBasedSignal`: the ill-conditioned high-pass amplifies last-bit
  differences in its input. The windows (fdlibm `cos`) and MATLAB’s
  `filter` order (fused multiply-add in long filters, 512-output FIR
  chunks) are now reproduced. On macOS arm64 the 8 and 11.025 kHz cases
  are identical; the full-length worst is 4.1e-6 of the peak (`a1`, 44.1
  kHz, forced f0) and 9.6e-6 at 50 kHz. On Linux and Windows it differs
  by up to 9e-6 (44.1 kHz; 1.31e-5 with Linux gcc).
- Through the pipeline (median F0, corrected polarity) GCIs are
  identical on all 13 full-length files that MATLAB can process. On
  macOS arm64 every GCI of every case is identical. On Linux and
  Windows, in forced-parameter cases they differ for: `syn_pulse` (peaks
  are rounding noise on a flat signal), 1 of 50 in the `arctic_bdl1`
  half-second slice (near silence) and 1 of 2667 in full `cresc` with f0
  forced to 120. Both single cases also move under 1-ulp noise added to
  the input.
- 50 kHz (Saarbruecken Voice Database) was computed until 0.2.1 and is
  now tabulated. On the four SVD excerpts
  (`tests/fixtures-local/svd_parity`, 32 cases) the worst
  `MeanBasedSignal` error fell from 5.7e-5 to 2.2e-5 of the peak, and
  the five forced-f0 cases that differed by 1-2 GCIs are now identical.
- Trailing entries of `gci` that are never filled come out as `-1/fs`.
- `gci` is not always increasing: on a 1 s synthetic vowel (120 Hz, 700
  Hz resonance, 16 kHz) the last closure precedes the one before it, in
  MATLAB R2025b and here alike. Sort before using it as a time axis.

## Continuous parity gaps in `pitch_srh` and the IAIF functions

On macOS arm64 `SRHVal` is within 1.1e-15 of the peak, and `iaif`,
`iaif_gci` and `iaif_ola` are within 1.8e-9, 4.6e-10 and 2.0e-8 of the
peak on the full-length cases (identical on the core 8/11.025 kHz cases,
`syn_dc` included). On Linux and Windows `SRHVal` differs by up to
1.6e-10, and `iaif`, `iaif_ola` and `iaif_gci` inherit the LPC noise (up
to 2.3e-8 in coefficients), except `syn_dc` through `iaif_gci` (flow
7e-5, coefficients 0.07), where 1-ulp noise on the input moves our own
output as much.

## Parity bounds

Outputs above that cannot meet the default bound (rel 1e-10, abs 1e-12)
are held to a fraction of the reference peak, one number per output, in
`tests/testthat/helper-bounds.R`, together with the `syn_dc` and GCI
exceptions. Pipeline polarity, F0, voicing and GCIs stay exact. There
are two sets: on macOS arm64 a bound is twice the worst error measured
with `CVP_PARITY=full` where that is below the earlier bound (0 where
identical; six bounds and `dct`/`idct` keep the earlier value) and the
`syn_dc` and GCI exceptions are gone. Linux, Windows, CRAN and
`CVP_EXACT=0` use the earlier, larger bounds (`cvp_exact_platform()`).

## `mdq`: a single GCI is an error

`mdq.m` reads `GCI(2)` for the first instant, so fewer than two distinct
(rounded) instants raise “Index exceeds the number of array elements” in
MATLAB. covarepr raises `mdq: at least two distinct GCIs are needed`. No
GCIs gives an empty result.

## `peakslope`: silence

An all-zero band gives `log10(0) = -Inf`; MATLAB’s `polyfit` then
returns NaN and the slope is set to 0. Same here.

## `get_vq_params`: HRF on flat-spectrum synthetic pulse frames

On `syn_pulse`, some frames have a flat magnitude spectrum. MATLAB’s FFT
rounding noise leaves equal harmonic peaks, so the harmonic-to-peak
ratio is `HRF = 24`; the vendored FFTW reproduces that bit for bit on
macOS arm64. Where the FFT is not identical (Linux, Windows), a frame
can come out exactly flat with no strict local maxima, leaving `HRF = 0`
(seen on Windows). The tests accept either value on those frames.

## `cpp`: the high-pass is the scalar 0.03

`cpp.m` has `HPfilt_b = [1 - 0.97]`, which MATLAB reads as one number
(0.03), not the pre-emphasis `[1 -0.97]`. The signal is only scaled;
reproduced. The second output column is a sample number, not seconds.

## `cpp`: ill-conditioned, parity bound 1e-9 of the peak (proposed)

The cepstrum of a log spectrum amplifies rounding: 1e-15 relative noise
in the input moves MATLAB’s own result by up to 1.1e-8
(`tools/matlab/probe_cpp.m`). Frame positions are exact; values agree
within 9.4e-10 of the peak (1.09e-9 with Linux gcc), and within 5.3e-15
on macOS arm64.

## Real-input FFT is exactly conjugate-symmetric in MATLAB

MATLAB’s `fft` of a real signal returns bins `k` and `n-k` as exact
conjugates. A complex FFT of the same data differs in the last bits,
which matters where mirror-image spectral peaks of equal height compete
(`get_vq_params`: the spacing rule keeps the first of two equal peaks).
`cvp::fft_real` restores exact symmetry; used where peaks are picked.

## `se_vq_varf0` cannot run; `se_vq` has a latent bug

- `se_vq_varf0.m` calls `create_continuous_smooth_f0`, which is not
  defined anywhere in COVAREP. Not ported.
- `search_res_interval_peaks.m`: for a search interval of 1-4 samples it
  uses `GCI_cur` before assigning it, so MATLAB errors (“Unrecognized
  function or variable”). covarepr raises an error as well.
- `RESON_dyProg_mat.m`: an empty candidate list (NaN rows) with two or
  more intervals makes MATLAB index with NaN, an error; reproduced.
  `se_vq` also needs a column vector `x` in MATLAB (a row gives a matrix
  in `get_MBS`).

## `filtfilt` is a different algorithm from 10000 samples (and for matrices): not reproducible

MATLAB’s `filtfilt` filters a column shorter than 10000 samples as one
padded sequence; longer columns (and every column of a matrix)
piecewise, carrying the filter state over between pad, signal and pad.
In exact arithmetic the same, but MATLAB’s final filter state (second
output of `filter`) differs from the plain direct-form-II-transposed
state in the last bits of some entries (3 of 14 for the Ishi band-pass,
up to 96 ulp; `filter`’s own output is bit-identical to the plain
recursion at every length). Neither FMA, the other summation orders nor
an exactly rounded unrolled sum reproduce it. Through ill-conditioned
designs (the Ishi band-pass) this moves results visibly: 2e-7 of the
peak at 8 kHz, and decisions (`IFP`, power peaks) at 16 kHz. covarepr
therefore matches `filtfilt` bit for bit only below 10000 samples; the
creak parity tests use signals of up to 9999 samples. Longer recordings
follow MATLAB only approximately. Filter in segments below 10000 samples
to compare with MATLAB exactly.

## formant_CGDZP

- A row-vector `wave` makes MATLAB broadcast `speechData.*blackWin` into
  a matrix and compute something else; the port treats any vector as a
  column.
- Frame size \< 2 samples or shift \< 1 sample: MATLAB returns
  degenerate output or errors in `zeros`; the port errors
  (`formant: ...`).
- `formantPeakPick` merge loop never fires (`minPeakDist = 1`, strictly
  increasing indices); omitted.

## getVowelSpace

- `mode` is validated only when called with 2 or 3 arguments; with
  `scaling` given, any non-`"polygon"` value means triangle. Reproduced.
- `pdist2(..., 'seuclidean')` scales by the std of the first input (the
  reference vowels), not of the centroids.
- Plotting (`plot_formants`) not ported. Hull area by monotone chain;
  collinear or fewer than three distinct points error like qhull
  (`getVowelSpace: convex hull ...`); near-collinear cases may differ
  from qhull’s tolerance.

## complex_cepstrum

- Errors agree with MATLAB’s in kind (index out of range from
  `gci`/`T0`, cutoff outside (0,1) for fs \<= 8.2 kHz) and are reported
  as `complex_cepstrum: ...`.
- Output agrees to 2e-11 .. 5e-8 of the peak: the
  log-spectrum/unwrap/exp chain amplifies FFT rounding. Bound PROPOSED
  1e-7 of peak (helper-bounds-ccep.R).
- `f0`/`vuv` of K frames longer than the signal grow MATLAB’s per-sample
  arrays; reproduced. A `gci` past that end errors.

## modified_group_delay_feature

- The .m reads a file with `wavread`, removed from MATLAB; fixtures use
  a stand-in (`tools/matlab/shim/wavread.m`) returning the signal. The
  port takes a signal.
- Signals shorter than one 25 ms frame error in both (MATLAB: “Index in
  position 1 exceeds array bounds”; port:
  `modified_group_delay_feature: ...`).
- Fixtures hold every 11th spectrogram column (size budget); the
  cepstral features are complete.

## maximum_voiced_frequency

- `ICPC` sums `log10(1 - P)`; a probability above 1 makes it complex in
  MATLAB, and `max` then compares magnitudes, otherwise values. Both
  reproduced.
- Every MATLAB “index exceeds array bounds” (f0 \< 11 Hz, f0 so high
  that no harmonic fits below fs/2, empty `t`, frames outside the
  signal, non-integer `Fs`) is `maximum_voiced_frequency: ...` here.
  Fixtures cover the normal path only (12 inputs, all five variants
  exact).

## fcht / fchtgram

- `fcht` with `N < length(x)` truncates `x` but not `M`, so MATLAB fails
  with an array-size mismatch; the port errors. A `ks` of length other
  than `N` fails the same way.
- `fchtgram` needs an odd window (`(winlen-1)/2+1` is a subscript), an
  even `dftlen` (`zeros(dftlen/2+1, ...)`) and `dftlen >= winlen`;
  otherwise MATLAB errors and so does the port. A signal shorter than
  the window gives empty `T`, `as` and `X` with no error.
- The focal-point warning of `fcht` is raised once by `cvp_fchtgram`
  instead of once per frame.

## gba2hspec

- Multi-frame form: any matrix argument selects it; a vector `b` or `a`
  is one row, so more than one frame then errors as `b(k,:)` does in
  MATLAB. `g` must have one value per frame.
- Deviations: `NULL` (or empty) `b`/`a` means “none” in the single-frame
  form too (MATLAB’s single-frame form with `[]` yields an empty
  spectrum); a vector `g` with vector `b`/`a` is treated as frames,
  where MATLAB broadcasts `g.*fft(b)` into a matrix.

## drugmanunwrapping

- The file is `drugmanunwrapping.m` but the function inside is
  `DrugmanUnwrapping`; MATLAB resolves the file name.
- `rand(1)` is drawn only for a reflection coefficient of exactly
  magnitude 1 with a nonzero remainder (e.g. `x = [1 3 5 1]`). Parity
  tests replay MATLAB’s recorded draw; in R it uses `set.seed`. All 19
  fixtures are exact.
- The Schur-Cohn loop can in principle run forever in MATLAB (repeated
  `polyder` of a constant); the port errors after 100000 passes.
  All-zero input errors in both.

## misc helpers (M3.1)

- `spec2hspec`: the odd-length branch assigns `fhS`, so MATLAB errors;
  the port errors (`spec2hspec: ...`).
- `spec_derivative`: for even `dftlen` the column goes through
  `hspec2spec`, whose `hS'` conjugates it, so the result is `-i*2*pi*f`
  (not `+i`); for odd `dftlen` the mirrored half is not conjugated. Both
  reproduced.
- `wrappednormcdf` subtracts `N` (sum of `2N+1` normal cdfs);
  `sigma = 0` is a step function, `sigma < 0` is NaN, as `normcdf`.
- `wrappednormestim` with `dim = 1` on a row vector returns the angles
  unchanged in MATLAB (it averages down columns); the port treats a
  vector as one column. The plotting branch (`nargout == 0`) is not
  ported.
- `wrappednormrnd`, `replacezeros`: R’s generator; tests replay MATLAB’s
  recorded `rand` draws.

## interpolation helpers (M3.2)

- `interp1ordered`: the `.m` indexes past the end when every `xi` lies
  below `x(1)`; the port returns `yid` there. Vector `x`, `y` only.
- `interp1td`: `previ`, `nexti`, `g` outputs not returned. A scalar `t`
  gives the value row; several `t` give a matrix with `t` in column 1,
  as the `.m`.
- `interp1_fixnan`: MATLAB returns a row when it interpolates (shape of
  `1:n`); the port returns a plain vector. Fewer than two valid values
  is an error (as `interp1`).
- `harmscale2hertzscale`: `usemex` not ported; `varargin` becomes
  `method` plus `extrap` (`NULL`, fill value, or `"extrap"`). `fn` must
  be elementwise; the NaN pattern is taken from `X` before `fn`.
- `irregsampling2uniformsampling`: `usemex` not ported (same values).
- `gen_analysis_times`: the default `method = 3` leaves `at` undefined,
  so MATLAB errors; the port errors up front. A negative f0 in method 2
  would loop forever in MATLAB; the port errors. Progress `disp` lines
  not ported.

## envelope helpers (M3.3)

- `env_fihr`, `env_fihrzp`: the weighting cosines round differently from
  MATLAB’s; `lpc` amplifies this to 2.1e-11 (fihr) and 7.3e-12 (fihrzp)
  of max\|LP\|. Bounds approved 2026-12-14 (`helper-bounds-envelope.R`).
  `env_fihrzp` odd-length segments become even length (`2*round(n/2)`
  samples), as the `.m`.
- `env_interp`: needs at least six components after DC/Nyquist extension
  (the mirroring indexes four to five points); `interp1fn` option not
  ported; the amplitude track `E` is a column. A median frequency step
  of 0 would loop forever in MATLAB; the port errors.
- `env_extrap_sins_dcny`: matrix form only (not arrays of structures).
  MATLAB’s loops test the *last* frequency but drop from the *front*,
  reproduced. Method 1 with the last component exactly at Nyquist gives
  a `NaN` column (`NaN:NaN:x` is `NaN`), reproduced. Method 0 with
  `mf0 <= 0` errors instead of looping forever.
- `polystab2`: not ported yet; it needs `leja`, which is not in COVAREP
  (MATLAB fails when a root lies outside the circle). Planned with
  `env_dap`.
- `env_wlp_ste`, `env_swlp_ste`: coefficients come from an
  ill-conditioned normal-equation system; the weights `w` are exact to
  4e-16, the coefficients differ by up to 2.1e-11 / 7.6e-12 of max\|A\|
  (bounds approved 2026-12-14). `k = 0` with `m <= p` makes the weights
  shorter than `N + p`: MATLAB fails with an index error, the port
  errors up front. An all-zero input uses `eps*randn` (R’s generator).
- `env_xlp_avs`: `buffer` starts with `p` zeros, so column `i` of the
  data matrix holds `x(i), x(i-1), ..., x(i-p)`; the port reproduces
  this.
- `env_te`: the result `E` is complex (exp of the cepstrum’s transform,
  minimum phase). An odd `dftlen` works only with `mode = 0` (the `.m`
  indexes `end/2`; with mode bits 1 or 512 MATLAB errors, the port
  errors up front). If some rows converge in the last iteration while
  others do not, MATLAB’s final assignment fails on sizes; the port
  errors. `winlen` (not implemented in MATLAB) not ported. The returned
  `cc` holds only the rows that never converged, as the `.m`. As
  MATLAB’s `ifft(A, 'symmetric')`, the iteration reads only bins 0..N/2
  of the log amplitude, and the maxima skip NaN as MATLAB’s `max`.
- `mcep_te`: the `COVAREP_feature_extraction` chain (`hspec2spec` -\>
  `env_te` of order `round(0.5*fs/f0)` per frame -\> `hspec2fwcep` of
  the conjugated envelope). Frames of equal order go through `env_te`
  together; rows come back in frame order. `E` is returned although the
  `.m` discards it. Frames need `S` (`frames_keepspec = TRUE`).
- `env_dce_sfa`, `env_dce_mfa`: the `scale` option is not ported (the
  SFA branch fails in MATLAB: `af(n)` with undefined `n`; the MFA branch
  needs the `frq2*`/`barkcc2spec`/`fwcep2hspec` functions). Frames are
  lists with a `sins` matrix; the MFA returns the corrected log
  amplitudes as `a` (not the `Bk`/`Wk` bookkeeping). Complex amplitudes
  give a complex cepstrum, as MATLAB (real and imaginary parts solved
  separately). The MFA loop stops after 1000 iterations with an error
  (MATLAB would loop forever when the error is exactly 0).
- `env_dli_mfa`: even `dftlen` only (`ones(n, dftlen/2)`).
- `polystab2`: COVAREP calls `leja`, which is not in the repository, so
  MATLAB fails whenever a root has to move. The port supplies its own
  Leja ordering (largest modulus first, then the root maximising the
  product of distances) and runs for every input; only stable input
  (returned as a column, unchanged) is compared with MATLAB. Roots come
  from `polyroot`. After 100 passes without settling it warns and
  returns the current polynomial.
- `env_dap`: fixtures cover `minbw = NULL` only (the `minbw` path hits
  `polystab2`). MATLAB’s `opt` must be complete including `debug`; the
  port merges a partial list into the defaults. Debug plots not ported;
  `opt` is not returned.
- `phase_rpspd`: frames are lists (`t`, `f0`, `sins` with three rows, DC
  in column 1). Random phases (missing harmonics, NaN after `harm2freq`)
  use R’s generator; tests replay MATLAB’s draws and check that the same
  number is consumed. `opt$dc_phase = NA` stands for MATLAB’s empty
  value; `usemex`, `debug` and the plot code are not ported. `wrap` on a
  vector is elementwise here (the `.m`’s `if phase>pi` never fires after
  the rounding step).

## glottal models (M4.1)

- `gfm_spec_lf`: the formula divides by zero at 0 Hz (MATLAB and the
  port give NaN/Inf, not compared); pass harmonics only. A parameter set
  with no sign change in the search for `a` is an error; a degenerate
  `Ta` can instead fail inside `fzero` (“fzero: …”), as MATLAB.

## sinusoidal helpers (M4.2)

- `sin2shm`: the returned spectrum is the conjugate of the one built
  from amplitudes and phases (`hspec2spec` transposes the column with
  `'`). `dc_extrap = 2` needs `lin2db`/`db2lin`, which are not in
  COVAREP (MATLAB errors); the port errors. `opt` is merged into the
  defaults (MATLAB needs it complete).
- `sin2sig`: `deriv = 1` references an undefined variable in the `.m`;
  the port accepts `deriv = 0` only.
- `mainlobebw`, `get_optimal_winlen`, `interp1_extrapbounds` are private
  in COVAREP; they are exported as `cvp_*` and were compared against
  copies of the private files. `interp1_extrapbounds` of an all-NaN
  vector returns it unchanged, as MATLAB.
- `mainlobebw`: a window whose spectrum never goes negative (no lobe
  edge) is an error in both.

## rd_msp (M4.3)

- `rd_msp`: the progress bar and the `gmodel` option (only the LF model
  exists in the `.m`) are not ported; `opt$debug` plots are dropped.
  Brent search uses `MaxIter = 32`, `TolX = 0.01`; the grid is
  `0.3:0.1:2.5`. The fit goes through the conjugating `hspec2spec` on a
  column, as in the `.m`. Fewer than nine harmonics warns, as MATLAB.

## spectral peak picking (M4.4)

- `spec_fit_freq_amp`: at the first and last bin `freq` is the bin index
  (not Hz) and `amp` the log amplitude, and `p` is not assigned (MATLAB
  errors if it is requested); reproduced (`p = NULL`). `zp` needs
  `wintype = 2` (Hann).
- `spec_getsins`, `spec_getsins_f0`: need an even-length spectrum
  (`end/2+1`).
- The parabolic fit is ill-conditioned for peaks of the numerical noise
  floor (a pure synthetic sum of sinusoids has them): the amplitude of
  such a peak differs from MATLAB by 1.5e-10 relative, just over the
  default tolerance. The fixtures therefore add 1e-3 noise to the
  synthetic signal.

## sin_analysis, sin_synthesis_ola (M4.5)

- Phases of `sin_analysis` agree with MATLAB to 5.7e-10 rad (bound 1e-9
  rad approved 2026-12-14, compared modulo 2\*pi: the sign of a zero
  imaginary part puts the angle of a real negative amplitude at +pi or
  -pi). Frequencies, amplitudes and the resynthesis agree at the default
  tolerance; `RCN` (reciprocal condition estimate) only to 1e-6
  relative.
- Not ported: `fmapin`/`fmapout`, `debug` output (progress bar,
  spectrogram plot). `win_fn` is a name (“blackman”, “hamming”, “hann”,
  “hanning”) or an R function of the length; `normstr` is an R
  expression in `win` (`"sum(win)"`, `"max(win)"`). Adaptive
  quasi-harmonic (aQHM) errors in both. If every window lies outside the
  signal MATLAB returns no `frames` (error); the port errors.
- Frames are lists (`t`, `f0` only in f0-synchronous mode, `winlen`,
  `dftlen`, `sins`, plus `RCN`, `SNR` or `S`).
- `sin_synthesis_ola` errors when a frame sticks out of the signal
  (`win_dropoutside = FALSE` analysis frames at the edges), as MATLAB.

## hm_synthesis4 (M4.6)

- `hm_synthesis4`: only the non-mex interpolation path is ported
  (`usemex` would switch to linear interpolation); debug output and
  `fmapin`/`fmapout` dropped. A frame without parameters is allowed only
  with `syn_dc = FALSE` (with the DC MATLAB indexes an empty vector). At
  least two frames are needed (the edge anchors use `T(2)-T(1)`).

## ahm_air_analysis2 (M4.7)

- The iterated f0 refinement (`f0sout`, `H`, `Hmax`, frame counts,
  amplitudes, frequencies) matches at the default tolerance; phases of
  the final adaptive step differ by up to 1.41e-9 rad (bound 2e-9 rad
  approved 2026-12-14, modulo 2\*pi). `RCN` only to 1e-6 relative.
- `interp1(wls, Bws, winlen)` is NaN for a window longer than the table;
  MATLAB’s `min`/`max` and comparisons then ignore it
  (`min(NaN, x) = x`, `NaN < y` false), reproduced.
- The final step in the `.m` sets options that `sin_analysis` does not
  have (`use_f0time`, `harmonic`, `fquasi`); only `fadapted`, `use_ls`,
  window options matter, as in the port. Without the final step each
  frame has the field `sin` (4 rows) rather than `sins`.
- Not ported: debug output, progress bar, `fmapin`/`fmapout`.

## HMPD helpers (M5.1)

- `hmpd_phase_deviation`: `z < 1` is a branch; where the filtered
  magnitude is within one ulp of 1 MATLAB returns 0 and the port up to
  1.5e-8 (absolute bound 2e-8 approved 2026-12-14,
  `helper-bounds-hmpd.R`).
- `philin2philog`: empty bins take random phases (R’s generator; tests
  replay MATLAB’s draws). `hlin2hlog` with `order > Hmax` makes the
  Bezier x-values non-monotone, so MATLAB’s `interp1` and the port both
  fail.
- `fillf0`, `hlin2hlog`, `philin2philog`, `hmpd_phase_*` are private in
  COVAREP; exported as `cvp_*` and compared against copies of the
  private files.

## HMPD features (M5.2)

- Private functions, exported as `cvp_*` and compared against copies of
  the private files. Frames are lists with `t`, `f0` and a 5-row `sins`;
  options are R lists with the MATLAB field names (`enc` nested).
- `hmpd_amplitude_decompress` with `enc.amp_enc_method = 2` and
  `hmpd_phase_decompress` with `enc.pdd_log` fail in MATLAB:
  `fwcep2hspec` needs a column but a row is passed (and
  `cc2hspec`/`spec2rcc`/`spec2cc`/`mfcc2spec` do not exist); the port
  errors for those. The compression side (`hmpd_features_compress`, mel
  cepstra through `hspec2fwcep`) works and is compared; its
  linear-cepstrum branch (`spec2rcc`) is an error. Only the mel warp
  (`amp_logfn = frq2mel`) is supported.
- `hmpd_amplitude_envelope_estimate`: NaN of `env_interp` (outside the
  sinusoid range) become `db2mag(amp_def)`; `usemex` not ported.
  `hmpd_phase_decompress`: wrapped normal draws use the pregenerated
  table (R’s generator; tests replay MATLAB’s draws and check the
  count).

## HMPD analysis and synthesis (M5.3)

- `hmpd_analysis`: `f0s`, the amplitude envelope (non-cepstral), the
  phase features before filtering and the random-draw count agree with
  MATLAB at the default tolerance. Approved bounds (2026-12-14,
  `helper-bounds-hmpd.R`): PDM 2e-9 rad mod 2\*pi, PDD 3e-9 in interior
  rows, cepstrally coded AE 1e-11 absolute.
- PDD in the first and last 5 rows is not reproducible and not compared:
  `medfilt1` zero-pads the edges, so for some harmonics the filtered cos
  and sin are both ~0 and `atan2` of rounding noise decides the phase
  trend; `PE - trend` then differs by pi and the deviation changes (up
  to 2, about 7% of edge values). The same ill-conditioning shows in
  `hmpd_phase_smooth` itself, which is therefore only checked on inputs
  without such edges.
- `hmpd_analysis` options are an R list
  ([`cvp_hmpd_options()`](https://humlab-speech.github.io/covarepr/reference/cvp_hmpd_options.md)),
  `sin` holds `cvp_sin_analysis` options; `highpass` (needs `ellip`) is
  not ported; without `f0s` the f0 comes from `cvp_pitch_srh` (hop 5 ms)
  and `f0refine` runs `cvp_ahm_air_analysis2` without its final step.
  `amp_order`, `pdm_order`, `pdd_order` default to 512 independent of
  `dftlen`, as the MATLAB defaults.
- `hmpd_synthesis`: for `amp_enc_method = 2` or `pdd_log` MATLAB itself
  fails (see the M5.2 notes); the port errors, and the MATLAB error is
  stored as a fixture. Random phases beyond the features and for
  `rps_randunvoiced` use R’s generator (tests replay MATLAB’s draws).

## feature extraction scripts (M6)

- COVAREP’s `COVAREP_*` scripts read every wav of a directory and save
  .mat/.csv files. The port works on a signal and returns the result
  (`cvp_covarep_formant_extraction`, …); the directory loops
  (`COVAREP_feature_formant_extraction`) are out of scope. Fixtures are
  made by running the MATLAB script on a temporary directory with one
  wav file written by `audiowrite`, and feeding the same quantised
  samples to the port.
- `COVAREP_formant_extraction`: output times are
  `round(sr/2*fs):round(sr*fs):length(x)` (1-based sample numbers,
  `time`); formant NaN are saved as 0, the vowel space (`getVowelSpace`
  with default gender 1) is computed before that substitution.
- `COVAREP_feature_extraction` (signal level,
  `cvp_covarep_feature_extraction`): F0, VUV, NAQ, QOQ, H1H2, PSP, MDQ,
  peakSlope, MCEP, HMPDM and the interior of HMPDD match at the default
  tolerance given MATLAB’s random draws (the port consumes exactly the
  same number). Approved (2026-12-14, `helper-bounds-features.R`): Rd
  3e-4 and Rd_conf 1e-6 absolute (the Brent search with `TolX = 0.01`
  follows rounding in the objective); the creak column is only
  range-checked because MATLAB’s `filtfilt` changes algorithm above
  10000 samples (see above) and signals shorter than about 0.75 s make
  the HMPD `filtfilt` fail for lack of frames; the first and last 9
  voiced rows of HMPDD are not compared (the `medfilt1` edge
  ill-conditioning of M5.3). Features are one row per
  `round(sr/2*fs):round(sr*fs):length(x)`; NaN are replaced by 0 as in
  the script. Failure of `detect_creaky_voice` gives zeros, as the
  script’s `try`.
- `COVAREP_feature_formant_extraction_perfile`
  (`cvp_covarep_feature_formant_extraction_perfile`): all 17 features of
  the five tested selections (f0/VUV, NAQ/QOQ/H1H2/PSP/HRF, MDQ,
  peakSlope, Rd, MCEP, HMPDM/HMPDD, formants F, vowel space, VAD) agree
  with MATLAB at the default tolerance given its random draws, with the
  bounds of the feature-extraction script (Rd, Rd_conf; HMPDD
  voiced-span edges not compared). The line that sets the `F0max`
  default lacks an `end` in COVAREP: with `options.F0max` given the
  whole body is skipped and MATLAB returns nothing (the port errors);
  `options.frames_keepspec` sets `dftlen` instead (bug reproduced). The
  directory driver `COVAREP_feature_formant_extraction` (loop over wav
  files, parfor) is out of scope.

## EGG decomposition (M7.1)

- `decom`: without `f0` the defaults `f0min = 80`, `f0max = 1500` are
  immediately overwritten by NaN (`length(f0) == 2`), so the
  plausibility check of the estimated f0 never rejects; reproduced.
  `oq_egg` keeps 80/1500 (it uses `elseif`).
- `NombredePics` calls `pulstran(..., 'gauspuls', f0, BW)` and
  `xcorr(y, s)` with `y` one sample longer than `s`, then takes
  `interc(N:2N-1)`: the lag offset of one sample is kept; `gauspuls`
  (`-6 dB` reference) and `pulstran` are rebuilt from their definitions.
  If the correlation segment is too short COVAREP opens a figure and
  waits for a key; the port errors.
- `decom_sig`/`oq_egg_sig`: frames of 20 ms every 5 ms minus one sample
  (`start = start + winShift - 1`); `decom_sig` with an explicitly empty
  `f0s` leaves `f0` undefined in MATLAB (error), so only `NULL` (= not
  given) or an f0 matrix is accepted. Many frames of the synthetic
  fixtures are unvoiced for `decom` (Oq 0); the parity of those zeros is
  part of the test.
- The private helpers `PicDetect` and `NombredePics` are exported
  (`cvp_picdetect`, `cvp_nombredepics`) and were compared against copies
  of the private files.

## EGG peak detection (M7.2)

- `peakdet` and its private helpers (`smoo`, `rim`, `CRO`, `AMPOS`,
  `peakshape`, `detectmult`, `simp`, `OP`, `FO`, `trimmer`): all
  closing-peak detection, GCI, f0 and open-quotient columns agree with
  MATLAB at the default tolerance on 34 synthetic cases (three signals,
  methods 0 to 3, smoothing 0, 1, 3), including the cases where MATLAB
  errors (`rim`: no peak; method 4 where `selectedpeak` is undefined).
  `peakshape`, `OP` and `FO` are internal; the others are exported as
  `cvp_*`.
- `rim` zero-fills the second column when there are more rising than
  falling edges, then shifts and trims as the `.m`; with no excursion at
  all COVAREP calls `error(...)` before its figure code: an error here
  too. `simp` with method 4 reuses `selectedpeak` of a previous cycle if
  there is one (MATLAB’s variable persists), else errors.
- Not ported: `peakdetprogram` (interactive script: file dialogs,
  `input`) and `beginend` (reader of the time-boundary text file),
  marked out. `peakdet` is called with five arguments here; the script
  calls it with four (a bug of the script).

## Numerics backend and bit-exactness (2026-12-30)

- Elementary functions route through vendored fdlibm 5.3 (`cvp::cos` …)
  and are bit-identical to MATLAB R2025b on all committed fixtures.
  `cvp_hann` uses the multiply-before-divide order of MATLAB’s
  `gencoswin` (`2*pi*k/(L-1)`), matching 94/401 values that previously
  differed by 1 ulp; `hanning`, `hamming`, `blackman`, `hann` and
  `buffer`/`enframe` are asserted bit-identical.
- FFTs use the vendored FFTW 3.3.8 (pocketfft is gone). On macOS arm64
  the vendored trig uses Apple’s `__sincos_stret`, matching MATLAB’s
  twiddles; numerics tests assert `expect_identical`. On Linux/Windows
  the twiddles come from the vendored fdlibm `cos`/`sin` (the same on
  both; about a quarter of the fixture FFT values then differ from
  MATLAB by an ulp or so, measured with the Apple branch disabled on
  macOS arm64, not run on Linux or Windows), so the numerics fixtures
  use `|diff| <= 1e-14 * peak` there. `cvp_numerics_info()$fft` reports
  `fftw-3.3.8`; the plan cache is 16 entries, mutex-guarded for planning
  and verified by cache, concurrent-plan and thread-invariance tests.
- `dct`/`idct` use an O(n^2) matrix product (MATLAB’s FFT-based DCT
  differs by up to 2.7e-15 of the peak on the committed fixtures);
  bounds `dct = idct = 1e-13` in `helper-bounds.R`.
- Wrapper release gate (`test-wrapper-parity.R`, default tolerance 1e-10
  relative + 1e-12 absolute). On macOS arm64 every output passes the
  default tolerance: `a1_win_44k_16` H1H2 is bit-identical after the
  recorded IAIF high-pass taps (`src/iaif_hpf_tables.h`), and the VAD
  posteriors are within 4.9e-14 since `resample` is exact. Linux and
  Windows keep the H1H2 row of `a1_win_44k_16` (ceiling 2.5e-11; CI
  measured 1.14e-11 Linux, 1e-11 Windows) and 13 VAD posterior rows
  (their FFT twiddles differ from MATLAB’s by an ulp, up to 2.89e-9
  measured with platform libm twiddles on macOS before the fdlibm
  twiddle change; not re-measured), each bounded at twice its measured
  error.
- `env_dap` with `minbw` cannot be compared with MATLAB: COVAREP’s
  `minbw` path needs `leja`, which is absent from COVAREP; the port’s
  analytic property test covers it (`test-properties-envelope.R`).
- `covarepr.threads` must be a positive whole number; results are
  asserted identical for 1, 2 and 4 threads at every OpenMP entry point
  (`test-threads.R`).

## MATLAB’s `sum` order (2026-12-30)

`sum`/`mean`/`std`/`var` of a double vector are reproduced bit for bit
(`cvp::sum`; R’s `sum(win)` in `cvp_sin_analysis`’s `normstr` too): in
order below 44 elements, four interleaved accumulators below 89000,
4096-element blocks above. From 89000 elements MATLAB splits the sum
across its computational threads and the last bits depend on
`maxNumCompThreads`; the port uses the one-thread order. `dot`, `norm`
and matrix products go to Apple Accelerate and are not reproduced.
Details: `tools/numerics/README.md`.

## Numerics: what is bit-identical to MATLAB (2026-12-30)

Policy: reproduce MATLAB R2025b’s numerics, not approximate them.
Details, probes and measurements: `tools/numerics/README.md`. - FFT:
vendored FFTW 3.3.8 (`src/numerics/fftw`), scalar codelets without FMA,
`FFTW_ESTIMATE`, r2c/c2r for real data, `ifft` divides by n. This is the
FFTW that MATLAB ships. - Elementary functions: vendored fdlibm 5.3
(`src/prim_libm.h`: `cos`, `exp`, `log`, `pow`, `hypot`, `asin`,
`atan2`, `erfc` and the rest), with complex `abs`, `angle`, `exp` and
`sqrt` in MATLAB’s form. - Order of operations: MATLAB’s `sum` order
(above); `filter` with fused multiply-add in long parts and 512-output
FIR chunks; `firls` in firls.m order with its Gram matrix solved by
Cholesky; `besseli` (AMOS) in `kaiser`; and the `upfirdn` order in
`resample`. All other C++ is compiled without fused multiply-add
(`src/cvp_fp.h`).

Evidence (MATLAB R2025b, macOS arm64): - FFT: 0 of 247688 fixture values
differ. fdlibm: 0 mismatches in 2e6 random inputs per function, where
Apple’s libm differs in 5-15 %. `lpc` autocorrelation: 2600/2600 and
9400/9400 values. - Wrapper and core table
(`tools/reports/numerics_after.md`): 178 of 178 rows are within the
default tolerance and 141 are exactly zero (after the recorded IAIF
taps, fd6d5f8); 28 rows failed before. - Parity tests: on macOS arm64 a
bound in `tests/testthat/helper-bounds*.R` is twice the measured worst
error where that is below the earlier bound. Kept at the earlier value:
`ola_ag`, `complex_cepstrum`, `vad_harm` (5.4e-13 on the 12 committed
VAD cases, worst `a1`), `Rd`, `Rd_conf`, `hmpd_pdd` and `dct`/`idct`
(1e-13). The LPC residual and coefficients, `maxlpresidual`, the VAD
`lperr`, `cpp`, `hps` and SRH rows and all GCIs are identical (bound 0,
no exceptions).

Platforms: bit-identical on macOS arm64 only. - MATLAB’s FFTW twiddle
factors equal Apple’s `__sincos_stret`, which the vendored
`kernel/trig.c` calls on Apple. On Linux and Windows `trig.c` calls the
vendored fdlibm `fd_cos`/`fd_sin` instead, so both agree with each
other; about a quarter of the fixture FFT values then differ from
MATLAB’s (checked on macOS with the Apple branch off, not on Linux or
Windows), and FFTs and everything after them are close but not identical
(the FFT tests there allow 1e-14 of the peak). The parity bounds there
keep their earlier values. - `firls` solves through Apple Accelerate
BLAS (loaded with `dlopen`) on Apple and with plain loops elsewhere. -
Measured on macOS 27.3 (arm64). Other macOS versions are untested: a
different `__sincos_stret` or Accelerate would break the zero bounds.
`cvp_exact_platform()` (`tests/testthat/helper-0-platform.R`) therefore
applies the tight bounds only on macOS arm64 and not on CRAN (testthat’s
rule: not interactive and `NOT_CRAN` not `"true"`). Env `CVP_EXACT=1`
asks for them; `CVP_EXACT=0` falls back to the earlier set without
editing a bound. - Intel macOS is untested. The no-FMA guard on gcc is
an `optimize` pragma: checked with gcc 15 on aarch64 (Darwin), where it
stops contraction even against `-ffp-contract=fast`; not run on Linux
aarch64 hardware, x86_64 gcc or Rtools.

Not bit-identical, known sites: - `firls` is verified exact for 21 to
151 unknowns only. 16 or fewer and 192 or more differ; 17 to 20 and 152
to 191 are untested. The IAIF high-pass at the tabulated rates uses
recorded MATLAB taps (`tests/fixtures/iaif_hpf`,
`tools/gen_iaif_hpf_table.R`, `src/iaif_hpf_tables.h`), so the 44.1 kHz
wrapper case and the committed rate matrix are no longer affected. -
`dct`/`idct` use a matrix product, not MATLAB’s FFT-based DCT: up to
2.7e-15 (`dct`) and 6.7e-16 (`idct`) of the peak on the committed
fixtures. - `dot`, `norm` and matrix products, which MATLAB sends to
Accelerate. Their order is not cracked, and those call sites keep
Armadillo. - `sum` of 89000 or more elements: MATLAB’s result depends on
its thread count, and the port uses the one-thread order. -
`imag(asin(1i*y))` in `prim_iir.cpp` (computed elliptic designs only):
1487 of 60000 (2.5 %) differ. - Complex `sqrt`: 7 of 2060
subnormal-range inputs differ. - `filtfilt` runs df2t at every length,
not MATLAB’s `filter` order for 17 or more taps. Its callers use short
filters, where both orders are the same. - Full-length outputs that are
close but not identical on macOS arm64. The worst errors are
`MeanBasedSignal` 4.1e-6 of the peak (9.6e-6 at 50 kHz), `iaif_ola`
2.0e-8, `complex_cepstrum` 5.4e-8, sinusoidal and HMPD phases up to 1e-9
rad, and `Rd` 2.5e-4 (Brent search). They come from the sites above, but
each output has not been traced to a site.
