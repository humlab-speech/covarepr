<!-- DRAFT for https://github.com/covarep/covarep/issues - not submitted -->

# `ishi_creak_detection`: band-pass filter is unstable for fs >= 22.05 kHz, output up to 1e289

## Summary

`glottalsource/creaky_voice_detection/private/ishi_creak_detection.m` designs the 100-1500 Hz
Butterworth band-pass in transfer-function (`b, a`) form:

```matlab
Rp = 3; Rs = 40;
Wp = [100 1500]/(fs/2);
Ws = [50 3000]/(fs/2);
[n,Wn] = buttord(Wp,Ws,Rp,Rs);    % n = 7, i.e. a 14th-order band-pass
[b,a]=butter(n,Wn);
x_filt=filtfilt(b,a,x);
```

At sampling rates of 22.05 kHz and above, the rounded coefficients `a` have roots outside the unit
circle, so the filter is unstable and `x_filt` grows without bound. No error is raised.
`detect_creaky_voice` runs this at the rate of the input signal. `x_filt` is what the very
short-term power contour, and hence the power-peak (PwP) parameter, is computed from, so those
features (inputs to the creak classifier) are not meaningful at these rates.

## Measurements

MATLAB R2025b, Signal Processing Toolbox, macOS arm64. The test signal is samples 8001:12000 of
`howtos/arctic_a0007.wav` (peak 0.29), filtered with the design for each `fs`.

| fs (Hz) | largest `abs(roots(a))`* | `max(abs(filtfilt(b,a,x)))` | same design as second-order sections* |
|---|---|---|---|
| 8000 | 0.9853 | 0.245 | 0.245 |
| 11025 | 0.9894 | 0.266 | 0.266 |
| 16000 | 0.9928 | 0.267 | 0.267 |
| 22050 | 1.025 | 3.0e52 | 0.245 |
| 32000 | 1.026 | 1.2e63 | 0.224 |
| 44100 | 1.066 | 1.8e220 | 0.221 |
| 48000 | 1.080 | 1.7e178 | 0.221 |
| 96000 | 1.091 | 1.1e289 | 0.089 |

\* The filtered maxima in the third column are MATLAB output. Root radii (from MATLAB's `a`) and
the last column were computed outside MATLAB with a re-implementation; the last column applies the
sections forward and backward without `filtfilt`'s edge extension.

## To reproduce

From the repository root, after `startup`:

```matlab
x = audioread('howtos/arctic_a0007.wav'); x = x(8001:12000);
for fs = [8000 11025 16000 22050 32000 44100 48000 96000]
    [n,Wn] = buttord([100 1500]/(fs/2), [50 3000]/(fs/2), 3, 40);
    [b,a] = butter(n,Wn);
    fprintf('%6d  n=%d  max|root|=%.4f  max|y|=%.3g\n', fs, n, max(abs(roots(a))), ...
        max(abs(filtfilt(b,a,x))));
end
```

## Suggested fix

Design in zero-pole-gain form and filter with second-order sections:

```matlab
[z,p,k] = butter(n,Wn);
[sos,g] = zp2sos(z,p,k);
x_filt = filtfilt(sos,g,x);
```

This changes results slightly at 8-16 kHz as well (rounding differs from the `b, a` form), and the
bundled creak network was applied with the existing code, so detection output should be compared
before and after. Resampling the input to 16 kHz inside `detect_creaky_voice` would be an
alternative. I have not run either change in MATLAB.

## Related

Other high-order `b, a` designs in the repository have cut-offs close to DC and are ill-conditioned
at high rates. In particular the 480/500 Hz elliptic high-pass in `polarity_reskew.m` is also
unstable at 96 kHz (largest `abs(roots(a))` 1.004; `filtfilt` output peak 3.6e4 for the same
0.29-peak test signal).
The optional high-pass in `hmpd_analysis_harmonic.m` (`opt.highpass`, empty by default) has the
same problem for low cut-offs: at 20 Hz the largest root exceeds 1 from 32 kHz (1.0025 at 96 kHz,
output peak 8.4e5).
