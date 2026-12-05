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

| fs (Hz) | largest `abs(roots(a))` | `max(abs(filtfilt(b,a,x)))` | `max(abs(filtfilt(sos,g,x)))` (see fix) |
|---|---|---|---|
| 8000 | 0.9853 | 0.245 | 0.245 |
| 11025 | 0.9894 | 0.266 | 0.266 |
| 16000 | 0.9940 | 0.267 | 0.267 |
| 22050 | 1.0158 | 3.0e52 | 0.272 |
| 32000 | 1.0488 | 1.2e63 | 0.443 |
| 44100 | 1.0762 | 1.8e220 | 0.229 |
| 48000 | 1.0783 | 1.7e178 | 0.222 |
| 96000 | 1.1189 | 1.1e289 | 0.991 (edge transient at sample 21; 0.188 over samples 1001:3000) |

MATLAB also warns "Matrix is close to singular or badly scaled" from `filtfilt` for some of these.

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

With this change the filter is stable at all the rates above (largest pole radius 0.9988). It also
changes results where the current filter is stable: over samples 1001:3000 the two forms differ by
at most 1.9e-7 at 8 kHz, 3.1e-5 at 11025 Hz and 2.9e-3 (about 1 % of the peak) at 16 kHz, and by up
to 0.022 including the edges, where `filtfilt` also treats the two forms differently. The
bundled creak network was applied with the existing code, so detection output should be compared
before and after. Resampling the input to 16 kHz inside `detect_creaky_voice` would be an
alternative; I have not tried it.

## Related

Other high-order `b, a` designs in the repository have cut-offs close to DC and are ill-conditioned
at high rates. In particular the 480/500 Hz elliptic high-pass in `polarity_reskew.m` is also
unstable at 96 kHz (largest `abs(roots(a))` 1.0034; `filtfilt` output peak 3.6e4 for the same
0.29-peak test signal).
The optional high-pass in `hmpd_analysis_harmonic.m` (`opt.highpass`, empty by default) has the
same problem for low cut-offs: at 20 Hz the largest root exceeds 1 at 44.1 kHz (1.0014), 48 kHz
(1.0003) and 96 kHz (1.0042, output peak 8.4e5).
