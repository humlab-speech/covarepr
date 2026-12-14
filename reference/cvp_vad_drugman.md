# Voice activity detection by merging source and filter information

Combines three neural networks, on mel cepstra, on the features of
Sadjadi and Hansen, and on cepstral peak prominence and residual
harmonics, into a speech presence probability every 10 ms. The signal is
resampled to 16 kHz.

## Usage

``` r
cvp_vad_drugman(wave, fs)
```

## Arguments

- wave:

  Speech signal, a numeric vector; scaled to a peak of 1 if it exceeds
  it.

- fs:

  Sampling rate in Hz.

## Value

A list: `Outs_Final`, the probability (geometric mean of the three
networks), `Outs_MFCC`, `Outs_Sadjadi` and `Outs_New`, the individual
outputs, and `t`, the frame times in seconds.

## Details

Based on Drugman et al. (2015) .

## References

Drugman T, Stylianou Y, Kida Y, Akamine M (2015). “Voice activity
detection: merging source and filter-based information.” *IEEE Signal
Processing Letters*, **23**(2), 252–256.

## See also

Other voice activity detection:
[`cvp_vad_mfcc()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_mfcc.md),
[`cvp_vad_srh()`](https://humlab-speech.github.io/covarepr/reference/cvp_vad_srh.md)
