# Short-time fan-chirp transform

Fan-chirp transform of successive windowed frames, with the chirp rate
of each frame taken from the slope of an F0 track.

## Usage

``` r
cvp_fchtgram(x, win, noverlap, dftlen, fs, f0s)
```

## Arguments

- x:

  Signal, a numeric vector.

- win:

  Window, of odd length.

- noverlap:

  Overlap of successive frames in samples.

- dftlen:

  Even number of bins, at least the window length.

- fs:

  Sampling rate in Hz.

- f0s:

  Matrix with two columns, time in s and F0 in Hz, at least two rows.

## Value

A list: `X`, the complex spectrogram (`dftlen / 2 + 1` rows, one column
per frame); `F`, the bin frequencies; `T`, the window centres in s; and
`as`, the relative F0 slope of each frame divided by `fs`.

## Details

Based on Kepesi and Weruaga (2006) .

## References

Kepesi M, Weruaga L (2006). “Adaptive chirp-based time-frequency
analysis of speech signals.” *Speech Communication*, **48**(5), 474–492.

## See also

Other spectral analysis:
[`cvp_drugmanunwrapping()`](https://humlab-speech.github.io/covarepr/reference/cvp_drugmanunwrapping.md),
[`cvp_fcht()`](https://humlab-speech.github.io/covarepr/reference/cvp_fcht.md),
[`cvp_gba2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_gba2hspec.md)
