# Fan-chirp transform

Spectrum of a short, usually windowed, signal on a fan of chirps instead
of parallel sinusoids, so that harmonics of a gliding F0 stay sharp.
Direct evaluation, cost proportional to `N * length(x)`.

## Usage

``` r
cvp_fcht(x, ahat, N = length(x), ks = numeric(0))
```

## Arguments

- x:

  Short signal, a numeric vector.

- ahat:

  Relative F0 slope divided by the sampling rate, `a / fs`.

- N:

  Number of bins; at least `length(x)` (default `length(x)`).

- ks:

  Bin indices to compute; default all, in FFT order.

## Value

Complex vector of the transform.

## Details

Based on Weruaga and Kepesi (2007) .

## References

Weruaga L, Kepesi M (2007). “The fan-chirp transform for non-stationary
harmonic signals.” *Signal Processing*, **87**(6), 1504–1522.

## See also

Other spectral analysis:
[`cvp_drugmanunwrapping()`](https://humlab-speech.github.io/covarepr/reference/cvp_drugmanunwrapping.md),
[`cvp_fchtgram()`](https://humlab-speech.github.io/covarepr/reference/cvp_fchtgram.md),
[`cvp_gba2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_gba2hspec.md)
