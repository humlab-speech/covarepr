# Phase unwrapping by the Schur-Cohn zero count

Exact unwrapping of the phase of the DFT of a real frame. The number of
zeros outside the unit circle, from the modified Schur-Cohn algorithm,
fixes the unwrapped phase at the Nyquist frequency; the resolution is
doubled until the two agree.

## Usage

``` r
cvp_drugmanunwrapping(x, Nfft = NULL)
```

## Arguments

- x:

  Real signal frame, a numeric vector.

- Nfft:

  Number of phase samples (default: next power of two of `length(x)`);
  an odd value is raised by one with a message.

## Value

The unwrapped phase, starting at 0, `Nfft` values for bins `0 ..` just
below the sampling rate.

## Details

The recursion draws one random number in the degenerate case of a
reflection coefficient of exactly magnitude one, so results there depend
on the random seed.

Based on Drugman and Stylianou (2015) .

## References

Drugman T, Stylianou Y (2015). “Fast and accurate phase unwrapping.” In
*Proceedings of Interspeech*.

## See also

Other spectral analysis:
[`cvp_fcht()`](https://humlab-speech.github.io/covarepr/reference/cvp_fcht.md),
[`cvp_fchtgram()`](https://humlab-speech.github.io/covarepr/reference/cvp_fchtgram.md),
[`cvp_gba2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_gba2hspec.md)
