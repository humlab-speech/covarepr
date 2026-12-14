# Glottal inverse filtering of one frame

Estimates the glottal flow and the vocal tract filter of a short speech
frame by Iterative Adaptive Inverse Filtering (IAIF). For whole
recordings use
[`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)
or
[`cvp_iaif_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_ola.md).

## Usage

``` r
cvp_iaif(
  x,
  fs,
  p_vt = NULL,
  p_gl = NULL,
  d = 0.99,
  hpfilt = 1,
  hpfilter_in = numeric(0)
)
```

## Arguments

- x:

  Speech frame, a numeric vector, typically 25 to 50 ms.

- fs:

  Sampling rate in Hz, above 200.

- p_vt:

  Order of the vocal tract model; `2 * round(fs / 2000) + 4` by default.

- p_gl:

  Order of the glottal source model; `2 * round(fs / 4000)` by default.

- d:

  Coefficient of the leaky integrator, close to but below 1.

- hpfilt:

  How many times to apply the high-pass filter that removes low
  frequency noise; `0` for none.

- hpfilter_in:

  High-pass filter coefficients to use. By default a filter suited to
  `fs` is designed; pass `hpfilter_out` from an earlier call to reuse
  it.

## Value

A list with

- g:

  glottal flow.

- dg:

  derivative of the glottal flow.

- a:

  vocal tract coefficients, `p_vt + 1` values.

- ag:

  glottal source coefficients, `p_gl + 1` values.

- hpfilter_out:

  the high-pass filter used.

All but `hpfilter_out` are empty if the frame is not longer than `p_vt`.

## Details

Based on Alku (1992) .

## References

Alku P (1992). “Glottal wave analysis with pitch synchronous iterative
adaptive inverse filtering.” *Speech Communication*, **11**(2–3),
109–118.
[doi:10.1016/0167-6393(92)90005-R](https://doi.org/10.1016/0167-6393%2892%2990005-R)
.

## See also

Other glottal inverse filtering:
[`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md),
[`cvp_iaif_ola()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_ola.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
r <- cvp_iaif(speech[1001:1400], fs)
plot(r$g, type = "l", ylab = "glottal flow")
```
