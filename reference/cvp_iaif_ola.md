# Glottal inverse filtering in fixed frames

Applies
[`cvp_iaif()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif.md)
to overlapping frames of fixed length and combines them by windowed
overlap-add. Needs no closure instants.

## Usage

``` r
cvp_iaif_ola(
  x,
  fs,
  winLen = NULL,
  winShift = NULL,
  p_vt = NULL,
  p_gl = NULL,
  d = 0.99,
  hpfilt = 1
)
```

## Arguments

- x:

  Speech signal, a numeric vector.

- fs:

  Sampling rate in Hz, above 200.

- winLen:

  Frame length in samples; 25 ms by default.

- winShift:

  Frame shift in samples; 5 ms by default. Successive frames start
  `winShift - 1` samples apart, as in COVAREP.

- p_vt:

  Order of the vocal tract model; `2 * round(fs / 2000) + 4` by default.

- p_gl:

  Order of the glottal source model; `2 * round(fs / 4000)` by default.

- d:

  Coefficient of the leaky integrator, close to but below 1.

- hpfilt:

  How many times to apply the high-pass filter that removes low
  frequency noise; `0` for none.

## Value

A list with

- g:

  glottal flow, as long as `x`.

- gd:

  derivative of the glottal flow, as long as `x`.

- a:

  vocal tract coefficients, a matrix with one column per frame.

- ag:

  glottal source coefficients, a matrix with one column per frame.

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
[`cvp_iaif()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif.md),
[`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)

## Examples

``` r
fs <- 16000
pulses <- as.numeric(seq_len(fs / 2) %% 133 == 0)
speech <- as.numeric(stats::filter(pulses, c(1.8, -0.9), method = "recursive"))
flow <- cvp_iaif_ola(speech, fs)
plot(flow$g[1001:1400], type = "l", ylab = "glottal flow")
```
