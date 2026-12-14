# Linear prediction with the harmonic structure flattened

Weights the segment by
`1 + 2 * sum_k (I - k) / I * cos(2 pi k / I * f0 / fs * t)` with
`I = ceil(f0 / 100)` (a short-time comb that spreads the harmonics),
then runs `lpc`. `env_fihrzp` first replaces the segment by the
zero-padded autocorrelation-like (inverse transform of the magnitude
spectrum, centred) of its 2048-point transform. With `F0_local <= 0` the
segment is used unchanged.

## Usage

``` r
cvp_env_fihr(Seg, Fs, F0_local, order)

cvp_env_fihrzp(Seg, Fs, F0_local, order)
```

## Arguments

- Seg:

  Segment (vector, treated as one column), already windowed.

- Fs:

  Sampling rate in Hz.

- F0_local:

  f0 of the segment in Hz.

- order:

  Prediction order.

## Value

A list with `LP` (the polynomial, leading 1) and `Energy`
(`sum(Seg^2)`).

## Details

Based on Drugman and Stylianou (2014) .

## References

Drugman T, Stylianou Y (2014). “Fast inter-harmonic reconstruction for
spectral envelope estimation in high-pitched voices.” *IEEE Signal
Processing Letters*, **21**, 1418–1422.
