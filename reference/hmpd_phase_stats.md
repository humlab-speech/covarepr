# Smoothed, mean and deviation of the phase distortion

`cvp_hmpd_phase_smooth` median-filters and Hann-smooths the cosine and
sine of the phase along time (columns are harmonics);
`cvp_hmpd_phase_mean` takes the circular mean over a rectangular window
of `round(nbat/2)*2+1` frames; `cvp_hmpd_phase_deviation` the circular
standard deviation `sqrt(-2 log R)` (0 where `R >= 1`).

## Usage

``` r
cvp_hmpd_phase_smooth(PD, nbat)

cvp_hmpd_phase_mean(PD, nbat)

cvp_hmpd_phase_deviation(PD, nbat)
```

## Arguments

- PD:

  Matrix of phases (rows time, columns harmonics) or a vector.

- nbat:

  Number of analysis instants per period.

## Value

Matrix (or vector) like `PD`.
