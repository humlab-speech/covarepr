# Voice quality parameters from the glottal flow

Normalised amplitude quotient (NAQ), quasi-open quotient (QOQ), the
level difference between the first two harmonics (H1H2), the harmonic
richness factor (HRF) and the parabolic spectral parameter (PSP), one
value per glottal closure instant.

## Usage

``` r
cvp_get_vq_params(gf, gfd, fs, GCI)
```

## Arguments

- gf:

  Glottal flow, e.g. `g` from
  [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md).

- gfd:

  Glottal flow derivative (`gd` from
  [`cvp_iaif_gci()`](https://humlab-speech.github.io/covarepr/reference/cvp_iaif_gci.md)),
  as long as `gf`.

- fs:

  Sampling rate in Hz; it must be a whole number.

- GCI:

  Glottal closure instants in seconds (see
  [`cvp_gci_sedreams()`](https://humlab-speech.github.io/covarepr/reference/cvp_gci_sedreams.md));
  at least two.

## Value

A list `NAQ`, `QOQ`, `H1H2`, `HRF`, `PSP`; each a matrix with one row
per instant and two columns: the time and the value. As in COVAREP, the
time is the 1-based sample number divided by `fs`, one sample later than
the instant given. Instants whose period lies outside 20-500 Hz give 0,
and PSP of the first instant is 0.

## Details

Based on Alku et al. (2002); Alku et al. (1997); Hacki (1989) .

## References

Alku P, Bäckström T, Vilkman E (2002). “Normalized amplitude quotient
for parametrization of the glottal flow.” *Journal of the Acoustical
Society of America*, **112**(2), 701–710.  
  
Alku P, Strik H, Vilkman E (1997). “Parabolic spectral parameter – a new
method for quantification of the glottal flow.” *Speech Communication*,
**22**, 69–79.  
  
Hacki T (1989). “Klassifizierung von Glottisdysfunktionen mit Hilfe der
Elektroglottographie.” *Folia Phoniatrica*, **41**, 43–48.

## See also

Other voice quality:
[`cvp_cpp()`](https://humlab-speech.github.io/covarepr/reference/cvp_cpp.md),
[`cvp_detect_creaky_voice()`](https://humlab-speech.github.io/covarepr/reference/cvp_detect_creaky_voice.md),
[`cvp_mdq()`](https://humlab-speech.github.io/covarepr/reference/cvp_mdq.md),
[`cvp_peakslope()`](https://humlab-speech.github.io/covarepr/reference/cvp_peakslope.md),
[`cvp_se_vq()`](https://humlab-speech.github.io/covarepr/reference/cvp_se_vq.md)
