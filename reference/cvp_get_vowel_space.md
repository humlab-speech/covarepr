# Vowel space area ratio

Clusters the first two formants of a speaker with k-means started at
reference vowels and returns the area spanned by the clusters nearest to
the corner vowels, relative to the area of the reference vowels.

## Usage

``` r
cvp_get_vowel_space(
  formant_data,
  gender = 1,
  mode = "triangle",
  scaling = FALSE
)
```

## Arguments

- formant_data:

  Matrix with one row per observation and the formants in the columns,
  at least two, e.g. `formantPeaks` from
  [`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md).

- gender:

  `1` male (default), `0` female, `2` child.

- mode:

  `"triangle"` (default) or `"polygon"`.

- scaling:

  Bark-scale the formants before clustering.

## Value

A list: `ratio` and the 12 `centroids`. Fewer than 1000 observations
inside the plausible range give a warning, `ratio = 0` and no centroids.

## Details

Based on Sandoval et al. (2013); Scherer et al. (2015); Liu et al.
(2005); Lindblom (1990); Hillenbrand et al. (1995) .

## References

Hillenbrand J, Getty LA, Clark MJ, Wheeler K (1995). “Acoustic
characteristics of American English vowels.” *Journal of the Acoustical
Society of America*, **97**(5), 3099–3111.  
  
Lindblom B (1990). “Explaining phonetic variation: a sketch of the H&H
theory.” In *Speech Production and Speech Modelling*, 403–439. Kluwer.  
  
Liu H, Tsao F, Kuhl PK (2005). “The effect of reduced vowel working
space on speech intelligibility in Mandarin-speaking young adults with
cerebral palsy.” *Journal of the Acoustical Society of America*,
**117**(6), 3879–3889.  
  
Sandoval S, Berisha V, Utianski RL, Liss JM, Spanias A (2013).
“Automatic assessment of vowel space area.” *Journal of the Acoustical
Society of America*, **134**(5), EL477–EL483.  
  
Scherer S, Morency L, Gratch J, Pestian J (2015). “Reduced vowel space
is a robust indicator of psychological distress: a cross-corpus
analysis.” In *Proceedings of the IEEE International Conference on
Acoustics, Speech, and Signal Processing (ICASSP)*.

## See also

Other formant and cepstral analysis:
[`cvp_complex_cepstrum()`](https://humlab-speech.github.io/covarepr/reference/cvp_complex_cepstrum.md),
[`cvp_formant_cgdzp()`](https://humlab-speech.github.io/covarepr/reference/cvp_formant_cgdzp.md),
[`cvp_maximum_voiced_frequency()`](https://humlab-speech.github.io/covarepr/reference/cvp_maximum_voiced_frequency.md),
[`cvp_modified_group_delay_feature()`](https://humlab-speech.github.io/covarepr/reference/cvp_modified_group_delay_feature.md)
