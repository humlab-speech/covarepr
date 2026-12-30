# Random wrapped normal angles

Draws by inverting the numerically integrated wrapped normal cdf at
uniform random numbers (R's generator; `set.seed` applies). The cdf
takes about a second to compute; `pregen = TRUE` keeps an inverse table
for the session.

## Usage

``` r
cvp_wrappednormrnd(mu, sigma, n, pregen = FALSE)
```

## Arguments

- mu, sigma:

  Mean and standard deviation.

- n:

  Number of draws.

- pregen:

  Use the cached inverse-cdf table (coarser, much faster after the first
  call).

## Value

Angles in `[-pi, pi]`.

## See also

Other spectrum and wrapped-normal utilities:
[`cvp_circmap()`](https://humlab-speech.github.io/covarepr/reference/cvp_circmap.md),
[`cvp_delay2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_delay2spec.md),
[`cvp_fwcep2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_fwcep2hspec.md),
[`cvp_hspec2fwcep()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2fwcep.md),
[`cvp_hspec2spec()`](https://humlab-speech.github.io/covarepr/reference/cvp_hspec2spec.md),
[`cvp_replacezeros()`](https://humlab-speech.github.io/covarepr/reference/cvp_replacezeros.md),
[`cvp_spec2hspec()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec2hspec.md),
[`cvp_spec_derivative()`](https://humlab-speech.github.io/covarepr/reference/cvp_spec_derivative.md),
[`cvp_wrappednormestim()`](https://humlab-speech.github.io/covarepr/reference/cvp_wrappednormestim.md)
