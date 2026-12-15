# Contributing to covarepr

Contributions are welcome: please open an issue to discuss bugs,
numerical parity gaps, or feature proposals before sending a pull
request.

## Development checks

Install the package dependencies, then run the test suite and package
check locally:

``` r

# install.packages(c("remotes", "rcmdcheck"))
remotes::install_deps(dependencies = TRUE)
testthat::test_local()
rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), error_on = "error")
```

Parity tests compare against MATLAB fixtures under `tests/fixtures/`.
Full-length fixtures live in the local, git-ignored
`tests/fixtures-local/` directory and can be run with `CVP_PARITY=full`
or `CVP_PARITY=all`.

Keep changes to the C++ implementations accompanied by fixture tests
where possible, and update `QUIRKS.md` when documenting a deliberate
MATLAB-compatibility quirk.

## CRAN tarball size

CRAN limits the tarball to 5 MB, so `bash tools/build_cran.sh` builds
from a pruned fixture subset (`tools/cran_fixtures.txt`, about 4.2 MB,
262 cases). Regenerate the list with
`Rscript tools/select_cran_fixtures.R` after adding fixtures. If a test
names a case the selection misses, add it to `tools/cran_pins.txt`, or
make the test use only the cases that are present. Tests that need the
whole corpus call `skip_if_cran_subset()`. The full corpus still runs in
the repository and in CI.
