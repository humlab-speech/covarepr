test_that("complex_cepstrum matches MATLAB", {
  for_cases("complex_cepstrum", function(x, fs, f) {
    run <- function() suppressWarnings(cvp_complex_cepstrum(x, fs, as.vector(f$gci), as.vector(f$f0), as.vector(f$vuv)))
    if (nzchar(f$err)) expect_error(run(), "^complex_cepstrum: ", info = f$case)
    else expect_bound(run(), as.vector(f$GlottalSource), "complex_cepstrum", f$case)   # PROPOSED bound, helper-bounds-ccep.R
  }, error = "^complex_cepstrum: ")
})
