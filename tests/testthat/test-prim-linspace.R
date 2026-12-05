test_that("linspace is bit-exact", {
  for (case in fx_cases("linspace")) {
    f <- fx_load("linspace", case)
    expect_identical(cvp_linspace(f$a, f$b, f$n), as.vector(f$y), info = case)
  }
})
