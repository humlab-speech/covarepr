# Elementary functions must be bit-identical to MATLAB R2025b (fdlibm 5.3). Committed subset by default,
# the full 20000-input set under CVP_PARITY=full.
elem_dir <- file.path("numerics", "numerics_elem")
elem_fns <- c("cos", "sin", "tan", "atan", "atan2", "asin", "acos", "tanh", "sinh", "cosh", "exp", "expm1",
              "log", "log1p", "log10", "pow", "pow_scalar", "hypot", "cabs")

test_that("elementary functions are bit-identical to MATLAB", {
  for (case in elem_fns) {
    d <- fx_load(elem_dir, case)
    full <- file.path(dirname(fx_root()), "fixtures-local", elem_dir, case)
    if (fx_tier() != "core" && dir.exists(full)) d <- covarepr:::.read_case(full)
    fn <- switch(case, pow_scalar = "pow", cabs = "hypot", case)
    y <- if (is.null(d$x2)) numeric(length(d$x)) else as.numeric(d$x2)
    got <- covarepr:::cvp_elem_raw(fn, as.numeric(d$x), y)
    expect_identical(got, as.numeric(d$y), label = case)
  }
})

test_that("libm backend is fdlibm", {
  expect_equal(covarepr:::cvp_numerics_info()$libm, "fdlibm-5.3")
})
