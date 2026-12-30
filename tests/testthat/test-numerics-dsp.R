# filter (long FIR, 512-output chunks), firls, kaiser (besseli) and resample must be bit-identical to MATLAB R2025b.
# Fixtures: tools/matlab/fx_numerics_dsp.m. The Kaiser windows are committed; the rest is local (CVP_PARITY=full).
dsp_group <- file.path("numerics", "numerics_dsp")
dsp_local <- function() file.path(dirname(fx_root()), "fixtures-local", dsp_group)
dsp_cases <- function(prefix) {
  skip_if(fx_tier() == "core" || !dir.exists(dsp_local()), "needs CVP_PARITY=full and tests/fixtures-local")
  d <- list.files(dsp_local(), pattern = paste0("^", prefix, "_"), full.names = TRUE)
  expect_gt(length(d), 0L)
  stats::setNames(lapply(d, covarepr:::.read_case), basename(d))
}

test_that("Kaiser windows are bit-identical to MATLAB", {
  skip_if(is.null(fx_find_case(dsp_group, "kaiser")), "numerics_dsp fixtures not shipped")
  d <- fx_load(dsp_group, "kaiser")
  full <- file.path(dsp_local(), "kaiser")
  if (fx_tier() != "core" && dir.exists(full)) d <- covarepr:::.read_case(full)
  for (nm in grep("^k[0-9]", names(d), value = TRUE)) {
    nb <- as.numeric(strsplit(sub("^k", "", nm), "_")[[1]])
    expect_identical(as.numeric(cvp_kaiser(nb[1], nb[2])), as.numeric(d[[nm]]), label = nm)
  }
})

test_that("long FIR filters are bit-identical to MATLAB across chunks", {
  for (f in dsp_cases("filter")) expect_identical(as.numeric(cvp_filter(f$b, 1, f$x)), as.numeric(f$y))
})

test_that("iaif high-pass firls and resample are bit-identical to MATLAB", {
  for (f in dsp_cases("firls")) expect_identical(as.numeric(cvp_firls(f$N, f$F, c(0, 0, 1, 1), c(1, 1))), as.numeric(f$h))
  for (f in dsp_cases("resample")) expect_identical(as.numeric(cvp_resample(f$x, f$p, f$q)), as.numeric(f$y))
})
