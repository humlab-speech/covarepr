# Windows must be bit-identical to MATLAB R2025b hanning/hamming/blackman (committed: 401; local: 401, 801, 1024).
win_group <- file.path("numerics", "numerics_window")
win_dirs <- function() {
  d <- c(list.dirs(file.path(fx_root(), win_group), recursive = FALSE),
         list.dirs(file.path(dirname(fx_root()), "fixtures-local", win_group), recursive = FALSE))
  d[!duplicated(basename(d))]
}

test_that("windows are bit-identical to MATLAB", {
  dirs <- win_dirs()
  expect_gte(length(dirs), 3L)
  for (d in dirs) {
    case <- basename(d)
    x <- covarepr:::.read_case(d)
     fn <- switch(sub("_.*$", "", case), hanning = covarepr:::cvp_hanning, hamming = covarepr:::cvp_hamming,
                 blackman = covarepr:::cvp_blackman, hann = covarepr:::cvp_hann)
    expect_identical(as.numeric(fn(as.integer(x$n))), as.numeric(x$w), label = case)
  }
})
