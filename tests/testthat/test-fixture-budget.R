# Budget for committed fixtures (plan 2026-12-13, F6). Sizes are apparent bytes, not disk blocks.
legacy <- c("audio", "chain", "gci_sedreams", "iaif", "iaif_gci", "iaif_ola", "iir", "inputs", "interp",
            "levinson_frames", "linspace", "lpc", "lpcresidual", "maxlpresidual", "net", "opt", "peaks",
            "pitch_srh", "polarity_reskew", "resample", "selftest", "stats", "windows", "fft", "filter")
test_that("committed fixtures stay within budget", {
  root <- fx_root()
  skip_if_not(dir.exists(root))
  size <- function(d) sum(file.size(list.files(d, recursive = TRUE, full.names = TRUE)))
  groups <- list.dirs(root, recursive = FALSE)
  sz <- stats::setNames(vapply(groups, size, 0), basename(groups))
  expect_lte(sum(sz), 50 * 2^20)
  new <- sz[!names(sz) %in% legacy]
  expect_true(all(new <= 2 * 2^20), info = paste("over 2 MB:", paste(names(new)[new > 2 * 2^20], collapse = ", ")))
})
