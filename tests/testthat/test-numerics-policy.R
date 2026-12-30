numerics_src_root <- function() {
  for (d in c(testthat::test_path("..", ".."), testthat::test_path("..", "..", "00_pkg_src", "covarepr"))) {
    if (file.exists(file.path(d, "DESCRIPTION")) && dir.exists(file.path(d, "src"))) {
      return(normalizePath(d, mustWork = TRUE))
    }
  }
  NULL
}

test_that("numerics backend is the vendored one", {
  info <- covarepr:::cvp_numerics_info()
  expect_equal(info$fft, "fftw-3.3.8")
  expect_equal(info$libm, "fdlibm-5.3")
})

test_that("src/ has no direct libm calls for fdlibm-exact functions", {
  root <- numerics_src_root()
  skip_if(is.null(root), "source package tree not available")
  files <- list.files(file.path(root, "src"), pattern = "\\.(cpp|h)$", full.names = TRUE)
  fns <- "cos|sin|tan|atan|asin|acos|tanh|exp|log|log10|pow|hypot"
  pats <- c(
    sprintf("std::(%s)\\b", fns),
    "arma::(cos|sin|exp|log|log10|pow)\\b",
    sprintf("(^|[^[:alnum:]_:.>])(%s)[[:space:]]*\\(", fns)
  )
  hits <- character()
  for (f in files) {
    lines <- readLines(f, warn = FALSE)
    lines <- sub("//.*$", "", lines)
    for (p in pats) {
      i <- grep(p, lines, perl = FALSE)
      if (length(i)) hits <- c(hits, sprintf("%s:%d: %s", basename(f), i, trimws(lines[i])))
    }
  }
  expect_length(unique(hits), 0L)
})
