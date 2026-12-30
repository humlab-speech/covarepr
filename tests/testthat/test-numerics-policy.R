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
  # the shim itself defines cvp::cos etc.; pocketfft is vendored and goes away with the FFTW swap
  files <- files[!basename(files) %in% c("prim_libm.h", "pocketfft_hdronly.h")]
  fns <- "cos|sin|tan|atan|atan2|asin|acos|tanh|sinh|cosh|exp|expm1|log|log1p|log10|pow|hypot|arg|polar|log2|erf|erfc|acosh|asinh|atanh|cbrt"
  pats <- c(
    sprintf("std::(%s)\\b", fns),
    sprintf("(^|[^[:alnum:]_])::(%s)[[:space:]]*\\(", fns),
    "arma::(cos|sin|exp|log|log10|pow)\\b",
    sprintf("(^|[^[:alnum:]_:.>])(%s)[[:space:]]*\\(", fns)
  )
  hits <- character()
  for (f in files) {
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    txt <- gsub("/\\*.*?\\*/", "", txt, perl = TRUE)   # block comments (keep nothing; line numbers shift)
    lines <- sub("//.*$", "", strsplit(txt, "\n", fixed = TRUE)[[1]])
    for (p in pats) {
      i <- grep(p, lines, perl = FALSE)
      if (length(i)) hits <- c(hits, sprintf("%s:%d: %s", basename(f), i, trimws(lines[i])))
    }
  }
  # Documented non-exact sites: file, text on the line, reason
  allow <- list(
    list("alg_sinusoidal.cpp", "std::log2(", "ceil(log2(winlen)): only the integer ceiling is used, exact at powers of two"))
  # Not flagged by the patterns, documented here: prim_iir.cpp arc_jac_sc1 computes imag(asin(i*y)) as asinh written with
  # cvp::log/log1p (not fdlibm's s_asinh); 1487 of 60000 probed inputs differ from MATLAB (tools/numerics/README.md).
  for (a in allow) hits <- hits[!(startsWith(hits, paste0(a[[1]], ":")) & grepl(a[[2]], hits, fixed = TRUE))]
  expect_length(unique(hits), 0L)
})
