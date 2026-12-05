# Readers for the MATLAB reference output written by tools/matlab/fx_save.m
fx_root <- function() testthat::test_path("..", "fixtures")

fx_cases <- function(group) {
  cases <- list.files(file.path(fx_root(), group))
  if (!length(cases)) stop("no fixtures for group ", group)
  cases
}

fx_load <- function(group, case) {
  dir <- file.path(fx_root(), group, case)
  man <- jsonlite::fromJSON(file.path(dir, "manifest.json"))
  read <- function(file, n) readBin(file.path(dir, file), "double", n, size = 8, endian = "little")
  lapply(stats::setNames(names(man$fields), names(man$fields)), function(name) {
    f <- man$fields[[name]]
    if (f$type == "char") return(as.character(f$value))
    size <- as.integer(f$size)
    n <- prod(size)
    v <- if (f$type == "complex") {
      complex(real = read(paste0(name, ".re.bin"), n), imaginary = read(paste0(name, ".im.bin"), n))
    } else read(paste0(name, ".bin"), n)
    if (length(size) > 2 || !any(size == 1)) {
      if (n > 0 || all(size != 1)) dim(v) <- size
    }
    v
  })
}

# |actual - expected| <= rel * |expected| + abs, with NaN/Inf in the same places
expect_parity <- function(actual, expected, rel = 1e-10, abs = 1e-12) {
  label <- deparse(substitute(actual), nlines = 1)
  shape <- function(x) {
    d <- dim(x)
    if (is.null(d) || (length(d) == 2 && any(d == 1))) length(x) else d
  }
  problem <- NULL
  if (!identical(as.integer(shape(actual)), as.integer(shape(expected)))) {
    problem <- sprintf("shape %s != %s", toString(shape(actual)), toString(shape(expected)))
  } else if (!identical(as.vector(is.na(actual)), as.vector(is.na(expected)))) {
    problem <- sprintf("NaN positions differ (%d vs %d)", sum(is.na(actual)), sum(is.na(expected)))
  } else {
    ok <- !is.na(expected)
    a <- actual[ok]; e <- expected[ok]
    inf <- is.infinite(Mod(e)) | is.infinite(Mod(a))
    if (!all(a[inf] == e[inf])) {
      problem <- "Inf values differ"
    } else {
      err <- Mod(a[!inf] - e[!inf]); bound <- rel * Mod(e[!inf]) + abs
      if (any(err > bound)) {
        i <- which.max(err - bound)
        problem <- sprintf("%d of %d outside tolerance; worst |diff| %.3g (bound %.3g) at expected %s",
                           sum(err > bound), length(err), err[i], bound[i], format(e[!inf][i]))
      }
    }
  }
  testthat::expect(is.null(problem), sprintf("%s: %s", label, problem))
  invisible(actual)
}
