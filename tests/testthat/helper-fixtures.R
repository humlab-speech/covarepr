# Readers for the MATLAB reference output written by tools/matlab/fx_save.m
fx_root <- function() testthat::test_path("..", "fixtures")

# CVP_PARITY=core (default) runs committed core cases; full adds tests/fixtures-local; all also
# includes any future diagnostic tier. Old manifests have no meta and count as core.
fx_tier <- function() {
  t <- tolower(Sys.getenv("CVP_PARITY", "core"))
  if (!nzchar(t)) t <- "core"
  if (!t %in% c("core", "full", "all")) {
    stop("CVP_PARITY must be core, full or all", call. = FALSE)
  }
  t
}
tier_includes <- function(case_tier, run_tier = fx_tier()) {
  case_tier <- if (is.null(case_tier) || !length(case_tier) || !nzchar(case_tier)) "core" else case_tier
  run_tier <- match.arg(run_tier, c("core", "full", "all"))
  if (run_tier == "all") TRUE
  else if (run_tier == "full") case_tier %in% c("core", "full")
  else case_tier == "core"
}
fx_meta <- function(x) {
  m <- attr(x, "meta")
  if (is.null(m)) list() else m
}
fx_tier_of <- function(x) {
  m <- fx_meta(x)
  t <- m$tier
  if (is.null(t) || !length(t) || !nzchar(t)) "core" else as.character(t)
}

fx_cases <- function(group) {
  cases <- list.files(file.path(fx_root(), group))
  if (!length(cases)) stop("no fixtures for group ", group)
  cases
}

fx_load <- function(group, case) covarepr:::.read_case(file.path(fx_root(), group, case))

# |actual - expected| <= rel * |expected| + abs, with NaN/Inf in the same places
expect_parity <- function(actual, expected, rel = 1e-10, abs = 1e-12,
                          label = deparse(substitute(actual), nlines = 1)) {
  force(label)
  shape <- function(x) {
    d <- dim(x)
    if (is.null(d) || (length(d) == 2 && any(d == 1))) length(x) else d
  }
  problem <- NULL
  both_empty <- length(actual) == 0 && length(expected) == 0  # MATLAB [] is 0x0
  if (!both_empty && !identical(as.integer(shape(actual)), as.integer(shape(expected)))) {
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
