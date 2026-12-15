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

# Roots that hold fixtures for the active tier. Committed core cases live in fixtures/;
# full-only cases live in fixtures-local/ (and fixtures-local/parity for diagnostic rate cases).
fx_roots <- function() {
  roots <- fx_root()
  if (tier_includes("full")) {
    roots <- c(roots, file.path(dirname(fx_root()), "fixtures-local"),
               file.path(dirname(fx_root()), "fixtures-local", "svd_parity"))
    if (fx_tier() == "all") roots <- c(roots, file.path(dirname(fx_root()), "fixtures-local", "parity"))
  }
  unique(roots[dir.exists(roots)])
}

fx_manifest_meta <- function(dir) {
  man <- jsonlite::fromJSON(file.path(dir, "manifest.json"))
  if (is.null(man$meta)) list() else man$meta
}

fx_case_dirs <- function(group) {
  dirs <- character(0)
  for (root in fx_roots()) {
    d <- file.path(root, group)
    if (!dir.exists(d)) next
    for (case in list.files(d)) {
      if (!file.exists(file.path(d, case, "manifest.json"))) next
      meta <- fx_manifest_meta(file.path(d, case))
      tier <- if (is.null(meta$tier) || !length(meta$tier) || !nzchar(meta$tier)) "core" else as.character(meta$tier)
      if (tier_includes(tier, fx_tier())) dirs[[case]] <- file.path(d, case)
    }
  }
  dirs
}

fx_cases <- function(group) {
  dirs <- fx_case_dirs(group)
  if (!length(dirs)) stop("no fixtures for group ", group)
  names(dirs)
}

fx_find_case <- function(group, case) {
  for (root in fx_roots()) {
    d <- file.path(root, group, case)
    if (!file.exists(file.path(d, "manifest.json"))) next
    meta <- fx_manifest_meta(d)
    tier <- if (is.null(meta$tier) || !length(meta$tier) || !nzchar(meta$tier)) "core" else as.character(meta$tier)
    if (tier_includes(tier, fx_tier())) return(d)
  }
  NULL
}

fx_load <- function(group, case) {
  d <- fx_find_case(group, case)
  if (is.null(d)) stop("no fixture case ", group, "/", case, " for tier ", fx_tier(), call. = FALSE)
  covarepr:::.read_case(d)
}

# |actual - expected| <= rel * |expected| + abs, with NaN/Inf in the same places
expect_parity <- function(actual, expected, rel = 1e-10, abs = 1e-12,
                          label = deparse(substitute(actual), nlines = 1)) {
  force(label)
  # tools/parity/summary.R sets this option to log what was compared; unset in normal runs
  if (is.function(hook <- getOption("covarepr.parity_hook"))) hook(label, actual, expected, rel, abs)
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

# build_cran.sh ships a fixture subset and drops this marker; tests that need the full corpus skip.
skip_if_cran_subset <- function() {
  testthat::skip_if(file.exists(file.path(fx_root(), "CRAN_SUBSET")), "CRAN fixture subset")
}
