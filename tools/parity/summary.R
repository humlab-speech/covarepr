#!/usr/bin/env Rscript
# Error statistics of every MATLAB comparison in the parity tests, for the fidelity article
# (vignettes/articles/fidelity-performance.Rmd). Runs tests/testthat/test-{alg,prim}-*.R with a hook in
# expect_parity() that logs the comparison, whether or not it passes.
#   Rscript tools/parity/summary.R [out.csv] [library]
# Tier follows CVP_PARITY (core by default, the committed fixtures). `library` holds an installed
# (optimised) covarepr; default is the user library. Writes tools/reports/parity_core.csv.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[[1]] else "tools/reports/parity_core.csv"
if (length(args) >= 2) .libPaths(c(args[[2]], .libPaths()))
library(covarepr)
source("tests/testthat/helper-metrics.R")   # parity_stats(): base R only

rows <- list()
cur <- new.env()
test_desc <- function() {
  d <- NA_character_
  for (cl in sys.calls()) {
    if (is.call(cl) && grepl("(^|::)test_that$", paste(deparse(cl[[1]]), collapse = "")) && is.character(cl[[2]])) d <- cl[[2]]
  }
  d
}
options(covarepr.parity_hook = function(label, actual, expected, rel, abs) {
  s <- parity_stats(actual, expected)
  e <- Mod(as.vector(expected))
  s$peak <- if (any(is.finite(e))) max(e[is.finite(e)]) else 0
  # largest tolerance the test grants, as a fraction of the reference peak
  s$tol_rel_peak <- if (s$peak > 0) max(rel * e[is.finite(e)] + abs, na.rm = TRUE) / s$peak else NA_real_
  s$exact_required <- rel == 0 && abs == 0
  s$file <- cur$file; s$test <- test_desc(); s$label <- label
  rows[[length(rows) + 1]] <<- s
})

files <- list.files("tests/testthat", "^test-(alg|prim|contract|wrapper|numerics).*\\.R$", full.names = TRUE)
failed <- 0
for (f in files) {
  cur$file <- sub("^test-(.*)\\.R$", "\\1", basename(f))
  r <- testthat::test_file(f, reporter = "silent", package = "covarepr", load_package = "installed", stop_on_failure = FALSE)
  failed <- failed + sum(as.data.frame(r)$failed)
}
d <- do.call(rbind, rows)
d$note[is.na(d$note)] <- ""
d$tier <- Sys.getenv("CVP_PARITY", "core")
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(d, out, row.names = FALSE)
cat(sprintf("wrote %s: %d comparisons from %d test files; %d values; %d bit-identical outputs\n", out, nrow(d), length(files),
            sum(d$n), sum(d$n_diff == 0, na.rm = TRUE)))
if (failed) warning(failed, " expectations failed: the table includes comparisons outside their bounds", call. = FALSE)
