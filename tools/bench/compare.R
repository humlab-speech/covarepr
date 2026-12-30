#!/usr/bin/env Rscript
# Manual performance gate: compare two stage tables (tools/bench/bench_stages.R output) or
# two bench_numerics tables and fail if any matched benchmark got more than max_ratio slower.
# Usage: Rscript tools/bench/compare.R <before.csv> <after.csv> [max_ratio=2]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: compare.R <before.csv> <after.csv> [max_ratio]", call. = FALSE)
before <- utils::read.csv(args[1], stringsAsFactors = FALSE, check.names = FALSE)
after <- utils::read.csv(args[2], stringsAsFactors = FALSE, check.names = FALSE)
max_ratio <- if (length(args) >= 3) as.numeric(args[3]) else 2
if (!is.finite(max_ratio) || max_ratio <= 0) stop("max_ratio must be positive", call. = FALSE)
is_stage <- all(c("function", "file", "r_s") %in% names(after))
if (is_stage) {
  key <- function(d) paste(d[["function"]], d$file, sep = "|")
  before_s <- before$r_s; after_s <- after$r_s
} else {
  key <- function(d) paste(d$benchmark, d$case, d$n, d$threads, d$status, sep = "|")
  before_s <- before$median_s; after_s <- after$median_s
}
kb <- key(before); ka <- key(after)
common <- intersect(kb, ka)
if (!length(common)) stop("no matching rows between the two tables", call. = FALSE)
ib <- match(common, kb); ia <- match(common, ka)
ratio <- after_s[ia] / before_s[ib]
tab <- data.frame(benchmark = common, before_s = before_s[ib], after_s = after_s[ia],
                  ratio = round(ratio, 3), stringsAsFactors = FALSE)
tab <- tab[order(-tab$ratio), ]
print(tab, row.names = FALSE)
bad <- tab[is.finite(tab$ratio) & tab$ratio > max_ratio, ]
if (nrow(bad)) {
  cat(sprintf("FAIL: %d benchmarks are more than %gx slower:\n", nrow(bad), max_ratio))
  print(bad, row.names = FALSE)
  quit(status = 1)
}
cat(sprintf("OK: none of %d matched benchmarks is more than %gx slower\n", nrow(tab), max_ratio))
