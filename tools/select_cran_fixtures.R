# Choose the fixture cases that ship in the CRAN tarball (5 MB limit) and write tools/cran_fixtures.txt.
# Rule: N smallest cases per group + cases named literally in tests + pins + closure over input/audio references.
# A case is any directory under tests/fixtures containing manifest.json; groups can be nested
# (for example tests/fixtures/numerics/numerics_elem/<fn> is the group numerics/numerics_elem).
# Run from the package root: Rscript tools/select_cran_fixtures.R [N=1]
library(jsonlite)
 args <- commandArgs(TRUE)
n_keep <- if (length(args)) as.integer(args[1]) else 1L
root <- "tests/fixtures"
dsize <- function(d) sum(file.size(list.files(d, recursive = TRUE, full.names = TRUE)))

all <- list.dirs(root, recursive = TRUE, full.names = FALSE)
case_dirs <- all[file.exists(file.path(root, all, "manifest.json"))]
# inputs and audio are shipped through the reference closure below, not by the per-group rule
case_dirs <- case_dirs[!grepl("^(inputs|audio)(/|$)", case_dirs)]

# group = directory of the case relative to tests/fixtures (nested groups included)
groups <- unique(dirname(case_dirs))
keep <- character()
for (g in groups) {
  rel <- case_dirs[dirname(case_dirs) == g]
  sz <- vapply(rel, function(c) dsize(file.path(root, c)), numeric(1))
  keep <- c(keep, rel[order(sz, rel)][seq_len(min(n_keep, length(rel)))])
}

# literal fx_load("group", "case") calls in tests
src <- unlist(lapply(list.files("tests/testthat", pattern = "\\.R$", full.names = TRUE), readLines, warn = FALSE))
lit <- regmatches(src, gregexpr("fx_load\\(\"[A-Za-z_0-9./]+\", *\"[^\"]+\"\\)", src))
lit <- unique(unlist(lit))
lit <- sub("^fx_load\\(\"([^\"]+)\", *\"([^\"]+)\"\\)$", "\\1/\\2", lit)
# cases tests need that the literal scan misses (found by running the suite on a pruned tarball)
pins <- readLines("tools/cran_pins.txt")
pins <- pins[nzchar(pins)]
stopifnot(all(dir.exists(file.path(root, pins))))
keep <- union(keep, c(pins, lit[dir.exists(file.path(root, lit))]))

# inputs referenced by kept cases (fields$id, meta$input), then audio referenced by those inputs
refs <- function(dirs, key) {
  out <- character()
  for (d in dirs) {
    m <- fromJSON(file.path(root, d, "manifest.json"), simplifyVector = FALSE)
    v <- key(m)
    if (length(v)) out <- c(out, v)
  }
  unique(out)
}
 id_of <- function(m) {
  v <- c(m$fields$id$value, unlist(m$meta$input))
  v <- v[is.character(v) & nzchar(v)]
  unname(v)
 }
inp <- refs(keep, id_of)
inp_dirs <- file.path("inputs", inp)
inp_dirs <- inp_dirs[dir.exists(file.path(root, inp_dirs))]
aud <- file.path("audio", refs(inp_dirs, function(m) m$fields$source$value))
keep <- unique(c(keep, inp_dirs, aud[dir.exists(file.path(root, aud))]))

writeLines(sort(keep), "tools/cran_fixtures.txt")
tot <- sum(vapply(keep, function(d) dsize(file.path(root, d)), numeric(1)))
cat(sprintf("kept %d cases, %.2f MB\n", length(keep), tot / 2^20))
