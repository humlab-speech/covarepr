# Choose the fixture cases that ship in the CRAN tarball (5 MB limit) and write tools/cran_fixtures.txt.
# Rule: N smallest cases per group + cases named literally in tests + closure over input/audio references.
# Run from the package root: Rscript tools/select_cran_fixtures.R [N=2]
library(jsonlite)
n_keep <- as.integer(commandArgs(TRUE)[1] %||% 2L)
root <- "tests/fixtures"
dsize <- function(d) sum(file.size(list.files(d, full.names = TRUE)))
groups <- setdiff(list.dirs(root, recursive = FALSE, full.names = FALSE), c("inputs", "audio"))

keep <- character()
for (g in groups) {
  cs <- list.files(file.path(root, g))
  cs <- cs[file.exists(file.path(root, g, cs, "manifest.json"))]
  if (!length(cs)) next
  sz <- vapply(cs, function(c) dsize(file.path(root, g, c)), numeric(1))
  keep <- c(keep, file.path(g, cs[order(sz, cs)][seq_len(min(n_keep, length(cs)))]))
}

# literal fx_load("group", "case") calls in tests
src <- unlist(lapply(list.files("tests/testthat", pattern = "\\.R$", full.names = TRUE), readLines, warn = FALSE))
lit <- regmatches(src, gregexpr("fx_load\\(\"[A-Za-z_0-9.]+\", *\"[^\"]+\"\\)", src))
lit <- unique(unlist(lit))
lit <- sub("^fx_load\\(\"([^\"]+)\", *\"([^\"]+)\"\\)$", "\\1/\\2", lit)
# cases tests need that the literal scan misses (found by running the suite on a pruned tarball)
pins <- readLines("tools/cran_pins.txt")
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
id_of <- function(m) c(m$fields$id$value, unlist(m$meta$input))
inp <- refs(keep, id_of)
inp_dirs <- file.path("inputs", inp)
inp_dirs <- inp_dirs[dir.exists(file.path(root, inp_dirs))]
aud <- file.path("audio", refs(inp_dirs, function(m) m$fields$source$value))
keep <- unique(c(keep, inp_dirs, aud[dir.exists(file.path(root, aud))]))

writeLines(sort(keep), "tools/cran_fixtures.txt")
tot <- sum(vapply(keep, function(d) dsize(file.path(root, d)), numeric(1)))
cat(sprintf("kept %d cases, %.2f MB\n", length(keep), tot / 2^20))
