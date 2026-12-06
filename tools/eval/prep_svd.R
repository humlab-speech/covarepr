# Decode the SVD excerpts listed in svd_excerpts.csv (channel 1 speech, channel 2 EGG) into
# tests/fixtures-local/svd/<id>/ in the fx_save.m bundle format. Git-ignored output (clinical database).
# SVD_SIGNALS: directory holding the FLAC files (default: ../algobench/signals next to this checkout's parent)
root <- Sys.getenv("SVD_SIGNALS", path.expand("~/Documents/src/algobench/signals"))
out <- "tests/fixtures-local/svd"
write_bundle <- function(dir, fields) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  man <- list()
  for (n in names(fields)) {
    v <- as.double(fields[[n]])
    con <- gzfile(file.path(dir, paste0(n, ".bin.gz")), "wb")
    writeBin(v, con, size = 8, endian = "little"); close(con)
    man[[n]] <- list(type = "real", size = c(length(v), 1L))
  }
  writeLines(jsonlite::toJSON(list(matlab = "prep_svd.R", fields = man), auto_unbox = TRUE), file.path(dir, "manifest.json"))
}
ex <- utils::read.csv("tools/eval/svd_excerpts.csv", stringsAsFactors = FALSE)
for (i in seq_len(nrow(ex))) {
  a <- av::read_audio_bin(file.path(root, ex$file[i]), channels = 2)
  fs <- attr(a, "sample_rate")
  m <- matrix(as.numeric(a) / 2^31, ncol = 2, byrow = TRUE)
  first <- 1 + round(ex$start_s[i] * fs)
  last <- if (ex$len_s[i] < 0) nrow(m) else min(nrow(m), first - 1 + round(ex$len_s[i] * fs))
  m <- m[first:last, , drop = FALSE]
  write_bundle(file.path(out, ex$id[i]), list(x = m[, 1], egg = m[, 2], fs = fs))
  cat(sprintf("%-14s %6.2f s  fs %d\n", ex$id[i], nrow(m) / fs, fs))
}
