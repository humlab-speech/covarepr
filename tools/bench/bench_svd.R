# bench::mark timings of the covarepr stages on the SVD excerpts, next to MATLAB's (tools/matlab/bench_svd.m).
#   R CMD INSTALL --library=<lib> . && R_LIBS=<lib> Rscript tools/bench/bench_svd.R
# Needs an installed (optimised) build: load_all() compiles without optimisation. Same grid as the MATLAB script:
# h1029_phrase tiled/cut to 1, 2, 5 s at 8, 16, 44.1, 50 kHz, plus every excerpt whole at 16 and 50 kHz.
# Output: tools/reports/bench_svd.csv  (median seconds, iterations/s, allocated MB, MATLAB seconds, MATLAB/R ratio)
library(covarepr)
read <- covarepr:::.read_case
base <- "tests/fixtures-local/svd"
ratio <- list(`8000` = c(4, 25), `16000` = c(8, 25), `44100` = c(441, 500), `50000` = c(1, 1))
signal <- function(id, fs, len) {
  d <- read(file.path(base, id)); x <- d$x
  pq <- ratio[[as.character(fs)]]
  if (pq[1] != pq[2]) x <- covarepr:::cvp_resample(x, pq[1], pq[2])
  if (len > 0) { n <- round(len * fs); x <- rep_len(x, n) }
  as.numeric(x)
}
jobs <- rbind(
  expand.grid(id = "h1029_phrase", fs = c(8000, 16000, 44100, 50000), len = c(1, 2, 5), stringsAsFactors = FALSE),
  expand.grid(id = list.files(base), fs = c(16000, 50000), len = -1, stringsAsFactors = FALSE))
rows <- list()
for (j in seq_len(nrow(jobs))) {
  id <- jobs$id[j]; fs <- jobs$fs[j]
  x <- signal(id, fs, jobs$len[j])
  x <- suppressWarnings(cvp_polarity_reskew(x, fs)) * x
  p <- suppressWarnings(cvp_pitch_srh(x, fs, 50, 500, 10))
  f0 <- ifelse(p$F0s <= 50, 50, p$F0s); v <- p$VUVDecisions == 1 & f0 > 50 & f0 < 500
  f0med <- stats::median(f0[v])
  gci <- suppressWarnings(cvp_gci_sedreams(x, fs, f0med, 1)$gci); gci <- gci[gci > 0]
  gci <- gci[stats::approx(p$time, p$VUVDecisions, xout = gci, method = "constant", rule = 2)$y == 1]
  stages <- list(
    polarity_reskew = function() cvp_polarity_reskew(x, fs),
    pitch_srh = function() cvp_pitch_srh(x, fs, 50, 500, 10),
    gci_sedreams = function() cvp_gci_sedreams(x, fs, f0med, 1),
    iaif_gci = function() cvp_iaif_gci(x, fs, gci),
    lpcresidual = function() cvp_lpcresidual(x, 0.025 * fs, 0.005 * fs, fs / 1000 + 2),
    maxlpresidual = function() cvp_maxlpresidual(x, fs, round(fs / 1000) + 2),
    iaif_ola = function() cvp_iaif_ola(x, fs))
  for (n in names(stages)) {
    f <- stages[[n]]
    b <- suppressWarnings(bench::mark(f(), iterations = 5, check = FALSE, memory = TRUE))
    rows[[length(rows) + 1]] <- data.frame(`function` = n, id = id, rate = fs, length_s = round(length(x) / fs, 3),
      median_s = as.numeric(b$median), itr_per_sec = b$`itr/sec`, mem_alloc_mb = as.numeric(b$mem_alloc) / 2^20,
      check.names = FALSE)
    cat(sprintf("%-16s %-13s %5d Hz %5.2f s  %.4f s\n", n, id, fs, length(x) / fs, as.numeric(b$median)))
  }
}
out <- do.call(rbind, rows)
m <- utils::read.csv("tools/matlab/reports/baseline_svd.csv", check.names = FALSE)
key <- function(d) paste(d$`function`, d$id, d$rate, round(d$length_s, 2))
out$matlab_s <- m$seconds[match(key(out), key(m))]
out$ratio <- round(out$matlab_s / out$median_s, 1)
utils::write.csv(out, "tools/reports/bench_svd.csv", row.names = FALSE)
