# Median of 5 timings (after one warm-up) against tools/matlab/reports/baseline.csv, same arguments
# load_all() compiles without optimisation, so time an installed copy
lib <- file.path(tempdir(), "benchlib"); dir.create(lib, showWarnings = FALSE)
utils::install.packages(".", lib = lib, repos = NULL, type = "source", INSTALL_opts = "--preclean", quiet = TRUE)
library(covarepr, lib.loc = lib)
cvp_median <- covarepr:::cvp_median
cvp_interp1 <- covarepr:::cvp_interp1
audio <- function(id) covarepr:::.read_case(file.path("tests/fixtures/audio", id))

time_of <- function(f) { f(); stats::median(replicate(5, { t0 <- bench::hires_time(); f(); bench::hires_time() - t0 })) }
base <- utils::read.csv("tools/matlab/reports/baseline.csv", check.names = FALSE)
out <- NULL
for (id in c("a1", "arctic_a0007")) {
  a <- audio(id); fs <- a$fs
  x <- cvp_polarity_reskew(a$x, fs) * a$x
  s <- cvp_pitch_srh(x, fs, 50, 500, 10)
  f0 <- ifelse(s$F0s <= 50, 50, s$F0s)
  med <- cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1])
  m <- covarepr:::.mround
  gci <- m(cvp_gci_sedreams(x, fs, med, 1)$gci * fs); gci <- gci[gci >= 1]
  v <- cvp_interp1(m(s$time * fs), s$VUVDecisions, seq_along(x)); v[is.na(v)] <- 0
  gci <- sort(unique(gci[v[gci] >= 0.5]))
  stages <- list(pitch_srh = function() cvp_pitch_srh(x, fs, 50, 500, 10),
                 gci_sedreams = function() cvp_gci_sedreams(x, fs, med, 1),
                 iaif_gci = function() cvp_iaif_gci(x, fs, gci / fs))
  for (n in names(stages)) {
    matlab <- base$seconds[base[["function"]] == n & base$file == id]
    cpp <- time_of(stages[[n]])
    out <- rbind(out, data.frame(`function` = n, file = id, matlab_s = matlab, cpp_s = signif(cpp, 3),
                                 ratio = round(matlab / cpp, 1), check.names = FALSE))
  }
}
utils::write.csv(out, "tools/matlab/reports/phase2.csv", row.names = FALSE, quote = FALSE)
print(out, row.names = FALSE)
