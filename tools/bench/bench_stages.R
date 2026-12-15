# bench::mark timings of the 13 pipeline stages on a1 (44.1 kHz, 4 s) and arctic_a0007 (16 kHz, 3 s), next to MATLAB's
# (tools/matlab/bench_baseline.m: same stages, same arguments, median of 5 after one warm-up).
#   R CMD INSTALL --library=<lib> . && R_LIBS=<lib> Rscript tools/bench/bench_stages.R
# Needs an installed (optimised) build: load_all() compiles without optimisation.
# Output: tools/reports/bench_stages.csv  (R median seconds, MATLAB seconds, MATLAB/R ratio)
library(covarepr)
read <- covarepr:::.read_case
base <- utils::read.csv("tools/matlab/reports/baseline.csv", check.names = FALSE)
m <- covarepr:::.mround
cvp_median <- covarepr:::cvp_median
rows <- list()
for (id in c("a1", "arctic_a0007")) {
  a <- read(file.path("tests/fixtures/audio", id)); fs <- a$fs
  x <- as.numeric(a$x); x <- cvp_polarity_reskew(x, fs) * x
  s <- cvp_pitch_srh(x, fs, 50, 500, 10)
  f0 <- ifelse(s$F0s <= 50, 50, s$F0s); t <- s$time
  f0med <- cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1])
  gci <- m(cvp_gci_sedreams(x, fs, f0med, 1)$gci * fs); gci <- gci[gci >= 1]
  v <- covarepr:::cvp_interp1(m(t * fs), s$VUVDecisions, seq_along(x)); v[is.na(v)] <- 0
  gci <- sort(unique(gci[v[gci] >= 0.5]))
  pvt <- 2 * round(fs / 2000) + 4; pgl <- 2 * round(fs / 4000)
  flow <- cvp_iaif_gci(x, fs, gci / fs, pvt, pgl, 0.99, 1)
  res <- cvp_lpcresidual(x, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)$res
  sopt <- list(fharmonic = TRUE, use_ls = FALSE, dftlen = 4096, frames_keepspec = TRUE)
  frames <- cvp_sin_analysis(x, fs, cbind(t, f0), sopt)$frames
  orders <- round(0.5 * fs / vapply(frames, function(f) f$f0, 0))
  hopt <- covarepr:::.hmpd_merge(list(amp_enc_method = 2, amp_log = TRUE, pdd_log = TRUE, pdm_log = TRUE,
                                      amp_order = 39, pdd_order = 12, pdm_order = 24))
  te_all <- function() {
    spec <- matrix(covarepr:::cvp_hspec2spec_raw(do.call(rbind, lapply(frames, function(f) as.complex(f$S))), TRUE), length(frames))
    for (u in unique(orders)) cvp_env_te(spec[orders == u, , drop = FALSE], u)
  }
  stages <- list(
    pitch_srh = function() cvp_pitch_srh(x, fs, 50, 500, 10),
    gci_sedreams = function() cvp_gci_sedreams(x, fs, f0med, 1),
    iaif_gci = function() cvp_iaif_gci(x, fs, gci / fs, pvt, pgl, 0.99, 1),
    get_vq_params = function() cvp_get_vq_params(flow$g, flow$gd, fs, gci / fs),
    mdq = function() cvp_mdq(res, fs, gci / fs),
    peakslope = function() cvp_peakslope(x, fs),
    sin_analysis = function() cvp_sin_analysis(x, fs, cbind(t, f0), sopt),
    rd_msp = function() cvp_rd_msp(frames, fs),
    env_te = te_all,
    hmpd_analysis_features = function() covarepr:::.hmpd_analysis_features(frames, fs, hopt, stats::runif),
    VAD_Drugman = function() cvp_vad_drugman(x, fs),
    formant_CGDZP = function() cvp_formant_cgdzp(x, fs, 30, 10),
    detect_creaky_voice = function() cvp_detect_creaky_voice(x, fs))
  for (n in names(stages)) {
    f <- stages[[n]]
    b <- suppressWarnings(bench::mark(f(), iterations = 5, check = FALSE, memory = FALSE))
    rows[[length(rows) + 1]] <- data.frame(`function` = n, file = id, rate = fs, length_s = round(length(x) / fs, 3),
      r_s = as.numeric(b$median), check.names = FALSE)
    cat(sprintf("%-24s %-13s %.4f s\n", n, id, as.numeric(b$median)))
  }
}
out <- do.call(rbind, rows)
key <- function(d) paste(d$`function`, d$file)
out$matlab_s <- base$seconds[match(key(out), key(base))]
out$ratio <- round(out$matlab_s / out$r_s, 1)
utils::write.csv(out, "tools/reports/bench_stages.csv", row.names = FALSE)
