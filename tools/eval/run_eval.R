# Accuracy of the covarepr pipeline against EGG ground truth on the local SVD excerpts.
#   Rscript tools/eval/run_eval.R      writes tools/reports/truth_svd.csv
# run_eval(): one row per excerpt and sampling rate (50 kHz as recorded; 16 kHz as MATLAB-resampled by
# tools/matlab/fx_inputs.m, so the speech is what the parity fixtures use).
here <- if (file.exists("egg_reference.R")) "." else "tools/eval"   # also sourced with chdir = TRUE
source(file.path(here, "egg_reference.R")); source(file.path(here, "metrics.R"))
run_eval <- function(svd = "tests/fixtures-local/svd", parity = "tests/fixtures-local/svd_parity", ids = NULL) {
  read <- covarepr:::.read_case
  ids <- if (is.null(ids)) list.files(svd) else ids
  rows <- list()
  for (id in ids) {
    d <- read(file.path(svd, id))
    ref <- egg_reference(d$egg, d$fs)
    for (tag in c("50k", "16k")) {
      inp <- file.path(parity, "inputs", paste0(id, "_", tag))
      s <- if (tag == "50k") list(x = d$x, fs = d$fs) else if (dir.exists(inp)) read(inp) else next
      fs <- s$fs; warned <- FALSE
      out <- withCallingHandlers({
        x <- cvp_polarity_reskew(s$x, fs) * s$x
        p <- cvp_pitch_srh(x, fs, 50, 500, 10)
        f0 <- ifelse(p$F0s <= 50, 50, p$F0s)
        v <- p$VUVDecisions == 1 & f0 > 50 & f0 < 500
        gci <- cvp_gci_sedreams(x, fs, stats::median(f0[v]), 1)$gci
        gci <- gci[gci > 0]
        keep <- stats::approx(p$time, p$VUVDecisions, xout = gci, method = "constant", rule = 2)$y == 1
        list(gci = gci[keep], p = p)
      }, warning = function(w) { warned <<- TRUE; invokeRestart("muffleWarning") })
      m <- gci_metrics(out$gci, ref$gci)
      e <- f0_errors(out$p$time, out$p$F0s, ref$f0_t, ref$f0, out$p$VUVDecisions)
      rows[[length(rows) + 1]] <- data.frame(id = id, fs = fs, n_ref = m$n_ref, n_est = length(out$gci),
        idr = m$idr, miss = m$miss, fa = m$fa, ida_acc = m$ida_acc, ida_sd_ms = m$ida_sd, lag_ms = 1000 * m$lag,
        f0_gross = e$gross, f0_fine_cents = e$fine_cents, vuv_error = e$vuv_error, parity_warning = warned)
    }
  }
  do.call(rbind, rows)
}
if (sys.nframe() == 0) {
  if (!requireNamespace("covarepr", quietly = TRUE)) stop("install covarepr first (tools/bench uses a release build)")
  library(covarepr)
  r <- run_eval()
  dir.create("tools/reports", showWarnings = FALSE)
  utils::write.csv(r, "tools/reports/truth_svd.csv", row.names = FALSE)
  print(r, digits = 3, row.names = FALSE)
}
