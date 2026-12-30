#!/usr/bin/env Rscript
# The one row still outside tolerance (a1_win_44k_16 H1H2, tools/reports/numerics_after.md) comes only from the iaif
# high-pass design at 44.1 kHz (firls order 828: a 415-unknown Cholesky solve, see src/prim_linalg.cpp). This script
# reruns iaif_gci frame by frame through cvp_iaif with MATLAB's own taps and compares g and the VQ outputs.
# 1. tools/matlab/run.sh "fs = 44100; h = firls(828, [0 40 70 fs/2]/(fs/2), [0 0 1 1], [1 1]); \
#      f = fopen('<taps.bin>', 'w'); fwrite(f, h, 'double'); fclose(f);" 120
# 2. Rscript tools/numerics/hp_substitution.R <taps.bin>   (from the covarepr root; COVAREP_GOLDEN as in wrapper_cases.R)
# Result (2026-12-30, macOS arm64): own taps differ from MATLAB's in 212 of 829 (max 8.7e-19); the replica equals
# cvp_iaif_gci; with own taps g differs in 7101 of 11025 samples and H1H2 by 2.86e-11 (the failing row); with MATLAB's
# taps g is bit-identical and QOQ, H1H2, HRF, PSP are 0, NAQ 6.9e-18 (get_vq_params' own residual, inside tolerance).
args <- commandArgs(trailingOnly = TRUE)
stopifnot("usage: hp_substitution.R <taps.bin>" = length(args) == 1L)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
gold <- Sys.getenv("COVAREP_GOLDEN", "../superassp-covarepr/tests/testthat/golden/covarep")
wrap <- dirname(dirname(dirname(dirname(normalizePath(gold, mustWork = TRUE)))))
id <- "a1_win_44k_16"
rd <- function(nm) readBin(file.path(gold, id, paste0(nm, ".dat")), "double", n = 1e7, size = 8, endian = "little")
s <- jsonlite::read_json(file.path(gold, id, "manifest.json"))$source
raw <- av::read_audio_bin(file.path(wrap, s$file)); fs <- attr(raw, "sample_rate")
m <- matrix(as.numeric(raw), ncol = attr(raw, "channels"), byrow = TRUE)
i0 <- if (s$begin > 0) round(s$begin * fs) + 1L else 1L
i1 <- if (s$end > 0) min(round(s$end * fs), nrow(m)) else nrow(m)
x <- rd("polarity") * m[i0:i1, 1] / 2^31
times <- rd("gci") / fs
h_matlab <- readBin(args[[1]], "double", n = 1e5)
stopifnot(length(h_matlab) == 829L)

# iaif_gci (src/alg_iaif_gci.cpp) with a fixed high-pass
iaif_gci_hp <- function(h) {
  p <- covarepr:::.orders(fs, NULL, NULL, "iaif_gci")
  GCI <- floor(times * fs + 0.5)  # std::round, GCIs are positive
  g <- gd <- numeric(length(x))
  for (n in seq_along(GCI)) {
    period <- if (n == 1) GCI[2] - GCI[1] else GCI[n] - GCI[n - 1]
    start <- max(GCI[n] - period, 1); stop <- min(GCI[n] + period, length(x))
    if (stop < start) next
    frame <- x[start:stop] * covarepr:::cvp_hanning(stop - start + 1)
    r <- cvp_iaif_raw(frame, fs, p$vt, p$gl, 0.99, 1L, h)
    if (!length(r$g)) next
    g[start:stop] <- g[start:stop] + r$g
    gd[start:stop] <- gd[start:stop] + r$dg
  }
  list(g = g, gd = gd)
}
report <- function(label, ia) {
  vq <- cvp_get_vq_params(ia$g, ia$gd, fs, times)
  cat(sprintf("%-14s g: %d of %d differ (max %.3g)\n", label, sum(ia$g != rd("iaif_gci_g")), length(ia$g),
              max(abs(ia$g - rd("iaif_gci_g")))))
  for (nm in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
    e <- matrix(rd(paste0("vq_", nm)), ncol = 2)[, 2]; a <- vq[[nm]][, 2]
    d <- abs(a - e); d[is.na(a) & is.na(e)] <- 0
    cat(sprintf("%-14s %-5s max abs %.3g\n", "", nm, max(d)))
  }
}
own <- cvp_firls(828, c(0, 40, 70, fs / 2) / (fs / 2), c(0, 0, 1, 1), c(1, 1))
cat(sprintf("own taps vs MATLAB: %d of 829 differ (max %.3g)\n", sum(own != h_matlab), max(abs(own - h_matlab))))
ref <- cvp_iaif_gci(x, fs, times)
mine <- iaif_gci_hp(own)
cat("replica with own taps equals cvp_iaif_gci:", identical(mine$g, as.numeric(ref$g)) && identical(mine$gd, as.numeric(ref$gd)), "\n")
report("own taps", mine)
report("MATLAB taps", iaif_gci_hp(h_matlab))
