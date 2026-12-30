#!/usr/bin/env Rscript
# Numerics parity table: wrapper case a1_win_44k_16, the wrapper VAD goldens, and the core parity table.
# Usage: Rscript tools/numerics/wrapper_cases.R <out.csv>   (run from the covarepr root)
# Columns: case,output,max_abs_err,max_rel_err,rel_basis,ok_default_tol. ok_default_tol uses rel 1e-10, abs 1e-12.
# rel_basis says what max_rel_err is: "element" = max |d|/|e| over e != 0 (ok: |d| <= 1e-10*|e| + 1e-12 per entry);
# "peak" = max |d| / max |e| (iaif_gci_g; ok per entry as element) ; "core_peak" = report.R max_rel_peak
# (ok: |d| <= 1e-12 + 1e-10*peak, peak = max_abs/max_rel_peak).
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "tools/reports/numerics_before.csv"
suppressMessages(pkgload::load_all(".", quiet = TRUE))
gold <- Sys.getenv("COVAREP_GOLDEN", "../superassp-covarepr/tests/testthat/golden/covarep")
wrap <- dirname(dirname(dirname(dirname(normalizePath(gold, mustWork = FALSE)))))
rows <- list()
need <- function(p) if (!file.exists(p)) stop("missing wrapper golden path: ", p, call. = FALSE) else p
cmp <- function(case, output, a, e, peak_rel = FALSE) {
  a <- as.numeric(a); e <- as.numeric(e)
  if (length(a) != length(e)) {
    rows[[length(rows) + 1]] <<- data.frame(case = case, output = output, max_abs_err = Inf, max_rel_err = Inf, rel_basis = if (peak_rel) "peak" else "element", ok_default_tol = FALSE)
    return(invisible())
  }
  d <- abs(a - e)
  d[is.na(a) & is.na(e)] <- 0
  nz <- e != 0 & is.finite(e)
  rel <- if (peak_rel) max(d) / max(abs(e)) else if (any(nz)) max(d[nz] / abs(e[nz])) else 0
  rows[[length(rows) + 1]] <<- data.frame(case = case, output = output, max_abs_err = max(d), max_rel_err = rel,
    rel_basis = if (peak_rel) "peak" else "element", ok_default_tol = all(d <= 1e-10 * abs(e) + 1e-12))
}
man <- function(id) jsonlite::read_json(need(file.path(gold, id, "manifest.json")))
rd <- function(id, nm) readBin(need(file.path(gold, id, paste0(nm, ".dat"))), "double", n = 1e7, size = 8, endian = "little")
src_wave <- function(id) {
  s <- man(id)$source
  f <- if (isTRUE(s$synth)) file.path(gold, "cases", basename(s$file)) else file.path(wrap, s$file)
  need(f)
  raw <- av::read_audio_bin(f); fs <- attr(raw, "sample_rate")
  m <- matrix(as.numeric(raw), ncol = attr(raw, "channels"), byrow = TRUE)
  i0 <- if (s$begin > 0) round(s$begin * fs) + 1L else 1L
  i1 <- if (s$end > 0) min(round(s$end * fs), nrow(m)) else nrow(m)
  list(x = m[i0:i1, 1] / 2^31, fs = fs)
}

# (i) wrapper case a1_win_44k_16
id <- "a1_win_44k_16"
w <- src_wave(id); pol <- rd(id, "polarity"); gci <- rd(id, "gci")
ia <- cvp_iaif_gci(pol * w$x, w$fs, gci / w$fs)
gm <- rd(id, "iaif_gci_g")
cmp(id, "iaif_gci_g", ia$g, gm, peak_rel = TRUE)  # length mismatch -> FALSE row
vq <- cvp_get_vq_params(ia$g, ia$gd, w$fs, gci / w$fs)
for (nm in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
  e <- matrix(rd(id, paste0("vq_", nm)), ncol = 2)
  cmp(id, nm, vq[[nm]][, 2], e[, 2])
}

# (ii) VAD goldens (4 tracks x 9 cases)
vids <- basename(dirname(Sys.glob(file.path(gold, "*", "vad_final.dat"))))
stopifnot("expected 9 VAD golden cases" = length(vids) == 9L)
for (id in vids) {
  w <- src_wave(id)
  v <- suppressWarnings(cvp_vad_drugman(w$x, w$fs))
  for (p in list(c("vad_final", "Outs_Final"), c("vad_mfcc", "Outs_MFCC"), c("vad_sadjadi", "Outs_Sadjadi"), c("vad_new", "Outs_New")))
    cmp(id, p[1], v[[p[2]]], rd(id, p[1]))
}

# (iii) core parity table
tmp <- tempfile(fileext = ".csv")
lg <- system2("Rscript", c("tools/parity/report.R", "core", tmp), stdout = TRUE, stderr = TRUE)
if (!file.exists(tmp)) stop("tools/parity/report.R core failed:\n", paste(tail(lg, 20), collapse = "\n"))
p <- utils::read.csv(tmp, stringsAsFactors = FALSE)
p <- p[p$output != "status", ]
rel <- p$max_rel_peak
rows[[length(rows) + 1]] <- data.frame(
  case = paste0("core/", p$group, "/", p$case), output = p$output,
  max_abs_err = p$max_abs, max_rel_err = rel, rel_basis = "core_peak",
  ok_default_tol = !is.na(p$max_abs) & (p$n_diff == 0 | (p$max_rel_peak <= 1e-10 & p$max_abs <= 1e-12 + 1e-10 * p$max_abs / pmax(p$max_rel_peak, 1e-300))))

res <- do.call(rbind, rows)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, out, row.names = FALSE)
cat(sprintf("wrote %s: %d rows, %d FALSE\n", out, nrow(res), sum(!res$ok_default_tol)))
