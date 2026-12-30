#!/usr/bin/env Rscript
# Build the wrapper release-gate fixtures from the external superassp-covarepr goldens.
# Usage: Rscript tools/numerics/make_wrapper_fixtures.R
# COVAREP_GOLDEN defaults to ../superassp-covarepr/tests/testthat/golden/covarep.
# Core cases (tests/fixtures/wrapper): a1_win_44k_16 and a1_8k. The other VAD goldens go to
# tests/fixtures-local/wrapper (tier full) to keep the CRAN/committed fixture budget small.
suppressMessages({
  library(jsonlite)
  library(av)
})
root <- normalizePath(".", mustWork = TRUE)
gold <- Sys.getenv("COVAREP_GOLDEN", "../superassp-covarepr/tests/testthat/golden/covarep")
gold <- normalizePath(gold, mustWork = TRUE)
wrap <- dirname(dirname(dirname(dirname(gold))))
core_root <- file.path(root, "tests", "fixtures", "wrapper")
local_root <- file.path(root, "tests", "fixtures-local", "wrapper")
dir.create(core_root, recursive = TRUE, showWarnings = FALSE)
dir.create(local_root, recursive = TRUE, showWarnings = FALSE)

need <- function(p) if (!file.exists(p)) stop("missing wrapper golden path: ", p, call. = FALSE) else p
man <- function(id) read_json(need(file.path(gold, id, "manifest.json")))
rd <- function(id, nm) {
  f <- need(file.path(gold, id, paste0(nm, ".dat")))
  readBin(f, "double", n = 1e7, size = 8, endian = "little")
}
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

put <- function(dir, name, v) {
  raw <- file.path(dir, paste0(name, ".bin"))
  con <- file(raw, "wb")
  writeBin(as.double(v), con, size = 8, endian = "little")
  close(con)
  status <- system2("gzip", c("-nf", shQuote(raw)))
  if (status != 0) stop("gzip failed for ", raw)
}

save_case <- function(root, id, s, meta) {
  dir <- file.path(root, id)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  # drop stale fields from a previous generation
  unlink(list.files(dir, full.names = TRUE))
  fields <- list()
  for (n in names(s)) {
    v <- s[[n]]
    put(dir, n, v)
    fields[[n]] <- list(type = "real", size = c(length(v), 1L))
  }
  txt <- toJSON(list(matlab = "25.2.0.2998904 (R2025b)", fields = fields, meta = meta),
                auto_unbox = TRUE, pretty = TRUE, digits = NA)
  writeLines(txt, file.path(dir, "manifest.json"))
  cat(sprintf("wrote %s/%s (%d fields)\n", basename(root), id, length(s)))
}

# (i) the wrapper case that motivates the release gate
id <- "a1_win_44k_16"
w <- src_wave(id)
s <- list(x = w$x, fs = w$fs, polarity = rd(id, "polarity"), gci = rd(id, "gci"),
          iaif_gci_g = rd(id, "iaif_gci_g"))
for (nm in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
  s[[nm]] <- matrix(rd(id, paste0("vq_", nm)), ncol = 2)[, 2]
}
save_case(core_root, id, s, list(case = id, group = "wrapper", tier = "core",
                                input = "", signal = "speech",
                                fs = w$fs, len_s = length(w$x) / w$fs))

 # (ii) VAD goldens: one core case (vad_a1_8k), the other eight are full-tier local cases.
 # Case ids carry a vad_ prefix so the VAD golden for a1_win_44k_16 does not shadow its iaif/VQ case.
 vids <- basename(dirname(Sys.glob(file.path(gold, "*", "vad_final.dat"))))
 for (id in vids) {
   w <- src_wave(id)
   s <- list(x = w$x, fs = w$fs, vad_final = rd(id, "vad_final"), vad_mfcc = rd(id, "vad_mfcc"),
             vad_sadjadi = rd(id, "vad_sadjadi"), vad_new = rd(id, "vad_new"))
   tier <- if (id == "a1_8k") "core" else "full"
   out <- if (tier == "core") core_root else local_root
   case <- paste0("vad_", id)
   save_case(out, case, s, list(case = case, group = "wrapper", tier = tier,
                               input = "", signal = "speech",
                               fs = w$fs, len_s = length(w$x) / w$fs))
 }
