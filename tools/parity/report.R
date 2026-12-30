#!/usr/bin/env Rscript
# Generate a parity report for the rate sweep without changing any bounds.
# Usage: Rscript tools/parity/report.R [core|full] [output.csv]
# Reads committed fixtures plus tests/fixtures-local/parity; needs the package source loaded.
args <- commandArgs(trailingOnly = TRUE)
want_tier <- if (length(args) >= 1) args[[1]] else "full"
out <- if (length(args) >= 2) args[[2]] else "tools/reports/parity_high_rate.csv"
if (!want_tier %in% c("core", "full", "all")) stop("tier must be core, full or all")
if (!requireNamespace("pkgload", quietly = TRUE)) stop("pkgload is required")
pkgload::load_all(".", quiet = TRUE)
source("tests/testthat/helper-metrics.R")
source("tests/testthat/helper-0-platform.R")   # cvp_exact_platform(), used by the bounds
source("tests/testthat/helper-bounds.R")

tier_of <- function(d) {
  m <- attr(d, "meta")
  t <- if (is.null(m)) NULL else m$tier
  if (is.null(t) || !length(t) || !nzchar(t)) "core" else as.character(t)
}
meta_of <- function(d) {
  m <- attr(d, "meta")
  if (is.null(m)) list() else m
}
rate_dirs <- function(root, tier) {
  if (!dir.exists(root)) return(character())
  out <- character()
  for (group in list.dirs(root, recursive = FALSE, full.names = FALSE)) {
    if (group == "inputs") next
    dir <- file.path(root, group)
    for (case in list.files(dir)) {
      if (!startsWith(case, "rate_")) next
      f <- covarepr:::.read_case(file.path(dir, case))
      t <- tier_of(f)
      if (tier != "all" && t != tier) next
      out <- c(out, file.path(dir, case))
    }
  }
  out
}

rows <- list()
add <- function(group, case, tier, fs, signal, output, actual, expected, bound = NA_real_) {
  rows[[length(rows) + 1]] <<- parity_stats_row(
    group, case, tier, fs, signal, output, actual, expected, bound)
}
add_status <- function(group, case, tier, fs, signal, note) {
  rows[[length(rows) + 1]] <<- data.frame(
    group = group, case = case, tier = tier, fs = fs, signal = signal,
    output = "status", n = 0, n_diff = NA_integer_, bit_exact = NA_real_,
    max_rel_peak = NA_real_, p99 = NA_real_, max_abs = NA_real_,
    bound = NA_real_, headroom = NA_real_, note = note, stringsAsFactors = FALSE)
}
err_row <- function(group, case, tier, fs, signal, err) {
  add_status(group, case, tier, fs, signal, paste("R error:", conditionMessage(err)))
}

load_input <- function(id) {
  if (is.null(id) || !length(id)) stop("case has no input id")
  for (r in c("tests/fixtures", "tests/fixtures-local", "tests/fixtures-local/parity", "tests/fixtures-local/svd_parity")) {
    d <- file.path(r, "inputs", id)
    if (!dir.exists(d)) next
    f <- covarepr:::.read_case(d)
    if (!is.null(f$x)) return(list(x = f$x, fs = f$fs))
    a <- covarepr:::.read_case(file.path("tests/fixtures", "audio", f$source))
    return(list(x = a$x[f$start + seq_len(f$len)], fs = a$fs))
  }
  stop("no input fixture ", id)
}

root <- "tests/fixtures"
local <- file.path("tests/fixtures-local", "parity")
cases <- c(rate_dirs(root, want_tier), rate_dirs(local, want_tier))
if (!length(cases)) stop("no rate cases for tier ", want_tier)

for (path in cases) {
  f <- covarepr:::.read_case(path)
  case <- basename(path)
  group <- basename(dirname(path))
  m <- meta_of(f)
  tier <- tier_of(f)
  fs <- if (is.null(m$fs)) NA_real_ else as.numeric(m$fs)
  signal <- if (is.null(m$signal)) "" else as.character(m$signal)
  input <- if (is.null(m$input)) f$id else as.character(m$input)
  i <- load_input(input)
  x <- i$x
  if (group == "polarity_reskew") {
    if (!is.null(f$negate) && f$negate == 1) x <- -x
    actual <- cvp_polarity_reskew(x, fs, !is.null(f$maxlp) && f$maxlp == 1)
    add(group, case, tier, fs, signal, "polarity", actual, as.numeric(f$polarity), 0)
  } else if (group == "pitch_srh") {
    r <- cvp_pitch_srh(x, fs, f$f0min, f$f0max, f$hop)
    add(group, case, tier, fs, signal, "F0s", r$F0s, f$F0s, 0)
    add(group, case, tier, fs, signal, "VUV", r$VUVDecisions, f$VUVDecisions, 0)
    add(group, case, tier, fs, signal, "time", r$time, f$time, 0)
    add(group, case, tier, fs, signal, "SRH", r$SRHVal, f$SRHVal, all_bounds()[["srh"]])
  } else if (group == "gci_sedreams") {
    if (f$fn == "error" || isTRUE(f$failed == 1)) {
      add_status(group, case, tier, fs, signal, "MATLAB error")
    } else {
      r <- cvp_gci_sedreams(x, fs, f$f0mean, f$polarity, f$maxlp == 1)
      add(group, case, tier, fs, signal, "gci", r$gci, f$gci, 0)
      if (!is.null(f$MeanBasedSignal)) {
        add(group, case, tier, fs, signal, "mbs", r$MeanBasedSignal, f$MeanBasedSignal, all_bounds()[["mbs"]])
        add(group, case, tier, fs, signal, "res", r$res, f$res, all_bounds()[["res"]])
      }
    }
  } else if (group == "iaif") {
    r <- cvp_iaif(as.numeric(f$frame), fs, f$p_vt, f$p_gl, f$d, f$hpfilt, as.numeric(f$given))
    for (k in c("g", "dg", "a", "ag")) {
      add(group, case, tier, fs, signal, k, as.vector(r[[k]]), as.vector(f[[k]]),
          all_bounds()[[paste0("iaif_", k)]])
    }
    hp_peak <- max(abs(as.vector(f$hpfilter_out)))
    hp_bound <- if (hp_peak > 0) 1e-10 + 1e-12 / hp_peak else 1e-10
    add(group, case, tier, fs, signal, "hp", r$hpfilter_out, f$hpfilter_out, hp_bound)
  } else if (group == "iaif_gci") {
    if (f$fn == "error" || isTRUE(f$failed == 1)) {
      add_status(group, case, tier, fs, signal, "MATLAB error")
    } else {
      r <- cvp_iaif_gci(x, fs, as.numeric(f$GCI), f$p_vt, f$p_gl, 0.99, 1)
      for (k in c("g", "gd", "a", "ag")) {
        add(group, case, tier, fs, signal, k, as.vector(r[[k]]), as.vector(f[[k]]),
            all_bounds()[[paste0("gci_", k)]])
      }
    }
  } else if (group == "iaif_ola") {
    r <- if (f$kind == 0) cvp_iaif_ola(x, fs) else cvp_iaif_ola(x, fs, f$winLen, f$winShift)
    for (k in c("g", "gd", "a", "ag")) {
      add(group, case, tier, fs, signal, k, as.vector(r[[k]]), as.vector(f[[k]]),
          all_bounds()[[paste0("ola_", k)]])
    }
  } else if (group == "lpcresidual") {
    r <- cvp_lpcresidual(x, f$L, f$shift, f$order)
    add(group, case, tier, fs, signal, "res", r$res, f$res, all_bounds()[["res"]])
    add(group, case, tier, fs, signal, "lpc_coeff", r$LPCcoeff, f$LPCcoeff, all_bounds()[["lpc_coeff"]])
  } else if (group == "maxlpresidual") {
    add(group, case, tier, fs, signal, "res", cvp_maxlpresidual(x, fs, f$order),
        f$res, all_bounds()[["maxlp_res"]])
  } else if (group == "chain") {
    if (f$fn == "error") {
      add_status(group, case, tier, fs, signal, "MATLAB error")
    } else {
      pol <- cvp_polarity_reskew(x, fs)
      add(group, case, tier, fs, signal, "polarity", pol, as.numeric(f$polarity), 0)
      xx <- pol * x
      s <- cvp_pitch_srh(xx, fs, 50, 500, 10)
      f0 <- ifelse(s$F0s <= 50, 50, s$F0s)
      add(group, case, tier, fs, signal, "F0", f0, f$F0, 0)
      add(group, case, tier, fs, signal, "VUV", s$VUVDecisions, f$VUV, 0)
      add(group, case, tier, fs, signal, "SRH", s$SRHVal, f$SRH, all_bounds()[["srh"]])
      med <- cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1])
      add(group, case, tier, fs, signal, "F0med", med, f$F0med, 0)
      raw <- cvp_gci_sedreams(xx, fs, med, 1)$gci
      add(group, case, tier, fs, signal, "gci_raw", raw, f$gci_raw, 0)
      n <- round(raw * fs); n <- n[is.finite(n) & n >= 1]
      v <- cvp_interp1(round(s$time * fs), s$VUVDecisions, seq_along(xx))
      v[is.na(v)] <- 0
      n <- sort(unique(n[v[n] >= 0.5]))
      add(group, case, tier, fs, signal, "GCI", n, f$GCI, 0)
      g <- cvp_iaif_gci(xx, fs, n / fs, f$p_vt, f$p_gl, 0.99, 1)
      add(group, case, tier, fs, signal, "g", g$g, f[["g"]], all_bounds()[["gci_g"]])
      add(group, case, tier, fs, signal, "gd", g$gd, f$gd, all_bounds()[["gci_gd"]])
      res <- cvp_lpcresidual(xx, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)$res
      add(group, case, tier, fs, signal, "res", res, f[["res"]], all_bounds()[["res"]])
    }
  } else {
    add_status(group, case, tier, fs, signal, paste("unhandled group", group))
  }
}

d <- do.call(rbind, rows)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(d, out, row.names = FALSE)
bad <- d[is.finite(d$bound) & d$bound > 0 & is.finite(d$max_rel_peak) & d$max_rel_peak > d$bound, ]
exact <- d[d$bound == 0 & is.finite(d$n_diff) & d$n_diff > 0, ]
cat(sprintf("wrote %s (%d rows, tier %s)\n", out, nrow(d), want_tier))
cat(sprintf("over bound: %d; exact-output differences: %d; R errors: %d\n",
            nrow(bad), nrow(exact), sum(grepl("^R error", d$note))))
if (nrow(bad)) {
  bad$ratio <- bad$max_rel_peak / bad$bound
  bad <- bad[order(-bad$ratio), ]
  print(head(bad[, c("group", "case", "output", "max_rel_peak", "bound", "ratio")], 20),
        row.names = FALSE, digits = 3)
}
if (nrow(exact)) {
  print(head(exact[, c("group", "case", "output", "n_diff")], 15), row.names = FALSE)
}
