#!/usr/bin/env Rscript
# FFT/OpenMP microbenchmarks for the numerics backend gate (plan 2026-12-30, Task 12).
# Usage (installed, optimised build):
#   R CMD INSTALL --library=<lib> . && R_LIBS=<lib> Rscript tools/bench/bench_numerics.R [out.csv]
# Records plan-cache hit and cold (evicted) plan timings for rfft/cfft/ifft/ifft_sym, plus
# 1/2/4-thread scaling for env_te and mcep_te. Run once before and once after the FFTW swap and
# combine the CSVs with tools/bench/compare.R.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1]] else "tools/reports/bench_numerics.csv"
library(covarepr)
if (!requireNamespace("bench", quietly = TRUE)) stop("bench package is needed for hires_time()")
hires <- bench::hires_time
median_time <- function(f, reps = 20) {
  f()
  stats::median(replicate(reps, { t0 <- hires(); f(); hires() - t0 }))
}
commit <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) NA_character_)
platform <- paste(R.version$platform, R.version$version.string, sep = " / ")
backend <- covarepr:::cvp_numerics_info()$fft
rows <- list()
add <- function(benchmark, case, n, threads, status, seconds, reps) {
  rows[[length(rows) + 1]] <<- data.frame(backend = backend, commit = commit[1], platform = platform,
    benchmark = benchmark, case = case, n = n, threads = threads, status = status,
    median_s = seconds, reps = reps, stringsAsFactors = FALSE)
}
raw <- covarepr:::cvp_fft_raw
has_stats <- exists("cvp_fft_cache_stats_raw", envir = asNamespace("covarepr"), inherits = FALSE)
fft_call <- function(kind, x, n) switch(kind,
  rfft = raw(x, "rfft", n), cfft = raw(x, "fft", n),
  ifft = raw(x, "ifft", n), ifft_sym = raw(x, "ifft_sym", n))
sizes <- c(256L, 512L, 1024L, 4096L, 44100L)
set.seed(1)
base_x <- complex(real = rnorm(44100), imaginary = rnorm(44100))
base_r <- Re(base_x)
fill <- 9100L + 1:16
for (kind in c("rfft", "cfft", "ifft", "ifft_sym")) {
  for (n in sizes) {
    x <- if (kind == "rfft") base_r[seq_len(n)] else base_x[seq_len(n)]
    if (kind == "ifft_sym") x <- raw(complex(real = Re(base_x[seq_len(n)]), imaginary = 0), "fft", n)
    reps <- if (n <= 4096L) 50L else 10L
    add("fft_cache_hit", kind, n, 1L, "hit", median_time(function() fft_call(kind, x, n), reps), reps)
    # Evict n by touching 16 other (kind, n) plans, then time a cold miss of n.
    for (m in fill) fft_call(kind, if (kind == "rfft") numeric(m) else complex(length.out = m), m)
    if (has_stats) covarepr:::cvp_fft_cache_reset_stats_raw()
    t0 <- hires(); fft_call(kind, x, n); cold <- hires() - t0
    st <- if (has_stats) covarepr:::cvp_fft_cache_stats_raw() else list(misses = 1)
    add("fft_cache_miss", kind, n, 1L, if (st$misses >= 1) "miss" else "unexpected_hit", cold, 1L)
  }
}
# Thread scaling of the two R entry points whose OpenMP loops drive FFT batches.
env <- covarepr:::.read_case("tests/fixtures/env_te/default")
S <- matrix(rep(env$S, 20), nrow = 20)
mc <- covarepr:::.read_case("tests/fixtures/mcep_te/std")
frames <- lapply(seq_len(nrow(mc$S)), function(i) list(S = as.complex(mc$S[i, ]), f0 = as.numeric(mc$f0[i])))
old <- options(covarepr.threads = 1L)
on.exit(options(old), add = TRUE)
for (th in c(1L, 2L, 4L)) {
  options(covarepr.threads = th)
  add("threads_env_te", "env_te/default", nrow(S), th, "ok",
      median_time(function() cvp_env_te(S, env$order, env$mode, env$maxit, env$prec, env$pf,
                                        if (env$hasgamma == 1) env$gamma else NULL), 10), 10)
  add("threads_mcep_te", "mcep_te/std", length(frames), th, "ok",
      median_time(function() cvp_mcep_te(frames, mc$fs, mc$order), 10), 10)
}
res <- do.call(rbind, rows)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(res, out, row.names = FALSE)
cat(sprintf("wrote %s: %d rows, backend %s, commit %s\n", out, nrow(res), backend, commit[1]))
