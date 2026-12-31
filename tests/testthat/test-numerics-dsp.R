# filter (long parts, 512-output FIR chunks), firls, kaiser (besseli) and resample must be bit-identical to MATLAB
# R2025b. Fixtures: tools/matlab/fx_numerics_dsp.m. Kaiser windows are committed, the inline checks below are core
# tier, the rest is local (CVP_PARITY=full). firls with a Gram matrix solves through Apple Accelerate (prim_linalg.cpp),
# so it is bit-identical on macOS arm64 only; elsewhere the check is |diff| <= 1e-12 * max|expected|.
dsp_group <- file.path("numerics", "numerics_dsp")
dsp_local <- function() file.path(dirname(fx_root()), "fixtures-local", dsp_group)
dsp_exact <- cvp_exact_platform()
dsp_cases <- function(prefix) {
  skip_if(fx_tier() == "core" || !dir.exists(dsp_local()), "needs CVP_PARITY=full and tests/fixtures-local")
  d <- list.files(dsp_local(), pattern = paste0("^", prefix, "_"), full.names = TRUE)
  expect_gt(length(d), 0L)
  stats::setNames(lapply(d, covarepr:::.read_case), basename(d))
}
# Park-Miller LCG, x = (s - 2^30) / 2^30 (exact), as local_lcg in fx_numerics_dsp.m
dsp_lcg <- function(s, n) {
  x <- numeric(n)
  for (i in seq_len(n)) {
    s <- (16807 * s) %% 2147483647
    x[i] <- (s - 2^30) / 2^30
  }
  x
}
hex_double <- function(h) {
  vapply(h, function(z) readBin(as.raw(strtoi(substring(z, seq(1, 15, 2), seq(2, 16, 2)), 16L)), "double",
                                size = 8, endian = "big"), 0, USE.NAMES = FALSE)
}

test_that("Kaiser windows are bit-identical to MATLAB", {
  skip_if(is.null(fx_find_case(dsp_group, "kaiser")), "numerics_dsp fixtures not shipped")
  d <- fx_load(dsp_group, "kaiser")
  full <- file.path(dsp_local(), "kaiser")
  if (fx_tier() != "core" && dir.exists(full)) d <- covarepr:::.read_case(full)
  for (nm in grep("^k[0-9]", names(d), value = TRUE)) {
    nb <- as.numeric(strsplit(sub("^k", "", nm), "_")[[1]])
    expect_identical(as.numeric(cvp_kaiser(nb[1], nb[2])), as.numeric(d[[nm]]), label = nm)
  }
  # besseli(0, Inf) and besseli(0, 800) are Inf, so MATLAB gives Inf/Inf = NaN inside and 1/Inf = 0 at the edges
  expect_identical(as.numeric(cvp_kaiser(3, Inf)), c(NaN, NaN, NaN))
  expect_identical(as.numeric(cvp_kaiser(4, 800)), c(0, NaN, NaN, 0))
})

test_that("long FIR filter and resample are bit-identical to MATLAB (inline core cases)", {
  y <- as.numeric(cvp_filter(dsp_lcg(777, 41), 1, dsp_lcg(12345, 1040)))
  fi <- c(505:516, 1020:1027, 1036:1040)
  # Windows: mingw's fma() is not correctly rounded, so the long FIR differs in the last bit there (CI 2026-12-30).
  expect_fir <- if (.Platform$OS.type == "windows") function(a, b) expect_equal(a, b, tolerance = 1e-13) else expect_identical
  expect_fir(y[fi], hex_double(strsplit(paste(
    "bfeb1b74cd928290 3fffa297b9175550 c00f9d5b1bb64be0 40125f047587090e bfda1712d8a83368 3ff43457ed91c880",
    "c0057ebb1fad2eaf bfd34bf906359596 3fdda25ae38302a9 3fe17cb33434db2b 3fef161a31be696a 3fd6d3c606c89521",
    "401244606dcc46b0 40031119694daedb 3ff3d2a418780e43 4011d05a7ca48901 3ff1e9a8c462a38a bff86015f58e1802",
    "c00c53bce74a6911 4011800df11a90e7 40023216e2bacb3e bfcf73ddf6c2958f 3f9d335f005498bc c00923b3f3476625",
    "3ff726a8994c5d58"), " ")[[1]]))
  r <- as.numeric(cvp_resample(dsp_lcg(4242, 3000), 160, 441))
  expect_identical(r[c(1, 2, 100, 500, 1000, 1088, 1089)], hex_double(c(
    "bfcb21cdf1fbb1dc", "3fd808eb9bd39a38", "bfd0c02a93a2067f", "3fc2ddb3b30dcac6", "bfd8c914fb28e5f7",
    "bfd1e57c8d578266", "bfd461cfc67c8f22")))
})

test_that("firls picks firls.m's closed form exactly as MATLAB does", {
  # contiguous bands not spanning [0, 1] use 4*W*b; W = [1 4 0] counts as constant (sum(wt - wt(1)) == 0)
  expect_identical(as.numeric(cvp_firls(20, c(.1, .5, .5, .9), c(1, 1, 0, 0), c(1, 1)))[1:3],
                   hex_double(c("3c71fa2624f7d7db", "3f990669a095e53a", "bf97f2d293f68b93")))
  expect_identical(as.numeric(cvp_firls(24, c(0, .3, .3, .6, .6, 1), c(1, 1, .5, .5, 0, 0), c(1, 4, 0)))[1:3],
                   hex_double(c("bf7864b57b67217c", "3fb4157992e90230", "bc90da83c2a85a5c")))
})

test_that("long FIR and IIR filters are bit-identical to MATLAB", {
  for (f in dsp_cases("filter")) expect_identical(as.numeric(cvp_filter(f$b, 1, f$x)), as.numeric(f$y))
  for (f in dsp_cases("iir")) expect_identical(as.numeric(cvp_filter(f$b, f$a, f$x)), as.numeric(f$y))
})

test_that("iaif high-pass firls and resample match MATLAB", {
  for (f in dsp_cases("firls")) {
    got <- as.numeric(cvp_firls(f$N, f$F, c(0, 0, 1, 1), c(1, 1)))
    if (dsp_exact) {
      expect_identical(got, as.numeric(f$h))
    } else {
      expect_equal(length(got), length(f$h))
      expect_lte(max(abs(got - as.numeric(f$h))), 1e-12 * max(abs(f$h)))
    }
  }
  for (f in dsp_cases("resample")) expect_identical(as.numeric(cvp_resample(f$x, f$p, f$q)), as.numeric(f$y))
})
