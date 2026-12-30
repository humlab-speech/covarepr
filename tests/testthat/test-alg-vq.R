test_that("peakslope matches MATLAB", {
  for_cases("peakslope", function(x, fs, f) {
    r <- cvp_peakslope(x, fs)
    expect_parity(r[, 1], f$PS[, 1], label = paste(f$case, "time"))
    expect_parity(r[, 2], f$PS[, 2], label = paste(f$case, "slope"))
  })
})
test_that("mdq matches MATLAB", {
  for_cases("mdq", function(x, fs, f) {
    r <- cvp_mdq(x, fs, f$GCI)
    expect_parity(r[, 1], f$M[, 1], rel = 0, abs = 0, label = paste(f$case, "time"))
    expect_parity(r[, 2], f$M[, 2], label = paste(f$case, "mdq"))
  })
})
test_that("argument errors are named", {
  expect_error(cvp_peakslope("a", 16000), "^peakslope: ")
  expect_error(cvp_mdq(rnorm(100), 16000, c(0.1, NA)), "^mdq: ")
  expect_error(cvp_peakslope(rnorm(100), 10), "^peakslope: sampling rate too low")
})

test_that("cpp matches MATLAB", {
  for_cases("cpp", function(x, fs, f) {
    r <- cvp_cpp(x, fs, f$smooth == 1, f$norm)
    expect_parity(r[, 2], f$C[, 2], rel = 0, abs = 0, label = paste(f$case, "sample"))
    expect_bound(r[, 1], f$C[, 1], "cpp", f$case)
  })
})

test_that("get_vq_params matches MATLAB", {
  for_cases("get_vq_params", function(x, fs, f) {
    gf <- cvp_filter(1, c(1, -0.99), x)
    r <- cvp_get_vq_params(gf, x, fs, f$GCI)
    expect_identical(gf[seq_along(f$gfhead)], as.vector(f$gfhead))   # the input rebuilt in R is MATLAB's, bit for bit
    for (k in c("NAQ", "QOQ", "H1H2", "HRF", "PSP")) {
      expect_parity(r[[k]][, 1], f[[k]][, 1], rel = 0, abs = 0, label = paste(f$case, k, "time"))
      if (k == "HRF" && grepl("^syn_pulse__", f$case)) {
        # Flat-spectrum pulse frames: MATLAB's FFT rounding noise leaves equal peaks (HRF = 24);
        # where the FFT is not MATLAB's bit for bit (Linux, Windows) a frame can be exactly flat, yielding no
        # peaks (HRF = 0). See QUIRKS.md.
        act <- r[[k]][, 2]; exp <- f[[k]][, 2]
        flat <- abs(exp - 24) < 1e-6
        expect_parity(act[!flat], exp[!flat], label = paste(f$case, k, "non-flat"))
        expect_true(all(abs(act[flat]) <= 2.4e-9 | abs(act[flat] - exp[flat]) <= 2.4e-9),
                    label = paste(f$case, k, "flat-spectrum"))
      } else {
        expect_parity(r[[k]][, 2], f[[k]][, 2], label = paste(f$case, k))
      }
    }
  })
})

test_that("se_vq matches MATLAB", {
  for_cases("se_vq", function(x, fs, f) {
    creak <- NULL
    if (f$creak == 1) {
      e <- min(length(x), .mround(0.8 * fs)); creak <- numeric(length(x))
      creak[min(.mround(0.2 * fs), e):e] <- 1
    }
    r <- suppressWarnings(cvp_se_vq(x, fs, f$F0mean, creak))
    expect_parity(r, f$GCI, rel = 0, abs = 0, label = f$case)
  })
})
test_that("daless filtering is bit-identical to conv() and to itself across thread counts", {
  dec <- covarepr:::cvp_do_daless_decomp_raw
  fs <- 16000
  delta <- numeric(2001); delta[1001] <- 1
  H <- dec(delta, fs, 0:6)$y                       # row k: the wavelet of scale k - 1, exactly
  set.seed(3); x <- rnorm(5000)
  xi <- x; xi[c(100, 2500)] <- c(Inf, NA)          # non-finite input keeps conv()'s NaN spread
  for (s in list(x, xi)) {
    y1 <- dec(s, fs, 0:6, 1L)$y
    expect_identical(dec(s, fs, 0:6, 4L)$y, y1)
    for (k in 1:7) expect_identical(y1[k, ], covarepr:::cvp_conv(s, H[k, ])[1001:(1000 + length(s))])
  }
  old <- options(covarepr.threads = 4); p4 <- cvp_peakslope(x, fs); options(old)
  expect_identical(p4, cvp_peakslope(x, fs))
})
