# FFT through the vendored FFTW 3.3.8 against MATLAB R2025b fft/ifft (group numerics/numerics_fft; committed sizes
# 1, 2, 3, 5, 7, 17, 127, 400, 441; CVP_PARITY=full adds 1000, 1021, 1024, 1500, 4410, 20000 from fixtures-local).
# Bit-identical on macOS arm64 only: MATLAB's twiddle factors equal Apple's __sincos_stret, which the vendored
# kernel/trig.c calls on Apple platforms. Elsewhere the twiddles come from the platform libm's cos/sin and about a
# quarter of the values differ by an ulp, so there the check is |diff| <= 1e-14 * max|expected| (see
# src/numerics/fftw/PATCHES, "Portability").
fft_group <- file.path("numerics", "numerics_fft")
fft_exact <- cvp_exact_platform()

fft_check <- function(got, want, label) {
  if (fft_exact) {
    expect_identical(got, want, label = label)
  } else {
    peak <- max(c(0, abs(want)))
    expect_equal(length(got), length(want), label = label)
    expect_lte(max(c(0, abs(got - want))), 1e-14 * peak, label = label)
  }
}

test_that("fft, ifft and ifft(..., 'symmetric') match MATLAB", {
  dirs <- fx_case_dirs(fft_group)
  expect_gte(length(dirs), 36L)
  for (case in names(dirs)) {
    d <- covarepr:::.read_case(dirs[[case]])
    n <- as.integer(d$n)
    x <- complex(real = as.numeric(d$x_re), imaginary = as.numeric(d$x_im))
    kind <- switch(sub("_[0-9]+$", "", case), rfft = "rfft", cfft = "fft", cifft = "ifft", ifftsym = "ifft_sym")
    y <- covarepr:::cvp_fft_raw(x, kind, n)
    fft_check(Re(y), as.numeric(d$y_re), paste(case, "re"))
    fft_check(Im(y), as.numeric(d$y_im), paste(case, "im"))
  }
})

test_that("degenerate lengths", {
  raw <- covarepr:::cvp_fft_raw
  for (kind in c("fft", "rfft", "ifft", "ifft_sym")) {
    expect_length(raw(complex(0), kind, 0L), 0L)
    expect_length(raw(complex(real = 1:3, imaginary = 1), kind, 0L), 0L)
    expect_error(raw(complex(real = 1:3), kind, -1L), "negative")
  }
  z <- complex(real = 2.5, imaginary = -1)
  expect_identical(raw(z, "fft", 1L), z)
  expect_identical(raw(z, "ifft", 1L), z)
  expect_identical(raw(z, "rfft", 1L), complex(real = 2.5, imaginary = 0))
  expect_identical(raw(z, "ifft_sym", 1L), complex(real = 2.5, imaginary = 0))
  expect_identical(raw(complex(real = 1:3), "fft", 5L)[1], complex(real = 6, imaginary = 0))   # zero-padded
  expect_identical(raw(complex(real = 1:3), "rfft", 2L), complex(real = c(3, -1), imaginary = 0))   # truncated
})

test_that("backend is FFTW 3.3.8", {
  expect_equal(covarepr:::cvp_numerics_info()$fft, "fftw-3.3.8")
})

test_that("fft identical across thread counts", {
  skip_if(cvp_test_threads() < 2L, "needs 2 or more cores")
  f <- fx_load("env_te", "default")
  S <- f$S
  old <- options(covarepr.threads = 1); on.exit(options(old))
  r1 <- cvp_env_te(S, 20)
  options(covarepr.threads = cvp_test_threads())
  r4 <- cvp_env_te(S, 20)
  expect_identical(r4, r1)
})

test_that("plan cache is bounded, reuses plans and evicts old ones", {
  raw <- covarepr:::cvp_fft_raw
  stats <- function() covarepr:::cvp_fft_cache_stats_raw()
  covarepr:::cvp_fft_cache_reset_stats_raw()
  sizes <- 1001:1026
  x <- complex(real = sin(seq_len(1026) / 7), imaginary = cos(seq_len(1026) / 5))
  for (n in sizes) raw(x, "fft", n)
  s1 <- stats()
  expect_lte(s1$size, 16)
  expect_gte(s1$misses, 26)
  expect_gt(s1$evictions, 0)
  # the most recently created plan is still cached and is reused without planning again
  raw(x, "fft", sizes[length(sizes)])
  s2 <- stats()
  expect_equal(s2$hits - s1$hits, 1)
  expect_equal(s2$misses - s1$misses, 0)
})

test_that("concurrent uncached plan creation is serialized and matches serial results", {
  skip_if(cvp_test_threads() < 2L, "needs 2 or more cores")
  sizes <- 181L + 2L * seq_len(20L)
  xs <- lapply(sizes, function(n) complex(real = seq_len(n) / 7, imaginary = seq_len(n) / 11))
  # empty cache, so every one of the 4 threads (sizes dealt round-robin) has to plan its sizes concurrently
  covarepr:::cvp_fft_cache_reset_stats_raw(TRUE)
  expect_equal(covarepr:::cvp_fft_cache_stats_raw()$size, 0)
  got <- covarepr:::cvp_fft_batch_raw(xs, as.integer(sizes), cvp_test_threads())
  s <- covarepr:::cvp_fft_cache_stats_raw()
  expect_equal(s$misses, length(sizes))
  expect_equal(s$hits, 0)
  serial <- lapply(seq_along(sizes), function(i) covarepr:::cvp_fft_raw(xs[[i]], "fft", sizes[[i]]))
  expect_identical(got, serial)
})
