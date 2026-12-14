test_that("fillf0 matches MATLAB", {
  for (case in fx_cases("fillf0")) { f <- fx_load("fillf0", case); expect_parity(cvp_fillf0(f$f0in), f$r, label = case) }
  expect_error(cvp_fillf0(1:3), "^fillf0: ")
})
test_that("hlin2hlog matches MATLAB", {
  for (case in fx_cases("hlin2hlog")) { f <- fx_load("hlin2hlog", case); expect_parity(cvp_hlin2hlog(f$Hb, f$Hmax, f$order), as.vector(f$r), label = case) }
})
test_that("philin2philog matches MATLAB given the same draws", {
  for (case in fx_cases("philin2philog")) {
    f <- fx_load("philin2philog", case)
    u <- as.vector(f$u); pos <- 0
    rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
    hsl <- if (f$hsl == 1) as.vector(f$Hb) else covarepr::cvp_hlin2hlog(f$Hb, f$Hmax, f$order)
    order <- if (f$hsl == 1) hsl[length(hsl)] else f$order
    expect_parity(covarepr:::.philin2philog(as.vector(f$philin), hsl, order, rand), as.vector(f$r), label = case)
    expect_equal(pos, length(u), label = paste(case, "draws"))
  }
  set.seed(1); expect_length(cvp_philin2philog(rep(0.5, 10), 5, 50, 20), 20)
})
test_that("phase statistics match MATLAB", {
  for (case in fx_cases("hmpd_phase_smooth")) {
    f <- fx_load("hmpd_phase_smooth", case); expect_parity(cvp_hmpd_phase_smooth(f$PD, f$nbat), f$r, label = case)
    g <- fx_load("hmpd_phase_mean", case); expect_parity(cvp_hmpd_phase_mean(g$PD, g$nbat), g$r, label = paste(case, "mean"))
    h <- fx_load("hmpd_phase_deviation", case); expect_parity(cvp_hmpd_phase_deviation(h$PD, h$nbat), h$r, rel = 0, abs = parity_bound_hmpd_pdd, label = paste(case, "dev"))
  }
  for (case in fx_cases("hmpd_phase_pdd_correction")) {
    f <- fx_load("hmpd_phase_pdd_correction", case); expect_parity(cvp_hmpd_phase_pdd_correction(as.vector(f$PDD), f$thr), as.vector(f$r), label = case)
  }
})
