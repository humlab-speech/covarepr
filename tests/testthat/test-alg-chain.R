# The per-file pipeline up to IAIF, stage by stage, so the first divergence is named
test_that("the phase 2 chain matches MATLAB", {
  # where MATLAB fails (no voiced frames, or nothing to analyse) one of the stages must fail too
  errors <- "^(polarity_reskew|pitch_srh|gci_sedreams|iaif_gci): "
  for_cases("chain", error = errors, function(x, fs, f) {
    if (f$fn == "error") {
      y <- cvp_polarity_reskew(x, fs) * x
      s <- cvp_pitch_srh(y, fs, 50, 500, 10)
      f0 <- ifelse(s$F0s <= 50, 50, s$F0s)
      med <- cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1])
      return(cvp_gci_sedreams(y, fs, med, 1))
    }
    at <- function(stage) paste(f$case, stage)
    pol <- cvp_polarity_reskew(x, fs)
    expect_identical(pol, as.numeric(f$polarity), info = at("polarity"))
    x <- pol * x
    s <- cvp_pitch_srh(x, fs, 50, 500, 10)
    f0 <- ifelse(s$F0s <= 50, 50, s$F0s)
    expect_parity(f0, f$F0, rel = 0, abs = 0)
    expect_parity(s$VUVDecisions, f$VUV, rel = 0, abs = 0)
    expect_bound(s$SRHVal, f$SRH, "srh", f$case)
    med <- cvp_median(f0[f0 > 50 & f0 < 500 & s$VUVDecisions == 1])
    expect_parity(med, f$F0med, rel = 0, abs = 0)
    raw <- cvp_gci_sedreams(x, fs, med, 1)$gci
    expect_parity(raw, f$gci_raw, rel = 0, abs = 0)
    round_half_up <- function(v) sign(v) * floor(abs(v) + 0.5)  # MATLAB round
    n <- round_half_up(raw * fs)
    n <- n[is.finite(n) & n >= 1]
    v <- cvp_interp1(round_half_up(s$time * fs), s$VUVDecisions, seq_along(x))
    v[is.na(v)] <- 0
    n <- sort(unique(n[v[n] >= 0.5]))
    expect_parity(n, f$GCI, rel = 0, abs = 0)
    track <- cvp_iaif_gci(x, fs, n / fs, f$p_vt, f$p_gl, 0.99, 1)
    if (!is.null(f[["g"]])) {  # f$g would partially match gci_raw
      samp_sens <- gate_expand_gci(f$sens_gci, fs, f$GCI / fs, length(track$g))
      expect_conditioned_bound(track$g, f[["g"]], "gci_g", f$case, samp_sens)
      expect_conditioned_bound(track$gd, f$gd, "gci_gd", f$case, samp_sens)
      res <- cvp_lpcresidual(x, 0.025 * fs, 0.005 * fs, fs / 1000 + 2)$res
      res_sens <- gate_expand_frames(f$sens_res, length(res), gate_round(25 / 1000 * fs) + 1, gate_round(5 / 1000 * fs))
      expect_conditioned_bound(res, f[["res"]], "res", f$case, res_sens)
    }
  })
})
