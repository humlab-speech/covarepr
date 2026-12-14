# PROPOSED 2026-12-13, awaiting owner approval: at 22.05 kHz and above the Ishi band-pass is unstable in MATLAB itself
# (outputs 1e52 and up, QUIRKS.md), so the last bits of the garbage decide a value near 0: one IFP frame (arctic_bdl1,
# 32 kHz, the last frame, 4.95e-4 against 0) differs. Everything else is exact. Below 22.05 kHz IFP is exact too.
ifp_flips <- function(actual, expected, fs, allowed, case) {
  differ <- sum(!(abs(actual - expected) <= 1e-10 * abs(expected) + 1e-12))
  if (fs >= 22050) testthat::expect_lte(differ, allowed, label = paste(case, "IFP values differing"))
  else expect_parity(actual, expected, label = paste(case, "IFP"))
}
test_that("ishi_creak_detection matches MATLAB", {
  for_cases("ishi", function(x, fs, f) {
    x <- x[seq_len(min(length(x), 9999))]   # fixtures stop where filtfilt changes algorithm (QUIRKS.md)
    r <- suppressWarnings(cvp_ishi_creak_detection_raw(x, fs))
    expect_parity(r$t_pow, f$t_pow, label = paste(f$case, "t_pow"))
    expect_parity(r$peak_idx, f$idx, rel = 0, abs = 0, label = paste(f$case, "idx"))
    expect_parity(r$t_IFP, f$t_IFP, rel = 0, abs = 0, label = paste(f$case, "t_IFP"))
    ifp_flips(r$IFP, f$IFP, fs, 1, f$case)
    expect_parity(r$rise, f$rise, label = paste(f$case, "rise"))
    expect_parity(r$fall, f$fall, label = paste(f$case, "fall"))
    expect_parity(r$IPS, f$IPS, label = paste(f$case, "IPS"))
  }, error = "^creak: ")
})
test_that("get_ishi_params_inter matches MATLAB", {
  for_cases("ishi_inter", function(x, fs, f) {
    x <- x[seq_len(min(length(x), 9999))]
    r <- suppressWarnings(cvp_get_ishi_params_inter_raw(x, fs))
    for (k in c("rise", "fall", "IPS")) expect_parity(r[[k]], f[[k]], label = paste(f$case, k))
    ifp_flips(r$IFP, f$IFP, fs, round(10 * fs / 1000), f$case)   # one frame of interpolation
  }, error = "^creak: ")
})

test_that("get_kd_creak_features matches MATLAB", {
  for_cases("creak_kd", function(x, fs, f) {
    r <- suppressWarnings(cvp_get_kd_creak_features_raw(x, fs))
    for (k in c("ZCR", "F0", "F0mean", "enerN", "pow_std", "creakF0")) expect_parity(r[[k]], f[[k]], label = paste(f$case, k))
    expect_bound(r$H2H1, f$H2H1, "creak_h2h1", f$case)
    # PROPOSED absolute bound, awaiting owner approval (macOS worst 7.4e-10, Linux gcc worst 1.05e-9)
    expect_parity(r$res_p, f$res_p, rel = 0, abs = 2e-9, label = paste(f$case, "res_p"))
  }, error = "^creak: ")
})

test_that("detect_creaky_voice matches MATLAB", {
  for_cases("creak", function(x, fs, f) {
    x <- x[seq_len(min(length(x), 9999))]   # fixtures stop where filtfilt changes algorithm (QUIRKS.md)
    r <- suppressWarnings(cvp_detect_creaky_voice(x, fs))
    expect_parity(r$creak_pp[, 2], f$pp[, 2], rel = 0, abs = 0, label = paste(f$case, "sample"))
    expect_parity(r$creak_bin, f$bin, rel = 0, abs = 0, label = paste(f$case, "decision"))
    # PROPOSED 2026-12-13, awaiting owner approval: absolute bounds on the network output. Decisions are exact.
    # Below 22.05 kHz the worst measured gap is 5.2e-10 (syn_dc; the residual's 1e-8 gap passes through the features);
    # at 22.05 kHz and above the Ishi band-pass is unstable in MATLAB (QUIRKS.md): 1.2e-5 (arctic_bdl1, 32 kHz).
    expect_parity(r$creak_pp[, 1], f$pp[, 1], rel = 0, abs = if (fs >= 22050) 2e-5 else 1e-9,
                  label = paste(f$case, "probability"))
  }, error = "^creak: ")
})
