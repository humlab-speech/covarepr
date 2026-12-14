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

.frames_pack <- function(f) {
  nc <- as.vector(f$ncols); ends <- cumsum(nc); starts <- ends - nc + 1
  lapply(seq_len(f$nf), function(i) list(t = f$t[i], f0 = f$f0[i], sins = f$sins[, starts[i]:ends[i], drop = FALSE]))
}
test_that("hmpd_amplitude_envelope_estimate matches MATLAB", {
  for (case in fx_cases("hmpd_amplitude_envelope_estimate")) {
    f <- fx_load("hmpd_amplitude_envelope_estimate", case)
    r <- cvp_hmpd_amplitude_envelope_estimate(.frames_pack(f), f$fs, list(dftlen = 1024, amp_def = -300, amp_f0norm = f$amp_f0norm == 1, pd_vtf_rm = f$pd_vtf_rm == 1))
    expect_parity(r$AE, f$AE, label = paste(case, "AE"))
    s <- do.call(cbind, lapply(r$frames, function(x) x$sins))
    e <- f$sins2
    nonph <- setdiff(seq_len(nrow(e)), 3)
    expect_parity(s[nonph, , drop = FALSE], e[nonph, , drop = FALSE], label = paste(case, "sins"))
    d <- s[3, ] - e[3, ]
    expect_parity(d - round(d / 2 / pi) * 2 * pi, numeric(length(d)), rel = 0, abs = parity_bound_sin_phase,
                  label = paste(case, "sins phase mod 2pi"))
  }
})
test_that("hmpd_features_compress matches MATLAB", {
  for (case in fx_cases("hmpd_features_compress")) {
    f <- fx_load("hmpd_features_compress", case)
    opt <- list(amp_enc_method = f$amp_enc_method, amp_log = f$amp_log == 1, pdm_log = f$pdm_log == 1, pdd_log = f$pdd_log == 1, amp_order = f$amp_order,
                pdm_log_hb = f$pdm_log_hb, pdm_order = f$pdm_order, pdd_order = f$pdd_order, dftlen = f$dftlen)
    u <- as.vector(f$u); pos <- 0
    rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
    r <- covarepr:::.hmpd_features_compress(f$AE, f$PDM, f$PDD, f$fs, opt, rand)
    expect_parity(r$AE, f$AEC, label = paste(case, "AE")); expect_parity(r$PDM, f$PDMC, label = paste(case, "PDM")); expect_parity(r$PDD, f$PDDC, label = paste(case, "PDD"))
    expect_equal(pos, length(u), label = paste(case, "draws"))
  }
  expect_error(cvp_hmpd_features_compress(matrix(1, 2, 5), matrix(1, 2, 5), matrix(1, 2, 5), 16000, list(amp_enc_method = 2, amp_log = FALSE, amp_order = 4, pdm_log = FALSE, pdd_log = FALSE)), "^hmpd_features_compress: ")
})
test_that("hmpd_amplitude_decompress matches MATLAB", {
  for (case in fx_cases("hmpd_amplitude_decompress")) {
    f <- fx_load("hmpd_amplitude_decompress", case)
    opt <- list(defdbamp = -300, enc = list(dftlen = f$dftlen, amp_enc_method = f$amp_enc_method, amp_log = f$amp_log == 1, amp_f0norm = f$amp_f0norm == 1))
    r <- cvp_hmpd_amplitude_decompress(f$AE, f$f0s, f$fs, opt)
    expect_parity(r$AH, f$AH, label = paste(case, "AH")); expect_parity(r$APH, f$APH, label = paste(case, "APH"))
  }
  expect_error(cvp_hmpd_amplitude_decompress(matrix(1, 1, 5), cbind(0, 100), 16000, list(defdbamp = -300, enc = list(dftlen = 64, amp_enc_method = 2))), "^hmpd_amplitude_decompress: ")
})
test_that("hmpd_phase_decompress matches MATLAB given the same draws", {
  for (case in fx_cases("hmpd_phase_decompress")) {
    f <- fx_load("hmpd_phase_decompress", case)
    u <- as.vector(f$u); pos <- 0
    rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
    opt <- list(pdv_corrthresh = 0.75, enc = list(dftlen = f$dftlen, pdm_log = FALSE, pdd_log = f$pdd_log == 1))
    r <- covarepr:::.hmpd_phase_decompress(if (f$hasPDM == 1) f$PDM, f$PDD, f$f0s, f$fs, opt, rand)
    expect_parity(r, f$RPS, label = case)
    expect_equal(pos, length(u), label = paste(case, "draws"))
  }
})

.hmpd_cfg <- lapply(list(std = list(), noadapt = list(sin = list(fadapted = FALSE)), cep = list(amp_enc_method = 2, amp_log = TRUE, amp_order = 24),
                  pdlog = list(pdm_log = TRUE, pdm_order = 40, pdd_log = TRUE, pdd_order = 20), noamp = list(amp_f0norm = FALSE, pd_vtf_rm = FALSE),
                  srh = list(f0min = 70, f0max = 300)), function(o) c(list(dftlen = 256, sin_nbat = 2), o))
.replay <- function(u) { pos <- 0; list(rand = function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }, used = function() pos) }
test_that("hmpd_analysis matches MATLAB given the same draws", {
  for (case in fx_cases("hmpd_analysis")) {
    f <- fx_load("hmpd_analysis", case)
    u <- as.vector(f$u); rp <- .replay(u)
    r <- covarepr:::.hmpd_analysis(as.vector(f$wav), f$fs, if (f$hasf0 == 1) f$f0in, .hmpd_cfg[[case]], rp$rand)
    expect_parity(r$f0s, f$f0s, label = paste(case, "f0s"))
    if (case == "cep") expect_parity(r$AE, f$AE, rel = 0, abs = parity_bound_hmpd_aecep, label = "cep AE")
    else expect_parity(r$AE, f$AE, label = paste(case, "AE"))
    d <- r$PDM - f$PDM
    expect_parity(d - round(d / 2 / pi) * 2 * pi, 0 * d, rel = 0, abs = parity_bound_hmpd_pdm, label = paste(case, "PDM mod 2pi"))
    inn <- 6:(nrow(r$PDD) - 5)
    expect_parity(r$PDD[inn, ], f$PDD[inn, ], rel = 0, abs = parity_bound_hmpd_pdd_an, label = paste(case, "PDD interior"))
    expect_true(all(is.finite(r$PDD)) && (case == "pdlog" || all(r$PDD >= 0)), label = paste(case, "PDD sane"))
    expect_equal(rp$used(), length(u), label = paste(case, "draws"))
  }
})
test_that("hmpd_synthesis matches MATLAB given the same draws", {
  for (case in fx_cases("hmpd_synthesis")) {
    f <- fx_load("hmpd_synthesis", case)
    a <- fx_load("hmpd_analysis", f$src)
    enc <- .hmpd_cfg[[f$src]]
    opt <- list(enc = enc, rps_randunvoiced = f$ru == 1)
    if (f$fn == "error") { expect_error(cvp_hmpd_synthesis(f$f0s, f$AE, f$PDM, f$PDD, f$fs, f$wavlen, opt), "^hmpd_"); next }
    rp <- .replay(as.vector(f$u))
    r <- covarepr:::.hmpd_synthesis(f$f0s, f$AE, f$PDM, f$PDD, f$fs, f$wavlen, opt, rp$rand)
    expect_parity(r$syn, as.vector(f$syn), label = case)
    expect_equal(rp$used(), length(f$u), label = paste(case, "draws"))
  }
})
