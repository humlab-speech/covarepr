test_that("Rd2tetpta matches MATLAB", {
  f <- fx_load("Rd2tetpta", "std")
  r <- cvp_Rd2tetpta(as.vector(f$Rd))
  expect_parity(r$te, as.vector(f$te)); expect_parity(r$tp, as.vector(f$tp)); expect_parity(r$ta, as.vector(f$ta))
  expect_error(cvp_Rd2tetpta("a"), "^Rd2tetpta: ")
})
test_that("gfm_spec_lf matches MATLAB", {
  for (case in fx_cases("gfm_spec_lf")) {
    f <- fx_load("gfm_spec_lf", case)
    expect_parity(cvp_gfm_spec_lf(as.vector(f$f), f$fs, f$T0, f$Ee, f$te, f$tp, f$ta), as.vector(f$G), label = case)
  }
  expect_error(cvp_gfm_spec_lf(100, 16000, 0.01, 1, 0.4, 0.5, 0.01), "^gfm_spec_lf: ")
})

test_that("sin2shm matches MATLAB", {
  for (case in fx_cases("sin2shm")) {
    f <- fx_load("sin2shm", case)
    opt <- list(nbh = f$nbh, max_freq = if (f$max_freq >= 0) f$max_freq, prevpow2 = f$prevpow2 == 1, dc_extrap = f$dc_extrap)
    expect_parity(cvp_sin2shm(f$sins, opt), as.vector(f$M), label = case)
  }
  expect_error(cvp_sin2shm(matrix(1, 2, 4)), "^sin2shm: ")
})
test_that("sin2sig matches MATLAB", {
  for (case in fx_cases("sin2sig")) {
    f <- fx_load("sin2sig", case)
    r <- cvp_sin2sig(f$sins, f$fs, f$winlen)
    expect_parity(r$s, as.vector(f$s), label = paste(case, "s")); expect_parity(r$t, as.vector(f$t), label = paste(case, "t"))
  }
  expect_error(cvp_sin2sig(matrix(1, 3, 2), 16000, 5, 1), "^sin2sig: ")
})
test_that("interp1_extrapbounds matches MATLAB", {
  for (case in fx_cases("interp1_extrapbounds")) {
    f <- fx_load("interp1_extrapbounds", case)
    expect_parity(cvp_interp1_extrapbounds(as.vector(f$x)), as.vector(f$r), label = case)
  }
})
test_that("mainlobebw matches MATLAB", {
  for (case in fx_cases("mainlobebw")) {
    f <- fx_load("mainlobebw", case)
    expect_parity(cvp_mainlobebw(as.vector(f$win), f$fs), as.vector(f$bw), label = case)
  }
})
test_that("get_optimal_winlen matches MATLAB", {
  for (case in fx_cases("get_optimal_winlen")) {
    f <- fx_load("get_optimal_winlen", case)
    opt <- list(win_durnbper = f$win_durnbper, use_ls = f$use_ls == 1, fquasiharm = f$fquasiharm == 1, win_ls_marg = f$win_ls_marg)
    expect_identical(cvp_get_optimal_winlen(f$f0s, f$fs, f$ind, opt), as.vector(f$winlen), label = case)
  }
})

test_that("rd_msp matches MATLAB", {
  for (case in fx_cases("rd_msp")) {
    f <- fx_load("rd_msp", case)
    frames <- lapply(seq_len(f$nf), function(n) list(t = f$t[n], f0 = f$f0[n], sins = f[[paste0("sins", n)]]))
    expect_parity(cvp_rd_msp(frames, f$fs, list(search_method = f$search_method)), f$rds, label = case)
  }
  expect_error(cvp_rd_msp(list(), 16000), "^rd_msp: ")
})

test_that("spectral peak helpers match MATLAB", {
  for (case in fx_cases("spec_fit_freq_amp")) {
    f <- fx_load("spec_fit_freq_amp", case)
    r <- cvp_spec_fit_freq_amp(as.vector(f$S), f$fs, f$index, if (f$zp > 0) f$zp, if (f$zp > 0) 2)
    expect_parity(r$freq, as.vector(f$freq), label = paste(case, "freq")); expect_parity(r$amp, as.vector(f$amp), label = paste(case, "amp"))
    expect_parity(as.numeric(r$p), as.numeric(f$p), label = paste(case, "p"))
  }
  for (case in fx_cases("spec_getsins")) {
    f <- fx_load("spec_getsins", case)
    expect_parity(cvp_spec_getsins(as.vector(f$S), f$fs, if (f$zp > 0) f$zp, if (f$zp > 0) 2), f$sins, label = case)
  }
  for (case in fx_cases("spec_getsins_f0")) {
    f <- fx_load("spec_getsins_f0", case)
    expect_parity(cvp_spec_getsins_f0(as.vector(f$S), f$fs, f$f0, if (f$max_h > 0) f$max_h), f$sins, label = case)
  }
  expect_error(cvp_spec_fit_freq_amp(rep(1 + 0i, 8), 16000, 3, 2), "^spec_fit_freq_amp: ")
  expect_error(cvp_spec_getsins_f0(rep(1 + 0i, 7), 16000, 100), "^spec_getsins_f0: ")
})

.sin_cfg <- list(ls = list(), ls_quasi = list(fquasiharm = TRUE), peaks_h = list(use_ls = FALSE), peaks_qh = list(use_ls = FALSE, fquasiharm = TRUE),
                 peaks_nonh = list(use_ls = FALSE, fharmonic = FALSE, win_durf0sync = FALSE),
                 peaks_nonh_t = list(use_ls = FALSE, fharmonic = FALSE, win_durf0sync = FALSE, win_dur = 0.025),
                 keep_edge = list(win_dropoutside = FALSE), drop_edge = list(), adapt = list(fadapted = TRUE), resyn = list(resyn = TRUE),
                 resyn_peaks = list(resyn = TRUE, use_ls = FALSE), dft = list(use_ls = FALSE, dftlen = 2048, frames_keepspec = TRUE),
                 hamming = list(win_fn = "hamming", normstr = "max(win)", use_ls = FALSE))
test_that("sin_analysis matches MATLAB", {
  for (case in fx_cases("sin_analysis")) {
    f <- fx_load("sin_analysis", case)
    wav <- as.vector(f$wav)
    r <- cvp_sin_analysis(wav, f$fs, f$f0s, .sin_cfg[[case]])
    fr <- r$frames
    expect_equal(length(fr), f$nf, label = paste(case, "frames"))
    expect_parity(vapply(fr, function(x) x$t, 0), as.vector(f$t), label = paste(case, "t"))
    expect_identical(vapply(fr, function(x) x$winlen, 0), as.vector(f$winlen), label = paste(case, "winlen"))
    expect_identical(vapply(fr, function(x) x$dftlen, 0), as.vector(f$dftlen), label = paste(case, "dftlen"))
    expect_identical(vapply(fr, function(x) ncol(x$sins), 0L) * 1, as.vector(f$ncols), label = paste(case, "ncols"))
    S <- do.call(cbind, lapply(fr, function(x) x$sins))
    expect_parity(S[-3, , drop = FALSE], f$sins[-3, , drop = FALSE], abs = 5e-12, label = paste(case, "sins (not phase)"))
    d <- S[3, ] - f$sins[3, ]
    expect_parity(d - round(d / 2 / pi) * 2 * pi, numeric(length(d)), rel = 0, abs = parity_bound_sin_phase, label = paste(case, "phase mod 2pi"))
    if (!is.null(f[["f0"]])) expect_parity(vapply(fr, function(x) x$f0, 0), as.vector(f$f0), label = paste(case, "f0"))
    if (!is.null(f[["RCN"]])) expect_parity(vapply(fr, function(x) x$RCN, 0), as.vector(f$RCN), rel = 1e-6, abs = 0, label = paste(case, "RCN"))
    if (!is.null(f[["SNR"]])) expect_parity(vapply(fr, function(x) x$SNR, 0), as.vector(f$SNR), label = paste(case, "SNR"))
    if (!is.null(f[["syn"]])) expect_parity(r$syn, as.vector(f$syn), abs = 1e-11, label = paste(case, "syn"))
    if (!is.null(f[["S"]])) expect_parity(do.call(rbind, lapply(fr, function(x) x$S)), f$S, label = paste(case, "S"))
  }
  expect_error(cvp_sin_analysis(numeric(100), 16000, matrix(c(0.1, 0.2), 1), list(fadapted = TRUE, fquasiharm = TRUE)), "^sin_analysis: ")
})
test_that("sin_synthesis_ola matches MATLAB", {
  for (case in fx_cases("sin_synthesis_ola")) {
    f <- fx_load("sin_synthesis_ola", case)
    a <- fx_load("sin_analysis", f$src)
    wav <- as.vector(a$wav)
    fr <- cvp_sin_analysis(wav, f$fs, a$f0s, .sin_cfg[[f$src]])$frames
    if (f$fn == "error") { expect_error(cvp_sin_synthesis_ola(fr, f$wavlen, f$fs, list(syn_dc = f$syn_dc == 1)), "^sin_synthesis_ola: "); next }
    expect_parity(cvp_sin_synthesis_ola(fr, f$wavlen, f$fs, list(syn_dc = f$syn_dc == 1))$syn, as.vector(f$syn), label = case)
  }
})

test_that("hm_synthesis4 matches MATLAB", {
  for (case in fx_cases("hm_synthesis4")) {
    f <- fx_load("hm_synthesis4", case)
    nc <- as.vector(f$ncols); ends <- cumsum(nc); starts <- ends - nc + 1
    frames <- lapply(seq_len(f$nf), function(i) list(t = f$t[i], f0 = f$f0[i],
                      sins = if (nc[i] > 0) f$sins[, starts[i]:ends[i], drop = FALSE] else NULL))
    r <- cvp_hm_synthesis4(frames, f$wavlen, f$fs, list(syn_dc = f$syn_dc == 1))
    expect_parity(r$syn, as.vector(f$syn), label = case)
  }
  expect_error(cvp_hm_synthesis4(list(list(t = 0, f0 = 100, sins = matrix(1, 3, 2))), 100, 16000), "^hm_synthesis4: ")
})

.ahm_cfg <- list(final = list(), nofinal = list(do_final_ahm_step = FALSE), f0time = list(use_f0time = TRUE, do_final_ahm_step = FALSE),
                 maxit4 = list(maxit = 4, do_final_ahm_step = FALSE), nbat2 = list(nbat = 2, do_final_ahm_step = FALSE),
                 f0min = list(f0min = 125, do_final_ahm_step = FALSE))
test_that("ahm_air_analysis2 matches MATLAB", {
  for (case in fx_cases("ahm_air_analysis2")) {
    f <- fx_load("ahm_air_analysis2", case)
    r <- cvp_ahm_air_analysis2(as.vector(f$wav), f$fs, f$f0in, .ahm_cfg[[case]])
    fr <- r$frames
    expect_equal(length(fr), f$nf, label = paste(case, "frames"))
    expect_parity(r$f0sout, f$f0sout, label = paste(case, "f0sout"))
    expect_parity(vapply(fr, function(x) x$t, 0), as.vector(f$t), label = paste(case, "t"))
    expect_parity(vapply(fr, function(x) x$f0, 0), as.vector(f$f0), label = paste(case, "f0"))
    expect_identical(vapply(fr, function(x) x$winlen, 0), as.vector(f$winlen), label = paste(case, "winlen"))
    sins <- do.call(cbind, lapply(fr, function(x) if (f$final == 1) x$sins else x$sin))
    expect_identical(as.vector(f$ncols), vapply(fr, function(x) ncol(if (f$final == 1) x$sins else x$sin), 0L) * 1)
    rows <- seq_len(nrow(sins)); ph <- 3
    expect_parity(sins[-ph, , drop = FALSE], f$sins[-ph, , drop = FALSE], abs = 5e-12, label = paste(case, "sins"))
    d <- sins[ph, ] - f$sins[ph, ]
    expect_parity(d - round(d / 2 / pi) * 2 * pi, numeric(length(d)), rel = 0, abs = parity_bound_ahm_phase, label = paste(case, "phase mod 2pi"))
    if (f$final == 0) {
      expect_identical(vapply(fr, function(x) x$H, 0), as.vector(f$H), label = paste(case, "H"))
      expect_identical(vapply(fr, function(x) x$Hmax, 0), as.vector(f$Hmax), label = paste(case, "Hmax"))
      expect_parity(vapply(fr, function(x) x$RCN, 0), as.vector(f$RCN), rel = 1e-6, abs = 0, label = paste(case, "RCN"))
    }
  }
  expect_error(cvp_ahm_air_analysis2(numeric(4000), 16000, cbind(c(0, 0.1), c(100, 0))), "^ahm_air_analysis2: ")
})
