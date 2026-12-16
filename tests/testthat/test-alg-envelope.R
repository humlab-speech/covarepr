test_that("bandwidth2rootradius matches MATLAB", {
  f <- fx_load("bandwidth2rootradius", "std")
  expect_parity(cvp_bandwidth2rootradius(as.vector(f$bw), f$fs), as.vector(f$r))
  expect_error(cvp_bandwidth2rootradius("a", 1), "^bandwidth2rootradius: ")
})
test_that("env_interp matches MATLAB", {
  for (case in fx_cases("env_interp")) {
    f <- fx_load("env_interp", case)
    extrap <- switch(f$mode, none = NULL, extrap = "extrap", fill = f$fill)
    r <- cvp_env_interp(f$sins, f$fs, f$dftlen, as.vector(f$extrap_dcny), f$method, extrap)
    expect_parity(r, f$E, label = case)
  }
  expect_error(cvp_env_interp(matrix(1:6, 2), 16000, 64), "^env_interp: ")
})
test_that("env_extrap_sins_dcny matches MATLAB", {
  for (case in fx_cases("env_extrap_sins_dcny")) {
    f <- fx_load("env_extrap_sins_dcny", case)
    r <- cvp_env_extrap_sins_dcny(f$sins, f$fs, f$method, if (f$mf0 > 0) f$mf0)
    expect_parity(r, f$r, label = case)
  }
})
test_that("env_fihr and env_fihrzp match MATLAB", {
  for (g in c("env_fihr", "env_fihrzp")) for (case in fx_cases(g)) {
    f <- fx_load(g, case)
    r <- (if (g == "env_fihr") cvp_env_fihr else cvp_env_fihrzp)(as.vector(f$seg), f$fs, f$f0, f$order)
    expect_bound(r$LP, as.vector(f$LP), paste0(g, "_lp"), case)
    expect_parity(r$Energy, as.vector(f$E), label = paste(g, case, "E"))
  }
})

test_that("weighted linear prediction matches MATLAB", {
  for (g in c("env_wlp_ste", "env_swlp_ste")) for (case in fx_cases(g)) {
    f <- fx_load(g, case)
    fun <- get(paste0("cvp_", g))
    m <- if (f$m > 0) f$m
    if (f$fn == "error") { expect_error(fun(as.vector(f$s), f$p, m, f$k), paste0("^", g, ": ")); next }
    r <- fun(as.vector(f$s), f$p, m, f$k)
    expect_bound(r$A, as.vector(f$A), paste0(g, "_a"), case)
    expect_parity(r$w, as.vector(f$w), label = paste(g, case, "w"))
  }
  set.seed(1); r <- cvp_env_wlp_ste(numeric(50), 4); expect_true(all(is.finite(r$A)))
})
test_that("env_xlp_avs matches MATLAB", {
  for (case in fx_cases("env_xlp_avs")) {
    f <- fx_load("env_xlp_avs", case)
    r <- cvp_env_xlp_avs(as.vector(f$s), f$p, if (f$m > 0) f$m)
    expect_parity(r$A, as.vector(f$A), abs = 5e-11, label = paste(case, "A"))
    expect_parity(r$Z, f$Z, label = paste(case, "Z"))
  }
})

test_that("env_te matches MATLAB", {
  for (case in fx_cases("env_te")) {
    f <- fx_load("env_te", case)
    gamma <- if (f$hasgamma == 1) f$gamma
    if (f$fn == "error") { expect_error(cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, gamma), "^env_te: ", label = case); next }
    r <- cvp_env_te(f$S, f$order, f$mode, f$maxit, f$prec, f$pf, gamma)
    expect_parity(r$E, f$E, label = paste(case, "E"))
    expect_identical(r$n, as.vector(f$n), label = paste(case, "n"))
    expect_parity(r$cc, f$cc, label = paste(case, "cc"))
  }
})

.frames_of <- function(f) lapply(seq_len(f$M), function(i) list(sins = f[[paste0("sins", i)]]))
test_that("discrete cepstrum envelopes match MATLAB", {
  for (case in fx_cases("env_dce_mfa")) {
    f <- fx_load("env_dce_mfa", case)
    r <- cvp_env_dce_mfa(.frames_of(f), f$fs, f$order, f$extrap == 1, dftlen = 512)
    expect_parity(r$cc, as.vector(f$cc), label = paste(case, "cc"))
    expect_parity(r$Dk, as.vector(f$Dk), label = paste(case, "Dk"))
    expect_parity(r$E, as.vector(f$E), label = paste(case, "E"))
    for (i in seq_len(f$M)) expect_parity(r$a[[i]], as.vector(f[[paste0("a", i)]]), label = paste(case, "a", i))
  }
  for (case in fx_cases("env_dce_sfa")) {
    f <- fx_load("env_dce_sfa", case)
    r <- cvp_env_dce_sfa(.frames_of(f)[[1]], f$fs, f$order, f$extrap == 1, lr = if (f$lr >= 0) f$lr, dftlen = 512)
    expect_parity(r$cc, as.vector(f$cc), label = paste(case, "cc"))
    expect_parity(r$E, as.vector(f$E), label = paste(case, "E"))
  }
  expect_error(cvp_env_dce_sfa(list(sins = matrix(1:6, 2)), 16000, 4, scale = "bark"), "^env_dce_sfa: ")
})
test_that("env_dli_mfa matches MATLAB", {
  for (case in fx_cases("env_dli_mfa")) {
    f <- fx_load("env_dli_mfa", case)
    expect_parity(cvp_env_dli_mfa(.frames_of(f), f$fs, 512, f$extrap == 1), as.vector(f$E), label = case)
  }
})

test_that("env_dap matches MATLAB", {
  for (case in fx_cases("env_dap")) {
    f <- fx_load("env_dap", case)
    opt <- if (case == "opt") list(maxit = f$maxit, alpha = f$alpha, dISthresh = f$dISthresh) else list()
    r <- cvp_env_dap(f$sins, f$fs, f$order, f$dftlen, opt)
    expect_parity(r$g, as.vector(f$g), label = paste(case, "g"))
    expect_parity(r$a, as.vector(f$a), label = paste(case, "a"))
    expect_parity(r$E, as.vector(f$E), label = paste(case, "E"))
  }
})
test_that("polystab2 matches MATLAB on stable input and stabilises otherwise", {
  for (case in fx_cases("polystab2")) {
    f <- fx_load("polystab2", case)
    expect_parity(cvp_polystab2(as.vector(f$a), f$modmax), f$b, label = case)
  }
  b <- cvp_polystab2(c(1, -3, 2.5, -0.6))   # roots 2.17, 0.4+-0.1i (radius > 1 for the first)
  expect_true(all(Mod(polyroot(rev(as.vector(b)))) <= 1 + 1e-9))
  expect_error(cvp_polystab2(numeric(0)), "^polystab2: ")
})

test_that("phase_rpspd matches MATLAB given the same random draws", {
  for (case in fx_cases("phase_rpspd")) {
    f <- fx_load("phase_rpspd", case)
    frames <- lapply(seq_len(f$nf), function(n) list(t = f$t[n], f0 = f$f0[n], sins = f[[paste0("sins", n)]]))
    u <- as.vector(f$u); pos <- 0
    rand <- function(n) { r <- u[pos + seq_len(n)]; pos <<- pos + n; r }
    opt <- list(pd_vtf_rm = f$pd_vtf_rm == 1, dc_phase = f$dc_phase, polarity_inv = f$polarity_inv == 1,
                pd_method = f$pd_method, harm2freq = f$harm2freq == 1, dftlen = f$dftlen)
    r <- covarepr:::.phase_rpspd(frames, f$fs, opt, rand)
    expect_parity(r$PE, f$PE, label = paste(case, "PE"))
    if (f$pd_vtf_rm == 1) expect_parity(r$AE, f$AE, label = paste(case, "AE")) else expect_null(r$AE)
    expect_equal(pos, length(u), label = paste(case, "draws used"))
  }
  set.seed(2); r <- cvp_phase_rpspd(list(list(t = 0, f0 = 100, sins = rbind(c(0, 100, 200, 300, 400, 500), 1, 0.1))), 16000, list(dftlen = 256))
  expect_equal(dim(r$PE), c(1, 6))
  expect_error(cvp_phase_rpspd(list(), 16000), "^phase_rpspd: ")
})
test_that("env_te does not depend on the number of threads", {
  set.seed(4)
  S <- t(apply(matrix(rnorm(12 * 256), 12), 1, stats::fft))
  old <- options(covarepr.threads = 1); r1 <- cvp_env_te(S, 20); options(covarepr.threads = 4); r4 <- cvp_env_te(S, 20); options(old)
  expect_identical(r4, r1)
})
