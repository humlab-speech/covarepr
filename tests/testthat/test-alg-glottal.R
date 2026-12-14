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
