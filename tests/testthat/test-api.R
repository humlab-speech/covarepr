public <- c("cvp_lpcresidual", "cvp_maxlpresidual", "cvp_polarity_reskew", "cvp_pitch_srh",
            "cvp_gci_sedreams", "cvp_iaif", "cvp_iaif_gci", "cvp_iaif_ola",
            # voice quality (milestone M1)
            "cvp_peakslope", "cvp_mdq", "cvp_cpp", "cvp_get_vq_params", "cvp_se_vq", "cvp_detect_creaky_voice",
            # voice activity (milestone M2)
            "cvp_vad_srh", "cvp_vad_mfcc", "cvp_vad_drugman", "cvp_formant_cgdzp", "cvp_get_vowel_space", "cvp_complex_cepstrum", "cvp_modified_group_delay_feature", "cvp_maximum_voiced_frequency", "cvp_fcht", "cvp_fchtgram", "cvp_gba2hspec", "cvp_drugmanunwrapping", "cvp_circmap", "cvp_wrappednormpdf", "cvp_wrappednormcdf", "cvp_wrappednormestim", "cvp_wrappednormrnd", "cvp_delay2spec", "cvp_spec2hspec", "cvp_replacezeros", "cvp_spec_derivative", "cvp_hspec2minphaseloghspec", "cvp_hspec2minphasehspec", "cvp_spec2minphasespec", "cvp_interp1ordered", "cvp_interp1td", "cvp_interp1_fixnan", "cvp_irregsampling2uniformsampling", "cvp_harmscale2hertzscale", "cvp_gen_analysis_times", "cvp_bandwidth2rootradius", "cvp_env_interp", "cvp_env_extrap_sins_dcny", "cvp_env_fihr", "cvp_env_fihrzp", "cvp_env_wlp_ste", "cvp_env_swlp_ste", "cvp_env_xlp_avs", "cvp_env_te", "cvp_peakdet", "cvp_ampos", "cvp_cro", "cvp_detectmult", "cvp_rim", "cvp_simp", "cvp_smoo", "cvp_trimmer", "cvp_decom", "cvp_decom_sig", "cvp_oq_egg", "cvp_oq_egg_sig", "cvp_picdetect", "cvp_nombredepics", "cvp_covarep_feature_formant_extraction_perfile", "cvp_covarep_feature_extraction", "cvp_covarep_formant_extraction", "cvp_hmpd_analysis", "cvp_hmpd_synthesis", "cvp_hmpd_options", "cvp_hmpd_amplitude_envelope_estimate", "cvp_hmpd_amplitude_decompress", "cvp_hmpd_features_compress", "cvp_hmpd_phase_decompress", "cvp_fillf0", "cvp_hlin2hlog", "cvp_philin2philog", "cvp_hmpd_phase_smooth", "cvp_hmpd_phase_mean", "cvp_hmpd_phase_deviation", "cvp_hmpd_phase_pdd_correction", "cvp_ahm_air_analysis2", "cvp_hm_synthesis4", "cvp_sin_analysis", "cvp_sin_synthesis_ola", "cvp_spec_fit_freq_amp", "cvp_spec_getsins", "cvp_spec_getsins_f0", "cvp_rd_msp", "cvp_sin2shm", "cvp_sin2sig", "cvp_interp1_extrapbounds", "cvp_mainlobebw", "cvp_get_optimal_winlen", "cvp_Rd2tetpta", "cvp_gfm_spec_lf", "cvp_phase_rpspd", "cvp_env_dap", "cvp_polystab2", "cvp_env_dce_sfa", "cvp_env_dce_mfa", "cvp_env_dli_mfa", "cvp_mcep_te",
            "cvp_hspec2spec", "cvp_hspec2fwcep", "cvp_fwcep2hspec")

# 0.5 s synthetic vowel at 120 Hz
vowel <- function(fs = 16000) {
  pulses <- as.numeric(seq_len(fs / 2) %% round(fs / 120) == 0)
  resonate <- function(x, f, bw) {
    r <- exp(-pi * bw / fs)
    as.numeric(stats::filter(x, c(2 * r * cos(2 * pi * f / fs), -r^2), method = "recursive"))
  }
  resonate(resonate(pulses, 700, 80), 1200, 90)
}

test_that("only the documented algorithms are exported", {
  expect_setequal(getNamespaceExports("covarepr"), public)
})

test_that("the documented pipeline recovers the pitch and closures of a synthetic vowel", {
  x <- vowel(); fs <- 16000
  polarity <- cvp_polarity_reskew(x, fs)
  expect_true(polarity %in% c(-1, 1))
  pitch <- cvp_pitch_srh(x, fs, 50, 500)
  f0 <- stats::median(pitch$F0s[pitch$VUVDecisions == 1])
  expect_equal(f0, 120, tolerance = 0.02)
  gci <- cvp_gci_sedreams(x, fs, f0, 1)$gci
  gci <- gci[gci > 0]
  expect_equal(stats::median(diff(gci)), 1 / 120, tolerance = 0.02)
  flow <- cvp_iaif_gci(x, fs, gci)
  expect_length(flow$g, length(x))
  expect_identical(dim(flow$a), c(21L, length(gci)))
})

test_that("results have the documented shapes", {
  x <- vowel(); fs <- 16000
  r <- cvp_lpcresidual(x, 400, 80, 18)
  expect_length(r$res, length(x))
  expect_identical(dim(r$LPCcoeff), c(19L, 100L))
  expect_length(cvp_maxlpresidual(x, fs, 18), length(x))
  frame <- cvp_iaif(x[1:400], fs)
  expect_length(frame$g, 400)
  expect_length(frame$a, 21)
  expect_length(frame$ag, 9)
  track <- cvp_iaif_ola(x, fs)
  expect_length(track$g, length(x))
  expect_identical(nrow(track$a), 21L)
})

test_that("a one-column or one-row matrix is the same signal as a vector", {
  x <- vowel()
  expect_identical(cvp_pitch_srh(matrix(x), 16000, 50, 500), cvp_pitch_srh(x, 16000, 50, 500))
  expect_identical(cvp_maxlpresidual(t(x), 16000, 18), cvp_maxlpresidual(x, 16000, 18))
})

test_that("unusable arguments are refused by name instead of being silently reshaped", {
  x <- vowel(); stereo <- cbind(x, x)
  calls <- list(
    lpcresidual = function(s, fs) cvp_lpcresidual(s, 400, 80, 18),
    maxlpresidual = function(s, fs) cvp_maxlpresidual(s, fs, 18),
    polarity_reskew = function(s, fs) cvp_polarity_reskew(s, fs),
    pitch_srh = function(s, fs) cvp_pitch_srh(s, fs, 50, 500),
    gci_sedreams = function(s, fs) cvp_gci_sedreams(s, fs, 120, 1),
    iaif = function(s, fs) cvp_iaif(s, fs),
    iaif_gci = function(s, fs) cvp_iaif_gci(s, fs, c(0.01, 0.02)),
    iaif_ola = function(s, fs) cvp_iaif_ola(s, fs))
  for (n in names(calls)) {
    start <- paste0("^", n, ": ")
    expect_error(calls[[n]](stereo, 16000), paste0(start, ".*one channel"))
    expect_error(calls[[n]]("a.wav", 16000), paste0(start, ".*numeric"))
    if (n != "lpcresidual") expect_error(calls[[n]](x, c(16000, 8000)), paste0(start, "fs "))
  }
  expect_error(cvp_iaif(x, 16000, p_vt = 20.5), "^iaif: p_vt ")
  expect_error(cvp_iaif_ola(x, 16000, winLen = NA_real_, winShift = 80), "^iaif_ola: winLen ")
  expect_error(cvp_pitch_srh(x, 16000, c(50, 60), 500), "^pitch_srh: f0min ")
  expect_error(cvp_polarity_reskew(x, 16000, use_maxlpresidual = NA), "^polarity_reskew: use_maxlpresidual ")
})
