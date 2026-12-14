# Writes tools/inventory.csv: every COVAREP .m file, its kind, milestone and port status.
# Run from the package root: Rscript tools/make_inventory.R   (COVAREP_DIR, default ../covarep)
root <- normalizePath(Sys.getenv("COVAREP_DIR", "../covarep"))
f <- sub("^\\./", "", list.files(root, pattern = "\\.m$", recursive = TRUE))
skip <- "^(howtos|rpkg|distribution|documentation|external/(octave_only|backcompatibility_2015|freezeColors)|startup\\.m)"
vb_used <- c("enframe", "frq2mel", "v_findpeaks", "zerocros")
done <- c("lpcresidual", "maxlpresidual", "polarity_reskew", "pitch_srh", "gci_sedreams", "iaif", "iaif_gci", "iaif_ola",
          "daless_MW", "do_daless_filt", "do_daless_decomp", "peakslope", "mdq", "cpp", "get_vq_params", "se_vq", "VAD_SRH", "VAD_MFCC", "VAD_Drugman", "VAD_Drugman_FeatureExtraction", "formant_CGDZP", "getVowelSpace", "complex_cepstrum", "modified_group_delay_feature", "maximum_voiced_frequency", "fcht", "fchtgram", "gba2hspec", "drugmanunwrapping", "circmap", "wrappednormpdf", "wrappednormcdf", "wrappednormestim", "wrappednormrnd", "delay2spec", "spec2hspec", "replacezeros", "spec_derivative", "hspec2minphaseloghspec", "hspec2minphasehspec", "spec2minphasespec", "interp1ordered", "interp1td", "interp1_fixnan", "irregsampling2uniformsampling", "harmscale2hertzscale", "gen_analysis_times", "bandwidth2rootradius", "env_interp", "env_extrap_sins_dcny", "env_fihr", "env_fihrzp", "env_wlp_ste", "env_swlp_ste", "env_xlp_avs", "env_te", "peakdet", "AMPOS", "CRO", "detectmult", "FO", "OP", "peakshape", "rim", "simp", "smoo", "trimmer", "decom", "decom_sig", "oq_egg", "oq_egg_sig", "PicDetect", "NombredePics", "COVAREP_feature_formant_extraction_perfile", "COVAREP_feature_extraction", "COVAREP_formant_extraction", "hmpd_analysis_harmonic", "hmpd_analysis_features", "hmpd_analysis", "hmpd_synthesis", "hmpd_amplitude_envelope_estimate", "hmpd_amplitude_decompress", "hmpd_features_compress", "hmpd_phase_decompress", "fillf0", "hlin2hlog", "philin2philog", "hmpd_phase_smooth", "hmpd_phase_mean", "hmpd_phase_deviation", "hmpd_phase_pdd_correction", "ahm_air_analysis2", "hm_synthesis4", "sin_analysis", "sin_synthesis_ola", "spec_fit_freq_amp", "spec_getsins", "spec_getsins_f0", "rd_msp", "sin2shm", "sin2sig", "interp1_extrapbounds", "mainlobebw", "get_optimal_winlen", "Rd2tetpta", "gfm_spec_lf", "phase_rpspd", "env_dap", "polystab2", "env_dce_sfa", "env_dce_mfa", "env_dli_mfa", "hspec2spec", "hspec2fwcep", "fwcep2hspec", "detect_creaky_voice", "creaky_voice_do_detection", "get_all_creak_features", "get_delta_mat", "get_kd_creak_features", "get_short_pow", "get_zero_x_rate", "sil_unv_features", "res_peak", "get_res_peak_prom", "get_creak_h2h1", "get_ifp", "get_ishi_params_inter", "ishi_creak_detection", "get_MBS", "GCI_creak_postproc", "RCVD_reson_GCI", "RESON_dyProg_mat", "get_MBS_GCI_intervals", "search_res_interval_peaks")
name <- sub("\\.m$", "", basename(f))
ms <- function(p, n) {
  if (grepl("^feature_extraction/filterbanks", p)) return(c("out", "filterbanks out of scope"))
  if (grepl(skip, p)) return(c("out", "not COVAREP library code"))
  if (grepl("^external/voicebox", p)) return(if (n %in% vb_used) c("done", "") else c("out", "voicebox: not used"))
  if (n == "progressbar") return(c("out", "progress bar"))
  if (n == "wrap") return(c("done", "primitive"))
  if (n == "se_vq_varf0") return(c("out", "calls create_continuous_smooth_f0, which is not in COVAREP: cannot run"))
  if (n %in% c("beginend", "peakdetprogram")) return(c("out", "interactive script / text-file reader of the EGG peakdet program (no GUI, file format)"))
  if (n == "COVAREP_feature_formant_extraction") return(c("out", "directory loop over wav files calling the per-file function, which is ported (no wav reader or .mat writer in R)"))
  if (n %in% done) return(c("done", ""))
  if (n %in% c("gba2hspec")) return(c("M2", ""))
  if (grepl("^glottalsource/egg", p)) return(c("M7", ""))
  if (grepl("^glottalsource/(daless|se_vq|creaky)|^glottalsource/(peakslope|mdq|get_vq_params|cpp)\\.m", p)) return(c("M1", ""))
  if (grepl("^(voiceactivity|formant|spectrum)/|complex_cepstrum|maximum_voiced_frequency|modified_group_delay", p)) return(c("M2", ""))
  if (grepl("^(envelope|misc)/", p)) return(c("M3", ""))
  if (grepl("^sinusoidal/|glottal_models|rd_msp", p)) return(c("M4", ""))
  if (grepl("^vocoder/hmpd", p)) return(c("M5", ""))
  if (grepl("^feature_extraction/COVAREP", p)) return(c("M6", ""))
  c("?", "")
}
m <- t(mapply(ms, f, name))
inv <- data.frame(file = f, name = name, kind = ifelse(grepl("/private/", f), "private", "public"),
                  milestone = m[, 1], note = m[, 2],
                  status = ifelse(m[, 1] == "done", "done", ifelse(m[, 1] == "out", "out", "todo")))
inv <- inv[order(inv$file), ]
write.csv(inv, "tools/inventory.csv", row.names = FALSE)
print(table(inv$milestone, inv$status))
