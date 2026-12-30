# Approved by owner 2026-12-14: hmpd_phase_deviation, absolute. A filtered magnitude within 1 ulp of 1 is 0 in
# MATLAB (z < 1 is false) and sqrt(-2 log z) ~ 1.5e-8 here; worst measured 1.49e-8.
# macOS arm64 (helper-bounds.R) measures the same 1.49e-8; twice that exceeds 2e-8, which stays on every platform.
parity_bound_hmpd_pdd <- 2e-8
# Approved by owner 2026-12-14: hmpd_analysis (same random draws as MATLAB). PDM modulo 2*pi in rad (macOS worst
# 1.8e-9; Linux gcc worst 3.51e-9); PDD in interior rows only, absolute (macOS worst 2.3e-9; Linux worst 4.31e-9;
# the first and last 5 rows are not compared, see QUIRKS.md); cepstrally coded AE (amp_enc_method = 2), absolute
# (macOS worst 5.7e-12; Linux worst 6.9e-11).
# macOS arm64 since 2026-12-30 (helper-bounds.R): twice the worst measured with CVP_PARITY=full, in brackets.
parity_bound_hmpd_pdm <- if (cvp_exact_platform()) 6.1e-10 else 6e-9       # [3.0e-10, std]
parity_bound_hmpd_pdd_an <- if (cvp_exact_platform()) 3.8e-10 else 8e-9    # [1.9e-10, cep]
parity_bound_hmpd_aecep <- if (cvp_exact_platform()) 6.2e-13 else 2e-10    # [3.1e-13]
