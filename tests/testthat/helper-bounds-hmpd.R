# Approved by owner 2026-12-14: hmpd_phase_deviation, absolute. A filtered magnitude within 1 ulp of 1 is 0 in
# MATLAB (z < 1 is false) and sqrt(-2 log z) ~ 1.5e-8 here; worst measured 1.49e-8.
parity_bound_hmpd_pdd <- 2e-8
# Approved by owner 2026-12-14: hmpd_analysis (same random draws as MATLAB). PDM modulo 2*pi in rad (worst 1.8e-9);
# PDD in interior rows only, absolute (worst 2.3e-9; the first and last 5 rows are not compared, see QUIRKS.md);
# cepstrally coded AE (amp_enc_method = 2), absolute (worst 5.7e-12).
parity_bound_hmpd_pdm <- 2e-9
parity_bound_hmpd_pdd_an <- 3e-9
parity_bound_hmpd_aecep <- 1e-11
