# Approved by owner 2026-12-14: COVAREP_feature_extraction, 1.2 s of speech, same random draws as MATLAB.
# Rd and Rd_conf, absolute (worst 2.5e-4 and 8.8e-7; Brent search with TolX = 0.01 follows rounding in the objective).
parity_bound_feat_rd <- 3e-4
parity_bound_feat_rdconf <- 1e-6
# macOS arm64 2026-12-30 (helper-bounds.R): Rd 2.5e-4 and Rd_conf 8.7e-7 as before; twice those exceed the bounds,
# which stay on every platform.
# creak: only the range [0, 1] is checked (MATLAB's filtfilt changes algorithm above 10000 samples, QUIRKS.md);
# HMPDD: the first and last 9 voiced rows are not compared (medfilt1 edge ill-conditioning, QUIRKS.md).
parity_feat_hmpdd_edge_rows <- 9
