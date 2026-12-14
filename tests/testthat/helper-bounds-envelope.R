# Approved by owner 2026-12-14: env_fihr/env_fihrzp coefficients differ from MATLAB by cos() round-off
# amplified by lpc. max|actual - expected| <= bound * max|expected|; macOS worst measured 2.1e-11 (fihr,
# f0 = 250) and 7.3e-12 (fihrzp, f0 = 130); Linux x86_64/gcc worst 2.15e-11 (fihrzp).
parity_bounds_envelope <- c(env_fihr_lp = 5e-11, env_fihrzp_lp = 5e-11,
                              env_wlp_ste_a = 5e-11, env_swlp_ste_a = 5e-11)
# Also approved 2026-12-14: env_wlp_ste / env_swlp_ste coefficients (ill-conditioned normal equations; macOS worst
# 2.1e-11 and 7.6e-12 of max|A|; Linux gcc worst 1.17e-11; the weights w are exact to 4e-16).
