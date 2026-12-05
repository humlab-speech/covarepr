# MATLAB behaviour reproduced on purpose

## COVAREP_feature_formant_extraction_perfile: supplying F0max skips the whole body
Verified with `tools/matlab/check_quirks.m` (R2025b): without `F0max` a 303-row table is returned
for `arctic_a0007.wav`; with `options.F0max = 400` MATLAB errors with
`Output argument "results" ... not assigned`. Cause: no `end` after the `F0max` default.
Port (phase 7): reproduce as an error when `F0max` is supplied, with an opt-in fix.
