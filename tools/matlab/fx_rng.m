% Records the draws of functions that use rand/randn, so tests can replay them (plan F4).
global CVP_LOG_U CVP_LOG_N
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
rng(7);
cvp_log_reset();
y = replacezeros([1 0 2 0 0 3 0]);              % misc/replacezeros: eps*rand(1, n)
fx_save('rng', 'replacezeros', struct('fn', 'replacezeros', 'y', y, 'u', CVP_LOG_U, 'n', CVP_LOG_N));
cvp_log_reset();
r = rand(3,2); q = randn(2,2);
fx_save('rng', 'shim', struct('fn', 'shim', 'r', r, 'q', q, 'u', CVP_LOG_U, 'n', CVP_LOG_N));
assert(isequal(CVP_LOG_U, r(:)) && isequal(CVP_LOG_N, q(:)));
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
