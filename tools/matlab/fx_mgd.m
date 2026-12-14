% modified_group_delay_feature (plan M2); the spectrogram is saved for every 11th frame to stay in the size budget. The function calls wavread, which no longer exists: a shim feeds it the signal.
addpath(fullfile(fileparts(mfilename('fullpath')), 'shim'));
fx_each('mgd', {'std', struct('rho', 0.4, 'gamma', 0.9, 'ncoef', 12, 'shift', 0.010); 'tuned', struct('rho', 0.2, 'gamma', 0.5, 'ncoef', 20, 'shift', 0.005)}, @run_mgd);

function s = run_mgd(c, p)
global CVP_X CVP_FS
CVP_X = c.x; CVP_FS = c.fs;
[g, cep, ts] = modified_group_delay_feature('unused.wav', p.rho, p.gamma, p.ncoef, p.shift);
s = struct('grp_phase', g(:, 1:11:end), 'cep', cep, 'ts', ts(:));
end
