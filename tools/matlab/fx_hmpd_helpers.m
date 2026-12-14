% Private helpers of vocoder/hmpd (plan M5.1); copied to a temp dir
global CVP_LOG_U
priv = fullfile(getenv('COVAREP_DIR'), 'vocoder', 'hmpd', 'private');
tmp = tempname; mkdir(tmp);
for f = {'fillf0', 'hlin2hlog', 'philin2philog', 'hmpd_phase_smooth', 'hmpd_phase_mean', 'hmpd_phase_deviation', 'hmpd_phase_pdd_correction'}, copyfile(fullfile(priv, [f{1} '.m']), tmp); end
addpath(tmp);
t = (0:0.01:0.59)'; f0 = 120 + 20*sin(t*20); f0(10:15) = 0; f0(30:35) = 0; f0(1:3) = 0; f0(end-1:end) = 0;
f0in = [t, f0];
fx_save('fillf0', 'std', struct('fn', 'ok', 'f0in', f0in, 'r', fillf0(f0in)));
f1 = [t, zeros(size(t))]; f1(20,2) = 150;
fx_save('fillf0', 'one', struct('fn', 'ok', 'f0in', f1, 'r', fillf0(f1)));
fx_save('fillf0', 'none', struct('fn', 'ok', 'f0in', [t, zeros(size(t))], 'r', fillf0([t, zeros(size(t))])));
for c = [10 100 40; 20 200 100; 30 200 60]'
    fx_save('hlin2hlog', sprintf('h%d_%d_%d', c), struct('fn', 'ok', 'Hb', c(1), 'Hmax', c(2), 'order', c(3), 'r', hlin2hlog(c(1), c(2), c(3))));
end
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
ph = wrap_(1.7*(1:80) + 0.02*(1:80).^2);
cvp_log_reset(); r = philin2philog(ph, 10, 80, 30);
fx_save('philin2philog', 'args', struct('fn', 'ok', 'philin', ph(:), 'Hb', 10, 'Hmax', 80, 'order', 30, 'hsl', 0, 'r', r(:), 'u', CVP_LOG_U));
hsl = hlin2hlog(8, 60, 25); cvp_log_reset(); r = philin2philog(ph(1:60), hsl);
fx_save('philin2philog', 'hsl', struct('fn', 'ok', 'philin', ph(1:60)', 'Hb', hsl(:), 'Hmax', 0, 'order', 0, 'hsl', 1, 'r', r(:), 'u', CVP_LOG_U));
cvp_log_reset(); r = philin2philog(ph(1:20), 15, 80, 30);   % short input: empty bins get random phases
fx_save('philin2philog', 'short', struct('fn', 'ok', 'philin', ph(1:20)', 'Hb', 15, 'Hmax', 80, 'order', 30, 'hsl', 0, 'r', r(:), 'u', CVP_LOG_U));
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
rng(5); n = 60; PD = wrap_(cumsum(0.4*randn(n, 8)) + repmat(1:8, n, 1));
for nb = [1 2 4 8]
    fx_save('hmpd_phase_smooth', sprintf('nbat%d', nb), struct('fn', 'ok', 'PD', PD, 'nbat', nb, 'r', hmpd_phase_smooth(PD, nb)));
    fx_save('hmpd_phase_mean', sprintf('nbat%d', nb), struct('fn', 'ok', 'PD', PD, 'nbat', nb, 'r', hmpd_phase_mean(PD, nb)));
    fx_save('hmpd_phase_deviation', sprintf('nbat%d', nb), struct('fn', 'ok', 'PD', PD, 'nbat', nb, 'r', hmpd_phase_deviation(PD, nb)));
end
X = [0.1 0.5 1.2 3 0 2.5];
fx_save('hmpd_phase_pdd_correction', 'thr1', struct('fn', 'ok', 'PDD', X, 'thr', 1, 'r', hmpd_phase_pdd_correction(X, 1)));
fx_save('hmpd_phase_pdd_correction', 'inf', struct('fn', 'ok', 'PDD', X, 'thr', Inf, 'r', hmpd_phase_pdd_correction(X, Inf)));
rmpath(tmp);
function r = rand_det(m, n), r = mod(sin((1:m)'*(1:n)*12.9898) * 43758.5453, 1); end
function p = wrap_(p), p = p - round(p/2/pi)*2*pi; end
