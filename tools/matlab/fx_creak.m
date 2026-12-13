% Creaky voice detection (plan M1). The private functions are called through a temporary copy of private/.
cdir = fullfile(getenv('COVAREP_DIR'), 'glottalsource', 'creaky_voice_detection', 'private');
tmp = tempname; mkdir(tmp); copyfile(fullfile(cdir, '*.*'), tmp); copyfile(fullfile(cdir, '..', 'detect_creaky_voice.m'), tmp); addpath(tmp);
cleanup = onCleanup(@() rmpath(tmp)); %#ok<NASGU>
fx_each('ishi', {'std', struct()}, @run_ishi);
fx_each('creak', {'std', struct()}, @run_detect);
fx_each('creak_kd', {'std', struct()}, @run_kd);
fx_each('ishi_inter', {'std', struct()}, @run_inter);

function s = run_ishi(c, ~)
c.x = c.x(1:min(end, 9999));   % filtfilt switches algorithm at 10000 samples (QUIRKS.md)
[~, t_IFP, IFP, PwP, IPS, t_pow] = ishi_creak_detection(c.x, c.fs, 0);
s = struct('t_IFP', t_IFP(:), 'IFP', IFP(:), 'rise', PwP.rise(:), 'fall', PwP.fall(:), 'idx', PwP.idx(:), ...
    'IPS', IPS(:), 't_pow', t_pow(:));
end

function s = run_inter(c, ~)
c.x = c.x(1:min(end, 9999));   % see run_ishi
[PwP, IFP, IPS] = get_ishi_params_inter(c.x, c.fs);
s = struct('rise', PwP.rise(:), 'fall', PwP.fall(:), 'IFP', IFP(:), 'IPS', IPS(:));
end

function s = run_kd(c, ~)
[H2H1, res_p, ZCR, F0, F0mean, enerN, pow_std, creakF0] = get_kd_creak_features(c.x, c.fs);
s = struct('H2H1', H2H1, 'res_p', res_p, 'ZCR', ZCR, 'F0', F0, 'F0mean', F0mean, 'enerN', enerN, 'pow_std', pow_std, 'creakF0', creakF0);
end

function s = run_detect(c, ~)
x = c.x(1:min(end, 9999));   % filtfilt switches algorithm at 10000 samples (QUIRKS.md)
[pp, bin] = detect_creaky_voice(x, c.fs);
s = struct('pp', pp, 'bin', bin);
end
