% EGG peakdet (plan M7.2); private files copied to a temp dir
egg = fullfile(getenv('COVAREP_DIR'), 'glottalsource', 'egg', 'peakdet');
tmp = tempname; mkdir(tmp);
for f = {'smoo', 'rim', 'CRO', 'AMPOS', 'peakshape', 'detectmult', 'simp', 'OP', 'FO'}, copyfile(fullfile(egg, 'private', [f{1} '.m']), tmp); end
addpath(tmp); addpath(egg);
fs = 16000; rng(4);
w1 = egg_wave(125, 0.6, 0.12, fs, 0.01);
w2 = egg_wave(210, 0.5, 0.12, fs, 0.005);
db = [zeros(60,1); egg_wave(120, 0.45, 0.12, fs, 0.01)];
w3 = 0.6*egg_wave(120, 0.6, 0.12, fs, 0.01) + 0.4*db(1:end-60);
W = {'a125', w1; 'b210', w2; 'dbl', w3};
for i = 1:size(W, 1)
    for m = 0:3
        for sm = [0 1 3]
            try
                [r, SdS, SIG, dS] = peakdet(W{i,2}, fs, 500, sm, m);
            catch err
                fx_save('peakdet', sprintf('%s_m%d_s%d', W{i,1}, m, sm), struct('fn', 'error', 'message', err.message, 'SIG', W{i,2}, 'fs', fs, 'F0', 500, 'smoothingstep', sm, 'Method', m));
                continue
            end
            sv = struct('fn', 'ok', 'SIG', W{i,2}, 'fs', fs, 'F0', 500, 'smoothingstep', sm, 'Method', m, 'results', r);
            if m == 0, sv.SdSIG = SdS(:); sv.dSIG = dS(:); end   % the derivatives only once per signal and smoothing
            fx_save('peakdet', sprintf('%s_m%d_s%d', W{i,1}, m, sm), sv);
        end
    end
end
try, peakdet(W{1,2}, fs, 500, 1, 4); catch err, fx_save('peakdet', 'method4', struct('fn', 'error', 'message', err.message, 'SIG', W{1,2}, 'fs', fs, 'F0', 500, 'smoothingstep', 1, 'Method', 4)); end
x = (1:20)'.^2 .* sin((1:20)'); fx_save('smoo', 'c2', struct('fn', 'ok', 'x', x, 'C', 2, 'r', smoo(x', 2)')); fx_save('smoo', 'c3', struct('fn', 'ok', 'x', x, 'C', 3, 'r', smoo(x', 3)'));
d = [0 0 1 3 1 0 0 -1 -3 -1 0 0 2 5 2 0 0]; fx_save('rim', 'std', struct('fn', 'ok', 'd', d(:), 'thresh', 0.5, 'r', rim(d, 0.5)));
 d2 = [3 1 0 0 2 4 1 0 0]; fx_save('rim', 'startsabove', struct('fn', 'ok', 'd', d2(:), 'thresh', 0.5, 'r', rim(d2, 0.5)));

% ---- direct fixtures for the helpers behind peakdet (group egg_helpers) ----
% CRO: manual threshold (toggle 0) and automatic threshold (toggle 1)
coef1 = [fs; 1; 0; 0.5];
r1 = CRO(d(:), coef1);
fx_save('egg_helpers', 'cro_manual', struct('fn', 'ok', 'dSIG', d(:), 'COEF', coef1, 'rims', r1));
coef2 = [fs; 1; 1; 0];
r2 = CRO(d(:), coef2);
fx_save('egg_helpers', 'cro_auto', struct('fn', 'ok', 'dSIG', d(:), 'COEF', coef2, 'rims', r2));

 % AMPOS: single reinterpolation (methods 0..4), resampC > 1, and empty rims. A short
 % wave keeps the committed fixture group small; it still has several complete peaks.
 wshort = egg_wave(125, 0.6, 0.05, fs, 0.005);
 rims_w = rim(wshort, 0.5);
 for m = 0:4
     [TGEI, valid, validtime, numberofpeaks] = AMPOS(wshort, rims_w, 1, 1 / fs, m, 0.5);
     fx_save('egg_helpers', sprintf('ampos_r1_m%d', m), struct('fn', 'ok', 'SIG', wshort, ...
         'rims', rims_w, 'resampC', 1, 'Ts', 1 / fs, 'method', m, 'propthresh', 0.5, ...
         'TGEI', TGEI, 'valid', valid));
 end
 [TGEI, valid, validtime, numberofpeaks] = AMPOS(wshort, rims_w, 4, 1 / fs, 0, 0.5);
 fx_save('egg_helpers', 'ampos_r4_m0', struct('fn', 'ok', 'SIG', wshort, ...
     'rims', rims_w, 'resampC', 4, 'Ts', 1 / fs, 'method', 0, 'propthresh', 0.5, ...
     'TGEI', TGEI, 'valid', valid));
 [TGEI, valid, validtime, numberofpeaks] = AMPOS(wshort, [], 1, 1 / fs, 0, 0.5);
 fx_save('egg_helpers', 'ampos_empty', struct('fn', 'ok', 'SIG', wshort, 'rims', zeros(0, 2), 'resampC', 1, ...
     'Ts', 1 / fs, 'method', 0, 'propthresh', 0.5, 'TGEI', TGEI, 'valid', valid));

% detectmult: a two-peak close pair, a middle member and well-separated peaks
T1 = [1 0.5 0.01; 2 0.9 0.0105; 3 0.3 0.011; 4 0.7 0.03];
 T2 = [1 0.5 0.01; 2 0.9 0.03; 3 0.3 0.05];
 tc = {'T1', 500, T1; 'T2', 500, T2};
 for ti = 1:size(tc, 1)
     dp = detectmult(tc{ti, 3}, tc{ti, 2});
     fx_save('egg_helpers', ['detectmult_' tc{ti, 1}], struct('fn', 'ok', 'TGEI', tc{ti, 3}, 'maxF', tc{ti, 2}, 'doublepeaks', dp));
 end
dp1 = detectmult(T1, 500);
for m = 0:3
    [sp, bund] = simp(T1, dp1, m);
    fx_save('egg_helpers', sprintf('simp_m%d', m), struct('fn', 'ok', 'TGEI', T1, 'doublepeaks', dp1, ...
        'method', m, 'simppeak', sp, 'BUND', bund));
end
try
    [sp, bund] = simp(T1, dp1, 4);
    fx_save('egg_helpers', 'simp_m4', struct('fn', 'ok', 'TGEI', T1, 'doublepeaks', dp1, 'method', 4, 'simppeak', sp, 'BUND', bund));
catch err
    fx_save('egg_helpers', 'simp_m4', struct('fn', 'error', 'message', err.message, 'TGEI', T1, 'doublepeaks', dp1, 'method', 4));
end

rmpath(tmp); rmpath(egg);
function e = egg_wave(f0, oq, dur, fs, nz)
    t = (0:round(dur*fs)-1)'/fs; ph = mod(t*f0, 1);
    e = zeros(size(t)); o = ph < oq;
    e(o) = (1 - cos(2*pi*ph(o)/oq))/2; e = 1 - e;
    e = filter(ones(5,1)/5, 1, e) + nz*randn(size(e));
end
