% Private HMPD feature functions (plan M5.2); copied to a temp dir. Frames come from sin_analysis (least squares).
global CVP_LOG_U
s = fx_signals(); fs = 16000; wav = s.speech(:);
priv = fullfile(getenv('COVAREP_DIR'), 'vocoder', 'hmpd', 'private');
tmp = tempname; mkdir(tmp);
for f = {'fillf0', 'hlin2hlog', 'philin2philog', 'hmpd_phase_pdd_correction', 'hmpd_amplitude_decompress', 'hmpd_amplitude_envelope_estimate', 'hmpd_features_compress', 'hmpd_phase_decompress'}
    copyfile(fullfile(priv, [f{1} '.m']), tmp);
end
addpath(tmp);
tt = (0.03:0.01:0.2)'; f0s = [tt, 120 + 25*sin(tt*30)];
sopt = sin_analysis(); sopt.debug = 0;
frames = sin_analysis(wav, fs, f0s, sopt);
nf = numel(frames);
pack = @(fr) struct('nf', numel(fr), 't', [fr.t]', 'f0', [fr.f0]', 'ncols', arrayfun(@(f) size(f.sins, 2), fr)', 'sins', [fr.sins]);
% amplitude envelope estimate
for c = [1 1; 1 0; 0 1; 0 0]'
    opt = struct('dftlen', 1024, 'amp_def', -300, 'amp_f0norm', logical(c(1)), 'pd_vtf_rm', logical(c(2)), 'usemex', false, 'debug', 0);
    [AE, fr2] = hmpd_amplitude_envelope_estimate(frames, fs, opt);
    sv = pack(frames); sv.fn = 'ok'; sv.fs = fs; sv.amp_f0norm = c(1); sv.pd_vtf_rm = c(2); sv.AE = AE;
    sv.ncols2 = arrayfun(@(f) size(f.sins, 1), fr2)'; sv.sins2 = [fr2.sins];
    fx_save('hmpd_amplitude_envelope_estimate', sprintf('f0n%d_vtf%d', c), sv);
end
opt = struct('dftlen', 1024, 'amp_def', -300, 'amp_f0norm', true, 'pd_vtf_rm', true, 'usemex', false, 'debug', 0);
[AE, ~] = hmpd_amplitude_envelope_estimate(frames, fs, opt);
% features compress and decompress
rng(3); PDM = wrap_(cumsum(0.2*randn(nf, 513), 2)); PDD = 0.3 + abs(0.5*randn(nf, 513)); PDD(2, 5) = 0;
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
cc = {'plain', struct('amp_enc_method', 1, 'amp_log', false, 'pdm_log', false, 'pdd_log', false); ...
      'mel', struct('amp_enc_method', 2, 'amp_log', true, 'pdm_log', false, 'pdd_log', false); ...
      'pdm', struct('amp_enc_method', 1, 'amp_log', false, 'pdm_log', true, 'pdd_log', false); ...
      'pdd', struct('amp_enc_method', 1, 'amp_log', false, 'pdm_log', false, 'pdd_log', true); ...
      'all', struct('amp_enc_method', 2, 'amp_log', true, 'pdm_log', true, 'pdd_log', true)};
comp = struct();
for i = 1:size(cc, 1)
    o = cc{i,2}; o.amp_order = 24; o.amp_logfn = @frq2mel; o.pdm_log_hb = 8; o.pdm_order = 40; o.pdd_order = 20; o.dftlen = 1024;
    cvp_log_reset();
    [AEC, PDMC, PDDC] = hmpd_features_compress(f0s, AE, PDM, PDD, fs, o);
    fx_save('hmpd_features_compress', cc{i,1}, struct('fn', 'ok', 'fs', fs, 'AE', AE, 'PDM', PDM, 'PDD', PDD, 'amp_enc_method', o.amp_enc_method, 'amp_log', o.amp_log, 'pdm_log', o.pdm_log, ...
        'pdd_log', o.pdd_log, 'amp_order', 24, 'pdm_log_hb', 8, 'pdm_order', 40, 'pdd_order', 20, 'dftlen', 1024, 'AEC', AEC, 'PDMC', PDMC, 'PDDC', PDDC, 'u', CVP_LOG_U));
    comp.(cc{i,1}) = struct('AEC', AEC, 'PDDC', PDDC);
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
f0u = [(0:0.005:0.1)', 110 + 30*(0:20)'/20];
nu = size(f0u, 1);
AEu = exp(-(0:512)/150) .* ones(nu, 1); AEu = AEu + 0.01*rand_det(nu, 513);
mk = @(m, lg, f0n) struct('defdbamp', -300, 'usemex', false, 'enc', struct('dftlen', 1024, 'amp_enc_method', m, 'amp_log', lg, 'amp_logfn', @frq2mel, 'amp_f0norm', f0n));
for c = {'m1', 1, false, true, AEu; 'm1_nonorm', 1, false, false, AEu}'
    o = mk(c{2}, c{3}, c{4});
    [AH, APH] = hmpd_amplitude_decompress(c{5}, f0u, fs, o);
    fx_save('hmpd_amplitude_decompress', c{1}, struct('fn', 'ok', 'fs', fs, 'f0s', f0u, 'AE', c{5}, 'amp_enc_method', c{2}, 'amp_log', c{3}, 'amp_f0norm', c{4}, 'dftlen', 1024, 'AH', AH, 'APH', APH));
end
AH0 = rand_det(nu, 74); o = mk(0, false, false); [AH, APH] = hmpd_amplitude_decompress(AH0, f0u, fs, o);
fx_save('hmpd_amplitude_decompress', 'm0', struct('fn', 'ok', 'fs', fs, 'f0s', f0u, 'AE', AH0, 'amp_enc_method', 0, 'amp_log', false, 'amp_f0norm', false, 'dftlen', 1024, 'AH', AH, 'APH', APH));
% phase decompress
PDMu = wrap_(cumsum(0.1*rand_det(nu, 513) - 0.05, 2)); PDDu = 0.2 + 0.6*rand_det(nu, 513);
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
pc = {'std', PDMu, PDDu, false; 'nopdm', [], PDDu, false};
for i = 1:size(pc, 1)
    o = struct('pdv_corrthresh', 0.75, 'usemex', false, 'enc', struct('dftlen', 1024, 'pdm_log', false, 'pdd_log', pc{i,4}));
    cvp_log_reset();
    RPS = hmpd_phase_decompress(pc{i,2}, pc{i,3}, f0u, fs, o);
    fx_save('hmpd_phase_decompress', pc{i,1}, struct('fn', 'ok', 'fs', fs, 'f0s', f0u, 'PDM', ifempty(pc{i,2}), 'hasPDM', ~isempty(pc{i,2}), 'PDD', pc{i,3}, 'pdd_log', pc{i,4}, 'dftlen', 1024, 'RPS', RPS, 'u', CVP_LOG_U));
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
rmpath(tmp);
function p = wrap_(p), p = p - round(p/2/pi)*2*pi; end
function r = rand_det(m, n), r = mod(sin((1:m)'*(1:n)*12.9898) * 43758.5453, 1); end
function v = ifempty(x), if isempty(x), v = zeros(0, 1); else, v = x; end, end
