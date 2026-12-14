% COVAREP_feature_formant_extraction_perfile (plan M6.3); rand draws recorded
global CVP_LOG_U
root = getenv('COVAREP_DIR');
[x, fs0] = audioread(fullfile(root, 'howtos', 'arctic_a0007.wav'));
seg = x(round(0.4*fs0):round(1.6*fs0));
d = tempname; mkdir(d);
wavf = fullfile(d, 'a.wav'); audiowrite(wavf, seg, fs0);
[xq, fs] = audioread(wavf);
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
cs = {'all', struct('save_csv', false); ...
      'subset', struct('save_csv', false, 'features', {{'f0', 'VUV', 'NAQ', 'peakSlope', 'F'}}); ...
      'window', struct('save_csv', false, 'start', 0.1, 'stop', 0.9, 'features', {{'f0', 'VUV', 'MDQ', 'vowelSpace', 'VAD'}}, 'gender', 1); ...
      'cep', struct('save_csv', false, 'features', {{'MCEP', 'Rd'}}, 'mcep_order', 12); ...
      'hmpd', struct('save_csv', false, 'features', {{'HMPDM', 'HMPDD'}}, 'hmpdm_order', 16, 'hmpdd_order', 8); ...
      'male', struct('save_csv', false, 'features', {{'f0', 'VUV', 'F', 'vowelSpace'}}, 'gender', 1); ...
      'child', struct('save_csv', false, 'features', {{'f0', 'VUV', 'F', 'vowelSpace'}}, 'gender', 2)};
for i = 1:size(cs, 1)
    cvp_log_reset();
    try
        r = COVAREP_feature_formant_extraction_perfile(wavf, cs{i,2});
    catch e, fprintf('%s: %s\n', cs{i,1}, e.message); continue, end
    sv = struct('fn', 'ok', 'x', xq, 'fs', fs, 'cfg', i, 'values', table2array(r), 'names', strjoin(r.Properties.VariableNames, ','), 'u', CVP_LOG_U);
    fx_save('COVAREP_feature_formant_extraction_perfile', cs{i,1}, sv);
end
try
    COVAREP_feature_formant_extraction_perfile(wavf, struct('save_csv', false, 'F0max', 400));
    fx_save('COVAREP_feature_formant_extraction_perfile', 'f0max', struct('fn', 'ok', 'cfg', 0, 'x', xq(1:10), 'fs', fs, 'values', 0, 'names', 'none', 'u', 0));
catch e
    fx_save('COVAREP_feature_formant_extraction_perfile', 'f0max', struct('fn', 'error', 'message', e.message, 'x', xq, 'fs', fs));
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
