% COVAREP_feature_extraction on a directory with one wav file (plan M6.2); rand draws recorded
global CVP_LOG_U
root = getenv('COVAREP_DIR');
[x, fs0] = audioread(fullfile(root, 'howtos', 'arctic_a0007.wav'));
seg = x(round(0.4*fs0):round(1.6*fs0));
d = tempname; mkdir(d);
audiowrite(fullfile(d, 'a.wav'), seg, fs0);
[xq, fs] = audioread(fullfile(d, 'a.wav'));
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
cvp_log_reset();
COVAREP_feature_extraction(d, 0.01);
r = load(fullfile(d, 'a.mat'));
u = CVP_LOG_U;
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
fx_save('COVAREP_feature_extraction', 'std', struct('fn', 'ok', 'x', xq, 'fs', fs, 'sample_rate', 0.01, 'features', r.features, 'u', u));
