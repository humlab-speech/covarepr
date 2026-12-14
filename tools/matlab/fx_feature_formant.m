% COVAREP_formant_extraction on a directory with one wav file (plan M6.1)
root = getenv('COVAREP_DIR');
[x, fs0] = audioread(fullfile(root, 'howtos', 'arctic_a0007.wav'));
seg = x(round(0.4*fs0):round(1.6*fs0));        % 1.2 s of speech
d = tempname; mkdir(d);
audiowrite(fullfile(d, 'a.wav'), seg, fs0);
[xq, fs] = audioread(fullfile(d, 'a.wav'));
for sr = [0.01 0.02]
    delete(fullfile(d, '*.mat'));
    COVAREP_formant_extraction(d, sr);
    r = load(fullfile(d, 'a.mat'));
    fx_save('COVAREP_formant_extraction', sprintf('sr%d', round(sr*1000)), struct('fn', 'ok', 'x', xq, 'fs', fs, 'sample_rate', sr, 'formants', r.formants, 'vowelSpace', r.vowelSpace));
end
