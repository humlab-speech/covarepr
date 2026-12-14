% spec_fit_freq_amp, spec_getsins, spec_getsins_f0 (plan M4.4); private files copied to a temp dir
priv = fullfile(getenv('COVAREP_DIR'), 'sinusoidal', 'private');
tmp = tempname; mkdir(tmp);
for f = {'spec_fit_freq_amp.m', 'spec_getsins.m', 'spec_getsins_f0.m'}, copyfile(fullfile(priv, f{1}), tmp); end
addpath(tmp);
s = fx_signals(); fs = 16000;
Ss = {};
Ss{end+1} = {'sp1', fft(s.speech(1001:1400) .* hann(400), 2048)};
Ss{end+1} = {'sp2', fft(s.speech(2001:2512) .* hann(512), 1024)};
n = (0:511)'; Ss{end+1} = {'harm', fft((sin(2*pi*150*n/fs) + 0.5*sin(2*pi*300.7*n/fs + 0.4) + 0.2*sin(2*pi*451*n/fs + 1) + 1e-3*s.noise(1:512)) .* hann(512), 2048)};
for i = 1:numel(Ss)
    nm = Ss{i}{1}; S = Ss{i}{2};
    fx_save('spec_getsins', [nm '_plain'], struct('fn', 'ok', 'S', S, 'fs', fs, 'zp', -1, 'sins', spec_getsins(S, fs)));
    zp = length(S)/512;
    fx_save('spec_getsins', [nm '_zp'], struct('fn', 'ok', 'S', S, 'fs', fs, 'zp', zp, 'sins', spec_getsins(S, fs, zp, 2)));
    for f0 = [110 150 210]
        fx_save('spec_getsins_f0', sprintf('%s_f%d', nm, f0), struct('fn', 'ok', 'S', S, 'fs', fs, 'f0', f0, 'max_h', -1, 'sins', spec_getsins_f0(S, fs, f0)));
    end
    fx_save('spec_getsins_f0', [nm '_h12'], struct('fn', 'ok', 'S', S, 'fs', fs, 'f0', 130, 'max_h', 12, 'sins', spec_getsins_f0(S, fs, 130, 12)));
    fx_save('spec_getsins_f0', [nm '_hbig'], struct('fn', 'ok', 'S', S, 'fs', fs, 'f0', 130, 'max_h', 1000, 'sins', spec_getsins_f0(S, fs, 130, 1000)));
end
S = Ss{1}{2};
for idx = [1 2 17 60 1023 1024 2048]
    if idx <= 1 || idx >= length(S), [fq, am] = spec_fit_freq_amp(S, fs, idx); p = []; else, [fq, am, p] = spec_fit_freq_amp(S, fs, idx); end
    fx_save('spec_fit_freq_amp', sprintf('i%d', idx), struct('fn', 'ok', 'S', S, 'fs', fs, 'index', idx, 'zp', -1, 'freq', fq, 'amp', am, 'p', ifelse(isempty(p), zeros(0,1), p(:))));
end
[fq, am, p] = spec_fit_freq_amp(S, fs, 17, 4, 2);
fx_save('spec_fit_freq_amp', 'zp', struct('fn', 'ok', 'S', S, 'fs', fs, 'index', 17, 'zp', 4, 'freq', fq, 'amp', am, 'p', p(:)));
rmpath(tmp);
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
