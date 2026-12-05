% Canonical samples. All later phases read these arrays and never decode audio themselves.
% Run: CVP_NSP_WAV=$(Rscript rpkg/tools/convert_nsp.R) rpkg/tools/matlab/run.sh fx_audio
sdir = getenv('CVP_SAMPLES');
if isempty(sdir), sdir = '/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/superassp/samples'; end
nsp = getenv('CVP_NSP_WAV'); assert(~isempty(nsp), 'set CVP_NSP_WAV');
files = {'a1', fullfile(sdir,'sustained','a1.wav'); 'a32b', fullfile(sdir,'sustained','a32b.wav'); ...
         'a64b', fullfile(sdir,'sustained','a64b.wav'); 'addf8', nsp; ...
         'arctic_a0007', 'howtos/arctic_a0007.wav'; 'arctic_bdl1', 'howtos/0011.arctic_bdl1.wav'; ...
         'cresc', 'howtos/DB-cresc-a-D4-m1.wav'; 'glottalized', 'howtos/glottalized-m1.wav'};
for i = 1:size(files,1)
    [x, fs] = audioread(files{i,2});
    fx_save('audio', files{i,1}, struct('x', x(:,1), 'fs', fs));
end
a1 = audioread(files{1,2});
% R2025b run: a1.wav is sample-identical to a2.flac, a3.au and a4.aiff, so only a1 is kept.
for other = {'a2.flac', 'a3.au', 'a4.aiff'}
    y = audioread(fullfile(sdir, 'sustained', other{1}));
    fprintf('isequal(a1.wav, %s) = %d\n', other{1}, isequal(a1, y));
end

fs = 16000;
pulse = zeros(fs,1); pulse(round(1:fs/120:fs)) = 1;
a = 1;
for f = [700 1200 2600]
    r = 0.97*exp(1i*2*pi*f/fs); a = conv(a, real(poly([r conj(r)])));
end
vowel = filter(1, a, pulse); vowel = 0.9*vowel/max(abs(vowel));
rng(2); noise = 0.1*randn(fs,1);
syn = {'syn_pulse', pulse; 'syn_vowel', vowel; 'syn_noise', noise; 'syn_silence', zeros(fs,1); ...
       'syn_short', vowel(1:round(0.05*fs)); 'syn_dc', vowel+0.3; 'syn_clipped', max(min(3*vowel,1),-1)};
for i = 1:size(syn,1)
    fx_save('audio', syn{i,1}, struct('x', syn{i,2}, 'fs', fs));
end
