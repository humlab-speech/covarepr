function c = fx_inputs()
% Inputs of the algorithm fixtures, cut from the canonical audio. R reads the definitions saved
% in group 'inputs', so this is the only place they are listed. CVP_FULL=1: all audio, whole.
here = fileparts(mfilename('fullpath'));
audio = fullfile(here, '..', '..', 'tests', 'fixtures', 'audio');
full = strcmp(getenv('CVP_FULL'), '1');
if strcmp(getenv('CVP_SVD'), '1'), c = svd_inputs(here); return; end
if full
    l = dir(audio); names = setdiff({l([l.isdir]).name}, {'.', '..'});
    def = [names(:), names(:), num2cell(-ones(numel(names), 1)), num2cell(zeros(numel(names), 1))];
else
    % id, source, seconds (-1: all), start in seconds
    def = {'arctic_a0007', 'arctic_a0007', -1, 0; 'addf8', 'addf8', -1, 0; 'glottalized', 'glottalized', -1, 0
           'a1', 'a1', 0.5, 1; 'cresc', 'cresc', 0.5, 1; 'arctic_bdl1', 'arctic_bdl1', 0.5, 0
           'syn_pulse', 'syn_pulse', 0.5, 0; 'syn_vowel', 'syn_vowel', 0.5, 0; 'syn_noise', 'syn_noise', 0.5, 0
           'syn_silence', 'syn_silence', 0.5, 0; 'syn_dc', 'syn_dc', 0.5, 0; 'syn_clipped', 'syn_clipped', 0.5, 0
           'syn_short', 'syn_short', -1, 0; 'tiny', 'syn_vowel', 160/16000, 0; 'empty', 'syn_vowel', 0, 0};
end
c = struct('id', {}, 'x', {}, 'fs', {});
for i = 1:size(def, 1)
    x = fx_read(fullfile(audio, def{i,2}, 'x.bin')); fs = fx_read(fullfile(audio, def{i,2}, 'fs.bin'));
    start = round(def{i,4}*fs); len = numel(x) - start;
    if def{i,3} >= 0, len = min(len, round(def{i,3}*fs)); end
    x = x(start + (1:len)); x = x(:);
    fx_save('inputs', def{i,1}, struct('source', def{i,2}, 'start', start, 'len', len), fx_root());
    c(end+1) = struct('id', def{i,1}, 'x', x, 'fs', fs); %#ok<AGROW>
end
end

function c = svd_inputs(here)
% CVP_SVD=1: the excerpts of tools/eval/svd_excerpts.csv (made by tools/eval/prep_svd.R), speech channel
% at 50 kHz and resampled to 16 kHz. The signal itself is saved in group 'inputs' (field x, source empty).
base = fullfile(here, '..', '..', 'tests', 'fixtures-local', 'svd');
l = dir(base); names = setdiff({l([l.isdir]).name}, {'.', '..'});
c = struct('id', {}, 'x', {}, 'fs', {});
for i = 1:numel(names)
    x = fx_read(fullfile(base, names{i}, 'x.bin')); x = x(:); fs = fx_read(fullfile(base, names{i}, 'fs.bin'));
    for r = [fs 16000]
        y = x; if r ~= fs, y = resample(x, r, fs); end
        id = sprintf('%s_%dk', names{i}, round(r/1000));
        fx_save('inputs', id, struct('source', '', 'start', 0, 'len', numel(y), 'x', y, 'fs', r), fx_root());
        c(end+1) = struct('id', id, 'x', y, 'fs', r); %#ok<AGROW>
    end
end
end
