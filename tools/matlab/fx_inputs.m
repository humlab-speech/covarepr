function c = fx_inputs()
% Inputs of the algorithm fixtures, cut from the canonical audio. R reads the definitions saved
% in group 'inputs', so this is the only place they are listed. CVP_FULL=1: all audio, whole.
here = fileparts(mfilename('fullpath'));
audio = fullfile(here, '..', '..', 'tests', 'fixtures', 'audio');
full = strcmp(getenv('CVP_FULL'), '1');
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
    x = get(fullfile(audio, def{i,2}, 'x.bin')); fs = get(fullfile(audio, def{i,2}, 'fs.bin'));
    start = round(def{i,4}*fs); len = numel(x) - start;
    if def{i,3} >= 0, len = min(len, round(def{i,3}*fs)); end
    x = x(start + (1:len)); x = x(:);
    fx_save('inputs', def{i,1}, struct('source', def{i,2}, 'start', start, 'len', len), fx_root());
    c(end+1) = struct('id', def{i,1}, 'x', x, 'fs', fs); %#ok<AGROW>
end
end

function v = get(file)
fid = fopen(file); assert(fid > 0, 'missing %s', file); v = fread(fid, inf, 'double'); fclose(fid);
end
