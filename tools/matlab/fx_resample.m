s = fx_signals();
rates = [8000 11025 16000 22050 32000 44100 48000 96000];
for fs = rates
    Fstop = 40; Fpass = 70; N = round(300/16000*fs);   % hpfilter_fir call in iaif.m
    if mod(N,2) == 1, N = N + 1; end
    F = [0 Fstop Fpass fs/2]/(fs/2);
    fx_save('resample', sprintf('firls_iaif_%d', fs), struct('fn', 'firls', 'N', N, 'F', F, 'A', [0 0 1 1], 'W', [1 1], ...
        'h', firls(N, F, [0 0 1 1], [1 1])));
end
c = {'weighted', 40, [0 .2 .3 .6 .7 1], [1 1 0 0 .5 .5], [1 10 3]; 'odd', 31, [0 .3 .5 1], [1 1 0 0], [1 1]; ...
     'oddhigh', 31, [0 .3 .5 1], [0 0 1 1], [1 1]; 'full', 80, [0 .25 .25 1], [1 1 0 0], [1 1]; ...
     'slope', 25, [0 .4 .4 1], [0 1 .5 0], [1 1]};
for i = 1:size(c,1)
    fx_save('resample', ['firls_' c{i,1}], struct('fn', 'firls', 'N', c{i,2}, 'F', c{i,3}, 'A', c{i,4}, 'W', c{i,5}, ...
        'h', firls(c{i,2}, c{i,3}, c{i,4}, c{i,5})));
end
for n = [1 2 21 441 8821]
    fx_save('resample', sprintf('kaiser_%d', n), struct('fn', 'kaiser', 'n', n, 'beta', 5, 'w', kaiser(n, 5)));
end
pq = [rates' repmat(16000, numel(rates), 1)];     % [from to]
pq = [pq; 16000 8000];
for i = 1:size(pq,1)
    from = pq(i,1); to = pq(i,2);
    [y, h] = resample(s.speech, to, from);
    fx_save('resample', sprintf('rs_%d_%d', from, to), struct('fn', 'resample', 'x', s.speech, 'p', to, 'q', from, 'y', y, 'h', h));
end
for c = {'one', 0.5; 'two', [1;-1]; 'short', s.speech(1:7); 'empty', zeros(0,1)}'
    try
        y = resample(c{2}, 16000, 44100);
        fx_save('resample', ['rs_' c{1}], struct('fn', 'resample_small', 'x', c{2}, 'p', 16000, 'q', 44100, 'y', y));
    catch err
        fprintf('%s: %s\n', c{1}, err.message);
        fx_save('resample', ['rs_' c{1}], struct('fn', 'error', 'x', c{2}, 'p', 16000, 'q', 44100));
    end
end
d = dir(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'fixtures', 'audio'));
for id = {'a1', 'a32b', 'a64b', 'arctic_bdl1', 'cresc', 'glottalized'}
    fid = fopen(fullfile(d(1).folder, id{1}, 'x.bin')); x = fread(fid, inf, 'double'); fclose(fid);
    m = jsondecode(fileread(fullfile(d(1).folder, id{1}, 'manifest.json')));
    fid = fopen(fullfile(d(1).folder, id{1}, 'fs.bin')); fs = fread(fid, inf, 'double'); fclose(fid);
    fx_save('resample', ['audio_' id{1}], struct('fn', 'audio', 'id', id{1}, 'y', resample(x, 16000, fs)));
end
