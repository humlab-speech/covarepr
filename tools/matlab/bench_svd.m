% Median of 5 tic/toc (after one warm-up) per stage on the SVD excerpts (tools/eval/prep_svd.R).
% Grid: h1029_phrase tiled/cut to 1, 2 and 5 s at 8, 16, 44.1 and 50 kHz; every excerpt at its own length at
% 16 and 50 kHz. Writes tools/matlab/reports/baseline_svd.csv. Run: tools/matlab/run.sh bench_svd 3000
here = fileparts(mfilename('fullpath')); warning('off', 'all');
base = fullfile(here, '..', '..', 'tests', 'fixtures-local', 'svd');
[~, cpu] = system('sysctl -n machdep.cpu.brand_string'); cpu = strtrim(cpu);
hdr = sprintf('%s,%s,%d', version, cpu, maxNumCompThreads);
fid = fopen(fullfile(here, 'reports', 'baseline_svd.csv'), 'w');
fprintf(fid, 'function,id,rate,length_s,seconds,error,matlab,cpu,threads\n');
ids = setdiff({dir(base).name}, {'.', '..'}); ids = ids(isfolder(fullfile(base, ids)));
jobs = {};   % id, rate, seconds (-1: whole excerpt)
for r = [8000 16000 44100 50000], for len = [1 2 5], jobs(end+1,:) = {'h1029_phrase', r, len}; end, end %#ok<SAGROW>
for i = 1:numel(ids), for r = [16000 50000], jobs(end+1,:) = {ids{i}, r, -1}; end, end %#ok<SAGROW>
cache = struct();
for j = 1:size(jobs, 1)
    id = jobs{j,1}; fs = jobs{j,2}; len = jobs{j,3};
    x = fx_read(fullfile(base, id, 'x.bin')); fs0 = fx_read(fullfile(base, id, 'fs.bin')); x = x(:);
    if fs ~= fs0, [p, q] = rat(fs/fs0); x = resample(x, p, q); end
    if len > 0, n = round(len*fs); x = repmat(x, ceil(n/numel(x)), 1); x = x(1:n); end
    msg = '';
    try
        x = polarity_reskew(x, fs) * x;
        [f0, vuv, ~, t] = pitch_srh(x, fs, 50, 500, 10); f0(f0 <= 50) = 50;
        F0med = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
        GCI = round(gci_sedreams(x, fs, F0med, 1) * fs); GCI(GCI < 1 | ~isfinite(GCI)) = [];
        V = interp1(round(t*fs), vuv, 1:length(x)); V(isnan(V)) = 0; GCI(V(GCI) < .5) = []; GCI = unique(GCI);
        pvt = 2*round(fs/2000)+4; pgl = 2*round(fs/4000);
    catch err
        msg = regexprep(err.message, '[,\r\n]+', ' ');
    end
    stages = {'polarity_reskew', @() polarity_reskew(x, fs), 1
        'pitch_srh', @() pitch_srh(x, fs, 50, 500, 10), 3
        'gci_sedreams', @() gci_sedreams(x, fs, F0med, 1), 1
        'iaif_gci', @() iaif_gci(x, fs, GCI/fs, pvt, pgl, 0.99, 1), 2
        'lpcresidual', @() lpcresidual(x, 0.025*fs, 0.005*fs, fs/1000+2), 2
        'maxlpresidual', @() maxlpresidual(x, fs, round(fs/1000)+2), 1
        'iaif_ola', @() iaif_ola(x, fs), 1};
    for s = 1:size(stages, 1)
        e = msg; sec = NaN;
        if isempty(e)
            try
                out = cell(1, stages{s,3}); [out{:}] = stages{s,2}();
                el = zeros(1, 5);
                for r = 1:5, t0 = tic; [out{:}] = stages{s,2}(); el(r) = toc(t0); end
                sec = median(el);
            catch err
                e = regexprep(err.message, '[,\r\n]+', ' ');
            end
        end
        fprintf(fid, '%s,%s,%d,%.3f,%.6f,%s,%s\n', stages{s,1}, id, fs, numel(x)/fs, sec, e, hdr);
        fprintf('%s %s %d %.1fs %.4f %s\n', stages{s,1}, id, fs, numel(x)/fs, sec, e);
    end
end
fclose(fid);
