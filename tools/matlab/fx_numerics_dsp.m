% Bit-exactness probes for filter (long FIR, 512-output chunks), firls, kaiser (besseli) and resample.
% Full sets go to tests/fixtures-local/numerics (untracked); the Kaiser windows also go to tests/fixtures/numerics.
% Group numerics_dsp. The term-by-term filter probes behind the chunk rules are described in tools/numerics/README.md.
here = fileparts(mfilename('fullpath'));
root_all = fullfile(here, '..', '..', 'tests', 'fixtures-local', 'numerics');
root_sub = fullfile(here, '..', '..', 'tests', 'fixtures', 'numerics');
rng(31);

% Kaiser windows: beta 1, 5 and 30 reach the three besseli branches (series, Miller recurrence, asymptotic)
s = struct('k41_1', kaiser(41, 1), 'k41_5', kaiser(41, 5), 'k64_5', kaiser(64, 5), 'k41_30', kaiser(41, 30));
fx_save('numerics_dsp', 'kaiser', s, root_sub);
s.k8821_5 = kaiser(8821, 5);
fx_save('numerics_dsp', 'kaiser', s, root_all);

% Long FIR filters: one chunk below n = 1024, 512-output chunks above; last-chunk lengths 6..600
for L = [17 25 41 139 209]
    for n = [600 1023 1030 1036 1040 1041 1103 1536 2600]
        b = randn(L, 1); x = randn(n, 1);
        fx_save('numerics_dsp', sprintf('filter_%d_%d', L, n), struct('b', b, 'x', x, 'y', filter(b, 1, x)), root_all);
    end
end

% Filters with a long part and a != 1 (not chunked): long a, long b with a short a, both long
iir = [1 18 600; 1 26 2600; 20 20 2600; 41 20 1103; 139 2 1103; 41 2 2600; 17 3 1030; 25 2 600];
for r = 1:size(iir, 1)
    nb = iir(r, 1); na = iir(r, 2); n = iir(r, 3);
    b = randn(nb, 1); a = [1; 0.05 * randn(na - 1, 1)]; if na == 2, a = [1; -0.9]; end
    x = randn(n, 1);
    fx_save('numerics_dsp', sprintf('iir_%d_%d_%d', nb, na, n), struct('b', b, 'a', a, 'x', x, 'y', filter(b, a, x)), root_all);
end

% Inline core-tier checks (tests/testthat/test-numerics-dsp.R): inputs from a Park-Miller LCG, x = (s - 2^30)/2^30,
% printed outputs as num2hex at chunk edges (filter, L = 41, n = 1040) and across resample(x, 160, 441).
lcg = @(seed, n) local_lcg(seed, n);
b = lcg(777, 41); x = lcg(12345, 1040); y = filter(b, 1, x);
fi = [505:516, 1020:1027, 1036:1040];
fprintf('filter idx: %s\nfilter hex: %s\n', mat2str(fi), strjoin(cellstr(num2hex(y(fi))), ' '));
x = lcg(4242, 3000); y = resample(x, 160, 441);
ri = [1 2 100 500 1000 1088 1089];
fprintf('resample idx: %s\nresample hex: %s\n', mat2str(ri), strjoin(cellstr(num2hex(y(ri))), ' '));

% iaif high-pass designs (Gram-matrix solve, exact up to 151 unknowns) and resample ratios
for fs = [8000 11025 12000 16000]
    N = round(300/16000*fs); if mod(N, 2), N = N + 1; end
    F = [0 40 70 fs/2] / (fs/2);
    fx_save('numerics_dsp', sprintf('firls_%d', fs), struct('N', N, 'F', F, 'h', firls(N, F, [0 0 1 1], [1 1])), root_all);
end
pq = [2 1; 4 3; 160 441; 1 2; 80 147];
for r = 1:size(pq, 1)
    x = randn(3000, 1);
    fx_save('numerics_dsp', sprintf('resample_%d_%d', pq(r, 1), pq(r, 2)), ...
        struct('p', pq(r, 1), 'q', pq(r, 2), 'x', x, 'y', resample(x, pq(r, 1), pq(r, 2))), root_all);
end
disp('fx_numerics_dsp done');

function x = local_lcg(s, n)
x = zeros(n, 1);
for i = 1:n
    s = mod(16807 * s, 2147483647);
    x(i) = (s - 2^30) / 2^30;
end
end
