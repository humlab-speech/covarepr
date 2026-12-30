% Probe MATLAB's sum/dot accumulation order: random vectors with mixed exponents, sums of prefixes x(1:n).
% Writes raw little-endian float64 to SUM_OUT (env, default /tmp/sum_order): x.bin, y.bin (K columns of length Nmax),
% ns.bin, and per-function results <f>.bin (numel(ns) x K). Compare with sum_order.c.
out = getenv('SUM_OUT'); if isempty(out), out = '/tmp/sum_order'; end
if ~exist(out, 'dir'), mkdir(out); end
rng(7);
ns = [1:600, 601:7:2000, 90112 + (1:60), 1023 1024 1025 2047 2048 2049 4095 4096 4097 4410 8191 8192 8193 10000 16383 16384 16385 ...
      20000 32767 32768 32769 44100 65535 65536 65537 100000 131071 131072 131073 262144 500000 1000000 2000000 4000000];
ns = unique(ns); Nmax = max(ns); K = 4;
x = randn(Nmax, K) .* 2.^randi([-12 12], Nmax, K);
y = randn(Nmax, K) .* 2.^randi([-12 12], Nmax, K);
put(fullfile(out, 'x.bin'), x); put(fullfile(out, 'y.bin'), y); put(fullfile(out, 'ns.bin'), ns(:));
nt = maxNumCompThreads;
for mode = {'sum', 'sum1t', 'dot', 'sumrow', 'mean', 'normsq', 'sumsq'}
  r = zeros(numel(ns), K);
  if strcmp(mode{1}, 'sum1t'), maxNumCompThreads(1); end
  for k = 1:K
    for i = 1:numel(ns)
      v = x(1:ns(i), k);
      switch mode{1}
        case {'sum', 'sum1t'}, r(i, k) = sum(v);
        case 'dot', r(i, k) = dot(v, y(1:ns(i), k));
        case 'sumrow', r(i, k) = sum(v.');
        case 'mean', r(i, k) = mean(v);
        case 'normsq', r(i, k) = norm(v);
        case 'sumsq', r(i, k) = sum(v.^2);
      end
    end
  end
  maxNumCompThreads(nt);
  put(fullfile(out, [mode{1} '.bin']), r);
end
% column sums of a matrix (each column of length m)
ms = [7 63 64 65 100 333 345 1000 4410];
r = [];
for m = ms
  A = reshape(x(1:m*K, 1), m, K); r = [r; sum(A, 1).']; %#ok<AGROW>
end
put(fullfile(out, 'colsum.bin'), r); put(fullfile(out, 'colsum_ms.bin'), ms(:));
fprintf('sum_order done: %d lengths, threads %d\n', numel(ns), nt);

function put(file, v)
fid = fopen(file, 'w', 'ieee-le'); assert(fid > 0, 'cannot open %s', file);
fwrite(fid, v, 'double'); fclose(fid);
end
