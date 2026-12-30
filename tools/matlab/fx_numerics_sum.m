% MATLAB sum order (tools/numerics/sum_order.m has the probe): sums of prefixes x(1:n) of two exactly representable
% sequences (Park-Miller LCG integers times powers of two; tests/testthat/test-numerics-sum.R regenerates them).
% Lengths >= 89000 are summed with maxNumCompThreads(1): with more threads MATLAB's order depends on the thread count.
% Case tests/fixtures/numerics/numerics_sum (sums only, about 2 KB).
here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', 'tests', 'fixtures');
ns = [0:50, 60:70, 99 100 101 127 128 129 255 256 257 333 335 345 401 511 512 513 801 1000 1023 1024 1025 2047 ...
      2049 4095 4096 4097 4410 8191 8193 16385 32769 44100 65537 88999 89000 89001 90000 94208 100000 122901 131073].';
N = max(ns); x = zeros(N, 2);
for k = 1:2
  s = 12345 + 54321 * (k - 1);
  for i = 1:N
    s = mod(16807 * s, 2147483647);
    x(i, k) = (s - 2^30) * 2^(mod(s, 25) - 42);
  end
end
nt = maxNumCompThreads; maxNumCompThreads(1);
y = zeros(numel(ns), 2);
for k = 1:2, for i = 1:numel(ns), y(i, k) = sum(x(1:ns(i), k)); end, end
maxNumCompThreads(nt);
d = y;
for k = 1:2, for i = 1:numel(ns), if ns(i) < 89000, d(i, k) = sum(x(1:ns(i), k)); end, end, end
assert(isequal(d, y), 'default-thread sums differ below 89000');
om = d; mn = d;
for k = 1:2, for i = 1:numel(ns), v = x(1:ns(i), k); om(i, k) = sum(v, 'omitnan'); mn(i, k) = mean(v); end, end
fprintf('omitnan == sum: %d of %d (n < 89000); mean == sum/n: %d\n', nnz(om(ns < 89000, :) == y(ns < 89000, :)), ...
        2 * nnz(ns < 89000), nnz(mn(ns > 0 & ns < 89000, :) == y(ns > 0 & ns < 89000, :) ./ ns(ns > 0 & ns < 89000)));
s = struct('n', ns, 'sum1', y(:, 1), 'sum2', y(:, 2), 'x_head', x(1:8, :));
fx_save('numerics', 'numerics_sum', s, root);
disp('fx_numerics_sum done');
