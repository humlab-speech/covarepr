% Term-by-term probe of MATLAB filter(b, 1, x) for long FIR filters: for output i and tap k, x has two non-zero
% samples, x(t-1) = r0 and x(t) = r1 with t = i - k, r0 chosen so that b(k+1)*r0 nearly cancels b(k)*r1; then
% y(i) tells whether b(k)*r1 was added with fused multiply-add or plainly. Output: $FILTER_OUT/filter_terms.bin
% (records L, n, b, T, R0, R1, Y). Compare with filter_terms.c. About 1 min.
out = fopen(fullfile(getenv('FILTER_OUT'), 'filter_terms.bin'), 'wb'); w = @(z) fwrite(out, [numel(z); z(:)], 'double');
rng(22);
cfg = [25 1103; 41 1103; 139 1103; 41 600; 41 1023; 41 1024; 41 1500; 41 1536; 41 2000; 41 2600; ...
       139 1030; 139 1060; 139 1150; 41 1030; 41 1040; 25 1030; 139 1556];
for c = 1:size(cfg, 1)
    L = cfg(c, 1); n = cfg(c, 2); b = randn(L, 1); w(L); w(n); w(b);
    T = []; for s = 512:512:n-1, T = [T, s-L-24:min(s+L+60, n)]; end
    T = unique([T, max(2, n-L-40):n]); T = T(T >= 2); w(T);
    R0 = zeros(L-1, numel(T)); R1 = randn(L-1, numel(T)); Y = nan(L-1, numel(T)); x = zeros(n, 1);
    for ti = 1:numel(T)
        t = T(ti);
        for k = 0:min(L-2, n-t)
            r1 = R1(k+1, ti); r0 = -b(k+1)*r1/b(k+2)*(1 + 2^-20*randn); R0(k+1, ti) = r0;
            x(:) = 0; x(t-1) = r0; x(t) = r1; y = filter(b, 1, x); Y(k+1, ti) = y(t+k);
        end
    end
    w(R0); w(R1); w(Y);
end
fclose(out);
