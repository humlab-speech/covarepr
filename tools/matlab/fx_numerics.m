% Bit-exactness probes for the numerics layer: fft/ifft, elementary functions, windows.
% Full sets go to tests/fixtures-local/numerics (untracked); a small subset goes to tests/fixtures/numerics.
% Groups: numerics_fft, numerics_elem, numerics_window. The numerics_elem cases asin acos atan2 sinh cosh expm1
% log1p cbrt were probed against fdlibm with tools/numerics/fdprobe.c (results in tools/numerics/README.md).
here = fileparts(mfilename('fullpath'));
root_all = fullfile(here, '..', '..', 'tests', 'fixtures-local', 'numerics');
root_sub = fullfile(here, '..', '..', 'tests', 'fixtures', 'numerics');
keep_sizes = [1 2 3 5 7 17 127 400 441];   % committed FFT sizes (small)
nsub = 500;                                % committed elementary-function inputs
rng(7);

% ---- fft / ifft ----
sizes = [1 2 3 5 7 17 127 400 441 1000 1021 1024 1500 4410 20000];
for n = sizes
    x = randn(n, 1); z = complex(randn(n, 1), randn(n, 1));
    sp = fft(randn(n, 1));                       % exactly conjugate-symmetric spectrum
    c = {sprintf('rfft_%d', n), x, fft(x); ...
         sprintf('cfft_%d', n), z, fft(z); ...
         sprintf('cifft_%d', n), z, ifft(z); ...
         sprintf('ifftsym_%d', n), sp, ifft(sp, 'symmetric')};
    for i = 1:size(c, 1)
        s = struct('n', n, 'x_re', real(c{i,2}), 'x_im', imag(c{i,2}), 'y_re', real(c{i,3}), 'y_im', imag(c{i,3}));
        fx_save('numerics_fft', c{i,1}, s, root_all);
        if ismember(n, keep_sizes), fx_save('numerics_fft', c{i,1}, s, root_sub); end
    end
end

% ---- elementary functions: x, x2 (second argument or empty), y ----
N = 20000;
x = rand(N, 1) * 20 - 10; xp = abs(x) + 1e-3;
u = rand(N, 1) * 2 - 1;                  % asin/acos domain
x2 = rand(N, 1) * 20 - 10; e = rand(N, 1) * 6 - 3;
e1 = rand(N, 1) * 40 - 20;
f = {'cos', x, [], cos(x); 'sin', x, [], sin(x); 'tan', x, [], tan(x); 'atan', x, [], atan(x); ...
     'atan2', x, x2, atan2(x, x2); 'asin', u, [], asin(u); 'acos', u, [], acos(u); 'tanh', x, [], tanh(x); ...
     'exp', x, [], exp(x); 'log', xp, [], log(xp); 'log10', xp, [], log10(xp); 'pow', xp, e, xp .^ e; ...
     'pow_scalar', xp, repmat(0.37, N, 1), xp .^ 0.37; 'hypot', x, x2, hypot(x, x2); 'cabs', x, x2, abs(complex(x, x2)); ...
     'sinh', e1 / 4, [], sinh(e1 / 4); 'cosh', e1 / 4, [], cosh(e1 / 4); 'expm1', e1 / 8, [], expm1(e1 / 8); ...
     'log1p', xp - 1 + 1e-3, [], log1p(xp - 1 + 1e-3); 'cbrt', x, [], nthroot(x, 3)};
probe_only = {'asin', 'acos', 'atan2', 'sinh', 'cosh', 'expm1', 'log1p', 'cbrt'};   % not in the committed subset's contract
for i = 1:size(f, 1)
    s = struct('x', f{i,2}, 'x2', f{i,3}, 'y', f{i,4});
    if isempty(f{i,3}), s = rmfield(s, 'x2'); end
    fx_save('numerics_elem', f{i,1}, s, root_all);
    k = 1:nsub; s.x = s.x(k); s.y = s.y(k); if isfield(s, 'x2'), s.x2 = s.x2(k); end
    fx_save('numerics_elem', f{i,1}, s, root_sub);
end

% ---- windows ----
 for n = [401 801 1024]
     w = {'hanning', hanning(n); 'hamming', hamming(n); 'blackman', blackman(n); 'hann', hann(n)};
     for i = 1:size(w, 1)
         s = struct('n', n, 'w', w{i,2});
         fx_save('numerics_window', sprintf('%s_%d', w{i,1}, n), s, root_all);
         if n == 401, fx_save('numerics_window', sprintf('%s_%d', w{i,1}, n), s, root_sub); end
     end
 end
disp(version); disp('fx_numerics done');
