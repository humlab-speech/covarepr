% Small misc/ helpers (plan M3.1). One group per function; draws of rand are recorded for replay.
global CVP_LOG_U CVP_LOG_N
s = fx_signals();
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
rng(11);
fx_save('circmap', 'std', struct('fn', 'ok', 'map', circmap()));
xs = [-pi:0.7:pi, 0.1 3.14 -3.14]'; xm = reshape(linspace(-3, 3, 12), 3, 4);
cs = {'std', xs, 0.3, 0.8, 10; 'narrow', xs, -1, 0.1, 10; 'wide', xs, 0, 3, 10; 'N2', xm, 1, 1.5, 2; 'N0', xs, 0, 1, 0; 'nan', [xs; NaN], 0, 1, 10; 'bad_s', xs, 0, 0, 10};
for i = 1:size(cs, 1)
    c = cs(i,:);
    fx_save('wrappednormpdf', c{1}, struct('fn', 'ok', 'x', c{2}, 'm', c{3}, 's', c{4}, 'N', c{5}, 'p', wrappednormpdf(c{2}, c{3}, c{4}, c{5})));
    fx_save('wrappednormcdf', c{1}, struct('fn', 'ok', 'x', c{2}, 'm', c{3}, 's', c{4}, 'N', c{5}, 'p', wrappednormcdf(c{2}, c{3}, c{4}, c{5})));
end
A = [0.3*randn(50,1)+0.5, 1.2*randn(50,1)-1, 2*randn(50,1)];
for d = 1:2
    if d == 1, a = A; else, a = A'; end
    [m, sd] = wrappednormestim(a, d);
    fx_save('wrappednormestim', sprintf('dim%d', d), struct('fn', 'ok', 'angles', a, 'dim', d, 'm', m(:), 's', sd(:)));
end
for pg = 0:1
    cvp_log_reset();
    r = wrappednormrnd(0.5, 0.7, 20, pg);
    fx_save('wrappednormrnd', sprintf('pregen%d', pg), struct('fn', 'ok', 'mu', 0.5, 'sigma', 0.7, 'n', 20, 'pregen', pg, 'r', r(:), 'u', CVP_LOG_U));
end
for dl = [1 2 3 8 9 16 17]
    for dly = [0 1 -2.5 0.3 100.7]
        fx_save('delay2spec', sprintf('d%d_%s', dl, strrep(strrep(num2str(dly), '.', 'p'), '-', 'm')), struct('fn', 'ok', 'delay', dly, 'dftlen', dl, 'y', delay2spec(dly, dl).'));
    end
end
X = fft(s.speech(1:16)); Xo = fft(s.speech(1:15));
fx_save('spec2hspec', 'even', struct('fn', 'ok', 'S', X, 'y', spec2hspec(X).'));
fx_save('spec2hspec', 'real', struct('fn', 'ok', 'S', s.noise(1:10), 'y', spec2hspec(s.noise(1:10)).'));
try, spec2hspec(Xo); catch e, fx_save('spec2hspec', 'odd', struct('fn', 'error', 'message', e.message, 'S', Xo)); end
x0 = [1 0 2 0 0 3 0 0 0 4]'; cvp_log_reset(); y = replacezeros(x0);
fx_save('replacezeros', 'std', struct('fn', 'ok', 'x', x0, 'y', y, 'u', CVP_LOG_U));
cvp_log_reset(); y = replacezeros([1 2 3]');
fx_save('replacezeros', 'none', struct('fn', 'ok', 'x', [1 2 3]', 'y', y, 'u', CVP_LOG_U));
for dl = [8 9 16 17 256 255]
    fx_save('spec_derivative', sprintf('n%d', dl), struct('fn', 'ok', 'dftlen', dl, 'fs', 16000, 'y', spec_derivative(dl, 16000)));
end
for n = [8 9 16 17 64 65]
    x = s.speech(1:n); X = fft(x); hX = X(1:floor(n/2)+1).';
    fx_save('spec2minphasespec', sprintf('n%d', n), struct('fn', 'ok', 'X', X, 'M', spec2minphasespec(X).', 'lM', 0));
    [M, lM] = spec2minphasespec(X); fx_save('spec2minphasespec', sprintf('n%d', n), struct('fn', 'ok', 'X', X, 'M', M.', 'lM', lM.'));
    if mod(n,2) == 0
        fx_save('hspec2minphaseloghspec', sprintf('n%d', n), struct('fn', 'ok', 'X', hX.', 'y', hspec2minphaseloghspec(hX.')));
        fx_save('hspec2minphasehspec', sprintf('n%d', n), struct('fn', 'ok', 'X', hX.', 'y', hspec2minphasehspec(hX.')));
    end
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
