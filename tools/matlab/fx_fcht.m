% fcht and fchtgram (plan M2). fchtgram needs an odd window and an even dftlen; cases that break that are saved as errors.
s = fx_signals();
x = s.speech(1:101); 
cs = {'default', 0, []; 'slope', 0.004, []; 'neg', -0.003, []; 'pad', 0.002, 256; 'odd_pad', 0.001, 205; 'ks', 0.002, 128; 'short', 0, 64; 'inside', 0.05, []};
for i = 1:size(cs, 1)
    a = cs{i,2}; N = cs{i,3};
    try
        if i == 6, ks = (0:5)'; X = fcht(x, a, N, ks); else, ks = []; if isempty(N), X = fcht(x, a); else, X = fcht(x, a, N); end, end
        out = struct('fn', 'ok', 'x', x, 'ahat', a, 'N', N, 'ks', ks, 'X', X);
    catch err
        out = struct('fn', 'error', 'message', err.message, 'x', x, 'ahat', a, 'N', N, 'ks', ks);
    end
    if isempty(N), out.N = 0; end
    fx_save('fcht', cs{i,1}, out);
end
ks = flipud((0:100)'); X = fcht(x, 0.002, 101, ks);
fx_save('fcht', 'ks_full', struct('fn', 'ok', 'x', x, 'ahat', 0.002, 'N', 101, 'ks', ks, 'X', X));
% even length signal
x2 = s.speech(1:80);
X = fcht(x2, 0.002); fx_save('fcht', 'even_len', struct('fn', 'ok', 'x', x2, 'ahat', 0.002, 'N', 0, 'ks', [], 'X', X));

fs = 8000; sig = s.speech(1:1600); win = hanning(101);
f0s = [0 120; 0.1 140; 0.2 130];
for c = {'g_basic', 101, 50, 128, f0s; 'g_noverlap', 101, 80, 128, f0s; 'g_even_win', 100, 50, 128, f0s; 'g_odd_dft', 101, 50, 127, f0s; 'g_small_dft', 101, 50, 64, f0s; 'g_f0extrap', 101, 50, 128, [0.05 120; 0.12 150]}'
    nm = c{1}; w = hanning(c{2});
    try
        [X, F, T, as] = fchtgram(sig, w, c{3}, c{4}, fs, c{5});
        out = struct('fn', 'ok', 'X', X, 'F', F(:), 'T', T(:), 'as', as(:));
    catch err
        out = struct('fn', 'error', 'message', err.message);
    end
    out.x = sig; out.win = w; out.noverlap = c{3}; out.dftlen = c{4}; out.fs = fs; out.f0s = c{5};
    fx_save('fcht', nm, out);
end
[X, F, T, as] = fchtgram(sig(1:50), win, 50, 128, fs, f0s);
fx_save('fcht', 'g_noframe', struct('fn', 'ok', 'sig', sig(1:50), 'win', win, 'noverlap', 50, 'dftlen', 128, 'fs', fs, 'f0s', f0s, 'X', X, 'F', F(:), 'T', T(:), 'as', as(:)));
