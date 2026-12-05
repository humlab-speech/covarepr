s = fx_signals();
for n = [0 1 2 3 400 401]
    fx_save('windows', sprintf('win_%d', n), struct('fn', 'window', 'n', n, 'blackman', blackman(n), ...
        'hamming', hamming(n), 'hann', hann(n), 'hanning', hanning(n)));
end
for p = [1 12]
    x = s.speech(1:60);
    fx_save('windows', sprintf('buffer_%d', p), struct('fn', 'buffer', 'x', x, 'p', p, 'y', buffer([x; zeros(p,1)], p+1, p)));
end
w = hamming(400);
for c = {'speech', s.speech; 'short', s.speech(1:100); 'exact', s.speech(1:400)}'
    [f, t] = enframe(c{2}, w, 160);
    fx_save('windows', ['enframe_' c{1}], struct('fn', 'enframe', 'x', c{2}, 'win', w, 'inc', 160, 'f', f, 't', t));
end
d = dct(s.mat);
fx_save('windows', 'dct_mat', struct('fn', 'dct', 'x', s.mat, 'y', d));
fx_save('windows', 'idct_mat', struct('fn', 'idct', 'x', d(1:30,:), 'n', 513, 'y', idct(d(1:30,:), 513)));
fx_save('windows', 'idct_truncate', struct('fn', 'idct', 'x', d, 'n', 101, 'y', idct(d, 101)));
