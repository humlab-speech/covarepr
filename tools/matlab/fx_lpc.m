s = fx_signals();
x = s.speech(1:400) .* hanning(400);
c = {'p1', x, 1; 'p2', x, 2; 'p12', x, 12; 'p20', x, 20; 'p46', x, 46; 'mat', s.mat, 12; ...
     'zeros', zeros(400,1), 12; 'short', ones(5,1), 10; 'order_eq', s.speech(1:8), 7};
for i = 1:size(c,1)
    try
        [a, e] = lpc(c{i,2}, c{i,3});
        fx_save('lpc', ['lpc_' c{i,1}], struct('fn', 'lpc', 'x', c{i,2}, 'p', c{i,3}, 'a', a, 'e', e));
    catch err
        fprintf('%s: %s\n', c{i,1}, err.message);
        fx_save('lpc', ['lpc_' c{i,1}], struct('fn', 'error', 'x', c{i,2}, 'p', c{i,3}, 'message', err.message));
    end
end
r = xcorr(s.speech, 30, 'biased'); r = r(31:end);
for p = [1 10 30]
    [a, e] = levinson(r, p);
    fx_save('lpc', sprintf('levinson_%d', p), struct('fn', 'levinson', 'x', r, 'p', p, 'a', a, 'e', e));
end
% autocorrelation as computed inside lpc.m, to locate any mismatch
w = s.speech(1:400) .* hanning(400);
X = fft(w, 1024); R = ifft(abs(X).^2) ./ 400;
fx_save('lpc', 'autocorr', struct('fn', 'autocorr', 'x', w, 'r', R(1:47)));
