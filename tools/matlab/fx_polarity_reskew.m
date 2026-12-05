v = {'plain', struct('maxlp', 0, 'negate', 0); 'max', struct('maxlp', 1, 'negate', 0)
     'neg', struct('maxlp', 0, 'negate', 1); 'negmax', struct('maxlp', 1, 'negate', 1)};
fx_each('polarity_reskew', v, @run);
function s = run(c, p)
x = c.x; if p.negate, x = -x; end
opt.use_maxlpresidual = logical(p.maxlp);
s = struct('polarity', polarity_reskew(x, c.fs, opt));
if ~p.maxlp && ~p.negate        % intermediates, recomputed with the same calls
    [n, Wn] = ellipord(480/(c.fs/2), 500/(c.fs/2), 3, 60); [b, a] = ellip(n, 3, 60, Wn, 'high');
    res = two_signals(x, filtfilt(b, a, x), round(25/1000*c.fs), round(5/1000*c.fs), round(c.fs/1000)+2);
    res2 = lpcresidual(x, round(25/1000*c.fs), round(5/1000*c.fs), round(c.fs/1000)+2);
    res(isnan(res)) = 0; res2(isnan(res2)) = 0;
    s.res = res(:); s.Val1 = skewness(res); s.Val2 = skewness(res2);
end
end
function res = two_signals(wave, waveLPC, L, shift, order)
% copy of GetLPCresidual_WithTwoSignals in polarity_reskew.m
start = 1; stop = start+L; win = hanning(stop-start+1); res = zeros(1, length(wave));
while stop < length(wave)
    A = lpc(waveLPC(start:stop).*win, order); seg = wave(start:stop).*win;
    inv = filter(A, 1, seg); inv = inv*sqrt(sum(seg.^2)/sum(inv.^2));
    res(start:stop) = res(start:stop) + inv'; start = start+shift; stop = stop+shift;
end
res = res/max(abs(res));
end
