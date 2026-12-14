% env_te (plan M3.4b): rows are full spectra
s = fx_signals();
mkS = @(starts, L, N) cell2mat(arrayfun(@(a) fft(s.speech(a:a+L-1) .* hann(L), N).', starts(:), 'UniformOutput', false));
S = mkS([1001 2001 3001], 400, 512);
S1 = S(1,:);
cs = {'default', S, 30, 513, 200, 2, 2, []; 'one', S1, 30, 513, 200, 2, 2, []; 'mode1', S, 30, 1, 200, 2, 2, []; 'mode0', S, 30, 0, 200, 2, 2, []; ...
      'mode512', S, 30, 512, 200, 2, 2, []; 'prec1', S, 40, 513, 200, 1, 2, []; 'maxit3', S, 30, 513, 3, 2, 2, []; 'maxit2', S1, 30, 513, 2, 2, 2, []; ...
      'pf3', S, 40, 513, 200, 2, 3, []; 'gamma', S, 30, 513, 200, 2, 2, 0.3; 'bigorder', S, 400, 513, 200, 2, 2, []; ...
      'odd0', mkS([1001 2001], 400, 511), 30, 0, 200, 2, 2, []; 'odd513', mkS(1001, 400, 511), 30, 513, 200, 2, 2, []};
for i = 1:size(cs, 1)
    c = cs(i,:); a = c(3:7);
    try
        if isempty(c{8}), [E, cc, n] = env_te(c{2}, a{1}, [], a{2:5});
        else, [E, cc, n] = env_te(c{2}, a{1}, [], a{2:5}, c{8}); end
        fx_save('env_te', c{1}, struct('fn', 'ok', 'S', c{2}, 'order', a{1}, 'mode', a{2}, 'maxit', a{3}, 'prec', a{4}, 'pf', a{5}, 'gamma', ifelse(isempty(c{8}), -1, c{8}), ...
            'hasgamma', ~isempty(c{8}), 'E', E, 'cc', cc, 'n', n));
    catch e
        fprintf('%s: %s\n', c{1}, e.message);
        fx_save('env_te', c{1}, struct('fn', 'error', 'message', e.message, 'S', c{2}, 'order', a{1}, 'mode', a{2}, 'maxit', a{3}, 'prec', a{4}, 'pf', a{5}, ...
            'gamma', ifelse(isempty(c{8}), -1, c{8}), 'hasgamma', ~isempty(c{8})));
    end
end
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
