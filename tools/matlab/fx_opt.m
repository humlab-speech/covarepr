s = fx_signals();
w = s.speech(1:400) .* hanning(400);
c = {'lpc12', lpc(w,12); 'lpc46', lpc(w,46); 'lead', [0 0 1 -3 2]; 'trail', [1 -3 2 0 0]; 'both', [0 2 0 -8 0]; ...
     'const', 5; 'allzero', [0 0 0]; 'complexpair', [1 0 1]};
for i = 1:size(c,1)
    fx_save('opt', ['roots_' c{i,1}], struct('fn', 'roots', 'c', c{i,2}, 'r', roots(c{i,2})));
end
f = {'quad', @(x) (x-1.3)^2, 0.3, 2.5; 'cos', @cos, 0, 6; 'abs', @(x) abs(x-0.2), -1, 1; 'edge', @(x) x, 0.3, 2.5};
o = {'rd', 0.01, 32; 'fine', 1e-8, 500; 'cut', 1e-8, 3};
for i = 1:size(f,1)
    for j = 1:size(o,1)
        [x, fval, flag] = fminbnd(f{i,2}, f{i,3}, f{i,4}, optimset('Display','off','TolX',o{j,2},'MaxIter',o{j,3}));
        fx_save('opt', sprintf('fminbnd_%s_%s', f{i,1}, o{j,1}), struct('fn', 'fminbnd', 'name', f{i,1}, ...
            'lo', f{i,3}, 'hi', f{i,4}, 'tolx', o{j,2}, 'maxiter', o{j,3}, 'x', x, 'fval', fval, 'flag', flag));
    end
end
rng(4); X = [randn(100,2); randn(100,2) + 4];
starts = {'plain', [0 0; 4 4]; 'empty', [0 0; 4 4; 100 100]; 'skewed', [-3 -3; -2.9 -3; -2.8 -3]};
for i = 1:size(starts,1)
    [~, C] = kmeans(X, [], 'start', starts{i,2}, 'emptyaction', 'singleton');
    fx_save('opt', ['kmeans_' starts{i,1}], struct('fn', 'kmeans', 'X', X, 'start', starts{i,2}, 'C', C));
end
