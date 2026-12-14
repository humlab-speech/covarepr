% Interpolation helpers of misc/ (plan M3.2). Function handles cannot be saved: 'usefn' = 1 means fn=@log, ifn=@exp.
x = [0 1 2 3 5]'; y = [1 3 2 5 4]';
xi = [-1 -0.5 0 0.5 1 2.5 3 4 5 5.5 7]';
fx_save('interp1ordered', 'std', struct('fn', 'ok', 'x', x, 'y', y, 'xi', xi, 'yid', -9, 'r', interp1ordered(x, y, xi, -9)));
fx_save('interp1ordered', 'inside', struct('fn', 'ok', 'x', x, 'y', y, 'xi', [0.2 0.9 1.1 4.9]', 'yid', 0, 'r', interp1ordered(x, y, [0.2 0.9 1.1 4.9]', 0)));
fx_save('interp1ordered', 'above', struct('fn', 'ok', 'x', x, 'y', y, 'xi', [10 11]', 'yid', 7, 'r', interp1ordered(x, y, [10 11]', 7)));

V = [0 1 10; 1 2 20; 2 4 40; 4 3 30];
tv = [-1 0 0.5 1.5 3 4 5]';
fx_save('interp1td', 'vec', struct('fn', 'ok', 'values', V, 'usefn', 0, 't', tv, 'r', interp1td(V, tv)));
fx_save('interp1td', 'vec_fn', struct('fn', 'ok', 'values', V, 'usefn', 1, 't', tv, 'r', interp1td(V, tv, @log, @exp)));
for t = [-1 0 1.5 3 4 9]
    c = sprintf('scalar_%s', strrep(strrep(num2str(t), '.', 'p'), '-', 'm'));
    fx_save('interp1td', c, struct('fn', 'ok', 'values', V, 'usefn', 0, 't', t, 'r', interp1td(V, t)));
end
fx_save('interp1td', 'scalar_fn', struct('fn', 'ok', 'values', V, 'usefn', 1, 't', 1.5, 'r', interp1td(V, 1.5, @log, @exp)));

xs = {'main', [NaN 2 3 NaN NaN 6 7 NaN]; 'tie', [1 NaN 3 4]; 'clean', [1 2 3]; 'edges', [NaN NaN 5 NaN 9 NaN NaN]};
for i = 1:size(xs, 1)
    for m = {'nearest', 'linear', 'spline'}
        v = xs{i,2};
        fx_save('interp1_fixnan', sprintf('%s_%s', xs{i,1}, m{1}), struct('fn', 'ok', 'x', v, 'method', m{1}, 'r', interp1_fixnan(v, m{1})));
    end
end
fx_save('interp1_fixnan', 'default', struct('fn', 'ok', 'x', xs{1,2}, 'method', 'nearest', 'r', interp1_fixnan(xs{1,2})));

T = [0 .1 .25 .3 .5 .8]'; X = [1 10; 2 20; 4 15; 3 5; 6 8; 5 9]; nT = (0:0.07:0.9)';
for m = {'linear', 'nearest', 'spline'}
    fx_save('irregsampling2uniformsampling', m{1}, struct('fn', 'ok', 'T', T, 'X', X, 'nT', nT, 'usefn', 0, 'def', -1, 'method', m{1}, ...
        'r', irregsampling2uniformsampling(T, X, nT, [], [], m{1}, -1)));
end
fx_save('irregsampling2uniformsampling', 'linear_fn', struct('fn', 'ok', 'T', T, 'X', X, 'nT', nT, 'usefn', 1, 'def', 0.5, 'method', 'linear', ...
    'r', irregsampling2uniformsampling(T, X, nT, @log, @exp, 'linear', 0.5)));

H = [1 .8 .6 .5 .3 .2; 2 1.5 NaN 1 .7 NaN; NaN NaN NaN NaN NaN 1];
f0s = [0 100; 0.1 150; 0.2 200];
cs = {'linear', 64, [], 0, {'linear'}; 'linear_fill', 64, [], 0, {'linear', -1}; 'nearest_extrap', 64, [], 0, {'nearest', 'extrap'}; ...
      'dc', 64, 2, 0, {'linear'}; 'dc_fn', 64, 2, 1, {'linear', 0.001}; 'spline', 63, [], 0, {'spline'}; 'odd', 63, 1.5, 0, {'linear', 0}};
for i = 1:size(cs, 1)
    c = cs(i,:); a = c{5};
    if c{4}, [Xr, F] = harmscale2hertzscale(H, f0s, 8000, c{2}, c{3}, @log, @exp, a{:});
    else, [Xr, F] = harmscale2hertzscale(H, f0s, 8000, c{2}, c{3}, [], [], a{:}); end
    mode = 'none'; fill = 0;
    if numel(a) > 1, if ischar(a{2}), mode = 'extrap'; else, mode = 'fill'; fill = a{2}; end, end
    fx_save('harmscale2hertzscale', c{1}, struct('fn', 'ok', 'X', H, 'f0s', f0s, 'fs', 8000, 'dftlen', c{2}, 'dcval', c{3}, 'hasdc', ~isempty(c{3}), ...
        'usefn', c{4}, 'method', a{1}, 'mode', mode, 'fill', fill, 'Xr', Xr, 'F', F));
end

f0sin = [(0:0.02:1)', 100 + 20*sin((0:50)'/5)]; f0sin(5,2) = NaN; f0sin(9,2) = 0;
g = {'m0_8k', 8000, 8000, 0.05, 1, 0, {0.01}; 'm0_16k', 19200, 16000, 0.05, 1, 0, {0.0125}; 'm0_nosample', 8000, 8000, 0.05, 0, 0, {0.01}; ...
     'm1_n1', 8000, 8000, 0.05, 1, 1, {f0sin, 1}; 'm1_n3', 8000, 8000, 0.05, 1, 1, {f0sin, 3}; 'm1_nosample', 8000, 8000, 0.05, 0, 1, {f0sin, 3}; ...
     'm2_n1', 8000, 8000, 0.05, 1, 2, {f0sin, 1}; 'm2_n2', 8000, 8000, 0.02, 1, 2, {f0sin, 2}; 'm2_nosample', 8000, 8000, 0.05, 0, 2, {f0sin, 2}};
for i = 1:size(g, 1)
    c = g(i,:); a = c{7};
    r = gen_analysis_times(zeros(c{2}, 1), c{3}, c{4}, c{5}, c{6}, a{:});
    s = struct('fn', 'ok', 'wavlen', c{2}, 'fs', c{3}, 'tmargin', c{4}, 'usesampletimes', c{5}, 'method', c{6}, 'r', r(:));
    if c{6} == 0, s.step = a{1}; else, s.f0sin = f0sin; s.nbperper = a{2}; end
    fx_save('gen_analysis_times', c{1}, s);
end
try, gen_analysis_times(zeros(8000, 1), 8000, 0.05); catch e, fx_save('gen_analysis_times', 'm3', struct('fn', 'error', 'message', e.message)); end
