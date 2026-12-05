s = fx_signals();
x = (1:50)' + 0.3*sin((1:50)'); y = s.speech(1:50);
inside = linspace(x(1), x(end), 333)';
out = [x(1)-3; x(1)-eps(x(1)); x(1); x(2); (x(2)+x(3))/2; x(end); x(end)+0.5; x(end)+4; NaN];
u = [3;1;2;5;4]; uy = [9;1;4;25;16];
ny = y; ny([10 11 30]) = NaN;
sets = {'main', x, y; 'k2', [0;2], [1;5]; 'k3', [0;1;3], [1;0;4]; 'k4', [0;1;3;4], [1;0;4;2]; ...
        'unsorted', u, uy; 'nany', x, ny; 'cplx', x, complex(y, s.noise(1:50)); 'intknots', (1:5)', [0;10;-3;7;2]};
for i = 1:size(sets,1)
    xk = sets{i,2}; yk = sets{i,3};
    if i == 1, q = [inside; out]; else
        q = [linspace(min(xk)-1, max(xk)+1, 101)'; sort(xk); (min(xk):0.5:max(xk))'; NaN];
    end
    for m = {'linear', 'nearest', 'spline'}
        modes = {'default', {}; 'extrap', {'extrap'}; 'fill', {0}};
        for k = 1:size(modes,1)
            try
                r = interp1(xk, yk, q, m{1}, modes{k,2}{:});
                fx_save('interp', sprintf('%s_%s_%s', sets{i,1}, m{1}, modes{k,1}), struct('fn', 'interp1', ...
                    'x', xk, 'y', yk, 'xi', q, 'method', m{1}, 'mode', modes{k,1}, 'r', r));
            catch err
                fprintf('%s %s %s: %s\n', sets{i,1}, m{1}, modes{k,1}, err.message);
            end
        end
    end
end
q = [inside; out(1:end-1)];
fx_save('interp', 'q_main', struct('fn', 'interp1q', 'x', x, 'y', y, 'xi', q, 'r', interp1q(x, y, q)));
