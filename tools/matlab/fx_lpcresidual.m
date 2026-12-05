fx_each('lpcresidual', {'default', struct()}, @run);
function s = run(c, ~)
L = 0.025*c.fs; shift = 0.005*c.fs; order = c.fs/1000 + 2;   % the unrounded pipeline arguments
[res, coeff] = lpcresidual(c.x, L, shift, order);
s = struct('L', L, 'shift', shift, 'order', order, 'res', res(:), 'LPCcoeff', coeff);
end
