fx_each('maxlpresidual', {'default', struct()}, @run);
function s = run(c, ~)
order = round(c.fs/1000) + 2;
r = maxlpresidual(c.x, c.fs, order);
s = struct('order', order, 'res', r(:));
end
