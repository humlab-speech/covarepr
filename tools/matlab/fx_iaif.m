v = {'default', struct('hpfilt', 1, 'd', 0.99, 'kind', 0); 'nohp', struct('hpfilt', 0, 'd', 0.99, 'kind', 0)
     'hp2', struct('hpfilt', 2, 'd', 0.99, 'kind', 0); 'd95', struct('hpfilt', 1, 'd', 0.95, 'kind', 0)
     'given', struct('hpfilt', 1, 'd', 0.99, 'kind', 1); 'len_p', struct('hpfilt', 1, 'd', 0.99, 'kind', 2)
     'len_p1', struct('hpfilt', 1, 'd', 0.99, 'kind', 3)};
fx_each('iaif', v, @run);
function s = run(c, p)
p_gl = 2*round(c.fs/4000); p_vt = 2*round(c.fs/2000) + 4;
first = round(0.1*c.fs) + 1; last = first + round(0.04*c.fs) - 1;
if last > numel(c.x), first = 1; last = numel(c.x); end
x = c.x(first:last);
if p.kind == 2, x = x(1:min(end, p_vt)); end
if p.kind == 3, x = x(1:min(end, p_vt+1)); end
given = []; if p.kind == 1, given = fir1(40, 0.05, 'high'); end
[g, dg, a, ag, hp] = iaif(x, c.fs, p_vt, p_gl, p.d, p.hpfilt, given);
s = struct('first', first, 'frame', x(:), 'p_vt', p_vt, 'p_gl', p_gl, 'given', given(:), ...
    'g', g(:), 'dg', dg(:), 'a', a(:), 'ag', ag(:), 'hpfilter_out', hp(:));
end
