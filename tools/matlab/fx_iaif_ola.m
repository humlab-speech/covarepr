fx_each('iaif_ola', {'default', struct('kind', 0); 'long', struct('kind', 1)}, @run);
function s = run(c, p)
if p.kind == 0
    [g, gd, a, ag] = iaif_ola(c.x, c.fs); winLen = round(25/1000*c.fs); winShift = round(5/1000*c.fs);
else
    winLen = round(32/1000*c.fs); winShift = round(8/1000*c.fs);
    [g, gd, a, ag] = iaif_ola(c.x, c.fs, winLen, winShift);
end
s = struct('winLen', winLen, 'winShift', winShift, 'p_vt', 2*round(c.fs/2000)+4, 'p_gl', 2*round(c.fs/4000), ...
    'g', g(:), 'gd', gd(:), 'a', a, 'ag', ag);
end
