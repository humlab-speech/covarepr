v = {'pipeline', struct('kind', 0); 'none', struct('kind', 1); 'one', struct('kind', 2); 'two', struct('kind', 3)
     'reversed', struct('kind', 4); 'beyond', struct('kind', 5); 'zero', struct('kind', 6)};
fx_each('iaif_gci', v, @run);
function s = run(c, p)
if p.kind > 0 && ~strcmp(c.id, 'arctic_a0007'), s = struct(); return; end
if p.kind == 0, n = fx_gci_list(c.x, c.fs); else
    base = round((0.5:0.008:0.54)*c.fs);
    lists = {[], base(1), base(1:2), fliplr(base), [base numel(c.x)+200], [0 base]};
    n = lists{p.kind};
end
p_gl = 2*round(c.fs/4000); p_vt = 2*round(c.fs/2000) + 4; GCI = n(:)/c.fs;
s = struct('GCI', GCI, 'p_vt', p_vt, 'p_gl', p_gl, 'failed', 0);
try
    [g, gd, a, ag] = iaif_gci(c.x, c.fs, GCI, p_vt, p_gl, 0.99, 1);
catch err
    fprintf('iaif_gci %s: %s\n', c.id, strtok(err.message, newline)); s.failed = 1; return
end
s.g = g(:); s.gd = gd(:); s.a = a; s.ag = ag;
end
