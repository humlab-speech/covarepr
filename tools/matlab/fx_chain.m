fx_each('chain', {'default', struct()}, @run);
function s = run(c, ~)
x = c.x(:); polarity = polarity_reskew(x, c.fs); x = polarity*x;
[f0, vuv, srh, t] = pitch_srh(x, c.fs, 50, 500, 10); f0(f0 <= 50) = 50;
F0med = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
raw = gci_sedreams(x, c.fs, F0med, 1);
n = round(raw*c.fs); n(n < 1 | ~isfinite(n)) = [];
V = interp1(round(t*c.fs), vuv, 1:length(x)); V(isnan(V)) = 0; n(V(n) < .5) = []; n = unique(n);
p_gl = 2*round(c.fs/4000); p_vt = 2*round(c.fs/2000) + 4;
[g, gd] = iaif_gci(x, c.fs, n/c.fs, p_vt, p_gl, 0.99, 1);
res = lpcresidual(x, 0.025*c.fs, 0.005*c.fs, c.fs/1000+2);
s = struct('polarity', polarity, 'F0', f0(:), 'VUV', vuv(:), 'SRH', srh(:), 'F0med', F0med, ...
    'gci_raw', raw(:), 'GCI', n(:), 'p_vt', p_vt, 'p_gl', p_gl);
if any(strcmp(c.id, {'arctic_a0007', 'addf8', 'syn_vowel'})) || strcmp(getenv('CVP_FULL'), '1') || strcmp(getenv('CVP_SVD'), '1')
    s.g = g(:); s.gd = gd(:); s.res = res(:);
end
end
