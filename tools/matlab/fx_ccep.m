% complex_cepstrum (plan M2): GCIs and pitch from the toolbox itself, so the function is tested in isolation.
fx_each('complex_cepstrum', {'std', struct()}, @run_cc);

function s = run_cc(c, ~)
if numel(c.x) < 2*c.fs/10, s = struct(); return, end
try
    [f0, vuv] = pitch_srh(c.x, c.fs, 50, 400);
    f0m = median(f0(vuv == 1)); if isnan(f0m), f0m = 120; end
    gci = gci_sedreams(c.x, c.fs, f0m, 1);
    gci = gci(gci > 0);
catch
    s = struct(); return   % inputs not available: not a complex_cepstrum case
end
s = struct('gci', gci(:), 'f0', f0(:), 'vuv', vuv(:), 'err', '');
try
    g = complex_cepstrum(c.x, c.fs, gci, f0, vuv); s.GlottalSource = g(:);
catch e
    s.err = e.message;
end
end
