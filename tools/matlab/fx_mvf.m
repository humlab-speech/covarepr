% maximum_voiced_frequency (plan M2): F0 and instants from pitch_srh, so the function is tested in isolation.
fx_each('mvf', {'std', struct()}, @run_mvf);

function s = run_mvf(c, ~)
if numel(c.x) < c.fs/10, s = struct(); return, end
try
    [f0, vuv, ~, t] = pitch_srh(c.x, c.fs, 50, 400);
catch
    s = struct(); return
end
f0 = f0(:) .* vuv(:); t = t(:);
s = struct('f0', f0, 't', t, 'err', '');
try
    [a, b, c1, d, e] = maximum_voiced_frequency(c.x, c.fs, f0, t);
    s.AS_IHPC = a(:); s.AS_IHPC_ICPC = b(:); s.AS = c1(:); s.IHPC = d(:); s.ICPC = e(:);
catch err
    s.err = err.message;
end
end
