% Formant family (plan M2): formant_CGDZP.
fx_each('formant_cgdzp', {'std', struct('fsize', 30, 'fshift', 10); 'short', struct('fsize', 20, 'fshift', 5)}, @run_cgdzp);

function s = run_cgdzp(c, p)
[f, t] = formant_CGDZP(c.x, c.fs, p.fsize, p.fshift);
s = struct('formantPeaks', f, 't', t(:));
end
