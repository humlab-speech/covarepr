v = {'std', struct('f0min', 50, 'f0max', 500, 'hop', 10); 'low', struct('f0min', 20, 'f0max', 500, 'hop', 10)
     'hop5', struct('f0min', 50, 'f0max', 500, 'hop', 5); 'swapped', struct('f0min', 500, 'f0max', 50, 'hop', 10)};
fx_each('pitch_srh', v, @run);
function s = run(c, p)
if p.f0max < p.f0min && ~strcmp(c.id, 'arctic_a0007'), s = struct(); return; end
[f0, vuv, srh, t] = pitch_srh(c.x, c.fs, p.f0min, p.f0max, p.hop);
s = struct('F0s', f0(:), 'VUVDecisions', vuv(:), 'SRHVal', srh(:), 'time', t(:));
end
