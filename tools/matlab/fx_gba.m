% gba2hspec (plan M2). b or a given as [] in the multi-frame form means none.
s = fx_signals();
b1 = s.noise(1:6)'; a1 = [1 0.5*s.noise(7:11)']; b2 = s.noise(21:26)'; a2 = [1 0.3*s.noise(27:31)'];
B = [b1; b2; s.noise(41:46)']; A = [a1; a2; 1 0.2*s.noise(51:55)'];
cs = {'gain', 1.5, 0.8, 0.5, 16; 'b_only', 2, b1, 1, 16; 'ab', 0.7, b1, a1, 16; 'a_only', 3, 2, a1, 16; 'b_vec_a_scalar', 1.2, b1, 2, 16;
      'odd', 0.7, b1, a1, 15; 'odd_gain', 1.1, 2, 4, 15; 'short_dft', 0.7, b1, a1, 4; 'long_dft', 0.7, b1, a1, 1024; 'one_bin', 0.7, b1, a1, 1;
      'multi', [1;2;0.5], B, A, 16; 'multi_b', [1;2;0.5], B, [], 16; 'multi_a', [1;2;0.5], [], A, 17; 'multi_g_short', [1;2], B, A, 16;
      'multi_b_short', [1;2;3], B(1:2,:), A, 16};
for i = 1:size(cs, 1)
    g = cs{i,2}; b = cs{i,3}; a = cs{i,4}; n = cs{i,5};
    try
        S = gba2hspec(g, b, a, n);
        out = struct('fn', 'ok', 'S', S(:));
        if size(S,1) > 1 || numel(g) > 1, out.S = S; end
    catch err
        out = struct('fn', 'error', 'message', err.message);
    end
    out.g = g; out.b = b; out.a = a; out.dftlen = n; out.multi = double(numel(g) > 1);
    fx_save('gba', cs{i,1}, out);
end
