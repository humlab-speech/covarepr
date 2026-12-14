% Weighted linear prediction in envelope/ (plan M3.4)
s = fx_signals();
seg = s.speech(2001:2400) .* hann(400);
shortseg = s.speech(3001:3050) .* hann(50);
cs = {'std', seg, 18, []; 'm9', seg, 18, 9; 'mbig', seg, 12, 30; 'm1', seg, 10, 1; 'short', shortseg, 8, []; 'p2', seg, 2, 2};
for i = 1:size(cs, 1)
    c = cs(i,:); sg = c{2}; p = c{3}; m = c{4};
    if isempty(m), args = {}; else, args = {m}; end
    [A, w] = env_wlp_ste(sg, p, args{:});
    fx_save('env_wlp_ste', c{1}, struct('fn', 'ok', 's', sg, 'p', p, 'm', ifelse(isempty(m), -1, m), 'k', 1, 'A', A(:), 'w', w(:)));
    [A, w] = env_swlp_ste(sg, p, args{:});
    fx_save('env_swlp_ste', c{1}, struct('fn', 'ok', 's', sg, 'p', p, 'm', ifelse(isempty(m), -1, m), 'k', 1, 'A', A(:), 'w', w(:)));
    [A, Z] = env_xlp_avs(sg, p, args{:});
    fx_save('env_xlp_avs', c{1}, struct('fn', 'ok', 's', sg, 'p', p, 'm', ifelse(isempty(m), -1, m), 'A', A(:), 'Z', Z));
end
for k = [0 3]
    for f = {'env_wlp_ste', 'env_swlp_ste'}
        try
            [A, w] = feval(f{1}, seg, 10, 5, k);
            fx_save(f{1}, sprintf('k%d', k), struct('fn', 'ok', 's', seg, 'p', 10, 'm', 5, 'k', k, 'A', A(:), 'w', w(:)));
        catch e
            fx_save(f{1}, sprintf('k%d', k), struct('fn', 'error', 'message', e.message, 's', seg, 'p', 10, 'm', 5, 'k', k));
        end
    end
end
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
