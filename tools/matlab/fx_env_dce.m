% Sinusoidal-model envelopes (plan M3.6): frames are saved as sins1..sinsM (2 x K, complex amplitudes)
fs = 16000;
mkf = @(f0, ph) deal_sins(f0, ph, fs);
M = 5; f0s = 120 + 6*(1:M); frames = cell(1, M);
for i = 1:M, frames{i} = mkf(f0s(i), i); end
cs = {'std', 1:5, 30; 'three', 1:3, 20; 'two', 1:2, 16; 'order8', 1:5, 8};
for c = 1:size(cs, 1)
    af = struct('sins', frames(cs{c,2}));
    sv = struct('fn', 'ok', 'M', numel(cs{c,2}), 'fs', fs, 'order', cs{c,3});
    for i = 1:numel(cs{c,2}), sv.(sprintf('sins%d', i)) = af(i).sins; end
    for ex = [1 0]
        try
            [cc, Dk, afo, E] = env_dce_mfa(af, fs, cs{c,3}, ex, [], [], [], 512);
            s2 = sv; s2.extrap = ex; s2.cc = cc; s2.Dk = Dk; s2.E = E(:);
            for i = 1:numel(afo), s2.(sprintf('a%d', i)) = afo(i).a(:); end
            fx_save('env_dce_mfa', sprintf('%s_ex%d', cs{c,1}, ex), s2);
        catch e, fprintf('mfa %s %d: %s\n', cs{c,1}, ex, e.message); end
        try
            E = env_dli_mfa(af, fs, 512, ex);
            s2 = sv; s2.extrap = ex; s2.E = E(:); fx_save('env_dli_mfa', sprintf('%s_ex%d', cs{c,1}, ex), s2);
        catch e, fprintf('dli %s %d: %s\n', cs{c,1}, ex, e.message); end
    end
end
for ex = [1 0]
    for lr = {[], 0, 0.5}
        sv = struct('fn', 'ok', 'M', 1, 'fs', fs, 'order', 24, 'sins1', frames{1}, 'extrap', ex, 'lr', ifelse(isempty(lr{1}), -1, lr{1}));
        try
            [cc, E] = env_dce_sfa(struct('sins', frames{1}), fs, 24, ex, [], [], lr{1}, 512);
            sv.cc = cc(:); sv.E = E(:); fx_save('env_dce_sfa', sprintf('ex%d_lr%s', ex, strrep(num2str(sv.lr), '.', 'p')), sv);
        catch e, fprintf('sfa %d: %s\n', ex, e.message); end
    end
end
function s = deal_sins(f0, ph, fs)
    fk = f0*(1:floor((fs/2-100)/f0));
    s = [fk; (1./(1+(fk/1500).^2)) .* exp(1j*(fk/400 + ph))];
end
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
