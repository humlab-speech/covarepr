% Glottal models (plan M4.1)
Rd = [0.3 0.5 0.8 1 1.5 2 2.5]';
[te, tp, ta] = Rd2tetpta(Rd);
fx_save('Rd2tetpta', 'std', struct('fn', 'ok', 'Rd', Rd, 'te', te, 'tp', tp, 'ta', ta));
fs = 16000;
for rd = [0.3 0.8 1.5 2.5]
    for f0 = [100 220]
        [te, tp, ta] = Rd2tetpta(rd);
        f = f0*(1:floor((fs/2)/f0));
        try
            G = gfm_spec_lf(f, fs, 1/f0, 1, te, tp, ta);
            fx_save('gfm_spec_lf', sprintf('rd%s_f%d', strrep(num2str(rd), '.', 'p'), f0), struct('fn', 'ok', 'f', f(:), 'fs', fs, 'T0', 1/f0, 'Ee', 1, 'te', te, 'tp', tp, 'ta', ta, 'G', G(:)));
        catch e, fprintf('rd %g f0 %d: %s\n', rd, f0, e.message); end
    end
end
[te, tp, ta] = Rd2tetpta(1);
f = [50 1234.5 7999]; G = gfm_spec_lf(f, 8000, 0.01, 2.5, te, tp, ta);
fx_save('gfm_spec_lf', 'odd', struct('fn', 'ok', 'f', f(:), 'fs', 8000, 'T0', 0.01, 'Ee', 2.5, 'te', te, 'tp', tp, 'ta', ta, 'G', G(:)));
