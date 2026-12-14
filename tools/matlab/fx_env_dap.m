% env_dap (stable-path only: with opt.minbw MATLAB needs the missing leja) and polystab2 on stable input
fs = 16000;
mk = @(f0, ph) deal_sins(f0, ph, fs);
cs = {'std', 120, 16, 512; 'high', 220, 24, 512; 'low', 90, 12, 1024; 'o4', 150, 4, 256};
for i = 1:size(cs, 1)
    sins = mk(cs{i,2}, i);
    [g, a, E] = env_dap(sins, fs, cs{i,3}, cs{i,4});
    fx_save('env_dap', cs{i,1}, struct('fn', 'ok', 'sins', sins, 'fs', fs, 'order', cs{i,3}, 'dftlen', cs{i,4}, 'g', g, 'a', a(:), 'E', E(:)));
end
sins = mk(120, 1); opt = struct('maxit', 5, 'alpha', 0.3, 'dISthresh', 1e-3, 'minbw', [], 'debug', 0);
[g, a, E] = env_dap(sins, fs, 16, 512, opt);
fx_save('env_dap', 'opt', struct('fn', 'ok', 'sins', sins, 'fs', fs, 'order', 16, 'dftlen', 512, 'g', g, 'a', a(:), 'E', E(:), 'maxit', 5, 'alpha', 0.3, 'dISthresh', 1e-3));
ps = {'stable', [1 -0.5 0.06]; 'lead0', [0 0 1 -0.9 0.2]; 'trail0', [1 -0.5 0 0]; 'cplx', [1 -0.4+0.3i 0.1]};
for i = 1:size(ps, 1)
    fx_save('polystab2', ps{i,1}, struct('fn', 'ok', 'a', ps{i,2}, 'modmax', 1, 'b', polystab2(ps{i,2}, 1)));
end
function s = deal_sins(f0, ph, fs)
    fk = f0*(1:floor((fs/2-100)/f0));
    s = [fk; (1./(1+(fk/1500).^2)) .* exp(1j*(fk/400 + ph))];
end
