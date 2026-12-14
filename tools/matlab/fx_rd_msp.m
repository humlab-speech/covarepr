% rd_msp (plan M4.3): frames built from the LF model spectrum
fs = 16000;
cases = {'a', [0.5 1.0 1.6], [110 140 180]; 'b', [0.4 2.0], [95 250]};
for c = 1:size(cases, 1)
    rdv = cases{c,2}; f0v = cases{c,3}; clear frames
    sv = struct('fn', 'ok', 'fs', fs, 'nf', numel(rdv), 't', (0:numel(rdv)-1)'*0.01, 'f0', f0v(:));
    for n = 1:numel(rdv)
        [te, tp, ta] = Rd2tetpta(rdv(n));
        fk = f0v(n)*(1:floor((fs/2-100)/f0v(n)));
        G = gfm_spec_lf(fk, fs, 1/f0v(n), 1, te, tp, ta);
        sins = [[0 fk]; [abs(G(1)) abs(G)]/max(abs(G)); [0 angle(G) + 0.05*sin(fk/300)]];
        sv.(sprintf('sins%d', n)) = sins;
        frames(n).t = (n-1)*0.01; frames(n).f0 = f0v(n); frames(n).sins = sins; %#ok<SAGROW>
    end
    for sm = [2 1]
        opt = struct('gmodel', 1, 'search_method', sm, 'debug', 0);
        rds = rd_msp(frames, fs, opt);
        s2 = sv; s2.search_method = sm; s2.rds = rds;
        fx_save('rd_msp', sprintf('%s_s%d', cases{c,1}, sm), s2);
    end
end
