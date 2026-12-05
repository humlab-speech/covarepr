v = cell(0, 2);
for f = {'med', 0; 'f120', 120}'
    for pol = [1 -1]
        for m = [0 1]
            v(end+1,:) = {sprintf('%s_p%d_m%d', f{1}, pol > 0, m), struct('f0kind', f{2}, 'polarity', pol, 'maxlp', m)}; %#ok<SAGROW>
        end
    end
end
fx_each('gci_sedreams', v, @run);
function s = run(c, p)
if p.f0kind == 0
    f0mean = NaN;
    try
        [f0, vuv] = pitch_srh(c.x, c.fs, 50, 500, 10); f0mean = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
    catch
    end
else
    f0mean = p.f0kind;
end
opt.use_maxlpresidual = logical(p.maxlp);
s = struct('f0mean', f0mean);
try
    [gci, mbs, res] = gci_sedreams(c.x, c.fs, f0mean, p.polarity, opt);
catch err
    fprintf('gci_sedreams %s: %s\n', c.id, strtok(err.message, newline));
    s.failed = 1; return
end
s.failed = 0; s.gci = gci(:);
if p.polarity == 1 && ~p.maxlp && p.f0kind == 0, s.MeanBasedSignal = mbs(:); s.res = res(:); end
end
