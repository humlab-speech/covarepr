% Voice quality family (plan M1): peakslope, mdq. mdq's residual input is the speech itself (any signal is
% accepted), so no residual is stored.
cv = {'std', struct('smooth', 0, 'norm', 'mean'); 'smooth', struct('smooth', 1, 'norm', 'mean'); ...
      'line', struct('smooth', 0, 'norm', 'line'); 'nonorm', struct('smooth', 0, 'norm', 'nonorm')};
fx_each('cpp', cv, @run_cpp);
gk = {'sed', 'reg', 'low', 'high', 'dups', 'one'};
gv = [gk; cellfun(@(k) struct('kind', k), gk, 'UniformOutput', false)]';
fx_each('get_vq_params', gv, @run_vq);
sk = {'est', 0, 0; 'f120', 120, 0; 'f200', 200, 0; 'f80', 80, 0; 'creak', 0, 1};
sv = [sk(:,1) cellfun(@(f, c) struct('f0', f, 'creak', c), sk(:,2), sk(:,3), 'UniformOutput', false)];
fx_each('se_vq', sv, @run_sevq);
fx_each('peakslope', {'std', struct()}, @run_ps);
kinds = {'sed', 'reg', 'dups', 'one', 'two', 'none'};
v = [kinds; cellfun(@(k) struct('kind', k), kinds, 'UniformOutput', false)]';
fx_each('mdq', v, @run_mdq);

function s = run_ps(c, ~)
s = struct('PS', peakslope(c.x, c.fs));
end

function s = run_mdq(c, p)
x = c.x; fs = c.fs;
switch p.kind
    case 'sed'
        s = struct();
        try
            [f0, vuv] = pitch_srh(x, fs, 50, 500, 10);
            f0mean = median(f0(vuv == 1));
            if isnan(f0mean), return; end
            gci = gci_sedreams(x, fs, f0mean, 1);
        catch
            return
        end
    case 'reg',  gci = (0.002:0.005:numel(x)/fs)';
    case 'dups'
        g = (0.002:0.005:numel(x)/fs)';
        if numel(g) < 6, s = struct(); return; end
        gci = flipud([g; g(3:5)]);
    case 'one',  gci = 0.1;
    case 'two',  gci = [0.1; 0.2];
    case 'none', gci = zeros(0, 1);
end
gci = gci(:);
s = struct('GCI', gci, 'M', mdq(x, fs, gci));
end

function s = run_cpp(c, p)
s = struct('C', cpp(c.x, c.fs, p.smooth, p.norm));
end

function s = run_vq(c, p)
% gf: leaky integral of the speech (stands in for glottal flow), gfd: the speech; tests rebuild gf with filter()
x = c.x; fs = c.fs; N = numel(x);
s = struct();
switch p.kind
    case 'sed'
        try
            [f0, vuv] = pitch_srh(x, fs, 50, 500, 10);
            f0mean = median(f0(vuv == 1));
            if isnan(f0mean), return; end
            gci = gci_sedreams(x, fs, f0mean, 1);
        catch
            return
        end
    case 'reg',  gci = (0.002:0.005:(N-1)/fs)';
    case 'low',  gci = (0.002:0.03:(N-1)/fs)';
    case 'high', gci = (0.002:0.0015:(N-1)/fs)';
    case 'dups'
        g = (0.002:0.005:(N-1)/fs)';
        if numel(g) < 6, return; end
        gci = [g(1:3); g(3); g(5:-1:4); g(6:end)];
    case 'one',  gci = 0.1;
end
gci = gci(:);
gf = filter(1, [1 -0.99], x);
[NAQ, QOQ, H1H2, HRF, PSP] = get_vq_params(gf, x, fs, gci);
s = struct('GCI', gci, 'gfhead', gf(1:min(end, 64)), 'NAQ', NAQ, 'QOQ', QOQ, 'H1H2', H1H2, 'HRF', HRF, 'PSP', PSP);
end

function s = run_sevq(c, p)
x = c.x; fs = c.fs; s = struct();
f0 = p.f0;
if f0 == 0
    try
        [f0v, vuv] = pitch_srh(x, fs, 50, 500, 10);
        f0 = median(f0v(vuv == 1));
    catch
        return
    end
    if isnan(f0), return; end
end
if p.creak
    e = min(numel(x), round(0.8*fs)); creak = zeros(size(x)); creak(min(round(0.2*fs), e):e) = 1;
    gci = se_vq(x, fs, f0, creak);
else
    gci = se_vq(x, fs, f0);
end
s = struct('F0mean', f0, 'GCI', gci(:));
end
