% Small sinusoidal helpers (plan M4.2). Private functions are copied to a temp dir and put on the path.
here = fileparts(mfilename('fullpath'));
priv = fullfile(getenv('COVAREP_DIR'), 'sinusoidal', 'private');
tmp = tempname; mkdir(tmp);
for f = {'mainlobebw.m', 'interp1_extrapbounds.m', 'get_optimal_winlen.m'}, copyfile(fullfile(priv, f{1}), tmp); end
addpath(tmp);
fs = 16000;
mk = @(f0, ph, H) [[0 f0*(1:H)]; [1.5, 1./(1 + (f0*(1:H)/1200).^2)]; wrap_(0.3*(0:H) + 0.05*(0:H).^2 + ph)];
cs = {'std', mk(120, 0.7, 40), struct(); 'nbh', mk(120, 0.7, 40), struct('nbh', 10); 'maxf', mk(200, 1.1, 60), struct('max_freq', 4000); ...
      'pow2', mk(120, 0.2, 40), struct('prevpow2', true); 'dc0', mk(150, 0.5, 30), struct('dc_extrap', 0); 'nomax', mk(150, 0.5, 30), struct('max_freq', [])};
base = struct('nbh', Inf, 'max_freq', 8000, 'prevpow2', false, 'dc_extrap', 1);
for i = 1:size(cs, 1)
    opt = base; for f = fieldnames(cs{i,3})', opt.(f{1}) = cs{i,3}.(f{1}); end
    M = sin2shm(cs{i,2}, opt);
    fx_save('sin2shm', cs{i,1}, struct('fn', 'ok', 'sins', cs{i,2}, 'nbh', opt.nbh, 'max_freq', ifelse(isempty(opt.max_freq), -1, opt.max_freq), 'prevpow2', opt.prevpow2, ...
        'dc_extrap', opt.dc_extrap, 'M', M(:)));
end
for wl = [65 64 201]
    sins = mk(120, 0.4, 20); sins(1,:) = sins(1,:) + 0.5;
    [s, t] = sin2sig(sins, fs, wl);
    fx_save('sin2sig', sprintf('w%d', wl), struct('fn', 'ok', 'sins', sins, 'fs', fs, 'winlen', wl, 's', s(:), 't', t(:)));
end
xs = {'both', [NaN NaN 1 2 NaN 4 NaN NaN]; 'lead', [NaN 3 4 5]; 'trail', [1 2 NaN NaN]; 'none', [1 2 3]; 'allnan', [NaN NaN]; 'single', 7};
for i = 1:size(xs, 1)
    fx_save('interp1_extrapbounds', xs{i,1}, struct('fn', 'ok', 'x', xs{i,2}(:), 'r', interp1_extrapbounds(xs{i,2}(:))));
end
ws = {'hann31', hann(31); 'hamm64', hamming(64); 'hamm65', hamming(65); 'blackman101', blackman(101); 'rect20', ones(20,1); 'hann257', hann(257)};
for i = 1:size(ws, 1)
    try
        bw = mainlobebw(ws{i,2}, fs);
        fx_save('mainlobebw', ws{i,1}, struct('fn', 'ok', 'win', ws{i,2}, 'fs', fs, 'bw', bw));
    catch e, fprintf('mainlobebw %s: %s\n', ws{i,1}, e.message); end
end
f0s = [(0:0.01:1)', 100 + 30*sin((0:100)'/9)];
opt = struct('win_durnbper', 3, 'use_ls', false, 'fquasiharm', false, 'win_ls_marg', 0.1);
for i = [1 20 50 101]
    for ls = [0 1]
        for qh = [0 1]
            o = opt; o.use_ls = logical(ls); o.fquasiharm = logical(qh);
            fx_save('get_optimal_winlen', sprintf('i%d_ls%d_q%d', i, ls, qh), struct('fn', 'ok', 'f0s', f0s, 'fs', fs, 'ind', i, 'win_durnbper', 3, 'use_ls', ls, 'fquasiharm', qh, ...
                'win_ls_marg', 0.1, 'winlen', get_optimal_winlen(f0s, fs, i, o)));
        end
    end
end
rmpath(tmp);
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
function p = wrap_(p), p = p - round(p/2/pi)*2*pi; end
