% EGG decom / oq_egg (plan M7.1); private files copied to a temp dir
egg = fullfile(getenv('COVAREP_DIR'), 'glottalsource', 'egg');
tmp = tempname; mkdir(tmp);
for f = {'PicDetect.m', 'NombredePics.m'}, copyfile(fullfile(egg, 'decom', 'private', f{1}), tmp); end
addpath(tmp);
addpath(genpath(egg));
fs = 16000; rng(4);
mk = @(f0, oq, dur) egg_wave(f0, oq, dur, fs);
S = {'a125', mk(125, 0.6, 0.3); 'b210', mk(210, 0.5, 0.3); 'c95', mk(95, 0.7, 0.3)};
for i = 1:size(S, 1)
    e = S{i,2}; de = [0; diff(e)];
end
% PicDetect and NombredePics
e = S{1,2}; de = [0; diff(e)]; frame = de(1000:1319);
[v, i] = PicDetect(frame, 0.5); fx_save('PicDetect', 'thr', struct('fn', 'ok', 's', frame, 'seuil', 0.5, 'val', v(:), 'ind', i(:)));
[v, i] = PicDetect(e(1000:1319), 128); fx_save('PicDetect', 'track', struct('fn', 'ok', 's', e(1000:1319), 'seuil', 128, 'val', v(:), 'ind', i(:)));
ep = max(frame, 0); en = max(-frame, 0);
fx_save('NombredePics', 'ep', struct('fn', 'ok', 's', ep, 'f0', 125, 'Fe', fs, 'seuil', 0.5, 'BW', 40, 'n', NombredePics(ep, 125, fs, 0.5, 40)));
fx_save('NombredePics', 'en', struct('fn', 'ok', 's', en, 'f0', 125, 'Fe', fs, 'seuil', 0.7, 'BW', 40, 'n', NombredePics(en, 125, fs, 0.7, 40)));
% decom / oq_egg on frames
k = 0;
for i = 1:size(S, 1)
    e = S{i,2}; de = [0; diff(e)]; f0t = [125 210 95]; 
    for st = [801 1501]
        fr = de(st:st+319); fe = e(st:st+319);
        for f0c = {[], f0t(i), [70 400]}
            for m = {'max', 'first', 'last'}
                try
                    [oq, f0m, nf, no] = decom(fr, fs, f0c{1}, m{1});
                catch err, fprintf('decom %s: %s\n', S{i,1}, err.message); continue, end
                k = k + 1;
                fx_save('decom', sprintf('c%d', k), struct('fn', 'ok', 's', fr, 'fs', fs, 'f0', ifempty(f0c{1}), 'hasf0', ~isempty(f0c{1}), 'method', m{1}, 'Oq', oq, 'f0mes', f0m, 'npicferm', nf, 'npicouver', no));
            end
        end
        for meth = {'35', '50', 'howard'}
            for f0c = {[], f0t(i), [70 400]}
                [oq, f0m] = oq_egg(fe, fs, f0c{1}, meth{1});
                k = k + 1;
                fx_save('oq_egg', sprintf('c%d', k), struct('fn', 'ok', 's', fe, 'fs', fs, 'f0', ifempty(f0c{1}), 'hasf0', ~isempty(f0c{1}), 'method', meth{1}, 'Oq', oq, 'f0mes', f0m));
            end
        end
    end
end
e = S{1,2}; de = [0; diff(e)];
[oq, f0m, nf, no, at] = decom_sig(de, fs);
fx_save('decom_sig', 'std', struct('fn', 'ok', 's', de, 'fs', fs, 'hasf0s', 0, 'f0s', zeros(0,2), 'method', 'max', 'Oq', oq(:), 'f0mes', f0m(:), 'npicferm', nf(:), 'npicouver', no(:), 'atimes', at(:)));
f0s = [(0:0.05:0.3)', 125 + 0*(0:0.05:0.3)'];
[oq, f0m, nf, no, at] = decom_sig(de, fs, f0s, 'first');
fx_save('decom_sig', 'f0s', struct('fn', 'ok', 's', de, 'fs', fs, 'hasf0s', 1, 'f0s', f0s, 'method', 'first', 'Oq', oq(:), 'f0mes', f0m(:), 'npicferm', nf(:), 'npicouver', no(:), 'atimes', at(:)));
for meth = {'35', 'howard'}
    [oq, f0m, at] = oq_egg_sig(e, fs, [], meth{1});
    fx_save('oq_egg_sig', meth{1}, struct('fn', 'ok', 's', e, 'fs', fs, 'method', meth{1}, 'Oq', oq(:), 'f0mes', f0m(:), 'atimes', at(:)));
end
rmpath(genpath(egg)); rmpath(tmp);
function v = ifempty(x), if isempty(x), v = zeros(0, 1); else, v = x(:); end, end
function e = egg_wave(f0, oq, dur, fs)
    t = (0:round(dur*fs)-1)'/fs; ph = mod(t*f0, 1);
    e = zeros(size(t)); o = ph < oq;
    e(o) = (1 - cos(2*pi*ph(o)/oq))/2;          % contact area: opens then closes within the open phase
    e = 1 - e;                                  % EGG: high when the folds are in contact
    e = filter(ones(5,1)/5, 1, e) + 0.01*randn(size(e));
end
