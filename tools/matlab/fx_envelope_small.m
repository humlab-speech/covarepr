% Small envelope/ helpers (plan M3.3).
s = fx_signals();
bw = [50 100 250.5 0]; 
fx_save('bandwidth2rootradius', 'std', struct('fn', 'ok', 'bw', bw, 'fs', 16000, 'r', bandwidth2rootradius(bw, 16000)));
fs = 16000;
mk = @(f, a) [f(:)'; a(:)'];
f1 = 100:100:7900; a1 = (1 + 0.5*sin(f1/700)) .* exp(1j*f1/300);          % full range, regular
f2 = 150:120:6000; a2 = 2 + cos(f2/500);                                    % no DC, stops below Nyquist
f3 = 0:200:8000; a3 = 1 + 0.3*cos(f3/900);                                  % DC and Nyquist present
f4 = [210 330 450 600 710 905 1000 1500 2200 3000 4100 5000]; a4 = linspace(3, 0.5, numel(f4)) .* exp(1j*(1:numel(f4)));
S = {'full', mk(f1, a1); 'nodc', mk(f2, a2); 'dcny', mk(f3, a3); 'irreg', mk(f4, a4)};
cfgs = {'none', 0; 'both', 1; 'dc', [1 0]; 'ny', [0 1]};
meths = {'linear', {}; 'nearest', {}; 'spline', {}; 'linear_fill', {'linear', -3}; 'linear_extrap', {'linear', 'extrap'}};
for i = 1:size(S, 1)
    for c = 1:size(cfgs, 1)
        for m = 1:size(meths, 1)
            a = meths{m,2}; if isempty(a), a = {meths{m,1}}; end
            for dl = [256 255]
                try
                    E = env_interp(S{i,2}, fs, dl, cfgs{c,2}, a{:});
                catch err
                    fprintf('env_interp %s %s %s: %s\n', S{i,1}, cfgs{c,1}, meths{m,1}, err.message); continue
                end
                mode = 'none'; fill = 0;
                if numel(a) > 1, if ischar(a{2}), mode = 'extrap'; else, mode = 'fill'; fill = a{2}; end, end
                fx_save('env_interp', sprintf('%s_%s_%s_%d', S{i,1}, cfgs{c,1}, meths{m,1}, dl), struct('fn', 'ok', 'sins', S{i,2}, 'fs', fs, 'dftlen', dl, ...
                    'extrap_dcny', cfgs{c,2}, 'method', a{1}, 'mode', mode, 'fill', fill, 'E', E));
            end
        end
    end
end
S2 = [S; {'beyond', [mk(f2, a2), [9000; 1]]}; {'negfirst', mk([-50 f2], [1 a2])}];
for i = 1:size(S2, 1)
    for meth = 0:1
        for mf = {[], 130}
            try
                if isempty(mf{1}), r = env_extrap_sins_dcny(S2{i,2}, fs, meth); else, r = env_extrap_sins_dcny(S2{i,2}, fs, meth, mf{1}); end
            catch err
                fprintf('extrap %s %d: %s\n', S2{i,1}, meth, err.message); continue
            end
            fx_save('env_extrap_sins_dcny', sprintf('%s_m%d_%s', S2{i,1}, meth, ifelse(isempty(mf{1}), 'auto', 'mf')), struct('fn', 'ok', 'sins', S2{i,2}, 'fs', fs, 'method', meth, ...
                'mf0', ifelse(isempty(mf{1}), -1, mf{1}), 'r', r));
        end
    end
end
seg = s.speech(2001:2400) .* hann(400);
for f0 = [0 80 100 130 250 330]
    [lp, e] = env_fihr(seg, 16000, f0, 18);
    fx_save('env_fihr', sprintf('f%d', f0), struct('fn', 'ok', 'seg', seg, 'fs', 16000, 'f0', f0, 'order', 18, 'LP', lp(:), 'E', e));
    [lp, e] = env_fihrzp(seg, 16000, f0, 18);
    fx_save('env_fihrzp', sprintf('f%d', f0), struct('fn', 'ok', 'seg', seg, 'fs', 16000, 'f0', f0, 'order', 18, 'LP', lp(:), 'E', e));
end
seg = s.speech(3001:3201) .* hann(201);
[lp, e] = env_fihr(seg, 16000, 190, 12); fx_save('env_fihr', 'odd', struct('fn', 'ok', 'seg', seg, 'fs', 16000, 'f0', 190, 'order', 12, 'LP', lp(:), 'E', e));
[lp, e] = env_fihrzp(seg, 16000, 190, 12); fx_save('env_fihrzp', 'odd', struct('fn', 'ok', 'seg', seg, 'fs', 16000, 'f0', 190, 'order', 12, 'LP', lp(:), 'E', e));
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
