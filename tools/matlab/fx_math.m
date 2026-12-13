s = fx_signals();
a = s.noise(1:7); b = s.speech(1:4);
fx_save('math', 'conv_basic', struct('fn', 'conv', 'a', a, 'b', b, 'y', conv(a, b)));
fx_save('math', 'conv_one', struct('fn', 'conv', 'a', 2, 'b', b, 'y', conv(2, b)));
u = {'ties', [3;1;2;3;1;1;5]; 'sorted', (1:6)'; 'nan', [2;NaN;1;2;NaN]; 'neg0', [0;-0;1]; 'noise', round(s.noise(1:60)*3)};
for i = 1:size(u,1)
    [c, ia] = unique(u{i,2});
    fx_save('math', ['unique_' u{i,1}], struct('fn', 'unique', 'x', u{i,2}, 'c', c, 'ia', ia));
end
for n = [0 1 2 3 255 256 257 1000 0.3 0.5 -9 1e6]
    fx_save('math', ['nextpow2_' strrep(strrep(num2str(n), '.', 'p'), '-', 'm')], struct('fn', 'nextpow2', 'n', n, 'y', nextpow2(n)));
end
r = s.noise(1:5);
fx_save('math', 'toeplitz', struct('fn', 'toeplitz', 'r', r, 'y', toeplitz(r)));
rt = [0.5+0.2i; 0.5-0.2i; -0.3; 0.9i; -0.9i];
fx_save('math', 'poly_conj', struct('fn', 'poly', 'r', rt, 'y', poly(rt)));
rt = [1.2+0.7i; 0.3; -2];
fx_save('math', 'poly_cplx', struct('fn', 'poly', 'r', rt, 'y', poly(rt)));
fx_save('math', 'poly_one', struct('fn', 'poly', 'r', 0.5, 'y', poly(0.5)));
x = s.noise(1:200); y = 0.7*x + 0.3*s.noise(201:400);
cc = corrcoef(x, y);
fx_save('math', 'corr_mixed', struct('fn', 'corrcoef', 'x', x, 'y', y, 'r', cc(1,2)));
cc = corrcoef(x, 2*x+1);
fx_save('math', 'corr_collinear', struct('fn', 'corrcoef', 'x', x, 'y', 2*x+1, 'r', cc(1,2)));
cc = corrcoef(x, -x);
fx_save('math', 'corr_anti', struct('fn', 'corrcoef', 'x', x, 'y', -x, 'r', cc(1,2)));
cc = corrcoef(x, ones(200,1));
fx_save('math', 'corr_const', struct('fn', 'corrcoef', 'x', x, 'y', ones(200,1), 'r', cc(1,2)));

% fzero
fz = {'cubic', @(x) x.^3-2*x-5, [2], []; 'cubic_br', @(x) x.^3-2*x-5, [2 3], []; 'cos', @cos, [1], []; 'cos_br', @cos, [0 3], [];
      'cos_neg', @cos, [-4], []; 'cos_zero0', @cos, [0], []; 'step', @(x) (x>=0.3)*2-1, [0 1], [];
      'nanf', @(x) x + 10 + log(double(x >= -5)), [0], []};
T0 = 1/110; Te = 0.6*T0; Ta = 0.03*T0;
fz(end+1,:) = {'lfb', @(e) 1 - exp(-e.*(T0-Te)) - e.*Ta, 1/(Ta+eps), [T0 Te Ta]};
T0 = 1/220; Te = 0.5*T0; Ta = 0.1*T0;
fz(end+1,:) = {'lfb2', @(e) 1 - exp(-e.*(T0-Te)) - e.*Ta, 1/(Ta+eps), [T0 Te Ta]};
for i = 1:size(fz,1)
    [x, fval, flag] = fzero(fz{i,2}, fz{i,3}, optimset('Display','off'));
    fx_save('math', ['fzero_' fz{i,1}], struct('fn', 'fzero', 'name', regexprep(fz{i,1}, '(_.*|2)$', ''), 'x0', fz{i,3}, ...
        'par', [fz{i,4} zeros(1, isempty(fz{i,4}))], 'x', x, 'fval', fval, 'flag', flag));
end
try, fzero(@(x) x.^2+1, [0 1]); catch, end

% spectrogram
cfg = {'blk256', blackman(256), 'x'; 'blk255', blackman(255), 'x'; 'hann128', hann(128), 'x'; 'blk64_short', blackman(64), 'short'};
nff = [512 1024 512 64];
for i = 1:size(cfg,1)
    w = cfg{i,2}; nw = numel(w); x = s.speech(1:2000); fs = 16000;
    if strcmp(cfg{i,3}, 'short'), x = s.speech(1:64); end
    nov = round(0.9*nw);
    [S, F, T] = spectrogram(x, w, nov, nff(i), fs);
    fx_save('math', ['spectrogram_' cfg{i,1}], struct('fn', 'spectrogram', 'x', x, 'w', w, 'nov', nov, 'nfft', nff(i), 'fs', fs, 'S', S, 'F', F, 'T', T));
end
[S, F, T] = spectrogram(s.speech(1:1000), hann(100), 50, 99, 8000);
fx_save('math', 'spectrogram_oddnfft', struct('fn', 'spectrogram', 'x', s.speech(1:1000), 'w', hann(100), 'nov', 50, 'nfft', 99, 'fs', 8000, 'S', S, 'F', F, 'T', T));
[S, F, T] = spectrogram(s.speech(1:1000), hann(100), 50, 64, 8000);
fx_save('math', 'spectrogram_wrap', struct('fn', 'spectrogram', 'x', s.speech(1:1000), 'w', hann(100), 'nov', 50, 'nfft', 64, 'fs', 8000, 'S', S, 'F', F, 'T', T));
