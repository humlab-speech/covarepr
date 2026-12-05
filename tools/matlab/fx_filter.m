s = fx_signals();
r = [1 -1.8 0.9];
c = {'preemph', [1 -0.97], 1, s.speech; 'leaky', 1, [1 -0.99], s.speech; ...
     'meanbased', blackman(201), 201, s.speech; 'resonmat', [1 0 0], r, s.mat; 'a0', [2 1], [4 1 0.5], s.noise; ...
     'gain', 3, 1, s.noise};
for i = 1:size(c,1)
    fx_save('filter', ['filter_' c{i,1}], struct('fn', 'filter', 'b', c{i,2}, 'a', c{i,3}, 'x', c{i,4}, ...
        'y', filter(c{i,2}, c{i,3}, c{i,4})));
end
[b, a] = butter(4, 0.1);
c = {'butter', b, a, s.speech; 'buttermat', b, a, s.mat; 'reson', [1 0 0], r, s.speech; ...
     'hannmat', hann(21), 1, s.mat; 'minlen', b, a, s.speech(1:13); 'gain', 2, 1, s.noise(1:10)};
for i = 1:size(c,1)
    fx_save('filter', ['filtfilt_' c{i,1}], struct('fn', 'filtfilt', 'b', c{i,2}, 'a', c{i,3}, 'x', c{i,4}, ...
        'y', filtfilt(c{i,2}, c{i,3}, c{i,4})));
end
nanx = s.speech(1:200); nanx([20 21 90]) = NaN;
sig = {'speech', s.speech; 'mat', s.mat; 'nan', nanx; 'tiny', [3;1;2]};
for i = 1:size(sig,1)
    for n = [1 5 11 12 13]
        fx_save('filter', sprintf('medfilt_%s_%d', sig{i,1}, n), struct('fn', 'medfilt1', 'x', sig{i,2}, 'n', n, ...
            'y', medfilt1(sig{i,2}, n)));
    end
end
sig = {'speech', s.speech(1:300); 'short', s.speech(1:8); 'nan', nanx};
for i = 1:size(sig,1)
    for n = [1 5 6 15 1000]
        fx_save('filter', sprintf('smooth_%s_%d', sig{i,1}, n), struct('fn', 'smooth', 'x', sig{i,2}, 'n', n, ...
            'y', smooth(sig{i,2}, n)));
    end
end
gaps = {'edge', [NaN; s.speech(1:9); NaN]; 'mostly', [NaN; NaN; 1; NaN; NaN; NaN; 2; NaN]; 'all', NaN(6,1)};
for i = 1:size(gaps,1)
    for n = [2 3 5 7]
        fx_save('filter', sprintf('smooth_%s_%d', gaps{i,1}, n), struct('fn', 'smooth', 'x', gaps{i,2}, 'n', n, ...
            'y', smooth(gaps{i,2}, n)));
    end
end
% ill-conditioned recursion: only an operation-for-operation match reproduces this
[n, Wn] = ellipord(480/22050, 500/22050, 3, 60); [b, a] = ellip(n, 3, 60, Wn, 'high');
fx_save('filter', 'exact_illconditioned', struct('fn', 'exact', 'b', b, 'a', a, 'x', s.speech, 'y', filter(b, a, s.speech)));
