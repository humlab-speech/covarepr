s = fx_signals();
nanx = s.speech(1:300); nanx([20 50 51 200]) = NaN;
sig = {'noise', s.noise; 'speech', s.speech; 'plateau', [0;1;1;1;0;2;2;0;3;3;3;3;0;4;4;5;0;6;6]; ...
       'equal', [0;5;1;5;0;5;4;5;0;3;0]; 'rise', (1:10)'; 'const', ones(10,1); 'nan', nanx; ...
       'infs', [0;1;Inf;1;0;2;0;-Inf;0]; 'short', [1;2]; 'tri', [1;3;2]};
for i = 1:size(sig,1)
    x = sig{i,2};
    try
        [~, k] = findpeaks(x);
        fx_save('peaks', ['fp_' sig{i,1}], struct('fn', 'findpeaks', 'x', x, 'k', k));
    catch err
        fprintf('findpeaks %s: %s\n', sig{i,1}, err.message);
    end
    modes = {'plain', {}; 'quad', {'q'}; 'dist', {[], 7.5}; 'distq', {'q', 2}; 'mpd', {'minpeakdistance', 40}; 'valley', {'v'}};
    for m = 1:size(modes,1)
        [k, v] = v_findpeaks(x, modes{m,2}{:});
        a = modes{m,2}; mode = ''; w = -1;
        if numel(a) >= 1, mode = a{1}; end
        if numel(a) >= 2, w = a{2}; end
        fx_save('peaks', sprintf('vfp_%s_%s', sig{i,1}, modes{m,1}), struct('fn', 'v_findpeaks', 'x', x, ...
            'quad', any(mode=='q'), 'valleys', any(mode=='v'), 'w', w, 'k', k, 'v', v));
    end
end
