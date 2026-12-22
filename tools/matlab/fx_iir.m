% Exactly the filter designs used in COVAREP, over a range of sampling rates
s = fx_signals();
for fs = [8000 11025 16000 22050 32000 44100 48000 50000 96000]
    % name, kind, order function, Wp, Ws, Rp, Rs, type ('' | 'high')
    d = {'sedreams', 'ellip', 50/(fs/2), 30/(fs/2), 3, 60, 'high'     % gci_sedreams.m
         'polarity', 'ellip', 480/(fs/2), 500/(fs/2), 3, 60, 'high'   % polarity_reskew.m
         'ccep', 'ellip', 4000/(fs/2), 4100/(fs/2), 3, 60, ''         % complex_cepstrum.m
         'ishi', 'butter', [100 1500]/(fs/2), [50 3000]/(fs/2), 3, 40, ''   % ishi_creak_detection.m
         'mbs', 'butter', 70/(fs/2), 10/(fs/2), 0.5, 40, 'high'};     % get_MBS.m
    for i = 1:size(d,1)
        id = sprintf('%s_%d', d{i,1}, fs);
        if any([d{i,3} d{i,4}] >= 1), continue; end
        if strcmp(d{i,2}, 'ellip'), [n, Wn] = ellipord(d{i,3}, d{i,4}, d{i,5}, d{i,6});
        else, [n, Wn] = buttord(d{i,3}, d{i,4}, d{i,5}, d{i,6}); end
        n = real(n); extra = {}; if ~isempty(d{i,7}), extra = d(i,7); end
        if strcmp(d{i,2}, 'ellip'), [b, a] = ellip(n, d{i,5}, d{i,6}, Wn, extra{:});
        else, [b, a] = butter(n, Wn, extra{:}); end
        fx_save('iir', id, struct('kind', d{i,2}, 'Wp', d{i,3}, 'Ws', d{i,4}, 'Rp', d{i,5}, 'Rs', d{i,6}, ...
            'high', ~isempty(d{i,7}), 'order', true, 'n', n, 'Wn', Wn, 'b', b, 'a', a, 'zi', initial_state(b, a), 'x', s.speech, 'y', filtfilt(b, a, s.speech), ...
            'x2', s.noise, 'y2', filtfilt(b, a, s.noise)));
    end
    for hp = [20 50 100 300]    % hmpd_analysis_harmonic.m
        Wn = 2*hp/fs; [b, a] = ellip(6, .5, 60, Wn, 'high');
        fx_save('iir', sprintf('hmpd%d_%d', hp, fs), struct('kind', 'ellip', 'Rp', .5, 'Rs', 60, 'high', true, ...
            'order', false, 'n', 6, 'Wn', Wn, 'b', b, 'a', a, 'zi', initial_state(b, a), ...
            'x', s.speech, 'y', filtfilt(b, a, s.speech), 'x2', s.noise, 'y2', filtfilt(b, a, s.noise)));
    end
end

function zi = initial_state(b, a)
% the system filtfilt.m solves (sparse), so that the solution is MATLAB's to the last bit
b = b(:).' / a(1); a = a(:).' / a(1); M = numel(b);
rows = [1:M-1, 2:M-1, 1:M-2]; cols = [ones(1,M-1), 2:M-1, 2:M-1];
zi = sparse(rows, cols, [1+a(2), a(3:M), ones(1,M-2), -ones(1,M-2)]) \ (b(2:M) - b(1)*a(2:M)).';
end
