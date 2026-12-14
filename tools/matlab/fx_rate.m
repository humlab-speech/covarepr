function fx_rate()
% Core/high-rate sweep: 0.1 s of speech and vowel at every tabulated rate, through every
% procedure. Cases at 48/96 kHz are diagnostics (tier=full) until their bounds are decided.
warning('off', 'all');
here = fileparts(mfilename('fullpath'));
gate_dir = fullfile(here, 'gate');
addpath(gate_dir);
cleanup = onCleanup(@() rmpath(gate_dir));
core_root = fullfile(here, '..', '..', 'tests', 'fixtures');
full_root = fullfile(here, '..', '..', 'tests', 'fixtures-local', 'parity');
audio = fullfile(core_root, 'audio');
rates = [8000 11025 16000 22050 32000 44100 48000 96000];
signals = {'speech', 'arctic_a0007'; 'vowel', 'syn_vowel'};
starts = [1.0; 0.0];   % 1 s into the utterance is voiced; the vowel is voiced from 0
for si = 1:size(signals, 1)
    name = signals{si, 1};
    x0 = fx_read(fullfile(audio, signals{si, 2}, 'x.bin')); x0 = x0(:);
    fs0 = fx_read(fullfile(audio, signals{si, 2}, 'fs.bin'));
    st0 = round(starts(si) * fs0);
    x0 = x0(st0 + 1:end);
    for fs = rates
        tier = 'core'; root = core_root;
        % 8/11.025 kHz pass the current bounds; wider rates are diagnostic until approved
        if fs >= 16000, tier = 'full'; root = full_root; end
        id = sprintf('rate_%s_%d', name, fs);
        yfull = resample(x0, fs, fs0); yfull = yfull(:);
        n = round(0.1 * fs);
        y = yfull(1:min(end, n));
        y = repmat(y, ceil(n / numel(y)), 1); y = y(1:n);
        fx_save('inputs', id, struct('source', signals{si, 2}, 'start', st0, 'len', n, ...
            'x', y, 'fs', fs), core_root);
        fprintf('%s fs=%d\n', id, fs);
        run_cases(y, fs, id, name, root, tier);
        % chain needs at least two pitch frames; 0.1 s is not enough for the vowel
        cid = sprintf('rate_chain_%s_%d', name, fs);
        nc = round(0.25 * fs);
        yc = yfull(1:min(end, nc));
        yc = repmat(yc, ceil(nc / numel(yc)), 1); yc = yc(1:nc);
        fx_save('inputs', cid, struct('source', signals{si, 2}, 'start', st0, 'len', nc, ...
            'x', yc, 'fs', fs), core_root);
        run_chain(yc, fs, cid, name, root, tier);
    end
end
end

function run_cases(x, fs, input, signal, root, tier)
p_gl = 2 * round(fs / 4000);
p_vt = 2 * round(fs / 2000) + 4;
L = 0.025 * fs; shift = 0.005 * fs; order = fs / 1000 + 2;

% polarity_reskew
try
    s = struct('maxlp', 0, 'negate', 0, 'polarity', polarity_reskew(x, fs));
    save_ok('polarity_reskew', input, s, root, tier, input, signal, fs);
catch err
    save_err('polarity_reskew', input, err, root, tier, input, signal, fs);
end

% pitch_srh
try
    [f0, vuv, srh, t] = pitch_srh(x, fs, 50, 500, 10);
    s = struct('f0min', 50, 'f0max', 500, 'hop', 10, 'F0s', f0(:), ...
        'VUVDecisions', vuv(:), 'SRHVal', srh(:), 'time', t(:));
    save_ok('pitch_srh', input, s, root, tier, input, signal, fs);
catch err
    save_err('pitch_srh', input, err, root, tier, input, signal, fs);
end

% gci_sedreams; f0mean is median pitch when the frame is voiced
gci = [];
try
    [f0, vuv] = pitch_srh(x, fs, 50, 500, 10);
    f0(f0 <= 50) = 50;
    f0mean = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
    try
        lpc_gate_reset();
        [gci, mbs, res] = gci_sedreams(x, fs, f0mean, 1);
        sens_log = lpc_gate_get();
        s = struct('f0mean', f0mean, 'polarity', 1, 'maxlp', 0, 'failed', 0, ...
            'gci', gci(:), 'MeanBasedSignal', mbs(:), 'res', res(:), 'sens', sens_log);
    catch err
        fprintf('gci_sedreams %s: %s\n', input, strtok(err.message, newline));
        s = struct('f0mean', f0mean, 'polarity', 1, 'maxlp', 0, 'failed', 1);
        gci = [];
    end
    save_ok('gci_sedreams', input, s, root, tier, input, signal, fs);
catch err
    save_err('gci_sedreams', input, err, root, tier, input, signal, fs);
end

% iaif, 40 ms frame 50 ms in
try
    first = round(0.05 * fs) + 1; last = first + round(0.04 * fs) - 1;
    frame = x(first:last);
    lpc_gate_reset();
    [g, dg, a, ag, hp] = iaif(frame, fs, p_vt, p_gl, 0.99, 1);
    sens_log = lpc_gate_get();
    s = struct('first', first, 'frame', frame(:), 'p_vt', p_vt, 'p_gl', p_gl, ...
        'd', 0.99, 'hpfilt', 1, 'given', [], 'g', g(:), 'dg', dg(:), ...
        'a', a(:), 'ag', ag(:), 'hpfilter_out', hp(:), 'sens', max([0 sens_log]));
    save_ok('iaif', input, s, root, tier, input, signal, fs);
catch err
    save_err('iaif', input, err, root, tier, input, signal, fs);
end

% iaif_gci with the pipeline's GCIs
try
    if isempty(gci)
        [f0, vuv] = pitch_srh(x, fs, 50, 500, 10); f0(f0 <= 50) = 50;
        f0mean = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
        gci = gci_sedreams(x, fs, f0mean, 1);
    end
    n = round(gci(:) * fs); n = n(isfinite(n) & n >= 1);
    lpc_gate_reset();
    [g, gd, a, ag] = iaif_gci(x, fs, n / fs, p_vt, p_gl, 0.99, 1);
    sens_log = lpc_gate_get();
    [sens_frame, ~] = group_sens(sens_log, 4);
    s = struct('GCI', n(:) / fs, 'p_vt', p_vt, 'p_gl', p_gl, 'failed', 0, ...
        'g', g(:), 'gd', gd(:), 'a', a, 'ag', ag, 'sens', sens_frame, 'lpc_calls', numel(sens_log));
    save_ok('iaif_gci', input, s, root, tier, input, signal, fs);
catch err
    save_err('iaif_gci', input, err, root, tier, input, signal, fs);
end

% iaif_ola
try
    lpc_gate_reset();
    [g, gd, a, ag] = iaif_ola(x, fs);
    sens_log = lpc_gate_get();
    [sens_frame, ~] = group_sens(sens_log, 4);
    s = struct('kind', 0, 'winLen', round(25 / 1000 * fs), ...
        'winShift', round(5 / 1000 * fs), 'p_vt', p_vt, 'p_gl', p_gl, ...
        'g', g(:), 'gd', gd(:), 'a', a, 'ag', ag, 'sens', sens_frame, 'lpc_calls', numel(sens_log));
    save_ok('iaif_ola', input, s, root, tier, input, signal, fs);
catch err
    save_err('iaif_ola', input, err, root, tier, input, signal, fs);
end

% lpcresidual
try
    lpc_gate_reset();
    [res, coeff] = lpcresidual(x, L, shift, order);
    sens_log = lpc_gate_get();
    s = struct('L', L, 'shift', shift, 'order', order, 'res', res(:), 'LPCcoeff', coeff, 'sens', sens_log);
    save_ok('lpcresidual', input, s, root, tier, input, signal, fs);
catch err
    save_err('lpcresidual', input, err, root, tier, input, signal, fs);
end

% maxlpresidual
try
    morder = round(fs / 1000) + 2;
    lpc_gate_reset();
    mres = maxlpresidual(x, fs, morder);
    sens_log = lpc_gate_get();
    [sens_frame, ~] = group_sens(sens_log, 4);
    s = struct('order', morder, 'res', mres(:), 'sens', sens_frame, 'lpc_calls', numel(sens_log));
    save_ok('maxlpresidual', input, s, root, tier, input, signal, fs);
catch err
    save_err('maxlpresidual', input, err, root, tier, input, signal, fs);
end
end

function run_chain(x, fs, input, signal, root, tier)
p_gl = 2 * round(fs / 4000);
p_vt = 2 * round(fs / 2000) + 4;
try
    pol = polarity_reskew(x, fs); xx = pol * x;
    [f0, vuv, srh, t] = pitch_srh(xx, fs, 50, 500, 10);
    f0(f0 <= 50) = 50;
    F0med = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
    lpc_gate_reset();
    raw = gci_sedreams(xx, fs, F0med, 1);
    sens_raw = lpc_gate_get();
    n = round(raw * fs); n = n(n >= 1 & isfinite(n));
    V = interp1(round(t * fs), vuv, 1:length(x)); V(isnan(V)) = 0;
    n(n > numel(V)) = []; n(V(n) < 0.5) = []; n = unique(n);
    lpc_gate_reset();
    [g, gd] = iaif_gci(xx, fs, n / fs, p_vt, p_gl, 0.99, 1);
    sens_gci_log = lpc_gate_get();
    [sens_gci, ~] = group_sens(sens_gci_log, 4);
    lpc_gate_reset();
    res = lpcresidual(xx, 0.025 * fs, 0.005 * fs, fs / 1000 + 2);
    sens_res = lpc_gate_get();
    s = struct('polarity', pol, 'F0', f0(:), 'VUV', vuv(:), 'SRH', srh(:), ...
        'F0med', F0med, 'gci_raw', raw(:), 'GCI', n(:), 'p_vt', p_vt, 'p_gl', p_gl, ...
        'g', g(:), 'gd', gd(:), 'res', res(:), 'sens_raw', sens_raw, ...
        'sens_gci', sens_gci, 'sens_res', sens_res);
    save_ok('chain', input, s, root, tier, input, signal, fs, 0.25);
catch err
    save_err('chain', input, err, root, tier, input, signal, fs, 0.25);
end
end

function save_ok(group, caseid, s, root, tier, input, signal, fs, len_s)
if nargin < 9, len_s = 0.1; end
if strcmp(tier, 'core')
    for n = fieldnames(s)'
        if strncmp(n{1}, 'sens', 4) || strcmp(n{1}, 'lpc_calls')
            s = rmfield(s, n{1});
        end
    end
end
s.fn = 'ok'; s.id = input;
fx_save(group, caseid, s, root, fx_meta(group, caseid, tier, input, signal, fs, len_s));
end

function save_err(group, caseid, err, root, tier, input, signal, fs, len_s)
if nargin < 9, len_s = 0.1; end
s.id = input;
fprintf('%s %s: %s\n', group, caseid, strtok(err.message, newline));
s = struct('fn', 'error', 'message', err.message, 'id', s.id);
fx_save(group, caseid, s, root, fx_meta(group, caseid, tier, input, signal, fs, len_s));
end
