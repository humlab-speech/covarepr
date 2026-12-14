% drugmanunwrapping (plan M2). rand(1) draws of the Schur-Cohn degenerate branch are recorded (plan F4).
global CVP_LOG_U CVP_LOG_N
s = fx_signals();
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
cs = {'speech64', s.speech(1:64), []; 'speech200', s.speech(1001:1200), []; 'speech400', s.speech(2001:2400), []; 'hann101', s.speech(1:101).*hanning(101), 256;
      'noise50', s.noise(1:50), 64; 'noise120', s.noise(1:120), []; 'odd_nfft', s.speech(1:64), 129; 'row', s.speech(1:80)', []; 'big_nfft', s.speech(1:64), 512;
      'short_nfft', s.speech(1:64), 16; 'two', [1; 0.5], []; 'one', 2, []; 'pal', [1; 3; 5; 1], []; 'unit_zero', [1; 1], []; 'lead0', [0; 0; s.speech(1:30)], [];
      'zeros', zeros(8,1), []; 'trail0', [s.speech(1:30); 0; 0], []; 'minphase', filter(1, [1 -0.9], [1; zeros(39,1)]), []; 'maxphase', flipud(filter(1, [1 -0.9], [1; zeros(39,1)])), 128};
for i = 1:size(cs, 1)
    x = cs{i,2}; n = cs{i,3};
    cvp_log_reset();
    try
        if isempty(n), ph = drugmanunwrapping(x); else, ph = drugmanunwrapping(x, n); end
        out = struct('fn', 'ok', 'ph', ph(:));
    catch err
        out = struct('fn', 'error', 'message', err.message);
    end
    out.x = x; if isempty(n), n = 0; end, out.Nfft = n; out.u = CVP_LOG_U;
    fx_save('unwrap', cs{i,1}, out);
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
