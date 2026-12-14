% hm_synthesis4 (plan M4.6): frames packed (t, f0, ncols, sins)
s = fx_signals(); fs = 16000; wav = s.speech(:); wavlen = length(wav);
tt = (0.03:0.01:0.2)'; f0s = [tt, 120 + 25*sin(tt*30)];
cfg = {'ls', struct(), 1; 'ls_nodc', struct(), 0; 'peaks', struct('use_ls', false), 1};
for i = 1:size(cfg, 1)
    opt = sin_analysis(); opt.debug = 0; for f = fieldnames(cfg{i,2})', opt.(f{1}) = cfg{i,2}.(f{1}); end
    frames = sin_analysis(wav, fs, f0s, opt);
    hopt = struct('syn_dc', logical(cfg{i,3}), 'debug', 0, 'usemex', 0);
    syn = hm_synthesis4(frames, wavlen, fs, hopt);
    sv = struct('fn', 'ok', 'nf', numel(frames), 'fs', fs, 'wavlen', wavlen, 'syn_dc', cfg{i,3}, 't', [frames.t]', 'f0', [frames.f0]', ...
        'ncols', arrayfun(@(f) size(f.sins, 2), frames)', 'sins', [frames.sins], 'syn', syn(:));
    fx_save('hm_synthesis4', cfg{i,1}, sv);
end
% a frame without parameters, no DC; and a short signal with frames beyond its end
opt = sin_analysis(); opt.debug = 0; frames = sin_analysis(wav, fs, f0s, opt);
frames(5).sins = zeros(5, 0);
syn = hm_synthesis4(frames, wavlen, fs, struct('syn_dc', false, 'debug', 0, 'usemex', 0));
fx_save('hm_synthesis4', 'emptyframe', struct('fn', 'ok', 'nf', numel(frames), 'fs', fs, 'wavlen', wavlen, 'syn_dc', 0, 't', [frames.t]', 'f0', [frames.f0]', ...
    'ncols', arrayfun(@(f) size(f.sins, 2), frames)', 'sins', [frames.sins], 'syn', syn(:)));
frames = sin_analysis(wav, fs, f0s, opt); fr = frames(1:8);
syn = hm_synthesis4(fr, 2500, fs, struct('syn_dc', true, 'debug', 0, 'usemex', 0));
fx_save('hm_synthesis4', 'short', struct('fn', 'ok', 'nf', numel(fr), 'fs', fs, 'wavlen', 2500, 'syn_dc', 1, 't', [fr.t]', 'f0', [fr.f0]', ...
    'ncols', arrayfun(@(f) size(f.sins, 2), fr)', 'sins', [fr.sins], 'syn', syn(:)));
