% sin_analysis and sin_synthesis_ola (plan M4.5). Frames are packed: sins columns concatenated with a count vector.
s = fx_signals(); fs = 16000; wav = s.speech(:);
tt = (0.03:0.01:0.2)'; f0s = [tt, 120 + 25*sin(tt*30)];
edge = [(0:0.02:0.05)'; (0.18:0.02:0.25)']; f0e = [edge, 130 + 0*edge];
cs = {'ls', struct(), f0s; 'ls_quasi', struct('fquasiharm', true), f0s; 'peaks_h', struct('use_ls', false), f0s; 'peaks_qh', struct('use_ls', false, 'fquasiharm', true), f0s; ...
      'peaks_nonh', struct('use_ls', false, 'fharmonic', false, 'win_durf0sync', false), f0s; 'peaks_nonh_t', struct('use_ls', false, 'fharmonic', false, 'win_durf0sync', false, 'win_dur', 0.025), tt; ...
      'keep_edge', struct('win_dropoutside', false), f0e; 'drop_edge', struct(), f0e; 'adapt', struct('fadapted', true), f0s; ...
      'resyn', struct('resyn', true), f0s; 'resyn_peaks', struct('resyn', true, 'use_ls', false), f0s; 'dft', struct('use_ls', false, 'dftlen', 2048, 'frames_keepspec', true), f0s; ...
      'hamming', struct('win_fn', @hamming, 'normstr', 'max(win)', 'use_ls', false), f0s};
for i = 1:size(cs, 1)
    opt = sin_analysis(); opt.debug = 0;
    for f = fieldnames(cs{i,2})', opt.(f{1}) = cs{i,2}.(f{1}); end
    try
        [frames, syn] = sin_analysis(wav, fs, cs{i,3}, opt);
    catch e, fprintf('%s: %s\n', cs{i,1}, e.message); continue, end
    nf = numel(frames); sv = struct('fn', 'ok', 'nf', nf, 'fs', fs, 'f0s', cs{i,3}, 'wav', wav);
    sv.t = [frames.t]'; sv.winlen = [frames.winlen]'; sv.dftlen = [frames.dftlen]';
    sv.ncols = arrayfun(@(f) size(f.sins, 2), frames)'; sv.sins = [frames.sins];
    if isfield(frames, 'f0'), sv.f0 = [frames.f0]'; end
    if isfield(frames, 'RCN'), sv.RCN = [frames.RCN]'; end
    if isfield(frames, 'SNR'), sv.SNR = [frames.SNR]'; end
    if ~isempty(syn), sv.syn = syn; end
    if isfield(frames, 'S'), sv.S = cell2mat(arrayfun(@(f) f.S(:).', frames, 'UniformOutput', false)'); end
    sv.cfg = i;
    fx_save('sin_analysis', cs{i,1}, sv);
    if any(strcmp(cs{i,1}, {'ls', 'peaks_h', 'keep_edge'}))
        for dc = [1 0]
            try
                so = sin_synthesis_ola(frames, length(wav), fs, struct('win_fn', @hanning, 'syn_dc', logical(dc), 'debug', 0));
                fx_save('sin_synthesis_ola', sprintf('%s_dc%d', cs{i,1}, dc), struct('fn', 'ok', 'src', cs{i,1}, 'syn_dc', dc, 'wavlen', length(wav), 'fs', fs, 'syn', so(:)));
            catch e
                fx_save('sin_synthesis_ola', sprintf('%s_dc%d', cs{i,1}, dc), struct('fn', 'error', 'message', e.message, 'src', cs{i,1}, 'syn_dc', dc, 'wavlen', length(wav), 'fs', fs));
            end
        end
    end
end
