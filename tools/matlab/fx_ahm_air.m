% ahm_air_analysis2 (plan M4.7)
s = fx_signals(); fs = 16000; wav = s.speech(:);
tt = (0:0.025:0.25)'; f0in = [tt, 120 + 25*sin(tt*30)];
cs = {'final', struct('debug', 0); 'nofinal', struct('do_final_ahm_step', false); 'f0time', struct('use_f0time', true, 'do_final_ahm_step', false); ...
      'maxit4', struct('maxit', 4, 'do_final_ahm_step', false); 'nbat2', struct('nbat', 2, 'do_final_ahm_step', false); 'f0min', struct('f0min', 125, 'do_final_ahm_step', false)};
for i = 1:size(cs, 1)
    opt = ahm_air_analysis2(); opt.debug = 0;
    for f = fieldnames(cs{i,2})', opt.(f{1}) = cs{i,2}.(f{1}); end
    try
        [f0o, frames] = ahm_air_analysis2(wav, fs, f0in, opt);
    catch e, fprintf('%s: %s\n', cs{i,1}, e.message); continue, end
    sv = struct('fn', 'ok', 'fs', fs, 'wav', wav, 'f0in', f0in, 'f0sout', f0o, 'nf', numel(frames), 'cfg', i);
    sv.t = [frames.t]'; sv.winlen = [frames.winlen]'; sv.f0 = [frames.f0]';
    if isfield(frames, 'sins'), sv.sins = [frames.sins]; sv.ncols = arrayfun(@(f) size(f.sins, 2), frames)'; sv.final = 1;
    else, sv.sins = [frames.sin]; sv.ncols = arrayfun(@(f) size(f.sin, 2), frames)'; sv.H = [frames.H]'; sv.Hmax = [frames.Hmax]'; sv.RCN = [frames.RCN]'; sv.final = 0; end
    fx_save('ahm_air_analysis2', cs{i,1}, sv);
end
