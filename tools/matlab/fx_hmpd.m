% hmpd_analysis_harmonic / _features / hmpd_analysis / hmpd_synthesis (plan M5.3). All rand draws are recorded.
global CVP_LOG_U
s = fx_signals(); fs = 16000; wav = s.speech(:);
tt = (0:0.01:0.25)'; f0s = [tt, 120 + 25*sin(tt*20)]; f0s(8:10,2) = 0;
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
base = hmpd_analysis(); base.debug = 0; base.sin.debug = 0; base.dftlen = 256; base.sin_nbat = 2;
cs = {'std', struct(), f0s; 'noadapt', struct('sin', 'noadapt'), f0s; 'cep', struct('amp_enc_method', 2, 'amp_log', true, 'amp_order', 24), f0s; ...
      'pdlog', struct('pdm_log', true, 'pdm_order', 40, 'pdd_log', true, 'pdd_order', 20), f0s; 'noamp', struct('amp_f0norm', false, 'pd_vtf_rm', false), f0s; 'srh', struct('f0min', 70, 'f0max', 300), []};
for i = 1:size(cs, 1)
    opt = base;
    for f = fieldnames(cs{i,2})'
        if strcmp(f{1}, 'sin'), opt.sin.fadapted = false; else, opt.(f{1}) = cs{i,2}.(f{1}); end
    end
    cvp_log_reset();
    try
        if isempty(cs{i,3}), [f0o, AE, PDM, PDD, o2] = hmpd_analysis(wav, fs, [], opt);
        else, [f0o, AE, PDM, PDD, o2] = hmpd_analysis(wav, fs, cs{i,3}, opt); end
    catch e, fprintf('%s: %s\n', cs{i,1}, e.message); continue, end
    sv = struct('fn', 'ok', 'fs', fs, 'wav', wav, 'f0in', ifempty(cs{i,3}), 'hasf0', ~isempty(cs{i,3}), 'cfg', i, 'f0s', f0o, 'AE', AE, 'PDM', PDM, 'PDD', PDD, 'u', CVP_LOG_U);
    fx_save('hmpd_analysis', cs{i,1}, sv);
    if any(strcmp(cs{i,1}, {'std', 'cep'}))
        for ru = [0 1]
            sopt = hmpd_synthesis(); sopt = struct('enc', o2, 'amp_minphasegain', 1, 'pd_gain', 1, 'rps_randunvoiced', logical(ru), 'pdv_corrthresh', 0.75, 'defdbamp', -300, 'usemex', false, 'debug', 0);
            cvp_log_reset();
            try
                syn = hmpd_synthesis(f0o, AE, PDM, PDD, fs, length(wav), sopt);
                fx_save('hmpd_synthesis', sprintf('%s_ru%d', cs{i,1}, ru), struct('fn', 'ok', 'fs', fs, 'wavlen', length(wav), 'src', cs{i,1}, 'f0s', f0o, 'AE', AE, 'PDM', PDM, 'PDD', PDD, 'ru', ru, 'syn', syn(:), 'u', CVP_LOG_U));
            catch e
                fprintf('syn %s: %s\n', cs{i,1}, e.message);
                fx_save('hmpd_synthesis', sprintf('%s_ru%d', cs{i,1}, ru), struct('fn', 'error', 'message', e.message, 'fs', fs, 'wavlen', length(wav), 'src', cs{i,1}, 'f0s', f0o, 'AE', AE, 'PDM', PDM, 'PDD', PDD, 'ru', ru));
            end
        end
    end
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
function v = ifempty(x), if isempty(x), v = zeros(0, 2); else, v = x; end, end
