% phase_rpspd (plan M3.8). rand draws are recorded for replay.
global CVP_LOG_U
fs = 16000;
f0s = [110 118 126 140]; Hs = [20 18 22 19]; nf = 4;
sv = struct('fn', 'ok', 'fs', fs, 'nf', nf, 't', (0:nf-1)'*0.01, 'f0', f0s');
for n = 1:nf
    fk = [0 f0s(n)*(1:Hs(n))]; k = 0:Hs(n);
    sins = [fk; [1.5, 1./(1 + (fk(2:end)/1200).^2)]; wrap_(0.3*k + 0.05*k.^2 + 0.7*n)];
    sv.(sprintf('sins%d', n)) = sins;
    frames(n).t = (n-1)*0.01; frames(n).f0 = f0s(n); frames(n).sins = sins; %#ok<SAGROW>
end
base = struct('pd_vtf_rm', true, 'dc_phase', 0, 'polarity_inv', false, 'pd_method', 1, 'harm2freq', false, 'dftlen', 1024, 'usemex', false, 'debug', 0);
cs = {'default', struct(); 'm0', struct('pd_method', 0); 'm2', struct('pd_method', 2); 'polinv', struct('polarity_inv', true); 'novtf', struct('pd_vtf_rm', false); ...
      'h2f', struct('harm2freq', true); 'h2f_m2', struct('harm2freq', true, 'pd_method', 2); 'nodc', struct('dc_phase', []); 'dft512', struct('dftlen', 512); 'dc1', struct('dc_phase', 1)};
addpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
for i = 1:size(cs, 1)
    opt = base; for f = fieldnames(cs{i,2})', opt.(f{1}) = cs{i,2}.(f{1}); end
    cvp_log_reset();
    try
        [PE, AE] = phase_rpspd(frames, fs, opt);
    catch e
        fprintf('%s: %s\n', cs{i,1}, e.message); continue
    end
    s2 = sv; s2.dftlen = opt.dftlen; s2.pd_vtf_rm = opt.pd_vtf_rm; s2.dc_phase = ifelse(isempty(opt.dc_phase), NaN, opt.dc_phase);
    s2.polarity_inv = opt.polarity_inv; s2.pd_method = opt.pd_method; s2.harm2freq = opt.harm2freq;
    s2.PE = PE; s2.AE = ifelse(isempty(AE), zeros(0, 1), AE); s2.u = CVP_LOG_U;
    fx_save('phase_rpspd', cs{i,1}, s2);
end
rmpath(fullfile(fileparts(mfilename('fullpath')), 'rnglog'));
function v = ifelse(c, a, b), if c, v = a; else, v = b; end, end
function p = wrap_(p), p = p - round(p/2/pi)*2*pi; end
