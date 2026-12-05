% Median of 5 tic/toc (after one warm-up) per pipeline stage, arguments as in
% COVAREP_feature_formant_extraction_perfile.m
here = fileparts(mfilename('fullpath')); warning('off', 'all');
fid = fopen(fullfile(here, 'reports', 'baseline.csv'), 'w'); fprintf(fid, 'function,file,seconds,error\n');
sdir = getenv('CVP_SAMPLES');
if isempty(sdir), sdir = '/Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/library/superassp/samples'; end
files = {'a1', fullfile(sdir,'sustained','a1.wav'); 'arctic_a0007', 'howtos/arctic_a0007.wav'};
for k = 1:size(files,1)
    [x, fs] = audioread(files{k,2}); x = x(:,1); x = polarity_reskew(x, fs) * x;
    [f0, vuv, ~, t] = pitch_srh(x, fs, 50, 500, 10); f0(f0 <= 50) = 50;
    F0med = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
    GCI = round(gci_sedreams(x, fs, F0med, 1) * fs); GCI(GCI < 1 | ~isfinite(GCI)) = [];
    V = interp1(round(t*fs), vuv, 1:length(x)); V(isnan(V)) = 0; GCI(V(GCI) < .5) = []; GCI = unique(GCI);
    [g, gd] = iaif_gci(x, fs, GCI/fs, 2*round(fs/2000)+4, 2*round(fs/4000), 0.99, 1);
    res = lpcresidual(x, 0.025*fs, 0.005*fs, fs/1000+2);
    opt = sin_analysis(); opt.fharmonic = true; opt.use_ls = false; opt.dftlen = 4096;
    opt.frames_keepspec = true; opt.debug = 0;
    frames = sin_analysis(x, fs, [t(:), f0(:)], opt);
    h = hmpd_analysis(); h.debug = 0; h.usemex = false; h.amp_enc_method = 2; h.amp_log = true;
    h.pdd_log = true; h.pdm_log = true; h.amp_order = 39; h.pdd_order = 12; h.pdm_order = 24;
    orders = round(0.5*fs ./ [frames.f0]);
    stages = {'pitch_srh', @() pitch_srh(x, fs, 50, 500, 10), 3
        'gci_sedreams', @() gci_sedreams(x, fs, F0med, 1), 1
        'iaif_gci', @() iaif_gci(x, fs, GCI/fs, 2*round(fs/2000)+4, 2*round(fs/4000), 0.99, 1), 2
        'get_vq_params', @() get_vq_params(g, gd, fs, GCI/fs), 5
        'mdq', @() mdq(res, fs, GCI/fs), 1
        'peakslope', @() peakslope(x, fs), 1
        'sin_analysis', @() sin_analysis(x, fs, [t(:), f0(:)], opt), 1
        'rd_msp', @() rd_msp(frames, fs), 1
        'env_te', @() te_all(frames, orders), 1
        'hmpd_analysis_features', @() hmpd_analysis_features(frames, fs, h), 4
        'VAD_Drugman', @() VAD_Drugman(x, fs, false), 1
        'formant_CGDZP', @() formant_CGDZP(x, fs, 30, 10), 1
        'detect_creaky_voice', @() detect_creaky_voice(x, fs), 1};
    for s = 1:size(stages,1)
        msg = ''; sec = NaN;
        try
            out = cell(1, stages{s,3}); [out{:}] = stages{s,2}();
            el = zeros(1,5);
            for r = 1:5, t0 = tic; [out{:}] = stages{s,2}(); el(r) = toc(t0); end  % progressbar calls tic itself
            sec = median(el);
        catch err
            msg = regexprep(err.message, '[,\r\n]+', ' ');
        end
        fprintf(fid, '%s,%s,%.6f,%s\n', stages{s,1}, files{k,1}, sec, msg);
        fprintf('%s %s %.4f %s\n', stages{s,1}, files{k,1}, sec, msg);
    end
end
fclose(fid);

function n = te_all(frames, orders)
spec = hspec2spec(vertcat(frames.S));
n = 0;
for u = unique(orders)
    e = env_te(spec(orders == u, :), u);
    n = n + numel(e);
end
end
