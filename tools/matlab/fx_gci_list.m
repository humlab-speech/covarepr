function gci = fx_gci_list(x, fs)
% GCIs (in samples) as COVAREP_feature_formant_extraction_perfile.m prepares them
x = x(:);
[f0, vuv, ~, t] = pitch_srh(x, fs, 50, 500, 10); f0(f0 <= 50) = 50;
F0med = median(f0(f0 > 50 & f0 < 500 & vuv == 1));
gci = round(gci_sedreams(x, fs, F0med, 1)*fs); gci(gci < 1 | ~isfinite(gci)) = [];
V = interp1(round(t*fs), vuv, 1:length(x)); V(isnan(V)) = 0; gci(V(gci) < .5) = []; gci = unique(gci);
end
