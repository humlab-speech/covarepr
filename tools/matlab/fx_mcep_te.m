% mcep_te chain fixture (plan 2026-12-30 coverage expansion, Task 6).
% Input half spectra and f0 values -> hspec2spec -> env_te per unique TE order ->
% hspec2fwcep of the conjugated envelope, exactly as COVAREP_feature_extraction.m.
here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', 'tests', 'fixtures');
fs = 16000; dftlen = 1024; half = dftlen / 2 + 1; order = 12;
f0 = [110; 140; 170; 110; 140; 170];
M = numel(f0);
k = (0:half-1)';
S = zeros(M, half);
for i = 1:M
    mag = 1 ./ (1 + (k / (15 + 3 * i)).^2) + 0.02;
    ph = 0.07 * k * i;
    S(i, :) = (mag .* exp(1i * ph)).';
end
spec = hspec2spec(S);
te = round(0.5 * fs ./ f0);
E = zeros(M, half);
MCEP = zeros(M, order + 1);
for o = unique(te)'
    idx = te == o;
    E(idx, :) = env_te(spec(idx, :), o);
    MCEP(idx, :) = hspec2fwcep(conj(E(idx, :))', fs, order)';
end
s = struct('fn', 'ok', 'S', S, 'f0', f0, 'fs', fs, 'order', order, 'te_order', te, 'E', E, 'mcep', MCEP);
fx_save('mcep_te', 'std', s, root);
disp('fx_mcep_te done');
