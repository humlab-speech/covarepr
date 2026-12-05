% Internals of lpc.m on real frames, for the LPC bit-parity investigation
[x1, f1] = audioread('howtos/arctic_a0007.wav'); [x2, f2] = audioread('howtos/0011.arctic_bdl1.wav');
for order = [12 24 36 46]
    L = 401; if order > 30, x = x2; else, x = x1; end
    if order > 30, L = round(0.025*f2) + 1; end
    starts = round(linspace(1, numel(x) - L, 200));
    F = zeros(L, 200);
    for k = 1:200, F(:,k) = x(starts(k):starts(k)+L-1) .* hanning(L); end
    X = fft(F, 2^nextpow2(2*L-1)); R = ifft(abs(X).^2); R = R./L; R = R(1:order+1,:);
    [A, e] = lpc(F, order);
    [A2, e2] = levinson(R, order);
    fx_save('lpc_frames', sprintf('order%d', order), struct('F', F, 'p', order, 'r', R, 'a', A, 'e', e(:), ...
        'a_from_r', A2, 'e_from_r', e2(:)), fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'fixtures-local'));   % 4 MB, investigation only
end
% committed subset for the bit-exact Levinson test
for order = [12 46]
    s = load_local(order); k = 1:10:200;
    fx_save('levinson_frames', sprintf('order%d', order), struct('p', order, 'r', s.r(:,k), 'a', s.a(k,:), 'e', s.e(k)));
end
function s = load_local(order)
d = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests', 'fixtures-local', 'lpc_frames', sprintf('order%d', order));
get = @(n) fread_all(fullfile(d, [n '.bin']));
s.r = reshape(get('r'), order+1, []); s.a = reshape(get('a_from_r'), [], order+1); s.e = get('e_from_r');
end
function v = fread_all(f)
fid = fopen(f); v = fread(fid, inf, 'double'); fclose(fid);
end
