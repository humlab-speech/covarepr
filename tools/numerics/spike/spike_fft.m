% Stage-by-stage dump of lpc.m's autocorrelation: X = fft(F, m); P = abs(X).^2; R = ifft(P); and abs() alone
d = fullfile(getenv('NUMERICS_DIR'));
cases = struct('tag', {'o12', 'o46'}, 'L', {401, 801});
for c = cases
    fid = fopen(fullfile(d, c.tag, 'F.bin'), 'r', 'ieee-le'); F = fread(fid, [c.L 200], 'double'); fclose(fid);
    m = 2^nextpow2(2 * c.L - 1);
    X = fft(F, m);                      % matrix call, as lpc does
    A = abs(X);
    P = A .^ 2;
    R = ifft(P);
    isr = isreal(R);
    X1 = fft(F(:, 1), m);               % single-column call (different code path?)
    same_cols = isequal(X1, X(:, 1));
    Xr = fft(F, m, 1);
    R2 = ifft(P(:, 1));
    fprintf('%s m=%d isreal(R)=%d  single-column fft == matrix fft: %d  ifft single == matrix: %d\n', c.tag, m, isr, same_cols, isequal(R2, R(:, 1)));
    put = @(n, v) fput(fullfile(d, c.tag, [n '.bin']), v);
    put('mX_re', real(X)); put('mX_im', imag(X)); put('mA', A); put('mP', P); put('mR_re', real(R)); put('mR_im', imag(R));
    put('mXabs_from_xr', abs(complex(real(X), imag(X))));
end
disp(version); disp('done');
function fput(f, v)
fid = fopen(f, 'w', 'ieee-le'); fwrite(fid, v, 'double'); fclose(fid);
end
