d = fullfile(getenv('NUMERICS_DIR'), 'sizes');
ns = [2 3 5 7 8 12 16 17 30 64 100 127 128 256 400 441 512 1000 1021 1024 1500 2048 4096 4410 8192 16384 20000 32768 65536];
rng(7);
fid = fopen(fullfile(d, 'sizes.bin'), 'w', 'ieee-le');
for n = ns
    x = randn(n, 1); z = complex(randn(n, 1), randn(n, 1));
    Fx = fft(x); Fz = fft(z); Iz = ifft(z);
    fwrite(fid, n, 'double');
    for v = {x, real(z), imag(z), real(Fx), imag(Fx), real(Fz), imag(Fz), real(Iz), imag(Iz)}, fwrite(fid, v{1}, 'double'); end
end
fclose(fid); disp('done');
