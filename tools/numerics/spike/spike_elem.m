% Elementary functions in MATLAB R2025b (arm64): dump inputs and outputs for bit comparison in R
d = fullfile(getenv('NUMERICS_DIR'));
rng(42);
n = 2e6;
x = rand(n, 1) * 20 - 10;
xp = abs(x) + 1e-3;
put = @(name, v) fput(fullfile(d, [name '.bin']), v);
put('x', x); put('xp', xp);
put('cos', cos(x)); put('sin', sin(x)); put('exp', exp(x)); put('log', log(xp)); put('log10', log10(xp));
put('tan', tan(x)); put('tanh', tanh(x)); put('sqrt', sqrt(xp)); put('atan', atan(x));
put('pow', xp .^ 0.37); put('pow2', xp .^ 2); put('hypot', hypot(x, flipud(x)));
% scalar path (loop) on the first 1e5
m = 1e5; c1 = zeros(m, 1);
for k = 1:m, c1(k) = cos(x(k)); end
put('cos_scalar', c1);
% the window arguments MATLAB's hanning/hamming use
put('hanning401', hanning(401)); put('hamming1024', hamming(1024)); put('blackman801', blackman(801));
% reductions
put('sum', [sum(x); sum(xp); mean(x); mean(xp); norm(x); dot(x, xp); std(x); var(xp); median(x); prod(1 + x(1:1000) * 1e-3); cumsum(x(1)); max(abs(x))]);
cs = cumsum(x); put('cumsum_tail', cs(end - 9:end));
put('sum_blocks', arrayfun(@(k) sum(x(1:k)), [1 2 3 4 5 7 8 9 15 16 17 31 32 33 63 64 65 100 127 128 129 255 256 257 1000 4097 100000 2e6]'));
put('matmul', reshape(reshape(x(1:5000), 50, 100) * reshape(xp(1:5000), 100, 50), [], 1));
disp(version); disp('done');
function fput(f, v)
fid = fopen(f, 'w', 'ieee-le'); fwrite(fid, v, 'double'); fclose(fid);
end
