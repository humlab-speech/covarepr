rng(5); N = 20000;
z = complex(randn(N,1)*3, randn(N,1)*3);
z(1:2000) = complex(randn(2000,1)*3, 0); z(2001:3000) = complex(randn(1000,1), -0); z(3001:4000)=complex(0, randn(1000,1));
x = rand(N,1)*12-6; th = rand(N,1)*12-6;
q = sqrt(z); a = angle(z); e = erfc(x); p = exp(1i*th); r = 1.7 * exp(1i*th);
fid = fopen('/private/tmp/claude-501/s/738850482226/scratchpad/mlcx2.bin','w');
fwrite(fid, [real(z); imag(z); real(q); imag(q); a; x; e; th; real(p); imag(p)], 'double'); fclose(fid);
% special angle values
sp = [0 -0 Inf -Inf NaN 1 -1];
A = zeros(numel(sp), numel(sp));
for i=1:numel(sp), for j=1:numel(sp), A(i,j) = angle(complex(sp(i), sp(j))); end, end
disp(A); disp('probe done');
