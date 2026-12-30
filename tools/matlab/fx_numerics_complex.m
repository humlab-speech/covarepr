% angle, exp(1i*t) polar, sqrt(complex), erfc: edge values plus random, <= 30 each (committed, about 4 KB).
% Case tests/fixtures/numerics/numerics_complex; checked by tests/testthat/test-numerics-complex.R.
here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..', '..', 'tests', 'fixtures');
rng(21);
e_re = [0 0 0 0 -1 -1 -4 -4 1 1 0 0 Inf -Inf Inf NaN 1 2.5 -2.5 1e-300];
e_im = [0 -0 1 -1 0 -0 0 -0 0 -0 5 -5 Inf 1 1 1 NaN 0 -0 -1e-300];
az = complex([e_re randn(1,10)*3], [e_im randn(1,10)*3]).';
s.arg_z = az; s.arg_y = angle(az);
t = [0 -0 pi pi/2 1e5 -1e5 1e-300 7 -7 100 randn(1,18)*10 Inf NaN].'; r = [ones(10,1); 1.7*ones(10,1); rand(10,1)*4];
s.pol_r = r; s.pol_t = t; s.pol_y = r .* exp(1i*t);
sre = [-4 -4 0 0 0 0 4 4 -1 1e305 -1e305 1e308 1.7e308 -1.7e308 1e-300 -1e-300 2 -2 0.5 1e300].';
sim = [0 -0 0 -0 4 -4 0 -0 1e-5 1e305 -1e305 1e308 1.7e308 -1.7e308 1e-300 -1e-300 1 -1 -2 1e301].';
sq = [complex(sre, sim); complex(randn(10,1)*3, randn(10,1)*3)];
s.sq_z = sq; s.sq_y = sqrt(sq);
ex = [0 -0 1 -1 0.5 -0.5 6 -6 27 -27 26 1e-300 1e300 -1e300 Inf -Inf NaN rand(1,13)*12-6].';
s.erfc_x = ex; s.erfc_y = erfc(ex);
fx_save('numerics', 'numerics_complex', s, root);
disp(sq(1:4).'); disp(s.sq_y(1:4).'); disp('fx_numerics_complex done');
