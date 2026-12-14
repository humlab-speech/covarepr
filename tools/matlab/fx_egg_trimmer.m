tmp = tempname; mkdir(tmp);
copyfile(fullfile(getenv('COVAREP_DIR'), 'glottalsource', 'egg', 'peakdet', 'private', 'trimmer.m'), tmp); addpath(tmp);
A = [1 2; 3 4; 3 4; 0 0]; B = [1 2; 3 4; 5 6]; C = [7 8; 7 9]; D = [0 0; 0 0];
S = {'dup', A; 'nodup', B; 'dupcol1', C; 'zeros', D};
for i = 1:4, fx_save('trimmer', S{i,1}, struct('fn', 'ok', 'x', S{i,2}, 'r', trimmer(S{i,2}))); end
rmpath(tmp);
