s.v = [1; NaN; Inf; -Inf; pi];
s.m = magic(3);
s.z = [1+2i; 3-4i];
s.s = 'high';
s.e = zeros(0, 1);
fx_save('selftest', 'basic', s);
