s = fx_signals();
x = s.speech;
for n = [512 4096 16000 44100 1021]
    fx_save('fft', sprintf('fft_%d', n), struct('fn', 'fft', 'x', x, 'n', n, 'y', fft(x, n)));
end
z = complex(s.noise(1:300), s.noise(301:600));
for n = [100 300 1000]
    fx_save('fft', sprintf('cfft_%d', n), struct('fn', 'cfft', 'x', z, 'n', n, 'y', fft(z, n)));
end
for n = [1 8 9 256 257]
    z = complex(s.noise(1:n), s.noise(1001:1000+n));
    fx_save('fft', sprintf('ifft_%d', n), struct('fn', 'ifft', 'x', z, 'y', ifft(z), 'sym', ifft(z, 'symmetric')));
end
a = x(1:400); b = x(501:737);
c = {'auto', a, a, -1, 0; 'cross', a, b, -1, 0; 'crossrev', b, a, -1, 0; 'lag', a, b, 20, 0; ...
     'biglag', b, b, 300, 0; 'coeff', a, a, -1, 1; 'coefflag', a, flipud(a), 20, 1; 'zeros', zeros(50,1), zeros(50,1), -1, 1};
for i = 1:size(c,1)
    args = {c{i,2}, c{i,3}};
    if c{i,4} >= 0, args{end+1} = c{i,4}; end
    if c{i,5}, args{end+1} = 'coeff'; end
    fx_save('fft', ['xcorr_' c{i,1}], struct('fn', 'xcorr', 'x', c{i,2}, 'y', c{i,3}, 'maxlag', c{i,4}, ...
        'coeff', c{i,5}, 'r', xcorr(args{:})));
end
