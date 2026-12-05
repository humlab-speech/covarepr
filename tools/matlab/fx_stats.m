s = fx_signals();
nanx = s.speech(1:101); nanx(7) = NaN;
sig = {'noise', s.noise; 'speech', s.speech; 'odd', s.noise(1:101); 'even', s.noise(1:100); 'nan', nanx; 'one', 2.5};
for i = 1:size(sig,1)
    x = sig{i,2};
    fx_save('stats', ['basic_' sig{i,1}], struct('fn', 'basic', 'x', x, 'median', median(x), 'std', std(x), ...
        'skewness', skewness(x), 'mag2db', mag2db(abs(x))));
end
ph = {'fft', angle(fft(s.speech(1:512))); 'jumps', [0;pi;0;-pi;2*pi]; 'ramp', mod(linspace(0,60,400)'+pi, 2*pi)-pi; 'nan', [0;3;NaN;-3;3]};
for i = 1:size(ph,1)
    fx_save('stats', ['unwrap_' ph{i,1}], struct('fn', 'unwrap', 'x', ph{i,2}, 'y', unwrap(ph{i,2})));
end
w = {'noise', 10*s.noise; 'edges', [pi;-pi;3*pi;-3*pi;0;7]; 'pi', pi; 'm3pi', -3*pi; 'allhigh', [pi;3*pi]};
for i = 1:size(w,1)
    fx_save('stats', ['wrap_' w{i,1}], struct('fn', 'wrap', 'x', w{i,2}, 'y', wrap(w{i,2})));
end
x = (1:7)'; y = log10(abs(s.speech(101:107))+1e-3);
fx_save('stats', 'polyfit_line', struct('fn', 'polyfit', 'x', x, 'y', y, 'n', 1, 'p', polyfit(x, y, 1)));
x = (1:200)'; y = s.noise(1:200);
fx_save('stats', 'polyfit_cubic', struct('fn', 'polyfit', 'x', x, 'y', y, 'n', 3, 'p', polyfit(x, y, 3)));
f = [-100;0;700;8000];
fx_save('stats', 'frq2mel', struct('fn', 'frq2mel', 'x', f, 'y', frq2mel(f)));
for n = {'noise', s.noise; 'speech', s.speech; 'zeros', [1;0;-1;0;0;2;-2]; 'none', [1;2;3]}'
    fx_save('stats', ['zerocros_' n{1}], struct('fn', 'zerocros', 'x', n{2}, 't', zc(n{2})));
end

function t = zc(x)
% copy of the local zerocros(x,'b') in get_zero_x_rate.m
s = x>=0; k = s(2:end)-s(1:end-1); f = find(k~=0); s = x(f+1)-x(f); t = f - x(f)./s;
end
