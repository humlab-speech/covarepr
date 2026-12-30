% IAIF high-pass FIR taps at the tabulated rates. iaif.m calls firls(order, ...) with
% order = round(300/16000*fs) rounded up to even; at 22.05 kHz and above the Gram solve
% is too ill-conditioned to reproduce MATLAB's rounding, so the taps are recorded here.
rates = [8000 11025 16000 22050 32000 44100 48000 50000 96000];
for fs = rates
    order = round(300 / 16000 * fs);
    if mod(order, 2), order = order + 1; end
    h = firls(order, [0 40 70 fs / 2] / (fs / 2), [0 0 1 1], [1 1]);
    fx_save('iaif_hpf', sprintf('fs_%d', fs), struct('fs', fs, 'order', order, 'h', h(:)), ...
        [], struct('fs', fs));
end
fprintf('iaif_hpf done: %d rates\n', numel(rates));
