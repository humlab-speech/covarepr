% hspec2spec, hspec2fwcep, fwcep2hspec (task 12): 3 cases each, small, from speech-frame spectra
s = fx_signals();
hs = @(a, L, N) fft(s.speech(a:a+L-1) .* hann(L), N).';
mk = @(starts, L, N) cell2mat(arrayfun(@(a) {hs(a, L, N)}, starts(:)));
H = mk([1001 2001 3001], 400, 128); H = H(:, 1:65);           % half spectra (Nyquist bin included), one per row
Ho = mk([1001 2001 3001], 400, 127); Ho = Ho(:, 1:64);        % odd full length: no Nyquist bin
fx_save('hspec', 'hspec2spec_nyq', struct('fn', 'ok', 'hS', H, 'has_nyquist', 1, 'r', hspec2spec(H, 1)));
fx_save('hspec', 'hspec2spec_nonyq', struct('fn', 'ok', 'hS', Ho, 'has_nyquist', 0, 'r', hspec2spec(Ho, 0)));
fx_save('hspec', 'hspec2spec_one', struct('fn', 'ok', 'hS', H(1,:), 'has_nyquist', 1, 'r', hspec2spec(H(1,:))));
C = H.';
fx_save('hspec', 'hspec2fwcep_std', struct('fn', 'ok', 'C', C, 'fs', 16000, 'order', 24, 'r', hspec2fwcep(C, 16000, 24)));
fx_save('hspec', 'hspec2fwcep_fs8k', struct('fn', 'ok', 'C', C(:,2:3), 'fs', 8000, 'order', 12, 'r', hspec2fwcep(C(:,2:3), 8000, 12)));
fx_save('hspec', 'hspec2fwcep_one', struct('fn', 'ok', 'C', C(:,1), 'fs', 22050, 'order', 40, 'r', hspec2fwcep(C(:,1), 22050, 40)));
W = hspec2fwcep(C, 16000, 24);
fx_save('hspec', 'fwcep2hspec_std', struct('fn', 'ok', 'fwcep', W(:,1), 'fs', 16000, 'dftlen', 256, 'r', fwcep2hspec(W(:,1), 16000, 256)));
fx_save('hspec', 'fwcep2hspec_d512', struct('fn', 'ok', 'fwcep', W(:,2), 'fs', 8000, 'dftlen', 512, 'r', fwcep2hspec(W(:,2), 8000, 512)));
fx_save('hspec', 'fwcep2hspec_f44k', struct('fn', 'ok', 'fwcep', W(1:13,3), 'fs', 44100, 'dftlen', 128, 'r', fwcep2hspec(W(1:13,3), 44100, 128)));
