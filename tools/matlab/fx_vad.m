% Voice activity family (plan M2): VAD_SRH, VAD_MFCC and the envelope helpers they use.
s = fx_signals();
fx_save('spec', 'hspec2spec_row', struct('fn', 'hspec2spec', 'nyq', 1, 'h', complex(s.noise(1:9), s.noise(10:18)).', 'S', hspec2spec(complex(s.noise(1:9), s.noise(10:18)).')));
fx_save('spec', 'hspec2spec_nonyq', struct('fn', 'hspec2spec', 'nyq', 0, 'h', complex(s.noise(1:9), s.noise(10:18)).', 'S', hspec2spec(complex(s.noise(1:9), s.noise(10:18)).', false)));
H = complex(reshape(s.noise(1:30), 3, 10), reshape(s.noise(31:60), 3, 10));
fx_save('spec', 'hspec2spec_mat', struct('fn', 'hspec2spec', 'nyq', 1, 'h', H, 'S', hspec2spec(H)));
for fs = [8000 16000 44100]
    av = abs(fft(s.speech(1:512))); C = av(1:257);
    for ord = [-1 12 30]
        if ord < 0, fc = hspec2fwcep(C, fs); else, fc = hspec2fwcep(C, fs, ord); end
        fx_save('spec', sprintf('hspec2fwcep_%d_%d', fs, ord), struct('fn', 'hspec2fwcep', 'fs', fs, 'order', ord, 'C', C, 'fwcep', fc));
    end
    fc = hspec2fwcep(C, fs, 24);
    for dl = [256 512 1024]
        fx_save('spec', sprintf('fwcep2hspec_%d_%d', fs, dl), struct('fn', 'fwcep2hspec', 'fs', fs, 'dftlen', dl, 'fwcep', fc, 'H', fwcep2hspec(fc, fs, dl)));
    end
end
v = {'wide', struct('f0min', 20, 'f0max', 500); 'narrow', struct('f0min', 50, 'f0max', 400)};
fx_each('vad_srh', v, @run_srh);
fx_each('vad_mfcc', {'std', struct()}, @run_mfcc);
fx_each('vad_feat', {'std', struct()}, @run_feat);
fx_each('vad_drugman', {'std', struct()}, @run_drugman);

function s = run_srh(c, p)
[v1, v2] = VAD_SRH(c.x', c.fs, p.f0min, p.f0max);
s = struct('SRHVal1', v1(:), 'SRHVal2', v2(:));
end
function s = run_mfcc(c, ~)
s = struct('MFCC', VAD_MFCC(c.x, c.fs));
end

function s = run_feat(c, ~)
[F, t] = VAD_Drugman_FeatureExtraction(c.x, c.fs);
s = struct('MatFeat', F, 't', t(:));
end
function s = run_drugman(c, ~)
[fin, m, sj, nw, t] = VAD_Drugman(c.x, c.fs);
s = struct('Final', fin(:), 'MFCC', m(:), 'Sadjadi', sj(:), 'New', nw(:), 't', t(:));
end
