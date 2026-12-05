function s = fx_signals()
% Standard inputs for primitive fixtures
root = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
x = audioread(fullfile(root, 'howtos', 'arctic_a0007.wav'));
rng(1); s.noise = randn(2000,1);
s.speech = x(8001:12000);
s.mat = reshape(s.speech(1:3000), 1000, 3);
end
