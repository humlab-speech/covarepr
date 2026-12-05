va = 'voiceactivity/private/';
nets = {'vad_mfcc', [va 'ANNSystem_MFCC.mat']; 'vad_sadjadi', [va 'ANNSystem_Sadjadi.mat']
        'vad_new', [va 'ANNSystem_New.mat']; 'creak', 'glottalsource/creaky_voice_detection/private/system_net_creak.mat'};
for i = 1:size(nets,1)
    s = load(nets{i,2});
    rng(3); X = 2*rand(s.net.inputs{1}.size, 100) - 1;
    fx_save('net', nets{i,1}, struct('X', X, 'Y', sim(s.net, X)));
end
