% Export the four COVAREP networks (32 tansig -> 1 logsig, no processing functions)
root = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'inst', 'extdata');
va = 'voiceactivity/private/'; cr = 'glottalsource/creaky_voice_detection/private/';
nets = {'vad_mfcc', [va 'ANNSystem_MFCC.mat'], [va 'Minis_MFCC.mat'], [va 'Maxis_MFCC.mat']
        'vad_sadjadi', [va 'ANNSystem_Sadjadi.mat'], [va 'Minis_Sadjadi.mat'], [va 'Maxis_Sadjadi.mat']
        'vad_new', [va 'ANNSystem_New.mat'], [va 'Minis_New.mat'], [va 'Maxis_New.mat']
        'creak', [cr 'system_net_creak.mat'], [cr 'minis_creak.mat'], [cr 'maxis_creak.mat']};
for i = 1:size(nets,1)
    s = load(nets{i,2}); net = s.net; mi = load(nets{i,3}); ma = load(nets{i,4});
    assert(net.numLayers == 2 && net.layers{1}.size == 32 && net.layers{2}.size == 1);
    assert(strcmp(net.layers{1}.transferFcn, 'tansig') && strcmp(net.layers{2}.transferFcn, 'logsig'));
    assert(isempty(net.inputs{1}.processFcns) && isempty(net.outputs{2}.processFcns));
    fx_save('nets', nets{i,1}, struct('IW', net.IW{1,1}, 'LW', net.LW{2,1}, 'b1', net.b{1}, ...
        'b2', net.b{2}, 'minis', mi.Minis, 'maxis', ma.Maxis), root);
end
