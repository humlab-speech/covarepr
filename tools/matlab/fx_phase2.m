% Generates every phase 2 fixture group; reports all failures at the end
groups = {'fx_linspace', 'fx_lpc_frames', 'fx_lpcresidual', 'fx_maxlpresidual', 'fx_polarity_reskew', ...
    'fx_pitch_srh', 'fx_gci_sedreams', 'fx_iaif', 'fx_iaif_gci', 'fx_iaif_ola', 'fx_chain'};
bad = {};
for fx_i = 1:numel(groups)
    fprintf('== %s\n', groups{fx_i});
    try
        run_one(groups{fx_i});
    catch err
        fprintf('FAILED %s: %s\n', groups{fx_i}, getReport(err)); bad{end+1} = groups{fx_i}; %#ok<SAGROW>
    end
end
assert(isempty(bad), 'failed: %s', strjoin(bad, ', '));

function run_one(name)
eval(name);
end
