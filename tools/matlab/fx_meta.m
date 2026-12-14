function m = fx_meta(group, caseid, tier, input, signal, fs, len_s)
% Manifest metadata for one fixture case. Scalars only, so R can read them without guessing how
% jsonlite flattens nested structs.
if nargin < 3 || isempty(tier), tier = fx_tier(); end
if nargin < 4, input = ''; end
if nargin < 5, signal = ''; end
if nargin < 6, fs = NaN; end
if nargin < 7, len_s = NaN; end
m = struct('case', caseid, 'group', group, 'tier', tier, 'input', input, ...
    'signal', signal, 'fs', fs, 'len_s', len_s);
end
