function t = fx_tier()
% Fixture tier used by generated cases. Core cases are committed and run by default; full cases
% live under tests/fixtures-local and run only with CVP_PARITY=full (or all).
t = 'core';
if strcmp(getenv('CVP_FULL'), '1') || strcmp(getenv('CVP_SVD'), '1')
    t = 'full';
end
end
