function [out, count] = group_sens(sens, block)
% Collapse every `block` LPC calls (one analysis frame) to its worst sensitivity.
if isempty(sens), out = []; count = []; return; end
n = floor(numel(sens) / block);
if n == 0, out = max(sens); count = 1; return; end
out = max(reshape(sens(1:n*block), block, n), [], 1);
count = n;
end
