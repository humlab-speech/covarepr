function [a,e]=lpc(x,N)
%LPC copy used during rate-fixture generation: same arithmetic as MATLAB's lpc,
% plus a log of the 1-ulp autocorrelation sensitivity for the condition gate.
% This file is only on the path inside fx_rate.m.

narginchk(1,2)
validateattributes(x,{'double'},{'nonempty','2d'},mfilename,'X',1);
if (min(size(x)) == 1)
    xCol = x(:);
else
    xCol = x;
end
[m,n] = size(xCol);
if nargin < 2
    N = m-1;
end
validateattributes(N,{'double'},{'nonnegative','<=',m,'scalar'},mfilename,'N',2);
X = fft(xCol,2^nextpow2(2*m-1));
R = ifft(abs(X).^2);
R = R./m;
[a,e] = levinson(R,N(1));
for k = 1:n
    if isreal(xCol(:,k))
        a(k,:) = real(a(k,:));
    end
end
log_sensitivity(R, N(1), m);
end

function log_sensitivity(R, p, m)
global LPC_GATE
if isempty(LPC_GATE), return; end
s = 0;
if p > 0
    for k = 1:size(R,2)
        r = real(R(1:p+1,k));
        a0 = levinson(r,p);
        peak = max(abs(a0));
        if peak == 0 || ~isfinite(peak), peak = 1; end
        step = eps * abs(r(1));
        if step == 0, continue; end
        for j = 1:numel(r)
            rp = r; rp(j) = rp(j) + step;
            ap = levinson(rp,p);
            s = max(s, max(abs(ap-a0)) / peak);
        end
    end
end
LPC_GATE.sens(end+1) = s;
LPC_GATE.m(end+1) = m;
LPC_GATE.p(end+1) = p;
end
