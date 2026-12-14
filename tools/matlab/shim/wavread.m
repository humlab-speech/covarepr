function [x, fs] = wavread(~)
% wavread was removed from MATLAB; stand-in that returns the signal set in the globals (fixture generation only)
global CVP_X CVP_FS
x = CVP_X; fs = CVP_FS;
end
