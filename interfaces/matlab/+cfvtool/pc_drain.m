function p = pc_drain(sw, pce, swc, labda, pc_max)
%PC_DRAIN Capillary pressure during drainage.
%   sw can be an array. The result is limited to pc_max, default 1e7.

if nargin < 5
    pc_max = 1e7;
end
p = cfvtool_mex('pc_drain', sw, pce, swc, labda, pc_max);
end
