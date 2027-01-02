function p = dpc_drain(sw, pce, swc, labda, pc_max)
%DPC_DRAIN Derivative of pc_drain with respect to sw.
%   sw can be an array. The result is limited to pc_max, default 1e7.

if nargin < 5
    pc_max = 1e7;
end
p = cfvtool_mex('dpc_drain', sw, pce, swc, labda, pc_max);
end
