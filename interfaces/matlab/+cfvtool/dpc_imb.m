function p = dpc_imb(sw, pce, swc, sor, teta, labda, b, pc_max)
%DPC_IMB Derivative of pc_imb with respect to sw.
%   sw can be an array. The result is limited to pc_max, default 1e7.

if nargin < 8
    pc_max = 1e7;
end
p = cfvtool_mex('dpc_imb', sw, pce, swc, sor, teta, labda, b, pc_max);
end
