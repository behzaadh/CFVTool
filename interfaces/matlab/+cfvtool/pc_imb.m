function p = pc_imb(sw, pce, swc, sor, teta, labda, b, pc_max)
%PC_IMB Capillary pressure during imbibition.
%   sw can be an array. The result is limited to pc_max, default 1e7.

if nargin < 8
    pc_max = 1e7;
end
p = cfvtool_mex('pc_imb', sw, pce, swc, sor, teta, labda, b, pc_max);
end
