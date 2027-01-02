function d = dkrwdsw(sw, krw0, sor, swc, nw)
%DKRWDSW Derivative of krw with respect to sw.

d = cfvtool_mex('dkrwdsw', sw, krw0, sor, swc, nw);
end
