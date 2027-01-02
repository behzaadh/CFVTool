function d = dkrodsw(sw, kro0, sor, swc, no)
%DKRODSW Derivative of kro with respect to sw.

d = cfvtool_mex('dkrodsw', sw, kro0, sor, swc, no);
end
