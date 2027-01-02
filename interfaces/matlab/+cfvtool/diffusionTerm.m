function M = diffusionTerm(D)
%DIFFUSIONTERM Matrix of div(D grad phi). In an equation it usually has a minus sign.

M = cfvtool_mex('diffusionTerm', D);
end
