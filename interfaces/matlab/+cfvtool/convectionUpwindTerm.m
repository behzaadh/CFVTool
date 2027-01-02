function M = convectionUpwindTerm(u)
%CONVECTIONUPWINDTERM Matrix of div(u phi) with upwind differences.

M = cfvtool_mex('convectionUpwindTerm', u);
end
