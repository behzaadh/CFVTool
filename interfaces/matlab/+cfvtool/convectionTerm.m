function M = convectionTerm(u)
%CONVECTIONTERM Matrix of div(u phi) with central differences.

M = cfvtool_mex('convectionTerm', u);
end
