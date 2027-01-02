function RHS = divergenceTerm(F)
%DIVERGENCETERM Divergence of a flux, as a right-hand side.

RHS = cfvtool_mex('divergenceTerm', F);
end
