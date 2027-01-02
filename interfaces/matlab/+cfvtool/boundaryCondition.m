function [M, RHS] = boundaryCondition(BC)
%BOUNDARYCONDITION Matrix and right-hand side of the boundary conditions.

[M, RHS] = cfvtool_mex('boundaryCondition', BC);
end
