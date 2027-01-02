function x = solveLinearSystem(M, RHS, varargin)
%SOLVELINEARSYSTEM Solve M*x = RHS.
%   The options are those of solvePDE.

x = cfvtool_mex('solveLinearSystem', M, RHS, varargin{:});
end
