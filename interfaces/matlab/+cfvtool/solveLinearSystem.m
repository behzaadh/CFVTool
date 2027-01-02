function x = solveLinearSystem(M, RHS, varargin)
%SOLVELINEARSYSTEM Solve M*x = RHS.
%   The options are those of solvePDE.

if cfvtool_mex('usesMatlabSolver', varargin{:})
    [x, ok] = solveWithMatlab(M, RHS, []);
    if ok
        return
    end
end
x = cfvtool_mex('solveLinearSystem', M, RHS, varargin{:});
end
