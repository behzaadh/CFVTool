function phi = solvePDE(mesh, M, RHS, varargin)
%SOLVEPDE Solve M*phi = RHS and return phi as a cell field.
%   phi = solvePDE(mesh, M, RHS, name, value, ...) sets options:
%   'solver'          'direct' (default) or 'iterative'
%   'library'         'automatic' (default), 'MKL', 'MATLAB' or 'Eigen'
%   'preconditioner'  'ILUT' (default) or 'diagonal'
%   'tolerance'       relative residual of the iterative solver, default 1e-10; 'MKL' needs 1e-12 on difficult systems
%   'maxIterations', 'dropTolerance', 'fillFactor', 'restart'
%
%   The direct solver of 'automatic' is PARDISO if the package is built with MKL, and otherwise the one of
%   MATLAB (backslash operator). 'Eigen' is slower on large meshes. For the iterative solver, 'automatic' is Eigen.
%
%   Example:
%       phi = cfvtool.solvePDE(mesh, M, RHS, 'solver', 'iterative');

if cfvtool_mex('usesMatlabSolver', varargin{:})
    [x, ok] = solveWithMatlab(M, RHS, []);
    if ok && numel(x) == prod(mesh.dims + 2)
        phi = cfvtool.splitCells(mesh, x);
        return
    end
end
phi = cfvtool_mex('solvePDE', mesh, M, RHS, varargin{:});
end
