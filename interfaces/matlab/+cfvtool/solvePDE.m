function phi = solvePDE(mesh, M, RHS, varargin)
%SOLVEPDE Solve M*phi = RHS and return phi as a cell field.
%   phi = solvePDE(mesh, M, RHS, name, value, ...) sets options:
%   'solver'          'direct' (default) or 'iterative'
%   'library'         'automatic' (default), 'Eigen' or 'MKL'
%   'preconditioner'  'ILUT' (default) or 'diagonal'
%   'tolerance'       relative residual of the iterative solver, default 1e-10; 'MKL' needs 1e-12 on difficult systems
%   'maxIterations', 'dropTolerance', 'fillFactor', 'restart'
%
%   Example:
%       phi = cfvtool.solvePDE(mesh, M, RHS, 'solver', 'iterative');

phi = cfvtool_mex('solvePDE', mesh, M, RHS, varargin{:});
end
