function phi = solveExplicitPDE(varargin)
%SOLVEEXPLICITPDE Explicit time step.
%   phi = solveExplicitPDE(phi_old, dt, RHS, BC) is phi_old + dt*RHS.
%   phi = solveExplicitPDE(phi_old, dt, RHS, BC, alfa) is phi_old + dt*RHS/alfa.

phi = cfvtool_mex('solveExplicitPDE', varargin{:});
end
