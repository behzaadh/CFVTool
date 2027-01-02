classdef PDESolver < handle
%PDESOLVER Solver to keep during a simulation, one for each equation.
%   solver = PDESolver(name, value, ...) takes the options of cfvtool.solvePDE. Then, in every time step:
%       phi = solver.solvePDE(mesh, M, RHS);
%       x = solver.solveLinearSystem(M, RHS);
%   With MKL, the direct solver then analyses the positions of the nonzero entries of M only once.
%   solver.analysisCount tells how often it did; it is 0 for the other solvers.

    properties (Access = private, Transient)
        id = 0
    end

    methods
        function solver = PDESolver(varargin)
            solver.id = cfvtool_mex('PDESolver', varargin{:});
        end
        function phi = solvePDE(solver, mesh, M, RHS)
            phi = cfvtool_mex('PDESolver.solvePDE', solver.id, mesh, M, RHS);
        end
        function x = solveLinearSystem(solver, M, RHS)
            x = cfvtool_mex('PDESolver.solveLinearSystem', solver.id, M, RHS);
        end
        function count = analysisCount(solver)
            count = cfvtool_mex('PDESolver.analysisCount', solver.id);
        end
        function delete(solver)
            cfvtool_mex('PDESolver.delete', solver.id);
        end
    end
end
