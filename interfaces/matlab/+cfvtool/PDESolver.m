classdef PDESolver < handle
%PDESOLVER Solver to keep during a simulation, one for each equation.
%   solver = PDESolver(name, value, ...) takes the options of cfvtool.solvePDE. Then, in every time step:
%       phi = solver.solvePDE(mesh, M, RHS);
%       x = solver.solveLinearSystem(M, RHS);
%   The direct solvers then factorize M only if it has changed, and the one of MKL analyses the positions
%   of the nonzero entries only once. solver.factorizationCount and solver.analysisCount tell how often.

    properties (Access = private, Transient)
        id = 0
        matlab = false         % solve with MATLAB instead of the library
        matrix = []            % last matrix that MATLAB has factorized, and its factors
        factors = []
        factorizations = 0     % by MATLAB
    end

    methods
        function solver = PDESolver(varargin)
            solver.id = cfvtool_mex('PDESolver', varargin{:});
            solver.matlab = cfvtool_mex('usesMatlabSolver', varargin{:});
        end
        function phi = solvePDE(solver, mesh, M, RHS)
            [x, ok] = tryMatlab(solver, M, RHS);
            if ok && numel(x) == prod(mesh.dims + 2)
                phi = cfvtool.splitCells(mesh, x);
            else
                phi = cfvtool_mex('PDESolver.solvePDE', solver.id, mesh, M, RHS);
            end
        end
        function x = solveLinearSystem(solver, M, RHS)
            [x, ok] = tryMatlab(solver, M, RHS);
            if ~ok
                x = cfvtool_mex('PDESolver.solveLinearSystem', solver.id, M, RHS);
            end
        end
        function count = analysisCount(solver)
            count = cfvtool_mex('PDESolver.analysisCount', solver.id);
        end
        function count = factorizationCount(solver)
            count = solver.factorizations + cfvtool_mex('PDESolver.factorizationCount', solver.id);
        end
        function delete(solver)
            cfvtool_mex('PDESolver.delete', solver.id);
        end
    end

    methods (Access = private)
        function [x, ok] = tryMatlab(solver, M, RHS)
            x = [];
            ok = false;
            if ~solver.matlab
                return
            end
            kept = [];
            if ~isempty(solver.factors) && isequal(M, solver.matrix)
                kept = solver.factors;
            end
            [x, ok, now] = solveWithMatlab(M, RHS, kept);
            if isempty(kept) && ~isempty(now)
                solver.matrix = M;
                solver.factors = now;
                solver.factorizations = solver.factorizations + 1;
            end
        end
    end
end
